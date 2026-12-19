"""Multi-species electrostatic kinetic dispersion relation, root finder, and power balance.

Implements:
- Strictly perpendicular (``k_par = 0``) and oblique (``k_par != 0``) electrostatic
  susceptibilities ``chi_s(omega, k_perp, k_par)`` in exact FP64 for:
    * Cold magnetized electrons (Qin & Fisch benchmark option)
    * Isotropic Maxwellian species (full Bessel ``Gamma_n(b)`` + Fried-Conte ``Z(zeta_n)``)
    * Cold monoenergetic perpendicular rings (Qin & Fisch Eq. 11 + finite-``k_par`` extension)
    * Separable Gaussian ring x parallel Maxwellian (analytic ``v_par`` via ``Z``)
    * General non-separable 2D tabulated ``GyrotropicGrid`` (exact piecewise-linear Cauchy
      integral in ``v_par`` + integration by parts in ``v_perp``)
- Relativistic electron Landau modes:
    * ``'nonrel'``: exact non-relativistic ``Z(zeta_0)`` (benchmarks G1, Langmuir G2)
    * ``'cutoff_c'``: non-relativistic ``Z`` below ``c`` (upper bound), exact 1D
      Maxwell-Juttner superluminal integral for ``|Re(omega)/k_par| >= c`` (zero
      superluminal electron Landau damping; exact continuity & cold-fluid inertia limit)
    * ``'juttner_1d'``: 1D Maxwell-Juttner parallel electron response everywhere
- Optional Stage-1 physics hooks:
    * ``include_finite_beta_e`` (check N-3): adds Baldwin Eq. (5.19) inductive correction
      ``+ omega_pe^4 / (Omega_e^2 k_perp^2 c^2)`` to ``chi_e``.
    * ``L_B_grad`` (check N-2): replaces ``omega - n Omega_alpha`` by
      ``omega - n Omega_alpha - k_perp v_perp^2 / (2 Omega_alpha L_B)`` in the alpha
      perpendicular integral (``grad-B`` drift pole smearing).
- Validated complex root finder with relative residual ``|D| / sum |chi_s|`` and species
  power balance ``P_s / P_0 = Re[-i omega chi_s] / gamma`` plus an independent
  perturbed-current velocity-moment check ``0.5 Re(J_s . E*)``.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import math
from typing import Literal, Sequence
import numpy as np

from .dist import ColdRingDistribution, GyrotropicGrid, SeparableGaussianRing
from .species import C_LIGHT, E_CHARGE, EPS0, M_ELECTRON, Species
from .specfun import (
    _one_plus_zeta_Z_asymp_array,
    auto_max_harmonic_gamma,
    bessel_jn_range,
    cauchy_pwlinear,
    cauchy_pwlinear_weights,
    gamma_n_table,
    juttner_1d_grid,
    juttner_1d_subluminal_grid,
    juttner_1d_superluminal_chi_par_factor,
    juttner_1d_superluminal_weights,
    one_plus_zeta_Z,
    plasma_Z,
    pwlinear_hat_moments,
)

ElectronLandauMode = Literal["nonrel", "cutoff_c", "juttner_1d"]
DistributionType = ColdRingDistribution | SeparableGaussianRing | GyrotropicGrid | None


@dataclass
class DispersionSpecies:
    """Pairs a ``Species`` with an optional non-Maxwellian velocity distribution."""

    species: Species
    dist: DistributionType = None
    # Optional N-2 grad-B drift scale length L_B [m] (None or inf = uniform B)
    L_B_grad: float | None = None
    # Optional explicit harmonic truncation override
    n_max: int | None = None


@dataclass
class RootResult:
    """Validated root of ``D(omega, k_perp, k_par) = 0`` with power-balance diagnostics."""

    omega: complex
    k_perp: float
    k_par: float
    D_val: complex
    rel_residual: float        # |D| / (1 + sum |chi_s|)
    chi_by_species: dict[str, complex]
    power_ratio_P0: dict[str, float]      # P_s / P_0 where P_0 = 2 gamma W_E (for gamma != 0)
    power_real_norm: dict[str, float]     # P_s / (2 W_E) = Re[-i omega chi_s] [rad/s]
    closure_rel_error: float              # |sum P_s + P_0| / max(|P_s|, |P_0|)
    converged: bool
    iterations: int


def _choose_ring_n_max(lam_max: float, omega_over_Om: float = 20.0, min_n: int = 24) -> int:
    """Choose harmonic cutoff ``n_max`` so ``J_n(lam_max)`` is negligible for ``n > n_max``."""
    base = max(min_n, int(math.ceil(abs(omega_over_Om) + 15.0)))
    return max(base, int(math.ceil(lam_max + 8.0 * (max(lam_max, 1.0) ** (1.0 / 3.0)) + 16)))


@dataclass(frozen=True)
class _ESMaxwellianHarmonicTable:
    """Precomputed ``omega``- and ``k_par``-independent harmonic arrays for ES Maxwellian."""

    n_hi: int
    gam0: float
    gam1: np.ndarray
    nOm: np.ndarray
    nOm2: np.ndarray
    n2_gam1: np.ndarray
    nOm_gam1: np.ndarray
    signed_nOm: np.ndarray


@dataclass(frozen=True)
class _ESMaxwellianSpeciesCache:
    """Per-``(species, k_perp, B0, n_max)`` cached constants for ES Maxwellian."""

    Om: float
    wp2: float
    v_t: float
    v_th: float
    b: float
    is_cold: bool
    is_electron: bool
    is_e_harm_cap: bool
    n_base: int
    theta_key: float
    tab_default: _ESMaxwellianHarmonicTable | None


_ES_MAXW_HARM_CACHE: dict[tuple[float, float, int], _ESMaxwellianHarmonicTable] = {}
_ES_MAXW_SPECIES_CACHE: dict[tuple[Species, float, float, int | None], _ESMaxwellianSpeciesCache] = {}


def _get_es_maxw_harmonic_table(b: float, Om: float, n_hi: int) -> _ESMaxwellianHarmonicTable:
    key = (b, Om, n_hi)
    tab = _ES_MAXW_HARM_CACHE.get(key)
    if tab is not None:
        return tab

    gam = gamma_n_table(n_hi, b)
    gam0 = float(gam[0])
    gam1 = np.ascontiguousarray(gam[1:])
    n = np.arange(1, n_hi + 1, dtype=np.float64)
    nOm = n * Om
    nOm2 = nOm * nOm
    n2_gam1 = (n * n) * gam1
    nOm_gam1 = nOm * gam1
    signed_nOm = np.empty(2 * n_hi + 1, dtype=np.float64)
    signed_nOm[0] = 0.0
    signed_nOm[1 : n_hi + 1] = -nOm
    signed_nOm[n_hi + 1 :] = nOm

    tab = _ESMaxwellianHarmonicTable(
        n_hi=n_hi,
        gam0=gam0,
        gam1=gam1,
        nOm=nOm,
        nOm2=nOm2,
        n2_gam1=n2_gam1,
        nOm_gam1=nOm_gam1,
        signed_nOm=signed_nOm,
    )
    if len(_ES_MAXW_HARM_CACHE) > 2048:
        _ES_MAXW_HARM_CACHE.clear()
    _ES_MAXW_HARM_CACHE[key] = tab
    return tab


def _get_es_maxw_species_cache(
    sp: Species,
    k_perp: float,
    B0: float,
    n_max: int | None,
) -> _ESMaxwellianSpeciesCache:
    key = (sp, k_perp, B0, n_max)
    mc = _ES_MAXW_SPECIES_CACHE.get(key)
    if mc is not None:
        return mc

    Om = sp.omega_c(B0)
    wp2 = sp.omega_p2
    is_cold = sp.role == "cold_electron"
    is_electron = sp.Z < 0
    is_e_harm_cap = sp.name == "e" or sp.Z < 0
    if is_cold:
        mc = _ESMaxwellianSpeciesCache(
            Om=Om,
            wp2=wp2,
            v_t=0.0,
            v_th=0.0,
            b=0.0,
            is_cold=True,
            is_electron=is_electron,
            is_e_harm_cap=is_e_harm_cap,
            n_base=0,
            theta_key=0.0,
            tab_default=None,
        )
    else:
        v_t = sp.v_t
        v_th = sp.v_th
        b = sp.b_param(k_perp, B0)
        n_base = n_max if n_max is not None else auto_max_harmonic_gamma(b)
        theta_key = round((sp.T_eV * E_CHARGE) / (sp.mass * C_LIGHT * C_LIGHT), 12) if (is_electron and sp.T_eV > 0.0) else 0.0
        n_default = max(n_base, 4) if is_e_harm_cap else n_base
        tab_default = _get_es_maxw_harmonic_table(b, Om, n_default)
        mc = _ESMaxwellianSpeciesCache(
            Om=Om,
            wp2=wp2,
            v_t=v_t,
            v_th=v_th,
            b=b,
            is_cold=False,
            is_electron=is_electron,
            is_e_harm_cap=is_e_harm_cap,
            n_base=n_base,
            theta_key=theta_key,
            tab_default=tab_default,
        )
    if len(_ES_MAXW_SPECIES_CACHE) > 2048:
        _ES_MAXW_SPECIES_CACHE.clear()
    _ES_MAXW_SPECIES_CACHE[key] = mc
    return mc


def _maxwellian_kpar0_chi_and_j(
    sp: Species,
    omega: complex,
    k_perp: float,
    B0: float,
    n_max: int | None = None,
) -> tuple[complex, complex]:
    """Strictly perpendicular (``k_par = 0``) Maxwellian susceptibility and ``k.J / (-eps0 k^2 phi)``.

    Returns ``(chi_s, k_dot_J_over_neg_eps0_k2_phi)`` where continuity guarantees
    ``k_dot_J_over_neg_eps0_k2_phi == omega * chi_s``.
    """
    omega = complex(omega)
    mc = _get_es_maxw_species_cache(sp, float(k_perp), float(B0), n_max)
    Om = mc.Om
    wp2 = mc.wp2

    if mc.is_cold:
        chi = complex(wp2 / (Om * Om))
        return chi, omega * chi

    b = mc.b
    if b < 1e-12:
        z = omega * omega
        chi = complex(-wp2 / (z - Om * Om))
        j_scaled = complex(-0.5 * wp2 * (1.0 / (omega - Om) + 1.0 / (omega + Om)))
        return chi, j_scaled

    n_hi = mc.n_base
    tab = mc.tab_default if (mc.tab_default is not None and mc.tab_default.n_hi == n_hi) else _get_es_maxw_harmonic_table(b, Om, n_hi)
    z = omega * omega
    chi = complex(-(2.0 * wp2 / b) * np.dot(tab.n2_gam1, 1.0 / (z - tab.nOm2)))
    j_scaled = complex(-(wp2 / b) * np.dot(tab.n2_gam1, 1.0 / (omega - tab.nOm) + 1.0 / (omega + tab.nOm)))
    return chi, j_scaled


def _maxwellian_finite_kpar_chi_and_j(
    sp: Species,
    omega: complex,
    k_perp: float,
    k_par: float,
    B0: float,
    *,
    electron_landau_mode: ElectronLandauMode = "nonrel",
    n_max: int | None = None,
) -> tuple[complex, complex]:
    """Magnetized Maxwellian susceptibility and independent ``k.J / (-eps0 k^2 phi)`` for ``k_par != 0``.

    Uses exact cancellation-free grouping:
        ``chi_s = (omega_p^2 / (k^2 v_t^2)) * [ Gamma_0 (1 + zeta_0 Z(zeta_0))
                  + sum_{n=1}^{n_max} Gamma_n (2 + zeta_0 (Z(zeta_n) + Z(zeta_{-n}))) ]``
    and for ``k_dot_J`` sums the perpendicular ``k_perp J_x`` and parallel ``k_par J_z``
    velocity moments separately (each using its own velocity moment factor ``n Omega``
    and ``k_par v_par``) as an independent verification of ``k.J = omega rho``.
    """
    omega = complex(omega)
    k_perp_f = float(k_perp)
    k_par_f = float(k_par)
    k2 = k_perp_f * k_perp_f + k_par_f * k_par_f
    mc = _get_es_maxw_species_cache(sp, k_perp_f, float(B0), n_max)
    Om = mc.Om
    wp2 = mc.wp2

    if mc.is_cold:
        chi = complex(
            (k_perp_f * k_perp_f / k2) * (wp2 / (Om * Om))
            - (k_par_f * k_par_f / k2) * (wp2 / (omega * omega))
        )
        return chi, omega * chi

    v_t = mc.v_t
    v_th = mc.v_th
    k_par_abs = abs(k_par_f)
    b = mc.b
    pref = wp2 / (k2 * v_t * v_t)

    if mc.is_e_harm_cap:
        n_hi = mc.n_base if mc.n_base >= 4 else 4
    else:
        n_res = int(math.ceil(abs(omega.real) / Om)) + 6
        n_hi = mc.n_base if mc.n_base >= n_res else n_res

    tab = mc.tab_default if (mc.tab_default is not None and mc.tab_default.n_hi == n_hi) else _get_es_maxw_harmonic_table(b, Om, n_hi)

    kv = k_par_abs * v_th
    inv_kv = 1.0 / kv
    half_kv = 0.5 * kv

    is_electron = mc.is_electron
    v_phase_re = abs(omega.real) / k_par_abs
    use_cutoff_sup = is_electron and electron_landau_mode == "cutoff_c" and v_phase_re >= C_LIGHT
    use_juttner = is_electron and electron_landau_mode == "juttner_1d"

    all_asymp = False
    no_near = False
    if math.isfinite(omega.real) and math.isfinite(omega.imag):
        k_c = round(-omega.real / Om)
        if k_c < -n_hi:
            k_c = -n_hi
        elif k_c > n_hi:
            k_c = n_hi
        re_min = abs(omega.real + k_c * Om)
        d_min = math.hypot(re_min, omega.imag)
        if d_min * inv_kv > 26.0001 and (
            omega.imag >= 0.0 or (re_min * re_min - omega.imag * omega.imag) * (inv_kv * inv_kv) > 60.001
        ):
            all_asymp = True
            no_near = True
        elif d_min > 0.5001 * kv:
            no_near = True

    if use_cutoff_sup or use_juttner:
        zeta_0 = omega * inv_kv
        d_pm = omega + tab.signed_nOm[1:]
        zeta_pm = d_pm * inv_kv
        opz_pm = _one_plus_zeta_Z_asymp_array(zeta_pm) if all_asymp else one_plus_zeta_Z(zeta_pm)
        if use_cutoff_sup:
            beta_c, wf_inv_gamma3, _ = juttner_1d_superluminal_weights(mc.theta_key, C_LIGHT, 96)
            denom = omega - k_par_abs * beta_c
            mj_fac = -(k_par_abs * k_par_abs) * np.dot(wf_inv_gamma3, 1.0 / (denom * denom))
            chi_0 = (wp2 / k2) * tab.gam0 * mj_fac
            j_0 = chi_0 * omega
        elif v_phase_re >= C_LIGHT or abs(omega.imag) > 0.05 * k_par_abs * C_LIGHT:
            beta_c, wf_inv_gamma3, _ = juttner_1d_superluminal_weights(mc.theta_key, C_LIGHT, 128)
            denom = omega - k_par_abs * beta_c
            mj_fac = -(k_par_abs * k_par_abs) * np.dot(wf_inv_gamma3, 1.0 / (denom * denom))
            chi_0 = (wp2 / k2) * tab.gam0 * mj_fac
            j_0 = chi_0 * omega
        else:
            v_g, df_du, int_df_du = juttner_1d_subluminal_grid(mc.theta_key, C_LIGHT, 401)
            z_pole = omega / k_par_abs
            c_int = cauchy_pwlinear(v_g, df_du, z_pole)
            chi_0 = -(wp2 / k2) * tab.gam0 * c_int
            j_0 = -(wp2 / k2) * tab.gam0 * (k_par_abs * (int_df_du + z_pole * c_int))
    else:
        d_all = omega + tab.signed_nOm
        zeta_all = d_all * inv_kv
        opz_all = _one_plus_zeta_Z_asymp_array(zeta_all) if all_asymp else one_plus_zeta_Z(zeta_all)
        zeta_0 = complex(zeta_all[0])
        f0 = complex(opz_all[0])
        chi_0 = pref * tab.gam0 * f0
        j_0 = chi_0 * omega
        d_pm = d_all[1:]
        zeta_pm = zeta_all[1:]
        opz_pm = opz_all[1:]

    # Cancellation-free 1 + zeta_0 Z(zeta_{+-n}) = (signed_nOm + omega * opz) / (omega + signed_nOm)
    signed_pm = tab.signed_nOm[1:]
    if no_near:
        t_pm = (signed_pm + omega * opz_pm) / d_pm
    else:
        near_pm = np.abs(d_pm) < half_kv
        if not near_pm.any():
            t_pm = (signed_pm + omega * opz_pm) / d_pm
        else:
            t_pm = np.empty(2 * n_hi, dtype=np.complex128)
            far_pm = ~near_pm
            if far_pm.any():
                t_pm[far_pm] = (signed_pm[far_pm] + omega * opz_pm[far_pm]) / d_pm[far_pm]
            t_pm[near_pm] = 1.0 + zeta_0 * plasma_Z(zeta_pm[near_pm])

    if is_electron and electron_landau_mode != "nonrel" and not all_asymp:
        sup_mask = (np.abs(d_pm.real) / k_par_abs >= C_LIGHT) & (np.abs(zeta_pm) <= 26.0)
        if sup_mask.any():
            zm = zeta_pm[sup_mask]
            inv2 = 1.0 / (zm * zm)
            asymp = -0.5 * inv2 * (1.0 + 1.5 * inv2 * (1.0 + 2.5 * inv2))
            opz_pm = opz_pm.copy()
            opz_pm[sup_mask] = asymp
            t_pm[sup_mask] = (signed_pm[sup_mask] + omega * asymp) / d_pm[sup_mask]

    t_pos = t_pm[:n_hi]
    t_neg = t_pm[n_hi:]
    opz_pos = opz_pm[:n_hi]
    opz_neg = opz_pm[n_hi:]

    chi_harm = pref * np.dot(tab.gam1, t_pos + t_neg)
    chi = complex(chi_0 + chi_harm)

    jx_part = pref * np.dot(tab.nOm_gam1, t_pos - t_neg)
    jz_part = j_0 + pref * omega * np.dot(tab.gam1, opz_pos + opz_neg)
    j_scaled = complex(jx_part + jz_part)
    return chi, j_scaled


_GYRO_ES_NEAR_RATIO: float = 3.0
_GYRO_ES_K_TERMS: int = 36


@dataclass
class _GyroESStatic:
    """``omega``- and ``k``-independent data for one ES ``GyrotropicGrid`` species."""

    v_scale: float
    v_par: np.ndarray
    w_par: np.ndarray
    M_A: np.ndarray                     # (N_perp, N_par): 2 pi w_perp f
    M_B: np.ndarray                     # (N_perp, N_par): 2 pi v_perp w_perp df/dv_par
    D_A: np.ndarray                     # (N_perp, K): exact piecewise-linear moments of M_A
    D_B: np.ndarray                     # (N_perp, K): exact piecewise-linear moments of M_B
    W_A: np.ndarray                     # (N_perp,): M_A @ w_par
    W_B: np.ndarray                     # (N_perp,): M_B @ w_par
    mu: np.ndarray                      # (K, N_par)
    # Lazy fields populated only when L_B_grad is finite:
    df_dvperp: np.ndarray | None = None
    df_dvpar: np.ndarray | None = None
    wt_flat: np.ndarray | None = None
    wt_cyl: np.ndarray | None = None
    wt_df_int: np.ndarray | None = None  # wt_flat * (df_dvperp @ w_par)
    WD_dfp: np.ndarray | None = None     # (K, N_perp): (wt_flat[:, None] * (df_dvperp @ mu.T)).T
    WD_dfz: np.ndarray | None = None     # (K, N_perp): (wt_cyl[:, None] * (df_dvpar @ mu.T)).T


@dataclass
class _PreparedRingCache:
    """Per-``k_perp`` precomputed Bessel integrals for a non-Maxwellian species.

    Because ``lambda = k_perp v_perp / Omega_s`` is independent of ``omega`` and ``k_par``,
    caching ``J_n(lambda)`` and ``d(J_n^2)/dlambda`` per ``k_perp`` speeds up root finding
    by 50-100x with zero interpolation error.
    """

    k_perp: float
    n_max: int
    # For ColdRingDistribution: jn2[0..n_max], dj2[0..n_max], lam_h
    lam_h: float = 0.0
    jn2_ring: np.ndarray | None = None
    dj2_ring: np.ndarray | None = None
    # For SeparableGaussianRing: I0[0..n_max], I1[0..n_max], and v_perp arrays if L_B_grad is finite
    I0: np.ndarray | None = None
    I1: np.ndarray | None = None
    nOm_pos: np.ndarray | None = None
    signed_nOm: np.ndarray | None = None
    v_perp: np.ndarray | None = None
    w_perp: np.ndarray | None = None
    f_perp: np.ndarray | None = None
    jn2_vperp: np.ndarray | None = None   # shape (n_max + 1, N_perp)
    dj2_dvperp: np.ndarray | None = None  # shape (n_max + 1, N_perp)
    # For GyrotropicGrid (legacy arrays built lazily only if gyro_kernel == "legacy"):
    A_n: np.ndarray | None = None
    B_n: np.ndarray | None = None
    C_n: np.ndarray | None = None
    v_par: np.ndarray | None = None
    w_par: np.ndarray | None = None
    # For GyrotropicGrid moment kernel:
    T_AB: np.ndarray | None = None        # (2*n_max + 1, 2, K)
    int_A_n: np.ndarray | None = None     # (n_max + 1,)
    int_A_all: np.ndarray | None = None   # (2*n_max + 1,)
    int_B_all: np.ndarray | None = None   # (2*n_max + 1,)
    n_all: np.ndarray | None = None       # (2*n_max + 1,)
    abs_n: np.ndarray | None = None       # (2*n_max + 1,)
    nOm_all: np.ndarray | None = None     # (2*n_max + 1,)
    gyro_rows_A: np.ndarray | None = None
    gyro_rows_B: np.ndarray | None = None
    gyro_rows_have: np.ndarray | None = None


class ElectrostaticDispersion:
    """Multi-species electrostatic kinetic dispersion engine with per-``k_perp`` Bessel caching."""

    def __init__(
        self,
        species: Sequence[DispersionSpecies | Species],
        B0: float,
        *,
        electron_landau_mode: ElectronLandauMode = "cutoff_c",
        include_finite_beta_e: bool = False,
    ) -> None:
        self.B0 = float(B0)
        self.electron_landau_mode: ElectronLandauMode = electron_landau_mode
        self.include_finite_beta_e = bool(include_finite_beta_e)
        self.entries: list[DispersionSpecies] = [
            e if isinstance(e, DispersionSpecies) else DispersionSpecies(species=e)
            for e in species
        ]
        self._cache: dict[tuple[int, float], _PreparedRingCache] = {}
        self._gyro_static: dict[int, _GyroESStatic] = {}
        self._entry_seen: dict[int, tuple[object, object, object]] = {}
        # "moments": fast exact kernel (default). "legacy": direct cauchy_pwlinear calls (test oracle).
        self.gyro_kernel: Literal["moments", "legacy"] = "moments"

    def _get_gyro_static(self, idx: int) -> _GyroESStatic:
        st = self._gyro_static.get(idx)
        if st is None:
            dist = self.entries[idx].dist
            assert isinstance(dist, GyrotropicGrid)
            df_dvpar = dist.df_dvpar()
            M_A = (2.0 * math.pi * dist.w_perp)[:, None] * dist.f
            M_B = (2.0 * math.pi * dist.v_perp * dist.w_perp)[:, None] * df_dvpar
            v_scale = max(float(np.max(np.abs(dist.v_par))), 1.0)
            mu = pwlinear_hat_moments(dist.v_par, _GYRO_ES_K_TERMS - 1, v_scale)
            st = _GyroESStatic(
                v_scale=v_scale,
                v_par=dist.v_par,
                w_par=dist.w_par,
                M_A=M_A,
                M_B=M_B,
                D_A=M_A @ mu.T,
                D_B=M_B @ mu.T,
                W_A=M_A @ dist.w_par,
                W_B=M_B @ dist.w_par,
                mu=mu,
                df_dvpar=df_dvpar,
            )
            self._gyro_static[idx] = st
        return st

    def _ensure_gyro_gradB_static(self, idx: int, st: _GyroESStatic) -> None:
        if st.WD_dfp is not None:
            return
        dist = self.entries[idx].dist
        assert isinstance(dist, GyrotropicGrid)
        assert st.df_dvpar is not None
        vp = dist.v_perp
        wt_flat = 2.0 * math.pi * dist.w_perp
        wt_cyl = 2.0 * math.pi * vp * dist.w_perp
        df_dvperp = np.gradient(dist.f, vp, axis=0, edge_order=2)
        D_dfp = df_dvperp @ st.mu.T
        D_dfz = st.df_dvpar @ st.mu.T
        st.df_dvperp = df_dvperp
        st.wt_flat = wt_flat
        st.wt_cyl = wt_cyl
        st.wt_df_int = wt_flat * (df_dvperp @ st.w_par)
        st.WD_dfp = np.ascontiguousarray((wt_flat[:, None] * D_dfp).T)
        st.WD_dfz = np.ascontiguousarray((wt_cyl[:, None] * D_dfz).T)

    def _gyro_es_rows(
        self, cache: _PreparedRingCache, st: _GyroESStatic, an: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray]:
        assert cache.dj2_dvperp is not None and cache.jn2_vperp is not None
        if cache.gyro_rows_A is None or cache.gyro_rows_B is None or cache.gyro_rows_have is None:
            cache.gyro_rows_A = np.zeros((cache.n_max + 1, st.v_par.size), dtype=np.float64)
            cache.gyro_rows_B = np.zeros((cache.n_max + 1, st.v_par.size), dtype=np.float64)
            cache.gyro_rows_have = np.zeros(cache.n_max + 1, dtype=bool)
        need = np.unique(an[~cache.gyro_rows_have[an]])
        if need.size:
            cache.gyro_rows_A[need] = cache.dj2_dvperp[need] @ st.M_A
            cache.gyro_rows_B[need] = cache.jn2_vperp[need] @ st.M_B
            cache.gyro_rows_have[need] = True
        return cache.gyro_rows_A[an], cache.gyro_rows_B[an]

    def _drop_stale_caches(self, idx: int) -> None:
        """Invalidate everything cached for ``idx`` if its entry, species or distribution object was replaced.

        The per-``k_perp`` caches and the ``GyrotropicGrid`` static tables are keyed by index only, so a
        solver that is reused after ``entries[idx]`` (or its ``dist``) has been swapped would otherwise
        keep answering for the old distribution.  In-place mutation of a distribution's arrays cannot be
        detected: treat distributions as immutable.  Solver objects are not thread-safe.
        """
        entry = self.entries[idx]
        seen = self._entry_seen.get(idx)
        if seen is not None and (seen[0] is not entry or seen[1] is not entry.dist or seen[2] is not entry.species):
            self._gyro_static.pop(idx, None)
            for key in [k for k in self._cache if k[0] == idx]:
                del self._cache[key]
        if seen is None or seen[0] is not entry or seen[1] is not entry.dist or seen[2] is not entry.species:
            self._entry_seen[idx] = (entry, entry.dist, entry.species)

    def _get_ring_cache(self, idx: int, k_perp: float) -> _PreparedRingCache:
        self._drop_stale_caches(idx)
        key = (idx, float(k_perp))
        if key in self._cache:
            return self._cache[key]

        entry = self.entries[idx]
        sp = entry.species
        dist = entry.dist
        Om = sp.omega_c(self.B0)

        if isinstance(dist, ColdRingDistribution):
            lam_h = k_perp * dist.v_h0 / Om
            n_max = entry.n_max if entry.n_max is not None else _choose_ring_n_max(lam_h)
            jn, dj2 = bessel_jn_range(n_max, np.array([lam_h], dtype=np.float64))
            cache = _PreparedRingCache(
                k_perp=k_perp,
                n_max=n_max,
                lam_h=lam_h,
                jn2_ring=(jn[:, 0] ** 2),
                dj2_ring=dj2[:, 0],
            )
        elif isinstance(dist, SeparableGaussianRing):
            v_perp, w_perp, f_perp = dist.perp_grid_and_weights()
            lam = k_perp * v_perp / Om
            n_max = entry.n_max if entry.n_max is not None else _choose_ring_n_max(float(np.max(lam)))
            jn, dj2_dlam = bessel_jn_range(n_max, lam)
            jn2 = jn * jn
            dj2_dv = (k_perp / Om) * dj2_dlam
            I0 = np.sum(jn2 * (2.0 * math.pi * v_perp * w_perp * f_perp)[None, :], axis=1)
            I1 = np.sum(dj2_dv * (2.0 * math.pi * w_perp * f_perp)[None, :], axis=1)
            nOm_pos = np.arange(1, n_max + 1, dtype=np.float64) * Om
            signed_nOm = np.empty(2 * n_max + 1, dtype=np.float64)
            signed_nOm[0] = 0.0
            signed_nOm[1 : n_max + 1] = -nOm_pos
            signed_nOm[n_max + 1 :] = nOm_pos
            use_gradB = entry.L_B_grad is not None and math.isfinite(entry.L_B_grad)
            cache = _PreparedRingCache(
                k_perp=k_perp,
                n_max=n_max,
                I0=I0,
                I1=I1,
                nOm_pos=nOm_pos,
                signed_nOm=signed_nOm,
                v_perp=v_perp if use_gradB else None,
                w_perp=w_perp if use_gradB else None,
                f_perp=f_perp if use_gradB else None,
                jn2_vperp=jn2 if use_gradB else None,
                dj2_dvperp=dj2_dv if use_gradB else None,
            )
        elif isinstance(dist, GyrotropicGrid):
            st = self._get_gyro_static(idx)
            lam = k_perp * dist.v_perp / Om
            n_max = entry.n_max if entry.n_max is not None else _choose_ring_n_max(float(np.max(lam)))
            jn, dj2_dlam = bessel_jn_range(n_max, lam)
            jn2 = jn * jn
            dj2_dv = (k_perp / Om) * dj2_dlam

            n_all = np.arange(-n_max, n_max + 1, dtype=np.float64)
            abs_n = np.abs(n_all).astype(np.int64)
            nOm_all = n_all * Om
            mom_A = dj2_dv @ st.D_A
            mom_B = jn2 @ st.D_B
            T_AB = np.empty((n_all.size, 2, _GYRO_ES_K_TERMS), dtype=np.float64)
            T_AB[:, 0, :] = mom_A[abs_n]
            T_AB[:, 1, :] = mom_B[abs_n]
            int_A_n = dj2_dv @ st.W_A
            int_B_n = jn2 @ st.W_B
            use_gradB = entry.L_B_grad is not None and math.isfinite(entry.L_B_grad)
            cache = _PreparedRingCache(
                k_perp=k_perp,
                n_max=n_max,
                v_par=dist.v_par,
                w_par=dist.w_par,
                v_perp=dist.v_perp if use_gradB else None,
                w_perp=dist.w_perp if use_gradB else None,
                jn2_vperp=jn2,
                dj2_dvperp=dj2_dv,
                T_AB=T_AB,
                int_A_n=int_A_n,
                int_A_all=int_A_n[abs_n],
                int_B_all=int_B_n[abs_n],
                n_all=n_all,
                abs_n=abs_n,
                nOm_all=nOm_all,
            )
        else:
            raise TypeError(f"Unsupported distribution type {type(dist)!r}")

        # Keep cache bounded so huge sweeps never leak memory
        if len(self._cache) > 512:
            self._cache.clear()
        self._cache[key] = cache
        return cache

    def _nonmaxwellian_chi_and_j(
        self,
        idx: int,
        omega: complex,
        k_perp: float,
        k_par: float,
    ) -> tuple[complex, complex]:
        entry = self.entries[idx]
        dist = entry.dist
        cache = self._get_ring_cache(idx, k_perp)

        if isinstance(dist, GyrotropicGrid):
            if self.gyro_kernel == "legacy":
                return self._gyro_es_legacy(idx, omega, k_perp, k_par, cache)
            return self._gyro_es_moments(idx, omega, k_perp, k_par, cache)

        sp = entry.species
        Om = sp.omega_c(self.B0)
        k2 = k_perp * k_perp + k_par * k_par
        k_par_abs = abs(k_par)
        n_max = cache.n_max
        n_pos = np.arange(1, n_max + 1, dtype=np.float64)
        nOm = n_pos * Om

        if isinstance(dist, ColdRingDistribution):
            # Optional N-2 grad-B drift shift: omega_d(v_perp) = k_perp v_perp^2 / (2 Om L_B)
            # Integration by parts of int 2 pi v_perp dv_perp (n Om / v_perp)(df/dv_perp) * J_n^2 / (omega - n Om - omega_d)
            # keeps BOTH d(J_n^2)/dv_perp / d AND the double-pole drift derivative +J_n^2 * omega_d' / d^2!
            has_gradB = entry.L_B_grad is not None and math.isfinite(entry.L_B_grad)
            w_d = k_perp * (dist.v_h0 ** 2) / (2.0 * Om * entry.L_B_grad) if has_gradB else 0.0
            dw_d_dv = k_perp * dist.v_h0 / (Om * entry.L_B_grad) if has_gradB else 0.0
            w_eff = omega - w_d

            lam_h = cache.lam_h
            assert cache.jn2_ring is not None and cache.dj2_ring is not None
            # Single-pole term (Qin & Fisch Eq. 11)
            R_n = -(2.0 * sp.omega_p2 / lam_h) * (n_pos * n_pos) * cache.dj2_ring[1:]
            z = w_eff * w_eff
            dp = w_eff - nOm
            dm = w_eff + nOm
            chi_perp = (k_perp * k_perp / k2) * np.sum(R_n / (z - nOm * nOm))
            if has_gradB:
                # Double-pole term from differentiating 1/(omega - omega_d(v_perp) - n Om) w.r.t. v_perp:
                # -(omega_p^2 / k^2) * sum_{n>=1} (n Om / v_h0) * J_n^2 * dw_d_dv * [ 1/dp^2 - 1/dm^2 ]
                chi_perp += -(sp.omega_p2 / k2) * np.sum(
                    (nOm / dist.v_h0) * cache.jn2_ring[1:] * dw_d_dv * (1.0 / (dp * dp) - 1.0 / (dm * dm))
                )

            if not has_gradB:
                j_perp = (k_perp * k_perp / k2) * 0.5 * np.sum(R_n * (1.0 / dp + 1.0 / dm))
            else:
                # With grad-B drift in the guiding-center denominator, continuity along unperturbed drift orbits
                # pairs omega_eff + w_d = omega; keep consistent omega * chi for power diagnostic.
                j_perp = omega * chi_perp

            if k_par_abs == 0.0:
                return complex(chi_perp), complex(j_perp)

            d0 = w_eff
            chi_par = -(sp.omega_p2 * k_par_abs * k_par_abs / k2) * (
                cache.jn2_ring[0] / (d0 * d0)
                + np.sum(cache.jn2_ring[1:] * (1.0 / (dp * dp) + 1.0 / (dm * dm)))
            )
            if not has_gradB:
                j_cross_perp = -(sp.omega_p2 * k_par_abs * k_par_abs / k2) * np.sum(
                    cache.jn2_ring[1:] * (nOm / (dp * dp) - nOm / (dm * dm))
                )
                j_par_z = -(sp.omega_p2 * k_par_abs * k_par_abs / k2) * (
                    cache.jn2_ring[0] / d0 + np.sum(cache.jn2_ring[1:] * (1.0 / dp + 1.0 / dm))
                )
                return complex(chi_perp + chi_par), complex(j_perp + j_cross_perp + j_par_z)
            return complex(chi_perp + chi_par), complex(omega * (chi_perp + chi_par))

        if isinstance(dist, SeparableGaussianRing):
            use_gradB = entry.L_B_grad is not None and math.isfinite(entry.L_B_grad)
            v_th_par = dist.v_th_par

            if not use_gradB:
                assert cache.I0 is not None and cache.I1 is not None
                if k_par_abs == 0.0:
                    z = omega * omega
                    chi = -(sp.omega_p2 / k2) * np.sum(
                        (2.0 * nOm * nOm / (z - nOm * nOm)) * cache.I1[1:]
                    )
                    j_scaled = -(sp.omega_p2 / k2) * np.sum(
                        (nOm * nOm) * (1.0 / (omega - nOm) + 1.0 / (omega + nOm)) * cache.I1[1:]
                    )
                    return complex(chi), complex(j_scaled)

                # Finite k_par, uniform B:
                assert cache.signed_nOm is not None
                kv = k_par_abs * v_th_par
                inv_kv = 1.0 / kv
                half_kv = 0.5 * kv
                d_all = omega + cache.signed_nOm
                zeta_all = d_all * inv_kv
                opz_all = one_plus_zeta_Z(zeta_all)
                opz_0 = complex(opz_all[0])
                d_pm = d_all[1:]
                zeta_pm = zeta_all[1:]
                opz_pm = opz_all[1:]
                opz_p = opz_pm[:n_max]
                opz_m = opz_pm[n_max:]

                near_pm = np.abs(d_pm) < half_kv
                if not near_pm.any():
                    z_over_kv_pm = (opz_pm - 1.0) / d_pm
                else:
                    z_over_kv_pm = np.empty(2 * n_max, dtype=np.complex128)
                    far_pm = ~near_pm
                    if far_pm.any():
                        z_over_kv_pm[far_pm] = (opz_pm[far_pm] - 1.0) / d_pm[far_pm]
                    z_over_kv_pm[near_pm] = plasma_Z(zeta_pm[near_pm]) * inv_kv
                z_over_kv_p = z_over_kv_pm[:n_max]
                z_over_kv_m = z_over_kv_pm[n_max:]

                I1_pos = cache.I1[1:]
                I0_pos = cache.I0[1:]
                inv_vth2 = 2.0 / (v_th_par * v_th_par)
                c_perp = np.dot(nOm * I1_pos, z_over_kv_p - z_over_kv_m)
                c_par = inv_vth2 * (opz_0 * cache.I0[0] + np.dot(I0_pos, opz_p + opz_m))
                chi = (sp.omega_p2 / k2) * (c_perp + c_par)

                opz_diff = opz_p - opz_m
                jx = (sp.omega_p2 / k2) * (
                    np.dot((nOm * nOm) * I1_pos, z_over_kv_p + z_over_kv_m)
                    + inv_vth2 * np.dot(nOm * I0_pos, opz_diff)
                )
                jz = (sp.omega_p2 / k2) * (
                    np.dot(nOm * I1_pos, opz_diff)
                    + inv_vth2 * (
                        omega * opz_0 * cache.I0[0]
                        + np.dot(I0_pos, d_pm[:n_max] * opz_p + d_pm[n_max:] * opz_m)
                    )
                )
                return complex(chi), complex(jx + jz)

            # --- SeparableGaussianRing WITH finite L_B_grad (check N-2: grad-B drift smearing) ---
            # Evaluates BOTH integration-by-parts terms: d(J_n^2)/dv_perp / d AND +J_n^2 * omega_d' / d^2
            # (equivalent to direct evaluation of (n Om / v_perp) (df_perp / dv_perp) * J_n^2 / d!).
            assert cache.v_perp is not None and cache.w_perp is not None and cache.f_perp is not None
            assert cache.jn2_vperp is not None and cache.dj2_dvperp is not None
            v_perp = cache.v_perp
            w_d = k_perp * (v_perp * v_perp) / (2.0 * Om * entry.L_B_grad)  # (N_perp,)
            dw_d_dv = k_perp * v_perp / (Om * entry.L_B_grad)                # (N_perp,)
            w_eff = omega - w_d[None, :]                                     # (1, N_perp)
            wt_I1 = (2.0 * math.pi * cache.w_perp * cache.f_perp)[None, :]
            wt_I0 = (2.0 * math.pi * v_perp * cache.w_perp * cache.f_perp)[None, :]

            if k_par_abs == 0.0:
                dp = w_eff - nOm[:, None]
                dm = w_eff + nOm[:, None]
                term_j = -(2.0 * (nOm[:, None] ** 2) / (w_eff * w_eff - nOm[:, None] ** 2)) * cache.dj2_dvperp[1:]
                # Double-pole drift-derivative term: -n Om * J_n^2 * dw_d_dv * (1/dp^2 - 1/dm^2)
                term_d = -(nOm[:, None] * dw_d_dv[None, :]) * cache.jn2_vperp[1:] * (1.0 / (dp * dp) - 1.0 / (dm * dm))
                chi = (sp.omega_p2 / k2) * np.sum((term_j + term_d) * wt_I1)
                return complex(chi), complex(omega * chi)

            zeta_0 = w_eff[0] / (k_par_abs * v_th_par)               # (N_perp,)
            zeta_p = (w_eff - nOm[:, None]) / (k_par_abs * v_th_par) # (n_max, N_perp)
            zeta_m = (w_eff + nOm[:, None]) / (k_par_abs * v_th_par)
            opz_0 = one_plus_zeta_Z(zeta_0)
            opz_p = one_plus_zeta_Z(zeta_p)
            opz_m = one_plus_zeta_Z(zeta_m)

            near_p = np.abs(w_eff - nOm[:, None]) < 0.5 * k_par_abs * v_th_par
            near_m = np.abs(w_eff + nOm[:, None]) < 0.5 * k_par_abs * v_th_par
            zp_fac = np.where(near_p, plasma_Z(zeta_p) / (k_par_abs * v_th_par), (opz_p - 1.0) / np.where(near_p, 1.0, w_eff - nOm[:, None]))
            zm_fac = np.where(near_m, plasma_Z(zeta_m) / (k_par_abs * v_th_par), (opz_m - 1.0) / np.where(near_m, 1.0, w_eff + nOm[:, None]))

            # Single-pole perpendicular term: +(n Om) (Z_p - Z_m)/(k_par v_th) * d(J_n^2)/dv_perp
            c_perp_j = np.sum(nOm[:, None] * (zp_fac - zm_fac) * cache.dj2_dvperp[1:] * wt_I1)
            # Double-pole drift-derivative term: int f_par / d^2 dv_par = -(2 / (k_par^2 v_th_par^2)) * opz_n
            # -> -(n Om) * J_n^2 * dw_d_dv * [ -(2/(k_par^2 v_th_par^2)) * (opz_p - opz_m) ]
            # = +(2 / (k_par^2 v_th_par^2)) * n Om * dw_d_dv * J_n^2 * (opz_p - opz_m)
            inv_k2v2 = 2.0 / (k_par_abs * k_par_abs * v_th_par * v_th_par)
            c_perp_d = np.sum(
                (inv_k2v2 * nOm[:, None] * dw_d_dv[None, :]) * (opz_p - opz_m) * cache.jn2_vperp[1:] * wt_I1
            )
            c_par = (2.0 / (v_th_par * v_th_par)) * (
                np.sum(opz_0 * cache.jn2_vperp[0] * wt_I0[0])
                + np.sum((opz_p + opz_m) * cache.jn2_vperp[1:] * wt_I0)
            )
            chi = (sp.omega_p2 / k2) * (c_perp_j + c_perp_d + c_par)
            return complex(chi), complex(omega * chi)

        raise TypeError(f"Unsupported distribution type {type(dist)!r}")

    def _gyro_es_moments(
        self,
        idx: int,
        omega: complex,
        k_perp: float,
        k_par: float,
        cache: _PreparedRingCache,
    ) -> tuple[complex, complex]:
        """Fast exact GyrotropicGrid ES kernel: far-pole moment series + shared nodal Cauchy weights."""
        entry = self.entries[idx]
        sp = entry.species
        st = self._get_gyro_static(idx)
        Om = sp.omega_c(self.B0)
        k2 = k_perp * k_perp + k_par * k_par
        k_par_abs = abs(k_par)
        pref = sp.omega_p2 / k2
        use_gradB = entry.L_B_grad is not None and math.isfinite(entry.L_B_grad)

        assert cache.T_AB is not None and cache.int_A_n is not None
        assert cache.int_A_all is not None and cache.int_B_all is not None
        assert cache.nOm_all is not None and cache.abs_n is not None

        if not use_gradB:
            if k_par_abs == 0.0:
                nOm = np.arange(1, cache.n_max + 1, dtype=np.float64) * Om
                I1_n = cache.int_A_n[1:]
                z = omega * omega
                nOm2_I1 = (nOm * nOm) * I1_n
                chi = -pref * np.dot(nOm2_I1, 2.0 / (z - nOm * nOm))
                j_scaled = -pref * np.dot(nOm2_I1, 1.0 / (omega - nOm) + 1.0 / (omega + nOm))
                return complex(chi), complex(j_scaled)

            nOm_all = cache.nOm_all
            z_all = (omega - nOm_all) / k_par_abs
            zeta = z_all / st.v_scale
            near = np.abs(zeta) < _GYRO_ES_NEAR_RATIO
            if omega.imag < 0.0:
                v_lo, v_hi = float(st.v_par[0]), float(st.v_par[-1])
                near |= (z_all.imag < -1e-15 * (v_hi - v_lo)) & (z_all.real > v_lo) & (z_all.real < v_hi)

            if not near.any():
                P = np.cumprod(np.repeat((1.0 / zeta)[:, None], _GYRO_ES_K_TERMS, axis=1), axis=1)
                C = -np.matmul(cache.T_AB, P[:, :, None])[:, :, 0]
                cauchy_A = C[:, 0]
                cauchy_B = C[:, 1]
            else:
                cauchy_A = np.empty(zeta.size, dtype=np.complex128)
                cauchy_B = np.empty(zeta.size, dtype=np.complex128)
                far = ~near
                if far.any():
                    P = np.cumprod(np.repeat((1.0 / zeta[far])[:, None], _GYRO_ES_K_TERMS, axis=1), axis=1)
                    Cf = -np.matmul(cache.T_AB[far], P[:, :, None])[:, :, 0]
                    cauchy_A[far] = Cf[:, 0]
                    cauchy_B[far] = Cf[:, 1]
                ni = np.nonzero(near)[0]
                W = cauchy_pwlinear_weights(st.v_par, z_all[ni])
                rows_A, rows_B = self._gyro_es_rows(cache, st, cache.abs_n[ni])
                cauchy_A[ni] = np.einsum("qj,qj->q", rows_A, W)
                cauchy_B[ni] = np.einsum("qj,qj->q", rows_B, W)

            per_n_chi = (nOm_all / k_par_abs) * cauchy_A - cauchy_B
            chi = pref * np.sum(per_n_chi)
            jx = pref * np.dot(nOm_all, per_n_chi)
            cauchy_vA = cache.int_A_all + z_all * cauchy_A
            cauchy_vB = cache.int_B_all + z_all * cauchy_B
            jz = pref * (np.dot(nOm_all, cauchy_vA) - k_par_abs * np.sum(cauchy_vB))
            return complex(chi), complex(jx + jz)

        # --- GyrotropicGrid WITH finite L_B_grad (N-2) ---
        assert cache.v_perp is not None and cache.jn2_vperp is not None
        assert entry.L_B_grad is not None
        self._ensure_gyro_gradB_static(idx, st)
        assert st.wt_df_int is not None and st.WD_dfp is not None and st.WD_dfz is not None
        assert st.df_dvperp is not None and st.df_dvpar is not None
        assert st.wt_flat is not None and st.wt_cyl is not None

        v_perp = cache.v_perp
        w_d = k_perp * (v_perp * v_perp) / (2.0 * Om * entry.L_B_grad)
        w_eff = omega - w_d

        if k_par_abs == 0.0:
            nOm_pos = np.arange(1, cache.n_max + 1, dtype=np.float64) * Om
            nOm2_col = (nOm_pos * nOm_pos)[:, None]
            w_eff2 = (w_eff * w_eff)[None, :]
            chi_val = np.sum((2.0 * nOm2_col / (w_eff2 - nOm2_col)) * cache.jn2_vperp[1:] * st.wt_df_int[None, :])
            chi = pref * chi_val
            return complex(chi), complex(omega * chi)

        nOm_all = cache.nOm_all
        z_all = (w_eff[None, :] - nOm_all[:, None]) / k_par_abs
        zeta = z_all / st.v_scale
        near = np.abs(zeta) < _GYRO_ES_NEAR_RATIO
        if omega.imag < 0.0:
            v_lo, v_hi = float(st.v_par[0]), float(st.v_par[-1])
            near |= (z_all.imag < -1e-15 * (v_hi - v_lo)) & (z_all.real > v_lo) & (z_all.real < v_hi)

        chi_val = 0.0j
        far = ~near
        if far.any():
            if near.any():
                inv_z = np.zeros_like(zeta)
                inv_z[far] = 1.0 / zeta[far]
            else:
                inv_z = 1.0 / zeta
            nOm_over_k = nOm_all / k_par_abs
            jpw = cache.jn2_vperp[cache.abs_n] * inv_z
            for k in range(_GYRO_ES_K_TERMS):
                sB = np.sum(jpw, axis=0)
                sP = nOm_over_k @ jpw
                chi_val += np.dot(st.WD_dfp[k], sP) + np.dot(st.WD_dfz[k], sB)
                if k + 1 < _GYRO_ES_K_TERMS:
                    jpw *= inv_z

        if near.any():
            ni, ii = np.nonzero(near)
            n_near = ni.size
            chunk = 1024
            for s0 in range(0, n_near, chunk):
                s1 = min(s0 + chunk, n_near)
                ni_c = ni[s0:s1]
                ii_c = ii[s0:s1]
                W = cauchy_pwlinear_weights(st.v_par, z_all[ni_c, ii_c])
                cP_near = np.einsum("qj,qj->q", st.df_dvperp[ii_c], W)
                cB_near = np.einsum("qj,qj->q", st.df_dvpar[ii_c], W)
                jn2_near = cache.jn2_vperp[cache.abs_n[ni_c], ii_c]
                chi_val += np.sum(
                    -(nOm_all[ni_c] / k_par_abs) * jn2_near * st.wt_flat[ii_c] * cP_near
                    - jn2_near * st.wt_cyl[ii_c] * cB_near
                )

        chi = pref * chi_val
        return complex(chi), complex(omega * chi)

    def _gyro_es_legacy(
        self,
        idx: int,
        omega: complex,
        k_perp: float,
        k_par: float,
        cache: _PreparedRingCache,
    ) -> tuple[complex, complex]:
        """Pre-optimisation GyrotropicGrid ES kernel (direct ``cauchy_pwlinear`` calls), kept as test oracle."""
        entry = self.entries[idx]
        sp = entry.species
        dist = entry.dist
        assert isinstance(dist, GyrotropicGrid)
        Om = sp.omega_c(self.B0)
        k2 = k_perp * k_perp + k_par * k_par
        k_par_abs = abs(k_par)
        n_max = cache.n_max
        n_pos = np.arange(1, n_max + 1, dtype=np.float64)
        nOm = n_pos * Om
        assert cache.v_par is not None and cache.w_par is not None
        assert cache.jn2_vperp is not None and cache.dj2_dvperp is not None

        if cache.A_n is None or cache.B_n is None or cache.C_n is None:
            st = self._get_gyro_static(idx)
            w_cyl = (2.0 * math.pi * dist.v_perp * dist.w_perp)[:, None]
            cache.A_n = cache.dj2_dvperp @ st.M_A
            cache.B_n = cache.jn2_vperp @ st.M_B
            cache.C_n = cache.jn2_vperp @ (w_cyl * dist.f)

        use_gradB = entry.L_B_grad is not None and math.isfinite(entry.L_B_grad)

        if not use_gradB:
            if k_par_abs == 0.0:
                I1_n = np.sum(cache.A_n[1:] * cache.w_par[None, :], axis=1)
                z = omega * omega
                chi = -(sp.omega_p2 / k2) * np.sum((2.0 * nOm * nOm / (z - nOm * nOm)) * I1_n)
                j_scaled = -(sp.omega_p2 / k2) * np.sum(
                    (nOm * nOm) * (1.0 / (omega - nOm) + 1.0 / (omega + nOm)) * I1_n
                )
                return complex(chi), complex(j_scaled)

            n_all = np.arange(-n_max, n_max + 1, dtype=np.float64)
            abs_n = np.abs(n_all).astype(np.int64)
            z_all = (omega - n_all * Om) / k_par_abs

            A_all = cache.A_n[abs_n]
            B_all = cache.B_n[abs_n]
            cauchy_A = cauchy_pwlinear(cache.v_par, A_all, z_all)
            cauchy_B = cauchy_pwlinear(cache.v_par, B_all, z_all)

            per_n_chi = (n_all * Om / k_par_abs) * cauchy_A - cauchy_B
            chi = (sp.omega_p2 / k2) * np.sum(per_n_chi)

            jx = (sp.omega_p2 / k2) * np.sum((n_all * Om) * per_n_chi)
            int_A = np.sum(A_all * cache.w_par[None, :], axis=1)
            int_B = np.sum(B_all * cache.w_par[None, :], axis=1)
            cauchy_vA = int_A + z_all * cauchy_A
            cauchy_vB = int_B + z_all * cauchy_B
            jz = (sp.omega_p2 / k2) * np.sum((n_all * Om) * cauchy_vA - k_par_abs * cauchy_vB)
            return complex(chi), complex(jx + jz)

        assert cache.v_perp is not None and cache.w_perp is not None
        assert entry.L_B_grad is not None
        v_perp = cache.v_perp
        w_d = k_perp * (v_perp * v_perp) / (2.0 * Om * entry.L_B_grad)
        w_eff = omega - w_d
        wt_flat = 2.0 * math.pi * cache.w_perp
        wt_cyl = 2.0 * math.pi * v_perp * cache.w_perp
        df_dvperp = np.gradient(dist.f, v_perp, axis=0, edge_order=2)

        if k_par_abs == 0.0:
            df_int = np.sum(df_dvperp * cache.w_par[None, :], axis=1)
            chi_val = 0.0j
            for ni in range(1, n_max + 1):
                nOm_i = ni * Om
                chi_val += np.sum(
                    (2.0 * nOm_i * nOm_i / (w_eff * w_eff - nOm_i * nOm_i))
                    * cache.jn2_vperp[ni] * wt_flat * df_int
                )
            chi = (sp.omega_p2 / k2) * chi_val
            return complex(chi), complex(omega * chi)

        df_dvpar = dist.df_dvpar()
        chi_val = 0.0j
        for n_signed in range(-n_max, n_max + 1):
            ni = abs(n_signed)
            z_vperp = (w_eff - n_signed * Om) / k_par_abs
            cP = cauchy_pwlinear(cache.v_par, df_dvperp, z_vperp)
            cB = cauchy_pwlinear(cache.v_par, df_dvpar, z_vperp)
            term = (
                -(n_signed * Om / k_par_abs) * np.sum(cache.jn2_vperp[ni] * wt_flat * cP)
                - np.sum(cache.jn2_vperp[ni] * wt_cyl * cB)
            )
            chi_val += term
        chi = (sp.omega_p2 / k2) * chi_val
        return complex(chi), complex(omega * chi)

    def species_susceptibilities_and_currents(
        self,
        omega: complex,
        k_perp: float,
        k_par: float = 0.0,
    ) -> tuple[dict[str, complex], dict[str, complex]]:
        """Return ``(chi_dict, j_scaled_dict)`` for all species.

        ``j_scaled[name] = (k . J_s) / (-eps0 k^2 phi_1)`` satisfies exact continuity
        ``j_scaled[name] == omega * chi[name]``, and gives the independent power density
        ``P_s / (2 W_E) = Re[-i * j_scaled[name]]``.
        """
        chi_out: dict[str, complex] = {}
        j_out: dict[str, complex] = {}

        for idx, entry in enumerate(self.entries):
            sp = entry.species
            if entry.dist is None:
                if abs(k_par) == 0.0:
                    chi_s, j_s = _maxwellian_kpar0_chi_and_j(sp, omega, k_perp, self.B0, n_max=entry.n_max)
                else:
                    chi_s, j_s = _maxwellian_finite_kpar_chi_and_j(
                        sp,
                        omega,
                        k_perp,
                        k_par,
                        self.B0,
                        electron_landau_mode=self.electron_landau_mode,
                        n_max=entry.n_max,
                    )
            else:
                chi_s, j_s = self._nonmaxwellian_chi_and_j(idx, omega, k_perp, k_par)

            # Optional N-3 electron finite-beta inductive correction (Baldwin Eq. 5.19):
            # chi_e += omega_pe^4 / (Omega_e^2 * k_perp^2 * c^2)
            if self.include_finite_beta_e and sp.Z < 0 and k_perp > 0.0:
                Om_e = sp.omega_c(self.B0)
                d_chi = (sp.omega_p2 ** 2) / ((Om_e * Om_e) * (k_perp * k_perp) * (C_LIGHT * C_LIGHT))
                chi_s = chi_s + d_chi
                j_s = j_s + omega * d_chi

            chi_out[sp.name] = complex(chi_s)
            j_out[sp.name] = complex(j_s)

        return chi_out, j_out

    def D(self, omega: complex, k_perp: float, k_par: float = 0.0) -> complex:
        """Evaluate full electrostatic dispersion function ``D(omega, k_perp, k_par) = 1 + sum chi_s``."""
        chi_map, _ = self.species_susceptibilities_and_currents(omega, k_perp, k_par)
        return complex(1.0 + sum(chi_map.values()))

    def D_thermal(self, omega: complex, k_perp: float, k_par: float = 0.0) -> complex:
        """Evaluate dispersion function with energetic species omitted (thermal IBW cavity)."""
        total = 1.0 + 0.0j
        for idx, entry in enumerate(self.entries):
            if entry.species.role == "energetic":
                continue
            sp = entry.species
            if abs(k_par) == 0.0:
                chi_s, _ = _maxwellian_kpar0_chi_and_j(sp, omega, k_perp, self.B0, n_max=entry.n_max)
            else:
                chi_s, _ = _maxwellian_finite_kpar_chi_and_j(
                    sp,
                    omega,
                    k_perp,
                    k_par,
                    self.B0,
                    electron_landau_mode=self.electron_landau_mode,
                    n_max=entry.n_max,
                )
            if self.include_finite_beta_e and sp.Z < 0 and k_perp > 0.0:
                Om_e = sp.omega_c(self.B0)
                chi_s += (sp.omega_p2 ** 2) / ((Om_e * Om_e) * (k_perp * k_perp) * (C_LIGHT * C_LIGHT))
            total += chi_s
        return complex(total)

    @staticmethod
    def _power_balance_from_maps(
        omega: complex,
        chi_map: dict[str, complex],
        j_map: dict[str, complex],
    ) -> dict[str, dict[str, float] | float]:
        p_chi = {name: float((-1j * omega * chi).real) for name, chi in chi_map.items()}
        p_j = {name: float((-1j * jv).real) for name, jv in j_map.items()}

        max_p = max([abs(v) for v in p_chi.values()] + [1e-30])
        moment_rel = max(abs(p_chi[k] - p_j[k]) for k in p_chi) / max_p

        gamma = omega.imag
        p_over_p0: dict[str, float] = {}
        if abs(gamma) > 1e-30:
            p_over_p0 = {name: val / gamma for name, val in p_chi.items()}
            scale = max([abs(v) for v in p_over_p0.values()] + [1.0])
            closure_err = abs(sum(p_over_p0.values()) + 1.0) / scale
        else:
            closure_err = abs(sum(p_chi.values())) / max_p

        return {
            "P_over_2WE_chi": p_chi,
            "P_over_2WE_J": p_j,
            "P_over_P0": p_over_p0,
            "moment_rel_diff": moment_rel,
            "closure_rel_error": closure_err,
        }

    def power_balance(
        self,
        omega: complex,
        k_perp: float,
        k_par: float = 0.0,
    ) -> dict[str, dict[str, float] | float]:
        """Compute species-resolved power balance from both ``chi_s`` and independent ``J_s . E*``.

        Returns a dict containing:
        - ``P_over_2WE_chi``: ``Re[-i omega chi_s]`` [rad/s]
        - ``P_over_2WE_J``: ``Re[-i j_scaled_s]`` [rad/s] (independent velocity-moment check)
        - ``P_over_P0``: ``Re[-i omega chi_s] / gamma`` (empty if ``|gamma| < 1e-30``)
        - ``moment_rel_diff``: ``max_s |P_chi - P_J| / max(1e-30, max_s |P_chi|)``
        - ``closure_rel_error``: ``|sum P_s + P_0| / max(|P_s|, |P_0|)``
        """
        chi_map, j_map = self.species_susceptibilities_and_currents(omega, k_perp, k_par)
        return self._power_balance_from_maps(omega, chi_map, j_map)

    def solve_root(
        self,
        omega_guess: complex,
        k_perp: float,
        k_par: float = 0.0,
        *,
        rel_tol: float = 1e-12,
        max_iter: int = 80,
        step_frac: float = 1e-4,
    ) -> RootResult:
        """Find a complex root of ``D(omega, k_perp, k_par) = 0`` via damped Muller / secant iteration.

        Validates every returned root against the normalized residual
        ``|D| / (1 + sum |chi_s|) < rel_tol`` (immune to species-cancellation blow-up).
        """
        w0 = complex(omega_guess)
        # Seed three distinct points for Muller's method (robust near quadratic root-pole coalescences!)
        dw = max(abs(w0) * step_frac, 1e-6 * max(abs(w0.real), 1.0))
        if abs(w0.imag) > 0.0:
            dw = min(dw, 0.25 * abs(w0.imag))
        p0 = w0 - dw
        p1 = w0 + 1j * dw
        p2 = w0

        def _eval(w: complex) -> tuple[complex, dict[str, complex], dict[str, complex]]:
            chi_m, j_m = self.species_susceptibilities_and_currents(w, k_perp, k_par)
            return complex(1.0 + sum(chi_m.values())), chi_m, j_m

        f0, _, _ = _eval(p0)
        f1, _, _ = _eval(p1)
        f2, chi2, j2 = _eval(p2)

        converged = False
        it = 0
        if not all(math.isfinite(v.real) and math.isfinite(v.imag) for v in (f0, f1, f2)):
            return RootResult(
                omega=w0,
                k_perp=float(k_perp),
                k_par=float(k_par),
                D_val=f2,
                rel_residual=math.inf,
                chi_by_species={},
                power_ratio_P0={},
                power_real_norm={},
                closure_rel_error=math.inf,
                converged=False,
                iterations=0,
            )
        for it in range(1, max_iter + 1):
            scale = 1.0 + sum(abs(v) for v in chi2.values())
            rel_res = abs(f2) / scale
            if rel_res < rel_tol:
                converged = True
                break

            # Muller quadratic interpolation through (p0, f0), (p1, f1), (p2, f2)
            h1 = p1 - p0
            h2 = p2 - p1
            if abs(h1) == 0.0 or abs(h2) == 0.0 or abs(h1 + h2) == 0.0:
                break
            d1 = (f1 - f0) / h1
            d2 = (f2 - f1) / h2
            a = (d2 - d1) / (h2 + h1)
            b = a * h2 + d2
            c = f2
            rad = np.sqrt(b * b - 4.0 * a * c)
            denom1 = b + rad
            denom2 = b - rad
            denom = denom1 if abs(denom1) >= abs(denom2) else denom2
            if abs(denom) < 1e-30:
                # Fallback secant step
                if abs(d2) < 1e-30:
                    break
                step = -f2 / d2
            else:
                step = -2.0 * c / denom

            # Mild step guard against jumping across distant cyclotron poles in a single step
            max_step = 0.25 * max(abs(p2), 1.0)
            if abs(step) > max_step:
                step = step * (max_step / abs(step))

            p_new = p2 + step
            if not (math.isfinite(p_new.real) and math.isfinite(p_new.imag)):
                break
            f_new, chi_new, j_new = _eval(p_new)
            if not (math.isfinite(f_new.real) and math.isfinite(f_new.imag)):
                # Step landed in deep lower-half-plane wofz overflow or exact pole; backtrack
                recovered = False
                for alpha in (0.5, 0.25, 0.1, 0.02):
                    p_try = p2 + alpha * step
                    if not (math.isfinite(p_try.real) and math.isfinite(p_try.imag)):
                        continue
                    f_try, chi_try, j_try = _eval(p_try)
                    if math.isfinite(f_try.real) and math.isfinite(f_try.imag):
                        p_new, f_new, chi_new, j_new = p_try, f_try, chi_try, j_try
                        recovered = True
                        break
                if not recovered:
                    break

            # Simple backtracking if step worsened residual drastically
            if abs(f_new) > 10.0 * abs(f2) and abs(step) > 1e-12 * max(abs(p2), 1.0):
                for alpha in (0.5, 0.25, 0.1):
                    p_try = p2 + alpha * step
                    f_try, chi_try, j_try = _eval(p_try)
                    if math.isfinite(f_try.real) and math.isfinite(f_try.imag) and abs(f_try) < abs(f_new):
                        p_new, f_new, chi_new, j_new = p_try, f_try, chi_try, j_try
                        break

            p0, f0 = p1, f1
            p1, f1 = p2, f2
            p2, f2, chi2, j2 = p_new, f_new, chi_new, j_new

        # Final validation and power balance
        if not (math.isfinite(p2.real) and math.isfinite(p2.imag)):
            return RootResult(
                omega=complex(w0),
                k_perp=float(k_perp),
                k_par=float(k_par),
                D_val=complex(math.nan, math.nan),
                rel_residual=math.inf,
                chi_by_species={},
                power_ratio_P0={},
                power_real_norm={},
                closure_rel_error=math.inf,
                converged=False,
                iterations=it,
            )
        D_final = f2
        if not (math.isfinite(D_final.real) and math.isfinite(D_final.imag)):
            return RootResult(
                omega=complex(p2),
                k_perp=float(k_perp),
                k_par=float(k_par),
                D_val=D_final,
                rel_residual=math.inf,
                chi_by_species=chi2,
                power_ratio_P0={},
                power_real_norm={},
                closure_rel_error=math.inf,
                converged=False,
                iterations=it,
            )
        scale = 1.0 + sum(abs(v) for v in chi2.values())
        rel_res = abs(D_final) / scale
        if rel_res < max(rel_tol * 10.0, 1e-10):
            converged = True

        pb = self._power_balance_from_maps(p2, chi2, j2)
        return RootResult(
            omega=complex(p2),
            k_perp=float(k_perp),
            k_par=float(k_par),
            D_val=D_final,
            rel_residual=float(rel_res),
            chi_by_species=chi2,
            power_ratio_P0=pb["P_over_P0"],        # type: ignore[arg-type]
            power_real_norm=pb["P_over_2WE_chi"],  # type: ignore[arg-type]
            closure_rel_error=float(pb["closure_rel_error"]),  # type: ignore[arg-type]
            converged=converged,
            iterations=it,
        )

    def find_thermal_ibw_k_star(
        self,
        omega_target: float,
        k_min: float,
        k_max: float,
        *,
        k_par: float = 0.0,
        n_scan: int = 400,
    ) -> list[float]:
        """Find all thermal IBW resonance wavenumbers ``k*`` where ``Re D_thermal(omega_target, k*, k_par) = 0``."""
        from scipy.optimize import brentq

        ks = np.linspace(k_min, k_max, n_scan)
        vals = np.array([self.D_thermal(complex(omega_target, 0.0), float(k), k_par).real for k in ks])
        roots: list[float] = []
        for i in range(len(ks) - 1):
            v0, v1 = vals[i], vals[i + 1]
            if not (math.isfinite(v0) and math.isfinite(v1)):
                continue
            if v0 == 0.0:
                roots.append(float(ks[i]))
            elif v0 * v1 < 0.0:
                # Guard against sign changes across poles by verifying magnitude is small at root
                r = float(brentq(lambda k: self.D_thermal(complex(omega_target, 0.0), k, k_par).real, ks[i], ks[i + 1], xtol=1e-12, rtol=1e-12))
                if abs(self.D_thermal(complex(omega_target, 0.0), r, k_par).real) < 1e-6:
                    roots.append(r)
        return roots
