"""Stage 2A: Full 3x3 hot-plasma electromagnetic kinetic dispersion tensor (Stix Ch. 10 / Swanson Ch. 4).

Solves ``det M(omega, k_perp, k_par) = 0`` where:
    ``M = K + N N^T - N^2 I``,   ``K = I + sum_s Q_s``,   ``N = k c / omega = (N_perp, 0, N_par)``.

Supports in exact FP64:
- Isotropic Maxwellian species (all 9 tensor components, cancellation-free small-``k_par``
  formulation, relativistic superluminal electron Landau cutoff / 1D Maxwell-Juttner ``Q_zz``).
- Non-Maxwellian gyrotropic energetic species (``ColdRingDistribution``, ``SeparableGaussianRing``,
  and general 2D ``GyrotropicGrid`` from ``falpha_semi.py``) with full 3x3 ``V_n V_n^dagger``
  tensor coupling and exact ``Q_zz`` cancellation of the ``1/v_perp`` singularity.
- Exact electromagnetic polarization eigenvector ``e_hat`` (via SVD nullspace of ``M``),
  magnetic-to-electric energy ratio ``W_B / W_E = (c^2 / |omega|^2) |k x e_hat|^2``,
  and exact electromagnetic Poynting energy balance:
      ``sum_s P_s + 2 gamma (W_E + W_B) = 0``,
      ``P_s / (2 W_E) = Re[-i omega (e_hat^dagger . Q_s . e_hat)]``.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import math
from typing import Literal, Sequence
import numpy as np

from .disp_es import DispersionSpecies, ElectronLandauMode
from .dist import ColdRingDistribution, GyrotropicGrid, SeparableGaussianRing
from .species import C_LIGHT, E_CHARGE, Species
from .specfun import (
    _one_plus_zeta_Z_asymp_array,
    auto_max_harmonic_gamma,
    bessel_jn_table,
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


@dataclass
class EMRootResult:
    """Validated root of ``det M(omega, k_perp, k_par) = 0`` with polarization & EM power balance."""

    omega: complex
    k_perp: float
    k_par: float
    min_singular_ratio: float          # sigma_min(M) / sigma_max(M) (scale-invariant residual!)
    e_hat: np.ndarray                  # unit complex polarization vector (E_x, E_y, E_z)
    WB_over_WE: float                  # magnetic-to-electric field energy ratio
    longitudinal_frac: float           # |k_hat . e_hat|^2 (1 = purely electrostatic, 0 = transverse)
    power_ratio_P0_em: dict[str, float]  # P_s / (2 gamma (W_E + W_B))
    shares_Lalpha: dict[str, float]      # P_s / (-P_alpha) for each species + field
    closure_rel_error: float           # |sum P_s + 2 gamma (W_E + W_B)| / max |P_s|
    converged: bool
    iterations: int


def _gamma_and_prime_table(n_max: int, b: float) -> tuple[np.ndarray, np.ndarray]:
    """Return ``(Gamma_n(b), Gamma_n'(b))`` for ``n = 0..n_max`` using ``Gamma_n' = 0.5*(Gamma_{n-1}+Gamma_{n+1}) - Gamma_n``."""
    g_ext = gamma_n_table(n_max + 1, b)  # 0 .. n_max + 1
    gam = g_ext[:-1]
    gp = np.empty_like(gam)
    gp[0] = g_ext[1] - g_ext[0]  # Gamma_{-1} = Gamma_1 -> 0.5*(2 Gamma_1) - Gamma_0 = Gamma_1 - Gamma_0
    if n_max >= 1:
        gp[1:] = 0.5 * (g_ext[:-2] + g_ext[2:]) - g_ext[1:-1]
    return gam, gp


def _bessel_j_jp_jpp_njlam_range(
    n_max: int, lam: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return ``(J_n, J_n', J_n'', n*J_n/lam)`` for ``n = 0..n_max`` with exact ``lam = 0`` limit."""
    lam = np.asarray(lam, dtype=np.float64)
    j_all = bessel_jn_table(n_max + 2, lam)
    jn = j_all[:-2]  # 0..n_max
    jp = np.empty_like(jn)
    jp[0] = -j_all[1]
    if n_max >= 1:
        jp[1:] = 0.5 * (j_all[:-3] - j_all[2:-1])
    # Exact Bessel recurrence: n * J_n(lam) / lam = 0.5 * (J_{n-1}(lam) + J_{n+1}(lam)) for n >= 1!
    nj_over_lam = np.zeros_like(jn)
    if n_max >= 1:
        nj_over_lam[1:] = 0.5 * (j_all[:-3] + j_all[2:-1])
    # J_n'' = 0.25 * (J_{n-2} - 2 J_n + J_{n+2}), with J_{-1} = -J_1, J_{-2} = +J_2
    jpp = np.empty_like(jn)
    jpp[0] = 0.5 * (j_all[2] - j_all[0])  # J_0'' = -J_1' = 0.5*(J_2 - J_0)
    if n_max >= 1:
        jpp[1] = 0.25 * (-j_all[1] - 2.0 * j_all[1] + j_all[3])
    if n_max >= 2:
        jpp[2:] = 0.25 * (j_all[:-4] - 2.0 * j_all[2:-2] + j_all[4:])
    return jn, jp, jpp, nj_over_lam


@dataclass(frozen=True)
class _MaxwellianHarmonicTable:
    """Precomputed ``omega``- and ``k_par``-independent harmonic tables for ``(b, Om_abs, n_hi)``."""

    n_hi: int
    gam0: float
    gam1: np.ndarray
    gp0: float
    gp1: np.ndarray
    nOm: np.ndarray
    nOm2: np.ndarray
    signed_nOm: np.ndarray
    n2_gam_over_b: np.ndarray
    neg2b_gp0: float
    neg2b_gp1: np.ndarray
    W_even_Z: np.ndarray
    n_gp1: np.ndarray
    sqrt2_n_gam_over_sqrtb: np.ndarray
    sqrt2b: float


@dataclass(frozen=True)
class _MaxwellianSpeciesCache:
    """Precomputed ``omega``- and ``k_par``-independent constants per ``(species, k_perp, B0, n_max)``."""

    Om_abs: float
    eps_s: float
    wp2: float
    v_th: float
    b: float
    is_electron: bool
    is_cold: bool
    n_base: int
    theta_key: float
    tab_default: _MaxwellianHarmonicTable | None


_MAXW_HARM_CACHE: dict[tuple[float, float, int], _MaxwellianHarmonicTable] = {}
_MAXW_SPECIES_CACHE: dict[tuple[Species, float, float, int | None], _MaxwellianSpeciesCache] = {}


def _get_maxwellian_harmonic_table(b: float, Om_abs: float, n_hi: int) -> _MaxwellianHarmonicTable:
    key = (b, Om_abs, n_hi)
    tab = _MAXW_HARM_CACHE.get(key)
    if tab is not None:
        return tab

    gam, gp = _gamma_and_prime_table(n_hi, b)
    gam0 = float(gam[0])
    gam1 = np.ascontiguousarray(gam[1:])
    gp0 = float(gp[0])
    gp1 = np.ascontiguousarray(gp[1:])
    n = np.arange(1, n_hi + 1, dtype=np.float64)
    nOm = n * Om_abs
    nOm2 = nOm * nOm
    signed_nOm = np.empty(2 * n_hi + 1, dtype=np.float64)
    signed_nOm[0] = 0.0
    signed_nOm[1 : n_hi + 1] = -nOm
    signed_nOm[n_hi + 1 :] = nOm

    if b < 1e-12:
        n2_gam_over_b = np.zeros(n_hi, dtype=np.float64)
        if n_hi >= 1:
            n2_gam_over_b[0] = 0.5
        sqrt2_n_gam_over_sqrtb = np.zeros(n_hi, dtype=np.float64)
    else:
        n2_gam_over_b = (n * n) * gam1 / b
        sqrt2_n_gam_over_sqrtb = (math.sqrt(2.0) * n / math.sqrt(b)) * gam1

    neg2b_gp0 = -2.0 * b * gp0
    neg2b_gp1 = (-2.0 * b) * gp1
    W_even_Z = np.ascontiguousarray(np.vstack((n2_gam_over_b, neg2b_gp1)))
    n_gp1 = n * gp1
    sqrt2b = math.sqrt(2.0 * b)

    tab = _MaxwellianHarmonicTable(
        n_hi=n_hi,
        gam0=gam0,
        gam1=gam1,
        gp0=gp0,
        gp1=gp1,
        nOm=nOm,
        nOm2=nOm2,
        signed_nOm=signed_nOm,
        n2_gam_over_b=n2_gam_over_b,
        neg2b_gp0=neg2b_gp0,
        neg2b_gp1=neg2b_gp1,
        W_even_Z=W_even_Z,
        n_gp1=n_gp1,
        sqrt2_n_gam_over_sqrtb=sqrt2_n_gam_over_sqrtb,
        sqrt2b=sqrt2b,
    )
    if len(_MAXW_HARM_CACHE) > 2048:
        _MAXW_HARM_CACHE.clear()
    _MAXW_HARM_CACHE[key] = tab
    return tab


def _get_maxwellian_species_cache(
    sp: Species,
    k_perp: float,
    B0: float,
    n_max: int | None,
) -> _MaxwellianSpeciesCache:
    key = (sp, k_perp, B0, n_max)
    entry = _MAXW_SPECIES_CACHE.get(key)
    if entry is not None:
        return entry

    Om_abs = sp.omega_c(B0, signed=False)
    eps_s = 1.0 if sp.Z > 0 else -1.0
    wp2 = sp.omega_p2
    is_cold = sp.role == "cold_electron" or sp.T_eV <= 0.0
    is_electron = sp.Z < 0
    if is_cold:
        entry = _MaxwellianSpeciesCache(
            Om_abs=Om_abs,
            eps_s=eps_s,
            wp2=wp2,
            v_th=0.0,
            b=0.0,
            is_electron=is_electron,
            is_cold=True,
            n_base=0,
            theta_key=0.0,
            tab_default=None,
        )
    else:
        v_th = sp.v_th
        b = sp.b_param(k_perp, B0)
        n_base = n_max if n_max is not None else auto_max_harmonic_gamma(b)
        theta_key = round((sp.T_eV * E_CHARGE) / (sp.mass * C_LIGHT * C_LIGHT), 12) if is_electron else 0.0
        n_default = n_base if sp.Z > 0 else max(n_base, 4)
        tab_default = _get_maxwellian_harmonic_table(b, Om_abs, n_default)
        entry = _MaxwellianSpeciesCache(
            Om_abs=Om_abs,
            eps_s=eps_s,
            wp2=wp2,
            v_th=v_th,
            b=b,
            is_electron=is_electron,
            is_cold=False,
            n_base=n_base,
            theta_key=theta_key,
            tab_default=tab_default,
        )
    if len(_MAXW_SPECIES_CACHE) > 2048:
        _MAXW_SPECIES_CACHE.clear()
    _MAXW_SPECIES_CACHE[key] = entry
    return entry


def _maxwellian_Q_tensor(
    sp: Species,
    omega: complex,
    k_perp: float,
    k_par: float,
    B0: float,
    *,
    electron_landau_mode: ElectronLandauMode = "cutoff_c",
    n_max: int | None = None,
) -> np.ndarray:
    """Exact 3x3 susceptibility tensor ``Q_s`` for an isotropic Maxwellian (or cold electron) species."""
    omega = complex(omega)
    k_perp_f = float(k_perp)
    k_par_f = float(k_par)
    B0_f = float(B0)

    mc = _get_maxwellian_species_cache(sp, k_perp_f, B0_f, n_max)
    Om_abs = mc.Om_abs
    eps_s = mc.eps_s
    wp2 = mc.wp2
    w2 = omega * omega

    if mc.is_cold:
        denom = w2 - Om_abs * Om_abs
        q_xx = -wp2 / denom
        q_xy = -1j * ((eps_s * Om_abs) / omega) * (wp2 / denom)
        Q = np.zeros((3, 3), dtype=np.complex128)
        Q[0, 0] = q_xx
        Q[1, 1] = q_xx
        Q[0, 1] = q_xy
        Q[1, 0] = -q_xy
        Q[2, 2] = -wp2 / w2
        return Q

    b = mc.b
    k_par_abs = abs(k_par_f)
    s_par = 1.0 if k_par_f >= 0.0 else -1.0

    # --- Strictly perpendicular limit (k_par == 0) ---
    if k_par_abs == 0.0:
        if b < 1e-12:
            denom = w2 - Om_abs * Om_abs
            q_xx = -wp2 / denom
            q_xy = -1j * ((eps_s * Om_abs) / omega) * (wp2 / denom)
            Q = np.zeros((3, 3), dtype=np.complex128)
            Q[0, 0] = q_xx
            Q[1, 1] = q_xx
            Q[0, 1] = q_xy
            Q[1, 0] = -q_xy
            Q[2, 2] = -wp2 / w2
            return Q

        n_hi = mc.n_base
        tab = mc.tab_default if (mc.tab_default is not None and mc.tab_default.n_hi == n_hi) else _get_maxwellian_harmonic_table(b, Om_abs, n_hi)
        inv_d = 1.0 / (w2 - tab.nOm2)
        even_pair = (-2.0 * w2) * inv_d
        odd_pair = (-2.0 * omega) * tab.nOm * inv_d

        pref = wp2 / w2
        xx_sum, yy_sum = tab.W_even_Z @ even_pair
        q_xx = pref * xx_sum
        q_yy = q_xx + pref * (-tab.neg2b_gp0 + yy_sum)
        q_xy = 1j * eps_s * pref * np.dot(tab.n_gp1, odd_pair)
        rel_n0_fac = 1.0
        if mc.is_electron and electron_landau_mode != "nonrel":
            _, _, rel_n0_fac = juttner_1d_superluminal_weights(mc.theta_key, C_LIGHT, 96)
        q_zz = pref * (-rel_n0_fac * tab.gam0 + np.dot(tab.gam1, even_pair))

        Q = np.zeros((3, 3), dtype=np.complex128)
        Q[0, 0] = q_xx
        Q[1, 1] = q_yy
        Q[0, 1] = q_xy
        Q[1, 0] = -q_xy
        Q[2, 2] = q_zz
        return Q

    # --- Finite k_par != 0 ---
    if not mc.is_electron:
        n_res = int(math.ceil(abs(omega.real) / Om_abs)) + 6
        n_hi = mc.n_base if mc.n_base >= n_res else n_res
    else:
        n_hi = mc.n_base if mc.n_base >= 4 else 4

    tab = mc.tab_default if (mc.tab_default is not None and mc.tab_default.n_hi == n_hi) else _get_maxwellian_harmonic_table(b, Om_abs, n_hi)

    kv = k_par_abs * mc.v_th
    inv_kv = 1.0 / kv
    half_kv = 0.5 * kv

    d_all = omega + tab.signed_nOm
    zeta_all = d_all * inv_kv

    all_asymp = False
    no_near = False
    if math.isfinite(omega.real) and math.isfinite(omega.imag):
        k_c = round(-omega.real / Om_abs)
        if k_c < -n_hi:
            k_c = -n_hi
        elif k_c > n_hi:
            k_c = n_hi
        re_min = abs(omega.real + k_c * Om_abs)
        d_min = math.hypot(re_min, omega.imag)
        if d_min * inv_kv > 26.0001 and (
            omega.imag >= 0.0 or (re_min * re_min - omega.imag * omega.imag) * (inv_kv * inv_kv) > 60.001
        ):
            all_asymp = True
            no_near = True
        elif d_min > 0.5001 * kv:
            no_near = True

    opz_all = _one_plus_zeta_Z_asymp_array(zeta_all) if all_asymp else one_plus_zeta_Z(zeta_all)

    zeta_0 = complex(zeta_all[0])
    opz_0 = complex(opz_all[0])
    d_pm = d_all[1:]
    zeta_pm = zeta_all[1:]
    opz_pm = opz_all[1:]
    opz_p = opz_pm[:n_hi]
    opz_m = opz_pm[n_hi:]
    zeta_p = zeta_pm[:n_hi]
    zeta_m = zeta_pm[n_hi:]

    # Cancellation-free zeta_0 * Z(zeta_n):
    #   zeta_0 * Z(zeta_n) = (omega / (omega - n Om)) * (opz_n - 1) away from pole!
    if no_near:
        z0Z0 = opz_0 - 1.0
        z0Z_pm = (omega / d_pm) * (opz_pm - 1.0)
    else:
        z0Z0 = (zeta_0 * plasma_Z(zeta_0)) if abs(omega) < half_kv else (opz_0 - 1.0)
        near_pm = np.abs(d_pm) < half_kv
        if not near_pm.any():
            z0Z_pm = (omega / d_pm) * (opz_pm - 1.0)
        else:
            z0Z_pm = np.empty(2 * n_hi, dtype=np.complex128)
            far_pm = ~near_pm
            if far_pm.any():
                z0Z_pm[far_pm] = (omega / d_pm[far_pm]) * (opz_pm[far_pm] - 1.0)
            z0Z_pm[near_pm] = zeta_0 * plasma_Z(zeta_pm[near_pm])
    z0Zp = z0Z_pm[:n_hi]
    z0Zm = z0Z_pm[n_hi:]

    # Handle relativistic superluminal electron cutoff on n = 0 (Landau) term
    v_phase_re = abs(omega.real) / k_par_abs
    use_rel_e0 = mc.is_electron and (
        (electron_landau_mode == "cutoff_c" and v_phase_re >= C_LIGHT)
        or electron_landau_mode == "juttner_1d"
    )

    pref = wp2 / w2
    sum_even_Z = z0Zp + z0Zm
    sum_odd_Z = z0Zp - z0Zm

    xx_sum, yy_sum = tab.W_even_Z @ sum_even_Z
    q_xx = pref * xx_sum

    z0Z0_yy = z0Z0
    opz_0_yz = opz_0
    if use_rel_e0:
        if v_phase_re >= C_LIGHT and abs(zeta_0) <= 26.0:
            inv2 = 1.0 / (zeta_0 * zeta_0)
            asymp_0 = -0.5 * inv2 * (1.0 + 1.5 * inv2 * (1.0 + 2.5 * inv2))
            z0Z0_yy = -1.0 + asymp_0
            opz_0_yz = asymp_0
        elif electron_landau_mode == "juttner_1d" and v_phase_re < C_LIGHT:
            theta_key = mc.theta_key
            b_ph = min(0.9995, v_phase_re / C_LIGHT)
            sqrt_1mb2 = math.sqrt(1.0 - b_ph * b_ph)
            g_ph = 1.0 / sqrt_1mb2
            gm1_ph = (b_ph * b_ph) / (sqrt_1mb2 * (1.0 + sqrt_1mb2))
            ratio_j = math.exp(max(-700.0, -gm1_ph / theta_key + 0.5 * (b_ph * b_ph) / theta_key)) * (g_ph ** 3)
            ratio_j = min(1.0, max(0.0, ratio_j))
            z0Z0_yy = complex(z0Z0.real, z0Z0.imag * ratio_j)
            opz_0_yz = complex(opz_0.real, opz_0.imag * ratio_j)
    q_yy = q_xx + pref * (tab.neg2b_gp0 * z0Z0_yy + yy_sum)

    q_xy = 1j * eps_s * pref * np.dot(tab.n_gp1, sum_odd_Z)
    q_xz = s_par * pref * zeta_0 * np.dot(tab.sqrt2_n_gam_over_sqrtb, opz_p - opz_m)
    q_yz = (
        -1j * eps_s * s_par * pref * zeta_0 * tab.sqrt2b
        * (tab.gp0 * opz_0_yz + np.dot(tab.gp1, opz_p + opz_m))
    )

    if use_rel_e0:
        if v_phase_re >= C_LIGHT or (electron_landau_mode == "juttner_1d" and abs(omega.imag) > 0.05 * k_par_abs * C_LIGHT):
            beta_c, wf_inv_gamma3, _ = juttner_1d_superluminal_weights(mc.theta_key, C_LIGHT, 96)
            denom = omega - k_par_abs * beta_c
            q_zz_0 = -wp2 * tab.gam0 * np.dot(wf_inv_gamma3, 1.0 / (denom * denom))
        else:
            v_g, df_du, _ = juttner_1d_subluminal_grid(mc.theta_key, C_LIGHT)
            c_int = cauchy_pwlinear(v_g, df_du, omega / k_par_abs)
            q_zz_0 = -(wp2 / (k_par_abs * k_par_abs)) * tab.gam0 * c_int
    else:
        q_zz_0 = pref * 2.0 * (zeta_0 * zeta_0) * tab.gam0 * opz_0

    q_zz_harm = pref * 2.0 * zeta_0 * np.dot(tab.gam1, zeta_p * opz_p + zeta_m * opz_m)
    q_zz = q_zz_0 + q_zz_harm

    Q = np.empty((3, 3), dtype=np.complex128)
    Q[0, 0] = q_xx
    Q[1, 1] = q_yy
    Q[0, 1] = q_xy
    Q[1, 0] = -q_xy
    Q[0, 2] = q_xz
    Q[2, 0] = q_xz
    Q[1, 2] = q_yz
    Q[2, 1] = -q_yz
    Q[2, 2] = q_zz
    return Q


def _choose_em_ring_n_max(lam_max: float, omega_over_Om: float = 20.0, min_n: int = 24) -> int:
    base = max(min_n, int(math.ceil(abs(omega_over_Om) + 15.0)))
    return max(base, int(math.ceil(lam_max + 8.0 * (max(lam_max, 1.0) ** (1.0 / 3.0)) + 16)))


# GyrotropicGrid moment kernel: harmonic poles with |z_n| >= _GYRO_NEAR_RATIO * v_max use the far-pole
# moment series with _GYRO_K_TERMS terms (truncation (1/3)^36 = 7e-18 relative); closer poles use the
# exact log kernel.  Moments up to r = _GYRO_R_MAX are needed (m = 2 plus K - 1).
_GYRO_NEAR_RATIO: float = 3.0
_GYRO_K_TERMS: int = 36
_GYRO_R_MAX: int = _GYRO_K_TERMS + 1
# (kernel a, type t (0: df/dv_perp array, 1: df/dv_par array), moment order m) of the 12 Cauchy moments
_GYRO_COMBOS: tuple[tuple[int, int, int], ...] = (
    (0, 0, 0), (0, 1, 0),      # xx
    (1, 0, 0), (1, 1, 0),      # yy
    (2, 0, 0), (2, 1, 0),      # xy
    (3, 0, 1), (3, 1, 1),      # xz
    (4, 0, 1), (4, 1, 1),      # yz
    (5, 0, 2), (5, 1, 1),      # zz
)
_GYRO_ORIENT_SIGN = np.array([1.0, -1.0]).reshape(1, 2, 1, 1)


@dataclass
class _GyroStatic:
    """``omega``- and ``k``-independent data of one ``GyrotropicGrid`` species."""

    v_scale: float            # max |v_par| on the grid (moment normalization)
    v_par: np.ndarray
    v_par_rev: np.ndarray     # -v_par[::-1], the grid seen by the k_par < 0 reflection
    M_df: np.ndarray          # (2, N_perp, N_par): 2 pi w_perp df/dv_perp, 2 pi v_perp w_perp df/dv_par
    D: np.ndarray             # (2, N_perp, R + 1): exact piecewise-linear v_par moments of M_df


@dataclass
class _PreparedEMRingCache:
    """Cached per-``k_perp`` Bessel evaluations for fast 3x3 EM susceptibility of non-Maxwellian species."""

    k_perp: float
    n_max: int
    # SeparableGaussianRing (exact analytic df_perp / dv_perp!)
    v_perp: np.ndarray | None = None
    w_perp: np.ndarray | None = None
    f_perp: np.ndarray | None = None
    df_perp_dv: np.ndarray | None = None
    jn: np.ndarray | None = None      # (n_max + 1, N_perp)
    jp: np.ndarray | None = None      # (n_max + 1, N_perp)
    # Pre-contracted v_perp integrals for SeparableGaussianRing:
    # For each tensor element, separates U = (omega - k_par v_par) (1/v_perp) df_perp/dv_perp * f_par + k_par f_perp * df_par/dv_par!
    # Wait: even simpler! In SeparableGaussianRing:
    #   P0_{ij}[n] = int 2 pi v_perp dv_perp (1/v_perp)(df_perp/dv_perp) * pi_{ij,n}(v_perp)
    #   R0_{ij}[n] = int 2 pi v_perp dv_perp f_perp * pi_{ij,n}(v_perp)
    # where pi_xx = (n Om / k_perp)^2 J_n^2, pi_yy = v_perp^2 J_n'^2, pi_xy = +i eps_s (n Om / k_perp) v_perp J_n J_n',
    #       pi_xz_base = (n Om / k_perp) J_n^2 (times v_par), pi_yz_base = -i eps_s v_perp J_n' J_n (times v_par),
    #       pi_zz_base = J_n^2 (times v_par^2).
    # Precomputing these 1D arrays (length n_max + 1) ONCE per k_perp makes every omega evaluation ~20 microseconds!!
    P_xx: np.ndarray | None = None
    R_xx: np.ndarray | None = None
    P_yy: np.ndarray | None = None
    R_yy: np.ndarray | None = None
    P_xy: np.ndarray | None = None
    R_xy: np.ndarray | None = None
    P_xz: np.ndarray | None = None
    R_xz: np.ndarray | None = None
    P_yz: np.ndarray | None = None
    R_yz: np.ndarray | None = None
    P_zz: np.ndarray | None = None
    R_zz: np.ndarray | None = None
    # For ColdRingDistribution:
    lam_h: float = 0.0
    jn_ring: np.ndarray | None = None
    jp_ring: np.ndarray | None = None
    jpp_ring: np.ndarray | None = None
    nj_over_lam_ring: np.ndarray | None = None
    # For GyrotropicGrid (pre-contracted over v_perp into (n_max+1, N_par) arrays!):
    v_par: np.ndarray | None = None
    w_par: np.ndarray | None = None
    G_xx_dfp: np.ndarray | None = None
    G_xx_dfz: np.ndarray | None = None
    G_yy_dfp: np.ndarray | None = None
    G_yy_dfz: np.ndarray | None = None
    G_xy_dfp: np.ndarray | None = None
    G_xy_dfz: np.ndarray | None = None
    G_xz_dfp: np.ndarray | None = None
    G_xz_dfz: np.ndarray | None = None
    G_yz_dfp: np.ndarray | None = None
    G_yz_dfz: np.ndarray | None = None
    G_zz_dfp: np.ndarray | None = None
    G_zz_dfz: np.ndarray | None = None
    # GyrotropicGrid moment kernel (the G_* arrays above are filled lazily, legacy oracle only):
    kern: np.ndarray | None = None            # (6, n_max + 1, N_perp) Bessel kernels (xx, yy, xy, xz, yz, zz)
    mom: np.ndarray | None = None             # (6, 2, n_max + 1, R + 1) dimensionless v_par moments
    n_all: np.ndarray | None = None           # harmonics -n_max .. n_max
    abs_n: np.ndarray | None = None
    sgn_n: np.ndarray | None = None
    gyro_T: dict = field(default_factory=dict)   # k_par sign -> (T, A0, A1, Z0), see _gyro_oriented
    gyro_rows: np.ndarray | None = None       # (6, 2, n_max + 1, N_par), rows filled on demand
    gyro_rows_have: np.ndarray | None = None


class ElectromagneticDispersion:
    """Full 3x3 hot-plasma electromagnetic kinetic dispersion solver."""

    def __init__(
        self,
        species: Sequence[DispersionSpecies | Species],
        B0: float,
        *,
        electron_landau_mode: ElectronLandauMode = "cutoff_c",
    ) -> None:
        self.B0 = float(B0)
        self.electron_landau_mode: ElectronLandauMode = electron_landau_mode
        self.entries: list[DispersionSpecies] = [
            e if isinstance(e, DispersionSpecies) else DispersionSpecies(species=e)
            for e in species
        ]
        self._cache: dict[tuple[int, float], _PreparedEMRingCache] = {}
        self._gyro_static: dict[int, _GyroStatic] = {}
        self._entry_seen: dict[int, tuple[object, object, object]] = {}
        # "moments": fast exact kernel (default). "legacy": the original 12-Cauchy-call kernel (test oracle).
        self.gyro_kernel: Literal["moments", "legacy"] = "moments"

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

    def _get_em_ring_cache(self, idx: int, k_perp: float) -> _PreparedEMRingCache:
        self._drop_stale_caches(idx)
        key = (idx, float(k_perp))
        if key in self._cache:
            return self._cache[key]

        entry = self.entries[idx]
        sp = entry.species
        dist = entry.dist
        Om = sp.omega_c(self.B0, signed=False)

        if isinstance(dist, ColdRingDistribution):
            lam_h = k_perp * dist.v_h0 / Om
            n_max = entry.n_max if entry.n_max is not None else _choose_em_ring_n_max(lam_h)
            jn, jp, jpp, nj_lam = _bessel_j_jp_jpp_njlam_range(n_max, np.array([lam_h], dtype=np.float64))
            cache = _PreparedEMRingCache(
                k_perp=k_perp,
                n_max=n_max,
                lam_h=lam_h,
                jn_ring=jn[:, 0],
                jp_ring=jp[:, 0],
                jpp_ring=jpp[:, 0],
                nj_over_lam_ring=nj_lam[:, 0],
            )
        elif isinstance(dist, SeparableGaussianRing):
            vp, wp, fp = dist.perp_grid_and_weights()
            dfp_dv = -((vp - dist.v_h0) / (dist.sigma_perp ** 2)) * fp
            lam = k_perp * vp / Om
            n_max = entry.n_max if entry.n_max is not None else _choose_em_ring_n_max(float(np.max(lam)))
            jn, jp, _, nj_lam = _bessel_j_jp_jpp_njlam_range(n_max, lam)
            # Vector components using exact (n Om / k_perp) J_n(lam) = v_perp * (n J_n(lam) / lam)
            # which has smooth analytic limit 0.5 * v_perp * delta_{|n|, 1} at k_perp = 0!
            w_dfp = (2.0 * math.pi * wp * dfp_dv)[None, :]
            w_f = (2.0 * math.pi * vp * wp * fp)[None, :]

            jn2 = jn * jn
            jp2 = jp * jp
            jnj = jn * jp
            vx_coeff = vp[None, :] * nj_lam  # exact (n Om / k_perp) J_n(lam) for all k_perp >= 0!

            k_xx = vx_coeff * vx_coeff
            k_yy = (vp[None, :] ** 2) * jp2
            k_xy = vx_coeff * vp[None, :] * jp            # multiply by +i eps_s on assembly (odd in n!)
            k_xz = vx_coeff * jn                          # odd in n; multiply by v_par
            k_yz = vp[None, :] * jnj                      # even in n; multiply by -i eps_s * v_par
            k_zz = jn2                                    # even in n; multiply by v_par^2

            cache = _PreparedEMRingCache(
                k_perp=k_perp,
                n_max=n_max,
                P_xx=np.sum(k_xx * w_dfp, axis=1),
                R_xx=np.sum(k_xx * w_f, axis=1),
                P_yy=np.sum(k_yy * w_dfp, axis=1),
                R_yy=np.sum(k_yy * w_f, axis=1),
                P_xy=np.sum(k_xy * w_dfp, axis=1),
                R_xy=np.sum(k_xy * w_f, axis=1),
                P_xz=np.sum(k_xz * w_dfp, axis=1),
                R_xz=np.sum(k_xz * w_f, axis=1),
                P_yz=np.sum(k_yz * w_dfp, axis=1),
                R_yz=np.sum(k_yz * w_f, axis=1),
                P_zz=np.sum(k_zz * w_dfp, axis=1),
                R_zz=np.sum(k_zz * w_f, axis=1),
            )
        elif isinstance(dist, GyrotropicGrid):
            st = self._get_gyro_static(idx)
            vp = dist.v_perp
            lam = k_perp * vp / Om
            n_max = entry.n_max if entry.n_max is not None else _choose_em_ring_n_max(float(np.max(lam)))
            jn, jp, _, nj_lam = _bessel_j_jp_jpp_njlam_range(n_max, lam)
            vx_coeff = vp[None, :] * nj_lam  # exact (n Om / k_perp) J_n(lam) for all k_perp >= 0!

            # Bessel kernels in v_perp, order (xx, yy, xy, xz, yz, zz), shape (6, n_max + 1, N_perp)
            kern = np.empty((6,) + jn.shape, dtype=np.float64)
            kern[0] = vx_coeff * vx_coeff
            kern[1] = (vp[None, :] ** 2) * jp * jp
            kern[2] = vx_coeff * vp[None, :] * jp
            kern[3] = vx_coeff * jn
            kern[4] = vp[None, :] * jn * jp
            kern[5] = jn * jn

            n_all = np.arange(-n_max, n_max + 1, dtype=np.float64)
            cache = _PreparedEMRingCache(
                k_perp=k_perp,
                n_max=n_max,
                v_par=dist.v_par,
                w_par=dist.w_par,
                kern=kern,
                # v_par moments of every Bessel-contracted array: mom[a, t, n, r], t = 0 (df/dv_perp), 1 (df/dv_par)
                mom=np.matmul(kern[:, None, :, :], st.D[None, :, :, :]),
                n_all=n_all,
                abs_n=np.abs(n_all).astype(np.int64),
                sgn_n=np.where(n_all >= 0.0, 1.0, -1.0),
            )
        else:
            raise TypeError(f"Unsupported distribution type {type(dist)!r}")

        if len(self._cache) > 256:
            self._cache.clear()
        self._cache[key] = cache
        return cache

    def _nonmaxwellian_Q_tensor(
        self,
        idx: int,
        omega: complex,
        k_perp: float,
        k_par: float,
    ) -> np.ndarray:
        """Exact 3x3 susceptibility tensor ``Q_s`` for ColdRing, SeparableGaussianRing, or GyrotropicGrid."""
        entry = self.entries[idx]
        sp = entry.species
        dist = entry.dist
        Om = sp.omega_c(self.B0, signed=False)
        eps_s = 1.0 if sp.Z > 0 else -1.0
        wp2 = sp.omega_p2
        w2 = omega * omega
        pref = wp2 / w2
        k_par_abs = abs(k_par)
        s_par = 1.0 if k_par >= 0.0 else -1.0

        cache = self._get_em_ring_cache(idx, k_perp)
        n_max = cache.n_max
        n_pos = np.arange(1, n_max + 1, dtype=np.float64)
        nOm = n_pos * Om
        Q = np.zeros((3, 3), dtype=np.complex128)

        # --- ColdRingDistribution: f = delta(v_perp - v_h0)/(2 pi v_h0) * delta(v_par) ---
        if isinstance(dist, ColdRingDistribution):
            assert cache.jn_ring is not None and cache.jp_ring is not None and cache.jpp_ring is not None
            assert cache.nj_over_lam_ring is not None
            lam = cache.lam_h
            vh = dist.v_h0
            jn = cache.jn_ring
            jp = cache.jp_ring
            jpp = cache.jpp_ring
            nj_lam = cache.nj_over_lam_ring

            # Using exact n*J_n/lam = 0.5*(J_{n-1} + J_{n+1}) eliminates all 0/0 singularities at k_perp = 0!
            d_xx = -(2.0 * n_pos) * nj_lam[1:] * jp[1:]
            d_yy_0 = -(2.0 * (jp[0] ** 2) + 2.0 * lam * jp[0] * jpp[0])
            d_yy = -(2.0 * (jp[1:] ** 2) + 2.0 * lam * jp[1:] * jpp[1:])
            d_xy = -(nj_lam[1:] * jp[1:] + n_pos * (jp[1:] ** 2 + jn[1:] * jpp[1:]))

            dp = omega - nOm
            dm = omega + nOm
            even_1 = omega * (1.0 / dp + 1.0 / dm)
            odd_1 = omega * (1.0 / dp - 1.0 / dm)

            if k_par_abs == 0.0:
                Q[0, 0] = pref * np.sum(d_xx * even_1)
                Q[1, 1] = pref * (d_yy_0 * 1.0 + np.sum(d_yy * even_1))
                Q[0, 1] = 1j * eps_s * pref * np.sum(d_xy * odd_1)
                Q[1, 0] = -Q[0, 1]
                Q[2, 2] = -pref
                return Q

            pi_xx = (vh * nj_lam[1:]) ** 2
            pi_yy_0 = (vh ** 2) * (jp[0] ** 2)
            pi_yy = (vh ** 2) * (jp[1:] ** 2)
            pi_xy = (vh * vh) * nj_lam[1:] * jp[1:]

            inv_d2_even = 1.0 / (dp * dp) + 1.0 / (dm * dm)
            inv_d2_odd = 1.0 / (dp * dp) - 1.0 / (dm * dm)
            kp2 = k_par_abs * k_par_abs

            Q[0, 0] = pref * (np.sum(d_xx * even_1) - kp2 * np.sum(pi_xx * inv_d2_even))
            Q[1, 1] = pref * (
                d_yy_0 - kp2 * pi_yy_0 / w2
                + np.sum(d_yy * even_1) - kp2 * np.sum(pi_yy * inv_d2_even)
            )
            Q[0, 1] = 1j * eps_s * pref * (np.sum(d_xy * odd_1) - kp2 * np.sum(pi_xy * inv_d2_odd))
            Q[1, 0] = -Q[0, 1]

            pi_xz = vh * nj_lam[1:] * jn[1:]
            pi_yz_0 = vh * jn[0] * jp[0]
            pi_yz = vh * jn[1:] * jp[1:]
            Q[0, 2] = pref * (-k_par) * np.sum(pi_xz * (1.0 / dp - 1.0 / dm))
            Q[2, 0] = Q[0, 2]
            Q[1, 2] = -1j * eps_s * pref * (-k_par) * (pi_yz_0 / omega + np.sum(pi_yz * (1.0 / dp + 1.0 / dm)))
            Q[2, 1] = -Q[1, 2]
            Q[2, 2] = -pref * (jn[0] ** 2 + 2.0 * np.sum(jn[1:] ** 2))
            return Q

        # --- SeparableGaussianRing: analytic v_par via Z(zeta_n) ---
        if isinstance(dist, SeparableGaussianRing):
            assert cache.P_xx is not None and cache.R_xx is not None
            assert cache.P_yy is not None and cache.R_yy is not None
            assert cache.P_xy is not None and cache.R_xy is not None
            assert cache.P_xz is not None and cache.R_xz is not None
            assert cache.P_yz is not None and cache.R_yz is not None
            assert cache.P_zz is not None and cache.R_zz is not None
            v_th = dist.v_th_par

            # Recall for Maxwellian f_par(v_par) = exp(-v_par^2 / v_th^2) / (sqrt(pi) v_th):
            # Let d = omega - k_par v_par - n Om. Exact v_par integrals (for k_par > 0):
            #   I_0(n) = int f_par / d dv_par                = -(1 / (k_par v_th)) Z(zeta_n)
            #   I_1(n) = int v_par f_par / d dv_par          = -(1 / k_par) opz_n
            #   I_2(n) = int v_par^2 f_par / d dv_par        = -(v_th / k_par) zeta_n opz_n
            #   I_3(n) = int v_par^3 f_par / d dv_par        = -(v_th^2 / k_par) (0.5 + zeta_n^2 opz_n)
            #   J_0(n) = int (omega - k_par v_par) f_par / d = 1 + n Om * I_0(n)
            #   K_0(n) = int (k_par df_par/dv_par) / d       = +(2 / v_th^2) opz_n
            #   J_1(n) = int v_par (omega - k_par v_par) f_par / d = n Om * I_1(n)  (since int v_par f_par = 0!)
            #   K_1(n) = int v_par (k_par df_par/dv_par) / d = +(2 / v_th) zeta_n opz_n  (= -(2/v_th^2) k_par I_2)
            #   For Q_zz (cancellation-free exact form):
            #     int [ n Om v_par^2 (df_perp/dv_perp / v_perp) f_par + (omega - n Om) v_par f_perp df_par/dv_par ] / d
            #     = n Om * I_2(n) * P_zz[n] + (omega - n Om) * (-(2 / v_th^2) I_2(n)) * R_zz[n]!
            #     WAIT A SECOND! Check that! df_par/dv_par = -(2 v_par / v_th^2) f_par, so
            #     v_par * df_par/dv_par = -(2 / v_th^2) v_par^2 f_par -> integral is -(2 / v_th^2) * I_2(n)!!
            #     Check Maxwellian limit (P_zz = -(2/v_th^2) R_zz = -(1/v_t^2) Gamma_n):
            #       n Om I_2 (-2/v_th^2) R_zz + (omega - n Om) (-2/v_th^2) I_2 R_zz = -(2 omega / v_th^2) I_2 R_zz
            #       = -(2 omega / v_th^2) (-(v_th / k_par) zeta_n opz_n) Gamma_n = +2 zeta_0 zeta_n opz_n Gamma_n!!
            #     EXACT MATCH!!
            if k_par_abs == 0.0:
                # k_par -> 0 limits:
                #   J_0(n) -> omega / (omega - n Om), K_0(n) -> 0
                #   J_1(n) -> 0, K_1(n) -> 0 (Q_xz = Q_yz = 0!)
                #   I_2(n) -> (v_th^2 / 2) / (omega - n Om)!
                dp = omega - nOm
                dm = omega + nOm
                even_j0 = omega * (1.0 / dp + 1.0 / dm)
                odd_j0 = omega * (1.0 / dp - 1.0 / dm)
                Q[0, 0] = pref * np.sum(cache.P_xx[1:] * even_j0)
                Q[1, 1] = pref * (cache.P_yy[0] * 1.0 + np.sum(cache.P_yy[1:] * even_j0))
                Q[0, 1] = 1j * eps_s * pref * np.sum(cache.P_xy[1:] * odd_j0)
                Q[1, 0] = -Q[0, 1]
                # Q_zz at k_par = 0:
                #   n=0: (omega) * (-(2/v_th^2)) * (v_th^2 / (2 omega)) * R_zz[0] = -R_zz[0]
                #   ±n : n Om * (v_th^2/2) * (1/dp - 1/dm) * P_zz[n] - (1/dp*(w-nOm) + 1/dm*(w+nOm)) * R_zz[n]
                #      = (v_th^2 / 2) * (2 n^2 Om^2 / (w^2 - n^2 Om^2)) * P_zz[n] - 2 * R_zz[n]!
                q_zz = -cache.R_zz[0] + np.sum(
                    (0.5 * v_th * v_th) * (2.0 * nOm * nOm / (w2 - nOm * nOm)) * cache.P_zz[1:]
                    - 2.0 * cache.R_zz[1:]
                )
                Q[2, 2] = pref * q_zz
                return Q

            zeta_0 = omega / (k_par_abs * v_th)
            zeta_p = (omega - nOm) / (k_par_abs * v_th)
            zeta_m = (omega + nOm) / (k_par_abs * v_th)
            opz_0 = one_plus_zeta_Z(zeta_0)
            opz_p = one_plus_zeta_Z(zeta_p)
            opz_m = one_plus_zeta_Z(zeta_m)

            near_p = np.abs(omega - nOm) < 0.5 * k_par_abs * v_th
            near_m = np.abs(omega + nOm) < 0.5 * k_par_abs * v_th
            I0_p = np.empty_like(zeta_p, dtype=np.complex128)
            I0_m = np.empty_like(zeta_m, dtype=np.complex128)
            if np.any(near_p):
                I0_p[near_p] = -plasma_Z(zeta_p[near_p]) / (k_par_abs * v_th)
            if np.any(~near_p):
                I0_p[~near_p] = (1.0 - opz_p[~near_p]) / (omega - nOm[~near_p])
            if np.any(near_m):
                I0_m[near_m] = -plasma_Z(zeta_m[near_m]) / (k_par_abs * v_th)
            if np.any(~near_m):
                I0_m[~near_m] = (1.0 - opz_m[~near_m]) / (omega + nOm[~near_m])

            J0_0 = 1.0 + 0.0j
            J0_p = 1.0 + nOm * I0_p
            J0_m = 1.0 - nOm * I0_m

            inv_vth2 = 2.0 / (v_th * v_th)
            K0_0 = inv_vth2 * opz_0
            K0_p = inv_vth2 * opz_p
            K0_m = inv_vth2 * opz_m

            J1_p = s_par * (-nOm / k_par_abs) * opz_p
            J1_m = s_par * (+nOm / k_par_abs) * opz_m  # (-nOm) * (-1/k_par) * opz_m

            K1_0 = s_par * (2.0 / v_th) * zeta_0 * opz_0
            K1_p = s_par * (2.0 / v_th) * zeta_p * opz_p
            K1_m = s_par * (2.0 / v_th) * zeta_m * opz_m

            I2_0 = -(v_th / k_par_abs) * zeta_0 * opz_0
            I2_p = -(v_th / k_par_abs) * zeta_p * opz_p
            I2_m = -(v_th / k_par_abs) * zeta_m * opz_m

            Q[0, 0] = pref * np.sum(cache.P_xx[1:] * (J0_p + J0_m) + cache.R_xx[1:] * (K0_p + K0_m))
            Q[1, 1] = pref * (
                cache.P_yy[0] * J0_0 + cache.R_yy[0] * K0_0
                + np.sum(cache.P_yy[1:] * (J0_p + J0_m) + cache.R_yy[1:] * (K0_p + K0_m))
            )
            # Q_xy: odd in n -> subtract -n from +n
            Q[0, 1] = 1j * eps_s * pref * np.sum(cache.P_xy[1:] * (J0_p - J0_m) + cache.R_xy[1:] * (K0_p - K0_m))
            Q[1, 0] = -Q[0, 1]
            # Q_xz: odd in n
            Q[0, 2] = pref * np.sum(cache.P_xz[1:] * (J1_p - J1_m) + cache.R_xz[1:] * (K1_p - K1_m))
            Q[2, 0] = Q[0, 2]
            # Q_yz: even in n
            Q[1, 2] = -1j * eps_s * pref * (
                cache.R_yz[0] * K1_0
                + np.sum(cache.P_yz[1:] * (J1_p + J1_m) + cache.R_yz[1:] * (K1_p + K1_m))
            )
            Q[2, 1] = -Q[1, 2]
            # Q_zz: exact cancellation-free formula
            q_zz_0 = -inv_vth2 * omega * I2_0 * cache.R_zz[0]
            q_zz_h = np.sum(
                nOm * (I2_p - I2_m) * cache.P_zz[1:]
                - inv_vth2 * ((omega - nOm) * I2_p + (omega + nOm) * I2_m) * cache.R_zz[1:]
            )
            Q[2, 2] = pref * (q_zz_0 + q_zz_h)
            return Q

        # --- General 2D GyrotropicGrid (exact response of the piecewise-linear-in-v_par interpolant) ---
        if isinstance(dist, GyrotropicGrid):
            if self.gyro_kernel == "legacy":
                return self._gyro_Q_legacy(idx, omega, k_perp, k_par, cache)
            return self._gyro_Q_moments(idx, omega, k_perp, k_par, cache)

        raise TypeError(f"Unsupported distribution type {type(dist)!r}")

    # ------------------------------------------------------------------
    # GyrotropicGrid kernels
    # ------------------------------------------------------------------
    def _get_gyro_static(self, idx: int) -> _GyroStatic:
        """Per-species data that depends on neither ``omega`` nor ``k``: derivative arrays and their v_par moments."""
        st = self._gyro_static.get(idx)
        if st is None:
            dist = self.entries[idx].dist
            assert isinstance(dist, GyrotropicGrid)
            vp = dist.v_perp
            wp = dist.w_perp
            df_dvp = np.gradient(dist.f, vp, axis=0, edge_order=2)
            df_dvz = dist.df_dvpar()
            # 2 pi w_perp df/dv_perp (the 1/v_perp cancels against v_perp dv_perp) and 2 pi v_perp w_perp df/dv_par
            M_df = np.stack([(2.0 * math.pi * wp)[:, None] * df_dvp, (2.0 * math.pi * vp * wp)[:, None] * df_dvz])
            v_scale = max(float(np.max(np.abs(dist.v_par))), 1.0)
            mu = pwlinear_hat_moments(dist.v_par, _GYRO_R_MAX, v_scale)       # (R+1, N_par)
            st = _GyroStatic(
                v_scale=v_scale,
                v_par=dist.v_par,
                v_par_rev=-dist.v_par[::-1].copy(),
                M_df=M_df,
                D=M_df @ mu.T,                                                 # (2, N_perp, R+1)
            )
            self._gyro_static[idx] = st
        return st

    def _gyro_oriented(
        self, cache: _PreparedEMRingCache, st: _GyroStatic, neg: bool
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Far-pole series table ``T`` and edge moments ``(A0, A1, Z0)`` for ``k_par > 0`` or the ``v_par -> -v_par`` reflection."""
        got = cache.gyro_T.get(neg)
        if got is None:
            assert cache.mom is not None and cache.abs_n is not None
            n_terms = _GYRO_K_TERMS
            abs_n = cache.abs_n
            v_s = st.v_scale
            alt = (-1.0) ** np.arange(_GYRO_R_MAX + 1)
            # T[n, c, k] = v_s^m * M_{m+k}: one stacked matvec T @ zeta^-(k+1) gives all 12 moments per pole
            T = np.empty((abs_n.size, len(_GYRO_COMBOS), n_terms), dtype=np.float64)
            for c, (a, t, m) in enumerate(_GYRO_COMBOS):
                blk = cache.mom[a, t][abs_n, m:m + n_terms] * (v_s ** m)
                if neg:
                    # g'(v') = +/- g(-v'): moment r picks up (-1)^r, and df/dv_par an extra sign
                    blk = blk * (alt[m:m + n_terms] * (-1.0 if t == 1 else 1.0))[None, :]
                T[:, c, :] = blk
            flip = -1.0 if neg else 1.0
            A0 = v_s * cache.mom[:, 0, abs_n, 0]                    # integral G^p dv
            A1 = flip * (v_s * v_s) * cache.mom[:, 0, abs_n, 1]     # integral v G^p dv
            Z0 = flip * v_s * cache.mom[:, 1, abs_n, 0]             # integral G^z dv
            got = (T, A0, A1, Z0)
            cache.gyro_T[neg] = got
        return got

    def _gyro_rows(self, cache: _PreparedEMRingCache, st: _GyroStatic, an: np.ndarray) -> np.ndarray:
        """Full Bessel-contracted rows ``G[a, t, |n|, :]`` (needed only for poles near the grid), built lazily."""
        assert cache.kern is not None
        if cache.gyro_rows is None:
            cache.gyro_rows = np.zeros((6, 2, cache.n_max + 1, st.v_par.size), dtype=np.float64)
            cache.gyro_rows_have = np.zeros(cache.n_max + 1, dtype=bool)
        assert cache.gyro_rows_have is not None
        need = np.unique(an[~cache.gyro_rows_have[an]])
        if need.size:
            cache.gyro_rows[:, :, need, :] = np.matmul(cache.kern[:, None, need, :], st.M_df[None, :, :, :])
            cache.gyro_rows_have[need] = True
        return cache.gyro_rows[:, :, an, :]

    def _gyro_Q_moments(
        self,
        idx: int,
        omega: complex,
        k_perp: float,
        k_par: float,
        cache: _PreparedEMRingCache,
    ) -> np.ndarray:
        """Susceptibility of a ``GyrotropicGrid`` species: exact response of its piecewise-linear-in-v_par interpolant.

        Every element needs ``C_m[g](z_n) = integral v^m g(v) / (v - z_n) dv`` for the Bessel-contracted
        arrays ``g`` at the harmonic poles ``z_n = (omega - n Om) / |k_par|``:

        - Far poles (``|z_n| >= 3 v_max``, the usual case: poles are ``Om / k_par`` apart, about 100 v_max at
          ``k_par = 0.3 m^-1``): ``C_m = -sum_k M_{m+k} / z^{k+1}`` with the exact moments ``M_r`` of the
          interpolant, which are independent of ``omega`` and precomputed.  No logarithms at all.
        - Near poles: nodal Cauchy weights (:func:`cauchy_pwlinear_weights`), computed once per pole and
          shared by all 12 integrands; ``C_1``, ``C_2`` follow from ``C_0`` and the same exact moments.

        Both branches evaluate the same analytic function, so the result is continuous in
        ``(omega, k_par)`` across the switch (needed for finite-difference ray tracing).
        """
        sp = self.entries[idx].species
        st = self._get_gyro_static(idx)
        assert cache.mom is not None and cache.n_all is not None and cache.sgn_n is not None and cache.abs_n is not None
        Om = sp.omega_c(self.B0, signed=False)
        eps_s = 1.0 if sp.Z > 0 else -1.0
        pref = sp.omega_p2 / (omega * omega)
        k_abs = abs(k_par)
        v_s = st.v_scale
        mom = cache.mom
        Q = np.zeros((3, 3), dtype=np.complex128)

        if k_abs == 0.0:
            n_pos = np.arange(1, cache.n_max + 1, dtype=np.float64)
            nOm = n_pos * Om
            dp = omega - nOm
            dm = omega + nOm
            even_1 = omega * (1.0 / dp + 1.0 / dm)
            odd_1 = omega * (1.0 / dp - 1.0 / dm)
            v2 = v_s * v_s
            p_xx = v_s * mom[0, 0, 1:, 0]
            p_yy = v_s * mom[1, 0, :, 0]
            p_xy = v_s * mom[2, 0, 1:, 0]
            p_xz_v = v2 * mom[3, 0, 1:, 1]
            p_yz_v = v2 * mom[4, 0, :, 1]
            p_zz_v2 = v2 * v_s * mom[5, 0, 1:, 2]
            r_zz_v = v2 * mom[5, 1, :, 1]
            Q[0, 0] = pref * np.sum(p_xx * even_1)
            Q[1, 1] = pref * (p_yy[0] + np.sum(p_yy[1:] * even_1))
            Q[0, 1] = 1j * eps_s * pref * np.sum(p_xy * odd_1)
            Q[1, 0] = -Q[0, 1]
            # Exact first parallel moments are retained for asymmetric/drifting distributions at k_par = 0
            Q[0, 2] = pref * np.sum(p_xz_v * odd_1)
            Q[2, 0] = Q[0, 2]
            Q[1, 2] = -1j * eps_s * pref * (p_yz_v[0] + np.sum(p_yz_v[1:] * even_1))
            Q[2, 1] = -Q[1, 2]
            Q[2, 2] = pref * (r_zz_v[0] + np.sum(nOm * (1.0 / dp - 1.0 / dm) * p_zz_v2 + 2.0 * r_zz_v[1:]))
            return Q

        # Negative k_par: substitute v' = -v_par (exact, no evenness assumed), then proceed with |k_par|.
        neg = k_par < 0.0
        v_sign = -1.0 if neg else 1.0
        T, A0, A1, Z0 = self._gyro_oriented(cache, st, neg)
        sgn_n = cache.sgn_n
        nOm = cache.n_all * Om
        z_all = (omega - nOm) / k_abs
        zeta = z_all / v_s

        near = np.abs(zeta) < _GYRO_NEAR_RATIO
        if omega.imag < 0.0:
            # Damped side: poles below the real axis and inside the grid take the +2 pi i g(z) continuation
            # term, which only the nodal-weight branch carries.
            v_lo, v_hi = (-st.v_par[-1], -st.v_par[0]) if neg else (st.v_par[0], st.v_par[-1])
            near |= (z_all.imag < -1e-15 * (v_hi - v_lo)) & (z_all.real > v_lo) & (z_all.real < v_hi)

        if not near.any():
            P = np.cumprod(np.repeat((1.0 / zeta)[:, None], _GYRO_K_TERMS, axis=1), axis=1)
            C = -np.matmul(T, P[:, :, None])[:, :, 0].T
        else:
            C = np.empty((len(_GYRO_COMBOS), zeta.size), dtype=np.complex128)
            far = ~near
            if far.any():
                P = np.cumprod(np.repeat((1.0 / zeta[far])[:, None], _GYRO_K_TERMS, axis=1), axis=1)
                C[:, far] = -np.matmul(T[far], P[:, :, None])[:, :, 0].T
            ni = np.nonzero(near)[0]
            zn = z_all[ni]
            W = cauchy_pwlinear_weights(st.v_par_rev if neg else st.v_par, zn)       # (q, N_par)
            G = self._gyro_rows(cache, st, cache.abs_n[ni])                          # (6, 2, q, N_par)
            if neg:
                G = G[..., ::-1] * _GYRO_ORIENT_SIGN
            c0 = np.einsum("atqj,qj->atq", G, W)
            a0 = A0[:, ni]
            a1 = A1[:, ni]
            z0 = Z0[:, ni]
            C[0, ni] = c0[0, 0]
            C[1, ni] = c0[0, 1]
            C[2, ni] = c0[1, 0]
            C[3, ni] = c0[1, 1]
            C[4, ni] = c0[2, 0]
            C[5, ni] = c0[2, 1]
            # C_1 = M_0 + z C_0,  C_2 = M_1 + z M_0 + z^2 C_0
            C[6, ni] = a0[3] + zn * c0[3, 0]
            C[7, ni] = z0[3] + zn * c0[3, 1]
            C[8, ni] = a0[4] + zn * c0[4, 0]
            C[9, ni] = z0[4] + zn * c0[4, 1]
            C[10, ni] = a1[5] + zn * (a0[5] + zn * c0[5, 0])
            C[11, ni] = z0[5] + zn * c0[5, 1]

        # (omega - k v)/(omega - k v - n Om) = 1 - (n Om/k)/(v - z_n);   k df/dv_par /(...) = -(df/dv_par)/(v - z_n)
        r = nOm / k_abs
        Q[0, 0] = pref * np.sum(A0[0] - r * C[0] - C[1])
        Q[1, 1] = pref * np.sum(A0[1] - r * C[2] - C[3])
        Q[0, 1] = 1j * eps_s * pref * np.sum(sgn_n * (A0[2] - r * C[4] - C[5]))
        Q[1, 0] = -Q[0, 1]
        Q[0, 2] = pref * v_sign * np.sum(sgn_n * (A1[3] - r * C[6] - C[7]))
        Q[2, 0] = Q[0, 2]
        Q[1, 2] = -1j * eps_s * pref * v_sign * np.sum(A1[4] - r * C[8] - C[9])
        Q[2, 1] = -Q[1, 2]
        Q[2, 2] = -(pref / k_abs) * np.sum(nOm * C[10] + (omega - nOm) * C[11])
        return Q

    def _gyro_Q_legacy(
        self,
        idx: int,
        omega: complex,
        k_perp: float,
        k_par: float,
        cache: _PreparedEMRingCache,
    ) -> np.ndarray:
        """Pre-2026-12-06 GyrotropicGrid kernel (12 ``cauchy_pwlinear`` calls per evaluation), kept as a test oracle.

        Differs from :meth:`_gyro_Q_moments` only at O(dv_par^2) in the xz/yz/zz elements: it used
        trapezoid first/second moments for far poles and exact piecewise-linear moments for near
        poles, so it has a small jump at ``|z_n| = 3.5 v_max`` that the new kernel does not have.
        """
        sp = self.entries[idx].species
        Om = sp.omega_c(self.B0, signed=False)
        eps_s = 1.0 if sp.Z > 0 else -1.0
        pref = sp.omega_p2 / (omega * omega)
        k_par_abs = abs(k_par)
        n_max = cache.n_max
        nOm = np.arange(1, n_max + 1, dtype=np.float64) * Om
        Q = np.zeros((3, 3), dtype=np.complex128)

        st = self._get_gyro_static(idx)
        if cache.G_xx_dfp is None:
            rows = self._gyro_rows(cache, st, np.arange(n_max + 1))
            cache.G_xx_dfp, cache.G_xx_dfz = rows[0, 0], rows[0, 1]
            cache.G_yy_dfp, cache.G_yy_dfz = rows[1, 0], rows[1, 1]
            cache.G_xy_dfp, cache.G_xy_dfz = rows[2, 0], rows[2, 1]
            cache.G_xz_dfp, cache.G_xz_dfz = rows[3, 0], rows[3, 1]
            cache.G_yz_dfp, cache.G_yz_dfz = rows[4, 0], rows[4, 1]
            cache.G_zz_dfp, cache.G_zz_dfz = rows[5, 0], rows[5, 1]
        assert cache.v_par is not None and cache.w_par is not None
        vp_z = cache.v_par
        wp_z = cache.w_par


        if k_par_abs == 0.0:
            dp = omega - nOm
            dm = omega + nOm
            even_1 = omega * (1.0 / dp + 1.0 / dm)
            odd_1 = omega * (1.0 / dp - 1.0 / dm)
            p_xx = np.sum(cache.G_xx_dfp[1:] * wp_z[None, :], axis=1)
            p_yy = np.sum(cache.G_yy_dfp * wp_z[None, :], axis=1)
            p_xy = np.sum(cache.G_xy_dfp[1:] * wp_z[None, :], axis=1)
            p_xz_v = np.sum(cache.G_xz_dfp[1:] * (vp_z * wp_z)[None, :], axis=1)
            p_yz_v = np.sum(cache.G_yz_dfp * (vp_z * wp_z)[None, :], axis=1)
            Q[0, 0] = pref * np.sum(p_xx * even_1)
            Q[1, 1] = pref * (p_yy[0] + np.sum(p_yy[1:] * even_1))
            Q[0, 1] = 1j * eps_s * pref * np.sum(p_xy * odd_1)
            Q[1, 0] = -Q[0, 1]
            # Retain exact first parallel moments for asymmetric/drifting distributions at k_par = 0
            Q[0, 2] = pref * np.sum(p_xz_v * odd_1)
            Q[2, 0] = Q[0, 2]
            Q[1, 2] = -1j * eps_s * pref * (p_yz_v[0] + np.sum(p_yz_v[1:] * even_1))
            Q[2, 1] = -Q[1, 2]
            # Q_zz(k_par=0) = (wp2/w2) * sum_n int dv_par [ n Om v_par^2 G_zz_dfp/(w - n Om) + v_par G_zz_dfz ]
            p_zz_v2 = np.sum(cache.G_zz_dfp[1:] * ((vp_z ** 2) * wp_z)[None, :], axis=1)
            r_zz_v = np.sum(cache.G_zz_dfz * (vp_z * wp_z)[None, :], axis=1)
            Q[2, 2] = pref * (
                r_zz_v[0]
                + np.sum(nOm * (1.0 / dp - 1.0 / dm) * p_zz_v2 + 2.0 * r_zz_v[1:])
            )
            return Q

        # Exact reflection for negative k_par without assuming even f(v_par):
        # Substitute v' = -v_par so omega - k_par v_par - n Om = omega - |k_par| v' - n Om,
        # with df/dv' = -df/dv_par and v_par = -v'.
        if k_par < 0.0:
            vp_eff = -vp_z[::-1]
            wp_eff = wp_z[::-1]
            v_sign = -1.0
            def _orient(arr: np.ndarray, is_dfz: bool) -> np.ndarray:
                return -arr[:, ::-1] if is_dfz else arr[:, ::-1]
        else:
            vp_eff = vp_z
            wp_eff = wp_z
            v_sign = 1.0
            def _orient(arr: np.ndarray, is_dfz: bool) -> np.ndarray:
                return arr

        n_all = np.arange(-n_max, n_max + 1, dtype=np.float64)
        abs_n = np.abs(n_all).astype(np.int64)
        sgn_n = np.where(n_all >= 0.0, 1.0, -1.0)
        z_all = (omega - n_all * Om) / k_par_abs
        v_max_abs = float(np.max(np.abs(vp_eff)))

        # Cancellation-free Cauchy moments int v^m g(v) / (v - z) dv (m = 0, 1, 2):
        # For far poles |z| > 3.5 * v_max, expand directly in powers of v/z up to order 7
        # (eliminates catastrophic cancellation in int g + z*C(g) and z^2*C(g) as k_par -> 0!).
        far_mask = np.abs(z_all) > 3.5 * max(v_max_abs, 1.0)

        def _cauchy_moments(g_all: np.ndarray, max_m: int) -> tuple[np.ndarray, ...]:
            c0 = cauchy_pwlinear(vp_eff, g_all, z_all)
            if max_m == 0:
                return (c0,)
            # Exact piecewise-linear moments on panels [v0, v1] for near poles, direct power series for far poles
            # Near-pole exact panel weights for int g and int v*g
            v0 = vp_eff[:-1]
            v1 = vp_eff[1:]
            h = v1 - v0
            g0 = g_all[:, :-1]
            g1 = g_all[:, 1:]
            m0_exact = np.sum(0.5 * h[None, :] * (g0 + g1), axis=1)
            c1 = m0_exact + z_all * c0
            if max_m == 2:
                # Exact integral of v * (linear g on [v0, v1]):
                # int_{v0}^{v1} v * [g0 + (g1-g0)*(v-v0)/h] dv = (h/6) * [ (2 v0 + v1) g0 + (v0 + 2 v1) g1 ]
                m1_exact = np.sum((h / 6.0)[None, :] * ((2.0 * v0 + v1)[None, :] * g0 + (v0 + 2.0 * v1)[None, :] * g1), axis=1)
                c2 = m1_exact + z_all * m0_exact + (z_all * z_all) * c0
            else:
                c2 = np.zeros_like(c0)

            if np.any(far_mask):
                # Direct far-field series: int v^m g / (v - z) = -sum_{k=0}^7 (1/z^{k+1}) int v^{m+k} g dv
                zf = z_all[far_mask]
                gf = g_all[far_mask]
                inv_z = 1.0 / zf
                # Compute moments M_r = int v^r g dv for r = 0 .. max_m + 7 on quadrature weights
                c1_f = np.zeros_like(zf, dtype=np.complex128)
                c2_f = np.zeros_like(zf, dtype=np.complex128)
                inv_zp = inv_z.copy()
                for k_ord in range(8):
                    if max_m >= 1:
                        mk1 = np.sum(gf * ((vp_eff ** (1 + k_ord)) * wp_eff)[None, :], axis=1)
                        c1_f -= mk1 * inv_zp
                    if max_m >= 2:
                        mk2 = np.sum(gf * ((vp_eff ** (2 + k_ord)) * wp_eff)[None, :], axis=1)
                        c2_f -= mk2 * inv_zp
                    inv_zp = inv_zp * inv_z
                c1 = c1.copy()
                c1[far_mask] = c1_f
                if max_m >= 2:
                    c2 = c2.copy()
                    c2[far_mask] = c2_f

            return (c0, c1) if max_m == 1 else (c0, c1, c2)

        def _eval_0th(G_p: np.ndarray, G_z: np.ndarray, odd: bool) -> complex:
            Gp_all = _orient(G_p, False)[abs_n]
            Gz_all = _orient(G_z, True)[abs_n]
            int_p = np.sum(Gp_all * wp_eff[None, :], axis=1)
            (c_p,) = _cauchy_moments(Gp_all, 0)
            (c_z,) = _cauchy_moments(Gz_all, 0)
            per_n = int_p - (n_all * Om / k_par_abs) * c_p - c_z
            if odd:
                per_n = per_n * sgn_n
            return complex(np.sum(per_n))

        def _eval_1st(G_p: np.ndarray, G_z: np.ndarray, odd: bool) -> complex:
            Gp_all = _orient(G_p, False)[abs_n]
            Gz_all = _orient(G_z, True)[abs_n]
            int_vp = np.sum(Gp_all * (vp_eff * wp_eff)[None, :], axis=1)
            _, cv_p = _cauchy_moments(Gp_all, 1)
            _, cv_z = _cauchy_moments(Gz_all, 1)
            per_n = int_vp - (n_all * Om / k_par_abs) * cv_p - cv_z
            if odd:
                per_n = per_n * sgn_n
            return complex(v_sign * np.sum(per_n))

        Q[0, 0] = pref * _eval_0th(cache.G_xx_dfp, cache.G_xx_dfz, odd=False)
        Q[1, 1] = pref * _eval_0th(cache.G_yy_dfp, cache.G_yy_dfz, odd=False)
        Q[0, 1] = 1j * eps_s * pref * _eval_0th(cache.G_xy_dfp, cache.G_xy_dfz, odd=True)
        Q[1, 0] = -Q[0, 1]
        Q[0, 2] = pref * _eval_1st(cache.G_xz_dfp, cache.G_xz_dfz, odd=True)
        Q[2, 0] = Q[0, 2]
        Q[1, 2] = -1j * eps_s * pref * _eval_1st(cache.G_yz_dfp, cache.G_yz_dfz, odd=False)
        Q[2, 1] = -Q[1, 2]

        Gp_zz = _orient(cache.G_zz_dfp, False)[abs_n]
        Gz_zz = _orient(cache.G_zz_dfz, True)[abs_n]
        _, _, cv2_p = _cauchy_moments(Gp_zz, 2)
        _, cv_z = _cauchy_moments(Gz_zz, 1)
        per_zz = -(1.0 / k_par_abs) * (n_all * Om * cv2_p + (omega - n_all * Om) * cv_z)
        Q[2, 2] = pref * complex(np.sum(per_zz))
        return Q

    def species_Q_tensors(
        self,
        omega: complex,
        k_perp: float,
        k_par: float = 0.0,
    ) -> dict[str, np.ndarray]:
        """Return dict mapping ``species.name -> 3x3 complex susceptibility tensor Q_s``."""
        out: dict[str, np.ndarray] = {}
        for idx, entry in enumerate(self.entries):
            sp = entry.species
            if entry.dist is None:
                Q_s = _maxwellian_Q_tensor(
                    sp,
                    omega,
                    k_perp,
                    k_par,
                    self.B0,
                    electron_landau_mode=self.electron_landau_mode,
                    n_max=entry.n_max,
                )
            else:
                Q_s = self._nonmaxwellian_Q_tensor(idx, omega, k_perp, k_par)
            out[sp.name] = Q_s
        return out

    def wave_matrix(
        self,
        omega: complex,
        k_perp: float,
        k_par: float = 0.0,
        *,
        c_light: float = C_LIGHT,
    ) -> tuple[np.ndarray, dict[str, np.ndarray]]:
        """Return ``(M, Q_by_species)`` where ``M = I + sum Q_s + N N^T - N^2 I``."""
        omega = complex(omega)
        Q_map = self.species_Q_tensors(omega, k_perp, k_par)
        M = np.eye(3, dtype=np.complex128)
        for Q_s in Q_map.values():
            M += Q_s

        N_perp = k_perp * c_light / omega
        N_par = k_par * c_light / omega
        N_perp2 = N_perp * N_perp
        N_par2 = N_par * N_par
        N_cross = N_perp * N_par
        M[0, 0] -= N_par2
        M[0, 2] += N_cross
        M[2, 0] += N_cross
        M[1, 1] -= N_perp2 + N_par2
        M[2, 2] -= N_perp2
        return M, Q_map

    def det_scaled(
        self,
        omega: complex,
        k_perp: float,
        k_par: float = 0.0,
        *,
        c_light: float = C_LIGHT,
    ) -> complex:
        """Well-conditioned determinant ``det(M) / (-N^2)^2`` (reduces cleanly to ``D_ES`` as ``c -> inf``!).

        Check: as ``N -> inf``, ``M`` has two huge transverse eigenvalues ``~ -N^2`` and one
        order-1 longitudinal eigenvalue ``D_ES``, so ``det(M) / (N^2)^2 -> D_ES`` identically!
        For small ``N`` (Alfvén / low-k waves), normalizes smoothly by ``(1 + N^2)^2``.
        """
        M, _ = self.wave_matrix(omega, k_perp, k_par, c_light=c_light)
        N2_abs = ((k_perp * k_perp + k_par * k_par) * (c_light * c_light)) / (abs(omega) ** 2)
        scale = (1.0 + N2_abs) ** 2
        return complex(np.linalg.det(M) / scale)

    @staticmethod
    def _polarization_and_power_from_matrix(
        omega: complex,
        k_perp: float,
        k_par: float,
        M: np.ndarray,
        Q_map: dict[str, np.ndarray],
        c_light: float,
    ) -> dict[str, object]:
        _, svals, vh = np.linalg.svd(M)
        e_hat = vh[-1].conj()
        e_hat = e_hat / np.linalg.norm(e_hat)
        min_sv_ratio = float(svals[-1] / max(svals[0], 1e-300))

        # Magnetic-to-electric energy ratio: W_B / W_E = (c^2 / |omega|^2) * |k x e_hat|^2
        k_vec = np.array([k_perp, 0.0, k_par], dtype=np.complex128)
        k_norm = math.hypot(k_perp, k_par)
        k_cross_e = np.cross(k_vec, e_hat)
        wb_over_we = float(((c_light * c_light) / (abs(omega) ** 2)) * np.vdot(k_cross_e, k_cross_e).real)
        long_frac = float((abs(np.vdot(k_vec, e_hat)) / max(k_norm, 1e-30)) ** 2) if k_norm > 0.0 else 0.0

        # Species power P_s / (2 W_E) = Re[-i omega (e_hat^dagger . Q_s . e_hat)]
        p_2we: dict[str, float] = {}
        for name, Q_s in Q_map.items():
            q_eff = complex(np.vdot(e_hat, Q_s @ e_hat))
            p_2we[name] = float((-1j * omega * q_eff).real)

        gamma = omega.imag
        p0_em_norm = gamma * (1.0 + wb_over_we)  # 2 gamma (W_E + W_B) / (2 W_E)
        p_ratio_p0: dict[str, float] = {}
        shares_La: dict[str, float] = {}
        if abs(p0_em_norm) > 1e-30:
            p_ratio_p0 = {name: val / p0_em_norm for name, val in p_2we.items()}
            scale = max([abs(v) for v in p_ratio_p0.values()] + [1.0])
            closure = abs(sum(p_ratio_p0.values()) + 1.0) / scale
            # Test signed alpha power directly (P_alpha < 0 => alpha loses energy to the wave!)
            if "alpha" in p_2we and p_2we["alpha"] < 0.0:
                La_2we = -p_2we["alpha"]
                for name, val in p_2we.items():
                    if name != "alpha":
                        shares_La[name] = val / La_2we
                shares_La["field_EM"] = p0_em_norm / La_2we
        else:
            max_p = max([abs(v) for v in p_2we.values()] + [1e-30])
            closure = abs(sum(p_2we.values())) / max_p

        return {
            "e_hat": e_hat,
            "min_singular_ratio": min_sv_ratio,
            "WB_over_WE": wb_over_we,
            "longitudinal_frac": long_frac,
            "P_over_2WE": p_2we,
            "P_over_P0_em": p_ratio_p0,
            "shares_Lalpha": shares_La,
            "closure_rel_error": float(closure),
        }

    def polarization_and_power(
        self,
        omega: complex,
        k_perp: float,
        k_par: float = 0.0,
        *,
        c_light: float = C_LIGHT,
    ) -> dict[str, object]:
        """Compute nullspace polarization ``e_hat``, ``W_B/W_E``, and exact EM Poynting power balance."""
        M, Q_map = self.wave_matrix(omega, k_perp, k_par, c_light=c_light)
        return self._polarization_and_power_from_matrix(omega, k_perp, k_par, M, Q_map, c_light)

    def solve_root(
        self,
        omega_guess: complex,
        k_perp: float,
        k_par: float = 0.0,
        *,
        c_light: float = C_LIGHT,
        sv_tol: float = 1e-10,
        max_iter: int = 70,
        step_frac: float = 1e-4,
    ) -> EMRootResult:
        """Solve ``det M(omega, k_perp, k_par) = 0`` via damped Muller iteration validated by ``sigma_min/sigma_max``."""
        w0 = complex(omega_guess)
        dw = max(abs(w0) * step_frac, 1e-6 * max(abs(w0.real), 1.0))
        if abs(w0.imag) > 0.0:
            dw = min(dw, 0.25 * abs(w0.imag))
        p0, p1, p2 = w0 - dw, w0 + 1j * dw, w0
        k2c2 = (k_perp * k_perp + k_par * k_par) * (c_light * c_light)

        def _eval(w: complex) -> tuple[complex, np.ndarray | None, dict[str, np.ndarray] | None]:
            if not (math.isfinite(w.real) and math.isfinite(w.imag)) or abs(w) < 1e-30:
                return complex(math.nan, math.nan), None, None
            M_w, Q_w = self.wave_matrix(w, k_perp, k_par, c_light=c_light)
            N2_abs = k2c2 / (abs(w) ** 2)
            scale = (1.0 + N2_abs) ** 2
            return complex(np.linalg.det(M_w) / scale), M_w, Q_w

        f0, _, _ = _eval(p0)
        f1, _, _ = _eval(p1)
        f2, M2, Q2 = _eval(p2)
        converged = False
        it = 0

        if all(math.isfinite(v.real) and math.isfinite(v.imag) for v in (f0, f1, f2)):
            for it in range(1, max_iter + 1):
                if abs(f2) < 1e-13:
                    converged = True
                    break
                h1, h2 = p1 - p0, p2 - p1
                if abs(h1) == 0.0 or abs(h2) == 0.0 or abs(h1 + h2) == 0.0:
                    break
                d1 = (f1 - f0) / h1
                d2 = (f2 - f1) / h2
                a = (d2 - d1) / (h2 + h1)
                b = a * h2 + d2
                rad = np.sqrt(b * b - 4.0 * a * f2)
                denom = b + rad if abs(b + rad) >= abs(b - rad) else b - rad
                if abs(denom) > 1e-30:
                    step = -2.0 * f2 / denom
                elif abs(d2) > 1e-30:
                    step = -f2 / d2
                else:
                    break
                if not (math.isfinite(step.real) and math.isfinite(step.imag)):
                    break
                max_step = 0.20 * max(abs(p2), 1.0)
                if abs(step) > max_step:
                    step *= max_step / abs(step)
                p_new = p2 + step
                f_new, M_new, Q_new = _eval(p_new)
                if not (math.isfinite(f_new.real) and math.isfinite(f_new.imag)):
                    recovered = False
                    for alpha in (0.5, 0.25, 0.1, 0.02):
                        pt = p2 + alpha * step
                        ft, Mt, Qt = _eval(pt)
                        if math.isfinite(ft.real) and math.isfinite(ft.imag):
                            p_new, f_new, M_new, Q_new = pt, ft, Mt, Qt
                            recovered = True
                            break
                    if not recovered:
                        break
                elif abs(f_new) > 10.0 * abs(f2) and abs(step) > 1e-12 * max(abs(p2), 1.0):
                    for alpha in (0.5, 0.25, 0.1):
                        pt = p2 + alpha * step
                        ft, Mt, Qt = _eval(pt)
                        if math.isfinite(ft.real) and math.isfinite(ft.imag) and abs(ft) < abs(f_new):
                            p_new, f_new, M_new, Q_new = pt, ft, Mt, Qt
                            break
                p0, f0 = p1, f1
                p1, f1 = p2, f2
                p2, f2, M2, Q2 = p_new, f_new, M_new, Q_new
                if abs(step) < 1e-13 * max(abs(p2), 1.0):
                    break

        if not (math.isfinite(p2.real) and math.isfinite(p2.imag)):
            return EMRootResult(
                omega=w0, k_perp=k_perp, k_par=k_par, min_singular_ratio=math.inf,
                e_hat=np.zeros(3, dtype=np.complex128), WB_over_WE=0.0, longitudinal_frac=0.0,
                power_ratio_P0_em={}, shares_Lalpha={}, closure_rel_error=math.inf,
                converged=False, iterations=it,
            )

        p2_c = complex(p2)
        if M2 is None or Q2 is None:
            M2, Q2 = self.wave_matrix(p2_c, k_perp, k_par, c_light=c_light)
        info = self._polarization_and_power_from_matrix(p2_c, k_perp, k_par, M2, Q2, c_light)
        sv_ratio = float(info["min_singular_ratio"])  # type: ignore[arg-type]
        e_hat = info["e_hat"]                         # type: ignore[arg-type]
        # Guard against pole-neighborhood ill-conditioning (huge sigma_max masking nonzero sigma_min):
        # require BOTH small sigma_min/sigma_max AND small balanced eigenvector residual ||M e_hat||_2 / (1 + |N|^2)!
        N2_abs = k2c2 / (abs(p2) ** 2)
        bal_res = float(np.linalg.norm(M2 @ e_hat)) / max(1.0 + N2_abs, 1.0)
        converged = bool(
            sv_ratio < sv_tol
            and bal_res < max(1e-5, 100.0 * sv_tol)
            and math.isfinite(sv_ratio)
            and math.isfinite(bal_res)
        )
        return EMRootResult(
            omega=complex(p2),
            k_perp=float(k_perp),
            k_par=float(k_par),
            min_singular_ratio=sv_ratio,
            e_hat=info["e_hat"],                         # type: ignore[arg-type]
            WB_over_WE=float(info["WB_over_WE"]),        # type: ignore[arg-type]
            longitudinal_frac=float(info["longitudinal_frac"]),  # type: ignore[arg-type]
            power_ratio_P0_em=info["P_over_P0_em"],      # type: ignore[arg-type]
            shares_Lalpha=info["shares_Lalpha"],         # type: ignore[arg-type]
            closure_rel_error=float(info["closure_rel_error"]),  # type: ignore[arg-type]
            converged=converged,
            iterations=it,
        )
