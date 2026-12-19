"""Stage-1 mirror-geometry reality checks (CLASSICS_DIGEST §10 & STAGE1_SUPPORT_DIGEST §5-6).

Implements:
- ``N-5`` / ``N-17``: 1D Bessel-lobe quasilinear diffusion in perpendicular speed + exact
  analytic plateau formula ``Delta W / W = 1 - (j_{n,k}^2 + j_{n,k-1}^2) / (2 lam_alpha^2)``,
  plus multi-mode overlap check (e.g. ``n = 3, 5, 7``).
- ``N-7`` / ``N-18``: Axial cyclotron resonance layer ordering along ``b(z) = 1 + (z/L)^2``
  (including boron ``l = n + 1`` for ``n >= 10`` and the ``n = 10`` near-degeneracy
  ``10 Omega_alpha = 11 Omega_B * 1.0002``) and WKB single-pass optical depth / species
  absorption fractions as a wave propagates outward from the midplane.
- ``N-2b``: Parabolic-mirror axial line-averaged dispersion (Baldwin Eq. 5.21) and
  convective loss comparison ``gamma_line`` vs ``|v_g_par| / ell_res``.
- Deferred Stage-2 diagnostic note: rotating-mirror Coriolis detuning
  ``2 Omega_tilde_alpha - Omega_tilde_p = 0.006897 Omega_p + 2 Omega_E`` (Hook S-d).
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Sequence
import numpy as np
from scipy.linalg import solve_banded
from scipy.special import jn_zeros, jv

from .disp_es import DispersionSpecies, ElectrostaticDispersion
from .species import MassMode, Species, make_species

# ---------------------------------------------------------------------------
# N-5 / N-17: 1D Bessel-lobe quasilinear diffusion & analytic plateau
# ---------------------------------------------------------------------------


def analytic_bessel_lobe_plateau(n: int, lam_alpha: float) -> dict[str, float]:
    """Exact single-mode Bessel-lobe plateau energy extraction (Hook S-h / Check N-17).

    For a monoenergetic ring at ``lam_alpha = k_perp v_h0 / Omega_alpha`` diffusing under
    ``D(lam) proportional to J_n^2(lam) / lam^2`` between adjacent zeros ``[j_{n,k-1}, j_{n,k}]``
    (with ``j_{n,0} = 0``), flattening in ``lam dlam`` gives:
        ``Delta W / W = 1 - (j_{n,k}^2 + j_{n,k-1}^2) / (2 * lam_alpha^2)``
    """
    if n < 1:
        raise ValueError("Harmonic n must be >= 1")
    if lam_alpha <= 0.0:
        raise ValueError("lam_alpha must be > 0")

    # Compute enough zeros of J_n to bracket lam_alpha
    n_zeros = max(8, int(math.ceil(lam_alpha / math.pi)) + 4)
    zeros = np.concatenate(([0.0], jn_zeros(n, n_zeros)))
    while zeros[-1] <= lam_alpha:
        n_zeros *= 2
        zeros = np.concatenate(([0.0], jn_zeros(n, n_zeros)))

    # Check if lam_alpha sits directly on a Bessel zero (zero diffusion -> Delta W = 0)
    if float(np.min(np.abs(zeros - lam_alpha))) < 1e-12:
        return {
            "n": float(n),
            "lobe_index": 0.0,
            "j_lo": float(lam_alpha),
            "j_hi": float(lam_alpha),
            "lam_alpha": float(lam_alpha),
            "delta_W_over_W": 0.0,
            "upper_envelope_pi_over_lam": math.pi / lam_alpha,
        }

    idx = int(np.searchsorted(zeros, lam_alpha, side="right"))
    j_lo = float(zeros[idx - 1])
    j_hi = float(zeros[idx])
    dW_over_W = 1.0 - (j_hi * j_hi + j_lo * j_lo) / (2.0 * lam_alpha * lam_alpha)
    return {
        "n": float(n),
        "lobe_index": float(idx),
        "j_lo": j_lo,
        "j_hi": j_hi,
        "lam_alpha": float(lam_alpha),
        "delta_W_over_W": float(dW_over_W),
        "upper_envelope_pi_over_lam": math.pi / lam_alpha,
    }


@dataclass
class QL1DResult:
    """Result of 1D Bessel-lobe quasilinear diffusion in dimensionless ``lam = k_ref * w / Omega_alpha``."""

    lam_centers: np.ndarray
    f_init: np.ndarray
    f_final: np.ndarray
    W_init: float
    W_final: float
    delta_W_over_W: float
    mass_rel_drift: float
    n_steps: int


def run_ql_1d_bessel_diffusion(
    harmonics_and_kratios: Sequence[tuple[int, float, float]],
    lam_alpha: float,
    *,
    lam_max: float | None = None,
    n_grid: int = 800,
    n_steps: int = 400,
    t_final: float = 400.0,
    ring_width_cells: float = 1.5,
) -> QL1DResult:
    """Evolve conservative 1D cylindrical quasilinear diffusion ``df/dt = (1/lam) d/dlam [ D_eff(lam) df/dlam ]``.

    Parameters
    ----------
    harmonics_and_kratios : sequence of ``(n, k_ratio, weight)``
        Each wave contributes ``weight * J_n^2(k_ratio * lam) / lam`` to ``D_eff(lam)``
        (corresponding to ``D(w) proportional to J_n^2(k_perp w / Omega) / w^2`` in
        ``(1/w) d/dw [ w D(w) df/dw ]``).
        Single-mode case: ``[(n, 1.0, 1.0)]``.
        Multi-mode case: e.g. ``[(3, 1.0, 1.0), (5, 1.0, 1.0), (7, 1.0, 1.0)]``.
    lam_alpha : float
        Initial ring location in ``lam``.
    """
    # Choose domain high enough to contain the bracketing zero with margin
    if lam_max is None:
        max_n = max(h[0] for h in harmonics_and_kratios)
        ref = analytic_bessel_lobe_plateau(max_n, lam_alpha)
        lam_max = max(ref["j_hi"] * 1.35, lam_alpha * 1.6)

    lam_faces = np.linspace(0.0, lam_max, n_grid + 1, dtype=np.float64)
    lam_c = 0.5 * (lam_faces[:-1] + lam_faces[1:])
    dlam = lam_faces[1] - lam_faces[0]
    area = 0.5 * (lam_faces[1:] ** 2 - lam_faces[:-1] ** 2)  # exact cylindrical cell area lam dlam

    # Evaluate face diffusion coefficient using exact harmonic-resistance averaging
    # between adjacent cell centers [lam_c[j], lam_c[j+1]]. For a single mode, if J_n
    # changes sign inside [lam_c[j], lam_c[j+1]], the continuum resistance int dx/J_n^2 = inf,
    # so the exact impenetrable barrier conductance is D_face = 0 (zero numerical tunneling!).
    # For multi-mode waves, sum of J_n^2 stays strictly positive across individual zeros.
    single_mode = len(harmonics_and_kratios) == 1
    # 5-point Gauss-Legendre sub-quadrature on [lam_c[j], lam_c[j+1]] for harmonic mean
    gl_u, gl_w = np.polynomial.legendre.leggauss(5)
    sub_x = 0.5 * (lam_c[:-1, None] + lam_c[1:, None]) + 0.5 * (lam_c[1:, None] - lam_c[:-1, None]) * gl_u[None, :]
    D_sub = np.zeros_like(sub_x)
    for n, k_ratio, weight in harmonics_and_kratios:
        jn_s = jv(n, k_ratio * sub_x)
        D_sub += weight * (jn_s * jn_s) / np.maximum(sub_x, 1e-12)
    # Harmonic mean: 1 / (0.5 * sum gl_w / D_sub)
    inv_mean = 0.5 * np.sum(gl_w[None, :] / np.maximum(D_sub, 1e-300), axis=1)
    D_face = 1.0 / inv_mean
    # Detect common zeros across ALL modes (covers both single mode and duplicate-wave multi-mode)
    all_cross_zero = np.ones(lam_c.size - 1, dtype=bool)
    for n_m, kr_m, wt_m in harmonics_and_kratios:
        if wt_m <= 0.0:
            continue
        j_c = jv(n_m, kr_m * lam_c)
        all_cross_zero &= (j_c[:-1] * j_c[1:]) <= 0.0
    D_face = np.where(all_cross_zero, 0.0, D_face)

    # Initial narrow ring centered at lam_alpha (exact mean lam^2 matched closely)
    sigma = max(ring_width_cells * dlam, 1e-4 * lam_alpha)
    f0 = np.exp(-0.5 * ((lam_c - lam_alpha) / sigma) ** 2)
    f0 /= float(np.sum(area * f0))
    mass0 = float(np.sum(area * f0))
    W0 = float(np.sum(area * (lam_c ** 2) * f0))

    # Build symmetric conservative operator L: (L f)_j = (F_{j+1/2} - F_{j-1/2}) / area_j
    # where F_{j+1/2} = D_face[j] * (f_{j+1} - f_j) / dlam
    c_face = D_face / dlam
    diag = np.zeros(n_grid, dtype=np.float64)
    sub = np.zeros(n_grid - 1, dtype=np.float64)
    sup = np.zeros(n_grid - 1, dtype=np.float64)

    diag[:-1] -= c_face / area[:-1]
    sup += c_face / area[:-1]
    sub += c_face / area[1:]
    diag[1:] -= c_face / area[1:]

    # Geometrically growing implicit timesteps accelerate relaxation to true asymptotic plateau
    # across tiny D(lam) near Bessel zeros without losing accuracy.
    dts = np.geomspace(1e-3 * t_final / n_steps, 10.0 * t_final / n_steps, n_steps)
    dts *= t_final / float(np.sum(dts))

    f = f0.copy()
    ab = np.zeros((3, n_grid), dtype=np.float64)
    for dt in dts:
        ab[0, 1:] = -dt * sup
        ab[1, :] = 1.0 - dt * diag
        ab[2, :-1] = -dt * sub
        f = solve_banded((1, 1), ab, f)

    mass_final = float(np.sum(area * f))
    W_final = float(np.sum(area * (lam_c ** 2) * f))
    return QL1DResult(
        lam_centers=lam_c,
        f_init=f0,
        f_final=f,
        W_init=W0,
        W_final=W_final,
        delta_W_over_W=(W0 - W_final) / W0,
        mass_rel_drift=abs(mass_final - mass0) / mass0,
        n_steps=n_steps,
    )


# ---------------------------------------------------------------------------
# N-7 / N-18: Axial cyclotron resonance layer ordering & single-pass absorption
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class CyclotronLayer:
    """Single cyclotron resonance layer ``omega = ell * Omega_s(z)`` along ``b(z) = 1 + (z/L)^2``."""

    species: str
    harmonic: int
    b_res: float          # B_res / B_midplane >= 1.0
    z_over_L: float       # sqrt(b_res - 1.0)
    tau_single_pass: float = 0.0
    absorbed_fraction: float = 0.0


def list_axial_cyclotron_layers(
    omega_over_Omega_alpha0: float,
    *,
    mass_mode: MassMode = "real",
    b_max: float = 5.0,
    include_alpha: bool = True,
) -> list[CyclotronLayer]:
    """Enumerate ALL cyclotron resonance layers ``omega = ell * Omega_s(0) * b`` with ``1 <= b <= b_max``.

    Automatically captures boron ``ell = n`` at ``b = 1.100242``, boron ``ell = n + 1`` for
    ``n >= 10`` (Hook S-i: ``b = 1.0002, 1.0086, 1.0156, 1.0217`` for ``n = 10..13``), and
    proton harmonics (even ``b = 1.0069``, odd ``b = 1.0069 * n / (n - 1)``).
    """
    B_ref = 1.0
    sp_a = make_species("alpha", 1.0, mass_mode=mass_mode)
    sp_p = make_species("p", 1.0, mass_mode=mass_mode)
    sp_B = make_species("B11", 1.0, mass_mode=mass_mode)
    omega = omega_over_Omega_alpha0 * sp_a.omega_c(B_ref)

    species_list = [("p", sp_p), ("B11", sp_B)]
    if include_alpha:
        species_list.append(("alpha", sp_a))

    layers: list[CyclotronLayer] = []
    for name, sp in species_list:
        Om0 = sp.omega_c(B_ref)
        # ell = omega / (Om0 * b) lies in [omega / (Om0 * b_max), omega / Om0]
        ell_max = int(math.floor(omega / Om0 + 1e-12))
        ell_min = max(1, int(math.ceil(omega / (Om0 * b_max) - 1e-12)))
        for ell in range(ell_min, ell_max + 1):
            b_res = omega / (ell * Om0)
            if 1.0 - 1e-12 <= b_res <= b_max + 1e-12:
                b_clamped = max(1.0, b_res)
                layers.append(
                    CyclotronLayer(
                        species=name,
                        harmonic=ell,
                        b_res=b_clamped,
                        z_over_L=math.sqrt(max(0.0, b_clamped - 1.0)),
                    )
                )

    layers.sort(key=lambda L: (L.b_res, L.species, L.harmonic))
    return layers


def compute_axial_layer_absorption(
    disp_midplane: ElectrostaticDispersion,
    omega_real: float,
    k_perp0: float,
    k_par: float,
    L_mirror: float,
    *,
    b_max: float = 2.0,
    n_z_total: int = 301,
) -> dict[str, object]:
    """Compute simultaneous WKB single-pass optical depth across thermal cyclotron layers (Check N-7).

    Integrates ``dI/dz = -2 (sum_s kappa_s(z)) I(z)`` and ``dP_s/dz = +2 kappa_s(z) I(z)``
    simultaneously along ``z in [0, L * sqrt(b_max - 1)]`` (``b(z) = 1 + (z/L)^2 <= b_max``)
    with flux-tube scaling ``k_perp(z) = k_perp0 * sqrt(b(z))`` and local ``|d Re(D_th)/d k_par|``.
    Simultaneous integration prevents list-order bias when boron and proton layers overlap,
    and clamps strictly to ``b <= b_max``. Note: fixed-``k_par`` local WKB is a Stage-1 layer
    access diagnostic; full axial ray tracing ``k_par(z)`` belongs to Stage 2.
    """
    B0 = disp_midplane.B0
    dw = 1e-4 * omega_real
    dk = max(1e-4 * abs(k_par), 1e-4)
    dD_dw0 = (
        disp_midplane.D_thermal(complex(omega_real + dw, 0.0), k_perp0, k_par).real
        - disp_midplane.D_thermal(complex(omega_real - dw, 0.0), k_perp0, k_par).real
    ) / (2.0 * dw)
    dD_dkpar0 = (
        disp_midplane.D_thermal(complex(omega_real, 0.0), k_perp0, k_par + dk).real
        - disp_midplane.D_thermal(complex(omega_real, 0.0), k_perp0, max(1e-8, k_par - dk)).real
    ) / (k_par + dk - max(1e-8, k_par - dk))
    v_g_par = -dD_dkpar0 / dD_dw0 if abs(dD_dw0) > 1e-30 else 0.0

    # Collect all thermal-ion layers in [1, b_max]
    thermal_ions = [e.species for e in disp_midplane.entries if e.species.Z > 0 and e.species.role != "energetic"]
    raw_layers: list[tuple[float, str, int, Species]] = []
    for sp in thermal_ions:
        Om0 = sp.omega_c(B0)
        ell_max = int(math.floor(omega_real / Om0 + 1e-12))
        ell_min = max(1, int(math.ceil(omega_real / (Om0 * b_max) - 1e-12)))
        for ell in range(ell_min, ell_max + 1):
            b_res = omega_real / (ell * Om0)
            if 1.0 - 1e-12 <= b_res <= b_max + 1e-12:
                raw_layers.append((max(1.0, b_res), sp.name, ell, sp))
    raw_layers.sort(key=lambda t: t[0])

    # Shared axial grid strictly inside [0, L * sqrt(b_max - 1)] with refined clustering around every layer
    z_max = L_mirror * math.sqrt(max(0.0, b_max - 1.0))
    z_pts = [np.linspace(0.0, z_max, n_z_total)]
    for b_res, _, ell, sp in raw_layers:
        Om0 = sp.omega_c(B0)
        db_dop = abs(k_par) * sp.v_th / (ell * Om0)
        z_lo = L_mirror * math.sqrt(max(0.0, min(b_max, b_res - 4.0 * db_dop) - 1.0))
        z_hi = L_mirror * math.sqrt(max(0.0, min(b_max, b_res + 4.0 * db_dop) - 1.0))
        if z_hi > z_lo + 1e-12:
            z_pts.append(np.linspace(z_lo, z_hi, 41))
    zs = np.unique(np.concatenate(z_pts))

    from scipy.special import ive

    # Evaluate local kappa_{s,ell}(z) = Im(chi_{s,ell}(z)) / |d Re(D_th)/d k_par(z)|
    # Compute local |d Re(D_th)/d k_par| on a coarse axial spline to avoid turning-point blowup
    z_coarse = np.linspace(0.0, z_max, 25)
    dD_dk_coarse = np.empty_like(z_coarse)
    for ic, zc in enumerate(z_coarse):
        bc = 1.0 + (zc / L_mirror) ** 2
        kp_c = k_perp0 * math.sqrt(bc)
        d_loc = ElectrostaticDispersion(
            [e for e in disp_midplane.entries if e.species.role != "energetic"],
            B0 * bc,
            electron_landau_mode=disp_midplane.electron_landau_mode,
            include_finite_beta_e=disp_midplane.include_finite_beta_e,
        )
        dD_dk_coarse[ic] = abs(
            d_loc.D_thermal(complex(omega_real, 0.0), kp_c, k_par + dk).real
            - d_loc.D_thermal(complex(omega_real, 0.0), kp_c, max(1e-8, k_par - dk)).real
        ) / (k_par + dk - max(1e-8, k_par - dk))
    # Guard against turning points (|dD/dk_par| -> 0): flag if it drops below 1% of midplane value
    dD_dk_z = np.interp(zs, z_coarse, dD_dk_coarse)
    dD_floor = max(0.05 * abs(dD_dkpar0), 1e-6)
    turning_point_hit = bool(np.any(dD_dk_z < 0.01 * max(abs(dD_dkpar0), 1e-12)))
    denom_z = np.maximum(dD_dk_z, dD_floor)

    bz = 1.0 + (zs / L_mirror) ** 2
    Bz = B0 * bz
    kpz = k_perp0 * np.sqrt(bz)
    k2z = kpz * kpz + k_par * k_par

    kappa_by_layer: list[np.ndarray] = []
    kappa_by_species: dict[str, np.ndarray] = {sp.name: np.zeros_like(zs) for sp in thermal_ions}

    for b_res, name, ell, sp in raw_layers:
        Om0 = sp.omega_c(B0)
        b_sz = (kpz * sp.v_t / (Om0 * bz)) ** 2
        Omz = Om0 * bz
        gam_ell = ive(ell, b_sz)
        zeta_0 = omega_real / (abs(k_par) * sp.v_th)
        zeta_ell = (omega_real - ell * Omz) / (abs(k_par) * sp.v_th)
        im_chi = (
            (sp.omega_p2 / (k2z * sp.v_t * sp.v_t))
            * gam_ell
            * math.sqrt(math.pi)
            * zeta_0
            * np.exp(-np.minimum(zeta_ell * zeta_ell, 700.0))
        )
        kap = np.maximum(0.0, im_chi / denom_z)
        kappa_by_layer.append(kap)
        kappa_by_species[name] += kap

    # Simultaneous attenuation: I(z) = exp(-2 * int_0^z kappa_tot(z') dz')
    kappa_tot = np.zeros_like(zs)
    for k_sp in kappa_by_species.values():
        kappa_tot += k_sp
    dz = np.diff(zs)
    cum_tau = np.concatenate(([0.0], np.cumsum((kappa_tot[:-1] + kappa_tot[1:]) * dz)))
    I_z = np.exp(-np.minimum(cum_tau, 700.0))

    absorbed_by_species: dict[str, float] = {}
    for name, kap_sp in kappa_by_species.items():
        # Exact trapezoid integral of 2 * kap_sp(z) * I(z) dz
        absorbed_by_species[name] = float(np.trapezoid(2.0 * kap_sp * I_z, zs))

    detailed_layers: list[CyclotronLayer] = []
    for (b_res, name, ell, _), kap in zip(raw_layers, kappa_by_layer):
        tau_l = float(np.trapezoid(2.0 * kap, zs))
        abs_l = float(np.trapezoid(2.0 * kap * I_z, zs))
        detailed_layers.append(
            CyclotronLayer(
                species=name,
                harmonic=ell,
                b_res=b_res,
                z_over_L=math.sqrt(max(0.0, b_res - 1.0)),
                tau_single_pass=tau_l,
                absorbed_fraction=abs_l,
            )
        )

    return {
        "layers": detailed_layers,
        "absorbed_by_species": absorbed_by_species,
        "transmitted_fraction": float(I_z[-1]),
        "v_g_par_midplane": v_g_par,
        "turning_point_warning": turning_point_hit,
    }


# ---------------------------------------------------------------------------
# N-2b: Axial line-averaged growth (Baldwin Eq. 5.21) vs convective loss
# ---------------------------------------------------------------------------


@dataclass
class AxialLineAverageResult:
    """Line-averaged mirror eigenvalue (Baldwin Eq. 5.21) and convective-loss check (N-2b)."""

    L_mirror: float
    omega_local: complex
    omega_line_avg: complex
    gamma_local: float
    gamma_line_avg: float
    ell_res: float          # effective midplane resonance length [m]
    v_g_par: float          # midplane parallel group velocity [m/s]
    gamma_convective: float # |v_g_par| / ell_res [rad/s]
    converged: bool
    rel_residual: float
    survives_convective: bool
    z_max_avg: float


def compute_axial_line_averaged_growth(
    entries: Sequence[DispersionSpecies],
    B0: float,
    omega_local: complex,
    k_perp0: float,
    k_par: float,
    L_mirror: float,
    *,
    electron_landau_mode: str = "cutoff_c",
    include_finite_beta_e: bool = False,
    n_z: int = 25,
    z_max_frac: float = 0.20,
    rel_tol: float = 1e-8,
) -> AxialLineAverageResult:
    """Solve Baldwin Eq. (5.21) line-averaged dispersion along ``b(z) = 1 + (z/L)^2`` (Check N-2b).

    Uses a fixed axial integration window ``z in [0, z_max_frac * L_mirror]`` (decoupled from
    the seed growth rate so convergence in ``n_z`` and ``z_max_frac`` is clean and testable),
    with strict root convergence verification (``converged`` & ``rel_residual < rel_tol``)
    required before ``survives_convective`` can be True.
    """
    omega_r = float(omega_local.real)
    gamma_loc = float(omega_local.imag)

    # Midplane parallel group velocity v_g_par = -(d Re D / d k_par) / (d Re D / d omega)
    disp0 = ElectrostaticDispersion(
        entries,
        B0,
        electron_landau_mode=electron_landau_mode,  # type: ignore[arg-type]
        include_finite_beta_e=include_finite_beta_e,
    )
    dw = max(1e-4 * abs(omega_r), 1e-2)
    dk = max(1e-3 * abs(k_par), 1e-4) if abs(k_par) > 0.0 else 1e-2
    dD_dw = (
        disp0.D(complex(omega_r + dw, max(gamma_loc, 0.0)), k_perp0, k_par).real
        - disp0.D(complex(omega_r - dw, max(gamma_loc, 0.0)), k_perp0, k_par).real
    ) / (2.0 * dw)
    kp_plus = k_par + dk
    kp_minus = max(0.0, k_par - dk)
    dD_dkpar = (
        disp0.D(complex(omega_r, max(gamma_loc, 0.0)), k_perp0, kp_plus).real
        - disp0.D(complex(omega_r, max(gamma_loc, 0.0)), k_perp0, kp_minus).real
    ) / (kp_plus - kp_minus)
    v_g_par = -dD_dkpar / dD_dw if abs(dD_dw) > 1e-30 else 0.0

    # Effective midplane resonance length ell_res = 2 * L * sqrt(delta_b_res)
    alpha_vpar = 0.0
    for e in entries:
        if e.species.role == "energetic" and e.dist is not None:
            if hasattr(e.dist, "v_th_par"):
                alpha_vpar = float(getattr(e.dist, "v_th_par"))
            elif hasattr(e.dist, "moments"):
                m = e.dist.moments(e.species.mass)
                alpha_vpar = math.sqrt(max(2.0 * m["v_par2"], 0.0))
    db_res = max(abs(gamma_loc) / max(omega_r, 1.0), abs(k_par) * alpha_vpar / max(omega_r, 1.0), 1e-4)
    ell_res = 2.0 * L_mirror * math.sqrt(min(db_res, 1.0))

    # Fixed axial domain z in [0, z_max_frac * L_mirror] (independent of seed gamma!)
    z_max = z_max_frac * L_mirror
    nodes, weights = np.polynomial.legendre.leggauss(n_z)
    zs = 0.5 * z_max * (nodes + 1.0)
    wz = 0.5 * z_max * weights / z_max  # normalized so sum(wz) = 1

    # Pre-instantiate local dispersion objects at each axial quadrature node z_i
    local_disps: list[tuple[ElectrostaticDispersion, float]] = []
    for zv in zs:
        bz = 1.0 + (zv / L_mirror) ** 2
        kpz = k_perp0 * math.sqrt(bz)
        d_i = ElectrostaticDispersion(
            entries,
            B0 * bz,
            electron_landau_mode=electron_landau_mode,  # type: ignore[arg-type]
            include_finite_beta_e=include_finite_beta_e,
        )
        local_disps.append((d_i, kpz))

    def D_line_avg_and_scale(w: complex) -> tuple[complex, float]:
        acc = 0.0j
        scale_acc = 1.0
        for wi, (d_i, kpz) in zip(wz, local_disps):
            chi_m, _ = d_i.species_susceptibilities_and_currents(w, kpz, k_par)
            acc += wi * (1.0 + sum(chi_m.values()))
            scale_acc += wi * sum(abs(v) for v in chi_m.values())
        return acc, scale_acc

    # Validated Muller solve for D_line_avg(omega) = 0 with finite guards & strict convergence
    p0 = omega_local - 1e-3 * abs(omega_r)
    p1 = omega_local + 1j * max(0.2 * abs(gamma_loc), 1e-4 * abs(omega_r))
    p2 = omega_local
    f0, _ = D_line_avg_and_scale(p0)
    f1, _ = D_line_avg_and_scale(p1)
    f2, s2 = D_line_avg_and_scale(p2)

    converged = False
    rel_res = math.inf
    if all(math.isfinite(v.real) and math.isfinite(v.imag) for v in (f0, f1, f2)):
        for _ in range(50):
            rel_res = abs(f2) / max(s2, 1.0)
            if rel_res < rel_tol:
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
            if abs(step) > 0.1 * abs(omega_r):
                step *= 0.1 * abs(omega_r) / abs(step)
            p_new = p2 + step
            f_new, s_new = D_line_avg_and_scale(p_new)
            if not (math.isfinite(f_new.real) and math.isfinite(f_new.imag)):
                recovered = False
                for alpha in (0.5, 0.25, 0.1):
                    p_try = p2 + alpha * step
                    f_try, s_try = D_line_avg_and_scale(p_try)
                    if math.isfinite(f_try.real) and math.isfinite(f_try.imag):
                        p_new, f_new, s_new = p_try, f_try, s_try
                        recovered = True
                        break
                if not recovered:
                    break
            p0, f0 = p1, f1
            p1, f1 = p2, f2
            p2, f2, s2 = p_new, f_new, s_new

    if math.isfinite(f2.real) and math.isfinite(f2.imag):
        rel_res = abs(f2) / max(s2, 1.0)
        if rel_res < max(rel_tol * 10.0, 1e-7):
            converged = True

    gamma_line = float(p2.imag) if converged else 0.0
    gamma_conv = abs(v_g_par) / max(ell_res, 1e-12)
    survives = bool(converged and (gamma_line > gamma_conv) and (gamma_line > 0.0))
    return AxialLineAverageResult(
        L_mirror=L_mirror,
        omega_local=omega_local,
        omega_line_avg=complex(p2),
        gamma_local=gamma_loc,
        gamma_line_avg=gamma_line,
        ell_res=ell_res,
        v_g_par=v_g_par,
        gamma_convective=gamma_conv,
        converged=converged,
        rel_residual=float(rel_res),
        survives_convective=survives,
        z_max_avg=z_max,
    )


def rotation_coriolis_detuning(Omega_p: float, Omega_E: float, mass_mode: MassMode = "real") -> dict[str, float]:
    """Deferred Stage-2 diagnostic (Hook S-d): Coriolis harmonic shift ``2 Omega_tilde_alpha - Omega_tilde_p``.

    In a rotating mirror (Fetterman & Fisch 2008 Eq. 2), ``Omega_tilde_s = Omega_s + 2 Omega_E``
    is species-independent, so ``2 Omega_tilde_alpha - Omega_tilde_p = (2 Omega_alpha - Omega_p) + 2 Omega_E``.
    Logged for Stage 2; not folded into Stage-1 static-mirror G4 root solves.
    """
    sp_p = make_species("p", 1.0, mass_mode=mass_mode)
    sp_a = make_species("alpha", 1.0, mass_mode=mass_mode)
    ratio = sp_a.omega_c(1.0) / sp_p.omega_c(1.0)
    mass_defect = (2.0 * ratio - 1.0) * Omega_p
    total_shift = mass_defect + 2.0 * Omega_E
    return {
        "mass_defect_rad_s": mass_defect,
        "mass_defect_over_Omega_p": 2.0 * ratio - 1.0,
        "coriolis_shift_rad_s": 2.0 * Omega_E,
        "total_detuning_over_Omega_p": total_shift / Omega_p,
        "deferred_to_stage2": 1.0,
    }
