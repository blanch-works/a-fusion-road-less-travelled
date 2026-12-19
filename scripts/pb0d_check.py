"""Independent 0-D thermal p-B11 power-balance verification (Checks N-11 & N-12).

Rebuilds the Ochs, Kolmes, Mlodik, Rubin & Fisch (2022, Phys. Rev. E 106, 055215;
2024 Erratum PRE 109, 049901) thermal (chi = 0) four-equation power balance from
STAGE1_SUPPORT_DIGEST.md §1.1 & §1.5 to independently verify:
  1. Non-fitted paper anchors: T_b/T_e = 310/163 keV (eta=0, 13% B), tau_E* = 555 s (eta=0, 15% B),
     T_b/T_e = 280/150 keV & tau_E* = 174 s (eta=1->p, 15% B), tau_E* = 257 s (eta=0.5->p).
  2. Boron-lean ignition cliff (n_B/n_p <= 0.075 never ignites; core burn window [0.125, 0.225]).
  3. Boron-Capture vs electron-heating penalty (1.85x gain for 100% boron vs 12.6x steeper electron slope).
  4. Check N-12: stability of the linear surrogate P_L/P_F and merit proxy M = 1 - 0.46 f_B - 5.8 f_e
     across n_B/n_p in {0.125, 0.176, 0.225}.

Default form: the 2024 erratum (x^2 term in Eq. 16, phi_k(0) = 1.178, calibration
tau_E*0 = 459 s). The original Eq. (16) stays selectable as "as first published" with
include_x2_erratum=False (phi_k(0) = 1.160, calibration 458 s).
"""

from __future__ import annotations

from dataclasses import dataclass
import math
import sys
import numpy as np
from scipy.integrate import quad
from scipy.interpolate import PchipInterpolator
from scipy.optimize import root

from opentrap.dist import pb11_birth_spectrum
from opentrap.falpha_semi import slp

E_CHARGE = 1.602176634e-19
E_F_EV = 8.7e6
M_P = 1.0
M_B = 11.0
M_A = 4.0
Z_P = 1.0
Z_B = 5.0
Z_A = 2.0

# Reactivity shape <sigma v>(T_eff) from Ochs 2022 Fig. 3 (15% B, n_i = 1e14 cm^-3):
# P_F [W/cm^3] = 0.62, 0.86, 0.98, 1.08, 1.10 at T_p = 200, 300, 400, 600, 700 keV,
# plus smooth low-T tail (100, 150 keV from Sikora-Weller / Nevins-Swain ratio).
_T_KNOTS_KEV = np.array([100.0, 150.0, 200.0, 250.0, 300.0, 350.0, 400.0, 500.0, 600.0, 700.0])
_SV_SHAPE = np.array([0.16, 0.42, 0.62 / 0.86, 0.76 / 0.86, 1.00, 0.925 / 0.86, 0.98 / 0.86, 1.045 / 0.86, 1.08 / 0.86, 1.10 / 0.86])
_SV_INTERP = PchipInterpolator(_T_KNOTS_KEV, _SV_SHAPE)


def rel_factor_R(T_e_eV: float) -> float:
    """Ochs Eq. (A7) relativistic correction factor R(x) with corrected exponent sign (Catch O-4)."""
    x = T_e_eV / 511.0e3
    num = (1.0 + 2.0 * x + 2.0 * x * x) * math.sqrt(0.5 * math.pi * (x ** 3))
    # Integral_0^inf t^2 exp(-(sqrt(1+t^2) - 1)/x) dt
    denom, _ = quad(lambda t: (t * t) * math.exp(-(math.sqrt(1.0 + t * t) - 1.0) / x), 0.0, np.inf, epsrel=1e-11)
    return num / denom


def coulomb_logs_nrl(n_p: float, n_b: float, n_e: float, T_p_eV: float, T_b_eV: float, T_e_eV: float) -> dict[str, float]:
    """NRL Plasma Formulary Coulomb logarithms (cm^-3, eV) matching Mesa Dame / Ochs regime (~20-25)."""
    # Ion-ion (thermal p-B)
    lam_pb = 23.0 - math.log(
        (Z_P * Z_B * (M_P + M_B) / (M_P * T_b_eV + M_B * T_p_eV))
        * math.sqrt(n_p * Z_P ** 2 / T_p_eV + n_b * Z_B ** 2 / T_b_eV)
    )
    # Electron-ion (high T_e > 10 Z^2 eV)
    lam_pe = 24.0 - math.log(math.sqrt(n_e) / T_e_eV)
    lam_be = 24.0 - math.log(math.sqrt(n_e) / T_e_eV)
    # Fast alpha (~2.9 MeV) on ions and electrons (Mesa Dame Table 1 gives ~25.15, 24.53, 23.45)
    lam_ap = 25.15
    lam_ab = 24.53
    lam_ae = 23.45
    return {
        "pb": lam_pb,
        "pe": lam_pe,
        "be": lam_be,
        "ap": lam_ap,
        "ab": lam_ab,
        "ae": lam_ae,
    }


def bremsstrahlung_eV_cm3_s(
    n_p: float, n_b: float, n_e: float, T_e_eV: float, *, include_x2_erratum: bool = True
) -> float:
    """Ochs Eq. (16) relativistic bremsstrahlung power density [eV cm^-3 s^-1]."""
    x = T_e_eV / 511.0e3
    z_eff = (n_p * Z_P ** 2 + n_b * Z_B ** 2) / n_e
    x2_term = (x * x) if include_x2_erratum else 0.0
    bracket = z_eff * (1.0 + 1.78 * (x ** 1.34)) + 2.12 * x * (1.0 + 1.1 * x + x2_term - 1.25 * (x ** 2.5))
    return 7.56e-11 * (n_e * n_e) * math.sqrt(x) * bracket


def alpha_collisional_partition(
    n_p: float,
    n_b: float,
    n_e: float,
    T_p_eV: float,
    T_b_eV: float,
    T_e_eV: float,
    R_rel: float,
    logs: dict[str, float],
    *,
    spectrum_kind: str = "flat_secondary",
) -> tuple[float, float, float]:
    """Ochs Appendix C Eq. (C1) collisional alpha slowing-down partition (alpha_p0, alpha_b0, alpha_e0)."""
    T_i = 0.5 * (T_p_eV + T_b_eV)
    E_min = 1.5 * T_i

    # Energy grid for slowing-down inner integral (0.3 MeV to 5.4 MeV)
    E_grid = np.linspace(E_min, 5.4e6, 220)
    # Evaluate K_ap, K_ab, K_ae (with common n_alpha factored out) on E_grid.
    # NOTE (Catch O-2): Eq. (A3) prints m_f^(+1/2) in error; exact NRL/Landau slowing down uses m_f^(-1/2)
    # (which is required to recover Ochs Eq. 31 and gives a factor-of-4 correction for alpha particles).
    def k_ai(Z_i: float, m_i: float, n_i: float, T_i_eV: float, lam: float, E: np.ndarray) -> np.ndarray:
        k0 = 9.0e-8 * (Z_A ** 2) * (Z_i ** 2) * lam * (M_A ** -0.5) * (E ** -1.5) * n_i
        x = (m_i / M_A) * (E / T_i_eV)
        phi = np.asarray(slp(np.sqrt(x)), dtype=np.float64)
        phi_p = (2.0 / math.sqrt(math.pi)) * np.sqrt(x) * np.exp(-x)
        return 2.0 * k0 * ((M_A / m_i) * phi - phi_p)

    Kap = k_ai(Z_P, M_P, n_p, T_p_eV, logs["ap"], E_grid)
    Kab = k_ai(Z_B, M_B, n_b, T_b_eV, logs["ab"], E_grid)
    Kae = (
        1.6e-9 * (Z_A ** 2) * logs["ae"] * n_e * R_rel
        * (2.0 / M_A * (T_e_eV ** -1.5) - 3.0 / M_A * (T_e_eV ** -0.5) / E_grid)
    )
    # Do not clip individual signed stopping terms before summing (preserves exact energy transfer
    # near E_min = 1.5 T_i where a hotter species can slightly heat the slowing alpha).
    Ktot = np.maximum(Kap + Kab + Kae, 1e-300)
    frac_p = Kap / Ktot
    frac_b = Kab / Ktot
    frac_e = Kae / Ktot

    # Cumulative integrals from E_min to E_a0
    dE = np.diff(E_grid)
    cum_p = np.concatenate(([0.0], np.cumsum(0.5 * (frac_p[:-1] + frac_p[1:]) * dE)))
    cum_b = np.concatenate(([0.0], np.cumsum(0.5 * (frac_b[:-1] + frac_b[1:]) * dE)))
    cum_e = np.concatenate(([0.0], np.cumsum(0.5 * (frac_e[:-1] + frac_e[1:]) * dE)))

    if spectrum_kind == "delta_2p9":
        E0 = 2.9e6 + E_min
        idx = int(np.clip(np.searchsorted(E_grid, E0), 1, len(E_grid) - 1))
        w = (E0 - E_grid[idx - 1]) / (E_grid[idx] - E_grid[idx - 1])
        ap = (1 - w) * cum_p[idx - 1] + w * cum_p[idx]
        ab = (1 - w) * cum_b[idx - 1] + w * cum_b[idx]
        ae = (1 - w) * cum_e[idx - 1] + w * cum_e[idx]
        denom = E0 - E_min
        return float(ap / denom), float(ab / denom), float(ae / denom)

    # Shifted broad spectrum S_alpha(E_a0 - 3 T_i / 2)
    E_birth_MeV = (E_grid - E_min) * 1e-6
    mask = E_birth_MeV > 0.05
    pdf = np.zeros_like(E_grid)
    pdf[mask] = pb11_birth_spectrum(E_birth_MeV[mask], kind=spectrum_kind)  # type: ignore[arg-type]
    denom = float(np.trapezoid(pdf * (E_grid - E_min), E_grid))
    ap = float(np.trapezoid(pdf * cum_p, E_grid)) / denom
    ab = float(np.trapezoid(pdf * cum_b, E_grid)) / denom
    ae = float(np.trapezoid(pdf * cum_e, E_grid)) / denom
    return ap, ab, ae


@dataclass
class PointResult:
    ignited: bool
    nB_over_np: float
    nB_over_ni: float
    T_p_keV: float
    T_b_keV: float
    T_e_keV: float
    P_F_W_cm3: float
    P_B_W_cm3: float
    margin_PL_over_PF: float
    tau_E_star_s: float
    alpha0: tuple[float, float, float]


def solve_pb0d_point(
    nB_over_np: float,
    T_p_keV: float,
    *,
    eta_alpha: float = 0.0,
    split: tuple[float, float, float] = (1.0, 0.0, 0.0),
    sv_ef_300: float = 4.20e-9,
    n_i_cm3: float = 1.0e14,
    include_x2_erratum: bool = True,
    spectrum_kind: str = "flat_secondary",
) -> PointResult:
    """Solve steady-state Eqs. (13)-(15) for (T_b, T_e) and tau_E* at fixed (n_B/n_p, T_p)."""
    n_p = n_i_cm3 / (1.0 + nB_over_np)
    n_b = n_p * nB_over_np
    n_e = n_p + Z_B * n_b
    T_p_eV = T_p_keV * 1e3
    f_p, f_B, f_e = split

    def _phi_k(Tp_keV: float) -> float:
        # Ochs Appendix B piecewise-linear kinetic enhancement factor (erratum retunes phi_k(0)=1.178 vs 1.16)
        phi0 = 1.178 if include_x2_erratum else 1.160
        return 1.0 + (phi0 - 1.0) * max(0.0, 1.0 - Tp_keV / 700.0)

    phi_k_300 = _phi_k(300.0)

    def residual(vec: np.ndarray) -> np.ndarray:
        T_b_eV = max(vec[0] * 1e3, 20e3)
        T_e_eV = max(vec[1] * 1e3, 20e3)
        T_eff_keV = (11.0 * T_p_keV + T_b_eV * 1e-3) / 12.0
        sv_ef = sv_ef_300 * (_phi_k(T_p_keV) / phi_k_300) * float(_SV_INTERP(np.clip(T_eff_keV, 100.0, 700.0)))
        K_Fp = n_p * n_b * (sv_ef / E_F_EV)
        P_F = E_F_EV * K_Fp
        P_alpha = P_F + 1.5 * K_Fp * (T_p_eV + T_b_eV)
        P_B = bremsstrahlung_eV_cm3_s(n_p, n_b, n_e, T_e_eV, include_x2_erratum=include_x2_erratum)
        P_L = P_F - P_B

        R_rel = rel_factor_R(T_e_eV)
        logs = coulomb_logs_nrl(n_p, n_b, n_e, T_p_eV, T_b_eV, T_e_eV)
        ap0, ab0, ae0 = alpha_collisional_partition(
            n_p, n_b, n_e, T_p_eV, T_b_eV, T_e_eV, R_rel, logs, spectrum_kind=spectrum_kind
        )
        alpha_b = (1.0 - eta_alpha) * ab0 + eta_alpha * f_B
        alpha_e = (1.0 - eta_alpha) * ae0 + eta_alpha * f_e

        K_pb = (
            2.1e-7 * (Z_P ** 2) * (Z_B ** 2) * math.sqrt(M_P * M_B) * logs["pb"] * n_p * n_b
            / ((M_P * T_b_eV + M_B * T_p_eV) ** 1.5)
        )
        K_pe = 4.8e-9 * (Z_P ** 2) * logs["pe"] * n_p * n_e * R_rel / (M_P * (T_e_eV ** 1.5))
        K_be = 4.8e-9 * (Z_B ** 2) * logs["be"] * n_b * n_e * R_rel / (M_B * (T_e_eV ** 1.5))

        gamma_b = (n_b * T_b_eV) / (n_p * T_p_eV + n_b * T_b_eV)

        # Eq. (14) boron balance and Eq. (15) electron balance, normalized by P_F
        r_b = (K_pb * (T_p_eV - T_b_eV) + K_be * (T_e_eV - T_b_eV) - 1.5 * K_Fp * T_b_eV + alpha_b * P_alpha - gamma_b * P_L) / P_F
        r_e = (K_pe * (T_p_eV - T_e_eV) + K_be * (T_b_eV - T_e_eV) - P_B + alpha_e * P_alpha) / P_F
        return np.array([r_b, r_e], dtype=np.float64)

    sol = root(residual, np.array([T_p_keV, 0.52 * T_p_keV]), method="hybr", tol=1e-11)
    T_b_keV, T_e_keV = float(sol.x[0]), float(sol.x[1])
    T_b_eV, T_e_eV = T_b_keV * 1e3, T_e_keV * 1e3

    T_eff_keV = (11.0 * T_p_keV + T_b_keV) / 12.0
    sv_ef = sv_ef_300 * (_phi_k(T_p_keV) / phi_k_300) * float(_SV_INTERP(np.clip(T_eff_keV, 100.0, 700.0)))
    K_Fp = n_p * n_b * (sv_ef / E_F_EV)
    P_F = E_F_EV * K_Fp
    P_B = bremsstrahlung_eV_cm3_s(n_p, n_b, n_e, T_e_eV, include_x2_erratum=include_x2_erratum)
    P_L = P_F - P_B
    U_K = 1.5 * (n_p * T_p_eV + n_b * T_b_eV + n_e * T_e_eV)
    margin = P_L / P_F
    ignited = (P_L > 0.0) and sol.success and (float(np.max(np.abs(sol.fun))) < 1e-7)
    tau_E = (U_K / P_L) if ignited else math.inf

    R_rel = rel_factor_R(T_e_eV)
    logs = coulomb_logs_nrl(n_p, n_b, n_e, T_p_eV, T_b_eV, T_e_eV)
    a0 = alpha_collisional_partition(n_p, n_b, n_e, T_p_eV, T_b_eV, T_e_eV, R_rel, logs, spectrum_kind=spectrum_kind)

    return PointResult(
        ignited=ignited,
        nB_over_np=nB_over_np,
        nB_over_ni=n_b / n_i_cm3,
        T_p_keV=T_p_keV,
        T_b_keV=T_b_keV,
        T_e_keV=T_e_keV,
        P_F_W_cm3=P_F * E_CHARGE,
        P_B_W_cm3=P_B * E_CHARGE,
        margin_PL_over_PF=margin,
        tau_E_star_s=tau_E,
        alpha0=a0,
    )


def calibrate_sv_ef_300(*, include_x2_erratum: bool = True, spectrum_kind: str = "flat_secondary") -> float:
    """Calibrate one constant E_F <sigma v>(300 keV) so tau_E*(13% B, eta=0, 300 keV) = 459 s (erratum; 458 s as first published)."""
    from scipy.optimize import brentq

    nB_over_np_13 = 0.13 / 0.87
    target_tau = 459.0 if include_x2_erratum else 458.0

    def obj(sv: float) -> float:
        res = solve_pb0d_point(
            nB_over_np_13,
            300.0,
            eta_alpha=0.0,
            sv_ef_300=sv,
            include_x2_erratum=include_x2_erratum,
            spectrum_kind=spectrum_kind,
        )
        return (1.0 / res.tau_E_star_s if res.ignited else -1.0) - 1.0 / target_tau

    return float(brentq(obj, 3.6e-9, 5.2e-9, xtol=1e-14))


def main() -> None:
    print("=== N-11 Verification: Ochs et al. (2022) 0-D Thermal p-B11 Power Balance ===")
    for label, erratum in [("Eq. (16) as first published (PRE 106, 2022)", False), ("Erratum Eq. (16) (+x^2, PRE 109 049901, 2024) [default]", True)]:
        sv = calibrate_sv_ef_300(include_x2_erratum=erratum, spectrum_kind="flat_secondary")
        print(f"\n--- {label} | Calibrated E_F<sv>(300 keV) = {sv:.4e} eV cm^3/s ---")
        p_13_0 = solve_pb0d_point(0.13 / 0.87, 300.0, eta_alpha=0.0, sv_ef_300=sv, include_x2_erratum=erratum)
        p_15_0 = solve_pb0d_point(0.15 / 0.85, 300.0, eta_alpha=0.0, sv_ef_300=sv, include_x2_erratum=erratum)
        p_15_05 = solve_pb0d_point(0.15 / 0.85, 300.0, eta_alpha=0.5, split=(1, 0, 0), sv_ef_300=sv, include_x2_erratum=erratum)
        p_15_1p = solve_pb0d_point(0.15 / 0.85, 300.0, eta_alpha=1.0, split=(1, 0, 0), sv_ef_300=sv, include_x2_erratum=erratum)
        p_15_1B = solve_pb0d_point(0.15 / 0.85, 300.0, eta_alpha=1.0, split=(0, 1, 0), sv_ef_300=sv, include_x2_erratum=erratum)

        print(f"  13% B, eta=0    : T_b={p_13_0.T_b_keV:.1f}, T_e={p_13_0.T_e_keV:.1f} keV | P_F={p_13_0.P_F_W_cm3:.3f}, P_B={p_13_0.P_B_W_cm3:.3f} W/cm^3 | tau_E*={p_13_0.tau_E_star_s:.1f} s | alpha0={tuple(round(x,3) for x in p_13_0.alpha0)}")
        print(f"  15% B, eta=0    : T_b={p_15_0.T_b_keV:.1f}, T_e={p_15_0.T_e_keV:.1f} keV | margin={100*p_15_0.margin_PL_over_PF:.2f}% | tau_E*={p_15_0.tau_E_star_s:.1f} s")
        print(f"  15% B, eta=0.5>p: T_b={p_15_05.T_b_keV:.1f}, T_e={p_15_05.T_e_keV:.1f} keV | margin={100*p_15_05.margin_PL_over_PF:.2f}% | tau_E*={p_15_05.tau_E_star_s:.1f} s")
        print(f"  15% B, eta=1->p : T_b={p_15_1p.T_b_keV:.1f}, T_e={p_15_1p.T_e_keV:.1f} keV | margin={100*p_15_1p.margin_PL_over_PF:.2f}% | tau_E*={p_15_1p.tau_E_star_s:.1f} s (gain={p_13_0.tau_E_star_s/p_15_1p.tau_E_star_s:.2f}x)")
        print(f"  15% B, eta=1->B : T_b={p_15_1B.T_b_keV:.1f}, T_e={p_15_1B.T_e_keV:.1f} keV | margin={100*p_15_1B.margin_PL_over_PF:.2f}% | tau_E*={p_15_1B.tau_E_star_s:.1f} s (gain={p_13_0.tau_E_star_s/p_15_1B.tau_E_star_s:.2f}x, B/p={p_15_1B.tau_E_star_s/p_15_1p.tau_E_star_s:.2f})")

        # Erratum check: thermonuclear (eta=0, 13% B) optimum T_p and T_e there (erratum: ~290 keV, T_e 163 -> 159 keV)
        scan = [(tp, solve_pb0d_point(0.13 / 0.87, tp, eta_alpha=0.0, sv_ef_300=sv, include_x2_erratum=erratum)) for tp in range(270, 332, 5)]
        tp_best, p_best = min(scan, key=lambda s: s[1].tau_E_star_s if s[1].ignited else float("inf"))
        p_290 = dict(scan)[290]
        print(f"  13% B, eta=0 T_p scan 270-330 keV: optimum T_p={tp_best} keV (tau_E*={p_best.tau_E_star_s:.1f} s, T_e={p_best.T_e_keV:.1f} keV); at T_p=290: T_e={p_290.T_e_keV:.1f} keV, tau_E*={p_290.tau_E_star_s:.1f} s")
        fit = lambda eta, chi, t0: t0 / (1 + eta ** 1.24 * ((1.78 + 3.86 * chi ** 1.14) if erratum else (1.72 + 3.85 * chi ** 1.15)))
        print(f"  Eq. (26) fit ({'erratum' if erratum else 'as first published'}): eta=0.5,chi=0 -> {fit(0.5, 0, 459.0 if erratum else 458.0):.1f} s; eta=1,chi=0 -> {fit(1.0, 0, 459.0 if erratum else 458.0):.1f} s; eta=1,chi=1 -> {fit(1.0, 1, 459.0 if erratum else 458.0):.1f} s")

    # Detailed tables: the default (erratum) form, or the original with --as-first-published
    erratum_tables = "--as-first-published" not in sys.argv[1:]
    sv = calibrate_sv_ef_300(include_x2_erratum=erratum_tables, spectrum_kind="flat_secondary")
    print(f"\n=== Boron-Lean Cliff Table (T_p = 300 keV) [{'erratum' if erratum_tables else 'as first published'}] ===")
    print(f"{'nB/np':>7} {'nB/ni':>7} {'eta=0':>12} {'eta=1->p':>12} {'eta=1->B':>12} {'TB/Tp(p/B)':>15} {'Te/Tp(p/B)':>15}")
    for r in (0.05, 0.075, 0.10, 0.125, 0.1494, 0.1765, 0.20, 0.225, 0.25, 0.30):
        p0 = solve_pb0d_point(r, 300.0, eta_alpha=0.0, sv_ef_300=sv, include_x2_erratum=erratum_tables)
        pp = solve_pb0d_point(r, 300.0, eta_alpha=1.0, split=(1, 0, 0), sv_ef_300=sv, include_x2_erratum=erratum_tables)
        pb = solve_pb0d_point(r, 300.0, eta_alpha=1.0, split=(0, 1, 0), sv_ef_300=sv, include_x2_erratum=erratum_tables)
        s0 = f"{p0.tau_E_star_s:5.0f}({100*p0.margin_PL_over_PF:+.1f}%)" if p0.ignited else f"NO({100*p0.margin_PL_over_PF:+.1f}%)"
        sp = f"{pp.tau_E_star_s:5.0f}({100*pp.margin_PL_over_PF:+.1f}%)" if pp.ignited else f"NO({100*pp.margin_PL_over_PF:+.1f}%)"
        sb = f"{pb.tau_E_star_s:5.0f}({100*pb.margin_PL_over_PF:+.1f}%)" if pb.ignited else f"NO({100*pb.margin_PL_over_PF:+.1f}%)"
        print(f"{r:7.4f} {100*r/(1+r):6.1f}% {s0:>12} {sp:>12} {sb:>12} {pp.T_b_keV/300:.2f}/{pb.T_b_keV/300:.2f}      {pp.T_e_keV/300:.2f}/{pb.T_e_keV/300:.2f}")

    # Check N-12: Linear surrogate stability across n_B/n_p = 0.125, 0.176, 0.225
    print("\n=== Check N-12: Surrogate P_L/P_F [%] = m0 + eta * (a_p - c_B f_B - c_e f_e) & M = 1 - k_B f_B - k_e f_e ===")
    for r in (0.125, 0.1765, 0.225):
        m0 = 100.0 * solve_pb0d_point(r, 300.0, eta_alpha=0.0, sv_ef_300=sv, include_x2_erratum=erratum_tables).margin_PL_over_PF
        mp = 100.0 * solve_pb0d_point(r, 300.0, eta_alpha=1.0, split=(1, 0, 0), sv_ef_300=sv, include_x2_erratum=erratum_tables).margin_PL_over_PF
        mB = 100.0 * solve_pb0d_point(r, 300.0, eta_alpha=1.0, split=(0, 1, 0), sv_ef_300=sv, include_x2_erratum=erratum_tables).margin_PL_over_PF
        me10 = 100.0 * solve_pb0d_point(r, 300.0, eta_alpha=1.0, split=(0.9, 0.0, 0.1), sv_ef_300=sv, include_x2_erratum=erratum_tables).margin_PL_over_PF
        a_p = mp - m0
        c_B = mp - mB
        c_e = (mp - me10) / 0.1
        k_B = c_B / a_p
        k_e = c_e / a_p
        print(
            f"  nB/np={r:.4f}: m0={m0:.2f}%, a_p={a_p:.2f}%, c_B={c_B:.2f}%, c_e={c_e:.1f}% "
            f"=> M = 1 - {k_B:.3f} f_B - {k_e:.2f} f_e  (e/B penalty ratio = {k_e/k_B:.1f}x)"
        )


if __name__ == "__main__":
    main()
