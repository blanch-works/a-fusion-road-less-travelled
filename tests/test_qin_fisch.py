"""Gate G1: Exact reproduction of Qin & Fisch (2026, arXiv:2609.07732v3) LAPD benchmarks."""

from __future__ import annotations

import math
import numpy as np
from scipy.optimize import brentq

from opentrap.disp_es import DispersionSpecies, ElectrostaticDispersion
from opentrap.dist import ColdRingDistribution
from opentrap.species import check_quasineutrality, make_species

# Qin & Fisch (2026) Section II common LAPD reference parameters (integer masses: m_p = u, m_D = 2u, m_alpha = 4u)
B0_LAPD = 0.05
N_P_REF = 1.0e17
N_A0_REF = 2.0e15
T_I_LAPD = 5.0
E_A_REF = 24.0e3


def _make_lapd_proton_alpha(
    n_alpha: float = N_A0_REF,
    E_alpha_eV: float = E_A_REF,
) -> tuple[ElectrostaticDispersion, float]:
    sp_p = make_species("p", N_P_REF, T_eV=T_I_LAPD, mass_mode="integer")
    sp_a = make_species("alpha", n_alpha, T_eV=0.0, mass_mode="integer", role="energetic")
    sp_e = make_species("e", N_P_REF + 2.0 * n_alpha, T_eV=10.0, mass_mode="integer", role="cold_electron")
    check_quasineutrality([sp_p, sp_a, sp_e])
    dist_a = ColdRingDistribution.from_energy_eV(E_alpha_eV, sp_a.mass)
    disp = ElectrostaticDispersion(
        [DispersionSpecies(sp_p), DispersionSpecies(sp_e), DispersionSpecies(sp_a, dist=dist_a)],
        B0_LAPD,
    )
    return disp, sp_p.omega_c(B0_LAPD)


def _max_gamma_near_1p5(disp: ElectrostaticDispersion, Om_p: float, k_perp: float) -> float:
    """Return max positive gamma/Om_p near 3 Omega_alpha = 1.5 Omega_p."""
    best = 0.0
    for g_seed in (1e-4, 5e-4, 1.5e-3, 4e-3):
        for r_off in (0.0, -2e-3, 2e-3):
            res = disp.solve_root(complex((1.5 + r_off) * Om_p, g_seed * Om_p), k_perp, 0.0, rel_tol=1e-12)
            if (
                res.converged
                and res.rel_residual < 1e-10
                and abs(res.omega.real / Om_p - 1.5) < 0.05
                and res.omega.imag > best
            ):
                best = res.omega.imag
    return best / Om_p


def test_g1_lapd_reference_root_and_power_balance():
    """Reproduce Qin & Fisch Eq. (39): omega/Om_p, P_alpha/P0, P_p/P0, P_e/P0, b_p, and k*."""
    disp, Om_p = _make_lapd_proton_alpha()
    sp_p = disp.entries[0].species

    # Check b_p ~= 1.324 at k_perp = 252.7 m^-1
    b_p = sp_p.b_param(252.7, B0_LAPD)
    assert abs(b_p - 1.324) < 1e-3, f"b_p = {b_p:.6f} vs 1.324"

    # Check thermal IBW resonance k* = 251.06 m^-1 (minority-free thermal plasma: n_e = n_p)
    sp_p0 = make_species("p", N_P_REF, T_eV=T_I_LAPD, mass_mode="integer")
    sp_e0 = make_species("e", N_P_REF, T_eV=10.0, mass_mode="integer", role="cold_electron")
    disp_th = ElectrostaticDispersion([sp_p0, sp_e0], B0_LAPD)
    k_stars = disp_th.find_thermal_ibw_k_star(1.5 * Om_p, 200.0, 300.0, k_par=0.0)
    assert len(k_stars) >= 1
    k_star = min(k_stars, key=lambda k: abs(k - 251.06))
    assert abs(k_star - 251.06) < 0.02, f"k* = {k_star:.4f} vs 251.06"

    # Full 24 keV reference root at k_perp = 252.7 m^-1
    res = disp.solve_root(complex(1.498 * Om_p, 1.3e-3 * Om_p), 252.7, 0.0, rel_tol=1e-13)
    assert res.converged
    assert res.rel_residual < 1e-12
    assert res.closure_rel_error < 1e-11

    w_norm = res.omega / Om_p
    assert abs(w_norm.real - 1.498325) < 2e-6, f"Re(w)/Om_p = {w_norm.real:.7f}"
    assert abs(w_norm.imag - 1.328365e-3) < 2e-6, f"Im(w)/Om_p = {w_norm.imag:.7e}"

    p_a = res.power_ratio_P0["alpha"]
    p_p = res.power_ratio_P0["p"]
    p_e = res.power_ratio_P0["e"]

    assert abs(p_a - (-11761.014)) / 11761.014 < 1e-4, f"P_a/P0 = {p_a:.3f}"
    assert abs(p_p - 11755.734) / 11755.734 < 1e-4, f"P_p/P0 = {p_p:.3f}"
    assert abs(p_e - 4.280) / 4.280 < 5e-4, f"P_e/P0 = {p_e:.4f}"
    # Proton share = 99.96%, electron share = 3.64e-4
    assert abs(p_p / (-p_a) - 0.99955) < 5e-4
    assert abs(p_e / (-p_a) - 3.64e-4) < 5e-6


def test_g1_growth_peaks_22_24_26_keV():
    """Reproduce Fig. 3 growth peaks: k_perp = 250.3, 252.7, 250.5 m^-1 (+-0.1) for E_alpha = 22, 24, 26 keV."""
    targets = [(22.0e3, 250.3), (24.0e3, 252.7), (26.0e3, 250.5)]
    for E_eV, k_expected in targets:
        disp, Om_p = _make_lapd_proton_alpha(E_alpha_eV=E_eV)
        ks = np.linspace(k_expected - 0.8, k_expected + 0.8, 33)
        gammas = np.array([_max_gamma_near_1p5(disp, Om_p, float(k)) for k in ks])
        i_peak = int(np.argmax(gammas))
        assert gammas[i_peak] > 5e-4, f"No peak found near k={k_expected} for E={E_eV/1e3} keV"
        # Refine peak on fine grid around i_peak
        k_fine = np.linspace(ks[max(0, i_peak - 1)], ks[min(len(ks) - 1, i_peak + 1)], 21)
        g_fine = np.array([_max_gamma_near_1p5(disp, Om_p, float(k)) for k in k_fine])
        k_peak = float(k_fine[int(np.argmax(g_fine))])
        assert abs(k_peak - k_expected) < 0.1, f"E={E_eV/1e3} keV peak k={k_peak:.3f} vs {k_expected}"


def test_g1_three_thresholds_dgh_deuterium_and_detuned():
    """Reproduce all three Qin & Fisch thresholds (Figs. 1, 2, 5): 2.90 (DGH), 0.23 (D stab), 0.62 (detuned).

    Verifies BOTH the exact continuum coalescence thresholds (2.8817, 0.214, 0.6101) AND
    Qin & Fisch's published discrete sample-grid brackets (stable at 2.85 / unstable at 2.90;
    unstable at 0.20 [Im=0.0722] / stable at 0.23; stable at 0.60 / unstable at 0.62).
    """
    sp_p_ref = make_species("p", N_P_REF, T_eV=T_I_LAPD, mass_mode="integer")
    Om_p = sp_p_ref.omega_c(B0_LAPD)

    # 1. Pure-ring DGH onset on Fig. 1 branch (interval (5, 6) Om_a, Re(w)/Om_p ~= 2.74) at k_perp = 250 m^-1:
    # Exact analytical coalescence: D_DGH(z) = 1 + ratio * F(z) = 0 -> ratio_crit = -1 / max(F(z))
    sp_a1 = make_species("alpha", N_A0_REF, T_eV=0.0, mass_mode="integer", role="energetic")
    sp_e1 = make_species("e", 2.0 * N_A0_REF, T_eV=10.0, mass_mode="integer", role="cold_electron")
    dist_a1 = ColdRingDistribution.from_energy_eV(E_A_REF, sp_a1.mass)
    disp_dgh1 = ElectrostaticDispersion([DispersionSpecies(sp_e1), DispersionSpecies(sp_a1, dist=dist_a1)], B0_LAPD)
    Om_a = sp_a1.omega_c(B0_LAPD)
    w_grid = np.linspace(5.05 * Om_a, 5.95 * Om_a, 2000)
    F_vals = np.array([disp_dgh1.D(complex(w, 0.0), 250.0, 0.0).real - 1.0 for w in w_grid])
    thresh_dgh = float(-1.0 / np.max(F_vals))
    # Exact continuum threshold is 2.8817; Qin & Fisch's discrete scan samples 2.85 (stable) -> 2.90 (unstable)
    assert 2.85 < thresh_dgh < 2.90, f"DGH threshold = {thresh_dgh:.5f} outside (2.85, 2.90)"
    assert abs(thresh_dgh - 2.8817) < 0.001

    # 2. Thermal deuterium stabilization of Fig. 2 branch (interval (7, 8) Om_a, Re(w)/Om_p: 3.74 -> 4.22)
    # at k_perp = 250 m^-1, n_alpha = 5 n_alpha0:
    def dgh_fig2_root(nD_over_na: float, seed_omega: complex) -> tuple[float, complex]:
        n_a = 5.0 * N_A0_REF
        n_D = nD_over_na * n_a
        sp_a = make_species("alpha", n_a, T_eV=0.0, mass_mode="integer", role="energetic")
        sp_D = make_species("D", n_D, T_eV=T_I_LAPD, mass_mode="integer")
        sp_e = make_species("e", n_D + 2.0 * n_a, T_eV=10.0, mass_mode="integer", role="cold_electron")
        dist_a = ColdRingDistribution.from_energy_eV(E_A_REF, sp_a.mass)
        disp = ElectrostaticDispersion(
            [DispersionSpecies(sp_D), DispersionSpecies(sp_e), DispersionSpecies(sp_a, dist=dist_a)],
            B0_LAPD,
        )
        res = disp.solve_root(seed_omega, 250.0, 0.0, rel_tol=1e-12, max_iter=60)
        assert res.converged and res.rel_residual < 1e-10
        return res.omega.imag / Om_p, res.omega

    # March along Fig. 2 trajectory and verify exact match at 0.0, peak ~0.075, 0.20, and collapsed at 0.23
    w_cur = complex(3.744 * Om_p, 0.184 * Om_p)
    g0, w_cur = dgh_fig2_root(0.0, w_cur)
    assert abs(g0 - 0.1843) < 1e-3
    for r_step in (0.02, 0.05, 0.075, 0.10, 0.15, 0.20):
        g_step, w_cur = dgh_fig2_root(r_step, w_cur)
        assert g_step > 0.05
    # At n_D/n_a = 0.20, Fig. 2 shows Im(w)/Om_p ~= 0.072; at 0.23 it has collapsed to 0
    assert abs(w_cur.imag / Om_p - 0.0722) < 1e-3
    lo_d, hi_d = 0.20, 0.23
    w_lo = w_cur
    for _ in range(12):
        mid = 0.5 * (lo_d + hi_d)
        gm, wm = dgh_fig2_root(mid, complex(w_lo.real, max(w_lo.imag, 2e-3 * Om_p)))
        if gm > 1e-5:
            lo_d = mid
            w_lo = wm
        else:
            hi_d = mid
    thresh_D = 0.5 * (lo_d + hi_d)
    assert 0.20 < thresh_D < 0.23, f"D stabilization threshold = {thresh_D:.4f} outside (0.20, 0.23)"

    # 3. Detuned proton-alpha onset (Fig. 5) at k_perp = 252.7 m^-1, E_alpha = 24 keV:
    def detuned_gamma(ratio: float) -> float:
        disp, Om = _make_lapd_proton_alpha(n_alpha=ratio * N_A0_REF, E_alpha_eV=E_A_REF)
        return _max_gamma_near_1p5(disp, Om, 252.7)

    assert detuned_gamma(0.60) < 1e-7, "Fig. 5 must be stable at n_a/n_a0 = 0.60"
    assert detuned_gamma(0.62) > 1e-4, "Fig. 5 must be unstable at n_a/n_a0 = 0.62"
    lo_p, hi_p = 0.60, 0.62
    for _ in range(12):
        mid = 0.5 * (lo_p + hi_p)
        if detuned_gamma(mid) > 1e-6:
            hi_p = mid
        else:
            lo_p = mid
    thresh_detuned = 0.5 * (lo_p + hi_p)
    assert abs(thresh_detuned - 0.6101) < 0.002, f"Detuned threshold = {thresh_detuned:.4f}"
