"""Gate G2: Finite k_par convergence, Langmuir damping, superluminal cutoff, and independent J.E* closure."""

from __future__ import annotations

import math
import numpy as np

from opentrap.disp_es import DispersionSpecies, ElectrostaticDispersion
from opentrap.dist import ColdRingDistribution, GyrotropicGrid, SeparableGaussianRing
from opentrap.species import C_LIGHT, check_quasineutrality, make_species


def test_g2_langmuir_landau_damping():
    """Reproduce exact Landau-damped Langmuir root omega/omega_pe = 1.4156 - 0.1534i (+-2e-4) at k * lambda_D = 0.5."""
    sp_e = make_species("e", 1.0e18, T_eV=100.0, mass_mode="real")
    lam_D = sp_e.lambda_D()
    k_par = 0.5 / lam_D
    # Unmagnetized limit: tiny B0 with k_perp = 0 (Gamma_0(0) = 1, Gamma_{n>=1}(0) = 0 -> exact 1D Langmuir!)
    disp = ElectrostaticDispersion([sp_e], B0=1e-4, electron_landau_mode="nonrel")
    res = disp.solve_root(complex(1.4 * sp_e.omega_p, -0.15 * sp_e.omega_p), k_perp=0.0, k_par=k_par, rel_tol=1e-13)
    assert res.converged
    assert res.rel_residual < 1e-12
    w_norm = res.omega / sp_e.omega_p
    assert abs(w_norm.real - 1.4156) < 2e-4, f"Langmuir Re = {w_norm.real:.6f}"
    assert abs(w_norm.imag - (-0.1534)) < 2e-4, f"Langmuir Im = {w_norm.imag:.6f}"


def test_g2_kpar_to_zero_convergence_isolated_branch():
    """On an isolated tracked branch away from a pole, finite-k_par converges to k_par=0 to < 1e-8."""
    # Hot proton + boron + electron + Gaussian-ring alpha at 10 T, 300 keV
    n_p = 8.5e19
    n_B = 0.176 * n_p
    n_a = 2.0e18
    n_e = n_p + 5.0 * n_B + 2.0 * n_a
    sp_p = make_species("p", n_p, T_eV=300e3, mass_mode="real")
    sp_B = make_species("B11", n_B, T_eV=300e3, mass_mode="real")
    sp_e = make_species("e", n_e, T_eV=150e3, mass_mode="real")
    sp_a = make_species("alpha", n_a, T_eV=0.0, mass_mode="real", role="energetic")
    check_quasineutrality([sp_p, sp_B, sp_e, sp_a])
    dist_a = SeparableGaussianRing.from_energy_and_spreads(2.9e6, sp_a.mass, perp_frac=0.25, par_frac=0.50, n_perp=200)

    disp = ElectrostaticDispersion(
        [
            DispersionSpecies(sp_p),
            DispersionSpecies(sp_B),
            DispersionSpecies(sp_e),
            DispersionSpecies(sp_a, dist=dist_a),
        ],
        B0=10.0,
        electron_landau_mode="cutoff_c",
    )
    Om_p = sp_p.omega_c(10.0)
    k_perp = 120.0
    # Evaluate away from exact cyclotron poles (omega = 1.43 * Om_p + 0.02i * Om_p)
    w_probe = complex(1.43 * Om_p, 0.02 * Om_p)
    D_zero = disp.D(w_probe, k_perp, 0.0)
    D_tiny = disp.D(w_probe, k_perp, 1e-4)
    rel_diff = abs(D_tiny - D_zero) / max(abs(D_zero), 1.0)
    assert rel_diff < 1e-8, f"k_par -> 0 convergence failed: rel_diff = {rel_diff:.3e}"

    # Also test root convergence on an isolated thermal IBW branch (k_perp * rho_p ~ 2..15 -> 350..2500 m^-1 at 10 T, 300 keV)
    disp_th = ElectrostaticDispersion([sp_p, sp_B, sp_e], B0=10.0, electron_landau_mode="cutoff_c")
    rho_p = sp_p.rho_t(10.0)
    k_stars = disp_th.find_thermal_ibw_k_star(1.5 * Om_p, 1.0 / rho_p, 18.0 / rho_p, k_par=0.0, n_scan=300)
    assert len(k_stars) >= 1
    k_iso = k_stars[0]
    r0 = disp_th.solve_root(complex(1.5 * Om_p, 0.0), k_iso, 0.0, rel_tol=1e-13)
    r_tiny = disp_th.solve_root(r0.omega, k_iso, 1e-4, rel_tol=1e-13)
    assert r0.converged and r_tiny.converged
    assert abs(r_tiny.omega - r0.omega) / abs(r0.omega) < 1e-8


def test_g2_independent_current_moment_and_passivity():
    """Verify 0.5 Re(J_s . E*) matches Re[-i omega chi_s] to < 1e-10 and Maxwellian real-omega passivity."""
    n_p = 8.5e19
    n_B = 0.176 * n_p
    n_a = 2.0e18
    n_e = n_p + 5.0 * n_B + 2.0 * n_a
    sp_p = make_species("p", n_p, T_eV=300e3, mass_mode="real")
    sp_B = make_species("B11", n_B, T_eV=300e3, mass_mode="real")
    sp_e = make_species("e", n_e, T_eV=150e3, mass_mode="real")
    sp_a = make_species("alpha", n_a, T_eV=0.0, mass_mode="real", role="energetic")

    for dist_a in [
        ColdRingDistribution.from_energy_eV(2.9e6, sp_a.mass),
        SeparableGaussianRing.from_energy_and_spreads(2.9e6, sp_a.mass, 0.25, 0.50, n_perp=200),
    ]:
        disp = ElectrostaticDispersion(
            [
                DispersionSpecies(sp_p),
                DispersionSpecies(sp_B),
                DispersionSpecies(sp_e),
                DispersionSpecies(sp_a, dist=dist_a),
            ],
            B0=10.0,
            electron_landau_mode="cutoff_c",
        )
        Om_p = sp_p.omega_c(10.0)
        for k_par in (0.0, 0.3, 6.0):
            pb = disp.power_balance(complex(1.51 * Om_p, 0.008 * Om_p), k_perp=150.0, k_par=k_par)
            assert pb["moment_rel_diff"] < 1e-10, f"J.E* mismatch: {pb['moment_rel_diff']:.3e} (k_par={k_par})"

    # Real-frequency forcing (gamma = 0) passivity: every Maxwellian species absorbs >= 0 power!
    disp_th = ElectrostaticDispersion([sp_p, sp_B, sp_e], B0=10.0, electron_landau_mode="cutoff_c")
    Om_p = sp_p.omega_c(10.0)
    for k_par in (0.3, 4.0, 8.0, 15.0):
        for mult in (0.8, 1.02, 1.5, 2.3, 3.5):
            pb = disp_th.power_balance(complex(mult * Om_p, 0.0), k_perp=150.0, k_par=k_par)
            p_map = pb["P_over_2WE_chi"]
            assert isinstance(p_map, dict)
            for name, val in p_map.items():
                assert val >= -1e-12, f"Passivity violated for {name}: P={val:.3e} at mult={mult}, k_par={k_par}"


def test_g2_superluminal_relativistic_electron_cutoff():
    """Verify electron_landau_mode='cutoff_c' zeroes electron Landau damping for omega/k_par >= c."""
    sp_e = make_species("e", 1.6e20, T_eV=150e3, mass_mode="real")
    B0 = 10.0
    # 3 Omega_alpha at 10 T is ~1.45e9 rad/s -> omega / c = 4.83 m^-1
    omega_real = 1.45e9
    k_par_super = 1.0   # omega / k_par = 4.83 c (superluminal!)
    k_par_sub = 8.0     # omega / k_par = 0.60 c (subluminal!)

    disp_nonrel = ElectrostaticDispersion([sp_e], B0, electron_landau_mode="nonrel")
    disp_cutoff = ElectrostaticDispersion([sp_e], B0, electron_landau_mode="cutoff_c")

    chi_nr_sup, _ = disp_nonrel.species_susceptibilities_and_currents(complex(omega_real, 0.0), 150.0, k_par_super)
    chi_co_sup, _ = disp_cutoff.species_susceptibilities_and_currents(complex(omega_real, 0.0), 150.0, k_par_super)
    chi_co_sub, _ = disp_cutoff.species_susceptibilities_and_currents(complex(omega_real, 0.0), 150.0, k_par_sub)

    # Non-relativistic has huge unphysical superluminal damping at 150 keV (v_th = 0.77 c),
    # whereas cutoff_c has identically zero imaginary part at gamma = 0!
    assert abs(chi_co_sup["e"].imag) < 1e-14, f"Superluminal Im(chi_e) = {chi_co_sup['e'].imag:.3e}"
    # Below c, cutoff_c retains finite electron Landau damping
    assert chi_co_sub["e"].imag > 1e-3, f"Subluminal Im(chi_e) unexpectedly tiny: {chi_co_sub['e'].imag:.3e}"
    # Check that non-relativistic indeed had spurious superluminal damping at k_par = 4.0 (omega/k_par = 1.21 c)
    chi_nr_1p2c, _ = disp_nonrel.species_susceptibilities_and_currents(complex(omega_real, 0.0), 150.0, 4.0)
    chi_co_1p2c, _ = disp_cutoff.species_susceptibilities_and_currents(complex(omega_real, 0.0), 150.0, 4.0)
    assert chi_nr_1p2c["e"].imag > 1e-2
    assert abs(chi_co_1p2c["e"].imag) < 1e-14


def test_g2_gyrotropic_grid_matches_analytic_separable():
    """Verify general 2D GyrotropicGrid Cauchy integrator reproduces SeparableGaussianRing with O(dv^2) convergence."""
    sp_a = make_species("alpha", 2.0e18, T_eV=0.0, mass_mode="real", role="energetic")
    sep = SeparableGaussianRing.from_energy_and_spreads(2.9e6, sp_a.mass, 0.25, 0.50, n_perp=160)
    grid_coarse = sep.to_grid(n_par=201, n_par_sigma=6.0)
    grid_fine = sep.to_grid(n_par=401, n_par_sigma=6.0)
    assert abs(grid_fine.norm() - 1.0) < 1e-7

    disp_sep = ElectrostaticDispersion([DispersionSpecies(sp_a, dist=sep)], B0=10.0)
    disp_coarse = ElectrostaticDispersion([DispersionSpecies(sp_a, dist=grid_coarse)], B0=10.0)
    disp_fine = ElectrostaticDispersion([DispersionSpecies(sp_a, dist=grid_fine)], B0=10.0)
    Om_a = sp_a.omega_c(10.0)

    for k_par in (0.0, 0.3, 2.0):
        w = complex(3.01 * Om_a, 0.02 * Om_a)
        c_sep, _ = disp_sep.species_susceptibilities_and_currents(w, 150.0, k_par)
        c_c, _ = disp_coarse.species_susceptibilities_and_currents(w, 150.0, k_par)
        c_f, _ = disp_fine.species_susceptibilities_and_currents(w, 150.0, k_par)
        rel_c = abs(c_c["alpha"] - c_sep["alpha"]) / max(abs(c_sep["alpha"]), 1e-12)
        rel_f = abs(c_f["alpha"] - c_sep["alpha"]) / max(abs(c_sep["alpha"]), 1e-12)
        assert rel_f < 1e-4, f"GyrotropicGrid vs Separable mismatch: rel={rel_f:.3e} at k_par={k_par}"
        if k_par > 0.0:
            # Verify ~4x error drop when doubling n_par (2nd-order convergence)
            assert rel_f < 0.35 * rel_c, f"Expected O(dv^2) convergence: coarse={rel_c:.3e}, fine={rel_f:.3e}"

    # Sol audit regression: far-field cauchy_pwlinear stability down to tiny k_par = 1e-5
    w_far = complex(3.15 * Om_a, 0.02 * Om_a)
    c0, _ = disp_fine.species_susceptibilities_and_currents(w_far, 150.0, 0.0)
    ct, _ = disp_fine.species_susceptibilities_and_currents(w_far, 150.0, 1e-5)
    assert abs(ct["alpha"] - c0["alpha"]) / max(abs(c0["alpha"]), 1e-12) < 1e-8


def test_g2_sol_audit_n2_double_pole_and_juttner_gamma3():
    """Verify Sol High audit fixes: (1) N-2 grad-B double-pole term matches direct df/dv_perp;
    (2) relativistic 1D Juttner parallel susceptibility includes exact <gamma^-3> longitudinal inertia.
    """
    from opentrap.specfun import bessel_jn_range, juttner_1d_grid, juttner_1d_superluminal_chi_par_factor, one_plus_zeta_Z, plasma_Z
    from opentrap.species import E_CHARGE, M_ELECTRON

    # 1. N-2 double-pole check: compare integration-by-parts (with omega_d' double-pole term)
    # against direct evaluation of +(omega_p^2 / k^2) int 2 pi v_perp dv_perp (n Om / v_perp)(df/dv_perp) J_n^2 / d
    sp_a = make_species("alpha", 2.0e18, T_eV=0.0, mass_mode="real", role="energetic")
    sep_base = SeparableGaussianRing.from_energy_and_spreads(2.9e6, sp_a.mass, 0.25, 0.50, n_perp=240)
    # Use 7.5 sigma cutoff so boundary term exp(-7.5^2/2) ~ 6e-13 is below 1e-11
    sep = SeparableGaussianRing(sep_base.v_h0, sep_base.sigma_perp, sep_base.v_th_par, n_perp=240, n_sigma_cut=7.5)
    B0 = 10.0
    Om = sp_a.omega_c(B0)
    L_B = 5.0
    k_perp = 150.0
    disp = ElectrostaticDispersion([DispersionSpecies(sp_a, dist=sep, L_B_grad=L_B, n_max=30)], B0)

    vp, wp, fp = sep.perp_grid_and_weights()
    dfp_dvp = -((vp - sep.v_h0) / (sep.sigma_perp ** 2)) * fp
    lam = k_perp * vp / Om
    jn, _ = bessel_jn_range(30, lam)
    jn2 = jn * jn
    w_d = k_perp * (vp * vp) / (2.0 * Om * L_B)
    n_pos = np.arange(1, 31, dtype=np.float64)
    nOm = n_pos * Om

    for k_par in (0.0, 1.0):
        w = complex(3.02 * Om, 0.03 * Om)
        chi_code, _ = disp.species_susceptibilities_and_currents(w, k_perp, k_par)
        w_eff = w - w_d[None, :]
        k2 = k_perp * k_perp + k_par * k_par
        if k_par == 0.0:
            # Direct (no integration by parts): +(omega_p^2 / k^2) sum_{n>=1} int 2 pi dv_perp dfp_dvp * J_n^2 * (2 n^2 Om^2 / (w_eff^2 - n^2 Om^2))
            direct = (sp_a.omega_p2 / k2) * np.sum(
                (2.0 * (nOm[:, None] ** 2) / (w_eff * w_eff - nOm[:, None] ** 2))
                * jn2[1:] * (2.0 * math.pi * wp * dfp_dvp)[None, :]
            )
        else:
            v_th = sep.v_th_par
            zp = (w_eff - nOm[:, None]) / (k_par * v_th)
            zm = (w_eff + nOm[:, None]) / (k_par * v_th)
            z0 = w_eff[0] / (k_par * v_th)
            # Direct perp term: int (n Om) (df/dv_perp) J_n^2 * [ -Z(z_n)/(k_par v_th) ] -> pairing +n,-n: -(n Om)/(k_par v_th) * (Z_p - Z_m)
            c_perp_dir = np.sum(
                -(nOm[:, None] / (k_par * v_th)) * (plasma_Z(zp) - plasma_Z(zm))
                * jn2[1:] * (2.0 * math.pi * wp * dfp_dvp)[None, :]
            )
            c_par_dir = (2.0 / (v_th * v_th)) * (
                np.sum(one_plus_zeta_Z(z0) * jn2[0] * (2.0 * math.pi * vp * wp * fp))
                + np.sum((one_plus_zeta_Z(zp) + one_plus_zeta_Z(zm)) * jn2[1:] * (2.0 * math.pi * vp * wp * fp)[None, :])
            )
            direct = (sp_a.omega_p2 / k2) * (c_perp_dir + c_par_dir)
        rel = abs(chi_code["alpha"] - direct) / abs(direct)
        assert rel < 1e-10, f"N-2 double-pole mismatch at k_par={k_par}: rel={rel:.3e}"

    # 2. Relativistic 1D Juttner <gamma^-3> inertia limit check
    T_e = 150e3
    theta = round((T_e * E_CHARGE) / (M_ELECTRON * C_LIGHT * C_LIGHT), 12)
    beta, wf = juttner_1d_grid(theta, n_quad=96)
    mean_inv_gamma3 = float(np.sum(wf * ((1.0 - beta * beta) ** 1.5)))
    assert 0.55 < mean_inv_gamma3 < 0.75  # ~0.65 at 150 keV (vs 1.0 non-relativistic!)
    w_big = complex(1e12, 0.0)
    k_small = 1.0  # w / (k c) = 3335 >> 1
    got = juttner_1d_superluminal_chi_par_factor(w_big, k_small, T_e, C_LIGHT, M_ELECTRON, E_CHARGE)
    ref = -(k_small ** 2 / (w_big ** 2)) * mean_inv_gamma3
    assert abs(got - ref) / abs(ref) < 1e-6
