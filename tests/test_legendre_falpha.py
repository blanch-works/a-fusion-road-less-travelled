"""Gate G3: Exact Dirichlet Legendre mirror pitch modes (MF-001) & Rosenbluth-Landau Eq. (7) (MF-002)."""

from __future__ import annotations

import math
import numpy as np

from opentrap.falpha_semi import (
    BackgroundCollisionalSpecies,
    apply_tridiag,
    asymptotic_Z_perp_eq8,
    build_chang_cooper_radial_matrix,
    mesa_dame_dt_backgrounds,
    mesa_dame_pb11_backgrounds,
    mesa_dame_table1_coefficients,
    mesa_dame_wkb_lambda0,
    rosenbluth_eq7_coeffs,
    solve_dirichlet_legendre,
    solve_mirror_falpha,
    solve_tridiag_implicit_step,
)
from opentrap.species import make_species


def test_g3_exact_analytical_R_3_over_2():
    """Astra's exact analytical benchmark: R = 3/2 -> lambda_0 = 6.00000000, eigenfunction = 1 - 3 mu^2."""
    res = solve_dirichlet_legendre(1.5, n_modes=4, n_basis=48)
    assert abs(res.eigenvalues[0] - 6.0) < 1e-10, f"R=3/2 lambda_0 = {res.eigenvalues[0]:.12f}"

    # Verify normalized eigenfunction matches C * (1 - 3 mu^2) on [-mu_b, mu_b]
    mu = np.linspace(-res.mu_b * 0.999, res.mu_b * 0.999, 201)
    psi0 = res.eval_modes(mu, n_modes=1)[:, 0]
    exact = 1.0 - 3.0 * (mu ** 2)
    # Normalize exact to match psi0(0)
    exact_scaled = exact * (psi0[100] / exact[100])
    assert np.max(np.abs(psi0 - exact_scaled)) < 1e-11


def test_g3_mf001_8digit_references_and_wkb_discrepancy():
    """Gate G3 / N-15 / MF-001: match 8-digit references to < 1e-6 and prove Mesa Dame WKB error."""
    refs = {
        2.0: 3.47673320,
        5.0: 1.45744868,
        6.0: 1.30285103,
        50.0: 0.57097113,
    }
    expected_wkb_err = {2.0: 0.15, 5.0: 0.38, 6.0: 0.43, 50.0: 1.12}
    for R, lam_ref in refs.items():
        res = solve_dirichlet_legendre(R, n_modes=4, n_basis=56)
        lam0 = float(res.eigenvalues[0])
        assert abs(lam0 - lam_ref) < 1e-6, f"R={R}: got {lam0:.8f} vs ref {lam_ref:.8f}"
        # Verify MF-001 WKB overestimate (+15%, +38%, +43%, +112%)
        wkb = mesa_dame_wkb_lambda0(R)
        rel_wkb_err = (wkb - lam0) / lam0
        assert abs(rel_wkb_err - expected_wkb_err[R]) < 0.015, (
            f"R={R}: WKB rel err = {rel_wkb_err:.4f} vs expected {expected_wkb_err[R]:.2f}"
        )


def test_g3_baldwin_large_R_monotone_convergence():
    """Hook B-2 / N-15: lambda_0 * ln(R) / 2 -> 1+ monotonically for R = 10..10^6."""
    R_vals = [10.0, 1e2, 1e3, 1e4, 1e5, 1e6]
    fable_refs = {10.0: 1.1526, 1e2: 1.1052, 1e3: 1.0778, 1e4: 1.0610}
    ratios = []
    for R in R_vals:
        res = solve_dirichlet_legendre(R, n_modes=2, n_basis=64)
        ratio = float(res.eigenvalues[0]) * math.log(R) / 2.0
        ratios.append(ratio)
        assert ratio > 1.0, f"R={R}: ratio={ratio:.6f} must approach 1 from above"
        if R in fable_refs:
            assert abs(ratio - fable_refs[R]) < 2e-4, f"R={R}: got {ratio:.5f} vs {fable_refs[R]:.4f}"
    # Strictly monotonically decreasing toward 1
    for i in range(len(ratios) - 1):
        assert ratios[i] > ratios[i + 1], f"Not monotone: {ratios}"


def test_g3_n16_maxwellian_zero_flux_and_conservation():
    """Check N-16(a) + Gate G3 conservation: exact discrete Maxwellian zero-flux and particle balance < 1e-12."""
    # Single Maxwellian field species at T_b = 300 keV -> steady state of Eq. (7) is exp(-x^2 T_a / T_b)
    T_a = 2.9e6
    T_b = 300e3
    alpha = make_species("alpha", 1e18, T_eV=T_a, mass_mode="real", role="energetic")
    proton = make_species("p", 1e20, T_eV=T_b, mass_mode="real")
    bgs = [BackgroundCollisionalSpecies(proton, 25.0)]

    x_faces = np.linspace(0.05, 1.5, 161)
    xc, V, sub, diag, sup = build_chang_cooper_radial_matrix(
        x_faces, alpha, T_a, bgs, zero_flux_inner=True, zero_flux_outer=True
    )
    g_maxw = np.exp(-(xc ** 2) * (T_a / T_b))
    Lg = apply_tridiag(sub, diag, sup, g_maxw)
    max_flux_err = float(np.max(np.abs(Lg))) / max(float(np.max(np.abs(diag * g_maxw))), 1e-30)
    assert max_flux_err < 1e-12, f"Maxwellian zero-flux error = {max_flux_err:.3e}"

    # Conservation test with absorbing loss-cone sink + source:
    # Exact discrete balance: sum V_j (g_new - g_old)/dt + sum V_j sink_j g_new = sum V_j S_j
    _, _, nu_mu = rosenbluth_eq7_coeffs(xc, alpha, T_a, bgs)
    eig = solve_dirichlet_legendre(5.0, n_modes=1)
    sink = float(eig.eigenvalues[0]) * nu_mu
    source = np.exp(-((xc - 1.0) / 0.05) ** 2)
    source /= float(np.sum(V * source))  # total source = 1.0 particle / s

    g = np.zeros_like(xc)
    dt = 0.05
    for _ in range(10):
        g_new = solve_tridiag_implicit_step(sub, diag, sup, sink, g, source, dt)
        d_inv_dt = float(np.sum(V * (g_new - g))) / dt
        outward_flux = float(np.sum(V * sink * g_new))
        src_rate = float(np.sum(V * source))
        balance_err = abs(src_rate - (d_inv_dt + outward_flux)) / src_rate
        assert balance_err < 1e-12, f"Conservation error = {balance_err:.3e}"
        g = g_new


def test_g3_n16_mesa_dame_table1_reproduction():
    """Check N-16(b): reproduce Mesa Dame Table 1 (p-B11 and D-T) with integer mass ratios."""
    # p-B11 Table 1
    alpha, T_a, bgs = mesa_dame_pb11_backgrounds(mass_mode="integer_mp")
    c = mesa_dame_table1_coefficients(alpha, T_a, bgs)
    assert abs(c["Z_i_par"] - 9.6667) < 5e-4
    assert abs(c["Z_i_perp"] - 9.1924) < 5e-4
    assert abs(c["Z_e_par"] - 2.3616) < 2e-3
    assert abs(c["Z_e_perp"] - 0.1222) < 2e-4
    assert abs(c["tau_i0"] - 22.953) / 22.953 < 5e-3
    assert abs(c["tau_e0"] - 187.90) / 187.90 < 5e-3

    # D-T Table 1
    alpha_dt, T_a_dt, bgs_dt = mesa_dame_dt_backgrounds(mass_mode="integer_mp")
    c_dt = mesa_dame_table1_coefficients(alpha_dt, T_a_dt, bgs_dt)
    assert abs(c_dt["Z_i_par"] - 233.33) / 233.33 < 1e-3
    assert abs(c_dt["Z_i_perp"] - 140.14) / 140.14 < 1e-3
    assert abs(c_dt["Z_e_par"] - 3819.5) / 3819.5 < 2e-3
    assert abs(c_dt["Z_e_perp"] - 16.369) / 16.369 < 2e-3
    assert abs(c_dt["tau_i0"] - 2114.3) / 2114.3 < 5e-3
    assert abs(c_dt["tau_e0"] - 129.16) / 129.16 < 5e-3


def test_g3_mf002_eq8_antidiffusion_vs_eq7_positive():
    """MF-002 regression: Eq. (8) Z_perp(x) turns negative below x ~ 0.233 for p-B11 while Eq. (7) stays > 0."""
    alpha, T_a, bgs = mesa_dame_pb11_backgrounds(mass_mode="integer_mp")
    c = mesa_dame_table1_coefficients(alpha, T_a, bgs)

    x_grid = np.linspace(0.01, 1.2, 500)
    z_perp_eq8 = asymptotic_Z_perp_eq8(x_grid, c["Z_i_perp"], c["Z_e_perp"])
    # Find zero crossing of Eq. (8) Z_perp
    idx_flip = int(np.argmax(z_perp_eq8 > 0.0))
    x_zero = float(x_grid[idx_flip])
    assert abs(x_zero - 0.233) < 0.005, f"MF-002 zero crossing x={x_zero:.4f} vs 0.233"
    assert float(asymptotic_Z_perp_eq8(0.20, c["Z_i_perp"], c["Z_e_perp"])) < 0.0

    # Full Eq. (7) pitch-angle diffusion rate nu_mu(x) stays strictly positive everywhere!
    _, D_x, nu_mu = rosenbluth_eq7_coeffs(x_grid, alpha, T_a, bgs)
    assert np.all(D_x > 0.0)
    assert np.all(nu_mu > 0.0)


def test_g3_mirror_falpha_three_birth_spectra_export():
    """Verify solve_mirror_falpha builds clean normalized GyrotropicGrid with exact 4-term particle closure."""
    alpha, T_a, bgs = mesa_dame_pb11_backgrounds(mass_mode="real")
    for kind in ("delta_2p9", "flat_secondary", "end_peaked"):
        res = solve_mirror_falpha(5.0, alpha, T_a, bgs, birth_kind=kind, n_modes=10, n_x=140, n_mu=81)
        assert 0.0 < res.prompt_loss_fraction < 0.2
        # Exact 4-term conservation ledger: prompt + gradual + direct inner thermalized + unresolved_source == 1.0!
        total_ledger = (
            res.prompt_loss_fraction
            + res.gradual_loss_fraction
            + res.thermalized_fraction
            + res.unresolved_source_fraction
        )
        assert abs(total_ledger - 1.0) < 1e-11, f"4-term particle ledger = {total_ledger:.12f}"
        assert res.unresolved_source_fraction < 0.03
        grid = res.to_gyrotropic_grid(n_perp=100, n_par=121)
        assert abs(grid.norm() - 1.0) < 1e-10
        m = grid.moments(alpha.mass)
        assert m["anisotropy_ratio"] > 1.2, f"Mirror loss cone must create T_perp > T_par, got {m}"
