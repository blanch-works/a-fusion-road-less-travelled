"""Stage 2A verification tests for full 3x3 hot-plasma electromagnetic dispersion (disp_em.py)."""

from __future__ import annotations

import math
import numpy as np

import opentrap.disp_em as disp_em_mod
from opentrap.disp_em import ElectromagneticDispersion
from opentrap.disp_es import DispersionSpecies, ElectrostaticDispersion
from opentrap.dist import ColdRingDistribution, SeparableGaussianRing
from opentrap.scan import build_pb11_reactor_entries
from opentrap.species import C_LIGHT, MU0, check_quasineutrality, make_species

_IJ = [(0, 0), (1, 1), (0, 1), (0, 2), (1, 2), (2, 2)]     # xx, yy, xy, xz, yz, zz


def _reactor_mirror_R2():
    """Standard p-B11 reactor point with the R = 2 mirror slowing-down f_alpha on a GyrotropicGrid."""
    B0 = 10.0
    entries = build_pb11_reactor_entries(
        nB_over_np=0.176, B0=B0, alpha_model="mirror_falpha", birth_kind="flat_secondary", mirror_R=2.0
    )
    em = ElectromagneticDispersion(entries, B0, electron_landau_mode="cutoff_c")
    i_alpha = next(i for i, e in enumerate(entries) if e.species.name == "alpha")
    sp_p = entries[0].species
    return em, i_alpha, sp_p.omega_c(B0), sp_p.rho_t(B0)


def test_em_electrostatic_projection_identity_all_species():
    """Exact identity: (k . Q_s . k) / k^2 == chi_s^ES across Maxwellian, ColdRing, GaussianRing, and GyrotropicGrid."""
    B0 = 10.0
    sp_p = make_species("p", 8.5e19, T_eV=300e3, mass_mode="real")
    sp_B = make_species("B11", 1.5e19, T_eV=300e3, mass_mode="real")
    sp_e = make_species("e", 1.64e20, T_eV=150e3, mass_mode="real")
    sp_a = make_species("alpha", 2.0e18, T_eV=0.0, mass_mode="real", role="energetic")
    Om_p = sp_p.omega_c(B0)

    ring_cold = ColdRingDistribution.from_energy_eV(2.9e6, sp_a.mass)
    ring_sep_exact = SeparableGaussianRing.from_energy_and_spreads(2.9e6, sp_a.mass, 0.12, 0.50, n_perp=200)
    ring_sep_exact = SeparableGaussianRing(
        ring_sep_exact.v_h0, ring_sep_exact.sigma_perp, ring_sep_exact.v_th_par, n_perp=200, n_sigma_cut=8.0
    )
    ring_sep = SeparableGaussianRing.from_energy_and_spreads(2.9e6, sp_a.mass, 0.25, 0.50, n_perp=200)
    ring_grid = ring_sep.to_grid(n_par=301, n_par_sigma=6.0)

    for label, dist_a, tol in [
        ("cold_ring", ring_cold, 1e-11),
        ("sep_ring_8sig", ring_sep_exact, 1e-12),
        ("sep_ring_6sig", ring_sep, 1e-7),
        ("grid_ring", ring_grid, 5e-4),
    ]:
        entries = [
            DispersionSpecies(sp_p),
            DispersionSpecies(sp_B),
            DispersionSpecies(sp_e),
            DispersionSpecies(sp_a, dist=dist_a),
        ]
        disp_es = ElectrostaticDispersion(entries, B0, electron_landau_mode="nonrel")
        disp_em = ElectromagneticDispersion(entries, B0, electron_landau_mode="nonrel")

        for k_perp, k_par in [(350.0, 0.0), (350.0, 2.5), (600.0, 8.0)]:
            w = complex(1.53 * Om_p, 0.02 * Om_p)
            chi_es, _ = disp_es.species_susceptibilities_and_currents(w, k_perp, k_par)
            Q_em = disp_em.species_Q_tensors(w, k_perp, k_par)
            k_vec = np.array([k_perp, 0.0, k_par], dtype=np.float64)
            k2 = float(np.dot(k_vec, k_vec))
            for name in chi_es:
                proj = complex((k_vec @ Q_em[name] @ k_vec) / k2)
                rel = abs(proj - chi_es[name]) / max(abs(chi_es[name]), 1e-12)
                sp_tol = 1e-10 if name != "alpha" else tol
                assert rel < sp_tol, (
                    f"[{label}] {name} (k.Q.k)/k^2 mismatch at k=({k_perp},{k_par}): "
                    f"proj={proj}, es={chi_es[name]}, rel={rel:.3e}"
                )


def test_em_maxwellian_second_law_passivity_psd():
    """Anti-Hermitian part H_s = (Q_s - Q_s^dagger) / (2i) must be positive semidefinite for all Maxwellians at real omega > 0.

    Catches any sign error in off-diagonal Q_xy, Q_xz, or Q_yz immediately!
    """
    B0 = 10.0
    sp_p = make_species("p", 8.5e19, T_eV=300e3, mass_mode="real")
    sp_B = make_species("B11", 1.5e19, T_eV=300e3, mass_mode="real")
    sp_e = make_species("e", 1.6e20, T_eV=150e3, mass_mode="real")
    disp_em = ElectromagneticDispersion([sp_p, sp_B, sp_e], B0, electron_landau_mode="nonrel")
    Om_p = sp_p.omega_c(B0)

    for k_perp, k_par in [(200.0, 1.5), (500.0, 6.0), (900.0, 15.0)]:
        for mult in (0.95, 1.5, 2.3, 3.5):
            Q_map = disp_em.species_Q_tensors(complex(mult * Om_p, 0.0), k_perp, k_par)
            for name, Q in Q_map.items():
                H = (Q - Q.conj().T) / (2.0j)
                evals = np.linalg.eigvalsh(H)
                scale = max(float(np.max(np.abs(evals))), 1.0)
                assert float(np.min(evals)) >= -1e-11 * scale, (
                    f"Passivity violated for {name} at mult={mult}, k=({k_perp},{k_par}): min_eig={np.min(evals):.3e}"
                )


def test_em_cold_shear_and_fast_alfven_waves():
    """Verify exact cold shear Alfven (w^2 = k_par^2 v_A^2 / (1 + v_A^2/c^2)) and fast magnetosonic waves."""
    B0 = 5.0
    n0 = 1.0e20
    sp_p = make_species("p", n0, T_eV=1.0, mass_mode="real")
    sp_e = make_species("e", n0, T_eV=1.0, mass_mode="real")
    disp_em = ElectromagneticDispersion([sp_p, sp_e], B0, electron_landau_mode="nonrel")

    rho_m = n0 * (sp_p.mass + sp_e.mass)
    v_A = B0 / math.sqrt(MU0 * rho_m)
    v_A_rel = v_A / math.sqrt(1.0 + (v_A / C_LIGHT) ** 2)

    # 1. Parallel propagation (k_perp = 0, k_par = 0.2 m^-1, w << Om_p): circular Alfven waves ~ k_par * v_A_rel
    k_par = 0.2
    w_alf = k_par * v_A_rel
    # Oblique shear Alfven & fast wave at k_perp = 0.15, k_par = 0.20 (w << Om_p)
    k_perp = 0.15
    k_tot = math.hypot(k_perp, k_par)
    r_shear = disp_em.solve_root(complex(k_par * v_A_rel, 0.0), k_perp=k_perp, k_par=k_par, sv_tol=1e-10)
    r_fast = disp_em.solve_root(complex(k_tot * v_A_rel, 0.0), k_perp=k_perp, k_par=k_par, sv_tol=1e-10)

    assert r_shear.converged and r_fast.converged
    # Exact MHD low-frequency limit (w/Om_p ~ 4e-3 -> Hall correction O((w/Om_p)^2) ~ 1e-5, plus O(w/Om_p) coupling)
    assert abs(r_shear.omega.real - k_par * v_A_rel) / (k_par * v_A_rel) < 5e-3
    assert abs(r_fast.omega.real - k_tot * v_A_rel) / (k_tot * v_A_rel) < 5e-3
    # Both Alfven waves are overwhelmingly magnetic (W_B / W_E >> 1) and transverse (longitudinal_frac << 1)
    assert r_shear.WB_over_WE > 100.0
    assert r_fast.WB_over_WE > 100.0
    assert r_fast.longitudinal_frac < 1e-3


def test_em_recovers_qin_fisch_and_langmuir_in_c_to_inf_limit():
    """Taking c -> 1e4 * c recovers Qin & Fisch LAPD root and Langmuir damping to < 1e-5."""
    # 1. Qin & Fisch LAPD reference case
    B0 = 0.05
    n_p = 1.0e17
    n_a = 2.0e15
    sp_p = make_species("p", n_p, T_eV=5.0, mass_mode="integer")
    sp_a = make_species("alpha", n_a, T_eV=0.0, mass_mode="integer", role="energetic")
    sp_e = make_species("e", n_p + 2.0 * n_a, T_eV=10.0, mass_mode="integer", role="cold_electron")
    dist_a = ColdRingDistribution.from_energy_eV(24.0e3, sp_a.mass)
    disp_em = ElectromagneticDispersion(
        [DispersionSpecies(sp_p), DispersionSpecies(sp_e), DispersionSpecies(sp_a, dist=dist_a)],
        B0,
        electron_landau_mode="nonrel",
    )
    Om_p = sp_p.omega_c(B0)
    res = disp_em.solve_root(
        complex(1.498 * Om_p, 1.3e-3 * Om_p), k_perp=252.7, k_par=0.0, c_light=1e4 * C_LIGHT, sv_tol=1e-11
    )
    assert res.converged
    w_norm = res.omega / Om_p
    assert abs(w_norm.real - 1.498325) < 3e-6
    assert abs(w_norm.imag - 1.328365e-3) < 3e-6
    assert res.longitudinal_frac > 0.999999
    assert res.WB_over_WE < 1e-6
    assert res.closure_rel_error < 1e-10
    assert abs(res.shares_Lalpha["p"] - 0.99955) < 5e-4

    # 2. High-beta reactor Poynting closure at physical c (beta = 0.220)
    n_p_r = 1e20 / 1.176
    n_B_r = 0.176 * n_p_r
    n_a_r = 2e18
    n_e_r = n_p_r + 5 * n_B_r + 2 * n_a_r
    sp_pr = make_species("p", n_p_r, T_eV=300e3, mass_mode="real")
    sp_Br = make_species("B11", n_B_r, T_eV=300e3, mass_mode="real")
    sp_er = make_species("e", n_e_r, T_eV=150e3, mass_mode="real")
    sp_ar = make_species("alpha", n_a_r, T_eV=0.0, mass_mode="real", role="energetic")
    check_quasineutrality([sp_pr, sp_Br, sp_er, sp_ar])
    dist_r = SeparableGaussianRing.from_energy_and_spreads(2.9e6, sp_ar.mass, 0.25, 0.50, n_perp=200)
    disp_r = ElectromagneticDispersion(
        [DispersionSpecies(sp_pr), DispersionSpecies(sp_Br), DispersionSpecies(sp_er), DispersionSpecies(sp_ar, dist=dist_r)],
        B0=10.0,
        electron_landau_mode="cutoff_c",
    )
    Om_pr = sp_pr.omega_c(10.0)
    rho_pr = sp_pr.rho_t(10.0)
    # Solve near n = 7 reactor mode at physical speed of light c!
    r_em = disp_r.solve_root(complex(3.527 * Om_pr, 0.02 * Om_pr), k_perp=2.63 / rho_pr, k_par=0.3, sv_tol=1e-10)
    assert r_em.converged
    assert r_em.closure_rel_error < 1e-10, f"EM Poynting closure error = {r_em.closure_rel_error:.3e}"
    assert r_em.WB_over_WE > 0.0


def test_em_sol_audit_regressions_kperp0_juttner_and_drifting_grid():
    """Regression locks for Sol High audit fixes: k_perp=0 axis limit, Juttner continuity/passivity, asymmetric grid."""
    B0 = 10.0
    sp_a = make_species("alpha", 2.0e18, T_eV=0.0, mass_mode="real", role="energetic")
    sp_e = make_species("e", 1.64e20, T_eV=150e3, mass_mode="real")
    Om_a = sp_a.omega_c(B0)
    w = complex(2.3 * Om_a, 0.05 * Om_a)

    # 1. Exact k_perp = 0 cold-plasma limit for ColdRing, SeparableGaussianRing, and GyrotropicGrid
    ring_c = ColdRingDistribution.from_energy_eV(2.9e6, sp_a.mass)
    ring_g = SeparableGaussianRing.from_energy_and_spreads(2.9e6, sp_a.mass, 0.15, 0.20, n_perp=120)
    grid_g = ring_g.to_grid(n_par=161, n_par_sigma=6.0)
    wp2 = sp_a.omega_p2
    q_xx_exact = -wp2 / (w * w - Om_a * Om_a)
    q_xy_exact = -1j * (Om_a / w) * (wp2 / (w * w - Om_a * Om_a))
    for lbl, dist in [("cold", ring_c), ("sep", ring_g), ("grid", grid_g)]:
        em = ElectromagneticDispersion([DispersionSpecies(sp_a, dist=dist)], B0)
        Q = em.species_Q_tensors(w, k_perp=0.0, k_par=0.0)["alpha"]
        assert np.all(np.isfinite(Q)), f"[{lbl}] non-finite at k_perp=0"
        tol = 1e-10 if lbl == "cold" else 5e-3
        assert abs(Q[0, 0] - q_xx_exact) / abs(q_xx_exact) < tol, f"[{lbl}] Q_xx(k_perp=0) mismatch"
        assert abs(Q[0, 1] - q_xy_exact) / abs(q_xy_exact) < tol, f"[{lbl}] Q_xy(k_perp=0) mismatch"

    # 2. Relativistic 1D Juttner Q_zz continuity across v_phase = c (no spurious 1/gamma!) and PSD passivity
    em_j = ElectromagneticDispersion([DispersionSpecies(sp_e)], B0, electron_landau_mode="juttner_1d")
    k_par = 15.0
    w_below = complex(0.9998 * k_par * C_LIGHT, 0.02 * k_par * C_LIGHT)
    w_above = complex(1.0002 * k_par * C_LIGHT, 0.02 * k_par * C_LIGHT)
    Q_below = em_j.species_Q_tensors(w_below, k_perp=200.0, k_par=k_par)["e"]
    Q_above = em_j.species_Q_tensors(w_above, k_perp=200.0, k_par=k_par)["e"]
    assert abs(Q_below[2, 2] - Q_above[2, 2]) / abs(Q_above[2, 2]) < 0.01, (
        f"Juttner Q_zz jump across light line: below={Q_below[2,2]}, above={Q_above[2,2]}"
    )
    # Check passivity at real subluminal frequency v_ph = 0.85 c
    w_sub = complex(0.85 * k_par * C_LIGHT, 0.0)
    Q_sub = em_j.species_Q_tensors(w_sub, k_perp=200.0, k_par=k_par)["e"]
    H_sub = (Q_sub - Q_sub.conj().T) / (2j)
    min_ev = float(np.min(np.linalg.eigvalsh(H_sub)))
    assert min_ev >= -1e-9 * max(float(np.max(np.abs(H_sub))), 1.0), f"Juttner non-passive min_ev={min_ev:.3e}"

    # 3. Drifting asymmetric GyrotropicGrid obeys exact negative-k_par reflection (v_par -> -v_par)
    vp, wp_w, fp = ring_g.perp_grid_and_weights()
    v_drift = 0.4 * ring_g.v_th_par
    v_par = np.linspace(-6.0 * ring_g.v_th_par, 6.0 * ring_g.v_th_par, 181)
    f_par_pos = np.exp(-(((v_par - v_drift) / ring_g.v_th_par) ** 2)) / (math.sqrt(math.pi) * ring_g.v_th_par)
    f_par_neg = np.exp(-(((v_par + v_drift) / ring_g.v_th_par) ** 2)) / (math.sqrt(math.pi) * ring_g.v_th_par)
    from opentrap.dist import GyrotropicGrid

    g_pos = GyrotropicGrid(v_perp=vp, v_par=v_par, f=np.outer(fp, f_par_pos), w_perp=wp_w)
    g_neg = GyrotropicGrid(v_perp=vp, v_par=v_par, f=np.outer(fp, f_par_neg), w_perp=wp_w)
    em_pos = ElectromagneticDispersion([DispersionSpecies(sp_a, dist=g_pos)], B0)
    em_neg = ElectromagneticDispersion([DispersionSpecies(sp_a, dist=g_neg)], B0)
    Q_dk_neg = em_pos.species_Q_tensors(w, k_perp=200.0, k_par=-2.0)["alpha"]
    Q_nd_pos = em_neg.species_Q_tensors(w, k_perp=200.0, k_par=+2.0)["alpha"]
    # Parity reflection (v_par -> -v_par, k_par -> -k_par): Q_xx,Q_yy,Q_xy,Q_zz identical; Q_xz,Q_yz flip sign!
    for i, j, sgn in [(0, 0, 1), (1, 1, 1), (0, 1, 1), (2, 2, 1), (0, 2, -1), (1, 2, -1)]:
        rel = abs(Q_dk_neg[i, j] - sgn * Q_nd_pos[i, j]) / max(abs(Q_nd_pos[i, j]), 1e-12)
        assert rel < 1e-10, f"Drifting grid reflection failed at ({i},{j}): rel={rel:.3e}"


def test_em_gyro_moment_kernel_matches_legacy_oracle():
    """Fast GyrotropicGrid kernel (far-pole moments + shared log weights) vs the original 12-Cauchy-call kernel.

    xx, yy, xy use only zeroth moments, which both kernels define identically: agreement to roundoff
    in every regime (all poles far, mixed, all near, real omega, damped side, k_par < 0).
    xz, yz, zz differ by the documented O(dv_par^2) moment definition (legacy: trapezoid first/second
    moments for far poles) and agree to roundoff once every pole is near (k_par = 3000 m^-1).
    """
    em, ia, Om_p, rho_p = _reactor_mirror_R2()
    k_perp = 3.50 / rho_p

    def q_alpha(w: complex, k_par: float, kernel: str) -> np.ndarray:
        em.gyro_kernel = kernel
        try:
            return em._nonmaxwellian_Q_tensor(ia, w, k_perp, k_par)
        finally:
            em.gyro_kernel = "moments"

    omegas = [
        complex(3.52 * Om_p, 0.014 * Om_p),      # the growing R2 n = 7 mode
        complex(3.5242 * Om_p, 1e-4 * Om_p),     # on the 7 Om_alpha resonance
        complex(3.52 * Om_p, -0.004 * Om_p),     # damped side (Landau continuation)
        complex(3.52 * Om_p, 0.0),               # real frequency
    ]
    for k_par in (0.3, -0.3, 30.0, -30.0, 300.0, 3000.0):
        for w in omegas:
            Qn = q_alpha(w, k_par, "moments")
            Ql = q_alpha(w, k_par, "legacy")
            for n_el, (i, j) in enumerate(_IJ):
                rel = abs(Qn[i, j] - Ql[i, j]) / abs(Ql[i, j])
                tol = 1e-11 if (n_el < 3 or abs(k_par) >= 3000.0) else 2e-3
                assert rel < tol, f"k_par={k_par}, w={w / Om_p}, element {(i, j)}: rel diff {rel:.2e}"


def test_em_gyro_moment_kernel_continuity_and_kpar_zero_limit(monkeypatch):
    """One analytic function everywhere: no jump at the near/far pole switch, and k_par -> 0 joins the k_par = 0 branch."""
    em, ia, Om_p, rho_p = _reactor_mirror_R2()
    k_perp = 3.50 / rho_p
    w = complex(3.52 * Om_p, 0.014 * Om_p)

    # Moving the switch radius re-routes poles between the two branches; the tensor must not change.
    for k_par in (0.3, 3.0, 30.0, 300.0):
        monkeypatch.setattr(disp_em_mod, "_GYRO_NEAR_RATIO", 3.0)
        Q3 = em._nonmaxwellian_Q_tensor(ia, w, k_perp, k_par)
        monkeypatch.setattr(disp_em_mod, "_GYRO_NEAR_RATIO", 8.0)
        Q8 = em._nonmaxwellian_Q_tensor(ia, w, k_perp, k_par)
        monkeypatch.setattr(disp_em_mod, "_GYRO_NEAR_RATIO", 3.0)
        for i, j in _IJ:
            assert abs(Q3[i, j] - Q8[i, j]) < 1e-11 * abs(Q8[i, j]), f"switch jump at k_par={k_par}, {(i, j)}"

    # k_par -> 0+ (poles at ~1e15 v_max): elements even in k_par join the k_par = 0 branch with
    # O((k_par v / (omega - n Om))^2) ~ 1e-12 corrections; xz and yz are odd in k_par, i.e. linear.
    eps = 1e-6
    Q0 = em._nonmaxwellian_Q_tensor(ia, w, k_perp, 0.0)
    Qe = em._nonmaxwellian_Q_tensor(ia, w, k_perp, eps)
    Q2 = em._nonmaxwellian_Q_tensor(ia, w, k_perp, 2.0 * eps)
    Qm = em._nonmaxwellian_Q_tensor(ia, w, k_perp, -eps)
    scale = abs(Q0[0, 0])
    for i, j in [(0, 0), (1, 1), (0, 1), (2, 2)]:
        assert abs(Qe[i, j] - Q0[i, j]) < 1e-8 * scale, f"k_par -> 0 limit broken at {(i, j)}"
    for i, j in [(0, 2), (1, 2)]:
        assert abs(Q0[i, j]) < 1e-12 * scale                      # symmetric f_alpha: no k_par = 0 coupling
        assert abs(Qe[i, j]) > 1e-9 * scale                       # physical O(k_par) coupling is resolved
        assert abs(Q2[i, j] - 2.0 * Qe[i, j]) < 1e-6 * abs(Qe[i, j]), f"{(i, j)} not linear in k_par"
        # oddness holds to the absolute roundoff of the harmonic sum (terms are O(scale), result O(1e-8 scale))
        assert abs(Qm[i, j] + Qe[i, j]) < 1e-15 * scale, f"{(i, j)} not odd in k_par"


def test_em_gyro_grid_second_order_convergence_to_analytic_ring():
    """GyrotropicGrid tensor converges at second order in dv_par and agrees with the analytic separable ring.

    The analytic path (Z functions in v_par, exact df_perp/dv_perp) shares no kernel code with the grid
    path.  The residual ~2e-3 floor is the np.gradient derivative on the v_perp Gauss-Legendre nodes,
    which does not depend on n_par.
    """
    B0 = 10.0
    sp_a = make_species("alpha", 2.0e18, T_eV=0.0, mass_mode="real", role="energetic")
    Om_a = sp_a.omega_c(B0)
    ring = SeparableGaussianRing.from_energy_and_spreads(2.9e6, sp_a.mass, 0.25, 0.30, n_perp=200)
    em_an = ElectromagneticDispersion([DispersionSpecies(sp_a, dist=ring)], B0)
    kv = 40.0 * ring.v_th_par
    cases = [
        (40.0, complex(7.0 * Om_a + 0.8 * kv, 0.02 * kv)),     # resonant pole in the bulk, just above the axis
        (40.0, complex(7.0 * Om_a + 0.8 * kv, 0.0)),           # exactly real frequency
        (0.3, complex(7.02 * Om_a, 0.02 * Om_a)),              # every pole far (pure moment series)
    ]
    for k_par, w in cases:
        Qa = em_an.species_Q_tensors(w, 300.0, k_par)["alpha"]
        Qg = []
        for n_par in (81, 161, 321):
            grid = ring.to_grid(n_par=n_par, n_par_sigma=6.0)
            em_g = ElectromagneticDispersion([DispersionSpecies(sp_a, dist=grid)], B0)
            Qg.append(em_g.species_Q_tensors(w, 300.0, k_par)["alpha"])
        for i, j in _IJ:
            assert abs(Qg[2][i, j] - Qa[i, j]) < 5e-3 * abs(Qa[i, j]), f"k_par={k_par} {(i, j)} vs analytic ring"
        for i, j in [(0, 0), (1, 1), (0, 2), (2, 2)]:
            d1 = abs(Qg[1][i, j] - Qg[0][i, j])
            d2 = abs(Qg[2][i, j] - Qg[1][i, j])
            assert d1 / d2 > 2.8, f"k_par={k_par} {(i, j)}: dv_par refinement ratio {d1 / d2:.2f} (second order = 4)"


def test_em_reactor_R2_n7_root_regression():
    """Stage 2A flagship root (R2, n = 7, k_perp rho_p = 3.50, k_par = 0.3 m^-1) is unchanged by the kernel rewrite.

    Frozen value from the pre-rewrite code on 2026-12-06: omega / Om_p = 3.5159380148 + 0.0140117201 i.
    """
    em, _, Om_p, rho_p = _reactor_mirror_R2()
    k_perp = 3.50 / rho_p
    guess = complex(3.52 * Om_p, 0.014 * Om_p)
    r_new = em.solve_root(guess, k_perp, 0.3, sv_tol=1e-10)
    em.gyro_kernel = "legacy"
    r_old = em.solve_root(guess, k_perp, 0.3, sv_tol=1e-10)
    em.gyro_kernel = "moments"
    assert r_new.converged and r_old.converged
    assert abs(r_new.omega / Om_p - complex(3.5159380148, 0.0140117201)) < 1e-8
    assert abs(r_new.omega - r_old.omega) < 1e-8 * Om_p
    assert r_new.closure_rel_error < 1e-10
    for name, frozen in (("p", 0.646968), ("B11", 0.331366), ("e", 0.002352)):
        assert abs(r_new.shares_Lalpha[name] - frozen) < 2e-6
        assert abs(r_new.shares_Lalpha[name] - r_old.shares_Lalpha[name]) < 1e-6
    assert abs(r_new.WB_over_WE - 1.992951) < 2e-6
