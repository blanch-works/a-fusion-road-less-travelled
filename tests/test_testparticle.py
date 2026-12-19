"""Unit and physics-gate tests for ``opentrap.testparticle`` (Gate G7).

Covers Gate G1 (reference constants), Gate G2 (uniform-field energy conservation and
second-order Boris gyro-phase error), a reduced Gate G3 (first-order linear cyclotron
damping rate and quadratic amplitude scaling), Gate G5 (mirror-field energy and magnetic-
moment conservation plus mirror reflection turning point), a reduced Gate G6 (Part B
uniform-field limit vs Part A), and helper/formula consistency. Designed to finish well
under 30 seconds on a single CPU thread.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from opentrap.species import EPS0, ev_to_joule, make_species
from opentrap.testparticle import (
    B0_REF,
    PART_A_CASES,
    PART_B_CASES,
    linear_cyclotron_damping_rate,
    mirror_field_B,
    part_b_absorption_metrics,
    reference_constants,
    run_part_a,
    run_part_b,
    sample_velocities_maxwellian,
    sin2_flat_envelope,
)


def test_g1_reference_constants_and_resonance_fields() -> None:
    """G1: reproduce all reference species constants and b_res values to 5 digits."""
    rc = reference_constants()
    assert rc["Om_p"] == pytest.approx(9.578833e8, rel=1e-5)
    assert rc["Om_B_over_Om_p"] == pytest.approx(0.457580, rel=1e-5)
    assert rc["v_t_p"] == pytest.approx(5.3606e6, rel=2e-5)
    assert rc["v_t_B"] == pytest.approx(1.6217e6, rel=2e-5)
    assert rc["rho_p"] == pytest.approx(5.5963e-3, rel=2e-5)
    assert rc["T_p"] == pytest.approx(6.5594e-9, rel=2e-5)

    assert PART_A_CASES["B5"].b_res() == pytest.approx(1.000652, rel=1e-5)
    assert PART_A_CASES["P7"].b_res() == pytest.approx(1.004906, rel=1e-5)
    assert PART_A_CASES["P5"].b_res() == pytest.approx(1.007332, rel=1e-5)


def test_g2_no_wave_uniform_field_energy_and_second_order_phase() -> None:
    """G2: E0=0 over 145 T_p conserves every particle's K to 1e-12 with O(dt^2) phase error."""
    sp_p = make_species("p", 8.5e19, T_eV=300e3, mass_mode="real")
    om_p = sp_p.omega_c(B0_REF)
    T_p = 2.0 * math.pi / om_p

    errs: dict[int, float] = {}
    for spt in (140, 280):
        res = run_part_a(
            sp_p,
            B0=B0_REF,
            b_factor=1.0,
            omega=om_p,
            k_perp=500.0,
            k_par=0.3,
            E0=0.0,
            t_rise_Tp=20.0,
            t_hold_Tp=100.0,
            t_fall_Tp=20.0,
            t_tail_Tp=5.0,
            steps_per_Tp=spt,
            n_v=16,
            n_phi=8,
            n_x=1,
            seed=12345,
            return_particles=True,
        )
        assert res["max_abs_rel_dK"] < 1e-12

        phi0 = np.arctan2(res["vy0"], res["vx0"])
        phi_end = np.arctan2(res["vy_end"], res["vx_end"])
        dphi = (phi_end - phi0 + math.pi) % (2.0 * math.pi) - math.pi
        err_num = float(np.max(np.abs(dphi)))
        dt = T_p / spt
        n_steps = 145 * spt
        err_analytic = abs(n_steps * (om_p * dt - 2.0 * math.atan(0.5 * om_p * dt)))
        assert err_num == pytest.approx(err_analytic, rel=1e-6, abs=1e-10)
        errs[spt] = err_num

    ratio = errs[140] / errs[280]
    assert 3.95 < ratio < 4.05


def test_g3_reduced_linear_cyclotron_damping() -> None:
    """Reduced G3: linear n=3 proton cyclotron damping matches analytical rate and E0^2 scaling."""
    sp_p = make_species("p", 8.5e19, T_eV=300e3, mass_mode="real")
    om_p = sp_p.omega_c(B0_REF)
    rho_p = sp_p.rho_t(B0_REF)
    T_J = ev_to_joule(300e3)

    omega = 3.012 * om_p
    k_perp = 2.0 / rho_p
    k_par = 5.0

    # Check analytical prefactor (~7.52 * omega * (q phi0)^2 / (2 T))
    phi0_ref = 1e-3 * T_J / sp_p.charge
    rate_ref = linear_cyclotron_damping_rate(sp_p, B0_REF, omega, k_perp, k_par, phi0_ref)
    prefac = rate_ref / (omega * (sp_p.charge * phi0_ref) ** 2 / (2.0 * T_J))
    assert prefac == pytest.approx(7.5217, rel=1e-3)

    measured = []
    for eps in (1e-3, 2e-3):
        phi0 = eps * T_J / sp_p.charge
        analytic = linear_cyclotron_damping_rate(sp_p, B0_REF, omega, k_perp, k_par, phi0)
        res = run_part_a(
            sp_p,
            B0=B0_REF,
            b_factor=1.0,
            omega=omega,
            k_perp=k_perp,
            k_par=k_par,
            E0=phi0 * k_perp,
            t_rise_Tp=20.0,
            t_hold_Tp=60.0,
            t_fall_Tp=20.0,
            t_tail_Tp=0.0,
            steps_per_Tp=200,
            n_v=256,
            n_phi=8,
            n_x=4,
            seed=99,
            diag_per_Tp=4,
        )
        meas = res["dK_dt_hold_J_s"]
        assert abs(meas - analytic) / analytic < 0.05
        measured.append(meas)

    amp_ratio = measured[1] / measured[0]
    assert abs(amp_ratio / 4.0 - 1.0) < 0.03


def test_g5_part_b_no_wave_conservation_and_reflection() -> None:
    """G5: Part B with E0=0 conserves K to 1e-12, mu to 1e-3, and reflects at predicted B/B_entry."""
    sp_p = make_species("p", 8.5e19, T_eV=300e3, mass_mode="real")
    om_p = sp_p.omega_c(B0_REF)

    # 1. Transmitted B5-L5 ions without wave
    c = PART_B_CASES["B5-L5"]
    sp_B = c.make_species()
    res_trans = run_part_b(
        sp_B,
        B0=c.B0,
        L=c.L,
        sigma_z=c.sigma_z,
        omega=c.omega_over_Omp * om_p,
        k_perp=c.k_perp,
        E0=0.0,
        steps_per_Tp=140,
        n_v=16,
        n_phi=4,
        n_x=1,
        seed=12345,
    )
    assert res_trans["frac_transmitted"] == 1.0
    assert res_trans["max_abs_rel_dK"] < 1e-12
    assert res_trans["max_rel_dmu_transmitted"] < 1e-3

    # 2. Mirror reflection of a low-v_par ion launched from the midplane z=0
    L_test = 5.0
    v_perp = np.array([sp_p.v_t])
    v_par = np.array([0.25 * sp_p.v_t])
    res_refl = run_part_b(
        sp_p,
        B0=B0_REF,
        L=L_test,
        sigma_z=0.5,
        omega=om_p,
        k_perp=500.0,
        E0=0.0,
        z_s_over_sigma=5.0,
        time_cap_factor=10.0,
        steps_per_Tp=140,
        v_perp_custom=v_perp,
        v_par_custom=v_par,
        n_phi=8,
        n_x=1,
        z_launch=0.0,
        track_max_z=True,
    )
    assert res_refl["max_abs_rel_dK"] < 1e-12
    z_turn = float(np.mean(res_refl["max_z_per_particle"]))
    B_ratio_num = 1.0 + (z_turn / L_test) ** 2
    B_ratio_pred = float((v_perp[0] ** 2 + v_par[0] ** 2) / (v_perp[0] ** 2))
    assert abs(B_ratio_num - B_ratio_pred) / B_ratio_pred < 0.01


def test_g6_reduced_part_b_uniform_limit_matches_part_a() -> None:
    """Reduced G6: Part B at L=1e6 m matches a mono-v_par Gaussian-envelope Part A run within 5%."""
    c_a = PART_A_CASES["B5"]
    sp_B = c_a.make_species()
    sp_p = make_species("p", 8.5e19, T_eV=300e3, mass_mode="real")
    om_p = sp_p.omega_c(B0_REF)
    T_p = 2.0 * math.pi / om_p

    b_res = c_a.b_res()
    omega = c_a.omega_over_Omp * om_p
    sig = 0.138
    z_s = 5.0 * sig
    vp, _ = sample_velocities_maxwellian(16, sp_B.v_t, seed=777, flux_weighted=False)
    vpar = np.full_like(vp, sp_B.v_t)

    res_b = run_part_b(
        sp_B,
        B0=b_res * B0_REF,
        L=1e6,
        sigma_z=sig,
        omega=omega,
        k_perp=c_a.k_perp,
        E0=c_a.E0_sat,
        z_s_over_sigma=5.0,
        steps_per_Tp=140,
        v_perp_custom=vp,
        v_par_custom=vpar,
        n_phi=8,
        n_x=4,
    )

    dt = T_p / 140
    n_steps = int(round((2.0 * z_s / sp_B.v_t) / dt))
    t_grid = np.arange(n_steps + 1, dtype=np.float64) * dt
    z_traj = -z_s + sp_B.v_t * t_grid
    env = np.exp(-(z_traj * z_traj) / (4.0 * sig * sig))
    res_a = run_part_a(
        sp_B,
        B0=B0_REF,
        b_factor=b_res,
        omega=omega,
        k_perp=c_a.k_perp,
        k_par=0.0,
        E0=c_a.E0_sat,
        steps_per_Tp=140,
        v_perp_custom=vp,
        v_par_custom=vpar,
        n_phi=8,
        n_x=4,
        envelope_custom=env,
        total_steps_custom=n_steps,
    )

    dK_a = res_a["R_end"] * 1.5
    dK_b = res_b["mean_dK_over_T"]
    assert abs(dK_b - dK_a) / abs(dK_a) < 0.05


def test_helpers_divergence_free_B_envelope_and_part_b_metrics() -> None:
    """Verify div(B)=0, pulse envelope endpoints, and Part B P_A/W_A/gamma_NL formulas."""
    # div B = 0 by central difference (exact for quadratic B; h=1e-4 keeps roundoff < 1e-11)
    h = 1e-4
    x0 = np.array([0.03, -0.05])
    y0 = np.array([-0.02, 0.04])
    z0 = np.array([0.4, -0.7])
    Bx_p, _, _ = mirror_field_B(x0 + h, y0, z0, B0_REF, 5.0)
    Bx_m, _, _ = mirror_field_B(x0 - h, y0, z0, B0_REF, 5.0)
    _, By_p, _ = mirror_field_B(x0, y0 + h, z0, B0_REF, 5.0)
    _, By_m, _ = mirror_field_B(x0, y0 - h, z0, B0_REF, 5.0)
    _, _, Bz_p = mirror_field_B(x0, y0, z0 + h, B0_REF, 5.0)
    _, _, Bz_m = mirror_field_B(x0, y0, z0 - h, B0_REF, 5.0)
    div_B = (Bx_p - Bx_m + By_p - By_m + Bz_p - Bz_m) / (2.0 * h)
    assert np.all(np.abs(div_B) < 1e-10)

    # Pulse envelope
    t = np.array([0.0, 10.0, 20.0, 70.0, 120.0, 130.0, 140.0, 145.0])
    A = sin2_flat_envelope(t, 20.0, 100.0, 20.0)
    assert A[0] == 0.0
    assert A[1] == pytest.approx(0.5, rel=1e-12)
    assert A[2] == 1.0 and A[3] == 1.0 and A[4] == 1.0
    assert A[5] == pytest.approx(0.5, rel=1e-12)
    assert A[6] == 0.0 and A[7] == 0.0

    # Part B absorption metrics formula check
    c = PART_B_CASES["B5-L5"]
    sp = c.make_species()
    sp_p = make_species("p", 8.5e19, T_eV=300e3, mass_mode="real")
    om_p = sp_p.omega_c(B0_REF)
    dK = 1e-2 * ev_to_joule(300e3)
    E0 = c.E0_sat
    m = part_b_absorption_metrics(c, E0, dK)
    P_A_ref = 2.0 * c.density * (sp.v_t / math.sqrt(2.0 * math.pi)) * dK
    W_A_ref = c.W_tot_over_W_E * (EPS0 * E0 * E0 / 4.0) * c.sigma_z * math.sqrt(2.0 * math.pi)
    assert m["P_A_W_m2"] == pytest.approx(P_A_ref, rel=1e-12)
    assert m["W_A_J_m2"] == pytest.approx(W_A_ref, rel=1e-12)
    assert m["gamma_NL_over_Omp"] == pytest.approx(P_A_ref / (2.0 * W_A_ref * om_p), rel=1e-12)
    assert m["gamma_NL_over_gamma_e"] == pytest.approx(m["gamma_NL_over_Omp"] / c.gamma_e_over_Omp, rel=1e-12)
