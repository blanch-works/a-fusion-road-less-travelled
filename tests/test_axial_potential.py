"""Benchmarks of the axial-potential estimate: Pastukhov times, Legendre eigenvalues, the moved loss boundary,
the energy ledger and the alphas behind a confining potential."""
from __future__ import annotations

import importlib.util
import math
from pathlib import Path

import numpy as np
import pytest

import opentrap.minority_ql as mq

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("axial_potential", ROOT / "scripts" / "estimate_stage3a_axial_potential.py")
ap = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ap)


@pytest.mark.parametrize("R, x, expected", [(5, 3.0, 136.5), (10, 3.0, 155.6), (20, 3.0, 179.6), (40, 3.0, 206.7), (40, 3.5, 406.0)])
def test_one_species_pastukhov_time_is_the_value_of_rognlien_and_cutler(R, x, expected):
    # notes/CLASSICS_DIGEST.md, section 3.4: tau_p / tau_0 from their Eq. (2); the general form with Z = 1/2
    assert ap.pastukhov_time(1.0, 0.5, R, x, printed_form=True) == pytest.approx(expected, rel=0.02)


def test_cohen_integral_and_its_printed_approximations():
    # Cohen et al. 1980, Eq. B3: I(t) = 1 + (1/2) sqrt(pi t) exp(1/t) erfc(t^(-1/2)) ~ (1 + t/2) / (1 + t^2/4)
    for x in (2.0, 3.0, 5.0, 10.0):
        t = 1.0 / x
        exact = 1.0 + 0.5 * math.sqrt(math.pi * t) * math.exp(x) * math.erfc(math.sqrt(x))
        assert ap.I_cohen(x) == pytest.approx(exact, rel=1e-10)
        # the printed approximant and the form of Rognlien & Cutler lie 1-3% either side of the integral
        assert (1.0 + 0.5 * t) / (1.0 + 0.25 * t * t) < ap.I_cohen(x) < 1.0 + 0.5 * t
        assert ap.I_cohen(x) == pytest.approx((1.0 + 0.5 * t) / (1.0 + 0.25 * t * t), rel=0.035)
    assert ap.pastukhov_time(1.0, 0.5, 5.0, 3.0) > ap.pastukhov_time(1.0, 0.5, 5.0, 3.0, printed_form=True)


def test_collision_sums_of_cohen_for_the_fuel_mix():
    # Eq. 6 by hand for 8.5e19 protons and 1.5e19 boron-11: pitch sum 46, energy-exchange sum m sum(z^2 n / m_j)
    p, b, e = mq.reference_background()
    ratio = p.mass / b.mass
    pitch = 8.5 + 25.0 * 1.5
    drag_p, drag_b = 8.5 + 37.5 * ratio, 8.5 / ratio + 37.5
    tau_p, Z_p = ap.cohen_ion(p, (p, b))
    tau_b, Z_b = ap.cohen_ion(b, (p, b))
    assert Z_p == pytest.approx(0.5 * pitch / drag_p, rel=1e-9) and Z_p == pytest.approx(1.928, abs=2e-3)
    assert Z_b == pytest.approx(0.5 * pitch / drag_b, rel=1e-9) and Z_b == pytest.approx(0.1764, abs=2e-4)
    # tau / Z is the pitch-scattering time whichever way the sums are split
    assert tau_p / Z_p == pytest.approx(ap.tau_0(p.mass, 1.0, p.density, p.T_J) * 8.5 / (0.5 * pitch), rel=1e-9)
    assert tau_b / Z_b == pytest.approx(ap.tau_0(b.mass, 5.0, b.density, b.T_J) * 37.5 / (0.5 * pitch), rel=1e-9)
    # one species: Z = 1/2 and the self-collision time
    tau_1, Z_1 = ap.cohen_ion(p, (p,))
    assert Z_1 == pytest.approx(0.5) and tau_1 == pytest.approx(ap.tau_0(p.mass, 1.0, p.density, p.T_J))
    tau_e, Z_e = ap.cohen_electron(e, (p, b))
    assert Z_e == pytest.approx(0.5 * (1.0 + 2.875)) and tau_e == pytest.approx(4.70e-3, rel=5e-3)


def test_collision_time_of_the_tmx_central_cell():
    # same section: deuterium, 1.2e13 per cm^3, 80 eV, ln Lambda = 18: tau_0 = 52.0 microseconds
    assert ap.tau_0(2.013553212745 * mq.AMU, 1.0, 1.2e19, 80.0 * mq.QE, 18.0) == pytest.approx(52.0e-6, rel=0.01)


@pytest.mark.parametrize("R, lam", [(2, 3.477), (5, 1.457), (6, 1.303), (50, 0.571)])
def test_lowest_legendre_eigenvalue_with_an_absorbing_loss_cone(R, lam):
    # exact Dirichlet eigenvalues of MF-001 (findings/MINOR_FINDINGS.md)
    assert ap.legendre_lambda0(math.sqrt(1.0 - 1.0 / R)) == pytest.approx(lam, abs=1.5e-3)


def test_interpolated_eigenvalue_follows_the_exact_one_and_its_narrow_limit():
    for xi_b in (0.03, 0.2, 0.55, 0.8944, 0.97):
        assert float(ap.lambda0_of(np.array(xi_b))) == pytest.approx(ap.legendre_lambda0(xi_b), rel=2e-3)
    assert float(ap.lambda0_of(np.array(0.005))) == pytest.approx((0.5 * math.pi / 0.005) ** 2, rel=1e-12)


def test_share_of_a_maxwellian_inside_the_moved_boundary():
    # confined: K_perp (R - 1) > K_par + q.  Sampled Maxwellian against the closed form and the quadrature
    rng = np.random.default_rng(7)
    T, R, q = 1.0, 5.0, 1.3
    K_perp = rng.exponential(T, 400_000)
    K_par = 0.5 * T * rng.standard_normal(400_000) ** 2
    inside = K_perp * (R - 1.0) > K_par + q
    r = ap.mirror_loss(mq.M_B11, 5.0, T * 3.0e5 * mq.QE, q * 3.0e5 * mq.QE, R, mq.reference_background())
    assert r["share_inside"] == pytest.approx(math.sqrt(0.8) * math.exp(-q / 4.0))
    assert r["share_inside"] == pytest.approx(np.mean(inside), abs=3e-3)
    assert r["share_inside_numerical"] == pytest.approx(r["share_inside"], rel=2e-3)
    # mean energy of the confined population, which is what leaves when each class decays alone
    assert r["lost_energy_alone_J"] / (3.0e5 * mq.QE) == pytest.approx(np.mean((K_perp + K_par)[inside]), rel=5e-3)
    assert r["lost_energy_refilled_J"] < r["lost_energy_alone_J"]          # slow ions scatter out first


def test_channel_budget_without_a_potential_is_the_number_of_the_record_and_falls_with_it():
    T_e = 1.5e5 * mq.QE
    free = ap.alpha_budget(0.0)
    for kind in free:
        assert free[kind]["budget_over_birth_energy"] == pytest.approx(0.596, abs=1e-3)       # (2/3) sqrt(1 - 1/R)
        assert free[kind]["born_outside"] == pytest.approx(1.0 - math.sqrt(0.8), abs=1e-3)
    held = ap.alpha_budget(2.0 * T_e)
    a = 1.0 - 2.0 * 0.3 / (4.0 * 2.9)                          # 2 e Phi = 0.6 MeV on a 2.9 MeV alpha
    assert held["delta_2p9"]["budget_over_birth_energy"] == pytest.approx((2.0 / 3.0) * math.sqrt(0.8) * a ** 1.5, rel=2e-3)
    assert held["flat_secondary"]["budget_over_birth_energy"] < free["flat_secondary"]["budget_over_birth_energy"]


@pytest.mark.parametrize("relativistic", [False, True])
def test_charge_balance_and_energy_ledger_of_the_natural_potential(relativistic):
    bg = mq.reference_background()
    p, b, e = bg
    nat = ap.natural_potential(bg, relativistic=relativistic)
    lo, hi = nat["tau_refilled_s"], nat["tau_alone_s"]
    assert 1.0 < lo["x"] < hi["x"] < 4.0
    for n in (lo, hi):
        electrons = e.density / n["tau_e_s"]
        ions = p.density / n["tau_p_s"] + 5.0 * b.density / n["tau_B_s"]
        assert electrons == pytest.approx(ions, rel=1e-6)
        assert n["boron_share_inside"] < 1.0 / 3.0            # most of a 300 keV boron Maxwellian is outside the boundary
        assert n["boron_hole_keV"] == pytest.approx(5.0 * n["e_Phi_keV"] / 4.0)
        # one potential reference: what leaves the plasma is what arrives at the ends (Council 8, Round 1)
        assert n["power_leaving_the_plasma_W_m3"] == pytest.approx(n["power_arriving_at_the_ends_W_m3"], rel=1e-6)
        # rebuilt by hand from the times, with 1.5 T per ion
        by_hand = electrons * (n["x"] + 1.0) * e.T_J + 1.5 * p.T_J * (p.density / n["tau_p_s"] + b.density / n["tau_B_s"])
        assert n["the_same_with_1p5_T_per_ion"] * ap.P_ALPHA_W_M3 == pytest.approx(by_hand, rel=1e-9)
        assert n["energy_time_s"] < 0.2 and n["alpha_current_over_ion_current"] < 0.01
    if relativistic:
        plain = ap.natural_potential(bg)
        assert lo["x"] > plain["tau_refilled_s"]["x"] and hi["x"] > plain["tau_alone_s"]["x"]


def test_numbers_of_the_natural_potential_without_relativity():
    nat = ap.natural_potential(mq.reference_background())
    assert nat["tau_refilled_s"]["x"] == pytest.approx(1.68, abs=0.02)
    assert nat["tau_alone_s"]["x"] == pytest.approx(2.78, abs=0.02)
    # 573 and 132 with 1.5 T per ion: the values both council members gave for the corrected ledger
    assert nat["tau_refilled_s"]["the_same_with_1p5_T_per_ion"] == pytest.approx(573.0, rel=0.02)
    assert nat["tau_alone_s"]["the_same_with_1p5_T_per_ion"] == pytest.approx(132.0, rel=0.02)


def test_relativistic_factor_as_quoted():
    T_e = 1.5e5 * mq.QE
    assert ap.relativistic_factor(1.70, T_e) == pytest.approx(0.776, abs=2e-3)
    assert ap.relativistic_factor(2.79, T_e) == pytest.approx(0.588, abs=2e-3)


def test_channel_budget_of_alphas_that_leave_over_a_plug():
    # no plug: the open loss cone; Neon's two values for a 3.95 MeV alpha, checked by hand in the ledger
    assert float(ap.channel_budget_with_plug(0.0)) == pytest.approx((2.0 / 3.0) * math.sqrt(0.8), rel=1e-12)
    assert float(ap.channel_budget_with_plug(2.04 / 3.95)) == pytest.approx(0.0586, abs=5e-4)
    assert float(ap.channel_budget_with_plug(2.96 / 3.95)) == pytest.approx(0.0139, abs=5e-4)
    assert float(ap.channel_budget_with_plug(1.3)) == 0.0
    # against sampled isotropic births: give K_perp - (K_par - q) / (R - 1) if K_par > q and that is positive
    rng = np.random.default_rng(11)
    xi = rng.uniform(0.0, 1.0, 2_000_000)
    for u in (0.2, 0.5, 0.8):
        give = (1.0 - xi ** 2) - (xi ** 2 - u) / 4.0
        sampled = np.mean(np.where((xi ** 2 > u) & (give > 0.0), give, 0.0))
        assert float(ap.channel_budget_with_plug(u)) == pytest.approx(sampled, abs=4e-4)
    free = ap.alphas_behind_a_plug(0.0)
    assert free["held"] == pytest.approx(0.0, abs=1e-12) and free["budget_of_those_that_leave"] == pytest.approx(0.596, abs=1e-3)


def test_a_confining_potential_energy_time_and_what_it_does_to_the_alphas():
    bg = mq.reference_background()
    p, b, e = bg
    pl = ap.plugs(bg)
    for r in pl["rows"]:
        if r["e_phi_c_over_T_i"] >= 1.0:
            assert r["tau_B_s"] > 10.0 * r["tau_p_s"]
        # charge balance of the plugged cell and the energy time rebuilt by hand
        ions = p.density / r["tau_p_s"] + 5.0 * b.density / r["tau_B_s"]
        y, x_e = r["e_phi_c_over_T_i"], r["electron_barrier_over_T_e"]
        assert e.density / ap.electron_time(e, (p, b), 5.0, x_e, False) == pytest.approx(ions, rel=1e-6)
        P = (p.density / r["tau_p_s"] * (y + 1.0) * p.T_J + b.density / r["tau_B_s"] * (5.0 * y + 1.0) * b.T_J
             + ions * (x_e + 1.0) * e.T_J)
        assert r["energy_time_s"] == pytest.approx(ap.energy_content(bg) / P, rel=1e-9)
    by_p, by_E = pl["for_a_proton_particle_time"], pl["for_an_energy_time"]
    assert by_p["2 s"]["e_phi_c_keV"] < by_p["66 s"]["e_phi_c_keV"] < by_p["458 s"]["e_phi_c_keV"]
    assert by_p["66 s"]["tau_p_s"] == pytest.approx(66.0, rel=1e-6) and by_E["66 s"]["energy_time_s"] == pytest.approx(66.0, rel=1e-6)
    # the energy time is a quarter to a third of the proton time, so the plug for 66 s of energy is higher
    assert 0.2 < by_E["66 s"]["energy_time_s"] / by_E["66 s"]["tau_p_s"] < 0.35
    assert by_E["66 s"]["e_phi_c_keV"] > by_p["66 s"]["e_phi_c_keV"] + 200.0
    assert by_E["66 s"]["alphas"]["held"] > 0.88 and by_E["66 s"]["alphas"]["budget_of_those_that_leave"] < 0.03
    assert by_p["66 s"]["alphas"]["held"] == pytest.approx(0.836, abs=5e-3)
    assert by_E["66 s"]["density_ratio_for_boltzmann_electrons"] > 1.0e3


def test_cold_ion_transit_is_uniform_acceleration_to_the_mirror():
    # 2 z / v_final with z = L sqrt(R - 1) = 20 m: xenon-136, charge 1, 255 keV -> 66 microseconds
    m_xe = ap.REAL_NUCLEAR_MASS_U["Xe136q51"] * mq.AMU
    z = ap.L_MIRROR_M * math.sqrt(ap.R_MIRROR - 1.0)
    assert z == pytest.approx(20.0)
    assert 2.0 * z / math.sqrt(2.0 * 255.0e3 * mq.QE / m_xe) == pytest.approx(66.5e-6, rel=0.01)
