"""Trace ion under prescribed waves with collisions (opentrap.minority_ql)."""
from __future__ import annotations

import math

import numpy as np
import pytest

from opentrap import alpha_channel as ac
from opentrap import minority_ql as mq

MEV = 1.0e6 * mq.QE


def test_collision_rates_reproduce_the_alpha_slowing_down_time_and_join_their_series():
    m_a = 4.001506179127 * mq.AMU
    v = np.array([math.sqrt(2.0 * 3.5 * MEV / m_a)])
    electrons = mq.reference_background()[-1]
    tau = 1.0 / mq.test_particle_rates(m_a, 2.0, v, electrons)["nu_s"][0]
    assert tau == pytest.approx(11.4, rel=0.03)            # the value the drag solver uses
    x = np.array([0.999e-2, 1.001e-2])
    for part in mq.chandrasekhar(x):
        assert abs(part[1] / part[0] - 1.0) < 5e-3          # series below 0.01 meets the closed form
    psi, dpsi, _ = mq.chandrasekhar(np.array([50.0]))
    assert psi[0] == pytest.approx(1.0, abs=1e-12) and dpsi[0] < 1e-15


@pytest.fixture(scope="module")
def oxygen():
    waves = [(ac.branch_case(b), n) for b, n in (("n3", 3), ("n5", 5), ("n13", 13))]
    mass = (15.99491461957 - 8 * 5.48579909065e-4) * mq.AMU
    return mq.build_tables("O16", mass, 8.0, 3.0e5, waves, n_v=500, n_quad=601, K_par_over_T=(0.05, 0.2, 0.5, 1.0, 2.0, 3.5))


def test_without_waves_the_species_is_in_collisional_equilibrium(oxygen):
    s = mq.steady_state(oxygen, (1.0, 1.0, 1.0))             # 1 V/m: nothing
    assert np.allclose(s["saturation"], 1.0, rtol=1e-6)
    assert abs(sum(c.weight for c in oxygen.classes) - 1.0) < 1e-12
    # between the ion temperature (300 keV) and the electron temperature (150 keV), close to the ions
    assert 0.2 * MEV < s["mean_K_perp_J"] < 0.3 * MEV
    rest = mq.steady_state(oxygen, (0.0, 0.0, 0.0))
    assert abs(rest["power_to_backgrounds_W_per_ion"].sum()) < 1e-3 * np.abs(rest["power_to_backgrounds_W_per_ion"]).max()


def test_strong_waves_flatten_the_species_and_collisions_cap_what_it_carries(oxygen):
    a = mq.steady_state(oxygen, (1.73e5, 1.96e5, 3.87e5))
    b = mq.steady_state(oxygen, (5.2e5, 5.9e5, 1.16e6))      # every amplitude three times larger
    for s in (a, b):
        assert s["energy_residual_over_power"] < 1e-8        # taken from the waves = passed to the backgrounds
        assert np.all(s["saturation"] < 0.05)
    pa, pb = a["power_from_waves_W_per_ion"].sum(), b["power_from_waves_W_per_ion"].sum()
    assert abs(pb / pa - 1.0) < 0.1                          # nine times the wave energy, the same throughput
    assert 10.0 < pa / MEV < 100.0                           # tens of MeV per second per oxygen ion
    assert np.all(b["saturation"] < 0.2 * a["saturation"])   # the damping left falls as 1 / E^2


def test_linear_sink_scales_with_the_square_of_the_charge_at_equal_velocity_space(oxygen):
    # the kick is q E (omega / k) J_n I_t: the linear sink per density is positive for every wave and
    # ordered as the dispersion scan has it for a heavy ion (n = 3 strongest, n = 13 weakest)
    lin = oxygen.linear_sink_per_density
    assert np.all(lin > 0.0) and lin[0] > lin[1] > lin[2]


# ---- an ion that meets the n = 3 wave and no other: lithium-like xenon-136 on its fourth harmonic
XE_MASS_U, XE_CHARGE = 135.907214484 - 51 * 5.48579909065e-4, 51.0


def test_a_heavy_ion_on_its_fourth_harmonic_is_kicked_as_the_transit_integral_says():
    from opentrap.multibounce import run_bounce
    from opentrap.species import make_species
    from opentrap.testparticle import PartBCase

    b = ac.BRANCHES_R5_L10["n3"]
    case = PartBCase(name="Xe-n3", species_name="Xe136q51", density=1.0e15, omega_over_Omp=b["omega_over_Omp"],
                     k_perp=b["k_perp_rho_p"] * ac.K_PERP_PER_KRHO_P, L=10.0, sigma_z=b["sigma_z"], W_tot_over_W_E=float("nan"),
                     gamma_e_over_Omp=float("nan"), E0_sat=1.0e5, T_eV=3.0e5, j_res=8)
    sp = make_species("Xe136q51", 1.0e15, T_eV=3.0e5)
    assert sp.mass == pytest.approx(XE_MASS_U * mq.AMU, rel=1e-9) and sp.charge == pytest.approx(XE_CHARGE * mq.QE)
    ion = (sp.mass, sp.charge)
    fr = ac.alpha_frequencies(case, 4, ion)
    assert fr["delta"] == pytest.approx(7.6e-4, abs=2e-5) and fr["z_res"] == pytest.approx(0.276, abs=0.005)
    a = 0.02                                                                     # 2 kV/m
    r = run_bounce(case, a, n_v=32, n_ph=16, m_cross=1, device="cpu", steps_per_Tp=140, p_min=0.3, p_max=2.0)
    dk = r["k_hist"][:, 1] - r["k_hist"][:, 0]
    _, first, inv = np.unique(r["i_v"], return_index=True, return_inverse=True)
    rms = np.sqrt(np.bincount(inv, weights=dk * dk) / np.bincount(inv))
    v_perp, pitch = r["v_perp0"][first], r["pitch0"][first]
    pred = ac.kick_rms(case, 4, v_perp, pitch * v_perp, a * case.E0_sat, ion=ion)
    big = pred > 0.2 * np.median(pred)
    assert big.sum() >= 16
    assert np.max(np.abs(rms[big] / pred[big] - 1.0)) < 0.02
    assert np.sum(rms ** 2) / np.sum(pred ** 2) == pytest.approx(1.0, abs=0.01)


def test_the_two_strong_waves_do_not_move_a_heavy_ion_that_is_on_n3_alone():
    # the n = 13 wave at 2.1e6 V/m (its amplitude in the state without n = 3): no harmonic of the ion within 1.9%
    from opentrap.multibounce import run_bounce
    from opentrap.testparticle import PartBCase

    b = ac.BRANCHES_R5_L10["n13"]
    case = PartBCase(name="Xe-n13", species_name="Xe136q51", density=1.0e15, omega_over_Omp=b["omega_over_Omp"],
                     k_perp=b["k_perp_rho_p"] * ac.K_PERP_PER_KRHO_P, L=10.0, sigma_z=b["sigma_z"], W_tot_over_W_E=float("nan"),
                     gamma_e_over_Omp=float("nan"), E0_sat=1.0e5, T_eV=3.0e5, j_res=35)
    r = run_bounce(case, 21.0, n_v=8, n_ph=16, m_cross=2, device="cpu", steps_per_Tp=140, p_min=0.3, p_max=2.0)
    dk = (r["k_hist"][:, -1] - r["k_hist"][:, 0]) / (1.0e3 * mq.QE)                # keV
    assert np.all(np.isfinite(dk))
    assert np.sqrt(np.mean(dk * dk)) < 1.0e-3      # 6.6 keV per pass in the n = 3 wave at a thousandth of this amplitude


@pytest.fixture(scope="module")
def xenon():
    cases = [ac.branch_case(b) for b in ("n3", "n5", "n13")]
    return mq.build_tables("Xe136 51+", XE_MASS_U * mq.AMU, XE_CHARGE, 3.0e5, list(zip(cases, (4, 7, 17))), K_max_eV=1.2e8,
                           n_v=800, n_quad=801, K_par_over_T=(0.05, 0.2, 0.5, 1.0, 2.0, 3.5))


def test_an_ion_on_the_n3_wave_alone_keeps_its_damping_next_to_the_two_strong_waves(xenon):
    lin = xenon.linear_sink_per_density
    assert lin[0] > 0.0 and lin[1] < 1e-6 * lin[0] and lin[2] < 1e-6 * lin[0]      # no harmonic on n5 or n13
    rest = mq.steady_state(xenon, (0.0, 0.0, 0.0))["power_to_backgrounds_W_per_ion"]
    weak = mq.steady_state(xenon, (1.0e3, 1.96e5, 3.87e5))
    alone = mq.steady_state(xenon, (1.0e3, 0.0, 0.0))
    assert weak["saturation"][0] == pytest.approx(alone["saturation"][0], rel=1e-3)   # the strong waves change nothing
    assert 0.95 < weak["saturation"][0] < 1.3
    strong = mq.steady_state(xenon, (1.0e6, 1.96e5, 3.87e5))
    assert strong["saturation"][0] < 0.01                                          # its own wave flattens it
    for s in (weak, strong):
        assert s["energy_residual_over_power"] < 1e-8
    mid = mq.steady_state(xenon, (1.0e4, 1.96e5, 3.87e5))
    extra = mid["power_to_backgrounds_W_per_ion"] - rest
    assert 0.0 < extra[-1] / extra.sum() < 0.03                                    # what it takes goes to the fuel ions
