"""Tests of the alpha extensions of the many-pass kernel and of the analytic first-order kick (S6a)."""
from __future__ import annotations

import math

import numpy as np
import pytest

from opentrap import alpha_channel as ac
from opentrap.alpha_channel import alpha_case, alpha_frequencies, channelled_fraction_limit, kick_rms
from opentrap.multibounce import run_bounce, run_bounce_batch
from opentrap.testparticle import PART_B_CASES

# the boron-resonant n = 5 branch at mirror ratio 5, L = 10 m, seen by alphas
N5 = alpha_case("A5-L10", omega_over_Omp=2.52006, k_perp=806.06, L=10.0, sigma_z=0.224, harmonic_n=5)


def test_parallel_energy_is_recorded_and_constant_without_a_wave():
    r = run_bounce(N5, 0.0, n_v=8, n_ph=4, m_cross=3, device="cpu", steps_per_Tp=140)
    k, kpar = r["k_hist"], r["kpar_hist"]
    k_perp0 = 0.5 * r["mass"] * r["v_perp0"] ** 2
    assert np.all(r["lost"] == -1) and np.all(r["n_cross"] == 3)
    assert np.allclose(kpar[:, 0], r["pitch0"] ** 2 * k_perp0, rtol=2e-3)       # launch state against the ensemble
    assert np.max(np.abs(kpar[:, 1:] / kpar[:, :1] - 1.0)) < 2e-3               # magnetic moment kept over three passes
    assert np.max(np.abs(k[:, 1:] / k[:, :1] - 1.0)) < 1e-11
    assert np.all(r["w2_hist"] == 0.0)


def test_the_work_of_the_second_wave_is_the_energy_change_when_it_is_alone():
    sw = {"domega_rel": 0.0, "k_rel": 1.0, "phase": "same"}
    two = run_bounce_batch(N5, [{"a": 0.0, "a2": 1.0, "n_v": 8, "n_ph": 4}], m_cross=2, device="cpu",
                           steps_per_Tp=140, second_wave=sw)[0]
    one = run_bounce(N5, 1.0, n_v=8, n_ph=4, m_cross=2, device="cpu", steps_per_Tp=140)
    dk = two["k_hist"][:, 1:] - two["k_hist"][:, :1]
    rms = float(np.sqrt(np.mean(dk[:, 0] ** 2)))
    assert rms > 1e-3 * float(np.mean(two["k_hist"][:, 0]))                     # the wave does something
    assert np.max(np.abs(two["w2_hist"][:, 1:] - dk)) < 1e-9 * rms              # exact energy bookkeeping of the scheme
    assert np.max(np.abs(one["k_hist"] - two["k_hist"])) < 1e-9 * rms           # the same wave through either slot
    assert np.all(one["w2_hist"] == 0.0)


def test_two_waves_split_the_energy_change_between_them():
    sw = {"domega_rel": 1.59923, "k_rel": 1.7473}                               # the n = 13 branch as second wave
    r = run_bounce_batch(N5, [{"a": 1.0, "a2": 3.0, "n_v": 8, "n_ph": 4}], m_cross=2, device="cpu",
                         steps_per_Tp=280, second_wave=sw)[0]
    dk = r["k_hist"][:, 2] - r["k_hist"][:, 0]
    w2 = r["w2_hist"][:, 2]
    assert np.std(w2) > 0.0 and np.std(dk - w2) > 0.0                           # both waves do work
    assert abs(np.corrcoef(w2, dk - w2)[0, 1]) < 0.5                            # and not the same work


def test_collisions_do_not_disturb_the_work_bookkeeping_and_the_step_cap_limits_the_time():
    sw = {"domega_rel": 0.0, "k_rel": 1.0, "phase": "same"}
    r = run_bounce_batch(N5, [{"a": 0.0, "a2": 1.0, "n_v": 8, "n_ph": 4, "scatter": 1e-3}], m_cross=3, device="cpu",
                         steps_per_Tp=140, second_wave=sw)[0]
    dk = r["k_hist"][:, 1:] - r["k_hist"][:, :1]
    rms = float(np.sqrt(np.mean(dk[:, 0] ** 2)))
    assert np.max(np.abs(r["w2_hist"][:, 1:] - dk)) < 1e-9 * rms                # a random turn changes no energy
    one_pass = int(r["s_hist"][:, 1].max())
    capped = run_bounce(N5, 1.0, n_v=8, n_ph=4, m_cross=50, device="cpu", steps_per_Tp=140, max_steps=3 * one_pass)
    assert np.all(capped["n_step"] <= 3 * one_pass) and np.all(capped["n_cross"] < 50)
    assert np.all(capped["n_cross"] >= 1)


def test_the_loss_cone_absorbs_at_the_first_recording_past_the_boundary():
    r = run_bounce(N5, 0.0, n_v=16, n_ph=2, m_cross=3, device="cpu", steps_per_Tp=140, p_loss=1.0)
    inside = r["pitch0"] > 1.0
    assert inside.any() and (~inside).any()
    assert np.all(r["lost"][inside] == 1) and np.all(r["n_cross"][inside] == 1)
    assert np.all(r["lost"][~inside] == -1) and np.all(r["n_cross"][~inside] == 3)
    with pytest.raises(ValueError):
        run_bounce(N5, 0.0, n_v=8, n_ph=2, m_cross=1, device="cpu", p_loss=-1.0)


def test_the_first_order_kick_follows_the_transit_integral():
    fr = alpha_frequencies(N5, 5)
    assert fr["delta"] == pytest.approx(1.12e-3, abs=3e-5) and fr["z_res"] == pytest.approx(0.335, abs=0.01)
    a = 0.02                                                                     # 2 kV/m: kicks of a few 1e-5 K
    r = run_bounce(N5, a, n_v=32, n_ph=16, m_cross=1, device="cpu", steps_per_Tp=140, p_min=0.3, p_max=2.0)
    dk = r["k_hist"][:, 1] - r["k_hist"][:, 0]
    _, first, inv = np.unique(r["i_v"], return_index=True, return_inverse=True)
    rms = np.sqrt(np.bincount(inv, weights=dk * dk) / np.bincount(inv))
    v_perp, pitch = r["v_perp0"][first], r["pitch0"][first]
    pred = kick_rms(N5, 5, v_perp, pitch * v_perp, a * N5.E0_sat)
    big = pred > 0.2 * np.median(pred)                                           # away from the zeros of the pattern
    assert big.sum() >= 16
    assert np.max(np.abs(rms[big] / pred[big] - 1.0)) < 0.05
    assert np.sum(rms ** 2) / np.sum(pred ** 2) == pytest.approx(1.0, abs=0.03)
    # the kick is perpendicular: the midplane-equivalent parallel energy moves by a small fraction of it
    dkpar = r["kpar_hist"][:, 1] - r["kpar_hist"][:, 0]
    assert np.sqrt(np.mean(dkpar ** 2)) < 0.05 * np.sqrt(np.mean(dk ** 2))


def test_channelled_fraction_limit_matches_a_direct_average():
    for ratio in (2.0, 5.0):
        xi = (np.arange(200000) + 0.5) / 200000 * math.sqrt(1.0 - 1.0 / ratio)   # trapped, isotropic
        direct = np.mean(1.0 - xi ** 2 * ratio / (ratio - 1.0)) * math.sqrt(1.0 - 1.0 / ratio)
        assert channelled_fraction_limit(ratio) == pytest.approx(direct, rel=1e-6)
    assert channelled_fraction_limit(5.0) == pytest.approx(0.596, abs=1e-3)


def test_fuel_ion_cases_are_unchanged_by_the_new_case_field():
    assert PART_B_CASES["B5-L10"].j_res is None


def test_quasilinear_model_reproduces_the_exact_first_passage_and_the_path_shares():
    # constant diffusion on [0, 1], absorbing at 0, reflecting at 1: survival is a known series
    K_edges = np.linspace(0.0, 1.0, 401)
    n_c = len(K_edges) - 1
    D0 = 0.5e-3
    t = np.linspace(0.0, 2000.0, 41)
    out = ac.ql_evolve(K_edges, np.full((1, n_c + 1), D0), np.ones(n_c), 0.5, t)
    x0 = 0.5 - 0.5 * (K_edges[1] - K_edges[0])                       # centre of the cell the alpha starts in
    lam = (np.arange(400) + 0.5) * np.pi
    exact = (2.0 / lam[None, :] * np.sin(lam[None, :] * x0) * np.exp(-D0 * lam[None, :] ** 2 * t[:, None])).sum(axis=1)
    assert np.abs(out["survival"][1:] - exact[1:]).max() < 2e-3
    assert np.abs(out["dK"] + out["work"].sum(axis=0)).max() < 1e-9   # the waves receive what the alphas lose

    # two waves, diffusion and pass rate varying along the path: at long times every alpha has left and each
    # wave holds the path integral of its share of the diffusion coefficient
    Kc = 0.5 * (K_edges[:-1] + K_edges[1:])
    Da, Db = 1e-3 * (0.2 + K_edges), 1e-3 * (1.2 - K_edges)
    o2 = ac.ql_evolve(K_edges, np.vstack([Da, Db]), np.sqrt(0.2 + Kc), 0.7, np.linspace(0.0, 40000.0, 81))
    assert o2["survival"][-1] < 1e-12
    shares = ac.path_shares(K_edges, [Da, Db], 0.0, 0.7 - 0.5 * (K_edges[1] - K_edges[0]))
    assert np.allclose(o2["work"][:, -1], shares, atol=2e-4)
    assert abs(shares.sum() - (0.7 - 0.5 * (K_edges[1] - K_edges[0]))) < 1e-12

    # a wave that is switched off below 0.4 receives nothing from the last stretch of the path
    Kg = np.linspace(0.0, 1.0, 1001)
    sh = ac.path_shares(Kg, [np.where(Kg > 0.4, 1.0, 0.0), np.ones_like(Kg)], 0.1, 0.9)
    assert np.allclose(sh, [0.25, 0.55], atol=1e-3)


def test_transit_integral_reaches_alphas_that_turn_inside_the_wave_and_feels_the_relativistic_offset():
    case = ac.branch_case("n5")
    fr = ac.alpha_frequencies(case, 5)
    v_perp = np.sqrt(2.0 * 1.0e6 * 1.602176634e-19 / fr["mass"])
    # turning at 2 sigma: the integral is finite and continuous across the old cut at 7 sigma
    v_turn = 2.0 * case.sigma_z * v_perp / case.L
    assert np.isfinite(ac.transit_integral(case, 5, v_perp, v_turn))
    v_edge = 7.0 * case.sigma_z * v_perp / case.L
    a, b = ac.transit_integral(case, 5, v_perp, 0.999 * v_edge), ac.transit_integral(case, 5, v_perp, 1.001 * v_edge)
    assert abs(a - b) < 0.02 * max(abs(a), abs(b), 1e-12)
    # the relativistic shift of the cyclotron frequency moves the resonance: same integral as a wave whose
    # frequency offset is larger by K / (m c^2)
    v_par = 0.6 * v_perp
    K_over_mc2 = 0.5 * (v_perp ** 2 + v_par ** 2) / ac.C_LIGHT ** 2
    shifted = ac.alpha_case("shifted", case.omega_over_Omp * (1.0 + K_over_mc2 / (1.0 + fr["delta"])), case.k_perp,
                            case.L, case.sigma_z, 5)
    rel = ac.transit_integral(case, 5, v_perp, v_par, relativistic=True)
    ref = ac.transit_integral(shifted, 5, v_perp, v_par)
    assert abs(rel - ref) < 1e-6 * abs(ref)


def test_the_shares_of_the_waves_add_up_to_the_channelled_fraction():
    K = np.array([1.0, 2.9, 4.0]) * 1.602176634e-13
    branches = [(ac.branch_case("n5"), 5), (ac.branch_case("n13"), 13)]
    paths = ac.birth_paths(branches, K, np.array([1.0, 2.0, 1.0]), ac.MIRROR_RATIO_R5, n_xi=40, n_path=40, n_quad=601)
    limit = channelled_fraction_limit(ac.MIRROR_RATIO_R5)
    for E0 in ([3e5, 0.0], [3e5, 3e5], [1e4, 2e6]):
        sh = ac.split_shares(paths, np.array(E0))
        assert abs(sh.sum() - limit) < 2e-3 * limit            # midpoint rule in the pitch
        assert np.all(sh >= 0.0)
    assert ac.split_shares(paths, np.array([3e5, 0.0]))[1] == 0.0
    # raising one wave's amplitude raises its share
    a, b = ac.split_shares(paths, np.array([3e5, 3e5])), ac.split_shares(paths, np.array([3e5, 1.2e6]))
    assert b[1] > a[1] and b[0] < a[0]


def test_transit_integral_in_a_field_with_a_shelf():
    """Uniform-field limit against the closed form; a shelf beyond the wave changes nothing; a shelf inside the
    wave leaves the pass of a fast alpha almost unchanged (the pass is too short to resolve the offset)."""
    case = ac.branch_case("n13")
    fr = alpha_frequencies(case, 13)
    v_par = np.array([1.0e6, 3.0e6, 1.0e7])
    v_perp = np.full_like(v_par, 1.2e7)
    flat = ac.transit_integral(case, 13, v_perp, v_par, shelf=1.0e-14, n_quad=20001)
    kappa = 13 * fr["Om_alpha"] * fr["delta"] / v_par
    exact = 2.0 * case.sigma_z * math.sqrt(math.pi) / v_par * np.exp(-(kappa * case.sigma_z) ** 2)
    assert np.allclose(flat, exact, rtol=2e-3)
    parabola = ac.transit_integral(case, 13, v_perp, v_par, relativistic=True)
    assert np.allclose(ac.transit_integral(case, 13, v_perp, v_par, relativistic=True, shelf=0.04), parabola, rtol=1e-12)
    shelved = ac.transit_integral(case, 13, v_perp, v_par, relativistic=True, shelf=0.0025)
    assert abs(shelved[2] / parabola[2] - 1.0) < 0.02 and abs(shelved[1] / parabola[1] - 1.0) < 0.05
