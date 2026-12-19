"""Tests of the many-pass test-particle kernel ``opentrap.multibounce`` (CPU, a few seconds each)."""
from __future__ import annotations

import math

import numpy as np
import pytest

import opentrap.multibounce as mb
import opentrap.testparticle as tp

CASE = tp.PART_B_CASES["B5-L5"]


def test_no_wave_energy_bounce_time_and_turning_point():
    r = mb.run_bounce(CASE, 0.0, m_cross=3, n_v=8, n_ph=2, device="cpu")
    assert np.all(r["n_cross"] == 3) and not r["aborted"]
    k = r["k_hist"]
    assert np.max(np.abs(k[:, 1:] / k[:, :1] - 1.0)) < 1e-11           # energy is exact without the wave
    half = np.diff(r["s_hist"][:, 1:], axis=1) * r["dt"]                # harmonic bounce: pi L / v_perp0
    expect = math.pi * CASE.L / r["v_perp0"]
    assert np.max(np.abs(half / expect[:, None] - 1.0)) < 1e-4
    assert np.max(np.abs(r["z_max"] / (r["pitch0"] * CASE.L) - 1.0)) < 1e-6   # turning point at z = p L


def test_single_pass_matches_part_b_with_plain_boris():
    sp = CASE.make_species()
    fr = mb.case_frequencies(CASE)
    z_rec = 7.05 * CASE.sigma_z
    a = 0.5
    v_perp, v_par = tp.sample_velocities_maxwellian(8, sp.v_t, seed=777, flux_weighted=True)
    x, y, z, vx, vy, vz, th0 = tp.build_part_b_ensemble(v_perp, v_par, sp, CASE.B0, CASE.L, -z_rec, n_phi=4, n_x=4)
    ens = {"x": x, "y": y, "z": z, "vx": vx, "vy": vy, "vz": vz, "theta0": th0,
           "v_perp0": np.repeat(v_perp, 16) / math.sqrt(1.0 + (z_rec / CASE.L) ** 2)}
    ref = tp.run_part_b(sp, B0=CASE.B0, L=CASE.L, sigma_z=CASE.sigma_z, omega=fr["omega"], k_perp=CASE.k_perp,
                        E0=a * CASE.E0_sat, z_s_over_sigma=7.05, steps_per_Tp=140, n_phi=4, n_x=4,
                        v_perp_custom=v_perp, v_par_custom=v_par, track_max_z=True)
    r = mb.run_bounce(CASE, a, m_cross=1, ensemble=ens, freq_corr=False, steps_per_Tp=140, device="cpu")
    T_J = r["T_J"]
    dK = (r["k_hist"][:, 1] - r["k_hist"][:, 0]) / T_J
    dK_ref = (ref["K_end"] - ref["K0"]) / T_J
    assert np.all(r["n_cross"] == 1) and np.all(ref["status"] == 1)
    rms = math.sqrt(float(np.mean(dK_ref ** 2)))
    assert rms > 1e-3                                                   # a real kick
    assert math.sqrt(float(np.mean((dK - dK_ref) ** 2))) < 1e-4 * rms


def test_batch_equals_single_runs_and_step_multiplier():
    kw = dict(n_v=4, n_ph=4, seed=11)
    members = [{"a": 0.125, **kw}, {"a": 0.5, **kw}, {"a": 0.5, "b_scale": 1.01, **kw},
               {"a": 0.125, "steps_mult": 2, **kw}]
    batch = mb.run_bounce_batch(CASE, members, m_cross=2, device="cpu")
    for m_, rb in zip(members, batch):
        m2 = dict(m_)
        a = m2.pop("a")
        mult = m2.pop("steps_mult", 1)
        single = mb.run_bounce(CASE, a, m_cross=2, device="cpu", steps_per_Tp=140 * mult, **m2)
        assert rb["steps_per_Tp"] == single["steps_per_Tp"]
        np.testing.assert_allclose(rb["k_hist"], single["k_hist"], rtol=1e-12, atol=0.0)
        np.testing.assert_array_equal(rb["n_cross"], single["n_cross"])
    T_J = batch[0]["T_J"]
    kick = lambda r_: math.sqrt(float(np.mean(((r_["k_hist"][:, 1] - r_["k_hist"][:, 0]) / T_J) ** 2)))
    assert kick(batch[1]) / kick(batch[0]) == pytest.approx(16.0, rel=0.25)   # kick ~ a^2
    assert kick(batch[2]) < 0.35 * kick(batch[1])                              # off resonance: smaller
    assert kick(batch[3]) == pytest.approx(kick(batch[0]), rel=0.05)           # half the time step


def test_weak_collisions_keep_the_energy_and_change_the_pitch():
    kw = dict(m_cross=4, n_v=8, n_ph=2, device="cpu")
    plain = mb.run_bounce(CASE, 0.0, **kw)
    coll = mb.run_bounce(CASE, 0.0, scatter=3e-2, **kw)
    again = mb.run_bounce(CASE, 0.0, scatter=3e-2, block_seconds=0.05, **kw)       # different batching of the steps
    k = coll["k_hist"]
    assert np.all(coll["n_cross"] == 4)
    assert np.max(np.abs(k[:, 1:] / k[:, :1] - 1.0)) < 1e-11                       # a turn, not a kick
    assert np.max(np.abs(coll["z_max"] / plain["z_max"] - 1.0)) > 1e-3             # turning points moved
    np.testing.assert_array_equal(coll["s_hist"], again["s_hist"])                 # same random numbers


def test_common_random_numbers_and_chunks():
    full = mb.build_bounce_ensemble(CASE, n_v=8, n_ph=4, z_launch=1.0, seed=5)
    parts = [mb.build_bounce_ensemble(CASE, n_v=8, n_ph=4, z_launch=1.0, seed=5, chunk=(k, 2)) for k in (0, 1)]
    assert sorted(np.concatenate([p["i_v"] for p in parts]).tolist()) == sorted(full["i_v"].tolist())
    sel = np.isin(full["i_v"], parts[1]["i_v"])
    np.testing.assert_array_equal(full["vx"][sel], parts[1]["vx"])
    p = full["pitch0"]
    assert p.min() >= 0.25 and p.max() <= 2.0
    small = mb.build_bounce_ensemble(CASE, n_v=4, n_ph=4, z_launch=1.0, seed=5)   # first samples of the same set
    np.testing.assert_array_equal(small["vx"], full["vx"][: len(small["vx"])])
    tw = mb.build_bounce_ensemble(CASE, n_v=4, n_ph=4, z_launch=1.0, seed=5, twin_eps=1e-7)
    assert len(tw["x"]) == 2 * len(small["x"]) and np.all(tw["twin"][len(small["x"]):] == 1)
    with pytest.raises(ValueError):
        mb.build_bounce_ensemble(CASE, n_v=8, n_ph=4, z_launch=1.3, p_min=0.25)   # turning point inside the layer


def _synthetic(k_hist: np.ndarray) -> dict:
    n = len(k_hist)
    rng = np.random.default_rng(3)
    return {"T_J": 1.0, "m_cross": k_hist.shape[1] - 1, "k_hist": k_hist, "n_cross": np.full(n, k_hist.shape[1] - 1),
            "twin": np.zeros(n, dtype=np.int8), "i_v": np.repeat(np.arange(n // 16), 16).astype(np.int32),
            "pitch0": rng.uniform(0.25, 2.0, n), "v_perp0": np.full(n, 2.0e6), "z_max": np.ones(n), "L": 5.0,
            "mass": 1.8e-26, "frequencies": {"j": 11.0, "Om_s0": 4.3e8, "delta": 2e-3}, "twin_eps": 0.0}


def test_statistics_distinguish_diffusion_from_bounded_motion():
    rng = np.random.default_rng(1)
    n, M = 4096, 50
    walk = np.concatenate([np.ones((n, 1)), 1.0 + np.cumsum(1e-3 * rng.standard_normal((n, M)), axis=1)], axis=1)
    st = mb.bounce_statistics(_synthetic(walk))
    assert st["frac_complete"] == 1.0
    assert st["all"]["D"][-1] == pytest.approx(1.0, abs=0.1)
    assert st["D_last"] == pytest.approx(st["all"]["D"][-1], rel=1e-9)
    assert 0.0 < st["D_last_se"] < 0.2
    assert abs(st["lag1_kick_correlation"]) < 0.05
    m = np.arange(M + 1)
    phase = rng.uniform(0.0, 2.0 * math.pi, (n, 1))
    bounded = 1.0 + 1e-3 * (np.sin(0.9 * m[None, :] + phase) - np.sin(phase))
    sb = mb.bounce_statistics(_synthetic(bounded))
    assert sb["all"]["D"][-1] < 0.1
    live = mb.spread_curve(walk, np.full(n, M), 1.0)
    assert len(live["m"]) == M and live["D"][0] == pytest.approx(1.0)
    half_done = np.where(np.arange(n) < n // 2, M, 10)
    assert len(mb.spread_curve(walk, half_done, 1.0)["m"]) == M        # half of the ions reached every pass
    assert len(mb.spread_curve(walk, np.where(np.arange(n) < n // 4, M, 10), 1.0)["m"]) == 10


def test_twin_divergence_reports_exponential_phase():
    n, M = 256, 30
    rng = np.random.default_rng(2)
    base = 1.0 + np.cumsum(1e-3 * rng.standard_normal((n, M + 1)), axis=1)
    sep = np.minimum(1e-9 * np.exp(1.5 * np.arange(M + 1)), 1e-3)[None, :] * rng.uniform(0.5, 1.5, (n, 1))
    res = _synthetic(np.concatenate([base, base + sep]))
    res["twin"] = np.concatenate([np.zeros(n, dtype=np.int8), np.ones(n, dtype=np.int8)])
    res["i_v"] = np.tile(np.repeat(np.arange(n // 16), 16), 2).astype(np.int32)    # a twin shares its velocity sample
    res["twin_eps"] = 1e-7
    tw = mb.twin_divergence(res)
    assert tw["n_pairs"] == n
    assert tw["log_growth_per_pass"] == pytest.approx(1.5, abs=0.2)


def test_merge_keeps_every_ion():
    kw = dict(n_v=4, n_ph=2, seed=3)
    parts = [mb.run_bounce(CASE, 0.25, m_cross=1, device="cpu", chunk=(k, 2), **kw) for k in (0, 1)]
    whole = mb.run_bounce(CASE, 0.25, m_cross=1, device="cpu", **kw)
    merged = mb.merge_bounce_results(parts)
    assert merged["n_particles"] == whole["n_particles"]
    order_m, order_w = np.argsort(merged["i_v"], kind="stable"), np.argsort(whole["i_v"], kind="stable")
    np.testing.assert_allclose(merged["k_hist"][order_m], whole["k_hist"][order_w], rtol=1e-12)


def test_second_wave_adds_coherently_and_beats_at_the_sum_frequency():
    kw = dict(n_v=8, n_ph=4, seed=21)
    T_J = None
    same = {"domega_rel": 0.0, "k_rel": 1.0, "phase": "same"}
    one, split, only2 = mb.run_bounce_batch(CASE, [{"a": 0.5, **kw}, {"a": 0.3, "a2": 0.2, **kw}, {"a": 0.0, "a2": 0.5, **kw}],
                                            m_cross=1, device="cpu", second_wave=same)
    T_J = one["T_J"]
    np.testing.assert_allclose(split["k_hist"], one["k_hist"], rtol=1e-11)   # same wave written as a sum of two
    np.testing.assert_allclose(only2["k_hist"], one["k_hist"], rtol=1e-11)
    # two waves of half the power each, close in frequency, independent phases: the kick variance is
    # 1/4 + 1/4 (each wave with itself) + 1 (the beat at the sum frequency) of the single-wave value
    kw = dict(n_v=64, n_ph=16, seed=22)
    h = 0.5 / math.sqrt(2.0)
    ref, two, no_beat = mb.run_bounce_batch(CASE, [{"a": 0.5, **kw}, {"a": h, "a2": h, **kw}, {"a": h, **kw}],
                                            m_cross=1, device="cpu", second_wave={"domega_rel": 2.0e-4})
    var = lambda r_: float(np.mean(((r_["k_hist"][:, 1] - r_["k_hist"][:, 0]) / T_J) ** 2))
    assert var(no_beat) / var(ref) == pytest.approx(0.25, rel=0.05)
    assert var(two) / var(ref) == pytest.approx(1.5, rel=0.2)
    with pytest.raises(ValueError):
        mb.run_bounce_batch(CASE, [{"a": 0.1, "a2": 0.1, "twin_eps": 1e-7, **kw}], m_cross=1, device="cpu")


def test_second_wave_with_its_own_axial_width():
    # the second wave alone, narrower than the first, is the first wave of a narrower case: same ions, same
    # cut-off plane, same phases
    import dataclasses

    rel = 0.7
    narrow = dataclasses.replace(CASE, sigma_z=rel * CASE.sigma_z)
    ens = mb.build_bounce_ensemble(CASE, n_v=8, n_ph=4, z_launch=7.05 * CASE.sigma_z, seed=31)
    a = mb.run_bounce_batch(CASE, [{"a": 0.0, "a2": 0.4, "ensemble": ens}], m_cross=1, device="cpu",
                            second_wave={"sigma_rel": rel, "phase": "same"})[0]
    b = mb.run_bounce_batch(narrow, [{"a": 0.4, "ensemble": ens}], m_cross=1, device="cpu",
                            z_cut_over_sigma=7.0 / rel)[0]
    kick = b["k_hist"][:, 1] - b["k_hist"][:, 0]
    assert np.sqrt(np.mean(kick ** 2)) > 1e-4 * b["T_J"]
    np.testing.assert_allclose(a["k_hist"][:, 1] - a["k_hist"][:, 0], kick, rtol=1e-7, atol=1e-9 * np.abs(kick).max())
    # all the work was done by the second wave
    np.testing.assert_allclose(a["w2_hist"][:, 1], a["k_hist"][:, 1] - a["k_hist"][:, 0], rtol=1e-6,
                               atol=1e-8 * np.abs(kick).max())
    wide = mb.run_bounce_batch(CASE, [{"a": 0.0, "a2": 0.4, "ensemble": ens}], m_cross=1, device="cpu",
                               second_wave={"phase": "same"})[0]
    assert not np.allclose(wide["k_hist"][:, 1] - wide["k_hist"][:, 0], kick, rtol=1e-2, atol=0.0)
    with pytest.raises(ValueError):
        mb.run_bounce_batch(CASE, [{"a": 0.1, "a2": 0.1, "n_v": 2, "n_ph": 2}], m_cross=1, device="cpu",
                            second_wave={"sigma_rel": 0.0})


def _by_ion(res: dict, key: str) -> np.ndarray:
    return res[key][np.lexsort((res["slot"], res["i_v"]))]


def test_phase_lattice_is_shifted_over_the_whole_period():
    two_pi = 2.0 * math.pi
    full = mb.build_bounce_ensemble(CASE, n_v=1024, n_ph=16, z_launch=1.0, seed=5)
    cell = mb.build_bounce_ensemble(CASE, n_v=1024, n_ph=16, z_launch=1.0, seed=5, phase_shift="cell")
    for name in ("phi", "theta0"):                       # every sample: 16 equally spaced values of each phase
        srt = np.sort(full[name].reshape(1024, 16), axis=1)
        gaps = np.diff(np.concatenate([srt, srt[:, :1] + two_pi], axis=1), axis=1)
        np.testing.assert_allclose(gaps, two_pi / 16.0, atol=1e-9)
        assert 0.0 <= full[name].min() and full[name].max() < two_pi
    # cos(7 phi - theta) is the harmonic this lattice cannot average within a sample (7 - 7 = 0 mod 16);
    # the random shift has to do it across samples, which needs the whole period
    alias = lambda e_: np.cos(7.0 * e_["phi"] - e_["theta0"]).reshape(1024, 16)
    assert np.ptp(alias(full), axis=1).max() < 1e-9      # constant within a sample: aliased indeed
    assert abs(alias(full).mean()) < 0.08                 # 0.707 / sqrt(1024) = 0.022
    assert alias(cell).mean() > 0.2                       # the one-cell shift leaves a bias (about 0.27)
    np.testing.assert_array_equal(full["vx"].shape, cell["vx"].shape)
    wide = mb.build_bounce_ensemble(CASE, n_v=2, n_ph=35, z_launch=1.0, seed=5)
    assert len(np.unique(np.round(wide["theta0"][:35], 9))) == 35      # generator coprime with n_ph
    np.testing.assert_array_equal(wide["slot"][:35], np.arange(35))


def test_twins_stay_paired_when_chunks_are_merged():
    kw = dict(n_v=4, n_ph=2, seed=3, twin_eps=1e-7)
    parts = [mb.run_bounce(CASE, 0.25, m_cross=2, device="cpu", chunk=(k, 2), **kw) for k in (0, 1)]
    whole = mb.run_bounce(CASE, 0.25, m_cross=2, device="cpu", **kw)
    tm, tw = mb.twin_divergence(mb.merge_bounce_results(parts)), mb.twin_divergence(whole)
    assert tm["n_pairs"] == tw["n_pairs"] == 8
    np.testing.assert_allclose(tm["median_abs_dK_over_T"], tw["median_abs_dK_over_T"], rtol=1e-3)
    broken = mb.merge_bounce_results(parts)
    broken["i_v"] = broken["i_v"].copy()
    broken["i_v"][0] = 99                                 # an ion without its twin: no pairing is reported
    assert mb.twin_divergence(broken) == {}


def test_random_numbers_do_not_depend_on_the_batch_layout():
    kw = dict(n_v=4, n_ph=2, seed=9, scatter=1e-2)
    alone = mb.run_bounce(CASE, 0.0, m_cross=3, device="cpu", **kw)
    _, second, third = mb.run_bounce_batch(CASE, [{"a": 0.0, "n_v": 8, "n_ph": 2, "seed": 4, "scatter": 1e-2},
                                                  {"a": 0.0, **kw}, {"a": 0.0, **kw}], m_cross=3, device="cpu")
    np.testing.assert_array_equal(second["s_hist"], alone["s_hist"])      # same turns wherever the member sits
    np.testing.assert_array_equal(third["s_hist"], alone["s_hist"])
    merged = mb.merge_bounce_results([mb.run_bounce(CASE, 0.0, m_cross=3, device="cpu", chunk=(k, 2), **kw) for k in (0, 1)])
    np.testing.assert_array_equal(_by_ion(merged, "s_hist"), _by_ion(alone, "s_hist"))
    two = dict(n_v=4, n_ph=2, seed=9, a2=0.1)             # second-wave phases follow the ion, not its position
    sw = {"domega_rel": 1.0e-3}
    whole = mb.run_bounce(CASE, 0.1, m_cross=1, device="cpu", second_wave=sw, **two)
    merged = mb.merge_bounce_results([mb.run_bounce(CASE, 0.1, m_cross=1, device="cpu", second_wave=sw, chunk=(k, 2), **two)
                                      for k in (0, 1)])
    np.testing.assert_allclose(_by_ion(merged, "k_hist"), _by_ion(whole, "k_hist"), rtol=1e-12)


def test_persistence_of_one_pass_and_the_error_of_the_mean():
    k = np.ones((16, 2))
    k[0, 1] = 11.0                                        # one ion of the first velocity sample gains 10 T
    res = _synthetic(k)
    res["i_v"] = np.array([0] + [1] * 15, dtype=np.int32)
    p = mb.persistence_statistics(res)
    assert p["D_last"] == pytest.approx(1.0) and p["D_late"] == pytest.approx(1.0)   # Var(0) = 0
    assert p["mean_dK_last_over_T"] == pytest.approx(0.625)
    assert p["mean_dK_last_se"] == pytest.approx(math.sqrt(2.0 * 2.0 * 9.375 ** 2) / 16.0)   # cluster sums about the mean
    assert math.isnan(p["lag1"])
