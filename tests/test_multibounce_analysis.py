"""Tests of the arithmetic in ``scripts/analyse_stage3a_multibounce.py`` (no simulation)."""
from __future__ import annotations

import importlib.util
import math
from pathlib import Path

import numpy as np
import pytest

_PATH = Path(__file__).resolve().parents[1] / "scripts" / "analyse_stage3a_multibounce.py"
_spec = importlib.util.spec_from_file_location("analyse_stage3a_multibounce", _PATH)
an = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(an)


def test_ratio_at_solves_the_balance_and_survives_no_ion_heating():
    a, ratio = an.ratio_at(121.0, 0.0, 1.0)
    assert a == pytest.approx(11.0) and ratio == 0.0
    a, ratio = an.ratio_at(6.0, 2.0, 1.0)                      # a^2 + 2 a^4 = 6  ->  a^2 = 1.5
    assert a * a == pytest.approx(1.5) and ratio == pytest.approx(3.0)
    a, ratio = an.ratio_at(1.0, 1e-30, 1.0)                    # no cancellation for a weak ion sink
    assert a == pytest.approx(1.0) and ratio == pytest.approx(1e-30)


def test_solve_amplitude_reports_missing_and_multiple_roots():
    xs, ones = [0.01, 0.1, 1.0], [1.0, 1.0, 1.0]
    a, n = an.solve_amplitude(6.0, 1.0, 2.0, xs, ones)
    assert a * a == pytest.approx(1.5, rel=1e-6) and n == 1
    with pytest.raises(ValueError):                             # root at a = 11, outside the range: no silent end point
        an.solve_amplitude(121.0, 1.0, 1.0, xs, [0.0, 0.0, 0.0])
    # persistence collapsing between a = 0.1 and 0.2 makes the power non-monotonic: three steady amplitudes
    xs3, ds3 = [0.05, 0.1, 0.2, 1.0], [1.0, 1.0, 0.0, 0.0]
    p_ch = 0.8 * (1e-3 * 0.1 ** 2 + 0.1 ** 4)
    a, n = an.solve_amplitude(p_ch, 1e-3, 1.0, xs3, ds3)
    assert n == 3 and a < 0.1
    assert 1e-3 * a * a + a ** 4 == pytest.approx(p_ch, rel=1e-6)


def _first_pass(n_v: int = 8, n_ph: int = 4) -> dict:
    n = n_v * n_ph
    rng = np.random.default_rng(0)
    k = np.ones((n, 2))
    k[:, 1] += 1e-3 * rng.standard_normal(n)
    return {"T_J": 1.0, "k_hist": k, "n_cross": np.ones(n, dtype=np.int32), "twin": np.zeros(n, dtype=np.int8),
            "i_v": np.repeat(np.arange(n_v), n_ph).astype(np.int32), "pitch0": np.tile(np.linspace(0.3, 1.9, n_v), n_ph)}


def test_confined_coefficient_needs_every_first_pass_and_the_assumed_pitch_range():
    r = _first_pass()
    out = an.confined_coefficient(r, 0.125, 2.0, 1.0)
    u = lambda p: p * p / (1.0 + p * p)
    F = u(2.0) - u(0.25)
    d1 = r["k_hist"][:, 1] - 1.0
    assert out["coverage"] == 1.0
    assert out["pitch_range"]["c_ion_W_m2"] == pytest.approx(2.0 * F * np.mean(d1 * d1) / (2.0 * 0.125 ** 4))
    assert out["confined"]["c_ion_W_m2"] == pytest.approx(2.0 * F * np.mean(d1 * d1 * (r["pitch0"] <= 1.0)) / (2.0 * 0.125 ** 4))
    assert out["confined"]["flux_share"] == pytest.approx(F * np.mean(r["pitch0"] <= 1.0))
    missing = dict(r, n_cross=np.where(np.arange(len(d1)) < 4, 0, 1).astype(np.int32))
    with pytest.raises(ValueError):
        an.confined_coefficient(missing, 0.125, 2.0, 1.0)
    with pytest.raises(ValueError):
        an.confined_coefficient(dict(r, pitch0=r["pitch0"] * 1.2), 0.125, 2.0, 1.0)
    assert math.isfinite(out["confined"]["se"])


def test_parallel_collision_rate_follows_the_nrl_formula():
    # nu_par = sum_b (psi(x_b) / x_b) nu_0, no factor 2 (a factor 2 was caught by Neon in Council 6)
    import math
    from opentrap.species import EPS0, ev_to_joule, make_species
    K = 3.3
    sp = make_species("B11", 1e19, T_eV=3.0e5, mass_mode="real")
    T = ev_to_joule(3.0e5)
    v = math.sqrt(2.0 * K * T / sp.mass)
    want = 0.0
    for name, dens in (("p", 8.5e19), ("B11", 1.5e19)):
        fb = make_species(name, dens, T_eV=3.0e5, mass_mode="real")
        x = fb.mass * v * v / (2.0 * T)
        psi = math.erf(math.sqrt(x)) - 2.0 / math.sqrt(math.pi) * math.sqrt(x) * math.exp(-x)
        want += psi / x * dens * sp.charge ** 2 * fb.charge ** 2 * 20.0 / (4.0 * math.pi * EPS0 ** 2 * sp.mass ** 2 * v ** 3)
    got = float(an.nu_parallel("B11", np.array([K]))[0])
    assert got == pytest.approx(want, rel=1e-12)
    assert 60.0 < 4.0 * K * K * got < 100.0            # energy diffusion of a 3.3 T boron ion, T^2 / s


def test_net_share_is_one_for_a_drift_that_matches_half_the_variance_and_sees_a_boundary_term():
    rng = np.random.default_rng(3)
    n_v, n_ph = 40, 16
    iv = np.repeat(np.arange(n_v), n_ph)
    pitch = np.repeat(np.linspace(0.3, 1.9, n_v), n_ph)
    amp = np.repeat(rng.uniform(0.5e-3, 2e-3, n_v), n_ph)
    phase = np.tile(2.0 * np.pi * np.arange(n_ph) / n_ph, n_v)
    drift = 0.25 * amp ** 2                                   # half the variance of amp * cos(phase)
    drift = np.where(pitch <= 1.0, 0.4 * drift, drift)        # the low-pitch class keeps 40% of it
    k0 = np.ones(n_v * n_ph)
    r = {"n_cross": np.full(n_v * n_ph, 3), "twin": np.zeros(n_v * n_ph, dtype=np.int8), "T_J": 1.0, "i_v": iv,
         "pitch0": pitch, "k_hist": np.stack([k0, k0 + amp * np.cos(phase) + drift], axis=1)}
    low, high = an.net_share(r, 0.25, 1.0), an.net_share(r, 1.0, 2.0)
    assert low["ratio"] == pytest.approx(0.4, rel=1e-3) and high["ratio"] == pytest.approx(1.0, rel=1e-3)
    assert low["n_velocity_samples"] + high["n_velocity_samples"] == n_v


def test_merit_and_the_ratio_at_the_pass_mark():
    assert an.merit(8.888888888888889, 0.54) == pytest.approx(0.0, abs=1e-12)      # boron breaks even at 8.9
    assert an.merit(4.8, 1.0) == pytest.approx(0.0, abs=1e-12)                     # protons at 4.8
    assert an.merit(0.0, 1.0) == pytest.approx(-4.8) and an.merit(1e9, 0.54) == pytest.approx(0.54, rel=1e-6)
    for w in (0.54, 1.0):
        assert an.merit(an.ratio_for_merit(an.MERIT_MARK, w), w) == pytest.approx(an.MERIT_MARK)
    assert an.ratio_for_merit(0.35, 0.54) == pytest.approx(27.1, abs=0.05)
    assert an.ratio_for_merit(0.35, 1.0) == pytest.approx(7.92, abs=0.01)


def test_class_gain_after_separates_pitch_classes_and_counts_only_complete_histories():
    n_v, n_ph, n_m = 30, 8, 12
    iv = np.repeat(np.arange(n_v), n_ph)
    pitch = np.repeat(np.linspace(0.3, 1.9, n_v), n_ph)
    sign = np.tile(np.array([1.0, -1.0] * (n_ph // 2)), n_v)
    m = np.arange(n_m + 1)[None, :]
    drift = np.where(pitch <= 1.0, 0.0, 2e-3)[:, None] * m                # only the high-pitch class gains
    k = 1.0 + 0.01 * sign[:, None] * np.sqrt(m) + drift
    n_cross = np.full(n_v * n_ph, n_m)
    n_cross[0] = 5                                                        # one incomplete history, left out
    r = {"n_cross": n_cross, "twin": np.zeros(n_v * n_ph, dtype=np.int8), "T_J": 1.0, "i_v": iv, "pitch0": pitch, "k_hist": k}
    low = an.class_gain_after(r, 0.25, 1.0, crossings=(4, 12))
    high = an.class_gain_after(r, 1.0, 2.0, crossings=(4, 12))
    assert [x["crossings"] for x in low] == [4, 12]
    n_low = int(np.sum(pitch <= 1.0)) - 1                                 # one ion missing from a balanced class
    assert low[1]["mean"] == pytest.approx(-0.01 * math.sqrt(12.0) / n_low)
    assert low[1]["half_variance"] == pytest.approx(0.5 * 0.01 ** 2 * 12) and low[1]["ratio"] == pytest.approx(low[1]["mean"] / 6e-4)
    assert high[1]["mean"] == pytest.approx(0.024) and high[0]["mean"] == pytest.approx(0.008)
    assert high[1]["half_variance"] == pytest.approx(0.5 * (0.01 ** 2 * 12 + 0.024 ** 2))
