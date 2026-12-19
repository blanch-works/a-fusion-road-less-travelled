"""T-297 two-temperature alpha kernel: known answers against T-276 at T_e = T_i, the independent coefficient route,
the exact references, and small GPU runs. GPU slot via the launcher."""
from pathlib import Path
import math

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def tq():
    import os
    import sys
    import tempfile
    os.environ["OPENTRAP_HOME"] = tempfile.mkdtemp()
    sys.path.insert(0, str(ROOT/"scripts"))
    import t297_alpha_te
    return t297_alpha_te


def test_theta_one_is_t276_bitwise(tq):
    ta = tq.ta
    u = np.r_[0., np.random.default_rng(1).uniform(0, 20, 4000)]
    assert np.array_equal(tq.triples_te(u, 30.), ta.triples(u))
    a, p = ta.tables()
    b, q = tq.tables_te(30.)
    assert np.array_equal(a, b) and np.array_equal(p, q)


def test_nrl_route(tq):
    for te in (25., 15.):
        for u in (.02, .7, 1.3, 4., 10.8, 18.):
            mine = tq.triples_te(u, te)[:, 0, :]
            assert np.max(np.abs(mine/tq.triples_nrl(u, te)-1)) <= 1e-11


def test_drag_scales_with_temperature(tq):
    # electron drag at high speed (small x): a_e = (1 + q^2) c_e / theta with c_e ~ theta^(-1/2)
    u = 10.
    a30 = tq.triples_te(u, 30.)[0, 0, 0]
    a15 = tq.triples_te(u, 15.)[0, 0, 0]
    assert a15/a30 == pytest.approx(2**1.5, rel=2e-2)
    assert np.array_equal(tq.triples_te(u, 15.)[1:], tq.triples_te(u, 30.)[1:])


def test_exact_references(tq):
    ta = tq.ta
    ex = tq.exact_passage(30.)
    assert ex["mean_time_tau_star"] == pytest.approx(ta.exact_mean_time(ta.E_MONO/ta.T_KEV), rel=1e-8)
    want = ta.T_KEV*ta.F_quad(ta.E_MONO/ta.T_KEV, ta.Y_H)
    assert np.max(np.abs(np.array(list(ex["heat_keV"].values()))-want)) <= 1e-6
    st = tq.exact_stationary(30.)
    assert st["mean_y"] == pytest.approx(1.5, abs=1e-9)
    assert max(abs(v) for v in st["heat_rate_keV_per_tau"].values()) <= 1e-9
    cold = tq.exact_passage(15.)
    assert cold["mean_time_tau_star"] < .6*ex["mean_time_tau_star"]
    assert cold["heat_keV"]["e"] > ex["heat_keV"]["e"]
    assert abs(cold["heat_total_keV"]-cold["drop_keV"]) <= 1e-6
    sc = tq.exact_stationary(15.)
    assert 22.5 < sc["mean_energy_keV"] < 45.
    assert sc["heat_rate_keV_per_tau"]["e"] > 0 > sc["heat_rate_keV_per_tau"]["D"]+sc["heat_rate_keV_per_tau"]["T"]
    assert sum(sc["heat_rate_keV_per_tau"].values()) == pytest.approx(0., abs=1e-9)


def test_kernel_theta_one_matches_t276(tq):
    ta = tq.ta
    s = tq.stream_of("kick", 999)
    U0, y0, _ = ta.SOURCES["mono3520"](s, 4096)
    prompt = ta.lost_host(U0, tq.MASKS).astype(np.int32)
    a = ta.run_paths(U0, prompt, s, 256, 0, lambda: None, masks=tq.MASKS, steps=4096)
    b = tq.run_paths(U0, prompt, s, 256, 0, lambda: None, 30., masks=tq.MASKS, steps=4096)
    for k in ("v", "status", "step", "ystop", "resid", "base", "snap", "umax"):
        assert np.array_equal(a[k], b[k]), k
    for m in range(len(tq.MASKS)):
        live = b["status"][:, m] != 0
        q32 = b["snap"][live, 4*m+1:4*m+4]
        q64 = b["snap64"][live, 5*m+1:5*m+4]
        assert np.max(np.abs(q32-q64)) <= 1e-4*np.max(np.abs(q64))
        assert np.max(np.abs(b["snap"][live, 4*m]-b["snap64"][live, 5*m])) <= 1e-4*np.max(b["snap64"][live, 5*m])


def test_ledger_and_colder_slowing(tq):
    ta = tq.ta
    n = 8192
    s = tq.stream_of("kick", 998)
    U0 = ta.directions(s, n)*math.sqrt(ta.E_MONO/ta.T_KEV)
    z = np.zeros((n, 1), np.int32)
    out = {te: tq.run_paths(U0, z, s, 256, ta.HORIZON, lambda: None, te, masks=tq.ONE, escape=False)
           for te in (30., 15.)}
    for te, o in out.items():
        assert np.all(o["status"][:, 0] == 2)
        L = tq.ledger_cols(U0, o, np.zeros((n, 1), bool), tq.ONE)[tq.ONE[0]["name"]]["L"]
        assert abs(L.mean()) <= 4*L.std()/math.sqrt(n)
    t30, t15 = (out[te]["step"][:, 0].mean()/256 for te in (30., 15.))
    ex30, ex15 = (tq.exact_passage(te)["mean_time_tau_star"] for te in (30., 15.))
    assert t30 == pytest.approx(ex30, rel=.02)
    assert t15 == pytest.approx(ex15, rel=.02)
