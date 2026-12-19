"""CPU tests for the T-339 stage 3-6 host pieces (the device law is gated against triple_host on the GPU)."""
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t276_alpha as ta  # noqa: E402
import t339_collisional as tc  # noqa: E402


def test_direct_law_matches_t276_at_30_keV():
    u = np.geomspace(.2, 12., 40)
    leg = ta.triples(u)
    for j, (q2, w) in enumerate(((tc.Q2E, tc.WE), (tc.Q2D, tc.WD), (tc.Q2T, tc.WT))):
        mine = tc.triple_host(u*u, q2, w, 1.)
        assert np.max(np.abs(mine-leg[j])/np.abs(leg[j])) < 1e-9


def test_temperature_scaling_of_the_law():
    # c(e; theta) = c1(e/theta)/sqrt(theta), b likewise, a = a1(e/theta)/theta^1.5 (spec item 7)
    e, th = np.geomspace(.5, 100., 20), .37
    r = tc.triple_host(e, tc.Q2D, 1., th)
    r1 = tc.triple_host(e/th, tc.Q2D, 1., 1.)
    assert np.allclose(r[:, 1], r1[:, 1]/math.sqrt(th), rtol=1e-12)
    assert np.allclose(r[:, 2], r1[:, 2]/math.sqrt(th), rtol=1e-12)
    assert np.allclose(r[:, 0], r1[:, 0]/th**1.5, rtol=1e-12)


def test_deck_pairs_groups_and_strata():
    d = tc.deck("alpha", 8, 99)
    n = len(d["s"])
    assert n == 2*8*tc.NG
    assert np.all(d["xi"][0::2] == -d["xi"][1::2]) and np.all(d["xi"][0::2] > 0)
    assert np.all(d["group"][0::2] == d["group"][1::2])
    assert np.all(np.bincount(d["group"]) == 16)
    inv, _ = tc.inverse_cdf("alpha", 1.)
    # one stratum per pair inside each group
    s = d["s"][0::2].reshape(tc.NG, 8)
    edges = inv(np.arange(9)/8)
    for row in s:
        assert np.all((row >= edges[:-1]-1e-12) & (row <= edges[1:]+1e-12))


def test_bader_source_peaks_in_core():
    s = np.linspace(0, .99, 1000)
    w = tc.birth_weight("bader", s)
    assert s[np.argmax(w)] < .3 and w[-1] < 1e-12*w.max()


def test_rotation_sign_matches_exb():
    r = tc.rotation_check()
    assert r["ok"] and r["chi_dot"] < 0


def test_retention_estimator():
    n = 2*4*tc.NG
    grp = np.repeat(np.arange(tc.NG), 8)
    res = dict(out=np.zeros((n, 16)), status=np.full(n, 2), V=np.zeros((n, 3)))
    res["status"][:16] = 1
    res["out"][:16, 1] = .5*117.3
    sel = np.ones(n, bool)
    r = tc.retention(res, sel, 117.3, grp)
    assert abs(r["f"]-(1-8/n)) < 1e-12 and r["censored"] == 0 and r["lost_paths"] == 16


def test_brackets_skip_unresolved_rows():
    amps = [0., .003, .01, .03, .1]
    iv = {0.: [.99, 1.], .003: [.754, .821], .01: [.665, .756], .03: [.564, .669], .1: [.432, .553]}
    b = tc.brackets_from(amps, iv)
    assert b["0.85"]["bracket"] == [0., .003] and b["0.85"]["unresolved_inside"] == []
    assert b["0.8"]["bracket"] == [0., .01] and b["0.8"]["unresolved_inside"] == [.003]
    assert b["0.75"]["bracket"] == [.003, .03] and b["0.75"]["unresolved_inside"] == [.01]
