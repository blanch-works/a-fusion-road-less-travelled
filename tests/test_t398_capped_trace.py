"""T-398 synthetic ledger, frozen gates and byte replay. GPU tests via verify only."""
import os
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t398_capped_trace as m  # noqa: E402

d = m.d


@pytest.fixture(autouse=True)
def isolated(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))


def mock(energies, statuses):
    n = len(statuses)
    z = np.zeros((n, 14))
    z[:, d.E] = energies
    return dict(st=z, status=np.array(statuses, np.int32), step=np.zeros(n, np.int32))


@pytest.mark.parametrize("w,h,upper,uh,cap,call", [
    ((16, 1), (14, 1), (20, 1), (19, 1), False, "miss_hot"),
    ((19, 1), (10, 1), (21, 1), (12, 1), False, "miss_total"),
    ((15, 0), (10, 0), (15, 0), (10, 0), False, "pass"),
    ((14, 1), (9, 1), (15, 1), (10, 1), False, "continue"),
    ((14, 1), (9, 1), (15, 1), (10, 1), True, "unresolved")])
def test_branch(w, h, upper, uh, cap, call):
    outcome, limits = m.verdict(w, h, upper, uh, cap)
    assert outcome == call
    assert limits["lower"] == w[0]-3.21*w[1]
    assert limits["lower_hot"] == h[0]-3.21*h[1]
    assert limits["upper"] == upper[0]+3.21*upper[1]
    assert limits["upper_hot"] == uh[0]+3.21*uh[1]


def test_wall_live_charge_and_paired_errors():
    a = mock([1000, 999, 999, 3600, 30], [1, 1, 0, 0, 2])
    well = np.array([True, False, True, False, True])
    r = m.score(a, np.zeros(5, bool), well)
    for key, values in {"W": [1000, 999, 0, 0, 0], "W_hot": [1000, 0, 0, 0, 0],
                        "C": [0, 0, 3520, 3600, 0], "L": [0, 0, 999, 3600, 0],
                        "L_hot": [0, 0, 0, 3600, 0], "WC": [1000, 999, 3520, 3600, 0],
                        "HC": [1000, 0, 3520, 3600, 0]}.items():
        points = 100*np.array(values)/3520
        assert r[key] == pytest.approx(points.mean())
        assert r["se_"+key] == pytest.approx(points.std(ddof=1)/np.sqrt(5))
    assert r["well"]["W"]+r["other"]["W"] == pytest.approx(r["W"])
    assert r["shape"]["x"]["zero_fraction"] == .6
    assert r["bins"]["counts"][3] == 1
    assert sum(r["bins"]["wall_points"]) == pytest.approx(r["W"])


def test_reheated_then_lost():
    n = 8192
    a = mock([3520]*750+[999]*512+[30]*(n-1262), [1]*750+[0]*512+[2]*(n-1262))
    below = (a["status"] == 0) & (a["st"][:, d.E] < 1000)
    well = np.arange(n) < 750
    r = m.score(a, below, well)
    assert r["L_hot"] == 0 and r["C"] == 6.25 and r["verdict"] == "continue"
    a["status"][below] = 1
    a["st"][below, d.E] = 1001
    r = m.score(a, below, well)
    # Under the revised 3.21-SE rule this original counterexample stays open.
    assert r["verdict"] == "continue" and r["reheated"]["hot"] == 512
    assert r["lower_hot"] == pytest.approx(10.9326171875-3.21*.3214825788073836)
    assert m.score(a, below, well, capped=True)["verdict"] == "unresolved"
    assert r["reheated"]["W_hot"] == pytest.approx(100*512*1001/n/3520)


def test_long_mesh_mark_and_counters():
    a = mock([3520]*1024, [0]*1024)
    b = mock([3520]*1024, [0]*1024)
    assert m.mesh_score(a, b)["passed"]
    b["status"][:11] = 1
    assert not m.mesh_score(a, b)["passed"]
    b["status"][:] = 0
    b["st"][:, d.E] -= 1
    assert not m.mesh_score(a, b)["passed"]
    b["st"][0, d.E] = 1000.5
    assert m.next_depth(b, np.zeros(1024, bool)) == 1


def test_equivalence_power():
    # At SE = 1/4, the permitted shift is half a point, or two SE.
    r = m.planning_power(np.full(3, .25))
    assert r["pass_at_zero"] == pytest.approx([.9544997361]*3)
    assert r["fail_at_one"] == pytest.approx([.9772498690]*3)
    assert r["joint_zero_floor"] == pytest.approx(1-3*.0455002639-2*.0026997961)
    # At two SE >= the margin, a continuous estimate has zero chance to pass.
    r = m.planning_power(np.array([.5, .6, 1.]))
    assert r["pass_at_zero"] == [0., 0., 0.]
    assert r["fail_at_one"] == [1., 1., 1.]


@pytest.fixture(scope="module")
def deck():
    if os.environ.get("T398_GPU_TESTS") != "1":
        pytest.skip("only via T-398 GPU verify")
    return d.Deck()


def test_production_replay_and_resume(deck):
    z = deck.physical(256)
    original = d.Batch(deck, z, stream=m.PROD_STREAM)
    for _ in range(4):
        original.advance(1024)
    a = mock(z[:, d.E], [0]*256)
    a["st"] = z.copy()
    p = m.Paths(deck, m.PROD, a, np.zeros(256, bool), 0)
    while p.done < 1537:
        p.advance(1537-p.done)
    raw = m.pack(p, "trial", [{"look": 1}])
    with pytest.raises(ValueError):
        m.unpack(raw, "wrong")
    arr, low, done, rows = m.unpack(raw, "trial")
    assert done == 1537 and rows == [{"look": 1}]
    p = m.Paths(deck, m.PROD, arr, low, done)
    while p.done < 4096:
        p.advance(4096-p.done)
    assert d.same(p.arr, original.arrays())
    assert not p.below.any()


def test_observer_matches_every_step_at_threshold(deck):
    z = deck.physical(128)
    ratio = np.linspace(999.99, 1000.04, len(z))/d.BIRTH
    z[:, 3] *= np.sqrt(ratio)
    z[:, 4] *= ratio
    z[:, d.E] *= ratio
    a = mock(z[:, d.E], [0]*len(z))
    a["st"] = z.copy()
    ref = d.Batch(deck, z, stream=m.PROD_STREAM)
    below = z[:, d.E] < m.HOT
    p = m.Paths(deck, m.PROD, a, below.copy(), 0)
    for _ in range(64):
        ref.advance(1)
        r = ref.arrays()
        below |= (r["status"] == 0) & (r["st"][:, d.E] < m.HOT)
    while p.done < 64:
        p.advance(64-p.done)
    assert np.any(below & (p.arr["st"][:, d.E] >= m.HOT))
    np.testing.assert_array_equal(p.below, below)
    assert d.same(p.arr, r)
