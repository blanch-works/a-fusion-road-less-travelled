"""T-399 paired gates, unscored checkpoints, disjoint cohorts and exact GPU replay."""
import os
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t399_capped_trace as t  # noqa: E402

d = t.d


@pytest.fixture(autouse=True)
def isolated(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.setattr(t, "CACHE", tmp_path/"cache")
    monkeypatch.setattr(t, "MIRROR", tmp_path/"backup")
    monkeypatch.setattr(t, "OUT", tmp_path/"result.json")


def mock(n):
    st = np.zeros((n, 14))
    st[:, d.E] = d.BIRTH
    return dict(st=st, step=np.zeros(n, np.int32), status=np.zeros(n, np.int32))


def test_archive_selection():
    archive = np.arange(65536)
    for tag in (t.A, t.B, t.C, t.F):
        low = 8192 if tag in (t.A, t.B) else 16384
        np.testing.assert_array_equal(t.selected(archive, tag), np.arange(low, low+8192))
        with pytest.raises(ValueError):
            t.selected(archive[:low+8191], tag)
    assert t.STREAM[t.A] == t.STREAM[t.B] != t.STREAM[t.C] == t.STREAM[t.F]
    assert t.DX[t.A] == t.DX[t.C] == .1 and t.DX[t.B] == t.DX[t.F] == .05


def test_horizons():
    v = 13029999.5
    assert t.target_depth(v, t.B) == 2*t.target_depth(v, t.A)
    assert .035 <= .1*t.target_depth(v, t.A)/v < .035+.1/v
    for look in range(1, 11):
        depth = t.target_depth(v, t.C, look)
        assert (depth-1)*.1/v < look*.019 <= depth*.1/v
        assert t.target_depth(v, t.F, look) == 2*depth
    with pytest.raises(ValueError):
        t.target_depth(v, t.C, 11)


def test_mesh_and_drift():
    a, b = mock(t.N), mock(t.N)
    a["st"][5, d.PEAK] = d.BIRTH*.0005
    assert t.check_pair(a, b)["passed"]
    b["st"][10, d.PEAK] = 1.761
    assert not t.check_pair(a, b)["passed"]
    b["st"][10, d.PEAK] = 0.
    a["status"][:100] = 1
    assert not t.check_pair(a, b)["passed"]
    a["status"][:] = 0
    a["st"][:, d.E] -= 1.
    assert not t.check_pair(a, b)["passed"]


def row(depth=5, hot=10., total=15.):
    return dict(depth=depth, lower_hot=hot, lower=total)


def test_no_pass_strict_and_last_look():
    assert t.coarse_decision(row(), 1) == "continue"
    assert t.coarse_decision(row(), 10) == "unresolved_no_call"
    assert t.coarse_decision(row(total=15.0001), 10) == "call"
    assert t.coarse_decision(row(hot=10.0001), 1) == "call"
    with pytest.raises(ValueError):
        t.coarse_decision(row(), 11)


@pytest.mark.parametrize("call,fine,marks", [
    (row(hot=11), row(10, 10, 16), []),
    (row(total=16), row(10, 11), []),
    (row(hot=11), row(10, 11), ["hot"]),
    (row(total=16), row(10, 11, 16), ["total"]),
    (row(hot=11, total=16), row(10, 10, 16), ["total"]),
    (row(hot=11, total=16), row(10, 11, 16), ["hot", "total"])])
def test_same_mark_at_same_horizon(call, fine, marks):
    assert t.confirm(call, fine) == ("resolved_miss" if marks else "unresolved_disagreement", marks)
    with pytest.raises(ValueError):
        t.confirm(call, dict(fine, depth=9))


@pytest.mark.parametrize("cap", [True, False])
def test_checkpoint_sequence(cap, monkeypatch):
    # Full stage transitions using synthetic arrays only. The fine halfway save is unscored.
    class Synthetic(t.Paths):
        def make(self, arr):
            return SimpleNamespace(dt=t.DX[self.tag]/100.)

    monkeypatch.setattr(t, "Paths", Synthetic)
    monkeypatch.setattr(t, "wells", lambda tag: np.zeros(t.N, bool))
    monkeypatch.setattr(t.m, "well_flags", lambda n: np.zeros(n, bool))
    deck = SimpleNamespace(sp={"v": 100.}, physical=lambda n: mock(n)["st"])
    budget = SimpleNamespace(elapsed=lambda: 1., exhausted=lambda: cap)

    def advance(p, target, looks):
        p.arr["step"][:] = p.done = target
        if p.tag in (t.C, t.F):
            p.arr["status"][:1500] = 1
        t.save(p, "trial", looks)

    t.write("tests.json", b"{}")
    t.execute("mesh", deck, "trial", budget, advance)
    if cap:
        assert d.read(t.OUT)["verdict"] == "unresolved_cap"
        assert d.read(t.OUT)["partial"]["completed_looks"] == []
        return
    for _ in range(4):
        t.execute("mesh", deck, "trial", budget, advance)
    assert d.read(t.OUT)["verdict"] == "stage1_pass"
    t.execute(t.C, deck, "trial", budget, advance)
    assert d.read(t.OUT)["verdict"] == "call"
    t.execute(t.F, deck, "trial", budget, advance)
    assert d.read(t.OUT)["verdict"] == "call"
    t.execute(t.F, deck, "trial", budget, advance)
    assert d.read(t.OUT)["verdict"] == "resolved_miss"
    assert len(d.read(t.CACHE/"looks.json")) == 2
    assert (t.MIRROR/"result.json").read_bytes() == t.OUT.read_bytes()


@pytest.mark.skipif(os.environ.get("T399_GPU_TESTS") != "1", reason="via GPU verify only")
def test_kernel_observer_and_restart():
    deck = d.Deck()
    # Verification uses only the old prefix. No new cohort outcomes enter a test.
    z = deck.physical(256)
    for tag in (t.C, t.F):
        ref = d.Batch(deck, z, stream=t.STREAM[tag], dx=t.DX[tag])
        ref.advance(1024)
        arr = dict(mock(256), st=z.copy())
        p = t.Paths(deck, tag, arr, np.zeros(256, bool), 0)
        p.advance(521)
        t.save(p, "test", [])
        arr, below, done, looks = t.load(tag, "test")
        p = t.Paths(deck, tag, arr, below, done)
        p.advance(1024-p.done)
        assert d.same(ref.arrays(), p.arr) and not p.below.any() and looks == []
