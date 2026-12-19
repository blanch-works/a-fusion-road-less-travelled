"""T-286 streams, keys, sealing, gate 2 and the variable-count analysis. GPU slot only; no campaign records."""
from pathlib import Path
import math
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path/"home"))
    monkeypatch.syspath_prepend(str(ROOT/"scripts"))
    import t286_paths
    return t286_paths


def test_streams_are_new(mod):
    main, closed = set(), set()
    for c, (s, rp, x, fam, n) in mod.CASES.items():
        for b in range(n):
            a, cl = mod.streams(c, b)
            main.add(a)
            closed.add(cl)
            assert a - mod.STREAM0 - 1000*fam < 1000
    assert len(main) == sum(v[4] for v in mod.CASES.values())
    assert len(closed) == 10 and not main & closed
    every = main | closed
    # T-271/T-274 streams below 300 (seeds 271000 + stream); T-276 2,760,000 + 1000 family + batch (families
    # 0-3); T-279 2,790,000 + 1000 family + 2 batch + species and closed 2,790,000 + 1000 (10 + family).
    assert min(every) >= 2_860_000 and max(every) < 2_880_000
    with pytest.raises(ValueError):
        mod.streams("x7_rp0.3_D", mod.CASES["x7_rp0.3_D"][4])


def test_keys_and_identity(mod):
    k = mod.keys()
    assert len(k) == len(set(k)) == 128+5*sum(v[4] for v in mod.CASES.values())
    assert all(a.startswith("gate/") for a in k[:128])
    assert isinstance(mod.compute_identity(), str)
    assert mod.sealed()


def test_loss_set_at_x7(mod):
    t9 = mod.t9
    # (u^2, k) at x = 7: R_p = 0.3 plug needs u^2 >= 7 + 0.3 k, R_p = 0.83 needs 7 + 0.83 k; throat u^2 >= 5 k.
    rows = [(8., 1., True, True),       # 8 >= 7.3 and >= 7.83, throat 8 >= 5
            (7.5, 1., True, False),     # 7.5 >= 7.3 but < 7.83
            (6.9, 0., False, False),    # under the barrier on axis
            (20., 4.1, False, False),   # throat closed (20 < 20.5)
            (20., 3.9, True, True)]
    v = []
    for u2, kk, *_ in rows:
        v.append((math.sqrt(kk), 0., math.sqrt(u2-kk)))
    v = np.array(v)
    for rp, col in ((.3, 2), (.83, 3)):
        want = np.array([r[col] for r in rows])
        assert np.array_equal(t9.lost_np(v, 5., rp, 7., False), want)
        assert np.array_equal(t9.lost_exact([r[0] for r in rows], [r[1] for r in rows], 5., rp, 7., False), want)
        assert np.array_equal(t9.classify_gpu(v, 5., rp, 7., False), want)


def test_gate2_host(mod):
    r = mod.birth_removed("x5.25_rp0.3_D")
    assert r["paths"] == 32*65536 and 0 < r["removed_count"]
    assert r["reference"] == pytest.approx(mod.t9.removed_reference(5., .3, 5.25, False), rel=1e-15)


def fake_units(n, tau, n0=65536):
    """Exact exponential survival at every batch: every level gives tau exactly."""
    times = (0, 8, 16, 24, 32)
    out = []
    for b in range(n):
        start = n0-10-b
        counts = [int(round(start*math.exp(-t/tau))) if t else start for t in times]
        exits = [n0-start]+[a-c for a, c in zip(counts, counts[1:])]
        out.append(dict(counts=counts, exits=exits, updates=0, closed=dict(second=1.5, fourth=3.75)))
    return out


def test_analysis_variable_count(mod, monkeypatch):
    cases = dict(mod.CASES)
    cases["fake"] = ("D", .3, 5.25, 9, 40)
    monkeypatch.setattr(mod, "CASES", cases)
    per = {r: fake_units(40, 300.) for r in mod.RATES}
    r = mod.analyse_case("fake", per)
    # Integer rounding of the counts only.
    assert r["headline"]["value"] == pytest.approx(300., rel=2e-3)
    assert r["batches"] == 40 and r["exit_conservation"] and r["closed_passed"]
    assert all(abs(x-1) < 5e-3 for x in r["late_ratios"])
    assert r["levels"][0]["lost_in_window"] == sum(u["counts"][2]-u["counts"][4] for u in per[256])
