"""T-303 part 2 host checks: the split broad stratum has exact masses, fills its counts, draws inside its bands,
and its new stream namespace is disjoint from the earlier ones (CPU, no device)."""
from pathlib import Path
import math

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def B(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path/"home"))
    monkeypatch.syspath_prepend(str(ROOT/"scripts"))
    import t303_broadband
    return t303_broadband


def test_cells(B):
    c = B.cells()
    assert sum(x[2] for x in c) == pytest.approx(.9, abs=1e-14)
    assert sum(x[3] for x in c) == B.NPER and min(x[3] for x in c) >= 64
    assert B.wmass(0., math.inf) == pytest.approx(1., abs=1e-15)


def test_draw(B):
    y, k, wpar, wts, ci = B.draw(3, 1)
    assert len(y) == B.NPER and wts.sum() == pytest.approx(.9, rel=1e-12)
    eta = 5*k/y
    for idx, (i, j, mass, n) in enumerate(B.cells()):
        m = ci == idx
        assert m.sum() == n
        assert np.all((y[m] >= B.W_EDGES[i]) & (y[m] < B.W_EDGES[i+1]))
        assert np.all((eta[m] >= B.ETA_EDGES[j]-1e-12) & (eta[m] < B.ETA_EDGES[j+1]+1e-12))
    assert np.allclose(wpar**2, y-5*k, rtol=1e-12, atol=1e-15)
    y2 = B.draw(3, 1)[0]
    assert np.array_equal(y, y2)
    assert not np.array_equal(y, B.draw(3, 0)[0])
    # the w law inside a band: mean of w over the whole stratum (weights) is E[w] = 2 for w e^-w
    assert np.sum(wts*y)/wts.sum() == pytest.approx(2., rel=.02)


def test_streams(B):
    every = {B.stream(g, s) for g in range(24) for s in (0, 1)}
    assert min(every) >= 3_030_000 and max(every) < 3_040_000 and len(every) == 48
    used = [(0, 300), (2_760_000, 2_764_000), (2_790_000, 2_803_002), (2_860_000, 2_887_000),
            (2_910_000, 2_911_000), (2_930_000, 2_940_000), (2_970_000, 2_990_000), (3_050_000, 3_060_000),
            (3_770_000, 3_781_025)]
    assert not any(a <= s < b for s in every for a, b in used)
