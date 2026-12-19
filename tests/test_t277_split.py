"""T-277 loss surface, operator copy and quadrature. No production writes."""
from pathlib import Path
import math
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def split(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path/"home"))
    monkeypatch.syspath_prepend(str(ROOT/"scripts"))
    import t277_split
    return t277_split


def test_operator_copy_equals_sealed(split):
    tm = split.tm
    for label in tm.CASES:
        case = tm.CASES[label]
        for mesh in ((36, 48, 5., 8), (56, 80, 5., 8)):
            K0, v0, l0 = tm.operator(case, mesh)
            K1, v1, l1 = split.operator(case, mesh, case[1])
            assert (K0 != K1).nnz == 0 and np.array_equal(v0, v1) and l0 == l1


def test_masks(split):
    x = 113/30
    u, mu = (np.arange(448)+.5)*5/448, (np.arange(640)+.5)/640
    assert np.array_equal(split.lost_mask(u, mu, 5., 5., x), split.coincident_lost(u, mu, 5., x))
    wide = split.lost_mask(u, mu, 5., .3, x)
    assert np.all(wide >= split.coincident_lost(u, mu, 5., x)) and wide.sum() > 0
    assert not wide[:, mu**2 < .8].any()


def test_removed_fraction(split):
    from scipy.integrate import dblquad
    x = 113/30
    for r in (2.5, 5., 7.5):
        assert split.removed_fraction(r, r, x) == pytest.approx(split.tm.initial_loss(r, x), abs=1e-12)
    # Direct 2-D quadrature over speed u and pitch cosine mu of the isotropic Maxwellian.
    pdf = lambda mu, u: 4/math.sqrt(math.pi)*u*u*math.exp(-u*u)
    lo = lambda u: max(math.sqrt(.8), math.sqrt(max(0., min(1., (x/(u*u)-.7)/.3))))
    direct = dblquad(pdf, math.sqrt(x), 8., lo, lambda u: 1., epsabs=1e-13, epsrel=1e-11)[0]
    assert split.removed_fraction(5., .3, x) == pytest.approx(direct, rel=1e-8)
    assert split.removed_fraction(5., .3, x) > split.tm.initial_loss(5., x)


def test_windows(split):
    t = list(split.EXTENDED)
    w = split.windows(t, np.exp(-np.array(t)/90.).tolist())
    assert all(v == pytest.approx(90.) for v in w.values())
