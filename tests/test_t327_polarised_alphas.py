import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t327_polarised_alphas as t  # noqa: E402

X = np.linspace(-1, 1, 200001)


def integ(y):
    return float(np.sum((y[1:]+y[:-1])/2*np.diff(X)))


def test_normalised_every_case():
    for c, p in t.CASES.items():
        assert abs(integ(t.pitch_density(X, *p))-1) < 1e-9, c
        assert np.all(t.pitch_density(X, *p) >= -1e-15), c


def test_limits():
    assert np.allclose(t.pitch_density(X, 0, 0, 0), .5)
    assert np.allclose(t.pitch_density(X, 1, 1, 1), .75*(1-X*X))
    assert np.allclose(t.pitch_density(X, 1, 1, -1), .25+.75*X*X)
    assert t.reactivity_factor(1, 1, 1) == 1.5 and t.reactivity_factor(1, 1, -1) == .5


def test_beyond_cone_closed_form():
    for c, p in t.CASES.items():
        y = np.where(np.abs(X) > t.XI_CONE, t.pitch_density(X, *p), 0.)
        assert abs(integ(y)-t.beyond_cone_fraction(*p)) < 1e-5, c
    assert abs(t.beyond_cone_fraction(0, 0, 0)-(1-math.sqrt(.75))) < 1e-12
    assert abs(t.beyond_cone_fraction(1, 1, 1)-.0258) < 2e-4


def test_weights_mean_one_on_isotropic_births():
    xi = np.random.default_rng(5).uniform(-1, 1, 400000)
    for c in t.CASES:
        assert abs(t.weight(xi, c).mean()-1) < 5e-3, c
    assert np.all(t.weight(xi, "f0") == 1.)


def test_ess_and_ratio():
    assert t.ess(np.ones(100)) == 100
    g = np.repeat(np.arange(4), 10)
    r, se = t.ratio_se(np.ones(40), 2*np.ones(40), g)
    assert r == .5 and se == 0


def test_unit_order_trims_first():
    u = t.unit_list()
    assert u[:2] == [("dwell", 30., 0), ("dwell", 30., 1)]
    assert u[2:6] == [("t297", 25., b) for b in range(4)]
    assert len(u) == 2+16+2+8
