"""Synthetic barrier, wall accounting and coefficient checks. Rule W CPU."""
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t400_review_checks as c  # noqa: E402


def test_half_panels():
    p = c.d.th.profile(15.)
    a, *_, b = c.d.th.layout(p)["R"]
    s = np.array([a, a+.004, a+.011, b-.011, b-.004, b])
    h, mask = c.repair(p, s, np.array([.6, .7, .6, .6, .6, .6]), np.array([1., 1., .7, .7, 1., .6]))
    assert mask.tolist() == [True, True, False, False, True, False]
    np.testing.assert_allclose(h, [.6, .7, .7, .7, .6, .6])


def test_geometric_cut():
    p = c.d.th.profile(15.)
    a, _, i, _, _, j, _, b = c.d.th.layout(p)["L"]
    s = np.array([a+.001, i+.1, (i+j)/2, j-.1, b-.001])
    assert c.geometric(p, s, np.array([.3, .21, .2, .22, .4])).tolist() == [False, True, False, True, False]


def test_unconfirmed_zero_entire_denominator():
    r = c.lower_contribution(np.array([999., 1000., 3520.]), np.arange(3), np.array([True, True, False]))
    assert r["W_hot"] == pytest.approx(100*1000/3520/8192)
    assert r["W_hot"] == pytest.approx(r["se"])
    assert r["lower"] == pytest.approx(-2.21*r["se"])


@pytest.mark.parametrize("energy", (3520., 1000.))
def test_moments(energy):
    y = energy/30.
    np.testing.assert_allclose(c.coefficients(y), c.d.th.ta.aggregate(np.sqrt(y))[0, 1:], rtol=1.e-11)
    raw = np.linspace(-2., 2., 1024)
    assert c.moment(raw, raw.var(ddof=1), True)["passed"]
    assert not c.moment(raw, 100., True)["passed"]
    assert c.moment(1+raw, 1., False)["passed"]
