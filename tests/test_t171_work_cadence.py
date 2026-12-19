"""T-171 work cadence: entropy, periodic CIC gather and the subsampled budget on synthetic data with known answers."""
import importlib
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    return importlib.import_module("t171_work_cadence")


# ---- entropy -------------------------------------------------------------------------------------------------

def test_entropy_known_values(mod):
    w = np.array([0.5, -0.5])
    want = 0.5 * ((np.log(2.0) - 0.5) + (0.5 - np.log(1.5)))
    assert np.isscalar(mod.entropy(w)) or np.ndim(mod.entropy(w)) == 0
    assert mod.entropy(w) == pytest.approx(want, rel=1e-14)
    assert mod.entropy(np.zeros(5)) == 0.0
    small = np.full(3, 1e-4)  # -log(1-w) - w ~ w^2/2 with no cancellation loss
    assert mod.entropy(small) == pytest.approx(0.5e-8 + 1e-12 / 3, rel=1e-6)


@pytest.mark.parametrize("bad", [[0.2, 1.0], [1.5], [0.1, np.nan], [np.inf], [-np.inf]])
def test_entropy_rejects(mod, bad):
    with pytest.raises(ValueError):
        mod.entropy(np.array(bad))


# ---- gather (field[y, x], nodes at x = i*lx/nx, y = j*ly/ny) ---------------------------------------------------

NX, NY, LX, LY = 4, 3, 8.0, 3.0   # dx = 2, dy = 1


def test_gather_reproduces_bilinear_interior(mod):
    j, i = np.mgrid[0:NY, 0:NX]
    field = 1.0 + 2.0 * i - 3.0 * j + 0.5 * i * j
    x = np.array([0.0, 1.0, 3.3, 5.9])
    y = np.array([0.0, 0.5, 1.7, 1.2])
    fi, fj = x / 2.0, y / 1.0
    want = 1.0 + 2.0 * fi - 3.0 * fj + 0.5 * fi * fj
    got = mod.gather(field, x, y, LX, LY)
    assert got.shape == x.shape
    np.testing.assert_allclose(got, want, rtol=0, atol=1e-13)


def test_gather_axis_order_asymmetry(mod):
    field = np.zeros((NY, NX))
    field[0, 1] = 1.0  # y index 0, x index 1
    got = mod.gather(field, np.array([2.0, 0.0, 1.0]), np.array([0.0, 1.0, 0.0]), LX, LY)
    np.testing.assert_allclose(got, [1.0, 0.0, 0.5], atol=1e-15)


def test_gather_wraps(mod):
    field = np.random.default_rng(0).normal(size=(NY, NX))
    # between the last node and the first: half of each
    got = mod.gather(field, np.array([LX - 1.0]), np.array([0.0]), LX, LY)
    np.testing.assert_allclose(got, [0.5 * (field[0, NX - 1] + field[0, 0])], atol=1e-14)
    got = mod.gather(field, np.array([0.0]), np.array([LY - 0.25]), LX, LY)
    np.testing.assert_allclose(got, [0.25 * field[NY - 1, 0] + 0.75 * field[0, 0]], atol=1e-14)
    x = np.array([0.3, 7.7, 4.1])
    y = np.array([2.9, 0.2, 1.5])
    np.testing.assert_allclose(mod.gather(field, x + LX, y - LY, LX, LY),
                               mod.gather(field, x, y, LX, LY), atol=1e-13)
    np.testing.assert_allclose(mod.gather(field, x - 2 * LX, y + 3 * LY, LX, LY),
                               mod.gather(field, x, y, LX, LY), atol=1e-13)


# ---- budget --------------------------------------------------------------------------------------------------

def test_budget_linear_rate_exact_any_stride(mod):
    dt = 0.25
    t = dt * np.arange(7)
    rate = 2.0 - 3.0 * t
    h = 1.0 + 2.0 * t - 1.5 * t ** 2
    for stride in (1, 2, 3, 6):
        b = mod.budget(h, rate, dt, stride)
        assert b["delta"] == pytest.approx(-0.375, abs=1e-14)
        assert b["integral"] == pytest.approx(-0.375, abs=1e-14)
        assert b["scale"] == pytest.approx(1.75, abs=1e-14)  # full-resolution trapezoid of |rate|
        assert b["residual"] == pytest.approx(0.0, abs=1e-14)
        assert b["error"] == pytest.approx(0.0, abs=1e-13)


def test_budget_aliased_alternating_rate(mod):
    h = np.zeros(5)
    rate = np.array([1.0, -1.0, 1.0, -1.0, 1.0])
    b = mod.budget(h, rate, 0.5, 2)        # samples 1,1,1 at spacing 1 -> 2; scale -> 2
    assert b["delta"] == 0.0
    assert b["integral"] == pytest.approx(2.0, abs=1e-15)
    assert b["scale"] == pytest.approx(2.0, abs=1e-15)
    assert b["residual"] == pytest.approx(-2.0, abs=1e-15)
    assert b["error"] == pytest.approx(1.0, abs=1e-15)
    b1 = mod.budget(h, rate, 0.5, 1)       # full resolution sees the cancellation
    assert b1["integral"] == pytest.approx(0.0, abs=1e-15)
    assert b1["error"] == pytest.approx(0.0, abs=1e-15)


GOOD_H, GOOD_R = np.linspace(0.0, 1.0, 7), np.ones(7)


@pytest.mark.parametrize("h, rate, dt, stride", [
    (np.r_[GOOD_H[:-1], np.nan], GOOD_R, 0.1, 1),
    (GOOD_H, np.r_[GOOD_R[:-1], np.inf], 0.1, 1),
    (GOOD_H, GOOD_R[:-1], 0.1, 1),                       # length mismatch
    (GOOD_H[None, :], GOOD_R[None, :], 0.1, 1),          # not 1-d
    (GOOD_H[:1], GOOD_R[:1], 0.1, 1),                    # no interval
    (GOOD_H, GOOD_R, 0.0, 1),
    (GOOD_H, GOOD_R, -0.1, 1),
    (GOOD_H, GOOD_R, np.nan, 1),
    (GOOD_H, GOOD_R, 0.1, 0),
    (GOOD_H, GOOD_R, 0.1, 4),                            # does not divide 6
    (GOOD_H, GOOD_R, 0.1, 1.5),                          # not an integer
    (GOOD_H, np.zeros(7), 0.1, 1),                       # zero scale
])
def test_budget_rejects(mod, h, rate, dt, stride):
    with pytest.raises(ValueError):
        mod.budget(h, rate, dt, stride)
