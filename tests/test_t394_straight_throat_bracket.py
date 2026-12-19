"""T-394 synthetic checks. No holdout or new traces."""
import math
from pathlib import Path
import sys

import numpy as np
import pytest
from scipy.special import gammainc
from scipy.stats import binom

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t394_straight_throat_bracket as t  # noqa: E402


@pytest.fixture(autouse=True)
def isolated_home(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))


def test_zero_and_full_count_use_starts():
    assert t.upper(0, 128)["upper"] == pytest.approx(-math.expm1(math.log(.025)/128), abs=1e-15)
    assert t.upper(256, 128)["upper"] == 1.
    with pytest.raises(ValueError):
        t.upper(257, 128)


@pytest.mark.parametrize("k", [1, 23, 127])
def test_integer_upper_tail(k):
    row = t.upper(2*k, 128)
    assert row["upper_floor"] == row["upper"] == row["upper_ceil"]
    assert binom.cdf(k, 128, row["upper"]) == pytest.approx(.025, abs=1e-14)


def test_split_pair_keeps_half_count():
    row = t.upper(51, 128)
    assert row["k"] == 25.5
    assert t.upper(50, 128)["upper"] == row["upper_floor"] < row["upper"]
    assert t.upper(52, 128)["upper"] == row["upper_ceil"] > row["upper"]


@pytest.mark.parametrize("target", [.9, 1.2])
def test_smallest_common_scale_and_rejected_neighbour(target):
    def exact(s):
        return gammainc(3, np.array([.7, 2.1, 1.5])/s)

    limits = exact([.8, target, .6])
    opt = t.minimum(limits, .5, exact)
    assert opt["scale"] == pytest.approx(target, rel=1e-9)
    assert opt["active_rows"] == [1]
    assert np.all(exact(opt["scale"]) <= limits)
    assert exact(opt["rejected_scale"])[1] > limits[1]
    with pytest.raises(ValueError):
        t.minimum(limits, 1.3, exact)


@pytest.mark.parametrize("kind,sign", [("P", -1), ("O", 1)])
def test_one_sided_gate_and_mesh_equality(kind, sign):
    def score(d, shift=.005):
        row = dict(diff=d, gate_se=.01, mesh_shift=shift, passed=False, limit_se=3.)
        return t.one_sided(row, kind)

    edge = score(sign*.02)
    assert edge["passed"] and edge["mesh_passed"] and edge["limit_se"] == 2
    assert not score(sign*.02001)["passed"]
    assert score(-sign*.3)["passed"]
    assert not score(0., -.00501)["mesh_passed"]


def test_validation_requires_commit():
    with pytest.raises(ValueError):
        t.predecessor(None, {})
