"""Synthetic checks only. No held-out trace is scored here."""
from pathlib import Path
import sys

import numpy as np
import pytest
from scipy.special import gammainc

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t393_straight_throat_bracket as br  # noqa: E402


@pytest.fixture(autouse=True)
def isolated_home(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))


def test_common_scale_is_tight_across_opposing_discrepancies():
    # Different extrema bind P and O. Both use a single scale across all rows.
    x = np.array([.7, 2.1, 1.5, .9])

    def predict(s):
        return gammainc(3, x/s)

    direct = predict(np.array([.8, 1.1, .6, 1.7]))
    for kind, target, sign, row in (("P", .6, 1, 2), ("O", 1.7, -1, 3)):
        b = br.bound(kind, direct, predict(1.), predict)
        assert b["scale"] == pytest.approx(target, rel=1e-9)
        assert np.all(sign*(predict(b["scale"])-direct) >= 0.)
        assert sign*(predict(b["rejected_scale"])-direct)[row] < 0.
        assert b["active_rows"] == [row]


@pytest.mark.parametrize("kind,endpoint", [("O", 0.), ("P", 1.)])
def test_exact_endpoint_is_impossible_even_at_machine_saturation(kind, endpoint):
    observed = np.array([.1, endpoint, .6, endpoint])
    result = br.bound(kind, observed, observed, lambda s: pytest.fail("must use support"))
    assert result["scale"] is None and not result["passed"] and result["impossible_rows"] == [1, 3]


@pytest.mark.parametrize("kind", ["P", "O"])
def test_base_counts_equality_and_keeps_scale_one(kind):
    observed = np.array([.2, .4])
    assert br.bound(kind, observed, observed, None)["scale"] == 1.


def test_split_inclusive_endpoints_and_no_jump_lower_bound():
    labels = np.repeat([*br.rate.NEAR, *br.rate.OTHER, "conn_trap"], 256)
    S = np.zeros((len(labels), 5))
    S[:, 4] = np.where(labels == "face_pass", .199, .201)
    times = br.rate.FRACTIONS*.001
    wall = np.full((len(labels), 2), np.inf)
    wall[0, 0] = times[1]
    wall[256, :] = times[-1]
    wall[1::2, :] = wall[512:, :] = 0.
    grid = np.array([.195, .2, .205]), np.zeros((4, 2)), np.zeros((4, 2)), .2
    law = dict(kappa_s={"3500": 2500.}, shape=3)
    data = S, labels, wall, times, 1.
    deck = br.Training(grid, 3500, data, law, lambda: None)
    assert [r["lost"] for r in deck.rows] == [0, 1, 1, 1, 1, 0, 0, 0, 0, 2]
    assert deck.rows[1]["direct"] == 1/256
    for s in (.5, 1., 3.):
        want = np.tile(gammainc(3, times*2500/s), 2)
        np.testing.assert_allclose(deck.means(s), want, rtol=0, atol=1e-10)
    np.testing.assert_allclose(deck.means(1.), [r["base_no_jump_lower"] for r in deck.rows],
                               rtol=0, atol=1e-10)
