"""Offline T-400 archive checks. No device or orbit driver imports."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT/"logs/t400"
pytestmark = pytest.mark.skipif(not (CACHE/"third.npz").exists(), reason="local T-400 archive required")


def record():
    return json.loads((ROOT/"findings/t400_review_checks.json").read_bytes())["checks"]


def hot(state, status):
    np.testing.assert_array_equal(status == 1, state[:, 13] >= 1.)
    return np.where((status == 1) & (state[:, 6] >= 1000.), state[:, 6]/35.2, 0.)


def stats(x):
    y = np.asarray(x, np.longdouble)
    mean = np.sum(y)/8192
    return float(mean), float(np.sqrt(np.sum((y-mean)**2)/(8191*8192)))


@pytest.mark.parametrize("tag", ["production", "confirmation"])
def test_centre_archive(tag):
    checks = record()
    centre = checks["centre"][tag]
    with np.load(CACHE/("centre_"+tag+".npz")) as data:
        ids = data["row"]-16384
        accepted = data["status"] == 1
        with np.load(ROOT/("logs/t399/"+tag+".npz")) as f:
            st, status = f["st"], f["status"]
        np.testing.assert_array_equal(ids, np.flatnonzero(status == 1))
        h = hot(st, status)
        np.testing.assert_array_equal(data["contact_energy_keV"], st[ids, 6])
        assert np.all(data["min_flux_m"] > centre["plasma_a_m"])
        assert np.all(data["elapsed_s"] <= np.minimum(.038-st[ids, 5], 50.e-6)+1.e-14)
        assert int(accepted.sum()) == centre["confirmed"]
        np.testing.assert_allclose(np.median(data["elapsed_s"][accepted])*1.e6, centre["delay_us"]["50"])
        print(tag, "unconfirmed archive rows", data["row"][~accepted].tolist())
        h[ids[~accepted]] = 0.
        mean, se = stats(h)
        assert mean-3.21*se == pytest.approx(centre["lower"], abs=1.e-11)


def test_third_archive():
    expected = record()["third"]
    path = CACHE/"third.npz"
    assert hashlib.sha256(path.read_bytes()).hexdigest() == expected["state_sha256"]
    with np.load(path) as f:
        st, status, steps = f["st"], f["status"], f["step"]
        assert len(st) == 8192 and np.isfinite(st).all() and np.isin(status, [0, 1, 2]).all()
        assert int(f["done"]) == 19803816 and np.all(steps[status == 0] == 19803816)
        assert str(f["identity"]) == expected["identity"]
        h = hot(st, status)
        assert not np.any(f["below"] & (h > 0))
    with np.load(ROOT/"logs/t399/confirmation.npz") as previous:
        parent = hot(previous["st"], previous["status"])
    mean, se = stats(h)
    assert mean-3.21*se == pytest.approx(expected["ledger"]["lower_hot"], abs=1.e-11)
    delta, pair_se = stats(h-parent)
    assert delta == pytest.approx(expected["paired"]["hot"]["shift_points"], abs=1.e-11)
    assert pair_se == pytest.approx(expected["paired"]["hot"]["paired_se_points"], abs=1.e-11)
    assert np.max(st[:, 12])/35.2 == pytest.approx(expected["peak_points"], abs=1.e-13)
    residual = 3520.+st[:, 10]-st[:, 6]-st[:, 7:10].sum(1)
    r, s = stats(residual)
    assert r/s == pytest.approx(expected["physics"]["ledger"]["z"], abs=1.e-10)
    print("recomputed", mean, se, delta, pair_se, r/s)
