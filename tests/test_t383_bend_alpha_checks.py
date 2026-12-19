"""Independent CPU controls for the three T-383 rescores."""
import math
from pathlib import Path
import sys

import numpy as np
import pytest
from scipy.linalg import expm

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t383_bend_alpha_checks as audit  # noqa: E402


def test_edge_sums_include_plateau_at_equality():
    b = np.array([1., .5, .6, 1., .25])
    cap = np.array([1., 1., .75, .75, 2.])
    w = np.array([1., 4., 2., 3., 7.])
    edges = np.array([0., .3, .75, 1., 1.5, 2.])
    m, k = audit.integrate_edges(b, cap, w, edges, lambda: None)
    tail = np.sqrt(1-b[:, None]*np.minimum(edges, cap[:, None]))
    np.testing.assert_allclose(m, -(w @ np.diff(tail))/w.sum(), atol=1e-14)
    expected = edges*(w @ (tail*(edges <= cap[:, None])))/w.sum()
    expected[-1] = 0.
    np.testing.assert_allclose(k, expected, atol=1e-14)


@pytest.mark.parametrize("p", [0., .17, 1.])
def test_split_against_explicit_cemetery_state(p):
    # The third cell may safely return to the second even if p=1.
    Q = np.array([[-2., 2., 0., 0.], [1., -4., 3*(1-p), 3*p],
                  [0., 2., -2., 0.], [0., 0., 0., 0.]])
    u, d = np.array([2., 3., 0.]), np.array([0., 1., 2.])
    t = np.repeat([0., .3, 5., 300.], 3)
    cell = np.tile(np.arange(3), 4)
    target = np.array([expm(time*Q)[i, :3].sum() for time, i in zip(t, cell)])
    pred = audit.poisson_survival(u, d, 2, p, cell, t)
    np.testing.assert_allclose(pred, target, atol=1e-10, rtol=0)
    good = (cell < 2) | (p < 1)
    eig = audit.spectral_survival(u, d, np.array([1., 2., 3.]), 2, p, cell[good], t[good])
    np.testing.assert_allclose(eig, target[good], atol=1e-10, rtol=0)


def test_cluster_se_uses_signed_pair_means_in_original_order():
    data = {"a": dict(hit=np.array([0., .5, 1.]), shell=np.array([1, 0, 1]))}
    shells = [{str(r): {"loss": {"a": values}} for r in audit.LEVELS} for values in ([.25], [.25, .75])]
    result = audit.score_a(data, shells)["a"]
    assert result["pairs"] == 3 and result["lost"] == 3
    assert result["estimates"][-1]["se"] == pytest.approx(1/6)
    assert result["verdict"] == "match"
    shells[0]["4"]["loss"]["a"] = [.31]
    assert audit.score_a(data, shells)["a"]["verdict"] == "mesh unresolved"


def test_reversal_counterexample():
    r = audit.toy()
    assert r["old"]["error"] == pytest.approx(7*math.sqrt(.5)/8)
    assert r["new"]["forward"] == pytest.approx([7*math.sqrt(.5)/8, 0., 0.])
    assert r["new"]["error"] == 0.


@pytest.mark.parametrize("left,right", [(True, False), (False, False), (False, True)])
def test_multipeak_arc_via_all_pitch_intervals(left, right):
    b = np.array([2., 1., 4., 2., 2., 3., 3., 1.5, 2.5, 1.])
    expected = []
    for i, val in enumerate(b):
        pitch = sorted({0., 1.} | {math.sqrt(1-val/x) for x in b if x > val})
        share = 0.
        for a, z in zip(pitch, pitch[1:]):
            accessible = b*(1-((a+z)/2)**2) < val
            if (left or not accessible[:i+1].all()) and (right or not accessible[i:].all()):
                share += (3*(z-a)+z**3-a**3)/4
        expected.append(share)
    np.testing.assert_allclose(audit.direct_interval_share(b, left, right), expected, atol=1e-12)
    np.testing.assert_allclose(audit.arc_share(b, left, right), expected, atol=1e-12)
    np.testing.assert_allclose(audit.arc_share(b[::-1], right, left)[::-1], expected, atol=1e-12)


def test_hot_residual_includes_1000_and_3600_and_separates_prompt():
    mask = dict(lost=[5], prompt=[1], unres=[0], Ewall=[11900],
                side_n={"3": [1]}, side_E={"0": [1100], "1": [3600], "2": [3700], "3": [3500]},
                loss_E_energy=[0, 100, 0, 1000, 0, 3600], loss_E_hist=[0, 1, 0, 1, 0, 1])
    units = [dict(E0=[17500], masks={"cum": mask})]
    row = audit.counter_row(units, "cum")
    assert row["above_3600_count"] == 1 and row["above_3600_keV"] == 3700
    assert row["old_points"] == pytest.approx(4600/175)
    assert row["new_points"] == pytest.approx(8300/175)
    assert row["all_hot_points"] == pytest.approx(11800/175)
    mask["unres"] = [1]
    with pytest.raises(ValueError):
        audit.counter_row(units, "cum")


def test_safe_fraction_pools_visits_across_bins_and_batches():
    values = [dict(masks={"reset": dict(visits_started=[1, n, 2, 99], visits_lost=[0, 0, 1, 99])})
              for n in (2, 12)]
    r = audit.reset_visits(values)
    assert r["started"] == 20 and r["safe"] == 18
    assert r["safe_pct"] == 90 and r["old_bin_pct"] == 50
