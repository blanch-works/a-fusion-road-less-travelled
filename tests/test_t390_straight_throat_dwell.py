"""T-390 checks on synthetic chains and the archived pitch generator. CPU only."""
from pathlib import Path
import sys

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.special import gammainc, gammaincc

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t390_straight_throat_dwell as d  # noqa: E402


@pytest.mark.parametrize("shape", [1, 2, 3, 4])
def test_dwell_against_full_absorbing_chain(shape):
    # Both exterior returns and starts on each side, with a frozen row.
    up = np.array([7., 5., 13., 9., 8., 0.])
    down = np.array([0., 19., 4., 6., 3., 5.])
    band = np.array([0, 0, 1, 1, 0, 0])
    n = len(up)
    nu = np.array([.5, 1., 2., 0., 3., 4.])
    times = np.array([0., .02, .1, .5, 1.])
    args = (np.tile(up, (n, 1)), np.tile(down, (n, 1)), band, np.arange(n), nu, times)
    kappa = 7.
    p = d.Dwell(*args).loss(shape, kappa)
    L = np.diag(up[:-1], 1)+np.diag(down[1:], -1)-np.diag(up+down)
    hit = np.diag(kappa*band)
    for i, freq in enumerate(nu):
        A = np.kron(np.eye(shape), freq*L-hit)+np.kron(np.eye(shape, k=1), hit)
        expected = [1-expm(t*A)[i].sum() for t in times]
        np.testing.assert_allclose(p[i], expected, atol=1e-10, rtol=0)
    np.testing.assert_array_equal(d.Dwell(*args).loss(shape, 0.), 0.)


def test_continuous_dwell_and_uniform_transform():
    times = d.BLIND_TIMES
    u, v = np.array([[2e6, 0.]]), np.array([[0., 7e5]])
    solver = d.Dwell(u, v, np.ones(2), np.array([0]), np.ones(1), times)
    theta = np.array([.001, .05, .75, 1., 10., 25.])
    for shape in d.SHAPES:
        np.testing.assert_allclose(solver.loss(shape, 1250.)[0], gammainc(shape, 1250.*times),
                                   atol=2e-10, rtol=0)
        np.testing.assert_allclose(gammaincc(shape, d.thresholds(shape, theta)), np.exp(-theta))


def test_archived_generator_control_and_contour_refinement():
    if not d.audit.OUT.exists() or not all(p.exists() for p in d.rate.shell_files()):
        pytest.skip("requires local T-383 checkpoints")
    with np.load(d.audit.STARTS) as data:
        S = data["S"][[np.flatnonzero(data["labels"] == k)[0] for k in d.rate.NEAR+d.rate.OTHER]]
    for grid in d.rate.grids().values():
        args = (*d.rate.model(grid, S, d.cal.nu_pk(1000)), .0035*d.rate.FRACTIONS)
        solver = d.Dwell(*args)
        np.testing.assert_allclose(solver.loss(1, 517.), 1-d.rate.survival(*args, 517.), atol=1e-9, rtol=0)
        fine = d.Dwell(*args, refine=2)
        for shape in d.SHAPES:
            np.testing.assert_allclose(solver.loss(shape, 2500.), fine.loss(shape, 2500.), atol=1e-9, rtol=0)


def test_calibration_excludes_holdouts_and_recovers_horizon_mle():
    grid = np.array([.195, .2, .205]), np.zeros((4, 2)), np.zeros((4, 2)), .2
    starts = np.zeros((8, 5))
    starts[:, 4] = [.199]*4+[.201]*4
    names = np.repeat(d.rate.NEAR, 4)
    wall = np.full((8, 2), np.inf)
    wall[[0, 4]] = .001
    deck = starts, names, wall, np.array([.001]), 1.
    fit = d.calibrate(grid, deck, lambda: None)
    for shape, result in fit["candidates"].items():
        assert gammainc(int(shape), .001*result["kappa_s"]) == pytest.approx(.5, abs=5e-6)
    wall[1::2] = .0001
    assert d.calibrate(grid, deck, lambda: None) == fit


def test_choose_pooled_shape_and_power_law():
    def row(k, scores):
        return dict(candidates={str(m): dict(kappa_s=k, nll=s) for m, s in zip(d.SHAPES, scores)})
    law = d.choose({"3500": row(3500., [1., 2., 3.]), "1000": row(1000., [6., 2., 1.])})
    assert law["shape"] == 3 and law["kappa_blind_s"] == pytest.approx(2000.)


def test_frozen_limits_and_inclusive_right_edge():
    wall = np.full((128, 2), np.inf)
    wall[:32] = 1.
    p4 = np.tile([.01, .355], (len(wall), 1))
    p2 = p4+[.004, .006]
    args = p2, p4, wall, np.array([.1, 1.]), True
    a, b = d.compare(*args)
    assert a["mesh_passed"] and not b["mesh_passed"] and a["passed"] and b["passed"]
    assert b["lost"] == 64 and 2.5 < b["z"] < 3.
    c, f = d.compare(*args, blind=True)
    assert c == a and not f["passed"] and f["limit_se"] == 2.5
    assert a["gate_se"] == a["perfect_pair_se"] and b["gate_se"] == b["residual_se"]


def test_blind_score_uses_predictions_for_every_pair_on_each_side():
    labels = np.repeat(d.rate.NEAR, 256)
    wall = np.full((512, 2), np.inf)
    wall[:64] = wall[256:320] = d.BLIND_H
    p = np.tile([.001, .002, .003, .004, .25], (256, 1))
    pred = {"sides": {k: dict(per_start_2=p, per_start_4=p, cdf_4=p.mean(0)) for k in d.rate.NEAR}}
    result = d.blind_score(pred, labels, wall)
    assert result["passed"] and result["comparisons"]["face_pass"][-1]["lost"] == 128
    wall[256:320] = d.BLIND_TIMES[0]
    assert d.blind_score(pred, labels, wall)["gates"] == dict(horizon=True, timing=False)
    wall[256:320] = np.inf
    assert d.blind_score(pred, labels, wall)["gates"] == dict(horizon=False, timing=True)


def test_cannot_start_blind_without_pushed_prediction():
    with pytest.raises(ValueError, match="full preceding commit"):
        d.predecessor("blind", None)


def test_prompt_and_overflow_are_included_in_hot_loss():
    n = 2*d.throat.band.GROUP
    y = np.ones((n, 1))*120.
    pocket = np.arange(n) == 0
    B = dict(U0=np.tile([10., 4., 2.], (n, 1)), cell=np.zeros(n), pocket=pocket,
             threshold=np.ones(n), over=0)
    st = np.full((n, 1), 2)
    st[:4] = 3
    y[1:4, 0] = [125., 1000/d.throat.TI, 900/d.throat.TI]
    out = dict(status=st, step=(~pocket)[:, None].astype(int), v=B["U0"], ystop=y,
               haz=((st == 3) & ~pocket[:, None]).astype(float), jumps=np.zeros(n), steps_run=1,
               base64=np.zeros((n, 5)), snap64=np.zeros((n, 5)), seconds=0.)
    row = d.energy_row(B, out, 4, 1024)
    total = 120*d.throat.TI*n
    assert row["stats"]["hi_points"] == pytest.approx(100*(3600+3750+1000)/total)
    assert row["overflow_points"] == pytest.approx(100*3750/total)
    assert row["stats"]["retained"] == pytest.approx(100*(1-(3600+3750+1000+900)/total))
    out["haz"][1] = .999
    with pytest.raises(ValueError, match="threshold mismatch"):
        d.energy_row(B, out, 4, 1024)


def test_mesh_hot_and_retention_decisions_are_separate():
    def row(retained, hot):
        hits = dict(Ewall=[100-retained]*2, Ewall_hi=[hot]*2)
        groups = dict(E0=[100.]*2, pocket=[0, 0], masks=dict(dwell=hits))
        return dict(groups=groups, stats=dict(retained=retained, hi_points=hot), ledger_passed=True)
    rows = dict(step_2x=row(84., 10.), mesh_2x=row(84.5, 10.5), mesh_4x=row(85., 10.))
    assert d.production_score(rows)["passed"]
    rows["mesh_4x"] = row(84.9, 10.1)
    result = d.production_score(rows)
    assert result["verdict"] == "resolved below 85%" and not result["gates"]["hot"]
    rows["mesh_4x"] = row(84.9, 9.99)
    assert d.production_score(rows)["verdict"] == "unresolved"
