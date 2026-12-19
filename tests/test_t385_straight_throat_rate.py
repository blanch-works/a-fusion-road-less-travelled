"""CPU checks for the fixed-width residence-time fit and its stopping rules."""
from pathlib import Path
import sys

import numpy as np
import pytest
from scipy.linalg import expm, eigh_tridiagonal

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t385_straight_throat_rate as rate  # noqa: E402


def test_stacked_start_and_time_blocks_against_matrix_exponential():
    # More than one block, alternating hazards and asymmetric transition rates.
    cells = np.arange(35) % 3
    nu = np.linspace(0., 1., len(cells))
    u = np.tile([1.7e6, 1.2e6, 0.], (len(cells), 1))
    d = np.tile([0., 2.4e6, 1.e6], (len(cells), 1))
    u[::2] /= 1e4
    mask = np.array([0., 1., 0.])
    times = np.array([0., 1.e-5, 1.e-3, 3.5e-3])
    S = rate.survival(u, d, mask, cells, nu, times, 811.)
    for i in (0, 1, 2, 31, 32, 33, 34):
        L = np.diag(u[i, :-1], 1)+np.diag(d[i, 1:], -1)-np.diag(u[i]+d[i])
        A = nu[i]*L-np.diag(811*mask)
        target = [expm(t*A)[cells[i]].sum() for t in times]
        np.testing.assert_allclose(S[i], target, rtol=0, atol=2e-10)


@pytest.mark.parametrize("kappa", [0., 1250.])
def test_uniform_rate_depends_on_time_only(kappa):
    times = .0035*rate.FRACTIONS
    u, d = np.array([[.1, 0.], [2e6, 0.]]), np.array([[0., 1.], [0., 3e6]])
    s = rate.survival(u, d, np.ones(2), np.arange(2), np.ones(2), times, kappa)
    np.testing.assert_allclose(s, np.tile(np.exp(-kappa*times), (2, 1)), rtol=0, atol=1e-10)


def test_grouped_likelihood_inclusive_bin_edges_and_censoring():
    S = np.array([[.8, .5], [.9, .7]])
    times = np.array([1., 2.])
    wall = np.array([[1., 2.], [2.0001, np.inf]])
    assert rate.nll(S, wall, times) == pytest.approx(-np.log(.2*.3*.7*.7))


def test_train_neither_splits_signs_nor_uses_ordinary_classes():
    names = np.array(["leg_trap", "face_pass", "face_trap", "face_pass", "passing",
                      "face_trap", "conn_trap", "face_pass", "face_trap"])
    train, test = rate.split_pairs(names)
    assert train.tolist() == [1, 2, 7, 8]
    assert {k: v.tolist() for k, v in test.items()} == dict(
        face_pass=[3], face_trap=[5], passing=[4], leg_trap=[0])


def test_uniform_rate_fit_recovers_exact_two_bin_mle_and_ignores_holdouts():
    grid = (np.array([.195, .2, .205]), np.zeros((4, 2)), np.zeros((4, 2)), .2)
    starts = np.zeros((8, 5))
    starts[:, 4] = [.199]*4+[.201]*4
    names = np.repeat(rate.NEAR, 4)
    wall = np.full((8, 2), np.inf)
    wall[0] = wall[2] = .001
    wall[4] = .002
    # 4/8 lost by first bin, 2/4 by the next bin. Survival per bin = 0.5.
    data = (starts, names, wall, np.array([.001, .002]), 1.)
    fit = rate.calibrate(grid, data, lambda: None)
    assert fit["kappa_s"] == pytest.approx(np.log(2)*1e3, rel=1e-5)
    wall[1::2] = .0005
    assert rate.calibrate(grid, data, lambda: None) == fit


def test_delay_can_fail_with_correct_horizon_and_zero_early_hits():
    wall = np.full((128, 2), np.inf)
    wall[:32, :] = 1.
    p = np.tile([.12, .25], (128, 1))
    rows = rate.comparison(p, p, wall, np.array([.1, 1.]), True)
    assert rows[0]["gate_se"] == pytest.approx(np.sqrt(.12*.88/128))
    assert not rows[0]["passed"] and rows[1]["passed"]
    assert rows[1]["residual_se"] == pytest.approx(np.sqrt(.25*.75/127))
    checks = rate.score({3500: {k: rows for k in rate.NEAR+rate.OTHER}})
    assert checks["horizon"] and not checks["timing"] and checks["mesh"]
    assert not rate.comparison(p+.012, p, wall, np.array([.1, 1.]), False)[1]["mesh_passed"]


def test_physical_interval_and_archived_generator_against_spectral_reference():
    if not rate.audit.OUT.exists() or not all(p.exists() for p in rate.shell_files()):
        pytest.skip("local T-383 checkpoints needed")
    tables = rate.grids()
    S, names, _, times, nu = rate.archived_data(1000)
    train, held = rate.split_pairs(names)
    assert len(train) == 256 and all(len(held[name]) == 128 for name in rate.NEAR)
    for level, grid in tables.items():
        e, _, _, lf = grid
        args = rate.model(grid, S[train[:1]], nu)
        up, down, band, cell, clock = args
        sel = np.flatnonzero(band)
        assert (e[sel[0]], e[sel[-1]+1]) == pytest.approx((lf-.005, lf+.005))
        assert len(sel) == 4*level
        u, d = up[0]*clock[0], down[0]*clock[0]
        weight = np.sqrt(np.r_[1., np.cumprod(u[:-1]/d[1:])])
        lam, V = eigh_tridiagonal(-u-d-427*band, np.sqrt(u[:-1]*d[1:]), lapack_driver="stemr")
        want = (np.exp(times[:, None]*lam)*(V.T @ weight)) @ V[cell[0]]/weight[cell[0]]
        np.testing.assert_allclose(rate.survival(*args, times, 427.)[0], want, atol=1e-9, rtol=0)
