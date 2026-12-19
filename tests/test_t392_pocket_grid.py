"""Analytic grid, extrapolation and archive checks for T-392."""
import math
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t392_pocket_grid as G  # noqa: E402


def test_nested_field_cells_and_unchanged_stations():
    _, C, T, S = G.P.old.p1_modules()
    base, original = C.mesh(1), S.ROWS_ALL
    with G.charge_rows(base, 256) as (M, positions):
        pcs = T.pieces(M, S.ROWS_ALL)
        assert S.ROWS_ALL[:98] == original
        for n in G.GRIDS:
            ids = S.rows_of(n)
            assert ids == positions[n] and len(ids) == n+2
            assert [S.ROWS_ALL[i] for i in ids[-2:]] == [T.IB05, T.IP05]
            expected = np.arange(256).reshape(n, -1)
            for i, cells in zip(ids[:-2], expected):
                assert pcs[i][3]
                np.testing.assert_array_equal(pcs[i][0], cells)
        with pytest.raises(KeyError):
            S.rows_of(192)
    assert S.ROWS_ALL is original and S.rows_of(64) == S.POS64


@pytest.fixture
def isolated_highs():
    # HiGHS shares a process-wide pool. The default linprog solver and
    # ranged_fit request different thread counts and must start independently.
    from scipy.optimize._highspy._core import _Highs

    _Highs.resetGlobalScheduler(True)
    try:
        yield
    finally:
        _Highs.resetGlobalScheduler(True)


def test_uniform_density_optimum_and_split_closure(isolated_highs):
    # A single species with unit price per n0 m³ and uniform residence
    # requires 0.995 times the two-end volume when ne/n0 = 1, fuel off.
    _, C, T, S = G.P.old.p1_modules()
    with G.charge_rows(C.mesh(1), 256) as (M, positions):
        field = S.field_mesh(M, S.ridge_field(M)[0])
        phi = T.drawn_phi(M)
        z = np.zeros_like(phi)
        pop = dict(ne=z+1, nw=z, nh=z, fp=z)
        volume = field.V[:32].sum()
        A = field.V[S.ROWS_ALL, None]/volume
        one = np.ones(1)
        ion = dict(A=A, K=one*1e6*S.TAU_R/(S.N0*S.KEV))
        ring = dict(A=A, K=one, drag=one, sync=one, nud=one, Rmin=2*one, Rmax=2*one)
        fd = dict(Mf=field, pop=pop, I1=ion, I2=ion, E=dict(ring=ring))
        G.closure(fd, dict(A=A), positions)
        for n in G.GRIDS:
            price = G.P.Price(fd, phi, n)
            assert price.A.shape == (n+2, 3)
            row = price.solve(None, None, None, False, 10.)
            assert row["MW"] == pytest.approx(.995*volume, rel=1e-12)
        broken = A.copy()
        broken[-1, 0] += 1e-5
        with pytest.raises(ArithmeticError, match="conservation"):
            G.closure(fd, dict(A=broken), positions)


def test_second_order_and_first_order_are_distinct():
    for sign in (1, -1):
        series = [150+sign*x for x in (64, 16, 4, 1)]
        result = G.score(series)
        assert result["limits"][-1] == dict(order=2, observed_MW=150, first_order_MW=150-2*sign)
        assert result["verdict"] == "robust overrun"
    assert G.score([104, 112, 116, 118])["verdict"] == "objection removed"


@pytest.mark.parametrize("values", [
    [105, 117, 123],             # missing 256
    [90, 105, 115, 120.1],       # crossing
    [90, 115, 105, 109],         # reversal
    [90, 101, 103, 106],         # error growing
    [90, 101, 103, 103],         # stationary
    [130, 180, 200, 210],        # exactly 5%
    [95, 111, 115, 117.5],       # only observed > 120
    [95, 104, 116, 119],         # only first order > 120
])
def test_unresolved(values):
    assert G.score(values)["verdict"] == "unresolved"


def test_exact_price_required():
    key = "cells_x4/paid/64/conservative"
    archive = dict(rows={key: dict(MW=125.)})
    assert G.replay(archive, 1024, 64, G.FITS[0], dict(MW=125.)) == key
    with pytest.raises(ArithmeticError):
        G.replay(archive, 1024, 64, G.FITS[0], dict(MW=math.nextafter(125., 126.)))
    with pytest.raises(ArithmeticError):
        G.replay(archive, 1024, 32, G.FITS[0], dict(MW=114.))


def test_ranged_charge_constraint_and_cap(isolated_highs):
    from scipy.sparse import csc_matrix
    # At least 3 units, at most 1 from the cheap column. Minimum 1 + 2*4.
    x, y, checks = G.ranged_fit(csc_matrix([[1., 1.]]), np.array([4.]), np.ones(1),
                                np.array([1., 4.]), np.array([1., np.inf]), 5.)
    np.testing.assert_allclose(x, [1., 2.])
    np.testing.assert_allclose(y, [4.])
    assert max(abs(x) for x in checks.values()) < 1e-12


def test_crossed_grids_cover_each_field_cell_once():
    _, C, T, S = G.P.old.p1_modules()
    with G.charge_rows(C.mesh(1), 256) as (M, positions):
        pcs = T.pieces(M, S.ROWS_ALL)
        for coarse, fine in ((32, 256), (64, 128), (64, 256), (128, 256)):
            for outside in (True, False):
                pos = G.mixed_rows(positions, coarse, fine, outside=outside)
                np.testing.assert_array_equal(np.concatenate([pcs[i][0] for i in pos[:-2]]), np.arange(256))
                assert pos[-2:] == S.POS32[-2:]
        with pytest.raises(ValueError):
            G.mixed_rows(positions, 64, 256, 161, 184)


def test_pocket_terms_and_single_entry_charge():
    _, _, _, S = G.P.old.p1_modules()
    a = np.array([1., 2.])
    pk = dict(K=a, nud=2*a, Rmin=a, Rmax=3*a, drag=4*a, sync=5*a, nu_s=4*a/(S.KEV*a))
    costs = G.P.old.p2_costs(pk)
    for opt in (True, False):
        parts = G.electron_terms(pk, a, opt, entry=not opt)
        assert sum(parts.values()) == pytest.approx(costs[opt]@a, rel=1e-13)
        assert parts["entry"] == pytest.approx(0. if opt else parts["drag"])
