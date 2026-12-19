"""T-287 electron operator, Pastukhov copy, scorer helpers and a small kernel run. GPU slot via the launcher."""
from pathlib import Path
import math
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def te():
    import os
    import sys
    import tempfile
    os.environ["OPENTRAP_HOME"] = tempfile.mkdtemp()
    sys.path.insert(0, str(ROOT/"scripts"))
    import t287_electrons
    return t287_electrons


def test_pastukhov_copy(te):
    import estimate_stage3a_axial_potential as es
    for x in (3., 5., 7.5):
        for R, Z in ((5., 1.), (5., .5), (10., 1.)):
            assert te.pastukhov(x, R, Z) == pytest.approx(es.pastukhov_time(1., Z, R, x), rel=1e-13)
    assert te.pastukhov(5., Z=.5)/te.pastukhov(5.) == pytest.approx(1.733, abs=.002)


def test_coefficients(te):
    for u in (.003, .3, 1.7, 4.):
        for ions in (True, False):
            assert te.coefficients_f64(ions, [u])[0] == pytest.approx(te.coefficients_quad(u, ions), rel=1e-10)
    full, eonly = te.coefficients_f64(True, [3.])[0], te.coefficients_f64(False, [3.])[0]
    A, C, B = full-eonly                       # ion part: almost pure pitch scattering
    y = 9.
    assert abs(-2*A*y+2*B+C) < 1e-3*2*B
    assert B == pytest.approx(1/3., rel=1e-3)  # erf(q u)/u with total ion weight 1
    t = te.table(True)
    assert np.all(t > 0) and t.shape == (te.TOP*te.RES+1, 3)


def test_scorer_helpers(te):
    import t287_score as sc
    v, ext = sc.interp([5., 6., 7.], [.5, .4, .3], 6.5)
    assert v == pytest.approx(math.sqrt(.4*.3)) and not ext
    v, ext = sc.interp([5., 6., 7.], [.5, .4, .3], 7.5)
    assert ext and v == pytest.approx(.3*math.sqrt(.3/.4))
    rng = np.random.default_rng(2)
    units = {}
    for r in te.RATES:
        units[r] = []
        for b in range(8):
            e = 6.5+.2*math.sqrt(1/r)+rng.normal(0, .3, 4000)
            units[r].append(dict(window=dict(n=4000, e=float(e.sum()), e2=float((e*e).sum()))))
    ex = sc.exit_energy(list(te.RATES), units, 6.)
    assert ex["intercept"] == pytest.approx(.5, abs=.03) and ex["se_jackknife"] > 0


def test_small_run(te):
    n, rate = 16384, 512
    s = te.STREAM0+990000
    hit, e, _ = te.sample(te.table(True), 5., .3, 4., False, rate, s, s, lambda: None, size=n)
    t = te.tally(hit, e, rate)
    assert np.array_equal(n-np.cumsum(t["exits"]), t["counts"])
    lost = hit >= 0
    assert lost.any() and e[lost].min() >= 4.*(1-1e-6)
    k = te.CASES["coin_x5"]
    assert k["rt"] == k["rp"] == 5. and te.batches("coin_x7") >= 8


def test_budget_f_one_reproduces_t283(te):
    """(i) F = 1 everywhere reproduces T-283's consolidated margin to 1e-9 MW, both rows, both phi, both helium
    exits, against t283_budget.margin and against the stored T-283 table."""
    import t283_budget as tb
    import t287_score as ts
    c, rows, stored = ts.t283_inputs()
    for label, row in rows.items():
        for phi in (0., 1.):
            for he in ("45", "plug"):
                mine = ts.margin(c, row, phi, he, F=lambda z: 1.)
                ref = tb.margin(c, row, tb.ALL, phi, he)
                assert abs(mine["after40"]-ref["after40"]) <= 1e-9
                assert abs(mine["x_e"]-ref["x_e"]) <= 1e-12
                assert abs(mine["after40"]-stored[label][f"phi{phi:g}/he{he}"]["after40_MW"]) <= 1e-9
                assert ts.margin(c, row, phi, he)["after40"] == mine["after40"]


def test_budget_constant_f_does_not_cancel(te):
    """(ii) A constant F = 0.5 raises x_e to shape0(x_e')/shape0(x_e) = 2 and changes the margin by
    -K j (x_e' - x_e); the change is not zero (the pre-fix scorer scaled both sides and got zero)."""
    import t275_closure as tc
    import t287_score as ts
    c, rows, _ = ts.t283_inputs()
    for row in rows.values():
        for phi in (0., 1.):
            base, half = ts.margin(c, row, phi), ts.margin(c, row, phi, F=lambda z: .5)
            assert tc.shape(half["x_e"])/tc.shape(base["x_e"]) == pytest.approx(2., rel=1e-12)
            dx = half["x_e"]-base["x_e"]
            assert .5 < dx < 1.                     # ln 2 less the log-slope of x / I(x)
            want = -base["K"]*base["j"]*dx
            assert half["j"] == base["j"]
            assert half["after40"]-base["after40"] == pytest.approx(want, rel=1e-9, abs=1e-9)
            assert want < -5.
