import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t347_straight_throat as m  # noqa: E402

g2 = m.g2
SMALL = dict(nr=1, nth=4, ds=.25)


def bounds():
    g = g2.geometry()
    b = np.array([sg["s0"] for sg in g["segs"]])
    return g, np.r_[b, b+1e-9, b-1e-9]


def test_old_axis_bitwise():
    g, b = bounds()
    s = np.r_[np.linspace(0., g["total"], 20001)[:-1], b[(b >= 0) & (b < g["total"])]]
    mine, ref = m.make_axis(m.profile())(s), g2.axis(s)
    for k in g2.AXIS_KEYS:
        assert np.array_equal(mine[k], ref[k]), k


def test_layout_lengths():
    p = m.profile(10.)
    for a0, a1, a2, a3, c3, c2, c1, c0 in m.layout(p).values():
        assert a1-a0 == pytest.approx(8.) and c0-c1 == pytest.approx(8.)
        assert a2-a1 == pytest.approx(2.) and c1-c2 == pytest.approx(2.)
        assert a3-a2 == pytest.approx(6., abs=1e-9) and c2-c3 == pytest.approx(6.)
    assert m.leg_length(p) == pytest.approx(168.)
    assert m.leg_length(m.profile()) == 200.


@pytest.mark.parametrize("bc", m.BC_T)
def test_profile_values_and_straight_throat(bc):
    p = m.profile(bc)
    fn = m.make_axis(p)
    for a0, a1, a2, a3, c3, c2, c1, c0 in m.layout(p).values():
        pts = np.array([(a1+a2)/2, (c2+c1)/2, (a3+c3)/2, a0-5., c0+5.])
        ax = fn(pts)
        assert ax["b"][0] == 5. and ax["b"][1] == 5.
        assert ax["b"][2] == bc/5.
        assert ax["b"][3] == .6 and ax["b"][4] == .6
        s = np.r_[np.linspace(a0, a3, 400, endpoint=False), np.linspace(c3, c0, 400, endpoint=False)]
        ax = fn(s)
        assert np.all(ax["k1"] == 0.) and np.all(ax["k2"] == 0.)        # ramps and plateaus are straight
        e = 1e-7
        ax = fn(np.array([a1-e, a2+e, a3-e, c3+e, c2-e, c1+e, a0+e, c0-e]))
        assert ax["b"][:2] == pytest.approx(5., rel=1e-9)
        assert ax["b"][2:4] == pytest.approx(bc/5., rel=1e-9)
        assert ax["b"][4:6] == pytest.approx(5., rel=1e-9)
        assert ax["b"][6:] == pytest.approx(.6, rel=1e-9)


@pytest.mark.parametrize("which", ["up", "dn"])
def test_ramp_derivatives(which):
    p = m.profile(7.5)
    fn = m.make_axis(p)
    a0, a1, a2, a3, *_ = m.layout(p)["R"]
    lo, hi = (a0, a1) if which == "up" else (a2, a3)
    s = np.linspace(lo+.3, hi-.3, 41)
    h = 1e-5
    ax, ap, am = fn(s), fn(s+h), fn(s-h)
    for k, kd in (("b", "b1"), ("b1", "b2"), ("b2", "b3"), ("b3", "b4")):
        fd = (ap[k]-am[k])/(2*h)
        assert np.allclose(fd, ax[kd], rtol=2e-5, atol=2e-4*max(1., np.abs(ax[kd]).max())), k


def test_old_table_tags():
    mine, ref = m.throat_table(m.profile(), ds=.05), m.t93.fig8_table(ds=.05)
    for k in ("val", "der", "reg", "kind"):
        assert np.array_equal(mine[k], ref[k]), k
    assert np.allclose(mine["conn_len"], ref["conn_len"], atol=1e-9)


def test_places():
    p = m.profile(10.)
    a0, a1, a2, a3, c3, c2, c1, c0 = m.layout(p)["L"]
    s = np.array([a0-1, (a0+a1)/2, (a1+a2)/2, (a2+a3)/2, (a3+c3)/2, (c3+c2)/2, (c2+c1)/2, (c1+c0)/2, c0+1])
    assert m.place(p, s).tolist() == [0, 1, 1, 2, 3, 2, 1, 1, 0]


def test_edges_and_regions():
    lam_f, top = .2, 1/.6
    e = m.edges_p(lam_f, top)
    assert e[0] == 0. and e[-1] == top and np.all(np.diff(e) > 0)
    assert np.any(e == lam_f)
    f = int(np.argmin(np.abs(e-lam_f)))
    assert e[f+1]-e[f] == pytest.approx(m.SP_NEAR)
    for _, lo, hi in m.regions_p(lam_f, top):
        a, b = m.band.region_cells(e, lo, hi)
        assert b > a
    assert np.diff(e).max() <= m.SP_FAR+1e-12


def test_pool_old_identity():
    a = m.pool_p("alpha", m.A, 300, 1234, m.profile())
    b = m.t93.pool("alpha", m.A, 300, 1234)
    assert np.array_equal(a, b)


def test_pool_new_profile_bound():
    P = m.pool_p("alpha", m.A, 400, 99, m.profile(7.5))
    assert len(P) == 400
    assert P[:, 4].max() <= 1/.6*(1+1e-6)


def test_small_quadrature_new_and_raised():
    p = m.profile(10.)
    tab = m.tables_for(p, quad=SMALL, report=lambda *a: None)
    assert .03 < tab["pocket_fraction"] < .4
    assert all(0. < x < 1. for x in tab["p_split"])
    assert tab["lam_f"] == pytest.approx(.2, rel=1e-4) and tab["lam_f"] <= .2
    e, up, dn = m.shell_rates(tab)
    for sh, u, d in zip(tab["shells"], up, dn):
        M = np.array(sh["M"])
        assert np.all(M >= 0.)
        c = (e[1:]+e[:-1])/2
        assert np.allclose(M[:-1]*u[:-1]*np.diff(c), M[1:]*d[1:]*np.diff(c))     # detailed balance
    r = dict(m.profile(m.B_PK_T), name="raised")
    tr = m.quadrature_p(r, 1, m.edges_p(.2, 1/.6), None, report=lambda *a: None, quad=SMALL)
    w = np.array([s["weight"] for s in tr["shells"]])
    pr = float(w @ [s["pocket"] for s in tr["shells"]]/w.sum())
    assert pr < .1*tab["pocket_fraction"]


def test_hazard_fit_and_rates():
    assert m.rate_of(0, 100, 1e-3) == 0.
    assert m.rate_of(10, 100, 1e-3) == pytest.approx(-math.log(.9)/1e-3)
    k0, g = m.hazard_fit(100., 100./3.5**2)
    assert k0 == 100. and g == pytest.approx(2.)
    assert m.hazard_fit(0., 0.) == (0., 1.)
    assert m.hazard_fit(0., 10.) == (35., 1.)


def test_stats_synthetic():
    G = 8
    v = dict(n=[100.]*G, E0=[1000.]*G, masks={"x": dict(
        Ewall=[100.]*G, Ewall_hi=[50.]*G, lost=[10.]*G, prompt=[1.]*G, L=[0.]*G, L2=[1.]*G, Qe=[0.]*G, QD=[0.]*G,
        QT=[0.]*G, side_E={c: (100.*G if c == "3" else 0.) for c in m.SIDES})})
    s = m.stats(v, "x")
    assert s["retained"] == pytest.approx(90.)
    assert s["hi_points"] == pytest.approx(5.)
    assert s["where_points"]["bend_birth"] == pytest.approx(10.)
    assert s["se"] == 0.


def test_verdict():
    assert m.verdict(88.5, 9.) == "pass"
    assert m.verdict(88.5, 11.) == "no better than the open mirror"
    assert m.verdict(84.9, 5.) == "fail"
