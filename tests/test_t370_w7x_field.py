"""CPU tests for the T-370 stage A pieces: coil data convention, symmetry assembly, Biot-Savart parity with
T-261, the B-spline interpolant, the field-line tracer and the surface diagnostics."""
import sys
from math import pi
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t370_w7x_field as w  # noqa: E402


def test_coil_file_digest_shape_and_columns():
    c = w.coil_coefs()
    assert c.shape == (49, 7, 6)
    # the mode-0 constants sit in the cosine columns; the first coil centre lies near R 5.8 m, phi below 36 degrees
    x0, y0 = c[0, 0, 1], c[0, 0, 3]
    assert 5.5 < np.hypot(x0, y0) < 6.0 and 0 < np.arctan2(y0, x0) < pi/5


def test_curves_are_closed_coils_of_plausible_size():
    b = w.base_curves(256)
    for i in range(7):
        p = b[i]
        seg = np.linalg.norm(np.roll(p, -1, axis=0)-p, axis=1)
        assert seg.max() < 0.1
        assert 4.0 < seg.sum() < 14.0          # coil perimeter in metres


def test_symmetry_assembly_counts_and_currents():
    s = w.coil_set(128, energised=False)
    assert len(s) == 70
    live = w.coil_set(128)
    assert len(live) == 50
    cur = np.array([a for _, _, a in live])
    assert np.all(np.abs(cur) == w.AMP*w.TURNS) and (cur > 0).sum() == 25
    # the reflected copy of each coil is the base coil with y and z negated
    base = w.base_curves(128)
    lab = {k: p for k, p, _ in live}
    assert np.allclose(lab["0/0/-1"], base[0]*[1, -1, -1])


def test_vectorised_sum_matches_t261():
    from t261_clearance import field as t261_field

    live = w.coil_set(128)
    rng = np.random.default_rng(1)
    pts = w.cart(rng.uniform(5.2, 6.2, 12), rng.uniform(0, 2*pi, 12), rng.uniform(-.4, .4, 12))
    ref = t261_field(pts, live)
    got = w.Coils(live)(pts)
    assert np.abs(got-ref).max() < 1e-12*np.linalg.norm(ref, axis=1).min()


def test_supplied_axis_derivative():
    ph = np.linspace(0, 1, 7)
    h = 1e-6
    R, Z, dR, dZ = w.axis_rz(ph)
    Rp, Zp, _, _ = w.axis_rz(ph+h)
    Rm, Zm, _, _ = w.axis_rz(ph-h)
    assert np.allclose(dR, (Rp-Rm)/(2*h), atol=1e-7) and np.allclose(dZ, (Zp-Zm)/(2*h), atol=1e-7)
    assert abs(w.axis_rz(np.array([0.]))[1][0]) < 1e-15


def _analytic_grid(fun, spec):
    R0, hR, nR, hZ, nZ, nphi = (spec[k] for k in ("R0", "hR", "nR", "hZ", "nZ", "nphi"))
    Z0 = -hZ*(nZ-1)/2
    Rg, Zg = R0+hR*np.arange(nR), Z0+hZ*np.arange(nZ)
    ph = np.arange(nphi)*w.PERIOD/nphi
    P, RR, ZZ = np.meshgrid(ph, Rg, Zg, indexing="ij")
    F = np.stack([fun(RR, P, ZZ)]*4, axis=-1)
    from scipy.ndimage import spline_filter1d
    F = spline_filter1d(F, order=3, axis=0, mode="grid-wrap")
    F = spline_filter1d(F, order=3, axis=1, mode="mirror")
    F = spline_filter1d(F, order=3, axis=2, mode="mirror")
    return w.Grid(np.concatenate([F[-1:], F, F[:2]], axis=0), R0, hR, Z0, hZ, nphi)


def test_spline_reproduces_smooth_periodic_field_and_gradient():
    spec = dict(R0=4.3, hR=0.025, nR=60, hZ=0.025, nZ=60, nphi=128)

    def fun(R, P, Z):
        return 1+.1*np.cos(5*P)*R*R+.05*np.sin(10*P)*Z+.02*Z**3

    g = _analytic_grid(fun, spec)
    rng = np.random.default_rng(2)
    R, P, Z = rng.uniform(4.6, 5.5, 400), rng.uniform(-3, 9, 400), rng.uniform(-.4, .4, 400)
    val, ok, gr = g.eval(R, P, Z, grad=True)
    assert ok.all()
    assert np.abs(val[:, 3]-fun(R, P, Z)).max() < 2e-5
    dR = .2*np.cos(5*P)*R
    dP = (-.5*np.sin(5*P)*R*R+.5*np.cos(10*P)*Z)/R
    dZ = .05*np.sin(10*P)+.06*Z*Z
    assert np.abs(gr-np.stack([dR, dP, dZ], 1)).max() < 2e-3
    _, ok2 = g.eval(np.array([4.31, 5.0]), 0., np.array([0., 0.]))
    assert not ok2[0] and ok2[1]


def test_tracer_iota_and_closed_surface_on_circular_field():
    iota_, R0 = .37, 5.0

    def fn(R, phi, Z):
        Bp = np.ones_like(R)
        return -iota_*Z*Bp/R, Bp, iota_*(R-R0)*Bp/R, np.hypot(1, 0)*np.ones_like(R), np.ones(len(R), bool)

    tr = w.trace(fn, np.array([R0+.1, R0+.2]), np.zeros(2), 500, 64, sections=16)
    axis_sec = np.tile([R0, 0.], (16, 1))
    io = w.iota(tr["sec"], axis_sec, 500, 16)
    assert np.allclose(io, iota_, atol=1e-9)
    c = w.classify(tr["sec"][0, 16::16], (R0, 0.), 1e-4)
    assert c["closed"]
    _, area, rint = w.section_geometry(tr["sec"][1, 16::16], (R0, 0.))
    assert abs(area-pi*.04) < 1e-6 and abs(rint-R0*pi*.04) < 1e-5


def test_classify_rejects_double_valued_island_points():
    rng = np.random.default_rng(3)
    th = rng.uniform(0, 2*pi, 600)
    r = .2+.01*np.sin(5*th)*np.sign(rng.normal(size=600))      # two branches at the same angle
    pts = np.stack([5+r*np.cos(th), r*np.sin(th)], 1)
    assert not w.classify(pts, (5., 0.), .0025)["closed"]
    assert not w.classify(np.full((10, 2), np.nan), (5., 0.), .0025)["closed"]


def test_edge_bracket_skips_isolated_interior_holes():
    rows = [dict(closed=c) for c in (True, True, False, True, True, False, False, False, True)]
    assert w.edge_bracket(rows) == (4, 5)


def test_polygon_geometry_and_rank_order_on_a_bean():
    # a non-star-shaped closed curve (bean) traversed by a rigid rotation: the rank order from one parameter
    # sampling carries over, and the polygon integrals converge to the exact ones
    k = np.arange(4000)
    t = 2*pi*np.mod(k*0.6180339887, 1.)
    R = 5+.3*np.cos(t)+.12*np.cos(2*t)
    Z = .5*np.sin(t)-.05*np.sin(2*t)
    order = np.argsort(t)
    area, rint = w.polygon_geometry(np.stack([R, Z], 1)[order])
    tt = 2*pi*np.arange(20000)/20000
    dR = -.3*np.sin(tt)-.24*np.sin(2*tt)
    Rr = 5+.3*np.cos(tt)+.12*np.cos(2*tt)
    Zr = .5*np.sin(tt)-.05*np.sin(2*tt)
    exact_area = abs(np.mean(-Zr*dR))*2*pi
    exact_rint = abs(np.mean(-Rr*Zr*dR))*2*pi
    assert abs(area/exact_area-1) < 1e-5 and abs(rint/exact_rint-1) < 1e-5


def test_sparse_cover_counts_as_closed():
    th = np.linspace(0, 2*pi, 20, endpoint=False)
    pts = np.stack([5+.2*np.cos(th), .2*np.sin(th)], 1)
    c = w.classify(np.concatenate([pts, pts]), (5., 0.), .0025)
    assert c["closed"] and c["reason"] == "sparse"
