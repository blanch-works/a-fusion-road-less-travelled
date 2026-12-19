"""T-292 smoothed figure-eight axis, map and section 5.2 integrals. CPU slot only; no campaign records."""
from pathlib import Path
import math
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def g():
    import os
    import sys
    import tempfile
    os.environ["OPENTRAP_HOME"] = tempfile.mkdtemp()
    sys.path.insert(0, str(ROOT/"scripts"))
    import t292_geometry
    return t292_geometry


def test_kernel_integrals_and_derivatives(g):
    t = np.linspace(-2, 2, 4001)
    assert abs(g.kern(np.array(-g.SIG-1e-9), -1)) < 1e-12 and abs(g.kern(np.array(g.SIG+1e-9), -1)-1) < 1e-12
    for order in (-1, 0, 1):
        f, d = g.kern(t, order), g.kern(t, order+1)
        fd = np.gradient(f, t)
        assert np.max(np.abs(fd[2:-2]-d[2:-2])) < 1e-4*max(1., np.max(np.abs(d)))
    fd = np.gradient(g.kern(t, -2), t)
    assert np.max(np.abs(fd-g.kern(t, -1))) < 1e-5
    assert abs(float(g.kern(np.array(3.), -2))-3.) < 1e-12


def test_ramp_derivatives_and_ends(g):
    sr = np.linspace(0, g.RAMP, 8001)
    for rising in (True, False):
        bb = g.b_from_g(g.ramp_g(sr, rising))
        for k in range(4):
            fd = np.gradient(bb[k], sr)
            assert np.max(np.abs(fd[2:-2]-bb[k+1][2:-2])) < 1e-4*max(1., np.max(np.abs(bb[k+1])))
        ends = (bb[0][0], bb[0][-1])
        assert np.allclose(ends, (1., 4.) if rising else (4., 1.), atol=1e-13)
        for k in range(1, 5):
            assert abs(bb[k][0]) < 1e-9 and abs(bb[k][-1]) < 1e-9


def test_roots_match_note(g):
    geo = g.geometry()
    assert abs(geo["drop"]-2.5) < 1e-12
    assert abs(geo["ell"]/g.D_ARC-.51) < .01
    assert abs(geo["alpha"]-.14) < .01
    assert abs(geo["S_len"]-13) < .3 and abs(geo["arc_support"]-37) < .5
    assert abs(g.arc_dxy(geo["alpha"])[0]) < 1e-12


def test_closure_and_frame(g):
    c = g.check_geometry()
    assert c["closure_position_m"] < 1e-9
    assert c["closure_tangent_rad"] < 1e-12 and c["closure_frame_rad"] < 1e-12
    assert c["bishop_residual"] < 1e-6 and c["frame_orthonormal_worst"] < 1e-12
    assert abs(c["min_nonlocal_separation_m"]-5.) < .01
    assert c["min_curvature_radius_m"] > 10*(1-1e-9)


def test_metric_on_axis_and_arc(g):
    geo = g.geometry()
    s = np.linspace(0, geo["total"], 3001)[:-1]
    m = g.metric(s, 0., 0.)
    ax = m["ax"]
    assert np.allclose(m["beta"], ax["b"], rtol=1e-14) and np.allclose(m["g3"]*ax["b"], 1., rtol=1e-14)
    arc = [q for q in geo["segs"] if q["name"] == "arc_R"][0]
    sm = arc["s0"]+arc["L"]/2
    for X in ((.05, 0.), (0., .05), (-.03, .04)):
        mm = g.metric(np.array([sm]), *X)
        k = np.array([mm["ax"]["k1"][0], mm["ax"]["k2"][0]])
        U = np.array(X)/2
        w = k@U
        g3 = (1-2*w+1.5*w*w+(k@k)*(U@U)/4)/4
        assert abs(mm["g3"][0]-g3) < 10*(math.sqrt(k@k)*math.sqrt(U@U))**3/4+1e-15
    ramp = [q for q in geo["segs"] if q["name"] == "ramp_R1"][0]
    sr = np.array([ramp["s0"]+3.])
    mm = g.metric(sr, .02, 0.)
    a = mm["ax"]
    U2 = .02**2/a["b"][0]
    assert abs(mm["D"][0]*a["b"][0]-(1+a["b2"][0]*U2/(4*a["b"][0]))) < 1e-8


def test_partial_gradient_is_turning_angle(g):
    sn, sw = g.axis_nodes()
    ax = g.axis(sn)
    geo = g.geometry()
    for side, sgn in (("R", -1), ("L", 1)):
        sel = g.connector_mask(sn, side)
        v = ((np.stack([ax["k1"], ax["k2"]])*sw*sel)/ax["b"]**1.5).sum(1)
        assert abs(v[0]-sgn*geo["arc_angle"]/8) < 1e-10 and abs(v[1]) < 1e-10


def test_inverse_map_round_trip(g):
    geo = g.geometry()
    arc = [q for q in geo["segs"] if q["name"] == "S_R1"][0]
    s0 = np.array([arc["s0"]+4.])
    B, P = g.b_field(s0, .1, .2)
    ss, XX = g.invert(P, s0+.3, np.array([[0.], [0.]]))
    assert abs(ss[0]-s0[0]) < 1e-10 and np.max(np.abs(XX[:, 0]-[.1, .2])) < 1e-10


def test_well_gradient_matches_passing_hessian(g):
    h = g.passing_hessian(.5)["rows"]["0.5"]
    r = .04
    res = g.action_line(r, 0., [.125], adaptive=False)
    w = res["rows"][0]["wells"][0]
    assert w["label"] == "passing"
    assert abs(w["g_r"]/(2*h["numerical_A1"]*r)-1) < 2e-3 and abs(w["g_t"]) < 1e-6
    res = g.action_line(0., r, [.125], adaptive=False)
    w = res["rows"][0]["wells"][0]
    assert abs(w["g_r"]/(2*h["numerical_A2"]*r)-1) < 2e-3 and abs(w["g_t"]) < 1e-6


def test_pocket_wells_are_matched(g):
    geo = g.geometry()
    arc = [q for q in geo["segs"] if q["name"] == "arc_R"][0]
    sm = np.array([arc["s0"]+arc["L"]/2])
    # outside of the right arc (kappa1 < 0 there, so X1 > 0 lowers |B|)
    beta = g.metric(sm, .25, 0.)["beta"][0]
    res = g.action_line(.25, 0., [1/(beta*1.002)], adaptive=False)
    pockets = [w for row in res["rows"] for w in row["wells"] if w["label"].startswith("pocket:arc_R")]
    assert pockets and all(w["g_t"] is not None and w["g_r"] is not None for w in pockets)


def test_action_line_small(g):
    res = g.action_line(.1, 0., [0., .3, .6], adaptive=False)
    assert res["rows"][0]["wells"][0]["label"] == "passing"
    assert abs(res["rows"][0]["wells"][0]["L"]-g.geometry()["total"]) < 1.
    labels = [w["label"] for r in res["rows"][1:] for w in r["wells"]]
    assert any(lab.startswith("legs") for lab in labels)
