"""T-312 return geometry: regression to T-292, closure, cancellation identities, Bishop frame, ramps, response."""
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t312_return_geometry as R  # noqa: E402


def test_t292_regression():
    out = R.check_t292()
    assert out["pass"], out


def test_closure_and_frame():
    g = R.check_geometry()
    assert g["checks"]["closure_below_1e-6_m"] and g["checks"]["frame_below_1e-8_rad"], g
    assert g["bend1_exit_frame_vs_reflection_rad"] < 1e-12
    assert g["bend2_exit_frame_vs_identity_rad"] < 1e-12
    assert g["checks"]["bishop_below_1e-6"] and g["checks"]["int_k_equals_pi_1e-12"]
    assert abs(g["D_smoothed_m"][2]) < 1e-9 and abs(g["arc_longitudinal_advance_m"]) < 1e-9
    # the smoothed chord stays within the kernel width of the sharp 24 m semicircle chord
    assert abs(g["arc_chord_m"]-24.) < 2*R.SIG
    assert abs(g["total_m"]-R.TOTAL) < 1e-9


def test_sharp_advance_directions():
    """Arc chords point along (0,-1), (sqrt3/2,-1/2), (0,-1) in the leg frame, as the sharp limit."""
    g = R.geometry()
    c = g["S_end"]
    D = g["D"]
    assert np.allclose(D, c*np.array([math.sqrt(3)/2, -2.5, 0.]), atol=1e-9)


def test_cancellation_identities():
    sn, sw = R.axis_nodes()
    ax = R.axis(sn)
    segs = R.geometry()["segs"]
    for bend in (1, 2):
        sel = np.array([segs[i].get("bend") == bend for i in ax["seg"]])
        vec, C, parts = R.kappa_integrals(sw, ax, sel)
        assert np.linalg.norm(vec) < 1e-7
        assert abs(C[0, 0]-C[1, 1]) < 1e-6 and abs(C[0, 1]) < 1e-6
        assert abs(np.trace(parts["bends"])/2-math.pi/64) < .005      # sharp pi/64 per bend (both: ~0.10)
    vec, C, parts = R.kappa_integrals(sw, ax)
    assert abs(parts["ramp"]-parts["ramp_by_parts"]) < 1e-9


def test_ramp_derivatives_and_ends():
    s = np.linspace(.3, R.RAMP-.3, 7)
    h = 1e-4
    for rising in (True, False):
        g0 = R.ramp_g(s, rising)
        gp = R.ramp_g(s+h, rising)
        gm = R.ramp_g(s-h, rising)
        for k in range(4):
            assert np.allclose((gp[k]-gm[k])/(2*h), g0[k+1], atol=1e-6)
        e = R.ramp_g(np.array([0., R.RAMP]), rising)
        assert np.allclose(np.exp(e[0]), [1., 4.] if rising else [4., 1.])
        assert np.allclose([e[1], e[2], e[3]], 0, atol=1e-12)


def test_inverse_b_ramp():
    """The 1/b-linear ramp: derivatives by central differences, end values, and 1/b linear in the step F."""
    s = np.linspace(.3, R.RAMP-.3, 7)
    h = 1e-4
    for rising in (True, False):
        b0 = R.ramp_b(s, rising, shape="inv_b")
        bp = R.ramp_b(s+h, rising, shape="inv_b")
        bm = R.ramp_b(s-h, rising, shape="inv_b")
        for k in range(4):
            assert np.allclose((bp[k]-bm[k])/(2*h), b0[k+1], rtol=1e-6, atol=1e-7)
        F = R.ramp_g(s, rising, 1.)[0]
        assert np.allclose(1/b0[0], 1+(1/R.RM-1)*F)
        e = R.ramp_b(np.array([0., R.RAMP]), rising, shape="inv_b")
        assert np.allclose(e[0], [1., 4.] if rising else [4., 1.])
    lb = R.ramp_b(s, True)
    assert np.allclose(np.log(lb[0]), R.ramp_g(s, True)[0])


def test_region_kind_tags():
    g = R.geometry()
    mids = np.array([sg["s0"]+sg["L"]/2 for sg in g["segs"]])
    reg, kd = R.region(mids), R.kind(mids)
    names = [sg["name"] for sg in g["segs"]]
    assert kd[names.index("B1_arc1")] == 2 and kd[names.index("leg1")] == 0 and kd[names.index("ramp2_dn")] == 1
    assert reg[names.index("B1_arc0")] == 1 and reg[names.index("ramp2_dn")] == 1 and reg[names.index("ramp1_up")] == 1
    assert reg[names.index("B2_arc2")] == 2 and reg[names.index("leg2")] == 0
    assert abs(R.conn_len()[1]-(R.LB+2*R.RAMP)) < 1e-12


def test_response_zero_at_zero_frequency():
    for lam in (0., .2, .2475):
        for d in (1, -1):
            r = R.response([0.], lam, d, "D")
            assert abs(r["c1"][0]) < 1e-12 and abs(r["c2"][0]) < 1e-12 and abs(r["both"][0]) < 1e-12
    r = R.response([30.], .2, 1, "T")
    assert abs(r["c1"][0]) > 1e-3


def test_response_direction_symmetry():
    """A single connector run backwards at -E has the forward magnitude at +E."""
    E = np.array([10., 47., 95.])
    f = R.response(E, .225, 1, "D")
    b = R.response(-E, .225, -1, "D")
    assert np.allclose(np.abs(f["c1"]), np.abs(b["c1"]), rtol=1e-10)
