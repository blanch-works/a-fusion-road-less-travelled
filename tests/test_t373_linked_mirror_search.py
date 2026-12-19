"""CPU tests for T-373 stage A: target geometry, coil conventions, Biot-Savart checks."""
import sys
from math import pi
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t373_linked_mirror_search as lm  # noqa: E402
import t370_w7x_field as fa  # noqa: E402

BASE = dict(R=4., h=.3, d=.03, xi0=.41, iota=.16, delta=.25, **lm.DEFAULT_GEOM)


def test_loop_and_period_symmetry_checks():
    c = lm.self_checks()
    assert c["loop_ok"] and c["period_ok"]


def test_circular_tube_volume_and_area_by_pappus():
    T = lm.Target(dict(BASE, R=1., d=0., xi0=0., delta=0.))
    V, A = T.volume_area(1024, 128)
    assert abs(V/(pi*lm.A0**2*lm.L0)-1) < 1e-4
    assert abs(A/(2*pi*lm.A0*lm.L0)-1) < 1e-4
    V, Aw = T.volume_area(1024, 128, wall=0.05)
    assert abs(Aw/(2*pi*(lm.A0+.05)*lm.L0)-1) < 1e-4


def test_transform_normalisation_and_cap():
    T = lm.Target(BASE)
    u = np.linspace(0, 1, 20001)
    W = lm.Wb(u)
    xi = BASE["xi0"]*W
    Dp = np.gradient(np.interp(u, T._u, T._D), u)
    val = 2*np.trapezoid(xi**2*Dp/(1+xi**2), u) if hasattr(np, "trapezoid") else 2*np.trapz(xi**2*Dp/(1+xi**2), u)
    assert abs(val/(2*pi*BASE["iota"])-1) < 1e-3 and not T.iota_capped
    Tc = lm.Target(dict(BASE, xi0=.28, iota=.26))
    assert Tc.delta_total <= 2*pi+1e-12


def test_axis_frame_symmetry_continuity_and_field_profile():
    T = lm.Target(BASE)
    l = np.linspace(0, lm.L0/2, 997, endpoint=False)
    p, t, eR = T.frame(l)
    p2, t2, _ = T.frame(l+lm.L0/2)
    assert np.allclose(p2, lm.rotate(p)) and np.allclose(t2, lm.rotate(t))
    assert np.allclose(np.linalg.norm(t, axis=1), 1) and np.allclose(np.einsum("ij,ij->i", t, eR), 0)
    dl = l[1]-l[0]
    assert np.max(np.linalg.norm(np.diff(p, axis=0), axis=1)) < dl*1.0001
    B = T.B0(np.linspace(0, lm.L0, 20001))
    assert abs(B.min()-1) < 1e-9 and abs(B.max()-4) < 1e-9 and np.max(np.abs(np.diff(B))) < 1e-2


def test_coil_circulation_gives_field_along_the_tangent():
    T = lm.Target(BASE)
    k, _ = lm.scale_k(T)
    paths, ls = lm.coil_paths(T, k, 64)
    p, t, _ = T.frame(ls[:1])
    B = fa.Coils([("one", paths[0], 1.0)])(p)
    assert np.dot(B[0], t[0]) > 0 and np.linalg.norm(np.cross(B[0], t[0]))/np.linalg.norm(B[0]) < 1e-3


def test_straight_loops_sit_at_the_start_offset():
    T = lm.Target(BASE)
    k, _ = lm.scale_k(T)
    fine, _ = lm.coil_paths(T, k, 256)
    g = lm.geometry_checks(T, fine, k)
    assert all(abs(d-(lm.WALL+lm.START)) < 0.02 for d in g["plasma_distance_per_coil_m"][5:11])


def test_join_extension_is_local_and_off_by_default():
    T = lm.Target(BASE)
    k, _ = lm.scale_k(T)
    p0, _ = lm.coil_paths(T, k, 64)
    p1, _ = lm.coil_paths(T, k, 64, dict(lm.DEFAULT_GEOM, jic=.2))
    d = np.abs(p1-p0).max(axis=(1, 2))
    assert d[15] > 1e-3 and d[16] > 1e-3 and d[7] < 1e-9 and d[22] < 1e-9     # entry join: last straight, first bend
    p2, _ = lm.coil_paths(T, k, 64, dict(lm.DEFAULT_GEOM, joc=.2))
    d2 = np.abs(p2-p0).max(axis=(1, 2))
    assert d2[0] > 1e-3 and d2[27] > 1e-3 and d2[7] < 1e-9                    # exit join: first straight, last bend
    assert np.array_equal(lm.coil_paths(T, k, 64, dict(lm.DEFAULT_GEOM, jic=0.))[0], p0)


def test_tracer_recovers_transform_axis_and_circular_surfaces():
    chk = lm.tracer_checks()
    assert chk["ok"], chk


def test_ray_analysis_on_the_analytic_field():
    f = lm.analytic_field(.1618034)
    Q0 = np.vstack([[0., 0.]]+[[0., lm.A0*np.sqrt(x)] for x in lm.F_RAY])
    tr = lm.trace(f, lm.q_to_xyz(Q0), 64, 64)
    res = lm.analyse(f, np.zeros(2), Q0, tr, 32)
    assert res["n_nested"] == len(lm.F_RAY) and not res["crossing_found"]
    s = np.array([res["lines"][i]["s"] for i in res["nested"]])
    assert np.allclose(s, lm.F_RAY, rtol=1e-4)           # RK4 truncation at h/R = 0.11 on the test circle
    assert np.allclose(res["iota_surfaces"], .1618034, atol=1e-5)


def test_bounce_action_of_a_parabolic_well():
    l = np.linspace(-2, 2, 801)
    b = 1+.5*l*l
    Bmax, u = 3., 2.
    wells = lm.bounce_wells(l, b, u, Bmax)
    al, be = 1-u/Bmax, u*.5/Bmax
    assert len(wells) == 1 and abs(wells[0][2]-np.pi*al/np.sqrt(be))/(np.pi*al/np.sqrt(be)) < 1e-4
    assert lm.bounce_wells(l, b, .5, Bmax) == []          # turning field above the record: no complete well


def test_surface_fit_handles_an_elongated_rotated_section():
    n = np.arange(400)
    ph = 2*np.pi*n*0.0618034                             # irrational rotation in the conjugate angle
    a, b, al = .12, .015, .5                              # aspect 8, tilted
    x, y = a*np.cos(ph), b*np.sin(ph)
    Q = np.stack([x*np.cos(al)-y*np.sin(al), x*np.sin(al)+y*np.cos(al)], 1)+[.01, -.02]
    surf, clos, cover, iota = lm.surface_fit(Q, np.array([.01, -.02]))
    assert clos < 1e-6*lm.A0 and cover
    _, area = lm.flux_area(lambda p: np.tile([1., 0., 0.], (len(p), 1)), np.array([.01, -.02]), surf)
    assert abs(area-np.pi*a*b)/(np.pi*a*b) < 1e-6
    inner = dict(surf, coef=(.9*np.array(surf["coef"])).tolist())
    assert lm.encloses(surf, inner) and not lm.encloses(inner, surf)


def test_full_pass_launches_hit_flux_targets_and_gate_counts():
    lines = [dict(s=0.)]+[dict(s=2*f) for f in lm.F_RAY[:8]]          # elongated: s = 2 f, nested to s 1.0
    cr = dict(launch_f=[0.]+list(lm.F_RAY[:8]), nested=list(range(1, 9)), lines=lines, s_outer=lines[8]["s"])
    f = lm.launch_for_s(cr)
    assert np.allclose(np.array(f[:16]), np.array(lm.F_RAY[:16])/2)
    c = lm.nested_counts(cr)
    assert c["missing_required"] == 0 and c["n_nested_to_90"] == 8      # 7 below s 0.9 plus the first beyond


def test_trace_resumes_from_its_checkpoint(tmp_path):
    f = lm.analytic_field(.1618034)
    P = lm.q_to_xyz(np.array([[.05, 0.], [.1, .02]]))
    ref = lm.trace(f, P, 12, 64)
    calls = {"n": 0}

    def check():
        calls["n"] += 1
        if calls["n"] == 2:
            raise InterruptedError
    ck = tmp_path/"ck.npz"
    try:
        lm.trace(f, P, 12, 64, check=check, ckpt=ck)
    except InterruptedError:
        pass
    assert ck.exists()
    res = lm.trace(f, P, 12, 64, ckpt=ck)
    assert np.array_equal(res["cross"], ref["cross"]) and np.array_equal(res["n"], ref["n"])
