"""T-391 local well, direct return map and frozen decision rules."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t391_linked_mirror_well as w  # noqa: E402

lm = w.lm


def test_rotated_ellipse_launch_flux():
    # The ellipse x=M(cos t, sin t) returns under a conjugated rotation.
    M = np.array([[1.2, -.5], [.3, .6]])
    c, s = np.cos(.3), np.sin(.3)
    J = M @ [[c, -s], [s, c]] @ np.linalg.inv(M)
    amp = np.linalg.norm(np.linalg.solve(M, [0., 1.]))
    np.testing.assert_allclose(w.s_per_f(J, 1.1), np.linalg.det(M)*amp**2*1.1)


def test_frozen_validation_includes_sign_and_missing():
    assert w.validation_score(-.002, -.0034)["passed"]
    assert not w.validation_score(.0001, -.0001)["passed"]
    assert not w.validation_score(-.002, -.0036)["passed"]
    assert not w.validation_score(None, -.0036)["passed"]


def test_direct_cpu_matches_original_and_resumes(tmp_path):
    checks = lm.self_checks()
    assert checks["loop_ok"] and checks["period_ok"]
    p = dict(R=4., h=.30, d=0., xi0=.41, iota=.16, delta=.25, **lm.DEFAULT_GEOM)
    target = lm.Target(p)
    paths, _ = lm.coil_paths(target, lm.scale_k(target)[0])
    field = lm.fa.Coils(lm.pair_coils(paths, np.full(28, 3e5)))
    q = np.array([[.01, -.01], [.02, .015]])
    ref = lm.trace(field, lm.q_to_xyz(q), 3, 128)
    assert not ref["lost"].any()
    tr = w.Map(field)
    path = tmp_path/"return.npz"
    a = tr.trace(q, 3, 128, path)
    b = tr.trace(q, 3, 128, path)
    np.testing.assert_array_equal(a["cross"], b["cross"])
    np.testing.assert_allclose(a["cross"], ref["cross"], atol=1e-10, rtol=0)


@pytest.mark.parametrize("alpha", [-.01, .01])
def test_analytic_hill_and_well(alpha):
    # B_phi = 1 + alpha*f, f=r²/a². The helix closes after 64 circuits,
    # so s=f+alpha*f²/2 and mean U=2 pi RB/(1+alpha*f) exactly.
    circular = lm.analytic_field(7/64)

    class Helix:
        def field(self, p):
            rho = np.hypot(p[:, 0], p[:, 1])
            f = ((rho-lm.RB)**2+p[:, 2]**2)/lm.A0**2
            return circular(p)*(1+alpha*f[:, None])

        def trace(self, q, n, steps):
            return lm.trace(self.field, lm.q_to_xyz(q), n, steps)

    a = np.pi*7/64
    fp = dict(q=[0., 0.], iota_axis_abs=7/64, U0=2*np.pi*lm.RB,
              J=[[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
    p = w.proxy(Helix(), fp)
    assert abs(p["s"]-.9) <= .002 and p["closure"] < .005
    assert abs(p["well"]-(1-1/np.sqrt(1+2*alpha*p["s"]))) < 1e-6


def test_starts_and_widened_faces():
    s = list(w.starts())
    assert len(s) == len(set(w.trial_key(p) for _, p in s)) == 36
    assert len(w.STEPS) == len(w.BOX) == 24
    assert [p["R"] for _, p in s] == [r for r in (3, 4, 6, 8) for _ in range(9)]
    for _, p in s:
        assert all(lo <= p[k] <= hi for k, (lo, hi) in w.BOX.items())
    for k, (lo, hi) in lm.BOX.items():
        vals = [p[k] for _, p in s[::9]]
        assert w.BOX[k] == pytest.approx((lo-(hi-lo)/2*(lo in vals), hi+(hi-lo)/2*(hi in vals)))


def test_extended_target_matches_original_with_extra_terms_off():
    p = next(w.starts())[1]  # R3 already uses the join extension
    r, field, T, k, _, I = w.fit(p)
    ref, _, _, _, _, I0, old = lm.candidate_field(p)
    for key in ("peak", "normal_rms", "axis_rms", "R_meas"):
        assert abs(r[key]-old[key]) < 1e-13
    assert r["filament_to_plasma_min_m"] == old["geometry"]["filament_to_plasma_min_m"]
    np.testing.assert_allclose(I, I0, rtol=1e-12)
    np.testing.assert_allclose(field.x, ref.x, atol=1e-15)
    np.testing.assert_allclose(field.s, ref.s, atol=1e-15)
    old_paths, st = lm.coil_paths(T, k, 64, p)
    for key in w.BOX.keys()-lm.BOX.keys():
        g = dict(p, **{key: .05})
        paths = lm.coil_paths(w.Target(g), k, 64, g)[0]
        d = np.linalg.norm(paths-old_paths, axis=2).max(axis=1)
        assert d.max() > .001 and d[7] < 1e-10
        if key in ("ic3", "is3"):
            assert d[15] > .001 and d[16] > .001 and d[0] < 1e-10
        if key in ("oc3", "os3"):
            assert d[0] > .001 and d[27] > .001 and d[15] < 1e-10
        if key in ("s3", "c4", "s4", "bc", "bs"):
            assert not d[st < lm.LS].any()


def test_ranking_constraints_diversity_and_cut():
    geom = dict(axis_rms=.05, normal_rms=.025, R_meas=8.2, peak=.04, filament_to_plasma_min_m=1.2,
                separation_min_m=.4, curvature_radius_min_m=.3, monotone_sections=True)
    p = next(w.starts())[1]

    def candidate(well, R=3., h=.4, **kwargs):
        return w.assess(dict(geom, P=dict(p, R=R, h=h), **kwargs),
                        dict(iota_axis_abs=.08), dict(edge=.32, well=well))

    a = candidate(.003)
    b = candidate(.009, normal_rms=.02501)
    c = candidate(.002999, 6)
    assert a["qualifies"] and not b["feasible"] and c["feasible"] and not c["qualifies"]
    picks = w.select([a, b, c, candidate(.004, h=.45), candidate(.0035, h=.46),
                      candidate(.0031, 4)], lambda x: dict(passed=True))
    assert [c["proxy"]["well"] for c in picks] == [.004, .0031, .003]


def test_full_marks_require_both_transforms_and_resolution():
    fp = dict(found=True, iota_axis_abs=.08)
    full = dict(n_nested_to_90=12, s_outer=.9, max_closure=.00499, crossing_found=False,
                edge=.32, well={"0.5": 1e-7, "0.9": .002})
    half = dict(volume_rel=.005, iota_max_diff=.002, well_diff={"0.9": .0005})
    assert w.decide_b(fp, full, half, .0005)["passed"]
    for fld, val in (("edge", .079), ("s_outer", .89999), ("n_nested_to_90", 11),
                     ("crossing_found", True), ("max_closure", .005), ("well", {"0.5": 0., "0.9": .01})):
        assert not w.decide_b(fp, dict(full, **{fld: val}), half, .0005)["passed"]
    assert not w.decide_b(fp, full, {}, .0005)["passed"]
    assert not w.decide_b(fp, full, half, .000501)["passed"]
    assert not w.decide_b(fp, full, half, None)["passed"]


def test_t373_r4_reference_fails_only_well_and_circuit_gates():
    r = w.read(lm.FINDING)["stageB"]["full"]["R4"]
    x = dict(r, edge=abs(r["iota_surfaces"][-1]),
             max_closure=max(r["lines"][i]["closure_over_a"] for i in r["nested"]))
    decision = w.decide_b(r["fixed_point"], x, r["halving"], w.diff(r, r["well_vs_circuits"]["250"]))
    assert {k for k, ok in decision["marks"].items() if not ok} == {"well_09", "well_circuits"}
    assert not decision["passed"]


def test_halving_compares_only_common_surfaces():
    def row(s, iota, u):
        return dict(s=s, iota=iota, U=u)

    a = dict(nested=[1, 2], U_fit=[1.], lines=[row(0., 0., 1.), row(.9, .2, 2.), row(1., .18, 3.)],
             well={"0.5": .002, "0.9": .003})
    b = dict(a, nested=[1], lines=[a["lines"][0], row(.902, .201, 2.)], well={"0.5": .002, "0.9": .0032})
    h = w.compare_steps(a, b)
    assert h["volume_rel"] == pytest.approx(.002/.9)
    assert h["iota_max_diff"] == pytest.approx(.001)
    assert h["well_diff"]["0.9"] == pytest.approx(.0002)
