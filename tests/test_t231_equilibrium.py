"""Acceptance tests for scripts/t231_equilibrium.py (T-231, analytic prolate Hill's-vortex FRC).

E1  B = grad psi x grad phi (field matches the flux function), div B = 0, J x B = grad p (own central differences),
    at the default and at a second geometry.
E2  pressure: zero on and outside the separatrix, positive inside, peak B0^2 (4 + a^2/c^2) / (8 mu0) on the null ring.
E3  births: shape, dtype, power of two, inside, exact speed, reproducible; moments against the exact Beta moments
    and against an independent p^2-weighted pseudo-random uniform sample.
E4  orbits: on-axis exit time c/v; midplane null orbit turning points and exit; energy and P_phi conservation.
E5  CLI writes only <root>/findings/t231_equilibrium.json under a temporary root, with every check passing.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import t231_equilibrium as m  # noqa: E402

GEOMS = [(1.0, 5.0, 3.0), (0.4, 1.3, 1.7)]


def _inside(rng, n, a, c, s_max=0.99):
    pts = (2.0 * rng.random((4 * n, 3)) - 1.0) * np.array([a, a, c])
    return pts[m.shape_s(pts, a, c) < s_max][:n]


def _grad(fun, pts, h):
    g = np.empty(pts.shape + (3,)) if fun(pts).ndim == 2 else np.empty(pts.shape)
    for k in range(3):
        e = np.zeros(3)
        e[k] = h
        g[..., k] = (fun(pts + e) - fun(pts - e)) / (2.0 * h)
    return g


def test_constants():
    assert m.Q_ALPHA == pytest.approx(2 * 1.602176634e-19, rel=1e-15)
    assert 0.5 * m.M_ALPHA * m.SPEED ** 2 == pytest.approx(3.5e6 * 1.602176634e-19, rel=1e-14)
    assert m.SPEED == pytest.approx(1.2992e7, rel=1e-3)
    assert m.MU0 == pytest.approx(4e-7 * math.pi, rel=1e-9)


@pytest.mark.parametrize("a,c,B0", GEOMS)
def test_field_is_grad_psi_cross_grad_phi(a, c, B0):
    pts = _inside(np.random.default_rng(3), 500, a, c)
    pts = pts[np.hypot(pts[:, 0], pts[:, 1]) > 0.05 * a]
    gpsi = _grad(lambda p: m.flux(p, a, c, B0), pts, 1e-6 * a)
    r2 = pts[:, 0] ** 2 + pts[:, 1] ** 2
    gphi = np.stack([-pts[:, 1] / r2, pts[:, 0] / r2, np.zeros(len(pts))], axis=-1)
    B_ref = np.cross(gpsi, gphi)
    assert np.max(np.abs(m.field(pts, a, c, B0) - B_ref)) < 1e-7 * B0
    # A_phi = psi / r: canonical momentum term
    v = np.zeros_like(pts)
    assert np.allclose(m.angular_momentum(pts, v, a, c, B0), m.Q_ALPHA * m.flux(pts, a, c, B0), rtol=1e-15, atol=0)


@pytest.mark.parametrize("a,c,B0", GEOMS)
def test_divergence_and_force_balance(a, c, B0):
    pts = _inside(np.random.default_rng(4), 800, a, c)
    h = 1e-5 * a
    D = _grad(lambda p: m.field(p, a, c, B0), pts, h)            # D[n, i, k] = dB_i / dx_k
    div = D[:, 0, 0] + D[:, 1, 1] + D[:, 2, 2]
    assert np.max(np.abs(div)) < 1e-9 * B0 / a
    J = np.stack([D[:, 2, 1] - D[:, 1, 2], D[:, 0, 2] - D[:, 2, 0], D[:, 1, 0] - D[:, 0, 1]], axis=-1) / m.MU0
    assert np.max(np.abs(J - m.current_density(pts, a, c, B0))) < 1e-7 * B0 / (m.MU0 * a)
    gp = _grad(lambda p: m.pressure(p, a, c, B0), pts, h)
    resid = np.cross(J, m.field(pts, a, c, B0)) - gp
    scale = B0 * B0 / (m.MU0 * a)
    assert np.max(np.linalg.norm(gp, axis=-1)) > 0.1 * scale          # non-trivial
    assert np.max(np.linalg.norm(resid, axis=-1)) < 1e-7 * scale
    chk = m.check_equilibrium(pts, a, c, B0)
    assert chk["pass"], chk


@pytest.mark.parametrize("a,c,B0", GEOMS)
def test_pressure_profile_and_topology(a, c, B0):
    rng = np.random.default_rng(5)
    pts = _inside(rng, 2000, a, c, s_max=1.0)
    pts = pts[np.hypot(pts[:, 0], pts[:, 1]) > 1e-6 * a]
    p = m.pressure(pts, a, c, B0)
    assert np.all(p > 0)
    pmax = B0 ** 2 * (4 + a * a / (c * c)) / (8 * m.MU0)
    assert m.p_max(a, c, B0) == pytest.approx(pmax, rel=1e-14)
    assert np.max(p) <= pmax * (1 + 1e-12)
    ring = np.array([a / math.sqrt(2), 0.0, 0.0])
    assert float(m.pressure(ring, a, c, B0)) == pytest.approx(pmax, rel=1e-12)
    assert np.linalg.norm(m.field(ring, a, c, B0)) < 1e-13 * B0
    assert float(m.flux(ring, a, c, B0)) == pytest.approx(-B0 * a * a / 8, rel=1e-12)
    bnd = pts / np.sqrt(m.shape_s(pts, a, c))[:, None]
    assert np.max(np.abs(m.pressure(bnd, a, c, B0))) < 1e-12 * pmax
    assert np.all(m.pressure(bnd * 1.001, a, c, B0) == 0.0)
    assert float(m.field(np.array([a, 0, 0]), a, c, B0)[2]) == pytest.approx(B0, rel=1e-14)
    assert float(m.field(np.zeros(3), a, c, B0)[2]) == pytest.approx(-B0, rel=1e-14)
    assert np.linalg.norm(m.field(np.array([0, 0, c]), a, c, B0)) < 1e-14 * B0
    xyz, _ = m.launch(1024, 2, a, c, B0)
    topo = m.check_topology(xyz, a, c, B0, n_grid=101)
    assert topo["pass"], topo
    assert topo["grid_psi_minima"] == 1 and topo["midplane_bz_sign_changes"] == 1


def test_launch_basic():
    xyz, v = m.launch(2048, seed=11)
    assert xyz.shape == (2048, 3) and v.shape == (2048, 3)
    assert xyz.dtype == np.float64 and v.dtype == np.float64
    assert np.all(m.shape_s(xyz) <= 1.0)
    assert np.max(np.abs(np.linalg.norm(v, axis=1) / m.SPEED - 1)) < 1e-13
    x2, v2 = m.launch(2048, seed=11)
    assert np.array_equal(xyz, x2) and np.array_equal(v, v2)
    x3, _ = m.launch(2048, seed=12)
    assert not np.array_equal(xyz, x3)
    for bad in (0, 1000, 3):
        with pytest.raises(ValueError):
            m.launch(bad)
    xa, _ = m.launch(256, seed=11, a=0.5, c=2.0)
    assert np.all(m.shape_s(xa, 0.5, 2.0) <= 1.0) and np.max(np.abs(xa[:, 2])) > 1.0


def test_exact_moment_constants():
    from scipy import stats
    U = stats.beta(3.5, 3.0)
    W = stats.beta(3.0, 3.0)
    E = m.EXACT_MOMENTS
    assert E["mean_s"] == pytest.approx(U.mean(), rel=1e-12)
    assert E["mean_s2"] == pytest.approx(U.moment(2), rel=1e-12)
    assert E["mean_mu2"] == pytest.approx(W.expect(lambda w: (2 * w - 1) ** 2), rel=1e-9)
    assert E["mean_mu4"] == pytest.approx(W.expect(lambda w: (2 * w - 1) ** 4), rel=1e-9)
    assert E["mean_r2_a2"] == pytest.approx(E["mean_s"] * (1 - E["mean_mu2"]), rel=1e-14)
    assert E["mean_z2_c2"] == pytest.approx(E["mean_s"] * E["mean_mu2"], rel=1e-14)


def test_launch_moments_and_independent_p2_weighting():
    a, c, B0 = 1.0, 5.0, 3.0
    xyz, v = m.launch(8192, seed=1, a=a, c=c, B0=B0)
    d = m.check_distribution(xyz, v, a, c, B0, quad_m=16, seed=1)
    assert d["pass"], d
    # independent pseudo-random reweighting of a uniform sample by p^2 (not Sobol, not the Beta construction)
    rng = np.random.default_rng(99)
    u = (2.0 * rng.random((2 ** 19, 3)) - 1.0) * np.array([a, a, c])
    u = u[m.shape_s(u, a, c) <= 1.0]
    w = m.pressure(u, a, c, B0) ** 2
    ref = m._moments(u, a, c, w)
    emp = m._moments(xyz, a, c)
    for k in ("mean_s", "mean_s2", "mean_mu2", "mean_r2_a2", "mean_z2_c2"):
        assert emp[k] == pytest.approx(ref[k], abs=6e-3), k
    # a wrong weighting (p instead of p^2: <mu^2> = 1/5 instead of 1/7) is distinguishable at this size
    ref1 = m._moments(u, a, c, m.pressure(u, a, c, B0))
    assert abs(ref1["mean_mu2"] - emp["mean_mu2"]) > 0.03


def test_axis_orbit_exits_at_the_tip():
    a, c, B0 = 1.0, 5.0, 3.0
    res = m.trace((0.0, 0.0, -1.0), (0.0, 0.0, m.SPEED), 1e-5, a, c, B0)
    assert res["exited"]
    assert res["t_exit"] == pytest.approx((c + 1.0) / m.SPEED, rel=1e-9)
    assert res["y_exit"][2] == pytest.approx(c, rel=1e-9)
    assert np.all(res["y"][:2] == 0.0) and np.all(res["y"][3:5] == 0.0)
    assert m.check_axis(a, c, B0)["pass"]


def test_midplane_null_orbits():
    a, c, B0 = 1.0, 5.0, 3.0
    conf = m.midplane_case(0.0, a, c, B0, tmax=1e-6)
    assert not conf["expect_exit"] and not conf["exited"]
    assert 0.0 < conf["r_in_analytic"] < conf["r0"] < conf["r_out_analytic"] < a
    assert conf["n_turn_inner"] >= 1 and conf["n_turn_outer"] >= 1
    assert conf["turning_error"] < 1e-6
    assert conf["max_abs_z"] == 0.0 and conf["max_abs_vz"] == 0.0
    # the turning points themselves: |P - q psi| = m v r there
    P = m.Q_ALPHA * float(m.psi_midplane(conf["r0"], a, B0))
    for r in (conf["r_in_analytic"], conf["r_out_analytic"]):
        lhs = abs(P - m.Q_ALPHA * float(m.psi_midplane(r, a, B0)))
        assert lhs == pytest.approx(m.M_ALPHA * m.SPEED * r, rel=1e-10)
    out = m.midplane_case(60.0, a, c, B0, tmax=1e-6)
    assert out["expect_exit"] and out["exited"]
    assert out["exit_radius_error"] < 1e-9 and out["exit_time_error"] < 1e-7
    assert m.check_midplane(a, c, B0, tmax=1e-6)["pass"]


def test_sample_orbits_conserve_energy_and_pphi():
    a, c, B0 = 1.0, 5.0, 3.0
    xyz, v = m.launch(4, seed=3)
    res = m.trace(xyz[0], v[0], 1e-6, a, c, B0)
    assert res["energy_drift"] < 1e-7 and res["pphi_drift"] < 1e-7
    assert res["t"][-1] <= 1e-6 * (1 + 1e-12)
    if res["exited"]:
        assert m.shape_s(res["y_exit"][:3], a, c) == pytest.approx(1.0, abs=1e-12)
    # rotating the start about the axis leaves the orbit's P_phi and exit time unchanged
    th = 0.7
    Rz = np.array([[math.cos(th), -math.sin(th), 0], [math.sin(th), math.cos(th), 0], [0, 0, 1]])
    rot = m.trace(Rz @ xyz[0], Rz @ v[0], 1e-6, a, c, B0)
    assert rot["pphi0"] == pytest.approx(res["pphi0"], rel=1e-12, abs=1e-12 * m.M_ALPHA * m.SPEED * a)
    assert rot["exited"] == res["exited"]


def test_cli_writes_only_under_temporary_root(tmp_path):
    rc = m.main(["--root", str(tmp_path), "--quick"])
    out = tmp_path / "findings" / "t231_equilibrium.json"
    assert out.exists()
    assert [p.name for p in (tmp_path / "findings").iterdir()] == ["t231_equilibrium.json"]
    res = json.loads(out.read_text(encoding="utf-8"))
    for key in ("equilibrium", "topology", "distribution", "axis_orbits", "midplane_null_orbits", "sample_orbits"):
        assert res[key]["pass"], (key, res[key])
    assert res["all_pass"] and rc == 0
    assert res["parameters"]["quick"] is True
    assert res["wall_seconds"] < 60
