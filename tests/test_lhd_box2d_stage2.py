"""T-145 stage 2 (opentrap.lhd_box2d switches em, ion_grad_b, eta_e, eta_i, k_cut_abs): fast checks on the CPU."""

from __future__ import annotations

import math

import numpy as np
import pytest
from scipy.special import ive, jv

from opentrap import disp_lhd as L
from opentrap import lhd_box2d as B


@pytest.fixture(autouse=True)
def _tmp_home(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))


DEV = "cpu"


def _cfg(**kw):
    base = dict(d=0.6, lx=0.64, ly=0.64, nx=16, ny=16, n_ion=4096, n_ele=4096, t_end=0.1, tau=1.0, beta=0.0,
                sigma=2.0, diag_every=10)
    base.update(kw)
    return B.BoxConfig(**base)


def test_defaults_are_stage1():
    cfg = _cfg(beta=0.3)
    assert not cfg.stage2 and cfg.kappa_b == 0.15 and cfg.k_cut == _cfg(beta=0.3, k_cut_abs=None).k_cut
    assert _cfg(k_cut_abs=50.0).k_cut == 50.0 and not _cfg(k_cut_abs=50.0).stage2
    for kw in ({"em": True}, {"ion_grad_b": True}, {"eta_e": 1.0}, {"eta_i": 1.0}):
        assert _cfg(**kw).stage2
    c = _cfg(beta=0.3, tau=2.0, eta_e=1.0, eta_i=0.5)
    assert math.isclose(c.kappa_b, 0.15 + 0.2 * 0.5 + 0.1 * 0.25)
    # the kernel's eps_b_over_eps_n is -kappa_b
    p = L.LayerParams(drift=0.2, tau=2.0, beta_i=0.1, sigma=1.0, eta_e=1.0, eta_i=0.5)
    assert math.isclose(-p.eps_b_over_eps_n, c.kappa_b)


def test_k_cut_abs_sets_the_circular_cut():
    cfg = _cfg(lx=2.0, ly=2.0, nx=32, ny=32, k_cut_abs=30.0)
    g = B.response_table(cfg)
    kx, ky = B.wavenumbers(cfg)
    kk = np.hypot(*np.meshgrid(kx, ky))
    assert np.all(g[kk > 30.0 * (1 + 1e-12)] == 0.0)
    assert np.all(g[(kk > 0) & (kk <= 30.0)] != 0.0)


def test_em_tables_solve_both_rows_and_match_the_kernel_determinant():
    cfg = _cfg(lx=0.3, ly=0.37, beta=0.3, sigma=0.645, em=True)
    t = B.em_tables(cfg)
    kx, ky = B.wavenumbers(cfg)
    KX, KY = np.meshgrid(kx, ky)
    k2 = KX ** 2 + KY ** 2
    keep = B.response_table(cfg) != 0.0
    assert np.array_equal(keep, t["gn"] != 0.0)
    rng = np.random.default_rng(1)
    dn = rng.standard_normal(k2.shape) + 1j * rng.standard_normal(k2.shape)
    pe = rng.standard_normal(k2.shape) + 1j * rng.standard_normal(k2.shape)
    phi = t["gn"] * dn + t["gp"] * pe
    db = t["hn"] * dn + t["hp"] * pe
    dx, dy = cfg.lx / cfg.nx, cfg.ly / cfg.ny
    s2 = (np.sinc(KX * dx / (2 * math.pi)) ** 2 * np.sinc(KY * dy / (2 * math.pi)) ** 2) ** 2
    be = k2 * cfg.rho_e ** 2
    g0, g01 = ive(0, be), ive(0, be) - ive(1, be)
    row1 = (k2 * cfg.lambda_de2 + 1 - g0) * phi / cfg.tau + g01 * db - dn / s2
    row2 = -(cfg.beta_e / 2) * g01 * phi / cfg.tau + (1 + cfg.beta_e * g01) * db + (cfg.beta_e / 2) * pe / s2
    assert np.max(np.abs(row1[keep])) < 1e-10 * np.max(np.abs(dn / s2))
    assert np.max(np.abs(row2[keep])) < 1e-10 * np.max(np.abs(pe / s2))
    # frozen-marker determinant against the kernel's in the uniform limit: em Phi1 -> beta_e G01,
    # em Phi2^2 -> (beta_e/2) G01^2, Phi3 -> Gamma_0 (electron_phis with no drift: the Laguerre moments)
    p = L.LayerParams(drift=0.2, tau=cfg.tau, beta_i=cfg.beta_i, sigma=cfg.sigma, mass_ratio=cfg.mass_ratio)
    assert math.isclose(p.beta_e, cfg.beta_e)
    x, wt = L._GL[128]
    for my, mx in ((1, 0), (2, 3), (5, 1)):
        b = math.sqrt(2.0 * k2[my, mx]) * cfg.rho_e
        m1, m2, m3 = (float(np.sum(wt * g).real) for g in L._g_electron(b, x))
        em = 2.0 * p.beta_e / b ** 2
        det_kernel = (b * b / (2 * cfg.sigma) + 1.0 - m3) * (1.0 + em * m1) + em * m2 * m2
        assert math.isclose(det_kernel, t["det"][my, mx], rel_tol=1e-10)


def test_pbar_deposit_is_the_disc_average():
    """One electron, ring of 32 points: Pbar_k / Nbar_k = s (J_0 + J_2)(k rho) / J_0(k rho) = s [2 J_1/x]/J_0 at
    modes along and across the axes (checks the cos 2 th / sin 2 th recombination and its sign), to the
    cloud-in-cell aliasing of one marker."""
    B._ensure_warp_init()
    cfg = _cfg(n_ele=1, n_ion=64, nx=64, ny=64, em=True, beta=0.3, sigma=0.645)   # fine grid: CIC aliasing ~1e-4
    m = B.load_markers(cfg)
    s, r = 2.0, 0.031
    m["s"][:] = s
    m["radius"][:] = r
    m["nring"][:] = 32
    m["phase"][:] = 0.4
    m["ele"][:, 0] = (0.21, 0.33, 1e-3)
    m["ions"][4] = 0.0
    box = B._Device(cfg, DEV, m)
    box.field_from(box.ionss, box.eles)
    ne = box.ne_hat.numpy()
    pe = box.pe_hat.numpy()
    kx, ky = B.wavenumbers(cfg)
    for my, mx in ((0, 1), (1, 0), (1, 1), (-2, 1), (3, 2), (2, 0), (-1, 3)):
        k = math.hypot(kx[mx], ky[my % cfg.ny])
        zn = ne[my % cfg.ny, mx, 0] + 1j * ne[my % cfg.ny, mx, 1]
        zp = pe[my % cfg.ny, mx, 0] + 1j * pe[my % cfg.ny, mx, 1]
        want = s * (jv(0, k * r) + jv(2, k * r)) / jv(0, k * r)
        got = zp / zn
        # the J_2 term is 2 to 25 % of the answer at these k rho, so a sign or factor slip fails by far
        assert abs(got - want) < 1e-3 * abs(want), (my, mx, got, want)


def test_stage2_kernels_with_switches_off_reproduce_stage1():
    """The stage-2 kernels forced on with every switch neutral follow the stage-1 run to rounding."""
    k = 0.65 * math.sqrt(B.MASS_RATIO_D)
    Lb = 2 * 2 * math.pi / k
    base = dict(lx=Lb, ly=Lb, nx=8, ny=8, n_ion=2048, n_ele=2048, t_end=0.5, beta=0.3, sigma=0.645,
                seed_noise=1e-3, diag_every=5, track_modes=((0, 2),))
    a = B.run_box(_cfg(**base), device=DEV)
    b = B.run_box(_cfg(**base), device=DEV, stage2=True)
    assert b.extra.get("stage2_kernels") and not a.extra.get("stage2_kernels")
    for name in ("field_energy", "gamma_i", "gamma_e", "w2_i", "w2_e"):
        x, y = getattr(a, name), getattr(b, name)
        assert np.max(np.abs(x - y)) <= 1e-9 * np.max(np.abs(x)), name
    np.testing.assert_allclose(b.modes[(0, 2)], a.modes[(0, 2)], rtol=1e-9, atol=1e-9 * np.abs(a.modes[(0, 2)]).max())


def test_em_with_zero_beta_has_no_db_and_the_stage1_response():
    cfg = _cfg(beta=0.0, em=True)
    t = B.em_tables(cfg)
    g = B.response_table(cfg)
    np.testing.assert_allclose(t["gn"], g, rtol=1e-13, atol=0.0)
    assert np.all(t["gp"] == 0.0) and np.all(t["hn"] == 0.0) and np.all(t["hp"] == 0.0)


def test_ion_grad_b_drift_and_energy():
    """No field (no kept mode): every ion drifts along +y at d kappa_b v_perp^2/2 and keeps its speed; xi stays
    the distance from the guiding centre (bounded, not wrapped); without the switch there is no drift."""
    B._ensure_warp_init()
    n_per = 64
    dt = 2 * math.pi / n_per
    d, beta = 0.3, 0.3
    kw = dict(lx=40.0, ly=40.0, d=d, beta=beta, sigma=0.645, n_ion=256, n_ele=64, modes=(), linear=False,
              dt_lh=dt * math.sqrt(B.MASS_RATIO_D))
    n_gyro = 6
    for igb in (True, False):
        cfg = _cfg(ion_grad_b=igb, eta_i=0.0 if igb else 1.0, **kw)   # eta_i keeps the stage-2 path when igb off
        m = B.load_markers(cfg)
        m["ions"][0] = 10.0 + 0.0 * m["ions"][0]
        m["ions"][1] = 5.0
        box = B._Device(cfg, DEV, m)
        u0 = box.ions0.numpy().copy()
        for _ in range(n_gyro * n_per):
            box.step()
        u1 = box.ions0.numpy()
        v2_0 = u0[2] ** 2 + u0[3] ** 2
        v2_1 = u1[2] ** 2 + u1[3] ** 2
        assert np.max(np.abs(v2_1 - v2_0)) < 1e-5 * np.max(v2_0)          # RK4, 64 steps per turn
        T = n_gyro * n_per * dt
        vy_drift = ((u1[1] - u1[2]) - (u0[1] - u0[2])) / T     # guiding centre Y = y - v_x
        if igb:
            # xi is the distance from the current guiding centre: v_y + xi + eps xi^2/2 = 0 at the start and stays so
            eps = d * cfg.kappa_b
            assert np.max(np.abs(u0[3] + u0[5] + 0.5 * eps * u0[5] ** 2)) < 1e-12
            assert np.max(np.abs(u1[3] + u1[5] + 0.5 * eps * u1[5] ** 2)) < 1e-5
            want = d * cfg.kappa_b * v2_0 / 2.0
            assert abs(np.mean(vy_drift) / np.mean(want) - 1.0) < 0.03
            assert np.max(np.abs(vy_drift - want)) < 0.1 * np.max(want)
            assert np.max(np.abs(u1[5])) < 1.2 * np.sqrt(np.max(v2_0)) + 0.1
        else:
            assert np.max(np.abs(vy_drift)) < 1e-4


def test_kernel_orbit_diagnostic_mode():
    """ion_orbit='kernel': refused outside linear runs with ion_grad_b; with no field the orbit is the uniform-field
    circle plus the drift (eps/2) v^2 along y, exactly, and the speed is kept."""
    B._ensure_warp_init()
    with pytest.raises(ValueError):
        B.run_box(_cfg(ion_grad_b=True, beta=0.3, ion_orbit="kernel", n_ion=64, n_ele=64), device=DEV)
    with pytest.raises(ValueError):
        B.run_box(_cfg(linear=True, beta=0.3, eta_i=1.0, ion_orbit="kernel", n_ion=64, n_ele=64), device=DEV)
    n_per = 64
    dt = 2 * math.pi / n_per
    cfg = _cfg(lx=40.0, ly=40.0, d=0.3, beta=0.3, sigma=0.645, n_ion=256, n_ele=64, modes=(), linear=True,
               ion_grad_b=True, ion_orbit="kernel", dt_lh=dt * math.sqrt(B.MASS_RATIO_D))
    m = B.load_markers(cfg)
    m["ions"][0] = 10.0
    m["ions"][1] = 5.0
    box = B._Device(cfg, DEV, m)
    u0 = box.ions0.numpy().copy()
    n_gyro = 3
    for _ in range(n_gyro * n_per):
        box.step()
    u1 = box.ions0.numpy()
    eps = cfg.d * cfg.kappa_b
    v2 = u0[2] ** 2 + u0[3] ** 2
    T = n_gyro * n_per * dt
    np.testing.assert_allclose((u1[1] - u1[2]) - (u0[1] - u0[2]), 0.5 * eps * v2 * T, rtol=1e-4, atol=1e-6)
    assert np.max(np.abs(u1[2] ** 2 + u1[3] ** 2 - v2)) < 1e-5 * np.max(v2)


def test_electron_flux_split_db_part():
    """With em, the diagnostics keep the db part of the electron particle and energy fluxes; the rest (total minus
    db part) is the <E> flux the stage-1 diagnostic kernel gives on the same state; at beta 0 the db part is zero."""
    import warp as wp
    k = 0.65 * math.sqrt(B.MASS_RATIO_D)
    Lb = 2 * 2 * math.pi / k
    base = dict(lx=Lb, ly=Lb, nx=8, ny=8, n_ion=2048, n_ele=2048, t_end=0.5, sigma=0.645, seed_noise=1e-2,
                diag_every=5, em=True)
    res = B.run_box(_cfg(beta=0.3, **base), device=DEV)
    geb, qeb = res.extra["gamma_e_db"], res.extra["q_e_db"]
    assert len(geb) == len(res.t) == len(qeb) and np.all(np.isfinite(geb)) and np.any(geb != 0.0)
    res0 = B.run_box(_cfg(beta=0.0, **base), device=DEV)
    assert np.all(res0.extra["gamma_e_db"] == 0.0) and np.all(res0.extra["q_e_db"] == 0.0)
    B._ensure_warp_init()
    cfg = _cfg(beta=0.3, **base)
    box = B._Device(cfg, DEV, B.load_markers(cfg))
    for _ in range(20):
        box.step()
    sums, _, _ = box.diagnose()
    buf = wp.zeros((1, B._N_STRIPES, B._NDIAG), dtype=wp.float64, device=DEV)
    slot = wp.zeros(1, dtype=wp.int32, device=DEV)
    wp.launch(B._diag_electrons, dim=cfg.n_ele, inputs=[box.ele0, box.s, box.radius, box.nring, box.phase, box.ex,
                                                        box.ey, box.inv_dx, box.inv_dy, cfg.nx, cfg.ny,
                                                        B._N_STRIPES, buf, slot], device=DEV)
    s1 = buf.numpy()[0].sum(axis=0)
    assert sums[12] != 0.0 and abs(sums[12]) > 1e-6 * abs(sums[8])
    for tot, part, ref in ((8, 12, 8), (9, 13, 9)):
        assert abs((sums[tot] - sums[part]) - s1[ref]) <= 1e-9 * max(abs(sums[tot]), abs(s1[ref]))
