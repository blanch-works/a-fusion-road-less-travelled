"""T-145 box (opentrap.lhd_box2d): fast checks on the CPU device."""

from __future__ import annotations

import math

import numpy as np
import pytest
from scipy.special import ive, j0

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


def test_ring_average_matches_j0():
    for x in np.linspace(0.0, 12.0, 49):
        n = int(B.ring_points_needed(x, 0.01)[0])
        for psi in (0.0, 0.37, 1.1):
            for ph in (0.0, 0.5):
                got = B.ring_average_plane_wave(x, 1.0, n, psi=psi, phase0=ph)
                assert abs(got - j0(x)) <= 0.01, (x, n, psi, got, j0(x))
    # the specification's example: 8 points fail at argument 6, 12 to 16 pass
    assert max(abs(B.ring_average_plane_wave(6.0, 1.0, 8, psi=p) - j0(6.0)) for p in np.linspace(0, 1, 11)) > 0.05
    assert B.ring_points_needed(6.0, 0.01)[0] <= 16


def test_field_solve_single_mode():
    """Ions on a lattice with w = A cos(k y): phi_k S(k) = tau (A/2) / [k^2 lam^2 + 1 - Gamma0(k^2 rho_e^2)]."""
    B._ensure_warp_init()
    for tau, sc in ((1.0, True), (0.1, False)):
        cfg = _cfg(tau=tau, shape_correction=sc)
        m = B.load_markers(cfg)
        ng = 64                                  # 64 x 64 lattice of ions, 16 per cell
        gx, gy = np.meshgrid((np.arange(ng) + 0.5) * cfg.lx / ng, (np.arange(ng) + 0.5) * cfg.ly / ng)
        my, amp = 3, 1e-3
        k = 2 * math.pi * my / cfg.ly
        ions = np.zeros((5, ng * ng))
        ions[0], ions[1] = gx.ravel(), gy.ravel()
        ions[4] = amp * np.cos(k * ions[1])
        m["ions"] = ions
        cfg2 = B.BoxConfig(**{**cfg.to_dict(), "n_ion": ng * ng, "modes": None, "track_modes": (), "seed_mode": None})
        box = B._Device(cfg2, DEV, m)
        box.field_from(box.ionss, box.eles)
        phi = box.phi_hat.numpy()
        z = phi[my, 0, 0] + 1j * phi[my, 0, 1]
        dy = cfg.ly / cfg.ny
        s = np.sinc(k * dy / (2 * math.pi)) ** 2
        denom = k * k * cfg.lambda_de2 + 1.0 - ive(0, k * k * cfg.rho_e ** 2)
        want = tau * amp / 2 / denom
        got = z * (s if sc else 1.0 / s)
        assert abs(got.real - want) < 0.01 * want and abs(got.imag) < 0.01 * want
        # every other mode is empty and E_y = -d phi/dy = k phi0 sin(k y) on the grid
        mag = np.hypot(phi[..., 0], phi[..., 1])
        mag[my, 0] = mag[-my, 0] = 0.0
        assert mag.max() < 1e-6 * abs(z)
        ey = box.ey.numpy()
        yg = np.arange(cfg.ny) * dy
        np.testing.assert_allclose(ey[:, 0], 2 * k * z.real * np.sin(k * yg), atol=1e-3 * abs(2 * k * z))


def test_unperturbed_ion_returns_after_one_gyroperiod():
    B._ensure_warp_init()
    n_steps = 1900
    dt_lh = 2 * math.pi * math.sqrt(B.MASS_RATIO_D) / n_steps          # dt = 2 pi / n_steps exactly
    cfg = _cfg(dt_lh=dt_lh, n_ion=64, n_ele=64, linear=True, modes=())
    m = B.load_markers(cfg)
    m["ions"][0] = 0.3 * cfg.lx                     # keep orbits away from the periodic wrap
    m["ions"][1] = 0.4 * cfg.ly
    box = B._Device(cfg, DEV, m)
    start = box.ions0.numpy().copy()
    for _ in range(n_steps):
        box.step()
    end = box.ions0.numpy()
    assert np.max(np.abs(end[:4] - start[:4])) < 1e-9
    # and halfway round each ion sits on the far side of its guiding centre (X = x + v_y, Y = y - v_x)
    box2 = B._Device(cfg, DEV, m)
    for _ in range(n_steps // 2):
        box2.step()
    half = box2.ions0.numpy()
    gap = (half[0] + half[3]) - (start[0] + start[3])            # guiding centre unchanged, modulo the box
    gap -= cfg.lx * np.round(gap / cfg.lx)
    assert np.max(np.abs(gap)) < 1e-9
    np.testing.assert_allclose(half[2], -start[2], atol=1e-9)


def test_weights_constant_without_field():
    B._ensure_warp_init()
    cfg = _cfg(modes=(), beta=0.3, seed_noise=0.01, n_ion=512, n_ele=512)   # no mode kept: E = 0 everywhere
    m = B.load_markers(cfg)
    m["ele"][2] = 0.01 * np.random.default_rng(3).standard_normal(cfg.n_ele)
    box = B._Device(cfg, DEV, m)
    wi0, we0 = box.ions0.numpy()[4].copy(), box.ele0.numpy()[2].copy()
    x0 = box.ele0.numpy()[0].copy()
    for _ in range(50):
        box.step()
    assert np.array_equal(box.ions0.numpy()[4], wi0)
    assert np.array_equal(box.ele0.numpy()[2], we0)
    assert np.array_equal(box.ele0.numpy()[0], x0)            # no E x B drift along x without a field
    assert np.abs(box.ex.numpy()).max() == 0.0 and np.abs(box.ey.numpy()).max() == 0.0


def test_tiny_linear_run_grows_like_the_kernel_at_p1():
    """d = 0.6, beta = 0, sigma = 2, tau = 1, k rho_e = 0.65: kernel gamma = 2.705 Omega_i, omega in the
    E x B frame = 13.763 - 23.628 = -9.865 Omega_i (disp_lhd, magnetised ions, em=False)."""
    k = 0.65 * math.sqrt(B.MASS_RATIO_D)
    L = 2 * 2 * math.pi / k
    cfg = _cfg(lx=L, ly=L, nx=8, ny=8, n_ion=2048, n_ele=2048, t_end=1.6, linear=True, modes=((0, 2),),
               seed_mode=(0, 2), seed_amp=1e-4, diag_every=10, track_modes=((0, 2),))
    res = B.run_box(cfg, device=DEV)
    z = res.modes[(0, 2)]
    wr, g, _ = B.fit_mode(res.t, z, 0.6, 1.6)
    assert 0.85 * 2.705 < g < 1.15 * 2.705
    assert -1.1 * 9.865 < wr < -0.9 * 9.865


def test_zero_ky0_removes_the_ky0_field_and_nothing_else():
    """Flows removed (zero_ky0): the k_y = 0 row of the response is zero, every other entry is unchanged, and a
    short full-code noise run has no k_y = 0 field energy; with the switch off that energy is present."""
    k = 0.65 * math.sqrt(B.MASS_RATIO_D)
    L = 2 * 2 * math.pi / k
    base = dict(lx=L, ly=L, nx=8, ny=8, n_ion=4096, n_ele=4096, t_end=0.4, seed_noise=1e-3, diag_every=5)
    g_off = B.response_table(_cfg(**base))
    g_on = B.response_table(_cfg(**base, zero_ky0=True))
    assert np.all(g_on[0, :] == 0.0) and np.any(g_off[0, :] != 0.0)
    assert np.array_equal(g_on[1:, :], g_off[1:, :])
    off = B.run_box(_cfg(**base), device=DEV)
    on = B.run_box(_cfg(**base, zero_ky0=True), device=DEV)
    assert np.all(off.ky_spectrum[1:, 0] > 0.0)
    assert np.all(on.ky_spectrum[:, 0] == 0.0)
    assert np.all(on.ky_spectrum[1:, 1:].sum(axis=1) > 0.0)
