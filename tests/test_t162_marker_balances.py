"""T-162. Manufactured single-mode work and orbit balances for the nonlinear box."""
import numpy as np
import pytest
from scipy.special import ive

from opentrap import lhd_box2d as B


@pytest.fixture(autouse=True)
def _isolated(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    B._ensure_warp_init()


def config(d, dt_lh, single):
    return B.BoxConfig(d=d, lx=0.5, ly=0.5, nx=16, ny=16, n_ion=512, n_ele=512,
                       tau=1.0, beta=0.3, sigma=0.645, t_end=0.1, em=True,
                       ion_grad_b=True, grid_fp32=single, dt_lh=dt_lh, modes=((0, 2),),
                       seed_mode=(0, 2), seed_amp=0.002)


@pytest.mark.parametrize("single", [False, True])
@pytest.mark.parametrize("odd", [0.005, -0.005])
def test_zero_gradient_current(single, odd):
    """Opposite velocities at each grid node. Fixed charge wave, reversible current."""
    cfg = config(0., 0.0001, single)
    m = B.load_markers(cfg)
    u = m["ions"]
    j, i = np.indices((cfg.ny, cfg.nx))
    u[0] = np.repeat(i.ravel(), 2) * cfg.lx/cfg.nx
    u[1] = np.repeat(j.ravel(), 2) * cfg.ly/cfg.ny
    u[2] = 0
    u[3] = np.tile([1., -1.], cfg.nx*cfg.ny)
    u[5] = -u[3]
    k = 4*np.pi/cfg.ly
    amp = .01
    u[4] = amp*np.cos(k*u[1]) + odd*u[3]*np.sin(k*u[1])
    # At nodes CIC deposition and sampling are exact. The solver keeps its S^-2.
    b = (k*cfg.rho_e)**2
    g = ive(0, b) - ive(1, b)
    denom = k*k*cfg.lambda_de2 + 1 - ive(0, b) + g*g/(2/cfg.beta_e + 2*g)
    e_amp = k*amp*cfg.tau/(denom*np.sinc(2/cfg.ny)**4)
    expected = odd * e_amp / 2
    box = B._Device(cfg, "cpu", m)
    sums, _, _ = box.diagnose()
    ey = box.ey.numpy()[np.repeat(j.ravel(), 2), np.repeat(i.ravel(), 2)]
    work = float(np.mean(u[4]*u[3]*ey))
    assert abs(sums[2]/cfg.n_ion) < 1e-9
    assert work == pytest.approx(expected, rel=2e-6)
    box.step()
    end, _, _ = box.diagnose()
    ratio = (end[4]-sums[4]) / (cfg.dt*cfg.n_ion*work)
    print("grid32", single, "work", work, "slot4_rate/work", ratio)
    assert ratio == pytest.approx(.5, rel=.01)


def orbit_error(dt_lh, steps, single):
    cfg = config(.2, dt_lh, single)
    m = B.load_markers(cfg)
    m["ions"][0, 0], m["ions"][2, 0] = cfg.lx-1e-5, 1.0
    box = B._Device(cfg, "cpu", m)
    u0, e0 = box.ions0.numpy().copy(), box.ele0.numpy().copy()
    dx, dX = np.zeros(cfg.n_ion), np.zeros(cfg.n_ele)
    x, X = u0[0], e0[0]
    crossed = False
    for _ in range(steps):
        box.step()
        u, e = box.ions0.numpy(), box.ele0.numpy()
        crossed |= bool(np.any(abs(u[0]-x) > cfg.lx/2))
        dx += (u[0]-x+cfg.lx/2) % cfg.lx - cfg.lx/2
        dX += (e[0]-X+cfg.lx/2) % cfg.lx - cfg.lx/2
        x, X = u[0].copy(), e[0].copy()
    assert crossed and np.max(abs(dX)) > 1e-6
    dk = .5*np.sum(u[2:4]**2-u0[2:4]**2, axis=0)
    ri = np.log1p(-u0[4])-np.log1p(-u[4])-cfg.d*(dx-u[5]+u0[5])-dk
    re = np.log1p(-e0[2])-np.log1p(-e[2])-cfg.d*(1+m["s"]*cfg.kappa_b)*dX
    return np.array([np.max(abs(ri)), np.max(abs(re))])


@pytest.mark.parametrize("single", [False, True])
def test_unwrapped_orbit_balances(single):
    coarse = orbit_error(.2, 12, single)
    fine = orbit_error(.1, 24, single)
    print("grid32", single, "orbit max coarse", coarse, "fine", fine)
    assert np.all(fine < 1e-6)
    assert np.all(fine <= np.maximum(coarse, 1e-12))
