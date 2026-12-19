"""T-141 flux-matched shell model: analytic check, the chair's reproduction, cube-root law, convergence."""
import math
from pathlib import Path

import numpy as np
import pytest

from opentrap import fluxmatch as fm

ROOT = Path(__file__).resolve().parents[1]
MAP_A = ROOT / "findings" / "t139_model_a_map_local_sigma.json"
MARKS = [0.5, 0.333, 0.1, 0.01, 1e-3, 1e-4]


@pytest.fixture(scope="module")
def map_a():
    return fm.load_model_a(MAP_A)


def _chair_nodes(marks, nstep=400):
    """The chair's check records each mark at the first node of linspace(ln 0.8, ln min(marks), nstep + 1)
    at or past it (fluxmatch_check.py); the 0.333 mark lands a full step (0.022 in ln n) beyond 0.333."""
    grid = np.linspace(math.log(0.8), math.log(min(marks)), nstep + 1)
    out = {}
    for m in marks:
        k = int(np.argmax(np.exp(grid) <= m * (1 + 1e-9)))
        out[m] = float(np.exp(grid[k]))
    return out


def test_analytic_cd2_constant_u():
    """D = C d^2, constant u (rho_i), eta 0: x = 3 (rho_i/d_0) [1 - (n_s/n_1)^(1/3)], d_0 = (Gamma rho_i/(C n_1))^(1/3)."""
    C, rho, Gam = 100.0, 0.01, 4.5e19
    n1 = fm.N0 / 3.0
    for n_s_rel in (0.1, 1e-2, 1e-4):
        n_s = n1 * n_s_rel
        mids, widths, idx = fm.ln_nodes(math.log(n1), [math.log(n_s)], 40.0)
        n = np.exp(mids)

        def resid(d):
            return C * d ** 2 * n[:, None] * d / rho - Gam
        d, flags = fm.solve_drift(resid, n.shape)
        assert not flags["nonmono"].any() and not flags["noroot"].any()
        x = float((widths * rho / d).sum())
        d0 = (Gam * rho / (C * n1)) ** (1.0 / 3.0)
        x_exact = 3.0 * rho / d0 * (1.0 - n_s_rel ** (1.0 / 3.0))
        assert x == pytest.approx(x_exact, rel=0.01)


CHAIR = {  # (rule, f, k_fixed): thickness in rho_i0 at MARKS (fluxmatch_check.log, flat floor)
    ("mix", 1.0, 20.0): [6.2, 20.4, 62.9, 106.1, 125.4, 134.4],
    ("mix", 1.0, 40.0): [4.8, 14.8, 42.3, 69.6, 81.8, 87.4],
    ("mix", 1.0, None): [7.6, 22.0, 57.5, 96.0, 113.2, 121.2],
    ("stiff", 1.0, 20.0): [2.6, 5.9, 15.2, 27.2, 35.5, 41.4],
}


@pytest.mark.parametrize("key", list(CHAIR))
def test_reproduces_chair(map_a, key):
    rule = fm.Rule(key[0], key[1], key[2])
    nodes = _chair_nodes(MARKS)
    pts = [nodes[m] for m in MARKS]
    prof = fm.shell_profile(fm.ShellCase(map_a, rule, floor="flat"), pts, steps_per_efold=60.0)[0]
    got = [prof[p]["x_m"] / fm.RHO_I0 for p in pts]
    for g, want in zip(got, CHAIR[key]):
        assert g == pytest.approx(want, rel=0.02), (key, got)


@pytest.mark.parametrize("n_s", [0.01, 1e-3, 1e-4])
@pytest.mark.parametrize("k_fixed", [20.0, None])
def test_cube_root_law(map_a, n_s, k_fixed):
    rule = fm.Rule("mix", 1.0, k_fixed)
    base = fm.shell_profile(fm.ShellCase(map_a, rule), [n_s])[0][n_s]["x_below_m"]
    hot = fm.shell_profile(fm.ShellCase(map_a, rule, gamma_scale=10.0), [n_s])[0][n_s]["x_below_m"]
    assert 2.0 <= hot / base <= 2.3          # x goes as C^(1/3): more growth, shallower gradient, thicker


@pytest.mark.parametrize("rule", [fm.Rule("mix", 1.0, None), fm.Rule("stiff", 1.0, 20.0),
                                  fm.Rule("mix", 2.4, None, omega_s=0.01), fm.Rule("empirical")])
@pytest.mark.parametrize("eta,side", [(0.0, "n"), (1.0, "n"), (1.0, "p")])
def test_convergence(map_a, rule, eta, side):
    case = fm.ShellCase(map_a, rule, eta=eta, side=side)
    marks = [0.1, 0.01, 1e-4]
    p1 = fm.shell_profile(case, marks, steps_per_efold=40.0)[0]
    p2 = fm.shell_profile(case, marks, steps_per_efold=80.0)[0]
    for m in marks:
        assert p2[m]["x_m"] == pytest.approx(p1[m]["x_m"], rel=0.005)


def test_carried_flux_consistent(map_a):
    """The flux a 31.5 rho_i0 shell carries makes the profile exactly that thick; near the cube of the ratio."""
    case = fm.ShellCase(map_a, fm.Rule("mix", 1.0, None))
    n_s = 0.01
    x = fm.thickness(case, n_s)
    r = fm.carried_flux(case, [n_s])[n_s]["ratio"]
    x2 = fm.shell_profile(case, [n_s], flux_mult=[r])[0][n_s]["x_m"]
    assert x2 == pytest.approx(fm.SHELL_M, rel=2e-3)
    assert 0.3 < r / (x / fm.SHELL_M) ** 3 < 3.0


def test_map_interpolation_on_nodes(map_a):
    i, j = 2, 4
    g, k, ex, cl, src = map_a.evaluate(map_a.drifts[j], map_a.betas[i])
    assert float(g) == pytest.approx(math.exp(map_a.log_gamma[i, j]), rel=1e-12)
    assert not ex and not cl
    g2, _, ex2, _, _ = map_a.evaluate(map_a.drifts[0] / 2, map_a.betas[i])
    assert ex2
    slope = (map_a.log_gamma[i, 1] - map_a.log_gamma[i, 0]) / math.log(map_a.drifts[1] / map_a.drifts[0])
    assert math.log(float(g2)) == pytest.approx(map_a.log_gamma[i, 0] - slope * math.log(2.0), rel=1e-10)


def test_eta_zero_heat_form_is_particle_form(map_a):
    """eta 0: the heat-flux form reduces to Gamma_0 = (D_turb + D_floor) |dn/dx|."""
    case = fm.ShellCase(map_a, fm.Rule("mix", 1.0, None))
    n = np.array([0.3, 0.05, 0.002])
    d, _, st = fm.solve_cells(case, n, np.ones(3))
    D = fm.d_turb(case.rule, map_a, d, st)[0] + fm.d_floor("flat", st["beta"])
    flux = D * fm.N0 * n * d / st["rho"]
    assert np.allclose(flux, fm.GAMMA0, rtol=1e-6)


def test_extrapolation_never_rises_as_gradient_falls():
    """A row whose lowest-drift cell exceeds the next (e.g. a missed-growth bound at the edge) is held flat below
    the grid instead of growing without limit as d -> 0; a rising row keeps its power law."""
    lg = np.log(np.array([[0.03, 0.01, 0.02], [0.001, 0.01, 0.1]]))
    gm = fm.GrowthMap("t", np.array([1.0, 2.0]), np.array([0.05, 0.1, 0.2]), lg, np.full((2, 3), 30.0),
                      np.zeros((2, 3), dtype=np.int64))
    g, _, ex, _, _ = gm.evaluate(np.array([0.05, 0.005]), np.array([1.0, 1.0]))
    assert g[1] == pytest.approx(0.03, rel=1e-12) and ex[1]
    g2, _, _, _, _ = gm.evaluate(0.025, 2.0)
    slope = math.log(10.0) / math.log(2.0)              # row beta 2 rises tenfold per doubling of d
    assert float(g2) == pytest.approx(0.001 * (0.025 / 0.05) ** slope, rel=1e-10)
