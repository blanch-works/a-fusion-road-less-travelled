"""T-335 screens: the elongation rule keeps peak pressure and volume fixed; the sizes reduce to T-237 at a = 1 m."""
import importlib
import math
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def t():
    sys.path.insert(0, str(ROOT/"scripts"))
    return importlib.import_module("t335_long_ellipse")


@pytest.mark.parametrize("E", [5, 10, 23, 27])
def test_fixed_pressure_and_volume(t, E):
    a, B = t.geometry(E)
    a5, B5 = t.geometry(5)
    assert math.isclose(t.hill.p_max(a, E*a, B), t.hill.p_max(a5, 5*a5, B5), rel_tol=1e-12)
    assert math.isclose(a*a*E*a, a5*a5*5*a5, rel_tol=1e-12)
    assert math.isclose(a5, 1.425) and math.isclose(B5, 3.5)


def test_sizes_match_t237_formulas(t):
    import json
    row = [r for r in json.loads((ROOT/"findings/t237_hill.json").read_text())["rows"] if r["B_T"] == 3.5][0]
    ne = [r for r in json.loads((ROOT/"findings/t236_composition.json").read_text())["rows"]
          if (r["B_T"], r["Zeff"], r["helium_per_electron"]) == (3.5, 1.2, .05)][0]["peak_ne_m3"]
    s = t.sizes(3.5, 1., 5., ne)
    for k in ("Sstar_over_E_mix", "I_phi_A", "ohmic_W", "flux_Wb"):
        assert math.isclose(s[k], row[k], rel_tol=1e-12), k


def test_exterior_sphere_limit(t):
    assert t.sphere_limit()["passed"]


def test_exterior_gates_E23(t):
    a, B = t.geometry(23)
    ex = t.exterior(a, 23*a, B)
    assert t.exterior_gates(ex)["passed"]


def test_q_series_matches_closed_form(t):
    for l in (1, 3):
        for x in (2.0001, 2.5):
            q, dq = t._q(l, x)
            L = math.log((x + 1)/(x - 1))
            if l == 1:
                qc, dqc = x*L/2 - 1, L/2 - x/(x*x - 1)
            else:
                p, dp = t._p(3, x)
                qc, dqc = p*L/2 - 2.5*x*x + 2/3, dp*L/2 - p/(x*x - 1) - 5*x
            assert abs(q - qc) <= 1e-12*abs(qc) and abs(dq - dqc) <= 1e-11*abs(dqc)


def test_loop_field_on_axis_and_divergence(t):
    import numpy as np
    R, zc = 1.3, .4
    for z in (-1., .4, 2.):
        br, bz = t.loop_field(R, zc, 1e-9, z)
        assert math.isclose(float(bz), t.MU0*R*R/(2*(R*R + (z - zc)**2)**1.5), rel_tol=1e-9) and abs(br) < 1e-12
    r, z, h = .7, 1.1, 1e-4
    f = lambda rr, zz: t.loop_field(R, zc, rr, zz)
    d = ((r + h)*f(r + h, z)[0] - (r - h)*f(r - h, z)[0])/(2*h*r) + (f(r, z + h)[1] - f(r, z - h)[1])/(2*h)
    c = (f(r, z + h)[0] - f(r, z - h)[0])/(2*h) - (f(r + h, z)[1] - f(r - h, z)[1])/(2*h)
    scale = abs(f(r, z)[1])/R
    assert abs(d) < 1e-6*scale and abs(c) < 1e-6*scale
