"""T-342 0-D EXTRAP ruler (run through the Rule W launcher)."""
import importlib
import math
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def t():
    sys.path.insert(0, str(ROOT/"scripts"))
    return importlib.import_module("t342_extrap_window")


def test_gates(t):
    g = t.gates()
    assert g["passed"], g


def test_energy_is_3NkT_both_profiles(t):
    for prof in ("flat", "bennett"):
        p = t.point(3e6, 15., .05, prof, 3.)
        assert math.isclose(p["W_J_per_m"], 3*p["N_per_m"]*15.*t.KEV, rel_tol=1e-9)


def test_drift_speed_independent_of_radius(t):
    a, b = t.point(2e6, 10., .01, "flat", 2.), t.point(2e6, 10., .3, "flat", 2.)
    assert math.isclose(a["v_d_m_s"], b["v_d_m_s"], rel_tol=1e-12)
    assert math.isclose(a["a_over_rho_i"], b["a_over_rho_i"], rel_tol=1e-12)


def test_fusion_power_scales_as_inverse_area(t):
    a, b = t.point(2e6, 10., .01, "flat", 2.), t.point(2e6, 10., .02, "flat", 2.)
    assert math.isclose(a["P_fus_W_per_m"]/b["P_fus_W_per_m"], 4., rel_tol=1e-12)
    c = t.point(2e6, 10., .01, "bennett", 2.)
    assert math.isclose(c["P_fus_W_per_m"]/a["P_fus_W_per_m"], 1/3, rel_tol=1e-12)


def test_alpha_half_current_flat_b2_analytic(t):
    # flat, b = 2a: mean over s of min(1, X/2), X = k (1 - s + 2 ln 2); below saturation the mean is k (1/2 + 2 ln 2)/2
    p_over_q = math.sqrt(2*t.M_A*t.E_A)/t.Q_A
    k = .5*2/(.5 + 2*math.log(2))
    I = k*p_over_q*4*math.pi/t.MU0
    assert math.isclose(t.alpha_confined(I, 2., "flat"), .5, rel_tol=1e-9)
