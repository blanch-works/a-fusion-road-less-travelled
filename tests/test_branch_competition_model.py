"""The three-wave model of S6a (``scripts/model_stage3a_branch_competition.py``): bookkeeping and end states."""
from __future__ import annotations

import importlib.util
import json
import math
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]
P_ALPHA = 1.72e7
CE = {"n3": 7.2e-6, "n5": 1.3e-6, "n13": 1.5e-11}
CI5 = 2.18e-15
B13 = [(1e6, 3.8e4), (1.5e6, 4.8e5), (2e6, 6.0e6), (3e6, 1.4e8)]
B3 = [(3e5, 6.4), (1e6, 121.0), (2e6, 8.6e6)]
CROSS = (8.45e-16, 0.231)


@pytest.fixture(scope="module")
def model():
    spec = importlib.util.spec_from_file_location("branch_model", REPO / "scripts" / "model_stage3a_branch_competition.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def paths(model):
    return model.build_paths("flat_secondary", True, 8, 8, 60)


def test_the_beat_conserves_energy_and_splits_by_frequency(model, paths):
    E = np.array([3e5, 1.5e5, 6e5])
    b = model.balance(paths, P_ALPHA, CE, CI5, B13, B3, E, CROSS, ion3=2e-5)
    boron, to_n3 = b["ions"]["boron_at_the_beat"], b["beat_to_n3"]
    assert boron == pytest.approx(CROSS[0] * E[0] ** 2 * E[2] ** 2)
    assert to_n3 / (boron + to_n3) == pytest.approx(CROSS[1])            # what n13 gives up: r to n3, 1 - r to boron
    # all the power the waves receive from the alphas ends in electrons or ions: the transfer between waves cancels
    assert b["supply"].sum() - to_n3 == pytest.approx(b["S_all"][:3].sum() * P_ALPHA)
    assert b["demand"].sum() - to_n3 == pytest.approx(b["electrons"].sum() + sum(b["ions"].values()))
    no_beat = model.balance(paths, P_ALPHA, CE, CI5, B13, B3, E, None)
    assert no_beat["beat_to_n3"] == 0.0 and no_beat["ions"]["boron_at_the_beat"] == 0.0


def test_eigenmode_electron_damping_with_magnetic_energy_matches_the_gate_value(model):
    """The eigenmode rates are per unit of electric plus magnetic energy; with the factor put back the n5 value
    is the gate value (which was derived separately).  This is the regression test of the Council 7 correction."""
    ce = model.electron_coefficients(REPO / "findings" / "stage3a_axial_modes.json")
    b5 = json.loads((REPO / "findings" / "stage3a_testparticle_reading.json").read_text(encoding="utf-8"))["cases"]["B5-L10"]
    gate = b5["c_e_W_m2"] / b5["E0_sat_V_m"] ** 2
    assert ce["n5"]["cutoff_c"] == pytest.approx(gate, rel=0.05)
    for n, lo, hi in (("n3", 2.0, 2.3), ("n5", 2.1, 2.4), ("n13", 1.3, 1.5)):
        assert lo < ce[n]["magnetic_factor"] < hi
        assert ce[n]["magnetic_factor_weighted_with_the_electron_rate"] > ce[n]["magnetic_factor"]


def test_n3_removes_n13_and_an_ion_sink_brings_it_back(model, paths):
    r = model.outcome(paths, P_ALPHA, CE, CI5, B13, B3, CROSS)
    assert r["state"] == "n3+n5" and r["states_reached_from_noise"] == ["n3+n5"] and r["converged"]
    assert not r["all_three"]["converged"]
    assert r["without_n13"]["n13_supply_over_demand_at_small_amplitude"] < 1.0      # n13 cannot return
    assert r["without_n3"]["n3_supply_over_demand_at_small_amplitude"] > 1.0        # n3 always invades
    assert r["electron_share_of_channelled"] > 0.7 and r["merit"] < -3.0
    assert r["balance_residual"] < 1e-6
    # an ion sink of ten times the electron damping: all three coexist, the root finder and the time evolution agree
    s = model.outcome(paths, P_ALPHA, CE, CI5, B13, B3, CROSS, ion3=10.0 * CE["n3"])
    assert s["state"] == "n3+n5+n13" and s["all_three"]["converged"] and s["all_three"]["stability"]["stable"]
    for k in model.ORDER:
        assert s["E_V_per_m"][k] == pytest.approx(s["all_three"]["E_V_per_m"][k], rel=1e-4)
    assert s["merit"] > 0.3 and s["largest_log_distance_between_runs"] < 1e-4
    assert math.isclose(s["merit"] - s["merit_if_the_ion_sink_given_to_n3_is_worth_nothing"],
                        model.W_BORON * s["ions_W_m2"]["ion_sink_given_to_n3"] / (s["channelled_fraction"] * P_ALPHA), rel_tol=1e-9)


def test_without_the_beat_the_coupled_solver_reproduces_the_fixed_point_iteration(model, paths):
    a = model.solve(paths, P_ALPHA, CE, CI5, B13, boron3=B3)
    b = model.solve_coupled(paths, P_ALPHA, CE, CI5, B13, B3, (0.0, 0.0))
    assert a["converged"] and b["converged"] and b["distinct_roots"] == 1
    for k in model.ORDER:
        assert b["E_V_per_m"][k] == pytest.approx(a["E_V_per_m"][k], rel=1e-5)


def test_a_sink_of_n3_that_depends_on_the_amplitude_enters_with_its_value_there(model, paths):
    E = np.array([3e5, 1.5e5, 6e5])
    a = model.balance(paths, P_ALPHA, CE, CI5, B13, B3, E, CROSS, ion3=2e-5)
    b = model.balance(paths, P_ALPHA, CE, CI5, B13, B3, E, CROSS, ion3=lambda E3: 2e-5 * (E3 / 3e5) ** 2)
    assert np.allclose(a["demand"], b["demand"], rtol=1e-12)
    c = model.balance(paths, P_ALPHA, CE, CI5, B13, B3, E, CROSS, ion3=lambda E3: 2e-5 / (1.0 + (E3 / 1e5) ** 2))
    assert c["ions"]["ion_sink_given_to_n3"] == pytest.approx(2e-6 * 9e10)
    assert c["ions"]["ion_sink_given_to_n5"] == 0.0 and c["ions"]["ion_sink_given_to_n13"] == 0.0
    s1 = model.solve(paths, P_ALPHA, CE, CI5, B13, boron3=B3, ion3=10.0 * CE["n3"])
    s2 = model.solve(paths, P_ALPHA, CE, CI5, B13, boron3=B3, ion3=lambda E3: 10.0 * CE["n3"])
    for k in ("n3", "n5", "n13"):
        assert s2["E_V_per_m"][k] == pytest.approx(s1["E_V_per_m"][k], rel=1e-9)

