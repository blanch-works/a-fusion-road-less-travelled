"""Analytic stock and charge controls, plus the saved-cycle gate when the local units are present."""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t381_purge_stock_check as t  # noqa: E402


def test_stock_moves_jump_once():
    # Pre-open energy 10. Remove 2, then reheat from 8 to 11 and cool to 10.
    rec = np.array([[0., 1., 11.], [1., 2., 10.]])
    g = np.array([0., .25, 1., 2.])
    delta = t.stock(rec, 2, 10., 2., np.array([1., 0., 0.]), g)
    assert delta == pytest.approx([-1.25, 2.25, -1.])
    assert delta.sum() == pytest.approx(0.)
    # The jump cancels its matching exit energy. Clipping afterwards still costs 3.
    assert np.maximum(0., delta+[2., 0., 0.]).sum() == pytest.approx(3.)


def test_rate_with_source_and_initial_jump():
    op, q, k, initial = .055, .006, 12., .02
    end = q/k+(initial-q/k)*np.exp(-k*op)
    lost = initial+q*op-end
    he = np.array([[0., op, lost-.001, 0., 0., end, 0., q*op]])
    unit = dict(recs=dict(D=np.array([[0., op, .25]]), T=np.array([[0., op, .35]]), He=he),
                lumps=dict(D=(.01, 0.), T=(.03, 0.), He=(.001, 0.)))
    got = t.opening(unit, "A2", 20000., q)
    assert got["mean_fuel_kA"] == pytest.approx(.32*20/op)
    assert got["he_start"] == pytest.approx(initial)
    assert got["ratio"] == pytest.approx(2.5)


def test_decision_keeps_unresolved_separate():
    high = t.P.three_mesh(1029., 1039., 1043., 1042.1)
    assert t.decide(high, True) == "yes"
    assert t.decide(high, False) == "unresolved"
    assert t.decide(t.P.three_mesh(1010., 1020., 1025., 1042.1), True) == "no"
    assert t.decide(t.P.three_mesh(1030., 1038., 1041., 1042.1), True) == "unresolved"


@pytest.mark.parametrize("case,mesh", t.CASES)
def test_saved_cycle(case, mesh):
    key = t.P.unit_key(case, "ramp", mesh, t.P.NLEV)
    if not (t.P.UNITS/(key+".npz")).exists():
        pytest.skip("requires local T-377 cycle records")
    f = t.P.filed()
    u = t.P.load(key)
    result = t.legacy(f, u, case, mesh, json.loads(t.P.OUT.read_bytes()))
    assert result["error_MW"] < .001
    check = t.examine(f, u, case)
    failed = {k for k, value in check["checks"].items() if value >= t.TOLS[k]}
    # The A2 tail sensitivity triggers the mandatory stock stop. Its requested count controls survive.
    assert failed == ({"initial_MW"} if case == "A2" else set())
    assert check["fuel_allowed"] == (case == "C3")
    if case == "A2":
        assert check["opening"]["mean_fuel_kA"] == pytest.approx(117.52674, abs=.0001)
    trials = check["trials_no_stress"]
    for x in trials:
        ch = x["charge"]
        assert abs(ch["integral"]-ch["adjusted_fuel"]-ch["plug"]+2*ch["he_drift"]
                   -2*f["m"]["a"]*t.P.CASES[case]["period"]) < 1e-10
        assert abs(x["electron_cycle_MJ"]-x["electron_expected_MJ"]) < 1e-6
        if check["fuel_allowed"]:
            assert x["MW"]["fuel"]-x["MW"]["original"] == pytest.approx(
                x["fuel_open_refill_paid_MW"]+x["fuel_closed_paid_MW"], abs=1e-8)
        else:
            assert "fuel" not in x["MW"] and "both_diagnostic" not in x["MW"]
    assert trials[0]["legacy_grid_no_stress_MW"] != pytest.approx(trials[4]["legacy_grid_no_stress_MW"])
    assert trials[1]["charge"]["plug"] == pytest.approx(
        t.P.CASES[case]["ends"]*f["dU"]*1e6/(403e3*f["eN"]))
