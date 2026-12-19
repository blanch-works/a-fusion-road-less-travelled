import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))

import t275_closure as tc  # noqa: E402
import t280_reprice as tr  # noqa: E402

MESH = (112, 160, 5, 8)


def t249_row():
    row, = [r for r in json.loads(tr.T249.read_bytes())["rows"] if r["case"]["n_central_m3"] == tr.N]
    return row


def test_budget_reproduces_t275_closure():
    ref = tc.reference()
    pair = tc.pair_energy_over_t(tc.T_KEV)["total"]
    for mult in ((.8, .8), (.25, .23)):
        tau = [ref["tau"][0]*mult[0], ref["tau"][1]*mult[1]]
        for pump in ref["pumps"].values():
            for dep in (.7, .8944, 1.):
                for phi in (0., 1.):
                    mine = tr.budget(ref, pair, tau, [1+tc.PLUG]*2, pump, dep, phi)
                    theirs = tc.closure(ref, mult, pump, dep, phi, 1.5, pair)
                    assert abs(mine["margin_MW"]-theirs["margin"]/1e6) < 1e-9
                    assert abs(mine["x_e"]-theirs["x_e"]) < 1e-12
                    assert abs(mine["available_aux_MW"]-mine["margin_MW"]-40.) < 1e-12
            for phi in (0., 1.):
                z = tr.zero_deposition(ref, pair, tau, [1+tc.PLUG]*2, pump, phi)
                assert abs(z-tc.zero_deposition(ref, mult, pump, phi, 1.5, pair)["deposition"]) < 1e-9


def test_dm_dp_is_linear_slope():
    ref = tc.reference()
    pair = tc.pair_energy_over_t(tc.T_KEV)["total"]
    tau = list(ref["tau"])
    p = ref["pumps"]["nominal"]
    slope = tr.dm_dp(ref, pair, tau, [1+tc.PLUG]*2, p, .7, 1.)
    m0 = tr.budget(ref, pair, tau, [1+tc.PLUG]*2, p, .7, 1.)["margin_MW"]
    m1 = tr.budget(ref, pair, tau, [1+tc.PLUG]*2, p+1e-3, .7, 1.)["margin_MW"]
    assert slope < 0
    assert abs((m1-m0)/slope-1) < .05


def test_pump_rates_reproduce_t249():
    ref = tc.reference()
    p = tr.pump_rates(t249_row()["raw"])
    for k in ("nominal", "upper"):
        assert math.isclose(p[k], ref["pumps"][k], rel_tol=1e-12)


def test_compare_finds_differences():
    raw = t249_row()["raw"]
    assert tr.compare(raw, raw)[0] == 0.
    other = json.loads(json.dumps(raw))
    other["pops"]["D"]["P_pumped"] *= 1+1e-9
    worst, where = tr.compare(other, raw)
    assert 5e-10 < worst < 2e-9 and where == "/pops/D/P_pumped"
    other = json.loads(json.dumps(raw))
    other["pops"]["T"]["run_s"] = 99.
    assert tr.compare(other, raw)[0] == 0.


def test_sphere_exit_energy_and_flux_balance():
    du = MESH[2]/MESH[0]
    for x in (tc.PLUG, 5.25):
        r = tr.exit_energy("D", 1., 0., x, MESH)
        assert abs(r["outflow_over_lambda_population"]-1) < 1e-8
        assert r["min_flux"] > 0 and r["radial_flux_share"] == 1.
        assert abs(r["mean_exit_energy"]-x) < 2*math.sqrt(x)*du


def test_split_exit_energy_above_surface_minimum():
    du = MESH[2]/MESH[0]
    r = tr.exit_energy("T", 5., .3, tc.PLUG, MESH)
    assert abs(r["outflow_over_lambda_population"]-1) < 1e-8
    assert r["min_flux"] > 0
    # Lowest point of the separated surface: mu^2 = 1 - 1/5, u^2 = x/(1 - 0.3 + 0.3*0.8) = x/0.94.
    assert r["mean_exit_energy"] > tc.PLUG/.94-2*math.sqrt(tc.PLUG)*du


def test_replica_reproduces_t249_pumped_share():
    raw = t249_row()["raw"]
    case = tr.case_for("113")
    out = tr.replica("D", 0, case, raw["f_scat_equiv_used"], 6., .01)
    assert out["P_pumped"] == raw["pops"]["D"]["P_pumped"]
    assert out["max_rel_dW_rf_off"] <= 1e-12
    assert 1. < out["mean_W_over_T_pumped"] < 30. and out["mean_W_over_T_pumped_err"] > 0
