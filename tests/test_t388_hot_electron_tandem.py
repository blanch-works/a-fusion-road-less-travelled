"""T-388 hot-electron tandem. Run this file through the CPU launcher."""
import json
import math
from pathlib import Path
import sys
from time import process_time

import numpy as np
import pytest
from scipy.special import gammainc

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t388_hot_electron_tandem as t  # noqa: E402


@pytest.fixture(scope="module")
def report():
    return t.run()


def test_frozen_rule():
    assert t.score(0., 1.) == "M"
    assert t.score(.5, 2.) == "D"
    assert t.score(1.99, 8.) == "miss under 2"
    assert t.score(2., 8.) == "O"
    with pytest.raises(ValueError):
        t.score(math.nan, 2.)


def test_bad_control_stops_before_score(monkeypatch):
    monkeypatch.setattr(t.plug, "ion_both_closed", lambda: .0212036377)
    monkeypatch.setattr(t, "charge", lambda *args: pytest.fail("scored past failed control"))
    with pytest.raises(ValueError, match="T-284 both"):
        t.run()


def test_charge_limits_and_cone():
    for H in (1., 1.1, 5., 10.):
        expected = gammainc(1.5, 5.)*(1-math.sqrt(1-1/H))
        assert t.density(0., H) == pytest.approx(expected, rel=1e-10)
        assert t.density(0., H) > t.density(1., H) > t.density(8., H)
        out, back = (t.velocity_moments(2., H, s) for s in (1, -1))
        assert out[0]+back[0] == pytest.approx(t.density(2., H))
        assert out[1] == pytest.approx(-back[1])
        assert H*out[1] == pytest.approx((1-6*math.exp(-5))/(2*math.sqrt(math.pi)))


@pytest.mark.parametrize("k", [10, 100])
def test_inverse_charge_and_exchange(report, k):
    row = report["results"][str(k)]
    c = row["charge"]
    assert c["filtered"] == "D"
    for case in c["rows"]:
        assert case["C"]*case["f_star"] == pytest.approx(1/k)
        for target in (1, 2):
            root = case[f"H{target}_star"]
            if root is None:
                assert case["B"] < target
            else:
                assert k*t.density(case["d"], root["H"]) == pytest.approx(target)
                assert root["inside"] == (case["H10_B"] <= target)
    heat = row["heating"]
    assert heat["status"] == "D"
    assert heat["rows"][-1]["A_star"] == 0.
    for case in heat["rows"]:
        assert heat["C"]*case["A_star"] == pytest.approx((1-case["b"])/30)
    assert report["controls"]["heating"]["sv_m3_s"] == pytest.approx(4.33e-22, abs=5e-25)


def test_sphere_constant_hazard_and_source():
    sphere = t.Sphere(512, math.sqrt(10.))
    clock = t.clock(.028723)
    a5 = 4.62
    assert t.crossover(sphere, clock, a5, 0.) == 0.
    assert sphere.solve(0., clock)["tau_s"] == pytest.approx(t.reference(math.sqrt(10.))*clock, rel=.001)
    for h in (.5, 1.):
        r = t.crossover(sphere, clock, a5, h)
        assert 0 < r < h/a5
        sol = sphere.solve(r, clock)
        assert sol["tau_s"]*h == pytest.approx(a5)
        assert sol["axial"]+r*sol["tau_s"] == pytest.approx(1.)
        assert sphere.solve(r*1.01, clock)["tau_s"] < a5/h
    sphere.src.fill(0.)
    with pytest.raises(ValueError, match="particle flux"):
        sphere.solve(0., clock)


def test_fuel_and_ash_balance(report):
    ash = report["results"]["10"]["ash"]
    assert ash == report["results"]["100"]["ash"]
    assert ash["axial_full"] == "O" and ash["variable_arrival_and_removal"] == "D"
    assert np.all(np.diff([x["r_star_s_inv"] for x in ash["boundary"]]) >= 0)
    for grid in ash["grids"]:
        assert grid["h_star"]*grid["ash_per_fuel"] == pytest.approx(.05)
        assert grid["B"]*grid["h_star"] == pytest.approx(1.)
    cost = ash["cost"]
    assert cost["feed_s_GW"]-cost["exhaust_s_GW"] == pytest.approx(2e9/t.EF)
    assert cost["with_burn_MW_GW"] == pytest.approx(cost["feed_s_GW"]*3*t.T/1e6)
    assert t.fuel_cost(0., ash["S_over_N_s_inv"])["heat_MW_GW"] == 0.
    for budget in cost["allowances"]:
        assert budget["selectivity"] == pytest.approx(cost["heat_MW_GW"]/budget["allowance_MW_GW"])


def test_deposit(report):
    saved = json.loads(t.OUT.read_text(encoding="utf-8"))
    for k, result in report["results"].items():
        old = saved["results"][k]
        assert result["charge"]["filled"] == old["charge"]["filled"]
        for row, archived in zip(result["charge"]["rows"], old["charge"]["rows"], strict=True):
            assert row["f_star"] == pytest.approx(archived["f_star"])
        assert result["heating"]["C"] == pytest.approx(old["heating"]["C"])
        for key in ("h_star", "r_star_s_inv"):
            assert result["ash"]["grids"][-1][key] == pytest.approx(old["ash"]["grids"][-1][key])


def teardown_module():
    print("pytest CPU seconds through teardown", process_time())
