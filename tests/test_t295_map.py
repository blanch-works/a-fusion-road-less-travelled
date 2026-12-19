"""T-295 voltage-field map: pure checks (no solves)."""
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t295_map as t5  # noqa: E402

tb2, tb, t82 = t5.tb2, t5.tb, t5.t82


@pytest.fixture(scope="module")
def c():
    return tb.constants()


def test_field_ratios():
    assert t5.ratios(5.)["R_p"] == .83 and t5.ratios(5.)["R_T"] == 5.
    assert t5.ratios(4.)["R_p"] == 1.0375 and t5.ratios(4.)["R_T"] == 6.25
    assert t5.ratios(2.5)["R_p"] == 1.66 and t5.ratios(2.5)["R_T"] == 10.
    assert t5.ratios(3.)["R_p"] == 1.383333333          # 10 significant figures, as T-290


def test_keys_and_reuse():
    life = t5.life_keys()
    assert len(life) == 4*4*3*2 and len(set(life)) == len(life)
    reused = [k for k in life if t5.reused(k) is not None]
    assert len(reused) == 22
    assert len([k for k in t5.keys() if t5.reused(k) is None]) == 3+74
    assert t5.reused("life/map/B5/x5.25/design_D") == ("t280", "fv/x5.2500_Rp0.83/design_D")
    assert t5.reused("life/third/B5/x5.25/design_D") is None
    assert t5.reused("life/eig/B5/x7/design_T") is None
    assert t5.reused("life/third/B3/x6/design_T") == ("t290", "life/third/B3/design_T")


def test_reused_map_points_match():
    for k in t5.life_keys():
        if k.startswith("life/map/") and t5.reused(k) is not None:
            assert t5.get(k)["values"]["point"] == t5.point(*t5._bx(k))


def test_pump_inputs():
    t282 = json.loads(t82.OUT.read_bytes())["fixed_point"]
    assert t5.pump_for(6., 5.)["value"] == t282["180"]["p"]["value"]
    assert t5.pump_for(4.5, 2.5)["value"] == pytest.approx(t282["113"]["p"]["value"]/2, rel=1e-15)
    r = {x: t5.pump_for(x, 5.)["ratio_to_113kV"] for x in t5.XS}
    assert r[4.5] == 1. and r[5.25] == pytest.approx(1.0273, abs=1e-4) and r[6.] == pytest.approx(1.0267, abs=1e-4)
    assert r[7.] == pytest.approx(1.0236*1.0267, abs=2e-4)


def test_alpha_inputs():
    for B0 in (5., 4., 3.):
        a, b = t5.alpha_for(6., B0), tb2.alpha_inputs(B0)
        assert a["f_g"] == b["f_g"] and a["P_H"] == b["P_H"]
    assert t5.alpha_for(6., 2.5)["f_g"] == tb2.alpha_inputs(3.)["f_g"]
    m = json.loads(t5.T276.read_bytes())["masks"]
    d = m["x6_Rp0.83"]["selected"]["f_g"]["value"]-m["x5.25_Rp0.83"]["selected"]["f_g"]["value"]
    assert t5.alpha_for(5.25, 4.)["f_g"] == pytest.approx(tb2.alpha_inputs(4.)["f_g"]-d, abs=1e-15)
    assert t5.alpha_for(4.5, 4.)["f_g"] < t5.alpha_for(5.25, 4.)["f_g"] < t5.alpha_for(6., 4.)["f_g"]


def test_threshold_interpolation():
    xs = t5.XS
    r = t5.threshold(xs, [0., 50., 150., 300.], 100.)
    assert r["status"] == "interpolated" and r["kV"] == pytest.approx(30*(5.25+.5*.75))
    assert r["bracket_kV"] == [157.5, 180.] and 157.5 < r["pchip_kV"] < 180.
    assert t5.threshold(xs, [120., 150., 160., 170.], 100.)["status"] == "at_or_below_grid_floor"
    top = t5.threshold(xs, [-50., -20., 10., 40.], 100.)
    assert top["status"] == "above_grid_top" and top["margin_at_top_MW"] == 40.
    assert t5.threshold(xs, [90., 80., 120., 130.], 100.)["kV"] == pytest.approx(30*(5.25+.75/2))


def stand_in_life():
    """T-290's stored lifetimes at every voltage (2.5 T borrows 3 T's), only to exercise the arithmetic."""
    t290 = json.loads((t5.ROOT/"findings/t290_budget.json").read_bytes())["lifetimes"]
    return {f"B{B0:g}/x{x:g}/{s}": dict(t290[f"B{3 if B0 == 2.5 else B0:g}/{s}"], two_mesh=1.)
            for B0 in t5.FIELDS for x in t5.XS for s in ("D", "T")}


def test_x6_reproduces_t290(c):
    ec = tb2.electron_corrections()
    rws = t5.rows(c, stand_in_life())
    table = {k: dict(cases=t5.cases(c, r, ec)) for k, r in rws.items()}
    reg = t5.regress_t290(table)
    assert reg["cases"] == 18 and reg["worst_MW"] <= 1e-6
    assert all(abs(v["alpha_chi_shift_MW"]) == 0. for v in table["B4/x6"]["cases"].values())


def test_lever_rows(c):
    rws = t5.rows(c, stand_in_life())
    lev = json.loads(tb2.T283.read_bytes())["levers"]
    a, b = rws["B3/x5.25"], rws["B3/x5.25/L4.5"]
    assert b["p"] == pytest.approx(a["p"]*lev["L4.5"]["ratio_to_base"]["value"], rel=1e-15)
    assert b["e_pump"]/a["e_pump"] == pytest.approx(lev["L4.5"]["pumped_energy_over_T"]["value"]
                                                    / lev["base"]["pumped_energy_over_T"]["value"], rel=1e-15)


def test_fourth_plan():
    th3 = {"B3/coin/he45/100": dict(kV=150., bracket_kV=[135., 157.5]),
           "B3/none/he45/100": dict(kV=140., bracket_kV=[135., 157.5]),
           "B4/rp0.3/he45/100": dict(kV=170., bracket_kV=[157.5, 180.]),
           "B5/rp0.3/he45/100": dict(kV=None, bound_kV=210.)}
    th2 = {"B3/coin/he45/100": dict(kV=153., bracket_kV=[135., 157.5]),
           "B3/none/he45/100": dict(kV=160., bracket_kV=[135., 157.5]),
           "B4/rp0.3/he45/100": dict(kV=180.5, bracket_kV=[157.5, 180.]),
           "B5/rp0.3/he45/100": dict(kV=None, bound_kV=210.)}
    pts, moves = t5.fourth_plan(th3, th2)
    assert pts == [(4., 5.25), (4., 6.)] and len(moves) == 1
