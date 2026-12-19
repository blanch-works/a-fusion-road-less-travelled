"""T-386 analytic controls and comparisons against the local parent archives."""
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t386_review4_checks as t  # noqa: E402


def need(*paths):
    for path in paths:
        if not (t.ROOT/path).is_file():
            pytest.skip(f"requires local archive {path}")


def test_old_value_gate_rejects_mismatch_and_nan():
    for value in (1.001, float("nan")):
        with pytest.raises(ValueError, match="old"):
            t.check(value, 1., "old", absolute=.0005)


def test_energy_clocks_and_rounding():
    a = t.part_a()
    assert a["anchor_us"] == [52., 74.]
    assert a["factor"] == pytest.approx(109.92183738)
    old, new = a["old_allocated_channel"], a["corrected_total_loss"]
    assert old["shortfall"] == pytest.approx([38.268621, 101.218544])
    assert new["shortfall"] == pytest.approx([28.096079, 69.409486])
    for o, n in zip(old["cases"], new["cases"], strict=True):
        assert 205/n["required_s"] - 205/(.8*o["required_s"]) == pytest.approx(73.8)
        assert n["shortfall"][1]/n["shortfall"][0] == pytest.approx(74/52)
    assert round(old["cases"][-1]["required_s"], 3) == .579
    assert round(a["unrounded_deposition"]["allocated"]["cases"][-1]["required_s"], 3) == .578


def test_refill_heater_floor():
    # No plasma volume. Only a prescribed side loss and two fixed debits remain.
    row = dict(P_side={"r": 28.}, n=1e23, V=0., t=1., tau_N=1., W=5., WB=100.,
               cu={"thick": {"WR": 4.}})
    heat, gains = t.line_score(row, 100.)
    assert heat == pytest.approx(14.)
    assert gains == pytest.approx([100/123, 100/33, 100/24])
    heat, gains = t.line_score(row, 300.)
    assert heat == 0.
    assert gains == pytest.approx([300/109, 300/19, 300/10])


def test_dwell_equality_and_both_reversal_directions():
    flags = dict(bore100=True, stress=True, dT_thick=True, skin=True)
    rows = [dict(t=dt, tau_N=1., no_refuel=dict(ratio=[q]), gates=flags)
            for dt, q in [(1., 9.), (.5, 10.), (.5, 10.), (1.01, 9.)]]
    result = t.line_counts(rows, [[10.], [9.], [11.], [12.]], 0)
    assert result["dwell_ok"] == 3
    assert result["passes"] == result["no_refuel_passes"] == result["hardware_passes"] == 2
    assert result["pass_to_fail"] == result["fail_to_pass"] == 1
    assert result["reversals"] == 2


def test_saved_refill_tally_by_incremental_alpha_credit():
    need(t.B_ROWS)
    b = t.part_b()
    for j, eta, count, changes in [(2, "0.99", 138, 92), (1, "0.9", 24, 24)]:
        after, depleted, extra = set(), set(), []
        for i, r in t.records(t.B_ROWS):
            if not r["dwell_ok"]:
                continue
            # Undo the original finite-inventory burn using Q_fill alone.
            y = r["Y"]/(1-r["Q"]*60/17600)
            ref = r["reference"]
            credit = min(.14*(y-r["Y"]), ref["E_heat"])
            if y >= 10*(ref["driver"][j]-credit):
                after.add(i)
                if ref["ratio"][j] < 10:
                    extra.append(i)
            if r["no_refuel"]["ratio"][j] >= 10:
                depleted.add(i)
        got = b["corrected"][eta]
        assert len(after) == got["passes"] == count
        assert len(after ^ depleted) == got["reversals"] == changes
        assert extra == got["additional_pass_lines"]
        assert got["hardware_passes"] == 0
    assert [w["corrected"] for w in b["witnesses"]] == pytest.approx([10.708353, 10.517902])


def test_off_grid_peak_and_unbracketed_peak():
    def parabola(x):
        return 2-(x-.63)**2

    mesh = [0., .5, 1.]
    assert t.peak(mesh, list(map(parabola, mesh)), parabola) == pytest.approx((.63, 2.))
    with pytest.raises(ValueError, match="boundary"):
        t.peak(mesh, mesh, lambda x: x)


def test_two_liner_strokes_and_capped_stress():
    need(t.C_ROWS)
    original = t.liner.rhs
    c = t.part_c()
    assert t.liner.rhs is original
    for name, temp, power in [("Na", 6.022197, 2.481065e12), ("PbLi", 29.650028, 3.049777e15)]:
        case = c["cases"][name]
        fine, replay = case["corrected"], case["replay"]
        assert fine["T_peak_keV"] == pytest.approx(temp)
        assert fine["P_peak_W"] == pytest.approx(power)
        for point in (fine, replay):
            assert point["P_peak_W"]*point["gain2_ms"]*1e-3 == pytest.approx(2*case["launch_GJ"]*1e9)
        for key in ("T_peak_keV", "P_peak_W"):
            assert fine[key] == pytest.approx(replay[key], rel=2e-4)
        assert fine["gain"] == pytest.approx(case["old"]["gain"], rel=3e-4)
        assert abs(fine["closure"]) < 1e-7
        if name == "PbLi":
            assert replay["turn_s"] < fine["power_peak_s"] < fine["T_peak_s"]
    leak = c["PbLi_stress"]["flux1"]
    assert leak["depth_over_radius"] == pytest.approx(171.311195)
    assert leak["pressure_over_bulk"] == pytest.approx(3509.831095)
    assert leak["flux_lost"] == .99


def test_recovery_credits_are_independent():
    # Half-column field inventory 4, positive increments 6, piston returns 2.
    r = dict(p0=8., L0=2., fB=.5, E_WBpos=6., E0=7., KE_in=3., KE_out=2., E_Y=80.)
    assert t.piston_gain(r, 0., 0.) == 4.
    assert t.piston_gain(r, 1., 0.) == 8.
    assert t.piston_gain(r, 1., 1.) == 10.


def test_saved_piston_and_pressure_columns():
    need(t.PISTONS, t.PRESSURE)
    d = t.part_d()
    runs = json.loads((t.ROOT/t.PISTONS).read_bytes())["runs"]
    for key, gains in d["pistons"].items():
        r = runs[key]
        assert 1/gains["corrected_field_only"]-1/gains["old_joint"] == pytest.approx(.9*r["KE_out"]/r["E_Y"])
        assert gains["no_recovery"] < 10 < gains["corrected_field_only"] < gains["old_joint"]
    assert [r["change_percentage_points"] for r in d["burn"]] == pytest.approx([.12862234, .27738603])
    assert all(r["old_fixed_volume"] < r["corrected_pressure_bound"] < .1 for r in d["burn"])


def test_residual_limits():
    assert t.full_share(.3, 10., 0.) == pytest.approx((.3, .3))
    assert t.full_share(0., 10., 4.) == pytest.approx((0., .4))
    assert t.full_share(1., 10., 4.) == pytest.approx((.6, 1.))
    for args in [(-.1, 10., 4.), (.5, 10., 10.), (.5, 10., -1.)]:
        with pytest.raises(ValueError):
            t.full_share(*args)


def test_saved_full_alpha_energy():
    need(t.SHARES)
    cases = t.part_e()["cases"]
    for r in cases:
        lo, hi = r["residual_to_electrons"], r["residual_to_ions"]
        assert 2900*lo == pytest.approx(2360*r["old_interval_share"])
        assert 2900*(hi-lo) == pytest.approx(540.)
    assert max(r["residual_to_ions"] for r in cases) == pytest.approx(.673109855)
