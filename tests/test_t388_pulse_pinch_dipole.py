"""T-388 frozen decision boundaries, archived gates and independent inversions."""
import json
import math
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t388_pulse_pinch_dipole as t


@pytest.mark.parametrize("lo,hi,label", [
    (0., 1., "M"), (0., math.inf, "D"), (1.001, 9., "miss"), (2., 2., "O")
])
def test_frozen_rule(lo, hi, label):
    assert t.score(lo, hi) == label


def test_controls_stop_before_geometry(monkeypatch):
    monkeypatch.setattr(t.power, "PB", 0.)
    monkeypatch.setattr(t, "geometry", lambda *args: pytest.fail("gate bypassed"))
    with pytest.raises(ValueError, match="pressure"):
        t.frc()


def test_density_reduction_does_not_change_fusion():
    f = t.frc()
    assert f["controls"]["t386_total"] == pytest.approx([28.096079, 69.409486])
    for size in ("large", "small"):
        g = f[size]
        rows = g["transport"]
        assert rows["eq13_ne"]["tau_s"]/rows["eq13_n"]["tau_s"] == pytest.approx(3**.6)
        for rad in ("eq18", "relativistic"):
            thresholds = [r["cases"][rad]["minimum_s"] for r in rows.values()]
            assert thresholds == pytest.approx([thresholds[0]]*3)
            assert thresholds[0] > g["required_total_s"]
        assert g["charged_W_m3"]*g["required_total_s"] == pytest.approx(g["u_J_m3"])
        for k in ("fixed_x", "scaled_x"):
            lo, hi = g[k]["burden"]
            assert hi/lo == pytest.approx((74/52)*(2*math.sqrt(2/3))**.985)
            assert g[k]["rows"][-1]["multiplier"] == pytest.approx(lo)
            assert g[k]["rows"][0]["multiplier"] == pytest.approx(hi)
            assert g[k]["verdict"] == "O"


@pytest.mark.parametrize("size,limits,label", [
    ("large", [1.129708, 9.814272], "miss"), ("small", [75.728251, 394.198262], "O")
])
def test_two_source_fits(size, limits, label):
    g = t.frc()[size]
    assert g["both_fits"]["burden"] == pytest.approx(limits)
    assert g["both_fits"]["verdict"] == label
    for key in ("scaled_x", "fixed_x"):
        z = 1. if key == "fixed_x" else g["x"]/(.143/.45)
        branch = g["table_iii_"+key]
        assert branch["verdict"] == label
        for fig, tab in zip(g[key]["rows"], branch["rows"], strict=True):
            ratio = z**(-.32)*(g["rs_m"]/.143)**.19*fig["rho_ratio"]**(-.495)
            assert tab["fit_s"]/fig["fit_s"] == pytest.approx(ratio)
            assert tab["multiplier"]*ratio == pytest.approx(fig["multiplier"])


def test_ring_sensitivity_preserves_loss_budgets():
    lab = t.review.part_a()
    ring = t.ring_sensitivity(lab)
    assert ring["x_ratio"] == 1.
    assert ring["factor"] == pytest.approx((1.425/.143)**2.16*(3.5/.76/math.sqrt(15))**1.48)
    for key, bounds in (("corrected_total_loss", [16.661204, 41.160391]),
                        ("old_allocated_channel", [22.693604, 60.023421])):
        assert ring[key]["shortfall"] == pytest.approx(bounds)
        for new, old in zip(ring[key]["cases"], lab[key]["cases"], strict=True):
            assert new["required_s"] == old["required_s"]
            assert new["deposition"] == old["deposition"]


def test_bank_limits_and_inversion():
    assert t.yield_for_net(1e9, 0, 1, .6) == 0
    assert t.yield_for_net(1e9, 10e6, .99, .6) == pytest.approx(100e6/3)
    assert t.yield_for_net(1e9, 10e6, 0, 1) == 1010e6
    bank = t.illustration()
    assert bank["r_circuit_strictly_above"] == .99
    a, b = bank["same_r0_different_circuit_losses"]
    assert a["r0"] == b["r0"] == .99
    assert a["yield_required_J"] == b["yield_required_J"] == pytest.approx(100e6/3)
    assert [a["Q_circuit"], b["Q_circuit"]] == [100, 200]
    assert not a["circuit_pass"] and b["circuit_pass"]


def test_hot_pass_integrals_and_exits():
    point = t.hot_pass()
    assert point["thermal_J"] == pytest.approx(225000.)
    rows = {(v["profile"], v["refill"], v["exits"]): v for v in point["cases"]}
    assert len(rows) == 8
    assert t.parcel(0., True, 64) == 0.
    for profile in ("flat", "bennett"):
        for refill in (False, True):
            a, b = (rows[profile, refill, j] for j in (1, 2))
            assert a["limit_m_s"] == pytest.approx(2*b["limit_m_s"])
            assert a["verdict"] == b["verdict"] == "D"
            assert a["refinement"] < 1e-10
        assert rows[profile, False, 1]["required_s"] > rows[profile, True, 1]["required_s"]
    assert rows["bennett", False, 1]["required_s"] > 3*rows["flat", False, 1]["required_s"]


def test_store_boundaries():
    assert t.reservoir(0, 60, 300, "neon")["volume_m3"] == 0
    if not t.power.JOURNAL_RAW.exists():
        pytest.skip("requires journal tables")
    data = t.dipole()
    for r, flight, load in (("A", 45.5, 7.76), ("B", 46.1, 2.65)):
        row = data[r]
        cold, hot = row["table9"]["neon"], row["table9"]["AlCu"]
        assert hot["solid_kg"] == pytest.approx(flight*60*load*1e6/406000)
        assert cold == row["tenth_table8"]["neon"]
        assert hot["solid_kg"] < row["tenth_table8"]["AlCu"]["solid_kg"]
        assert row["table9"]["inverse_duty"] == pytest.approx(flight/(flight+5))
        literal = row["eq24_at_table9_volumes"]
        mw = 10.6502 if r == "A" else 3.7836
        assert literal["shield_W"] == pytest.approx(mw*1e6)
        assert literal["fraction"] == pytest.approx(load/mw)
        assert literal["fraction"] < .75
        minutes = flight*load/mw
        assert literal["flight_s"] == pytest.approx(minutes*60)
        assert literal["duty"] == pytest.approx(minutes/(minutes+5))
        for source in ("table9", "tenth_table8"):
            z = row[source]
            assert z["mass_verdict"] == z["volume_verdict"] == "M"
            assert z["installed_capacity"] == "unknown"
            assert z["torus_share"] < .10


def test_recharge_and_simulated_yield_are_separate():
    result = t.implosion()
    assert t.recharge(80e6, 0, 1, 0)["net_J"] == -80e6
    assert t.recharge(80e6, 0, 1, 1)["net_J"] == 0
    for name, verdicts in (("Be", ["miss", "O"]), ("Al", ["M", "M"])):
        shot = result[name]
        assert shot["verdict"] == "D"
        assert [m["verdict"] for m in shot["markers"] if m["r"] == 0] == verdicts
        for m in shot["markers"]:
            assert m["debit_J"] == pytest.approx(m["y_star"]*shot["simulated_J"]*.4)
            if m["r"] == 1:
                assert m["y_star"] == 0
    assert "bank_J" not in result["scaling_65_MA"]


@pytest.mark.parametrize("key", t.MODES)
def test_replay(key):
    if not t.OUT.exists() or (key == "8" and not t.power.JOURNAL_RAW.exists()):
        pytest.skip("requires local archive")
    saved = json.loads(t.OUT.read_bytes())[key]
    def compare(a, b):
        if isinstance(b, dict):
            assert a.keys() == b.keys()
            for k in b:
                compare(a[k], b[k])
        elif isinstance(b, list):
            for x, y in zip(a, b, strict=True):
                compare(x, y)
        elif isinstance(b, float):
            assert a == pytest.approx(b, abs=1e-14, rel=1e-10)
        else:
            assert a == b

    compare(json.loads(json.dumps(t.MODES[key](), allow_nan=False)), saved)
