import json
import math
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t290_budget as t2  # noqa: E402
import t290_field as tf  # noqa: E402
import t282_pump as t82  # noqa: E402


@pytest.fixture(scope="module")
def c():
    return t2.tb.constants()


def test_switch_off_reproduces_t283(c):
    r = t2.check_t283(c)
    assert r["vs_t283_function_MW"] <= 1e-9 and r["vs_t283_stored_MW"] <= 1e-9 and r["cases"] == 264


def test_hook_is_kinetic_side_only(c):
    h = t2.check_hook(c)
    assert h["abs_error"] < 1e-9 and h["rises"]


def test_hook_constant_on_both_sides_would_cancel(c):
    """The T-287 first-pass error: F on both sides leaves x_e unchanged; on the kinetic side it raises it."""
    ref = c["ref"]
    j = .1
    target = t2.tc.shape(ref["x0"])*ref["d0"]
    from scipy.optimize import brentq
    both = brentq(lambda z: .23*t2.tc.shape(z)*j-.23*target, .1, 40.)
    none = brentq(lambda z: t2.tc.shape(z)*j-target, .1, 40.)
    kin = brentq(lambda z: .23*t2.tc.shape(z)*j-target, .1, 40.)
    assert both == pytest.approx(none, abs=1e-9) and kin > none+1


def test_synchrotron_scale(c):
    assert t2.sync_hand_MW(5.) == pytest.approx(82.2, abs=.1)
    lab = t2.sync_MW(c, 5.)
    assert abs(lab-82.) <= 2.
    lab0 = t2.sync_MW(c, 5., r=0.)
    assert lab/lab0 == pytest.approx(math.sqrt(1+2*t2.fast_fraction()), rel=1e-12)
    assert t2.sync_MW(c, 4.)/lab0*1.0 == pytest.approx(.8**2.5*lab/lab0, rel=1e-12)
    assert t2.sync_MW(c, 10.) > 400.


def test_field_points():
    r5, r4, r3 = (tf.ratios(B) for B in t2.FIELDS)
    assert r5["R_T"] == 5. and r5["R_p"] == .83 and r5["barrier_ratio"] == pytest.approx(.3)
    assert r4["R_T"] == 6.25 and r4["R_p"] == pytest.approx(1.0375) and r4["barrier_ratio"] == pytest.approx(.375)
    assert r3["R_T"] == pytest.approx(25/3) and r3["R_p"] == pytest.approx(4.15/3) and r3["barrier_ratio"] == .5
    assert all(r["dip_mirror"] == pytest.approx(50/3) for r in (r5, r4, r3))


def test_field_voltage_generalisation():
    base = t82.Voltage("180", t82.TAU0, [])
    for B0 in t2.FIELDS:
        v = tf.FieldVoltage(B0, [])
        for s in t82.SPECIES:
            assert v.fp[s] == pytest.approx(base.fp[s], rel=1e-13)
            assert v.nu[s] == pytest.approx(base.nu[s]*B0/5., rel=1e-14)
            assert v.tp[s] == base.tp[s]


def test_context_and_radial():
    x = t2.context(5.)
    assert x["beta_thermal"] == pytest.approx(.0483, abs=2e-4)
    assert x["chi_classical_rel_5T"] == 1. and t2.context(3.)["chi_classical_rel_5T"] == pytest.approx(25/9)
    assert t2.context(2.5)["chi_classical_m2_s"] == pytest.approx(4*x["chi_classical_m2_s"], rel=1e-12)
    r = t2.chi_allowed(100.)
    assert r["t248_chi"] == pytest.approx(.483, abs=1e-3)
    assert r["chi_m2_s"] == pytest.approx(4*r["chi_scaled_by_room_only"], rel=1e-12)


def test_electron_placeholders():
    e = t2.electron_corrections()
    if not t2.T287.exists():
        assert e["coincident"]["F"] == .66 and e["separated"]["F"] == .23 and e["separated"]["delta"] == .5


def stand_in_life():
    t280 = json.loads(t2.tb.T280.read_bytes())
    return {f"B{B:g}/{s}": dict(value=t280["lifetimes"][f"x6.0000_Rp0.83/{s}"]["value"],
                                exit=dict(mean_exit_energy=t280["exit_energy"][f"x6.0000_Rp0.83/{s}"]["mean_exit_energy"]))
            for B in t2.FIELDS for s in ("D", "T")}


def test_table_orders(c):
    p = json.loads(t82.OUT.read_bytes())
    pm = {B: dict(value=p["fixed_point"]["180"]["p"]["value"]*B/5, se=p["fixed_point"]["180"]["p"]["se"]*B/5,
                  e_pump=p["pumped_energy_over_T"]["180"]["value"]) for B in t2.FIELDS}
    tab = t2.table(c, t2.rows(c, stand_in_life(), pm), t2.electron_corrections())
    b5 = tab["B5"]["cases"]
    coin, sep = ("coin", "rp0.3") if t2.T287.exists() else ("coincident", "separated")
    assert b5["none/phi1/he45"]["after40_MW"] > b5[f"{coin}/phi1/he45"]["after40_MW"] \
        > b5[f"{sep}/phi1/he45"]["after40_MW"]
    assert b5["none/phi1/he45"]["after40_without_sync_MW"]-b5["none/phi1/he45"]["after40_MW"] == \
        pytest.approx(t2.sync_MW(c, 5., r=t2.alpha_inputs(5.)["r_fast"]), rel=1e-12)
    # 5 T with T-283's own inputs and synchrotron off equals T-283's headline
    t283 = json.loads(t2.T283.read_bytes())["budget"]["rows"]["180/Rp0.83/mixed"]
    row = dict(t283["inputs"], brems=t283["cases"]["phi1/he45"]["brems_extra_MW"], sync=0.)
    assert t2.margin(c, row, t2.tb.ALL, 1.)["after40"] == pytest.approx(t283["cases"]["phi1/he45"]["after40_MW"],
                                                                         abs=1e-9)
    assert set(tab) == {"B5", "B4", "B3", "B4/L4.5", "B4/dip45", "B3/L4.5", "B3/dip45"}


def test_keys():
    k = tf.keys()
    assert len(k) == len(set(k)) == 2+3*3*2
