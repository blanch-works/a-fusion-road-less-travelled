import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t283_budget as tb  # noqa: E402
import t283_levers as tlv  # noqa: E402
import t282_pump as t82  # noqa: E402


@pytest.fixture(scope="module")
def c():
    return tb.constants()


def stand_ins():
    """Levers and x = 7 lifetimes standing in with the 180 kV values, so the rows can be built before the run."""
    t280, t282 = json.loads(tb.T280.read_bytes()), json.loads(tb.T282.read_bytes())
    p = t282["fixed_point"]["180"]["p"]
    e = t282["pumped_energy_over_T"]["180"]
    levers = {k: dict(p_on_t282_base=p, pumped_energy_over_T=e) for k in tb.LEVER_ROWS+("kv210",)}
    life7 = {}
    for rp in tb.RPS:
        for s in tb.SPECIES:
            key = f"x6.0000_Rp{rp:g}/{s}"
            life7[f"x7_Rp{rp:g}/{s}"] = dict(value=t280["lifetimes"][key]["value"],
                                             exit=dict(mean_exit_energy=t280["exit_energy"][key]["mean_exit_energy"]))
    return levers, life7


def test_all_off_reproduces_t275(c):
    assert tb.check_t275(c) < 1e-6


def test_alpha_ledger_reproduces_t276_and_review(c):
    worst, out = tb.check_t276(c)
    assert worst < 1e-6
    assert out["phi1/he45"]["P_base"] == pytest.approx(-437.094, abs=5e-3)
    assert out["phi1/he45"]["mine"] == pytest.approx(14.67, abs=.01)
    assert out["phi1/he256"]["mine"] == pytest.approx(-5.98, abs=.01)
    assert c["share"] == pytest.approx(49.74858915884592, rel=1e-12)
    assert c["D"] == pytest.approx(3000/17600, rel=1e-9)


def test_brems_matches_t249_and_review(c):
    r = json.loads(tb.T276.read_bytes())["diagnostics"]["b"]["residence"]["n_fast_over_n"]
    b = tb.brems_extra(c["ref"], r)
    assert b["base_MW"] == pytest.approx(21.92, abs=.01)
    assert b["multiplier"] == pytest.approx(1.087, abs=.002)
    assert b["extra_MW"] == pytest.approx(1.9, abs=.05)


def test_t282_table_reproduced(c):
    rws, _ = tb.rows(c, *stand_ins())
    worst, n = tb.check_t282(c, rws)
    assert n == 48 and worst < 1e-6


def test_waterfall_closes(c):
    rws, _ = tb.rows(c, *stand_ins())
    for row in rws.values():
        for phi in (0., 1.):
            for he in ("45", "plug"):
                w = tb.waterfall(c, row, phi, he)
                total = w["t275_frozen"]+sum(w[s] for s in tb.ORDER)
                assert total == pytest.approx(w["consolidated"], abs=1e-9)
                full = tb.margin(c, row, tb.ALL, phi, he)
                assert full["after40"] == pytest.approx(w["consolidated"], abs=1e-9)
                assert full["before40"]-full["after40"] == pytest.approx(40.)


def test_pump_interval_brackets(c):
    rws, _ = tb.rows(c, *stand_ins())
    tab = tb.table(c, {"180/Rp0.3": rws["180/Rp0.3"]})
    for case in tab["180/Rp0.3"]["cases"].values():
        lo, hi = case["pump_2sigma_after40_MW"]
        assert lo < case["after40_MW"] < hi


def test_lever_cases():
    base = tlv.case_of("base")
    assert base == t82.case_for("180")
    assert tlv.case_of("dip45")._replace(phi_b=base.phi_b) == base
    assert tlv.case_of("dip60").phi_b == -60e3
    assert tlv.case_of("kv210").phi_p == 210e3 and tlv.case_of("kv210").phi_b == base.phi_b
    assert base.phi_b == pytest.approx(-30e3)


def test_lever_base_matches_t282_voltage():
    mine = tlv.Lever("base", [])
    theirs = t82.Voltage("180", t82.TAU0, [])
    assert mine.fp == theirs.fp and mine.tp == theirs.tp and mine.nu == theirs.nu


def test_length_scales_pass_time_only():
    a, b = tlv.Lever("base", []), tlv.Lever("L3", [])
    for s in tlv.SPECIES:
        assert b.tp[s]/a.tp[s] == pytest.approx(.5, rel=1e-12)
        assert b.fp[s] == pytest.approx(a.fp[s], rel=1e-12)
        assert b.nu[s] == a.nu[s]


def test_stage1_keys():
    k = tlv.stage1_keys()
    assert k[0] == "reg" and len(k) == len(set(k)) == 1+10+6*2*2
