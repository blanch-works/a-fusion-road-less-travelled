"""T-375: each audit's control against the printed number, and the hand values of the T-374 note."""
import math
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t375_industry_audits as t  # noqa: E402


def test_inputs_carry_sources():
    for f in (t.realta_inputs, t.pacific_inputs, t.novatron_inputs, t.zap_inputs, t.tae_inputs, t.gf_inputs):
        for d in f().values():
            assert d["paper"] and d["page"] and d["where"]


def test_realta_controls_and_allowance():
    v = t.vals(t.realta_inputs())
    assert v["Pfus"]/(2*v["PNBI"]+v["PRF"]) == pytest.approx(7.03, abs=.01)
    assert v["Te"]*math.log(v["np"]/v["nc"]) == pytest.approx(69.07, abs=.05)
    V = math.pi*v["a0"]**2*v["length"]
    births = v["Pfus"]*1e6/(17.6e6*t.E)
    assert .05*v["nc"]*V/births == pytest.approx(4.68, abs=.01)
    f = t.stix_fast_time(v["nc"], v["Te"], v["Ti"])
    assert 1. < f["t_slow"] < 10. and 1400 < f["E_c_keV"] < 1900


def test_pacific_novatron_controls():
    p = t.pacific()
    assert p["control"]["Gf_Be"]["ours"] == pytest.approx(1.3625) and p["control"]["Gf_Al"]["ours"] == pytest.approx(4.75)
    assert p["rows"][0]["base"] == pytest.approx(-36.4) and p["rows"][1]["base"] == pytest.approx(72.)
    n = t.novatron()
    assert n["control"]["Eq46"]["ours"][0] == pytest.approx(2.5, abs=.02)
    assert n["control"]["Eq46"]["ours"][1] == pytest.approx(1.9, abs=.02)
    assert n["control"]["Eq41_42"]["ours"][0] == pytest.approx(92, rel=.01)
    assert n["control"]["Eq41_42"]["ours"][1] == pytest.approx(2.2e3, rel=.03)
    assert n["heating_allowance_MW_per_GW_fusion"] == pytest.approx(33.33, abs=.01) and "scan" not in n
    assert "plant_scaling" in p and "base" not in p["plant_scaling"]


def test_zap_tae_gf():
    z = t.zap()
    assert z["control"]["as_printed_exp1"]["sv_needed_m3_s"] == pytest.approx(8.84e-30, rel=.005)
    lo, _, hi = z["control"]["as_printed_exp1"]["T_keV"]
    assert lo == pytest.approx(.627, abs=.003) and hi == pytest.approx(.704, abs=.003)
    tae = t.tae()
    assert tae["bounds"]["W_over_P_at_least_ms_20MW_ceiling"] == pytest.approx(.65)
    assert not any("40ms" in k or "absorbed" in k for k in tae["bounds"])
    g = t.gf()
    assert g["control"]["max_Te_ratio_table2"] == pytest.approx(3.176, abs=.001)
    assert g["rows"][1]["ideal_ratio"] == pytest.approx(4.642, abs=.001)
    assert [round(r["fraction_of_ideal"], 3) for r in g["rows"]] == [.571, .684]
    assert not any("sigma" in k or "z_" in k for r in g["rows"] for k in r)


def test_zap_quadrature():
    q = t.zap_quadrature()
    assert all(abs(d) < .0035 for d in q["fit_over_table"].values())       # B&H fit vs its own table
    for name in ("printed_p1_b_r0", "fixed_half_width_p2"):
        r = q[name]
        assert abs(r["quad_rel"]) < 1e-8
        assert r["T_keV_fit"] == pytest.approx(r["T_keV_table"], rel=.02)
    assert q["fixed_half_width_p2"]["b_m"] == pytest.approx(4.66e-3, abs=1e-5)
    assert q["printed_p1_b_r0"]["T_keV_fit"][0] == pytest.approx(.627, abs=.003)
