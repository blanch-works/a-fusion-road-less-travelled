"""T-328 checks: f = 0 is the sealed T-301 ledger exactly; the density hook restores; way (b) keeps 3 GW."""
import json
import sys
from pathlib import Path
import math

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t328_polarised_budget as T  # noqa: E402

t1, t6, tb, tb2, tc = T.t1, T.t6, T.tb, T.tb2, T.tc


def _setup():
    c0 = tb.constants()
    ec = tb2.electron_corrections()
    P = t1.pump298()
    rws, _ = t1.rows()
    return c0, ec, P, rws, t1.flat180(rws)


def test_f0_reproduces_t301_clean_and_stressed():
    c0, ec, P, rws, ref = _setup()
    old = json.loads(T.T301.read_bytes())
    r = t1.with_pump(rws["3T/180kV"], P, ref, "M")
    for way in ("a", "b"):
        new = T.clean_row(c0, ec, r, "rp0.3", 0., way)["solve"]
        for sol in ("a", "b", "electrons_only"):
            for k in ("margin_after40_MW", "T_e", "D_e", "D_i"):
                assert new[sol].get(k) == old["clean"]["3T/180kV/rp0.3/he45/M"][sol].get(k)
    s = T.stressed_rows(c0, ec, rws["3T/180kV"], P, 0., "a")["rows"]
    assert s["24/M"]["total"] == old["desk"]["24/M"]["total"]
    assert s["least/M"]["total"] == old["machine"]["least/M"]["total"]
    assert abs(s["24/M"]["room"]+1.18) < .01 and abs(s["least/M"]["room"]-43.96) < .01


def test_density_hook_restores_and_alpha_shift_zero():
    n0 = tc.N
    with T.plasma(.8, .05):
        assert tc.N == n0*.8 and T._SHIFT["dp"] == .05
    assert tc.N == n0 and T._SHIFT["dp"] == 0.


def test_way_b_keeps_fusion_and_scales_density_terms():
    c0, ec, P, rws, ref = _setup()
    c, row_of, s, m = T.case(c0, 1., "b")
    assert math.isclose(m, 1.5) and math.isclose(s, 1/math.sqrt(1.5))
    assert math.isclose(c["D"], c0["D"]) and math.isclose(c["ref"]["fusion"], c0["ref"]["fusion"])
    assert math.isclose(c["a"], c0["a"]*math.sqrt(1.5))
    assert math.isclose(c["ref"]["nt"], c0["ref"]["nt"]*s)
    r0 = rws["3T/180kV"]
    r = row_of(r0)
    assert math.isclose(r["p"], r0["p"]*s) and math.isclose(r["tau"][0], r0["tau"][0]/s)
    # bremsstrahlung through the sealed ledger scales as n^2 at fixed T_e and r
    q0 = t6.ledger(c0, r0, ec, "rp0.3", 24., "45")
    with T.plasma(s):
        q1 = t6.ledger(c, dict(r, r_fast=r0["r_fast"]), ec, "rp0.3", 24., "45")
    assert math.isclose(q1["brems_base"], q0["brems_base"]*s*s, rel_tol=1e-12)
    assert math.isclose(q1["direct"], q0["direct"]*s*s, rel_tol=1e-12)


def test_way_a_alpha_scales_with_factor():
    c0, ec, P, rws, ref = _setup()
    c, row_of, s, m = T.case(c0, 1., "a")
    r0 = rws["3T/180kV"]
    q0 = t6.ledger(c0, r0, ec, "rp0.3", 30., "45")
    q1 = t6.ledger(c, dict(r0, r_fast=r0["r_fast"]), ec, "rp0.3", 30., "45")
    assert math.isclose(q1["alpha_e"], 1.5*q0["alpha_e"], rel_tol=1e-12)
    assert math.isclose(q1["alpha_total"], 1.5*q0["alpha_total"], rel_tol=1e-12)
