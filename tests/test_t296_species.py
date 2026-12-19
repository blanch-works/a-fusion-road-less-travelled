"""T-296 species-resolved budget: pure checks (seconds)."""
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t296_species as t6  # noqa: E402

tb2, tb = t6.tb2, t6.tb


@pytest.fixture(scope="module")
def c():
    return tb.constants()


@pytest.fixture(scope="module")
def ec():
    return tb2.electron_corrections()


@pytest.fixture(scope="module")
def r5():
    return t6.rows()[0]["5T/180kV"]


def test_equal_temperature_closes_on_t290(c, ec):
    rws = t6.rows()[0]
    _, worst, audit = t6.equal_t_checks(c, rws, ec)
    assert worst <= .1
    for v in audit.values():
        assert all(abs(d) <= 5. for d in v["diff"].values())


def test_equal_temperature_reproduces_t290_barrier(c, ec, r5):
    t290 = json.loads(t6.T290.read_bytes())["rows"]["B5"]["cases"]["rp0.3/phi1/he45"]
    q = t6.ledger(c, r5, ec, "rp0.3", 30.)
    assert q["x_e"] == pytest.approx(t290["x_e"], rel=1e-10)
    assert q["exchange"] == 0. and q["rel_factor"] == 1.


def test_exchange_sign_and_slope(c):
    assert t6.exchange_MW(c, 24.) > 0 > t6.exchange_MW(c, 34.)
    x = t6.exchange_check(c)
    assert 6. < x["MW_per_keV_at_30"] < 9.


def test_cooler_electrons(c, ec, r5):
    a, b = t6.ledger(c, r5, ec, "coin", 30.), t6.ledger(c, r5, ec, "coin", 20.)
    assert b["x_e"] > a["x_e"] and b["sync"] < a["sync"] and b["D_i"] > a["D_i"]
    assert b["D_e"]+b["D_i"] < a["D_e"]+a["D_i"]


def test_placeholder_shifts(r5):
    h = t6.heat_shares(5.)
    for te, s in ((30., 0.), (25., .05), (20., .11), (15., .17)):
        al = t6.alpha_at(r5, te, model="placeholder")
        assert al["h_e"] == pytest.approx(h["e"]+s, abs=1e-15)
        assert al["f_g"] == pytest.approx(r5["f_g"]+.02*(30-te)/5, abs=1e-15)
    assert t6.lin(t6.E_SHIFT, 12.) == pytest.approx(.17+3*.06/5)


def test_t297_input(r5):
    h = t6.heat_shares(5.)
    a = t6.alpha_at(r5, 30.)
    assert a["f_g"] == r5["f_g"] and a["P_H"] == r5["P_H"] and a["r_fast"] == r5["r_fast"]
    assert a["h_e"] == pytest.approx(h["e"], abs=1e-15)
    tab = t6.t297_table()["rt5_rp0.83"]
    b = t6.alpha_at(r5, 20.)
    assert b["h_e"]-a["h_e"] == pytest.approx(tab[20.]["h_e"]-tab[30.]["h_e"], abs=1e-14)
    mid = t6.alpha_at(r5, 22.5)
    assert mid["f_g"] == pytest.approx((t6.alpha_at(r5, 20.)["f_g"]+t6.alpha_at(r5, 25.)["f_g"])/2, abs=1e-14)


def test_relativistic_shortens_electron_time(c, ec, r5):
    a = t6.ledger(c, r5, ec, "coin", 30.)
    b = t6.ledger(c, r5, ec, "coin", 30., rel=True)
    assert b["rel_factor"] < 1 and b["x_e"] > a["x_e"] and b["end_electrons"] > a["end_electrons"]


def test_edge_split(c, ec, r5):
    a = t6.ledger(c, r5, ec, "coin", 30.)
    b = t6.ledger(c, r5, ec, "coin", 30., edge=True)
    lost = (a["alpha_total"]-b["alpha_total"])
    de, di = a["alpha_e"]-b["alpha_e"], (a["alpha_i"]-b["alpha_i"])
    assert de+di == pytest.approx(lost, rel=1e-12) and 0 < de and 0 < di
    assert 20. < lost < 35.


def test_solution_bookkeeping(c, ec):
    row = t6.rows()[0]["3T/180kV"]
    s = t6.solve(c, row, ec, "rp0.3", "45")
    a = s["min_heating"]
    assert a["margin_after40_MW"] == pytest.approx(260.-a["heating_MW"])
    assert a["heating_MW"] == pytest.approx(max(0., a["D_e"])+max(0., a["D_i"]))
    if s["no_ion_sink"]["T_e"] is not None:
        assert abs(s["no_ion_sink"]["D_i"]) < 1e-6
