"""T-369: hand numbers for the OpenStar v1 and Helion D-3He power audits."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t369_industry_power_checks as t  # noqa: E402


@pytest.fixture(scope="module")
def x():
    return t.simpson_inputs()


def test_parsed_inputs_and_eq9(x):
    assert (x["U_p"]["A"], x["U_p"]["B"]) == (543, 263)
    assert (x["cond"]["A"], x["rad"]["B"], x["tau_printed"]["B"]) == (-136, -16.6, 5.9)
    assert (x["first_wall"]["A"], x["float_min"]["B"], x["t_dock"]["value"]) == (733, 46.1, 5)
    tA, lA = t.tau_eq9(x, "A")
    tB, lB = t.tau_eq9(x, "B")
    assert lA == pytest.approx(136.0) and lB == pytest.approx(46.5)
    assert tA == pytest.approx(543/136) and tB == pytest.approx(263/46.5)


def test_net_and_duty_gates(x):
    for r, net_p, duty_p in (("A", 208, 90.1), ("B", 74.5, 90.2)):
        duty = x["float_min"][r]/(x["float_min"][r]+5)
        assert abs(100*duty-duty_p) <= .3
        net, cryo = t.net_eq20(x, r, duty)
        assert abs(net-net_p) <= 2
    assert t.net_eq20(x, "A", 45.5/50.5)[1] == pytest.approx(1.312)


def test_conventions_and_inner_split(x):
    conv = t.conventions(x)
    eq9 = [c for c in conv if (c["alpha_bad"], c["alpha_good"], c["heater"], c["brems"], c["good_as_radiation"])
           == (1, 1, "plasma", 1, 1)][0]
    assert eq9["tau_A"] == pytest.approx(543/136)
    # re-splitting at the paper's own 15 % leaves Eq. 9 nearly unchanged; at the printed share exactly unchanged
    assert t.tau_eq9(x, "A", f_gcr=20/133)[0] == pytest.approx(543/136)


def test_bosch_hale_and_depletion():
    for T, d in t.BH_PUBLISHED.items():
        for k, val in d.items():
            assert t.fuel.bosch_hale_sv(k, T) == pytest.approx(val, rel=.01)


def test_slice_and_exchange():
    s = t.slice_(10., .1)
    assert s["n"] == pytest.approx(20.**2/(2*t.fuel.MU0)/(2.3*10*t.fuel.KEV))
    assert s["charged_W_m3"] == pytest.approx(1.58e9, rel=.02)
    assert t.slice_(50., .1)["charged_W_m3"] == pytest.approx(12.44e9, rel=.02)
    # SI (T-228 form) against NRL cgs when the ion thermal speed term is negligible (Ti just above Te)
    e = t.exchange_si(1e21, 10.01, 10., 15.)
    assert e["rel_dev"] == pytest.approx(0, abs=.02)


def test_bank_table():
    b = t.bank()
    assert b["worst_closure"] <= 1e-6
    rows = {(r["P_target_MW"], r["b"], r["eta_f"], r["q"]): r["r_required"] for r in b["rows"]}
    assert rows[(0., 0., .6, .01)] == pytest.approx(.994)
    assert rows[(50., 0., .6, .10)] == pytest.approx(1.04)
    assert b["q_needed_r95_50MW_eta06"] == pytest.approx(.25)


def test_journal_inputs_and_changes():
    j = t.journal_inputs()
    assert (j["cm_kW"]["A"], j["cm_kW"]["B"], j["cryo_MW"]["A"], j["cryo_MW"]["B"]) == (18.4, 12.0, -1.47, -0.96)
    assert (j["U_p"]["A"], j["tau_printed"]["B"], j["net"]["B"], j["P_kappa_kW"]["value"]) == (543, 5.9, 74.4, 3)
    assert (j["RBC"]["A"], j["rad"]["A"], j["cond"]["B"], j["float_min"]["A"], j["f_r"]["value"]) == (113, -41.5, -46.5,
                                                                                                     45.5, .1)
    ch = {c["key"] for c in t.openstar_journal()["changes_from_v1"]}
    assert ch == {"cm_kW", "cryo_MW", "net", "net_t5", "P_kappa_kW"}
