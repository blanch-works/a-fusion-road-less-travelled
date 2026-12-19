"""T-388 Frank. Small independent controls and checks on the saved run."""
import json
import math
from pathlib import Path
import sys

import numpy as np
import pytest
from scipy.sparse import csc_matrix

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t388_frank_tandem as t  # noqa: E402


@pytest.fixture(scope="module")
def doc():
    return json.loads(t.OUT.read_bytes())


def test_control_deck(doc):
    c = doc["controls"]
    assert c["archive"]["desk_MW"] == pytest.approx([550.8, 694.9, 834.8], abs=.05)
    assert c["archive"]["drag_MW"] == pytest.approx(42.2, abs=.05)
    assert c["archive"]["Q"] == pytest.approx(633/90)
    assert c["archive"]["delta_kV"] == pytest.approx(69.07, abs=.005)
    assert [c["reference2"]["tau_s"], c["reference3"]["tau_s"]] == pytest.approx(
        [8.564353, 8.562164], abs=.0000005)
    assert c["reference3"]["ash"] == pytest.approx(.052331, abs=.0000005)
    for row in c["archive"]["fuel"].values():
        assert row["ext"] == pytest.approx(row["t278"], rel=.002)
    assert [r["tau_s"] for r in c["staircase"]["vacuum"]] == pytest.approx([7.10, 12.42], abs=.005)


@pytest.mark.parametrize("lo,hi,expected", [(2, 3, "O"), (1.9999, 3, "miss<2"),
                                            (1, 1.1, "D"), (0., 1., "M")])
def test_bracket(lo, hi, expected):
    assert t.grade(lo, hi) == expected


def test_unresolved_and_close_margins():
    assert t.robust_range([(2.3, 3.), (2.42, 3.)], 1.)["score"] == "interval"
    assert t.robust_range([(.989, 3.), (.996, 3.)], 1.)["score"] == "interval"
    assert t.robust_range([(.78, 3.), (.781, 3.)], 1.)["score"] == "D"


def test_shifted_first_exit_two_clocks():
    # Two uncoupled classes with exit rates 1 and 1/4 s^-1. 10% prompt loss.
    a = dict(L=csc_matrix(np.diag([4., .5])), m=np.array([2., 1.]), bnd=np.array([4., .5]))
    problem = t.Residence(a, np.array([.4, .5]), .1, clock=2.)
    for r in (0., .07, 1.):
        row = problem.at(r)
        assert row["tau_s"] == pytest.approx(.4/(1+r)+.5/(.25+r))
        assert row["axial"]+row["radial"] == pytest.approx(.9)
        assert problem.at(r, direct=True)["tau_s"] == pytest.approx(row["tau_s"])
    assert problem.crossover(0.) == 0.
    assert problem.crossover(1., allowance=.4/2+.5/1.25) == pytest.approx(1.)
    with pytest.raises(ValueError):
        problem.at(-.1)


def test_cut_parameters_leave_archived_host_alone():
    mesh = (56, 80, 5, 4)
    orig = t.boundary.assemble(*mesh[:2], "cut_avg")
    arm = t.cut_system("He", 20., 3.07, 2., mesh)
    np.testing.assert_equal(arm["alive"], orig["alive"])
    np.testing.assert_array_equal(arm["bnd"], orig["bnd"])
    new = t.cut_system("He", 10., 10., 1., mesh)
    assert np.any(new["alive"] != orig["alive"])
    np.testing.assert_equal(t.boundary.assemble(*mesh[:2], "cut_avg")["bnd"], orig["bnd"])


def test_eigenmode_face_accounting():
    for fn in (t.fuel_mode, t.cut_mode):
        a = fn("D", 5., .3, 113/30, (56, 80, 5, 4))
        assert a["flux"]*a["clocks"] == pytest.approx(a["inventory"], rel=1e-6)


def test_saved_scores_respect_rounding_and_unresolved_mesh(doc):
    arms = doc["arms"]
    assert arms["vac_split"]["cut_scores"]["fuel"] == "O"
    assert arms["beta_split"]["cut_scores"]["fuel"] == "miss<2"
    for name in ("vac_split", "beta_split"):
        h = arms[name]["rounding_checks"]["cut"]
        assert all(lo <= witness for lo, witness in zip(h["lower_bound"], h["favourable_corner"]))
        assert h["refinement"]["max_shift"] < .01
        assert arms[name]["cut_scores"]["helium"] == "D"
    assert min(arms["vac_split"]["rounding_checks"]["cut"]["lower_bound"]) > 2.
    assert max(arms["beta_split"]["rounding_checks"]["cut"]["favourable_corner"]) < 2.
    for name in ("vac_together", "beta_together"):
        assert arms[name]["cut_scores"]["helium"] == "interval"
    assert arms["beta_together"]["cut_scores"]["heat"] == "interval"
    assert arms["beta_together"]["cut_scores"]["fuel"] == "interval"


def test_all_published_rates_have_time_inverse_units(doc):
    for arm in doc["arms"].values():
        for label, model in arm["models"].items():
            for cell in model["grid"]:
                assert cell["d_s"] == pytest.approx(sum(.5/s["total_s"] for s in cell["times"].values()))
            if label.endswith("_flight"):
                instant = arm["models"][label.replace("_flight", "_instant")]
                assert model["grid"][-1]["d_s"] < instant["grid"][-1]["d_s"]


def test_drag_inverse_and_radius(doc):
    assert t.turnover(.25, 1.6, 403., 6.51) == 40.
    assert t.drag(2., 12., 75., 50.) == 0.
    for arm in doc["arms"].values():
        p = arm["plug"]
        assert p["P0_MW"]*p["w_star_per_b"] == pytest.approx(70.)
        assert p["pair_beam_A"] == pytest.approx(140.)
        vol = 4*math.pi/3*.7**2*4.5
        assert t.drag(2.03, vol, p["fixed_radius_E_star_keV"], 50.) == pytest.approx(70.)


def test_zero_loss_and_thermal_stock():
    f = next(t.fields())[1]
    m = t.central(f, 0.)
    assert m["gas"]["paper"]["margin_mg_s"] == pytest.approx(11.)
    assert m["heat"]["centre"]["min_MW"] == pytest.approx(t.brem())
    assert m["heat"]["centre"]["currents"]["fuel_only"]["phi_required_kV"] is None
    assert m["gas"]["fresh"]["mg_s"] == pytest.approx(2*t.S*2.5*t.atomic_mass*1e6)
    assert t.STOCK == 138.


def test_rate_is_sum_of_species_currents():
    cells = {sp: {"cut": {"clocks": 20.}} for sp in t.plant.SPECIES}
    f = next(t.fields())[1]
    a = t.axial(f, cells, "cut", False)
    b = t.axial(f, cells, "cut", True)
    td, tt = (a["times"][sp]["total_s"] for sp in ("D", "T"))
    assert a["d_s"] == pytest.approx((td+tt)/(2*td*tt))
    assert b["d_s"] < a["d_s"]


def test_saved_closures_and_switches(doc):
    assert len(doc["arms"]) == 4
    for arm in doc["arms"].values():
        assert len(arm["fuel_modes"]) == 3 and len(arm["helium"]) == 2
        for res in arm["helium"]:
            assert res["max_flux_error"] < 1e-6
            assert res["full"]["tau_s"] == pytest.approx(t.A5)
            assert res["no_sink"]["h_star"]*res["no_sink"]["tau_s"] == pytest.approx(t.A5)
        for model in arm["models"].values():
            bal = model["balance"]
            c = bal["heat"]["centre"]
            gas = bal["gas"]["paper"]
            assert gas["mg_s"]+gas["r_star_s"]*t.MG == pytest.approx(11.)
            assert c["ion_margin_MW"]+c["electron_margin_c0_MW"] == pytest.approx(c["margin_c0_MW"])
            assert c["min_MW"] == pytest.approx(146.6+70*c["c_star_at_zero"])
            he = model["exhaust"]
            r = he["r_star_s"]
            assert he["equal_added_mg_s"] == pytest.approx(t.MG*r)
            assert he["equal_added_MW"] == pytest.approx(t.K*138*r)
            assert he["cases"]["paper"]["equal_margin_mg_s"] == pytest.approx(
                gas["margin_mg_s"]-he["equal_added_mg_s"])
            for branch in he["cases"].values():
                if branch["fuel_room_s"] <= 0:
                    assert branch["selectivity_min"] is None
                else:
                    assert branch["selectivity_min"]*branch["fuel_room_s"] == pytest.approx(r)
