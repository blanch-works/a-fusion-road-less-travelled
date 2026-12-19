"""What the helium costs the power balance (scripts/estimate_stage3a_exit_price.py)."""
import importlib.util
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("exit_price", REPO / "scripts" / "estimate_stage3a_exit_price.py")
ep = importlib.util.module_from_spec(_spec)
sys.modules["exit_price"] = ep
_spec.loader.exec_module(ep)


def test_exit_share_is_three_alphas_per_reaction():
    assert ep.exit_share(0.45, 0.0) == pytest.approx(3 * 0.45 / 8.68)
    assert ep.exit_share(0.45, 0.5) == pytest.approx(0.5 * ep.exit_share(0.45, 0.0))
    assert ep.exit_share(0.0, 0.0) == 0.0


@pytest.mark.parametrize("case, tau", [("no channelling", 561.0), ("all to protons", 162.0), ("all to boron", 235.0)])
def test_without_helium_the_published_required_times_come_back(case, tau):
    r = ep.solve(case, 0.0)
    assert r.ignited and r.tau_E_star_s == pytest.approx(tau, rel=0.01)
    assert ep.time_left(r, 0.0, 0.0) == pytest.approx(r.tau_E_star_s)


def test_helium_radiation_follows_the_published_coefficient():
    """Ochs, Kolmes & Fisch 2025, Eq. 11: dP_B / P_B = 2.1 n_alpha / n_i (here with the balance's own formula)."""
    base = ep.solve("all to protons", 0.0)
    n_he = 0.01 * (ep.N_P + ep.N_B)
    plain = ep.pb0d.bremsstrahlung_eV_cm3_s
    n_e, T_e = ep.N_P + 5 * ep.N_B, 1e3 * base.T_e_keV
    ratio = plain(ep.N_P + 4 * n_he, ep.N_B, n_e + 2 * n_he, T_e, include_x2_erratum=False) / plain(ep.N_P, ep.N_B, n_e, T_e, include_x2_erratum=False)
    assert (ratio - 1.0) / 0.01 == pytest.approx(2.1, rel=0.15)


def test_helium_held_longer_costs_more_and_thermal_helium_leaving_takes_the_budget():
    base = ep.solve("all to protons", 0.0)
    times = [ep.solve("all to protons", ep.helium_per_cm3(t, base.P_F_W_cm3)).tau_E_star_s for t in (0.0, 0.27, 1.0, 2.4)]
    assert times == sorted(times) and times[1] == pytest.approx(175.0, rel=0.03) and times[3] == pytest.approx(491.0, rel=0.05)
    assert ep.time_left(base, 0.45, 0.0) is None                          # 15.6% leaves, the budget is 9.3%
    assert ep.time_left(base, 0.45, 0.5) == pytest.approx(996.0, rel=0.05)
    assert not ep.solve("no channelling", ep.helium_per_cm3(2.4, base.P_F_W_cm3)).ignited


def test_the_fast_proton_point_uses_the_papers_own_powers():
    """Ochs et al. 2022, eta = 1, chi = 1: P_F 1.23, P_B 1.02 W/cm^3, loss budget 17% of the fusion power, 66 s."""
    b = ep.best_published_case(0.0)
    assert b["margin"] == pytest.approx(0.171, abs=0.001)
    assert ep.best_case_time(0.0, 0.0) == pytest.approx(66.0)
    assert ep.best_case_time(0.0, 0.45) == pytest.approx(741.0, rel=0.03)            # thermal helium takes 15.6 of the 17.1%
    assert ep.best_case_time(1.0, 0.45) is None
    assert ep.best_case_time(0.0, 0.45, returned=0.5) == pytest.approx(121.0, rel=0.03)
    assert ep.best_case_time(1.0, 0.45, returned=0.5) == pytest.approx(241.0, rel=0.03)


def test_a_converter_on_all_the_end_loss_is_eq_36_with_the_helium_counted():
    assert ep.time_left_with_converter(66.0, 0.171, 0.0, 0.5) == pytest.approx(33.0)   # Ochs et al. 2022, Eq. 36, eta_B = 0
    assert ep.best_case_time(0.0, 0.45, eta_L=0.5) == pytest.approx(61.0, rel=0.03)
    assert ep.best_case_time(0.0, 0.45, eta_L=0.6) == pytest.approx(42.0, rel=0.03)
    assert ep.best_case_time(1.0, 0.45, eta_L=0.6) == pytest.approx(72.0, rel=0.03)
    assert ep.best_case_time(2.4, 0.45, eta_L=0.6) is None
    base = ep.solve("all to protons", 0.0)                                            # heat to thermal protons: far longer
    assert ep.time_left_with_converter(base.tau_E_star_s, base.margin_PL_over_PF, 0.45, 0.6) == pytest.approx(196.0, rel=0.05)
    none = ep.solve("no channelling", 0.0)
    assert ep.time_left_with_converter(none.tau_E_star_s, none.margin_PL_over_PF, 0.45, 0.6) is None
