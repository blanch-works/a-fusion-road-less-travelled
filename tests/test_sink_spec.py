"""What the cold end of the alpha channel has to do (scripts/estimate_stage3a_sink_spec.py)."""
import importlib.util
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("sink_spec", REPO / "scripts" / "estimate_stage3a_sink_spec.py")
ss = importlib.util.module_from_spec(_spec)
sys.modules["sink_spec"] = ss
_spec.loader.exec_module(ss)


def test_without_waves_the_ledger_closes_and_collisions_share_the_energy():
    r = ss.solve(band_MeV=None, tau_pump_s=0.1)
    assert abs(r["ledger_residual_MeV"]) < 1e-9 * r["birth_energy_MeV"]
    assert r["alphas_out_per_alpha_born"] == pytest.approx(1.0, abs=1e-9)
    assert abs(r["share_to_waves"]) < 1e-12
    assert r["sum_of_partners_over_total"] == pytest.approx(1.0, abs=0.02)      # three single-partner operators against the full one
    assert 0.12 < r["share_to_electrons"] < 0.19 and r["share_to_protons"] > r["share_to_boron"] > r["share_to_electrons"]
    assert r["birth_energy_MeV"] == pytest.approx(2.9, abs=0.05)


def test_helium_left_alone_ends_at_the_ion_temperature():
    """With a very slow sink the held helium is a Maxwellian at the ion temperature: mean energy 3/2 T = 0.45 MeV
    (the electrons at 150 keV pull it down a little; the second it spends slowing down pulls the mean up)."""
    r = ss.solve(band_MeV=None, tau_pump_s=300.0, pump_below_MeV=None)
    assert r["mean_energy_held_MeV"] == pytest.approx(0.45, rel=0.05)
    assert abs(r["ledger_residual_MeV"]) < 1e-6


def test_waves_that_do_not_reach_the_sink_pay():
    r = ss.solve(band_MeV=(1.5, 5.0), tau_wave_s=0.03, tau_pump_s=0.01)
    assert r["share_to_waves"] < -0.5 and abs(r["ledger_residual_MeV"]) < 1e-7


def test_a_fast_sink_below_half_an_MeV_lets_the_waves_gain_and_a_slow_one_does_not():
    fast = ss.solve(band_MeV=(0.3, 5.0), tau_wave_s=0.01, tau_pump_s=0.003)
    assert 0.65 < fast["share_to_waves"] < 0.78 and fast["share_to_electrons"] < 0.05
    assert 0.3 < fast["exit_energy_MeV"] < 0.45 and fast["helium_per_cent_of_fuel_ions"] < 0.5
    mid = ss.solve(band_MeV=(0.3, 5.0), tau_wave_s=0.01, tau_pump_s=0.01)
    slow = ss.solve(band_MeV=(0.3, 5.0), tau_wave_s=0.01, tau_pump_s=0.03)
    assert fast["share_to_waves"] > mid["share_to_waves"] > 0.3 and slow["share_to_waves"] < 0.0


def test_slow_waves_lose_the_race_with_the_drag():
    shares = [ss.solve(band_MeV=(0.3, 5.0), tau_wave_s=t, tau_pump_s=0.003)["share_to_waves"] for t in (0.01, 0.1, 1.0)]
    assert shares[0] > shares[1] > 0.4 and shares[2] < 0.0


def test_a_blind_sink_takes_the_birth_energy_out():
    r = ss.solve(band_MeV=(0.3, 5.0), tau_wave_s=0.01, tau_pump_s=0.054, pump_below_MeV=None)
    assert r["share_to_waves"] < 0.0 and r["share_leaving"] > 1.0


def test_the_grid_is_fine_enough():
    a = ss.solve(band_MeV=(0.3, 5.0), tau_wave_s=0.01, tau_pump_s=0.003, n_x=600)
    b = ss.solve(band_MeV=(0.3, 5.0), tau_wave_s=0.01, tau_pump_s=0.003, n_x=1200)
    assert a["share_to_waves"] == pytest.approx(b["share_to_waves"], abs=0.01)
