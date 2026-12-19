"""The radiation cost of a heavy ion on the n = 3 wave: thresholds of the balance, fuel radiation, required time."""
from __future__ import annotations

import importlib.util
import math
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("heavy_ion_cost", ROOT / "scripts" / "estimate_stage3a_heavy_ion_cost.py")
hc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(hc)


def test_thresholds_are_the_first_row_with_a_good_state_and_the_first_with_nothing_else():
    rows = [{"per_cent_of_fuel_ions_in_the_charge_state": c, "states_reached_from_noise": s}
            for c, s in ((1e-4, ["n3+n5"]), (4e-4, ["n3+n5", "n3+n5+n13"]), (1e-3, ["n3+n5", "n5+n13"]),
                         (3e-3, ["n5+n13"]), (1e-2, ["n5+n13"]))]
    assert hc.thresholds(rows) == (4e-4, 3e-3)


def test_fuel_radiation_per_ion_is_the_textbook_formula_with_its_two_corrections():
    # 5.35e-37 n_e sum(n Z^2) sqrt(T_keV) W/m^3, times 1.344 (relativistic) plus electron-electron 0.84 / Z_eff
    textbook = 5.35e-37 * 4.6 * math.sqrt(150.0)
    assert hc.fuel_radiation_per_ion() == pytest.approx(textbook * (1.344 + 0.84 / 2.875), rel=0.02)


def test_required_time_reproduces_the_balance_of_f001_and_rises_with_radiation():
    base = hc.required_time(0.0)
    assert base["all to protons"] == pytest.approx(162.0, abs=3.0)        # F-001: 162-170 s
    assert base["all to boron"] == pytest.approx(235.0, abs=3.0)          # F-001: 235 s
    more = hc.required_time(0.05)
    assert more["no channelling"] is None                                 # no ignition without the channel
    assert more["all to protons"] > 1.3 * base["all to protons"]
    assert all(v is None for v in hc.required_time(0.20).values())
    assert hc.pb0d.bremsstrahlung_eV_cm3_s.__name__ == "bremsstrahlung_eV_cm3_s"   # the multiplier is taken off again
