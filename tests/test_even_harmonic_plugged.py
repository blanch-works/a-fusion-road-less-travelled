"""A wave at an even alpha harmonic in a plugged cell (scripts/check_stage3a_even_harmonic_plugged.py)."""
import importlib.util
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("even_harmonic", REPO / "scripts" / "check_stage3a_even_harmonic_plugged.py")
eh = importlib.util.module_from_spec(_spec)
sys.modules["even_harmonic"] = eh
_spec.loader.exec_module(eh)


@pytest.fixture(scope="module")
def roots():
    return eh.open_mirror_roots(harmonics=(8, 6))


def test_the_open_mirror_drives_the_even_harmonics_just_below_their_proton_layer(roots):
    for n, m in ((8, 4), (6, 3)):
        r = roots[n]
        assert r["alpha_work"] < 0.0 and r["gamma_over_Omp"] > 0.0
        assert 1.004 < r["omega_re_over_Omp"] / m < 1.010          # the proton harmonic m sits 0.5 to 1% higher in field
        assert abs(r["electron_work"]) < 1e-4 * abs(r["alpha_work"])


def test_held_helium_takes_the_wave_and_a_fast_pump_gives_it_to_the_protons(roots):
    held = eh.plugged_case(roots, 2.4)
    fast = eh.plugged_case(roots, 0.054)
    for n in ("8", "6"):
        assert held["modes"][n]["over_open_mirror_drive"] > 10.0              # absorbs: tens of times the open-mirror drive
        assert held["modes"][n]["share_of_the_wave_power_to_protons"] < 0.15
        assert abs(fast["modes"][n]["over_open_mirror_drive"]) < 0.1
        assert fast["modes"][n]["share_of_the_wave_power_to_protons"] > 0.95
