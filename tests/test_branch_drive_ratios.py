"""Tests of ``scripts/tabulate_branch_drive_ratios.py`` on a synthetic mode file."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

_PATH = Path(__file__).resolve().parents[1] / "scripts" / "tabulate_branch_drive_ratios.py"
_spec = importlib.util.spec_from_file_location("tabulate_branch_drive_ratios", _PATH)
tb = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(tb)


def _mode(gamma, alpha, e, ion=0.0):
    return {"gamma_over_Omp": gamma, "rates_res_over_Omp": {"alpha": alpha, "e": e, "p": 0.0, "B11": 0.0},
            "electron_irreversible_share": e / max(-alpha, 1e-300), "ion_irreversible_share": ion}


def _entry(case, n, model, modes_by_length):
    return {"case": case, "harmonic_n": n, "electron_model": model, "k_perp_rho_p": 5.0, "modes_by_L": modes_by_length}


def test_table_takes_the_fastest_unstable_mode_and_skips_what_is_not_a_drive(tmp_path: Path):
    data = {"part_b_axial_modes": [
        _entry("mirror_R5_flat", 5, "a", {"5.0": [_mode(1e-3, -2.0, 1e-3), _mode(4e-3, -3.0, 1e-3)], "10.0": [_mode(-1e-3, -1.0, 1e-3)]}),
        _entry("mirror_R5_flat", 5, "b", {"5.0": [_mode(2e-3, -1.0, 1e-3)]}),
        _entry("mirror_R5_flat", 13, "a", {"5.0": [_mode(3e-3, -6.0, 1e-4)]}),
        _entry("mirror_R5_flat", 3, "a", {"5.0": [_mode(1e-3, +0.5, 1e-3)]}),          # resonant alpha term damps: skipped
        _entry("ring_2p9_true", 7, "a", {"5.0": [_mode(9e-3, -9.0, 1e-9)]}),           # not a mirror case: ignored
    ]}
    f = tmp_path / "modes.json"
    f.write_text(json.dumps(data), encoding="utf-8")
    res = tb.tabulate(f)
    assert set(res["cases"]) == {"R5-L5"}                                               # nothing unstable at 10 m
    c = res["cases"]["R5-L5"]
    assert set(c["branches"]) == {"5", "13"}
    b5 = c["branches"]["5"]
    assert b5["drive_over_electron_damping_max"] == pytest.approx(3000.0)               # the mode with the larger growth rate
    assert b5["drive_over_electron_damping_min"] == pytest.approx(1000.0) and b5["gamma_over_Omp_max"] == pytest.approx(4e-3)
    assert c["branches"]["13"]["drive_over_electron_damping_max"] == pytest.approx(6e4)
    assert c["resonant_branch_n"] == 5 and c["resonant_over_strongest_competitor"] == pytest.approx(0.05)
    assert [s["harmonic_n"] for s in res["skipped"]] == [3]
