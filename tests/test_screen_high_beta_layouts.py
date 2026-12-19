"""Tests for scripts/screen_high_beta_layouts.py (T-134)."""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import screen_high_beta_layouts as s  # noqa: E402


def test_beklemishev_2016_benchmark():
    b = s.beklemishev_benchmark()
    assert 1.5e-4 <= b["lambda_m"] <= 2.2e-4
    assert 0.07 <= b["tau_E"] <= 0.12
    assert 1.3e22 <= b["n_i"] <= 1.5e22


def test_kinetic_chaotic_scaling():
    # tau_n = R_v L a e B / (m_D v_i^2) = R_v L a e B / (2 T_i): linear in B, L, a, R_v; 1/T_i
    t = s.tau_n_kinetic_chaotic(50.0, 10.0, 30.0, 1.0, 2.0)
    assert math.isclose(t, 2.0 * 30.0 * 1.0 * s.E_CH * 10.0 / (2.0 * 50e3 * s.E_CH), rel_tol=1e-12)
    assert math.isclose(s.tau_n_kinetic_chaotic(100.0, 10.0, 30.0, 1.0, 2.0), t / 2, rel_tol=1e-12)


def test_mean_ion_mass():
    assert math.isclose(s.mean_ion_mass({"D": 0.5, "He3": 0.5}) / s.AMU, (2.0136 + 3.016) / 2, rel_tol=1e-12)


def test_internal_field_zero_at_beta_one():
    p = s.grid_params("DHe3_50_50", 1.0, 10.0, 0.0, "gain3.33")
    assert s.z._B_sync(p) == 0.0
    assert s.z._B_sync(s.grid_params("DHe3_50_50", 1.0, 10.0, 0.0, "gain3.33", sync="vacuum")) == 10.0


def test_wall_load_and_beta_one_point():
    r = s.solve_point("DHe3_50_50", 1.0, 10.0, 0.0, "gain3.33")
    assert r["status"] == "found" and r["P_S"] == 0.0
    assert math.isclose(r["wall_load_MW_m2"]["a2"], 2 * r["wall_load_MW_m2"]["a1"], rel_tol=1e-12)
    assert math.isclose(r["wall_load_MW_m2"]["a1"], r["P_fus"] / 2e6, rel_tol=1e-12)
    off = s.bubble_offer(r, 10.0)
    g = off["L30_a1_Rv2"]
    assert math.isclose(g["kinetic_chaotic"]["ratio"], g["kinetic_chaotic"]["tau_E"] / r["tau_E"], rel_tol=1e-12)


def test_regression_against_headlines():
    """beta 0.4, 10 T, k_ash 0, vacuum-field synchrotron (the headlines' setting) = committed headline values."""
    ref = json.loads((ROOT / "findings" / "zero_d_advanced_fuels.json").read_text())
    ref = ref["headlines_B10_beta0.4_Rw0.95"]["DHe3_50_50"]["clean"]
    expected = {"ignition": 1.6105, "gain1": 0.73686, "gain3.33": 1.2763}
    for t, v in expected.items():
        assert math.isclose(ref[t]["tau_E"], v, rel_tol=1e-4)
        r = s.regression_point(t)
        assert float(f"{r['tau_E']:.4g}") == float(f"{v:.4g}"), (t, r["tau_E"], v)


def test_driver_checkpoint_pause_resume(tmp_path, monkeypatch):
    """Tiny grid: the driver pauses (exit 3) after a unit cap, resumes from the checkpoint, and finishes."""
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.setattr(s, "FUELS", {"DHe3_50_50": s.FUELS["DHe3_50_50"]})
    monkeypatch.setattr(s, "BETAS", (1.0,))
    monkeypatch.setattr(s, "BS", (10.0,))
    monkeypatch.setattr(s, "K_ASH", {"0": 0.0})
    monkeypatch.setattr(s, "TARGETS", {"gain3.33": s.TARGETS["gain3.33"]})
    monkeypatch.setattr(s, "VACUUM_TARGETS", ("gain3.33",))
    phases = s.all_units()
    phases.pop("Regression (headlines, beta 0.4, vacuum sync)")
    monkeypatch.setattr(s, "all_units", lambda: phases)
    out = tmp_path / "out.json"
    assert s.main(["--out", str(out), "--max-units", "1"]) == 3
    part = json.loads(out.read_text())
    assert part["metadata"]["complete"] is False and part["metadata"]["units_done"] == 1
    assert s.main(["--out", str(out)]) == 0
    full = json.loads(out.read_text())
    assert full["metadata"]["complete"] is True and full["metadata"]["units_done"] == 2
    row = full["requirements"]["DHe3_50_50"]["beta1"]["B10"]["k_ash 0"]["gain3.33"]
    assert row["sync_internal"]["status"] == "found" and row["sync_vacuum"]["status"] == "found"
    assert row["sync_vacuum"]["tau_E"] >= row["sync_internal"]["tau_E"]
    assert "L30_a1_Rv2" in full["bubble_offer_beta1"]["DHe3_50_50"]["B10"]["k_ash 0"]["gain3.33"]
