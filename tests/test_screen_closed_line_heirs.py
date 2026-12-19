"""Tests for scripts/screen_closed_line_heirs.py (T-137) and the engine's optional consistent-ash flag."""
from __future__ import annotations

import importlib.util
import json
import math
import subprocess
import sys
from dataclasses import replace
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import screen_closed_line_heirs as c  # noqa: E402

z = c.z
PRE_CHANGE_COMMIT = "02ee094"   # engine before the ash_esc_consistent flag


# ---------------------------------------------------------------------------------------------------------------
# A1 regression (T-134 values to 1 %)
# ---------------------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("fuel,kn", c.A1_CASES)
def test_a1_regression_5T_recomputed(fuel, kn):
    r = c.run_unit(("solve", fuel, 1.0, 5.0, c.KASH[kn], {"fp": False}))
    ref = c.A1_REF[(fuel, kn)][1]
    assert r["status"] == "found"
    assert abs(r["tau_E"] / ref - 1.0) < 0.01, (fuel, kn, r["tau_E"], ref)


def test_a1_regression_all_fields_in_findings():
    f = ROOT / "findings" / "screen_closed_line_heirs.json"
    if not f.exists():
        pytest.skip("findings file not written yet")
    A1 = json.loads(f.read_text())["A1_beta1"]
    for (fuel, kn), refs in c.A1_REF.items():
        for B, ref in zip(c.A1_BS, refs):
            v = A1[f"{fuel}|k_ash {kn}"][f"B{B:g}"]["tau_E"]
            assert abs(v / ref - 1.0) < 0.01, (fuel, kn, B, v, ref)


# ---------------------------------------------------------------------------------------------------------------
# Consistent-ash flag: identity when off or at f_esc = 0
# ---------------------------------------------------------------------------------------------------------------
def _old_engine():
    try:
        src = subprocess.run(["git", "show", f"{PRE_CHANGE_COMMIT}:scripts/zero_d_advanced_fuels.py"], cwd=ROOT,
                             capture_output=True, text=True, timeout=30, check=True,
                             creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0)).stdout
    except Exception as exc:  # pragma: no cover
        pytest.skip(f"git not available: {exc}")
    return src


@pytest.fixture(scope="module")
def old(tmp_path_factory):
    d = tmp_path_factory.mktemp("old_engine")
    path = d / "zero_d_old.py"
    path.write_text(_old_engine(), encoding="utf-8")
    spec = importlib.util.spec_from_file_location("zero_d_old", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["zero_d_old"] = mod          # dataclasses look the module up while building Params
    spec.loader.exec_module(mod)
    yield mod
    sys.modules.pop("zero_d_old", None)


POINTS = [dict(fuel="DHe3", x_He3=1.0, tritium="a", k_T=1.0, k_ash=8.0 / 3.0, f_esc=0.0),
          dict(fuel="DHe3", x_He3=1.0, tritium="a", k_T=1.0, k_ash=8.0 / 3.0, f_esc=0.26),
          dict(fuel="DHe3", x_He3=1.0, tritium="a", k_T=1.0, k_ash=8.0 / 3.0, f_esc=0.26, fast_pressure=True),
          dict(fuel="catDD", tritium="b", k_ash=8.0 / 3.0, f_esc=0.1),
          dict(fuel="catDD", tritium="a", k_T=1.0, k_ash=2.0, f_esc=0.0, f_imp=0.005)]


@pytest.mark.parametrize("kw", POINTS)
def test_flag_off_bit_identical_to_pre_change_engine(old, kw):
    common = dict(T_i=70.0, T_e=65.0, B=5.0, beta=1.0, R_w=0.95, sync_internal_field=True)
    new = z.required_tau_Te_fixed(z.Params(**common, **kw), ("gain", 3.33))
    ref = old.required_tau_Te_fixed(old.Params(**common, **kw), ("gain", 3.33))
    assert new == ref


@pytest.mark.parametrize("kw", [p for p in POINTS if p["f_esc"] == 0.0])
def test_flag_on_at_zero_escape_bit_identical(kw):
    common = dict(T_i=70.0, T_e=65.0, B=5.0, beta=1.0, R_w=0.95, sync_internal_field=True)
    a = z.required_tau_Te_fixed(z.Params(**common, **kw), ("gain", 3.33))
    b = z.required_tau_Te_fixed(z.Params(**common, **kw, ash_esc_consistent=True), ("gain", 3.33))
    assert a == b


def test_flag_off_optimised_point_bit_identical(old):
    p_new = c.params("DHe3_50_50", 1.0, 5.0, 8.0 / 3.0, f_esc=0.26)
    base, _ = old.HEADLINE_FUELS["DHe3_50_50"]
    eth, eh, edc = old.PLANTS["A"]
    p_old = replace(base, B=5.0, beta=1.0, R_w=0.95, a=1.0, Te_mode="self", eta_th=eth, eta_h=eh, eta_dc=edc,
                    k_ash=8.0 / 3.0, f_imp=0.0, sync_internal_field=True, f_esc=0.26)
    a = z.optimise_Ti(p_new, ("gain", 3.33), 25.0, 190.0, n_grid=12)
    b = old.optimise_Ti(p_old, ("gain", 3.33), 25.0, 190.0, n_grid=12)
    assert a["tau_E"] == b["tau_E"] and a["T_i"] == b["T_i"] and a["T_e"] == b["T_e"]


def test_flag_on_scales_ash_source():
    p = z.Params(fuel="DHe3", x_He3=1.0, tritium="a", k_T=1.0, k_ash=8.0 / 3.0, f_esc=0.26, T_i=70.0, T_e=65.0)
    sv = z._sv_all(p)
    n0 = z._composition(p, 1e20, 2.0, sv)
    n1 = z._composition(replace(p, ash_esc_consistent=True), 1e20, 2.0, sv)
    assert math.isclose(n1["alpha"], 0.74 * n0["alpha"], rel_tol=1e-12)
    assert math.isclose(n1["p"], 0.74 * n0["p"], rel_tol=1e-12)
    assert n1["D"] == n0["D"] and n1["He3"] == n0["He3"] and n1["T"] == n0["T"]


# ---------------------------------------------------------------------------------------------------------------
# Geometry and offered laws
# ---------------------------------------------------------------------------------------------------------------
def test_gyroradii_conventions():
    assert abs(c.bk.gyroradius_D(66.8, 5.0) / 0.0106 - 1.0) < 0.01
    assert abs(c.rho_proton(5.0) / 0.111 - 1.0) < 0.01


def test_thin_shell_geometry():
    rho = c.bk.gyroradius_D(66.8, 5.0)
    assert abs(c.thin_shell(1.0, rho, 5.0, "k", 2.8)["r_1"] / 0.244 - 1.0) < 0.01
    assert abs(c.thin_shell(1.0, rho, 5.0, "k", 4.4)["r_1"] / 0.305 - 1.0) < 0.01
    g = c.thin_shell(1.0, rho, 5.0, "proton")
    assert abs(g["r_1"] / 0.47 - 1.0) < 0.02
    assert abs(g["beta_mean"] - 0.64) < 0.01
    k = c.thin_shell(1.0, rho, 5.0, "k", 3.5)
    assert math.isclose(k["k"], 3.5, rel_tol=1e-12)
    assert math.isclose(k["Delta"], 2.0 * 3.5 * rho, rel_tol=1e-12)
    assert math.isclose(k["r_s"] ** 2, 1.0 + k["r_1"] ** 2, rel_tol=1e-12)


def test_lsx_fit_sanity():
    """B 0.76 T, deuterium, r_s 0.143 m, 750-1500 eV: 100-300 microseconds (source table lists 108 for LSX)."""
    for T_eV in (750.0, 1000.0, 1500.0):
        t = c.tau_lsx(0.143, c.bk.gyroradius_D(T_eV / 1e3, 0.76))
        assert 100e-6 <= t <= 300e-6, (T_eV, t)


def test_classical_hand_values():
    assert abs(c.tau_classical_chair(3.5, 94.0, 1.0) / 165.0 - 1.0) < 0.02
    assert abs(c.tau_classical_slab(3.5, 1.0) / 19.8 - 1.0) < 0.02


def test_empirical_and_dipole_laws_hand_values():
    rho = c.bk.gyroradius_D(66.0, 5.0)                    # about 1.05 cm
    D = c.D_empirical(rho)
    assert math.isclose(D, 12.5 * rho * 100, rel_tol=1e-12)
    assert 4.0e-3 < c.tau_emp_frc(1.0, rho) < 6.0e-3       # chair's 4.8 ms at 1 m, 5 T
    assert 5.0e-3 < c.tau_lsx(1.0, rho) < 7.0e-3           # chair's 6.0 ms
    assert math.isclose(c.tau_bohm(1.0, 40.0, 2.0), 16.0 * 2.0 / 40e3, rel_tol=1e-12)
    assert math.isclose(c.tau_gyrobohm(1.0, 40.0, 2.0, 0.01), 2.0 / (0.01 * 40e3), rel_tol=1e-12)


def test_tandem_unity_3GW():
    t134 = json.loads((ROOT / "findings" / "screen_high_beta_layouts.json").read_text())
    t = c.tandem_table(t134)
    case = t["3GW_Rv4_a_over_rho50"]
    assert math.isclose(case["bare"], 0.00408, rel_tol=1e-9)
    assert abs(case["x_unity"] - math.log(1.0 / 0.0041)) < 0.01
    assert abs(case["x_unity"] - 5.5) < 0.01
    assert math.isclose(case["x"]["5.5"], case["bare"] * math.exp(5.5), rel_tol=1e-12)
    g = t["B5|L30_a1_Rv2"]
    assert math.isclose(g["bare"] * math.exp(g["x_unity"]), 1.0, rel_tol=1e-12)


# ---------------------------------------------------------------------------------------------------------------
# Driver: pause and resume (temporary OPENTRAP_HOME; never the real console)
# ---------------------------------------------------------------------------------------------------------------
def test_driver_checkpoint_pause_resume(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    units = [(f"A3|Ti{T:g}|k0|fp0", f"A3 {T:g}", ("fixedTi", T, 0.0, False)) for T in (68.0, 90.0)]
    monkeypatch.setattr(c, "phases", lambda values: [("A3 fixed T_i", units)])
    out = tmp_path / "out.json"
    assert c.main(["--out", str(out), "--max-units", "1"]) == 3
    part = json.loads(out.read_text())
    assert part["metadata"]["complete"] is False and part["metadata"]["units_done"] == 1
    assert c.main(["--out", str(out)]) == 0
    full = json.loads(out.read_text())
    assert full["metadata"]["complete"] is True and full["metadata"]["units_done"] == 2
    row = full["A3_fixed_Ti"]["k_ash 0|fp0"]["90"]
    assert row["tau_E"] > 0 and row["N_req"] == pytest.approx(row["tau_E"] / row["tau_D"], rel=1e-3)
