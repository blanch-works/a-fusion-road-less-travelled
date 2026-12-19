"""Tests of the S6a alpha-channel driver and reading (``scripts/run_stage3a_alpha_channel.py``,
``scripts/analyse_stage3a_alpha_channel.py``); CPU only, ``--quick``."""
from __future__ import annotations

import importlib.util
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from opentrap.alpha_channel import ALPHA_SAMPLING_T_EV, BRANCHES_R5_L10

TESTS_DIR = Path(__file__).resolve().parent
ROOT = TESTS_DIR.parent
DRIVER = ROOT / "scripts" / "run_stage3a_alpha_channel.py"
ANALYSIS = ROOT / "scripts" / "analyse_stage3a_alpha_channel.py"
SRC_DIR = ROOT / "src"
MEV = 1.0e6 * 1.602176634e-19


def _load(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


AN = _load(ANALYSIS, "analyse_stage3a_alpha_channel")


def _env(home: Path) -> dict[str, str]:
    env = os.environ.copy()
    env["OPENTRAP_HOME"] = str(home)
    env["PYTHONPATH"] = str(SRC_DIR)
    return env


def _run_driver(tmp: Path, *extra: str) -> subprocess.CompletedProcess:
    cmd = [sys.executable, str(DRIVER), "--quick", "--device", "cpu", "--out", str(tmp / "out.json"),
           "--raw-dir", str(tmp / "raw"), *extra]
    return subprocess.run(cmd, env=_env(tmp / "ot_home"), capture_output=True, text=True, timeout=180)


# ----------------------------------------------------------------------------------------------
# 1. branch table against the axial-mode survey
# ----------------------------------------------------------------------------------------------

def test_branch_table_matches_the_axial_mode_survey():
    d = json.loads((ROOT / "findings" / "stage3a_axial_modes.json").read_text(encoding="utf-8"))
    for name, b in BRANCHES_R5_L10.items():
        matched = False
        for e in d["part_b_axial_modes"]:
            if (e["case"], e["electron_model"], e["harmonic_n"]) != ("mirror_R5_flat", "cutoff_c", b["harmonic_n"]):
                continue
            modes = [m for m in e.get("modes_by_L", {}).get("10.0", []) if m["gamma_over_Omp"] > 0.0]
            if not modes:
                continue
            m = max(modes, key=lambda m_: m_["gamma_over_Omp"])
            if (abs(m["omega_re_over_Omp"] - b["omega_over_Omp"]) < 2e-5 and abs(m["sigma_z_m"] - b["sigma_z"]) < 3e-3
                    and abs(e["k_perp_rho_p"] - b["k_perp_rho_p"]) < 2e-3):
                matched = True
        assert matched, name


# ----------------------------------------------------------------------------------------------
# 2. birth weights
# ----------------------------------------------------------------------------------------------

def test_birth_weights_reproduce_the_flat_secondary_spectrum_and_isotropy():
    rng = np.random.default_rng(7)
    n = 200000
    T_s = ALPHA_SAMPLING_T_EV * 1.602176634e-19
    K = T_s * rng.gamma(2.0, size=n)
    u_lo, u_hi = 0.2 ** 2 / 1.04, 4.0 / 5.0
    u = rng.uniform(u_lo, u_hi, size=n)
    p = np.sqrt(u / (1.0 - u))
    w = AN.birth_weights(K, p, "flat_secondary", ALPHA_SAMPLING_T_EV)
    assert w.sum() == pytest.approx(1.0, rel=1e-12) and np.all(w >= 0.0)
    assert float(np.sum(w * K)) / MEV == pytest.approx(2.90, rel=0.02)
    xi = p / np.sqrt(1.0 + p * p)
    assert float(np.sum(w * xi)) == pytest.approx(0.5 * (math.sqrt(u_lo) + math.sqrt(u_hi)), rel=0.01)
    assert AN.effective_sample_size(w) > 1000.0


# ----------------------------------------------------------------------------------------------
# 3. ejection summary on six hand-made ions
# ----------------------------------------------------------------------------------------------

def test_ejection_summary_on_six_ions():
    M = 32
    # ions: 0, 1, 4 ejected; 2, 3 ran out of passes; 5 stopped at the step cap
    K0 = np.array([3.0, 2.0, 4.0, 1.0, 1.5, 2.5])
    Kpar0 = np.array([0.4, 0.2, 1.0, 0.1, 0.5, 0.3])
    K_end = np.array([0.8, 0.3, 3.5, 1.2, 0.6, 2.0])
    Kpar_end = np.array([0.65, 0.25, 1.0, 0.1, 0.5, 0.3])
    W2 = np.array([-1.0, -0.5, -0.2, 0.1, -0.3, 0.0])
    lost = np.array([10, 20, -1, -1, 5, -1])
    n_cross = np.array([10, 20, M, M, 5, 7])
    d = {"K0": K0 * MEV, "Kpar0": Kpar0 * MEV, "K_end": K_end * MEV, "Kpar_end": Kpar_end * MEV, "W2_end": W2 * MEV,
         "lost": lost, "n_cross": n_cross, "n_step": np.array([5, 5, 5, 5, 5, 100]),
         "step_cap": np.array([100] * 6), "m_end": np.where(lost >= 0, lost, n_cross),
         "t_end": np.array([1e-3, 2e-3, 9e-3, 9e-3, 3e-3, 4e-3]), "i_v": np.arange(6), "m_cross": M}
    w = np.array([0.1, 0.2, 0.15, 0.25, 0.1, 0.2])
    s = AN.ejection_summary(d, w, 5.0)
    assert s["frac_ejected"] == pytest.approx(0.4)
    assert s["frac_survived_full_time"] == pytest.approx(0.2)
    assert s["frac_out_of_passes"] == pytest.approx(0.4)
    # given_all = sum w (K0 - K_end) / sum w K0
    num = 0.1 * 2.2 + 0.2 * 1.7 + 0.15 * 0.5 + 0.25 * (-0.2) + 0.1 * 0.9 + 0.2 * 0.5     # 0.775
    den = 0.1 * 3.0 + 0.2 * 2.0 + 0.15 * 4.0 + 0.25 * 1.0 + 0.1 * 1.5 + 0.2 * 2.5      # 2.2
    assert s["given_all"] == pytest.approx(num / den)
    assert s["given_ejected"] == pytest.approx((0.22 + 0.34 + 0.09) / (0.3 + 0.4 + 0.15))
    # pred_all: K_perp0 - K_par0 / 4 = 2.5, 1.75, 2.75, 0.875, 0.875, 2.125
    pn = 0.1 * 2.5 + 0.2 * 1.75 + 0.15 * 2.75 + 0.25 * 0.875 + 0.1 * 0.875 + 0.2 * 2.125
    assert s["pred_all"] == pytest.approx(pn / den)
    # w2 share: sum w W2 / sum w (K_end - K0)
    assert s["w2_share_all"] == pytest.approx((-0.1 - 0.1 - 0.03 + 0.025 - 0.03 + 0.0) / (-num))
    assert s["mean_dK_MeV"] == pytest.approx(-num)                          # weights sum to 1
    assert s["mean_W2_MeV"] == pytest.approx(-0.1 - 0.1 - 0.03 + 0.025 - 0.03)
    # overshoot K_par_end / 4 - K_perp_end of the ejected ions: 0.0125, 0.0125, 0.025
    assert s["overshoot_mean_MeV"] == pytest.approx((0.1 * 0.0125 + 0.2 * 0.0125 + 0.1 * 0.025) / 0.4)
    assert s["overshoot_max_MeV"] == pytest.approx(0.025)
    assert s["t_eject_median_ms"] == pytest.approx(2.0)                      # weights 0.1 @1, 0.1 @3, 0.2 @2
    assert s["mean_K0_MeV"] == pytest.approx(den)
    assert s["given_all_se"] > 0.0


def test_time_curves_on_three_ions():
    # passes 0, 1, 2, 4, 8 decimated; dt = 0.01 s, t_max = 1 s, grid 0, 0.25, 0.5, 0.75, 1
    # ion 0 ejected early (pass 2, t = 0.2), ion 1 late (pass 8, t = 0.9), ion 2 never (followed to t = 1)
    d = {"t_max": 1.0, "dt": 0.01, "m_dec": np.array([0, 1, 2, 4, 8]),
         "K0": np.array([3.0, 2.0, 1.0]), "lost": np.array([2, 8, -1]), "t_end": np.array([0.2, 0.9, 1.0]),
         "s_dec": np.array([[0, 10, 20, 20, 20], [0, 15, 30, 60, 90], [0, 20, 40, 80, 100]]),
         "k_dec": np.array([[3.0, 2.8, 2.5, 2.5, 2.5], [2.0, 1.9, 1.8, 1.5, 1.0], [1.0, 1.1, 1.2, 1.3, 1.4]]),
         "w2_dec": np.array([[0.0, -0.1, -0.3, -0.3, -0.3], [0.0, 0.0, -0.05, -0.2, -0.4], [0.0, 0.05, 0.1, 0.1, 0.2]])}
    w = np.array([0.5, 0.3, 0.2])
    c = AN.time_curves(d, w, n_t=4)
    den = 0.5 * 3.0 + 0.3 * 2.0 + 0.2 * 1.0                                  # 2.3
    np.testing.assert_allclose(c["t_ms"], [0.0, 250.0, 500.0, 750.0, 1000.0])
    np.testing.assert_allclose(c["survival"], [1.0, 0.5, 0.5, 0.5, 0.2])
    # t = 0.25: K = 2.5 (ion 0 at its end), 1.9 (pass 1 of ion 1), 1.1 (pass 1 of ion 2)
    assert c["dK_over_K0"][1] == pytest.approx((0.5 * -0.5 + 0.3 * -0.1 + 0.2 * 0.1) / den)
    assert c["W2_over_K0"][1] == pytest.approx((0.5 * -0.3 + 0.3 * 0.0 + 0.2 * 0.05) / den)
    # t = 0.5: ion 1 at pass 2 (1.8), ion 2 at pass 2 (1.2)
    assert c["dK_over_K0"][2] == pytest.approx((0.5 * -0.5 + 0.3 * -0.2 + 0.2 * 0.2) / den)
    assert c["W2_over_K0"][2] == pytest.approx((0.5 * -0.3 + 0.3 * -0.05 + 0.2 * 0.1) / den)
    # t = 1: every ion at its end
    assert c["dK_over_K0"][4] == pytest.approx((0.5 * -0.5 + 0.3 * -1.0 + 0.2 * 0.4) / den)
    assert c["W2_over_K0"][4] == pytest.approx((0.5 * -0.3 + 0.3 * -0.4 + 0.2 * 0.2) / den)
    assert c["median_ejection_time_ms"] == pytest.approx(250.0)
    d["lost"] = np.array([-1, -1, -1])
    assert AN.time_curves(d, w, n_t=4)["median_ejection_time_ms"] is None


# ----------------------------------------------------------------------------------------------
# 4. driver end to end (quick, CPU) and the reading on its output
# ----------------------------------------------------------------------------------------------

@pytest.fixture(scope="module")
def quick_run(tmp_path_factory: pytest.TempPathFactory) -> Path:
    tmp = tmp_path_factory.mktemp("alpha_driver")
    (tmp / "ot_home").mkdir()
    r = _run_driver(tmp)
    assert r.returncode == 0, f"rc={r.returncode}\n{r.stdout}\n{r.stderr}"
    return tmp


def test_quick_run_writes_all_parts(quick_run: Path) -> None:
    d = json.loads((quick_run / "out.json").read_text(encoding="utf-8"),
                   parse_constant=lambda s: pytest.fail(s))
    assert d["complete"] is True
    assert set(d["units"]) == {"A:n3", "A:n5", "A:n13", "D:p", "D:B11", "E:long", "E:short"}
    assert all(u["done"] for u in d["units"].values())
    assert d["metadata"]["second_wave"]["k_rel"] == pytest.approx(7.882 / 4.511)
    assert "axial profile" in d["metadata"]["second_wave_note"]
    assert len(d["units"]["D:p"]["members"]) == 2
    assert [m["label"] for m in d["units"]["E:long"]["members"]] == ["a6", "a6_w6"]
    assert [m["label"] for m in d["units"]["E:short"]["members"]] == ["a12"]
    for u in ("E:long", "E:short"):
        for m in d["units"][u]["members"]:
            assert m["n_ions"] == 32 and m["n_lost"] + m["n_survived_full_time"] + m["n_out_of_passes"] == 32
    raw = sorted((quick_run / "raw").glob("*.npz"))
    assert len(raw) == 10
    drv = _load(DRIVER, "run_stage3a_alpha_channel")
    b = drv.load_result(quick_run / "raw" / "E_long__a6_w6.npz")
    np.testing.assert_array_equal(b["m_dec"], [0, 1, 2, 4, 8, 16, 32])
    assert b["k_dec"].shape == (32, 7) and np.allclose(b["k_dec"][:, 0], b["K0"])
    assert b["a2"] == 6.0 and b["t_max"] == pytest.approx(20e-6) and b["steps_per_Tp"] == 70
    assert b["max_steps"] == round(20e-6 / b["dt"])
    assert np.all(b["n_step"] <= b["max_steps"]) and np.all(b["s_dec"][:, -1] * b["dt"] <= 20e-6 * (1 + 1e-9))
    col = np.searchsorted(b["m_dec"], np.minimum(b["m_end"], 32))
    exact = b["m_dec"][col] == b["m_end"]                                   # end pass is itself a decimated pass
    rows = np.arange(32)
    assert np.allclose(b["k_dec"][rows[exact], col[exact]], b["K_end"][exact])
    assert np.allclose(b["k_dec"][:, -1], b["K_end"]) and np.allclose(b["s_dec"][:, -1] * b["dt"], b["t_end"])


def test_rerun_recomputes_nothing_and_reading_runs(quick_run: Path) -> None:
    files = sorted((quick_run / "raw").glob("*.npz"))
    before = {f.name: f.stat().st_mtime_ns for f in files}
    ck = quick_run / "out.checkpoint.jsonl"
    ck_before = ck.read_text(encoding="utf-8")
    r = _run_driver(quick_run)
    assert r.returncode == 0, r.stderr
    assert {f.name: f.stat().st_mtime_ns for f in sorted((quick_run / "raw").glob("*.npz"))} == before
    assert ck.read_text(encoding="utf-8") == ck_before

    out = quick_run / "reading.json"
    r = subprocess.run([sys.executable, str(ANALYSIS), "--raw-dir", str(quick_run / "raw"), "--out", str(out)],
                       env=_env(quick_run / "ot_home"), capture_output=True, text=True, timeout=180)
    assert r.returncode == 0, r.stdout + r.stderr
    rd = json.loads(out.read_text(encoding="utf-8"))
    assert set(rd["A"]) == {"n3", "n5", "n13"}
    assert set(rd["E"]) == {"E:long a6", "E:long a6_w6", "E:short a12"}
    row = rd["E"]["E:long a6_w6"]
    assert set(row["by_kind"]) == {"flat_secondary", "delta_2p9", "end_peaked"}
    tc = row["by_kind"]["flat_secondary"]["time_curves"]
    assert len(tc["survival"]) == 41 and tc["survival"][0] == 1.0
    assert set(rd["D"]) == {"p", "B11"}


def test_pause_flag_exits_3_without_output(tmp_path: Path) -> None:
    (tmp_path / "ot_home").mkdir()
    (tmp_path / "ot_home" / "PAUSE").write_text("", encoding="utf-8")
    r = _run_driver(tmp_path)
    assert r.returncode == 3, r.stdout + r.stderr
    assert not (tmp_path / "out.json").exists()
