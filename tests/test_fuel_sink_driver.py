"""Tests of the S6a fuel-sink driver and reading (``scripts/run_stage3a_fuel_sink.py``,
``scripts/analyse_stage3a_fuel_sink.py``); CPU only, ``--quick``."""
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

TESTS_DIR = Path(__file__).resolve().parent
ROOT = TESTS_DIR.parent
DRIVER = ROOT / "scripts" / "run_stage3a_fuel_sink.py"
ANALYSIS = ROOT / "scripts" / "analyse_stage3a_fuel_sink.py"
SRC_DIR = ROOT / "src"


def _load(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


AN = _load(ANALYSIS, "analyse_stage3a_fuel_sink")


def _env(home: Path) -> dict[str, str]:
    env = os.environ.copy()
    env["OPENTRAP_HOME"] = str(home)
    env["PYTHONPATH"] = str(SRC_DIR)
    env["CUDA_VISIBLE_DEVICES"] = "-1"            # CPU tests never touch the GPU (it may be running a campaign)
    return env


def _run(tmp: Path, *extra: str) -> subprocess.CompletedProcess:
    (tmp / "ot_home").mkdir(parents=True, exist_ok=True)
    cmd = [sys.executable, str(DRIVER), "--quick", "--device", "cpu", "--out", str(tmp / "out.json"),
           "--raw-dir", str(tmp / "raw"), *extra]
    return subprocess.run(cmd, env=_env(tmp / "ot_home"), capture_output=True, text=True, timeout=180)


@pytest.fixture(scope="module")
def quick_run(tmp_path_factory: pytest.TempPathFactory) -> Path:
    tmp = tmp_path_factory.mktemp("fuel_sink")
    r = _run(tmp)
    assert r.returncode == 0, f"rc={r.returncode}\n{r.stdout}\n{r.stderr}"
    return tmp


EXPECTED_FILES = {
    "n13_p__a=7.npz", "n13_p__a=10.npz", "n13_B11__a=10.npz", "n13_B11__a=15.npz", "n13_p_zcut9__a=15.npz",
    "n5_p__a=1.npz", "n5_p__a=2.npz",
}


def test_quick_run_files_and_resume(quick_run: Path) -> None:
    files = sorted((quick_run / "raw").glob("*.npz"))
    assert {f.name for f in files} == EXPECTED_FILES
    d = json.loads((quick_run / "out.json").read_text(encoding="utf-8"), parse_constant=lambda s: pytest.fail(s))
    assert d["complete"] is True and set(d["units"]) == {"n13:p", "n13:B11", "n13:p:zcut9", "n5:p"}
    drv = _load(DRIVER, "run_stage3a_fuel_sink")
    r = drv.load_result(quick_run / "raw" / "n13_p_zcut9__a=15.npz")
    assert r["z_cut_over_sigma"] == 9.0 and r["species"] == "p" and r["density"] == 8.5e19
    assert r["k_hist"].shape == (16, 5) and r["k_hist"].dtype == np.float64 and r["kpar_hist"].shape == (16, 5)
    assert r["twin"].shape == (16,) and r["steps_per_Tp"] == 560 and r["m_cross"] == 4

    before = {f.name: f.stat().st_mtime_ns for f in files}
    ck = quick_run / "out.checkpoint.jsonl"
    ck_before = ck.read_text(encoding="utf-8")
    rr = _run(quick_run)
    assert rr.returncode == 0, rr.stderr
    assert {f.name: f.stat().st_mtime_ns for f in sorted((quick_run / "raw").glob("*.npz"))} == before
    assert ck.read_text(encoding="utf-8") == ck_before

    out = quick_run / "reading.json"
    ra = subprocess.run([sys.executable, str(ANALYSIS), "--raw-dir", str(quick_run / "raw"), "--out", str(out)],
                        env=_env(quick_run / "ot_home"), capture_output=True, text=True, timeout=120)
    assert ra.returncode == 0, ra.stdout + ra.stderr
    rd = json.loads(out.read_text(encoding="utf-8"))
    assert [row["a"] for row in rd["units"]["n13:p"]["rows"]] == [7.0, 10.0]
    assert rd["units"]["n13:p"]["rows"][1]["exponent_P_bulk"] is not None
    assert len(rd["units"]["n13:p:zcut9"]["controls"]) == 1


def test_unit_selection(tmp_path: Path) -> None:
    r = _run(tmp_path, "--unit", "n5:p")
    assert r.returncode == 0, r.stdout + r.stderr
    assert {f.name for f in (tmp_path / "raw").glob("*.npz")} == {"n5_p__a=1.npz", "n5_p__a=2.npz"}
    d = json.loads((tmp_path / "out.json").read_text(encoding="utf-8"))
    assert set(d["units"]) == {"n5:p"}


def _member(i_v: np.ndarray, steps: np.ndarray, x: float, label: str = "a=1", n_v: int | None = None) -> dict:
    """Hand-made member: ion i gets the kicks ``steps[i, m] * x`` [J] on passes m = 1..M."""
    n, M = steps.shape
    k = np.empty((n, M + 1))
    k[:, 0] = 1.0e-14
    k[:, 1:] = 1.0e-14 + np.cumsum(steps * x, axis=1)
    r = {"label": label, "a": 1.0, "E0": 1.0e5, "unit": "u", "control": False, "m_cross": M, "T_J": 4.8e-14,
         "mass": 1.67e-27, "density": 8.5e19, "p_min": 0.25, "p_max": 2.0, "i_v": i_v, "slot": np.zeros(n, int),
         "twin": np.zeros(n, np.int32), "v_perp0": np.ones(n), "pitch0": np.ones(n), "n_cross": np.full(n, M),
         "k_hist": k, "kpar_hist": np.zeros_like(k)}
    if n_v is not None:
        r["n_v"] = n_v
    return r


def test_p_bulk_formula_on_a_hand_made_member() -> None:
    rng = np.random.default_rng(3)
    n = 32
    steps = rng.choice([-1.0, 1.0], size=(n, 3))
    x = 3.0e-17
    r = _member(np.repeat(np.arange(8), 4), steps, x)
    s = AN.member_summary(r)
    T, m, dens = 4.8e-14, 1.67e-27, 8.5e19
    F = 4.0 / 5.0 - 0.0625 / 1.0625
    expected = 2.0 * dens * math.sqrt(T / m) / math.sqrt(2.0 * math.pi) * F * x * x / (2.0 * T)
    assert s["var1_J2"] == pytest.approx(x * x, rel=1e-12)
    assert s["coverage"] == 1.0
    assert s["P_bulk_W_m2"] == pytest.approx(expected, rel=1e-12)
    assert s["rms_kick1_eV"] == pytest.approx(x / 1.602176634e-19, rel=1e-12)
    d_late = s["persistence"]["D_late"]
    assert s["P_late_W_m2"] == pytest.approx(min(max(d_late, 0.0), 1.0) * expected, rel=1e-12)
    assert s["P_late_uncapped_W_m2"] == pytest.approx(max(d_late, 0.0) * expected, rel=1e-12)


def test_control_comparison_uses_the_common_velocity_samples() -> None:
    rng = np.random.default_rng(5)
    M = 4
    steps_common = rng.choice([-1.0, 1.0], size=(16, M))                    # i_v 0..3, four phases each
    steps_other = np.ones((16, M))                                           # i_v 4..7: persistent kicks
    main = _member(np.repeat(np.arange(8), 4), np.vstack([steps_common, 10.0 * steps_other]), 1.0e-17, "a=15")
    ctrl = _member(np.repeat(np.arange(4), 4), steps_common, 2.0e-17, "a=15 half", n_v=4)
    c = AN.control_comparison(main, ctrl)
    assert c["n_v_common"] == 4
    assert c["var1_ratio_common_iv"] == pytest.approx(4.0, rel=1e-12)       # same kicks, twice as large
    assert c["D_late_ratio_common_iv"] == pytest.approx(1.0, rel=1e-12)     # D_late does not depend on the scale
    full = AN.member_summary(main)["persistence"]["D_late"]
    assert abs(full - c["D_late_main_common_iv"]) > 1e-3                    # the restriction matters
