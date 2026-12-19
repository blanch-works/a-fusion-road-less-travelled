"""Tests of the S3b campaign driver ``scripts/run_stage3a_multibounce.py`` (``--quick`` on the CPU)."""
from __future__ import annotations

import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

TESTS_DIR = Path(__file__).resolve().parent
ROOT = TESTS_DIR.parent
SCRIPT = ROOT / "scripts" / "run_stage3a_multibounce.py"
SRC_DIR = ROOT / "src"


def _load_driver():
    spec = importlib.util.spec_from_file_location("run_stage3a_multibounce", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _env(home: Path) -> dict[str, str]:
    env = os.environ.copy()
    env["OPENTRAP_HOME"] = str(home)
    env["PYTHONPATH"] = str(SRC_DIR)
    return env


def _run(tmp: Path, *extra: str) -> subprocess.CompletedProcess:
    cmd = [sys.executable, str(SCRIPT), "--quick", "--device", "cpu", "--out", str(tmp / "out.json"),
           "--raw-dir", str(tmp / "raw"), *extra]
    return subprocess.run(cmd, env=_env(tmp / "ot_home"), capture_output=True, text=True, timeout=180)


@pytest.fixture(scope="module")
def quick_run(tmp_path_factory: pytest.TempPathFactory) -> Path:
    tmp = tmp_path_factory.mktemp("mb_driver")
    (tmp / "ot_home").mkdir()
    r = _run(tmp)
    assert r.returncode == 0, f"rc={r.returncode}\n{r.stdout}\n{r.stderr}"
    return tmp


def test_quick_run_output_structure(quick_run: Path) -> None:
    d = json.loads((quick_run / "out.json").read_text(encoding="utf-8"))
    assert d["task"] == "S3b" and d["complete"] is True
    assert d["config"]["quick"] is True and d["config"]["device"] == "cpu"
    assert set(d["timing"]) >= {"wall_s_total", "steps_total", "by_unit"}
    assert set(d["timing"]["by_unit"]) == {"B5-L5:scan", "B5-L5:main0", "B5-L5:main1"}
    assert list(d["cases"]) == ["B5-L5"]
    c = d["cases"]["B5-L5"]
    assert set(c) >= {"frequencies", "L", "sigma_z", "E0_sat", "main", "halfstep", "detuned", "twins", "scan"}
    assert [r["label"] for r in c["main"]] == ["a=1/8", "a=1/2"]
    for r in c["main"]:
        assert r["stats"]["frac_complete"] == 1.0
        assert r["n_ions"] == 16 and "D_last" in r["stats"]
    assert [r["label"] for r in c["halfstep"]] == ["halfstep a=1/8"]
    assert c["detuned"]["b_scale"] == pytest.approx(1.01)
    assert c["twins"][0]["divergence"]["n_pairs"] == 8
    assert [r["b_scale"] for r in c["scan"]] == [1.0, 1.01]
    assert all(r["n_ions"] == 16 and r["rms_kick_over_T"] > 0.0 for r in c["scan"])
    # strict JSON (no NaN / Infinity tokens)
    json.loads((quick_run / "out.json").read_text(encoding="utf-8"), parse_constant=lambda s: pytest.fail(s))


def test_views_published_and_valid(quick_run: Path) -> None:
    from opentrap.console.state import sanitize_view

    views = {p.stem: json.loads(p.read_text(encoding="utf-8"))
             for p in (quick_run / "ot_home" / "runs").glob("*/views/*.json")}
    assert set(views) == {"spread", "summary", "width"}
    for vid, v in views.items():
        sanitize_view(v, vid)
    assert any(s["name"] == "independent kicks" for s in views["spread"]["series"])


def test_rerun_does_not_rewrite_raw_files(quick_run: Path) -> None:
    files = sorted((quick_run / "raw").glob("*.npz"))
    assert len(files) == 9
    before = {f.name: f.stat().st_mtime_ns for f in files}
    r = _run(quick_run)
    assert r.returncode == 0, r.stderr
    assert {f.name: f.stat().st_mtime_ns for f in sorted((quick_run / "raw").glob("*.npz"))} == before


def test_pause_flag_exits_3_without_output(tmp_path: Path) -> None:
    (tmp_path / "ot_home").mkdir()
    (tmp_path / "ot_home" / "PAUSE").write_text("", encoding="utf-8")
    r = _run(tmp_path)
    assert r.returncode == 3, r.stdout + r.stderr
    assert not (tmp_path / "out.json").exists()


def test_save_load_round_trip(tmp_path: Path) -> None:
    drv = _load_driver()
    res = {
        "label": "a=1/8", "a": 0.125, "chunk": [1, 2], "aborted": False, "n_v": 4,
        "frequencies": {"delta": 0.002, "z_res": float("nan")},
        "k_hist": np.arange(12.0).reshape(3, 4), "n_cross": np.array([3, 3, 2], dtype=np.int32),
        "twin": np.array([0, 0, 1], dtype=np.int8),
    }
    p = tmp_path / "x.npz"
    drv.save_result(p, res)
    out = drv.load_result(p)
    assert set(out) == set(res)
    for k in ("k_hist", "n_cross", "twin"):
        assert isinstance(out[k], np.ndarray) and out[k].dtype == res[k].dtype
        np.testing.assert_array_equal(out[k], res[k])
    assert out["chunk"] == [1, 2] and out["label"] == "a=1/8" and out["aborted"] is False
    assert out["frequencies"]["delta"] == 0.002 and np.isnan(out["frequencies"]["z_res"])
    res["chunk"] = None
    drv.save_result(p, res)
    assert drv.load_result(p)["chunk"] is None
    assert not list(tmp_path.glob(".*.tmp"))
