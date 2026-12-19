"""scripts/t139_stability_map.py on the governed worker pool: a PC-usage level change part-way loses nothing.

Runs the script's smoke mode in a subprocess on a temporary OPENTRAP_HOME and a temporary output path, with the
machine-wide level file at 4 workers, lowers it to 1 once the first lines are checkpointed, and checks that the
run finishes with every expected line present exactly once and no worker left behind.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

psutil = pytest.importorskip("psutil")

from opentrap.runctl import atomic_write_json

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "t139_stability_map.py"
STAGES = "B,C,D"


def _expected_keys() -> list[str]:
    sys.path.insert(0, str(ROOT / "scripts"))
    try:
        import t139_stability_map as T
    finally:
        sys.path.pop(0)
    toks = T.parse_stages(STAGES)
    return [k for t in T.build_tasks(T.all_sets(toks), True, toks) for k, _ in t["sets"]]


def _lines(ckpt: Path) -> list[str]:
    if not ckpt.exists():
        return []
    out = []
    for raw in ckpt.read_text(encoding="utf-8").splitlines():
        try:
            obj = json.loads(raw)
        except ValueError:
            continue
        if "key" in obj:
            out.append(obj["key"])
    return out


def test_smoke_run_survives_level_change(tmp_path: Path) -> None:
    home = tmp_path / "home"
    home.mkdir()
    atomic_write_json(home / "defaults.json", {"workers": 4, "level": "custom", "set_at": round(time.time(), 3)})
    out = tmp_path / "smoke.json"
    ckpt = out.with_suffix(".checkpoint.jsonl")
    env = dict(os.environ, OPENTRAP_HOME=str(home), PYTHONIOENCODING="utf-8")
    log = open(tmp_path / "log.txt", "w", encoding="utf-8")
    proc = subprocess.Popen([sys.executable, str(SCRIPT), "--smoke", "--stages", STAGES, "--workers", "4",
                             "--out", str(out)], cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT,
                            creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
    expected = _expected_keys()
    try:
        t0 = time.time()
        while len(_lines(ckpt)) < 8 and proc.poll() is None and time.time() - t0 < 40:
            time.sleep(0.1)
        n_at_switch = len(_lines(ckpt))
        assert proc.poll() is None, "run ended before the level change"
        assert n_at_switch < len(expected)
        atomic_write_json(home / "defaults.json", {"workers": 1, "level": "light", "set_at": round(time.time(), 3)})
        rc = proc.wait(timeout=55)
    finally:
        if proc.poll() is None:
            proc.kill()
        log.close()
    text = (tmp_path / "log.txt").read_text(encoding="utf-8")
    assert rc == 0, text[-2000:]
    keys = _lines(ckpt)
    assert len(keys) == len(set(keys)), "a line was written twice"
    assert sorted(keys) == sorted(expected), (len(keys), len(expected))
    status = next((home / "runs").glob("*/status.json"))
    snap = json.loads(status.read_text(encoding="utf-8"))
    assert snap["state"] == "finished" and snap["workers"] == 1, (snap["state"], snap["workers"])
    assert not list((home / "runs").glob("*/govpool_workers.json"))
    me = psutil.Process()
    assert not [c for c in me.children(recursive=True) if c.is_running()]
