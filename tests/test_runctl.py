"""Tests for the run-control helpers (``opentrap.runctl``)."""

from __future__ import annotations

import json
import os
import subprocess
import sys
import threading
import time
from pathlib import Path

import pytest

from opentrap.runctl import (
    CheckpointMismatch,
    JsonlCheckpoint,
    PauseRequest,
    Phase,
    RunReporter,
    atomic_write_json,
    gentle_worker_count,
    opentrap_home,
    read_json_atomic,
    strip_fresh_flag,
    resolve_workers,
    user_defaults,
)

TESTS_DIR = Path(__file__).resolve().parent
DUMMY_JOB = TESTS_DIR / "_dummy_job.py"
SRC_DIR = TESTS_DIR.parent / "src"


@pytest.fixture(autouse=True)
def _isolated_opentrap_home(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    home = tmp_path / "opentrap_home"
    home.mkdir(parents=True, exist_ok=True)
    monkeypatch.setenv("OPENTRAP_HOME", str(home))
    return home


def test_checkpoint_roundtrip_and_resume(tmp_path: Path) -> None:
    path = tmp_path / "run.checkpoint.jsonl"
    header = {"grid": (0.3, 0.32), "gamma_lo": 5e-4}
    ck = JsonlCheckpoint(path, header)
    assert len(ck) == 0 and "a" not in ck
    ck.append("a", {"roots": [1.5, 2.5], "complete": True})
    ck.append("b", {"roots": [], "complete": False})
    again = JsonlCheckpoint(path, {"grid": [0.3, 0.32], "gamma_lo": 5e-4})     # tuple vs list is the same run
    assert len(again) == 2 and again.get("a") == {"roots": [1.5, 2.5], "complete": True}
    again.append("c", 3)
    assert set(JsonlCheckpoint(path, header).records) == {"a", "b", "c"}


def test_checkpoint_refuses_a_different_run(tmp_path: Path) -> None:
    path = tmp_path / "run.checkpoint.jsonl"
    JsonlCheckpoint(path, {"gamma_lo": 5e-4}).append("a", 1)
    with pytest.raises(CheckpointMismatch):
        JsonlCheckpoint(path, {"gamma_lo": 1e-3})
    fresh = JsonlCheckpoint(path, {"gamma_lo": 1e-3}, fresh=True)
    assert len(fresh) == 0


def test_checkpoint_survives_a_torn_last_line(tmp_path: Path) -> None:
    path = tmp_path / "run.checkpoint.jsonl"
    ck = JsonlCheckpoint(path, {"v": 1})
    ck.append("a", 1)
    ck.append("b", 2)
    with open(path, "ab") as fh:                     # a hard kill in the middle of the third write
        fh.write(b'{"key": "c", "value": {"roots": [1.0, 2')
    again = JsonlCheckpoint(path, {"v": 1})
    assert set(again.records) == {"a", "b"}
    again.append("c", 3)                             # the torn tail is gone, the file is clean again
    assert JsonlCheckpoint(path, {"v": 1}).records == {"a": 1, "b": 2, "c": 3}


def test_pause_request_sees_flag_files(tmp_path: Path) -> None:
    flag = tmp_path / "sweep.pause"
    pause = PauseRequest(flag, watch_repo_flag=False)
    assert not pause.requested() and pause.which() is None
    flag.touch()
    assert pause.requested() and pause.which() == flag


def test_gentle_worker_count_caps() -> None:
    n = os.cpu_count() or 2
    gentle = gentle_worker_count()
    assert gentle == max(1, n // 2)                                # default: half the logical CPUs
    assert gentle_worker_count(64) == gentle                       # an explicit request cannot exceed the cap
    assert gentle_worker_count(1) == 1
    assert gentle_worker_count(full_throttle=True) == n
    with pytest.raises(ValueError):
        gentle_worker_count(0)


def test_lower_priority_takes_effect_in_a_child_process() -> None:
    # Done in a child so that the test runner itself keeps its priority.
    code = "from opentrap.runctl import lower_priority, priority_class; print(lower_priority('idle'), priority_class())"
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True).stdout.split()
    assert out[0] != "failed"
    assert out[1] == "idle"


def test_pause_request_watches_opentrap_home(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    home = tmp_path / "ot_home"
    home.mkdir()
    monkeypatch.setenv("OPENTRAP_HOME", str(home))
    assert opentrap_home() == home
    pause = PauseRequest(watch_repo_flag=False)
    assert not pause.requested()
    flag = home / "PAUSE"
    flag.touch()
    assert pause.requested() and pause.which() == flag


def test_set_priority_roundtrip_in_child() -> None:
    code = (
        "from opentrap.runctl import set_priority, priority_class; "
        "a = (set_priority('idle'), priority_class()); "
        "b = (set_priority('below_normal'), priority_class()); "
        "c = (set_priority('normal'), priority_class()); "
        "print(a[1], b[1], c[1])"
    )
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True).stdout.split()
    assert out[0] == "idle"
    assert out[1] == "below_normal"
    if sys.platform == "win32":
        assert out[2] == "normal"


def test_atomic_status_writer_reader_race(tmp_path: Path) -> None:
    """Gate G8: >= 200 writes/s and >= 200 reads/s for 3 s, zero exceptions or torn reads."""
    path = tmp_path / "status.json"
    atomic_write_json(path, {"seq": 0, "payload": "x" * 2048})

    errors: list[str] = []
    writes = 0
    reads = 0
    stop = threading.Event()

    def writer() -> None:
        nonlocal writes
        seq = 1
        while not stop.is_set():
            try:
                atomic_write_json(path, {"seq": seq, "payload": f"iter-{seq}-" + ("z" * 2048)})
                writes += 1
                seq += 1
            except Exception as exc:
                errors.append(f"write {seq}: {type(exc).__name__}: {exc}")
                return

    def reader() -> None:
        nonlocal reads
        last_seq = -1
        while not stop.is_set():
            try:
                obj = read_json_atomic(path)
                if not isinstance(obj, dict) or "seq" not in obj or "payload" not in obj:
                    errors.append(f"torn object: {obj!r}")
                    return
                seq = int(obj["seq"])
                if seq < last_seq:
                    errors.append(f"seq regressed {seq} < {last_seq}")
                    return
                last_seq = seq
                reads += 1
            except Exception as exc:
                errors.append(f"read: {type(exc).__name__}: {exc}")
                return

    tw = threading.Thread(target=writer)
    tr = threading.Thread(target=reader)
    t0 = time.perf_counter()
    tw.start()
    tr.start()
    time.sleep(3.0)
    stop.set()
    tw.join(timeout=5.0)
    tr.join(timeout=5.0)
    dt = time.perf_counter() - t0
    assert not errors, f"race errors: {errors}"
    assert writes / dt >= 200.0, f"writer rate too low: {writes / dt:.1f}/s"
    assert reads / dt >= 200.0, f"reader rate too low: {reads / dt:.1f}/s"


def test_reporter_eta_survives_worker_change_and_resume(tmp_path: Path) -> None:
    home = tmp_path / "home"
    keys = [f"k{i}" for i in range(10)]
    weights = [1.0 + i for i in range(10)]
    rep = RunReporter(
        title="ETA test",
        kind="generic",
        resume_argv=[sys.executable, "script.py", "--fresh"],
        run_key="eta-test-1",
        workers=2,
        workers_max=6,
        heartbeat_seconds=0.5,
        home=home,
    )
    assert "--fresh" not in rep.resume_argv
    rep.plan([Phase("p1", keys=keys, weights=weights)])
    assert rep.snapshot()["eta_seconds"] is None  # not enough data yet

    for i in range(4):
        rep.unit_done("p1", keys[i], seconds=weights[i] * 10.0)
    snap2 = rep.snapshot()
    rem_w = sum(weights[4:])
    assert snap2["eta_seconds"] == pytest.approx(rem_w * 10.0 / 2.0, rel=1e-3)
    assert snap2["eta_low"] <= snap2["eta_seconds"] <= snap2["eta_high"]

    rep.set_workers(4)
    snap4 = rep.snapshot()
    assert snap4["eta_seconds"] == pytest.approx(rem_w * 10.0 / 4.0, rel=1e-3)
    rep.close(state="paused", message="paused for test")
    paused_active = rep.snapshot()["active_seconds"]

    time.sleep(0.3)  # paused wall time must not enter active_seconds
    rep2 = RunReporter(
        title="ETA test",
        kind="generic",
        resume_argv=[sys.executable, "script.py"],
        run_key="eta-test-1",
        workers=2,
        workers_max=6,
        heartbeat_seconds=0.5,
        home=home,
    )
    assert rep2.run_id == rep.run_id
    rep2.plan([Phase("p1", keys=keys, weights=weights)])
    for i in range(4):
        rep2.unit_done("p1", keys[i], seconds=weights[i] * 10.0, already=True)
    rep2.flush()
    snap_resumed = rep2.snapshot()
    assert len(snap_resumed["sessions"]) == 2
    assert snap_resumed["active_seconds"] < paused_active + 0.25
    assert snap_resumed["eta_seconds"] == pytest.approx(rem_w * 10.0 / 2.0, rel=1e-3)
    rep2.close(state="finished")


def _dummy_env(home: Path) -> dict[str, str]:
    env = os.environ.copy()
    env["OPENTRAP_HOME"] = str(home)
    env["PYTHONPATH"] = str(SRC_DIR)
    return env


def test_dummy_job_protocol_pause_resume_and_fresh(tmp_path: Path) -> None:
    """Gate G3: status <= 2 s, monotonic units_done, control pause -> rc 3, resume matches uninterrupted, --fresh safe."""
    home = tmp_path / "ot_home"
    home.mkdir()
    env = _dummy_env(home)

    # 1. Uninterrupted baseline run
    out_ref = tmp_path / "ref.json"
    r_ref = subprocess.run(
        [sys.executable, str(DUMMY_JOB), "--out", str(out_ref), "--units", "16", "--sleep", "0.02", "--workers", "2"],
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    assert r_ref.returncode == 0
    ref_data = json.loads(out_ref.read_text(encoding="utf-8"))

    # 2. Interrupted run started with --fresh, paused via control.json, then resumed via resume_argv
    out_run = tmp_path / "run.json"
    proc = subprocess.Popen(
        [
            sys.executable,
            str(DUMMY_JOB),
            "--out",
            str(out_run),
            "--units",
            "16",
            "--sleep",
            "0.08",
            "--workers",
            "2",
            "--fresh",
        ],
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    # Wait for status.json to appear within 2 s
    t0 = time.monotonic()
    status_path: Path | None = None
    while time.monotonic() - t0 < 5.0:
        found = [
            p for p in (home / "runs").glob("*/status.json")
            if read_json_atomic(p, default={}).get("artifacts", {}).get("output") == str(out_run.resolve())
        ]
        if found:
            status_path = found[0]
            break
        time.sleep(0.05)
    assert status_path is not None, "status.json did not appear"
    assert time.monotonic() - t0 < 2.5

    # Observe monotonic units_done until >= 2 units complete, then pause via control.json
    last_done = 0
    snap = {}
    deadline = time.monotonic() + 10.0
    while time.monotonic() < deadline:
        snap = read_json_atomic(status_path)
        done = int(snap["units_done"])
        assert done >= last_done, f"units_done decreased: {done} < {last_done}"
        last_done = done
        if done >= 2:
            break
        time.sleep(0.05)
    assert last_done >= 2
    assert "--fresh" not in snap["resume_argv"]

    control_path = status_path.parent / "control.json"
    atomic_write_json(control_path, {"seq": 1, "pause": True, "workers": None, "priority": None})

    rc = proc.wait(timeout=40.0)      # generous: on a loaded PC the idle-priority job starts slowly
    assert rc == 3, f"expected exit code 3 on pause, got {rc}; stderr={proc.stderr.read()}"
    paused_snap = read_json_atomic(status_path)
    assert paused_snap["state"] == "paused"
    assert paused_snap["control_seq"] >= 1
    saved_before_resume = paused_snap["units_done"]
    assert 2 <= saved_before_resume < 16

    # 3. Relaunch from resume_argv (must NOT wipe checkpoint even though session 1 used --fresh)
    resume_env = os.environ.copy()
    resume_env.update(paused_snap["env"])
    r_res = subprocess.run(
        paused_snap["resume_argv"],
        cwd=paused_snap["cwd"],
        env=resume_env,
        capture_output=True,
        text=True,
        timeout=20.0,
    )
    assert r_res.returncode == 0, f"resume failed rc={r_res.returncode}: {r_res.stderr}"
    done_snap = read_json_atomic(status_path)
    assert done_snap["state"] == "finished"
    assert done_snap["units_done"] == 16
    assert len(done_snap["sessions"]) == 2
    assert done_snap["sessions"][1]["units_done"] == 16 - saved_before_resume
    assert json.loads(out_run.read_text(encoding="utf-8")) == ref_data
    assert strip_fresh_flag(["a", "--fresh", "b"]) == ["a", "b"]



def test_reporter_never_raises_on_status_or_control_file_trouble(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """Monitoring must not be able to stop a physics run: file problems are reported once and ignored."""
    import opentrap.runctl as rc

    rep = RunReporter(title="io", kind="generic", run_key="io-trouble", home=tmp_path / "home", heartbeat_seconds=0.5)
    rep.plan([Phase("p", keys=["a", "b"])])
    real_write = rc.atomic_write_json

    def locked(*args: object, **kwargs: object) -> None:
        raise PermissionError("status.json is locked")

    monkeypatch.setattr(rc, "atomic_write_json", locked)
    rep.unit_started("p", "a")
    rep.unit_done("p", "a", seconds=1.0)
    rep.set_activity("still solving")
    rep.set_workers(3)
    rep.flush()
    assert "the run itself is not affected" in capsys.readouterr().err

    monkeypatch.setattr(rc, "atomic_write_json", real_write)
    rep._io_retry_after = 0.0                                # skip the 5 s back-off in the test
    rep.control_path.write_text('{"seq": "not a number", "pause": true, "workers": 1e999}', encoding="utf-8")
    ctrl = rep.control()
    assert ctrl.pause is False and ctrl.workers is None

    rep._io_retry_after = 0.0
    rep.control_path.write_text('{"seq": 3, "pause": false, "workers": true, "priority": "realtime"}', encoding="utf-8")
    ctrl = rep.control()
    assert ctrl.seq == 3 and ctrl.workers is None and ctrl.priority is None

    rep.unit_done("p", "b", seconds=1.0)
    rep.close(state="finished")
    final = read_json_atomic(rep.status_path)
    assert final["state"] == "finished" and final["units_done"] == 2


def test_reporter_starts_clean_from_a_damaged_previous_status(tmp_path: Path) -> None:
    home = tmp_path / "home"
    first = RunReporter(title="dmg", kind="generic", run_key="damaged", home=home, heartbeat_seconds=0.5)
    first.close(state="paused")
    bad = read_json_atomic(first.status_path)
    bad["started_at"] = "yesterday"
    bad["sessions"] = [{"start": 1.0, "end": None}]
    bad["updated_at"] = {"oops": 1}
    atomic_write_json(first.status_path, bad)
    again = RunReporter(title="dmg", kind="generic", run_key="damaged", home=home, heartbeat_seconds=0.5)
    snap = again.snapshot()
    assert len(snap["sessions"]) == 1 and snap["state"] == "starting"
    again.close(state="finished")


def test_user_defaults_precedence_and_uses_gpu_flag(tmp_path: Path) -> None:
    home = tmp_path / "home"
    home.mkdir()
    assert user_defaults(home) == {}

    # Damaged defaults.json returns {} without raising
    (home / "defaults.json").write_text("{broken json", encoding="utf-8")
    assert user_defaults(home) == {}

    # Valid defaults.json (unknown keys like priority and gpu_cap are ignored)
    atomic_write_json(
        home / "defaults.json",
        {"workers": 2, "priority": "below_normal", "gpu_cap": 0.75},
    )
    assert user_defaults(home) == {"workers": 2}

    rep_cpu = RunReporter(title="cpu", kind="generic", uses_gpu=False, run_key="cpu1", home=home, heartbeat_seconds=0.5)
    assert "gpu_cap" not in rep_cpu.snapshot()
    ctrl0 = rep_cpu.control()
    assert ctrl0.workers == 2 and ctrl0.priority is None

    # Per-run control.json overrides workers and may carry solver-side priority
    atomic_write_json(rep_cpu.control_path, {"seq": 1, "pause": False, "workers": 4, "priority": "idle"})
    ctrl1 = rep_cpu.control()
    assert ctrl1.workers == 4 and ctrl1.priority == "idle"

    # Deleting defaults.json changes nothing for this already-started run
    (home / "defaults.json").unlink()
    ctrl2 = rep_cpu.control()
    assert ctrl2.workers == 4 and ctrl2.priority == "idle"
    rep_cpu.close(state="finished")

    # GPU reporter keeps uses_gpu as a display flag only (no gpu_cap field)
    rep_gpu = RunReporter(title="gpu", kind="generic", uses_gpu=True, run_key="gpu1", home=home, heartbeat_seconds=0.5)
    assert rep_gpu.snapshot()["uses_gpu"] is True
    assert "gpu_cap" not in rep_gpu.snapshot()
    rep_gpu.close(state="finished")


def test_eta_quality_and_band_widening(tmp_path: Path) -> None:
    home = tmp_path / "home"
    p_none = Phase("p_none", keys=[f"a{i}" for i in range(6)])
    p_prior = Phase("p_prior", keys=[f"b{i}" for i in range(6)], weights=[1.0] * 6, weights_quality="prior")
    p_meas = Phase("p_meas", keys=[f"c{i}" for i in range(6)], weights=[1.0] * 6)
    assert p_none.weights_quality == "none"
    assert p_prior.weights_quality == "prior"
    assert p_meas.weights_quality == "measured"

    rep = RunReporter(title="etaq", kind="generic", run_key="etaq", workers=1, home=home, heartbeat_seconds=0.5)
    rep.plan([p_none, p_prior, p_meas])
    for i in range(4):
        rep.unit_done("p_none", f"a{i}", seconds=10.0)
    s_none = rep.snapshot()
    assert s_none["eta_quality"] == "none"
    assert s_none["eta_low"] <= s_none["eta_seconds"] * 0.5 + 1e-6
    assert s_none["eta_high"] >= s_none["eta_seconds"] * 2.0 - 1e-6

    # Finish p_none -> worst remaining is now "prior"
    rep.unit_done("p_none", "a4", seconds=10.0)
    rep.unit_done("p_none", "a5", seconds=10.0)
    for i in range(3):
        rep.unit_done("p_prior", f"b{i}", seconds=10.0)
    s_prior = rep.snapshot()
    assert s_prior["eta_quality"] == "prior"
    assert s_prior["eta_low"] <= s_prior["eta_seconds"] * 0.75 + 1e-6
    assert s_prior["eta_high"] >= s_prior["eta_seconds"] * 1.4 - 1e-6

    # Upgrade p_prior weights to measured -> eta_quality becomes "measured" and band narrows
    rep.update_weights("p_prior", [1.0] * 6, weights_quality="measured")
    s_meas = rep.snapshot()
    assert s_meas["eta_quality"] == "measured"
    assert s_meas["eta_low"] == pytest.approx(s_meas["eta_seconds"], rel=1e-3)
    assert s_meas["eta_high"] == pytest.approx(s_meas["eta_seconds"], rel=1e-3)
    rep.close(state="finished")


def test_dummy_job_uses_gpu_flag(tmp_path: Path) -> None:
    home = tmp_path / "ot_home"
    home.mkdir()
    out_path = tmp_path / "gpu_dummy.json"
    res = subprocess.run(
        [
            sys.executable,
            str(DUMMY_JOB),
            "--out",
            str(out_path),
            "--units",
            "3",
            "--sleep",
            "0.02",
            "--workers",
            "1",
            "--pool-max",
            "1",
            "--uses-gpu",
            "--title",
            "GPU Dummy",
        ],
        env=_dummy_env(home),
        capture_output=True,
        text=True,
        timeout=20.0,
    )
    assert res.returncode == 0, res.stderr
    status_files = list((home / "runs").glob("*/status.json"))
    assert len(status_files) == 1
    snap = read_json_atomic(status_files[0])
    assert snap["uses_gpu"] is True
    assert "gpu_cap" not in snap
    assert snap["state"] == "finished"
    assert snap["units_done"] == 3


def test_root_inventory_reference_weights_seeding_and_failsafe(tmp_path: Path) -> None:
    """T4.1: seed weights from published inventory (exact, nearest-k, fallback case) and fail-safe on damage."""
    scripts_dir = str(TESTS_DIR.parent / "scripts")
    if scripts_dir not in sys.path:
        sys.path.insert(0, scripts_dir)
    import run_stage3a_root_inventory as ri

    ckpt = JsonlCheckpoint(tmp_path / "empty.checkpoint.jsonl", {"v": 1})
    pub = tmp_path / "pub.json"
    pub.write_text(
        json.dumps(
            {
                "cases": {
                    "case_first": {
                        "points": [
                            {"k_perp_rho_p": 1.0, "seconds": 10.0},
                            {"k_perp_rho_p": 2.0, "seconds": 30.0},
                        ]
                    },
                    "case_second": {
                        "points": [
                            {"k_perp_rho_p": 1.0, "seconds": 5.0},
                            {"k_perp_rho_p": 2.0, "seconds": 15.0},
                        ]
                    },
                }
            }
        ),
        encoding="utf-8",
    )
    ks = [1.0, 1.2, 1.8, 3.0]
    # Matching case name uses case_second, nearest k for 1.2 -> 1.0, 1.8 -> 2.0, 3.0 -> 2.0
    phases = ri._build_phases(ckpt, ["case_second"], ks, conv_stride=2, published_path=pub)
    assert phases[0].weights == [5.0, 5.0, 15.0, 15.0]
    assert phases[0].weights_quality == "prior"
    assert phases[1].weights == [20.0, 60.0]  # 4x rule on ks[::2] = [1.0, 1.8]
    assert phases[1].weights_quality == "prior"

    # Unknown case name falls back to first case in file
    phases_unk = ri._build_phases(ckpt, ["unknown_case"], ks, conv_stride=0, published_path=pub)
    assert phases_unk[0].weights == [10.0, 10.0, 30.0, 30.0]
    assert phases_unk[0].weights_quality == "prior"

    # Missing or damaged published file -> fail-safe uniform weights, quality "none"
    phases_missing = ri._build_phases(ckpt, ["case_second"], ks, conv_stride=2, published_path=tmp_path / "nope.json")
    assert phases_missing[0].weights is None and phases_missing[0].weights_quality == "none"
    assert phases_missing[1].weights == [4.0, 4.0] and phases_missing[1].weights_quality == "none"

    bad_pub = tmp_path / "bad.json"
    bad_pub.write_text("{damaged", encoding="utf-8")
    phases_bad = ri._build_phases(ckpt, ["case_second"], ks, conv_stride=0, published_path=bad_pub)
    assert phases_bad[0].weights is None and phases_bad[0].weights_quality == "none"


def test_publish_view_order_resume_and_failsafety(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """Gate W2: publish_view ordering, resume carry-forward, and fail-safety with one stderr note."""
    import opentrap.runctl as rc

    home = tmp_path / "home"
    rep = RunReporter(title="views", kind="generic", run_key="view-fs", home=home, heartbeat_seconds=0.5)
    rep.plan([Phase("p", keys=["u1", "u2"])])

    base_spec = {
        "schema": 1,
        "kind": "line",
        "title": "First",
        "x": {"label": "t", "log": False},
        "y": {"label": "v", "log": False},
        "series": [{"name": "s1", "x": [0, 1], "y": [1.0, 2.0], "dash": False}],
    }

    # 1. Bad ids (including uppercase, dots, slashes, >40 chars, trailing newline, non-str)
    for bad_id in ("", "BadUpper", "a.b", "../escape", "a/b", "a" * 41, "good\n", 123):
        assert rep.publish_view(bad_id, base_spec) is False  # type: ignore[arg-type]

    # 2. Unserialisable object and non-dict spec
    assert rep.publish_view("unser", {**base_spec, "extra": object()}) is False
    assert rep.publish_view("nondict", [1, 2, 3]) is False  # type: ignore[arg-type]

    # 3. Oversize spec (> 256 kB)
    huge = {**base_spec, "note": "x" * (256 * 1024 + 100)}
    assert rep.publish_view("oversize", huge) is False
    assert not (rep.views_dir / "oversize.json").exists()

    # 4. 8 distinct valid views succeed, updating an existing one preserves order and advances updated_at
    for i in range(8):
        ok = rep.publish_view(f"v{i}", {**base_spec, "title": f"View {i}"})
        assert ok is True
    snap8 = rep.snapshot()
    assert [v["id"] for v in snap8["views"]] == [f"v{i}" for i in range(8)]
    t_before = snap8["views"][0]["updated_at"]
    assert rep.publish_view("v0", {**base_spec, "title": "View 0 updated"}) is True
    snap8b = rep.snapshot()
    assert [v["id"] for v in snap8b["views"]] == [f"v{i}" for i in range(8)]
    assert snap8b["views"][0]["title"] == "View 0 updated"
    assert snap8b["views"][0]["updated_at"] > t_before

    # 5. Ninth distinct view returns False
    assert rep.publish_view("v8", {**base_spec, "title": "Ninth"}) is False
    assert len(rep.snapshot()["views"]) == 8

    # 6. Monkeypatched atomic_write_json raising PermissionError returns False without raising
    real_write = rc.atomic_write_json

    def _boom(path: object, data: object, **kwargs: object) -> None:
        if "views" in str(path):
            raise PermissionError("locked view file")
        real_write(path, data, **kwargs)  # type: ignore[arg-type]

    monkeypatch.setattr(rc, "atomic_write_json", _boom)
    assert rep.publish_view("v0", {**base_spec, "title": "Locked"}) is False
    monkeypatch.setattr(rc, "atomic_write_json", real_write)

    # Exactly one stderr note across all failure modes
    err_lines = [ln for ln in capsys.readouterr().err.splitlines() if ln.strip()]
    assert len(err_lines) == 1
    assert "the run itself is not affected" in err_lines[0]

    rep.unit_done("p", "u1", seconds=0.1)
    rep.unit_done("p", "u2", seconds=0.1)
    rep.close(state="paused")

    # Resume carries forward valid views in order; fresh resets them
    rep2 = RunReporter(title="views", kind="generic", run_key="view-fs", home=home, heartbeat_seconds=0.5)
    assert [v["id"] for v in rep2.snapshot()["views"]] == [f"v{i}" for i in range(8)]
    rep2.close(state="finished")

    rep3 = RunReporter(title="views", kind="generic", run_key="view-fs", home=home, heartbeat_seconds=0.5, fresh=True)
    assert rep3.snapshot()["views"] == []
    rep3.close(state="finished")


def test_driver_view_builders_pure_python(tmp_path: Path) -> None:
    """Verify T2 (PIC) and T3 (root inventory) view builders with synthetic records (zero physics)."""
    scripts_dir = str(TESTS_DIR.parent / "scripts")
    if scripts_dir not in sys.path:
        sys.path.insert(0, scripts_dir)
    import run_stage3a_pic_convergence as pic_drv
    import run_stage3a_root_inventory as ri_drv

    rec_a = {
        "run_id": "A_noise_R2_n7_sig40_N1_seed101",
        "run_type": "A",
        "start": "noise",
        "mode": "R2_n7",
        "n_level": "N1",
        "n_particles_per_sp": 98304,
        "gamma_pic_over_Om_p": 0.0141,
        "disp_es_ref": {"gamma_over_Om_p": 0.0140},
        "pic_summary": {"dK_alpha_post_quench": -100.0, "dK_p_post_quench": 65.0},
        "trace": {
            "t_gyro_p": [0.0, 10.0, 20.0],
            "lam": [1.0, 0.0, 0.0],
            "dK_alpha": [0.0, -50.0, -100.0],
            "dK_p": [0.0, 30.0, 65.0],
            "dK_B11": [0.0, 10.0, 20.0],
            "W_e_par": [1.0, 3.0, 1.0],
            "W_E": [0.5, 8.5, 0.5],
            "W_load": [0.0, 0.0, 15.0],
        },
    }
    rec_b = {
        "run_id": "B_noise_R2_n7_sig40_N1_seed101",
        "run_type": "B",
        "start": "noise",
        "mode": "R2_n7",
        "n_level": "N1",
        "n_particles_per_sp": 98304,
        "dK_total": {"p": 5.0},
        "gamma_pic_over_Om_p": 1e-5,
        "disp_es_ref": {"gamma_over_Om_p": 0.0140},
        "trace": {
            "t_gyro_p": [0.0, 10.0],
            "lam": [1.0, 0.0],
            "dK_p": [0.0, 1.0],
            "dK_B11": [0.0, -0.5],
            "W_e_par": [0.2, 0.2],
            "W_E": [0.1, 0.1],
            "W_load": [0.0, -0.5],
        },
    }

    ev_a = pic_drv._build_pic_energy_view(rec_a)
    assert ev_a["kind"] == "line"
    assert [s["name"] for s in ev_a["series"]] == [
        "alphas", "protons", "boron-11", "electrons", "wave field", "taken out by the load", "sum (should stay at zero)"
    ]
    assert ev_a["series"][-1]["dash"] is True
    assert ev_a["series"][-1]["y"] == [0.0, 0.0, 0.0]
    assert ev_a["markers"] == [{"x": 10.0, "label": "wave drained from here on"}]

    ev_b = pic_drv._build_pic_energy_view(rec_b)
    assert [s["name"] for s in ev_b["series"]] == [
        "protons", "boron-11", "electrons", "wave field", "taken out by the load", "sum (should stay at zero)"
    ]

    wv = pic_drv._build_pic_wave_view(rec_a)
    assert wv["y"]["log"] is True
    assert "0.0141" in wv["subtitle"] and "0.014" in wv["subtitle"]
    assert wv["series"][0]["y"] == [0.5, 8.5, 0.5]

    cv = pic_drv._build_pic_convergence_view([rec_b, rec_a])
    assert cv["kind"] == "scatter" and cv["x"]["log"] is True
    assert len(cv["series"]) == 1 and cv["series"][0]["name"] == "R2_n7 noise"
    assert cv["series"][0]["x"] == [98304]
    assert cv["series"][0]["y"] == [pytest.approx(60.0)]  # (65 - 5) / 100 * 100%

    ck = JsonlCheckpoint(tmp_path / "ri.checkpoint.jsonl", {"v": 1})
    ck.append("mirror_R2_flat|main|3.4500", {"roots": [{"harmonic_n": 7, "gamma_over_Omp": 0.012}, {"harmonic_n": 9, "gamma_over_Omp": 0.0019}]})
    ck.append("mirror_R2_flat|main|3.5000", {"roots": [{"harmonic_n": 7, "gamma_over_Omp": 0.014}, {"harmonic_n": 9, "gamma_over_Omp": 0.0017}]})
    ck.append("mirror_R2_flat|conv|3.5000", {"roots": [{"harmonic_n": 7, "gamma_over_Omp": 0.999}]})  # ignored
    gv = ri_drv._build_growth_view(ck, ["mirror_R2_flat"])
    assert gv["kind"] == "scatter"
    assert "markers" not in gv
    assert gv["series"][0] == {"name": "mirror_R2_flat", "x": [7, 9], "y": [0.014, 0.0019], "dash": False}
    assert gv["series"][1]["dash"] is True and gv["series"][1]["y"] == [1e-3, 1e-3]


def _ri_box_probe(_: int) -> list[float]:
    import run_stage3a_root_inventory as ri

    return list(ri.RE_BOX)


def test_root_inventory_frequency_band_options(tmp_path: Path) -> None:
    """--w-lo/--w-hi: defaults unchanged, the band reaches spawned workers, a narrow band around the
    known n = 13 root of mirror_R5_flat (source alpha density) finds it again, and the band-dependent
    post-processing (published comparison, growth view) copes with a band above harmonic 13."""
    from concurrent.futures import ProcessPoolExecutor

    scripts_dir = str(TESTS_DIR.parent / "scripts")
    if scripts_dir not in sys.path:
        sys.path.insert(0, scripts_dir)
    import run_stage3a_root_inventory as ri

    args = ri.build_parser().parse_args([])
    assert [args.w_lo, args.w_hi] == [ri.W_LO, ri.W_HI] == [0.30, 6.90]  # checkpoint header unchanged
    args = ri.build_parser().parse_args(["--w-lo", "6.4", "--w-hi", "9.0"])
    assert (args.w_lo, args.w_hi) == (6.4, 9.0)

    alpha = ri.resolve_alpha_fraction("source", ["mirror_R5_flat"])
    band = (6.50, 6.60)
    saved_box, saved_alpha = list(ri.RE_BOX), dict(ri.ALPHA_FRACTION)
    try:
        with ProcessPoolExecutor(max_workers=1, initializer=ri._init_worker, initargs=(None, None, alpha, band)) as pool:
            assert pool.submit(_ri_box_probe, 0).result(timeout=60) == list(band)
            res = pool.submit(ri.inventory_at, "mirror_R5_flat", 7.80, ri.K_PAR, 5e-4, 1.0).result(timeout=120)
    finally:
        ri.RE_BOX[:] = saved_box
        ri.ALPHA_FRACTION.clear()
        ri.ALPHA_FRACTION.update(saved_alpha)
    assert res["complete"] and res["n_winding"] == 1 and res["top_box_winding"] == 0
    (root,) = res["roots"]
    assert root["harmonic_n"] == 13
    assert root["omega_re_over_Omp"] == pytest.approx(6.546, abs=2e-3)
    assert root["gamma_over_Omp"] == pytest.approx(8.10e-3, rel=0.01)  # 8.0993e-3 in the published run

    # A band above harmonic 13: published modes (n <= 13) are marked outside the band, not missed.
    summary = {"by_harmonic": {}}
    cmp_hi = ri.compare_with_published("mirror_R5_flat", summary, re_box=(6.9, 9.0), om_alpha_over_omp=0.50345)
    assert cmp_hi and all(r.get("outside_band") for r in cmp_hi)
    cmp_def = ri.compare_with_published("mirror_R5_flat", summary, re_box=(ri.W_LO, ri.W_HI), om_alpha_over_omp=0.50345)
    assert cmp_def and not any(r.get("outside_band") for r in cmp_def)

    ck = JsonlCheckpoint(tmp_path / "hi.checkpoint.jsonl", {"v": 1})
    ck.append("mirror_R5_flat|main|7.8000", {"roots": [{"harmonic_n": 13, "gamma_over_Omp": 0.008}, {"harmonic_n": 15, "gamma_over_Omp": 0.002}]})
    gv = ri._build_growth_view(ck, ["mirror_R5_flat"])
    assert gv["series"][0]["x"] == [13, 15]
    assert gv["series"][1]["x"] == [1, 15]


# ---------------------------------------------------------------------------
# PC-wide usage level: the newest instruction wins (defaults.json is read live)
# ---------------------------------------------------------------------------


def test_resolve_workers_rules() -> None:
    assert resolve_workers(None, None, None, None) == (None, "none")
    assert resolve_workers(3, None, None, None) == (3, "run")
    assert resolve_workers(None, None, 6, 100.0) == (6, "global")
    assert resolve_workers(3, None, 6, None) == (3, "run")           # both old-format: as before
    assert resolve_workers(3, None, 6, 100.0) == (6, "global")       # untimed run setting predates levels
    assert resolve_workers(3, 200.0, 6, 100.0) == (3, "run")         # run setting newer
    assert resolve_workers(3, 50.0, 6, 100.0) == (6, "global")       # global newer
    assert resolve_workers(3, 100.0, 6, 100.0) == (3, "global")      # tie: the clamped broadcast copy


def test_global_level_newest_wins_in_both_orders(tmp_path: Path) -> None:
    home = tmp_path / "home"
    home.mkdir()
    rep = RunReporter(title="nw", kind="generic", run_key="nw", workers=2, workers_max=8, home=home, heartbeat_seconds=0.5)
    try:
        assert rep.control().workers is None

        # A global level set after the run started is picked up live (no restart)
        atomic_write_json(home / "defaults.json", {"workers": 6, "level": "custom", "set_at": 1000.0})
        assert rep.control().workers == 6

        # Then a newer per-run request wins ...
        atomic_write_json(rep.control_path, {"seq": 1, "pause": False, "workers": 3, "workers_at": 2000.0})
        assert rep.control().workers == 3

        # ... then a newer global level wins again (same file size: caught by the file identity)
        atomic_write_json(home / "defaults.json", {"workers": 5, "level": "custom", "set_at": 3000.0})
        assert rep.control().workers == 5

        # ... and a newer per-run request wins again
        atomic_write_json(rep.control_path, {"seq": 2, "pause": False, "workers": 4, "workers_at": 4000.0})
        assert rep.control().workers == 4

        # Removing the global level leaves the run's own setting
        (home / "defaults.json").unlink()
        assert rep.control().workers == 4
    finally:
        rep.close(state="finished")


def test_stale_control_from_earlier_session_follows_newer_global_level(tmp_path: Path) -> None:
    home = tmp_path / "home"
    home.mkdir()
    first = RunReporter(title="st", kind="generic", run_key="stale", workers=2, workers_max=8, home=home, heartbeat_seconds=0.5)
    run_id = first.run_id
    # Earlier session: the user had picked 2 workers on the card (old console: no time stamp)
    atomic_write_json(first.control_path, {"seq": 3, "pause": True, "workers": 2, "priority": "idle"})
    assert first.control().pause is True               # the solver sees the pause and stops
    first.close(state="paused")

    # Later, while the run is stopped, the PC-wide level is set
    atomic_write_json(home / "defaults.json", {"workers": 7, "level": "custom", "set_at": time.time()})

    again = RunReporter(title="st", kind="generic", run_key="stale", workers=2, workers_max=8, home=home, heartbeat_seconds=0.5)
    try:
        assert again.run_id == run_id
        ctrl = again.control()
        assert ctrl.workers == 7
        assert ctrl.pause is False                     # the consumed pause is still not re-armed

        # A time-stamped per-run setting older than the global level also loses
        atomic_write_json(again.control_path, {"seq": 3, "pause": False, "workers": 2, "workers_at": 1.0})
        assert again.control().workers == 7
    finally:
        again.close(state="finished")


def test_old_format_defaults_still_work(tmp_path: Path) -> None:
    home = tmp_path / "home"
    home.mkdir()
    atomic_write_json(home / "defaults.json", {"workers": 3})
    assert user_defaults(home) == {"workers": 3}
    rep = RunReporter(title="old", kind="generic", run_key="old", workers=2, workers_max=8, home=home, heartbeat_seconds=0.5)
    try:
        assert rep.control().workers == 3
        # An untimed per-run setting wins over an untimed default, exactly as before
        atomic_write_json(rep.control_path, {"seq": 1, "pause": False, "workers": 5, "priority": "idle"})
        assert rep.control().workers == 5
        # A non-finite or non-numeric time stamp counts as missing
        (home / "defaults.json").write_text('{"workers": 6, "set_at": NaN}', encoding="utf-8")
        assert rep.control().workers == 5
        atomic_write_json(home / "defaults.json", {"workers": 6, "set_at": "yesterday"})
        assert rep.control().workers == 5
    finally:
        rep.close(state="finished")


def test_damaged_defaults_fall_back_and_never_raise(tmp_path: Path) -> None:
    home = tmp_path / "home"
    home.mkdir()
    (home / "defaults.json").write_text("{not json", encoding="utf-8")
    rep = RunReporter(title="dmg", kind="generic", run_key="dmg", workers=2, workers_max=8, home=home, heartbeat_seconds=0.5)
    try:
        assert rep.control().workers is None                    # damaged from the start: no level
        atomic_write_json(rep.control_path, {"seq": 1, "pause": False, "workers": 2})
        assert rep.control().workers == 2                       # the run's own setting still applies

        atomic_write_json(home / "defaults.json", {"workers": 6, "set_at": time.time() + 10.0})
        assert rep.control().workers == 6
        # Damaged after a good value: the last good level is kept, nothing raises
        (home / "defaults.json").write_bytes(bytes([0, 255]) + b"{{garbage")
        for _ in range(3):
            assert rep.control().workers == 6
        # Valid JSON of the wrong shape, or an empty file: treated as no level / last good, never raises
        atomic_write_json(home / "defaults.json", [1, 2, 3])
        assert rep.control().workers == 2
        (home / "defaults.json").write_bytes(b"")
        assert rep.control().workers == 2
    finally:
        rep.close(state="finished")
