"""Acceptance tests for the governed worker pool (``opentrap.govpool``).

Every test uses a temporary ``OPENTRAP_HOME`` and must leave no child process behind.  The timing
gates measure counters and CPU time going flat, not speed, so they hold on a loaded machine.
Measured delays are printed (run with ``-s`` to see them).
"""

from __future__ import annotations

import multiprocessing as mp
import os
import subprocess
import sys
import threading
import time
from pathlib import Path

import pytest

psutil = pytest.importorskip("psutil")

import _govpool_units as units
from opentrap import govpool
from opentrap.govpool import GovernedPool, UnitError, WorkerDied, reap_leftover_workers
from opentrap.runctl import RunReporter, atomic_write_json

TESTS_DIR = Path(__file__).resolve().parent
SRC_DIR = TESTS_DIR.parent / "src"
CTX = mp.get_context("spawn")


@pytest.fixture(autouse=True)
def _isolated_home_and_no_leftovers(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    home = tmp_path / "opentrap_home"
    home.mkdir(parents=True, exist_ok=True)
    monkeypatch.setenv("OPENTRAP_HOME", str(home))
    yield home
    me = psutil.Process()
    deadline = time.monotonic() + 5.0
    kids = me.children(recursive=True)
    while kids and time.monotonic() < deadline:
        time.sleep(0.1)
        kids = [k for k in me.children(recursive=True) if k.is_running() and k.status() != psutil.STATUS_ZOMBIE]
    for k in kids:                                  # clean up so one failure does not cascade, then fail
        try:
            k.resume()
            k.kill()
        except psutil.Error:
            pass
    assert not kids, f"child processes left behind: {[k.pid for k in kids]}"


def _shared(n: int):
    return CTX.RawArray("q", n), CTX.RawArray("q", n), CTX.RawArray("q", n)


def _wait_until(cond, timeout: float, step: float = 0.05) -> bool:
    end = time.monotonic() + timeout
    while time.monotonic() < end:
        if cond():
            return True
        time.sleep(step)
    return bool(cond())


def _cpu(pid: int) -> float:
    t = psutil.Process(pid).cpu_times()
    return t.user + t.system


def test_imports_from_this_checkout() -> None:
    assert Path(govpool.__file__).resolve().is_relative_to(SRC_DIR.resolve())
    from opentrap import runctl

    assert runctl.GovernedPool is GovernedPool                     # lazy re-export


# 1 + 2 -------------------------------------------------------------------------------------------

def test_freeze_within_2s_then_thaw_and_finish_once() -> None:
    counters, starts, pids = _shared(4)
    seen_max = [0] * 4
    with GovernedPool(4, initializer=units.init, initargs=(counters, starts, pids)) as pool:
        for slot in range(4):
            pool.submit(slot, units.spin, slot, 4.0)
        assert _wait_until(lambda: all(starts[i] == 1 and counters[i] > 0 for i in range(4)), 30.0)
        time.sleep(1.0)

        def monotone() -> None:
            for i in range(4):
                assert counters[i] >= seen_max[i], "a counter went back: a unit restarted"
                seen_max[i] = counters[i]

        monotone()
        t_call = time.perf_counter()
        assert pool.set_target(1) == 1
        freeze_call_s = time.perf_counter() - t_call
        frozen = set(pool.frozen_pids())
        assert len(frozen) == 3 and pool.n_active == 1 and pool.n_suspended == 3
        slot_of = {pids[i]: i for i in range(4)}
        frozen_slots = {slot_of[p] for p in frozen}
        (live_slot,) = set(range(4)) - frozen_slots

        # Within 2 s of the call: a 1 s window in which the three frozen counters and CPU times are flat
        # and the remaining one advances.
        flat_at = None
        while flat_at is None and time.perf_counter() - t_call <= 2.0:
            w0 = time.perf_counter() - t_call
            c0 = [counters[i] for i in range(4)]
            cpu0 = {p: _cpu(p) for p in frozen}
            time.sleep(1.0)
            c1 = [counters[i] for i in range(4)]
            cpu1 = {p: _cpu(p) for p in frozen}
            monotone()
            if (all(c1[i] == c0[i] for i in frozen_slots) and c1[live_slot] > c0[live_slot]
                    and all(cpu1[p] - cpu0[p] < 0.02 for p in frozen)):
                flat_at = w0
            else:
                time.sleep(0.1)
        print(f"\nMEASURED freeze: set_target call {freeze_call_s * 1e3:.1f} ms; flat 1 s window began "
              f"{flat_at if flat_at is None else round(flat_at, 3)} s after the call")
        assert flat_at is not None and flat_at <= 2.0

        # 2: thaw; every counter advances again, from where it was
        before = [counters[i] for i in range(4)]
        pool.set_target(4)
        assert pool.n_suspended == 0 and pool.n_active == 4
        assert _wait_until(lambda: all(counters[i] > before[i] for i in range(4)), 5.0), "not all thawed"
        monotone()
        results = {}
        end = time.monotonic() + 60.0
        while len(results) < 4 and time.monotonic() < end:
            for key, res in pool.poll(timeout=0.5):
                assert key not in results, "unit returned twice"
                results[key] = res
            monotone()
        assert sorted(results) == [0, 1, 2, 3]
        for slot, res in results.items():
            assert not isinstance(res, BaseException), res
            assert res["slot"] == slot
            assert res["ticks"] == counters[slot]                   # one continuous run, never restarted
            assert res["pid"] == pids[slot]
            assert starts[slot] == 1                                # each unit started exactly once
        assert pool.outstanding == 0


# 3 -----------------------------------------------------------------------------------------------

def test_queue_never_exceeds_target() -> None:
    with GovernedPool(4, target=2) as pool:
        for k in range(10):
            pool.submit(k, units.timed_nap, k, 0.3)
        results = {}
        end = time.monotonic() + 30.0
        while len(results) < 10 and time.monotonic() < end:
            assert pool.n_active <= 2 and pool.n_suspended == 0
            for key, res in pool.poll(timeout=0.05):
                assert key not in results
                results[key] = res
    assert sorted(results) == list(range(10))
    events = sorted([(r[1], 1) for r in results.values()] + [(r[2], -1) for r in results.values()],
                    key=lambda e: (e[0], e[1]))
    running = peak = 0
    for _, d in events:
        running += d
        peak = max(peak, running)
    assert peak <= 2, f"{peak} units overlapped with target 2"


# 4 -----------------------------------------------------------------------------------------------

def test_target_flipping_while_units_finish() -> None:
    n_units = 48
    with GovernedPool(4) as pool:
        for k in range(n_units):
            pool.submit(k, units.nap, k, 0.2)
        stop = threading.Event()
        flips = [0]

        def flipper() -> None:
            t = 1
            while not stop.is_set():
                pool.set_target(t)
                flips[0] += 1
                t = 5 - t                              # 1 <-> 4
                stop.wait(0.1)

        th = threading.Thread(target=flipper, daemon=True)
        th.start()
        results = {}
        t0 = time.monotonic()
        try:
            while len(results) < n_units:
                assert time.monotonic() - t0 < 40.0, f"pool stalled with {len(results)}/{n_units} back"
                for key, res in pool.poll(timeout=0.2):
                    assert key not in results, "unit returned twice"
                    results[key] = res
        finally:
            stop.set()
            th.join(2.0)
        assert pool.outstanding == 0
    assert results == {k: 2 * k for k in range(n_units)}
    assert flips[0] >= 10


# 5 -----------------------------------------------------------------------------------------------

def test_follows_machine_wide_level_end_to_end(_isolated_home_and_no_leftovers: Path) -> None:
    home = _isolated_home_and_no_leftovers
    atomic_write_json(home / "defaults.json", {"workers": 4, "level": "custom", "set_at": time.time()})
    rep = RunReporter("govpool e2e", kind="govpool-test", home=home, workers=4, workers_max=4)
    counters, starts, pids = _shared(4)
    try:
        with GovernedPool(4, initializer=units.init, initargs=(counters, starts, pids), run_dir=rep.run_dir) as pool:
            assert (rep.run_dir / govpool.LEFTOVER_FILE_NAME).is_file()
            pool.follow(rep)
            assert pool.target == 4
            for slot in range(4):
                pool.submit(slot, units.spin, slot, 30.0)
            assert _wait_until(lambda: all(starts[i] == 1 and counters[i] > 0 for i in range(4)), 30.0)
            assert pool.n_active == 4
            # The Run Console's format: {"workers": N, "level": ..., "set_at": time stamp}
            t0 = time.perf_counter()
            atomic_write_json(home / "defaults.json", {"workers": 1, "level": "light", "set_at": round(time.time(), 3)})
            ok = _wait_until(lambda: pool.n_suspended == 3 and pool.n_active == 1, 5.0, step=0.01)
            delay = time.perf_counter() - t0
            print(f"\nMEASURED end-to-end: defaults.json 4 -> 1 to three workers frozen in {delay:.3f} s")
            assert ok and delay < 5.0
            assert rep.snapshot()["workers"] == 1
            frozen = pool.frozen_pids()
            cpu0 = {p: _cpu(p) for p in frozen}
            time.sleep(0.5)
            assert all(_cpu(p) - cpu0[p] < 0.02 for p in frozen)
            # And back up
            atomic_write_json(home / "defaults.json", {"workers": 4, "level": "custom", "set_at": round(time.time(), 3)})
            assert _wait_until(lambda: pool.n_suspended == 0 and pool.n_active == 4, 5.0, step=0.01)
            assert pool.follow_error is None
            report = pool.shutdown(grace_s=0.0)
            assert sorted(report.abandoned) == [0, 1, 2, 3]
        assert not (rep.run_dir / govpool.LEFTOVER_FILE_NAME).exists()
    finally:
        rep.close("finished")


# 6 -----------------------------------------------------------------------------------------------

def test_exceptions_come_back_and_dead_worker_is_replaced() -> None:
    with GovernedPool(2) as pool:
        pool.submit("bad", units.fail, "boom")
        pool.submit("odd", units.fail_oddly)
        pool.submit("dies", units.die, 7)
        pool.submit("ok", units.nap, 21, 0.0)
        results = {}
        end = time.monotonic() + 30.0
        while len(results) < 4 and time.monotonic() < end:
            results.update(pool.poll(timeout=0.5))
        assert isinstance(results["bad"], ValueError) and str(results["bad"]) == "boom"
        assert isinstance(results["odd"], UnitError) and results["odd"].type_name == "_Unpicklable"
        assert isinstance(results["dies"], WorkerDied) and results["dies"].exitcode == 7
        assert results["ok"] == 42
        assert pool.n_replaced == 1 and len(pool.dead_workers) == 1
        assert len(pool.worker_pids) == 2
        pool.submit("after", units.nap, 5, 0.0)                     # the pool still works
        pool.submit("after2", units.nap, 6, 0.0)
        more = {}
        end = time.monotonic() + 30.0
        while len(more) < 2 and time.monotonic() < end:
            more.update(pool.poll(timeout=0.5))
        assert more == {"after": 10, "after2": 12}


# 7 -----------------------------------------------------------------------------------------------

def _three_spinning_two_frozen(pool: GovernedPool, starts, counters) -> None:
    for slot in range(3):
        pool.submit(slot, units.spin, slot, 120.0)
    pool.submit("queued", units.nap, 1, 0.0)
    assert _wait_until(lambda: all(starts[i] == 1 and counters[i] > 0 for i in range(3)), 30.0)
    pool.set_target(1)
    assert pool.n_suspended == 2 and pool.n_active == 1


def test_shutdown_with_frozen_workers_leaves_nothing() -> None:
    counters, starts, pids = _shared(3)
    pool = GovernedPool(3, initializer=units.init, initargs=(counters, starts, pids))
    worker_pids = pool.worker_pids
    _three_spinning_two_frozen(pool, starts, counters)
    t0 = time.perf_counter()
    report = pool.shutdown(grace_s=1.0)
    took = time.perf_counter() - t0
    assert sorted(report.abandoned) == [0, 1, 2]
    assert report.not_started == ["queued"]
    assert took < 6.0
    assert not any(psutil.pid_exists(p) for p in worker_pids)
    assert psutil.Process().children(recursive=True) == []


def test_with_block_exception_leaves_nothing() -> None:
    counters, starts, pids = _shared(3)
    with pytest.raises(RuntimeError, match="script failed"):
        with GovernedPool(3, initializer=units.init, initargs=(counters, starts, pids)) as pool:
            _three_spinning_two_frozen(pool, starts, counters)
            raise RuntimeError("script failed")
    assert sorted(pool.last_shutdown.abandoned) == [0, 1, 2]
    assert psutil.Process().children(recursive=True) == []


# Leftovers after a hard-killed parent --------------------------------------------------------------

_PARENT_SCRIPT = r"""
import sys, time, json
sys.path.insert(0, sys.argv[1]); sys.path.insert(0, sys.argv[2])
import multiprocessing as mp
import _govpool_units as units
from opentrap.govpool import GovernedPool

if __name__ == "__main__":
    ctx = mp.get_context("spawn")
    c, s, p = ctx.RawArray("q", 2), ctx.RawArray("q", 2), ctx.RawArray("q", 2)
    pool = GovernedPool(2, initializer=units.init, initargs=(c, s, p), run_dir=sys.argv[3])
    for i in range(2):
        pool.submit(i, units.spin, i, 600.0)
    while not all(s[i] == 1 for i in range(2)):
        time.sleep(0.05)
    pool.set_target(1)
    with open(sys.argv[4], "w") as fh:
        json.dump({"workers": pool.worker_pids, "frozen": pool.frozen_pids(), "job_ok": pool.job_ok}, fh)
    time.sleep(600)
"""


def test_hard_killed_parent_leaves_no_frozen_orphan(tmp_path: Path) -> None:
    import json

    script = tmp_path / "parent.py"
    script.write_text(_PARENT_SCRIPT, encoding="utf-8")
    out = tmp_path / "pids.json"
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    env = dict(os.environ, PYTHONIOENCODING="utf-8")
    log = open(tmp_path / "parent.log", "wb")
    parent = subprocess.Popen([sys.executable, str(script), str(SRC_DIR), str(TESTS_DIR), str(run_dir), str(out)],
                              stdout=log, stderr=subprocess.STDOUT, env=env)
    workers: list[psutil.Process] = []
    try:
        assert _wait_until(lambda: out.is_file() and out.stat().st_size > 0, 40.0), (tmp_path / "parent.log").read_text()
        info = json.loads(out.read_text())
        assert len(info["frozen"]) == 1
        workers = [psutil.Process(p) for p in info["workers"]]
        assert (run_dir / govpool.LEFTOVER_FILE_NAME).is_file()
        t_kill = time.perf_counter()
        parent.kill()                                               # hard kill: no cleanup code runs
        parent.wait(10)
        gone = _wait_until(lambda: not any(w.is_running() for w in workers), 5.0, step=0.01)
        print(f"\nMEASURED hard kill: job_ok={info['job_ok']}, frozen orphan gone={gone} "
              f"{time.perf_counter() - t_kill:.3f} s after the kill")
        if sys.platform == "win32" and info["job_ok"]:
            assert gone, "job object did not end the workers with the parent"
        # Whatever is still there (no job object), the next start on the same run_dir ends it.
        reaped = reap_leftover_workers(run_dir)
        assert not any(w.is_running() for w in workers), reaped
        assert not (run_dir / govpool.LEFTOVER_FILE_NAME).exists()
    finally:
        for w in workers:
            try:
                w.resume()
                w.kill()
            except psutil.Error:
                pass
        if parent.poll() is None:
            parent.kill()
            parent.wait(10)
        log.close()


def test_reaper_touches_only_orphans_of_a_dead_parent(tmp_path: Path) -> None:
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    child = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(60)"])
    try:
        cp = psutil.Process(child.pid)
        me = psutil.Process()
        rec = {"pid": cp.pid, "create_time": cp.create_time()}
        # Parent alive (this process): nothing is touched.
        atomic_write_json(run_dir / govpool.LEFTOVER_FILE_NAME,
                          {"parent": {"pid": me.pid, "create_time": me.create_time()}, "workers": [rec]})
        assert reap_leftover_workers(run_dir) == [] and cp.is_running()
        # Same PID, wrong create time: not the recorded process, not touched.
        atomic_write_json(run_dir / govpool.LEFTOVER_FILE_NAME,
                          {"parent": {"pid": 4, "create_time": 1.0},
                           "workers": [{"pid": cp.pid, "create_time": cp.create_time() - 100.0}]})
        assert reap_leftover_workers(run_dir) == [] and cp.is_running()
        # Parent gone, exact match, frozen: ended.
        cp.suspend()
        atomic_write_json(run_dir / govpool.LEFTOVER_FILE_NAME,
                          {"parent": {"pid": 4, "create_time": 1.0}, "workers": [rec]})
        assert reap_leftover_workers(run_dir) == [cp.pid]
        child.wait(5)
    finally:
        if child.poll() is None:
            child.kill()
            child.wait(5)
