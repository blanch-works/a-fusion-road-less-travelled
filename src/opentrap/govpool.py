"""A process pool whose number of *computing* workers follows a target that can change at any time.

Why it exists
-------------
Scripts used to honour a lower PC-usage level (``RunReporter.control().workers``) only by handing out
no new work, so a pool whose units take 20 minutes kept loading the PC for 20 minutes after the user
asked for less.  :class:`GovernedPool` instead *freezes* surplus workers in the middle of their unit
(``psutil.Process.suspend``): a frozen worker keeps its memory and progress and uses no processor
time.  When the target rises it is thawed and carries on where it stopped.  Nothing is recomputed,
no unit is lost or run twice.

Design (the parts that matter for correctness)
----------------------------------------------
* Each worker is a ``spawn`` process with **its own** duplex ``multiprocessing.Pipe``.  Nothing is
  shared between workers (no common call queue, no common result pipe, no lock), so a frozen worker
  can never hold something another process needs.  ``concurrent.futures.ProcessPoolExecutor`` cannot
  be frozen safely from outside for exactly that reason.  Do not hand workers a shared
  ``multiprocessing.Queue`` / ``Lock`` / ``Manager`` proxy through ``initargs`` either: a worker frozen
  while holding its lock stalls everybody.  To stream partial results out of a long unit use
  :func:`emit`, which goes through the worker's own pipe.
* The parent hands one unit at a time to an idle worker.  Only workers busy with a unit are ever
  frozen; idle workers are simply not given work.  A worker is always thawed before it is given a
  new unit and before the parent reads from its pipe (the read could otherwise block on a message
  half-written at the instant of freezing), so the parent never waits on a frozen process.
* Race "unit finishes at the instant it is frozen": the result sits in that worker's pipe; the next
  :meth:`GovernedPool.poll` sees the pipe readable, thaws the worker, reads the result and returns
  it.  The worker is then idle and counts against nothing.
* Which worker to freeze when the target drops: the one whose current unit started most recently
  (least work parked).  Which to thaw first when it rises: the one frozen longest.
* Workers set themselves to the lowest scheduling class (``lower_priority("idle")``) and pin the BLAS
  thread counts (``OMP/MKL/OPENBLAS_NUM_THREADS=1``, set in their environment before they start).

Following the Run Console
-------------------------
``pool.follow(reporter)`` starts a small thread in the parent that calls ``reporter.control()`` every
``interval`` seconds (default 0.5 s) and applies ``control().workers`` with :meth:`set_target` (and
``reporter.set_workers``).  ``control()`` does one ``stat`` of ``defaults.json`` per call and re-parses
the file whenever its identity, time stamp or size changed, and it reads the run's ``control.json``
every call, so a new PC-usage level is seen at the next poll.  The end-to-end delay from the Run
Console writing ``defaults.json`` to the surplus workers being frozen is therefore bounded by
``interval`` + one ``control()`` call (a few ms) + the suspend calls (well under 10 ms each), i.e.
about 0.5 s with the default, independent of how long the script's own loop takes between
``poll()`` calls.  (``RunReporter`` backs off reading ``control.json`` for 5 s after a file error;
``defaults.json`` is unaffected by that back-off.)  PAUSE is not handled by the pool: scripts keep
checking ``PauseRequest`` / ``control().pause`` exactly as before.

Leftover workers
----------------
* Normal exit, exceptions, ``with``-block exit, interpreter exit (``atexit``): every worker is
  thawed and then ended; :meth:`shutdown` reports the abandoned keys.
* Parent dies while workers run: each worker has a watchdog thread waiting on the parent's process
  handle and exits at once.
* Parent is hard-killed while workers are **frozen**: a frozen worker's watchdog is frozen too.  On
  Windows every worker is put in a Job object created with ``KILL_ON_JOB_CLOSE``; the parent holds
  the only handle, so when the parent dies for any reason Windows closes the handle and kills every
  worker in the job, frozen or not.  If the job cannot be set up (``pool.job_ok`` is False) or on
  other platforms, pass ``run_dir`` (e.g. ``reporter.run_dir``): the pool records the workers'
  PID + process create time and the parent's PID + create time in ``run_dir/govpool_workers.json``,
  and the next pool started on the same ``run_dir`` ends recorded workers whose parent is gone
  (exact PID + create-time match only, so a reused PID is never touched, and never while the
  recorded parent is still alive).  Without a job object and without ``run_dir`` a frozen orphan
  stays until it is ended by hand (Task Manager / ``psutil``).

Known limits
------------
* On POSIX, suspension is ``SIGSTOP``/``SIGCONT``, which do not nest: a Run Console "unfreeze" of the
  whole run would also wake workers this pool froze (they are frozen again only at the next target
  change).  On Windows suspensions nest (``NtSuspendProcess`` counts), so the console's freeze/unfreeze
  and this pool's freezing compose correctly.
* The parent's own process is not governed; the pool only bounds the workers.
* A frozen worker keeps its memory.  With ``max_workers`` workers and a target of 1, up to
  ``max_workers - 1`` units' working sets stay resident.

Typical use::

    from opentrap.govpool import GovernedPool

    with GovernedPool(max_workers=8, initializer=_init, initargs=(...,), run_dir=reporter.run_dir) as pool:
        pool.follow(reporter)                       # the PC-usage level now governs the pool live
        for t in tasks:
            pool.submit(t["key"], run_task, t)
        while pool.outstanding:
            if pause.requested() or reporter.control().pause:
                report = pool.shutdown(grace_s=GRACE_S); break
            for key, res in pool.poll(timeout=2.0):
                if isinstance(res, BaseException): ...   # the unit raised (or its worker died)
                else: ...                                 # checkpoint it
"""

from __future__ import annotations

import collections
import multiprocessing as mp
import multiprocessing.connection as mpc
from multiprocessing.reduction import ForkingPickler
import os
import pickle
import sys
import threading
import time
import traceback
import weakref
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Iterable

import psutil

from .runctl import atomic_write_json, lower_priority, read_json_atomic

__all__ = [
    "GovernedPool",
    "ShutdownReport",
    "UnitError",
    "WorkerDied",
    "emit",
    "reap_leftover_workers",
    "LEFTOVER_FILE_NAME",
]

BLAS_ENV_VARS = ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS")
LEFTOVER_FILE_NAME = "govpool_workers.json"
_PRIORITIES = ("idle", "below_normal")
_STOP = ("stop",)


class UnitError(Exception):
    """A unit raised in its worker and the original exception could not be sent back as it was."""

    def __init__(self, key: Any, type_name: str, message: str, tb: str) -> None:
        super().__init__(f"unit {key!r} raised {type_name}: {message}")
        self.key = key
        self.type_name = type_name
        self.message = message
        self.remote_traceback = tb

    def __reduce__(self) -> tuple:
        return (UnitError, (self.key, self.type_name, self.message, self.remote_traceback))


class WorkerDied(Exception):
    """The worker process running this unit ended without returning a result (crash, kill, OOM)."""

    def __init__(self, key: Any, exitcode: int | None) -> None:
        super().__init__(f"worker running unit {key!r} died (exit code {exitcode})")
        self.key = key
        self.exitcode = exitcode

    def __reduce__(self) -> tuple:
        return (WorkerDied, (self.key, self.exitcode))


@dataclass
class ShutdownReport:
    """What :meth:`GovernedPool.shutdown` did."""

    finished: list[tuple[Any, Any]] = field(default_factory=list)   # (key, result/exception) collected during the grace
    abandoned: list[Any] = field(default_factory=list)              # units that were running (or frozen) and were cut off
    not_started: list[Any] = field(default_factory=list)            # queued units never handed to a worker
    terminated_pids: list[int] = field(default_factory=list)


# ----------------------------------------------------------------------------------------------
# Worker side
# ----------------------------------------------------------------------------------------------

_W_CONN: Any = None
_W_KEY: Any = None
_W_SEND_LOCK = threading.Lock()


def emit(obj: Any) -> bool:
    """Send an interim message for the current unit to the parent (inside a worker only).

    The parent collects them with :meth:`GovernedPool.take_emitted` as ``(key, obj)``.  Uses the
    worker's own pipe, so it is safe under freezing.  Returns ``False`` outside a pool worker.
    """
    if _W_CONN is None:
        return False
    with _W_SEND_LOCK:
        _W_CONN.send(("emit", _W_KEY, obj))
    return True


def _watch_parent() -> None:
    """Exit this worker as soon as the parent process is gone."""
    try:
        parent = mp.parent_process()
        if parent is not None and getattr(parent, "sentinel", None) is not None:
            mpc.wait([parent.sentinel])
            os._exit(3)
    except Exception:
        pass
    ppid = os.getppid()
    try:
        pp = psutil.Process(ppid)
        ct = pp.create_time()
    except psutil.Error:
        os._exit(3)
    while True:
        time.sleep(1.0)
        try:
            if not pp.is_running() or pp.create_time() != ct:
                os._exit(3)
        except psutil.Error:
            os._exit(3)


def _safe_send(conn: Any, msg: tuple) -> None:
    with _W_SEND_LOCK:
        conn.send(msg)


def _worker_main(conn: Any, initializer: Callable | None, initargs: tuple, priority: str) -> None:
    global _W_CONN, _W_KEY
    for v in BLAS_ENV_VARS:
        os.environ.setdefault(v, "1")
    try:
        lower_priority(priority)
    except Exception:
        pass
    threading.Thread(target=_watch_parent, name="govpool-watchdog", daemon=True).start()
    _W_CONN = conn
    if initializer is not None:
        try:
            initializer(*initargs)
        except BaseException as exc:  # noqa: BLE001 - reported to the parent, then this worker ends
            try:
                _safe_send(conn, ("init_failed", None, f"{type(exc).__name__}: {exc}\n{traceback.format_exc()}"))
            finally:
                os._exit(4)
    while True:
        try:
            msg = conn.recv()
        except (EOFError, OSError):
            os._exit(0)
        if msg == _STOP or not isinstance(msg, tuple) or msg[0] != "task":
            break
        _, key, blob = msg
        _W_KEY = key
        try:
            fn, args = pickle.loads(blob)                # inside the try: an import error is this unit's error
            result = fn(*args)
        except BaseException as exc:  # noqa: BLE001 - every failure goes back as this unit's result
            tb = traceback.format_exc()
            try:
                pickle.loads(pickle.dumps(exc))          # must survive the trip, or the parent's read fails
                payload: BaseException = exc
            except Exception:
                payload = UnitError(key, type(exc).__name__, str(exc), tb)
            try:
                _safe_send(conn, ("err", key, payload, tb))
            except Exception:
                _safe_send(conn, ("err", key, UnitError(key, type(exc).__name__, str(exc), tb), tb))
            if isinstance(exc, (KeyboardInterrupt, SystemExit)):
                break
        else:
            try:
                _safe_send(conn, ("ok", key, result))
            except Exception as exc:  # unpicklable result
                tb = traceback.format_exc()
                _safe_send(conn, ("err", key, UnitError(key, type(exc).__name__, f"result could not be sent: {exc}", tb), tb))
        _W_KEY = None
    try:
        conn.close()
    except OSError:
        pass


# ----------------------------------------------------------------------------------------------
# Windows Job object: every worker dies with the parent's last handle, frozen or not
# ----------------------------------------------------------------------------------------------

class _KillOnCloseJob:
    def __init__(self) -> None:
        self.handle = None
        if sys.platform != "win32":
            return
        import ctypes
        from ctypes import wintypes

        k32 = ctypes.WinDLL("kernel32", use_last_error=True)

        class IO_COUNTERS(ctypes.Structure):
            _fields_ = [(n, ctypes.c_ulonglong) for n in (
                "ReadOperationCount", "WriteOperationCount", "OtherOperationCount",
                "ReadTransferCount", "WriteTransferCount", "OtherTransferCount")]

        class BASIC(ctypes.Structure):
            _fields_ = [
                ("PerProcessUserTimeLimit", ctypes.c_longlong),
                ("PerJobUserTimeLimit", ctypes.c_longlong),
                ("LimitFlags", wintypes.DWORD),
                ("MinimumWorkingSetSize", ctypes.c_size_t),
                ("MaximumWorkingSetSize", ctypes.c_size_t),
                ("ActiveProcessLimit", wintypes.DWORD),
                ("Affinity", ctypes.c_size_t),
                ("PriorityClass", wintypes.DWORD),
                ("SchedulingClass", wintypes.DWORD),
            ]

        class EXTENDED(ctypes.Structure):
            _fields_ = [
                ("BasicLimitInformation", BASIC),
                ("IoInfo", IO_COUNTERS),
                ("ProcessMemoryLimit", ctypes.c_size_t),
                ("JobMemoryLimit", ctypes.c_size_t),
                ("PeakProcessMemoryUsed", ctypes.c_size_t),
                ("PeakJobMemoryUsed", ctypes.c_size_t),
            ]

        k32.CreateJobObjectW.argtypes = [ctypes.c_void_p, ctypes.c_wchar_p]
        k32.CreateJobObjectW.restype = ctypes.c_void_p
        k32.SetInformationJobObject.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_void_p, wintypes.DWORD]
        k32.SetInformationJobObject.restype = wintypes.BOOL
        k32.OpenProcess.argtypes = [wintypes.DWORD, wintypes.BOOL, wintypes.DWORD]
        k32.OpenProcess.restype = ctypes.c_void_p
        k32.AssignProcessToJobObject.argtypes = [ctypes.c_void_p, ctypes.c_void_p]
        k32.AssignProcessToJobObject.restype = wintypes.BOOL
        k32.CloseHandle.argtypes = [ctypes.c_void_p]
        k32.CloseHandle.restype = wintypes.BOOL
        self._k32 = k32
        h = k32.CreateJobObjectW(None, None)
        if not h:
            return
        info = EXTENDED()
        info.BasicLimitInformation.LimitFlags = 0x00002000          # JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE
        if not k32.SetInformationJobObject(h, 9, ctypes.byref(info), ctypes.sizeof(info)):  # ExtendedLimitInformation
            k32.CloseHandle(h)
            return
        self.handle = h

    def assign(self, pid: int) -> bool:
        if self.handle is None:
            return False
        ph = self._k32.OpenProcess(0x0100 | 0x0001, False, pid)      # PROCESS_SET_QUOTA | PROCESS_TERMINATE
        if not ph:
            return False
        try:
            return bool(self._k32.AssignProcessToJobObject(self.handle, ph))
        finally:
            self._k32.CloseHandle(ph)

    def close(self) -> None:
        if self.handle is not None:
            h, self.handle = self.handle, None
            self._k32.CloseHandle(h)


# ----------------------------------------------------------------------------------------------
# Leftover record (PID + create time)
# ----------------------------------------------------------------------------------------------

def _matches(pid: Any, ctime: Any) -> psutil.Process | None:
    """The live process with exactly this PID and create time, else ``None``."""
    try:
        p = psutil.Process(int(pid))
        if abs(p.create_time() - float(ctime)) < 1e-3:
            return p
    except (psutil.Error, TypeError, ValueError, OverflowError):
        pass
    return None


def reap_leftover_workers(run_dir: Path | str) -> list[int]:
    """End workers recorded in ``run_dir/govpool_workers.json`` whose recorded parent is gone.

    Only processes matching a recorded PID *and* create time are touched, and only when the recorded
    parent (PID + create time) no longer exists.  Returns the PIDs ended.  Never raises.
    """
    path = Path(run_dir) / LEFTOVER_FILE_NAME
    try:
        rec = read_json_atomic(path, default=None, retries=4)
    except Exception:
        return []
    if not isinstance(rec, dict):
        return []
    parent = rec.get("parent") or {}
    if _matches(parent.get("pid"), parent.get("create_time")) is not None:
        return []                                       # that pool is still alive: not ours to touch
    ended: list[int] = []
    procs = []
    for w in rec.get("workers") or []:
        if not isinstance(w, dict):
            continue
        p = _matches(w.get("pid"), w.get("create_time"))
        if p is None:
            continue
        try:
            p.resume()
        except psutil.Error:
            pass
        try:
            p.kill()
            procs.append(p)
            ended.append(p.pid)
        except psutil.Error:
            pass
    if procs:
        psutil.wait_procs(procs, timeout=5.0)
    try:
        path.unlink()
    except OSError:
        pass
    return ended


# ----------------------------------------------------------------------------------------------
# Parent side
# ----------------------------------------------------------------------------------------------

class _Worker:
    __slots__ = ("proc", "ps", "conn", "key", "started", "frozen_at", "create_time")

    def __init__(self, proc: Any, conn: Any) -> None:
        self.proc = proc
        self.conn = conn
        self.ps = psutil.Process(proc.pid)
        self.create_time = self.ps.create_time()
        self.key: Any = None
        self.started = 0.0
        self.frozen_at: float | None = None

    @property
    def busy(self) -> bool:
        return self.key is not None


_NO_KEY = object()


def _emergency_cleanup(workers: list[_Worker], job: _KillOnCloseJob) -> None:
    """Finaliser / atexit hook: thaw and end every worker still alive.  Never raises."""
    for w in list(workers):
        try:
            if w.frozen_at is not None:
                w.ps.resume()
        except Exception:
            pass
        try:
            if w.proc.is_alive():
                w.proc.kill()
        except Exception:
            pass
    for w in list(workers):
        try:
            w.proc.join(2.0)
        except Exception:
            pass
    try:
        job.close()
    except Exception:
        pass


class GovernedPool:
    """``max_workers`` spawn processes, of which at most ``target`` compute at any moment.

    Parameters
    ----------
    max_workers : number of worker processes (all started at once, idle until given work).
    initializer, initargs : run once in every worker at start (module-level callable).
    priority : ``"idle"`` (default) or ``"below_normal"``, set by every worker at start.
    target : initial number of computing workers (default ``max_workers``).
    run_dir : optional folder of the run (e.g. ``reporter.run_dir``) for the leftover record; on
        start, workers left there by a hard-killed earlier pool of the same run are ended.
    exit_grace_s : grace for in-flight units when the ``with`` block ends normally (on an exception
        in the block the grace is 0).
    """

    def __init__(
        self,
        max_workers: int,
        initializer: Callable | None = None,
        initargs: tuple = (),
        priority: str = "idle",
        *,
        target: int | None = None,
        run_dir: Path | str | None = None,
        exit_grace_s: float = 5.0,
        mp_context: Any = None,
    ) -> None:
        if int(max_workers) < 1:
            raise ValueError("at least one worker is needed")
        if priority not in _PRIORITIES:
            raise ValueError(f"priority must be one of {_PRIORITIES}")
        self.max_workers = int(max_workers)
        self._initializer = initializer
        self._initargs = tuple(initargs)
        self._priority = priority
        self._ctx = mp_context if mp_context is not None else mp.get_context("spawn")
        self._lock = threading.RLock()
        self._target = self._clamp(self.max_workers if target is None else target)
        self._queue: collections.deque[tuple[Any, bytes]] = collections.deque()
        self._ready: list[tuple[Any, Any]] = []
        self._emitted: list[tuple[Any, Any]] = []
        self._workers: list[_Worker] = []
        self._dead_workers: list[tuple[int, int | None, Any]] = []   # (pid, exitcode, key) for reporting
        self._closed = False
        self._stopping = False
        self._broken: str | None = None
        self._exit_grace_s = float(exit_grace_s)
        self._follow_thread: threading.Thread | None = None
        self._follow_stop = threading.Event()
        self.follow_error: BaseException | None = None
        self.n_replaced = 0
        self.run_dir = Path(run_dir) if run_dir is not None else None
        self.reaped_pids: list[int] = reap_leftover_workers(self.run_dir) if self.run_dir is not None else []
        self._job = _KillOnCloseJob()
        self.job_ok = self._job.handle is not None
        self._finalizer = weakref.finalize(self, _emergency_cleanup, self._workers, self._job)
        try:
            for _ in range(self.max_workers):
                self._workers.append(self._start_worker())
        except BaseException:
            self._finalizer()
            raise
        self._write_record()

    # -- small helpers --------------------------------------------------------------------------

    def _clamp(self, n: Any) -> int:
        return max(1, min(self.max_workers, int(n)))

    def _start_worker(self) -> _Worker:
        parent_conn, child_conn = self._ctx.Pipe(duplex=True)
        proc = self._ctx.Process(
            target=_worker_main,
            args=(child_conn, self._initializer, self._initargs, self._priority),
            name="govpool-worker",
            daemon=True,
        )
        saved = {v: os.environ.get(v) for v in BLAS_ENV_VARS}
        try:
            for v in BLAS_ENV_VARS:
                os.environ[v] = "1"
            proc.start()
        finally:
            for v, old in saved.items():
                if old is None:
                    os.environ.pop(v, None)
                else:
                    os.environ[v] = old
        child_conn.close()
        if self._job.handle is not None and not self._job.assign(proc.pid):
            self.job_ok = False
        return _Worker(proc, parent_conn)

    def _write_record(self) -> None:
        if self.run_dir is None:
            return
        try:
            me = psutil.Process()
            atomic_write_json(self.run_dir / LEFTOVER_FILE_NAME, {
                "parent": {"pid": me.pid, "create_time": me.create_time()},
                "workers": [{"pid": w.proc.pid, "create_time": w.create_time} for w in self._workers],
            })
        except Exception:
            pass

    def _freeze(self, w: _Worker) -> None:
        try:
            w.ps.suspend()
            w.frozen_at = time.monotonic()
        except psutil.Error:
            pass                                   # it died: the sentinel reports it at the next poll

    def _thaw(self, w: _Worker) -> None:
        if w.frozen_at is None:
            return
        try:
            w.ps.resume()
        except psutil.Error:
            pass
        w.frozen_at = None

    def _rebalance(self) -> None:
        """Freeze, thaw and dispatch so that exactly ``min(target, units)`` workers compute."""
        if self._closed or self._stopping:
            return
        running = [w for w in self._workers if w.busy and w.frozen_at is None]
        if len(running) > self._target:
            running.sort(key=lambda w: w.started, reverse=True)     # newest unit first: least work parked
            for w in running[: len(running) - self._target]:
                self._freeze(w)
            return
        room = self._target - len(running)
        if room > 0:
            frozen = sorted((w for w in self._workers if w.frozen_at is not None), key=lambda w: w.frozen_at)
            for w in frozen[:room]:                                   # frozen longest first
                self._thaw(w)
                room -= 1
        while room > 0 and self._queue:
            idle = next((w for w in self._workers if not w.busy and w.frozen_at is None), None)
            if idle is None:
                break
            key, blob = self._queue.popleft()
            try:
                idle.conn.send(("task", key, blob))
            except Exception as exc:
                if isinstance(exc, (OSError, EOFError)):              # pipe gone: worker died; retry the unit elsewhere
                    self._queue.appendleft((key, blob))
                    self._replace(idle, report=False)
                    continue
                self._ready.append((key, exc))
                continue
            idle.key = key
            idle.started = time.monotonic()
            room -= 1

    def _replace(self, w: _Worker, *, report: bool) -> None:
        try:
            w.proc.join(0.5)                       # its pipe closed: it is exiting; let the exit code settle
            if w.proc.is_alive():
                w.ps.resume() if w.frozen_at is not None else None
                w.proc.kill()
                w.proc.join(1.0)
        except Exception:
            pass
        exitcode = w.proc.exitcode
        if report and w.key is not None:
            self._ready.append((w.key, WorkerDied(w.key, exitcode)))
        if not (self._stopping and w.key is None):           # a worker leaving on our stop request did not die
            self._dead_workers.append((w.proc.pid, exitcode, w.key))
        try:
            w.conn.close()
        except OSError:
            pass
        idx = self._workers.index(w)
        if self._closed or self._stopping:
            self._workers.pop(idx)
            return
        self._workers[idx] = self._start_worker()
        self.n_replaced += 1
        self._write_record()

    def _handle_msg(self, w: _Worker, msg: Any) -> None:
        kind = msg[0] if isinstance(msg, tuple) and msg else None
        if kind == "emit":
            self._emitted.append((msg[1], msg[2]))
            return
        if kind == "init_failed":
            self._broken = f"worker initializer failed: {msg[2]}"
            return
        if kind in ("ok", "err") and w.key is not None:
            self._ready.append((w.key, msg[2]))
            w.key = None
            w.started = 0.0

    def _collect(self, timeout: float) -> None:
        """Wait up to ``timeout`` for any pipe or process sentinel, then take what is there."""
        with self._lock:
            ws = list(self._workers)
        if not ws:
            return
        handles: dict[Any, tuple[_Worker, str]] = {}
        for w in ws:
            handles[w.conn] = (w, "conn")
            handles[w.proc.sentinel] = (w, "dead")
        try:
            ready = mpc.wait(list(handles), timeout=max(0.0, timeout))
        except OSError:
            ready = []
        if not ready:
            return
        with self._lock:
            touched: list[_Worker] = []
            for h in ready:
                w, _ = handles[h]
                if w in self._workers and w not in touched:
                    touched.append(w)
            for w in touched:
                # Thaw before reading: never block on a frozen process (it may be mid-send).
                self._thaw(w)
                died = False
                try:
                    while w.conn.poll():
                        try:
                            msg = w.conn.recv()
                        except (EOFError, OSError):
                            raise
                        except Exception as exc:          # a message that would not unpickle
                            if w.key is not None:
                                self._ready.append((w.key, exc))
                                w.key = None
                            continue
                        self._handle_msg(w, msg)
                except (EOFError, OSError):
                    died = True
                if died or not w.proc.is_alive():
                    self._replace(w, report=True)
            self._rebalance()

    # -- public API -----------------------------------------------------------------------------

    def submit(self, key: Any, fn: Callable, *args: Any) -> None:
        """Queue one unit: ``fn(*args)`` will run in a worker; its result comes back from :meth:`poll` under ``key``.

        ``fn`` must be a module-level function and ``key``/``args`` picklable (as for
        ``ProcessPoolExecutor``); they are pickled here, so a bad task raises at once.  Keys should be
        unique among outstanding units.
        """
        blob = bytes(ForkingPickler.dumps((fn, args)))
        with self._lock:
            if self._closed:
                raise RuntimeError("pool is shut down")
            if self._broken:
                raise RuntimeError(self._broken)
            self._queue.append((key, blob))
            self._rebalance()

    def set_target(self, n: int) -> int:
        """Set how many workers may compute (clamped to 1..max_workers); freezes or thaws at once.

        Cheap when nothing changes; safe to call from any thread and on every loop turn.
        Returns the clamped target.
        """
        with self._lock:
            t = self._clamp(n)
            if t != self._target:
                self._target = t
            self._rebalance()
            return self._target

    @property
    def target(self) -> int:
        return self._target

    def poll(self, timeout: float = 0.0) -> list[tuple[Any, Any]]:
        """Finished units as ``(key, result)``; ``result`` is the exception instance if the unit failed.

        Waits up to ``timeout`` seconds for the first result, returning early as soon as there is one.
        A unit whose worker died comes back with a :class:`WorkerDied`; the worker is replaced.
        """
        deadline = time.monotonic() + max(0.0, float(timeout))
        while True:
            with self._lock:
                if self._broken:
                    raise RuntimeError(self._broken)
                self._rebalance()
                if self._ready or not self.outstanding:
                    out, self._ready = self._ready, []
                    return out
            left = deadline - time.monotonic()
            if left <= 0:
                self._collect(0.0)
            else:
                self._collect(min(left, 0.25))
            with self._lock:
                if self._ready or time.monotonic() >= deadline:
                    if self._broken:
                        raise RuntimeError(self._broken)
                    out, self._ready = self._ready, []
                    return out

    def take_emitted(self) -> list[tuple[Any, Any]]:
        """Interim messages sent with :func:`emit` since the last call, as ``(key, obj)``."""
        with self._lock:
            out, self._emitted = self._emitted, []
            return out

    @property
    def in_flight(self) -> int:
        """Units handed to a worker and not yet returned (computing or frozen)."""
        with self._lock:
            return sum(1 for w in self._workers if w.busy)

    @property
    def in_flight_keys(self) -> list[Any]:
        with self._lock:
            return [w.key for w in self._workers if w.busy]

    @property
    def n_queued(self) -> int:
        with self._lock:
            return len(self._queue)

    @property
    def outstanding(self) -> int:
        """Units submitted and not yet returned by :meth:`poll` (queued + in flight + ready)."""
        with self._lock:
            return len(self._queue) + sum(1 for w in self._workers if w.busy) + len(self._ready)

    @property
    def n_active(self) -> int:
        """Workers computing a unit right now (not frozen)."""
        with self._lock:
            return sum(1 for w in self._workers if w.busy and w.frozen_at is None)

    @property
    def n_suspended(self) -> int:
        with self._lock:
            return sum(1 for w in self._workers if w.frozen_at is not None)

    @property
    def worker_pids(self) -> list[int]:
        with self._lock:
            return [w.proc.pid for w in self._workers]

    @property
    def dead_workers(self) -> list[tuple[int, int | None, Any]]:
        """Workers that died, as ``(pid, exitcode, key or None)``; each was replaced."""
        with self._lock:
            return list(self._dead_workers)

    def frozen_pids(self) -> list[int]:
        with self._lock:
            return [w.proc.pid for w in self._workers if w.frozen_at is not None]

    def follow(self, reporter: Any, *, interval: float = 0.5, default: int | None = None) -> None:
        """Let the Run Console's PC-usage level govern this pool live.

        Starts a daemon thread that every ``interval`` seconds calls ``reporter.control()`` and
        applies ``workers`` with :meth:`set_target` and ``reporter.set_workers``.  When no level is set
        (``workers`` is ``None``) the target becomes ``default`` if given, else it is left as it is.
        End-to-end delay from a change of ``defaults.json`` / ``control.json`` to surplus workers
        being frozen: at most ``interval`` plus one ``control()`` call and the suspend calls
        (milliseconds).  Errors in the thread are stored in ``follow_error`` and never stop the run.
        """
        interval = max(0.05, float(interval))
        self.stop_following()
        self._follow_stop = stop = threading.Event()

        shown = [None]                                   # the count last written to the reporter

        def _apply() -> None:
            ctrl = reporter.control()
            w = ctrl.workers if ctrl.workers is not None else default
            if w is None:
                return
            after = self.set_target(w)
            if after != shown[0]:
                reporter.set_workers(after)
                shown[0] = after

        def _loop() -> None:
            while not stop.is_set():
                try:
                    _apply()
                except Exception as exc:  # noqa: BLE001 - monitoring must never stop the run
                    self.follow_error = exc
                if stop.wait(interval):
                    return

        _apply()                                         # apply the current level before returning
        self._follow_thread = threading.Thread(target=_loop, name="govpool-follow", daemon=True)
        self._follow_thread.start()

    def stop_following(self) -> None:
        self._follow_stop.set()
        t = self._follow_thread
        if t is not None and t.is_alive() and t is not threading.current_thread():
            t.join(2.0)
        self._follow_thread = None

    def shutdown(self, grace_s: float = 0.0) -> ShutdownReport:
        """Thaw everything, let in-flight units finish for at most ``grace_s``, then end all workers.

        Queued units that never started are listed in ``not_started``; units still running after the
        grace are ``abandoned``.  Results that arrive during the grace (and any not yet taken with
        :meth:`poll`) are in ``finished``.  No worker process is left alive afterwards.
        """
        self.stop_following()
        report = ShutdownReport()
        with self._lock:
            if self._closed:
                return report
            report.not_started = [k for k, _ in self._queue]
            self._queue.clear()
            self._target = self.max_workers
            for w in self._workers:
                self._thaw(w)
            self._stopping = True
            for w in self._workers:                     # idle workers can go now
                if not w.busy:
                    try:
                        w.conn.send(_STOP)
                    except Exception:
                        pass
        deadline = time.monotonic() + max(0.0, float(grace_s))
        while True:
            with self._lock:
                busy = [w for w in self._workers if w.busy]
            if not busy or time.monotonic() >= deadline:
                break
            self._collect(min(0.1, max(0.0, deadline - time.monotonic())))
            with self._lock:
                for w in self._workers:
                    if not w.busy and w.proc.is_alive():
                        try:
                            w.conn.send(_STOP)
                        except Exception:
                            pass
        with self._lock:
            self._closed = True
            report.finished = self._ready
            self._ready = []
            report.abandoned = [w.key for w in self._workers if w.busy]
            procs = list(self._workers)
        for w in procs:
            w.proc.join(0.0)
        for w in procs:
            if w.proc.is_alive() and w.busy:
                try:
                    w.proc.kill()
                    report.terminated_pids.append(w.proc.pid)
                except Exception:
                    pass
        end = time.monotonic() + 2.0
        for w in procs:
            w.proc.join(max(0.0, end - time.monotonic()))
        for w in procs:
            if w.proc.is_alive():
                try:
                    w.proc.kill()
                    report.terminated_pids.append(w.proc.pid)
                except Exception:
                    pass
                w.proc.join(2.0)
            try:
                w.conn.close()
            except OSError:
                pass
        self._finalizer()                                # belt and braces; closes the job handle
        if self.run_dir is not None:
            try:
                (self.run_dir / LEFTOVER_FILE_NAME).unlink()
            except OSError:
                pass
        return report

    close = shutdown

    def __enter__(self) -> "GovernedPool":
        return self

    def __exit__(self, exc_type: Any, exc: Any, tb: Any) -> None:
        self.last_shutdown = self.shutdown(grace_s=0.0 if exc_type is not None else self._exit_grace_s)
