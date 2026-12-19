"""Run control for long calculations on a workstation that is also somebody's everyday PC.

Four things every long-running driver in ``scripts/`` should do, and the helpers for them:

1. **Stay out of the way.**  ``lower_priority()`` drops the process (call it in every worker too) to
   the lowest scheduling class: that is what keeps the desktop responsive, because anything
   interactive pre-empts an idle-class process at once.  ``gentle_worker_count()`` caps the number
   of worker processes at half the logical CPUs (one per physical core on a hyper-threaded
   machine).  A full-throttle run (normal priority, more workers) is something to agree with the
   user beforehand, never a default.
2. **Stop when asked.**  ``PauseRequest`` watches for flag files: any per-run flags, the
   repository-wide ``PAUSE`` file, and the machine-wide ``OPENTRAP_HOME/PAUSE`` file.  Anyone can
   pause every cooperating run via ``scripts/pause_all.cmd`` or the Run Console; deleting the flag
   lets runs be resumed.
3. **Never hold results only in memory.**  ``JsonlCheckpoint`` appends one JSON line per finished
   unit of work and flushes it to disk, so a pause, a crash or a hard kill loses at most the units
   that were in flight.  A header line pins the run parameters: resuming with different
   parameters is refused instead of silently mixing two runs.
4. **Report progress and obey live controls.**  ``RunReporter`` writes an atomic ``status.json``
   under ``OPENTRAP_HOME/runs/<run_id>/`` with phase progress, weight-based ETA and uncertainty
   band, and polls ``control.json`` so the Run Console (or any external tool) can request a pause
   or adjust worker count and process priority live.  Stdlib only — never depends on the console.
5. **Let a lower PC-usage level bite at once.**  ``GovernedPool`` (in ``opentrap.govpool``, also
   reachable here as ``runctl.GovernedPool``; needs ``psutil``) runs long units in worker processes
   and freezes surplus workers mid-unit within about a second of the level dropping
   (``pool.follow(reporter)``), thawing them when it rises again.  Imported lazily, so this module
   itself stays stdlib only.
"""

from __future__ import annotations

import hashlib
import itertools
import json
import math
import os
import re
import secrets
import struct
import sys
import threading
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Sequence

REPO_ROOT = Path(__file__).resolve().parents[2]
PAUSE_FILE_NAME = "PAUSE"
DEFAULTS_FILE_NAME = "defaults.json"
_USAGE_LEVELS = frozenset({"light", "normal", "full", "custom"})
STATUS_SCHEMA = 1
VIEW_SCHEMA = 1
VIEW_ID_RE = re.compile(r"\A[a-z0-9][a-z0-9_-]{0,39}\Z")
MAX_VIEWS_PER_RUN = 8
MAX_VIEW_BYTES = 256 * 1024

_WIN_PRIORITY = {"idle": 0x00000040, "below_normal": 0x00004000, "normal": 0x00000020}
_POSIX_NICE = {"idle": 19, "below_normal": 10, "normal": 0}
_VALID_WEIGHTS_QUALITY = ("none", "prior", "measured")
_QUALITY_RANK = {"none": 0, "prior": 1, "measured": 2}
_ENV_KEYS_SAVED = ("PYTHONPATH", "OPENTRAP_HOME")
_MISSING = object()
_TMP_SEQ = itertools.count()


def opentrap_home() -> Path:
    """Machine-wide state directory (``OPENTRAP_HOME`` env var, else ``~/.opentrap``)."""
    raw = os.environ.get("OPENTRAP_HOME", "").strip()
    if raw:
        return Path(raw).expanduser()
    return Path.home() / ".opentrap"


def set_priority(level: str) -> str:
    """Set this process's scheduling class to ``"idle"``, ``"below_normal"``, or ``"normal"``."""
    if level not in _WIN_PRIORITY:
        raise ValueError(f"unknown priority level {level!r}")
    if sys.platform == "win32":
        import ctypes

        k32 = ctypes.windll.kernel32
        k32.GetCurrentProcess.restype = ctypes.c_void_p
        k32.SetPriorityClass.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
        k32.SetPriorityClass.restype = ctypes.c_int
        ok = k32.SetPriorityClass(k32.GetCurrentProcess(), _WIN_PRIORITY[level])
        return f"win32:{level}" if ok else "failed"
    try:
        os.setpriority(os.PRIO_PROCESS, 0, _POSIX_NICE[level])
        return f"nice:{level}"
    except (AttributeError, OSError):
        try:
            cur = os.nice(0)
            target = _POSIX_NICE[level]
            if target >= cur:
                os.nice(target - cur)
                return f"nice:{level}"
            return "failed"
        except OSError:
            return "failed"


def lower_priority(level: str = "idle") -> str:
    """Put this process in a background scheduling class.  Returns how it was done, or ``"failed"``.

    ``level`` is ``"idle"`` (yields to everything interactive; the default for unscheduled runs)
    or ``"below_normal"``.
    """
    if level not in ("idle", "below_normal"):
        raise ValueError(f"unknown priority level {level!r}")
    return set_priority(level)


def priority_class() -> str:
    """Name of the current scheduling class (``"idle"``, ``"below_normal"``, ``"normal"`` or ``"other"``)."""
    if sys.platform == "win32":
        import ctypes

        k32 = ctypes.windll.kernel32
        k32.GetCurrentProcess.restype = ctypes.c_void_p
        k32.GetPriorityClass.argtypes = [ctypes.c_void_p]
        k32.GetPriorityClass.restype = ctypes.c_uint32
        code = k32.GetPriorityClass(k32.GetCurrentProcess())
        return next((name for name, val in _WIN_PRIORITY.items() if val == code), "other")
    nice = os.nice(0)
    return "idle" if nice >= 19 else "below_normal" if nice >= 10 else "normal" if nice == 0 else "other"


def gentle_worker_count(requested: int | None = None, *, full_throttle: bool = False) -> int:
    """Number of worker processes for a run.

    Default (unscheduled) runs get half the logical CPUs, at least one: on the 4-core / 8-thread
    project workstation that is four workers.  ``full_throttle`` gets all logical CPUs.
    An explicit ``requested`` number is honoured up to those caps.
    """
    n_cpu = os.cpu_count() or 2
    cap = max(1, n_cpu) if full_throttle else max(1, n_cpu // 2)
    if requested is None:
        return cap
    if requested < 1:
        raise ValueError("at least one worker is needed")
    return min(int(requested), cap)


if sys.platform == "win32":
    import ctypes as _ctypes

    _WIN_K32 = _ctypes.WinDLL("kernel32", use_last_error=True)
    _WIN_K32.CreateFileW.argtypes = [
        _ctypes.c_wchar_p,
        _ctypes.c_uint32,
        _ctypes.c_uint32,
        _ctypes.c_void_p,
        _ctypes.c_uint32,
        _ctypes.c_uint32,
        _ctypes.c_void_p,
    ]
    _WIN_K32.CreateFileW.restype = _ctypes.c_void_p
    _WIN_K32.ReadFile.argtypes = [
        _ctypes.c_void_p,
        _ctypes.c_void_p,
        _ctypes.c_uint32,
        _ctypes.POINTER(_ctypes.c_uint32),
        _ctypes.c_void_p,
    ]
    _WIN_K32.ReadFile.restype = _ctypes.c_int
    _WIN_K32.SetFileInformationByHandle.argtypes = [
        _ctypes.c_void_p,
        _ctypes.c_int,
        _ctypes.c_void_p,
        _ctypes.c_uint32,
    ]
    _WIN_K32.SetFileInformationByHandle.restype = _ctypes.c_int
    _WIN_K32.CloseHandle.argtypes = [_ctypes.c_void_p]
    _WIN_K32.CloseHandle.restype = _ctypes.c_int
    _WIN_INVALID_HANDLE = _ctypes.c_void_p(-1).value
    _WIN_IS_64BIT = _ctypes.sizeof(_ctypes.c_void_p) == 8
else:
    _WIN_K32 = None
    _WIN_INVALID_HANDLE = None
    _WIN_IS_64BIT = False


def _replace_file_atomic(tmp: Path, dst: Path) -> None:
    """Replace ``dst`` with ``tmp`` atomically, using Win10+ POSIX rename semantics on NTFS when available."""
    if _WIN_K32 is not None and _WIN_IS_64BIT:
        dst_abs = os.path.abspath(dst)
        name_bytes = dst_abs.encode("utf-16-le") + b"\x00\x00"
        # FILE_RENAME_INFO (64-bit): Flags (DWORD=0x3: REPLACE_IF_EXISTS|POSIX_SEMANTICS), pad(4), RootDir(HANDLE=0), FileNameLength(DWORD)
        buf = struct.pack("<I4xQI", 0x3, 0, len(name_bytes) - 2) + name_bytes
        # DELETE=0x00010000, FILE_SHARE_READ|WRITE|DELETE=0x7, OPEN_EXISTING=3
        handle = _WIN_K32.CreateFileW(str(tmp), 0x00010000, 0x7, None, 3, 0x80, None)
        if handle is not None and handle != _WIN_INVALID_HANDLE:
            try:
                # FileRenameInfoEx = 22
                if _WIN_K32.SetFileInformationByHandle(handle, 22, buf, len(buf)):
                    return
            finally:
                _WIN_K32.CloseHandle(handle)
    os.replace(tmp, dst)


def atomic_write_json(path: Path | str, data: Any, *, retries: int = 80, base_delay: float = 0.002) -> None:
    """Write ``data`` as UTF-8 JSON via a unique temporary file + atomic replace.

    Retries transient ``PermissionError`` / ``OSError`` caused by a concurrent reader holding a
    handle on Windows NTFS.
    """
    dst = Path(path)
    if not dst.parent.exists():
        dst.parent.mkdir(parents=True, exist_ok=True)
    payload = json.dumps(data, separators=(",", ":"), ensure_ascii=False).encode("utf-8")
    tmp = dst.parent / f".{dst.name}.{os.getpid()}.{threading.get_ident()}.{next(_TMP_SEQ)}.tmp"
    try:
        with open(tmp, "wb") as fh:
            fh.write(payload)
            fh.flush()
        delay = base_delay
        for attempt in range(retries):
            try:
                _replace_file_atomic(tmp, dst)
                return
            except PermissionError:
                if attempt + 1 >= retries:
                    raise
                if attempt < 48:
                    time.sleep(0)
                else:
                    time.sleep(delay)
                    delay = min(delay * 1.35, 0.025)
    except BaseException:
        try:
            if tmp.exists():
                tmp.unlink()
        except OSError:
            pass
        raise


def _read_bytes_shared(src: Path) -> bytes:
    """Read ``src`` bytes; on Windows, share delete access so concurrent ``os.replace`` rarely blocks."""
    if _WIN_K32 is None:
        return src.read_bytes()
    buf = _ctypes.create_string_buffer(8192)
    nread = _ctypes.c_uint32(0)
    # GENERIC_READ=0x80000000, FILE_SHARE_READ|WRITE|DELETE=0x7, OPEN_EXISTING=3, FILE_ATTRIBUTE_NORMAL=0x80
    handle = _WIN_K32.CreateFileW(str(src), 0x80000000, 0x7, None, 3, 0x80, None)
    if handle is None or handle == _WIN_INVALID_HANDLE:
        err = _ctypes.get_last_error()
        if err in (2, 3):
            raise FileNotFoundError(err, "file not found", str(src))
        raise PermissionError(err, "sharing or access error", str(src))
    try:
        chunks: list[bytes] = []
        while True:
            ok = _WIN_K32.ReadFile(handle, buf, 8192, _ctypes.byref(nread), None)
            if not ok:
                err = _ctypes.get_last_error()
                raise PermissionError(err, "read failed", str(src))
            if nread.value == 0:
                break
            chunks.append(buf.raw[: nread.value])
        return b"".join(chunks)
    finally:
        _WIN_K32.CloseHandle(handle)


def read_json_atomic(
    path: Path | str,
    default: Any = _MISSING,
    *,
    retries: int = 40,
    base_delay: float = 0.002,
) -> Any:
    """Read a JSON file safely while a concurrent writer may be replacing it via ``os.replace``.

    Retries transient Windows ``PermissionError`` / sharing violations.  Returns ``default`` if the
    file does not exist and ``default`` was supplied; otherwise re-raises ``FileNotFoundError``.
    """
    src = Path(path)
    delay = base_delay
    for attempt in range(retries):
        try:
            raw = _read_bytes_shared(src)
        except FileNotFoundError:
            if default is not _MISSING:
                return default
            raise
        except PermissionError:
            if attempt + 1 >= retries:
                raise
            if attempt < 4:
                time.sleep(0)
            else:
                time.sleep(delay)
                delay = min(delay * 1.35, 0.025)
            continue
        if not raw:
            if attempt + 1 >= retries:
                raise ValueError(f"{src} is empty")
            if attempt < 4:
                time.sleep(0)
            else:
                time.sleep(delay)
                delay = min(delay * 1.35, 0.025)
            continue
        try:
            return json.loads(raw.decode("utf-8"))
        except (ValueError, UnicodeDecodeError):
            if attempt + 1 >= retries:
                raise
            if attempt < 4:
                time.sleep(0)
            else:
                time.sleep(delay)
                delay = min(delay * 1.35, 0.025)
    raise RuntimeError(f"failed to read {src}")


def _parse_workers(val: Any) -> int | None:
    if isinstance(val, bool) or not isinstance(val, int):
        return None
    if 1 <= val <= 4096:
        return int(val)
    return None


def _parse_priority(val: Any) -> str | None:
    if isinstance(val, str) and val in _WIN_PRIORITY:
        return val
    return None


def _parse_stamp(val: Any) -> float | None:
    """A wall-clock timestamp (seconds since the epoch) or ``None`` when missing or not usable."""
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        return None
    f = float(val)
    if not math.isfinite(f) or f <= 0.0:
        return None
    return f


def _parse_defaults(raw: Any) -> dict[str, Any]:
    out: dict[str, Any] = {}
    if not isinstance(raw, dict):
        return out
    w = _parse_workers(raw.get("workers"))
    if w is not None:
        out["workers"] = w
        at = _parse_stamp(raw.get("set_at"))
        if at is not None:
            out["set_at"] = at
        lvl = raw.get("level")
        if isinstance(lvl, str) and lvl in _USAGE_LEVELS:
            out["level"] = lvl
    return out


def user_defaults(home: Path | str | None = None) -> dict[str, Any]:
    """Read the machine-wide PC-usage level from ``OPENTRAP_HOME/defaults.json``.

    Returns a dict containing ``workers`` when valid and set, plus ``set_at`` (when the level was
    chosen) and ``level`` when the file records them.  An old file holding only ``{"workers": N}``
    still works.  Any missing, unreadable, or damaged file returns ``{}`` and never raises.
    """
    try:
        base = Path(home) if home is not None else opentrap_home()
        # Few retries: this is also read on every console refresh, and a damaged file must not stall it.
        raw = read_json_atomic(base / DEFAULTS_FILE_NAME, default=None, retries=4)
    except Exception:
        return {}
    return _parse_defaults(raw)


def resolve_workers(
    run_workers: int | None,
    run_at: float | None,
    global_workers: int | None,
    global_at: float | None,
) -> tuple[int | None, str]:
    """Pick the worker count in force for one run: the newest instruction wins.

    Returns ``(workers, source)`` with ``source`` one of ``"run"`` (the run's own setting),
    ``"global"`` (the machine-wide level) or ``"none"`` (neither: the solver's own default).

    - Only one of the two is set: that one.
    - Both set, the global level has no timestamp (an old ``defaults.json``): the run's own
      setting wins, as before global levels existed.
    - Both set, the run's setting has no timestamp but the global level has one: the run's setting
      predates global levels, so the global level is newer and wins.
    - Both timestamped: the later one wins.  Equal times mean the run's ``control.json`` holds the
      console's broadcast copy of the global level (stamped with the level's own time and already
      clamped to the run's pool), so that copy's count is used and the source is ``"global"``.
    """
    if run_workers is None:
        return (global_workers, "global") if global_workers is not None else (None, "none")
    if global_workers is None:
        return run_workers, "run"
    if global_at is None:
        return run_workers, "run"
    if run_at is None:
        return global_workers, "global"
    if run_at > global_at:
        return run_workers, "run"
    if run_at == global_at:
        return run_workers, "global"
    return global_workers, "global"


def strip_fresh_flag(argv: Sequence[str]) -> list[str]:
    """Return a copy of ``argv`` with any ``--fresh`` flag removed."""
    return [str(a) for a in argv if str(a) != "--fresh"]


def make_run_id(kind: str, run_key: str | None = None) -> str:
    """Create a filesystem-safe run identifier; stable when ``run_key`` is given."""
    slug_src = run_key if run_key else kind
    slug = re.sub(r"[^A-Za-z0-9_-]+", "-", str(slug_src)).strip("-")[:28] or "run"
    if run_key is not None:
        digest = hashlib.sha1(run_key.encode("utf-8")).hexdigest()[:10]
        return f"{slug}-{digest}"
    stamp = time.strftime("%Y%m%d-%H%M%S", time.gmtime())
    return f"{slug}-{stamp}-{os.getpid()}-{secrets.token_hex(3)}"


class PauseRequest:
    """True once any of the flag files exists.

    By default watches both the repository-wide ``PAUSE`` file and the machine-wide
    ``OPENTRAP_HOME/PAUSE`` file, plus any extra per-run flags.
    """

    def __init__(
        self,
        *extra_flags: Path | str,
        watch_repo_flag: bool = True,
        watch_home_flag: bool = True,
    ) -> None:
        flags: list[Path] = []
        seen: set[Path] = set()

        def _add(p: Path) -> None:
            resolved = p.resolve() if p.is_absolute() else p
            if resolved not in seen:
                seen.add(resolved)
                flags.append(p)

        for p in extra_flags:
            _add(Path(p))
        if watch_repo_flag:
            _add(REPO_ROOT / PAUSE_FILE_NAME)
        if watch_home_flag:
            _add(opentrap_home() / PAUSE_FILE_NAME)
        self.flags = flags

    def requested(self) -> bool:
        return any(p.exists() for p in self.flags)

    def which(self) -> Path | None:
        return next((p for p in self.flags if p.exists()), None)


class CheckpointMismatch(RuntimeError):
    """The checkpoint on disk belongs to a run with different parameters."""


class JsonlCheckpoint:
    """Append-only record of finished work units: one JSON object per line, first line a header.

    ``header`` holds everything that defines the run (grids, tolerances, model switches).  Opening
    an existing file with a different header raises :class:`CheckpointMismatch`.  A torn last line
    (process killed in the middle of a write) is ignored on load and overwritten by the next append.
    """

    def __init__(self, path: Path | str, header: dict[str, Any], *, fresh: bool = False) -> None:
        self.path = Path(path)
        self.header = json.loads(json.dumps(header))          # normalise (tuples -> lists etc.)
        self.records: dict[str, Any] = {}
        if fresh and self.path.exists():
            self.path.unlink()
        if self.path.exists():
            self._load()
        else:
            self.path.parent.mkdir(parents=True, exist_ok=True)
            with open(self.path, "w", encoding="utf-8", newline="\n") as fh:
                fh.write(json.dumps({"_header": self.header}) + "\n")
                fh.flush()
                os.fsync(fh.fileno())

    def _load(self) -> None:
        raw = self.path.read_bytes()
        good_end = 0
        first = True
        for line in raw.splitlines(keepends=True):
            if not line.endswith(b"\n"):
                break                                           # torn last line
            try:
                obj = json.loads(line.decode("utf-8"))
            except (ValueError, UnicodeDecodeError):
                break
            if first:
                if obj.get("_header") != self.header:
                    raise CheckpointMismatch(
                        f"{self.path} was written by a run with different parameters; "
                        "use a different output name or start fresh"
                    )
                first = False
            else:
                self.records[obj["key"]] = obj["value"]
            good_end += len(line)
        if first:
            raise CheckpointMismatch(f"{self.path} has no readable header line")
        if good_end != len(raw):                                # drop the torn tail before appending
            with open(self.path, "r+b") as fh:
                fh.truncate(good_end)

    def __contains__(self, key: str) -> bool:
        return key in self.records

    def __len__(self) -> int:
        return len(self.records)

    def get(self, key: str, default: Any = None) -> Any:
        return self.records.get(key, default)

    def append(self, key: str, value: Any) -> None:
        """Record one finished unit and force it to disk."""
        line = json.dumps({"key": key, "value": value}) + "\n"
        with open(self.path, "a", encoding="utf-8", newline="\n") as fh:
            fh.write(line)
            fh.flush()
            os.fsync(fh.fileno())
        self.records[key] = json.loads(line)["value"]


@dataclass
class Phase:
    """One named stage of a multi-unit run (e.g. a case sweep or convergence check)."""

    name: str
    keys: list[str]
    weights: list[float] | dict[str, float] | None = None
    weights_quality: str | None = None

    def __post_init__(self) -> None:
        if self.weights_quality is None:
            self.weights_quality = "none" if self.weights is None else "measured"
        elif self.weights_quality not in _VALID_WEIGHTS_QUALITY:
            raise ValueError(f"unknown weights_quality {self.weights_quality!r}")


@dataclass(frozen=True)
class ControlState:
    """Latest control request read from ``control.json`` (with ``defaults.json`` fallback)."""

    seq: int = 0
    pause: bool = False
    workers: int | None = None
    priority: str | None = None


@dataclass
class _PhaseState:
    name: str
    keys: list[str]
    weights: dict[str, float]
    weights_quality: str = "none"
    done: set[str] = field(default_factory=set)

    @property
    def units_total(self) -> int:
        return len(self.keys)

    @property
    def units_done(self) -> int:
        return len(self.done)

    @property
    def weight_total(self) -> float:
        return float(sum(self.weights.values()))

    @property
    def weight_done(self) -> float:
        return float(sum(self.weights[k] for k in self.done))


def _quantile(values: Sequence[float], q: float) -> float:
    if not values:
        return 0.0
    s = sorted(values)
    pos = q * (len(s) - 1)
    lo = int(math.floor(pos))
    hi = min(len(s) - 1, lo + 1)
    return s[lo] + (s[hi] - s[lo]) * (pos - lo)


class RunReporter:
    """File-backed status publisher and control-file poller for a long solver run.

    Writes ``status.json`` atomically under ``OPENTRAP_HOME/runs/<run_id>/`` on every unit start,
    unit finish, state change, and at least every ``heartbeat_seconds`` (default 2 s).  Reads
    ``control.json`` from the same folder.  Stdlib only; never depends on the console server.
    """

    ETA_WINDOW = 40
    ETA_Q_LOW = 0.15
    ETA_Q_HIGH = 0.85
    ETA_MIN_SAMPLES = 3
    MAX_HISTORY_POINTS = 180

    def __init__(
        self,
        title: str,
        kind: str = "generic",
        *,
        resume_argv: Sequence[str] | None = None,
        artifacts: dict[str, str | Path] | None = None,
        uses_gpu: bool = False,
        run_key: str | None = None,
        workers: int = 1,
        workers_max: int | None = None,
        cwd: str | Path | None = None,
        heartbeat_seconds: float = 2.0,
        home: Path | str | None = None,
        fresh: bool = False,
        launch_job: str | None = None,
    ) -> None:
        self._lock = threading.RLock()
        self.home = Path(home) if home is not None else opentrap_home()
        self.run_id = make_run_id(kind, run_key)
        self.run_dir = self.home / "runs" / self.run_id
        # Monitoring must never stop a physics run: every file problem below is counted, reported
        # once on stderr and otherwise ignored.
        self._io_failures = 0
        self._view_failures = 0
        self._io_retry_after = 0.0
        self._disabled = False
        try:
            self.run_dir.mkdir(parents=True, exist_ok=True)
        except OSError as exc:
            self._disabled = True
            self._note_io_failure(exc)
        self.status_path = self.run_dir / "status.json"
        self.control_path = self.run_dir / "control.json"
        self.log_path = self.run_dir / "log.txt"
        self.views_dir = self.run_dir / "views"

        self.title = str(title)
        self.kind = str(kind)
        self.resume_argv = strip_fresh_flag(resume_argv) if resume_argv else []
        self.resumable = bool(self.resume_argv)
        self.cwd = str(Path(cwd).resolve() if cwd is not None else Path.cwd().resolve())
        self.env = {k: os.environ[k] for k in _ENV_KEYS_SAVED if k in os.environ}
        self.artifacts = {str(k): str(Path(v).resolve()) for k, v in (artifacts or {}).items()}
        self.uses_gpu = bool(uses_gpu)
        self.pid = os.getpid()
        # The launcher job this run belongs to (scripts/launch.py sets OPENTRAP_LAUNCH_JOB for its child).
        self.launch_job = launch_job if launch_job is not None else (os.environ.get("OPENTRAP_LAUNCH_JOB") or None)

        self._workers = max(1, int(workers))
        self._workers_max = max(self._workers, int(workers_max) if workers_max is not None else self._workers)
        self._defaults_path = self.home / DEFAULTS_FILE_NAME
        self._defaults_sig: tuple[int, int, int] | None = None
        self._defaults: dict[str, Any] = {}
        self._live_defaults()
        self._heartbeat_seconds = max(0.2, float(heartbeat_seconds))

        now_wall = time.time()
        now_mono = time.monotonic()
        self._session_start_wall = now_wall
        self._session_start_mono = now_mono
        self._prev_active_seconds = 0.0
        self._started_at = now_wall
        self._sessions: list[dict[str, Any]] = []
        self._history: list[list[float]] = []
        self._views: dict[str, dict[str, Any]] = {}
        self._control_seq = 0
        self._stale_pause_seq = 0

        # If resuming the same run folder (and not starting fresh), carry forward run history.
        if not fresh and self.status_path.exists():
            prev = self._read_json_quiet(self.status_path)
            if isinstance(prev, dict) and prev.get("run_id") == self.run_id:
                try:
                    self._carry_forward(prev, now_wall)
                except (TypeError, ValueError) as exc:           # a damaged old status file: start clean
                    self._started_at = now_wall
                    self._sessions, self._history, self._views = [], [], {}
                    self._prev_active_seconds = 0.0
                    self._control_seq = self._stale_pause_seq = 0
                    self._note_io_failure(exc)
        elif fresh and self.control_path.exists():
            prev_ctrl = self._read_json_quiet(self.control_path)
            if isinstance(prev_ctrl, dict) and prev_ctrl.get("pause"):
                try:
                    seq = int(prev_ctrl.get("seq", 0) or 0)
                except (TypeError, ValueError):
                    seq = 0
                self._stale_pause_seq = seq
                self._control_seq = seq

        self._session_units_done = 0
        self._current_session: dict[str, Any] = {
            "start": round(self._session_start_wall, 3),
            "end": None,
            "units_done": 0,
            "active_seconds": 0.0,
        }
        self._sessions.append(self._current_session)

        self._state = "starting"
        self._activity = "Starting up"
        self._message = ""
        self._phases: list[_PhaseState] = []
        self._phase_by_name: dict[str, _PhaseState] = {}
        self._in_flight: dict[str, float] = {}                  # key -> monotonic start time
        self._samples: list[tuple[str, str, float]] = []         # (phase, key, worker_seconds) this session
        self._hist_samples: list[tuple[str, str, float]] = []    # (phase, key, worker_seconds) from already=True
        self._closed = False
        self._last_write_mono = 0.0

        self._stop_event = threading.Event()
        self._write_status_locked()
        self._hb_thread = threading.Thread(target=self._heartbeat_loop, name=f"opentrap-hb-{self.run_id}", daemon=True)
        self._hb_thread.start()

    def _carry_forward(self, prev: dict[str, Any], now_wall: float) -> None:
        """Resume the history of an earlier session of the same run (raises on a damaged record)."""
        self._started_at = float(prev.get("started_at", now_wall))
        prev_sessions = prev.get("sessions")
        if isinstance(prev_sessions, list):
            for s in prev_sessions:
                if isinstance(s, dict):
                    entry = dict(s)
                    if entry.get("end") is None:
                        entry["end"] = float(prev.get("updated_at", now_wall))
                    self._sessions.append(entry)
        self._prev_active_seconds = float(prev.get("active_seconds", 0.0))
        prev_hist = prev.get("history")
        if isinstance(prev_hist, list):
            self._history = [list(pt) for pt in prev_hist if isinstance(pt, list) and len(pt) >= 2]
        prev_seq = int(prev.get("control_seq", 0) or 0)
        self._control_seq = prev_seq
        # A previous session that exited with state "paused" already consumed its control pause.
        if prev.get("state") == "paused":
            self._stale_pause_seq = prev_seq
        prev_views = prev.get("views")
        if isinstance(prev_views, list):
            for v in prev_views:
                if not isinstance(v, dict) or len(self._views) >= MAX_VIEWS_PER_RUN:
                    continue
                vid = v.get("id")
                if not isinstance(vid, str) or not VIEW_ID_RE.fullmatch(vid) or vid in self._views:
                    continue
                if not (self.views_dir / f"{vid}.json").is_file():
                    continue
                upd = v.get("updated_at")
                if isinstance(upd, bool) or not isinstance(upd, (int, float)) or not math.isfinite(float(upd)):
                    upd_f = round(now_wall, 3)
                else:
                    upd_f = round(float(upd), 3)
                raw_title = v.get("title")
                raw_kind = v.get("kind")
                self._views[vid] = {
                    "id": vid,
                    "title": raw_title[:200] if isinstance(raw_title, str) and raw_title else vid,
                    "kind": raw_kind[:40] if isinstance(raw_kind, str) else "",
                    "updated_at": upd_f,
                }

    # ------------------------------------------------------------------
    # Plan & progress updates
    # ------------------------------------------------------------------

    @staticmethod
    def _normalise_weights(keys: list[str], weights: list[float] | dict[str, float] | None) -> dict[str, float]:
        if weights is None:
            return {k: 1.0 for k in keys}
        if isinstance(weights, dict):
            vals = [float(v) for v in weights.values() if v is not None and float(v) > 0]
            fallback = _quantile(vals, 0.5) if vals else 1.0
            return {k: max(float(weights.get(k, fallback)), 1e-9) for k in keys}
        if len(weights) != len(keys):
            raise ValueError(f"weights length ({len(weights)}) does not match keys length ({len(keys)})")
        return {k: max(float(w), 1e-9) for k, w in zip(keys, weights)}

    def plan(self, phases: Sequence[Phase]) -> None:
        """Declare the ordered phases and their unit keys / optional relative weights."""
        with self._lock:
            self._phases = []
            self._phase_by_name = {}
            for ph in phases:
                keys = [str(k) for k in ph.keys]
                wmap = self._normalise_weights(keys, ph.weights)
                wq = ph.weights_quality if ph.weights_quality in _VALID_WEIGHTS_QUALITY else (
                    "none" if ph.weights is None else "measured"
                )
                ps = _PhaseState(name=str(ph.name), keys=keys, weights=wmap, weights_quality=wq)
                self._phases.append(ps)
                self._phase_by_name[ps.name] = ps
            if self._state == "starting":
                self._state = "running"
                self._activity = f"Planned {self._units_total_locked()} units across {len(self._phases)} phase(s)"
            self._record_history_point_locked(force=True)
            self._write_status_locked()

    def update_weights(
        self,
        phase: str,
        weights: list[float] | dict[str, float] | None,
        *,
        weights_quality: str | None = None,
    ) -> None:
        """Update per-unit relative weights for ``phase`` (for example once an earlier case finishes)."""
        if weights_quality is None:
            wq = "none" if weights is None else "measured"
        elif weights_quality in _VALID_WEIGHTS_QUALITY:
            wq = weights_quality
        else:
            raise ValueError(f"unknown weights_quality {weights_quality!r}")
        with self._lock:
            ps = self._phase_by_name.get(phase)
            if ps is None:
                raise KeyError(f"unknown phase {phase!r}")
            ps.weights = self._normalise_weights(ps.keys, weights)
            ps.weights_quality = wq
            self._write_status_locked()

    def unit_started(self, phase: str, key: str) -> None:
        with self._lock:
            if self._state == "starting":
                self._state = "running"
            self._in_flight[str(key)] = time.monotonic()
            self._activity = f"{phase}: running ({len(self._in_flight)} active)"
            self._write_status_locked()

    def unit_done(
        self,
        phase: str,
        key: str,
        *,
        seconds: float | None = None,
        already: bool = False,
        flush: bool | None = None,
    ) -> None:
        with self._lock:
            k = str(key)
            started_mono = self._in_flight.pop(k, None)
            ps = self._phase_by_name.get(phase)
            if ps is None:
                ps = _PhaseState(name=str(phase), keys=[k], weights={k: 1.0})
                self._phases.append(ps)
                self._phase_by_name[ps.name] = ps
            elif k not in ps.weights:
                ps.keys.append(k)
                ps.weights[k] = 1.0

            newly_done = k not in ps.done
            ps.done.add(k)
            w = ps.weights[k]

            dur = seconds
            if dur is None and not already and started_mono is not None:
                dur = max(0.0, time.monotonic() - started_mono)

            if dur is not None and dur > 0.0:
                if already:
                    self._hist_samples.append((ps.name, k, float(dur)))
                elif newly_done:
                    self._samples.append((ps.name, k, float(dur)))

            if not already and newly_done:
                self._session_units_done += 1
                self._current_session["units_done"] = self._session_units_done
                if self._state == "starting":
                    self._state = "running"
                self._activity = f"{phase}: {ps.units_done}/{ps.units_total} done"
                self._record_history_point_locked()

            should_flush = (not already) if flush is None else bool(flush)
            if should_flush:
                self._write_status_locked()

    def flush(self) -> None:
        """Write ``status.json`` immediately (useful after batch ``already=True`` calls)."""
        with self._lock:
            self._record_history_point_locked(force=True)
            self._write_status_locked()

    def set_workers(self, workers: int) -> None:
        with self._lock:
            self._workers = max(1, int(workers))
            self._write_status_locked()

    def set_state(self, state: str, *, activity: str | None = None, message: str | None = None) -> None:
        with self._lock:
            self._state = str(state)
            if activity is not None:
                self._activity = str(activity)
            if message is not None:
                self._message = str(message)
            self._write_status_locked()

    def set_activity(self, activity: str) -> None:
        with self._lock:
            self._activity = str(activity)
            self._write_status_locked()

    def publish_view(self, view_id: str, spec: dict[str, Any]) -> bool:
        """Publish a chart/heatmap view JSON under ``runs/<run_id>/views/<view_id>.json``.

        Fail-safe: invalid ids, oversize specs (> 256 kB), more than 8 distinct views,
        serialisation errors, or I/O errors are noted once on stderr, return ``False``,
        and never raise.
        """
        try:
            if self._disabled:
                return False
            if not isinstance(view_id, str) or not VIEW_ID_RE.fullmatch(view_id):
                raise ValueError(f"invalid view_id {view_id!r}")
            if not isinstance(spec, dict):
                raise TypeError(f"view spec must be a dict, got {type(spec).__name__}")
            encoded = json.dumps(spec, separators=(",", ":"), ensure_ascii=False).encode("utf-8")
            if len(encoded) > MAX_VIEW_BYTES:
                raise ValueError(f"view {view_id!r} exceeds {MAX_VIEW_BYTES} byte limit ({len(encoded)} bytes)")
            with self._lock:
                if view_id not in self._views and len(self._views) >= MAX_VIEWS_PER_RUN:
                    raise ValueError(f"view limit ({MAX_VIEWS_PER_RUN}) reached; ignoring {view_id!r}")
                view_path = self.views_dir / f"{view_id}.json"
                atomic_write_json(view_path, spec)
                now_ts = round(time.time(), 3)
                prev_entry = self._views.get(view_id)
                if prev_entry is not None and now_ts <= prev_entry["updated_at"]:
                    now_ts = round(prev_entry["updated_at"] + 0.001, 3)
                raw_title = spec.get("title")
                title = raw_title[:200] if isinstance(raw_title, str) and raw_title else view_id
                raw_kind = spec.get("kind")
                kind = raw_kind[:40] if isinstance(raw_kind, str) else ""
                self._views[view_id] = {
                    "id": view_id,
                    "title": title,
                    "kind": kind,
                    "updated_at": now_ts,
                }
                self._write_status_locked()
            return True
        except Exception as exc:
            self._note_view_failure(exc)
            return False

    # ------------------------------------------------------------------
    # Control channel
    # ------------------------------------------------------------------

    def _live_defaults(self) -> dict[str, Any]:
        """The machine-wide PC-usage level, re-read whenever ``defaults.json`` changes.

        One ``stat`` per poll; the file is parsed only when its time stamp or size changed.  A
        deleted file means no global level.  A file that cannot be read or parsed keeps the last
        good value and is tried again on the next poll.  Never raises.
        """
        try:
            st = os.stat(self._defaults_path)
        except FileNotFoundError:
            self._defaults_sig = None
            self._defaults = {}
            return self._defaults
        except Exception:
            return self._defaults
        sig = (st.st_ino, st.st_mtime_ns, st.st_size)     # st_ino: os.replace makes a new file
        if sig == self._defaults_sig:
            return self._defaults
        try:
            raw = read_json_atomic(self._defaults_path, default=None, retries=2)
        except Exception:
            return self._defaults        # damaged or mid-replace: keep the last good value, retry next poll
        self._defaults = _parse_defaults(raw)
        self._defaults_sig = sig
        return self._defaults

    def control(self) -> ControlState:
        """Poll ``control.json`` and return the active control requests.

        Workers: the newest instruction wins between the run's own setting in ``control.json``
        (time-stamped ``workers_at`` when the console writes it) and the machine-wide level in
        ``defaults.json`` (time-stamped ``set_at``), which is read live; see ``resolve_workers``.
        Files without time stamps behave as before: the run's own setting wins.
        Echoes ``seq`` into ``status.json`` when a new request arrives.
        """
        defaults = self._live_defaults()
        d_workers: int | None = defaults.get("workers")
        d_at: float | None = defaults.get("set_at")

        raw = self._read_json_quiet(self.control_path)
        if not isinstance(raw, dict):
            return ControlState(
                seq=self._control_seq,
                pause=False,
                workers=d_workers,
                priority=None,
            )

        try:
            seq_raw = raw.get("seq", 0)
            if isinstance(seq_raw, bool):
                raise ValueError("bool seq")
            seq = int(seq_raw or 0)
            raw_pause = bool(raw.get("pause", False))
        except (TypeError, ValueError, OverflowError) as exc:     # a hand-edited or damaged control file
            self._note_io_failure(exc)
            return ControlState(
                seq=self._control_seq,
                pause=False,
                workers=d_workers,
                priority=None,
            )

        c_workers = _parse_workers(raw.get("workers"))
        c_at = _parse_stamp(raw.get("workers_at"))
        priority = _parse_priority(raw.get("priority"))

        workers, _source = resolve_workers(c_workers, c_at, d_workers, d_at)

        # If a previous session already exited cleanly for this exact pause seq, don't immediately
        # re-pause the newly resumed session on the stale flag.
        effective_pause = raw_pause and (seq == 0 or seq > self._stale_pause_seq)

        with self._lock:
            changed = seq > self._control_seq
            if changed:
                self._control_seq = seq
                self._write_status_locked()

        return ControlState(
            seq=seq,
            pause=effective_pause,
            workers=workers,
            priority=priority,
        )

    # ------------------------------------------------------------------
    # ETA & snapshot computation
    # ------------------------------------------------------------------

    def _units_total_locked(self) -> int:
        return sum(p.units_total for p in self._phases)

    def _units_done_locked(self) -> int:
        return sum(p.units_done for p in self._phases)

    def _active_seconds_locked(self) -> float:
        session_elapsed = max(0.0, time.monotonic() - self._session_start_mono)
        return self._prev_active_seconds + session_elapsed

    def _resolve_samples_locked(self, raw_samples: Sequence[tuple[str, str, float]]) -> list[tuple[float, float]]:
        resolved: list[tuple[float, float]] = []
        for pname, key, dur in raw_samples:
            ps = self._phase_by_name.get(pname)
            if ps is None or key not in ps.weights:
                continue
            w = ps.weights[key]
            if w > 0.0 and dur > 0.0:
                resolved.append((w, dur))
        return resolved

    def _eta_quality_locked(self) -> str:
        remaining = [p for p in self._phases if p.units_done < p.units_total]
        if remaining:
            return min(
                (p.weights_quality for p in remaining),
                key=lambda q: _QUALITY_RANK.get(q, 0),
            )
        if self._phases:
            return "measured"
        return "none"

    def _compute_eta_locked(self) -> tuple[float | None, float | None, float | None]:
        weight_total = sum(p.weight_total for p in self._phases)
        weight_done = sum(p.weight_done for p in self._phases)
        rem_weight = max(0.0, weight_total - weight_done)
        if rem_weight <= 0.0:
            return (0.0, 0.0, 0.0) if weight_total > 0.0 else (None, None, None)

        min_n = min(self.ETA_MIN_SAMPLES, max(1, self._units_total_locked() - 1))
        active_phase = next((p.name for p in self._phases if p.units_done < p.units_total), None)

        from_hist = False
        chosen: list[tuple[str, str, float]] = []
        if active_phase is not None:
            phase_live = [s for s in self._samples if s[0] == active_phase][-self.ETA_WINDOW:]
            if len(phase_live) >= min_n:
                chosen = phase_live
        if not chosen:
            live = self._samples[-self.ETA_WINDOW:]
            if len(live) >= min_n:
                chosen = live
        if not chosen:
            if active_phase is not None:
                phase_all = [s for s in (self._hist_samples + self._samples) if s[0] == active_phase][-self.ETA_WINDOW:]
                if len(phase_all) >= min_n:
                    chosen = phase_all
                    from_hist = True
        if not chosen:
            combined = (self._hist_samples + self._samples)[-self.ETA_WINDOW:]
            if len(combined) >= min_n:
                chosen = combined
                from_hist = True

        samples = self._resolve_samples_locked(chosen)
        if len(samples) < min_n:
            return (None, None, None)

        sum_w = sum(w for w, _ in samples)
        sum_s = sum(s for _, s in samples)
        if sum_w <= 0.0 or sum_s <= 0.0:
            return (None, None, None)

        rate = sum_s / sum_w
        per_unit_rates = [s / w for w, s in samples if w > 0.0]
        r_lo = min(rate, _quantile(per_unit_rates, self.ETA_Q_LOW))
        r_hi = max(rate, _quantile(per_unit_rates, self.ETA_Q_HIGH))

        # When leaning on pre-resume samples, widen the band modestly until this session calibrates.
        if from_hist:
            r_lo = min(r_lo, rate * 0.75)
            r_hi = max(r_hi, rate * 1.35)

        quality = self._eta_quality_locked()
        if quality == "none":
            r_lo = min(r_lo, rate * 0.5)
            r_hi = max(r_hi, rate * 2.0)
        elif quality == "prior":
            r_lo = min(r_lo, rate * 0.75)
            r_hi = max(r_hi, rate * 1.4)

        workers = max(1, self._workers)
        eta = rem_weight * rate / workers
        eta_low = rem_weight * r_lo / workers
        eta_high = rem_weight * r_hi / workers
        return (round(eta, 2), round(eta_low, 2), round(eta_high, 2))

    def _record_history_point_locked(self, *, force: bool = False) -> None:
        active = round(self._active_seconds_locked(), 2)
        wt = sum(p.weight_total for p in self._phases)
        wd = sum(p.weight_done for p in self._phases)
        frac = round(wd / wt, 6) if wt > 0.0 else 0.0
        done = self._units_done_locked()
        if not force and self._history:
            last = self._history[-1]
            if active - last[0] < 1.0 and abs(frac - last[1]) < 0.005:
                return
        self._history.append([active, frac, done])
        if len(self._history) > self.MAX_HISTORY_POINTS:
            # Keep endpoints and downsample evenly so long runs stay compact.
            stride = 2
            kept = [self._history[0]] + self._history[1:-1:stride] + [self._history[-1]]
            self._history = kept

    def snapshot(self) -> dict[str, Any]:
        """Return the current status dict (same payload written to ``status.json``)."""
        with self._lock:
            return self._build_snapshot_locked()

    def _build_snapshot_locked(self) -> dict[str, Any]:
        now = time.time()
        session_elapsed = max(0.0, time.monotonic() - self._session_start_mono)
        active = self._prev_active_seconds + session_elapsed
        self._current_session["active_seconds"] = round(session_elapsed, 2)

        units_total = self._units_total_locked()
        units_done = self._units_done_locked()
        weight_total = sum(p.weight_total for p in self._phases)
        weight_done = sum(p.weight_done for p in self._phases)
        fraction = (weight_done / weight_total) if weight_total > 0.0 else (1.0 if self._state == "finished" else 0.0)
        fraction = max(0.0, min(1.0, fraction))

        eta, eta_low, eta_high = self._compute_eta_locked()
        eta_quality = self._eta_quality_locked()
        if self._state == "finished":
            eta = eta_low = eta_high = 0.0

        include_keys = units_total <= 5000
        phases_payload = []
        for p in self._phases:
            item: dict[str, Any] = {
                "name": p.name,
                "units_done": p.units_done,
                "units_total": p.units_total,
                "weight_done": round(p.weight_done, 4),
                "weight_total": round(p.weight_total, 4),
                "weights_quality": p.weights_quality,
            }
            if include_keys:
                item["keys"] = p.keys
            phases_payload.append(item)

        snap: dict[str, Any] = {
            "schema": STATUS_SCHEMA,
            "run_id": self.run_id,
            "title": self.title,
            "kind": self.kind,
            "state": self._state,
            "pid": self.pid,
            "resume_argv": self.resume_argv,
            "cwd": self.cwd,
            "env": self.env,
            "resumable": self.resumable,
            "started_at": round(self._started_at, 3),
            "updated_at": round(now, 3),
            "sessions": [dict(s) for s in self._sessions],
            "phases": phases_payload,
            "units_done": units_done,
            "units_total": units_total,
            "fraction": round(fraction, 6),
            "active_seconds": round(active, 2),
            "eta_seconds": eta,
            "eta_low": eta_low,
            "eta_high": eta_high,
            "eta_quality": eta_quality,
            "priority": priority_class(),
            "workers": self._workers,
            "workers_max": self._workers_max,
            "uses_gpu": self.uses_gpu,
            "in_flight": list(self._in_flight.keys()),
            "activity": self._activity,
            "artifacts": dict(self.artifacts),
            "message": self._message,
            "control_seq": self._control_seq,
            "history": self._history,
            "views": [dict(v) for v in self._views.values()],
        }
        if self.launch_job:
            snap["launch_job"] = self.launch_job
        return snap

    def _note_io_failure(self, exc: BaseException) -> None:
        """Count a status/control file problem, say so once, and back off for a few seconds."""
        self._io_failures += 1
        self._io_retry_after = time.monotonic() + 5.0
        if self._io_failures == 1:
            print(
                f"[run reporter] status/control file problem; the run itself is not affected "
                f"({type(exc).__name__}: {exc})",
                file=sys.stderr,
                flush=True,
            )

    def _note_view_failure(self, exc: BaseException) -> None:
        """Count a view publish problem and say so once on stderr without stopping the run."""
        self._view_failures += 1
        if self._view_failures == 1:
            print(
                f"[run reporter] view publish problem; the run itself is not affected "
                f"({type(exc).__name__}: {exc})",
                file=sys.stderr,
                flush=True,
            )

    def _read_json_quiet(self, path: Path) -> Any:
        """``read_json_atomic`` that returns ``None`` instead of raising."""
        if self._disabled or time.monotonic() < self._io_retry_after:
            return None
        try:
            return read_json_atomic(path, default=None)
        except (OSError, ValueError, RuntimeError) as exc:
            self._note_io_failure(exc)
            return None

    def _write_status_locked(self, *, force: bool = False) -> None:
        if self._disabled or (not force and time.monotonic() < self._io_retry_after):
            return
        snap = self._build_snapshot_locked()
        try:
            atomic_write_json(self.status_path, snap)
        except OSError as exc:
            self._note_io_failure(exc)
            return
        self._last_write_mono = time.monotonic()

    def _heartbeat_loop(self) -> None:
        while not self._stop_event.wait(self._heartbeat_seconds):
            with self._lock:
                if self._closed:
                    return
                if time.monotonic() - self._last_write_mono >= self._heartbeat_seconds * 0.85:
                    try:
                        self._write_status_locked()
                    except OSError:
                        pass

    def close(self, state: str = "finished", message: str = "") -> None:
        """Stop the heartbeat thread and write the final status (``finished``, ``paused`` or ``failed``)."""
        self._stop_event.set()
        if self._hb_thread.is_alive() and threading.current_thread() is not self._hb_thread:
            self._hb_thread.join(timeout=2.0)
        with self._lock:
            if self._closed:
                return
            self._closed = True
            self._state = str(state)
            if message:
                self._message = str(message)
            self._in_flight.clear()
            self._current_session["end"] = round(time.time(), 3)
            self._current_session["active_seconds"] = round(
                max(0.0, time.monotonic() - self._session_start_mono), 2
            )
            if state == "finished":
                self._activity = message or "Finished"
            elif state == "paused":
                self._activity = message or f"Paused at {self._units_done_locked()}/{self._units_total_locked()} units"
            elif state == "failed":
                self._activity = message or "Failed"
            self._record_history_point_locked(force=True)
            self._write_status_locked(force=True)


_GOVPOOL_NAMES = frozenset({
    "GovernedPool", "ShutdownReport", "UnitError", "WorkerDied", "emit", "reap_leftover_workers",
})


def __getattr__(name: str) -> Any:
    """Lazy re-export of the governed worker pool (``opentrap.govpool``, which needs ``psutil``)."""
    if name in _GOVPOOL_NAMES:
        from . import govpool

        return getattr(govpool, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
