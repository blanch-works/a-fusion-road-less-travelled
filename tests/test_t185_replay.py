"""T-185 replay driver: four arms in one invocation, outputs, pause/resume with the start reapplied, refusals,
corruption and the once-per-unit timer (mock GPU box and mock start, temporary OPENTRAP_HOME; no Warp, no run)."""
import copy
import dataclasses
import importlib
import json
import math
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

KEYS = ("t", "W", "phi", "gi", "ge", "qi", "qe", "w2i", "w2e", "geb", "qeb", "dbr")
N_KY = 4
N = 27318
ARMS = ("base", "twins", "plus", "minus")


@pytest.fixture
def D(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    return importlib.import_module("t185_replay")


@dataclasses.dataclass(frozen=True)
class Cfg:
    nx: int = 4
    ny: int = 4
    n_ion: int = 128 * 16
    n_ele: int = 128 * 16
    t_end: float = 500.0
    diag_every: int = 87
    dt_lh: float = 0.2
    mass_ratio: float = 3670.48
    rng_seed: int = 1

    @property
    def dt(self):
        return self.dt_lh / math.sqrt(self.mass_ratio)

    @property
    def n_steps(self):
        return int(math.ceil(self.t_end / self.dt - 1e-9))

    def to_dict(self):
        return dataclasses.asdict(self)


class Box:
    """run_box snapshot contract: hooks see t = 0 on every call, then resume from the snapshot; progress at batch
    ends except the last; a true non-"finish" answer saves and stops; completion deletes the snapshot."""

    def __init__(self, per_batch=2000, on_batch=None, device="cuda:0", drop=False):
        self.k, self.on_batch, self.device, self.drop, self.calls = per_batch, on_batch, device, drop, []

    def __call__(self, cfg, *, progress, progress_every_s, snapshot, prepare_markers, check_initial):
        markers = {"arm": None}
        prepare_markers(markers)
        check_initial(markers)
        arm = markers["arm"]
        self.calls.append((arm, cfg.n_ion))
        snap, n, off = Path(snapshot), cfg.n_steps, 0.1 * ARMS.index(arm)

        def rec(s):
            for i, key in enumerate(KEYS):
                hist[key].append(s * cfg.dt if key == "t" else math.sin(1e-3 * s + i) + 2.0 + off)
            hist["kys"].append(np.full(N_KY, 1.0 + 1e-6 * s + off, dtype=np.float32))

        if snap.exists():
            with np.load(snap, allow_pickle=True) as z:
                step, hist = int(z["step"]), z["hist"].item()
        else:
            step, hist = 0, {k: [] for k in (*KEYS, "kys")}
            rec(0)
        stopped = False
        while step < n:
            for _ in range(self.k):
                if step >= n:
                    break
                step += cfg.diag_every
                rec(step)
            if self.on_batch:
                self.on_batch(arm, step)
            if step < n and progress({"step": step, "t": step * cfg.dt}):
                stopped = True
                break
        if stopped:
            tmp = snap.with_suffix(".tmp.npz")
            np.savez(tmp, step=step, hist=np.array(hist, dtype=object))
            tmp.replace(snap)
        elif snap.exists():
            snap.unlink()
        h = {k: np.asarray(v[:-1] if self.drop else v) for k, v in hist.items()}
        return SimpleNamespace(t=h["t"], field_energy=h["W"], phi_rms=h["phi"], gamma_i=h["gi"], gamma_e=h["ge"],
                               q_i=h["qi"], q_e=h["qe"], w2_i=h["w2i"], w2_e=h["w2e"], ky_spectrum=h["kys"],
                               ky=np.arange(N_KY) * 0.1, steps_done=step, complete=not stopped, wall_seconds=1.5,
                               extra={"device": self.device, "gamma_e_db": h["geb"], "q_e_db": h["qeb"],
                                      "db_rms": h["dbr"]})


class Start:
    def __init__(self, arm, base, pause_wanted, index, ions_sha="a" * 64, record=None, cfg=None):
        self.arm, self.pause_wanted, self.index, self.ions_sha, self.extra = arm, pause_wanted, index, ions_sha, record
        self.cfg = cfg or dataclasses.replace(base, t_end=N * base.dt, diag_every=1,
                                              n_ion=base.n_ion * (2 if arm == "twins" else 1))
        self.prepared = self.verified = 0
        self.record = None

    def prepare(self, markers):
        self.prepared += 1
        markers["arm"] = self.arm

    def verify(self, box):
        assert box["arm"] == self.arm
        self.verified += 1
        self.record = dict(passed=True, arm=self.arm, ions_sha256=self.ions_sha, electrons_sha256="b" * 64,
                           call_index=self.index)
        self.record.update(self.extra or {})


class Pause:
    def __init__(self):
        self.on = False

    def requested(self):
        return self.on

    def which(self):
        return "PAUSE" if self.on else None


HEADER = {"inputs": {"branch_sha256": "1" * 64, "direction_sha256": "2" * 64}, "sources": {"t185_start.py": "abc"}}


def deps(box, pause=None, starts=None, device="cuda:0", per_arm=None):
    starts = [] if starts is None else starts
    per_arm = per_arm or {}

    def factory(arm, pause_wanted):
        s = Start(arm, Cfg(), pause_wanted, len(starts), **per_arm.get(arm, {}))
        starts.append(s)
        return s
    return dict(cfg=Cfg(), B=SimpleNamespace(run_box=box, default_device=lambda: device), pause=pause or Pause(),
                lower_priority=lambda level: None, header=copy.deepcopy(HEADER), start=factory)


def run(D, where, d):
    return D.main(["--out-dir", str(where / "out")], deps=d)


def state(where):
    return json.loads((where / "out" / "state.json").read_text())


def test_complete_run_outputs_and_inputs_untouched(D, tmp_path):
    box, starts = Box(), []
    d = deps(box, starts=starts)
    hdr = copy.deepcopy(d["header"])
    assert run(D, tmp_path, d) == 0
    assert d["header"] == hdr and d["cfg"] == Cfg()
    assert box.calls == [("base", 2048), ("twins", 4096), ("plus", 2048), ("minus", 2048)]
    assert [(s.arm, s.prepared, s.verified) for s in starts] == [(a, 1, 1) for a in ARMS]
    out, dt = tmp_path / "out", Cfg().dt
    steps = np.arange(N + 1)
    first = {}
    for s, arm in zip(starts, ARMS):
        info = json.loads((out / arm / "run.json").read_text())
        assert info["test"] == "T-185" and info["arm"] == arm and info["complete"]
        assert info["config"] == json.loads(json.dumps(s.cfg.to_dict()))
        assert info["dt"] == dt and info["split_step"] == 39498 and info["n_steps"] == N
        assert info["n_samples"] == N + 1 and info["devices"] == ["cuda:0"] and info["wall_seconds"] == 1.5
        assert info["start"] == s.record and info["header"] == dict(HEADER, driver_sha256=D.sha(D.__file__))
        assert info["series_sha256"] == D.sha(out / arm / "series.npz")
        with np.load(out / arm / "series.npz") as z:
            assert set(z.files) == set(KEYS) - {"dbr"} | {"step", "kys", "ky", "db_rms"}
            assert z["step"].dtype == np.int64
            np.testing.assert_array_equal(z["step"], steps)
            np.testing.assert_array_equal(z["t"], steps * dt)
            assert z["kys"].shape == (N + 1, N_KY) and z["db_rms"].shape == (N + 1,)
            assert all(np.all(np.isfinite(z[k])) for k in z.files)
            first[arm] = z["W"][0]
        assert not (out / arm / "working.npz").exists()
    assert len(set(first.values())) == 4
    assert sorted(p.name for p in tmp_path.iterdir()) == ["home", "out"]
    assert sorted(p.name for p in out.iterdir()) == sorted([*ARMS, "state.json"])
    status, = (tmp_path / "home" / "runs").glob("*/status.json")
    final = json.loads(status.read_text(encoding="utf8"))
    assert final["state"] == "finished" and final["units_done"] == final["units_total"] == 100
    again = Box()
    assert run(D, tmp_path, deps(again)) == 0 and not again.calls         # rerun is a no-op


def _pause_in_twins(D, where, starts=None):
    pause = Pause()
    box = Box(on_batch=lambda arm, s: setattr(pause, "on", pause.on or (arm == "twins" and s >= 6000)))
    assert run(D, where, deps(box, pause, starts)) == 3
    return pause


def test_pause_resume_skips_done_arms_and_keeps_first_record(D, tmp_path):
    ref = tmp_path / "ref"
    ref.mkdir()
    assert run(D, ref, deps(Box())) == 0
    starts = []
    pause = _pause_in_twins(D, tmp_path, starts)
    out, st = tmp_path / "out", state(tmp_path)
    assert st["arms"]["base"]["status"] == "complete" and st["arms"]["twins"]["paused_sha256"]
    assert D.sha(out / "twins" / "working.npz") == st["arms"]["twins"]["paused_sha256"]
    assert not (out / "plus").exists() and not (out / "minus").exists()
    first = st["arms"]["twins"]["start"]
    assert first["call_index"] == 1
    box = Box()
    assert run(D, tmp_path, deps(box, pause, starts)) == 3                # PAUSE still set: does not start
    assert not box.calls and len(starts) == 2
    pause.on = False
    assert run(D, tmp_path, deps(box, pause, starts)) == 0
    assert box.calls == [("twins", 4096), ("plus", 2048), ("minus", 2048)]
    assert starts[2].arm == "twins" and starts[2].prepared == starts[2].verified == 1
    info = json.loads((out / "twins" / "run.json").read_text())
    assert info["start"] == first and info["calls"] == 2 and info["wall_seconds"] == 3.0
    for arm in ARMS:
        with np.load(out / arm / "series.npz") as x, np.load(ref / "out" / arm / "series.npz") as y:
            for k in x.files:
                np.testing.assert_array_equal(x[k], y[k])


def test_pause_during_input_checks(D, tmp_path, monkeypatch):
    import t185_start

    def pause_before_replay(root):
        raise t185_start.io.Paused()

    monkeypatch.setattr(t185_start, "real_deps", pause_before_replay)
    out = tmp_path / "out"
    assert D.main(["--out-dir", str(out)]) == 3
    assert not out.exists()


def test_pause_between_arms(D, tmp_path):
    pause = Pause()
    box = Box(on_batch=lambda arm, s: setattr(pause, "on", pause.on or (arm == "base" and s >= N)))
    assert run(D, tmp_path, deps(box, pause)) == 3
    st = state(tmp_path)
    assert st["arms"]["base"]["status"] == "complete" and st["arms"]["twins"]["start"] is None
    assert not (tmp_path / "out" / "twins").exists()
    pause.on = False
    box2 = Box()
    assert run(D, tmp_path, deps(box2, pause)) == 0
    assert [c[0] for c in box2.calls] == ["twins", "plus", "minus"]


def test_resume_refusals(D, tmp_path):
    _pause_in_twins(D, tmp_path)
    work = tmp_path / "out" / "twins" / "working.npz"
    before = D.sha(work)
    box = Box()
    assert run(D, tmp_path, deps(box, per_arm={"twins": {"ions_sha": "c" * 64}})) == 2
    assert run(D, tmp_path, deps(box, per_arm={"twins": {"cfg": dataclasses.replace(
        Cfg(), t_end=N * Cfg().dt, diag_every=1, n_ion=4096, rng_seed=7)}})) == 2
    assert not box.calls                                                  # config refused before run_box
    d = deps(box)
    d["header"]["inputs"]["direction_sha256"] = "3" * 64
    assert run(D, tmp_path, d) == 2
    d = deps(box)
    d["cfg"] = Cfg(dt_lh=0.19)
    assert run(D, tmp_path, d) == 2
    assert D.sha(work) == before and not (tmp_path / "out" / "twins" / "series.npz").exists()
    assert run(D, tmp_path, deps(Box())) == 0                             # the untouched state still resumes


def test_corruption_is_refused(D, tmp_path):
    _pause_in_twins(D, tmp_path)
    work = tmp_path / "out" / "twins" / "working.npz"
    with work.open("ab") as f:
        f.write(b"extra")
    assert run(D, tmp_path, deps(Box())) == 2
    work.write_bytes(b"not a zip")
    assert run(D, tmp_path, deps(Box())) == 2

    for name in ("series.npz", "run.json"):
        done = tmp_path / f"done_{name}"
        done.mkdir()
        assert run(D, done, deps(Box())) == 0
        with (done / "out" / "base" / name).open("ab") as f:
            f.write(b" ")
        box = Box()
        assert run(D, done, deps(box)) == 2 and not box.calls

    gone = tmp_path / "gone"
    gone.mkdir()
    assert run(D, gone, deps(Box())) == 0
    (gone / "out" / "state.json").unlink()
    assert run(D, gone, deps(Box())) == 2                                 # outputs without state.json

    stray = tmp_path / "stray"
    (stray / "out" / "plus").mkdir(parents=True)
    (stray / "out" / "plus" / "working.npz").write_bytes(b"")
    assert run(D, stray, deps(Box())) == 2


def test_fail_closed(D, tmp_path):
    box = Box()
    assert run(D, tmp_path / "a", deps(box, device="cpu")) == 2 and not box.calls
    assert run(D, tmp_path / "b", deps(Box(device="cpu"))) == 4
    assert run(D, tmp_path / "c", deps(Box(drop=True))) == 4
    assert not (tmp_path / "c" / "out" / "base" / "series.npz").exists()
    short = dataclasses.replace(Cfg(), t_end=(N - 1) * Cfg().dt, diag_every=1)
    assert run(D, tmp_path / "d", deps(Box(), per_arm={"base": {"cfg": short}})) == 2
    assert run(D, tmp_path / "e", deps(Box(), per_arm={"base": {"record": {"passed": False}}})) == 4
    assert run(D, tmp_path / "f", deps(Box(), per_arm={"plus": {"record": {"arm": "minus"}}})) == 4
    assert not (tmp_path / "f" / "out" / "plus" / "series.npz").exists()


def test_each_unit_timer_starts_once(D, tmp_path, monkeypatch):
    from opentrap.runctl import RunReporter
    started = []
    original = RunReporter.unit_started

    def record(self, phase, key):
        started.append(key)
        original(self, phase, key)

    monkeypatch.setattr(RunReporter, "unit_started", record)
    # About five callbacks per unit; a repeated start would replace the timer (W-6).
    assert run(D, tmp_path, deps(Box(per_batch=200))) == 0
    assert started == [f"{a}#{i:02d}" for a in ARMS for i in range(1, 26)]
