"""T-186 replay driver: time then mesh in one invocation, outputs on the common times, pause/resume (input checks,
setup, mid-run, between arms) with the start reapplied, refusals, corruption and the once-per-unit timer (mock GPU
box and mock start, temporary OPENTRAP_HOME; no Warp, no run, no live T-185 or T-186 data)."""
import copy
import dataclasses
import importlib
import json
import math
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

KEYS = ("t", "W", "phi", "gi", "ge", "qi", "qe", "w2i", "w2e", "geb", "qeb", "dbr")
N_KY = 4
ARMS = ("time", "mesh")
SPEC = {"time": dict(nx=96, ny=96, dt_lh=0.1, n=54636, de=2), "mesh": dict(nx=192, ny=192, dt_lh=0.2, n=27318, de=1)}
T_END = 27318 * (0.2 / math.sqrt(3670.48))
M = 1179648


@pytest.fixture
def D(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    return importlib.import_module("t186_replay")


@dataclasses.dataclass(frozen=True)
class Cfg:
    nx: int = 96
    ny: int = 96
    n_ion: int = M
    n_ele: int = M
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


def arm_cfg(arm, **kw):
    s = SPEC[arm]
    fields = dict(nx=s["nx"], ny=s["ny"], dt_lh=s["dt_lh"], t_end=T_END, diag_every=s["de"])
    return Cfg(**(fields | kw))


class Box:
    """run_box snapshot contract: hooks see t = 0 on every call, then resume from the snapshot; one sample every
    diag_every steps; progress at batch ends except the last; a true answer saves and stops; completion deletes
    the snapshot."""

    def __init__(self, per_batch=2000, on_batch=None, device="cuda:0", drop=False):
        self.k, self.on_batch, self.device, self.drop, self.calls = per_batch, on_batch, device, drop, []

    def __call__(self, cfg, *, progress, progress_every_s, snapshot, prepare_markers, check_initial):
        markers = {"arm": None}
        prepare_markers(markers)
        check_initial(markers)
        arm = markers["arm"]
        self.calls.append((arm, cfg.nx))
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
    def __init__(self, arm, pause_wanted, index, paused_error, ions_sha="a" * 64, record=None, cfg=None,
                 pause_in_prepare=False):
        self.arm, self.pause_wanted, self.index, self.ions_sha, self.extra = arm, pause_wanted, index, ions_sha, record
        self.paused_error, self.pause_in_prepare = paused_error, pause_in_prepare
        self.cfg = cfg or arm_cfg(arm)
        self.prepared = self.verified = 0
        self.record = None

    def prepare(self, markers):
        if self.pause_in_prepare:
            raise self.paused_error()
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


HEADER = {"inputs": {"branch_sha256": "1" * 64, "direction_sha256": "2" * 64}, "sources": {"t186_start.py": "abc"}}


def deps(D, box, pause=None, starts=None, device="cuda:0", per_arm=None):
    starts = [] if starts is None else starts
    per_arm = per_arm or {}

    def factory(arm, pause_wanted):
        s = Start(arm, pause_wanted, len(starts), D.Paused, **per_arm.get(arm, {}))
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
    d = deps(D, box, starts=starts)
    hdr = copy.deepcopy(d["header"])
    assert run(D, tmp_path, d) == 0
    assert d["header"] == hdr and d["cfg"] == Cfg()
    assert box.calls == [("time", 96), ("mesh", 192)]
    assert [(s.arm, s.prepared, s.verified) for s in starts] == [(a, 1, 1) for a in ARMS]
    out, times = tmp_path / "out", {}
    for s, arm in zip(starts, ARMS):
        sp, dt = SPEC[arm], s.cfg.dt
        steps = np.arange(0, sp["n"] + 1, sp["de"])
        info = json.loads((out / arm / "run.json").read_text())
        assert info["test"] == "T-186" and info["arm"] == arm and info["complete"]
        assert info["config"] == json.loads(json.dumps(s.cfg.to_dict()))
        assert info["dt"] == dt and info["split_step"] == 39498 and info["n_steps"] == sp["n"]
        assert info["diag_every"] == sp["de"] and info["n_samples"] == 27319 and info["t_end"] == T_END
        assert info["devices"] == ["cuda:0"] and info["wall_seconds"] == 1.5 and info["calls"] == 1
        assert info["start"] == s.record
        assert info["header"] == dict(HEADER, driver_sha256=D.sha(D.__file__),
                                      helpers_sha256={"t185_replay.py": D.sha(D.helpers.__file__)})
        assert info["series_sha256"] == D.sha(out / arm / "series.npz")
        with np.load(out / arm / "series.npz") as z:
            assert set(z.files) == set(KEYS) - {"dbr"} | {"step", "kys", "ky", "db_rms"}
            assert z["step"].dtype == np.int64 and len(z["step"]) == 27319
            np.testing.assert_array_equal(z["step"], steps)
            np.testing.assert_array_equal(z["t"], steps * dt)
            assert z["kys"].shape == (27319, N_KY) and z["db_rms"].shape == (27319,)
            assert all(np.all(np.isfinite(z[k])) for k in z.files)
            times[arm] = z["t"]
        assert not (out / arm / "working.npz").exists()
    np.testing.assert_allclose(times["time"], times["mesh"], rtol=0, atol=1e-12 * T_END)
    assert sorted(p.name for p in tmp_path.iterdir()) == ["home", "out"]
    assert sorted(p.name for p in out.iterdir()) == sorted([*ARMS, "state.json"])
    status, = (tmp_path / "home" / "runs").glob("*/status.json")
    final = json.loads(status.read_text(encoding="utf8"))
    assert final["state"] == "finished" and final["units_done"] == final["units_total"] == 50
    again = Box()
    assert run(D, tmp_path, deps(D, again)) == 0 and not again.calls      # rerun is a no-op


def _pause_in_time(D, where, starts=None):
    pause = Pause()
    box = Box(on_batch=lambda arm, s: setattr(pause, "on", pause.on or (arm == "time" and s >= 12000)))
    assert run(D, where, deps(D, box, pause, starts)) == 3
    return pause


def test_pause_resume_mid_run_keeps_first_record(D, tmp_path):
    ref = tmp_path / "ref"
    ref.mkdir()
    assert run(D, ref, deps(D, Box())) == 0
    starts = []
    pause = _pause_in_time(D, tmp_path, starts)
    out, st = tmp_path / "out", state(tmp_path)
    assert st["arms"]["time"]["status"] == "pending" and st["arms"]["time"]["paused_sha256"]
    assert D.sha(out / "time" / "working.npz") == st["arms"]["time"]["paused_sha256"]
    assert 0 < D.snapshot_step(out / "time" / "working.npz") < 54636
    assert not (out / "mesh").exists()
    first = st["arms"]["time"]["start"]
    assert first["call_index"] == 0
    box = Box()
    assert run(D, tmp_path, deps(D, box, pause, starts)) == 3             # PAUSE still set: does not start
    assert not box.calls and len(starts) == 1
    pause.on = False
    assert run(D, tmp_path, deps(D, box, pause, starts)) == 0
    assert box.calls == [("time", 96), ("mesh", 192)]
    assert starts[1].arm == "time" and starts[1].prepared == starts[1].verified == 1
    info = json.loads((out / "time" / "run.json").read_text())
    assert info["start"] == first and info["calls"] == 2 and info["wall_seconds"] == 3.0
    for arm in ARMS:
        with np.load(out / arm / "series.npz") as x, np.load(ref / "out" / arm / "series.npz") as y:
            for k in x.files:
                np.testing.assert_array_equal(x[k], y[k])


def test_pause_during_input_checks(D, tmp_path, monkeypatch):
    def pause_before_replay(root):
        raise D.Paused()

    monkeypatch.setitem(sys.modules, "t186_start", SimpleNamespace(real_deps=pause_before_replay))
    out = tmp_path / "out"
    assert D.main(["--out-dir", str(out)]) == 3
    assert not out.exists()


def test_pause_during_setup(D, tmp_path):
    starts = []
    assert run(D, tmp_path, deps(D, Box(), starts=starts, per_arm={"time": {"pause_in_prepare": True}})) == 3
    st = state(tmp_path)
    assert st["arms"]["time"]["start"] is None and not st["arms"]["time"].get("paused_sha256")
    assert not (tmp_path / "out" / "time" / "working.npz").exists() and not (tmp_path / "out" / "mesh").exists()
    box = Box()
    assert run(D, tmp_path, deps(D, box)) == 0
    assert box.calls == [("time", 96), ("mesh", 192)]


def test_pause_between_arms(D, tmp_path):
    pause = Pause()
    box = Box(on_batch=lambda arm, s: setattr(pause, "on", pause.on or (arm == "time" and s >= 54636)))
    assert run(D, tmp_path, deps(D, box, pause)) == 3
    st = state(tmp_path)
    assert st["arms"]["time"]["status"] == "complete" and st["arms"]["mesh"]["start"] is None
    assert not (tmp_path / "out" / "mesh").exists()
    pause.on = False
    box2 = Box()
    assert run(D, tmp_path, deps(D, box2, pause)) == 0
    assert box2.calls == [("mesh", 192)]


def test_resume_refusals(D, tmp_path):
    _pause_in_time(D, tmp_path)
    work = tmp_path / "out" / "time" / "working.npz"
    before = D.sha(work)
    box = Box()
    assert run(D, tmp_path, deps(D, box, per_arm={"time": {"ions_sha": "c" * 64}})) == 2
    assert run(D, tmp_path, deps(D, box, per_arm={"time": {"cfg": arm_cfg("time", rng_seed=7)}})) == 2
    assert not box.calls                       # changed start refused in verify; changed config before run_box
    d = deps(D, box)
    d["header"]["inputs"]["direction_sha256"] = "3" * 64
    assert run(D, tmp_path, d) == 2
    d = deps(D, box)
    d["cfg"] = Cfg(dt_lh=0.19)
    assert run(D, tmp_path, d) == 2
    assert not box.calls
    assert D.sha(work) == before and not (tmp_path / "out" / "time" / "series.npz").exists()
    assert run(D, tmp_path, deps(D, Box())) == 0                          # the untouched state still resumes


def test_corruption_and_strays_are_refused(D, tmp_path):
    _pause_in_time(D, tmp_path)
    work = tmp_path / "out" / "time" / "working.npz"
    manifest = work.parent.parent / "state.json"
    saved = manifest.read_bytes()
    unsealed = json.loads(saved)
    del unsealed["arms"]["time"]["paused_sha256"]
    manifest.write_text(json.dumps(unsealed))
    assert run(D, tmp_path, deps(D, Box())) == 2
    manifest.write_bytes(saved)
    with work.open("ab") as f:
        f.write(b"extra")
    assert run(D, tmp_path, deps(D, Box())) == 2
    work.write_bytes(b"not a zip")
    assert run(D, tmp_path, deps(D, Box())) == 2

    for name in ("series.npz", "run.json"):
        done = tmp_path / f"done_{name}"
        done.mkdir()
        assert run(D, done, deps(D, Box())) == 0
        with (done / "out" / "time" / name).open("ab") as f:
            f.write(b" ")
        box = Box()
        assert run(D, done, deps(D, box)) == 2 and not box.calls

    gone = tmp_path / "gone"
    gone.mkdir()
    assert run(D, gone, deps(D, Box())) == 0
    (gone / "out" / "state.json").unlink()
    assert run(D, gone, deps(D, Box())) == 2                              # outputs without state.json

    stray = tmp_path / "stray"
    (stray / "out" / "mesh").mkdir(parents=True)
    (stray / "out" / "mesh" / "working.npz").write_bytes(b"")
    assert run(D, stray, deps(D, Box())) == 2

    early = tmp_path / "early"                                            # mesh output while time is incomplete
    early.mkdir()
    _pause_in_time(D, early)
    (early / "out" / "mesh").mkdir()
    (early / "out" / "mesh" / "series.npz").write_bytes(b"")
    box = Box()
    assert run(D, early, deps(D, box)) == 2 and not box.calls


def test_fail_closed(D, tmp_path):
    box = Box()
    assert run(D, tmp_path / "a", deps(D, box, device="cpu")) == 2 and not box.calls
    assert run(D, tmp_path / "b", deps(D, Box(device="cpu"))) == 4
    assert run(D, tmp_path / "c", deps(D, Box(drop=True))) == 4
    assert not (tmp_path / "c" / "out" / "time" / "series.npz").exists()
    bad = {"d": {"time": arm_cfg("time", nx=192, ny=192)},                # wrong mesh for the arm
           "e": {"mesh": arm_cfg("mesh", n_ion=M // 2)},                  # wrong marker count
           "f": {"time": dataclasses.replace(arm_cfg("time"), diag_every=1)},
           "g": {"mesh": dataclasses.replace(arm_cfg("mesh"), t_end=T_END * 0.999)},
           "h": {"time": dataclasses.replace(arm_cfg("time"), dt_lh=0.2)}}  # the mesh step in the time arm
    for where, per in bad.items():
        box = Box()
        assert run(D, tmp_path / where, deps(D, box, per_arm={a: {"cfg": c} for a, c in per.items()})) == 2
        arm, = per
        assert arm not in [c[0] for c in box.calls]
    assert run(D, tmp_path / "i", deps(D, Box(), per_arm={"time": {"record": {"passed": False}}})) == 4
    assert run(D, tmp_path / "j", deps(D, Box(), per_arm={"mesh": {"record": {"arm": "time"}}})) == 4
    assert not (tmp_path / "j" / "out" / "mesh" / "series.npz").exists()


def test_each_unit_timer_starts_once(D, tmp_path, monkeypatch):
    from opentrap.runctl import RunReporter
    started = []
    original = RunReporter.unit_started

    def record(self, phase, key):
        started.append(key)
        original(self, phase, key)

    monkeypatch.setattr(RunReporter, "unit_started", record)
    # About five callbacks per unit in both arms; a repeated start would replace the timer (W-6).
    assert run(D, tmp_path, deps(D, Box(per_batch=200))) == 0
    assert started == [f"{a}#{i:02d}" for a in ARMS for i in range(1, 26)]
