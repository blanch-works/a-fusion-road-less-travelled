"""T-172 dense-run driver: phases, transition, pause/resume, refusal, corruption and output isolation (mock GPU box,
temporary OPENTRAP_HOME; no real run, no Warp)."""
import dataclasses
import importlib
import json
import math
import os
import stat
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest


@pytest.fixture
def D(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    return importlib.import_module("t172_dense_run")


@dataclasses.dataclass(frozen=True)
class Cfg:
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


KEYS = ("t", "W", "phi", "gi", "ge", "qi", "qe", "w2i", "w2e", "geb", "qeb")


class Box:
    """Mimics run_box's snapshot contract: resume from snapshot, progress at batch ends, a true non-"finish"
    answer saves and stops, completion deletes the snapshot."""

    def __init__(self, diags_per_batch=20, dense_batch=2000, on_batch=None):
        self.k, self.dense, self.on_batch, self.calls = diags_per_batch, dense_batch, on_batch, []

    def __call__(self, cfg, *, progress, progress_every_s, snapshot, prepare_markers=None, check_initial=None):
        self.calls.append((cfg.diag_every, prepare_markers is not None))
        if prepare_markers:
            prepare_markers({})
        if check_initial:
            check_initial(None)
        snap, de, n = Path(snapshot), cfg.diag_every, cfg.n_steps

        def rec(s):
            for i, key in enumerate(KEYS):
                hist[key].append(s * cfg.dt if key == "t" else math.sin(1e-3 * s + i) + 2.0)

        if snap.exists():
            with np.load(snap, allow_pickle=True) as z:
                step, hist = int(z["step"]), z["hist"].item()
        else:
            step, hist = 0, {k: [] for k in KEYS}
            rec(0)
        stopped = False
        while step < n:
            for _ in range(self.k if de > 1 else max(1, self.dense)):
                if step >= n:
                    break
                step = min(step + de, n)
                rec(step)
            if self.on_batch:
                self.on_batch(step)
            # The real callback runs on a wall clock. The last batch can finish between ticks.
            ans = None if step == n else progress({"step": step, "t": step * cfg.dt, "hist": hist})
            if ans == "finish":
                break
            if ans:
                stopped = step < n
                break
        if stopped:
            tmp = snap.with_suffix(".tmp.npz")
            np.savez(tmp, step=step, hist=np.array(hist, dtype=object), ions=np.zeros(3), ele=np.zeros(3))
            tmp.replace(snap)
        elif snap.exists():
            snap.unlink()
        h = {k: np.asarray(v) for k, v in hist.items()}
        return SimpleNamespace(t=h["t"], field_energy=h["W"], phi_rms=h["phi"], gamma_i=h["gi"], gamma_e=h["ge"],
                               q_i=h["qi"], q_e=h["qe"], w2_i=h["w2i"], w2_e=h["w2e"], steps_done=step,
                               complete=step >= n and not stopped,
                               extra={"device": "cuda:0", "gamma_e_db": h["geb"], "q_e_db": h["qeb"]})


class Start:
    def __init__(self, root):
        self.directory = root / "logs" / "t169_initial"           # what the real MatchedStart defaults to
        self.record, self.used = None, None

    def prepare(self, markers):
        pass

    def verify(self, box):
        self.used = self.directory
        self.directory.mkdir(parents=True, exist_ok=True)
        (self.directory / "seed1_m128.npz").write_bytes(b"x")
        self.record = dict(recipe="T-167", seed=1, ppc=128, passed=True)


class Pause:
    def __init__(self):
        self.on = False

    def requested(self):
        return self.on

    def which(self):
        return "PAUSE" if self.on else None


def deps(tmp_path, box, pause=None, starts=None):
    def factory(cfg, pause_fn, paused):
        s = Start(tmp_path / "root")
        if starts is not None:
            starts.append(s)
        return s
    return dict(cfg=Cfg(), run_box=box, matched_start=factory, pause=pause or Pause(),
                lower_priority=lambda level: None, sources={"t172_dense_run.py": "abc"})


def run(D, tmp_path, d):
    return D.main(["--out-dir", str(tmp_path / "out")], deps=d)


def test_regular_run_outputs_and_isolation(D, tmp_path):
    box, starts = Box(), []
    assert run(D, tmp_path, deps(tmp_path, box, starts=starts)) == 0
    out = tmp_path / "out"
    info = json.loads((out / "run.json").read_text())
    dt, split = Cfg().dt, info["split_step"]
    assert info["complete"] and split % 87 == 0 and split * dt >= 130 and (split - 20 * 87) * dt < 130
    assert split <= 42456 and info["dt"] == dt
    assert box.calls == [(87, True), (1, False)]
    with np.load(out / "series.npz") as z:
        assert set(KEYS) | {"step"} == set(z.files)
        steps = np.r_[np.arange(0, split + 1, 87), np.arange(split + 1, 66817)]
        np.testing.assert_array_equal(z["step"], steps)
        np.testing.assert_array_equal(z["t"], steps * dt)
        assert all(z[k].shape == steps.shape for k in KEYS)
    assert info["series_sha256"] == D.sha(out / "series.npz")
    assert info["branch_sha256"] == D.sha(out / "branch.npz")
    assert not os.access(out / "branch.npz", os.W_OK)
    assert not (out / "working.npz").exists()
    assert info["matched_start"]["passed"]
    # MatchedStart output redirected into logs/t172; nothing under logs/t169_initial
    assert starts[0].used == out / "matched_start"
    assert not (tmp_path / "root" / "logs" / "t169_initial").exists()
    assert sorted(p.name for p in tmp_path.iterdir()) == ["home", "out"]
    status, = (tmp_path / "home" / "runs").glob("*/status.json")
    final = json.loads(status.read_text(encoding="utf8"))
    assert final["state"] == "finished"
    assert final["units_done"] == final["units_total"] == 100
    # rerun is a no-op
    assert run(D, tmp_path, deps(tmp_path, Box())) == 0


def test_pause_in_both_phases_and_at_transition_resumes_to_same_series(D, tmp_path):
    ref_dir = tmp_path / "ref"
    ref_dir.mkdir()
    assert D.main(["--out-dir", str(ref_dir / "out")], deps=deps(ref_dir, Box())) == 0
    pause = Pause()
    events = iter([20 * 87 * 3, None])                           # pause in phase 1 at the third batch

    def at(step, target=[next(events)]):
        if target[0] is not None and step >= target[0]:
            pause.on = True

    assert run(D, tmp_path, deps(tmp_path, Box(on_batch=at), pause)) == 3
    state = json.loads((tmp_path / "out" / "state.json").read_text())
    assert state["phase"] == 1 and (tmp_path / "out" / "working.npz").exists()
    assert run(D, tmp_path, deps(tmp_path, Box(), pause)) == 3     # PAUSE still set: does not start
    pause.on = False

    # pause raised on the transition batch: transition is taken, then exit before phase 2
    def at_t(step):
        if step * Cfg().dt >= 130:
            pause.on = True
    assert run(D, tmp_path, deps(tmp_path, Box(on_batch=at_t), pause)) == 3
    state = json.loads((tmp_path / "out" / "state.json").read_text())
    assert state["phase"] == 2 and (tmp_path / "out" / "branch.npz").exists()
    pause.on = False

    # pause inside phase 2
    def at2(step):
        if step > state["split_step"] + 10000:
            pause.on = True
    assert run(D, tmp_path, deps(tmp_path, Box(on_batch=at2), pause)) == 3
    assert json.loads((tmp_path / "out" / "state.json").read_text())["phase"] == 2
    pause.on = False
    box = Box()
    assert run(D, tmp_path, deps(tmp_path, box, pause)) == 0
    assert box.calls == [(1, False)]
    a = json.loads((tmp_path / "out" / "run.json").read_text())
    b = json.loads((ref_dir / "out" / "run.json").read_text())
    assert a["split_step"] == b["split_step"]
    with np.load(tmp_path / "out" / "series.npz") as x, np.load(ref_dir / "out" / "series.npz") as y:
        for k in x.files:
            np.testing.assert_array_equal(x[k], y[k])


def test_transition_past_measurement_start_is_refused(D, tmp_path):
    assert run(D, tmp_path, deps(tmp_path, Box(diags_per_batch=500))) == 4    # first callback at step 43500
    assert json.loads((tmp_path / "out" / "state.json").read_text())["phase"] == "refused"
    assert not (tmp_path / "out" / "branch.npz").exists()
    assert run(D, tmp_path, deps(tmp_path, Box())) == 2


def _to_phase2(D, tmp_path):
    pause = Pause()

    def at_t(step):
        if step * Cfg().dt >= 130:
            pause.on = True
    assert run(D, tmp_path, deps(tmp_path, Box(on_batch=at_t), pause)) == 3
    return tmp_path / "out"


def test_resume_refuses_changed_config(D, tmp_path):
    _to_phase2(D, tmp_path)
    d = deps(tmp_path, Box())
    d["cfg"] = Cfg(dt_lh=0.19)
    assert run(D, tmp_path, d) == 2
    d = deps(tmp_path, Box())
    d["sources"] = {"t172_dense_run.py": "changed"}
    assert run(D, tmp_path, d) == 2


def test_resume_refuses_altered_branch(D, tmp_path):
    out = _to_phase2(D, tmp_path)
    os.chmod(out / "branch.npz", stat.S_IWRITE | stat.S_IREAD)
    with open(out / "branch.npz", "ab") as f:
        f.write(b"x")
    assert run(D, tmp_path, deps(tmp_path, Box())) == 2


def test_resume_refuses_corrupt_working_snapshot(D, tmp_path):
    out = _to_phase2(D, tmp_path)
    (out / "working.npz").write_bytes(b"not a zip")
    assert run(D, tmp_path, deps(tmp_path, Box())) == 2


def test_refuses_stray_files_without_state(D, tmp_path):
    out = tmp_path / "out"
    out.mkdir()
    (out / "working.npz").write_bytes(b"")
    assert run(D, tmp_path, deps(tmp_path, Box())) == 2


def test_changed_snapshot_after_a_dense_pause(D, tmp_path):
    out = _to_phase2(D, tmp_path)
    pause = Pause()
    box = Box(on_batch=lambda step: setattr(pause, "on", True))
    assert run(D, tmp_path, deps(tmp_path, box, pause)) == 3
    working = out / "working.npz"
    step = D.snapshot_step(working)
    with working.open("ab") as f:
        f.write(b"extra bytes")
    assert D.snapshot_step(working) == step
    assert run(D, tmp_path, deps(tmp_path, Box())) == 2


def test_driver_series_flows_into_real_scorer(D, tmp_path):
    """Real configuration capture and scorer with synthetic evolution and a recorded start."""
    import t172_phase_score as scorer
    rows = tmp_path / "rows.json"
    ref = dict(kernel_kre=.32499999999999996, kernel_gamma=.17433640595904473)
    rows.write_text(json.dumps({"rows": {D.KEY: ref, D.FIXED_KEY: ref}}))
    cfg = D.real_deps(rows)["cfg"]
    saved = json.loads((D.ROOT / "findings/t169_seed1_score.json").read_text(encoding="utf8"))
    ms = saved["pairs"]["seed1"]["matched_start"]["128"]

    class RecordedStart(Start):
        def verify(self, box):
            self.record = ms

    d = deps(tmp_path, Box())
    d.update(cfg=cfg, matched_start=lambda *args: RecordedStart(tmp_path))
    assert D.main(["--out-dir", str(tmp_path / "logs/t172")], deps=d) == 0
    result = scorer.analyse(tmp_path)
    assert result["n_steps"] == 24360
    assert result["verdict"] == "INCONCLUSIVE"  # mock W stays between 1 and 3
    with np.load(tmp_path / "logs/t172/series.npz") as z:
        regular = (z["step"] >= 42456) & (z["step"] < 66816) & (z["step"] % 87 == 0)
        assert result["phase_means"]["qe"][0] == pytest.approx(z["qe"][regular].mean())

    rows.write_text(json.dumps({"rows": {D.KEY: ref, D.FIXED_KEY: dict(ref, kernel_gamma=.17)}}))
    with pytest.raises(D.Invalid, match="kernel references"):
        D.real_deps(rows)


def test_lost_transition_bookkeeping_is_recovered_at_the_same_step(D, tmp_path):
    out = _to_phase2(D, tmp_path)
    state = json.loads((out / "state.json").read_text())
    split = state["split_step"]
    os.chmod(out / "branch.npz", stat.S_IWRITE | stat.S_IREAD)
    (out / "branch.npz").unlink()
    state.update(phase=1, split_step=None, branch_sha256=None)
    (out / "state.json").write_text(json.dumps(state))
    box = Box()
    assert run(D, tmp_path, deps(tmp_path, box)) == 0
    assert box.calls == [(1, False)]
    assert json.loads((out / "run.json").read_text())["split_step"] == split
