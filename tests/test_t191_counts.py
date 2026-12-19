"""T-191 count-control driver: outputs, diagnostics across pause/resume, refusals, tampering and fail-closed inputs
(mock GPU box and mock CountStart, temporary OPENTRAP_HOME; no real run, no Warp)."""
import dataclasses
import importlib
import json
import math
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

KEYS = ("t", "W", "phi", "gi", "ge", "qi", "qe", "w2i", "w2e", "geb", "qeb")
N_KY = 5
STEPS = np.arange(0, 87001, 87)


@pytest.fixture
def D(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    return importlib.import_module("t191_counts")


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
    """run_box snapshot contract (as the T-175 mock), plus: every sample recorded in this call is appended to
    markers["samples"], which the mock start's attached diagnostics read (step 0 only on a fresh run)."""

    def __init__(self, per_batch=20, on_batch=None, device="cuda:0", drop=False):
        self.k, self.on_batch, self.device, self.drop, self.calls = per_batch, on_batch, device, drop, []

    def __call__(self, cfg, *, progress, progress_every_s, snapshot, prepare_markers, check_initial):
        markers = {"ions": "t0", "ele": "t0", "samples": []}
        prepare_markers(markers)
        check_initial(markers)
        self.calls.append((cfg.n_ion, cfg.n_ele, markers["ele"]))
        snap, n = Path(snapshot), cfg.n_steps

        def rec(s):
            for i, key in enumerate(KEYS):
                hist[key].append(s * cfg.dt if key == "t" else math.sin(1e-3 * s + i) + 2.0)
            hist["kys"].append(np.full(N_KY, 1.0 + 1e-6 * s, dtype=np.float32))
            markers["samples"].append(s)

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
                step = min(step + cfg.diag_every, n)
                rec(step)
            if self.on_batch:
                self.on_batch(step)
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
                               extra={"device": self.device, "gamma_e_db": h["geb"], "q_e_db": h["qeb"]})


def diag_of(steps):
    s = np.asarray(steps, dtype=float)
    return {"amp": np.exp(1j * 1e-4 * s)[:, None] * np.arange(1, 4), "power": np.cos(1e-3 * s) + 2.0}


class Start:
    def __init__(self, cfg, out_dir, pause_wanted, paused, ions_sha="a" * 64, mutate=None, pause_in_prepare=False):
        self.cfg, self.dir, self.pause_wanted, self.paused = cfg, out_dir, pause_wanted, paused
        self.ions_sha, self.mutate, self.pause_in_prepare = ions_sha, mutate, pause_in_prepare
        self.prepared = self.verified = self.index = self.fetched = 0
        self.record = self.box = None

    def prepare(self, markers):
        if self.pause_in_prepare:
            raise self.paused()
        self.prepared += 1
        markers["ele"] = "swapped"

    def verify(self, box):
        assert box["ele"] == "swapped"
        self.verified += 1
        self.box = box                                   # diagnostics attach here
        cells = self.cfg.nx * self.cfg.ny
        self.record = dict(passed=True, ion_ppc=self.cfg.n_ion // cells, electron_ppc=self.cfg.n_ele // cells,
                           seed=self.cfg.rng_seed, device="cuda:0", ions_sha256=self.ions_sha, electrons_sha256="b" * 64,
                           call_index=self.index)

    def diagnostics(self):
        self.fetched += 1
        d = diag_of(self.box["samples"])
        return self.mutate(d) if self.mutate else d


class Pause:
    def __init__(self):
        self.on = False

    def requested(self):
        return self.on

    def which(self):
        return "PAUSE" if self.on else None


def deps(D, box, pause=None, starts=None, cfg=None, **start_kw):
    def factory(cfg, out_dir, pause_wanted):
        s = Start(cfg, out_dir, pause_wanted, D.Paused, **start_kw)
        if starts is not None:
            s.index = len(starts)
            starts.append(s)
        return s
    return dict(cfg=cfg or Cfg(), run_box=box, count_start=factory, pause=pause or Pause(),
                lower_priority=lambda level: None, sources={"t191_counts.py": "abc"})


def run(D, tmp_path, d, seed=1, electrons=256):
    return D.main(["--seed", str(seed), "--ions", "512", "--electrons", str(electrons),
                   "--out-dir", str(tmp_path / "out")], deps=d)


def load(path):
    with np.load(path, allow_pickle=False) as z:
        return {k: z[k] for k in z.files}


def state(out):
    return json.loads((out / "state.json").read_text())


@pytest.mark.parametrize("seed,electrons", [(1, 256), (1, 512), (2, 256), (2, 512)])
def test_complete_run_outputs(D, tmp_path, monkeypatch, seed, electrons):
    monkeypatch.setattr(D, "ROOT", tmp_path)
    box, starts = Box(), []
    argv = ["--seed", str(seed), "--ions", "512", "--electrons", str(electrons)]
    assert D.main(argv, deps=deps(D, box, starts=starts, cfg=Cfg(rng_seed=seed))) == 0
    out, dt = tmp_path / "logs" / "t191" / f"seed{seed}_i512_e{electrons}", Cfg().dt
    info = json.loads((out / "run.json").read_text())
    assert info["test"] == "T-191" and info["complete"] and info["n_steps"] == 87000 and info["diag_every"] == 87
    assert (info["seed"], info["ion_ppc"], info["electron_ppc"]) == (seed, 512, electrons)
    assert (info["config"]["n_ion"], info["config"]["n_ele"]) == (512 * 16, electrons * 16)
    assert info["config"]["t_end"] == 87000 * dt and info["config"]["rng_seed"] == seed
    assert info["matched_start"]["seed"] == seed and info["matched_start"]["electron_ppc"] == electrons
    assert box.calls == [(512 * 16, electrons * 16, "swapped")]
    assert starts[0].prepared == starts[0].verified == starts[0].fetched == 1 and starts[0].dir == out / "start"
    series, diag = load(out / "series.npz"), load(out / "diagnostics.npz")
    assert set(series) == set(KEYS) | {"step", "kys", "ky"}
    np.testing.assert_array_equal(series["step"], STEPS)
    np.testing.assert_array_equal(series["t"], STEPS * dt)
    assert set(diag) == {"step", "amp", "power"} and diag["amp"].shape == (1001, 3)
    assert diag["amp"].dtype == np.complex128
    np.testing.assert_array_equal(diag["step"], STEPS)
    for k, v in diag_of(STEPS).items():
        np.testing.assert_array_equal(diag[k], v)
    assert info["series_sha256"] == D.sha(out / "series.npz")
    assert info["diagnostics_sha256"] == D.sha(out / "diagnostics.npz")
    assert info["diagnostics_keys"] == ["amp", "power", "step"] and info["diagnostics_shapes"]["amp"] == [1001, 3]
    assert not any((out / f).exists() for f in ("working.npz", "diagnostics.partial.npz"))
    assert "paused_sha256" not in state(out) and state(out)["complete"]
    assert not (tmp_path / "logs" / "t175").exists() and not (tmp_path / "logs" / "t182").exists()
    status, = (tmp_path / "home" / "runs").glob("*/status.json")
    final = json.loads(status.read_text(encoding="utf8"))
    assert final["state"] == "finished" and final["units_done"] == final["units_total"] == 100
    again = Box()
    assert D.main(argv, deps=deps(D, again, cfg=Cfg(rng_seed=seed))) == 0          # rerun is a no-op
    assert not again.calls
    assert D.main(argv, deps=deps(D, Box(), cfg=Cfg(rng_seed=3 - seed))) == 2      # other seed's config: refused


def test_pause_resume_twice_concatenates_diagnostics(D, tmp_path):
    ref = tmp_path / "ref"
    ref.mkdir()
    assert run(D, ref, deps(D, Box())) == 0
    out, pause, starts = tmp_path / "out", Pause(), []
    assert run(D, tmp_path, deps(D, Box(on_batch=lambda s: setattr(pause, "on", s >= 3 * 20 * 87)), pause,
                                 starts)) == 3
    st = state(out)
    ws = D.snapshot_step(out / "working.npz")
    assert ws == 3 * 20 * 87 and st["paused_sha256"] == D.sha(out / "working.npz")
    assert st["diagnostics_partial_sha256"] == D.sha(out / "diagnostics.partial.npz")
    part = load(out / "diagnostics.partial.npz")
    np.testing.assert_array_equal(part["step"], np.arange(0, ws + 1, 87))
    np.testing.assert_array_equal(part["amp"], diag_of(part["step"])["amp"])
    first = st["matched_start"]

    assert run(D, tmp_path, deps(D, Box(), pause, starts)) == 3         # PAUSE still set: does not start
    assert len(starts) == 1
    pause.on = False
    box2 = Box(on_batch=lambda s: setattr(pause, "on", s >= 400 * 87))
    assert run(D, tmp_path, deps(D, box2, pause, starts)) == 3
    assert box2.calls == [(8192, 4096, "swapped")]
    assert starts[1].box["samples"][0] == ws + 87                       # resume: only samples after the snapshot
    ws2 = D.snapshot_step(out / "working.npz")
    part = load(out / "diagnostics.partial.npz")
    np.testing.assert_array_equal(part["step"], np.arange(0, ws2 + 1, 87))
    np.testing.assert_array_equal(part["power"], diag_of(part["step"])["power"])
    pause.on = False
    assert run(D, tmp_path, deps(D, Box(), pause, starts)) == 0
    assert [s.prepared for s in starts] == [1, 1, 1] and [s.fetched for s in starts] == [1, 1, 1]
    info = json.loads((out / "run.json").read_text())
    assert info["matched_start"] == first and info["calls"] == 3 and info["wall_seconds"] == 4.5
    assert not (out / "diagnostics.partial.npz").exists() and not (out / "working.npz").exists()
    for name in ("series.npz", "diagnostics.npz"):
        x, y = load(out / name), load(ref / "out" / name)
        assert set(x) == set(y)
        for k in x:
            np.testing.assert_array_equal(x[k], y[k])


def test_pause_inside_start_keeps_state(D, tmp_path):
    out = _paused(D, tmp_path)
    before = (out / "state.json").read_text()
    assert run(D, tmp_path, deps(D, Box(), pause_in_prepare=True)) == 3
    assert (out / "state.json").read_text() == before
    assert run(D, tmp_path, deps(D, Box())) == 0


def _paused(D, tmp_path):
    pause = Pause()
    assert run(D, tmp_path, deps(D, Box(on_batch=lambda s: setattr(pause, "on", True)), pause)) == 3
    return tmp_path / "out"


def _done(D, tmp_path):
    assert run(D, tmp_path, deps(D, Box())) == 0
    return tmp_path / "out"


def test_resume_refuses_changed_starting_arrays(D, tmp_path):
    out = _paused(D, tmp_path)
    before = D.sha(out / "working.npz"), D.sha(out / "diagnostics.partial.npz")
    assert run(D, tmp_path, deps(D, Box(), ions_sha="c" * 64)) == 2
    assert (D.sha(out / "working.npz"), D.sha(out / "diagnostics.partial.npz")) == before
    assert not (out / "series.npz").exists()


def test_resume_refuses_changed_config_sources_or_combo(D, tmp_path):
    _paused(D, tmp_path)
    assert run(D, tmp_path, deps(D, Box(), cfg=Cfg(dt_lh=0.19))) == 2
    d = deps(D, Box())
    d["sources"] = {"t191_counts.py": "changed"}
    assert run(D, tmp_path, d) == 2
    assert run(D, tmp_path, deps(D, Box()), electrons=512) == 2
    assert run(D, tmp_path, deps(D, Box(), cfg=Cfg(rng_seed=2)), seed=2) == 2
    assert run(D, tmp_path, deps(D, Box())) == 0                          # the original still resumes


@pytest.mark.parametrize("what", ["working", "partial"])
def test_tampered_or_missing_files_refused(D, tmp_path, what):
    out = _paused(D, tmp_path)
    f = out / ("working.npz" if what == "working" else "diagnostics.partial.npz")
    good = f.read_bytes()
    with f.open("ab") as h:
        h.write(b"extra")
    assert run(D, tmp_path, deps(D, Box())) == 2
    f.write_bytes(b"not a zip")
    assert run(D, tmp_path, deps(D, Box())) == 2
    f.unlink()
    assert run(D, tmp_path, deps(D, Box())) == 2
    f.write_bytes(good)
    assert run(D, tmp_path, deps(D, Box())) == 0


def test_prefix_length_must_match_snapshot_even_with_matching_hash(D, tmp_path):
    out = _paused(D, tmp_path)
    part = load(out / "diagnostics.partial.npz")
    np.savez(out / "diagnostics.partial.npz", **{k: v[:-1] for k, v in part.items()})
    st = state(out)
    st["diagnostics_partial_sha256"] = D.sha(out / "diagnostics.partial.npz")
    D.write_json(out / "state.json", st)
    assert run(D, tmp_path, deps(D, Box())) == 2
    np.savez(out / "diagnostics.partial.npz", step=part["step"], amp=part["amp"], power=part["power"][:-1])
    st["diagnostics_partial_sha256"] = D.sha(out / "diagnostics.partial.npz")
    D.write_json(out / "state.json", st)
    assert run(D, tmp_path, deps(D, Box())) == 2
    bad = dict(part, power=np.where(np.arange(len(part["power"])) == 1, np.nan, part["power"]))
    np.savez(out / "diagnostics.partial.npz", **bad)
    st["diagnostics_partial_sha256"] = D.sha(out / "diagnostics.partial.npz")
    D.write_json(out / "state.json", st)
    assert run(D, tmp_path, deps(D, Box())) == 2


@pytest.mark.parametrize("drop", ["paused_sha256", "diagnostics_partial_sha256", "both"])
def test_unverified_snapshot_refused(D, tmp_path, drop):
    out = _paused(D, tmp_path)
    st = state(out)
    for k in (("paused_sha256", "diagnostics_partial_sha256") if drop == "both" else (drop,)):
        st.pop(k)
    D.write_json(out / "state.json", st)
    assert run(D, tmp_path, deps(D, Box())) == 2


def test_unverified_start_refused(D, tmp_path):
    out = _paused(D, tmp_path)
    st = state(out)
    st["matched_start"] = None
    D.write_json(out / "state.json", st)
    assert run(D, tmp_path, deps(D, Box())) == 2


def test_completed_outputs_tamper_refused(D, tmp_path):
    for name in ("series.npz", "diagnostics.npz"):
        sub = tmp_path / name
        sub.mkdir()
        out = _done(D, sub)
        with (out / name).open("ab") as h:
            h.write(b"x")
        assert run(D, sub, deps(D, Box())) == 2
        (out / name).unlink()
        assert run(D, sub, deps(D, Box())) == 2


@pytest.mark.parametrize("name", ["working.npz", "diagnostics.partial.npz", "series.npz", "diagnostics.npz",
                                  "run.json"])
def test_stray_files_without_state_refused(D, tmp_path, name):
    (tmp_path / "out").mkdir()
    (tmp_path / "out" / name).write_bytes(b"")
    box = Box()
    assert run(D, tmp_path, deps(D, box)) == 2
    assert not box.calls


BAD = {
    "extra row": lambda d: {k: np.concatenate([v, v[:1]]) for k, v in d.items()},
    "missing row": lambda d: {k: v[1:] for k, v in d.items()},
    "nan": lambda d: dict(d, power=np.full_like(d["power"], np.nan)),
    "complex inf": lambda d: dict(d, amp=d["amp"] * np.inf),
    "bool": lambda d: dict(d, power=d["power"] > 0),
    "object": lambda d: dict(d, power=d["power"].astype(object)),
    "list": lambda d: dict(d, power=list(d["power"])),
    "scalar": lambda d: dict(d, power=np.float64(1.0)),
    "reserved key": lambda d: dict(d, step=d["power"]),
    "empty": lambda d: {},
    "not a dict": lambda d: list(d.values()),
}


@pytest.mark.parametrize("bad", sorted(BAD))
def test_bad_diagnostics_fail(D, tmp_path, bad):
    assert run(D, tmp_path, deps(D, Box(), mutate=BAD[bad])) == 4
    out = tmp_path / "out"
    assert not any((out / f).exists() for f in ("series.npz", "diagnostics.npz", "run.json"))
    assert not state(out).get("complete")


@pytest.mark.parametrize("bad", sorted(BAD))
def test_bad_diagnostics_at_pause_leave_no_resumable_state(D, tmp_path, bad):
    pause = Pause()
    d = deps(D, Box(on_batch=lambda s: setattr(pause, "on", True)), pause, mutate=BAD[bad])
    assert run(D, tmp_path, d) == 4
    out = tmp_path / "out"
    assert not (out / "diagnostics.partial.npz").exists() and "paused_sha256" not in state(out)
    assert run(D, tmp_path, deps(D, Box())) == 2                         # snapshot is unverified: refused


@pytest.mark.parametrize("change", ["key", "shape", "dtype"])
def test_diagnostics_must_match_prefix_on_resume(D, tmp_path, change):
    out = _paused(D, tmp_path)
    mutate = {"key": lambda d: {"amp": d["amp"], "other": d["power"]},
              "shape": lambda d: dict(d, amp=d["amp"][:, :2]),
              "dtype": lambda d: dict(d, power=d["power"].astype(np.float32))}[change]
    assert run(D, tmp_path, deps(D, Box(), mutate=mutate)) == 4
    assert not (out / "diagnostics.npz").exists() and not state(out).get("complete")


def test_resume_pause_with_bad_diagnostics_keeps_refusing(D, tmp_path):
    out = _paused(D, tmp_path)
    pause = Pause()
    d = deps(D, Box(on_batch=lambda s: setattr(pause, "on", True)), pause, mutate=BAD["extra row"])
    assert run(D, tmp_path, d) == 4                                      # new snapshot, old prefix hash
    assert state(out)["paused_sha256"] != D.sha(out / "working.npz")
    assert run(D, tmp_path, deps(D, Box())) == 2


def test_fail_closed(D, tmp_path):
    for argv in (["--seed", "1", "--ions", "256", "--electrons", "256"],
                 ["--seed", "1", "--ions", "512", "--electrons", "128"],
                 ["--seed", "3", "--ions", "512", "--electrons", "256"],
                 ["--ions", "512", "--electrons", "256"],
                 ["--seed", "1", "--electrons", "256"]):
        with pytest.raises(SystemExit):
            D.main(argv + ["--out-dir", str(tmp_path / "x")], deps=deps(D, Box()))
    assert run(D, tmp_path / "a", deps(D, Box(), cfg=Cfg(diag_every=1))) == 2
    assert run(D, tmp_path / "b", deps(D, Box(), cfg=Cfg(n_ion=64 * 16, n_ele=64 * 16))) == 2
    assert run(D, tmp_path / "b2", deps(D, Box(), cfg=Cfg(n_ion=256 * 16))) == 2
    assert run(D, tmp_path / "c", deps(D, Box(device="cpu"))) == 4
    assert run(D, tmp_path / "d", deps(D, Box(drop=True))) == 4
    assert not (tmp_path / "d" / "out" / "series.npz").exists()
    assert not (tmp_path / "d" / "out" / "diagnostics.npz").exists()


def test_check_diagnostics_accepts_real_and_complex(D):
    d = {"i": np.arange(3), "f": np.ones((3, 2)), "c": np.ones(3, dtype=np.complex64)}
    assert D.check_diagnostics(d, 3, "x") is d
    with pytest.raises(D.Invalid):
        D.check_diagnostics(d, 4, "x", D.Invalid)


def test_progress_keeps_original_unit_start(D, tmp_path, monkeypatch):
    from opentrap.runctl import RunReporter
    starts = []
    original = RunReporter.unit_started

    def record(self, phase, key):
        starts.append(key)
        original(self, phase, key)

    monkeypatch.setattr(RunReporter, "unit_started", record)
    assert run(D, tmp_path, deps(D, Box(per_batch=2))) == 0
    assert starts == [f"step#{j:03d}" for j in range(1, 101)]
