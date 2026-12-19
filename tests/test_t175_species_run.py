"""T-175 species-run driver: outputs, isolation, pause/resume with the start reapplied, refusals and corruption
(mock GPU box and mock SpeciesStart, temporary OPENTRAP_HOME; no real run, no Warp)."""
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


@pytest.fixture
def D(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    return importlib.import_module("t175_species_run")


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

    def __init__(self, per_batch=20, on_batch=None, device="cuda:0", drop=False):
        self.k, self.on_batch, self.device, self.drop, self.calls = per_batch, on_batch, device, drop, []

    def __call__(self, cfg, *, progress, progress_every_s, snapshot, prepare_markers, check_initial):
        markers = {"ions": "t0", "ele": "t0"}
        prepare_markers(markers)
        check_initial(markers)
        self.calls.append((cfg.n_ion, cfg.n_ele, markers["ele"]))
        snap, n = Path(snapshot), cfg.n_steps

        def rec(s):
            for i, key in enumerate(KEYS):
                hist[key].append(s * cfg.dt if key == "t" else math.sin(1e-3 * s + i) + 2.0)
            hist["kys"].append(np.full(N_KY, 1.0 + 1e-6 * s, dtype=np.float32))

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


class Start:
    def __init__(self, cfg, out_dir, pause_wanted, ions_sha="a" * 64):
        self.cfg, self.dir, self.pause_wanted, self.ions_sha = cfg, out_dir, pause_wanted, ions_sha
        self.prepared = self.verified = self.index = 0
        self.record = None

    def prepare(self, markers):
        self.prepared += 1
        markers["ele"] = "swapped"              # the real start replaces the immutable electron arrays

    def verify(self, box):
        assert box["ele"] == "swapped"
        self.verified += 1
        cells = self.cfg.nx * self.cfg.ny
        self.record = dict(passed=True, ion_ppc=self.cfg.n_ion // cells, electron_ppc=self.cfg.n_ele // cells,
                           seed=self.cfg.rng_seed, device="cuda:0", ions_sha256=self.ions_sha, electrons_sha256="b" * 64,
                           call_index=self.index)


class Pause:
    def __init__(self):
        self.on = False

    def requested(self):
        return self.on

    def which(self):
        return "PAUSE" if self.on else None


def deps(box, pause=None, starts=None, **start_kw):
    def factory(cfg, out_dir, pause_wanted):
        s = Start(cfg, out_dir, pause_wanted, **start_kw)
        if starts is not None:
            s.index = len(starts)
            starts.append(s)
        return s
    return dict(cfg=Cfg(), run_box=box, species_start=factory, pause=pause or Pause(),
                lower_priority=lambda level: None, sources={"t175_species_run.py": "abc"})


def run(D, tmp_path, d, ions=256, electrons=128):
    return D.main(["--ions", str(ions), "--electrons", str(electrons), "--out-dir", str(tmp_path / "out")], deps=d)


@pytest.mark.parametrize("ions,electrons", [(256, 128), (128, 256)])
def test_second_draw_isolated(D, tmp_path, monkeypatch, ions, electrons):
    monkeypatch.setattr(D, "ROOT", tmp_path)
    argv = ["--ions", str(ions), "--electrons", str(electrons), "--seed", "2"]
    d = deps(Box())
    assert D.main(argv, deps=d) == 2
    assert not d["run_box"].calls
    d["cfg"] = Cfg(rng_seed=2)
    assert D.main(argv, deps=d) == 0
    out = tmp_path / "logs" / "t182" / f"i{ions}_e{electrons}"
    record = json.loads((out / "run.json").read_text())
    assert record["test"] == "T-182"
    assert record["config"]["rng_seed"] == record["matched_start"]["seed"] == 2
    assert not (tmp_path / "logs" / "t175").exists()
    assert D.main(argv[:-2] + ["--out-dir", str(out)], deps=deps(Box())) == 2


def test_seed2_donor_capture(D, monkeypatch):
    import t167_start_audit as audit
    import t172_dense_run as dense
    base = dict(cfg=Cfg(), config_check={"kref": (1., 2.)})
    monkeypatch.setattr(audit, "load_kref", lambda rows, key: (1., 2.))
    donors = {"S2|d0.2|m128|fixed2": Cfg(rng_seed=2),
              "S2|d0.2|m256|fixed2": Cfg(rng_seed=2, n_ion=4096, n_ele=4096)}
    monkeypatch.setattr(dense, "capture_unit", lambda lab, audit, key, kref:
                        (donors[key], dict(matched_start=True, switches={"rng_seed": 2})))
    cfg, check = D.donor_config(None, base, 2)
    assert cfg == Cfg(rng_seed=2) and check["identical"] and check["normalised_counts"]
    donors[check["compared"]] = dataclasses.replace(donors[check["compared"]], dt_lh=0.1)
    with pytest.raises(D.Invalid):
        D.donor_config(None, base, 2)


@pytest.mark.parametrize("ions,electrons", [(256, 128), (128, 256)])
def test_complete_run_outputs_and_isolation(D, tmp_path, ions, electrons):
    box, starts = Box(), []
    assert run(D, tmp_path, deps(box, starts=starts), ions, electrons) == 0
    out, dt = tmp_path / "out", Cfg().dt
    info = json.loads((out / "run.json").read_text())
    assert info["complete"] and info["n_steps"] == 87000 and info["dt"] == dt and info["diag_every"] == 87
    assert (info["ion_ppc"], info["electron_ppc"]) == (ions, electrons)
    assert (info["config"]["n_ion"], info["config"]["n_ele"]) == (ions * 16, electrons * 16)
    assert info["config"]["t_end"] == 87000 * dt and info["config"]["diag_every"] == 87
    assert box.calls == [(ions * 16, electrons * 16, "swapped")]
    assert starts[0].prepared == starts[0].verified == 1 and starts[0].dir == out / "start"
    assert info["matched_start"]["passed"] and info["matched_start"]["ion_ppc"] == ions
    with np.load(out / "series.npz") as z:
        assert set(z.files) == set(KEYS) | {"step", "kys", "ky"}
        steps = np.arange(0, 87001, 87)
        np.testing.assert_array_equal(z["step"], steps)
        np.testing.assert_array_equal(z["t"], steps * dt)
        assert z["kys"].shape == (1001, N_KY) and z["ky"].shape == (N_KY,)
    assert info["series_sha256"] == D.sha(out / "series.npz")
    assert not (out / "working.npz").exists()
    assert sorted(p.name for p in tmp_path.iterdir()) == ["home", "out"]
    status, = (tmp_path / "home" / "runs").glob("*/status.json")
    final = json.loads(status.read_text(encoding="utf8"))
    assert final["state"] == "finished" and final["units_done"] == final["units_total"] == 100
    assert run(D, tmp_path, deps(Box()), ions, electrons) == 0          # rerun is a no-op


def test_pause_resume_reapplies_start_and_keeps_first_record(D, tmp_path):
    ref = tmp_path / "ref"
    ref.mkdir()
    assert run(D, ref, deps(Box())) == 0
    pause, starts = Pause(), []
    box = Box(on_batch=lambda s: setattr(pause, "on", s >= 3 * 20 * 87))
    assert run(D, tmp_path, deps(box, pause, starts)) == 3
    out = tmp_path / "out"
    first = json.loads((out / "state.json").read_text())["matched_start"]
    assert (out / "working.npz").exists() and first["call_index"] == 0
    assert run(D, tmp_path, deps(Box(), pause, starts)) == 3           # PAUSE still set: does not start
    assert len(starts) == 1
    pause.on = False
    box2 = Box()
    assert run(D, tmp_path, deps(box2, pause, starts)) == 0
    assert box2.calls == [(4096, 2048, "swapped")]                    # hooks reapplied on the resume
    assert starts[1].prepared == starts[1].verified == 1
    info = json.loads((out / "run.json").read_text())
    assert info["matched_start"] == first and info["calls"] == 2 and info["wall_seconds"] == 3.0
    with np.load(out / "series.npz") as x, np.load(ref / "out" / "series.npz") as y:
        for k in x.files:
            np.testing.assert_array_equal(x[k], y[k])


def _paused(D, tmp_path):
    pause = Pause()
    assert run(D, tmp_path, deps(Box(on_batch=lambda s: setattr(pause, "on", True)), pause)) == 3
    return tmp_path / "out"


def test_resume_refuses_changed_starting_arrays(D, tmp_path):
    out = _paused(D, tmp_path)
    before = D.sha(out / "working.npz")
    assert run(D, tmp_path, deps(Box(), ions_sha="c" * 64)) == 2
    assert D.sha(out / "working.npz") == before and not (out / "series.npz").exists()


def test_resume_refuses_changed_config_sources_or_combo(D, tmp_path):
    _paused(D, tmp_path)
    d = deps(Box())
    d["cfg"] = Cfg(dt_lh=0.19)
    assert run(D, tmp_path, d) == 2
    d = deps(Box())
    d["sources"] = {"t175_species_run.py": "changed"}
    assert run(D, tmp_path, d) == 2
    assert run(D, tmp_path, deps(Box()), 128, 256) == 2


def test_corruption_is_refused(D, tmp_path):
    out = _paused(D, tmp_path)
    with (out / "working.npz").open("ab") as f:
        f.write(b"extra")
    assert run(D, tmp_path, deps(Box())) == 2
    (out / "working.npz").write_bytes(b"not a zip")
    assert run(D, tmp_path, deps(Box())) == 2

    done = tmp_path / "done"
    done.mkdir()
    assert run(D, done, deps(Box())) == 0
    with (done / "out" / "series.npz").open("ab") as f:
        f.write(b"x")
    assert run(D, done, deps(Box())) == 2

    stray = tmp_path / "stray"
    (stray / "out").mkdir(parents=True)
    (stray / "out" / "working.npz").write_bytes(b"")
    assert run(D, stray, deps(Box())) == 2


def test_fail_closed(D, tmp_path):
    with pytest.raises(SystemExit):
        run(D, tmp_path, deps(Box()), 256, 256)
    with pytest.raises(SystemExit):
        D.main(["--ions", "256", "--out-dir", str(tmp_path / "x")], deps=deps(Box()))
    d = deps(Box())
    d["cfg"] = Cfg(diag_every=1)
    assert run(D, tmp_path / "a", d) == 2
    d = deps(Box())
    d["cfg"] = Cfg(n_ion=64 * 16, n_ele=64 * 16)
    assert run(D, tmp_path / "b", d) == 2
    assert run(D, tmp_path / "c", deps(Box(device="cpu"))) == 4
    assert run(D, tmp_path / "d", deps(Box(drop=True))) == 4
    assert not (tmp_path / "d" / "out" / "series.npz").exists()


def test_progress_keeps_original_unit_start(D, tmp_path, monkeypatch):
    from opentrap.runctl import RunReporter
    starts = []
    original = RunReporter.unit_started

    def record(self, phase, key):
        starts.append(key)
        original(self, phase, key)

    monkeypatch.setattr(RunReporter, "unit_started", record)
    # Five callbacks per tick. A repeated start would replace the timer.
    assert run(D, tmp_path, deps(Box(per_batch=2))) == 0
    assert starts == [f"step#{j:03d}" for j in range(1, 101)]
