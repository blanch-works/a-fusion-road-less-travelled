"""T-173 branch replay driver: input checks, restore, per-run checkpoints, pause/resume, refusals and scoring
(mock GPU runs and a small real Warp CPU replay in a temporary OPENTRAP_HOME and root)."""
import dataclasses
import hashlib
import importlib
import json
import math
from pathlib import Path

import numpy as np
import pytest

SPLIT = 2 * 87


@pytest.fixture
def T(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    return importlib.import_module("t173_branch_work")


@dataclasses.dataclass(frozen=True)
class Cfg:
    d: float = 0.2
    beta: float = 0.3
    lx: float = 1.0
    ly: float = 1.0
    nx: int = 4
    ny: int = 4
    n_ion: int = 64
    n_ele: int = 48
    dt_lh: float = 0.2
    mass_ratio: float = 3670.48
    t_end: float = 500.0
    diag_every: int = 87
    rng_seed: int = 1

    @property
    def dt(self):
        return self.dt_lh / math.sqrt(self.mass_ratio)

    @property
    def n_steps(self):
        return int(math.ceil(self.t_end / self.dt - 1e-9))

    @property
    def kappa_b(self):
        return self.beta / 2

    def to_dict(self):
        return dataclasses.asdict(self)


class Arr:
    def __init__(self, a):
        self.a = np.array(a, copy=True)

    def numpy(self):
        return self.a.copy()


def fingerprint(m):
    h = hashlib.sha256()
    for k in ("s", "radius", "nring", "phase"):
        h.update(np.ascontiguousarray(m[k]).tobytes())
    return h.hexdigest()


class Box:
    def __init__(self, B, cfg, dev, markers):
        self.B, self.cfg, self.dev = B, cfg, dev
        self.em = self.f32 = self.stage2 = True
        for k in ("s", "radius", "nring", "phase"):
            setattr(self, k, Arr(markers[k]))
        self.ions0 = self.ionss = Arr(markers["ions"])
        self.ele0 = self.eles = Arr(markers["ele"])
        self.n = 0
        self.start = None

    def set_state(self, ions, ele):
        self.ions0, self.ionss = Arr(ions), Arr(ions + self.B.restore_error)
        self.ele0, self.eles = Arr(ele), Arr(ele)
        self.start = (ions.copy(), ele.copy())

    def step(self):
        self.B.steps += 1
        self.n += 1
        h = self.cfg.dt
        u, e = self.ions0.a, self.ele0.a
        u[0] = (u[0] + 0.3 * h * u[2]) % self.cfg.lx
        u[4] += h * 0.05 * np.sin(2 * np.pi * u[0]) * u[4] + h * 1e-3 * np.cos(self.n * h * 40)
        e[2] += h * 0.02 * np.cos(2 * np.pi * e[0]) + h * 1e-3 * np.sin(self.n * h * 30)
        self.ionss.a = u.copy()

    @property
    def c(self):
        return 0.01 * np.cos(40 * self.n * self.cfg.dt)

    @property
    def ex(self):
        return Arr(np.full((self.cfg.ny, self.cfg.nx), 0.5 * self.c))

    @property
    def ey(self):
        return Arr(np.full((self.cfg.ny, self.cfg.nx), self.c))

    def diagnose(self):
        u, e = self.ions0.a, self.ele0.a
        sums = np.zeros(14)
        sums[2] = np.sum(u[4] * self.c) + self.cfg.n_ion * self.B.gi_bias
        sums[8] = np.sum(e[2]) * 0.1
        sums[9] = np.sum(e[2]) * 0.05
        return sums, None, None


class FakeB:
    __file__ = "lhd_box2d.py"

    def __init__(self, device="cuda:0", restore_error=0.0, gi_bias=0.0):
        self.device, self.restore_error, self.gi_bias = device, restore_error, gi_bias
        self.steps, self.boxes = 0, []

    def _ensure_warp_init(self):
        pass

    def default_device(self):
        return self.device

    def load_markers(self, cfg):
        rng = np.random.default_rng(5)
        n, m = cfg.n_ion, cfg.n_ele
        ions = np.stack([rng.uniform(0, cfg.lx, n), rng.uniform(0, cfg.ly, n), rng.normal(size=n),
                         rng.normal(size=n), np.zeros(n), rng.normal(size=n)])
        ele = np.stack([rng.uniform(0, cfg.lx, m), rng.uniform(0, cfg.ly, m), np.zeros(m)])
        s = rng.exponential(size=m)
        return dict(ions=ions, ele=ele, s=s, radius=np.sqrt(2 * s) * 0.01,
                    nring=rng.integers(4, 9, m).astype(np.int32), phase=rng.uniform(0, 6.28, m))

    def _Device(self, cfg, dev, markers):
        box = Box(self, cfg, dev, markers)
        self.boxes.append(box)
        return box


class Pause:
    def __init__(self, when=lambda: False):
        self.when = when

    def requested(self):
        return bool(self.when())

    def which(self):
        return "PAUSE"


def branch_state(cfg):
    m = FakeB().load_markers(cfg)
    ions, ele = m["ions"], m["ele"]
    ions[0] = (ions[0] + 0.1) % cfg.lx
    ions[4] = 0.01 * np.sin(2 * np.pi * ions[0])
    ele[2] = 0.005 * np.cos(2 * np.pi * ele[0])
    return ions, ele


def make_root(T, tmp_path, name="root", step=SPLIT, ions=None, ele=None, meta_edit=None):
    root = tmp_path / name
    d = root / "logs" / "t172"
    d.mkdir(parents=True)
    cfg = Cfg()
    bi, be = branch_state(cfg)
    ions = bi if ions is None else ions
    ele = be if ele is None else ele
    np.savez(d / "branch.npz", ions=ions, ele=ele, step=step, hist=np.array({"gi": [1.0]}, dtype=object))
    steps = np.r_[np.arange(0, SPLIT + 1, 87), np.arange(SPLIT + 1, SPLIT + 500)].astype(np.int64)
    rng = np.random.default_rng(9)
    z = {k: rng.normal(scale=1e-3, size=len(steps)) for k in ("gi", "ge", "qe")}
    meta = {"complete": True, "split_step": SPLIT, "branch_sha256": T.driver.sha(d / "branch.npz"),
            "series_sha256": "s" * 64, "sources": {"lhd_box2d.py": "L"}, "config": {**cfg.to_dict(), "t_end": 9e9}}
    if meta_edit:
        meta_edit(meta)
    return root, (meta, steps, z)


def deps(loaded, B=None, pause=None, **kw):
    B = B or FakeB()
    d = dict(cfg=Cfg(), sources={"lhd_box2d.py": "L", "t172_dense_run.py": "D"}, B=B, fingerprint=fingerprint,
             expected_fp=fingerprint(FakeB().load_markers(Cfg())), pause=pause or Pause(),
             lower_priority=lambda level: None, load_t172=lambda root: loaded)
    from t171_work_cadence import sample
    d["sample"] = sample
    d.update(kw)
    return d


def run(T, root, d):
    return T.main(["--root", str(root)], deps=d)


def result(root):
    return json.loads((root / "findings" / "t173_branch_work.json").read_text(encoding="utf-8"))


def test_full_run_checkpoints_compares_and_scores(T, tmp_path):
    root, loaded = make_root(T, tmp_path)
    B = FakeB()
    assert run(T, root, deps(loaded, B)) == 0
    assert B.steps == 348 + 696
    assert [b.n for b in B.boxes] == [348, 696]
    # both refinements started from the identical branch state, restored without pickle
    for b in B.boxes:
        np.testing.assert_array_equal(b.start[0], B.boxes[0].start[0])
        np.testing.assert_array_equal(b.start[1], B.boxes[0].start[1])
    out = result(root)
    assert out["restore"]["1"] == out["restore"]["2"]
    assert set(out["runs"]["r1"]["balances"]) == {"1", "3", "29", "87"}
    assert set(out["runs"]["r2"]["balances"]) == {"1", "2", "6", "58", "174"}
    state = json.loads((root / "logs" / "t173" / "state.json").read_text())
    assert state["complete"] and state["header"]["split_step"] == SPLIT
    assert state["header"]["branch_sha256"] == loaded[0]["branch_sha256"]
    assert state["header"]["series_sha256"] == "s" * 64 and "t173_branch_work.py" in state["header"]["sources"]
    # raw per-step file reproduces the T-171 budgets, signs included
    from t171_work_cadence import budget
    for r, n in ((1, 348), (2, 696)):
        e = state["runs"][str(r)]
        with np.load(root / "logs" / "t173" / e["npz"], allow_pickle=False) as z:
            assert z["h_i"].shape == (n + 1,) and int(z["split_step"]) == SPLIT
            dt = float(z["dt"])
            assert dt == pytest.approx(0.2 / r / math.sqrt(3670.48), rel=1e-15)
            for s, b in out["runs"][f"r{r}"]["balances"].items():
                assert b["ion"] == budget(z["h_i"], z["rate_i"], dt, int(s))
                assert b["electron"] == budget(z["h_e"], z["rate_e"], dt, int(s))
            assert out["runs"][f"r{r}"]["weight_ranges"]["ion"] == [z["wi_min"].min(), z["wi_max"].max()]
    # comparison with the saved T-172 samples, from the split step on
    meta, steps, zs = loaded
    i0 = int(np.searchsorted(steps, SPLIT))
    with np.load(root / "logs" / "t173" / "run_r1.npz") as z:
        gi = z["gi"] - z["gi_mismatch"]
        assert out["first_sample_vs_t172"]["r1"]["gi"]["abs_diff"] == pytest.approx(abs(gi[0] - zs["gi"][i0]))
        d = z["qe"] - zs["qe"][i0:i0 + 349]
        assert out["baseline_drift_vs_t172"]["qe"]["end"] == pytest.approx(d[-1])
        assert out["baseline_drift_vs_t172"]["qe"]["at_save_boundaries"] == pytest.approx(d[::87].tolist())
        assert out["baseline_drift_vs_t172"]["qe"]["max_abs"] == pytest.approx(np.max(abs(d)))
    p = out["predictions"]
    errs = p["dense_below_one_percent"]["errors"]
    assert p["dense_below_one_percent"]["verdict"] == ("HIT" if all(
        v < 0.01 for e in errs.values() for v in e.values()) else "MISS")
    assert p["fine_sparse_ion_above_five_percent"]["stride"] == 174
    assert p["fine_sparse_ion_above_five_percent"]["error"] == out["runs"]["r2"]["balances"]["174"]["ion"]["error"]
    # a rerun does no GPU work and rewrites the same result
    B2 = FakeB()
    assert run(T, root, deps(loaded, B2)) == 0 and B2.steps == 0 and result(root) == out


def test_pause_mid_run_resumes_only_the_unfinished_run(T, tmp_path):
    ref_root, ref_loaded = make_root(T, tmp_path, "ref")
    assert run(T, ref_root, deps(ref_loaded)) == 0
    root, loaded = make_root(T, tmp_path)
    B = FakeB()
    assert run(T, root, deps(loaded, B, pause=Pause(lambda: B.steps >= 348 + 10))) == 3
    state = json.loads((root / "logs" / "t173" / "state.json").read_text())
    assert list(state["runs"]) == ["1"] and not state["complete"]
    assert not (root / "logs" / "t173" / "run_r2.npz").exists()
    assert not (root / "findings" / "t173_branch_work.json").exists()
    r1 = state["runs"]["1"]["sha256"]
    B2 = FakeB()
    assert run(T, root, deps(loaded, B2)) == 0
    assert B2.steps == 696
    assert T.driver.sha(root / "logs" / "t173" / "run_r1.npz") == r1
    assert result(root) == result(ref_root)


def test_pause_before_start_writes_no_run(T, tmp_path):
    root, loaded = make_root(T, tmp_path)
    B = FakeB()
    assert run(T, root, deps(loaded, B, pause=Pause(lambda: True))) == 3
    assert B.steps == 0 and not list((root / "logs" / "t173").glob("run_r*.npz"))


@pytest.mark.parametrize("edit", [
    lambda m: m.update(branch_sha256="0" * 64),
    lambda m: m.update(sources={"lhd_box2d.py": "other"}),
    lambda m: m["config"].update(d=0.3),
    lambda m: m["config"].pop("nx"),
])
def test_t172_record_refusals(T, tmp_path, edit):
    root, loaded = make_root(T, tmp_path, meta_edit=edit)
    B = FakeB()
    assert run(T, root, deps(loaded, B)) == 2
    assert B.steps == 0 and not (root / "findings").exists()


def test_branch_state_refusals(T, tmp_path):
    root, loaded = make_root(T, tmp_path, "step", step=SPLIT + 87)
    assert run(T, root, deps(loaded)) == 2
    ions, ele = branch_state(Cfg())
    ions[1, 3] = np.nan
    root, loaded = make_root(T, tmp_path, "nan", ions=ions)
    assert run(T, root, deps(loaded)) == 2
    root, loaded = make_root(T, tmp_path, "shape", ele=ele[:2])
    assert run(T, root, deps(loaded)) == 2
    root, loaded = make_root(T, tmp_path, "short")
    meta, steps, z = loaded
    assert run(T, root, deps((meta, steps[:-200], {k: v[:-200] for k, v in z.items()}))) == 2


def test_unfinished_t172_is_refused(T, tmp_path):
    root, _ = make_root(T, tmp_path)

    def load(r):
        raise T.t172.Invalid("run not complete")

    assert run(T, root, deps(None, load_t172=load)) == 2


def test_fingerprint_device_and_restore_checks(T, tmp_path):
    root, loaded = make_root(T, tmp_path, "fp")
    assert run(T, root, deps(loaded, expected_fp="x")) == 2
    root, loaded = make_root(T, tmp_path, "cpu")
    B = FakeB(device="cpu")
    assert run(T, root, deps(loaded, B)) == 2 and B.steps == 0
    root, loaded = make_root(T, tmp_path, "restore")
    B = FakeB(restore_error=1e-6)
    assert run(T, root, deps(loaded, B)) == 4 and B.steps == 0


def test_gi_mismatch_fails_after_checkpointing_the_raw_run(T, tmp_path):
    root, loaded = make_root(T, tmp_path)
    B = FakeB(gi_bias=1e-9)
    assert run(T, root, deps(loaded, B)) == 4
    assert B.steps == 348 and (root / "logs" / "t173" / "run_r1.npz").exists()
    assert not (root / "findings").exists()
    B2 = FakeB()
    assert run(T, root, deps(loaded, B2)) == 4 and B2.steps == 0       # the recorded run still fails


def test_resume_refusals(T, tmp_path):
    root, loaded = make_root(T, tmp_path)
    B = FakeB()
    assert run(T, root, deps(loaded, B, pause=Pause(lambda: B.steps >= 400))) == 3
    meta, steps, z = loaded
    other = (dict(meta, series_sha256="t" * 64), steps, z)
    assert run(T, root, deps(other)) == 2                                # header differs
    p = root / "logs" / "t173" / "run_r1.npz"
    p.write_bytes(p.read_bytes() + b"x")
    assert run(T, root, deps(loaded)) == 2                               # altered checkpoint
    (root / "logs" / "t173" / "state.json").unlink()
    assert run(T, root, deps(loaded)) == 2                               # stray run file without state


def test_real_cpu_branch_replay(T, tmp_path):
    """Compare step-by-step replay from a real split with an uninterrupted production code path."""
    from opentrap import lhd_box2d as B
    dt = .2 / np.sqrt(B.MASS_RATIO_D)
    cfg = B.BoxConfig(d=.2, lx=.5, ly=.5, nx=16, ny=16, n_ion=512, n_ele=512,
                      tau=1., beta=.3, sigma=.645, em=True, ion_grad_b=True, grid_fp32=True,
                      t_end=(87 + T.N_BASE)*dt, dt_lh=.2, diag_every=1,
                      modes=((0, 2),), seed_mode=(0, 2), seed_amp=.002)
    control = B.run_box(cfg, device="cpu")
    snap = tmp_path / "branch.npz"
    part = B.run_box(dataclasses.replace(cfg, diag_every=87), device="cpu", snapshot=snap,
                     progress_every_s=0, host_wait="spin", progress=lambda info: info["step"] >= 87)
    assert not part.complete and part.steps_done == 87
    with np.load(snap, allow_pickle=False) as f:
        ions, ele = f["ions"], f["ele"]
    T.check_state(cfg, ions, ele)
    replay = T.run_config(cfg, 1)
    markers = B.load_markers(replay)
    box = B._Device(replay, "cpu", markers)
    T.restore_arrays(box, markers, ions, ele)
    data = T.trajectory({"sample": T.t171.sample}, box, T.N_BASE, lambda: False, lambda i: None)
    raw = dict(zip(T.COLUMNS, data.T))
    ref = dict(gi=control.gamma_i[87:], ge=control.gamma_e[87:], qe=control.q_e[87:])
    _, drift = T.compare({1: raw}, ref)
    for k in ref:
        assert drift[k]["max_abs"] < 1e-17
    b = T.summarize(raw, replay, 1)["balances"]["1"]
    # Independently combine the solver fluxes and the sampled work at each endpoint.
    for species, values in (("ion", cfg.d*ref["gi"] + raw["work_i"]),
                            ("electron", cfg.d*(ref["ge"] + cfg.kappa_b*ref["qe"]))):
        expected = dt * (.5*(values[0] + values[-1]) + math.fsum(values[1:-1]))
        assert b[species]["integral"] == pytest.approx(expected, abs=1e-17, rel=0.)
        assert b[species]["error"] < .01


def test_strict_prediction_boundaries(T):
    def pair(dense, sparse):
        return {r: {"balances": {"1": {s: {"error": dense} for s in ("ion", "electron")},
                                  "174": {"ion": {"error": sparse}}}} for r in (1, 2)}
    assert all(p["verdict"] == "MISS" for p in T.score(pair(.01, .05)).values())
    assert all(p["verdict"] == "HIT" for p in T.score(pair(.00999, .05001)).values())


def test_resume_checks_clock_and_restored_arrays_even_with_valid_archive_hash(T, tmp_path):
    root, loaded = make_root(T, tmp_path)
    assert run(T, root, deps(loaded)) == 0
    d = root / "logs/t173"
    state = json.loads((d / "state.json").read_text())
    record = state["runs"]["1"]
    path = d / record["npz"]
    original = record["restore"]["ions_sha256"]
    record["restore"]["ions_sha256"] = "0"*64
    T.driver.write_json(d / "state.json", state)
    assert run(T, root, deps(loaded)) == 2
    record["restore"]["ions_sha256"] = original
    with np.load(path) as f:
        arrays = dict(f)
    arrays["k"][17] = 16
    np.savez(path, **arrays)
    record["sha256"] = T.driver.sha(path)
    T.driver.write_json(d / "state.json", state)
    assert run(T, root, deps(loaded)) == 2
