"""Driver-only tests for scripts/t179_scramble_run.py.  The physics module, solver box, T-172 reader and
RunReporter are replaced by small fakes; OPENTRAP_HOME is a temporary directory."""
from pathlib import Path
from types import ModuleType, SimpleNamespace
import json
import sys

import numpy as np
import pytest

N_ION, N_ELE, L = 5, 7, 4.0


def _fake_physics(path):
    m = ModuleType("t179_scramble")
    m.__file__ = str(path)
    path.write_text("# fake physics module for the driver tests\n", encoding="utf-8")

    def scramble(cfg, ions, ele, draw):
        ions, ele = ions.copy(), ele.copy()
        if draw:
            rng = np.random.Generator(np.random.PCG64([179, draw]))
            for a in (ions, ele):
                a[0] = np.mod(a[0] + rng.integers(0, cfg.nx, a.shape[1]) * cfg.lx / cfg.nx, cfg.lx)
                a[1] = np.mod(a[1] + rng.integers(0, cfg.ny, a.shape[1]) * cfg.ly / cfg.ny, cfg.ly)
        return ions, ele

    m.scramble = scramble
    m.spectral = lambda cfg, box: {"ey_low": np.float64(box.raw[0]), "modes": np.arange(3)}
    m.expected_ion_power = lambda cfg, ions: float(np.sum(ions[4] ** 2))
    m.score = lambda records, expected: {"verdicts": {"ey_low_doubles": "HIT", "flux_rms_below_30pct": "MISS"},
                                         "n": len(records), "expected": expected}
    return m


@pytest.fixture
def audit(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    monkeypatch.setitem(sys.modules, "t179_scramble", _fake_physics(tmp_path / "t179_scramble.py"))
    monkeypatch.delitem(sys.modules, "t179_scramble_run", raising=False)
    import t179_scramble_run
    return t179_scramble_run


def _cfg():
    d = dict(d=0.2, nx=96, ny=96, lx=L, ly=L, n_ion=N_ION, n_ele=N_ELE, tau=1.0)
    return SimpleNamespace(**d, to_dict=lambda: dict(d))


def _state():
    rng = np.random.default_rng(3)
    ions = rng.uniform(0, 1, (6, N_ION))
    ions[:2] *= L
    ions[4] *= 0.5
    ele = rng.uniform(0, 1, (3, N_ELE))
    ele[:2] *= L
    ele[2] *= 0.5
    return ions, ele


def _raw(ions, ele):
    a = float(np.sum(np.sin(ions[0]) + np.cos(ions[1])))
    b = float(np.sum(np.sin(ele[0] * ele[1])))
    return np.array([(k + 1) * a + (k - 6.5) * b for k in range(14)])


class _T:
    def __init__(self, a):
        self.a = np.array(a)

    def numpy(self):
        return self.a


class _Box:
    stage2 = em = f32 = True
    dev = "cpu"

    def __init__(self, cfg, dev, markers):
        for k in ("s", "radius", "nring", "phase"):
            setattr(self, k, _T(markers[k]))

    def set_state(self, ions, ele):
        self.ions0 = self.ionss = _T(ions)
        self.ele0 = self.eles = _T(ele)

    def diagnose(self):
        self.raw = _raw(self.ions0.a, self.ele0.a)
        return (self.raw,)


class _Pause:
    def __init__(self, after=None):
        self.after, self.calls = after, 0

    def requested(self):
        self.calls += 1
        return self.after is not None and self.calls > self.after

    def which(self):
        return "test"


class _Reporter:
    log = []

    def __init__(self, **kw):
        self.kw = kw
        _Reporter.log.append(self)
        self.done, self.closed = [], None

    def plan(self, phases):
        self.phases = phases

    def unit_done(self, phase, key, already=False, flush=True):
        self.done.append((key, already))

    def flush(self):
        pass

    def unit_started(self, phase, key):
        pass

    def set_activity(self, text):
        pass

    def control(self):
        return SimpleNamespace(pause=False)

    def close(self, state, message):
        self.closed = state


@pytest.fixture
def world(audit, tmp_path, monkeypatch):
    import opentrap.runctl as runctl
    _Reporter.log = []
    monkeypatch.setattr(runctl, "RunReporter", _Reporter)
    monkeypatch.setattr(runctl, "Phase", lambda name, keys, weights_quality: (name, list(keys)))
    cfg, (ions, ele) = _cfg(), _state()
    meta = {"split_step": audit.SPLIT, "branch_sha256": "b" * 64}
    monkeypatch.setattr(audit.replay, "read_t172", lambda root, deps, base: (meta, ions.copy(), ele.copy(), None))
    root = tmp_path / "root"
    (root / "findings").mkdir(parents=True)
    ref = audit.t178.quantities(cfg, _raw(ions, ele), 0.2)
    t177 = {"step": audit.SPLIT, "branch_sha256": meta["branch_sha256"],
            "cpu_direct": {k: ref[k] for k in audit.t178.CHANNELS}}
    (root / "findings" / "t177_signed_flux.json").write_text(json.dumps(t177), encoding="utf-8")
    markers = {"s": np.arange(4.), "radius": np.ones(4), "nring": np.array([2, 2]), "phase": np.zeros(4)}
    prio = []
    B = SimpleNamespace(load_markers=lambda c: markers, _ensure_warp_init=lambda: None, _Device=_Box)

    def deps(pause=None):
        return dict(cfg=cfg, B=B, sources={"lhd_box2d.py": "s" * 64}, fingerprint=lambda m: "fp", expected_fp="fp",
                    pause=pause or _Pause(), lower_priority=prio.append)
    return SimpleNamespace(root=root, deps=deps, cfg=cfg, ions=ions, ele=ele, prio=prio,
                           state=root / "logs" / "t179" / "state.json", out=root / "findings" / "t179_scramble.json")


def _run(audit, w, pause=None):
    return audit.main(["--root", str(w.root)], deps=w.deps(pause))


def test_draw_state_checks(audit):
    cfg, (ions, ele) = _cfg(), _state()
    si, se = audit.draw_state(cfg, ions, ele, 0)
    assert np.array_equal(si, ions) and np.array_equal(se, ele)
    si, se = audit.draw_state(cfg, ions, ele, 5)
    assert not np.array_equal(si[:2], ions[:2]) and np.array_equal(si[2:], ions[2:])
    phys = audit.physics
    orig = phys.scramble
    try:
        phys.scramble = lambda c, i, e, d: (i + 1e-3, e.copy())
        with pytest.raises(audit.replay.Failed, match="draw 0"):
            audit.draw_state(cfg, ions, ele, 0)

        def mutate(c, i, e, d):
            i[0, 0] += 1e-3
            return i.copy(), e.copy()
        phys.scramble = mutate
        with pytest.raises(audit.replay.Failed, match="modified the original"):
            audit.draw_state(cfg, ions.copy(), ele, 3)

        def velocity(c, i, e, d):
            i = i.copy()
            i[2] += 1.
            return i, e.copy()
        phys.scramble = velocity
        with pytest.raises(audit.replay.Failed, match="rows other than"):
            audit.draw_state(cfg, ions, ele, 3)

        def outside(c, i, e, d):
            i = i.copy()
            i[0, 0] = c.lx
            return i, e.copy()
        phys.scramble = outside
        with pytest.raises(audit.replay.Failed, match="periodic box"):
            audit.draw_state(cfg, ions, ele, 3)

        def fractional(c, i, e, d):
            e = e.copy()
            e[1, 0] = (e[1, 0] + .25 * c.ly / c.ny) % c.ly
            return i.copy(), e
        phys.scramble = fractional
        with pytest.raises(audit.replay.Failed, match="subcell"):
            audit.draw_state(cfg, ions, ele, 3)
    finally:
        phys.scramble = orig


def test_full_run_writes_result(audit, world):
    assert _run(audit, world) == 0
    assert world.prio == ["idle"]
    rep = _Reporter.log[-1]
    assert rep.phases == [("Draws", [str(d) for d in range(17)])] and rep.closed == "finished"
    assert rep.kw["uses_gpu"] is False and rep.kw["workers"] == 1
    res = json.loads(world.out.read_text(encoding="utf-8"))
    assert res["test"] == "T-179" and res["step"] == 39498
    assert sorted(res["records"], key=int) == [str(d) for d in range(17)]
    assert res["score"]["verdicts"] == {"ey_low_doubles": "HIT", "flux_rms_below_30pct": "MISS"}
    assert res["score"]["n"] == 17
    assert res["expected_ion_power"] == pytest.approx(float(np.sum(world.ions[4] ** 2)))
    assert res["config"] == world.cfg.to_dict()
    assert max(res["prerequisite_vs_t177"]["relative"].values()) <= 1e-7
    src = res["header"]["sources"]
    for name in ("lhd_box2d.py", "t179_scramble.py", "t179_scramble_run.py", "t178_mesh_translation.py",
                 "t173_branch_work.py", "t177_signed_flux.py"):
        assert len(src[name]) == 64
    assert res["header"]["t177_sha256"] and res["header"]["branch_sha256"] == "b" * 64
    r0, r5 = res["records"]["0"], res["records"]["5"]
    assert r0["ions_sha256"] == audit.replay.array_sha(world.ions)
    assert r5["ions_sha256"] != r0["ions_sha256"]
    assert isinstance(r0["raw_sums"], list) and r0["spectral"]["modes"] == [0, 1, 2]
    assert all(r["record_sha256"] == audit.record_sha(r) for r in res["records"].values())
    assert not world.out.with_suffix(".json.tmp").exists()


def test_pause_resume_matches_uninterrupted(audit, world):
    assert _run(audit, world, _Pause(after=6)) == 3
    assert _Reporter.log[-1].closed == "paused" and not world.out.exists()
    saved = json.loads(world.state.read_text(encoding="utf-8"))["records"]
    assert 0 < len(saved) < 17
    assert _run(audit, world) == 0
    assert sum(already for _, already in _Reporter.log[-1].done) == len(saved)
    resumed = json.loads(world.out.read_text(encoding="utf-8"))["records"]
    world.out.unlink()
    world.state.unlink()
    assert _run(audit, world) == 0
    assert json.loads(world.out.read_text(encoding="utf-8"))["records"] == resumed


def test_pause_set_before_start(audit, world):
    assert _run(audit, world, _Pause(after=0)) == 3
    assert world.prio == [] and _Reporter.log == [] and not world.out.exists()


def test_refuses_tampered_or_foreign_checkpoint(audit, world):
    assert _run(audit, world, _Pause(after=4)) == 3
    good = world.state.read_text(encoding="utf-8")
    st = json.loads(good)
    st["records"]["1"]["values"]["ge"] *= 1.5
    world.state.write_text(json.dumps(st), encoding="utf-8")
    assert _run(audit, world) == 2
    st = json.loads(good)
    rec = st["records"]["1"]
    rec["ions_sha256"] = "0" * 64
    rec["record_sha256"] = audit.record_sha(rec)
    world.state.write_text(json.dumps(st), encoding="utf-8")
    assert _run(audit, world) == 2
    st = json.loads(good)
    st["header"]["version"] = "other"
    world.state.write_text(json.dumps(st), encoding="utf-8")
    assert _run(audit, world) == 2
    st = json.loads(good)
    st["records"]["17"] = st["records"]["1"]
    world.state.write_text(json.dumps(st), encoding="utf-8")
    assert _run(audit, world) == 2
    world.state.write_text(good, encoding="utf-8")
    assert _run(audit, world) == 0


def test_t177_prerequisite_and_inputs(audit, world):
    p = world.root / "findings" / "t177_signed_flux.json"
    t177 = json.loads(p.read_text(encoding="utf-8"))
    bad = json.loads(json.dumps(t177))
    bad["cpu_direct"]["qe_B"] *= 1 + 2e-7
    p.write_text(json.dumps(bad), encoding="utf-8")
    assert _run(audit, world) == 4
    assert _Reporter.log[-1].closed == "failed" and not world.out.exists()
    world.state.unlink()
    p.write_text(json.dumps(dict(t177, branch_sha256="c" * 64)), encoding="utf-8")
    assert _run(audit, world) == 2
    p.write_text(json.dumps(t177), encoding="utf-8")
    world.cfg.nx = 144
    assert _run(audit, world) == 2
    world.cfg.nx = 96


def test_wrong_cpu_path_and_fingerprint(audit, world, monkeypatch):
    monkeypatch.setattr(_Box, "f32", False)
    assert _run(audit, world) == 2
    monkeypatch.setattr(_Box, "f32", True)
    world.state.unlink()
    d = world.deps()
    d["expected_fp"] = "other"
    assert audit.main(["--root", str(world.root)], deps=d) == 2
    assert not world.out.exists()


def test_bad_score_or_expected_power(audit, world, monkeypatch):
    monkeypatch.setattr(audit.physics, "expected_ion_power", lambda c, i: float("nan"))
    assert _run(audit, world) == 2
    monkeypatch.setattr(audit.physics, "expected_ion_power", lambda c, i: 1.0)
    monkeypatch.setattr(audit.physics, "score", lambda r, e: {"verdicts": {"a": "MAYBE"}})
    assert _run(audit, world) == 4
    assert not world.out.exists()
    monkeypatch.setattr(audit.physics, "score", lambda r, e: {"verdicts": {"a": "INCONCLUSIVE"}})
    assert _run(audit, world) == 0
