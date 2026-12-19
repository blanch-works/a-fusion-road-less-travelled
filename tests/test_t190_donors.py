"""T-190 donors: synthetic checks (temporary OPENTRAP_HOME, fake loader and a fake CPU field call built from the
T-168 FP64 reference; no real marker loads, no production field call, no GPU)."""
import dataclasses
import importlib
import json
from pathlib import Path

import numpy as np
import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
RECIPE = (np.array([1, -2]), np.array([3, 4]), np.array([0.2, 1.3]))


@dataclasses.dataclass(frozen=True)
class Cfg:
    lx: float = 2.0
    ly: float = 2.0
    nx: int = 16
    ny: int = 16
    n_ion: int = 4 * 256
    n_ele: int = 4 * 256
    rng_seed: int = 1
    tau: float = 1.0
    mass_ratio: float = 3670.48
    sigma: float = 0.645
    beta: float = 0.3
    em: bool = True
    stage2: bool = True
    grid_fp32: bool = True


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(SCRIPTS))
    return importlib.import_module("t190_donors")


def make_load(calls):
    def load(c):
        calls.append(c.rng_seed)
        rng = np.random.default_rng(c.rng_seed)
        n = c.n_ion
        ions = np.vstack([rng.uniform(0, c.lx, (2, n)), rng.standard_normal((3, n)), np.zeros((1, n))])
        ele = np.vstack([rng.uniform(0, c.lx, (2, n)), np.zeros((1, n))])
        return {"ions": ions, "ele": ele, "s": rng.standard_normal(n), "radius": np.ones(n),
                "nring": np.full(n, 4, np.int32), "phase": rng.uniform(0, 1, n)}
    return load


def make_fields(mod, phi_scale=1.0, mutate=None, after=None):
    F = mod.T168

    def fields(c, markers):
        nx, ny = c.nx, c.ny
        if mutate:
            mutate(markers)
        w = markers["ions"][4]
        n_hat = F.reference_density(markers["ions"][0], markers["ions"][1], w, c.lx, c.ly, nx, ny)
        mask = F.retained_mask(nx, ny)
        phi, db = F.reference_solve(n_hat, F.solve_params(c), mask)
        ex, ey = F.e_from_phi(phi, c.lx, c.ly, nx, ny)
        z = np.zeros_like(phi)
        arr = {"ni_hat": np.where(mask, n_hat, 0), "ne_hat": z, "pe_hat": z, "phi_hat": phi * phi_scale,
               "db_hat": db, "ex": ex, "ey": ey, "db_real": F.real_field(db, nx, ny)}
        info = {"keep": mask, "n_kept": int(mask.sum()), "n_stripes": 4, "device_weights": w.copy(),
                "electron_sources_max_abs": {"src_e": 0.0, "src_pa": 0.0, "src_pc": 0.0, "src_ps": 0.0}}
        if after:
            after()
        return arr, info
    return fields


class Pause:
    def __init__(self):
        self.flag = False

    def requested(self):
        return self.flag

    def which(self):
        return "test"


def reference(mod, seed, scale):
    _, arrays = mod.run_setting(Cfg(rng_seed=seed), RECIPE, make_load([]), make_fields(mod))
    return {k: v * scale for k, v in arrays.items()}


def deps(mod, calls, scale=1.003, fields=None, pause=None, sources=None):
    return dict(cfgs={s: Cfg(rng_seed=s) for s in mod.SEEDS}, recipe=RECIPE, load=make_load(calls),
                fields=fields or make_fields(mod), refs={s: reference(mod, s, scale) for s in mod.SEEDS},
                ref_info={s: {"npz": f"t169_{s}.npz", "arrays_sha256": "x"} for s in mod.SEEDS},
                config_checks={s: {"identical": True} for s in mod.SEEDS},
                sources=sources or {"t190_donors.py": "a"}, versions={"numpy": np.__version__},
                pause=pause or Pause(), lower_priority=lambda level: None)


def argv(tmp_path):
    return ["--out", str(tmp_path / "findings" / "t190_donors.json"), "--log-dir", str(tmp_path / "logs")]


def test_config_512(mod):
    nc = 96 * 96
    good = Cfg(nx=96, ny=96, n_ion=256 * nc, n_ele=256 * nc, rng_seed=2)
    cfg = mod.config_512(good)
    assert (cfg.n_ion, cfg.n_ele) == (512 * nc, 512 * nc)
    assert dataclasses.replace(cfg, n_ion=good.n_ion, n_ele=good.n_ele) == good
    for bad in (dict(n_ion=128 * nc), dict(n_ele=128 * nc), dict(nx=48), dict(rng_seed=3), dict(em=False),
                dict(stage2=False), dict(grid_fp32=False)):
        with pytest.raises(ValueError):
            mod.config_512(dataclasses.replace(good, **bad))


def test_run_setting_hashes_and_single_load(mod):
    calls = []
    cfg = Cfg(rng_seed=2)
    rec, arrays = mod.run_setting(cfg, RECIPE, make_load(calls), make_fields(mod))
    assert calls == [2]
    fresh = make_load([])(cfg)
    assert rec["fingerprint_non_weight"] == mod.T167.fingerprint(fresh)
    assert rec["electrons_sha256"] == mod.T175.electron_sha(fresh)
    w = mod.T167.prescribed_weights(fresh["ions"][0], fresh["ions"][1], cfg.lx, cfg.ly, RECIPE, mod.T167.AMP)
    assert rec["weights_sha256"] == mod.T168.sha(w) == rec["sha256"]["ion_weights"]
    fresh["ions"][4] = w
    assert rec["ions_sha256"] == mod.T168.sha(fresh["ions"])
    fresh["phase"][0] += 1                     # rings are part of the electron hash
    assert mod.T175.electron_sha(fresh) != rec["electrons_sha256"]
    assert "fingerprint_matches_t167" not in rec and rec["ppc"] == 512
    assert set(arrays) == {"phi_hat", "db_hat", "ex", "ey"}


@pytest.mark.parametrize("scale, fields_kw, load_patch, failed", [
    (1.003, {}, None, []),
    (1.02, {}, None, ["matched_phi_vs_m256_lt_1pct", "matched_db_vs_m256_lt_1pct", "matched_e_vs_m256_lt_1pct"]),
    (1.003, {"phi_scale": 1 + 1e-4}, None, ["phi_rel_l2_lt_1e-5"]),
    (1.003, {"mutate": lambda m: m["phase"].__setitem__(0, 9.0)}, None, ["non_weight_state_identical"]),
    (1.003, {}, "ele_weight", ["electron_sources_zero"]),
])
def test_score_setting_gates(mod, scale, fields_kw, load_patch, failed):
    load = make_load([])
    if load_patch == "ele_weight":
        base = load

        def load(c):
            m = base(c)
            m["ele"][2, 0] = 1e-9
            return m
    rec, arrays = mod.run_setting(Cfg(), RECIPE, load, make_fields(mod, **fields_kw))
    out = mod.score_setting(rec, arrays, reference(mod, 1, scale))
    assert [k for k, v in out["flags"].items() if not v] == failed
    assert out["passed"] is (not failed)
    assert set(out["matched_vs_t169_m256"]) == {"phi", "db", "e"}


def test_main_writes_readable_fields_and_resumes(mod, tmp_path):
    calls = []
    d = deps(mod, calls)
    assert mod.main(argv(tmp_path), deps=d) == 0
    res = json.loads((tmp_path / "findings" / "t190_donors.json").read_text())
    assert res["all_passed"] and set(res["settings"]) == {"seed1|m512", "seed2|m512"}
    for s in mod.SEEDS:
        rec = res["settings"][f"seed{s}|m512"]
        assert rec["passed"] and rec["rng_seed"] == s
        for k in ("fingerprint_non_weight", "weights_sha256", "electrons_sha256", "ions_sha256", "arrays_sha256"):
            assert len(rec[k]) == 64
        path = tmp_path / "logs" / "t190" / f"seed{s}_m512.npz"
        assert Path(rec["npz"]).resolve() == path.resolve()
        got = mod.T169.read_fields(path, rec["arrays_sha256"])
        _, want = mod.run_setting(Cfg(rng_seed=s), RECIPE, make_load([]), make_fields(mod))
        for k in want:
            np.testing.assert_array_equal(got[k], want[k])
    assert calls == [1, 2]
    assert mod.main(argv(tmp_path), deps=dict(d, refs=None)) == 0     # all restored: no load, no comparison
    assert calls == [1, 2]
    assert mod.main(argv(tmp_path), deps=deps(mod, calls, sources={"t190_donors.py": "b"})) == 2


def test_main_pause_before_and_between_settings(mod, tmp_path):
    calls, pause = [], Pause()
    pause.flag = True
    assert mod.main(argv(tmp_path), deps=deps(mod, calls, pause=pause)) == 3
    assert calls == [] and not (tmp_path / "logs").exists()
    pause.flag = False

    def stop():
        pause.flag = True
    assert mod.main(argv(tmp_path), deps=deps(mod, calls, pause=pause, fields=make_fields(mod, after=stop))) == 3
    assert calls == [1] and (tmp_path / "logs" / "t190" / "seed1_m512.npz").exists()
    assert not (tmp_path / "findings" / "t190_donors.json").exists()
    pause.flag = False
    assert mod.main(argv(tmp_path), deps=deps(mod, calls, pause=pause)) == 0
    assert calls == [1, 2]


def test_main_failed_gate_and_tampered_npz(mod, tmp_path):
    calls = []
    assert mod.main(argv(tmp_path), deps=deps(mod, calls, scale=1.05)) == 5
    res = json.loads((tmp_path / "findings" / "t190_donors.json").read_text())
    assert not res["all_passed"] and not any(r["passed"] for r in res["settings"].values())
    (tmp_path / "logs" / "t190" / "seed2_m512.npz").write_bytes(b"x")
    assert mod.main(argv(tmp_path), deps=deps(mod, calls, scale=1.05)) == 4
