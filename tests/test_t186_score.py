"""T-186 scorer: synthetic T-172 original, T-185 arms and the time/mesh refinements; fail-closed (no real data)."""
import hashlib
import importlib
import json
import math
from pathlib import Path

import numpy as np
import pytest

import test_t185_score as f185

NS, DT, P0 = f185.NS, f185.DT, f185.P0
EVERY = {"time": 2, "mesh": 1}
LX = f185.r_config()["lx"]


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    return importlib.import_module("t186_score")


def build(root, scale=None, mutate=None, base_scale=None):
    f185.build(root, {"base": base_scale} if base_scale else None)
    rsha = json.loads((root / "logs/t172/run.json").read_text())["series_sha256"]
    header = dict(branch_sha256="b" * 64, series_sha256=rsha, driver_sha256="c" * 64)
    for i, arm in enumerate(("time", "mesh")):
        e = EVERY[arm]
        step = np.arange(0, NS * e + 1, e, dtype=np.int64)
        one = np.ones(NS + 1)
        z = {k: one * v for k, v in f185.BASEV.items()}
        for k, f in (scale or {}).get(arm, {}).items():
            z[k] = z[k] * f
        z.update(step=step, t=step * (DT / e), W=one * (7 + i))
        cfg = f185.r_config()
        cfg.update(t_end=NS * DT, diag_every=1)
        if arm == "time":
            cfg.update(dt_lh=.1, diag_every=2)
        else:
            cfg.update(nx=192, ny=192, k_cut_abs=2 / 3 * math.pi * 96 / LX)
        start = dict(passed=True, arm=arm, ions_sha256=hashlib.sha256(b"base").hexdigest(),
                     electrons_sha256="f" * 64, ratio=1.0, max_w=.5,
                     fields={"E": 2e-7, "db": 9e-8}, flux={k: 2e-7 for k in f185.FLUX})
        meta = dict(test="T-186", arm=arm, complete=True, dt=DT / e, split_step=f185.SPLIT, n_steps=NS * e,
                    n_samples=NS + 1, diag_every=e, config=cfg, start=start, devices=["cuda:0"], header=dict(header))
        if mutate:
            mutate(arm, meta, z)
        d = root / "logs" / "t186" / arm
        d.mkdir(parents=True, exist_ok=True)
        np.savez(d / "series.npz", **z)
        meta.setdefault("series_sha256", hashlib.sha256((d / "series.npz").read_bytes()).hexdigest())
        (d / "run.json").write_text(json.dumps(meta))


def run(mod, root):
    assert mod.main(["--root", str(root)]) == 0
    dst = root / "findings" / "t186_score.json"
    assert dst.exists() and not dst.with_suffix(".json.tmp").exists()
    return json.loads(dst.read_text())


def test_hits_layout_and_scaling(mod, tmp_path):
    build(tmp_path, {"time": {"qe": 1.04}, "mesh": {"gi": .96, "ge": .96}})
    out = run(mod, tmp_path)
    v = out["verdicts"]
    assert v["control"] == "HIT"
    assert (v["time_qe"], v["time_D"], v["mesh_qe"], v["mesh_D"]) == ("HIT",) * 4
    p = out["windows"]["primary"]
    assert p["n"] == 24360 and out["windows"]["early"]["n"] == 2958
    assert p["responses"]["qe"]["time"] == pytest.approx(.04)
    assert p["responses"]["qe"]["time_vs_original"] == pytest.approx(.04)
    assert p["responses"]["D"]["mesh"] == pytest.approx(-.04)
    assert p["responses"]["qe_minus_ge"]["mesh"] == pytest.approx(.02)        # ge 0.5 -> 0.48 on B.qe = 1
    assert out["arms"]["mesh"]["nx"] == 192 and out["arms"]["time"]["n_steps"] == 2 * NS


@pytest.mark.parametrize("f,verdict", [(1.0499, "HIT"), (1.0501, "MISS"), (.9501, "HIT"), (.9499, "MISS"),
                                       (-1.0, "MISS")])
def test_arm_threshold_strict_and_sign(mod, tmp_path, f, verdict):
    build(tmp_path, {"mesh": {"qe": f}})
    v = run(mod, tmp_path)["verdicts"]
    assert v["mesh_qe"] == verdict and v["mesh_D"] == v["time_qe"] == "HIT"


@pytest.mark.parametrize("f,ctl", [(1.029, "HIT"), (1.031, "MISS"), (-1.0, "INCONCLUSIVE")])
def test_control_gates(mod, tmp_path, f, ctl):
    build(tmp_path, base_scale={"qe": f})
    v = run(mod, tmp_path)["verdicts"]
    assert v["control"] == ctl
    if ctl != "HIT":
        assert {v[k] for k in ("time_qe", "time_D", "mesh_qe", "mesh_D")} == {"INCONCLUSIVE"}


def test_time_arm_sample_timestamps(mod, tmp_path):
    def spike(arm, meta, z):
        if arm == "time":
            z["qe"][P0 - f185.SPLIT - 1] = 1e6            # local step 2*2957, abs 42455: early only
            z["qe"][P0 - f185.SPLIT] = 1 + 24360          # abs 42456: first primary sample
            z["qe"][NS] = -1e6                            # abs 66816: past the window
    build(tmp_path, mutate=spike)
    w = run(mod, tmp_path)["windows"]
    assert w["primary"]["means"]["T"]["qe"] == pytest.approx(2.0, rel=1e-12)
    assert w["early"]["means"]["T"]["qe"] == pytest.approx(1 + (1e6 - 1) / 2958, rel=1e-12)


def _set(path, value, arms=("mesh",)):
    def m(arm, meta, z):
        if arm in arms:
            *head, last = path
            o = meta
            for k in head:
                o = o[k]
            o[last] = value
    return m


def _z(fn, arms=("time",)):
    def m(arm, meta, z):
        if arm in arms:
            fn(z)
    return m


BAD = {
    "test": _set(("test",), "T-185"),
    "arm": _set(("arm",), "time"),
    "incomplete": _set(("complete",), False),
    "dt_time": _set(("dt",), DT, arms=("time",)),
    "n_steps_time": _set(("n_steps",), NS, arms=("time",)),
    "n_samples": _set(("n_samples",), NS),
    "split": _set(("split_step",), f185.SPLIT + 1),
    "cpu": _set(("devices",), ["cpu"]),
    "hash": _set(("series_sha256",), "0" * 64),
    "branch": _set(("header", "branch_sha256"), "0" * 64, arms=("time", "mesh")),
    "orig_series": _set(("header", "series_sha256"), "0" * 64, arms=("time", "mesh")),
    "no_driver": _set(("header", "driver_sha256"), None, arms=("time", "mesh")),
    "header_diff": _set(("header", "driver_sha256"), "1" * 64),
    "ratio": _set(("start", "ratio"), 1.25),
    "start_arm": _set(("start", "arm"), "time"),
    "not_passed": _set(("start", "passed"), False),
    "ions": _set(("start", "ions_sha256"), "0" * 64),
    "electrons": _set(("start", "electrons_sha256"), "0" * 64, arms=("time",)),
    "field_tol": _set(("start", "fields", "db"), 1e-5),
    "flux_missing": _set(("start", "flux"), {k: 0.0 for k in f185.FLUX[:5]}),
    "max_w": _set(("start", "max_w"), 1.0),
    "mesh_nx": _set(("config", "nx"), 96),
    "wrong_save_stride": _set(("diag_every",), 2),
    "mesh_kcut": _set(("config", "k_cut_abs"), None),
    "mesh_kcut_value": _set(("config", "k_cut_abs"), 2 / 3 * math.pi * 192 / LX),
    "time_dt_lh": _set(("config", "dt_lh"), .2, arms=("time",)),
    "time_diag": _set(("config", "diag_every"), 1, arms=("time",)),
    "time_grid_changed": _set(("config", "nx"), 192, arms=("time",)),
    "config_extra": _set(("config", "new_flag"), True),
    "config_seed": _set(("config", "rng_seed"), 2),
    "step_local_dense": _z(lambda z: z.update(step=np.arange(NS + 1, dtype=np.int64),
                                              t=np.arange(NS + 1) * DT / 2)),
    "step_absolute": _z(lambda z: z.update(step=z["step"] + 2 * f185.SPLIT)),
    "step_int32": _z(lambda z: z.update(step=z["step"].astype(np.int32))),
    "t_grid": _z(lambda z: z.update(t=z["step"] * DT)),
    "nan": _z(lambda z: z["qe"].__setitem__(9, np.nan)),
    "missing": _z(lambda z: z.pop("geb"), arms=("mesh",)),
    "short": _z(lambda z: z.update(ge=z["ge"][:-1])),
    "w2i": _z(lambda z: z["w2i"].__setitem__(0, z["w2i"][0] * (1 + 2e-8)), arms=("mesh",)),
    "w2e": _z(lambda z: z["w2e"].__setitem__(0, z["w2e"][0] * (1 - 2e-8))),
}


def test_reused_t185_archive(mod, tmp_path):
    """The mesh arm pointing at a byte copy of the T-185 base archive (valid as a mesh series) is refused."""
    build(tmp_path)
    src = tmp_path / "logs/t185/base/series.npz"
    (tmp_path / "logs/t186/mesh/series.npz").write_bytes(src.read_bytes())
    jp = tmp_path / "logs/t186/mesh/run.json"
    meta = json.loads(jp.read_text())
    meta["series_sha256"] = hashlib.sha256(src.read_bytes()).hexdigest()
    jp.write_text(json.dumps(meta))
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert not (tmp_path / "findings" / "t186_score.json").exists()


@pytest.mark.parametrize("name", sorted(BAD))
def test_fail_closed(mod, tmp_path, name):
    build(tmp_path, mutate=BAD[name])
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert not (tmp_path / "findings" / "t186_score.json").exists()


@pytest.mark.parametrize("path", ["logs/t186/mesh/series.npz", "logs/t185/minus/run.json",
                                  "logs/t185/twins/series.npz"])
def test_missing_file(mod, tmp_path, path):
    build(tmp_path)
    (tmp_path / path).unlink()
    assert mod.main(["--root", str(tmp_path)]) == 2
