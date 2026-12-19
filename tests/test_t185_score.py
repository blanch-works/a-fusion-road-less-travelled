"""T-185 scorer: synthetic original + four arms; thresholds, exact window boundaries, scaling, fail-closed (no real data)."""
import hashlib
import importlib
import json
import math
from pathlib import Path

import numpy as np
import pytest

SPLIT, NS, END = 39498, 27318, 66816
DT = 0.2 / math.sqrt(3670.48)
P0, P1 = 42456, 66816
BASEV = dict(gi=1.0, ge=0.5, qi=0.8, qe=1.0, geb=0.1, qeb=0.3, w2i=0.01, w2e=0.02, phi=1.0, db_rms=1.0)
RATIO = {"base": 1.0, "twins": 1.25, "plus": 1.25, "minus": 1.25}
FLUX = ("gi", "qi", "ge_E", "qe_E", "ge_B", "qe_B")


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    return importlib.import_module("t185_score")


def r_config():
    side = 20 * math.pi / (.325 * math.sqrt(3670.48))
    n = 128 * 96 ** 2
    return dict(d=.2, tau=1.0, beta=.3, sigma=.645, dt_lh=.2, mass_ratio=3670.48, lx=side, ly=side, eta_i=0.,
                eta_e=0., linear=False, zero_ky0=False, shape_correction=True, modes=None, k_cut_abs=None,
                k_cut_frac=2 / 3, em=True, grid_fp32=True, ion_grad_b=True, nx=96, ny=96, n_ion=n, n_ele=n,
                rng_seed=1, t_end=200.0, diag_every=87)


def write_original(root):
    steps = np.concatenate([np.arange(0, SPLIT + 1, 87), np.arange(SPLIT + 1, END + 1)]).astype(np.int64)
    one = np.ones(len(steps))
    z = {k: one * v for k, v in BASEV.items() if k != "db_rms"}
    z.update(step=steps, t=steps * DT, W=one)
    d = root / "logs" / "t172"
    d.mkdir(parents=True, exist_ok=True)
    np.savez(d / "series.npz", **z)
    sha = hashlib.sha256((d / "series.npz").read_bytes()).hexdigest()
    ms = dict(recipe="T-167", seed=1, ppc=128, passed=True, device="cuda:0",
              cpu_relative=dict(phi=1e-8, db=2e-8, e=3e-8),
              weights_sha256="26ef88a93883cd534a9481ea84e87bac2ba5ad11d7183df51a87599e67ab48d6")
    (d / "run.json").write_text(json.dumps(dict(complete=True, dt=DT, split_step=SPLIT, config=r_config(),
                                                matched_start=ms, series_sha256=sha, branch_sha256="b"*64)))
    f = root / "findings"
    f.mkdir(parents=True, exist_ok=True)
    (f / "t183_ion_projection.json").write_text(json.dumps(
        {"test": "T-183", "step": SPLIT, "branch_sha256": "b" * 64, "archive_sha256": {"direction": "d" * 64}}))
    return sha


def build(root, scale=None, mutate=None):
    """scale: {arm: {key: factor}} applied to the whole arm series; mutate(arm, meta, z) before writing."""
    rsha = write_original(root)
    header = dict(branch_sha256="b" * 64, series_sha256=rsha, direction_sha256="d" * 64, driver_sha256="e" * 64)
    for i, arm in enumerate(("base", "twins", "plus", "minus")):
        step = np.arange(NS + 1, dtype=np.int64)
        one = np.ones(NS + 1)
        z = {k: one * v for k, v in BASEV.items()}
        z["w2i"] = z["w2i"] * RATIO[arm]
        for k, f in (scale or {}).get(arm, {}).items():
            z[k] = z[k] * f
        z.update(step=step, t=step * DT, W=one * (2 + i))             # W differs, so archives differ
        cfg = r_config()
        cfg.update(t_end=NS * DT, diag_every=1, n_ion=cfg["n_ion"] * (2 if arm == "twins" else 1))
        start = dict(passed=True, arm=arm, ions_sha256=hashlib.sha256(arm.encode()).hexdigest(),
                     electrons_sha256="f" * 64, ratio=RATIO[arm], max_w=.5,
                     fields={"E": 2e-7, "db": 9e-8}, flux={k: 2e-7 for k in FLUX})
        meta = dict(test="T-185", arm=arm, complete=True, dt=DT, split_step=SPLIT, n_steps=NS, n_samples=NS + 1,
                    config=cfg, start=start, devices=["cuda:0"], header=dict(header))
        if mutate:
            mutate(arm, meta, z)
        d = root / "logs" / "t185" / arm
        d.mkdir(parents=True, exist_ok=True)
        np.savez(d / "series.npz", **z)
        meta.setdefault("series_sha256", hashlib.sha256((d / "series.npz").read_bytes()).hexdigest())
        (d / "run.json").write_text(json.dumps(meta))


def run(mod, root):
    assert mod.main(["--root", str(root)]) == 0
    dst = root / "findings" / "t185_score.json"
    assert dst.exists() and not dst.with_suffix(".json.tmp").exists()
    return json.loads(dst.read_text())


def both(f):
    return {"gi": f, "ge": f, "qe": f}


def test_constant_hit_and_layout(mod, tmp_path):
    build(tmp_path, {"plus": both(.94), "minus": both(.94)})
    out = run(mod, tmp_path)
    v = out["verdicts"]
    assert (v["control"], v["even_qe"], v["even_D"]) == ("HIT", "HIT", "HIT")
    p = out["windows"]["primary"]
    assert p["steps"] == [P0, P1] and p["n"] == 24360
    assert out["windows"]["early"]["n"] == 2958 and out["windows"]["half_1"]["n"] == 12180
    assert p["means"]["R"]["D"] == pytest.approx(1.5 / .4)
    assert p["responses"]["qe"]["even"] == pytest.approx(-.06)
    assert p["responses"]["D"]["odd"] == pytest.approx(0, abs=1e-15)
    assert p["responses"]["qe"]["plus_vs_twins"] == pytest.approx(-.06)
    assert v["replication_required"] == {"qe": False, "D": False}
    assert out["arms"]["twins"]["n_ion"] == 2 * out["arms"]["base"]["n_ion"]


@pytest.mark.parametrize("f,verdict", [(.951, "MISS"), (.949, "HIT")])
def test_even_threshold_strict(mod, tmp_path, f, verdict):
    build(tmp_path, {"plus": {"qe": f}, "minus": {"qe": f}})
    v = run(mod, tmp_path)["verdicts"]
    assert v["control"] == "HIT" and v["even_qe"] == verdict and v["even_D"] == "MISS"


@pytest.mark.parametrize("arm,f,ctl", [("base", 1.029, "HIT"), ("base", 1.031, "MISS"), ("twins", .969, "MISS")])
def test_control_gates_responses(mod, tmp_path, arm, f, ctl):
    sc = {"plus": both(.8), "minus": both(.8)}
    sc.setdefault(arm, {}).update({"qe": f})
    build(tmp_path, sc)
    v = run(mod, tmp_path)["verdicts"]
    assert v["control"] == ctl
    assert v["even_D"] == ("HIT" if ctl == "HIT" else "INCONCLUSIVE")


def test_one_sign_needs_replication(mod, tmp_path):
    build(tmp_path, {"plus": {"qe": .88}})
    out = run(mod, tmp_path)
    r = out["windows"]["primary"]["responses"]["qe"]
    assert r["even"] == pytest.approx(-.06) and r["odd"] == pytest.approx(-.06)
    assert r["plus"] == pytest.approx(-.12) and r["minus"] == pytest.approx(0, abs=1e-15)
    assert out["verdicts"]["even_qe"] == "HIT" and out["verdicts"]["replication_required"]["qe"] is True


def test_exact_window_boundaries(mod, tmp_path):
    def spike(arm, meta, z):
        if arm == "plus":
            z["qe"][P0 - SPLIT - 1] = 1e6          # abs 42455: early only
            z["qe"][P0 - SPLIT] = 1 + 24360        # abs 42456: first primary sample
            z["qe"][NS] = -1e6                     # abs 66816: past the primary window
    build(tmp_path, mutate=spike)
    w = run(mod, tmp_path)["windows"]
    assert w["primary"]["means"]["P"]["qe"] == pytest.approx(2.0, rel=1e-12)
    assert w["half_1"]["means"]["P"]["qe"] == pytest.approx(3.0, rel=1e-12)
    assert w["half_2"]["means"]["P"]["qe"] == pytest.approx(1.0, rel=1e-12)
    assert w["early"]["means"]["P"]["qe"] == pytest.approx(1 + (1e6 - 1) / 2958, rel=1e-12)


def test_reduced_and_parts_on_base_qe_scale(mod, tmp_path):
    build(tmp_path, {"plus": {"ge": 1.2, "geb": 2.0}, "minus": {"ge": 1.2, "geb": 2.0}})
    r = run(mod, tmp_path)["windows"]["primary"]["responses"]
    assert r["qe_minus_ge"]["scale"] == "B.qe" and r["qe_minus_ge"]["even"] == pytest.approx(-.1)
    assert r["ge_B"]["even"] == pytest.approx(.1 / .5)                # geb 0.1 -> 0.2, on B.ge = 0.5
    assert r["ge_E"]["even"] == pytest.approx((.4 - .4) / .5, abs=1e-12)   # 0.6 - 0.2 = 0.4 unchanged
    assert r["reduced_B"]["even"] == pytest.approx(-.1)              # on B.qe = 1
    assert r["qe_E"]["even"] == pytest.approx(0, abs=1e-12)


def test_nonpositive_reference_inconclusive(mod, tmp_path):
    def neg(arm, meta, z):
        if arm == "twins":
            z["qe"][:] = -1.0
    build(tmp_path, mutate=neg)
    v = run(mod, tmp_path)["verdicts"]
    assert v["control"] == v["even_qe"] == v["even_D"] == "INCONCLUSIVE"


def _set(path, value, arms=("twins",)):
    def m(arm, meta, z):
        if arm in arms:
            *head, last = path
            o = meta
            for k in head:
                o = o[k]
            o[last] = value
    return m


def _z(fn, arms=("plus",)):
    def m(arm, meta, z):
        if arm in arms:
            fn(z)
    return m


BAD = {
    "ratio": _set(("start", "ratio"), 1.25 + 2e-10),
    "base_ratio": _set(("start", "ratio"), 1.25, arms=("base",)),
    "not_passed": _set(("start", "passed"), False),
    "start_arm": _set(("start", "arm"), "plus"),
    "field_tol": _set(("start", "fields", "E"), 1e-5),
    "flux_missing": _set(("start", "flux"), {k: 0.0 for k in FLUX[:5]}),
    "max_w": _set(("start", "max_w"), 1.0),
    "missing_max_w": _set(("start", "max_w"), None),
    "bad_digest": _set(("start", "ions_sha256"), "not-a-digest"),
    "copied_ions": _set(("start", "ions_sha256"), hashlib.sha256(b"base").hexdigest()),
    "electrons": _set(("start", "electrons_sha256"), "0" * 64),
    "branch": _set(("header", "branch_sha256"), "0" * 64, arms=("base", "twins", "plus", "minus")),
    "direction": _set(("header", "direction_sha256"), "0" * 64, arms=("base", "twins", "plus", "minus")),
    "orig_series": _set(("header", "series_sha256"), "0" * 64, arms=("base", "twins", "plus", "minus")),
    "header_diff": _set(("header", "driver_sha256"), "1" * 64),
    "n_ion_twins": _set(("config", "n_ion"), 128 * 96 ** 2),
    "n_ion_plus": _set(("config", "n_ion"), 2 * 128 * 96 ** 2, arms=("plus",)),
    "config_other": _set(("config", "rng_seed"), 2),
    "config_extra": _set(("config", "new_flag"), True),
    "diag_every": _set(("config", "diag_every"), 87),
    "t_end": _set(("config", "t_end"), NS * DT * (1 + 1e-9)),
    "cpu": _set(("devices",), ["cpu"]),
    "no_devices": _set(("devices",), []),
    "incomplete": _set(("complete",), False),
    "wrong_test": _set(("test",), "T-184"),
    "n_samples": _set(("n_samples",), NS),
    "split": _set(("split_step",), SPLIT + 87),
    "hash": _set(("series_sha256",), "0" * 64),
    "step_int32": _z(lambda z: z.update(step=z["step"].astype(np.int32))),
    "step_absolute": _z(lambda z: z.update(step=z["step"] + SPLIT, t=(z["step"] + SPLIT) * DT)),
    "t_grid": _z(lambda z: z.update(t=z["t"] + 1e-6)),
    "nan": _z(lambda z: z["db_rms"].__setitem__(5, np.nan)),
    "missing": _z(lambda z: z.pop("qeb")),
    "two_d": _z(lambda z: z.update(phi=np.ones((NS + 1, 2)))),
    "short": _z(lambda z: z.update(gi=z["gi"][:-1])),
    "w2i": _z(lambda z: z["w2i"].__setitem__(0, z["w2i"][0] * (1 + 2e-8))),
    "w2e": _z(lambda z: z["w2e"].__setitem__(0, z["w2e"][0] * (1 + 2e-8)), arms=("minus",)),
    "same_archive": _z(lambda z: z.update(W=np.ones(NS + 1) * 6), arms=("plus", "minus")),
}


@pytest.mark.parametrize("name", sorted(BAD))
def test_fail_closed(mod, tmp_path, name):
    build(tmp_path, mutate=BAD[name])
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert not (tmp_path / "findings" / "t185_score.json").exists()


def test_missing_arm(mod, tmp_path):
    build(tmp_path)
    (tmp_path / "logs" / "t185" / "minus" / "series.npz").unlink()
    assert mod.main(["--root", str(tmp_path)]) == 2


def test_spectrum_optional_and_described(mod, tmp_path):
    build(tmp_path, mutate=_z(lambda z: z.update(kys=np.ones((NS + 1, 4)), ky=np.arange(4.0)), arms=("base",)))
    out = run(mod, tmp_path)
    assert out["arms"]["base"]["spectrum"]["kys"] == {"shape": [NS + 1, 4], "dtype": "float64", "finite": True}
    assert out["arms"]["plus"]["spectrum"] is None


def test_window_slice_pure(mod):
    s = np.arange(10, 20)
    assert mod.window_slice(s, 12, 15) == slice(2, 5)
    with pytest.raises(mod.Invalid):
        mod.window_slice(np.delete(s, 3), 12, 15)
    with pytest.raises(mod.Invalid):
        mod.window_slice(s, 15, 25)


def test_driver_records_can_be_scored(mod, tmp_path):
    """Use the actual driver writer and production config class, with a synthetic solver."""
    from dataclasses import replace
    from opentrap.lhd_box2d import BoxConfig
    import test_t185_replay as mock
    import t185_replay as driver

    cfg = BoxConfig(**r_config())
    sha = write_original(tmp_path)
    orig = tmp_path / "logs/t172/run.json"
    meta = json.loads(orig.read_text())
    meta["config"] = cfg.to_dict()
    orig.write_text(json.dumps(meta))
    arms = {}
    for arm, ratio in RATIO.items():
        arms[arm] = dict(cfg=replace(cfg, t_end=NS*DT, diag_every=1,
                                     n_ion=cfg.n_ion*(2 if arm=="twins" else 1)),
                         ions_sha=hashlib.sha256(arm.encode()).hexdigest(),
                         record=dict(ratio=ratio, fields=dict(E=1e-7, db=2e-7), max_w=.42,
                                     flux=dict.fromkeys(FLUX, 2e-7)))
    box = mock.Box()
    def solve(*args, **kw):
        res = box(*args, **kw)
        arm = box.calls[-1][0]
        res.w2_i[0] = BASEV["w2i"] * RATIO[arm]
        res.w2_e[0] = BASEV["w2e"]
        return res
    deps = mock.deps(solve, per_arm=arms)
    deps["cfg"] = cfg
    deps["header"].update(branch_sha256="b"*64, direction_sha256="d"*64, series_sha256=sha)
    assert driver.main(["--out-dir", str(tmp_path/"logs/t185")], deps=deps) == 0
    result = run(mod, tmp_path)
    assert result["windows"]["primary"]["n"] == 24360
    assert result["verdicts"]["control"] == "MISS"
