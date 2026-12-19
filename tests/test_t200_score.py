"""T-200 scorer: synthetic arms under a temporary OPENTRAP_HOME and root; no real data, no solver."""
import hashlib
import importlib
import json
from pathlib import Path

import numpy as np
import pytest

DT = 0.01
KAPPA = 2 * np.pi / (87 * DT)     # one period per original sample interval: sparse sees cos = 1, dense is exact
C = {"t194_seed1": 0.01, "t198_seed1": -0.01}
G, W_, S_ = 0.002, 0.001, -0.0005


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    return importlib.import_module("t200_score")


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def values(t, tag, c=None):
    c = C[tag] if c is None else c
    one = np.ones_like(t)
    out = dict(particle=c + np.cos(KAPPA * t), anchor=G * one, work=W_ * one, source=S_ * one,
               storage=(c - G + W_ + S_) * t + (np.sin(KAPPA * t) / KAPPA if KAPPA else t))
    for i, k in enumerate(("gi", "ge", "qi", "qe", "geb", "qeb", "W", "w2i", "w2e", "phi")):
        out[k] = 0.1 * (i + 1) + c + 0.01 * np.sin(0.3 * t + i)
    return out


def config(tag):
    return dict(dt_lh=0.2, diag_every=87, t_end=87000 * DT, eta_e=0.5 if tag == "t198_seed1" else 0.0,
                eta_i=0.0, mass_ratio=400.0, track_modes=[[1, 0]])


def build(mod, root, c=None, mutate=None, skip=()):
    (root / "scripts").mkdir(parents=True)
    (root / "findings").mkdir()
    for f in ("t200_replay.py", "t200_inputs.py"):
        (root / "scripts" / f).write_text("# " + f)
    (root / "findings" / "t190_donors.json").write_text(
        json.dumps({"settings": {"seed1|m512": {"passed": True, "electrons_sha256": "e" * 64}}}))
    c = c or {}
    for tag in mod.STEPS:
        p = root / "logs" / tag[:4] / "seed1"
        p.mkdir(parents=True)
        v = values(np.arange(700) * 87 * DT, tag, c.get(tag))
        np.savez(p / "series.npz", **{k: v[k] for k in mod.FLUX})
        np.savez(p / "diagnostics.npz", **{k: v[k] for k in mod.MOMENTS})
        (p / "run.json").write_text(json.dumps(dict(dt=DT, config=config(tag), series_sha256=sha(p / "series.npz"),
                                                    diagnostics_sha256=sha(p / "diagnostics.npz"))))
    for tag in mod.STEPS:
        start, p = mod.STEPS[tag], root / "logs" / tag[:4] / "seed1"
        for r in mod.RS:
            if (tag, r) in skip:
                continue
            n = (mod.LAST - start) * r
            data = values((start + np.arange(n + 1) / r) * DT, tag, c.get(tag))
            data["t"] = np.arange(n + 1) * (DT / r)
            if mutate:
                mutate(tag, r, data)
            arm = root / "logs" / "t200" / f"{tag}_r{r}"
            arm.mkdir(parents=True)
            np.savez(arm / "series.npz", **data)
            ref = values(np.arange(start // 87, mod.LAST // 87 + 1) * 87 * DT, tag, c.get(tag))
            keys = mod.FLUX + mod.MOMENTS
            header = dict(tag=tag, refinement=r, archive=tag[1] * 63 + tag[3], donor="e" * 64,
                          config=dict(config(tag), dt_lh=0.2 / r, diag_every=1, t_end=n * (DT / r)),
                          driver=sha(root / "scripts" / "t200_replay.py"),
                          loader=sha(root / "scripts" / "t200_inputs.py"), run=sha(p / "run.json"))
            state = dict(header=header, series=sha(arm / "series.npz"),
                         first_error={k: float(abs(data[k][0] - ref[k][0])) for k in keys},
                         max_abs_drift={k: float(np.max(abs(data[k][::87 * r] - ref[k]))) for k in keys})
            (arm / "state.json").write_text(json.dumps(state))
    return root


def edit_state(root, name, fn):
    p = root / "logs" / "t200" / name / "state.json"
    s = json.loads(p.read_text())
    fn(s)
    p.write_text(json.dumps(s))


def test_pass_and_output(mod, tmp_path):
    root = build(mod, tmp_path / "r")
    assert mod.main(root) == 0
    out = json.loads((root / "findings" / "t200_score.json").read_text())
    assert all(v["hit"] for v in out["forecasts"].values()) and len(out["forecasts"]) == 8
    assert out["interpretable"] and not out["deferral_reasons"]
    for r in (1, 2):
        d = out["responses"][f"r{r}"]["dense"]
        assert d["particle"] == pytest.approx(-0.02, abs=1e-9) and d["qe"] == pytest.approx(-0.02, abs=1e-3)
        for tag in mod.STEPS:
            a = out["arms"][f"{tag}_r{r}"]
            assert a["dense"]["balance"]["samples"] == 1740 * r + 1 and a["sparse"]["balance"]["samples"] == 21
            assert a["dense"]["balance"]["error"] < 1e-9 and a["sparse"]["balance"]["error"] > 0.5
    assert not list(root.rglob("*.tmp"))


def test_window_offset_ignores_gradient_prefix(mod, tmp_path):
    base = mod.score(build(mod, tmp_path / "a"))

    def spoil(tag, r, data):
        if tag == "t198_seed1":
            idx = np.arange(1, 174 * r)
            idx = idx[idx % (87 * r) != 0]
            for k in data:
                if k != "t":
                    data[k][idx] = 1e3
    spoiled = mod.score(build(mod, tmp_path / "b", mutate=spoil))
    strip = lambda o: {k: {s: a[s] for s in ("dense", "sparse", "max_abs_drift")} for k, a in o["arms"].items()}
    assert strip(spoiled) == strip(base) and spoiled["responses"] == base["responses"]

    def shift(tag, r, data):          # one in-window non-stride sample moves the dense result
        if tag == "t198_seed1":
            data["anchor"][174 * r + 1] += 10.0
    assert strip(mod.score(build(mod, tmp_path / "c", mutate=shift))) != strip(base)


@pytest.mark.parametrize("frac,hit", [(0.009, True), (0.011, False)])
def test_dense_threshold(mod, tmp_path, frac, hit):
    scale = mod.score(build(mod, tmp_path / "a"))["arms"]["t194_seed1_r1"]["dense"]["balance"]["scale"]

    def jump(tag, r, data):
        if (tag, r) == ("t194_seed1", 1):
            data["storage"][-1] += frac * scale
    out = mod.score(build(mod, tmp_path / "b", mutate=jump))
    f = out["forecasts"]["dense_balance_lt_1pct_t194_seed1_r1"]
    assert f["hit"] is hit and f["value"] == pytest.approx(frac, rel=1e-6)
    assert out["forecasts"]["dense_balance_lt_1pct_t198_seed1_r1"]["hit"]
    assert ("dense balance gate failed" in out["deferral_reasons"]) is (not hit)


def test_sparse_threshold_and_residual_flag(mod, tmp_path):
    global KAPPA
    old, KAPPA = KAPPA, 0.0       # no aliasing: sparse closes too, so the fine sparse forecast misses
    try:
        out = mod.score(build(mod, tmp_path / "a"))
    finally:
        KAPPA = old
    assert not any(v["hit"] for k, v in out["forecasts"].items() if k.startswith("sparse"))
    assert all(v["hit"] for k, v in out["forecasts"].items() if not k.startswith("sparse"))

    def jump(tag, r, data):           # residual rate 0.6e-4 in each r = 2 arm, summed 1.2e-4, response 1e-4
        if r == 2:
            data["storage"][-1] += 0.6e-4 * 1740 * DT
    out = mod.score(build(mod, tmp_path / "b", c={"t198_seed1": 0.01 - 1e-4}, mutate=jump))
    assert out["forecasts"]["particle_response_negative_r2"]["hit"]
    assert out["responses"]["r2"]["summed_abs_residual_rate"] >= out["responses"]["r2"]["abs_particle_response"]
    assert out["deferral_reasons"] == ["summed dense residual rates reach the particle response at r=2"]


def test_sign_change_defers(mod, tmp_path):
    def lift(tag, r, data):
        if (tag, r) == ("t198_seed1", 2):
            data["particle"][1:] += 0.05
            data["storage"][1:] += 0.05 * (data["t"][1:])
    out = mod.score(build(mod, tmp_path / "a", mutate=lift))
    assert out["forecasts"]["particle_response_negative_r1"]["hit"]
    assert not out["forecasts"]["particle_response_negative_r2"]["hit"]
    assert "particle response sign changes between timesteps" in out["deferral_reasons"]
    assert not out["interpretable"]


def _archive(root):
    edit_state(root, "t194_seed1_r2", lambda s: s["header"].update(archive="f" * 64))


def _driver(root):
    (root / "scripts" / "t200_replay.py").write_text("# changed")


def _series(root):
    p = root / "logs" / "t200" / "t198_seed1_r1" / "series.npz"
    p.write_bytes(p.read_bytes() + b"\0")


def _drift(root):
    edit_state(root, "t198_seed1_r2", lambda s: s["max_abs_drift"].update(qe=1.0))


def _config(root):
    edit_state(root, "t198_seed1_r1", lambda s: s["header"]["config"].update(beta=0.3))


def _donor(root):
    for n in ("t194_seed1_r1", "t194_seed1_r2", "t198_seed1_r1", "t198_seed1_r2"):
        edit_state(root, n, lambda s: s["header"].update(donor="d" * 64))


def _parent(root):
    p = root / "logs" / "t194" / "seed1" / "diagnostics.npz"
    p.write_bytes(p.read_bytes() + b"\0")


@pytest.mark.parametrize("spoil", [_archive, _driver, _series, _drift, _config, _donor, _parent])
def test_strict_failures(mod, tmp_path, spoil):
    root = build(mod, tmp_path / "r")
    spoil(root)
    with pytest.raises(ValueError):
        mod.main(root)
    assert not (root / "findings" / "t200_score.json").exists()


def test_first_sample_clock_and_missing_arm(mod, tmp_path):
    def first(tag, r, data):
        if (tag, r) == ("t194_seed1", 1):
            data["qi"][0] += 1e-3
    with pytest.raises(ValueError, match="first sample"):
        mod.score(build(mod, tmp_path / "a", mutate=first))

    def clock(tag, r, data):
        if (tag, r) == ("t198_seed1", 2):
            data["t"] = data["t"] * (1 + 1e-12)
    with pytest.raises(ValueError, match="steps"):
        mod.score(build(mod, tmp_path / "b", mutate=clock))
    with pytest.raises(FileNotFoundError):
        mod.score(build(mod, tmp_path / "c", skip={("t198_seed1", 2)}))
