"""T-174 same-seed repeat scorer: synthetic records only (no real outputs, temporary OPENTRAP_HOME)."""
import hashlib
import importlib
import json
from pathlib import Path

import numpy as np
import pytest

KEYS = {(1, 128): "S2|d0.2|m128|fixed1", (1, 256): "S2|d0.2|m256|fixed1",
        (2, 128): "S2|d0.2|m128|fixed2", (2, 256): "S2|d0.2|m256|fixed2"}
WEIGHTS = "26ef88a93883cd534a9481ea84e87bac2ba5ad11d7183df51a87599e67ab48d6"


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    return importlib.import_module("t174_repeat")


def w_default(t):
    return np.where(t <= 100, np.exp(t / 10), np.exp(10 - (t - 100) / 50))


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def fields(seed, scale=1.0):
    r = np.random.default_rng(seed)
    c = lambda: r.normal(size=(96, 49)) + 1j * r.normal(size=(96, 49))  # noqa: E731
    f = dict(phi_hat=c(), db_hat=c(), ex=r.normal(size=(96, 96)), ey=r.normal(size=(96, 96)))
    return {k: v * scale for k, v in f.items()}


def flux(scale):
    """Constant moments: D = 1.5 s / 0.4, qe = s, qi = 0.8 s, qe - ge = 0.5 s."""
    return dict(gi=1.0 * scale, ge=.5 * scale, qi=.8 * scale, qe=1.0 * scale)


def build(mod, root, monkeypatch, *, s172=1.05, s256=(1.3, 1.3), field_scale=1 + 1e-7, w172=w_default,
          t169_mutate=None, saved_over=None):
    t172 = mod.t172
    # T-172 dense record
    steps = t172.expected_steps(mod.SPLIT)
    t = steps * t172.DT
    one = np.ones(len(steps))
    f = flux(s172)
    z = dict(step=steps, t=t, W=w172(t), gi=one * f["gi"], ge=one * f["ge"], qi=one * f["qi"], qe=one * f["qe"],
             w2i=one * .01, w2e=one * .02, geb=one * .5, qeb=one, phi=one)
    d = root / "logs" / "t172"
    (d / "matched_start").mkdir(parents=True, exist_ok=True)
    np.savez(d / "series.npz", **z)
    np.savez(d / "matched_start" / "seed1_m128.npz", **fields(7, field_scale))
    cfg = dict(t172.CONFIG)
    ms = dict(recipe="T-167", seed=1, ppc=128, passed=True, device="cuda:0",
              cpu_relative=dict(phi=1e-8, db=2e-8, e=3e-8), weights_sha256=WEIGHTS,
              arrays_sha256=sha(d / "matched_start" / "seed1_m128.npz"))
    meta = dict(complete=True, dt=t172.DT, split_step=mod.SPLIT, config=cfg, matched_start=ms,
                series_sha256=sha(d / "series.npz"))
    (d / "run.json").write_text(json.dumps(meta))
    saved = t172.analyse(root)
    saved.update(saved_over or {})
    (root / "findings").mkdir(exist_ok=True)
    (root / "findings" / "t172_phase_score.json").write_text(json.dumps(saved))
    # T-169 saved series on the 87-step clock with a short final step
    sd = root / "logs" / "t145_series"
    sd.mkdir(parents=True, exist_ok=True)
    st = np.arange(0, 780 * 87 + 1, 87)
    tt = np.append(st * t172.DT, (780 * 87 + 40) * t172.DT)
    for (seed, ppc), key in KEYS.items():
        s = 1.0 if ppc == 128 else s256[seed - 1]
        f = flux(s)
        o = np.ones(len(tt))
        zz = dict(t=tt.copy(), W=w_default(tt), gi=o * f["gi"], ge=o * f["ge"], qi=o * f["qi"], qe=o * f["qe"])
        if t169_mutate:
            t169_mutate(seed, ppc, zz)
        np.savez(sd / (key.replace("|", "_") + ".npz"), **zz)
    init = root / "logs" / "t169_initial"
    init.mkdir(parents=True, exist_ok=True)
    np.savez(init / "seed1_m128.npz", **fields(7))
    info = dict(recipe="T-167", seed=1, ppc=128, passed=True, arrays_sha256=sha(init / "seed1_m128.npz"),
                weights_sha256=WEIGHTS)
    pairs = {f"seed{s}": {"keys": {"128": KEYS[(s, 128)], "256": KEYS[(s, 256)]},
                          "matched_start": {"128": info if s == 1 else {}, "256": {}},
                          "comparison": {"post": {"ratio_256_over_128": {"D": 1.27, "qe": 1.39, "qi": 1.28}}}}
             for s in (1, 2)}
    monkeypatch.setattr(mod.t169, "analyse", lambda r: {"pairs": pairs})


def run(mod, root):
    rc = mod.main(["--root", str(root)])
    dst = root / "findings" / "t174_repeat.json"
    return rc, (json.loads(dst.read_text()) if dst.exists() else None)


def test_hit_ratios_drifts_and_atomic_write(mod, tmp_path, monkeypatch):
    build(mod, tmp_path, monkeypatch)
    rc, out = run(mod, tmp_path)
    assert rc == 0 and not (tmp_path / "findings" / "t174_repeat.json.tmp").exists()
    assert out["verdict"] == "HIT"
    assert out["components"]["repeat"]["values"]["D"] == pytest.approx(.05)
    assert out["repeat_drift_relative"]["qe_minus_ge"] == pytest.approx(.05)
    assert out["repeat_drift_relative"]["qe_minus_ge_over_qe"] == pytest.approx(.5 * .05)
    r = out["ratios_256_over_128"]
    assert r["seed1_original"]["D"] == pytest.approx(1.3) and r["seed2_original"]["qe"] == pytest.approx(1.3)
    assert r["seed1_with_repeat"]["qe"] == pytest.approx(1.3 / 1.05)
    assert r["seed1_original"]["qe_minus_ge_difference"] == pytest.approx(.15)
    assert out["runs"]["t169_s1_m128"]["means"]["D"] == pytest.approx(1.5 / .4)
    assert out["span"]["steps"] == [488 * 87, 767 * 87] and out["span"]["n_samples"] == 280
    assert [len(range(a, b + 1, 87)) for a, b in out["runs"]["t172_s1_m128"]["thirds"]["steps"]] == [94, 93, 93]
    assert out["initial_fields"]["passed"] and 0 < out["initial_fields"]["relative_l2_t172_vs_t169"]["phi"] < 1e-5
    assert out["t172_phase_zero"]["saved"]["qe"] == pytest.approx(1.05)
    ew = out["early_W"]
    assert ew["rel_max"] < 1e-12 and ew["first_step_above"]["1e-08"] is None and ew["steps"] == [0, 39498]
    for d in out["development"].values():
        assert d["passed"] and d["step_peak"] % 87 == 0 and abs(d["t_peak"] - 100) < .3


@pytest.mark.parametrize("s172,s256,rep,pair", [(1.12, (1.3, 1.3), "MISS", "HIT"), (0.91, (1.3, 1.3), "HIT", "HIT"),
                                                (1.0, (1.3, 1.15), "HIT", "MISS"), (1.0, (1.19, 1.3), "HIT", "MISS")])
def test_components_scored_separately(mod, tmp_path, monkeypatch, s172, s256, rep, pair):
    build(mod, tmp_path, monkeypatch, s172=s172, s256=s256)
    rc, out = run(mod, tmp_path)
    assert rc == 0
    assert out["components"]["repeat"]["verdict"] == rep and out["components"]["original_pairs"]["verdict"] == pair
    assert out["verdict"] == ("HIT" if rep == pair == "HIT" else "MISS")


def test_initial_field_mismatch_inconclusive_with_values(mod, tmp_path, monkeypatch):
    build(mod, tmp_path, monkeypatch, field_scale=1 + 1e-3)
    rc, out = run(mod, tmp_path)
    assert rc == 0 and out["verdict"] == "INCONCLUSIVE" and not out["initial_fields"]["passed"]
    assert out["initial_fields"]["relative_l2_t172_vs_t169"]["e"] == pytest.approx(1e-3, rel=1e-6)


def test_late_peak_sensitivity_keeps_frozen_score(mod, tmp_path, monkeypatch):
    def spike(seed, ppc, z):
        if (seed, ppc) == (2, 256):
            z["W"][385] = 1e8
            z["qe"][488:490] = 100.
    build(mod, tmp_path, monkeypatch, t169_mutate=spike)
    rc, out = run(mod, tmp_path)
    assert rc == 0 and out["verdict"] == "HIT"
    assert not out["development"]["t169_s2_m256"]["passed"]
    check = out["all_at_least_peak_plus_30"]
    assert check["n"] == 278 and check["first_step"] == 490*87
    assert check["ratios"]["seed2"]["qe"] == pytest.approx(1.3)
    assert out["ratios_256_over_128"]["seed2_original"]["qe"] > 1.9


def test_early_w_divergence_located(mod, tmp_path, monkeypatch):
    cut = 300 * 87
    build(mod, tmp_path, monkeypatch,
          w172=lambda t: w_default(t) * np.where(t > cut * mod.DT + 1e-9, 1.02, 1.0))
    rc, out = run(mod, tmp_path)
    ew = out["early_W"]
    assert ew["first_step_above"]["0.01"] == cut + 87 and ew["first_step_above"]["0.1"] is None
    assert ew["rel_max"] == pytest.approx(.02) and ew["rel_step0"] == 0


@pytest.mark.parametrize("case", ["hash", "weights", "gap", "offgrid", "short", "saved", "saved_hash"])
def test_invalid_inputs_write_nothing(mod, tmp_path, monkeypatch, case):
    def drop(seed, ppc, z):
        if (seed, ppc) == (2, 256):
            keep = np.ones(len(z["t"]), bool)
            keep[600] = False
            z.update({k: v[keep] for k, v in z.items()})

    def shift(seed, ppc, z):
        if (seed, ppc) == (1, 256):
            z["t"][100] += 1e-6

    def short(seed, ppc, z):
        if (seed, ppc) == (1, 128):
            z.update({k: v[:700] for k, v in z.items()})

    mut = {"gap": drop, "offgrid": shift, "short": short}.get(case)
    over = {"saved": {"phase_means": {"D": [0.0], "qe": [1.0], "qi": [1.0], "qe_minus_ge": [1.0]}},
            "saved_hash": {"series_sha256": "0" * 64}}.get(case)
    build(mod, tmp_path, monkeypatch, t169_mutate=mut, saved_over=over)
    if case == "hash":
        np.savez(tmp_path / "logs" / "t169_initial" / "seed1_m128.npz", **fields(8))
    if case == "weights":
        p = tmp_path / "logs" / "t172" / "run.json"
        meta = json.loads(p.read_text())
        meta["matched_start"]["weights_sha256"] = "1" * 64
        p.write_text(json.dumps(meta))
    rc, out = run(mod, tmp_path)
    assert rc == 2 and out is None
