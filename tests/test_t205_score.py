"""T-205 fixed-pressure-slope vs T-194 A100 512/512 scorer: synthetic records only (temporary OPENTRAP_HOME, small mode
arrays)."""
import hashlib
import importlib
import json
import shutil
from pathlib import Path

import numpy as np
import pytest

import test_t191_score as b
import test_t193_score as t3
import test_t194_score as t4

H_SCALE = 1.26 * 1.25
LAUNCHER = "f5" * 32


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    scorer = importlib.import_module("t205_score")
    monkeypatch.setattr(scorer.t191, "N_MODES", 4)
    return scorer


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def w_meta(mod, seed, hmeta, control_sha, extra):
    base = t4.h_meta(mod.t194, seed, True, None)

    def f(meta):
        base(meta)
        hms = hmeta["matched_start"]
        meta["config"].update(d=0.16, eta_e=0.5)
        meta["config_check"] = {"identical": True, "reference": f"T-194 seed{seed} A100"}
        meta["wall_seconds"] = 7900.0
        meta["sources"] = dict(hmeta["sources"], **{"scripts/t205_slope.py": LAUNCHER,
                                                    "control/run.json": control_sha})
        meta["matched_start"] = dict(
            passed=True, seed=seed, ion_ppc=512, electron_ppc=512, device="cuda:0", recipe="T-167",
            ions_sha256=hms["ions_sha256"], electrons_sha256=hms["electrons_sha256"],
            weights_sha256=hms["weights_sha256"], arrays_sha256=meta["matched_start"]["arrays_sha256"],
            experiment="T-205", gpu_vs_flat=dict(phi=1e-8, db=2e-8, e=3e-8), cpu_relative=dict(phi=1e-7, db=1e-7, e=2e-7),
            reference_ions_sha256=hms["ions_sha256"], control_sha256=hms["arrays_sha256"], xi_max_error=0.0)
        if extra:
            extra(meta)
    return f


def ge_factor(f):
    """Scale ge and geb in the series and the two ge bands together, keeping every closure."""
    def series(z):
        z["ge"], z["geb"] = z["ge"] * f, z["geb"] * f

    def diag(z):
        z["ge_E_my"], z["ge_B_my"] = z["ge_E_my"] * f, z["ge_B_my"] * f
    return series, diag


def chain(*fs):
    fs = [f for f in fs if f]
    return (lambda z: [f(z) for f in fs]) if fs else None


def write_w(mod, root, seed, scale, *, ge=1.0, meta_mut=None, series_mut=None, diag_mut=None, plat_mut=None):
    hpath = root / "logs" / "t194" / f"seed{seed}" / "run.json"
    hmeta = json.loads(hpath.read_text())
    gs, gd = ge_factor(ge) if ge != 1.0 else (None, None)
    d = b.write_run(mod.t194, root / "scratch", seed, scale, meta_mut=w_meta(mod, seed, hmeta, sha(hpath), meta_mut),
                    series_mut=chain(gs, series_mut), diag_mut=chain(gd, diag_mut))
    dst = root / "logs" / "t205" / f"seed{seed}"
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.move(str(d), str(dst))
    shutil.rmtree(root / "scratch")
    meta = json.loads((dst / "run.json").read_text())
    plat = dict(test="T-205", elapsed=8100.0, versions=dict(t3.VERSIONS), sources=meta["sources"])
    if plat_mut:
        plat_mut(plat)
    (dst / "platform.json").write_text(json.dumps(plat))
    return dst


def build(mod, root, seed=1, w=H_SCALE * 0.8, *, ge=0.7, raw=True, **kw):
    """Synthetic T-191, T-193 and T-194 records with saved T-193 and T-194 scores, then the T-205 run."""
    t4.build(mod.t194, root, seed=seed, h=H_SCALE, raw=raw)
    assert mod.t194.main(["--root", str(root), "--seed", str(seed)]) == 0
    write_w(mod, root, seed, w, ge=ge, **kw)


def outputs(root):
    return [(root / "findings" / f"t205_seed{s}.json").exists() for s in (1, 2)]


def read(root, seed=1):
    return json.loads((root / "findings" / f"t205_seed{seed}.json").read_text())


def window(mod, w=None):
    """Independent primary window: first global maximum, peak + [30, 130] inclusive, first 8 x floor(n/8)."""
    t = mod.sc.STEPS * mod.sc.DT
    j = int(np.argmax(b.w_of(t) if w is None else w))
    sel = np.nonzero((t >= t[j] + 30) & (t <= t[j] + 130))[0]
    return t[j], sel[: len(sel) // 8 * 8]


def particle_mean(mod, idx):
    return float(np.mean(np.linspace(0, 1, len(mod.sc.STEPS))[idx]))


def test_seed1_both_forecasts_hit_with_own_d(mod, tmp_path):
    build(mod, tmp_path)
    saved = (tmp_path / "findings" / "t194_seed1.json").read_bytes()
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 0
    assert outputs(tmp_path) == [True, False] and not list((tmp_path / "findings").glob("*.tmp"))
    assert (tmp_path / "findings" / "t194_seed1.json").read_bytes() == saved
    out = read(tmp_path)
    assert out["test"] == "T-205" and out["config_differs_H_vs_W_in"] == ["d", "eta_e"]
    assert out["config"]["W"]["d"] == 0.16 and out["config"]["H"]["d"] == 0.2
    assert out["config"]["W"]["total_pressure_slope_d_2_plus_eta_e"] == pytest.approx(0.4)
    assert out["start"]["ions_equal_H"] and out["start"]["xi_max_error"] == 0.0
    assert out["source_check"]["control_run_json_sha256"] == sha(tmp_path / "logs" / "t194" / "seed1" / "run.json")
    assert out["source_check"]["launcher_sha256"] == LAUNCHER and out["source_check"]["launcher_matches_local"] is None

    t_peak, idx = window(mod)
    p = out["primary"]
    assert p["development"]["W"]["t_peak"] == pytest.approx(t_peak) and p["development"]["W"]["passed"]
    assert p["windows"]["W"]["n_samples_used"] == len(idx)
    c = p["comparison"]
    s = H_SCALE * .8
    assert c["D"]["total"]["H"] == pytest.approx(1.5 * H_SCALE / .4)                 # own 2d = 0.4
    assert c["D"]["total"]["W"] == pytest.approx((s + .5 * .7 * s) / .32)            # own 2d = 0.32
    assert c["ge"]["magnetic"]["W"] == pytest.approx(.1 * .7 * s)
    assert c["qe_minus_ge"]["electric"]["W_minus_H"] == pytest.approx((.8 - .28) * s - .4 * H_SCALE)
    assert c["qe_minus_ge"]["magnetic"]["W"] == pytest.approx((.2 - .07) * s)
    e = p["energy"]
    ph = particle_mean(mod, idx)
    assert e["particle"]["H"] == pytest.approx(ph) and e["anchor"]["W"] == pytest.approx(.8 * s)
    sh, sw = H_SCALE + ph, s + ph
    assert e["qe_plus_particle"]["relative_change"] == pytest.approx(sw / sh - 1)
    assert e["qe_plus_anchor"]["H"] == pytest.approx(1.8 * H_SCALE)
    assert e["qe_minus_ge_over_ge"]["H"] == pytest.approx(1.0)
    assert e["qe_minus_ge_over_ge"]["W"] == pytest.approx(.65 / .35)
    f = p["forecasts"]
    assert sw / sh - 1 < -.1 and f["gate"] == {"passed": True, "reasons": []}
    assert f["S_falls_gt_10pct"]["verdict"] == "HIT" and f["reduced_per_particle_rises"]["verdict"] == "HIT"
    assert set(f) == {"gate", "S_falls_gt_10pct", "reduced_per_particle_rises"}
    assert out["stop_and_review"] is False

    fx = out["fixed"]
    assert fx["descriptive"] is True and fx["span"]["n_samples"] == 280
    assert fx["comparison"]["D"]["total"]["W"] == pytest.approx((s + .35 * s) / .32)
    assert fx["energy"]["particle"]["H"] == pytest.approx(particle_mean(mod, np.arange(488, 768)))
    assert set(fx["original_development_flags"]) == {"H", "W"} and fx["original_development_flags"]["W"]["passed"]
    assert "forecasts" not in fx
    assert out["primary"]["diagnostics"]["W_minus_H"]["bands_mean"]["ge_B_my"] is not None
    assert out["cost"]["W_over_H_wall"] == pytest.approx(7900 / 7800)
    assert out["cost"]["W_over_H_elapsed"] == pytest.approx(8100 / 8000)
    assert "no net heating" in out["caveat"] and "no pooling" in out["caveat"]


def test_runs_w_carries_the_t198_summary_keys_for_the_save_script(mod, tmp_path):
    build(mod, tmp_path)
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 0
    out = read(tmp_path)
    keys = {"combo", "series_sha256", "diagnostics_sha256", "config_check", "matched_start", "band_checks"}
    assert set(out["runs"]["W"]) == keys == set(out["runs"]["H"])
    meta = json.loads((tmp_path / "logs" / "t205" / "seed1" / "run.json").read_text())
    rec = out["runs"]["W"]
    assert rec["matched_start"] == meta["matched_start"]
    for k in ("series", "diagnostics"):
        assert rec[k + "_sha256"] == meta[k + "_sha256"] == sha(tmp_path / "logs" / "t205" / "seed1" / f"{k}.npz")


def test_seed2_misses_and_seed_required(mod, tmp_path):
    build(mod, tmp_path, seed=2, w=H_SCALE * 0.97, ge=1.0, raw=False)
    with pytest.raises(SystemExit):
        mod.main(["--root", str(tmp_path)])                              # --seed is required
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 2       # no seed-1 records
    assert mod.main(["--root", str(tmp_path), "--seed", "2"]) == 0
    assert outputs(tmp_path) == [False, True]
    f = read(tmp_path, 2)["primary"]["forecasts"]
    assert f["gate"]["passed"]
    assert f["S_falls_gt_10pct"]["verdict"] == "MISS" and f["reduced_per_particle_rises"]["verdict"] == "MISS"
    assert -.1 < f["S_falls_gt_10pct"]["relative_change"] < 0


def test_late_peak_scored_on_own_global_peak_not_clipped(mod, tmp_path):
    t = mod.sc.STEPS * mod.sc.DT
    w = b.w_of(t, peak=150.0)                                            # inside the old fixed window

    def late(z):
        z["W"] = w
    build(mod, tmp_path, series_mut=late)
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 0
    out = read(tmp_path)
    t_peak, idx = window(mod, w)
    dev = out["primary"]["development"]["W"]
    assert dev["t_peak"] == pytest.approx(t_peak) and dev["t_peak"] > 140 and dev["passed"]
    assert out["primary"]["windows"]["W"]["n_samples_used"] == len(idx)
    e = out["primary"]["energy"]
    pw, ph = particle_mean(mod, idx), particle_mean(mod, window(mod)[1])
    assert e["particle"]["W"] == pytest.approx(pw) and e["particle"]["H"] == pytest.approx(ph) and pw > ph
    expect = (.8 * H_SCALE + pw) / (H_SCALE + ph) - 1                    # about -6%: the later window is used
    assert e["qe_plus_particle"]["relative_change"] == pytest.approx(expect) and -.1 < expect < 0
    assert out["primary"]["forecasts"]["S_falls_gt_10pct"]["verdict"] == "MISS"
    flag = out["fixed"]["original_development_flags"]["W"]
    assert flag["passed"] is False and flag["reason"] == "peak within 30 of window"


def test_first_maximum_on_ties(mod):
    steps = mod.sc.STEPS
    t = steps * mod.sc.DT
    w = np.exp(np.minimum(t, 50.0) / 5)                                  # flat plateau from t = 50
    dev = mod.global_development({"t": t, "W": w}, steps)
    assert dev["index_peak"] == int(np.argmax(t >= 50)) and dev["grew"] and dev["covered"]


@pytest.mark.parametrize("w_of_t, reason, covered", [
    (lambda t: np.exp(-t / 50), "no earlier minimum", True),
    (lambda t: np.where(t <= 100, np.exp(t / 50), np.exp(2 - (t - 100) / 50)), "growth below exp(6)", True),
    (lambda t: np.exp(t / 40), "peak + 130 beyond the record", False),
], ids=["decay", "weak_growth", "rising_to_end"])
def test_development_or_coverage_failure_inconclusive(mod, tmp_path, w_of_t, reason, covered):
    def mut(z):
        z["W"] = w_of_t(z["t"])
    build(mod, tmp_path, series_mut=mut)
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 0
    out = read(tmp_path)
    p = out["primary"]
    assert p["development"]["W"]["reason"] == reason and p["development"]["W"]["covered"] is covered
    assert p["forecasts"]["gate"]["passed"] is False and out["stop_and_review"] is True
    assert {p["forecasts"][k]["verdict"] for k in ("S_falls_gt_10pct", "reduced_per_particle_rises")} == {"INCONCLUSIVE"}
    assert (p["comparison"] is None) is (not covered)
    assert out["fixed"]["comparison"]["qe"]["total"]["W"] == pytest.approx(H_SCALE * .8)


def _e(sh, sw, rh, rw):
    return {"qe_plus_particle": {"H": sh, "W": sw, "relative_change": (sw - sh) / sh if sh > 0 else None},
            "qe_minus_ge_over_ge": {"H": rh, "W": rw, "W_minus_H": None if None in (rh, rw) else rw - rh}}


OK = {lab: {"passed": True, "reason": None} for lab in "HW"}


def test_forecasts_strict_and_gate(mod):
    f = mod.forecasts(_e(1.0, 0.9, 1.0, 1.0), OK)                         # exactly -10% and equal ratio: MISS
    assert f["S_falls_gt_10pct"]["verdict"] == "MISS" and f["reduced_per_particle_rises"]["verdict"] == "MISS"
    f = mod.forecasts(_e(1.0, 0.89, 1.0, 1.01), OK)
    assert f["S_falls_gt_10pct"]["verdict"] == "HIT" and f["reduced_per_particle_rises"]["verdict"] == "HIT"
    for e, why in ((_e(0.0, -1.0, 1.0, 2.0), "flat S not positive"), (_e(-1.0, -2.0, 1.0, 2.0), "flat S not positive"),
                   (_e(1.0, 0.5, None, 2.0), "H: ge not positive"), (_e(1.0, 0.5, 1.0, None), "W: ge not positive")):
        f = mod.forecasts(e, OK)
        assert f["gate"]["reasons"] == [why]
        assert f["S_falls_gt_10pct"]["verdict"] == f["reduced_per_particle_rises"]["verdict"] == "INCONCLUSIVE"
    f = mod.forecasts(_e(1.0, 0.5, 1.0, 2.0), dict(OK, W={"passed": False, "reason": "growth below exp(6)"}))
    assert f["gate"]["reasons"] == ["W: growth below exp(6)"]
    assert f["S_falls_gt_10pct"]["verdict"] == "INCONCLUSIVE"


def test_negative_w_ge_makes_both_inconclusive(mod, tmp_path):
    build(mod, tmp_path, ge=-0.5)
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 0
    f = read(tmp_path)["primary"]["forecasts"]
    assert f["gate"]["reasons"] == ["W: ge not positive"]
    assert f["S_falls_gt_10pct"]["verdict"] == f["reduced_per_particle_rises"]["verdict"] == "INCONCLUSIVE"


def _ms(k, v):
    return lambda m: m["matched_start"].__setitem__(k, v)


def _src(f):
    def g(m):
        m["sources"] = dict(m["sources"])
        f(m["sources"])
    return g


def _copy_h(root, d):
    h = root / "logs" / "t194" / "seed1"
    for p in ("series.npz", "diagnostics.npz"):
        shutil.copyfile(h / p, d / p)
    t3.edit_json(d / "run.json", lambda m: m.update(series_sha256=b.sha(d / "series.npz"),
                                                    diagnostics_sha256=b.sha(d / "diagnostics.npz")))


def _bad_state(root, d):
    t3.edit_json(d / "state.json", lambda s: s["matched_start"].update(seed=2))


@pytest.mark.parametrize("kw", [
    dict(meta_mut=_ms("ions_sha256", "a7" * 32)),
    dict(meta_mut=_ms("reference_ions_sha256", "a8" * 32)),
    dict(meta_mut=_ms("electrons_sha256", "a9" * 32)),
    dict(meta_mut=_ms("weights_sha256", "98" * 32)),
    dict(meta_mut=_ms("control_sha256", "97" * 32)),
    dict(meta_mut=_ms("xi_max_error", 1e-12)),
    dict(meta_mut=_ms("xi_max_error", True)),
    dict(meta_mut=_ms("hash_checks", {})),
    dict(meta_mut=lambda m: m["matched_start"]["gpu_vs_flat"].update(e=1e-5)),
    dict(meta_mut=_ms("experiment", "T-198")),
    dict(meta_mut=_ms("device", "cuda:1")),
    dict(meta_mut=_ms("passed", False)),
    dict(meta_mut=lambda m: m["config"].update(d=0.2)),
    dict(meta_mut=lambda m: m["config"].update(d=0.15)),
    dict(meta_mut=lambda m: m["config"].update(eta_e=0.0)),
    dict(meta_mut=lambda m: m["config"].update(eta_i=0.5)),
    dict(meta_mut=lambda m: m["config"].update(beta=.29)),
    dict(meta_mut=lambda m: m["config_changes"].update(d=0.2)),
    dict(meta_mut=lambda m: m["config_changes"].update(t_end=1.0)),
    dict(meta_mut=lambda m: m["config_check"].update(reference="T-198 seed1 A100")),
    dict(meta_mut=lambda m: m.update(devices=["cuda:1"])),
    dict(meta_mut=lambda m: m.update(devices=["cuda:0", "cuda:0"])),
    dict(meta_mut=lambda m: m.update(test="T-205")),
    dict(meta_mut=lambda m: m.update(n_steps=86913)),
    dict(meta_mut=lambda m: m.update(extra=1)),
    dict(meta_mut=_src(lambda s: s.pop("scripts/t205_slope.py"))),
    dict(meta_mut=_src(lambda s: s.update({"control/run.json": "0" * 64}))),
    dict(meta_mut=_src(lambda s: s.update({"reference.json": "0" * 64}))),
    dict(meta_mut=_src(lambda s: s.update({"scripts/t198_gradient.py": "1" * 64}))),
    dict(meta_mut=_src(lambda s: s.update({"scripts/t191_diag.py": "0" * 64}))),
    dict(plat_mut=lambda p: p.update(test="T-198")),
    dict(plat_mut=lambda p: p["versions"].update(gpu="NVIDIA A100-SXM4-80GB")),
    dict(plat_mut=lambda p: p["sources"].update({"reference.json": "0" * 64})),
    dict(plat_mut=lambda p: p.update(elapsed=7000.0)),
    dict(diag_mut=b._bump("ge_B_my", 1e-3)),
], ids=["ions", "reference_ions", "electrons", "weights", "control", "xi_limit", "xi_bool", "extra_start_key",
        "gpu_field", "experiment", "device", "passed", "d_flat", "d_other", "eta_e_0", "eta_i", "beta",
        "changes_d", "changes_t_end", "cc_reference", "other_gpu", "calls", "test", "n_steps", "run_key",
        "launcher_missing", "control_hash", "reference_json", "extra_source", "recorder_source", "platform_test",
        "versions", "platform_sources", "elapsed", "band"])
def test_treatment_refusals_write_nothing(mod, tmp_path, kw):
    build(mod, tmp_path, **kw)
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 2
    assert outputs(tmp_path) == [False, False]


def test_added_config_changes_accepted(mod, tmp_path):
    build(mod, tmp_path, meta_mut=lambda m: m["config_changes"].update(d=0.16, eta_e=0.5, eta_i=0.0))
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 0


@pytest.mark.parametrize("change", [
    lambda root, d: (root / "findings" / "t194_seed1.json").unlink(),
    lambda root, d: t3.edit_json(root / "findings" / "t194_seed1.json", lambda o: o.update(seed=2)),
    lambda root, d: (root / "logs" / "t194" / "seed1" / "series.npz").write_bytes(b"x"),
    lambda root, d: (d / "platform.json").unlink(),
    lambda root, d: (d / "series.npz").write_bytes((d / "series.npz").read_bytes() + b"\0"),
    _copy_h,
    _bad_state,
    lambda root, d: [f.unlink() for f in (d / "start").glob("initial-*.npz")],
    lambda root, d: t3.edit_json(root / "logs" / "t194" / "seed1" / "run.json", lambda m: m.update(note=1)),
], ids=["t194_missing", "t194_seed", "control_series", "platform_missing", "series_altered", "control_copy", "state",
        "archive", "control_run_json_edited"])
def test_input_refusals(mod, tmp_path, change):
    build(mod, tmp_path)
    change(tmp_path, tmp_path / "logs" / "t205" / "seed1")
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 2
    assert outputs(tmp_path) == [False, False]
