"""T-198 eta_e = 0.5 vs T-194 A100 512/512 scorer: synthetic records only (temporary OPENTRAP_HOME, small mode arrays)."""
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


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    scorer = importlib.import_module("t198_score")
    monkeypatch.setattr(scorer.t191, "N_MODES", 4)
    return scorer


def w_meta(mod, seed, hmeta, extra):
    base = t4.h_meta(mod.t194, seed, True, None)

    def f(meta):
        base(meta)
        hms = hmeta["matched_start"]
        meta["config"]["eta_e"] = 0.5
        meta["config_check"] = {"identical": True, "reference": f"T-194 seed{seed} A100"}
        meta["wall_seconds"] = 7900.0
        meta["matched_start"] = dict(
            passed=True, seed=seed, ion_ppc=512, electron_ppc=512, device="cuda:0", recipe="T-167",
            ions_sha256="a7" * 32, electrons_sha256=hms["electrons_sha256"], weights_sha256=hms["weights_sha256"],
            arrays_sha256=meta["matched_start"]["arrays_sha256"], experiment="T-198",
            gpu_vs_flat=dict(phi=1e-8, db=2e-8, e=3e-8), cpu_relative=dict(phi=1e-7, db=1e-7, e=2e-7),
            reference_ions_sha256=hms["ions_sha256"], control_sha256=hms["arrays_sha256"], xi_max_error=3e-15)
        if extra:
            extra(meta)
    return f


def write_w(mod, root, seed, scale, *, meta_mut=None, series_mut=None, diag_mut=None, plat_mut=None):
    hmeta = json.loads((root / "logs" / "t194" / f"seed{seed}" / "run.json").read_text())
    d = b.write_run(mod.t194, root / "scratch", seed, scale, meta_mut=w_meta(mod, seed, hmeta, meta_mut),
                    series_mut=series_mut, diag_mut=diag_mut)
    dst = root / "logs" / "t198" / f"seed{seed}"
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.move(str(d), str(dst))
    shutil.rmtree(root / "scratch")
    meta = json.loads((dst / "run.json").read_text())
    plat = dict(test="T-198", elapsed=8100.0, versions=dict(t3.VERSIONS), sources=meta["sources"])
    if plat_mut:
        plat_mut(plat)
    (dst / "platform.json").write_text(json.dumps(plat))
    return dst


def build(mod, root, seed=1, w=H_SCALE * 1.3, *, raw=True, **kw):
    """Synthetic T-191, T-193 and T-194 records with saved T-193 and T-194 scores, then the T-198 run."""
    t4.build(mod.t194, root, seed=seed, h=H_SCALE, raw=raw)
    assert mod.t194.main(["--root", str(root), "--seed", str(seed)]) == 0
    write_w(mod, root, seed, w, **kw)


def outputs(root):
    return [(root / "findings" / f"t198_seed{s}.json").exists() for s in (1, 2)]


def test_seed1_both_forecasts_hit(mod, tmp_path):
    build(mod, tmp_path)
    saved = (tmp_path / "findings" / "t194_seed1.json").read_bytes()
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 0
    assert outputs(tmp_path) == [True, False] and not list((tmp_path / "findings").glob("*.tmp"))
    assert (tmp_path / "findings" / "t194_seed1.json").read_bytes() == saved
    out = json.loads((tmp_path / "findings" / "t198_seed1.json").read_text())
    assert out["test"] == "T-198" and out["seed"] == 1 and out["config_differs_H_vs_W_in"] == ["eta_e"]
    assert out["config_W"] == {"eta_e": 0.5, "eta_i": 0.0}
    assert out["inputs"]["t194_saved_score"]["path"] == "findings/t194_seed1.json"
    s = out["start"]
    assert s["changed"] == ["ions"] and s["xi_max_error"] == 3e-15 and s["gpu_vs_flat"]["e"] == 3e-8
    assert isinstance(s["start_archive_equal_to_H"], bool)
    f = out["primary"]["forecasts"]
    assert f["qe_rise_gt_20pct"]["ratio"] == pytest.approx(1.3) and f["qe_rise_gt_20pct"]["verdict"] == "HIT"
    r = f["reduced_rise_gt_010_qe"]
    assert r["increase"] == pytest.approx(.5 * H_SCALE * .3) and r["threshold"] == pytest.approx(.1 * H_SCALE)
    assert r["verdict"] == "HIT"
    c = out["primary"]["comparison"]
    assert c["qe"]["magnetic"]["H"] == pytest.approx(.2 * H_SCALE) and c["qe"]["magnetic"]["W_over_H"] == pytest.approx(1.3)
    assert c["qe_minus_ge"]["electric"]["W_minus_H"] == pytest.approx(.4 * H_SCALE * .3)
    assert c["D"]["total"]["W_over_H"] == pytest.approx(1.3)
    assert out["secondary"]["comparison"]["ge"]["total"]["W_over_H"] == pytest.approx(1.3)
    assert set(out["secondary"]["development_flags"]) == {"H", "W"}
    d = out["primary"]["diagnostics"]
    assert d["W_minus_H"]["storage"]["mean"] == pytest.approx(-.5) and d["W_minus_H"]["particle"]["mean"] == 0
    assert d["W_minus_H"]["bands_mean"]["qe_B_my"][0] == pytest.approx(.2 * H_SCALE * .3 * 1.5)
    assert out["cost"]["W_over_H_wall"] == pytest.approx(7900 / 7800)
    assert out["cost"]["W_over_H_elapsed"] == pytest.approx(8100 / 8000)
    assert out["runs"]["W"]["matched_start"]["reference_ions_sha256"] == out["runs"]["H"]["matched_start"]["ions_sha256"]
    assert out["sources"] == t3.SOURCES and out["platform"]["W"]["versions"] == out["platform"]["H"]["versions"]
    assert "no net heating" in out["caveat"]


def test_seed2_small_rise_misses_both(mod, tmp_path):
    build(mod, tmp_path, seed=2, w=H_SCALE * 1.1, raw=False)
    with pytest.raises(SystemExit):
        mod.main(["--root", str(tmp_path)])                              # --seed is required
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 2       # no seed-1 T-194 or T-198
    assert mod.main(["--root", str(tmp_path), "--seed", "2"]) == 0
    assert outputs(tmp_path) == [False, True]
    f = json.loads((tmp_path / "findings" / "t198_seed2.json").read_text())["primary"]["forecasts"]
    assert f["qe_rise_gt_20pct"]["verdict"] == "MISS" and f["qe_rise_gt_20pct"]["ratio"] == pytest.approx(1.1)
    assert f["reduced_rise_gt_010_qe"]["verdict"] == "MISS"
    assert f["reduced_rise_gt_010_qe"]["increase_over_abs_H_qe"] == pytest.approx(.05)


def test_development_flag_failure_keeps_fixed_score(mod, tmp_path):
    def decay(z):
        z["W"] = np.exp(-z["t"] / 50)                                   # peak at the first sample: flag fails
    build(mod, tmp_path, series_mut=decay)
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 0
    out = json.loads((tmp_path / "findings" / "t198_seed1.json").read_text())
    assert out["secondary"]["development_flags"]["W"]["passed"] is False
    assert out["primary"]["forecasts"]["qe_rise_gt_20pct"]["verdict"] == "HIT"


def test_forecasts_strict_and_inconclusive(mod):
    def fx(qh, qw, rh, rw):
        return {"qe": {"total": {"H": qh, "W": qw}}, "qe_minus_ge": {"total": {"H": rh, "W": rw}}}
    f = mod.forecasts(fx(1.0, 1.2, .5, .6))                              # exactly at both limits: MISS
    assert f["qe_rise_gt_20pct"]["verdict"] == "MISS" and f["reduced_rise_gt_010_qe"]["verdict"] == "MISS"
    f = mod.forecasts(fx(-1.0, 2.0, .5, .7))                             # H qe negative: rise inconclusive
    assert f["qe_rise_gt_20pct"]["verdict"] == "INCONCLUSIVE" and f["qe_rise_gt_20pct"]["ratio"] is None
    assert f["reduced_rise_gt_010_qe"]["verdict"] == "HIT"               # .2 > .1 |-1|
    f = mod.forecasts(fx(0.0, 1.0, .5, .9))
    assert all(v["verdict"] == "INCONCLUSIVE" for v in f.values())


def _ms(k, v):
    return lambda m: m["matched_start"].__setitem__(k, v)


def _copy_h(root, d):
    h = root / "logs" / "t194" / "seed1"
    for p in ("series.npz", "diagnostics.npz"):
        shutil.copyfile(h / p, d / p)
    t3.edit_json(d / "run.json", lambda m: m.update(series_sha256=b.sha(d / "series.npz"),
                                                    diagnostics_sha256=b.sha(d / "diagnostics.npz")))


@pytest.mark.parametrize("kw", [
    dict(meta_mut=lambda m: m["matched_start"].update(ions_sha256=m["matched_start"]["reference_ions_sha256"])),
    dict(meta_mut=_ms("reference_ions_sha256", "a8" * 32)),
    dict(meta_mut=_ms("electrons_sha256", "a9" * 32)),
    dict(meta_mut=_ms("weights_sha256", "98" * 32)),
    dict(meta_mut=_ms("control_sha256", "97" * 32)),
    dict(meta_mut=_ms("xi_max_error", 1e-12)),
    dict(meta_mut=_ms("xi_max_error", -1e-16)),
    dict(meta_mut=_ms("xi_max_error", False)),
    dict(meta_mut=lambda m: m["matched_start"].pop("xi_max_error")),
    dict(meta_mut=_ms("hash_checks", {})),
    dict(meta_mut=lambda m: m["matched_start"]["gpu_vs_flat"].update(e=1e-5)),
    dict(meta_mut=lambda m: m["matched_start"]["cpu_relative"].update(phi=float("nan"))),
    dict(meta_mut=_ms("experiment", "T-194")),
    dict(meta_mut=_ms("recipe", "T-168")),
    dict(meta_mut=_ms("passed", False)),
    dict(meta_mut=lambda m: m["config"].update(eta_e=1.0)),
    dict(meta_mut=lambda m: m["config"].update(eta_e=0.0)),
    dict(meta_mut=lambda m: m["config"].update(eta_i=0.5)),
    dict(meta_mut=lambda m: m["config"].update(d=.3)),
    dict(meta_mut=lambda m: m["config_changes"].update(eta_e=1.0)),
    dict(meta_mut=lambda m: m["config_changes"].update(t_end=1.0)),
    dict(meta_mut=lambda m: m["config_check"].update(reference="T-193 seed1 A100")),
    dict(meta_mut=lambda m: m.update(devices=["cuda:1"])),
    dict(meta_mut=lambda m: m.update(devices=["cuda:0", "cuda:0"])),
    dict(meta_mut=lambda m: m.update(test="T-198")),
    dict(meta_mut=lambda m: m.update(electron_ppc=256)),
    dict(meta_mut=lambda m: m.update(extra=1)),
    dict(meta_mut=lambda m: m.update(sources=dict(t3.REMOTE_SOURCES, **{"scripts/t191_diag.py": "0" * 64}))),
    dict(plat_mut=lambda p: p.update(test="T-194")),
    dict(plat_mut=lambda p: p["versions"].update(gpu="NVIDIA A100-SXM4-80GB")),
    dict(plat_mut=lambda p: p["sources"].update({"reference.json": "0" * 64})),
    dict(plat_mut=lambda p: p.update(elapsed=7000.0)),
    dict(diag_mut=b._bump("ge_B_my", 1e-3)),
], ids=["ions_equal_H", "reference_ions", "electrons", "weights", "control", "xi_limit", "xi_negative", "xi_bool",
        "xi_missing", "extra_start_key", "gpu_field", "cpu_nan", "experiment", "recipe", "passed", "eta_e_1",
        "eta_e_0", "eta_i", "config", "changes_eta", "changes_t_end", "cc_reference", "other_gpu", "calls", "test",
        "electron_ppc", "run_key", "recorder_source", "platform_test", "versions", "platform_sources", "elapsed",
        "band"])
def test_treatment_refusals_write_nothing(mod, tmp_path, kw):
    build(mod, tmp_path, **kw)
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 2
    assert outputs(tmp_path) == [False, False]


def test_added_eta_config_changes_accepted(mod, tmp_path):
    build(mod, tmp_path, meta_mut=lambda m: m["config_changes"].update(eta_e=0.5, eta_i=0.0))
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 0


def _saved(f):
    return lambda root, d: t3.edit_json(root / "findings" / "t194_seed1.json", f)


@pytest.mark.parametrize("change", [
    lambda root, d: (root / "findings" / "t194_seed1.json").unlink(),
    _saved(lambda o: o.update(seed=2)),
    _saved(lambda o: o["primary"]["comparison"]["qe"]["total"].update(H=o["primary"]["comparison"]["qe"]["total"]["H"] * 1.001)),
    _saved(lambda o: o["runs"]["H"].update(series_sha256="0" * 64)),
    lambda root, d: (root / "logs" / "t194" / "seed1" / "series.npz").write_bytes(b"x"),
    lambda root, d: (d / "platform.json").unlink(),
    lambda root, d: (d / "series.npz").write_bytes((d / "series.npz").read_bytes() + b"\0"),
    _copy_h,
    lambda root, d: t3.edit_json(d / "state.json", lambda s: s["matched_start"].update(seed=2)),
    lambda root, d: [f.unlink() for f in (d / "start").glob("initial-*.npz")],
], ids=["t194_missing", "t194_seed", "t194_mean", "t194_hash", "control_series", "platform_missing",
        "series_altered", "control_copy", "state", "archive"])
def test_input_refusals(mod, tmp_path, change):
    build(mod, tmp_path)
    change(tmp_path, tmp_path / "logs" / "t198" / "seed1")
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 2
    assert outputs(tmp_path) == [False, False]
