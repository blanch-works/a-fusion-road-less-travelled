"""T-210 mixed T-198 (W) vs new density-only (H) scorer: synthetic records only (temporary OPENTRAP_HOME, small mode
arrays).  Orientation: W is the saved T-198 arm, H the new run; changes are W - H and W/H."""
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
import test_t198_score as t8
import test_t205_score as t5

S_W = t8.H_SCALE * 1.3                     # T-198 synthetic mixed arm: qe = s, ge = .5 s, particle = linspace(0, 1)
LAUNCHER = "f6" * 32
D_H = (0.2 * 0.1875) / 0.15


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    scorer = importlib.import_module("t210_score")
    monkeypatch.setattr(scorer.t191, "N_MODES", 4)
    return scorer


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def h_meta(mod, seed, wmeta, control_sha, extra):
    base = t4.h_meta(mod.t194, seed, True, None)

    def f(meta):
        base(meta)
        wms = wmeta["matched_start"]
        meta["config"].update(d=D_H, eta_e=0.0)
        meta["config_check"] = {"identical": True, "reference": f"T-198 seed{seed} A100"}
        meta["wall_seconds"] = 3700.0
        meta["sources"] = dict(wmeta["sources"], **{"scripts/t210_density.py": LAUNCHER,
                                                    "control/run.json": control_sha})
        meta["matched_start"] = dict(
            passed=True, seed=seed, ion_ppc=512, electron_ppc=512, device="cuda:0", recipe="T-167",
            ions_sha256=wms["ions_sha256"], electrons_sha256=wms["electrons_sha256"],
            weights_sha256=wms["weights_sha256"], arrays_sha256=meta["matched_start"]["arrays_sha256"],
            experiment="T-210", gpu_vs_mixed=dict(phi=1e-8, db=2e-8, e=3e-8),
            cpu_relative=dict(phi=1e-7, db=1e-7, e=2e-7), reference_ions_sha256=wms["ions_sha256"],
            control_sha256=wms["arrays_sha256"], xi_max_error=4e-15)
        if extra:
            extra(meta)
    return f


def write_h(mod, root, seed, scale, *, ge=1.0, meta_mut=None, series_mut=None, diag_mut=None, plat_mut=None):
    wpath = root / "logs" / "t198" / f"seed{seed}" / "run.json"
    wmeta = json.loads(wpath.read_text())
    gs, gd = t5.ge_factor(ge) if ge != 1.0 else (None, None)
    d = b.write_run(mod.t194, root / "scratch", seed, scale, meta_mut=h_meta(mod, seed, wmeta, sha(wpath), meta_mut),
                    series_mut=t5.chain(gs, series_mut), diag_mut=t5.chain(gd, diag_mut))
    dst = root / "logs" / "t210" / f"seed{seed}"
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.move(str(d), str(dst))
    shutil.rmtree(root / "scratch")
    meta = json.loads((dst / "run.json").read_text())
    plat = dict(test="T-210", elapsed=3800.0, versions=dict(t3.VERSIONS), sources=meta["sources"])
    if plat_mut:
        plat_mut(plat)
    (dst / "platform.json").write_text(json.dumps(plat))
    return dst


def build(mod, root, seed=1, h=S_W / 0.7, *, ge=1.4, raw=True, **kw):
    """Synthetic T-191 .. T-194 records and saved scores, the T-198 mixed run and its saved score, then the T-210 run."""
    t8.build(mod.t198, root, seed=seed, raw=raw)
    assert mod.t198.main(["--root", str(root), "--seed", str(seed)]) == 0
    write_h(mod, root, seed, h, ge=ge, **kw)


def outputs(root):
    return [(root / "findings" / f"t210_seed{s}.json").exists() for s in (1, 2)]


def read(root, seed=1):
    return json.loads((root / "findings" / f"t210_seed{seed}.json").read_text())


def test_seed1_hits_oriented_mixed_over_density_only(mod, tmp_path):
    build(mod, tmp_path)
    saved = (tmp_path / "findings" / "t198_seed1.json").read_bytes()
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 0
    assert outputs(tmp_path) == [True, False] and not list((tmp_path / "findings").glob("*.tmp"))
    assert (tmp_path / "findings" / "t198_seed1.json").read_bytes() == saved
    out = read(tmp_path)
    assert out["test"] == "T-210" and out["config_differs_W_vs_H_in"] == ["d", "eta_e"]
    assert out["config"]["H"]["d"] == D_H == 0.25000000000000006 and out["config"]["W"]["d"] == 0.2
    assert out["config"]["H"]["eta_e"] == 0.0 and out["config"]["W"]["eta_e"] == 0.5
    pr = out["pressure"]
    assert pr["kappa_b"] == {"H": 0.15, "W": 0.1875} and pr["d_kappa_b"]["H"] == pr["d_kappa_b"]["W"]
    assert abs(pr["slope_H_minus_W"]) <= 2e-16
    assert out["start"]["ions_equal_W"] and out["start"]["gpu_vs_mixed"]["e"] == 3e-8
    assert out["source_check"]["control_run_json_sha256"] == sha(tmp_path / "logs" / "t198" / "seed1" / "run.json")
    assert out["inputs"]["t198_saved_score"]["path"] == "findings/t198_seed1.json"

    t_peak, idx = t5.window(mod)
    p = out["primary"]
    assert all(p["development"][lab]["passed"] and p["development"][lab]["t_peak"] == pytest.approx(t_peak)
               for lab in "HW")
    c, sh = p["comparison"], S_W / 0.7
    assert c["qe"]["total"]["W"] == pytest.approx(S_W) and c["qe"]["total"]["H"] == pytest.approx(sh)
    assert c["D"]["total"]["W"] == pytest.approx(1.5 * S_W / .4)                    # own 2d = 0.4
    assert c["D"]["total"]["H"] == pytest.approx((sh + .7 * sh) / (2 * D_H))        # own 2d = 0.5
    assert c["ge"]["magnetic"]["H"] == pytest.approx(.14 * sh)
    assert c["qe_minus_ge"]["total"]["W_minus_H"] == pytest.approx(.5 * S_W - .3 * sh)
    e = p["energy"]
    pm = t5.particle_mean(mod, idx)
    sw, s_h = S_W + pm, sh + pm
    assert e["qe_plus_particle"]["W"] == pytest.approx(sw) and e["qe_plus_particle"]["H"] == pytest.approx(s_h)
    assert e["qe_plus_particle"]["relative_change"] == pytest.approx(sw / s_h - 1) and sw < .9 * s_h
    assert e["qe_plus_anchor"]["W"] == pytest.approx(1.8 * S_W)
    assert e["qe_minus_ge_over_ge"]["W"] == pytest.approx(1.0) and e["qe_minus_ge_over_ge"]["H"] == pytest.approx(.3 / .7)
    f = p["forecasts"]
    assert f["gate"] == {"passed": True, "reasons": []}
    assert f["S_falls_gt_10pct"]["verdict"] == "HIT" and f["reduced_per_particle_rises"]["verdict"] == "HIT"
    assert "density-only" in f["S_falls_gt_10pct"]["text"]
    assert out["sign_checks"]["primary"] == out["sign_checks"]["fixed"] == {
        "S_particle": -1, "S_anchor": -1, "reduced_per_particle": 1}
    assert out["sign_checks"]["S_sign_same_across_ion_definition_and_clock"] is True
    assert out["w2_max"]["H"]["w2e"] == {"record": .04, "primary_window": .04, "fixed_span": .04}
    fx = out["fixed"]
    assert fx["descriptive"] and fx["comparison"]["D"]["total"]["H"] == pytest.approx(1.7 * sh / (2 * D_H))
    assert fx["context"]["H"]["w2i_max"]["record"] == .03 and "forecasts" not in fx
    assert out["stop_and_review"] is False
    assert out["cost"]["H_over_W_wall"] == pytest.approx(3700 / 7900)
    keys = {"combo", "series_sha256", "diagnostics_sha256", "config_check", "matched_start", "band_checks"}
    assert set(out["runs"]["H"]) == keys == set(out["runs"]["W"])
    meta = json.loads((tmp_path / "logs" / "t210" / "seed1" / "run.json").read_text())
    assert out["runs"]["H"]["matched_start"] == meta["matched_start"]
    for k in ("series", "diagnostics"):
        assert out["runs"]["H"][k + "_sha256"] == sha(tmp_path / "logs" / "t210" / "seed1" / f"{k}.npz")


def test_seed2_misses_and_seed_required(mod, tmp_path):
    build(mod, tmp_path, seed=2, h=S_W * 1.02, ge=0.95, raw=False)    # H (qe - ge)/ge = .525/.475 > W's 1.0
    with pytest.raises(SystemExit):
        mod.main(["--root", str(tmp_path)])
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 2
    assert mod.main(["--root", str(tmp_path), "--seed", "2"]) == 0
    assert outputs(tmp_path) == [False, True]
    f = read(tmp_path, 2)["primary"]["forecasts"]
    assert f["gate"]["passed"] and -.1 < f["S_falls_gt_10pct"]["relative_change"] < 0
    assert f["S_falls_gt_10pct"]["verdict"] == "MISS" and f["reduced_per_particle_rises"]["verdict"] == "MISS"


@pytest.mark.parametrize("w_of_t, reason", [
    (lambda t: np.exp(-t / 50), "no earlier minimum"),
    (lambda t: np.exp(t / 40), "peak + 130 beyond the record"),
], ids=["decay", "rising_to_end"])
def test_h_development_failure_inconclusive(mod, tmp_path, w_of_t, reason):
    build(mod, tmp_path, series_mut=lambda z: z.__setitem__("W", w_of_t(z["t"])))
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 0
    out = read(tmp_path)
    f = out["primary"]["forecasts"]
    assert out["primary"]["development"]["H"]["reason"] == reason and out["primary"]["development"]["W"]["passed"]
    if not out["primary"]["development"]["H"]["covered"]:
        assert out["sign_checks"]["primary"] is None
        assert out["sign_checks"]["S_sign_same_across_ion_definition_and_clock"] is None
    assert f["gate"]["passed"] is False and out["stop_and_review"] is True
    assert {f[k]["verdict"] for k in ("S_falls_gt_10pct", "reduced_per_particle_rises")} == {"INCONCLUSIVE"}


def test_negative_h_ge_inconclusive(mod, tmp_path):
    build(mod, tmp_path, ge=-0.5)
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 0
    f = read(tmp_path)["primary"]["forecasts"]
    assert f["gate"]["reasons"] == ["H: ge not positive"]
    assert f["S_falls_gt_10pct"]["verdict"] == f["reduced_per_particle_rises"]["verdict"] == "INCONCLUSIVE"


def _ms(k, v):
    return lambda m: m["matched_start"].__setitem__(k, v)


def _src(f):
    def g(m):
        m["sources"] = dict(m["sources"])
        f(m["sources"])
    return g


def _rename(m):
    m["matched_start"]["gpu_vs_flat"] = m["matched_start"].pop("gpu_vs_mixed")


@pytest.mark.parametrize("kw", [
    dict(meta_mut=_ms("ions_sha256", "a6" * 32)),                     # W's synthetic ions are "a7" * 32
    dict(meta_mut=_ms("reference_ions_sha256", "a8" * 32)),
    dict(meta_mut=_ms("electrons_sha256", "a9" * 32)),
    dict(meta_mut=_ms("weights_sha256", "98" * 32)),
    dict(meta_mut=_ms("control_sha256", "97" * 32)),
    dict(meta_mut=_ms("xi_max_error", 1e-12)),
    dict(meta_mut=lambda m: m["matched_start"]["gpu_vs_mixed"].update(e=1e-5)),
    dict(meta_mut=lambda m: m["matched_start"]["cpu_relative"].update(db=1e-5)),
    dict(meta_mut=_rename),
    dict(meta_mut=_ms("experiment", "T-198")),
    dict(meta_mut=lambda m: m["config"].update(d=0.25)),
    dict(meta_mut=lambda m: m["config"].update(d=0.2)),
    dict(meta_mut=lambda m: m["config"].update(eta_e=0.5)),
    dict(meta_mut=lambda m: m["config"].update(eta_i=0.5)),
    dict(meta_mut=lambda m: m["config"].update(beta=.29)),
    dict(meta_mut=lambda m: m["config_changes"].update(d=0.2)),
    dict(meta_mut=lambda m: m["config_check"].update(reference="T-194 seed1 A100")),
    dict(meta_mut=lambda m: m.update(devices=["cuda:1"])),
    dict(meta_mut=lambda m: m.update(test="T-210")),
    dict(meta_mut=_src(lambda s: s.pop("scripts/t210_density.py"))),
    dict(meta_mut=_src(lambda s: s.update({"control/run.json": "0" * 64}))),
    dict(meta_mut=_src(lambda s: s.update({"scripts/t191_diag.py": "0" * 64}))),
    dict(plat_mut=lambda p: p.update(test="T-198")),
    dict(plat_mut=lambda p: p["versions"].update(gpu="NVIDIA A100-SXM4-80GB")),
    dict(plat_mut=lambda p: p.update(elapsed=3000.0)),
    dict(diag_mut=b._bump("ge_B_my", 1e-3)),
], ids=["ions", "reference_ions", "electrons", "weights", "control", "xi_limit", "gpu_field", "cpu_field",
        "gpu_vs_flat_key", "experiment", "d_literal_025", "d_mixed", "eta_e", "eta_i", "beta", "changes_d",
        "cc_reference", "device", "run_test", "launcher_missing", "control_hash", "recorder_source", "platform_test",
        "versions", "elapsed", "band"])
def test_density_refusals_write_nothing(mod, tmp_path, kw):
    build(mod, tmp_path, **kw)
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 2
    assert outputs(tmp_path) == [False, False]


def test_added_config_changes_accepted(mod, tmp_path):
    build(mod, tmp_path, meta_mut=lambda m: m["config_changes"].update(d=D_H, eta_e=0.0, eta_i=0.0))
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 0


def _copy_w(root, d):
    w = root / "logs" / "t198" / "seed1"
    for p in ("series.npz", "diagnostics.npz"):
        shutil.copyfile(w / p, d / p)
    t3.edit_json(d / "run.json", lambda m: m.update(series_sha256=b.sha(d / "series.npz"),
                                                    diagnostics_sha256=b.sha(d / "diagnostics.npz")))


def _saved(f):
    return lambda root, d: t3.edit_json(root / "findings" / "t198_seed1.json", f)


@pytest.mark.parametrize("change", [
    lambda root, d: (root / "findings" / "t198_seed1.json").unlink(),
    _saved(lambda o: o.update(seed=2)),
    _saved(lambda o: o["primary"]["comparison"]["qe"]["total"].update(W=o["primary"]["comparison"]["qe"]["total"]["W"] * 1.001)),
    _saved(lambda o: o["runs"]["W"].update(series_sha256="0" * 64)),
    lambda root, d: (root / "logs" / "t198" / "seed1" / "series.npz").write_bytes(b"x"),
    lambda root, d: (d / "series.npz").write_bytes((d / "series.npz").read_bytes() + b"\0"),
    _copy_w,
    lambda root, d: t3.edit_json(d / "state.json", lambda s: s["matched_start"].update(seed=2)),
    lambda root, d: [f.unlink() for f in (d / "start").glob("initial-*.npz")],
    lambda root, d: (d / "platform.json").unlink(),
], ids=["t198_missing", "t198_seed", "t198_mean", "t198_hash", "mixed_series", "series_altered", "mixed_copy", "state",
        "archive", "platform_missing"])
def test_input_refusals(mod, tmp_path, change):
    build(mod, tmp_path)
    change(tmp_path, tmp_path / "logs" / "t210" / "seed1")
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 2
    assert outputs(tmp_path) == [False, False]
