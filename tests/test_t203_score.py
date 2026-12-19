"""T-203 wide-box gradient scorer: synthetic records only (temporary OPENTRAP_HOME, small mode arrays)."""
import importlib
import json
import shutil
from pathlib import Path

import numpy as np
import pytest

import test_t191_score as b
import test_t193_score as t3
import test_t196_score as t6
import test_t197_score as t7
import test_t198_score as t8

C = t7.W                                                            # T-197 wide-box scale = T-203 control
SMALL = t8.H_SCALE * 1.3                                            # T-198 seed 1 W; (W - H)/qe_H = 0.3 for qe


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    scorer = importlib.import_module("t203_score")
    monkeypatch.setattr(scorer.t191, "N_MODES", 4)
    monkeypatch.setattr(scorer.t197, "N_MODES", t7.N_MODES)
    monkeypatch.setattr(t3, "SOURCES", dict(t3.SOURCES, **{"t191_counts.py": t6.COUNTS}))
    return scorer


def write_t203(root, r, *, meta_mut=None, series_mut=None, diag_mut=None, plat_mut=None):
    """T-203 W: the T-197 wide-box record with eta_e = 0.5 and moments x r."""
    src, d = root / "logs" / "t197" / "seed1", root / "logs" / "t203" / "seed1"
    shutil.copytree(src, d)
    with np.load(src / "series.npz") as f:
        z = {k: f[k] for k in f.files}
    n = len(z["step"])
    z.update(b.moments(C * r, n))
    if series_mut:
        series_mut(z)
    np.savez(d / "series.npz", **z)
    ch = dict(gi_my=z["gi"], qi_my=z["qi"], ge_E_my=z["ge"] - z["geb"], qe_E_my=z["qe"] - z["qeb"],
              ge_B_my=z["geb"], qe_B_my=z["qeb"])
    diag = {k: v[:, None] * t7.PATTERN for k, v in ch.items()}
    diag.update(step=z["step"], particle=np.linspace(0, 1, n), anchor=z["qi"].copy(),
                storage=np.linspace(2, 3, n) + 1.9, work=np.full(n, .5), source=np.full(n, -.5),
                ni=np.ones((n, t7.N_MODES), complex), ne=np.full((n, t7.N_MODES), 1 - 1j))
    if diag_mut:
        diag_mut(diag)
    np.savez(d / "diagnostics.npz", **diag)
    meta = json.loads((d / "run.json").read_text())
    cms = meta["matched_start"]
    meta["config"]["eta_e"] = 0.5
    ms = dict(cms, experiment="T-203", ions_sha256="74" * 32, reference_ions_sha256=cms["ions_sha256"],
              control_sha256=cms["arrays_sha256"], xi_max_error=3e-15, gpu_vs_flat=dict(phi=1e-8, db=2e-8, e=3e-8))
    meta.update(config_check={"identical": True, "reference": "T-197 seed1 192x192"}, matched_start=ms,
                wall_seconds=25000.0, series_sha256=b.sha(d / "series.npz"),
                diagnostics_sha256=b.sha(d / "diagnostics.npz"), diagnostics_keys=sorted(diag),
                diagnostics_shapes={k: list(v.shape) for k, v in diag.items() if k != "step"},
                diagnostics_dtypes={k: str(v.dtype) for k, v in diag.items() if k != "step"})
    if meta_mut:
        meta_mut(meta)
    (d / "run.json").write_text(json.dumps(meta))
    (d / "state.json").write_text(json.dumps(dict(complete=True, matched_start=meta["matched_start"])))
    plat = json.loads((d / "platform.json").read_text())
    plat.update(test="T-203", elapsed=27000.0)
    if plat_mut:
        plat_mut(plat)
    (d / "platform.json").write_text(json.dumps(plat))
    return d


def build(mod, root, r=1.3, **kw):
    """T-191/T-193/T-194/T-198 seed 1 with saved scores, the T-196 control (saved), T-197 (saved), then T-203."""
    t8.build(mod.t198, root, seed=1, w=SMALL)
    assert mod.t198.main(["--root", str(root), "--seed", "1"]) == 0
    t6.write_control(mod.t196, root)
    assert mod.t196.main(["--root", str(root), "--control-only"]) == 0
    t7.write_wide(mod.t197, root)
    assert mod.t197.main(["--root", str(root)]) == 0
    write_t203(root, r, **kw)


def out_path(root):
    return root / "findings" / "t203_score.json"


def saved_bytes(root):
    return {n: (root / "findings" / n).read_bytes() for n in ("t196_control.json", "t197_score.json", "t198_seed1.json")}


def test_matched_response_both_clocks(mod, tmp_path):
    build(mod, tmp_path)
    saved = saved_bytes(tmp_path)
    assert mod.main(["--root", str(tmp_path)]) == 0
    assert saved_bytes(tmp_path) == saved and not list((tmp_path / "findings").glob("*.tmp"))
    out = json.loads(out_path(tmp_path).read_text())
    assert out["test"] == "T-203" and out["seed"] == 1 and out["config_differs_C_vs_W_in"] == ["eta_e"]
    assert out["config_W"] == {"eta_e": .5, "eta_i": 0.0}
    assert out["inputs"]["t197_saved_score"]["path"] == "findings/t197_score.json"
    assert out["inputs"]["t198_saved_score"]["path"] == "findings/t198_seed1.json"
    f = out["primary"]["forecasts"]
    assert {k: v["verdict"] for k, v in f.items()} == {
        "D_drops": "MISS", "qe_rises": "HIT", "reduced_rise_gt_010_flat_qe": "HIT", "cancelled_fraction_rises": "MISS"}
    assert f["reduced_rise_gt_010_flat_qe"]["increase_over_C_qe"] == pytest.approx(.15)
    assert f["cancelled_fraction_rises"]["C"] == pytest.approx(-.25) and f["cancelled_fraction_rises"]["W"] == pytest.approx(-.25)
    c = out["primary"]["comparison"]
    assert c["qe"]["total"]["W_over_C"] == pytest.approx(1.3) and c["qe"]["total"]["C"] == pytest.approx(C)
    assert c["qe"]["magnetic"]["W_minus_C"] == pytest.approx(.2 * C * .3)
    assert out["secondary"]["comparison"]["qe"]["total"]["W_over_C"] == pytest.approx(1.3)
    d = out["primary"]["diagnostics"]
    assert len(d["W_minus_C"]["bands_mean"]["qe_B_my"]) == 97
    assert d["W_minus_C"]["bands_mean"]["qe_B_my"][1] == pytest.approx(.2 * C * .3 * .3)
    assert d["W_minus_C"]["storage"]["mean"] == pytest.approx(0, abs=1e-12)
    for clock in ("fixed", "development"):
        x = out["box_contrast"][clock]["comparison"]
        assert x["qe"]["wide_normalised"] == pytest.approx(.3) and x["qe"]["small_normalised"] == pytest.approx(.3)
        assert x["qe_minus_ge"]["wide_normalised"] == pytest.approx(.15)
        assert x["qe_minus_ge"]["small_normalised"] == pytest.approx(.15)
        assert x["qe"]["same_sign"] is True and x["qe"]["box_sensitive"] is False
        assert x["qe_minus_ge"]["box_sensitive"] is False
    assert out["box_contrast"]["threshold"] == .1
    s = out["start"]["W"]
    assert s["changed"] == ["ions"] and s["xi_max_error"] == 3e-15 and s["start_archive_equal_to_C"] is True
    assert s["gpu_vs_flat"]["e"] == 3e-8 and s["tile_relative_max"] == pytest.approx(3.3e-3)
    w = out["runs"]["W"]
    assert w["matched_start"]["experiment"] == "T-203" and w["matched_start"]["reference_ions_sha256"] == "71" * 32
    assert w["series_sha256"] != out["runs"]["C"]["series_sha256"] and len(w["diagnostics_sha256"]) == 64
    assert out["cost"]["W_over_C_wall"] == pytest.approx(25 / 24)
    assert out["cost"]["W_over_C_elapsed"] == pytest.approx(27 / 26)
    assert out["sources"]["W"] == out["sources"]["C"]


def test_box_sensitive_when_wide_response_larger(mod, tmp_path):
    build(mod, tmp_path, r=1.6)
    assert mod.main(["--root", str(tmp_path)]) == 0
    x = json.loads(out_path(tmp_path).read_text())["box_contrast"]["fixed"]["comparison"]
    assert x["qe"]["wide_minus_small"] == pytest.approx(.3) and x["qe"]["box_sensitive"] is True
    assert x["qe_minus_ge"]["wide_minus_small"] == pytest.approx(.15) and x["qe_minus_ge"]["box_sensitive"] is True


def test_reversed_response(mod, tmp_path):
    build(mod, tmp_path, r=.8)
    assert mod.main(["--root", str(tmp_path)]) == 0
    out = json.loads(out_path(tmp_path).read_text())
    assert {k: v["verdict"] for k, v in out["primary"]["forecasts"].items()} == {
        "D_drops": "HIT", "qe_rises": "MISS", "reduced_rise_gt_010_flat_qe": "MISS", "cancelled_fraction_rises": "MISS"}
    x = out["box_contrast"]["fixed"]["comparison"]["qe"]
    assert x["wide_normalised"] == pytest.approx(-.2) and x["same_sign"] is False and x["box_sensitive"] is True


def test_cancelled_fraction_rises(mod, tmp_path):
    build(mod, tmp_path, series_mut=lambda z: z.update(qeb=z["qeb"] * .5))
    assert mod.main(["--root", str(tmp_path)]) == 0
    f = json.loads(out_path(tmp_path).read_text())["primary"]["forecasts"]["cancelled_fraction_rises"]
    assert f["W"] == pytest.approx(-.1 / .9) and f["verdict"] == "HIT"


def _fixed(dc=1.0, dw=1.0, qc=1.0, qw=1.0, rc=.5, rw=.5, ec=.8, ew=.8, bc=.2, bw=.2):
    return {"D": {"total": {"C": dc, "W": dw}},
            "qe": {"total": {"C": qc, "W": qw}, "electric": {"C": ec, "W": ew}, "magnetic": {"C": bc, "W": bw}},
            "qe_minus_ge": {"total": {"C": rc, "W": rw}}}


def _verdicts(mod, **kw):
    return [v["verdict"] for v in mod.forecasts(_fixed(**kw)).values()]


def test_forecasts_strict(mod):
    assert _verdicts(mod) == ["MISS"] * 4                                      # no change is no hit
    assert _verdicts(mod, dw=.999, qw=1.001, rw=.6001, bw=-.1) == ["HIT"] * 4
    assert _verdicts(mod, rw=.6)[2] == "MISS"                                  # exactly 0.1 qe_C
    assert _verdicts(mod, dc=0.0, qc=-1.0, ec=0.0) == ["INCONCLUSIVE"] * 4
    assert _verdicts(mod, ew=-1e-9)[3] == "INCONCLUSIVE"
    assert _verdicts(mod, qc=0.0, qw=1.0)[1:3] == ["INCONCLUSIVE", "INCONCLUSIVE"]


def test_contrast(mod):
    wide = {"qe": {"total": {"C": 2.0, "W_minus_C": .2}}, "qe_minus_ge": {"total": {"W_minus_C": -.1}}}
    small = {"qe": {"total": {"H": 1.0, "W_minus_H": .3}}, "qe_minus_ge": {"total": {"W_minus_H": .01}}}
    x = mod.contrast(wide, small, "fixed")["comparison"]
    assert x["qe"]["wide_normalised"] == pytest.approx(.1) and x["qe"]["wide_minus_small"] == pytest.approx(-.2)
    assert x["qe"]["box_sensitive"] is True and x["qe"]["same_sign"] is True
    assert x["qe_minus_ge"]["sign_reversal"] is True and x["qe_minus_ge"]["box_sensitive"] is True
    wide["qe"]["total"]["C"] = 0.0
    assert mod.contrast(wide, small, "fixed")["comparison"]["qe"]["box_sensitive"] is None
    gap = mod.contrast(None, small, "development")
    assert gap["comparison"] is None and "T-203" in gap["reason"]


@pytest.mark.parametrize("w,s,reverse,flag", [
    (.01, -.02, True, True), (-.01, .02, True, True),
    (0., .099, False, False), (.1, 0., False, True), (-.101, 0., False, True),
])
def test_box_contrast_thresholds(mod, w, s, reverse, flag):
    wide = {k: {"total": {"C": 1., "W_minus_C": w}} for k in mod.CONTRAST}
    small = {k: {"total": {"H": 1., "W_minus_H": s}} for k in mod.CONTRAST}
    for item in mod.contrast(wide, small, "fixed")["comparison"].values():
        assert item["sign_reversal"] is reverse
        assert item["box_sensitive"] is flag


def _ms(k, v):
    return lambda m: m["matched_start"].__setitem__(k, v)


def _cfg(k, v):
    return lambda m: m["config"].__setitem__(k, v)


@pytest.mark.parametrize("kw", [
    dict(meta_mut=_cfg("eta_e", 0.0)),
    dict(meta_mut=_cfg("eta_e", .25)),
    dict(meta_mut=_cfg("eta_i", .1)),
    dict(meta_mut=_cfg("d", .3)),
    dict(meta_mut=_cfg("nx", 96)),
    dict(meta_mut=lambda m: m["config_changes"].update(eta_e=.5)),
    dict(meta_mut=lambda m: m["config_check"].update(reference="T-196 seed1 96x96")),
    dict(meta_mut=lambda m: m["matched_start"].pop("xi_max_error")),
    dict(meta_mut=lambda m: m["matched_start"].update(hash_checks={})),
    dict(meta_mut=_ms("xi_max_error", 1e-12)),
    dict(meta_mut=lambda m: m["matched_start"]["gpu_vs_flat"].update(e=1e-5)),
    dict(meta_mut=lambda m: m["matched_start"]["cpu_relative"].update(phi=1e-5)),
    dict(meta_mut=_ms("ions_sha256", "71" * 32)),
    dict(meta_mut=_ms("reference_ions_sha256", "74" * 32)),
    dict(meta_mut=_ms("electrons_sha256", "75" * 32)),
    dict(meta_mut=_ms("weights_sha256", "75" * 32)),
    dict(meta_mut=_ms("control_sha256", "0" * 64)),
    dict(meta_mut=_ms("recipe", "T-167")),
    dict(meta_mut=_ms("experiment", "T-197")),
    dict(meta_mut=_ms("device", "cuda:1")),
    dict(meta_mut=lambda m: m["matched_start"]["tile_relative"].pop()),
    dict(meta_mut=_ms("leak_fraction", 1e-3)),
    dict(meta_mut=lambda m: m.update(devices=["cuda:0", "cuda:0"])),
    dict(meta_mut=lambda m: m.update(test="T-203")),
    dict(meta_mut=lambda m: m.update(extra=1)),
    dict(meta_mut=lambda m: m["sources"].update({"src/opentrap/lhd_box2d.py": "0" * 64})),
    dict(plat_mut=lambda p: p.update(test="T-197")),
    dict(plat_mut=lambda p: p["versions"].update(gpu="NVIDIA A100-SXM4-40GB, 550.54.15")),
    dict(plat_mut=lambda p: p.update(elapsed=20000.0)),
    dict(diag_mut=lambda z: [z.__setitem__(k, z[k][:, :49].copy())
                             for k in ("gi_my", "qi_my", "ge_E_my", "qe_E_my", "ge_B_my", "qe_B_my")]),
    dict(diag_mut=b._bump("qe_B_my", 1e-3)),
], ids=["eta_e_flat", "eta_e_value", "eta_i", "config", "nx", "config_changes", "cc_reference", "ms_missing",
        "ms_extra", "xi", "gpu_vs_flat", "cpu_field", "ions_equal_C", "reference_ions", "electrons", "weights",
        "control_sha", "recipe", "experiment", "ms_device", "tiles_three", "leak", "calls", "test", "run_key",
        "solver_source", "platform_test", "gpu_40gb", "elapsed", "bands_49", "band_closure"])
def test_refusals_write_nothing(mod, tmp_path, kw):
    build(mod, tmp_path, **kw)
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert not out_path(tmp_path).exists()


def _copy_series(root, d):
    shutil.copyfile(root / "logs" / "t197" / "seed1" / "series.npz", d / "series.npz")
    t3.edit_json(d / "run.json", lambda m: m.update(series_sha256=b.sha(d / "series.npz")))


def _saved(name, f):
    return lambda root, d: t3.edit_json(root / "findings" / name, f)


@pytest.mark.parametrize("change", [
    lambda root, d: shutil.rmtree(d),
    lambda root, d: (d / "platform.json").unlink(),
    lambda root, d: (d / "series.npz").write_bytes((d / "series.npz").read_bytes() + b"\0"),
    lambda root, d: t3.edit_json(d / "state.json", lambda s: s["matched_start"].update(xi_max_error=0)),
    lambda root, d: [f.unlink() for f in (d / "start").glob("initial-*.npz")],
    _copy_series,
    lambda root, d: (root / "findings" / "t197_score.json").unlink(),
    _saved("t197_score.json", lambda o: o["primary"]["comparison"]["qe"]["total"].update(
        W=o["primary"]["comparison"]["qe"]["total"]["W"] * 1.001)),
    lambda root, d: (root / "findings" / "t198_seed1.json").unlink(),
    _saved("t198_seed1.json", lambda o: o["primary"]["comparison"]["qe"]["total"].update(
        W=o["primary"]["comparison"]["qe"]["total"]["W"] * 1.001)),
    lambda root, d: (root / "logs" / "t197" / "seed1" / "series.npz").write_bytes(b"x"),
], ids=["missing", "platform_missing", "series_altered", "state", "archive", "control_series_copy",
        "t197_missing", "t197_number", "t198_missing", "t198_number", "control_series_altered"])
def test_input_refusals(mod, tmp_path, change):
    build(mod, tmp_path)
    change(tmp_path, tmp_path / "logs" / "t203" / "seed1")
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert not out_path(tmp_path).exists()
