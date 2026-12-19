"""T-215 wide mixed T-203 (W) vs new wide density-only (H) scorer: synthetic records only (temporary OPENTRAP_HOME,
small mode arrays).  Orientation: W is the saved T-203 arm, H the new run; changes are W - H and W/H."""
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
import test_t203_score as t03
import test_t205_score as t5
import test_t210_score as t10

R_W = 1.3                                   # T-203 W = T-197 wide scale x 1.3 (t03.write_t203)
S_W = t7.W * R_W                            # wide mixed arm: qe = s, ge = .5 s, qi = anchor = .8 s
S_SMALL = t10.S_W                           # T-210 seed 1 mixed arm (96^2)
D_H = (0.2 * 0.1875) / 0.15
LAUNCHER = "scripts/t215_wide_density.py"
LAUNCHER_TEXT = b'"""T-215 synthetic launcher."""\n'


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    scorer = importlib.import_module("t215_score")
    monkeypatch.setattr(scorer.t191, "N_MODES", 4)
    monkeypatch.setattr(scorer.t197, "N_MODES", t7.N_MODES)
    monkeypatch.setattr(t3, "SOURCES", dict(t3.SOURCES, **{"t191_counts.py": t6.COUNTS}))
    return scorer


def write_t215(root, s, *, ge=1.0, meta_mut=None, series_mut=None, diag_mut=None, plat_mut=None):
    """T-215 H: the T-203 wide record with d = 0.2 x 0.1875 / 0.15, eta_e = 0, moments at scale s, ge x ge."""
    src, d = root / "logs" / "t203" / "seed1", root / "logs" / "t215" / "seed1"
    shutil.copytree(src, d)
    with np.load(src / "series.npz") as f:
        z = {k: f[k] for k in f.files}
    n = len(z["step"])
    z.update(b.moments(s, n))
    z["ge"], z["geb"] = z["ge"] * ge, z["geb"] * ge
    if series_mut:
        series_mut(z)
    np.savez(d / "series.npz", **z)
    ch = dict(gi_my=z["gi"], qi_my=z["qi"], ge_E_my=z["ge"] - z["geb"], qe_E_my=z["qe"] - z["qeb"],
              ge_B_my=z["geb"], qe_B_my=z["qeb"])
    diag = {k: v[:, None] * t7.PATTERN for k, v in ch.items()}
    diag.update(step=z["step"], particle=np.linspace(0, 1, n), anchor=z["qi"].copy(),
                storage=np.linspace(2, 3, n) + 2.3, work=np.full(n, .5), source=np.full(n, -.5),
                ni=np.ones((n, t7.N_MODES), complex), ne=np.full((n, t7.N_MODES), 1 - 1j))
    if diag_mut:
        diag_mut(diag)
    np.savez(d / "diagnostics.npz", **diag)
    script = root / LAUNCHER
    script.parent.mkdir(parents=True, exist_ok=True)
    script.write_bytes(LAUNCHER_TEXT)
    meta = json.loads((d / "run.json").read_text())
    wms = meta["matched_start"]
    meta["config"].update(d=D_H, eta_e=0.0)
    ms = {k: v for k, v in wms.items() if k != "gpu_vs_flat"}
    ms.update(experiment="T-215", reference_ions_sha256=wms["ions_sha256"], control_sha256=wms["arrays_sha256"],
              xi_max_error=4e-15, gpu_vs_mixed=dict(phi=1e-8, db=2e-8, e=3e-8))
    meta.update(config_check={"identical": True, "reference": "T-203 seed1 192x192"}, matched_start=ms,
                wall_seconds=26000.0, sources=dict(meta["sources"], **{LAUNCHER: b.sha(script)}),
                series_sha256=b.sha(d / "series.npz"), diagnostics_sha256=b.sha(d / "diagnostics.npz"),
                diagnostics_keys=sorted(diag),
                diagnostics_shapes={k: list(v.shape) for k, v in diag.items() if k != "step"},
                diagnostics_dtypes={k: str(v.dtype) for k, v in diag.items() if k != "step"})
    if meta_mut:
        meta_mut(meta)
    (d / "run.json").write_text(json.dumps(meta))
    (d / "state.json").write_text(json.dumps(dict(complete=True, matched_start=meta["matched_start"])))
    plat = json.loads((d / "platform.json").read_text())
    plat.update(test="T-215", elapsed=28000.0, sources=meta["sources"])
    if plat_mut:
        plat_mut(plat)
    (d / "platform.json").write_text(json.dumps(plat))
    return d


def build(mod, root, h=S_W / 0.7, *, ge=1.4, **kw):
    """T-191 .. T-198 seed 1, T-196, T-197 and T-203 with saved scores; T-210 seed 1 with its saved score; then T-215."""
    t03.build(mod.t203, root, r=R_W)
    assert mod.t203.main(["--root", str(root)]) == 0
    t10.write_h(mod.t210, root, 1, S_SMALL / 0.7, ge=1.4)
    assert mod.t210.main(["--root", str(root), "--seed", "1"]) == 0
    write_t215(root, h, ge=ge, **kw)


def out_path(root):
    return root / "findings" / "t215_seed1.json"


def read(root):
    return json.loads(out_path(root).read_text())


SAVED = ("t196_control.json", "t197_score.json", "t198_seed1.json", "t203_score.json", "t210_seed1.json")


def saved_bytes(root):
    return {n: (root / "findings" / n).read_bytes() for n in SAVED}


def means(mod):
    """Particle-moment means on the primary (own global peak) and fixed clocks; the synthetic peak is shared."""
    part = np.linspace(0, 1, len(mod.sc.STEPS))
    _, idx = t5.window(mod)
    return float(np.mean(part[idx])), float(np.mean(part[mod.comp.span_index(mod.sc.STEPS, "H")]))


def test_both_forecasts_hit_and_box_contrast_both_clocks(mod, tmp_path):
    build(mod, tmp_path)
    saved = saved_bytes(tmp_path)
    assert mod.main(["--root", str(tmp_path)]) == 0
    assert saved_bytes(tmp_path) == saved and not list((tmp_path / "findings").glob("*.tmp"))
    out = read(tmp_path)
    assert out["test"] == "T-215" and out["seed"] == 1 and out["config_differs_W_vs_H_in"] == ["d", "eta_e"]
    assert out["config"]["H"]["d"] == D_H == 0.25000000000000006 and out["config"]["W"]["d"] == 0.2
    assert out["config"]["H"]["eta_e"] == 0.0 and out["config"]["W"]["eta_e"] == 0.5
    pr = out["pressure"]
    assert pr["kappa_b"] == {"H": 0.15, "W": 0.1875} and pr["d_kappa_b"]["H"] == pr["d_kappa_b"]["W"]
    assert abs(pr["slope_H_minus_W"]) <= 2e-16
    assert out["inputs"]["t203_saved_score"]["path"] == "findings/t203_score.json"
    assert out["inputs"]["t210_saved_score"]["path"] == "findings/t210_seed1.json"
    s = out["start"]
    assert s["changed"] == [] and s["ions_equal_W"] and s["start_archive_equal_to_W"] and s["leak_equal_W"]
    assert s["gpu_vs_mixed"]["e"] == 3e-8 and s["xi_max_error"] == 4e-15
    assert s["tile_relative_max"] == pytest.approx(3.3e-3) and s["recipe"] == "T-167 x2"
    sc_ = out["source_check"]
    assert sc_["launcher_matches_local"] is True and sc_["launcher_sha256"] == b.sha(tmp_path / LAUNCHER)
    assert out["sources"] == {"lhd_box2d.py": "b1" * 32, "t191_diag.py": "d1" * 32, "t191_counts.py": t6.COUNTS}

    t_peak, _ = t5.window(mod)
    pm, pf = means(mod)
    p = out["primary"]
    assert all(p["development"][lab]["passed"] and p["development"][lab]["t_peak"] == pytest.approx(t_peak)
               for lab in "HW")
    c, sh = p["comparison"], S_W / 0.7
    assert c["qe"]["total"]["W"] == pytest.approx(S_W) and c["qe"]["total"]["H"] == pytest.approx(sh)
    assert c["D"]["total"]["W"] == pytest.approx(1.5 * S_W / .4)                    # own 2d = 0.4
    assert c["D"]["total"]["H"] == pytest.approx(1.7 * sh / (2 * D_H))              # own 2d = 0.5
    e = p["energy"]
    assert e["qe_plus_particle"]["W"] == pytest.approx(S_W + pm) and e["qe_plus_particle"]["H"] == pytest.approx(sh + pm)
    assert e["qe_plus_anchor"]["W"] == pytest.approx(1.8 * S_W)
    assert e["qe_minus_ge_over_ge"]["W"] == pytest.approx(1.0) and e["qe_minus_ge_over_ge"]["H"] == pytest.approx(.3 / .7)
    f = p["forecasts"]
    assert f["gate"] == {"passed": True, "reasons": []} and out["stop_and_review"] is False
    assert f["S_falls_gt_10pct"]["verdict"] == "HIT" and f["reduced_per_particle_rises"]["verdict"] == "HIT"
    assert "T-203" in f["S_falls_gt_10pct"]["text"] and "T-215" in f["S_falls_gt_10pct"]["text"]
    dg = p["diagnostics"]
    assert len(dg["W_minus_H"]["bands_mean"]["qe_B_my"]) == 97
    assert dg["W_minus_H"]["bands_mean"]["qe_B_my"][1] == pytest.approx(.2 * (S_W - sh) * .3)
    lw = dg["long_wave"]["channels"]["qe_B_my"]
    assert lw["W_minus_H"] == pytest.approx(lw["W"] - lw["H"]) and 0 not in dg["long_wave"]["m_y"]
    ky = np.asarray(out["ky"]["bands"])
    assert dg["long_wave"]["m_y"] == [int(i) for i in np.nonzero((ky > 0) & (ky <= 14.0))[0]]
    assert out["sign_checks"]["primary"] == out["sign_checks"]["fixed"] == {
        "S_particle": -1, "S_anchor": -1, "reduced_per_particle": 1}
    assert out["sign_checks"]["S_sign_same_across_ion_definition_and_clock"] is True
    assert out["w2_max"]["H"]["w2e"] == {"record": .04, "primary_window": .04, "fixed_span": .04}

    fx = out["fixed"]
    assert fx["descriptive"] and "forecasts" not in fx
    assert fx["comparison"]["D"]["total"]["H"] == pytest.approx(1.7 * sh / (2 * D_H))
    assert fx["energy"]["qe_plus_particle"]["H"] == pytest.approx(sh + pf)
    assert set(fx["original_development_flags"]) == {"H", "W"}

    sm = S_SMALL / 0.7
    for clock, m in (("primary", pm), ("fixed", pf)):
        x = out["box_contrast"][clock]["comparison"]
        assert x["S_particle"]["wide_ratio"] == pytest.approx((S_W + m) / (sh + m))
        assert x["S_particle"]["small_ratio"] == pytest.approx((S_SMALL + m) / (sm + m))
        assert x["S_anchor"]["wide_ratio"] == pytest.approx(.7) and x["S_anchor"]["small_ratio"] == pytest.approx(.7)
        assert abs(x["S_particle"]["wide_minus_small_ratio"]) < .01
        for k in ("S_particle", "S_anchor"):
            assert x[k]["sign_reversal"] is False and x[k]["box_sensitive"] is False
    assert out["box_contrast"]["threshold"] == .1
    assert out["box_contrast"]["small"]["forecasts"] == {"S_falls_gt_10pct": "HIT", "reduced_per_particle_rises": "HIT"}

    keys = {"combo", "series_sha256", "diagnostics_sha256", "config_check", "matched_start", "band_checks"}
    assert set(out["runs"]["H"]) == keys == set(out["runs"]["W"])
    meta = json.loads((tmp_path / "logs" / "t215" / "seed1" / "run.json").read_text())
    assert out["runs"]["H"]["matched_start"] == meta["matched_start"]
    assert out["runs"]["H"]["matched_start"]["experiment"] == "T-215"
    for k in ("series", "diagnostics"):
        assert out["runs"]["H"][k + "_sha256"] == b.sha(tmp_path / "logs" / "t215" / "seed1" / f"{k}.npz")
    assert out["cost"]["H_over_W_wall"] == pytest.approx(26 / 25)
    assert out["cost"]["H_over_W_elapsed"] == pytest.approx(28 / 27)
    assert len(out["ky"]["bands"]) == 97


def test_box_sensitive_when_wide_ratio_lower(mod, tmp_path):
    build(mod, tmp_path, h=S_W / 0.5)
    assert mod.main(["--root", str(tmp_path)]) == 0
    out = read(tmp_path)
    for clock in ("primary", "fixed"):
        x = out["box_contrast"][clock]["comparison"]
        assert x["S_anchor"]["wide_ratio"] == pytest.approx(.5)
        assert x["S_anchor"]["wide_minus_small_ratio"] == pytest.approx(-.2)
        assert x["S_anchor"]["sign_reversal"] is False and x["S_anchor"]["box_sensitive"] is True
        assert x["S_particle"]["abs_ratio_change"] >= .1 and x["S_particle"]["box_sensitive"] is True


def test_sign_reversal_flags_and_s_miss(mod, tmp_path):
    build(mod, tmp_path, h=S_W / 1.25)                # wide W above H; T-210 W below H
    assert mod.main(["--root", str(tmp_path)]) == 0
    out = read(tmp_path)
    f = out["primary"]["forecasts"]
    assert f["S_falls_gt_10pct"]["verdict"] == "MISS" and f["reduced_per_particle_rises"]["verdict"] == "HIT"
    for clock in ("primary", "fixed"):
        for k in ("S_particle", "S_anchor"):
            x = out["box_contrast"][clock]["comparison"][k]
            assert x["wide_W_minus_H"] > 0 > x["small_W_minus_H"]
            assert x["sign_reversal"] is True and x["box_sensitive"] is True
    assert out["sign_checks"]["primary"]["S_particle"] == 1


def test_h_not_covered_inconclusive_and_no_primary_contrast(mod, tmp_path):
    build(mod, tmp_path, series_mut=lambda z: z.__setitem__("W", np.exp(z["t"] / 40)))
    assert mod.main(["--root", str(tmp_path)]) == 0
    out = read(tmp_path)
    p = out["primary"]
    assert p["development"]["H"]["reason"] == "peak + 130 beyond the record" and p["development"]["W"]["passed"]
    assert p["comparison"] is None and p["forecasts"]["gate"]["passed"] is False and out["stop_and_review"] is True
    assert {p["forecasts"][k]["verdict"] for k in ("S_falls_gt_10pct", "reduced_per_particle_rises")} == {"INCONCLUSIVE"}
    assert out["box_contrast"]["primary"]["comparison"] is None
    assert out["box_contrast"]["primary"]["reason"] == "energy comparison missing for T-215"
    assert out["box_contrast"]["fixed"]["comparison"]["S_anchor"]["box_sensitive"] is False
    assert out["sign_checks"]["primary"] is None
    assert out["sign_checks"]["S_sign_same_across_ion_definition_and_clock"] is None
    assert out["w2_max"]["H"]["w2i"]["primary_window"] is None


def test_h_without_growth_inconclusive(mod, tmp_path):
    build(mod, tmp_path, series_mut=lambda z: z.__setitem__("W", np.exp(-z["t"] / 50)))
    assert mod.main(["--root", str(tmp_path)]) == 0
    out = read(tmp_path)
    f = out["primary"]["forecasts"]
    assert out["primary"]["development"]["H"]["reason"] == "no earlier minimum"
    assert f["gate"]["passed"] is False and f["S_falls_gt_10pct"]["verdict"] == "INCONCLUSIVE"
    assert out["box_contrast"]["primary"]["comparison"] is not None     # covered: described, not scored


def test_negative_h_ge_inconclusive(mod, tmp_path):
    build(mod, tmp_path, ge=-0.5)
    assert mod.main(["--root", str(tmp_path)]) == 0
    f = read(tmp_path)["primary"]["forecasts"]
    assert f["gate"]["reasons"] == ["H: ge not positive"]
    assert f["S_falls_gt_10pct"]["verdict"] == f["reduced_per_particle_rises"]["verdict"] == "INCONCLUSIVE"


def test_no_seed_or_other_arguments(mod, tmp_path):
    with pytest.raises(SystemExit):
        mod.main(["--root", str(tmp_path), "--seed", "1"])
    assert mod.main(["--root", str(tmp_path)]) == 2 and not out_path(tmp_path).exists()


def _energy(wide=None, small=None):
    def e(h, w):
        return {"H": h, "W": w, "W_minus_H": w - h}
    wide, small = wide or (1.0, .8), small or (1.0, .75)
    return ({"qe_plus_particle": e(*wide), "qe_plus_anchor": e(*wide)},
            {"qe_plus_particle": e(*small), "qe_plus_anchor": e(*small)})


@pytest.mark.parametrize("wide, small, reverse, flag", [
    ((1., .1), (1., 0.), False, True),                    # |ratio change| exactly 0.10
    ((1., .0999), (1., 0.), False, False),
    ((1., .875), (1., .75), False, True),
    ((1., .8125), (1., .75), False, False),
    ((1., 1.01), (1., .99), True, True),                  # small ratio change, opposite sign of W - H
    ((1., 1.), (1., .5), False, True),                    # zero change is not a reversal
    ((-1., -1.2), (1., .9), False, None),                 # non-positive wide S_H: no ratio
    ((-1., 0.), (1., .9), True, True),                    # ... but a reversal still flags
])
def test_box_contrast_thresholds(mod, wide, small, reverse, flag):
    x = mod.contrast(*_energy(wide, small), "fixed")["comparison"]
    for item in x.values():
        assert item["sign_reversal"] is reverse
        assert item["box_sensitive"] is flag


def test_box_contrast_missing_clock(mod):
    wide, small = _energy()
    gap = mod.contrast(wide, None, "global peak")
    assert gap["comparison"] is None and gap["reason"] == "energy comparison missing for T-210 seed 1"
    assert mod.contrast(None, None, "global peak")["reason"].endswith("T-215, T-210 seed 1")


def test_forecasts_strict_thresholds(mod):
    ok = {lab: {"passed": True, "reason": None} for lab in "HW"}

    def verdicts(sw, sh=1.0, rh=.5, rw=.6):
        e = {"qe_plus_particle": mod.t205.change({"H": sh, "W": sw}),
             "qe_minus_ge_over_ge": {"H": rh, "W": rw, "W_minus_H": None if None in (rh, rw) else rw - rh}}
        f = mod.t205.forecasts(e, ok)
        return f["S_falls_gt_10pct"]["verdict"], f["reduced_per_particle_rises"]["verdict"]

    assert verdicts(.89) == ("HIT", "HIT")
    assert verdicts(.9)[0] == "MISS"                                          # S_W = 0.90 S_H is not a fall
    assert verdicts(.89, rw=.5)[1] == "MISS"                                  # equal per-particle is no rise
    assert verdicts(.89, sh=0.0) == ("INCONCLUSIVE", "INCONCLUSIVE")
    assert verdicts(.89, rh=None) == ("INCONCLUSIVE", "INCONCLUSIVE")


def _ms(k, v):
    return lambda m: m["matched_start"].__setitem__(k, v)


def _cfg(k, v):
    return lambda m: m["config"].__setitem__(k, v)


def _src(f):
    def g(m):
        m["sources"] = dict(m["sources"])
        f(m["sources"])
    return g


def _rename(m):
    m["matched_start"]["gpu_vs_flat"] = m["matched_start"].pop("gpu_vs_mixed")


@pytest.mark.parametrize("kw", [
    dict(meta_mut=_cfg("d", 0.25)),
    dict(meta_mut=_cfg("d", 0.2)),
    dict(meta_mut=_cfg("eta_e", 0.5)),
    dict(meta_mut=_cfg("eta_e", 0)),
    dict(meta_mut=_cfg("eta_i", .1)),
    dict(meta_mut=_cfg("beta", .29)),
    dict(meta_mut=_cfg("nx", 96)),
    dict(meta_mut=lambda m: m["config_changes"].update(d=0.2)),
    dict(meta_mut=lambda m: m["config_check"].update(reference="T-197 seed1 192x192")),
    dict(meta_mut=_ms("ions_sha256", "71" * 32)),                    # the unshifted T-197 ions
    dict(meta_mut=_ms("reference_ions_sha256", "71" * 32)),
    dict(meta_mut=_ms("electrons_sha256", "75" * 32)),
    dict(meta_mut=_ms("weights_sha256", "75" * 32)),
    dict(meta_mut=_ms("control_sha256", "0" * 64)),
    dict(meta_mut=_ms("xi_max_error", 1e-12)),
    dict(meta_mut=lambda m: m["matched_start"]["gpu_vs_mixed"].update(e=1e-5)),
    dict(meta_mut=lambda m: m["matched_start"]["cpu_relative"].update(phi=1e-5)),
    dict(meta_mut=_rename),
    dict(meta_mut=lambda m: m["matched_start"].update(hash_checks={})),
    dict(meta_mut=lambda m: m["matched_start"]["tile_relative"].pop()),
    dict(meta_mut=lambda m: m["matched_start"]["tile_relative"][2].update(db=1e-2)),
    dict(meta_mut=_ms("leak_fraction", 1e-3)),
    dict(meta_mut=_ms("recipe", "T-167")),
    dict(meta_mut=_ms("experiment", "T-203")),
    dict(meta_mut=_ms("device", "cuda:1")),
    dict(meta_mut=lambda m: m.update(devices=["cuda:0", "cuda:0"])),
    dict(meta_mut=lambda m: m.update(test="T-215")),
    dict(meta_mut=lambda m: m.update(extra=1)),
    dict(meta_mut=_src(lambda s: s.update({"src/opentrap/lhd_box2d.py": "0" * 64}))),
    dict(meta_mut=_src(lambda s: s.update({"scripts/t191_diag.py": "0" * 64}))),
    dict(meta_mut=_src(lambda s: s.update({"scripts/t191_counts.py": "0" * 64}))),
    dict(meta_mut=_src(lambda s: s.pop(LAUNCHER))),
    dict(meta_mut=_src(lambda s: s.update({LAUNCHER: "0" * 64}))),
    dict(plat_mut=lambda p: p.update(test="T-203")),
    dict(plat_mut=lambda p: p["versions"].update(gpu="NVIDIA A100-SXM4-40GB, 550.54.15")),
    dict(plat_mut=lambda p: p.update(elapsed=20000.0)),
    dict(plat_mut=lambda p: p.update(extra=1)),
    dict(diag_mut=lambda z: [z.__setitem__(k, z[k][:, :49].copy())
                             for k in ("gi_my", "qi_my", "ge_E_my", "qe_E_my", "ge_B_my", "qe_B_my")]),
    dict(diag_mut=b._bump("ge_B_my", 1e-3)),
], ids=["d_literal_025", "d_mixed", "eta_e_mixed", "eta_e_int", "eta_i", "beta", "nx", "changes_d", "cc_reference",
        "ions", "reference_ions", "electrons", "weights", "control", "xi_limit", "gpu_field", "cpu_field",
        "gpu_vs_flat_key", "ms_extra", "tiles_three", "tile_limit", "leak", "recipe", "experiment", "ms_device",
        "calls", "run_test", "run_key", "solver_source", "recorder_source", "driver_source", "launcher_missing",
        "launcher_hash", "platform_test", "gpu_40gb", "elapsed", "platform_key", "bands_49", "band_closure"])
def test_density_refusals_write_nothing(mod, tmp_path, kw):
    build(mod, tmp_path, **kw)
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert not out_path(tmp_path).exists()


def test_added_config_changes_accepted(mod, tmp_path):
    build(mod, tmp_path, meta_mut=lambda m: m["config_changes"].update(d=D_H, eta_e=0.0, eta_i=0.0))
    assert mod.main(["--root", str(tmp_path)]) == 0


def _copy_w(root, d):
    w = root / "logs" / "t203" / "seed1"
    for p in ("series.npz", "diagnostics.npz"):
        shutil.copyfile(w / p, d / p)
    t3.edit_json(d / "run.json", lambda m: m.update(series_sha256=b.sha(d / "series.npz"),
                                                    diagnostics_sha256=b.sha(d / "diagnostics.npz")))


def _saved(name, f):
    return lambda root, d: t3.edit_json(root / "findings" / name, f)


def _bump_qe(o):
    o["primary"]["comparison"]["qe"]["total"]["W"] *= 1.001


@pytest.mark.parametrize("change", [
    lambda root, d: shutil.rmtree(d),
    lambda root, d: (d / "platform.json").unlink(),
    lambda root, d: (d / "series.npz").write_bytes((d / "series.npz").read_bytes() + b"\0"),
    lambda root, d: t3.edit_json(d / "state.json", lambda s: s["matched_start"].update(xi_max_error=0)),
    lambda root, d: [f.unlink() for f in (d / "start").glob("initial-*.npz")],
    _copy_w,
    lambda root, d: (root / LAUNCHER).write_bytes(LAUNCHER_TEXT + b"# changed\n"),
    lambda root, d: (root / LAUNCHER).unlink(),
    lambda root, d: (root / "findings" / "t203_score.json").unlink(),
    _saved("t203_score.json", lambda o: o.update(seed=2)),
    _saved("t203_score.json", _bump_qe),
    lambda root, d: (root / "findings" / "t210_seed1.json").unlink(),
    _saved("t210_seed1.json", lambda o: o.update(test="T-205")),
    _saved("t210_seed1.json", _bump_qe),
    lambda root, d: (root / "logs" / "t203" / "seed1" / "series.npz").write_bytes(b"x"),
    lambda root, d: (root / "logs" / "t210" / "seed1" / "series.npz").write_bytes(b"x"),
    lambda root, d: (root / "logs" / "t197" / "seed1" / "series.npz").write_bytes(b"x"),
], ids=["missing", "platform_missing", "series_altered", "state", "archive", "mixed_copy", "launcher_changed",
        "launcher_missing", "t203_missing", "t203_seed", "t203_number", "t210_missing", "t210_test", "t210_number",
        "mixed_series", "t210_series", "t197_series"])
def test_input_refusals(mod, tmp_path, change):
    build(mod, tmp_path)
    change(tmp_path, tmp_path / "logs" / "t215" / "seed1")
    assert mod.main(["--root", str(tmp_path)]) == 2
    assert not out_path(tmp_path).exists()
