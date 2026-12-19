"""T-199 eta_e = 0.5 A100 512/256 scorer: synthetic records only (temporary OPENTRAP_HOME, small mode arrays)."""
import copy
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

L_SCALE, H_SCALE = 1.26, t8.H_SCALE
W_SCALE = H_SCALE * 1.3


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    scorer = importlib.import_module("t199_score")
    monkeypatch.setattr(scorer.t191, "N_MODES", 4)
    return scorer


def run_json(root, sub, seed):
    return json.loads((root / "logs" / sub / f"seed{seed}" / "run.json").read_text())


def v_meta(mod, seed, lmeta, wmeta, extra):
    base = t3.c_meta(mod.t193, seed, True, None)

    def f(meta):
        base(meta)
        lms, wms = lmeta["matched_start"], wmeta["matched_start"]
        meta["config"]["eta_e"] = 0.5
        meta["config_check"] = {"identical": True, "reference": f"T-193 seed{seed} A100"}
        meta["wall_seconds"] = 4000.0
        meta["matched_start"] = dict(
            passed=True, seed=seed, ion_ppc=512, electron_ppc=256, device="cuda:0", recipe="T-167",
            ions_sha256=wms["ions_sha256"], electrons_sha256=lms["electrons_sha256"],
            weights_sha256=lms["weights_sha256"], arrays_sha256=meta["matched_start"]["arrays_sha256"],
            experiment="T-199", gpu_vs_flat=dict(phi=1e-8, db=2e-8, e=4e-8),
            cpu_relative=dict(phi=1e-7, db=1e-7, e=2e-7), reference_ions_sha256=lms["ions_sha256"],
            control_sha256=lms["arrays_sha256"], xi_max_error=4e-15)
        if extra:
            extra(meta)
    return f


def write_v(mod, root, seed, scale, *, meta_mut=None, series_mut=None, diag_mut=None, plat_mut=None):
    lmeta, wmeta = run_json(root, "t193", seed), run_json(root, "t198", seed)
    d = b.write_run(mod, root / "scratch", seed, scale, meta_mut=v_meta(mod, seed, lmeta, wmeta, meta_mut),
                    series_mut=series_mut, diag_mut=diag_mut)
    dst = root / "logs" / "t199" / f"seed{seed}"
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.move(str(d), str(dst))
    shutil.rmtree(root / "scratch")
    meta = json.loads((dst / "run.json").read_text())
    plat = dict(test="T-199", elapsed=4200.0, versions=dict(t3.VERSIONS), sources=meta["sources"])
    if plat_mut:
        plat_mut(plat)
    (dst / "platform.json").write_text(json.dumps(plat))
    return dst


def build(mod, root, seed=1, v=L_SCALE * 1.3, *, raw=True, **kw):
    """Synthetic T-191, T-193, T-194 and T-198 records with all saved scores, then the T-199 run of one seed."""
    t8.build(mod, root, seed=seed, w=W_SCALE, raw=raw)
    assert mod.t198.main(["--root", str(root), "--seed", str(seed)]) == 0
    write_v(mod, root, seed, v, **kw)


def outputs(root):
    return [(root / "findings" / f"t199_seed{s}.json").exists() for s in (1, 2)]


def saved_bytes(root, seed):
    return {n: (root / "findings" / f"{n}_seed{seed}.json").read_bytes() for n in ("t193", "t194", "t198")}


def test_seed1_common_fraction_hits(mod, tmp_path):
    build(mod, tmp_path)
    before = saved_bytes(tmp_path, 1)
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 0
    assert outputs(tmp_path) == [True, False] and not list((tmp_path / "findings").glob("*.tmp"))
    assert saved_bytes(tmp_path, 1) == before
    out = json.loads((tmp_path / "findings" / "t199_seed1.json").read_text())
    assert out["test"] == "T-199" and out["seed"] == 1 and out["config_differs_L_vs_V_in"] == ["eta_e"]
    assert out["config_V"] == {"eta_e": 0.5, "eta_i": 0.0}
    assert set(out["inputs"]) >= {"t198_saved_score", "t194_saved_score", "t193_saved_score", "V"}
    assert out["inputs"]["t198_saved_score"]["path"] == "findings/t198_seed1.json"
    s = out["start"]
    assert s["changed"] == ["ions"] and s["xi_max_error"] == 4e-15 and s["gpu_vs_flat"]["e"] == 4e-8
    assert isinstance(s["start_archive_equal_to_L"], bool) and isinstance(s["start_archive_equal_to_W"], bool)

    # Same fractional change at both counts: normalised changes equal, raw interaction set by the flat level.
    f = out["primary"]["forecasts"]
    q, r = f["qe_normalised_difference_lt_010"], f["reduced_normalised_difference_lt_010"]
    assert q["verdict"] == "HIT" and r["verdict"] == "HIT"
    assert q["W_minus_H_over_qe_H"] == pytest.approx(.3) and q["V_minus_L_over_qe_L"] == pytest.approx(.3)
    assert q["normalised_difference"] == pytest.approx(0, abs=1e-12)
    assert q["interaction"] == pytest.approx(.3 * (H_SCALE - L_SCALE))
    assert r["interaction"] == pytest.approx(.5 * .3 * (H_SCALE - L_SCALE))
    assert r["W_minus_H_over_qe_H"] == pytest.approx(.15) and r["normalised_difference"] == pytest.approx(0, abs=1e-12)
    c = out["primary"]["comparison"]
    assert c["qe"]["total"]["L"] == pytest.approx(L_SCALE) and c["qe"]["total"]["V"] == pytest.approx(L_SCALE * 1.3)
    assert c["qe"]["magnetic"]["V_over_L"] == pytest.approx(1.3) and c["D"]["total"]["W_over_H"] == pytest.approx(1.3)
    assert c["qe_minus_ge"]["electric"]["V_minus_L"] == pytest.approx(.4 * L_SCALE * .3)
    assert set(c) == {"D", "qe", "qi", "ge", "qe_minus_ge"}
    assert not any(c[k][p]["sign_reversal"] for k in c for p in c[k])
    sm = out["summary"]
    assert sm["sign_reversals"] == {"fixed": [], "development": []}
    assert sm["normalised_difference_ge_010"]["fixed"] == []
    assert sm["response_sensitive_to_sampling"] == {"qe": False, "qe_minus_ge": False}

    sec = out["secondary"]
    assert set(sec["development_flags"]) == {"L", "H", "W", "V"} and set(sec["windows"]) == {"L", "H", "W", "V"}
    assert sec["comparison"]["ge"]["total"]["V_over_L"] == pytest.approx(1.3)
    assert sec["matched_age_calculation"]["scored"] is False
    assert sec["matched_age_calculation"]["qe_normalised_difference_lt_010"]["verdict"] == "HIT"

    d = out["primary"]["diagnostics"]
    assert d["storage"]["W_minus_H"] == pytest.approx(-.5) and d["storage"]["V_minus_L"] == pytest.approx(0)
    assert d["storage"]["interaction"] == pytest.approx(-.5) and d["particle"]["interaction"] == 0
    band = d["bands_mean"]["qe_B_my"]
    assert band["V_minus_L"][0] == pytest.approx(.2 * L_SCALE * .3 * 1.5)
    assert band["interaction"][0] == pytest.approx(.2 * .3 * 1.5 * (H_SCALE - L_SCALE))

    cost = out["cost"]
    assert cost["V_over_L_wall"] == pytest.approx(4000 / 3900) and cost["W_over_H_wall"] == pytest.approx(7900 / 7800)
    assert cost["V_over_L_elapsed"] == pytest.approx(4200 / 4100)
    assert cost["elapsed"] == {"L": 4100.0, "H": 8000.0, "W": 8100.0, "V": 4200.0}

    runs = out["runs"]
    vms, lms, wms = runs["V"]["matched_start"], runs["L"]["matched_start"], runs["W"]["matched_start"]
    assert vms["ions_sha256"] == wms["ions_sha256"] and vms["reference_ions_sha256"] == lms["ions_sha256"]
    assert vms["electrons_sha256"] == lms["electrons_sha256"] and vms["control_sha256"] == lms["arrays_sha256"]
    assert runs["V"]["series_sha256"] == b.sha(tmp_path / "logs" / "t199" / "seed1" / "series.npz")
    assert runs["V"]["diagnostics_sha256"] == b.sha(tmp_path / "logs" / "t199" / "seed1" / "diagnostics.npz")
    assert len({r[k] for r in runs.values() for k in ("series_sha256", "diagnostics_sha256")}) == 8
    assert out["sources"] == t3.SOURCES and set(out["platform"]) == {"L", "H", "W", "V"}
    assert "no pooling" in out["caveat"] and "residual ion bias" in out["caveat"]


def test_seed2_sign_reversal_misses(mod, tmp_path):
    build(mod, tmp_path, seed=2, v=L_SCALE * .9, raw=False)
    with pytest.raises(SystemExit):
        mod.main(["--root", str(tmp_path)])                              # --seed is required
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 2       # no seed-1 inputs
    assert mod.main(["--root", str(tmp_path), "--seed", "2"]) == 0
    assert outputs(tmp_path) == [False, True]
    out = json.loads((tmp_path / "findings" / "t199_seed2.json").read_text())
    f = out["primary"]["forecasts"]["qe_normalised_difference_lt_010"]
    assert f["verdict"] == "MISS" and f["sign_reversal"] is True
    assert f["normalised_difference"] == pytest.approx(.4)
    sm = out["summary"]
    assert "qe/total" in sm["sign_reversals"]["fixed"] and "qe/total" in sm["sign_reversals"]["development"]
    assert "qe/total" in sm["normalised_difference_ge_010"]["fixed"]
    assert sm["response_sensitive_to_sampling"] == {"qe": True, "qe_minus_ge": True}
    assert sm["forecasts"] == {"qe_normalised_difference_lt_010": "MISS", "reduced_normalised_difference_lt_010": "MISS"}


def test_development_flag_failure_keeps_fixed_score(mod, tmp_path):
    def decay(z):
        z["W"] = np.exp(-z["t"] / 50)                                   # peak at the first sample: flag fails
    build(mod, tmp_path, series_mut=decay)
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 0
    out = json.loads((tmp_path / "findings" / "t199_seed1.json").read_text())
    assert out["secondary"]["development_flags"]["V"]["passed"] is False
    assert out["primary"]["forecasts"]["qe_normalised_difference_lt_010"]["verdict"] == "HIT"


def _m(qe, r):
    return {lab: {"qe": {"total": qe[i]}, "qe_minus_ge": {"total": r[i]}} for i, lab in enumerate("LHWV")}


def test_forecasts_strict_inconclusive_and_sensitivity(mod):
    inter = mod.interaction(_m((10.0, 10.0, 11.0, 10.0), (5.0, 5.0, 5.0, 5.0)))
    f = mod.forecasts(inter)                                             # exactly 0.10: MISS
    assert inter["qe"]["total"]["normalised_difference"] == .1
    assert f["qe_normalised_difference_lt_010"]["verdict"] == "MISS"
    assert f["reduced_normalised_difference_lt_010"]["verdict"] == "HIT"
    s = mod.sensitivity(inter)
    assert s["primary_quantities"]["qe"]["reaches_010"] is True and s["normalised_difference_ge_010"] == ["qe/total"]
    assert s["primary_quantities"]["qe_minus_ge"]["sensitive"] is False

    inter = mod.interaction(_m((10.0, 10.0, 10.2, 9.9), (5.0, 5.0, 5.1, 4.95)))
    f = mod.forecasts(inter)                                             # small but opposite signs
    assert f["qe_normalised_difference_lt_010"]["verdict"] == "HIT"
    assert f["qe_normalised_difference_lt_010"]["sign_reversal"] is True
    s = mod.sensitivity(inter)
    assert s["sign_reversals"] == ["qe/total", "qe_minus_ge/total"]
    assert s["primary_quantities"]["qe"]["sensitive"] is True
    assert mod.overall(s, None) == {"qe": True, "qe_minus_ge": True}

    inter = mod.interaction(_m((10.0, -1.0, 2.0, 11.0), (5.0, 5.0, 6.0, 6.0)))
    f = mod.forecasts(inter)                                             # nonpositive flat qe_H
    assert all(v["verdict"] == "INCONCLUSIVE" for v in f.values())
    s = mod.sensitivity(inter)
    assert s["primary_quantities"]["qe_minus_ge"] == dict(sign_reversal=False, normalised_difference=pytest.approx(-1.1),
                                                          reaches_010=None, sensitive=None)

    inter = mod.interaction(_m((0.0, 1.0, 2.0, 1.0), (5.0, 5.0, 6.0, 6.0)))
    assert inter["qe"]["total"]["normalised_difference"] is None and inter["qe"]["total"]["V_over_L"] is None
    assert all(v["verdict"] == "INCONCLUSIVE" for v in mod.forecasts(inter).values())

    ok = mod.sensitivity(mod.interaction(_m((1.0, 1.0, 1.2, 1.2), (.5, .5, .6, .6))))
    assert mod.overall(ok, None) == {"qe": None, "qe_minus_ge": None}
    assert mod.overall(ok, ok) == {"qe": False, "qe_minus_ge": False}
    with pytest.raises(mod.Invalid):
        bad = _m((1.0, 1.0, 1.2, 1.2), (.5, .5, .6, .6))
        bad["V"]["qe"]["magnetic"] = 1.0
        mod.interaction(bad)


def test_h_must_agree_between_saved_scores(mod, tmp_path):
    build(mod, tmp_path)
    s194 = json.loads((tmp_path / "findings" / "t194_seed1.json").read_text())
    s198 = json.loads((tmp_path / "findings" / "t198_seed1.json").read_text())
    mod.same_h(s194, s198)
    for change in (lambda o: o["primary"]["comparison"]["qe"]["total"].update(H=1.0),
                   lambda o: o["primary"]["diagnostics"]["H"]["storage"].update(mean=0.0),
                   lambda o: o["secondary"]["comparison"]["ge"]["magnetic"].update(H=1.0),
                   lambda o: o["secondary"]["development"]["H"].update(t_peak=1.0)):
        alt = copy.deepcopy(s198)
        change(alt)
        with pytest.raises(mod.Invalid):
            mod.same_h(s194, alt)


def _ms(k, v):
    return lambda m: m["matched_start"].__setitem__(k, v)


@pytest.mark.parametrize("kw", [
    dict(meta_mut=lambda m: m["matched_start"].update(ions_sha256=m["matched_start"]["reference_ions_sha256"])),
    dict(meta_mut=_ms("ions_sha256", "a8" * 32)),
    dict(meta_mut=_ms("reference_ions_sha256", "a9" * 32)),
    dict(meta_mut=_ms("electrons_sha256", t4.H_E[1])),
    dict(meta_mut=_ms("weights_sha256", "98" * 32)),
    dict(meta_mut=_ms("control_sha256", "97" * 32)),
    dict(meta_mut=_ms("xi_max_error", 1e-12)),
    dict(meta_mut=_ms("xi_max_error", -1e-16)),
    dict(meta_mut=_ms("xi_max_error", False)),
    dict(meta_mut=lambda m: m["matched_start"].pop("xi_max_error")),
    dict(meta_mut=_ms("hash_checks", {})),
    dict(meta_mut=lambda m: m["matched_start"]["gpu_vs_flat"].update(e=1e-5)),
    dict(meta_mut=lambda m: m["matched_start"]["cpu_relative"].update(phi=float("nan"))),
    dict(meta_mut=_ms("experiment", "T-198")),
    dict(meta_mut=_ms("recipe", "T-168")),
    dict(meta_mut=_ms("passed", False)),
    dict(meta_mut=_ms("electron_ppc", 512)),
    dict(meta_mut=_ms("device", "cuda:1")),
    dict(meta_mut=lambda m: m["config"].update(eta_e=1.0)),
    dict(meta_mut=lambda m: m["config"].update(eta_e=0.0)),
    dict(meta_mut=lambda m: m["config"].update(eta_i=0.5)),
    dict(meta_mut=lambda m: m["config"].update(d=.3)),
    dict(meta_mut=lambda m: m["config"].update(n_ele=m["config"]["n_ele"] * 2)),
    dict(meta_mut=lambda m: m["config_changes"].update(eta_e=1.0)),
    dict(meta_mut=lambda m: m["config_changes"].update(t_end=1.0)),
    dict(meta_mut=lambda m: m["config_changes"].pop("t_end")),
    dict(meta_mut=lambda m: m["config_check"].update(reference="T-194 seed1 A100")),
    dict(meta_mut=lambda m: m.update(devices=["cuda:1"])),
    dict(meta_mut=lambda m: m.update(devices=["cuda:0", "cuda:0"])),
    dict(meta_mut=lambda m: m.update(test="T-199")),
    dict(meta_mut=lambda m: m.update(combo="seed1_i512_e512")),
    dict(meta_mut=lambda m: m.update(electron_ppc=512)),
    dict(meta_mut=lambda m: m.update(extra=1)),
    dict(meta_mut=lambda m: m.update(sources=dict(t3.REMOTE_SOURCES, **{"scripts/t191_diag.py": "0" * 64}))),
    dict(plat_mut=lambda p: p.update(test="T-198")),
    dict(plat_mut=lambda p: p["versions"].update(gpu="NVIDIA A100-SXM4-80GB")),
    dict(plat_mut=lambda p: p["sources"].update({"reference.json": "0" * 64})),
    dict(plat_mut=lambda p: p.update(elapsed=3000.0)),
    dict(plat_mut=lambda p: p.update(extra=1)),
    dict(diag_mut=b._bump("ge_B_my", 1e-3)),
], ids=["ions_equal_L", "ions_differ_W", "reference_ions", "electrons_H", "weights", "control", "xi_limit",
        "xi_negative", "xi_bool", "xi_missing", "extra_start_key", "gpu_field", "cpu_nan", "experiment", "recipe",
        "passed", "start_electron_ppc", "start_device", "eta_e_1", "eta_e_0", "eta_i", "config", "n_ele",
        "changes_eta", "changes_t_end", "changes_missing", "cc_reference", "other_gpu", "calls", "test", "combo",
        "electron_ppc", "run_key", "recorder_source", "platform_test", "versions", "platform_sources", "elapsed",
        "platform_key", "band"])
def test_v_refusals_write_nothing(mod, tmp_path, kw):
    build(mod, tmp_path, **kw)
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 2
    assert outputs(tmp_path) == [False, False]


def test_added_eta_config_changes_accepted(mod, tmp_path):
    build(mod, tmp_path, meta_mut=lambda m: m["config_changes"].update(eta_e=0.5, eta_i=0.0))
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 0


def _copy_from(sub):
    def f(root, d):
        src = root / "logs" / sub / "seed1"
        for p in ("series.npz", "diagnostics.npz"):
            shutil.copyfile(src / p, d / p)
        t3.edit_json(d / "run.json", lambda m: m.update(series_sha256=b.sha(d / "series.npz"),
                                                        diagnostics_sha256=b.sha(d / "diagnostics.npz")))
    return f


def _saved(name, f):
    return lambda root, d: t3.edit_json(root / "findings" / f"{name}_seed1.json", f)


@pytest.mark.parametrize("change", [
    lambda root, d: (root / "findings" / "t198_seed1.json").unlink(),
    _saved("t198", lambda o: o.update(seed=2)),
    _saved("t198", lambda o: o["primary"]["comparison"]["qe"]["total"].update(W=o["primary"]["comparison"]["qe"]["total"]["W"] * 1.001)),
    _saved("t198", lambda o: o["runs"]["W"].update(series_sha256="0" * 64)),
    _saved("t194", lambda o: o["primary"]["comparison"]["qe"]["total"].update(L=1.0)),
    _saved("t193", lambda o: o["runs"]["C"].update(series_sha256="0" * 64)),
    lambda root, d: (root / "logs" / "t198" / "seed1" / "series.npz").write_bytes(b"x"),
    lambda root, d: (root / "logs" / "t193" / "seed1" / "platform.json").unlink(),
    lambda root, d: t3.edit_json(root / "logs" / "t198" / "seed1" / "platform.json", lambda p: p.update(elapsed=1e4)),
    lambda root, d: shutil.rmtree(d),
    lambda root, d: (d / "platform.json").unlink(),
    lambda root, d: (d / "series.npz").write_bytes((d / "series.npz").read_bytes() + b"\0"),
    _copy_from("t193"),
    _copy_from("t194"),
    _copy_from("t198"),
    lambda root, d: t3.edit_json(d / "state.json", lambda s: s["matched_start"].update(seed=2)),
    lambda root, d: t3.edit_json(d / "state.json", lambda s: s.update(complete=False)),
    lambda root, d: [f.unlink() for f in (d / "start").glob("initial-*.npz")],
], ids=["t198_missing", "t198_seed", "t198_mean", "t198_hash", "t194_mean", "t193_hash", "W_series", "L_platform",
        "W_elapsed", "V_missing", "V_platform_missing", "V_series_altered", "V_copies_L", "V_copies_H", "V_copies_W",
        "V_state", "V_incomplete", "V_archive"])
def test_input_refusals(mod, tmp_path, change):
    build(mod, tmp_path)
    change(tmp_path, tmp_path / "logs" / "t199" / "seed1")
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 2
    assert outputs(tmp_path) == [False, False]
