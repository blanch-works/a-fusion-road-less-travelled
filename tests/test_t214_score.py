"""T-214 ion gradient (J) vs mixed T-198 (W) and density-only T-210 (H) scorer: synthetic records only (temporary
OPENTRAP_HOME, small mode arrays).  Contrasts are J - X and J/X for X = W, H."""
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
import test_t205_score as t5
import test_t210_score as t10

S_W = t10.S_W                              # T-198 synthetic mixed arm: qe = s, ge = .5 s, particle = linspace(0, 1)
S_H = S_W / 0.7                            # T-210 build default, ge factor 1.4: ge = .7 s
NEW = ("scripts/t213_diag.py", "scripts/t214_ion.py")
P_H, P_W = "S_J_over_S_H_lt_090", "S_J_over_S_W_gt_110"


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    scorer = importlib.import_module("t214_score")
    monkeypatch.setattr(scorer.t191, "N_MODES", 4)
    return scorer


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def local_new(root):
    for n in NEW:
        (root / n).parent.mkdir(parents=True, exist_ok=True)
        (root / n).write_text(f"# synthetic {n}\n")
    return {n: sha(root / n) for n in NEW}


def j_meta(mod, seed, wmeta, control_sha, new, extra):
    base = t4.h_meta(mod.t194, seed, True, None)

    def f(meta):
        base(meta)
        wms = wmeta["matched_start"]
        meta["config"].update(eta_e=0.0, eta_i=0.5)
        meta["config_check"] = {"identical": True, "reference": f"T-198 seed{seed} A100"}
        meta["wall_seconds"] = 7000.0
        meta["sources"] = dict(wmeta["sources"], **new, **{"control/run.json": control_sha})
        meta["matched_start"] = dict(
            passed=True, seed=seed, ion_ppc=512, electron_ppc=512, device="cuda:0", recipe="T-167",
            ions_sha256=wms["ions_sha256"], electrons_sha256=wms["electrons_sha256"],
            weights_sha256=wms["weights_sha256"], arrays_sha256=meta["matched_start"]["arrays_sha256"],
            experiment="T-214", gpu_vs_mixed=dict(phi=2e-8, db=1e-8, e=4e-8),
            cpu_relative=dict(phi=1e-7, db=1e-7, e=2e-7), reference_ions_sha256=wms["ions_sha256"],
            control_sha256=wms["arrays_sha256"], xi_max_error=5e-15)
        if extra:
            extra(meta)
    return f


def write_j(mod, root, seed, scale, *, meta_mut=None, series_mut=None, diag_mut=None, plat_mut=None):
    wpath = root / "logs" / "t198" / f"seed{seed}" / "run.json"
    wmeta = json.loads(wpath.read_text())
    d = b.write_run(mod.t194, root / "scratch", seed, scale,
                    meta_mut=j_meta(mod, seed, wmeta, sha(wpath), local_new(root), meta_mut),
                    series_mut=series_mut, diag_mut=diag_mut)
    dst = root / "logs" / "t214" / f"seed{seed}"
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.move(str(d), str(dst))
    shutil.rmtree(root / "scratch")
    meta = json.loads((dst / "run.json").read_text())
    plat = dict(test="T-214", elapsed=7100.0, versions=dict(t3.VERSIONS), sources=meta["sources"])
    if plat_mut:
        plat_mut(plat)
    (dst / "platform.json").write_text(json.dumps(plat))
    return dst


def build(mod, root, seed=1, j=S_W * 1.2, *, raw=True, **kw):
    """Synthetic T-191 .. T-198 records and saved scores, the T-210 run and its saved score, then the T-214 run."""
    t10.build(mod, root, seed=seed, raw=raw)
    assert mod.t210.main(["--root", str(root), "--seed", str(seed)]) == 0
    write_j(mod, root, seed, j, **kw)


def outputs(root):
    return [(root / "findings" / f"t214_seed{s}.json").exists() for s in (1, 2)]


def read(root, seed=1):
    return json.loads((root / "findings" / f"t214_seed{seed}.json").read_text())


def s_values(mod, j):
    _, idx = t5.window(mod)
    pm = t5.particle_mean(mod, idx)
    return {"J": j + pm, "W": S_W + pm, "H": S_H + pm}


def test_seed1_both_hit_three_arms(mod, tmp_path):
    build(mod, tmp_path)
    saved = {n: (tmp_path / "findings" / f"{n}_seed1.json").read_bytes() for n in ("t198", "t210")}
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 0
    assert outputs(tmp_path) == [True, False] and not list((tmp_path / "findings").glob("*.tmp"))
    assert all((tmp_path / "findings" / f"{n}_seed1.json").read_bytes() == v for n, v in saved.items())
    out = read(tmp_path)
    assert out["test"] == "T-214" and out["config_differs_J_vs_W_in"] == ["eta_e", "eta_i"]
    cf = out["config"]
    assert (cf["J"]["d"], cf["J"]["eta_e"], cf["J"]["eta_i"]) == (0.2, 0.0, 0.5)
    assert (cf["W"]["eta_e"], cf["W"]["eta_i"], cf["H"]["d"]) == (0.5, 0.0, t10.D_H)
    pr = out["pressure"]
    assert pr["kappa_b"] == {"J": 0.1875, "W": 0.1875} and pr["d_kappa_b"]["J"] == pr["d_kappa_b"]["W"]
    assert pr["total_pressure_slope_d_2_plus_eta_e_plus_eta_i"] == {"J": 0.2 * 2.5, "W": 0.2 * 2.5}
    assert pr["t210_H_vs_W"]["kappa_b"] == {"H": 0.15, "W": 0.1875}
    st = out["start"]
    assert st["markers_equal_W"] and st["markers_equal_H"] and st["gpu_vs_mixed"]["e"] == 4e-8
    assert out["source_check"]["new_files"] == {n: sha(tmp_path / n) for n in NEW}
    assert out["source_check"]["control_run_json_sha256"] == sha(tmp_path / "logs" / "t198" / "seed1" / "run.json")
    assert out["inputs"]["t210_saved_score"]["path"] == "findings/t210_seed1.json"
    assert out["inputs"]["t198_saved_score"]["path"] == "findings/t198_seed1.json"

    t_peak, _ = t5.window(mod)
    p, j = out["primary"], S_W * 1.2
    assert all(p["development"][lab]["passed"] and p["development"][lab]["t_peak"] == pytest.approx(t_peak)
               for lab in "JWH")
    a = p["arms"]
    assert a["J"]["means"]["qe"]["total"] == pytest.approx(j) and a["W"]["means"]["qe"]["total"] == pytest.approx(S_W)
    assert a["J"]["means"]["D"]["total"] == pytest.approx(1.5 * j / .4)                  # own 2d = 0.4
    assert a["H"]["means"]["D"]["total"] == pytest.approx(1.7 * S_H / (2 * t10.D_H))     # own 2d = 0.5
    assert a["J"]["means"]["qe_minus_ge"]["electric"] == pytest.approx(.4 * j)
    assert a["J"]["means"]["qe_minus_ge"]["magnetic"] == pytest.approx(.1 * j)
    s = s_values(mod, j)
    for lab in "JWH":
        assert a[lab]["energy"]["S_particle"] == pytest.approx(s[lab])
    assert a["J"]["energy"]["S_anchor"] == pytest.approx(1.8 * j)
    assert a["J"]["energy"]["R_over_ge"] == pytest.approx(1.0)
    assert a["H"]["energy"]["R_over_ge"] == pytest.approx(.3 / .7)
    c = p["contrasts"]
    assert c["J_vs_W"]["means"]["qe"]["total"]["ratio"] == pytest.approx(1.2)
    assert c["J_vs_H"]["energy"]["S_particle"]["difference"] == pytest.approx(s["J"] - s["H"])
    f = p["forecasts"]
    assert f["gate"] == {"passed": True, "reasons": []}
    assert s["J"] / s["H"] < .9 and s["J"] / s["W"] > 1.1
    assert f[P_H]["ratio"] == pytest.approx(s["J"] / s["H"]) and f[P_H]["verdict"] == "HIT"
    assert f[P_W]["ratio"] == pytest.approx(s["J"] / s["W"]) and f[P_W]["verdict"] == "HIT"
    assert "density-only" in f[P_H]["text"] and "mixed" in f[P_W]["text"]
    sg = out["sign_checks"]
    for clock in ("primary", "fixed"):
        assert sg[clock]["J_vs_W"]["S_particle"] == sg[clock]["J_vs_W"]["S_anchor"] == 1
        assert sg[clock]["J_vs_H"] == {"S_particle": -1, "S_anchor": -1, "R_over_ge": 1}
    assert sg["J_vs_W_S_sign_same_across_ion_definition_and_clock"] is True
    assert sg["J_vs_H_S_sign_same_across_ion_definition_and_clock"] is True
    assert out["w2_max"]["J"]["w2e"] == {"record": .04, "primary_window": .04, "fixed_span": .04}
    fx = out["fixed"]
    assert fx["descriptive"] and "forecasts" not in fx and set(fx["arms"]) == {"J", "W", "H"}
    assert fx["contrasts"]["J_vs_W"]["means"]["qe"]["total"]["ratio"] == pytest.approx(1.2)
    assert len(fx["bands_mean"]["J"]["qi_my"]) == 49
    assert out["stop_and_review"] is False
    co = out["cost"]
    assert co["J_over_W_wall"] == pytest.approx(7000 / 7900) and co["J_over_H_wall"] == pytest.approx(7000 / 3700)
    assert co["J_over_W_elapsed"] == pytest.approx(7100 / 8100) and co["J_over_H_elapsed"] == pytest.approx(7100 / 3800)
    t210_out = json.loads(saved["t210"])
    assert set(out["runs"]["J"]) == set(t210_out["runs"]["H"]) == set(out["runs"]["W"]) == set(out["runs"]["H"])
    meta = json.loads((tmp_path / "logs" / "t214" / "seed1" / "run.json").read_text())
    assert out["runs"]["J"]["matched_start"] == meta["matched_start"]
    for k in ("series", "diagnostics"):
        assert out["runs"]["J"][k + "_sha256"] == sha(tmp_path / "logs" / "t214" / "seed1" / f"{k}.npz")


@pytest.mark.parametrize("seed, f, verdicts", [(1, 1.02, ("HIT", "MISS")), (2, 1.5, ("MISS", "HIT"))])
def test_predictions_scored_independently(mod, tmp_path, seed, f, verdicts):
    build(mod, tmp_path, seed=seed, j=S_W * f, raw=seed == 1)
    assert mod.main(["--root", str(tmp_path), "--seed", str(3 - seed)]) == 2
    assert mod.main(["--root", str(tmp_path), "--seed", str(seed)]) == 0
    assert outputs(tmp_path) == [seed == 1, seed == 2]
    fc = read(tmp_path, seed)["primary"]["forecasts"]
    s = s_values(mod, S_W * f)
    assert fc["gate"]["passed"]
    assert fc[P_H]["ratio"] == pytest.approx(s["J"] / s["H"]) and fc[P_W]["ratio"] == pytest.approx(s["J"] / s["W"])
    assert (fc[P_H]["verdict"], fc[P_W]["verdict"]) == verdicts


def test_cli_refuses_bad_seed(mod, tmp_path):
    for argv in ([], ["--seed", "3"], ["--seed", "x"]):
        with pytest.raises(SystemExit):
            mod.main(["--root", str(tmp_path), *argv])
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 2
    assert outputs(tmp_path) == [False, False]


def _arms(**s):
    return {lab: {"energy": {"S_particle": v}} for lab, v in s.items()}


OK = {lab: {"passed": True, "reason": None} for lab in "JWH"}


def test_forecasts_strict_independent_and_gated(mod):
    f = mod.forecasts(_arms(J=.9, W=.5, H=1.0), OK)                      # J/H exactly 0.90: not below
    assert f["gate"]["passed"] and (f[P_H]["verdict"], f[P_W]["verdict"]) == ("MISS", "HIT")
    f = mod.forecasts(_arms(J=1.1, W=1.0, H=2.0), OK)                     # J/W exactly 1.10: not above
    assert (f[P_H]["verdict"], f[P_W]["verdict"]) == ("HIT", "MISS")
    for s, reason in ((dict(J=1.0, W=0.0, H=2.0), "W: S not positive"),
                      (dict(J=-1.0, W=.5, H=2.0), "J: S not positive"),
                      (dict(J=1.0, W=.5, H=-2.0), "H: S not positive")):
        f = mod.forecasts(_arms(**s), OK)
        assert f["gate"] == {"passed": False, "reasons": [reason]}
        assert f[P_H]["verdict"] == f[P_W]["verdict"] == "INCONCLUSIVE"
    f = mod.forecasts(_arms(J=1.0, W=.5, H=2.0), dict(OK, H={"passed": False, "reason": "growth below exp(6)"}))
    assert f["gate"]["reasons"] == ["H: growth below exp(6)"]
    assert f[P_H]["verdict"] == f[P_W]["verdict"] == "INCONCLUSIVE" and f[P_H]["ratio"] == .5


def test_pair_and_pressure_units(mod):
    assert mod.pair({"a": 2.0, "b": None, "c": {"x": 1.0}}, {"a": -4.0, "b": 1.0, "c": {"x": 0.0}}) == {
        "a": {"difference": 6.0, "ratio": -.5}, "b": None, "c": {"x": {"difference": 1.0, "ratio": None}}}
    w = dict(beta=.3, tau=1.0, d=.2, eta_e=.5, eta_i=0.0)
    pr = mod.pressure(dict(w, eta_e=0.0, eta_i=.5), w)
    assert pr["kappa_b"] == {"J": .1875, "W": .1875} and pr["d_kappa_b_identical"] and pr["slope_identical"]
    for j in (dict(w, eta_e=0.0, eta_i=.4), dict(w, eta_e=0.0, eta_i=.5, d=.25), dict(w, eta_i=.5)):
        with pytest.raises(mod.Invalid):
            mod.pressure(j, w)


@pytest.mark.parametrize("kw, reason", [
    (dict(series_mut=lambda z: z.__setitem__("W", np.exp(-z["t"] / 50))), "J: no earlier minimum"),
    (dict(series_mut=lambda z: z.__setitem__("W", np.exp(z["t"] / 40))), "J: peak + 130 beyond the record"),
    (dict(diag_mut=lambda z: z.__setitem__("particle", z["particle"] - 10)), "J: S not positive"),
], ids=["decay", "rising_to_end", "S_nonpositive"])
def test_j_gate_failures_inconclusive(mod, tmp_path, kw, reason):
    build(mod, tmp_path, **kw)
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 0
    out = read(tmp_path)
    f = out["primary"]["forecasts"]
    assert f["gate"] == {"passed": False, "reasons": [reason]} and out["stop_and_review"] is True
    assert f[P_H]["verdict"] == f[P_W]["verdict"] == "INCONCLUSIVE"
    assert out["primary"]["development"]["W"]["passed"] and out["primary"]["development"]["H"]["passed"]
    if not out["primary"]["development"]["J"]["covered"]:
        assert out["primary"]["arms"] is None and out["sign_checks"]["primary"] is None
        assert out["sign_checks"]["J_vs_H_S_sign_same_across_ion_definition_and_clock"] is None


def test_added_config_changes_accepted(mod, tmp_path):
    build(mod, tmp_path, meta_mut=lambda m: m["config_changes"].update(eta_e=0.0, eta_i=0.5))
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 0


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
    dict(meta_mut=_ms("ions_sha256", "a6" * 32)),
    dict(meta_mut=_ms("reference_ions_sha256", "a8" * 32)),
    dict(meta_mut=_ms("electrons_sha256", "a9" * 32)),
    dict(meta_mut=_ms("weights_sha256", "98" * 32)),
    dict(meta_mut=_ms("control_sha256", "97" * 32)),
    dict(meta_mut=_ms("xi_max_error", 1e-12)),
    dict(meta_mut=lambda m: m["matched_start"]["gpu_vs_mixed"].update(e=1e-5)),
    dict(meta_mut=lambda m: m["matched_start"]["cpu_relative"].update(db=1e-5)),
    dict(meta_mut=_rename),
    dict(meta_mut=_ms("experiment", "T-210")),
    dict(meta_mut=lambda m: m["config"].update(eta_i=0.25)),
    dict(meta_mut=lambda m: m["config"].update(eta_e=0.5)),
    dict(meta_mut=lambda m: m["config"].update(d=0.25)),
    dict(meta_mut=lambda m: m["config"].update(beta=.29)),
    dict(meta_mut=lambda m: m["config_changes"].update(eta_i=0.25)),
    dict(meta_mut=lambda m: m["config_check"].update(reference="T-210 seed1 A100")),
    dict(meta_mut=lambda m: m.update(devices=["cuda:1"])),
    dict(meta_mut=lambda m: m.update(calls=2)),
    dict(meta_mut=lambda m: m.update(test="T-214")),
    dict(meta_mut=_src(lambda s: s.pop("scripts/t214_ion.py"))),
    dict(meta_mut=_src(lambda s: s.pop("scripts/t213_diag.py"))),
    dict(meta_mut=_src(lambda s: s.update({"scripts/t213_diag.py": "0" * 64}))),
    dict(meta_mut=_src(lambda s: s.update({"scripts/t210_density.py": "f6" * 32}))),
    dict(meta_mut=_src(lambda s: s.update({"reference.json": "0" * 64}))),
    dict(meta_mut=_src(lambda s: s.update({"control/run.json": "0" * 64}))),
    dict(meta_mut=_src(lambda s: s.update({"scripts/t191_diag.py": "0" * 64}))),
    dict(plat_mut=lambda p: p.update(test="T-210")),
    dict(plat_mut=lambda p: p["versions"].update(gpu="NVIDIA A100-SXM4-80GB")),
    dict(plat_mut=lambda p: p.update(elapsed=3000.0)),
    dict(plat_mut=lambda p: p.update(sources={})),
    dict(diag_mut=b._bump("ge_B_my", 1e-3)),
], ids=["ions", "reference_ions", "electrons", "weights", "control", "xi_limit", "gpu_field", "cpu_field",
        "gpu_vs_flat_key", "experiment", "eta_i", "eta_e_kept", "d", "beta", "changes_eta_i", "cc_reference",
        "device", "calls", "run_test", "launcher_missing", "recorder_missing", "recorder_digest", "extra_source",
        "reference_json", "control_hash", "t191_diag", "platform_test", "versions", "elapsed", "platform_sources",
        "band"])
def test_ion_refusals_write_nothing(mod, tmp_path, kw):
    build(mod, tmp_path, **kw)
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 2
    assert outputs(tmp_path) == [False, False]


def _copy(test):
    def f(root, d):
        src = root / "logs" / test / "seed1"
        for p in ("series.npz", "diagnostics.npz"):
            shutil.copyfile(src / p, d / p)
        t3.edit_json(d / "run.json", lambda m: m.update(series_sha256=b.sha(d / "series.npz"),
                                                        diagnostics_sha256=b.sha(d / "diagnostics.npz")))
    return f


def _saved(f):
    return lambda root, d: t3.edit_json(root / "findings" / "t210_seed1.json", f)


def _qe(o):
    q = o["primary"]["comparison"]["qe"]["total"]
    q["W"] = q["W"] * 1.001


@pytest.mark.parametrize("change", [
    lambda root, d: (root / "findings" / "t210_seed1.json").unlink(),
    _saved(lambda o: o.update(seed=2)),
    _saved(_qe),
    _saved(lambda o: o["runs"]["H"].update(series_sha256="0" * 64)),
    lambda root, d: (root / "logs" / "t210" / "seed1" / "series.npz").write_bytes(b"x"),
    lambda root, d: (d / "series.npz").write_bytes((d / "series.npz").read_bytes() + b"\0"),
    _copy("t210"),
    _copy("t198"),
    lambda root, d: t3.edit_json(d / "state.json", lambda s: s["matched_start"].update(seed=2)),
    lambda root, d: [f.unlink() for f in (d / "start").glob("initial-*.npz")],
    lambda root, d: (d / "platform.json").unlink(),
    lambda root, d: (root / "scripts" / "t214_ion.py").write_text("# edited\n"),
    lambda root, d: (root / "scripts" / "t213_diag.py").unlink(),
], ids=["t210_missing", "t210_seed", "t210_mean", "t210_hash", "density_series", "series_altered", "density_copy",
        "mixed_copy", "state", "archive", "platform_missing", "launcher_local", "recorder_local"])
def test_input_refusals(mod, tmp_path, change):
    build(mod, tmp_path)
    change(tmp_path, tmp_path / "logs" / "t214" / "seed1")
    assert mod.main(["--root", str(tmp_path), "--seed", "1"]) == 2
    assert outputs(tmp_path) == [False, False]
