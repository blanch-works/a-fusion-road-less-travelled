"""T-211 density-only L (d = 0.16, 130,500 steps) vs local T-192 seed 1 H (d = 0.20) scorer: synthetic records only
(temporary OPENTRAP_HOME, small mode arrays).

The synthetic T-191 records, the H 512/512 seed 1 run and the saved T-192 seed-1 score come from the T-191 and T-192
test helpers; H also carries sources and paths, as the real run.json does.  L is written beside it on the 1501-sample
grid with the same W shape (peak at t = 100), moments scaled by L_SCALE and the ion particle moment step / 87,000, so
the particle term matches H's at equal samples.  Orientation L over H."""
import hashlib
import importlib
import json
import shutil
from pathlib import Path

import numpy as np
import pytest

import test_t191_score as b
import test_t192_score as t2

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
N_L = 1500 * 87
H_SCALE, L_SCALE = 1.5, 0.6
L_IONS = "15" * 32                                    # H synthetic ions are "11" * 32
LAUNCHER = "f7" * 32
H_SOURCES = {"t172_dense_run.py": "a0" * 32, "lhd_box2d.py": "a1" * 32, "t191_counts.py": "a2" * 32,
             "t191_diag.py": "a3" * 32, "t190_donors.json": "a4" * 32}
A100 = 0.5568110025670224
FORECASTS = ("S_ratio_below_070", "A100_ratio_within_15pct")


def _patch(mp, home):
    mp.setenv("OPENTRAP_HOME", str(home))
    mp.syspath_prepend(str(SCRIPTS))
    scorer = importlib.import_module("t211_score")
    mp.setattr(scorer.t191, "N_MODES", 4)
    return scorer


def h_extra(meta):
    meta["sources"] = dict(H_SOURCES)
    meta["paths"] = {k: f"synthetic/{k}" for k in ("series", "diagnostics", "state", "start")}


def build_parent(scorer, root):
    """T-191 synthetic records and score, H 512/512 seed 1 with sources and paths, saved T-192 seed-1 score."""
    t2.build(scorer.t192, root, h1=H_SCALE, with_h2=False, meta_mut=h_extra)
    assert scorer.t192.main(["--root", str(root), "--seed1-only"]) == 0


@pytest.fixture(scope="module")
def parent(tmp_path_factory):
    root = tmp_path_factory.mktemp("t211_parent")
    with pytest.MonkeyPatch.context() as mp:
        build_parent(_patch(mp, root / "home"), root)
    return root


@pytest.fixture
def mod(monkeypatch, tmp_path):
    return _patch(monkeypatch, tmp_path / "home")


@pytest.fixture
def root(parent, mod, tmp_path):
    r = tmp_path / "root"
    shutil.copytree(parent, r, ignore=shutil.ignore_patterns("home"))
    return r


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def h_dir(root):
    return root / "logs" / "t191" / "seed1_i512_e512"


def write_l(mod, root, scale=L_SCALE, *, series_mut=None, diag_mut=None, meta_mut=None, state_mut=None,
            parent=False):
    src, dst = h_dir(root), root / "logs" / "t211" / "seed1"
    (dst / "start").mkdir(parents=True)
    hmeta = json.loads((src / "run.json").read_text())
    dt = hmeta["dt"]
    steps = np.arange(0, N_L + 1, 87, dtype=np.int64)
    n, t = len(steps), steps * dt
    z = dict(step=steps, t=t, W=b.w_of(t), w2i=np.full(n, .05), w2e=np.full(n, .06), phi=np.ones(n),
             kys=np.tile([1.0, 3.0, 0.0], (n, 1)), ky=np.array([0.0, 1.0, 2.0]), **b.moments(scale, n))
    diag = dict(step=steps.copy(), **b.diagnostics(z, n, mod.t191.N_MODES))
    diag["particle"] = steps / 87000
    if series_mut:
        series_mut(z)
    if diag_mut:
        diag_mut(diag)
    np.savez(dst / "series.npz", **z)
    np.savez(dst / "diagnostics.npz", **diag)
    arch = dst / "start" / "tmp.npz"
    np.savez(arch, phi_hat=np.ones(3) * 7)
    digest = sha(arch)
    arch.replace(dst / "start" / f"initial-{digest}.npz")
    hms = hmeta["matched_start"]
    ms = {k: v for k, v in hms.items() if k != "t169_relative"}
    ms.update(ions_sha256=L_IONS, arrays_sha256=digest, experiment="T-211",
              gpu_vs_local=dict(phi=1e-8, db=2e-8, e=3e-8),
              reference_ions_sha256=hms["ions_sha256"], control_sha256=hms["arrays_sha256"], xi_max_error=4e-15)
    meta = json.loads(json.dumps(hmeta))
    t_end = N_L * dt
    meta["config"].update(d=0.16, t_end=t_end)
    meta["config_changes"]["t_end"] = t_end
    meta.update(test="T-211", n_steps=N_L, n_samples=n,
                config_check=dict(identical=True, reference="T-192 seed1 local"),
                matched_start=ms, devices=["cuda:0"], calls=1, wall_seconds=4000.0,
                series_sha256=sha(dst / "series.npz"), diagnostics_sha256=sha(dst / "diagnostics.npz"),
                diagnostics_shapes={k: list(v.shape) for k, v in diag.items() if k != "step"},
                sources=dict(hmeta["sources"], **{mod.LAUNCHER: LAUNCHER, mod.PARENT_RUN: sha(src / "run.json"),
                                                  mod.SAVED_T192: sha(root / "findings" / "t192_seed1.json")}))
    if meta_mut:
        meta_mut(meta)
    (dst / "run.json").write_text(json.dumps(meta))
    state = dict(complete=True, matched_start=json.loads(json.dumps(meta["matched_start"])))
    if state_mut:
        state_mut(state)
    (dst / "state.json").write_text(json.dumps(state))
    if parent:
        (dst / "parent").mkdir()
        shutil.copyfile(src / "run.json", dst / "parent" / "run.json")
    return dst


def run(mod, root):
    return mod.main([], root=root)


def written(root):
    return (root / "findings" / "t211_seed1.json").exists()


def read(root):
    return json.loads((root / "findings" / "t211_seed1.json").read_text())


def window_idx(t, j):
    """Independent window: t[j] + [30, 130] inclusive, first 8 x floor(n/8) samples."""
    sel = np.nonzero((t >= t[j] + 30) & (t <= t[j] + 130))[0]
    return sel[: len(sel) // 8 * 8]


def grids(mod):
    th = np.arange(0, 1000 * 87 + 1, 87) * mod.sc.DT
    tl = np.arange(0, N_L + 1, 87) * mod.sc.DT
    return th, tl


def expected_s(mod, l_scale=L_SCALE, l_peak=100.0):
    th, tl = grids(mod)
    ih = window_idx(th, int(np.argmax(b.w_of(th))))
    il = window_idx(tl, int(np.argmax(b.w_of(tl, peak=l_peak))))
    s_h = H_SCALE + float(np.mean(np.linspace(0, 1, 1001)[ih]))
    s_l = l_scale + float(np.mean((np.arange(0, N_L + 1, 87) / 87000)[il]))
    return s_h, s_l, ih, il


# ------------------------------------------------------------------------------------------------ happy path

def test_density_only_scored_at_own_peaks_both_hit(mod, root):
    write_l(mod, root)
    saved = (root / "findings" / "t192_seed1.json").read_bytes()
    hrun = (h_dir(root) / "run.json").read_bytes()
    assert run(mod, root) == 0 and written(root) and not list((root / "findings").glob("*.tmp"))
    assert (root / "findings" / "t192_seed1.json").read_bytes() == saved
    assert (h_dir(root) / "run.json").read_bytes() == hrun
    out = read(root)
    assert out["test"] == "T-211" and out["seed"] == 1 and out["config_differs_H_vs_L_in"] == ["d", "t_end"]
    assert out["inputs"]["t192_saved_score"] == {"path": "findings/t192_seed1.json", "sha256": sha(
        root / "findings" / "t192_seed1.json")}
    assert out["t192_check"]["saved_agrees"] is True
    assert out["config"]["H"]["d"] == 0.2 and out["config"]["L"]["d"] == 0.16
    assert out["config"]["L"]["eta_e"] == out["config"]["L"]["eta_i"] == 0.0
    assert out["config"]["L"]["total_pressure_slope_d_2_plus_eta_e"] == 0.32
    pr = out["pressure"]
    assert pr["kappa_b"] == {"H": 0.15, "L": 0.15}
    assert pr["d_kappa_b"] == {"H": 0.2 * 0.15, "L": 0.16 * 0.15}
    assert out["record"]["L"]["n_samples"] == 1501 and out["record"]["H"]["n_samples"] == 1001
    st = out["start"]
    assert st["ions_differ_from_H"] and st["reference_ions_equal_H_ions"] and st["electrons_equal_H"]
    assert st["gpu_vs_local"]["e"] == 3e-8 and st["xi_max_error"] == 4e-15 and st["start_archive_equal_to_H"] is False
    sc_ = out["source_check"]
    assert sc_["parent_run_json_sha256"] == sha(h_dir(root) / "run.json")
    assert sc_["t192_seed1_sha256"] == sha(root / "findings" / "t192_seed1.json")
    assert sc_["parent_run_json"].startswith("not present") and sc_["launcher_matches_local"] is None
    assert sc_["files_equal_to_H"] == len(H_SOURCES)
    assert out["sources"] == {"lhd_box2d.py": "a1" * 32, "t191_diag.py": "a3" * 32}

    s_h, s_l, ih, il = expected_s(mod)
    p = out["primary"]
    dh, dl = p["development"]["H"], p["development"]["L"]
    assert dh["passed"] and dl["passed"]
    assert dh["index_peak"] == dl["index_peak"] == int(np.argmax(b.w_of(grids(mod)[0])))
    assert dh["ln_growth"] >= 6 and p["record_samples"] == {"H": 1001, "L": 1501}
    assert p["windows"]["H"]["samples"] == [int(ih[0]), int(ih[-1])] and p["windows"]["L"]["n_samples_used"] == len(il)
    c = p["comparison"]
    assert c["qe"]["total"]["H"] == pytest.approx(H_SCALE) and c["qe"]["total"]["L"] == pytest.approx(L_SCALE)
    assert c["D"]["total"]["H"] == pytest.approx(1.5 * H_SCALE / .4)                 # own 2 d = 0.4
    assert c["D"]["total"]["L"] == pytest.approx(1.5 * L_SCALE / .32)                # own 2 d = 0.32
    assert c["ge"]["magnetic"]["L"] == pytest.approx(.1 * L_SCALE)
    assert c["qe"]["electric"]["L_over_H"] == pytest.approx(L_SCALE / H_SCALE)
    assert c["qe_minus_ge"]["total"]["L_minus_H"] == pytest.approx(.5 * (L_SCALE - H_SCALE))
    e = p["energy"]
    assert e["qe_plus_particle"]["H"] == pytest.approx(s_h) and e["qe_plus_particle"]["L"] == pytest.approx(s_l)
    assert e["qe_plus_anchor"]["L"] == pytest.approx(1.8 * L_SCALE)
    assert e["qe_minus_ge_over_ge"]["L"] == pytest.approx(1.0)
    assert e["qe_minus_ge_over_ge"]["L_minus_H"] == pytest.approx(0)
    r = s_l / s_h
    assert r < 0.70 and abs(A100 / r - 1) < 0.15
    f = p["forecasts"]
    assert f["gate"] == {"passed": True, "reasons": []}
    assert f["S_ratio_below_070"]["ratio"] == pytest.approx(r) and f["S_ratio_below_070"]["verdict"] == "HIT"
    assert f["A100_ratio_within_15pct"]["abs_departure"] == pytest.approx(abs(A100 / r - 1))
    assert f["A100_ratio_within_15pct"]["A100_ratio"] == A100 and f["A100_ratio_within_15pct"]["verdict"] == "HIT"
    assert out["sign_checks"]["primary"]["S_particle"] == out["sign_checks"]["fixed"]["S_anchor"] == -1
    assert out["sign_checks"]["S_sign_same_across_ion_definition_and_clock"] is True
    assert out["w2_max"]["L"]["w2e"] == {"record": .06, "primary_window": .06, "fixed_span": .06}
    assert out["w2_max"]["H"]["w2i"]["record"] == .03
    fx = out["fixed"]
    assert fx["descriptive"] and fx["span"]["samples"] == [488, 767] and fx["span"]["n_samples"] == 280
    assert fx["comparison"]["D"]["total"]["L"] == pytest.approx(1.5 * L_SCALE / .32) and "forecasts" not in fx
    assert fx["energy"]["particle"]["L_minus_H"] == pytest.approx(0, abs=1e-12)
    assert set(fx["original_development_flags"]) == {"H", "L"}
    assert out["stop_and_review"] is False and out["stop_after_this_draw"] is True
    assert out["cost"]["L_over_H_wall_per_1000_steps"] == pytest.approx((4000 / 130.5) / (1740 / 87))
    meta = json.loads((root / "logs" / "t211" / "seed1" / "run.json").read_text())
    assert out["runs"]["L"]["matched_start"] == meta["matched_start"]
    for k in ("series", "diagnostics"):
        assert out["runs"]["L"][k + "_sha256"] == sha(root / "logs" / "t211" / "seed1" / f"{k}.npz")
        assert out["runs"]["H"][k + "_sha256"] == sha(h_dir(root) / f"{k}.npz")


def test_both_miss_when_the_fall_is_small(mod, root):
    write_l(mod, root, scale=1.3)
    assert run(mod, root) == 0
    f = read(root)["primary"]["forecasts"]
    s_h, s_l, _, _ = expected_s(mod, l_scale=1.3)
    assert f["gate"]["passed"] and f["S_ratio_below_070"]["ratio"] == pytest.approx(s_l / s_h)
    assert {f[k]["verdict"] for k in FORECASTS} == {"MISS"}


def test_late_peak_uses_the_longer_record(mod, root):
    write_l(mod, root, series_mut=lambda z: z.__setitem__("W", b.w_of(z["t"], peak=250.0)))
    assert run(mod, root) == 0
    p = read(root)["primary"]
    _, s_l, _, il = expected_s(mod, l_peak=250.0)
    assert p["development"]["L"]["passed"] and p["development"]["L"]["covered"]
    assert p["windows"]["L"]["samples"] == [int(il[0]), int(il[-1])] and il[-1] > 1000
    assert p["energy"]["qe_plus_particle"]["L"] == pytest.approx(s_l) and p["forecasts"]["gate"]["passed"]


def test_parent_file_present_is_verified(mod, root):
    write_l(mod, root, parent=True)
    assert run(mod, root) == 0
    assert read(root)["source_check"]["parent_run_json"] == "present, SHA-256 verified"


# ------------------------------------------------------------------------------------------------ gate

@pytest.mark.parametrize("w_of_t, reason, covered", [
    (lambda t: np.exp(-t / 50), "no earlier minimum", True),
    (lambda t: np.exp(t / 40), "peak + 130 beyond the record", False),
    (lambda t: b.w_of(t, peak=20.0), "growth below exp(6)", True),
], ids=["decay", "rising_to_end", "weak_growth"])
def test_l_development_failure_inconclusive(mod, root, w_of_t, reason, covered):
    write_l(mod, root, series_mut=lambda z: z.__setitem__("W", w_of_t(z["t"])))
    assert run(mod, root) == 0
    out = read(root)
    p, f = out["primary"], out["primary"]["forecasts"]
    assert p["development"]["L"]["reason"] == reason and p["development"]["H"]["passed"]
    assert (p["comparison"] is not None) is covered
    assert f["gate"] == {"passed": False, "reasons": [f"L: {reason}"]} and out["stop_and_review"] is True
    assert {f[k]["verdict"] for k in FORECASTS} == {"INCONCLUSIVE"}
    if not covered:
        assert out["sign_checks"]["primary"] is None
        assert out["sign_checks"]["S_sign_same_across_ion_definition_and_clock"] is None


def test_negative_l_s_inconclusive_with_numbers(mod, root):
    write_l(mod, root, diag_mut=lambda d: d.__setitem__("particle", np.full(len(d["step"]), -5.0)))
    assert run(mod, root) == 0
    f = read(root)["primary"]["forecasts"]
    assert f["gate"]["reasons"] == ["L: S not positive"]
    assert f["S_ratio_below_070"]["L"] == pytest.approx(L_SCALE - 5)
    assert f["A100_ratio_within_15pct"]["abs_departure"] is None
    assert {f[k]["verdict"] for k in FORECASTS} == {"INCONCLUSIVE"}


OK = {lab: {"passed": True, "reason": None} for lab in "HL"}


def _e(sh, sl):
    return {"qe_plus_particle": {"H": sh, "L": sl}}


def test_forecasts_strict_and_gate(mod):
    v = lambda sh, sl, devs=OK: {k: x["verdict"] for k, x in mod.forecasts(_e(sh, sl), devs).items() if k != "gate"}
    lo, hi = A100 / 1.15, A100 / 0.85
    assert v(1.0, 0.70) == {"S_ratio_below_070": "MISS", "A100_ratio_within_15pct": "MISS"}      # equal is not <
    assert v(1.0, 0.6999999)["S_ratio_below_070"] == "HIT"
    assert v(1.0, lo * (1 + 1e-9))["A100_ratio_within_15pct"] == "HIT"
    assert v(1.0, lo * (1 - 1e-9))["A100_ratio_within_15pct"] == "MISS"
    assert v(1.0, hi * (1 - 1e-9)) == {"S_ratio_below_070": "HIT", "A100_ratio_within_15pct": "HIT"}
    assert v(1.0, hi * (1 + 1e-9)) == {"S_ratio_below_070": "HIT", "A100_ratio_within_15pct": "MISS"}
    assert v(2.0, 2 * A100)["A100_ratio_within_15pct"] == "HIT"
    f = mod.forecasts(_e(-1.0, 0.5), OK)
    assert f["gate"] == {"passed": False, "reasons": ["H: S not positive"]} and f["S_ratio_below_070"]["ratio"] is None
    assert v(-1.0, 0.5) == v(1.0, 0.0) == {k: "INCONCLUSIVE" for k in FORECASTS}
    bad = dict(OK, L={"passed": False, "reason": "growth below exp(6)"})
    f = mod.forecasts(_e(1.0, 0.5), bad)
    assert f["gate"]["reasons"] == ["L: growth below exp(6)"] and f["S_ratio_below_070"]["ratio"] == 0.5
    assert {f[k]["verdict"] for k in FORECASTS} == {"INCONCLUSIVE"}


def test_cli_takes_no_flags(mod, tmp_path):
    with pytest.raises(SystemExit):
        mod.main(["--seed", "1"], root=tmp_path)


# ------------------------------------------------------------------------------------------------ refusals

def _m(f):
    return dict(meta_mut=f)


def _set(*path_value):
    *path, value = path_value

    def f(meta):
        obj = meta
        for p in path[:-1]:
            obj = obj[p]
        obj[path[-1]] = value
    return _m(f)


def _ms(k, v):
    return _set("matched_start", k, v)


def _src(f):
    def g(m):
        m["sources"] = dict(m["sources"])
        f(m["sources"])
    return _m(g)


def _t_end(v):
    def f(m):
        m["config"]["t_end"] = m["config_changes"]["t_end"] = v(m)
    return _m(f)


def _rename(m):
    m["matched_start"]["gpu_vs_flat"] = m["matched_start"].pop("gpu_vs_local")


def _ser(f):
    return dict(series_mut=f)


def _dia(f):
    return dict(diag_mut=f)


def _add(k, i, v):
    def f(z):
        z[k] = z[k].copy()
        z[k][i] += v
    return f


DT = 0.2 / np.sqrt(3670.48)


@pytest.mark.parametrize("kw", [
    _m(lambda m: m["matched_start"].update(ions_sha256=m["matched_start"]["reference_ions_sha256"])),
    _ms("reference_ions_sha256", "a8" * 32),
    _ms("electrons_sha256", "a9" * 32),
    _ms("weights_sha256", "98" * 32),
    _ms("control_sha256", "97" * 32),
    _ms("xi_max_error", 1e-12),
    _ms("xi_max_error", float("nan")),
    _set("matched_start", "gpu_vs_local", "e", 1e-5),
    _set("matched_start", "cpu_relative", "db", 1e-5),
    _ms("t169_relative", dict(phi=1e-3, db=1e-3, e=1e-3)),
    _m(_rename),
    _ms("experiment", "T-210"),
    _ms("device", "cuda:1"),
    _ms("recipe", "T-168"),
    _ms("passed", False),
    _set("devices", ["cuda:1"]),
    _set("calls", 2),
    _set("wall_seconds", 0.0),
    _set("test", "T-191"),
    _set("combo", "seed1_i512_e256"),
    _set("n_steps", 87000),
    _set("n_samples", 1001),
    _set("complete", False),
    _set("config", "d", 0.2),
    _set("config", "d", 0.25),
    _set("config", "eta_e", 0.5),
    _set("config", "eta_i", 0.5),
    _set("config", "beta", 0.29),
    _set("config", "n_ele", 256 * 96 * 96),
    _t_end(lambda m: m["config"]["t_end"] * (1 + 1e-11)),
    _t_end(lambda m: 1000 * 87 * DT),
    _set("config_changes", "d", 0.16),
    _set("config_changes", "t_end", 1.0),
    _set("config_check", "reference", "T-192 seed1 A100"),
    _set("config_check", "captured", "S2|d0.2|f32"),
    _src(lambda s: s.pop("t211_density.py")),
    _src(lambda s: s.update({"parent/run.json": "0" * 64})),
    _src(lambda s: s.update({"t192_seed1.json": "0" * 64})),
    _src(lambda s: s.update({"t191_diag.py": "0" * 64})),
    _src(lambda s: s.update({"t210_density.py": "0" * 64})),
    _set("diagnostics_shapes", "ni", [1001, 4]),
    _set("diagnostics_dtypes", "ni", "complex64"),
    _m(lambda m: m["paths"].pop("start")),
    _set("note", "extra key"),
    _ser(_add("qe", 1400, 1e-3)),
    _ser(_add("t", 1300, 1e-9)),
    _ser(lambda z: z["W"].__setitem__(1450, 0.0)),
    _ser(lambda z: z.__setitem__("step", z["step"][:1001])),
    _dia(_add("ge_B_my", (1400, 3), 1e-3)),
    _dia(_add("anchor", 1450, 1e-4)),
    _dia(lambda d: d.__setitem__("step", d["step"] + 1)),
    _dia(lambda d: d.__setitem__("particle", np.r_[d["particle"][:-1], np.nan])),
    dict(state_mut=lambda s: s.update(complete=False)),
    dict(state_mut=lambda s: s["matched_start"].update(seed=2)),
    dict(state_mut=lambda s: s.update(paused_sha256="0" * 64)),
], ids=["ions_equal_H", "reference_ions", "electrons", "weights", "control", "xi_limit", "xi_nan", "gpu_field",
        "cpu_field", "t169_kept", "gpu_vs_flat_key", "experiment", "start_device", "recipe", "not_passed", "device",
        "calls", "wall", "run_test", "combo", "n_steps", "n_samples", "incomplete", "d_unchanged", "d_025", "eta_e",
        "eta_i", "beta", "n_ele", "t_end_ulp", "t_end_H", "changes_d", "changes_t_end", "cc_reference", "cc_extra",
        "launcher_missing", "parent_hash", "t192_hash", "recorder_source", "extra_source", "recorded_shape",
        "recorded_dtype", "paths", "extra_key", "band_qe", "time", "W_zero", "series_steps", "band_ge", "anchor",
        "diag_steps", "nonfinite", "state_incomplete", "state_start", "state_paused"])
def test_density_refusals_write_nothing(mod, root, kw):
    write_l(mod, root, **kw)
    assert run(mod, root) == 2 and not written(root)


def _saved(f):
    return lambda root: t2.edit_json(root / "findings" / "t192_seed1.json", f)


def _ldir(root):
    return root / "logs" / "t211" / "seed1"


@pytest.mark.parametrize("change", [
    lambda root: (root / "findings" / "t192_seed1.json").unlink(),
    _saved(lambda o: o.update(seed1_only=False)),
    _saved(lambda o: o["seeds"]["seed1"]["wall_cost"].update(H_over_L=1.001)),
    _saved(lambda o: o["seeds"]["seed1"]["runs"]["H"].update(series_sha256="0" * 64)),
    lambda root: (h_dir(root) / "series.npz").write_bytes((h_dir(root) / "series.npz").read_bytes() + b"\0"),
    lambda root: t2.edit_json(h_dir(root) / "run.json", lambda m: m["paths"].update(start="moved")),
    lambda root: (_ldir(root) / "series.npz").unlink(),
    lambda root: (_ldir(root) / "diagnostics.npz").write_bytes((_ldir(root) / "diagnostics.npz").read_bytes() + b"\0"),
    lambda root: (_ldir(root) / "run.json").unlink(),
    lambda root: (_ldir(root) / "state.json").unlink(),
    lambda root: [p.unlink() for p in (_ldir(root) / "start").glob("initial-*.npz")],
    lambda root: [(_ldir(root) / "parent").mkdir(), (_ldir(root) / "parent" / "run.json").write_text("{}")],
], ids=["t192_missing", "t192_seed1_only", "t192_number", "t192_hash", "h_series", "h_run_json", "l_series_missing",
        "l_diagnostics_altered", "l_run_missing", "l_state_missing", "archive", "parent_file_altered"])
def test_input_refusals(mod, root, change):
    write_l(mod, root)
    change(root)
    assert run(mod, root) == 2 and not written(root)
