"""T-209 extended-W scorer: synthetic records only (temporary OPENTRAP_HOME, small mode arrays).

The synthetic chain T-191 .. T-194 and the T-205 run come from the T-205 test helpers, with the T-205 W peak placed at
sample 798 so that T-205 stops INCONCLUSIVE on coverage, as the real seed 1 did.  The T-209 record extends that run to
step 130,500 by repeating the last sample (moments constant per sample) and continuing the W decay."""
import hashlib
import importlib
import json
import shutil
from pathlib import Path

import numpy as np
import pytest

import test_t191_score as b
import test_t193_score as t3
import test_t205_score as t5

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
N_X = 1500 * 87
LAUNCHER = "e9" * 32


def _patch(mp, home):
    mp.setenv("OPENTRAP_HOME", str(home))
    mp.syspath_prepend(str(SCRIPTS))
    scorer = importlib.import_module("t209_score")
    mp.setattr(scorer.t191, "N_MODES", 4)
    return scorer


def peak_at(j):
    def f(z):
        z["W"] = b.w_of(z["t"], peak=float(z["t"][j]))
    return f


def build_parent(scorer, root, series_mut=peak_at(798)):
    """T-191, T-193, T-194 with saved scores, the T-205 run and its saved score."""
    t5.build(scorer.t205, root, series_mut=series_mut)
    assert scorer.t205.main(["--root", str(root), "--seed", "1"]) == 0


@pytest.fixture(scope="module")
def parent(tmp_path_factory):
    root = tmp_path_factory.mktemp("t209_parent")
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


def npz(p):
    with np.load(p, allow_pickle=False) as f:
        return {k: np.asarray(f[k]) for k in f.files}


def extend(a, n):
    return np.concatenate([a, np.repeat(a[-1:], n - len(a), axis=0)])


def write_ext(mod, root, *, series_mut=None, diag_mut=None, meta_mut=None, plat_mut=None, state_mut=None,
              parent=False):
    src, dst = root / "logs" / "t205" / "seed1", root / "logs" / "t209" / "seed1"
    dst.mkdir(parents=True)
    shutil.copytree(src / "start", dst / "start")
    meta = json.loads((src / "run.json").read_text())
    plat = json.loads((src / "platform.json").read_text())
    z5, d5 = npz(src / "series.npz"), npz(src / "diagnostics.npz")
    steps = np.arange(0, N_X + 1, 87, dtype=z5["step"].dtype)
    n, t = len(steps), steps * mod.sc.DT
    z = {k: v if k == "ky" else extend(v, n) for k, v in z5.items()}
    w5 = z5["W"]
    z.update(step=steps, t=t, W=np.concatenate([w5, w5[-1] * np.exp(-(t[len(w5):] - t[len(w5) - 1]) / 50)]))
    diag = {k: extend(v, n) for k, v in d5.items()}
    diag["step"] = steps.copy()
    if series_mut:
        series_mut(z)
    if diag_mut:
        diag_mut(diag)
    np.savez(dst / "series.npz", **z)
    np.savez(dst / "diagnostics.npz", **diag)
    t_end = N_X * meta["dt"]
    meta["config"]["t_end"] = meta["config_changes"]["t_end"] = t_end
    meta.update(n_steps=N_X, n_samples=n, devices=["cuda:0"], calls=1, wall_seconds=4000.0,
                series_sha256=sha(dst / "series.npz"), diagnostics_sha256=sha(dst / "diagnostics.npz"),
                diagnostics_shapes={k: [n, *v[1:]] for k, v in meta["diagnostics_shapes"].items()},
                sources=dict(meta["sources"], **{mod.LAUNCHER: LAUNCHER, mod.PARENT_RUN: sha(src / "run.json"),
                                                 mod.PARENT_CHECKPOINT: mod.CHECKPOINT_SHA256}))
    if meta_mut:
        meta_mut(meta)
    (dst / "run.json").write_text(json.dumps(meta))
    state = dict(complete=True, matched_start=json.loads(json.dumps(meta["matched_start"])))
    if state_mut:
        state_mut(state)
    (dst / "state.json").write_text(json.dumps(state))
    plat.update(test="T-209", elapsed=4100.0, sources=meta["sources"])
    if plat_mut:
        plat_mut(plat)
    (dst / "platform.json").write_text(json.dumps(plat))
    if parent:
        (dst / "parent").mkdir()
        shutil.copyfile(src / "run.json", dst / "parent" / "run.json")
    return dst


def run(mod, root):
    return mod.main([], root=root)


def written(root):
    return (root / "findings" / "t209_seed1.json").exists()


def read(root):
    return json.loads((root / "findings" / "t209_seed1.json").read_text())


def window_idx(t, j):
    """Independent window: t[j] + [30, 130] inclusive, first 8 x floor(n/8) samples."""
    sel = np.nonzero((t >= t[j] + 30) & (t <= t[j] + 130))[0]
    return sel[: len(sel) // 8 * 8]


def x_time(mod):
    return np.arange(0, N_X + 1, 87) * mod.sc.DT


def x_particle():
    return np.concatenate([np.linspace(0, 1, 1001), np.ones(500)])


# ------------------------------------------------------------------------------------------------ happy path

def test_extended_w_scored_at_original_peak(mod, root):
    write_ext(mod, root)
    saved5 = (root / "findings" / "t205_seed1.json").read_bytes()
    run5 = (root / "logs" / "t205" / "seed1" / "run.json").read_bytes()
    assert run(mod, root) == 0
    assert written(root) and not list((root / "findings").glob("*.tmp"))
    assert (root / "findings" / "t205_seed1.json").read_bytes() == saved5
    assert (root / "logs" / "t205" / "seed1" / "run.json").read_bytes() == run5
    out = read(root)
    assert out["test"] == "T-209" and out["seed"] == 1
    assert out["t205_check"]["W_index_peak"] == 798 and out["t205_check"]["saved_agrees"] is True
    assert set(out["t205_check"]["verdicts"].values()) == {"INCONCLUSIVE"}
    assert out["config"]["W"]["d"] == 0.16 and out["config"]["H"]["d"] == 0.2
    assert out["extension"]["n_samples"] == 1501 and out["extension"]["resume_step"] == 85869
    assert out["extension"]["t_end"] == pytest.approx(N_X * mod.sc.DT, rel=1e-15)

    sc = out["source_check"]
    assert sc["launcher_sha256"] == LAUNCHER and sc["launcher_matches_local"] in (None, False)
    assert sc["parent_run_json_sha256"] == sha(root / "logs" / "t205" / "seed1" / "run.json")
    assert sc["parent_checkpoint_sha256"] == mod.CHECKPOINT_SHA256
    assert all(v.startswith("not present") for v in sc["parent_files"].values())

    pe = out["prefix_equality"]
    assert pe["through_step"] == 85869 and pe["n_samples"] == 988 and pe["exact"] is True
    assert "ky" in pe["series"] and "ni" in pe["diagnostics"]
    od = out["overlap_drift"]
    assert od["steps"] == [85956, 87000] and od["n_samples"] == 13
    assert od["series"]["qe"]["max_abs"] == 0 and od["diagnostics"]["ni"]["max_abs"] == 0
    assert od["S_qe_plus_particle"]["per_sample"] == [0.0] * 13 and od["qe_plus_anchor"]["max_abs"] == 0
    assert set(od["series"]) == {"W", "gi", "ge", "qi", "qe", "w2i", "w2e", "phi", "geb", "qeb", "kys"}

    tx, j = x_time(mod), 798
    iw = window_idx(tx, j)
    _, ih = t5.window(mod.t205)
    p = out["primary"]
    dw = p["development"]["W"]
    assert dw["index_peak"] == 798 and dw["t_peak"] == pytest.approx(tx[j]) and dw["step_peak"] == 798 * 87
    assert dw["covered"] and dw["passed"] and dw["window"] == pytest.approx([tx[j] + 30, tx[j] + 130])
    assert p["extended_global_peak"]["index_peak"] == 798 and p["extended_global_peak"]["still_at_original_index"]
    assert p["windows"]["W"]["n_samples_used"] == len(iw) and p["windows"]["W"]["steps"] == [iw[0] * 87, iw[-1] * 87]
    assert p["windows"]["H"]["n_samples_used"] == len(ih)

    s, h = t5.H_SCALE * .8, t5.H_SCALE
    c = p["comparison"]
    assert c["D"]["total"]["W"] == pytest.approx((s + .35 * s) / .32)              # own 2d = 0.32
    assert c["D"]["total"]["H"] == pytest.approx(1.5 * h / .4)
    assert c["qe_minus_ge"]["magnetic"]["W"] == pytest.approx((.2 - .07) * s)
    e = p["energy"]
    pw, ph = float(np.mean(x_particle()[iw])), float(np.mean(np.linspace(0, 1, 1001)[ih]))
    assert e["particle"]["W"] == pytest.approx(pw) and e["particle"]["H"] == pytest.approx(ph)
    assert e["anchor"]["W"] == pytest.approx(.8 * s) and e["qe_plus_anchor"]["W"] == pytest.approx(1.8 * s)
    rel = (s + pw) / (h + ph) - 1
    assert rel > -.1
    assert e["qe_plus_particle"]["relative_change"] == pytest.approx(rel)
    assert e["qe_minus_ge_over_ge"]["H"] == pytest.approx(1.0) and e["qe_minus_ge_over_ge"]["W"] == pytest.approx(.65 / .35)
    assert e["qe_over_ge"]["W"] == pytest.approx(1 / .35)
    f = p["forecasts"]
    assert f["gate"] == {"passed": True, "reasons": []} and out["stop_and_review"] is False
    assert f["S_falls_gt_10pct"]["verdict"] == "MISS" and f["reduced_per_particle_rises"]["verdict"] == "HIT"
    assert p["diagnostics"]["W"]["particle"]["last"] == pytest.approx(x_particle()[iw[-1]])
    assert len(p["diagnostics"]["W_minus_H"]["bands_mean"]["qe_B_my"]) == 49
    assert out["record_ends"]["W"]["particle"]["end"] == 1.0
    assert out["cost"]["W_extension"]["wall_seconds"] == 4000.0 and out["cost"]["W_extension"]["elapsed"] == 4100.0
    assert out["cost"]["W_extension"]["elapsed_seconds_per_1000_resumed_steps"] == pytest.approx(4100e3 / (130500 - 85869))
    assert "fixed" not in out and "no pooling" in out["caveat"]


def test_runs_w_carries_the_summary_keys_for_the_save_script(mod, root):
    d = write_ext(mod, root)
    assert run(mod, root) == 0
    out = read(root)
    keys = {"combo", "series_sha256", "diagnostics_sha256", "config_check", "matched_start", "band_checks"}
    assert set(out["runs"]["W"]) == keys == set(out["runs"]["H"])
    meta = json.loads((d / "run.json").read_text())
    rec = out["runs"]["W"]
    assert rec["matched_start"] == meta["matched_start"] and rec["matched_start"]["experiment"] == "T-205"
    for k in ("series", "diagnostics"):
        assert rec[k + "_sha256"] == meta[k + "_sha256"] == sha(d / f"{k}.npz")


def test_parent_files_present_are_verified(mod, root):
    d = write_ext(mod, root, parent=True)
    (d / "parent" / "checkpoint.zip").write_bytes(b"x")
    assert run(mod, root) == 2 and not written(root)                       # checkpoint bytes are not the recorded hash
    (d / "parent" / "checkpoint.zip").unlink()
    assert run(mod, root) == 0
    assert read(root)["source_check"]["parent_files"]["parent/run.json"] == "present, SHA-256 verified"


def test_overlap_drift_reported_not_gated(mod, root):
    pattern = b.PATTERN

    def series(z):
        z["qe"][988:1001] += 1e-3
        z["phi"][988] += .25

    def diag(z):
        z["qe_E_my"][988:1001] += 1e-3 * pattern                          # keeps qe_E + qe_B = qe
        z["particle"][1000] += 2e-3
        z["ni"][995] += 1j
    write_ext(mod, root, series_mut=series, diag_mut=diag)
    assert run(mod, root) == 0
    od = read(root)["overlap_drift"]
    assert od["series"]["qe"]["max_abs"] == pytest.approx(1e-3) and od["series"]["gi"]["max_abs"] == 0
    assert od["series"]["phi"]["per_sample"][0] == pytest.approx(.25) and od["series"]["phi"]["at_87000_max_abs"] == 0
    assert od["diagnostics"]["ni"]["max_abs"] == pytest.approx(1.0)
    assert od["diagnostics"]["qe_E_my"]["max_abs"] == pytest.approx(1.5e-3)
    s = od["S_qe_plus_particle"]
    assert s["at_87000_max_abs"] == pytest.approx(3e-3) and s["per_sample"][0] == pytest.approx(1e-3)
    assert od["qe_plus_anchor"]["max_abs"] == pytest.approx(1e-3)


# ---------------------------------------------------------------------------------------------- peak gate

def test_moved_global_peak_makes_both_inconclusive_with_numbers(mod, root):
    def later(z):
        z["W"][1200] = 2 * z["W"][798]
    write_ext(mod, root, series_mut=later)
    assert run(mod, root) == 0
    out = read(root)
    p = out["primary"]
    assert p["extended_global_peak"]["index_peak"] == 1200
    assert p["extended_global_peak"]["still_at_original_index"] is False
    assert p["development"]["W"]["index_peak"] == 798 and p["development"]["W"]["passed"]
    f = p["forecasts"]
    assert f["gate"] == {"passed": False, "reasons": ["W: extended global maximum at index 1200, not 798"]}
    assert f["S_falls_gt_10pct"]["verdict"] == f["reduced_per_particle_rises"]["verdict"] == "INCONCLUSIVE"
    assert f["S_falls_gt_10pct"]["relative_change"] is not None and p["comparison"] is not None
    assert p["windows"]["W"]["n_samples_used"] == len(window_idx(x_time(mod), 798))
    assert out["stop_and_review"] is True


def test_tie_keeps_the_first_maximum(mod, root):
    def tie(z):
        z["W"][1200] = z["W"][798]
    write_ext(mod, root, series_mut=tie)
    assert run(mod, root) == 0
    p = read(root)["primary"]
    assert p["extended_global_peak"]["index_peak"] == 798 and p["forecasts"]["gate"]["passed"]


def test_development_at_matches_global_development_at_the_maximum(mod):
    steps = mod.STEPS
    t = steps * mod.sc.DT
    w = b.w_of(t, peak=float(t[798]))
    assert mod.development_at({"t": t, "W": w}, steps, 798) == mod.t205.global_development({"t": t, "W": w}, steps)
    w[1200] = 2 * w[798]
    dev = mod.development_at({"t": t, "W": w}, steps, 798)
    assert dev["index_peak"] == 798 and dev["passed"] and dev["n_samples_in_window"] >= 16
    assert mod.t205.global_development({"t": t, "W": w}, steps)["index_peak"] == 1200
    short = mod.development_at({"t": t[:1001], "W": w[:1001]}, steps[:1001], 798)
    assert short["covered"] is False and short["reason"] == "peak + 130 beyond the record"


def test_forecasts_pin_the_original_peak(mod):
    ok = {lab: {"passed": True, "reason": None} for lab in "HW"}
    e = t5._e(1.0, 0.5, 1.0, 2.0)
    f = mod.forecasts(e, ok, {"index_peak": 798})
    assert f["S_falls_gt_10pct"]["verdict"] == "HIT" and f["reduced_per_particle_rises"]["verdict"] == "HIT"
    f = mod.forecasts(e, ok, {"index_peak": 1200})
    assert f["gate"] == {"passed": False, "reasons": ["W: extended global maximum at index 1200, not 798"]}
    assert f["S_falls_gt_10pct"]["verdict"] == f["reduced_per_particle_rises"]["verdict"] == "INCONCLUSIVE"
    assert f["S_falls_gt_10pct"]["relative_change"] == pytest.approx(-.5) and f["reduced_per_particle_rises"]["W"] == 2.0
    f = mod.forecasts(t5._e(1.0, 0.89, 1.0, 1.0), dict(ok, H={"passed": False, "reason": "growth below exp(6)"}),
                      {"index_peak": 7})
    assert f["gate"]["reasons"] == ["H: growth below exp(6)", "W: extended global maximum at index 7, not 798"]


def test_cli_takes_no_flags(mod, tmp_path):
    with pytest.raises(SystemExit):
        mod.main(["--seed", "1"], root=tmp_path)


# ------------------------------------------------------------------------------------------------ refusals

def _m(f):
    return dict(meta_mut=f)


def _ms(k, v):
    return _m(lambda m: m["matched_start"].__setitem__(k, v))


def _src(f):
    def g(m):
        m["sources"] = dict(m["sources"])
        f(m["sources"])
    return _m(g)


def _t_end(v):
    def f(m):
        m["config"]["t_end"] = m["config_changes"]["t_end"] = v
    return _m(f)


def _ser(f):
    return dict(series_mut=f)


def _dia(f):
    return dict(diag_mut=f)


def _add(k, i, v):
    def f(z):
        z[k][i] += v
    return f


DT = 0.2 / np.sqrt(3670.48)


@pytest.mark.parametrize("kw", [
    _m(lambda m: m.update(n_steps=N_X - 87)),
    _m(lambda m: m.update(n_samples=1500)),
    _t_end(87000 * DT),
    _t_end(N_X * DT * (1 + 1e-9)),
    _m(lambda m: m["config_changes"].update(t_end=1.0)),
    _m(lambda m: m["config"].update(beta=.29)),
    _m(lambda m: m["config"].update(d=0.2)),
    _m(lambda m: m["config_changes"].update(eta_i=0.0)),
    _m(lambda m: m.update(test="T-209")),
    _m(lambda m: m.update(dt=m["dt"] * (1 + 1e-15))),
    _ms("experiment", "T-209"),
    _ms("arrays_sha256", "ab" * 32),
    _m(lambda m: m["config_check"].update(reference="T-205 seed1 A100")),
    _m(lambda m: m.update(devices=["cuda:1"])),
    _m(lambda m: m.update(calls=2)),
    _m(lambda m: m.update(wall_seconds=0.0)),
    _m(lambda m: m.update(resume=1)),
    _m(lambda m: m["diagnostics_shapes"].update(anchor=[1500])),
    _src(lambda s: s.pop("scripts/t209_extend.py")),
    _src(lambda s: s.update({"parent/run.json": "0" * 64})),
    _src(lambda s: s.update({"parent/checkpoint.zip": "1" * 64})),
    _src(lambda s: s.update({"scripts/extra.py": "2" * 64})),
    _src(lambda s: s.update({"scripts/t205_slope.py": "3" * 64})),
    _src(lambda s: s.update({"scripts/t191_diag.py": "4" * 64})),
    dict(plat_mut=lambda p: p.update(test="T-205")),
    dict(plat_mut=lambda p: p["versions"].update(gpu="NVIDIA A100-SXM4-80GB")),
    dict(plat_mut=lambda p: p["sources"].update({"reference.json": "0" * 64})),
    dict(plat_mut=lambda p: p.update(elapsed=-1.0)),
    dict(state_mut=lambda s: s["matched_start"].update(seed=2)),
    dict(state_mut=lambda s: s.update(complete=False)),
    _ser(_add("step", -1, 1)),
    _ser(_add("t", 1400, 1e-9)),
    _ser(lambda z: z["W"].__setitem__(1400, -1.0)),
    _ser(lambda z: z.update(ky=z["ky"] * 2)),
    _ser(_add("phi", 987, 1.0)),
    _ser(lambda z: z["W"].__setitem__(500, z["W"][500] * (1 + 1e-9))),
    _ser(_add("kys", 0, 1.0)),
    _dia(_add("ni", 10, 1j)),
    _dia(_add("storage", 987, 1.0)),
    _dia(_add("qe_B_my", 1400, 1e-3)),
    _dia(lambda z: z.update(ne=z["ne"].astype(np.complex64))),
], ids=["n_steps", "n_samples", "t_end_unchanged", "t_end_off", "changes_t_end", "config_beta", "config_d",
        "changes_extra", "test_label", "dt", "experiment", "start_archive_hash", "config_check", "device", "calls",
        "wall", "run_key", "shapes", "launcher_missing", "parent_run_hash", "checkpoint_hash", "extra_source",
        "t205_source", "recorder_source", "platform_test", "versions", "platform_sources", "elapsed", "state_start",
        "state_incomplete", "steps", "timestamps", "W_positive", "ky", "prefix_at_resume", "prefix_W", "prefix_kys",
        "prefix_ni", "prefix_storage", "band_tail", "dtype"])
def test_extension_refusals_write_nothing(mod, root, kw):
    write_ext(mod, root, **kw)
    assert run(mod, root) == 2
    assert not written(root)


def test_change_after_resume_is_drift_not_refusal(mod, root):
    write_ext(mod, root, series_mut=_add("phi", 988, 1.0))
    assert run(mod, root) == 0


def _edit_saved(o):
    o["primary"]["development"]["W"]["t_peak"] += 1.0


@pytest.mark.parametrize("change", [
    lambda root, d: (root / "findings" / "t205_seed1.json").unlink(),
    lambda root, d: t3.edit_json(root / "findings" / "t205_seed1.json", _edit_saved),
    lambda root, d: t3.edit_json(root / "findings" / "t205_seed1.json", lambda o: o.update(seed=2)),
    lambda root, d: t3.edit_json(root / "logs" / "t205" / "seed1" / "run.json", lambda m: m.update(note=1)),
    lambda root, d: (root / "findings" / "t194_seed1.json").unlink(),
    lambda root, d: [f.unlink() for f in (d / "start").glob("initial-*.npz")],
    lambda root, d: (d / "series.npz").write_bytes((d / "series.npz").read_bytes() + b"\0"),
    lambda root, d: (d / "platform.json").unlink(),
    lambda root, d: (d / "parent").mkdir() or (d / "parent" / "run.json").write_text("{}"),
], ids=["t205_saved_missing", "t205_saved_edited", "t205_saved_seed", "t205_run_json_edited", "t194_saved_missing",
        "start_archive", "series_altered", "platform_missing", "parent_run_altered"])
def test_input_refusals(mod, root, change):
    d = write_ext(mod, root)
    change(root, d)
    assert run(mod, root) == 2
    assert not written(root)


@pytest.mark.parametrize("j", [100, 805], ids=["t205_covered", "t205_other_peak"])
def test_parent_must_be_the_coverage_stop_at_798(mod, tmp_path, j):
    build_parent(mod, tmp_path, series_mut=peak_at(j) if j != 100 else None)
    write_ext(mod, tmp_path)
    assert run(mod, tmp_path) == 2
    assert not written(tmp_path)
