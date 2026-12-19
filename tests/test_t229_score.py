"""T-229 equal-slope split (local, 130,500 steps) vs archived A100 W (T-198) and J (T-218) scorer: synthetic records
only (temporary OPENTRAP_HOME, small mode arrays, no runs).

The fresh T-218 re-score is replaced by synthetic W and J runs in the shape the T-198 / T-214 loaders return; the
loader itself is tested separately with stand-in T-218 functions.  Every arm has W = exp(t/10) up to its peak (default
t = 100), qe = scale, qi = anchor = 0.8 scale and a zero particle moment, so S_particle = scale and S_anchor = 1.8
scale.  W scale 1, J scale 0.02, so r = S_split/S_W = split scale."""
import hashlib
import importlib
import json
from pathlib import Path

import numpy as np
import pytest

import test_t191_score as b

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
N_SPLIT, N_J = 1500 * 87, 2000 * 87
CELLS = 512 * 96 ** 2
DONOR = {"ions_sha256": "d1" * 32, "electrons_sha256": "d2" * 32, "weights_sha256": "d3" * 32}
SPLIT_IONS = "15" * 32
SOLVER_A100 = {"src/opentrap/lhd_box2d.py": "a1" * 32, "scripts/t191_diag.py": "a3" * 32,
               "scripts/t191_counts.py": "a2" * 32, "scripts/t191_start.py": "a5" * 32}
P_LT, P_GT = "S_split_over_S_W_lt_050", "S_split_over_S_W_gt_005"


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(SCRIPTS))
    scorer = importlib.import_module("t229_score")
    monkeypatch.setattr(scorer.t191, "N_MODES", 4)
    return scorer


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def write(p, text):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text)
    return sha(p)


# ------------------------------------------------------------------------------------------------- synthetic arms

def arm(mod, n_end, scale, peak=100.0, flat=False):
    steps = np.arange(0, n_end + 1, 87, dtype=np.int64)
    n, t = len(steps), steps * mod.sc.DT
    w = np.ones(n) if flat else b.w_of(t, peak=peak)
    z = dict(step=steps, t=t, W=w, w2i=np.full(n, .05), w2e=np.full(n, .06), phi=np.ones(n),
             kys=np.tile([1.0, 3.0, 0.0], (n, 1)), ky=np.array([0.0, 1.0, 2.0]), **b.moments(scale, n))
    diag = dict(step=steps.copy(), **b.diagnostics(z, n, mod.t191.N_MODES))
    diag["particle"] = np.zeros(n)
    return steps, z, diag


def config(mod, **kw):
    c = dict(d=0.2, beta=0.3, tau=1.0, eta_e=0.5, eta_i=0.0, nx=96, ny=96, n_ion=CELLS, n_ele=CELLS,
             t_end=87000 * mod.sc.DT, rng_seed=2, diag_every=87, ion_grad_b=True, ripple_window_kre=[0.11, 0.78])
    c.update(kw)
    return c


def control_run(mod, lab, n_end, scale, digest):
    steps, z, diag = arm(mod, n_end, scale)
    g = {k: z[k].astype(float) for k in mod.sc.SERIES_1D}
    g.update(step=steps, kys=z["kys"], ky=z["ky"])
    return {"combo": "seed2_i512_e512", "g": g, "steps": steps, "diag": diag,
            "band_checks": mod.t191.check_bands(g, diag, lab), "series_sha256": digest + "1" * 62,
            "diagnostics_sha256": digest + "2" * 62, "config_check": {"identical": True},
            "matched_start": {"ions_sha256": "aa" * 32, "electrons_sha256": "bb" * 32, "weights_sha256": "cc" * 32,
                              "arrays_sha256": "ee" * 32, "device": "cuda:0"},
            "sources": {"lhd_box2d.py": "a1" * 32, "t191_diag.py": "a3" * 32},
            "platform": {"elapsed": 6000.0 if lab == "W" else 12000.0, "versions": {"gpu": "A100"}},
            "cost": {"wall_seconds": 5000.0 if lab == "W" else 10000.0, "calls": 1, "devices": ["cuda:0"],
                     "wall_seconds_per_1000_steps": (5000.0 if lab == "W" else 10000.0) / n_end * 1000}}


def diag_meta(diag, n):
    return dict(diagnostics_keys=sorted(diag), diagnostics_shapes={k: [n, *v.shape[1:]] for k, v in diag.items()
                                                                   if k != "step"},
                diagnostics_dtypes={k: str(v.dtype) for k, v in diag.items() if k != "step"})


def controls(mod, root, w_scale=1.0, j_scale=0.02):
    """Synthetic W and J as load_controls returns them; their run.json files, the saved T-218 score, the T-190 donor
    and the T-229 launch scripts on disk."""
    w = control_run(mod, "W", 87000, w_scale, "c1")
    j = control_run(mod, "J", N_J, j_scale, "c3")
    _, z, diag = arm(mod, 87000, w_scale)
    wmeta = dict(test="T-191", combo="seed2_i512_e512", complete=True, dt=mod.sc.DT, n_steps=87000, diag_every=87,
                 n_samples=1001, seed=2, ion_ppc=512, electron_ppc=512, config=config(mod),
                 config_changes=dict(n_ion=CELLS, n_ele=CELLS, t_end=87000 * mod.sc.DT),
                 config_check={"identical": True, "reference": "T-194 seed2 A100"}, matched_start=w["matched_start"],
                 devices=["cuda:0"], calls=1, wall_seconds=5000.0, series_sha256=w["series_sha256"],
                 series_keys=sorted(z), diagnostics_sha256=w["diagnostics_sha256"], **diag_meta(diag, 1001),
                 sources=dict(SOLVER_A100, **{"reference.json": "ab" * 32}),
                 paths={k: f"/content/{k}" for k in ("series", "diagnostics", "state", "start")})
    jmeta = dict(wmeta, test="T-218", n_steps=N_J, n_samples=2001, matched_start=j["matched_start"],
                 config=config(mod, eta_e=0.0, eta_i=0.5, t_end=N_J * mod.sc.DT),
                 series_sha256=j["series_sha256"], diagnostics_sha256=j["diagnostics_sha256"],
                 sources=dict(SOLVER_A100, **{"scripts/t218_ion.py": "ac" * 32}))
    write(root / "logs" / "t198" / "seed2" / "run.json", json.dumps(wmeta))
    write(root / "logs" / "t214" / "seed2" / "run.json", json.dumps(jmeta))
    write(root / "findings" / "t218_seed2.json", json.dumps({"test": "T-218", "seed": 2}))
    write(root / "findings" / "t190_donors.json", json.dumps(
        {"all_passed": True, "settings": {"seed2|m512": dict(DONOR, passed=True, flags={"a": True})}}))
    for n in ("t229_split.py", "t211_density.py", "t213_diag.py"):
        write(root / "scripts" / n, f"# synthetic {n}\n")
    others = {r[k] for r in (w, j) for k in ("series_sha256", "diagnostics_sha256")} | {"c5" * 32}
    return {"W": w, "J": j, "wmeta": wmeta, "jmeta": jmeta, "others": others,
            "inputs": {"t198_saved_score": {"path": "findings/t198_seed2.json", "sha256": "f1" * 32},
                       "t210_saved_score": {"path": "findings/t210_seed2.json", "sha256": "f2" * 32}},
            "t218": {"gate": {"passed": True, "reasons": []}, "verdicts": {}, "timing_forecast": "HIT"}}


def split_sources(root):
    src = {n: "b0" * 32 for n in ("t172_dense_run.py", "t169_start.py", "t167_start_audit.py", "t175_species_run.py",
                                  "t175_start.py", "t168_start_fields.py", "t145_lhd_box.py")}
    src.update({"lhd_box2d.py": "a1" * 32, "t191_diag.py": "a3" * 32, "t191_counts.py": "a2" * 32,
                "t191_start.py": "a5" * 32, "t190_donors.json": sha(root / "findings" / "t190_donors.json")})
    for p in ("scripts/t229_split.py", "scripts/t211_density.py", "scripts/t213_diag.py", "findings/t218_seed2.json",
              "logs/t198/seed2/run.json", "logs/t214/seed2/run.json"):
        src[p] = sha(root / p)
    return src


def write_split(mod, root, scale=0.3, *, peak=100.0, flat=False, meta_mut=None, state_mut=None, diag_mut=None):
    d = root / "logs" / "t229" / "seed2"
    (d / "start").mkdir(parents=True)
    steps, z, diag = arm(mod, N_SPLIT, scale, peak, flat)
    if diag_mut:
        diag_mut(diag)
    np.savez(d / "series.npz", **z)
    np.savez(d / "diagnostics.npz", **diag)
    arch = d / "start" / "tmp.npz"
    np.savez(arch, phi_hat=np.ones(3) * 5)
    digest = sha(arch)
    arch.replace(d / "start" / f"initial-{digest}.npz")
    ms = dict(passed=True, seed=2, ion_ppc=512, electron_ppc=512, device="cuda:0", recipe="T-167",
              ions_sha256=SPLIT_IONS, electrons_sha256=DONOR["electrons_sha256"],
              weights_sha256=DONOR["weights_sha256"], arrays_sha256=digest, gpu_vs_W=dict(phi=1e-8, db=2e-8, e=3e-8),
              cpu_relative=dict(phi=4e-8, db=5e-8, e=6e-8), experiment="T-229", xi_max_error=4e-15)
    t_end = N_SPLIT * mod.sc.DT
    meta = dict(test="T-229", combo="seed2_i512_e512", complete=True, dt=mod.sc.DT, n_steps=N_SPLIT, diag_every=87,
                n_samples=1501, seed=2, ion_ppc=512, electron_ppc=512,
                config=config(mod, eta_e=0.25, eta_i=0.25, t_end=t_end),
                config_changes=dict(n_ion=CELLS, n_ele=CELLS, t_end=t_end), config_check=dict(mod.CONFIG_CHECK),
                matched_start=ms, devices=["cuda:0"], calls=1, wall_seconds=9000.0,
                series_sha256=sha(d / "series.npz"), series_keys=sorted(z),
                diagnostics_sha256=sha(d / "diagnostics.npz"), **diag_meta(diag, 1501), sources=split_sources(root),
                paths={k: f"G:/synthetic/{k}" for k in ("series", "diagnostics", "state", "start")})
    if meta_mut:
        meta_mut(meta)
    (d / "run.json").write_text(json.dumps(meta))
    state = dict(header={}, complete=True, matched_start=json.loads(json.dumps(meta["matched_start"])),
                 devices=meta["devices"], calls=meta["calls"])
    if state_mut:
        state_mut(state)
    (d / "state.json").write_text(json.dumps(state))
    return d


def setup(mod, root, monkeypatch, scale=0.3, **kw):
    ctl = controls(mod, root)
    monkeypatch.setattr(mod, "load_controls", lambda r: ctl)
    write_split(mod, root, scale, **kw)
    return ctl


def out_path(root):
    return root / "findings" / "t229_seed2.json"


def read(root):
    return json.loads(out_path(root).read_text())


def window_idx(t, j):
    """Independent window: t[j] + [30, 130] inclusive, first 8 x floor(n/8) samples."""
    sel = np.nonzero((t >= t[j] + 30) & (t <= t[j] + 130))[0]
    return sel[: len(sel) // 8 * 8]


# ------------------------------------------------------------------------------------------------ happy path

def test_split_scored_against_w_and_j_both_hit(mod, tmp_path, monkeypatch):
    setup(mod, tmp_path, monkeypatch, 0.3)
    w_run = (tmp_path / "logs" / "t198" / "seed2" / "run.json").read_bytes()
    assert mod.main([], root=tmp_path) == 0
    assert out_path(tmp_path).exists() and not list((tmp_path / "findings").glob("*.tmp"))
    assert (tmp_path / "logs" / "t198" / "seed2" / "run.json").read_bytes() == w_run
    out = read(tmp_path)
    assert out["test"] == "T-229" and out["seed"] == 2 and out["config_differs_split_vs_W_in"] == [
        "eta_e", "eta_i", "t_end"]
    cf = out["config"]
    assert (cf["split"]["eta_e"], cf["split"]["eta_i"], cf["J"]["eta_i"], cf["W"]["eta_e"]) == (.25, .25, .5, .5)
    pr = out["pressure"]
    assert pr["kappa_b"]["W"] == pr["kappa_b"]["J"] == 0.1875
    assert abs(pr["kappa_b_split_minus_W_in_spacings"]) <= 1
    assert set(pr["total_pressure_slope_d_2_plus_eta_e_plus_eta_i"].values()) == {0.2 * 2.5}
    st = out["start"]
    assert st["raw_identity_required"] is False and not any(st["raw_identity_with_W"].values())
    assert st["gpu_vs_W"]["e"] == 3e-8 and st["xi_max_error"] == 4e-15
    sc_ = out["source_check"]
    assert sc_["solver_equal_W_J"] == {"lhd_box2d.py": "a1" * 32, "t191_diag.py": "a3" * 32,
                                       "t191_counts.py": "a2" * 32}
    assert sc_["other_driver_files_equal_W"] == ["t191_start.py"] and sc_["other_driver_files_differ_from_W"] == []
    assert sc_["local_files"]["logs/t214/seed2/run.json"] == sha(tmp_path / "logs" / "t214" / "seed2" / "run.json")
    assert out["record"] == {"split": {"n_steps": N_SPLIT, "n_samples": 1501},
                             "W": {"n_steps": 87000, "n_samples": 1001}, "J": {"n_steps": N_J, "n_samples": 2001}}

    p = out["primary"]
    assert all(p["development"][lab]["passed"] for lab in ("split", "W", "J")) and p["uncovered"] == []
    t = np.arange(0, N_SPLIT + 1, 87) * mod.sc.DT
    il = window_idx(t, int(np.argmax(b.w_of(t))))
    assert p["windows"]["split"]["samples"] == [int(il[0]), int(il[-1])]
    assert p["windows"]["split"]["n_samples_used"] == len(il) and len(il) % 8 == 0
    assert p["windows"]["split"]["S_particle_blocks"] == pytest.approx([0.3] * 8)
    assert p["windows"]["J"]["S_anchor_blocks"] == pytest.approx([1.8 * 0.02] * 8)
    a = p["arms"]
    assert a["split"]["means"]["D"]["total"] == pytest.approx(1.5 * 0.3 / 0.4)
    assert a["split"]["means"]["qe_minus_ge"]["electric"] == pytest.approx(.4 * .3)
    assert a["split"]["means"]["qe_minus_ge"]["magnetic"] == pytest.approx(.1 * .3)
    e = {lab: a[lab]["energy"] for lab in a}
    assert (e["split"]["S_particle"], e["W"]["S_particle"], e["J"]["S_particle"]) == pytest.approx((.3, 1., .02))
    assert e["split"]["S_anchor"] == pytest.approx(.54) and e["split"]["R_over_ge"] == pytest.approx(1.0)
    assert set(a["split"]["moments"]) == {"particle", "anchor", "storage"}
    c = p["contrasts"]
    assert c["split_vs_W"]["energy"]["S_particle"]["ratio"] == pytest.approx(.3)
    assert c["split_vs_J"]["energy"]["S_particle"]["ratio"] == pytest.approx(15.0)
    assert c["split_vs_W"]["means"]["qe"]["magnetic"]["difference"] == pytest.approx(.2 * (.3 - 1))

    f = p["forecasts"]
    assert f["gate"] == {"passed": True, "reasons": []}
    assert f[P_LT]["verdict"] == "HIT" and f[P_GT]["verdict"] == "HIT" and f[P_LT]["ratio"] == pytest.approx(.3)
    assert out["scheduling"]["branch"] == "split_tail_review" and out["scheduling"]["eligible"] is True
    assert out["stop_and_review"] is False and out["second_draw_by_default"] is False

    fx = out["fixed"]
    assert fx["descriptive"] is True and fx["span"]["samples"] == [488, 767]
    assert fx["arms"]["split"]["energy"]["S_particle"] == pytest.approx(.3)
    sg = out["sign_checks"]
    assert sg["primary"]["split_vs_W"] == {"S_particle": -1, "S_anchor": -1, "R_over_ge": 0}
    assert sg["split_vs_W_S_sign_same_across_ion_definition_and_clock"] is True
    assert sg["split_vs_J_S_sign_same_across_ion_definition_and_clock"] is True
    co = out["cost"]
    assert co["split"]["calls"] == 1 and co["W_elapsed"] == 6000.0 and co["J_elapsed"] == 12000.0
    assert co["split_over_W_wall_per_1000_steps"] == pytest.approx((9000 / N_SPLIT) / (5000 / 87000))
    assert out["t218_check"]["saved_agrees"] is True
    assert out["runs"]["split"]["band_checks"]["anchor_vs_qi"] <= 1


@pytest.mark.parametrize("scale, lt, gt, branch", [
    (0.6, "MISS", "HIT", "park"),
    (0.1, "HIT", "HIT", "split_feedback_review"),
    (0.02, "HIT", "MISS", "split_feedback_review"),
    (-0.1, "HIT", "MISS", "defer"),
])
def test_forecasts_scored_separately_with_branches(mod, tmp_path, monkeypatch, scale, lt, gt, branch):
    setup(mod, tmp_path, monkeypatch, scale)
    assert mod.main([], root=tmp_path) == 0
    out = read(tmp_path)
    f = out["primary"]["forecasts"]
    assert (f[P_LT]["verdict"], f[P_GT]["verdict"], out["scheduling"]["branch"]) == (lt, gt, branch)
    assert f[P_LT]["ratio"] == pytest.approx(scale)


def test_resumed_run_with_several_calls_accepted(mod, tmp_path, monkeypatch):
    def two(meta):
        meta.update(devices=["cuda:0", "cuda:0", "cuda:0"], calls=3)
    setup(mod, tmp_path, monkeypatch, meta_mut=two)
    assert mod.main([], root=tmp_path) == 0
    assert read(tmp_path)["cost"]["split"]["calls"] == 3


# ------------------------------------------------------------------------------------------- gates and branches

def test_uncovered_split_allows_continuation_review(mod, tmp_path, monkeypatch):
    setup(mod, tmp_path, monkeypatch, peak=380.0)
    assert mod.main([], root=tmp_path) == 0
    out = read(tmp_path)
    p = out["primary"]
    dv = p["development"]["split"]
    assert dv["grew"] and not dv["covered"] and dv["reason"] == "peak + 130 beyond the record"
    assert p["arms"]["split"] is None and p["contrasts"] == {"split_vs_W": None, "split_vs_J": None}
    assert p["uncovered"] == ["split"] and p["arms"]["W"]["energy"]["S_particle"] == pytest.approx(1.0)
    assert {p["forecasts"][k]["verdict"] for k in (P_LT, P_GT)} == {"INCONCLUSIVE"}
    assert out["scheduling"]["branch"] == "continuation_review" and out["scheduling"]["ratio"] is None
    assert out["stop_and_review"] is True and out["sign_checks"]["primary"]["split_vs_W"] is None
    assert out["sign_checks"]["split_vs_W_S_sign_same_across_ion_definition_and_clock"] is None


def test_failed_growth_defers(mod, tmp_path, monkeypatch):
    setup(mod, tmp_path, monkeypatch, flat=True)
    assert mod.main([], root=tmp_path) == 0
    out = read(tmp_path)
    f = out["primary"]["forecasts"]
    assert f["gate"]["passed"] is False and f["gate"]["reasons"] == ["split: no earlier minimum"]
    assert {f[k]["verdict"] for k in (P_LT, P_GT)} == {"INCONCLUSIVE"}
    assert out["scheduling"]["branch"] == "defer"


def dev(grew=True, covered=True):
    return {"grew": grew, "covered": covered, "passed": grew and covered,
            "reason": None if grew and covered else
            "growth below exp(6)" if not grew else "peak + 130 beyond the record"}


def arms(s_split, s_w):
    return {"split": None if s_split is None else {"energy": {"S_particle": s_split}},
            "W": {"energy": {"S_particle": s_w}}}


@pytest.mark.parametrize("r, lt, gt, branch", [
    (0.5, "MISS", "HIT", "park"), (0.49, "HIT", "HIT", "split_tail_review"), (0.2, "HIT", "HIT",
                                                                         "split_feedback_review"),
    (0.21, "HIT", "HIT", "split_tail_review"), (0.05, "HIT", "MISS", "split_feedback_review")])
def test_strict_limits_and_branch_boundaries(mod, r, lt, gt, branch):
    devs = {"split": dev(), "W": dev()}
    f = mod.forecasts(arms(r * 2.0, 2.0), devs)
    assert (f[P_LT]["verdict"], f[P_GT]["verdict"]) == (lt, gt)
    assert mod.schedule(f, devs)["branch"] == branch
    if r < .5:
        assert mod.schedule(f, devs, consistent=False)["branch"] == "defer"


def test_split_tail_rise_requires_both_conditions(mod):
    def rising(values):
        return mod.split_tail(np.r_[999., np.repeat(values, 20)])["rising"]
    assert rising([10]*4 + [12]*4)
    assert not rising([10]*4 + [11]*4)
    assert not rising([37, 1, 1, 1, 45, 1, 1, 1])


def test_w_gate_failures_defer(mod):
    f = mod.forecasts(arms(0.3, -1.0), {"split": dev(), "W": dev()})
    assert f["gate"]["reasons"] == ["W: S not positive"] and f[P_LT]["verdict"] == "INCONCLUSIVE"
    assert mod.schedule(f, {"split": dev(), "W": dev()})["branch"] == "defer"
    devs = {"split": dev(covered=False), "W": dev(grew=False)}
    f = mod.forecasts(arms(None, 1.0), devs)
    assert mod.schedule(f, devs)["branch"] == "defer"
    devs = {"split": dev(covered=False), "W": dev()}
    f = mod.forecasts(arms(None, -1.0), devs)
    assert mod.schedule(f, devs)["branch"] == "defer"
    assert f["gate"]["reasons"] == ["split: peak + 130 beyond the record", "W: S not positive"]


def test_pressure_allows_one_spacing_only(mod):
    c = lambda **kw: config(mod, **kw)                                                  # noqa: E731
    cfgs = {"split": c(eta_e=.25, eta_i=.25), "W": c(), "J": c(eta_e=0.0, eta_i=.5)}
    assert abs(mod.pressure(cfgs)["kappa_b_split_minus_W_in_spacings"]) <= 1
    with pytest.raises(mod.Invalid):
        mod.pressure(dict(cfgs, split=c(eta_e=.3, eta_i=.25)))
    with pytest.raises(mod.Invalid):
        mod.pressure(dict(cfgs, J=c(eta_e=0.0, eta_i=.4)))


# ------------------------------------------------------------------------------------------------ refusals

def set_(path, value):
    def f(meta):
        node = meta
        for k in path[:-1]:
            node = node[k]
        node[path[-1]] = value
    return f


REFUSE_META = {
    "test": set_(("test",), "T-211"),
    "eta_i": set_(("config", "eta_i"), 0.5),
    "eta_int": set_(("config", "eta_e"), 0),
    "d": set_(("config", "d"), 0.25),
    "beta": set_(("config", "beta"), 0.31),
    "t_end": set_(("config", "t_end"), 87000 * 0.0033),
    "n_steps": set_(("n_steps",), 87000),
    "calls": set_(("calls",), 2),
    "cpu": lambda m: m.update(devices=["cpu"], matched_start=dict(m["matched_start"], device="cpu")),
    "device_mix": set_(("devices",), ["cuda:0", "cuda:1"]),
    "wall": set_(("wall_seconds",), 0.0),
    "copy_of_w": lambda m: m.update(series_sha256="c1" + "1" * 62),
    "config_check": set_(("config_check", "reference"), "T-198 seed2 A100"),
    "config_changes": set_(("config_changes", "n_ion"), 256),
    "extra_key": set_(("platform",), {}),
    "paths": set_(("paths",), {"series": "x"}),
    "start_key": set_(("matched_start", "t169_relative"), {"phi": 0, "db": 0, "e": 0}),
    "start_experiment": set_(("matched_start", "experiment"), "T-211"),
    "electrons": set_(("matched_start", "electrons_sha256"), "bb" * 32),
    "weights": set_(("matched_start", "weights_sha256"), "cc" * 32),
    "orbit": set_(("matched_start", "ions_sha256"), DONOR["ions_sha256"]),
    "field_gate": set_(("matched_start", "gpu_vs_W", "e"), 2e-5),
    "cpu_gate": set_(("matched_start", "cpu_relative", "phi"), float("inf")),
    "xi": set_(("matched_start", "xi_max_error"), 1e-11),
    "archive": set_(("matched_start", "arrays_sha256"), "ef" * 32),
    "launcher": set_(("sources", "scripts/t229_split.py"), "00" * 32),
    "control_record": set_(("sources", "logs/t214/seed2/run.json"), "00" * 32),
    "t218_score": set_(("sources", "findings/t218_seed2.json"), "00" * 32),
    "donor_file": set_(("sources", "t190_donors.json"), "00" * 32),
    "solver": set_(("sources", "lhd_box2d.py"), "ff" * 32),
    "missing_source": lambda m: m["sources"].pop("t145_lhd_box.py"),
    "extra_source": set_(("sources", "scripts/t214_ion.py"), "01" * 32),
    "shapes": set_(("diagnostics_shapes", "particle"), [1001]),
}


@pytest.mark.parametrize("case", sorted(REFUSE_META))
def test_refuses_bad_run_record(mod, tmp_path, monkeypatch, case, capsys):
    setup(mod, tmp_path, monkeypatch, meta_mut=REFUSE_META[case])
    assert mod.main([], root=tmp_path) == 2
    assert not out_path(tmp_path).exists()
    assert "nothing written; scheduling: defer" in capsys.readouterr().err


@pytest.mark.parametrize("case", ["incomplete", "paused", "start"])
def test_refuses_bad_state(mod, tmp_path, monkeypatch, case):
    mut = {"incomplete": lambda s: s.update(complete=False),
           "paused": lambda s: s.update(paused_sha256="ab" * 32),
           "start": lambda s: s["matched_start"].update(seed=1)}[case]
    setup(mod, tmp_path, monkeypatch, state_mut=mut)
    assert mod.main([], root=tmp_path) == 2 and not out_path(tmp_path).exists()


def test_refuses_band_or_anchor_mismatch(mod, tmp_path, monkeypatch):
    setup(mod, tmp_path, monkeypatch, diag_mut=lambda dg: dg.update(anchor=dg["anchor"] * 1.01))
    assert mod.main([], root=tmp_path) == 2 and not out_path(tmp_path).exists()


@pytest.mark.parametrize("case", ["series", "archive", "control_changed", "donor_unqualified"])
def test_refuses_altered_files(mod, tmp_path, monkeypatch, case):
    setup(mod, tmp_path, monkeypatch)
    d = tmp_path / "logs" / "t229" / "seed2"
    if case == "series":
        (d / "series.npz").write_bytes((d / "series.npz").read_bytes() + b"0")
    elif case == "archive":
        next((d / "start").glob("initial-*.npz")).unlink()
    elif case == "control_changed":
        p = tmp_path / "logs" / "t214" / "seed2" / "run.json"
        p.write_text(p.read_text() + "\n")
    else:
        p = tmp_path / "findings" / "t190_donors.json"
        don = json.loads(p.read_text())
        don["settings"]["seed2|m512"]["flags"]["a"] = False
        p.write_text(json.dumps(don))
        meta = json.loads((d / "run.json").read_text())
        meta["sources"]["t190_donors.json"] = sha(p)
        (d / "run.json").write_text(json.dumps(meta))
    assert mod.main([], root=tmp_path) == 2 and not out_path(tmp_path).exists()


def test_no_flags(mod, tmp_path):
    with pytest.raises(SystemExit):
        mod.main(["--seed", "1"], root=tmp_path)


# ------------------------------------------------------------------------------------------- control loader

def fake_t218(mod, root, monkeypatch, *, gate=True):
    """Stand-in T-218 loaders and score with the same call pattern as t218_score.score."""
    w = {"series_sha256": "c1" * 32, "diagnostics_sha256": "c2" * 32}
    h = {"series_sha256": "c7" * 32, "diagnostics_sha256": "c8" * 32}
    j = {"series_sha256": "c3" * 32, "diagnostics_sha256": "c4" * 32, "matched_start": {"passed": True}}
    calls = []

    def load_saved(r, seed):
        calls.append(("saved", seed))
        return w, h, {"wmeta": True}, {"plat": True}, {"t198_saved_score": {}}, {"c9" * 32}

    def load_ion(r, seed, *a, long_draw=False):
        calls.append(("ion", seed, long_draw))
        return j

    def score(r):
        wi, hi, meta, plat, info, others = mod.t218.base.load_saved(r, 2)
        ji = mod.t218.base.load_ion(r, 2, wi, hi, meta, plat, others, long_draw=True)
        return {"test": "T-218", "seed": 2, "timing_forecast": {"verdict": "HIT"},
                "runs": {"W": dict(wi), "J": {k: ji[k] for k in ("series_sha256", "diagnostics_sha256")}},
                "primary": {"development": {"W": {"passed": True}, "J": {"passed": True}},
                            "forecasts": {"gate": {"passed": gate, "reasons": []}, "x": {"verdict": "MISS"}}}}

    monkeypatch.setattr(mod.t218.base, "load_saved", load_saved)
    monkeypatch.setattr(mod.t218.base, "load_ion", load_ion)
    monkeypatch.setattr(mod.t218, "score", score)
    write(root / "findings" / "t218_seed2.json", json.dumps(score(root)))
    write(root / "logs" / "t214" / "seed2" / "run.json", json.dumps(
        dict(j, complete=True, sources={}, config={})))
    calls.clear()
    return w, h, j, load_saved, load_ion, calls


def test_control_loader_uses_the_fresh_t218_loads(mod, tmp_path, monkeypatch):
    w, h, j, load_saved, load_ion, calls = fake_t218(mod, tmp_path, monkeypatch)
    ctl = mod.load_controls(tmp_path)
    assert ctl["W"] is w and ctl["J"] is j and ctl["wmeta"] == {"wmeta": True}
    assert calls == [("saved", 2), ("ion", 2, True)]
    assert mod.t218.base.load_saved is load_saved and mod.t218.base.load_ion is load_ion
    assert ctl["others"] >= {"c1" * 32, "c2" * 32, "c3" * 32, "c4" * 32, "c7" * 32, "c9" * 32}
    assert ctl["inputs"]["t218_saved_score"]["sha256"] == sha(tmp_path / "findings" / "t218_seed2.json")
    assert ctl["t218"]["timing_forecast"] == "HIT" and ctl["t218"]["verdicts"] == {"x": "MISS"}


@pytest.mark.parametrize("case", ["saved_differs", "gate", "j_changed", "not_t218"])
def test_control_loader_refuses(mod, tmp_path, monkeypatch, case):
    *_, load_saved, load_ion, _ = fake_t218(mod, tmp_path, monkeypatch, gate=case != "gate")
    p = tmp_path / "findings" / "t218_seed2.json"
    if case == "saved_differs":
        s = json.loads(p.read_text())
        s["timing_forecast"]["verdict"] = "MISS"
        p.write_text(json.dumps(s))
    elif case == "not_t218":
        s = json.loads(p.read_text())
        s["seed"] = 1
        p.write_text(json.dumps(s))
    elif case == "j_changed":
        q = tmp_path / "logs" / "t214" / "seed2" / "run.json"
        jm = json.loads(q.read_text())
        jm["series_sha256"] = "00" * 32
        q.write_text(json.dumps(jm))
    with pytest.raises(mod.Invalid):
        mod.load_controls(tmp_path)
    assert mod.t218.base.load_saved is load_saved and mod.t218.base.load_ion is load_ion
