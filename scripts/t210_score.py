"""T-210: offline score of the mixed T-198 arm (W) against the new density-only arm (H) at equal pressure slope (numpy).

Same total pressure slope d (2 + eta_e) to rounding and identical d kappa_b; no runs.

Design: notes/marker_qualification.md, "T-210 · Higher pressure slope".  One seed per call (--seed 1 or 2, required).
Orientation as T-205, the contrast is mixed over density-only:
  W = the T-198 mixed arm logs/t198/seed<s> (d = 0.2, eta_e = 0.5).  A fresh T-198 score (which itself re-scores T-194,
      T-193 and T-191) must equal the saved findings/t198_seed<s>.json (numbers to 1e-12 relative); W is then reloaded
      through the T-198 gates (t198_score.load_control and load_treatment).
  H = the NEW density-only arm logs/t210/seed<s> (d = (0.2 x 0.1875)/0.15 = 0.25000000000000006, eta_e = 0), written
      by scripts/t210_density.py through the same driver.

Checks on H (any failure: exit 2, nothing written).
  run.json: W's top-level keys; test (T-191), combo, n_steps, diag_every, n_samples and dt exactly W's; complete; seed;
     512 ions, 512 electrons.  config equal to W's key by key (exact type and value) except d (exactly
     (0.2 * 0.1875) / 0.15) and eta_e (float 0.0); eta_i float 0.0.  Pressure balance: kappa_b as
     lhd_box2d.BoxConfig.kappa_b is exactly 0.1875 (W) and 0.15 (H), d kappa_b identical in binary64, total slopes
     d (2 + eta_e) within 2e-16.  config_changes as W's, with d / eta_e / eta_i allowed as additions equal to config.
     config_check exactly {identical: true, reference: "T-198 seed<s> A100"}; every call on W's start device;
     calls = devices; wall time finite and positive; series and diagnostics hashes differ from W, T-194, the A100
     512/256 run and the local T-191 run.
  matched_start: the T-198 key set with gpu_vs_flat renamed gpu_vs_mixed.  passed, seed, 512/512, device as W,
     recipe T-167, experiment T-210.  Full ion array (including xi), ion weights and electrons identical to W:
     ions_sha256, reference_ions_sha256, electrons_sha256 and weights_sha256 equal W's ions / electrons / weights
     hashes; control_sha256 equals W's arrays_sha256; xi_max_error in [0, 1e-12); gpu_vs_mixed and cpu_relative
     {phi, db, e} each in [0, 1e-5).  Field archive present with its digest.  state.json complete, same start record.
  sources: W's keys (control/run.json aside) plus scripts/t210_density.py and control/run.json; every other entry equal
     to W's; control/run.json equal to the SHA-256 of logs/t198/seed<s>/run.json; solver and recorder hashes equal
     W's.  platform.json: W's keys, test T-210, sources equal run.json sources, versions equal W's, elapsed as T-194.
  series and diagnostics as T-191 (hashes, keys, 1001 samples to step 87,000, shapes, band and anchor closures).

Scoring as T-205 (labels H, W; changes are W - H, W/H, (W - H)/H): primary clock = each arm's first global maximum of
W over the complete record, earlier minimum with ln growth >= 6, peak + [30, 130] covered, first 8 x floor(n/8)
samples, mean of 8 block means; fixed clock 488..767 x 87 descriptive with the original development flags.  D with
each run's own 2 d, signed electric and magnetic parts, S = qe + particle and qe + anchor, (qe - ge)/ge, T-187 moments,
signed |m_y| bands, w2i / w2e maxima over the record, the primary window and the fixed span; signs of the S and
per-particle changes by ion definition and clock.

Forecasts for this seed, primary clock only, strict, scored separately, no pooling (t205_score.forecasts):
  S_falls_gt_10pct: S_W < 0.90 S_H, i.e. S_W / S_H - 1 < -0.10.
  reduced_per_particle_rises: (qe - ge)/ge strictly higher in W than in H.
  Both need positive S_H, positive ge in both arms and passed development and coverage in both arms; otherwise both
  INCONCLUSIVE.  Flux moments in a periodic box: no net heating or confinement claim.

Output findings/t210_seed<s>.json, atomic, only when every check passes.  runs.H carries the six T-205 runs.W keys
(hashes and matched_start) for the backup script.

    pythonw scripts/launch.py --slot cpu --name "T-210 score" --expect-seconds 300 -- scripts/t210_score.py --seed 1
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

import t205_score as t205

t198 = t205.t198
t191, t193, t194 = t198.t191, t198.t193, t198.t194
sc, comp = t198.sc, t198.comp
Invalid, exact = t198.Invalid, t198.exact
TEST = "T-210"
SEEDS = t198.SEEDS
IONS, HIGH = t198.IONS, t198.HIGH
SOURCES = t198.SOURCES
D_W, ETA_E_W = 0.2, 0.5
D_H, ETA_E, ETA_I = (0.2 * 0.1875) / 0.15, 0.0, 0.0     # 0.25000000000000006: d kappa_b identical in binary64
KAPPA = {"H": 0.15, "W": 0.1875}
SLOPE_TOL = 2e-16
CHANGED = ["d", "eta_e"]
XI_LIMIT = t198.XI_LIMIT
START_KEYS = tuple("gpu_vs_mixed" if k == "gpu_vs_flat" else k for k in t198.START_KEYS)
HASHES = t198.HASHES
LAUNCHER, CONTROL = "scripts/t210_density.py", "control/run.json"
LABELS = t205.LABELS
TEXT = {"S_falls_gt_10pct": "S_W < 0.90 S_H: S = qe + ion particle moment, mixed T-198 (W) over density-only T-210 (H), "
                            "S_W/S_H - 1 < -0.10",
        "reduced_per_particle_rises": "(qe - ge)/ge strictly higher in mixed W than in density-only H"}


# ------------------------------------------------------------------------------------------------- inputs

def load_mixed(root, seed):
    """W = T-198 seed<s>: fresh T-198 score equal to the saved one, then the W run through the T-198 gates."""
    p = root / "findings" / f"t198_seed{seed}.json"
    saved = sc.read_json(p, f"T-198 seed {seed}")
    if saved.get("test") != "T-198" or not exact(saved.get("seed"), seed):
        raise Invalid(f"findings/t198_seed{seed}.json is not the saved T-198 score for seed {seed}")
    info = {"path": f"findings/t198_seed{seed}.json", "sha256": sc.sha_bytes(p.read_bytes())}
    fresh = json.loads(json.dumps(t198.score(root, seed), allow_nan=False))
    bad = t198.agree(fresh, saved)
    if bad:
        raise Invalid(f"T-198 seed {seed} re-score differs from the saved file at {bad[:5]}")
    hi, hmeta, hplat, _, others = t198.load_control(root, seed)
    wi = t198.load_treatment(root, seed, hi, hmeta, hplat, others)
    d = root / "logs" / "t198" / f"seed{seed}"
    wmeta = sc.read_json(d / "run.json", "W run.json")
    wplat = sc.read_json(d / "platform.json", "W platform.json")
    try:
        same = (wmeta.get("series_sha256") == wi["series_sha256"] == saved["runs"]["W"]["series_sha256"]
                and wmeta.get("diagnostics_sha256") == wi["diagnostics_sha256"]
                == saved["runs"]["W"]["diagnostics_sha256"]
                and wplat.get("versions") == wi["platform"]["versions"])
    except (KeyError, TypeError) as e:
        raise Invalid(f"findings/t198_seed{seed}.json incomplete: {e}") from e
    if not same:
        raise Invalid("W: T-198 files changed while reading")
    return wi, wmeta, wplat, info, others | {hi["series_sha256"], hi["diagnostics_sha256"]}


def check_start(ms, seed, wms, start_dir):
    if not isinstance(ms, dict):
        raise Invalid("H matched_start missing")
    if set(ms) != set(START_KEYS):
        raise Invalid(f"H matched_start keys differ from the T-210 record: {sorted(set(ms) ^ set(START_KEYS))}")
    for k, v in (("passed", True), ("seed", seed), ("ion_ppc", IONS), ("electron_ppc", HIGH), ("recipe", "T-167"),
                 ("experiment", TEST), ("device", wms["device"])):
        if not sc.t172._same(ms[k], v):
            raise Invalid(f"H matched_start {k} = {ms[k]!r}, expected {v!r}")
    t191.hex64(ms, HASHES, "H matched_start")
    for k, wk in (("ions_sha256", "ions_sha256"), ("reference_ions_sha256", "ions_sha256"),
                  ("electrons_sha256", "electrons_sha256"), ("weights_sha256", "weights_sha256"),
                  ("control_sha256", "arrays_sha256")):
        if ms[k] != wms[wk]:
            raise Invalid(f"H {k} differs from W {wk}: the start is not the identical T-198 marker load")
    xi = ms["xi_max_error"]
    if type(xi) not in (int, float) or not math.isfinite(xi) or not 0 <= xi < XI_LIMIT:
        raise Invalid(f"H xi_max_error {xi!r} not in [0, {XI_LIMIT:g})")
    rel = {k: t193.check_rel(ms, k) for k in ("cpu_relative", "gpu_vs_mixed")}
    p = start_dir / f"initial-{ms['arrays_sha256']}.npz"
    if not p.exists() or sc.sha_bytes(p.read_bytes()) != ms["arrays_sha256"]:
        raise Invalid(f"H initial field archive {p.name} missing or altered")
    return {"changed": [], "ions_equal_W": True, "reference_ions_equal_W": True, "electrons_equal_W": True,
            "weights_equal_W": True, "control_equal_W_arrays": True,
            "start_archive_equal_to_W": ms["arrays_sha256"] == wms["arrays_sha256"], "xi_max_error": xi, **rel}


def check_sources(src, wsrc, control_sha, root):
    """Unchanged code: W's sources plus the launcher, with control/run.json the T-198 run record itself."""
    if not isinstance(src, dict) or not isinstance(wsrc, dict) or not wsrc:
        raise Invalid("H or W sources missing")
    want = (set(wsrc) - {CONTROL}) | {LAUNCHER, CONTROL}
    if set(src) != want:
        raise Invalid(f"H source files differ from W's plus the launcher: {sorted(set(src) ^ want)}")
    changed = sorted(k for k in wsrc if k != CONTROL and src[k] != wsrc[k])
    if changed:
        raise Invalid(f"H sources changed from W: {changed[:5]}")
    t191.hex64(src, (LAUNCHER, CONTROL), "H sources")
    if src[CONTROL] != control_sha:
        raise Invalid("H control/run.json hash is not that of logs/t198/seed<s>/run.json")
    local = root / LAUNCHER
    return {"files_equal_to_W": len(want) - 2, "launcher_sha256": src[LAUNCHER],
            "launcher_matches_local": sc.sha_bytes(local.read_bytes()) == src[LAUNCHER] if local.exists() else None,
            "control_run_json_sha256": control_sha}


def kappa_b(c):
    """lhd_box2d.BoxConfig.kappa_b, same operations in the same order."""
    beta_e, beta_i = c["beta"] * c["tau"] / (1.0 + c["tau"]), c["beta"] / (1.0 + c["tau"])
    return c["beta"] / 2.0 + beta_e * c["eta_e"] / 2.0 + beta_i * c["eta_i"] / 2.0


def pressure(cfgs):
    k = {lab: kappa_b(c) for lab, c in cfgs.items()}
    dk = {lab: cfgs[lab]["d"] * k[lab] for lab in LABELS}
    slope = {lab: cfgs[lab]["d"] * (2 + cfgs[lab]["eta_e"]) for lab in LABELS}
    if any(k[lab] != KAPPA[lab] for lab in LABELS) or dk["H"] != dk["W"]:
        raise Invalid(f"H: pressure balance kappa_b {k} or d kappa_b {dk} not as planned")
    if abs(slope["H"] - slope["W"]) > SLOPE_TOL:
        raise Invalid(f"H: total pressure slopes {slope} differ")
    return {"kappa_b": k, "d_kappa_b": dk, "d_kappa_b_identical": True, "total_pressure_slope_d_2_plus_eta_e": slope,
            "slope_H_minus_W": slope["H"] - slope["W"]}


def load_density(root, seed, wi, wmeta, wplat, others):
    d = root / "logs" / "t210" / f"seed{seed}"
    meta = sc.read_json(d / "run.json", "H run.json")
    state = sc.read_json(d / "state.json", "H state.json")
    plat = sc.read_json(d / "platform.json", "H platform.json")
    wms = wi["matched_start"]
    control_sha = sc.sha_bytes((root / "logs" / "t198" / f"seed{seed}" / "run.json").read_bytes())
    try:
        for what, a, b in (("run.json", meta, wmeta), ("platform.json", plat, wplat)):
            if set(a) != set(b):
                raise Invalid(f"H {what} keys differ from W's: {sorted(set(a) ^ set(b))}")
        for k, v in (("test", wmeta["test"]), ("combo", wmeta["combo"]), ("complete", True),
                     ("n_steps", wmeta["n_steps"]), ("diag_every", wmeta["diag_every"]),
                     ("n_samples", wmeta["n_samples"]), ("seed", seed), ("ion_ppc", IONS), ("electron_ppc", HIGH),
                     ("dt", wmeta["dt"])):
            if not exact(meta[k], v):
                raise Invalid(f"H: {k} = {meta[k]!r}, expected {v!r}")
        cfg, wcfg = meta["config"], wmeta["config"]
        diff = sorted(k for k in set(cfg) | set(wcfg) if k not in cfg or k not in wcfg or not exact(cfg[k], wcfg[k]))
        if (diff != CHANGED or not exact(cfg["d"], D_H) or not exact(cfg["eta_e"], ETA_E)
                or not exact(cfg["eta_i"], ETA_I) or not exact(wcfg["d"], D_W) or not exact(wcfg["eta_e"], ETA_E_W)):
            raise Invalid(f"H: config differs from W in {diff} (expected only d = {D_H!r}, eta_e = {ETA_E}; "
                          f"eta_i = {ETA_I}; W d = {D_W}, eta_e = {ETA_E_W})")
        slopes = pressure({"H": cfg, "W": wcfg})
        ch, wch = meta["config_changes"], wmeta["config_changes"]
        if (not isinstance(ch, dict) or not set(wch) <= set(ch) <= set(wch) | {"d", "eta_e", "eta_i"}
                or not all(exact(ch[k], cfg[k]) for k in ch) or not all(exact(ch[k], wch[k]) for k in wch)):
            raise Invalid("H: config_changes differ from W's other than an added d / eta_e / eta_i")
        want = {"identical": True, "reference": f"T-198 seed{seed} A100"}
        if meta["config_check"] != want or meta["config_check"]["identical"] is not True:
            raise Invalid(f"H: config_check {meta['config_check']!r}, expected {want!r}")
        devs, wall, calls = meta["devices"], meta["wall_seconds"], meta["calls"]
        if (not isinstance(devs, list) or not devs or not all(x == wms["device"] for x in devs)
                or type(calls) is not int or calls != len(devs)):
            raise Invalid(f"H: devices {devs!r} not all {wms['device']!r} or calls inconsistent")
        if type(wall) not in (int, float) or not math.isfinite(wall) or wall <= 0:
            raise Invalid(f"H: wall_seconds {wall!r}")
        start = check_start(meta["matched_start"], seed, wms, d / "start")
        if state.get("complete") is not True or state.get("matched_start") != meta["matched_start"]:
            raise Invalid("H: state.json not complete or start record differs")
        for k in ("series_sha256", "diagnostics_sha256"):
            if not isinstance(meta[k], str) or meta[k] == wi[k] or meta[k] in others:
                raise Invalid(f"H: {k} missing or equal to an existing T-191/T-193/T-194/T-198 record")
        src = meta["sources"]
        if not isinstance(src, dict) or not src or plat["sources"] != src:
            raise Invalid("H: platform.json sources differ from run.json sources")
        source_check = check_sources(src, wmeta["sources"], control_sha, root)
        hashes = {n: t193.source_hash(src, n, "H sources") for n in SOURCES}
        if hashes != wi["sources"]:
            raise Invalid("H: solver or recorder source hash differs from W")
        el = plat["elapsed"]
        if plat["test"] != TEST:
            raise Invalid(f"H: platform.json test {plat['test']!r}")
        if plat["versions"] != wplat["versions"]:
            raise Invalid("H: platform versions differ from W (not the same A100 and stack)")
        if type(el) not in (int, float) or not math.isfinite(el) or el <= 0 or (calls == 1 and el < wall):
            raise Invalid(f"H: platform elapsed {el!r} (run wall {wall!r}, calls {calls})")
        configs = {"H": t205.arm_config(cfg), "W": t205.arm_config(wcfg)}
    except (KeyError, TypeError, AttributeError) as e:
        raise Invalid(f"H: run.json or platform.json incomplete: {e}") from e
    z = sc.load_series(d / "series.npz", meta["series_sha256"], meta.get("series_keys"))
    missing = [k for k in ("step", *sc.SERIES_1D, "kys", "ky") if k not in z]
    if missing:
        raise Invalid(f"H: series keys missing {missing}")
    g = sc.check_series(z, meta["dt"], "H")
    diag = t191.load_diagnostics(d / "diagnostics.npz", meta, "H")
    return {"combo": meta["combo"], "g": g, "steps": sc.STEPS, "diag": diag,
            "band_checks": t191.check_bands(g, diag, "H"), "series_sha256": meta["series_sha256"],
            "diagnostics_sha256": meta["diagnostics_sha256"], "config_check": meta["config_check"],
            "matched_start": meta["matched_start"], "start": start, "sources": hashes, "source_check": source_check,
            "configs": configs, "pressure": slopes, "platform": {"elapsed": float(el), "versions": plat["versions"]},
            "cost": {"wall_seconds": float(wall), "calls": calls, "devices": devs,
                     "wall_seconds_per_1000_steps": float(wall) / sc.N_END * 1000}}


# ------------------------------------------------------------------------------------------------ scoring

def signs(e):
    """Sign of W - H for S with either ion moment and for (qe - ge)/ge."""
    v = {"S_particle": e["qe_plus_particle"]["W_minus_H"], "S_anchor": e["qe_plus_anchor"]["W_minus_H"],
         "reduced_per_particle": e["qe_minus_ge_over_ge"]["W_minus_H"]}
    return {k: None if x is None else int(np.sign(x)) for k, x in v.items()}


def score(root, seed):
    root = Path(root)
    wi, wmeta, wplat, saved_info, others = load_mixed(root, seed)
    h = load_density(root, seed, wi, wmeta, wplat, others)
    runs = {"H": h, "W": wi}
    d = {lab: t205.own_d(h["configs"][lab]["d"]) for lab in LABELS}
    arrays = {lab: {k: r["g"][k] for k in comp.KEYS} for lab, r in runs.items()}
    diag = {lab: r["diag"] for lab, r in runs.items()}

    devs = {lab: t205.global_development(r["g"], r["steps"]) for lab, r in runs.items()}
    primary = {"clock": "global peak", "what": "own global W peak over the complete record (first on ties) + [30, "
                                               "130] inclusive, first 8 x floor(n/8) samples, mean of 8 block means",
               "development": devs}
    pi = {}
    if not all(devs[lab]["covered"] for lab in LABELS):
        primary.update(comparison=None, reason="post window not covered: "
                       + ", ".join(lab for lab in LABELS if not devs[lab]["covered"]))
        primary["forecasts"] = {
            "gate": {"passed": False, "reasons": [f"{lab}: {devs[lab]['reason']}" for lab in LABELS
                                                  if not devs[lab]["passed"]]},
            **{k: {"verdict": "INCONCLUSIVE"} for k in TEXT}}
    else:
        sm, used = {}, {}
        for lab in LABELS:
            win = devs[lab]["window"]
            ref = sc.post_stats(arrays[lab], *win)
            if ref is None:
                raise Invalid(f"{lab}: covered window refused by the authority")
            pi[lab] = comp.post_index(arrays[lab]["t"], win, lab)
            sm[lab] = t205.arm_means(arrays[lab], pi[lab], lab, d[lab], comp.block_avg, ref)
            used[lab] = {"window": win, "n_samples_used": int(len(pi[lab]))}
        cmp_ = t198.compare(sm["H"], sm["W"])
        dg = t198.diagnostics(diag, pi)
        e = t205.energy(cmp_, dg)
        primary.update(windows=used, comparison=cmp_, diagnostics=dg, energy=e, forecasts=t205.forecasts(e, devs))
    for k, text in TEXT.items():
        primary["forecasts"][k]["text"] = text

    idx, fm, ctx = {}, {}, {}
    for lab, r in runs.items():
        means, ctx[lab] = sc.span(r)
        idx[lab] = comp.span_index(r["steps"], lab)
        fm[lab] = t205.arm_means(arrays[lab], idx[lab], lab, d[lab], np.mean, means)
    fixed_cmp = t198.compare(fm["H"], fm["W"])
    fixed_diag = t198.diagnostics(diag, idx)
    flags = {lab: sc.development(r) for lab, r in runs.items()}
    fixed = {"clock": "fixed", "descriptive": True,
             "span": {"steps": [sc.FIRST, sc.LAST], "n_samples": sc.N_SPAN, "stride": sc.CADENCE},
             "comparison": fixed_cmp, "context": ctx, "diagnostics": fixed_diag,
             "energy": t205.energy(fixed_cmp, fixed_diag), "original_development": flags,
             "original_development_flags": {lab: {"passed": f.get("passed"), "reason": f.get("reason")}
                                            for lab, f in flags.items()}}

    w2 = {lab: {s: {"record": float(np.max(r["g"][s])),
                    "primary_window": float(np.max(r["g"][s][pi[lab]])) if lab in pi else None,
                    "fixed_span": float(np.max(r["g"][s][idx[lab]]))} for s in ("w2i", "w2e")}
          for lab, r in runs.items()}
    sg = {"primary": signs(primary["energy"]) if "energy" in primary else None, "fixed": signs(fixed["energy"])}
    # One clock alone cannot establish agreement between clocks.
    seen = [v for c in sg.values() if c for v in (c["S_particle"], c["S_anchor"])]
    sg["S_sign_same_across_ion_definition_and_clock"] = len(set(seen)) == 1 if len(seen) == 4 else None

    w = runs["W"]
    keep = ("combo", "series_sha256", "diagnostics_sha256", "config_check", "matched_start", "band_checks")
    gate = primary["forecasts"]["gate"]
    out = {"test": TEST, "what": __doc__.strip().splitlines()[0], "seed": seed,
           "inputs": {"t198_saved_score": saved_info, "mixed": f"logs/t198/seed{seed}",
                      "density_only": f"logs/t210/seed{seed}"},
           "labels": {"W": f"A100 512/512, d = {D_W:g}, eta_e = {ETA_E_W:g}, eta_i = 0 (mixed T-198 draw)",
                      "H": f"A100 512/512, d = {D_H!r}, eta_e = {ETA_E:g}, eta_i = {ETA_I:g}, density only, identical "
                           "T-198 marker start, same VM, sources and stack (new T-210 run)"},
           "orientation": "W - H, W/H and (W - H)/H: mixed over density-only, as T-205",
           "config_differs_W_vs_H_in": CHANGED, "config": h["configs"], "pressure": h["pressure"],
           "start": h["start"], "sources": h["sources"], "source_check": h["source_check"],
           "platform": {"H": h["platform"], "W": w["platform"]},
           "runs": {lab: {k: r[k] for k in keep} for lab, r in runs.items()},
           "cost": {"H": h["cost"], "W": w["cost"],
                    "H_over_W_wall": h["cost"]["wall_seconds"] / w["cost"]["wall_seconds"],
                    "H_elapsed": h["platform"]["elapsed"], "W_elapsed": w["platform"]["elapsed"],
                    "H_over_W_elapsed": h["platform"]["elapsed"] / w["platform"]["elapsed"],
                    "note": "VM elapsed from driver entry to completed output; transfer and setup not included"},
           "record_ends": {lab: {k: {"step0": float(r["diag"][k][0]), "end": float(r["diag"][k][-1])}
                                 for k in t191.REPORTED} for lab, r in runs.items()},
           "w2_max": w2, "sign_checks": sg, "primary": primary, "fixed": fixed,
           "stop_and_review": seed == 1 and not gate["passed"],
           "definitions": {"D": "(gi + ge)/(2 d), d from each run's own config", "electric": "total - magnetic",
                           "magnetic": "geb, qeb; qeb - geb", "reduced": "qe_minus_ge = qe - ge",
                           "S": "qe + T-187 ion particle moment (orbit-centre alternative: qe + anchor)",
                           "kappa_b": "beta/2 + beta_e eta_e/2 + beta_i eta_i/2 (lhd_box2d.BoxConfig)",
                           "ratio": "W/H", "difference": "W - H", "relative_change": "(W - H)/H for positive H",
                           "bands": "signed |m_y| spectra, sum over |m_y| = series",
                           "moments": "T-187 particle, anchor (= qi), storage (ion kinetic energy)"},
           "prediction": "this seed, primary clock, scored separately: S_falls_gt_10pct (S_W < 0.90 S_H) and "
                         "reduced_per_particle_rises ((qe - ge)/ge strictly higher in mixed W than density-only H); "
                         "positive S_H, positive ge in both arms and passed development and coverage in both arms, "
                         "otherwise both INCONCLUSIVE",
           "caveat": "screening data on one A100: one draw, no pooling, no intervals; mixed versus density-only "
                     "allocation at one total pressure slope and identical d kappa_b, not a single-coefficient test; "
                     "flux moments in a periodic box, no net heating or confinement claim; work and source are not "
                     "integrated; the fixed clock is descriptive"}
    return sc.t172.finite(out)


# ------------------------------------------------------------------------------------------------- driver

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    ap.add_argument("--seed", type=int, choices=SEEDS, required=True)
    a = ap.parse_args(argv)
    try:
        out = score(a.root, a.seed)
        text = json.dumps(out, indent=1, allow_nan=False) + "\n"
    except (Invalid, ValueError, KeyError, TypeError, AttributeError, IndexError, OSError) as e:
        print(f"{TEST}: not ready: {e}; nothing written", file=sys.stderr, flush=True)
        return 2
    dst = a.root / "findings" / f"t210_seed{a.seed}.json"
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(text, encoding="utf-8")
    tmp.replace(dst)
    f = out["primary"]["forecasts"]
    print(TEST, f"seed{a.seed}", {k: v["verdict"] for k, v in f.items() if k != "gate"},
          f"gate {f['gate']}", f"wall H/W {out['cost']['H_over_W_wall']:.3f}, "
          f"elapsed H/W {out['cost']['H_over_W_elapsed']:.3f}", flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
