"""T-215: offline score of the wide-box mixed T-203 arm (W) against the new wide-box density-only arm (H) (numpy only).

Same total pressure slope d (2 + eta_e) to rounding and identical d kappa_b, at 192^2; no runs.  The wide-box companion of
T-210 (96^2): mixed over density-only, orientation W - H, W/H, (W - H)/H.

Labels:
  W = the T-203 wide gradient arm logs/t203/seed1 (192^2, d = 0.2, eta_e = 0.5).  A fresh T-203 score (which itself
      re-scores T-197, T-196 and T-198 seed 1) must equal the saved findings/t203_score.json (numbers to 1e-12 relative,
      t194_score.agree); W is then reloaded through the T-203 gates (t203_score.load_control and load_treatment), and
      its run.json, platform.json and saved hashes must not change while reading.
  H = the NEW wide density-only arm logs/t215/seed1 (d = (0.2 x 0.1875)/0.15 = 0.25000000000000006, eta_e = 0), written
      by scripts/t215_wide_density.py through the same wide driver (record schema of T-203 W).

Checks on H (any failure: exit 2, nothing written).
  run.json and platform.json keys equal to W's; test (T-191 driver), combo, n_steps, diag_every, n_samples, seed,
     ion_ppc, electron_ppc and dt exactly W's; complete; seed 1, 512/512.  config equal to W's key by key (exact type and
     value) except d (exactly (0.2 * 0.1875) / 0.15) and eta_e (float 0.0); eta_i float 0.0; W d float 0.2 and eta_e
     float 0.5; 192^2 grid (t197 band count) with 512 ions per cell.  Pressure balance as T-210 (t210_score.pressure):
     kappa_b exactly 0.15 (H) and 0.1875 (W), d kappa_b identical in binary64, total slopes within 2e-16.
     config_changes as W's, with d / eta_e / eta_i allowed as additions equal to config.  config_check exactly
     {identical: true, reference: "T-203 seed1 192x192"}; every call on W's start device; calls = devices; wall time
     finite and positive; series keys as W's; series and diagnostics hashes differ from W, the T-197 wide box and the
     T-196 control.
  matched_start: the T-203 key set with gpu_vs_flat replaced by gpu_vs_mixed.  passed, seed 1, 512/512, cuda device as
     W, recipe "T-167 x2", experiment T-215.  Full ion array (with the orbit coordinate xi), weights and electrons
     identical to W: ions_sha256, reference_ions_sha256, electrons_sha256 and weights_sha256 equal W's ions / electrons /
     weights hashes; control_sha256 equals W's arrays_sha256; xi_max_error in [0, 1e-12); cpu_relative and gpu_vs_mixed
     {phi, db, e} in [0, 1e-5); tile_relative four such dicts in [0, 1e-2) (against the 96^2 T-196 fields, as T-197);
     leak_fraction in [0, 1e-3).  Field archive present with its digest.  state.json complete, same start record.
  sources: platform.json sources equal run.json sources; lhd_box2d.py (solver), t191_diag.py (recorder) and
     t191_counts.py (driver) hashes equal W's; scripts/t215_wide_density.py recorded and equal to the SHA-256 of the
     local file (refused if the local file is missing or differs).  platform.json: test T-215, versions equal W's (the
     same A100 80GB stack), elapsed finite, positive, not below the wall time of a single call.
  series as T-191; diagnostics as T-197 (97 signed |m_y| bands, the wide-box mode count); band and anchor closures.

Scoring as T-210 (labels H, W).  Primary clock = each arm's first global maximum of W over the complete record, an
earlier minimum with ln growth >= 6 and peak + [30, 130] covered (t205_score.global_development), first 8 x floor(n/8)
samples, mean of 8 block means; fixed clock 488..767 x 87, descriptive, with the original development flags.  D with each
run's own 2 d; signed electric and magnetic parts; S = qe + particle and qe + anchor; (qe - ge)/ge; T-187 moments;
signed |m_y| band means with W - H per band and the long-wave sums (0 < k_y <= 14 rho_i^-1); w2i / w2e maxima; signs of
the S and per-particle changes by ion definition and clock.

Forecasts, primary clock only, strict, scored separately, no pooling (t205_score.forecasts):
  S_falls_gt_10pct: S_W / S_H - 1 < -0.10 (S_W < 0.90 S_H).
  reduced_per_particle_rises: (qe - ge)/ge strictly higher in W than in H.
  Both need positive S_H, positive ge in both arms and passed development and coverage in both arms; otherwise both
  INCONCLUSIVE.

Box contrast, descriptive, both clocks, both ion definitions: S_W/S_H here (positive S_H only) against the T-210 seed 1
96^2 ratio on the same clock.  findings/t210_seed1.json must equal a fresh t210_score.score(root, 1) (t194_score.agree).
A sign reversal of S_W - S_H between the boxes, or |ratio_192 - ratio_96| >= 0.10, flags box sensitivity.  One pair per
box size, the two sizes on different hardware (96^2 A100 40GB, 192^2 A100 80GB): exploratory, no pooling.

Output findings/t215_seed1.json, atomic, only when every check passes.  runs.H carries the six T-210 runs keys (hashes
and matched_start).  No arguments (--root only for tests).

    .venv/Scripts/pythonw.exe scripts/launch.py --slot cpu --name "T-215 score" --expect-seconds 240 -- scripts/t215_score.py > logs/t215_scoring.out 2>&1
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

import t203_score as t203
import t210_score as t210

t205, t197, t196 = t210.t205, t203.t197, t203.t196
t198, t191, t193, t194 = t210.t198, t210.t191, t210.t193, t210.t194
sc, comp = t210.sc, t210.comp
Invalid, exact, agree = t210.Invalid, t210.exact, t194.agree
TEST, SEED = "T-215", t203.SEED
IONS, ELECTRONS, RECIPE = t203.IONS, t203.ELECTRONS, t203.RECIPE
D_W, ETA_E_W = t210.D_W, t210.ETA_E_W
D_H, ETA_E, ETA_I = t210.D_H, t210.ETA_E, t210.ETA_I        # 0.25000000000000006: d kappa_b identical in binary64
CHANGED = t210.CHANGED
REFERENCE = "T-203 seed1 192x192"
MS_KEYS = tuple("gpu_vs_mixed" if k == "gpu_vs_flat" else k for k in t203.MS_KEYS)
HASHES = t203.HASHES
FIELD_LIMIT, TILE_LIMIT, LEAK_LIMIT, XI_LIMIT = t203.FIELD_LIMIT, t203.TILE_LIMIT, t203.LEAK_LIMIT, t203.XI_LIMIT
SOURCES = t196.SOURCES                                      # solver, recorder, driver
LAUNCHER = "scripts/t215_wide_density.py"
LABELS = t205.LABELS
SENSITIVITY = 0.10                                          # |S_W/S_H (192^2) - S_W/S_H (96^2)|
TERMS = ("particle", "anchor")
TEXT = {"S_falls_gt_10pct": "S_W < 0.90 S_H: S = qe + ion particle moment, wide mixed T-203 (W) over wide density-only "
                            "T-215 (H), S_W/S_H - 1 < -0.10",
        "reduced_per_particle_rises": "(qe - ge)/ge strictly higher in wide mixed W than in wide density-only H"}


# ------------------------------------------------------------------------------------------------- inputs

def load_mixed(root):
    """W = T-203 seed 1: fresh T-203 score equal to the saved one, then the W run through the T-203 gates."""
    p = root / "findings" / "t203_score.json"
    saved = sc.read_json(p, "T-203 score")
    if saved.get("test") != "T-203" or not exact(saved.get("seed"), SEED):
        raise Invalid("findings/t203_score.json is not the saved T-203 score for seed 1")
    info = {"path": "findings/t203_score.json", "sha256": sc.sha_bytes(p.read_bytes())}
    fresh = json.loads(json.dumps(t203.score(root), allow_nan=False))
    bad = agree(fresh, saved)
    if bad:
        raise Invalid(f"T-203 re-score differs from the saved file at {bad[:5]}")
    ctl, cmeta, cplat, _, others = t203.load_control(root)
    wi = t203.load_treatment(root, ctl, cmeta, cplat, others)
    d = root / "logs" / "t203" / f"seed{SEED}"
    wmeta = sc.read_json(d / "run.json", "W run.json")
    wplat = sc.read_json(d / "platform.json", "W platform.json")
    try:
        same = (wmeta.get("series_sha256") == wi["series_sha256"] == saved["runs"]["W"]["series_sha256"]
                and wmeta.get("diagnostics_sha256") == wi["diagnostics_sha256"]
                == saved["runs"]["W"]["diagnostics_sha256"]
                and wmeta.get("matched_start") == wi["matched_start"]
                and wplat.get("versions") == wi["platform"]["versions"])
    except (KeyError, TypeError) as e:
        raise Invalid(f"findings/t203_score.json incomplete: {e}") from e
    if not same:
        raise Invalid("W: T-203 files changed while reading")
    return wi, wmeta, wplat, info, others | {ctl["series_sha256"], ctl["diagnostics_sha256"]}


def load_small(root):
    """The saved T-210 seed 1 score (96^2 mixed over density-only), re-scored afresh and equal everywhere."""
    p = root / "findings" / f"t210_seed{SEED}.json"
    saved = sc.read_json(p, f"T-210 seed {SEED}")
    if saved.get("test") != "T-210" or not exact(saved.get("seed"), SEED):
        raise Invalid(f"findings/t210_seed{SEED}.json is not the saved T-210 score for seed {SEED}")
    fresh = json.loads(json.dumps(t210.score(root, SEED), allow_nan=False))
    bad = agree(fresh, saved)
    if bad:
        raise Invalid(f"T-210 seed {SEED} re-score differs from the saved file at {bad[:5]}")
    return fresh, {"path": f"findings/t210_seed{SEED}.json", "sha256": sc.sha_bytes(p.read_bytes())}


def check_start(ms, wms, start_dir):
    if not isinstance(ms, dict) or set(ms) != set(MS_KEYS):
        raise Invalid(f"H matched_start keys differ from the T-215 record: {sorted(set(ms or {}) ^ set(MS_KEYS))}")
    for k, v in (("passed", True), ("seed", SEED), ("ion_ppc", IONS), ("electron_ppc", ELECTRONS),
                 ("recipe", RECIPE), ("experiment", TEST), ("device", wms["device"])):
        if not exact(ms[k], v):
            raise Invalid(f"H matched_start {k} = {ms[k]!r}, expected {v!r}")
    if not str(ms["device"]).startswith("cuda"):
        raise Invalid(f"H matched_start device {ms['device']!r} is not cuda")
    t191.hex64(ms, HASHES, "H matched_start")
    for k, wk in (("ions_sha256", "ions_sha256"), ("reference_ions_sha256", "ions_sha256"),
                  ("electrons_sha256", "electrons_sha256"), ("weights_sha256", "weights_sha256"),
                  ("control_sha256", "arrays_sha256")):
        if ms[k] != wms[wk]:
            raise Invalid(f"H {k} differs from W {wk}: the start is not the identical T-203 marker load")
    rel = {k: t197.rel_dict(ms[k], FIELD_LIMIT, k) for k in ("cpu_relative", "gpu_vs_mixed")}
    tiles = ms["tile_relative"]
    if not isinstance(tiles, list) or len(tiles) != 4:
        raise Invalid(f"H matched_start tile_relative is not four tiles: {tiles!r}")
    tiles = [t197.rel_dict(t, TILE_LIMIT, f"tile_relative[{i}]") for i, t in enumerate(tiles)]
    leak, xi = ms["leak_fraction"], ms["xi_max_error"]
    if type(leak) not in (int, float) or not math.isfinite(leak) or not 0 <= leak < LEAK_LIMIT:
        raise Invalid(f"H matched_start leak_fraction {leak!r} not in [0, {LEAK_LIMIT})")
    if type(xi) not in (int, float) or not math.isfinite(xi) or not 0 <= xi < XI_LIMIT:
        raise Invalid(f"H xi_max_error {xi!r} not in [0, {XI_LIMIT:g})")
    p = start_dir / f"initial-{ms['arrays_sha256']}.npz"
    if not p.exists() or sc.sha_bytes(p.read_bytes()) != ms["arrays_sha256"]:
        raise Invalid(f"H initial field archive {p.name} missing or altered")
    return {"changed": [], "ions_equal_W": True, "reference_ions_equal_W": True, "electrons_equal_W": True,
            "weights_equal_W": True, "control_equal_W_arrays": True,
            "start_archive_equal_to_W": ms["arrays_sha256"] == wms["arrays_sha256"], "recipe": RECIPE,
            "control_sha256": ms["control_sha256"], "xi_max_error": xi, **rel, "tile_relative": tiles,
            "tile_relative_max": max(max(t.values()) for t in tiles), "leak_fraction": leak,
            "leak_equal_W": leak == wms["leak_fraction"]}


def check_config(meta, wmeta):
    cfg, wcfg = meta["config"], wmeta["config"]
    if not isinstance(cfg, dict) or not isinstance(wcfg, dict):
        raise Invalid("H: config missing")
    diff = sorted(k for k in set(cfg) | set(wcfg) if k not in cfg or k not in wcfg or not exact(cfg[k], wcfg[k]))
    if (diff != CHANGED or not exact(cfg["d"], D_H) or not exact(cfg["eta_e"], ETA_E)
            or not exact(cfg["eta_i"], ETA_I) or not exact(wcfg["d"], D_W) or not exact(wcfg["eta_e"], ETA_E_W)):
        raise Invalid(f"H: config differs from W in {diff} (expected only d = {D_H!r}, eta_e = {ETA_E}; "
                      f"eta_i = {ETA_I}; W d = {D_W}, eta_e = {ETA_E_W})")
    if cfg["ny"] // 2 + 1 != t197.N_MY or cfg["n_ion"] != IONS * cfg["nx"] * cfg["ny"]:
        raise Invalid(f"H: grid {cfg['nx']}x{cfg['ny']} or n_ion {cfg['n_ion']} not 192^2 at {IONS} per cell")
    slopes = t210.pressure({"H": cfg, "W": wcfg})
    ch, wch = meta["config_changes"], wmeta["config_changes"]
    if (not isinstance(ch, dict) or not isinstance(wch, dict) or not set(wch) <= set(ch) <= set(wch) | {"d", "eta_e", "eta_i"}
            or not all(exact(ch[k], cfg[k]) for k in ch) or not all(exact(ch[k], wch[k]) for k in wch)):
        raise Invalid("H: config_changes differ from W's other than an added d / eta_e / eta_i")
    return {"H": t205.arm_config(cfg), "W": t205.arm_config(wcfg)}, slopes


def check_sources(src, whashes, root):
    """Unchanged solver, recorder and driver; the launcher recorded and identical to the local file."""
    hashes = {n: t193.source_hash(src, n, "H sources") for n in SOURCES}
    bad = sorted(n for n, h in hashes.items() if h != whashes[n])
    if bad:
        raise Invalid(f"H: solver, recorder or driver source hash differs from W: {bad}")
    t191.hex64(src, (LAUNCHER,), "H sources")
    local = root / LAUNCHER
    if not local.exists() or sc.sha_bytes(local.read_bytes()) != src[LAUNCHER]:
        raise Invalid(f"H: {LAUNCHER} recorded hash does not match the local file (missing or changed)")
    return hashes, {"solver_recorder_driver_equal_W": True, "launcher": LAUNCHER, "launcher_sha256": src[LAUNCHER],
                    "launcher_matches_local": True}


def load_density(root, wi, wmeta, wplat, others):
    d = root / "logs" / "t215" / f"seed{SEED}"
    meta = sc.read_json(d / "run.json", "H run.json")
    state = sc.read_json(d / "state.json", "H state.json")
    plat = sc.read_json(d / "platform.json", "H platform.json")
    wms = wi["matched_start"]
    try:
        for what, a, b in (("run.json", meta, wmeta), ("platform.json", plat, wplat)):
            if set(a) != set(b):
                raise Invalid(f"H {what} keys differ from W's: {sorted(set(a) ^ set(b))}")
        for k, v in (("test", wmeta["test"]), ("combo", wmeta["combo"]), ("complete", True),
                     ("n_steps", wmeta["n_steps"]), ("diag_every", wmeta["diag_every"]),
                     ("n_samples", wmeta["n_samples"]), ("seed", SEED), ("ion_ppc", IONS),
                     ("electron_ppc", ELECTRONS), ("dt", wmeta["dt"])):
            if not exact(meta[k], v):
                raise Invalid(f"H: {k} = {meta[k]!r}, expected {v!r}")
        if not exact(meta["seed"], wmeta["seed"]) or meta["test"] != "T-191":
            raise Invalid(f"H: seed {meta['seed']!r} or driver test {meta['test']!r} not W's T-191 seed 1")
        configs, slopes = check_config(meta, wmeta)
        want = {"identical": True, "reference": REFERENCE}
        if meta["config_check"] != want or meta["config_check"]["identical"] is not True:
            raise Invalid(f"H: config_check {meta['config_check']!r}, expected {want!r}")
        ms = meta["matched_start"]
        devs, wall, calls = meta["devices"], meta["wall_seconds"], meta["calls"]
        if (not isinstance(devs, list) or not devs or not all(x == wms["device"] for x in devs)
                or type(calls) is not int or calls != len(devs)):
            raise Invalid(f"H: devices {devs!r} not all {wms['device']!r} or calls inconsistent")
        if type(wall) not in (int, float) or not math.isfinite(wall) or wall <= 0:
            raise Invalid(f"H: wall_seconds {wall!r}")
        start = check_start(ms, wms, d / "start")
        if state.get("complete") is not True or state.get("matched_start") != ms:
            raise Invalid("H: state.json not complete or start record differs")
        for k in ("series_sha256", "diagnostics_sha256"):
            if not isinstance(meta[k], str) or meta[k] == wi[k] or meta[k] in others:
                raise Invalid(f"H: {k} missing or equal to the T-203, T-197 or T-196 record (a copy)")
        if sorted(meta["series_keys"] or []) != sorted(wmeta["series_keys"] or []):
            raise Invalid("H: series keys differ from W's")
        src = meta["sources"]
        if not isinstance(src, dict) or not src or plat["sources"] != src:
            raise Invalid("H: platform.json sources differ from run.json sources")
        hashes, source_check = check_sources(src, wi["sources"], root)
        el, ver = plat["elapsed"], plat["versions"]
        if plat["test"] != TEST:
            raise Invalid(f"H: platform.json test {plat['test']!r}")
        if ver != wplat["versions"] or ver != wi["platform"]["versions"]:
            raise Invalid("H: platform versions differ from W (not the same A100 80GB and stack)")
        if type(el) not in (int, float) or not math.isfinite(el) or el <= 0 or (calls == 1 and el < wall):
            raise Invalid(f"H: platform elapsed {el!r} (run wall {wall!r}, calls {calls})")
        ly = float(meta["config"]["ly"])
    except (KeyError, TypeError, AttributeError) as e:
        raise Invalid(f"H: run.json or platform.json incomplete: {e}") from e
    z = sc.load_series(d / "series.npz", meta["series_sha256"], meta["series_keys"])
    missing = [k for k in ("step", *sc.SERIES_1D, "kys", "ky") if k not in z]
    if missing:
        raise Invalid(f"H: series keys missing {missing}")
    g = sc.check_series(z, meta["dt"], "H")
    diag = t197.load_diagnostics(d / "diagnostics.npz", meta, "H")
    return {"combo": meta["combo"], "g": g, "steps": sc.STEPS, "diag": diag,
            "band_checks": t191.check_bands(g, diag, "H"), "series_sha256": meta["series_sha256"],
            "diagnostics_sha256": meta["diagnostics_sha256"], "config_check": meta["config_check"],
            "matched_start": ms, "start": start, "sources": hashes, "source_check": source_check,
            "configs": configs, "pressure": slopes, "ly": ly, "platform": {"elapsed": float(el), "versions": ver},
            "cost": {"wall_seconds": float(wall), "calls": calls, "devices": devs,
                     "wall_seconds_per_1000_steps": float(wall) / sc.N_END * 1000}}


# ------------------------------------------------------------------------------------------------ scoring

def diagnostics(diag, idx, ky):
    """T-198 summaries (moments, signed band means, W - H per band) plus the long-wave sums of each arm."""
    d = t198.diagnostics(diag, idx)
    long = (ky > 0) & (ky <= t197.LONG_WAVE)
    lw = {k: {lab: float(np.sum(np.asarray(d[lab]["bands_mean"][k])[long])) for lab in LABELS} for k in t191.BANDS}
    for v in lw.values():
        v["W_minus_H"] = v["W"] - v["H"]
    d["long_wave"] = {"ky": [0.0, t197.LONG_WAVE], "excludes_ky0": True,
                      "m_y": [int(i) for i in np.nonzero(long)[0]], "channels": lw}
    return d


def contrast(wide, small, clock):
    """S_W/S_H at 192^2 against T-210 seed 1 at 96^2 on the same clock, each ion definition; descriptive."""
    if wide is None or small is None:
        return {"clock": clock, "comparison": None,
                "reason": "energy comparison missing for " +
                          ", ".join(n for n, x in (("T-215", wide), ("T-210 seed 1", small)) if x is None)}
    out = {}
    for term in TERMS:
        w, s = wide["qe_plus_" + term], small["qe_plus_" + term]
        rw = w["W"] / w["H"] if w["H"] > 0 else None
        rs = s["W"] / s["H"] if s["H"] > 0 else None
        diff = None if rw is None or rs is None else rw - rs
        dw, ds = w["W_minus_H"], s["W_minus_H"]
        rev = dw < 0 < ds or ds < 0 < dw
        out["S_" + term] = {"wide_H": w["H"], "wide_W": w["W"], "wide_W_minus_H": dw, "wide_ratio": rw,
                            "small_H": s["H"], "small_W": s["W"], "small_W_minus_H": ds, "small_ratio": rs,
                            "wide_minus_small_ratio": diff, "abs_ratio_change": None if diff is None else abs(diff),
                            "sign_reversal": rev,
                            "box_sensitive": True if rev else (None if diff is None else abs(diff) >= SENSITIVITY)}
    return {"clock": clock, "comparison": out}


def score(root):
    root = Path(root)
    wi, wmeta, wplat, saved_info, others = load_mixed(root)
    small, small_info = load_small(root)
    h = load_density(root, wi, wmeta, wplat, others)
    runs = {"H": h, "W": wi}
    if h["ly"] != wi["ly"]:
        raise Invalid("H: ly differs from W")
    ky = t197.band_ky(h["ly"], t197.N_MY)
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
        dg = diagnostics(diag, pi, ky)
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
    fixed_diag = diagnostics(diag, idx, ky)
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
    sg = {"primary": t210.signs(primary["energy"]) if "energy" in primary else None, "fixed": t210.signs(fixed["energy"])}
    # One clock alone cannot establish agreement between clocks.
    seen = [v for c in sg.values() if c for v in (c["S_particle"], c["S_anchor"])]
    sg["S_sign_same_across_ion_definition_and_clock"] = len(set(seen)) == 1 if len(seen) == 4 else None

    box = {"primary": contrast(primary.get("energy"), small["primary"].get("energy"), "global peak"),
           "fixed": contrast(fixed["energy"], small["fixed"]["energy"], "fixed"),
           "threshold": SENSITIVITY,
           "small": {"test": "T-210", "seed": SEED, "labels": small["labels"], "inputs": small["inputs"],
                     "forecasts": {k: v.get("verdict") for k, v in small["primary"]["forecasts"].items()
                                   if k != "gate"}}}

    w = runs["W"]
    keep = ("combo", "series_sha256", "diagnostics_sha256", "config_check", "matched_start", "band_checks")
    gate = primary["forecasts"]["gate"]
    out = {"test": TEST, "what": __doc__.strip().splitlines()[0], "seed": SEED,
           "inputs": {"t203_saved_score": saved_info, "t210_saved_score": small_info,
                      "mixed": f"logs/t203/seed{SEED}", "density_only": f"logs/t215/seed{SEED}"},
           "labels": {"W": f"A100 80GB 192^2 512/512, d = {D_W:g}, eta_e = {ETA_E_W:g}, eta_i = 0 (wide mixed T-203)",
                      "H": f"A100 80GB 192^2 512/512, d = {D_H!r}, eta_e = {ETA_E:g}, eta_i = {ETA_I:g}, density only, "
                           "identical T-203 marker start, same stack, solver, recorder and driver (new T-215 run)"},
           "orientation": "W - H, W/H and (W - H)/H: mixed over density-only, as T-210",
           "config_differs_W_vs_H_in": CHANGED, "config": h["configs"], "pressure": h["pressure"],
           "start": h["start"], "sources": h["sources"], "source_check": h["source_check"],
           "platform": {"H": h["platform"], "W": w["platform"]},
           "runs": {lab: {k: r[k] for k in keep} for lab, r in runs.items()},
           "ky": {"bands": [float(x) for x in ky], "series": {lab: [float(x) for x in r["g"]["ky"]]
                                                              for lab, r in runs.items()},
                  "units": "rho_i^-1; bands k_y = 2 pi m_y / ly, m_y = 0 .. ny/2"},
           "cost": {"H": h["cost"], "W": w["cost"],
                    "H_over_W_wall": h["cost"]["wall_seconds"] / w["cost"]["wall_seconds"],
                    "H_elapsed": h["platform"]["elapsed"], "W_elapsed": w["platform"]["elapsed"],
                    "H_over_W_elapsed": h["platform"]["elapsed"] / w["platform"]["elapsed"],
                    "note": "VM elapsed from driver entry to completed output; transfer and setup not included"},
           "record_ends": {lab: t196.record_ends(r) for lab, r in runs.items()},
           "w2_max": w2, "sign_checks": sg, "primary": primary, "fixed": fixed, "box_contrast": box,
           "stop_and_review": not gate["passed"],
           "definitions": {"D": "(gi + ge)/(2 d), d from each run's own config", "electric": "total - magnetic",
                           "magnetic": "geb, qeb; qeb - geb", "reduced": "qe_minus_ge = qe - ge",
                           "S": "qe + T-187 ion particle moment (orbit-centre alternative: qe + anchor)",
                           "kappa_b": "beta/2 + beta_e eta_e/2 + beta_i eta_i/2 (lhd_box2d.BoxConfig)",
                           "ratio": "W/H", "difference": "W - H", "relative_change": "(W - H)/H for positive H",
                           "bands": "signed |m_y| spectra, sum over |m_y| = series",
                           "long_wave": f"sum of signed band means over 0 < k_y <= {t197.LONG_WAVE:g} rho_i^-1",
                           "moments": "T-187 particle, anchor (= qi), storage (ion kinetic energy)",
                           "box_ratio": "S_W/S_H for positive S_H, 192^2 (T-215) and 96^2 (T-210 seed 1), same clock",
                           "box_sensitive": f"S_W - S_H of opposite strict sign in the two boxes, or "
                                            f"|ratio_192 - ratio_96| >= {SENSITIVITY:g}"},
           "prediction": "primary clock, scored separately: S_falls_gt_10pct (S_W < 0.90 S_H) and "
                         "reduced_per_particle_rises ((qe - ge)/ge strictly higher in wide mixed W than wide "
                         "density-only H); positive S_H, positive ge in both arms and passed development and coverage "
                         "in both arms, otherwise both INCONCLUSIVE",
           "caveat": "one pair at 192^2 (one draw, seed 1) against one pair at 96^2, the two sizes on different "
                     "hardware (A100 40GB and A100 80GB): exploratory only, no pooling, no intervals, no "
                     "qualification; mixed versus density-only allocation at one total pressure slope and identical "
                     "d kappa_b, not a single-coefficient test; flux moments in a periodic box, no net heating or "
                     "confinement claim; work and source not integrated; the fixed clock is descriptive"}
    return sc.t172.finite(out)


# ------------------------------------------------------------------------------------------------- driver

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    a = ap.parse_args(argv)
    try:
        out = score(a.root)
        text = json.dumps(out, indent=1, allow_nan=False) + "\n"
    except (Invalid, ValueError, KeyError, TypeError, AttributeError, IndexError, OSError) as e:
        print(f"{TEST}: not ready: {e}; nothing written", file=sys.stderr, flush=True)
        return 2
    dst = a.root / "findings" / f"t215_seed{SEED}.json"
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(text, encoding="utf-8")
    tmp.replace(dst)
    f = out["primary"]["forecasts"]
    print(TEST, f"seed{SEED}", {k: v["verdict"] for k, v in f.items() if k != "gate"}, f"gate {f['gate']}",
          {c: out["box_contrast"][c]["comparison"] and {k: x["box_sensitive"]
                                                        for k, x in out["box_contrast"][c]["comparison"].items()}
           for c in ("primary", "fixed")},
          f"wall H/W {out['cost']['H_over_W_wall']:.3f}, elapsed H/W {out['cost']['H_over_W_elapsed']:.3f}",
          flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
