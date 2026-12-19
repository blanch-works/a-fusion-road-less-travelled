"""T-229: offline score of the local equal-slope run (eta_e = eta_i = 0.25) against the archived T-218 seed 2 controls
W (electron gradient) and J (ion gradient) (numpy only, CPU, no runs).

Design: records/LAB_RECORD.md T-229 (forecasts frozen after T-227, before any T-229 result).  Seed 2 only, no flags.
Orientation split over X: split - X and split/X for X = W and J.  No pooling, one draw per arm.
  split = logs/t229/seed2, written by scripts/t229_split.py through the T-191 count driver on the local workstation GPU
          (130,500 steps, 1501 samples at stride 87, T-213 ion recorder).  d = 0.2, eta_e = eta_i = 0.25.
  W     = A100 T-198 seed 2, logs/t198/seed2 (d = 0.2, eta_e = 0.5, eta_i = 0; 87,000 steps).
  J     = A100 T-218 seed 2, logs/t214/seed2 (d = 0.2, eta_e = 0, eta_i = 0.5; 174,000 steps).
  Controls: a fresh T-218 score (t218_score.score, which re-scores T-210, T-198, T-194, T-193 and T-191 and loads W
  and J through every T-198 / T-214 / T-209 gate) must equal the saved findings/t218_seed2.json (t198.agree) with its
  gate passed; W and J are the runs that fresh score loaded.  J run.json must still carry those hashes and start.

Checks on split (any failure: exit 2, nothing written).
  run.json: exactly the T-191 driver keys; test T-229; combo, dt and diag_every exactly W's; complete; seed 2; 512/512;
     n_steps 130,500, n_samples 1501.  config: W's keys, equal key by key (exact type and value) except eta_e and
     eta_i (float 0.25) and t_end (float, 130,500 dt to relative 1e-12); d exactly 0.2.  kappa_b (lhd_box2d.BoxConfig)
     within one binary64 spacing of W's 0.1875 (two half increments may round one unit below one full increment), total
     pressure slope d (2 + eta_e + eta_i) identical to W's and J's.  config_changes exactly n_ion, n_ele (W's) and
     t_end (config).  config_check exactly the T-229 launcher record.  devices: every call on the start device (cuda),
     calls = devices >= 1 (resumes allowed), wall time finite and positive.  series and diagnostics hashes well formed
     and new (not W, J, H or any record those scores reload).  series_keys, diagnostics_keys, diagnostics_dtypes as W;
     diagnostics_shapes W's with 1501 samples; paths with W's keys.
  matched_start: exactly the T-229 start keys.  passed, seed 2, 512/512, recipe T-167, experiment T-229, cuda device.
     Electrons and weights equal to the T-190 seed2|m512 donor (findings/t190_donors.json, all passed); ions differ
     from it (orbit coordinate recomputed for eta_i = 0.25).  xi_max_error in [0, 1e-12); gpu_vs_W and cpu_relative
     {phi, db, e} each in [0, 1e-5).  Initial field archive present with its digest.  Raw marker and field-archive
     identity with the A100 W start is reported, not required (cross-platform).  state.json complete, same start
     record, no paused snapshot or prefix hash left.
  sources: exactly the 12 T-191 driver entries plus the six T-229 entries.  scripts/t229_split.py, t211_density.py,
     t213_diag.py, findings/t218_seed2.json and the W and J run.json files each equal to the current local file, as
     t190_donors.json.  Solver, recorder and driver (lhd_box2d.py, t191_diag.py, t191_counts.py) equal to W's and J's.
  series and diagnostics: hashes and keys as recorded, steps 0, 87, ..., 130,500, t = step dt exactly, finite, W > 0,
     one k_y = 0 bin, diagnostics shapes and dtypes; every signed band sum and the anchor moment against the series per
     sample (T-191 tolerance).

Primary clock (matched age, scored).  Each arm's first global maximum of W over its complete record; an earlier minimum
with ln growth >= 6; peak + [30, 130] inclusive covered; first 8 x floor(n/8) samples; mean of 8 equal block means.
Per arm: D with its own 2 d; qe, ge, qe - ge with signed electric and magnetic parts; qi; T-187 particle, anchor and
storage moments; signed |m_y| band means; S = qe + particle and the orbit-centre alternative qe + anchor with their
8 block means; (qe - ge)/ge and qe/ge.  Fixed clock (descriptive): samples 488 .. 767 in every record, with the
original development flags.  w2i / w2e maxima; signs of the S changes by ion definition and clock; costs per arm.

Forecasts (seed 2, matched age, strict, scored separately), r = S_split / S_W with S = qe + particle:
  S_split_over_S_W_lt_050: r < 0.50.
  S_split_over_S_W_gt_005: r > 0.05.
  Both need development and coverage passed in split and W and S_W > 0; otherwise both INCONCLUSIVE.
Scheduling branch (separate from the forecasts, the T-229 decision rule).  Eligible when the forecast gate passed:
  r >= 0.50 park. Further work requires positive totals and a consistent split vs W sign on both clocks
  with both ion moments. 0.20 < r < 0.50 review the saved split tail. 0 < r <= 0.20 review split magnetic feedback.
  Not eligible: split grew but peak + 130 lies beyond its record (W passed) -> a separate continuation review is
  allowed; any other failed growth or gate -> defer; an invalid record writes nothing (defer).
Flux moments in a periodic box: no net heating or confinement claim.  No second draw by default.

Output findings/t229_seed2.json, atomic, only when every check passes.

    pythonw scripts/launch.py --slot cpu --name "T-229 score" --expect-seconds 60 -- scripts/t229_score.py
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

import t209_score as t209
import t211_score as t211
import t214_score as t14
import t218_score as t218

t205, t210, t198 = t14.t205, t14.t210, t14.t198
t191, t193 = t14.t191, t14.t193
sc, comp = t14.sc, t14.comp
Invalid, exact = t14.Invalid, t14.exact
TEST = "T-229"
SEED = 2
ARMS, REFS, GATED = ("split", "W", "J"), ("W", "J"), ("split", "W")
D, ETA = 0.2, 0.25
KAPPA = 0.1875                                                         # W and J kappa_b
CHANGED = ["eta_e", "eta_i", "t_end"]
N_END, STEPS, N_SAMPLES = t209.N_END, t209.STEPS, t209.N_SAMPLES       # 130,500, 0 .. 130,500 by 87, 1501
COMBO = f"seed{SEED}_i512_e512"
CONFIG_CHECK = {"identical": True, "reference": "T-198 seed2, config except slopes and length",
                "scope": "Cross-platform comparison. Local T-190 donor, W field gate."}
RUN_KEYS = ("test", "combo", "complete", "dt", "n_steps", "diag_every", "n_samples", "seed", "ion_ppc",
            "electron_ppc", "config", "config_changes", "config_check", "matched_start", "devices", "calls",
            "wall_seconds", "series_sha256", "series_keys", "diagnostics_sha256", "diagnostics_keys",
            "diagnostics_shapes", "diagnostics_dtypes", "sources", "paths")
START_KEYS = ("passed", "seed", "ion_ppc", "electron_ppc", "device", "recipe", "ions_sha256", "electrons_sha256",
              "weights_sha256", "arrays_sha256", "gpu_vs_W", "cpu_relative", "experiment", "xi_max_error")
START_HASHES = ("ions_sha256", "electrons_sha256", "weights_sha256", "arrays_sha256")
DRIVER_SOURCES = ("t172_dense_run.py", "lhd_box2d.py", "t169_start.py", "t167_start_audit.py", "t191_counts.py",
                  "t191_start.py", "t191_diag.py", "t175_species_run.py", "t175_start.py", "t168_start_fields.py",
                  "t145_lhd_box.py", "t190_donors.json")
W_RUN, J_RUN, T218_SAVED = "logs/t198/seed2/run.json", "logs/t214/seed2/run.json", "findings/t218_seed2.json"
ADDED = ("scripts/t229_split.py", "scripts/t211_density.py", "scripts/t213_diag.py", T218_SAVED, W_RUN, J_RUN)
DONOR_FILE, DONOR_KEY = "findings/t190_donors.json", f"seed{SEED}|m512"
SOLVER = ("lhd_box2d.py", "t191_diag.py", "t191_counts.py")
XI_LIMIT, FIELD_LIMIT = t205.XI_LIMIT, sc.FIELD_LIMIT                   # 1e-12, 1e-5
FIXED = (488, 768)                                                     # absolute samples 488 .. 767
UPPER, LOWER = 0.50, 0.05
PARK, FEEDBACK = 0.50, 0.20
SIGNED = ("S_particle", "S_anchor", "R_over_ge")
FORECASTS = ("S_split_over_S_W_lt_050", "S_split_over_S_W_gt_005")
TEXT = {"S_split_over_S_W_lt_050": f"r = S_split/S_W < {UPPER:g}: S = qe + ion particle moment, local equal slopes "
                                   "T-229 (split) over the archived A100 T-198 seed 2 mixed arm (W), matched age",
        "S_split_over_S_W_gt_005": f"r = S_split/S_W > {LOWER:g}: S = qe + ion particle moment, local equal slopes "
                                   "T-229 (split) over the archived A100 T-198 seed 2 mixed arm (W), matched age"}
BRANCHES = {"park": f"r >= {PARK:g}: park the equal-slope line",
            "split_tail_review": f"{FEEDBACK:g} < r < {PARK:g}: review the saved equal-slope tail only",
            "split_feedback_review": f"r <= {FEEDBACK:g}: review a terminal continuation only for a rising split tail, then the conditional split magnetic "
                                             "feedback check",
            "continuation_review": "split grew but peak + 130 lies beyond its record: a separate continuation review "
                                   "is allowed (not scheduled here)",
            "defer": "failed development, nonpositive totals or inconsistent response signs"}


# ------------------------------------------------------------------------------------------------- inputs

def load_controls(root):
    """Fresh T-218 seed 2 score equal to the saved one, gate passed; W and J as that fresh score loaded them."""
    p = root / T218_SAVED
    raw, saved = t211.read_raw(p, "T-218 seed 2")
    if not isinstance(saved, dict) or saved.get("test") != "T-218" or not exact(saved.get("seed"), SEED):
        raise Invalid(f"{T218_SAVED} is not the saved T-218 seed 2 score")
    base, seen = t218.base, {}
    load_saved, load_ion = base.load_saved, base.load_ion

    def keep_saved(*a, **k):
        seen["saved"] = load_saved(*a, **k)
        return seen["saved"]

    def keep_ion(*a, **k):
        seen["J"] = load_ion(*a, **k)
        return seen["J"]

    # The very loads behind the fresh T-218 score, so W and J pass exactly the gates the saved score records.
    base.load_saved, base.load_ion = keep_saved, keep_ion
    try:
        fresh = json.loads(json.dumps(t218.score(root), allow_nan=False))
    finally:
        base.load_saved, base.load_ion = load_saved, load_ion
    bad = t198.agree(fresh, saved)
    if bad:
        raise Invalid(f"T-218 seed 2 re-score differs from the saved file at {bad[:5]}")
    if set(seen) != {"saved", "J"}:
        raise Invalid("T-218 re-score did not load W and J")
    w, h, wmeta, wplat, info, others = seen["saved"]
    j = seen["J"]
    jmeta = sc.read_json(root / J_RUN, "J run.json")
    try:
        pr = fresh["primary"]
        if pr["forecasts"]["gate"]["passed"] is not True or not all(
                pr["development"][lab]["passed"] is True for lab in REFS):
            raise Invalid("T-218 seed 2 gate or W / J development not passed")
        for lab, r in (("W", w), ("J", j)):
            for k in ("series_sha256", "diagnostics_sha256"):
                if saved["runs"][lab][k] != r[k]:
                    raise Invalid(f"{lab}: {k} differs from the saved T-218 score")
        if (jmeta["series_sha256"] != j["series_sha256"] or jmeta["diagnostics_sha256"] != j["diagnostics_sha256"]
                or jmeta["matched_start"] != j["matched_start"] or jmeta["complete"] is not True):
            raise Invalid("J: run.json changed while reading")
        t218_summary = {"gate": pr["forecasts"]["gate"],
                        "verdicts": {k: v["verdict"] for k, v in pr["forecasts"].items() if k != "gate"},
                        "timing_forecast": fresh["timing_forecast"]["verdict"]}
    except (KeyError, TypeError) as e:
        raise Invalid(f"T-218 seed 2 score or J run.json incomplete: {e}") from e
    others = set(others) | {r[k] for r in (w, h, j) for k in ("series_sha256", "diagnostics_sha256")}
    inputs = dict(info, t218_saved_score={"path": T218_SAVED, "sha256": sc.sha_bytes(raw)})
    return {"W": w, "J": j, "wmeta": wmeta, "jmeta": jmeta, "others": others, "inputs": inputs,
            "t218": t218_summary}


def donor(root):
    """T-190 seed 2 m512 donor record, qualified as t191_start.CountStart requires."""
    _, cpu = t211.read_raw(root / DONOR_FILE, "T-190 donors")
    try:
        h = cpu["settings"][DONOR_KEY]
        ok = cpu["all_passed"] is True and h["passed"] is True and all(v is True for v in h["flags"].values())
    except (KeyError, TypeError, AttributeError) as e:
        raise Invalid(f"T-190 donor {DONOR_KEY} incomplete: {e}") from e
    if not ok:
        raise Invalid(f"T-190 donor {DONOR_KEY} not qualified")
    t191.hex64(h, ("ions_sha256", "electrons_sha256", "weights_sha256"), "T-190 donor")
    return h


def check_meta(meta, wmeta, ms, others):
    """split run.json against W's: equal slopes, the longer record and run-specific records only."""
    if set(meta) != set(RUN_KEYS):
        raise Invalid(f"split run.json keys differ from the T-191 driver record: {sorted(set(meta) ^ set(RUN_KEYS))}")
    for k, v in (("test", TEST), ("combo", wmeta["combo"]), ("complete", True), ("dt", wmeta["dt"]),
                 ("n_steps", N_END), ("diag_every", wmeta["diag_every"]), ("n_samples", N_SAMPLES), ("seed", SEED),
                 ("ion_ppc", 512), ("electron_ppc", 512)):
        if not exact(meta[k], v):
            raise Invalid(f"split: {k} = {meta[k]!r}, expected {v!r}")
    if meta["combo"] != COMBO:
        raise Invalid(f"split: combo {meta['combo']!r}, expected {COMBO!r}")
    cfg, wcfg = meta["config"], wmeta["config"]
    if not isinstance(cfg, dict) or set(cfg) != set(wcfg):
        raise Invalid("split: config keys differ from W's")
    diff = sorted(k for k in wcfg if not exact(cfg[k], wcfg[k]))
    t_end = cfg["t_end"]
    if (diff != CHANGED or not exact(cfg["eta_e"], ETA) or not exact(cfg["eta_i"], ETA) or not exact(cfg["d"], D)
            or not exact(wcfg["eta_e"], 0.5) or not exact(wcfg["eta_i"], 0.0) or type(t_end) is not float
            or not math.isclose(t_end, N_END * meta["dt"], rel_tol=1e-12, abs_tol=0)):
        raise Invalid(f"split: config differs from W in {diff} (expected only eta_e = eta_i = {ETA} and t_end = "
                      f"{N_END} dt; d = {D}; W eta_e = 0.5, eta_i = 0), t_end {t_end!r}")
    ch, wch = meta["config_changes"], wmeta["config_changes"]
    keys = set(sc.CONFIG_CHANGES)
    if (not isinstance(ch, dict) or not isinstance(wch, dict) or set(ch) != keys
            or not all(exact(ch[k], cfg[k]) for k in keys)
            or not all(exact(ch[k], wch[k]) for k in ("n_ion", "n_ele"))):
        raise Invalid("split: config_changes are not exactly n_ion, n_ele (W's) and t_end (config)")
    if meta["config_check"] != CONFIG_CHECK or meta["config_check"]["identical"] is not True:
        raise Invalid(f"split: config_check {meta['config_check']!r}, expected {CONFIG_CHECK!r}")
    devs, wall, calls = meta["devices"], meta["wall_seconds"], meta["calls"]
    if (not isinstance(devs, list) or not devs or not all(exact(x, ms.get("device")) for x in devs)
            or not str(devs[0]).startswith("cuda") or type(calls) is not int or calls != len(devs)):
        raise Invalid(f"split: devices {devs!r} not all the cuda start device or calls {calls!r} inconsistent")
    if type(wall) not in (int, float) or not math.isfinite(wall) or wall <= 0:
        raise Invalid(f"split: wall_seconds {wall!r}")
    for k in ("series_sha256", "diagnostics_sha256"):
        v = meta[k]
        if not isinstance(v, str) or not sc.HEX64.match(v) or v in others:
            raise Invalid(f"split: {k} missing, malformed or equal to an existing control record")
    for k in ("series_keys", "diagnostics_keys", "diagnostics_dtypes"):
        if meta[k] != wmeta[k]:
            raise Invalid(f"split: {k} differ from W's")
    if meta["diagnostics_shapes"] != {k: [N_SAMPLES, *v[1:]] for k, v in wmeta["diagnostics_shapes"].items()}:
        raise Invalid(f"split: diagnostics_shapes are not W's with {N_SAMPLES} samples")
    if not isinstance(meta["paths"], dict) or set(meta["paths"]) != set(wmeta["paths"]):
        raise Invalid("split: paths keys differ from W's")


def pressure(cfgs):
    """kappa_b and the total pressure slope per arm; split within one binary64 spacing of W's kappa_b."""
    k = {lab: t210.kappa_b(c) for lab, c in cfgs.items()}
    dk = {lab: cfgs[lab]["d"] * k[lab] for lab in cfgs}
    slope = {lab: c["d"] * (2 + c["eta_e"] + c["eta_i"]) for lab, c in cfgs.items()}
    ulp = float(np.spacing(KAPPA))
    if (k["W"] != KAPPA or k["J"] != KAPPA or abs(k["split"] - KAPPA) > ulp
            or len(set(slope.values())) != 1):
        raise Invalid(f"kappa_b {k} or total pressure slope {slope} not as planned")
    return {"kappa_b": k, "d_kappa_b": dk, "kappa_b_split_minus_W_in_spacings": (k["split"] - KAPPA) / ulp,
            "d_kappa_b_split_minus_W": dk["split"] - dk["W"],
            "total_pressure_slope_d_2_plus_eta_e_plus_eta_i": slope, "slope_identical": True}


def check_start(ms, wms, don, start_dir):
    if not isinstance(ms, dict) or set(ms) != set(START_KEYS):
        raise Invalid(f"split matched_start keys differ from the T-229 record: "
                      f"{sorted(set(ms) ^ set(START_KEYS)) if isinstance(ms, dict) else ms!r}")
    for k, v in (("passed", True), ("seed", SEED), ("ion_ppc", 512), ("electron_ppc", 512), ("recipe", "T-167"),
                 ("experiment", TEST)):
        if not exact(ms[k], v):
            raise Invalid(f"split matched_start {k} = {ms[k]!r}, expected {v!r}")
    if not isinstance(ms["device"], str) or not ms["device"].startswith("cuda"):
        raise Invalid(f"split matched_start device {ms['device']!r} is not a cuda device")
    t191.hex64(ms, START_HASHES, "split matched_start")
    for k in ("electrons_sha256", "weights_sha256"):
        if ms[k] != don[k]:
            raise Invalid(f"split {k} differs from the T-190 {DONOR_KEY} donor")
    if ms["ions_sha256"] == don["ions_sha256"]:
        raise Invalid("split ions_sha256 equals the T-190 donor: the orbit coordinate was not recomputed")
    xi = ms["xi_max_error"]
    if type(xi) not in (int, float) or not math.isfinite(xi) or not 0 <= xi < XI_LIMIT:
        raise Invalid(f"split xi_max_error {xi!r} not in [0, {XI_LIMIT:g})")
    rel = {}
    for key in ("cpu_relative", "gpu_vs_W"):
        r = ms[key]
        if (not isinstance(r, dict) or set(r) != {"phi", "db", "e"}
                or not all(type(v) in (int, float) and math.isfinite(v) and 0 <= v < FIELD_LIMIT for v in r.values())):
            raise Invalid(f"split matched_start {key} missing or not below {FIELD_LIMIT:g}: {r!r}")
        rel[key] = r
    p = start_dir / f"initial-{ms['arrays_sha256']}.npz"
    if not p.is_file() or t211.file_sha(p) != ms["arrays_sha256"]:
        raise Invalid(f"split initial field archive {p.name} missing or altered")
    raw_equal_w = {k: ms[k] == wms.get(k) for k in START_HASHES}
    return {"electrons_equal_T190": True, "weights_equal_T190": True, "ions_differ_from_T190": True,
            "raw_identity_with_W": raw_equal_w, "raw_identity_required": False, "xi_max_error": xi, **rel}


def check_state(state, ms):
    if not isinstance(state, dict) or state.get("complete") is not True or state.get("matched_start") != ms:
        raise Invalid("split: state.json not complete or start record differs")
    left = [k for k in ("paused_sha256", "diagnostics_partial_sha256") if state.get(k)]
    if left:
        raise Invalid(f"split: state.json still records {left}")


def check_sources(src, wsrc, jsrc, root):
    """T-191 driver entries plus the T-229 entries; local files unchanged; solver equal to W and J."""
    want = set(DRIVER_SOURCES) | set(ADDED)
    if not isinstance(src, dict) or set(src) != want:
        raise Invalid(f"split source files differ from the T-191 driver plus T-229 entries: "
                      f"{sorted(set(src) ^ want) if isinstance(src, dict) else src!r}")
    t191.hex64(src, sorted(want), "split sources")
    local = {}
    for n in (*ADDED, DONOR_FILE):
        p = root / n
        local[n] = t211.file_sha(p) if p.is_file() else None
        rec = src[Path(n).name if n == DONOR_FILE else n]
        if local[n] != rec:
            raise Invalid(f"split source {n} is not the local file (recorded {rec}, local {local[n]})")
    solver = {}
    for n in SOLVER:
        h = {lab: t193.source_hash(s, n, f"{lab} sources") for lab, s in (("split", src), ("W", wsrc), ("J", jsrc))}
        if len(set(h.values())) != 1:
            raise Invalid(f"{n}: split, W and J source hashes differ {h}")
        solver[n] = h["split"]
    shared, differ = [], []
    for n in DRIVER_SOURCES:
        if n in SOLVER:
            continue
        try:
            wh = t193.source_hash(wsrc, n, "W sources")
        except Invalid:
            continue
        (shared if wh == src[n] else differ).append(n)
    return {"local_files": local, "solver_equal_W_J": solver, "other_driver_files_equal_W": shared,
            "other_driver_files_differ_from_W": differ}


def load_split(root, ctl):
    d = root / "logs" / "t229" / f"seed{SEED}"
    meta = sc.read_json(d / "run.json", "split run.json")
    state = sc.read_json(d / "state.json", "split state.json")
    wmeta, w = ctl["wmeta"], ctl["W"]
    try:
        ms = meta["matched_start"]
        check_meta(meta, wmeta, ms if isinstance(ms, dict) else {}, ctl["others"])
        start = check_start(ms, w["matched_start"], donor(root), d / "start")
        check_state(state, ms)
        source_check = check_sources(meta["sources"], wmeta["sources"], ctl["jmeta"]["sources"], root)
        hashes = {n: t193.source_hash(meta["sources"], n, "split sources") for n in t193.SOURCES}
        cfgs = {"split": meta["config"], "W": wmeta["config"], "J": ctl["jmeta"]["config"]}
        slopes = pressure(cfgs)
    except (KeyError, TypeError, AttributeError) as e:
        raise Invalid(f"split: run.json, state.json or a control record incomplete: {e}") from e
    z = sc.load_series(d / "series.npz", meta["series_sha256"], meta.get("series_keys"))
    missing = [k for k in ("step", *sc.SERIES_1D, "kys", "ky") if k not in z]
    if missing:
        raise Invalid(f"split: series keys missing {missing}")
    g = t209.check_series(z, meta["dt"], "split")
    diag = t209.load_diagnostics(d / "diagnostics.npz", meta, "split")
    wall, devs = meta["wall_seconds"], meta["devices"]
    return {"combo": meta["combo"], "g": g, "steps": STEPS, "diag": diag,
            "band_checks": t191.check_bands(g, diag, "split"), "series_sha256": meta["series_sha256"],
            "diagnostics_sha256": meta["diagnostics_sha256"], "config_check": meta["config_check"],
            "matched_start": ms, "start": start, "sources": hashes, "source_check": source_check,
            "configs": {lab: t14.arm_config(c) for lab, c in cfgs.items()}, "pressure": slopes,
            "cost": {"wall_seconds": float(wall), "calls": meta["calls"], "devices": devs,
                     "wall_seconds_per_1000_steps": float(wall) / N_END * 1000}}


# ------------------------------------------------------------------------------------------------ scoring

def blocks(run, idx, ion):
    """The 8 equal block means of qe + ion moment over the trimmed window."""
    return [float(x) for x in comp.base.blocks(run["g"]["qe"][idx] + run["diag"][ion][idx])]


def clock_table(runs, means, idx):
    """Per arm means, T-187 moments, S and band means; split against W and J where both are present."""
    arms, bands = {}, {}
    for lab in ARMS:
        if lab not in means:
            arms[lab] = None
            continue
        s = t191.diag_summary(runs[lab]["diag"], idx[lab])
        arms[lab] = {"means": means[lab], "moments": {k: s[k] for k in t191.REPORTED},
                     "energy": t14.energy(means[lab], s)}
        bands[lab] = s["bands_mean"]
    contrasts = {f"split_vs_{x}": t14.pair(arms["split"], arms[x]) if arms["split"] and arms[x] else None
                 for x in REFS}
    return {"arms": arms, "bands_mean": bands, "contrasts": contrasts}


def forecasts(arms, devs):
    """Both forecasts on r = S_split/S_W; split and W developed and covered, S_W > 0; else both INCONCLUSIVE."""
    reasons = [f"{lab}: {devs[lab]['reason']}" for lab in GATED if not devs[lab]["passed"]]
    s = {lab: arms[lab]["energy"]["S_particle"] if arms.get(lab) else None for lab in GATED}
    if s["W"] is not None and not s["W"] > 0:
        reasons.append("W: S not positive")
    ok = not reasons
    r = s["split"] / s["W"] if ok else None
    out = {"gate": {"passed": ok, "reasons": reasons}}
    for k, hit in ((FORECASTS[0], ok and r < UPPER), (FORECASTS[1], ok and r > LOWER)):
        out[k] = {"text": TEXT[k], "S_split": s["split"], "S_W": s["W"], "ratio": r,
                  "limit": UPPER if k == FORECASTS[0] else LOWER,
                  "verdict": "INCONCLUSIVE" if not ok else ("HIT" if hit else "MISS")}
    return out


def split_tail(field):
    """D38 scheduling diagnostic. Keep the forecast window and verdicts unchanged."""
    blocks = np.asarray(field[-160:], dtype=float).reshape(8, 20).mean(axis=1)
    first, last = blocks[:4].mean(), blocks[4:].mean()
    slope = np.dot(np.arange(8) - 3.5, blocks) / 42
    return {"field_energy_means": blocks.tolist(), "samples_per_block": 20,
            "first_half": float(first), "last_half": float(last), "slope_per_block": float(slope),
            "rising": bool(last > 1.1 * first and slope > 0)}


def schedule(fc, devs, consistent=True):
    """The T-229 scheduling branch, separate from the forecast verdicts."""
    if fc["gate"]["passed"]:
        r = fc[FORECASTS[0]]["ratio"]
        branch = "park" if r >= PARK else "split_tail_review" if r > FEEDBACK else "split_feedback_review"
        if branch != "park" and (r <= 0 or not consistent):
            branch = "defer"
    else:
        sp, w, s_w = devs["split"], devs["W"], fc[FORECASTS[0]]["S_W"]
        uncovered = sp["grew"] and not sp["covered"] and w["passed"] and s_w is not None and s_w > 0
        branch = "continuation_review" if uncovered else "defer"
        r = None
    return {"eligible": fc["gate"]["passed"] and branch != "defer", "ratio": r, "branch": branch, "rule": BRANCHES[branch],
            "rules": BRANCHES}


def signs(table):
    def sgn(c):
        return None if c is None else int(np.sign(c["difference"]))
    return {f"split_vs_{x}": None if table["contrasts"][f"split_vs_{x}"] is None else
            {k: sgn(table["contrasts"][f"split_vs_{x}"]["energy"][k]) for k in SIGNED} for x in REFS}


def score(root):
    root = Path(root)
    ctl = load_controls(root)
    split = load_split(root, ctl)
    return compare_runs(split, ctl)


def compare_runs(split, ctl):
    runs = {"split": split, "W": ctl["W"], "J": ctl["J"]}
    d = {lab: t205.own_d(split["configs"][lab]["d"]) for lab in ARMS}
    arrays = {lab: {k: r["g"][k] for k in comp.KEYS} for lab, r in runs.items()}

    devs = {lab: t205.global_development(r["g"], r["steps"]) for lab, r in runs.items()}
    primary = {"clock": "matched age", "what": "own first global W maximum over the complete record + [30, 130] "
                                               "inclusive, first 8 x floor(n/8) samples, mean of 8 equal block means",
               "development": devs, "record_samples": {lab: int(len(r["steps"])) for lab, r in runs.items()}}
    pi, sm, used = {}, {}, {}
    for lab in ARMS:
        if not devs[lab]["covered"]:
            continue
        win = devs[lab]["window"]
        ref = sc.post_stats(arrays[lab], *win)
        if ref is None:
            raise Invalid(f"{lab}: covered window refused by the authority")
        pi[lab] = comp.post_index(arrays[lab]["t"], win, lab)
        sm[lab] = t205.arm_means(arrays[lab], pi[lab], lab, d[lab], comp.block_avg, ref)
        used[lab] = {"window": win, "n_samples_used": int(len(pi[lab])),
                     "samples": [int(pi[lab][0]), int(pi[lab][-1])],
                     "steps": [int(s) for s in runs[lab]["steps"][pi[lab][[0, -1]]]],
                     "S_particle_blocks": blocks(runs[lab], pi[lab], "particle"),
                     "S_anchor_blocks": blocks(runs[lab], pi[lab], "anchor")}
    table = clock_table(runs, sm, pi)
    fc = forecasts(table["arms"], devs)
    uncovered = [lab for lab in ARMS if not devs[lab]["covered"]]
    primary.update(windows=used, **table, forecasts=fc,
                   uncovered=uncovered,
                   reason="post window not covered: " + ", ".join(uncovered) if uncovered else None)

    idx, fm, ctx = {}, {}, {}
    for lab, r in runs.items():
        means, ctx[lab] = sc.span(r)
        idx[lab] = comp.span_index(r["steps"], lab)
        if not np.array_equal(idx[lab], np.arange(*FIXED)):
            raise Invalid(f"{lab}: fixed span is not samples {FIXED[0]} .. {FIXED[1] - 1}")
        fm[lab] = t205.arm_means(arrays[lab], idx[lab], lab, d[lab], np.mean, means)
    flags = {lab: sc.development(r) for lab, r in runs.items()}
    fixed = {"clock": "fixed", "descriptive": True,
             "span": {"samples": [FIXED[0], FIXED[1] - 1], "steps": [sc.FIRST, sc.LAST], "n_samples": sc.N_SPAN,
                      "stride": sc.CADENCE},
             **clock_table(runs, fm, idx), "context": ctx, "original_development": flags,
             "original_development_flags": {lab: {"passed": f.get("passed"), "reason": f.get("reason")}
                                            for lab, f in flags.items()}}

    w2 = {lab: {s: {"record": float(np.max(r["g"][s])),
                    "primary_window": float(np.max(r["g"][s][pi[lab]])) if lab in pi else None,
                    "fixed_span": float(np.max(r["g"][s][idx[lab]]))} for s in ("w2i", "w2e")}
          for lab, r in runs.items()}
    sg = {"primary": signs(primary), "fixed": signs(fixed)}
    for x in REFS:
        # One clock alone cannot establish agreement between clocks.
        seen = [c[f"split_vs_{x}"][k] for c in (sg["primary"], sg["fixed"]) if c[f"split_vs_{x}"]
                for k in ("S_particle", "S_anchor")]
        sg[f"split_vs_{x}_S_sign_same_across_ion_definition_and_clock"] = (
            len(set(seen)) == 1 if len(seen) == 4 and None not in seen else None)

    cost = {lab: r["cost"] for lab, r in runs.items()}
    cost.update({f"{lab}_elapsed": runs[lab]["platform"]["elapsed"] for lab in REFS})
    for x in REFS:
        cost[f"split_over_{x}_wall_per_1000_steps"] = (split["cost"]["wall_seconds_per_1000_steps"]
                                                      / runs[x]["cost"]["wall_seconds_per_1000_steps"])
    cost["note"] = ("split: local workstation GPU, wall summed over all calls (resumes included), no platform record; "
                    "W and J: A100 run wall and VM elapsed from driver entry to output; different hardware and "
                    "record lengths, descriptive only")

    keep = ("combo", "series_sha256", "diagnostics_sha256", "config_check", "matched_start", "band_checks")
    consistent = sg["split_vs_W_S_sign_same_across_ion_definition_and_clock"] and all(
        clock["arms"][arm]["energy"][key] > 0
        for clock in (primary, fixed) for arm in ("split", "W") for key in ("S_particle", "S_anchor"))
    decision = schedule(fc, devs, consistent)
    decision["split_tail"] = split_tail(split["g"]["W"])
    decision["review_rising_tail_continuation"] = (
        decision["branch"] == "split_feedback_review" and decision["split_tail"]["rising"])
    out = {"test": TEST, "what": __doc__.strip().splitlines()[0], "seed": SEED,
           "inputs": {**ctl["inputs"], "split": f"logs/t229/seed{SEED}", "W": "logs/t198/seed2",
                      "J": "logs/t214/seed2"},
           "labels": {"split": f"local GPU 512/512, d = {D:g}, eta_e = eta_i = {ETA:g}, {N_END:,} steps, T-190 seed 2 "
                               "donor with the orbit coordinate recomputed (new T-229 run)",
                      "W": "A100 512/512, d = 0.2, eta_e = 0.5, eta_i = 0, 87,000 steps (T-198 seed 2)",
                      "J": "A100 512/512, d = 0.2, eta_e = 0, eta_i = 0.5, 174,000 steps (T-218 seed 2)"},
           "orientation": "split - X and split/X for X = W (electron gradient) and J (ion gradient)",
           "t218_check": dict(ctl["t218"], saved_agrees=True),
           "config_differs_split_vs_W_in": CHANGED, "config": split["configs"], "pressure": split["pressure"],
           "record": {lab: {"n_steps": int(r["steps"][-1]), "n_samples": int(len(r["steps"]))}
                      for lab, r in runs.items()},
           "start": split["start"], "sources": split["sources"], "source_check": split["source_check"],
           "runs": {lab: {k: r[k] for k in keep} for lab, r in runs.items()}, "cost": cost,
           "record_ends": {lab: {k: {"step0": float(r["diag"][k][0]), "end": float(r["diag"][k][-1])}
                                 for k in t191.REPORTED} for lab, r in runs.items()},
           "w2_max": w2, "sign_checks": sg, "primary": primary, "fixed": fixed,
           "fixed_clock_records": "samples 488 .. 767 of each record; W and J are A100 records, split is local",
           "scheduling": decision, "stop_and_review": not decision["eligible"], "second_draw_by_default": False,
           "definitions": {"D": "(gi + ge)/(2 d), d from each run's own config", "electric": "total - magnetic",
                           "magnetic": "geb, qeb; qeb - geb", "R": "qe_minus_ge = qe - ge",
                           "S": "qe + T-187 ion particle moment (orbit-centre alternative S_anchor: qe + anchor)",
                           "r": "S_split/S_W on the matched-age clock",
                           "kappa_b": "beta/2 + beta_e eta_e/2 + beta_i eta_i/2 (lhd_box2d.BoxConfig)",
                           "total_pressure_slope": "d (2 + eta_e + eta_i) (tau = 1)",
                           "contrast": "difference split - X, ratio split/X (signed; None for X = 0)",
                           "bands": "signed |m_y| spectra, sum over |m_y| = series",
                           "moments": "T-187 particle, anchor (= qi), storage (ion kinetic energy)"},
           "prediction": f"seed 2, matched age, strict, scored separately: {FORECASTS[0]} (r < {UPPER:g}) and "
                         f"{FORECASTS[1]} (r > {LOWER:g}); development and coverage passed in split and W and "
                         "S_W > 0, otherwise both INCONCLUSIVE",
           "caveat": "screening data: one local draw against two archived A100 draws, no pooling, no intervals; "
                     "the comparison crosses hardware (raw marker and field identity not required, field gate against "
                     "W only) and record length (J 174,000, split 130,500, W 87,000 steps); kappa_b differs from W by "
                     "at most one binary64 spacing; flux moments in a periodic box, no net heating or confinement "
                     "claim; work and source are not integrated; the fixed clock is descriptive"}
    return sc.t172.finite(out)


# ------------------------------------------------------------------------------------------------- driver

def main(argv=None, root=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.parse_args(argv)
    root = Path(__file__).resolve().parents[1] if root is None else Path(root)
    try:
        out = score(root)
        text = json.dumps(out, indent=1, allow_nan=False) + "\n"
    except (Invalid, ValueError, KeyError, TypeError, AttributeError, IndexError, OSError) as e:
        print(f"{TEST}: not ready: {e}; nothing written; scheduling: defer", file=sys.stderr, flush=True)
        return 2
    dst = root / "findings" / f"t229_seed{SEED}.json"
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(text, encoding="utf-8")
    tmp.replace(dst)
    f, s = out["primary"]["forecasts"], out["scheduling"]
    print(TEST, f"seed{SEED}", {k: f[k]["verdict"] for k in FORECASTS}, f"gate {f['gate']}",
          f"r = S_split/S_W {f[FORECASTS[0]]['ratio']!r}", f"branch {s['branch']}", flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
