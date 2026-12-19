"""T-203: offline score of the eta_e = 0.5 wide-box A100 80GB run against the flat T-197 wide box (numpy only, no runs).

Design: records/LAB_RECORD.md T-203 ("Does the gradient response survive doubling both domain lengths?") and
notes/marker_qualification.md, T-203 gradient in the wide box.  Labels: C = T-197 wide box (logs/t197/seed1, 192^2,
6.38212 rho_i, eta_e = 0), W = T-203 (logs/t203/seed1), identical except eta_e = 0.5 (initial_xi orbit shift in the
ion start), same 80GB A100 software.

Revalidation.  t197_score.score is run afresh (it re-checks the T-196 control against findings/t196_control.json)
and must agree with the saved findings/t197_score.json everywhere (numbers to 1e-12 relative); C is then reloaded
through t197_score.load_wide (every T-197 gate).  t198_score.score(seed 1) is run afresh (re-scoring T-194, T-193
and T-191) and must agree with the saved findings/t198_seed1.json the same way (t194_score.agree); its W - H
responses are the small-box reference.

Checks on W (any failure: exit 2, nothing written).
  run.json and platform.json keys equal to C's; test (T-191 driver), combo, complete, n_steps, diag_every,
     n_samples, seed, ion_ppc, electron_ppc and dt exactly C's; config equal to C's key by key except eta_e
     (C float 0.0, W float 0.5), eta_i float 0.0; 192^2 grid; config_changes exactly C's (unchanged) and equal to
     config; config_check exactly {identical: true, reference: "T-197 seed1 192x192"}; every call on C's start
     device, calls = devices; wall finite and positive; series and diagnostics hashes differ from C's and T-196's.
  matched_start has exactly the T-197 keys plus reference_ions_sha256, xi_max_error and gpu_vs_flat: passed, seed 1,
     512/512, device as C, recipe "T-167 x2", experiment T-203, control_sha256 = C arrays_sha256, ion hash differs
     from C's, reference_ions_sha256 = C ions_sha256, electron and weight hashes equal C's, cpu_relative and
     gpu_vs_flat (phi, db, e) in [0, 1e-5), tile_relative four such dicts in [0, 1e-2) (the T-197 comparison
     against T-196), leak_fraction in [0, 1e-3), xi_max_error in [0, 1e-12); field archive present with its digest;
     state.json complete with the same record.
  platform.json: test T-203, versions identical to C's (same A100 80GB stack), sources equal to run.json sources,
     lhd_box2d.py, t191_diag.py and t191_counts.py hashes equal C's; elapsed finite, positive, not below the wall
     time of a single call.
  series as T-191; diagnostics as T-197 (97 signed |m_y| bands, the wide-box mode count); band and anchor closure.

Report, both clocks (fixed steps 488 x 87 .. 767 x 87; own peak + [30, 130]), as T-197: C, W, W - C, W/C, |W/C - 1|
for D, qe, qi, ge, qe - ge with electric and magnetic parts; development flags; particle, anchor and storage moments;
signed |m_y| band means and W - C per band; long-wave sums; costs.
Forecasts, fixed clock, strict, scored separately, no pooling:
  D_drops: W < C for D; non-positive C INCONCLUSIVE.
  qe_rises: W > C for qe; non-positive C INCONCLUSIVE.
  reduced_rise_gt_010_flat_qe: (qe - ge)_W - (qe - ge)_C > 0.1 qe_C; non-positive qe_C INCONCLUSIVE.
  cancelled_fraction_rises: -qe_B/qe_E of W above that of C; non-positive qe_E in either run INCONCLUSIVE.
Box contrast, both clocks, descriptive: (W - C)/qe_C for qe and qe - ge against the T-198 seed 1 (W - H)/qe_H on the
same clock. A reversal or |difference| >= 0.10 flags box sensitivity. One pair with a hardware change between the
boxes: exploratory only, no pooling, no qualification.

Output findings/t203_score.json, atomic, only when every check passes.  No arguments (--root only for tests).

    pythonw scripts/launch.py --slot cpu --name "T-203 score" --expect-seconds 600 -- scripts/t203_score.py
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import t191_score as t191
import t193_score as t193
import t194_score as t194
import t196_score as t196
import t197_score as t197
import t198_score as t198

sc, comp = t191.sc, t191.comp
Invalid = t191.Invalid
exact = t196.exact
TEST, SEED = "T-203", t197.SEED
IONS, ELECTRONS = t197.IONS, t197.ELECTRONS
ETA_E, ETA_I = 0.5, 0.0
RECIPE = t197.RECIPE
REFERENCE = "T-197 seed1 192x192"
MS_KEYS = (*t197.MS_KEYS, "reference_ions_sha256", "xi_max_error", "gpu_vs_flat")
HASHES = (*t197.DIGESTS, "control_sha256", "reference_ions_sha256")
FIELD_LIMIT, TILE_LIMIT, LEAK_LIMIT, XI_LIMIT = t197.FIELD_LIMIT, t197.TILE_LIMIT, t197.LEAK_LIMIT, 1e-12
REDUCED_RISE = 0.1                                     # x flat qe_C
SENSITIVITY = 0.10                                     # |normalised W - C minus normalised T-198 W - H|
CONTRAST = ("qe", "qe_minus_ge")
LABELS = {"C": "T-197 wide box 192^2, 6.38212 rho_i, eta_e = 0 (logs/t197/seed1)",
          "W": "T-203 wide box 192^2, eta_e = 0.5, eta_i = 0, initial_xi orbit shift in the ion start "
               "(logs/t203/seed1)"}


def canon(x):
    return json.dumps(x, sort_keys=True)


# ------------------------------------------------------------------------------------------------- inputs

def load_control(root):
    """C = the T-197 wide box: fresh T-197 score equal to the saved one, then the run through the T-197 gates."""
    saved, info = t196.saved(root, "t197_score.json", "T-197", "T-197 wide-box score")
    t196.unchanged(t197.score(root), saved, "T-197")
    c96, cmeta96, cplat96, _ = t197.load_control(root)
    ctl = t197.load_wide(root, c96, cmeta96, cplat96)
    d = root / "logs" / "t197" / f"seed{SEED}"
    cmeta = sc.read_json(d / "run.json", "C run.json")
    cplat = sc.read_json(d / "platform.json", "C platform.json")
    try:
        same = (cmeta.get("series_sha256") == ctl["series_sha256"] == saved["runs"]["W"]["series_sha256"]
                and cmeta.get("diagnostics_sha256") == ctl["diagnostics_sha256"]
                == saved["runs"]["W"]["diagnostics_sha256"]
                and cplat.get("versions") == ctl["platform"]["versions"])
    except (KeyError, TypeError) as e:
        raise Invalid(f"findings/t197_score.json incomplete: {e}") from e
    if not same:
        raise Invalid("C: T-197 files changed while reading")
    others = {c96["series_sha256"], c96["diagnostics_sha256"]}
    return ctl, cmeta, cplat, info, others


def load_small(root):
    """The saved T-198 seed 1 score, re-scored afresh (T-194, T-193, T-191 behind it) and equal everywhere."""
    p = root / "findings" / f"t198_seed{SEED}.json"
    saved = sc.read_json(p, f"T-198 seed {SEED}")
    if saved.get("test") != "T-198" or not exact(saved.get("seed"), SEED):
        raise Invalid(f"findings/t198_seed{SEED}.json is not the saved T-198 score for seed {SEED}")
    fresh = json.loads(json.dumps(t198.score(root, SEED), allow_nan=False))
    bad = t194.agree(fresh, saved)
    if bad:
        raise Invalid(f"T-198 seed {SEED} re-score differs from the saved file at {bad[:5]}")
    return fresh, {"path": f"findings/t198_seed{SEED}.json", "sha256": sc.sha_bytes(p.read_bytes())}


def check_start(ms, cms, start_dir):
    if not isinstance(ms, dict) or set(ms) != set(MS_KEYS):
        raise Invalid(f"W matched_start keys differ: {sorted(set(ms or {}) ^ set(MS_KEYS))}")
    for k, v in (("passed", True), ("seed", SEED), ("ion_ppc", IONS), ("electron_ppc", ELECTRONS),
                 ("recipe", RECIPE), ("experiment", TEST), ("device", cms["device"])):
        if not exact(ms[k], v):
            raise Invalid(f"W matched_start {k} = {ms[k]!r}, expected {v!r}")
    if not str(ms["device"]).startswith("cuda"):
        raise Invalid(f"W matched_start device {ms['device']!r} is not cuda")
    t191.hex64(ms, HASHES, "W matched_start")
    if ms["ions_sha256"] == cms["ions_sha256"]:
        raise Invalid("W ions equal C's: the initial_xi orbit shift is not in the start")
    for k, ck in (("reference_ions_sha256", "ions_sha256"), ("electrons_sha256", "electrons_sha256"),
                  ("weights_sha256", "weights_sha256"), ("control_sha256", "arrays_sha256")):
        if ms[k] != cms[ck]:
            raise Invalid(f"W {k} differs from C {ck}")
    rel = {k: t197.rel_dict(ms[k], FIELD_LIMIT, k) for k in ("cpu_relative", "gpu_vs_flat")}
    tiles = ms["tile_relative"]
    if not isinstance(tiles, list) or len(tiles) != 4:
        raise Invalid(f"W matched_start tile_relative is not four tiles: {tiles!r}")
    tiles = [t197.rel_dict(t, TILE_LIMIT, f"tile_relative[{i}]") for i, t in enumerate(tiles)]
    leak, xi = ms["leak_fraction"], ms["xi_max_error"]
    if type(leak) not in (int, float) or not math.isfinite(leak) or not 0 <= leak < LEAK_LIMIT:
        raise Invalid(f"W matched_start leak_fraction {leak!r} not in [0, {LEAK_LIMIT})")
    if type(xi) not in (int, float) or not math.isfinite(xi) or not 0 <= xi < XI_LIMIT:
        raise Invalid(f"W xi_max_error {xi!r} not in [0, {XI_LIMIT:g})")
    p = start_dir / f"initial-{ms['arrays_sha256']}.npz"
    if not p.exists() or sc.sha_bytes(p.read_bytes()) != ms["arrays_sha256"]:
        raise Invalid(f"W initial field archive {p.name} missing or altered")
    return {"changed": ["ions"], "ions_differ_from_C": True, "reference_ions_equal_C": True,
            "electrons_equal_C": True, "weights_equal_C": True, "control_equal_C_arrays": True,
            "start_archive_equal_to_C": ms["arrays_sha256"] == cms["arrays_sha256"], "recipe": RECIPE,
            "control_sha256": ms["control_sha256"], "xi_max_error": xi, **rel, "tile_relative": tiles,
            "tile_relative_max": max(max(t.values()) for t in tiles), "leak_fraction": leak}


def check_config(meta, cmeta):
    cfg, ccfg = meta["config"], cmeta["config"]
    if not isinstance(cfg, dict) or not isinstance(ccfg, dict):
        raise Invalid("W: config missing")
    diff = sorted(k for k in set(cfg) | set(ccfg)
                  if k not in cfg or k not in ccfg or not t193.same_value(cfg[k], ccfg[k]))
    if (diff != ["eta_e"] or not exact(cfg["eta_e"], ETA_E) or not exact(ccfg["eta_e"], 0.0)
            or not exact(cfg["eta_i"], ETA_I)):
        raise Invalid(f"W: config differs from C in {diff} (expected only eta_e = {ETA_E}, eta_i = {ETA_I})")
    if cfg["ny"] // 2 + 1 != t197.N_MY or cfg["n_ion"] != IONS * cfg["nx"] * cfg["ny"]:
        raise Invalid(f"W: grid {cfg['nx']}x{cfg['ny']} or n_ion {cfg['n_ion']} not 192^2 at {IONS} per cell")
    ch, cch = meta["config_changes"], cmeta["config_changes"]
    if (not isinstance(ch, dict) or canon(ch) != canon(cch)
            or not all(t193.same_value(ch[k], cfg[k]) for k in ch)):
        raise Invalid("W: config_changes differ from C's or from config")
    return {"eta_e": cfg["eta_e"], "eta_i": cfg["eta_i"]}


def load_treatment(root, ctl, cmeta, cplat, others):
    d = root / "logs" / "t203" / f"seed{SEED}"
    meta = sc.read_json(d / "run.json", "W run.json")
    state = sc.read_json(d / "state.json", "W state.json")
    plat = sc.read_json(d / "platform.json", "W platform.json")
    cms = ctl["matched_start"]
    try:
        for what, a, b in (("run.json", meta, cmeta), ("platform.json", plat, cplat)):
            if set(a) != set(b):
                raise Invalid(f"W {what} keys differ from T-197's: {sorted(set(a) ^ set(b))}")
        for k in ("test", "combo", "complete", "n_steps", "diag_every", "n_samples", "seed", "ion_ppc",
                  "electron_ppc", "dt"):
            if not exact(meta[k], cmeta[k]):
                raise Invalid(f"W: {k} = {meta[k]!r}, control {cmeta[k]!r}")
        config = check_config(meta, cmeta)
        want = {"identical": True, "reference": REFERENCE}
        if meta["config_check"] != want or meta["config_check"]["identical"] is not True:
            raise Invalid(f"W: config_check {meta['config_check']!r}, expected {want!r}")
        ms = meta["matched_start"]
        devs, wall, calls = meta["devices"], meta["wall_seconds"], meta["calls"]
        if (not isinstance(devs, list) or not devs or not all(x == cms["device"] for x in devs)
                or type(calls) is not int or calls != len(devs)):
            raise Invalid(f"W: devices {devs!r} not all {cms['device']!r} or calls inconsistent")
        if type(wall) not in (int, float) or not math.isfinite(wall) or wall <= 0:
            raise Invalid(f"W: wall_seconds {wall!r}")
        start = check_start(ms, cms, d / "start")
        if state.get("complete") is not True or state.get("matched_start") != ms:
            raise Invalid("W: state.json not complete or start record differs")
        for k in ("series_sha256", "diagnostics_sha256"):
            if not isinstance(meta[k], str) or meta[k] == ctl[k] or meta[k] in others:
                raise Invalid(f"W: {k} missing or equal to the T-197 or T-196 record (a copy)")
        if sorted(meta["series_keys"] or []) != sorted(cmeta["series_keys"] or []):
            raise Invalid("W: series keys differ from C's")
        src = meta["sources"]
        if not isinstance(src, dict) or not src or plat["sources"] != src:
            raise Invalid("W: platform.json sources differ from run.json sources")
        hashes = {n: t193.source_hash(src, n, "W sources") for n in t196.SOURCES}
        bad = [n for n, h in hashes.items() if h != ctl["sources"][n]]
        if bad:
            raise Invalid(f"W: source hashes differ from C: {bad}")
        el, ver = plat["elapsed"], plat["versions"]
        if plat["test"] != TEST:
            raise Invalid(f"W: platform.json test {plat['test']!r}")
        if type(el) not in (int, float) or not math.isfinite(el) or el <= 0 or (calls == 1 and el < wall):
            raise Invalid(f"W: platform elapsed {el!r} (run wall {wall!r}, calls {calls})")
        if ver != ctl["platform"]["versions"] or ver != cplat["versions"]:
            raise Invalid(f"W: platform versions {ver!r} differ from C's A100 80GB")
    except (KeyError, TypeError, AttributeError) as e:
        raise Invalid(f"W: run.json or platform.json incomplete: {e}") from e
    z = sc.load_series(d / "series.npz", meta["series_sha256"], meta["series_keys"])
    missing = [k for k in ("step", *sc.SERIES_1D, "kys", "ky") if k not in z]
    if missing:
        raise Invalid(f"W: series keys missing {missing}")
    g = sc.check_series(z, meta["dt"], "W")
    diag = t197.load_diagnostics(d / "diagnostics.npz", meta, "W")
    return {"combo": meta["combo"], "g": g, "steps": sc.STEPS, "diag": diag,
            "band_checks": t191.check_bands(g, diag, "W"), "series_sha256": meta["series_sha256"],
            "diagnostics_sha256": meta["diagnostics_sha256"], "config_check": meta["config_check"],
            "matched_start": ms, "start": start, "sources": hashes, "config": config,
            "ly": float(meta["config"]["ly"]), "platform": {"elapsed": float(el), "versions": ver},
            "cost": {"wall_seconds": float(wall), "calls": calls, "devices": devs,
                     "wall_seconds_per_1000_steps": float(wall) / sc.N_END * 1000}}


# ------------------------------------------------------------------------------------------------ scoring

def forecasts(fixed):
    dc, dw = fixed["D"]["total"]["C"], fixed["D"]["total"]["W"]
    qc, qw = fixed["qe"]["total"]["C"], fixed["qe"]["total"]["W"]
    rc, rw = fixed["qe_minus_ge"]["total"]["C"], fixed["qe_minus_ge"]["total"]["W"]
    ec, ew = fixed["qe"]["electric"]["C"], fixed["qe"]["electric"]["W"]
    bc, bw = fixed["qe"]["magnetic"]["C"], fixed["qe"]["magnetic"]["W"]
    a = {"text": "W < C for D on the fixed clock; non-positive C INCONCLUSIVE", "C": dc, "W": dw,
         "change": dw - dc, "ratio": dw / dc if dc > 0 else None,
         "verdict": "INCONCLUSIVE" if dc <= 0 else ("HIT" if dw < dc else "MISS")}
    b = {"text": "W > C for qe on the fixed clock; non-positive C INCONCLUSIVE", "C": qc, "W": qw,
         "change": qw - qc, "ratio": qw / qc if qc > 0 else None,
         "verdict": "INCONCLUSIVE" if qc <= 0 else ("HIT" if qw > qc else "MISS")}
    lim = REDUCED_RISE * qc
    c = {"text": f"(qe - ge)_W - (qe - ge)_C > {REDUCED_RISE:g} qe_C on the fixed clock; non-positive qe_C "
                 "INCONCLUSIVE", "C": rc, "W": rw, "increase": rw - rc, "threshold": lim, "C_qe": qc,
         "increase_over_C_qe": (rw - rc) / qc if qc > 0 else None,
         "verdict": "INCONCLUSIVE" if qc <= 0 else ("HIT" if rw - rc > lim else "MISS")}
    ok = ec > 0 and ew > 0
    fc, fw = (-bc / ec, -bw / ew) if ok else (None, None)
    d = {"text": "cancelled fraction -qe_B/qe_E of W above that of C on the fixed clock; non-positive qe_E in "
                 "either run INCONCLUSIVE", "C_qe_E": ec, "W_qe_E": ew, "C_qe_B": bc, "W_qe_B": bw,
         "C": fc, "W": fw, "change": None if not ok else fw - fc,
         "verdict": "INCONCLUSIVE" if not ok else ("HIT" if fw > fc else "MISS")}
    return {"D_drops": a, "qe_rises": b, "reduced_rise_gt_010_flat_qe": c, "cancelled_fraction_rises": d}


def contrast(wide, small, clock):
    """(W - C)/qe_C here against the T-198 seed 1 (W - H)/qe_H on the same clock; descriptive, signs kept."""
    if wide is None or small is None:
        return {"clock": clock, "comparison": None,
                "reason": "development-clock comparison missing for " +
                          ", ".join(n for n, x in (("T-203", wide), ("T-198 seed 1", small)) if x is None)}
    qc, qh = wide["qe"]["total"]["C"], small["qe"]["total"]["H"]
    out = {}
    for q in CONTRAST:
        dw, ds = wide[q]["total"]["W_minus_C"], small[q]["total"]["W_minus_H"]
        nw = dw / qc if qc > 0 else None
        ns = ds / qh if qh > 0 else None
        diff = None if nw is None or ns is None else nw - ns
        out[q] = {"wide_W_minus_C": dw, "wide_flat_qe": qc, "wide_normalised": nw,
                  "small_W_minus_H": ds, "small_flat_qe": qh, "small_normalised": ns,
                  "wide_minus_small": diff, "abs_difference": None if diff is None else abs(diff),
                  "same_sign": None if diff is None else nw * ns > 0,
                  "sign_reversal": None if diff is None else (nw < 0 < ns or ns < 0 < nw),
                  "box_sensitive": None if diff is None else
                  (nw < 0 < ns or ns < 0 < nw or abs(diff) >= SENSITIVITY)}
    return {"clock": clock, "comparison": out}


def diagnostics(runs, idx, ky):
    d = t197.diagnostics(runs, idx, ky)
    d["W_minus_C"]["bands_mean"] = {k: [w - c for w, c in zip(d["W"]["bands_mean"][k], d["C"]["bands_mean"][k])]
                                    for k in t191.BANDS}
    return d


def score(root):
    root = Path(root)
    ctl, cmeta, cplat, t197_info, others = load_control(root)
    small, t198_info = load_small(root)
    w = load_treatment(root, ctl, cmeta, cplat, others)
    runs = {"C": ctl, "W": w}
    ky = {lab: t197.band_ky(r["ly"], t197.N_MY) for lab, r in runs.items()}
    win = t196.windows(runs)
    fixed = t197.compare(win["m"]["C"], win["m"]["W"])
    primary = {"clock": "fixed", "span": t196.SPAN, "comparison": fixed, "context": win["ctx"],
               "diagnostics": diagnostics(runs, win["idx"], ky), "forecasts": forecasts(fixed)}
    secondary = {"clock": "development", "what": t196.POST_WHAT, "development": win["devs"],
                 "development_flags": {lab: {"passed": d.get("passed"), "reason": d.get("reason")}
                                       for lab, d in win["devs"].items()}}
    if win["sm"] is None:
        secondary.update(comparison=None, reason=win["reason"])
    else:
        secondary.update(windows=win["used"], comparison=t197.compare(win["sm"]["C"], win["sm"]["W"]),
                         diagnostics=diagnostics(runs, win["pi"], ky))
    box = {"fixed": contrast(fixed, small["primary"]["comparison"], "fixed"),
           "development": contrast(secondary["comparison"], small["secondary"].get("comparison"), "development"),
           "threshold": SENSITIVITY, "small": {"test": "T-198", "seed": SEED, "labels": small["labels"],
                                               "inputs": small["inputs"]}}
    keep = ("combo", "series_sha256", "diagnostics_sha256", "config_check", "matched_start", "band_checks")
    out = {"test": TEST, "what": __doc__.strip().splitlines()[0], "seed": SEED,
           "design": "records/LAB_RECORD.md T-203; notes/marker_qualification.md, T-203 gradient in the wide box",
           "inputs": {"t197_saved_score": t197_info, "t198_saved_score": t198_info,
                      "C": f"logs/t197/seed{SEED}", "W": f"logs/t203/seed{SEED}"},
           "labels": LABELS,
           "config_differs_C_vs_W_in": ["eta_e"], "config_W": w["config"],
           "start": {"W": w["start"], "C": ctl["start"]},
           "sources": {"W": w["sources"], "C": ctl["sources"]},
           "platform": {"W": w["platform"], "C": ctl["platform"]},
           "runs": {lab: {k: r[k] for k in keep} for lab, r in runs.items()},
           "ky": {"bands": {lab: [float(x) for x in k] for lab, k in ky.items()},
                  "series": {lab: [float(x) for x in r["g"]["ky"]] for lab, r in runs.items()},
                  "units": "rho_i^-1; bands k_y = 2 pi m_y / ly, m_y = 0 .. ny/2"},
           "cost": {"W": w["cost"], "C": ctl["cost"],
                    "W_over_C_wall": w["cost"]["wall_seconds"] / ctl["cost"]["wall_seconds"],
                    "W_elapsed": w["platform"]["elapsed"], "C_elapsed": ctl["platform"]["elapsed"],
                    "W_over_C_elapsed": w["platform"]["elapsed"] / ctl["platform"]["elapsed"],
                    "note": "VM elapsed from driver entry to completed output; transfer and setup not included"},
           "record_ends": {lab: t196.record_ends(r) for lab, r in runs.items()},
           "primary": primary, "secondary": secondary, "box_contrast": box,
           "definitions": {**t196.DEFINITIONS, "ratio": "W/C", "difference": "W - C", "abs_shift": "|W/C - 1|",
                           "cancelled_fraction": "-qe_B/qe_E (qe magnetic over electric part, sign reversed)",
                           "normalised": "(W - C)/qe_C, flat total qe on the same clock; T-198: (W - H)/qe_H",
                           "box_sensitive": f"sign reversal or |wide normalised - small normalised| >= {SENSITIVITY:g}",
                           "long_wave": f"sum of signed band means over 0 < k_y <= {t197.LONG_WAVE:g} rho_i^-1",
                           "new_band": "band m_y = 1 of the wide box (present in both C and W here)"},
           "prediction": "fixed clock, scored separately: D_drops (W < C), qe_rises (W > C), "
                         "reduced_rise_gt_010_flat_qe ((qe - ge)_W - (qe - ge)_C > 0.1 qe_C) and "
                         "cancelled_fraction_rises (-qe_B/qe_E, W above C); non-positive reference or qe_E "
                         "INCONCLUSIVE for the score it enters",
           "caveat": "one pair (one draw, seed 1) and a hardware change between the 96^2 (A100 40GB) and 192^2 "
                     "(A100 80GB) boxes: exploratory only, no pooling, no intervals, no qualification; flux moments "
                     "in a periodic box, no net heating or confinement claim; work and source not integrated"}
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
    dst = a.root / "findings" / "t203_score.json"
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(text, encoding="utf-8")
    tmp.replace(dst)
    print(TEST, {k: v["verdict"] for k, v in out["primary"]["forecasts"].items()},
          {k: v["comparison"] and {q: x["box_sensitive"] for q, x in v["comparison"].items()}
           for k, v in out["box_contrast"].items() if k in ("fixed", "development")},
          f"wall W/C {out['cost']['W_over_C_wall']:.3f}, elapsed W/C {out['cost']['W_over_C_elapsed']:.3f}",
          flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
