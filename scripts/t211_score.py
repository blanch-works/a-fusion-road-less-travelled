"""T-211: offline score of the new local density-only run L (d = 0.16) against the saved local T-192 seed 1 512/512
draw H (d = 0.20), each at its own development peak (numpy only, no runs).

Design: notes/marker_qualification.md, "T-211 · Weaker density drive" (forecasts frozen before L starts).  Seed 1
only, no flags.  Orientation L over H: L - H, L/H and (L - H)/H.
  H = logs/t191/seed1_i512_e512 (written by scripts/t191_counts.py, run.json test T-191, 87,000 steps, 1001 samples).
      A fresh T-192 seed-1 score (t192_score.analyse(root, seed1_only=True), which itself rechecks T-191) must agree
      with the saved findings/t192_seed1.json (t194_score.agree); H is then reloaded with every T-191 gate at 512
      electrons per cell (t191_score.load_run with the T-190 m512 electron donor) and its hashes must equal the fresh
      and saved T-192 records.  H config d is exactly 0.2, eta_e = eta_i = 0.0; H sources include lhd_box2d.py and
      t191_diag.py.
  L = logs/t211/seed1, the T-191 count driver with run.json test T-211, 130,500 steps, 1501 samples at stride 87.

Checks on L (any failure: exit 2, nothing written).
  run.json: H's top-level keys; test T-211; combo, dt, diag_every, ion_ppc, electron_ppc exactly H's; complete; seed 1;
     n_steps 130,500, n_samples 1501.  config: H's keys, equal key by key (exact type and value) except d (float 0.16)
     and t_end (float, 130,500 dt to relative 1e-12); eta_e and eta_i float 0.0.  config_changes exactly n_ion, n_ele,
     t_end, each equal to config, n_ion and n_ele equal to H's.  config_check exactly {identical: true, reference:
     "T-192 seed1 local"}.  Every call on H's start device, calls = devices, wall time finite and positive.  series
     and diagnostics hashes well formed and new (not H's or the T-191 512/256 draw's).  series_keys, diagnostics_keys
     and diagnostics_dtypes H's; diagnostics_shapes H's with 1501 samples; paths with H's keys.
  matched_start: H's keys without t169_relative, plus experiment, gpu_vs_local, reference_ions_sha256, control_sha256
     and xi_max_error (the T-198 key set with gpu_vs_flat renamed gpu_vs_local).  passed, seed 1, 512/512, recipe and
     device as H, experiment T-211.  Ion weights and electrons identical to H; ion array different from H (orbit
     coordinate recomputed for d kappa_b = 0.024, not 0.030); reference_ions_sha256 = H ions_sha256 (the H array
     reconstructed and hashed in full); control_sha256 = H arrays_sha256; xi_max_error in [0, 1e-12); gpu_vs_local and
     cpu_relative {phi, db, e} each in [0, 1e-5).  Field archive present with its digest.  state.json complete, same
     start record, no paused snapshot or diagnostics-prefix hash left.
  sources: H's entries unchanged plus t211_density.py, parent/run.json (SHA-256 of logs/t191/seed1_i512_e512/run.json)
     and t192_seed1.json (SHA-256 of findings/t192_seed1.json); solver and recorder hashes equal H's.  A file
     logs/t211/seed1/parent/run.json is hashed when present (absence is reported, not refused).
  series and diagnostics: hashes and keys as recorded, steps 0, 87, ..., 130,500 in both, t = step dt exactly, 1D
     series (1501,), finite, W > 0, one k_y = 0 bin, diagnostics shapes and dtypes as recorded; every signed band sum
     and the anchor moment against the series per sample (T-191 tolerance).

Primary clock (scored, as T-205).  Each arm's development peak is the first global maximum of W over its complete
record; it needs an earlier minimum with ln growth >= 6 and coverage of peak + [30, 130] (inclusive, >= 16 samples).
Window means: first 8 x floor(n/8) samples, mean of the 8 block means.  D = (gi + ge)/(2 d) with each run's own d;
qe, ge, qe - ge with signed electric and magnetic parts; qi (= anchor); T-187 particle, anchor and storage moments;
signed |m_y| band means; S = qe + particle and the orbit-centre alternative qe + anchor; (qe - ge)/ge and qe/ge.
Fixed clock (descriptive only): absolute samples 488 .. 767 (steps 42,456 .. 66,729) in both records, with the
original T-172 development flags.  w2i / w2e maxima over the record, the primary window and the fixed span.  Signs of
the S changes by ion definition and clock.

Forecasts (seed 1, primary clock, strict, scored separately, no pooling), r = S_L / S_H with S = qe + particle:
  S_ratio_below_070: r < 0.70.
  A100_ratio_within_15pct: |0.5568110025670224 / r - 1| < 0.15, the frozen T-209 / T-194 matched-age A100 ratio; a
     screen across two separately matched ratios, not a pooled estimate.
  Both need development and coverage passed in both arms and positive S in both arms; otherwise both INCONCLUSIVE
  (numbers still reported when both windows are covered).  Flux moments in a periodic box: no net heating or
  confinement claim.  No extensions: stop after this draw.

Output findings/t211_seed1.json, atomic, only when every check passes.

    pythonw scripts/launch.py --slot cpu --name "T-211 score" --expect-seconds 300 -- scripts/t211_score.py
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

import t192_score as t192
import t205_score as t205
import t209_score as t209

t191, t193, t194 = t192.t191, t205.t193, t205.t194
sc, comp = t191.sc, t191.comp
Invalid = t191.Invalid
exact, agree = t194.exact, t194.agree
TEST = "T-211"
SEED = 1
LABELS = ("H", "L")
D_H, D_L, ETA = 0.2, 0.16, 0.0
CHANGED = ["d", "t_end"]
N_END, STEPS, N_SAMPLES = t209.N_END, t209.STEPS, t209.N_SAMPLES     # 130,500, 0 .. 130,500 by 87, 1501
CONFIG_CHECK = {"identical": True, "reference": "T-192 seed1 local"}
LAUNCHER, PARENT_RUN, SAVED_T192 = "t211_density.py", "parent/run.json", "t192_seed1.json"
ADDED = (LAUNCHER, PARENT_RUN, SAVED_T192)
DROPPED, REL = "t169_relative", "gpu_vs_local"
ADDED_START = ("experiment", REL, "reference_ions_sha256", "control_sha256", "xi_max_error")
START_KEYS = tuple(REL if k == "gpu_vs_flat" else k for k in t205.START_KEYS)
HASHES = t205.HASHES
XI_LIMIT, FIELD_LIMIT = t205.XI_LIMIT, sc.FIELD_LIMIT                 # 1e-12, 1e-5
FIXED = (488, 768)                                                     # absolute samples 488 .. 767
RATIO_LIMIT = 0.70
A100_RATIO = 0.5568110025670224                                        # T-209 S_W/S_H at matched age, frozen
A100_TOL = 0.15
FORECASTS = ("S_ratio_below_070", "A100_ratio_within_15pct")
TEXT = {"S_ratio_below_070": "r = S_L/S_H < 0.70, S = qe + ion particle moment, density-only d = 0.16 (L) over the "
                             "T-192 draw at d = 0.20 (H)",
        "A100_ratio_within_15pct": f"|{A100_RATIO!r}/r - 1| < {A100_TOL:g}: the local ratio screened against the "
                                   "separately matched T-209/T-194 A100 ratio"}


def file_sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 24), b""):
            h.update(chunk)
    return h.hexdigest()


def read_raw(path, what):
    """The file's bytes and parsed JSON from those same bytes."""
    if not path.is_file():
        raise Invalid(f"{what}: {path} not found")
    raw = path.read_bytes()
    try:
        return raw, json.loads(raw.decode("utf-8"))
    except ValueError as e:
        raise Invalid(f"{what}: unreadable: {e}") from e


# ------------------------------------------------------------------------------------------------- inputs

def check_parent(root):
    """Fresh T-192 seed-1 score equal to the saved findings/t192_seed1.json."""
    p = root / "findings" / "t192_seed1.json"
    raw, saved = read_raw(p, "T-192 seed 1")
    if (not isinstance(saved, dict) or saved.get("test") != "T-192" or saved.get("seed1_only") is not True
            or not isinstance(saved.get("seeds"), dict) or list(saved["seeds"]) != ["seed1"]):
        raise Invalid("findings/t192_seed1.json is not the saved seed-1-only T-192 score")
    info = {"path": "findings/t192_seed1.json", "sha256": sc.sha_bytes(raw)}
    fresh = json.loads(json.dumps(t192.analyse(root, seed1_only=True), allow_nan=False))
    bad = agree(fresh, saved)
    if bad:
        raise Invalid(f"T-192 seed 1 re-score differs from the saved file at {bad[:5]}")
    return info, fresh


def load_control(root, fresh):
    """H = local T-192 seed 1 512/512 through every T-191 gate, equal to the fresh and saved T-192 records."""
    ref = t191.reference(root, SEED)
    hi = t191.load_run(root, SEED, t192.high_reference(ref, SEED), electrons=t192.HIGH)
    p = root / "logs" / "t191" / hi["combo"] / "run.json"
    raw, meta = read_raw(p, "H run.json")
    try:
        runs = fresh["seeds"][f"seed{SEED}"]["runs"]
        for k in ("series_sha256", "diagnostics_sha256"):
            if not meta.get(k) == hi[k] == runs["H"][k]:
                raise Invalid(f"H: {k} differs between run.json, the loaded run and the T-192 score")
        if meta.get("matched_start") != hi["matched_start"] or runs["H"]["matched_start"] != hi["matched_start"]:
            raise Invalid("H: matched_start differs from the T-192 score")
        cfg = meta["config"]
        if not exact(cfg["d"], D_H) or not exact(cfg["eta_e"], ETA) or not exact(cfg["eta_i"], ETA):
            raise Invalid(f"H: config d {cfg['d']!r}, eta_e {cfg['eta_e']!r}, eta_i {cfg['eta_i']!r}, expected "
                          f"{D_H}, {ETA}, {ETA}")
        src = meta["sources"]
        if not isinstance(src, dict) or not src:
            raise Invalid("H: sources missing")
        hashes = {n: t193.source_hash(src, n, "H sources") for n in t193.SOURCES}
        others = {runs[lab][k] for lab in ("L", "H") for k in ("series_sha256", "diagnostics_sha256")}
    except (KeyError, TypeError, AttributeError) as e:
        raise Invalid(f"H: run.json or T-192 score incomplete: {e}") from e
    hi = dict(hi, sources=hashes)
    return hi, meta, sc.sha_bytes(raw), others


def check_meta(meta, hmeta, hms, others):
    """L run.json against H's: the density slope, the longer record and run-specific records only."""
    if set(meta) != set(hmeta):
        raise Invalid(f"L run.json keys differ from H's: {sorted(set(meta) ^ set(hmeta))}")
    for k, v in (("test", TEST), ("combo", hmeta["combo"]), ("complete", True), ("dt", hmeta["dt"]),
                 ("n_steps", N_END), ("diag_every", hmeta["diag_every"]), ("n_samples", N_SAMPLES), ("seed", SEED),
                 ("ion_ppc", hmeta["ion_ppc"]), ("electron_ppc", hmeta["electron_ppc"])):
        if not exact(meta[k], v):
            raise Invalid(f"L: {k} = {meta[k]!r}, expected {v!r}")
    cfg, hcfg = meta["config"], hmeta["config"]
    if not isinstance(cfg, dict) or set(cfg) != set(hcfg):
        raise Invalid("L: config keys differ from H's")
    diff = sorted(k for k in hcfg if not exact(cfg[k], hcfg[k]))
    t_end = cfg["t_end"]
    if (diff != CHANGED or not exact(cfg["d"], D_L) or not exact(cfg["eta_e"], ETA) or not exact(cfg["eta_i"], ETA)
            or type(t_end) is not float or not math.isclose(t_end, N_END * meta["dt"], rel_tol=1e-12, abs_tol=0)):
        raise Invalid(f"L: config differs from H in {diff} (expected only d = {D_L} and t_end = {N_END} dt; eta_e = "
                      f"eta_i = {ETA}), t_end {t_end!r}")
    ch, hch = meta["config_changes"], hmeta["config_changes"]
    keys = set(sc.CONFIG_CHANGES)
    if (not isinstance(ch, dict) or not isinstance(hch, dict) or set(ch) != keys or set(hch) != keys
            or not all(exact(ch[k], cfg[k]) for k in keys)
            or not all(exact(ch[k], hch[k]) for k in ("n_ion", "n_ele"))):
        raise Invalid("L: config_changes are not exactly n_ion, n_ele (H's) and t_end (config)")
    cc = meta["config_check"]
    if cc != CONFIG_CHECK or cc["identical"] is not True:
        raise Invalid(f"L: config_check {cc!r}, expected {CONFIG_CHECK!r}")
    devs, wall, calls = meta["devices"], meta["wall_seconds"], meta["calls"]
    if (not isinstance(devs, list) or not devs or not all(exact(x, hms["device"]) for x in devs)
            or type(calls) is not int or calls != len(devs)):
        raise Invalid(f"L: devices {devs!r} not all {hms['device']!r} or calls inconsistent")
    if type(wall) not in (int, float) or not math.isfinite(wall) or wall <= 0:
        raise Invalid(f"L: wall_seconds {wall!r}")
    for k in ("series_sha256", "diagnostics_sha256"):
        v = meta[k]
        if not isinstance(v, str) or not sc.HEX64.match(v) or v in others:
            raise Invalid(f"L: {k} missing, malformed or equal to an existing T-191/T-192 record")
    for k in ("series_keys", "diagnostics_keys", "diagnostics_dtypes"):
        if meta[k] != hmeta[k]:
            raise Invalid(f"L: {k} differ from H's")
    hs = hmeta["diagnostics_shapes"]
    if meta["diagnostics_shapes"] != {k: [N_SAMPLES, *v[1:]] for k, v in hs.items()}:
        raise Invalid(f"L: diagnostics_shapes are not H's with {N_SAMPLES} samples")
    if "paths" in hmeta and (not isinstance(meta["paths"], dict) or set(meta["paths"]) != set(hmeta["paths"])):
        raise Invalid("L: paths keys differ from H's")


def check_rel(ms, key):
    rel = ms.get(key)
    if (not isinstance(rel, dict) or set(rel) != {"phi", "db", "e"}
            or not all(type(v) in (int, float) and math.isfinite(v) and 0 <= v < FIELD_LIMIT for v in rel.values())):
        raise Invalid(f"L matched_start {key} missing or not below {FIELD_LIMIT:g}: {rel!r}")
    return rel


def check_start(ms, hms, start_dir):
    if not isinstance(ms, dict) or not isinstance(hms, dict):
        raise Invalid("L or H matched_start missing")
    want = (set(hms) - {DROPPED}) | set(ADDED_START)
    if DROPPED not in hms or want != set(START_KEYS):
        raise Invalid(f"H matched_start keys are not the T-191 record: {sorted(hms)}")
    if set(ms) != want:
        raise Invalid(f"L matched_start keys differ from H's with {DROPPED} -> {ADDED_START}: "
                      f"{sorted(set(ms) ^ want)}")
    for k, v in (("passed", True), ("seed", SEED), ("ion_ppc", hms["ion_ppc"]), ("electron_ppc", hms["electron_ppc"]),
                 ("recipe", hms["recipe"]), ("experiment", TEST), ("device", hms["device"])):
        if not exact(ms[k], v):
            raise Invalid(f"L matched_start {k} = {ms[k]!r}, expected {v!r}")
    t191.hex64(ms, HASHES, "L matched_start")
    if ms["ions_sha256"] == hms["ions_sha256"]:
        raise Invalid("L ions_sha256 equals H's: the orbit coordinate was not recomputed for the new d kappa_b")
    for k, hk in (("reference_ions_sha256", "ions_sha256"), ("electrons_sha256", "electrons_sha256"),
                  ("weights_sha256", "weights_sha256"), ("control_sha256", "arrays_sha256")):
        if ms[k] != hms[hk]:
            raise Invalid(f"L {k} differs from H {hk}: the start is not the T-192 seed 1 marker load")
    xi = ms["xi_max_error"]
    if type(xi) not in (int, float) or not math.isfinite(xi) or not 0 <= xi < XI_LIMIT:
        raise Invalid(f"L xi_max_error {xi!r} not in [0, {XI_LIMIT:g})")
    rel = {k: check_rel(ms, k) for k in ("cpu_relative", REL)}
    p = start_dir / f"initial-{ms['arrays_sha256']}.npz"
    if not p.is_file() or file_sha(p) != ms["arrays_sha256"]:
        raise Invalid(f"L initial field archive {p.name} missing or altered")
    return {"changed": ["ions_sha256"], "ions_differ_from_H": True, "reference_ions_equal_H_ions": True,
            "electrons_equal_H": True, "weights_equal_H": True, "control_equal_H_arrays": True,
            "start_archive_equal_to_H": ms["arrays_sha256"] == hms["arrays_sha256"], "xi_max_error": xi, **rel}


def check_state(state, ms):
    if not isinstance(state, dict) or state.get("complete") is not True or state.get("matched_start") != ms:
        raise Invalid("L: state.json not complete or start record differs")
    left = [k for k in ("paused_sha256", "diagnostics_partial_sha256") if state.get(k)]
    if left:
        raise Invalid(f"L: state.json still records {left}")


def check_sources(src, hsrc, parent_sha, saved_sha, root, d):
    """H's sources unchanged plus the launcher, H's run record and the saved T-192 score."""
    if not isinstance(src, dict) or not isinstance(hsrc, dict) or not hsrc or set(hsrc) & set(ADDED):
        raise Invalid("L or H sources missing or malformed")
    want = set(hsrc) | set(ADDED)
    if set(src) != want:
        raise Invalid(f"L source files differ from H's plus the T-211 entries: {sorted(set(src) ^ want)}")
    changed = sorted(k for k in hsrc if src[k] != hsrc[k])
    if changed:
        raise Invalid(f"L sources changed from H: {changed[:5]}")
    t191.hex64(src, ADDED, "L sources")
    if src[PARENT_RUN] != parent_sha:
        raise Invalid(f"L {PARENT_RUN} hash is not that of logs/t191/seed1_i512_e512/run.json")
    if src[SAVED_T192] != saved_sha:
        raise Invalid(f"L {SAVED_T192} hash is not that of findings/t192_seed1.json")
    p = d / PARENT_RUN
    if p.is_file():
        if file_sha(p) != src[PARENT_RUN]:
            raise Invalid(f"L {PARENT_RUN} present but its SHA-256 differs from the recorded source")
        parent = "present, SHA-256 verified"
    else:
        parent = "not present locally; recorded SHA-256 checked"
    local = root / "scripts" / LAUNCHER
    return {"files_equal_to_H": len(hsrc), "launcher_sha256": src[LAUNCHER],
            "launcher_matches_local": file_sha(local) == src[LAUNCHER] if local.is_file() else None,
            "parent_run_json_sha256": parent_sha, "t192_seed1_sha256": saved_sha, "parent_run_json": parent}


def load_density(root, hi, hmeta, parent_sha, saved_sha, others):
    d = root / "logs" / "t211" / f"seed{SEED}"
    meta = sc.read_json(d / "run.json", "L run.json")
    state = sc.read_json(d / "state.json", "L state.json")
    hms = hi["matched_start"]
    try:
        check_meta(meta, hmeta, hms, others)
        start = check_start(meta["matched_start"], hms, d / "start")
        check_state(state, meta["matched_start"])
        src = meta["sources"]
        source_check = check_sources(src, hmeta["sources"], parent_sha, saved_sha, root, d)
        hashes = {n: t193.source_hash(src, n, "L sources") for n in t193.SOURCES}
        if hashes != hi["sources"]:
            raise Invalid("L: solver or recorder source hash differs from H")
    except (KeyError, TypeError, AttributeError) as e:
        raise Invalid(f"L: run.json or state.json incomplete: {e}") from e
    z = sc.load_series(d / "series.npz", meta["series_sha256"], meta.get("series_keys"))
    missing = [k for k in ("step", *sc.SERIES_1D, "kys", "ky") if k not in z]
    if missing:
        raise Invalid(f"L: series keys missing {missing}")
    g = t209.check_series(z, meta["dt"], "L")
    diag = t209.load_diagnostics(d / "diagnostics.npz", meta, "L")
    wall, devs = meta["wall_seconds"], meta["devices"]
    return {"combo": meta["combo"], "g": g, "steps": STEPS, "diag": diag,
            "band_checks": t191.check_bands(g, diag, "L"), "series_sha256": meta["series_sha256"],
            "diagnostics_sha256": meta["diagnostics_sha256"], "config_check": meta["config_check"],
            "matched_start": meta["matched_start"], "config": meta["config"], "start": start, "sources": hashes,
            "source_check": source_check,
            "cost": {"wall_seconds": float(wall), "calls": meta["calls"], "devices": devs,
                     "wall_seconds_per_1000_steps": float(wall) / N_END * 1000}}


# ------------------------------------------------------------------------------------------------ scoring

def kappa_b(c):
    """lhd_box2d.BoxConfig.kappa_b, same operations in the same order."""
    beta_e, beta_i = c["beta"] * c["tau"] / (1.0 + c["tau"]), c["beta"] / (1.0 + c["tau"])
    return c["beta"] / 2.0 + beta_e * c["eta_e"] / 2.0 + beta_i * c["eta_i"] / 2.0


def pressure(cfgs):
    k = {lab: kappa_b(c) for lab, c in cfgs.items()}
    return {"kappa_b": k, "d_kappa_b": {lab: cfgs[lab]["d"] * k[lab] for lab in LABELS},
            "total_pressure_slope_d_2_plus_eta_e": {lab: cfgs[lab]["d"] * (2 + cfgs[lab]["eta_e"]) for lab in LABELS}}


def compare(mh, ml):
    return {q: {c: {"H": mh[q][c], "L": ml[q][c], "L_minus_H": ml[q][c] - mh[q][c],
                    "L_over_H": ml[q][c] / mh[q][c] if mh[q][c] != 0 else None} for c in mh[q]} for q in mh}


def diagnostics(z, idx):
    d = {lab: t191.diag_summary(z[lab], idx[lab]) for lab in LABELS}
    d["L_minus_H"] = {k: {s: d["L"][k][s] - d["H"][k][s] for s in ("first", "last", "mean")} for k in t191.REPORTED}
    d["L_minus_H"]["bands_mean"] = {k: [lo - h for lo, h in zip(d["L"]["bands_mean"][k], d["H"]["bands_mean"][k])]
                                    for k in t191.BANDS}
    return d


def change(v):
    h, lo = v["H"], v["L"]
    return {"H": h, "L": lo, "L_minus_H": lo - h, "L_over_H": lo / h if h != 0 else None,
            "relative_change": (lo - h) / h if h > 0 else None}


def energy(comparison, diag):
    """Signed sums with the ion kinetic energy moments, and the electron energy per particle, per arm."""
    qe = {lab: comparison["qe"]["total"][lab] for lab in LABELS}
    ge = {lab: comparison["ge"]["total"][lab] for lab in LABELS}
    red = {lab: comparison["qe_minus_ge"]["total"][lab] for lab in LABELS}
    out = {}
    for term in ("particle", "anchor"):
        ion = {lab: diag[lab][term]["mean"] for lab in LABELS}
        out[term] = change(ion)
        out["qe_plus_" + term] = change({lab: qe[lab] + ion[lab] for lab in LABELS})
    for name, num in (("qe_minus_ge_over_ge", red), ("qe_over_ge", qe)):
        r = {lab: num[lab] / ge[lab] if ge[lab] > 0 else None for lab in LABELS}
        out[name] = dict(r, L_minus_H=None if None in r.values() else r["L"] - r["H"])
    return out


def forecasts(e, devs):
    """Both forecasts on r = S_L/S_H; development, coverage and positive S in both arms, else both INCONCLUSIVE."""
    s = e["qe_plus_particle"]
    reasons = [f"{lab}: {devs[lab]['reason']}" for lab in LABELS if not devs[lab]["passed"]]
    reasons += [f"{lab}: S not positive" for lab in LABELS if not s[lab] > 0]
    ok = not reasons
    r = s["L"] / s["H"] if s["H"] > 0 else None
    dep = abs(A100_RATIO / r - 1) if r is not None and r > 0 else None
    a = {"text": TEXT["S_ratio_below_070"], "H": s["H"], "L": s["L"], "ratio": r, "limit": RATIO_LIMIT}
    a["verdict"] = "INCONCLUSIVE" if not ok else ("HIT" if r < RATIO_LIMIT else "MISS")
    b = {"text": TEXT["A100_ratio_within_15pct"], "ratio": r, "A100_ratio": A100_RATIO,
         "A100_over_r_minus_1": None if dep is None else A100_RATIO / r - 1, "abs_departure": dep, "limit": A100_TOL}
    b["verdict"] = "INCONCLUSIVE" if not ok else ("HIT" if dep < A100_TOL else "MISS")
    return {"gate": {"passed": ok, "reasons": reasons}, "S_ratio_below_070": a, "A100_ratio_within_15pct": b}


def signs(e):
    """Sign of L - H for S with either ion moment and for (qe - ge)/ge."""
    v = {"S_particle": e["qe_plus_particle"]["L_minus_H"], "S_anchor": e["qe_plus_anchor"]["L_minus_H"],
         "reduced_per_particle": e["qe_minus_ge_over_ge"]["L_minus_H"]}
    return {k: None if x is None else int(np.sign(x)) for k, x in v.items()}


def score(root):
    root = Path(root)
    info, fresh = check_parent(root)
    hi, hmeta, parent_sha, others = load_control(root, fresh)
    lo = load_density(root, hi, hmeta, parent_sha, info["sha256"], others)
    runs = {"H": hi, "L": lo}
    cfgs = {"H": hmeta["config"], "L": lo["config"]}
    configs = {lab: t205.arm_config(c) for lab, c in cfgs.items()}
    d = {lab: t205.own_d(configs[lab]["d"]) for lab in LABELS}
    arrays = {lab: {k: r["g"][k] for k in comp.KEYS} for lab, r in runs.items()}
    diag = {lab: r["diag"] for lab, r in runs.items()}

    devs = {lab: t205.global_development(r["g"], r["steps"]) for lab, r in runs.items()}
    primary = {"clock": "global peak", "what": "own first global W maximum over the complete record + [30, 130] "
                                               "inclusive, first 8 x floor(n/8) samples, mean of 8 block means",
               "development": devs, "record_samples": {lab: int(len(r["steps"])) for lab, r in runs.items()}}
    pi = {}
    if not all(devs[lab]["covered"] for lab in LABELS):
        primary.update(comparison=None, reason="post window not covered: "
                       + ", ".join(lab for lab in LABELS if not devs[lab]["covered"]))
        primary["forecasts"] = {
            "gate": {"passed": False, "reasons": [f"{lab}: {devs[lab]['reason']}" for lab in LABELS
                                                  if not devs[lab]["passed"]]},
            **{k: {"text": TEXT[k], "verdict": "INCONCLUSIVE"} for k in FORECASTS}}
    else:
        sm, used = {}, {}
        for lab in LABELS:
            win = devs[lab]["window"]
            ref = sc.post_stats(arrays[lab], *win)
            if ref is None:
                raise Invalid(f"{lab}: covered window refused by the authority")
            pi[lab] = comp.post_index(arrays[lab]["t"], win, lab)
            sm[lab] = t205.arm_means(arrays[lab], pi[lab], lab, d[lab], comp.block_avg, ref)
            used[lab] = {"window": win, "n_samples_used": int(len(pi[lab])),
                         "samples": [int(pi[lab][0]), int(pi[lab][-1])],
                         "steps": [int(s) for s in runs[lab]["steps"][pi[lab][[0, -1]]]]}
        cmp_ = compare(sm["H"], sm["L"])
        dg = diagnostics(diag, pi)
        e = energy(cmp_, dg)
        primary.update(windows=used, comparison=cmp_, diagnostics=dg, energy=e, forecasts=forecasts(e, devs))

    idx, fm, ctx = {}, {}, {}
    for lab, r in runs.items():
        means, ctx[lab] = sc.span(r)
        idx[lab] = comp.span_index(r["steps"], lab)
        if not np.array_equal(idx[lab], np.arange(*FIXED)):
            raise Invalid(f"{lab}: fixed span is not samples {FIXED[0]} .. {FIXED[1] - 1}")
        fm[lab] = t205.arm_means(arrays[lab], idx[lab], lab, d[lab], np.mean, means)
    fixed_cmp = compare(fm["H"], fm["L"])
    fixed_diag = diagnostics(diag, idx)
    flags = {lab: sc.development(r) for lab, r in runs.items()}
    fixed = {"clock": "fixed", "descriptive": True,
             "span": {"samples": [FIXED[0], FIXED[1] - 1], "steps": [sc.FIRST, sc.LAST], "n_samples": sc.N_SPAN,
                      "stride": sc.CADENCE},
             "comparison": fixed_cmp, "context": ctx, "diagnostics": fixed_diag,
             "energy": energy(fixed_cmp, fixed_diag), "original_development": flags,
             "original_development_flags": {lab: {"passed": f.get("passed"), "reason": f.get("reason")}
                                            for lab, f in flags.items()}}

    w2 = {lab: {s: {"record": float(np.max(r["g"][s])),
                    "primary_window": float(np.max(r["g"][s][pi[lab]])) if lab in pi else None,
                    "fixed_span": float(np.max(r["g"][s][idx[lab]]))} for s in ("w2i", "w2e")}
          for lab, r in runs.items()}
    sg = {"primary": signs(primary["energy"]) if "energy" in primary else None, "fixed": signs(fixed["energy"])}
    seen = [v for c in (sg["primary"], sg["fixed"]) if c for v in (c["S_particle"], c["S_anchor"])]
    sg["S_sign_same_across_ion_definition_and_clock"] = len(set(seen)) == 1 if len(seen) == 4 else None

    keep = ("combo", "series_sha256", "diagnostics_sha256", "config_check", "matched_start", "band_checks")
    gate = primary["forecasts"]["gate"]
    out = {"test": TEST, "what": __doc__.strip().splitlines()[0], "seed": SEED,
           "inputs": {"t192_saved_score": info, "control": f"logs/t191/{hi['combo']}",
                      "density_only": f"logs/t211/seed{SEED}"},
           "labels": {"H": f"local 512/512, d = {D_H:g}, eta_e = eta_i = 0, 87,000 steps (saved T-192 seed 1 draw)",
                      "L": f"local 512/512, d = {D_L:g}, eta_e = eta_i = 0, 130,500 steps, T-192 seed 1 weights, "
                           "electrons and marker draws with the orbit coordinate recomputed (new T-211 run)"},
           "orientation": "L - H, L/H and (L - H)/H: weaker density drive over the T-192 draw",
           "t192_check": {"saved_agrees": True, "H_series_sha256": hi["series_sha256"],
                          "H_diagnostics_sha256": hi["diagnostics_sha256"]},
           "config_differs_H_vs_L_in": CHANGED, "config": configs, "pressure": pressure(cfgs),
           "record": {"H": {"n_steps": sc.N_END, "n_samples": sc.N_SAMPLES, "t_end": hmeta["config"]["t_end"]},
                      "L": {"n_steps": N_END, "n_samples": N_SAMPLES, "t_end": lo["config"]["t_end"]}},
           "start": lo["start"], "sources": lo["sources"], "source_check": lo["source_check"],
           "runs": {lab: {k: r[k] for k in keep} for lab, r in runs.items()},
           "cost": {"H": hi["cost"], "L": lo["cost"],
                    "L_over_H_wall_per_1000_steps": lo["cost"]["wall_seconds_per_1000_steps"]
                    / hi["cost"]["wall_seconds_per_1000_steps"]},
           "record_ends": {lab: {k: {"step0": float(r["diag"][k][0]), "end": float(r["diag"][k][-1])}
                                 for k in t191.REPORTED} for lab, r in runs.items()},
           "w2_max": w2, "sign_checks": sg, "primary": primary, "fixed": fixed,
           "stop_and_review": not gate["passed"], "stop_after_this_draw": True,
           "definitions": {"D": "(gi + ge)/(2 d), d from each run's own config", "electric": "total - magnetic",
                           "magnetic": "geb, qeb; qeb - geb", "reduced": "qe_minus_ge = qe - ge",
                           "S": "qe + T-187 ion particle moment (orbit-centre alternative: qe + anchor)",
                           "r": "S_L/S_H on the primary clock",
                           "kappa_b": "beta/2 + beta_e eta_e/2 + beta_i eta_i/2 (lhd_box2d.BoxConfig)",
                           "ratio": "L/H", "difference": "L - H", "relative_change": "(L - H)/H for positive H",
                           "bands": "signed |m_y| spectra, sum over |m_y| = series",
                           "moments": "T-187 particle, anchor (= qi), storage (ion kinetic energy)"},
           "prediction": f"seed 1, primary clock, scored separately: S_ratio_below_070 (r = S_L/S_H < {RATIO_LIMIT:g}) "
                         f"and A100_ratio_within_15pct (|{A100_RATIO!r}/r - 1| < {A100_TOL:g}); development and "
                         "coverage passed and S positive in both arms, otherwise both INCONCLUSIVE",
           "caveat": "screening data on one local RTX 4060 Ti draw: no pooling, no intervals; the A100 comparison "
                     "screens one separately matched ratio against another, so device scatter, the pressure change "
                     "and interactions limit it and it gives no isolated temperature coefficient; flux moments in a "
                     "periodic box, no net heating or confinement claim; work and source are not integrated; the "
                     "fixed clock is descriptive; no extensions"}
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
        print(f"{TEST}: not ready: {e}; nothing written", file=sys.stderr, flush=True)
        return 2
    dst = root / "findings" / f"t211_seed{SEED}.json"
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(text, encoding="utf-8")
    tmp.replace(dst)
    f = out["primary"]["forecasts"]
    r = f["S_ratio_below_070"].get("ratio")
    print(TEST, f"seed{SEED}", {k: f[k]["verdict"] for k in FORECASTS}, f"gate {f['gate']}",
          f"r = S_L/S_H {r!r}", f"L peak index {out['primary']['development']['L']['index_peak']}", flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
