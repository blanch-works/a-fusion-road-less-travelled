"""T-209: offline score of the T-205 seed 1 run extended to step 130,500 against the T-194 A100 512/512 draw, at the
original T-205 W peak (numpy only, no runs).

T-205 seed 1 stopped INCONCLUSIVE: the W development peak (sample 798, step 69,426) left peak + 130 beyond the record
end at step 87,000.  T-209 is a separate follow-up: the same run resumed from the exact A100 T-205 checkpoint at step
85,869 (scripts/t209_extend.py) and continued to step 130,500, 1501 samples on the common 87-step grid.  T-205, its
run directory and findings/t205_seed1.json stay untouched.  Seed 1 only, no flags.

Checks (any failure: exit 2, nothing written).
  T-205: t205_score.score(root, 1) is rerun (it rescored T-194 and checked H and the T-205 W in full) and must agree
     with the saved findings/t205_seed1.json (t194_score.agree); its gate must be the inconclusive coverage stop at W
     peak index 798 (H passed, W grew, "peak + 130 beyond the record", both verdicts INCONCLUSIVE, no comparison).
     H = raw T-194 logs/t194/seed1 and the T-205 archive logs/t205/seed1 are then reloaded through the same loaders.
  X = logs/t209/seed1.  run.json: T-205's keys; every key equal to T-205's (exact type and value) except n_steps =
     130,500, n_samples = 1501, config.t_end = 130,500 dt (float, relative 1e-12) and config_changes.t_end (equal to
     config.t_end), so test stays T-191 and matched_start is T-205's record, experiment T-205 included.  Run-specific
     fields: devices all on H's start device, calls = devices, wall time finite and positive, new series and
     diagnostics hashes (not T-205's, H's or the T-191/T-193 records'), diagnostics_shapes T-205's with 1501 samples,
     paths with T-205's keys.  The start record passes the T-205 start check against H, with its field archive in
     logs/t209/seed1/start; state.json complete with the same record.
  sources: T-205's entries unchanged plus scripts/t209_extend.py, parent/run.json (SHA-256 of the actual
     logs/t205/seed1/run.json) and parent/checkpoint.zip (1386f1fe...1d76); solver and recorder hashes equal to H's.
     A file under logs/t209/seed1/parent is hashed when present (absence is reported, not refused).
  platform.json: T-205's keys, test T-209, versions and every other key equal to T-205's, sources equal to run.json
     sources, elapsed finite and positive.
  series and diagnostics: hashes and keys as recorded, steps 0, 87, ..., 130,500 in both, t = step dt exactly, 1D
     series (1501,), finite, W > 0, one k_y = 0 bin, diagnostics shapes and dtypes as recorded; every signed band sum
     and the anchor moment against the series per sample (T-191 tolerance).
  Prefix: every series and diagnostics key equal to T-205's raw array (dtype and values) for samples 0..987, steps up
     to and including 85,869; the constant ky equal in full.
  Overlap (diagnostic only, never a gate): absolute drift |X - T-205| over the 13 shared samples after the resume,
     steps 85,956 .. 87,000, for every series and diagnostics key, S = qe + particle and qe + anchor.

Scoring: the unchanged T-205 primary method, matched post-peak age, H against the extended W, no fixed clock (its
span ends before the resume, so it would repeat T-205).  H: own global W peak (index 362 in T-205) + [30, 130].
W: the ORIGINAL T-205 peak, sample 798, + [30, 130] on the extended record.  Both inclusive, first 8 x floor(n/8)
samples, mean of 8 block means; D = (gi + ge)/(2 d) with each run's own d; qe, ge, qe - ge with electric and magnetic
parts, qi (= anchor); T-187 particle, anchor and storage moments; signed |m_y| band means; S = qe + particle and
qe + anchor; (qe - ge)/ge and qe/ge per arm; W - H, W/H and relative changes.  The global maximum of the extended W
record (first on ties) is reported.

Forecasts (T-205 seed 1, strict, scored separately, no pooling):
  S_falls_gt_10pct: S_W / S_H - 1 < -0.10.
  reduced_per_particle_rises: (qe - ge)/ge rises strictly from H to W.
  Gate as T-205 (positive S_H, positive ge in both arms, development and coverage passed in both arms) and, in
  addition, the global maximum of the full extended W record must still be sample 798.  Otherwise both are
  INCONCLUSIVE; the numbers are still reported.  Flux moments in a periodic box: no net heating or confinement claim.

Output findings/t209_seed1.json, atomic, only when every check passes.  runs.W carries the T-198 summary keys used by
logs/a100_save_result.py.

    pythonw scripts/launch.py --slot cpu --name "T-209 score" --expect-seconds 300 -- scripts/t209_score.py
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import math
import sys
import zipfile
from pathlib import Path

import numpy as np

import t205_score as t205

t198, t191, t193, t194 = t205.t198, t205.t191, t205.t193, t205.t194
sc, comp = t205.sc, t205.comp
Invalid = t205.Invalid
exact, agree, same_value = t194.exact, t194.agree, t193.same_value
TEST = "T-209"
SEED = 1
LABELS = t205.LABELS
FORECASTS = ("S_falls_gt_10pct", "reduced_per_particle_rises")
PEAK_INDEX = 798                                           # the T-205 W global peak, step 69,426
N_END = 1500 * sc.CADENCE                                  # 130,500
STEPS = np.arange(0, N_END + 1, sc.CADENCE, dtype=np.int64)
N_SAMPLES = len(STEPS)                                     # 1501
RESUME_STEP = 85869
RESUME_INDEX = RESUME_STEP // sc.CADENCE                   # 987
OVERLAP = slice(RESUME_INDEX + 1, sc.N_SAMPLES)            # samples 988 .. 1000, steps 85,956 .. 87,000
LAUNCHER = "scripts/t209_extend.py"
PARENT_RUN, PARENT_CHECKPOINT = "parent/run.json", "parent/checkpoint.zip"
ADDED = (LAUNCHER, PARENT_RUN, PARENT_CHECKPOINT)
CHECKPOINT_SHA256 = "1386f1fe77da60005fdd816cfb79734384db91e13fa0b7f54782d3ae67ce1d76"
VARIABLE = ("n_steps", "n_samples", "config", "config_changes", "devices", "calls", "wall_seconds", "series_sha256",
            "diagnostics_sha256", "diagnostics_shapes", "sources", "paths")
T205_REASON = "peak + 130 beyond the record"
PEAK_KEYS = ("t_peak", "step_peak", "W_peak", "index_peak", "window", "W_min_before", "t_min_before", "ln_growth",
             "grew")
assert RESUME_INDEX * sc.CADENCE == RESUME_STEP and OVERLAP.stop - OVERLAP.start == 13 and N_SAMPLES == 1501


def file_sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 24), b""):
            h.update(chunk)
    return h.hexdigest()


def plain(o):
    return json.loads(json.dumps(sc.t172.finite(o), allow_nan=False))


# ------------------------------------------------------------------------------------------------- inputs

def check_parent_score(root):
    """Fresh T-205 seed 1 score equal to the saved one, stopped on W coverage at peak index 798."""
    p = root / "findings" / f"t205_seed{SEED}.json"
    saved = sc.read_json(p, "T-205 seed 1")
    if saved.get("test") != "T-205" or not exact(saved.get("seed"), SEED):
        raise Invalid("findings/t205_seed1.json is not the saved T-205 score for seed 1")
    info = {"path": f"findings/t205_seed{SEED}.json", "sha256": sc.sha_bytes(p.read_bytes())}
    fresh = json.loads(json.dumps(t205.score(root, SEED), allow_nan=False))
    bad = agree(fresh, saved)
    if bad:
        raise Invalid(f"T-205 seed 1 re-score differs from the saved file at {bad[:5]}")
    try:
        pr = fresh["primary"]
        dh, dw, f = pr["development"]["H"], pr["development"]["W"], pr["forecasts"]
        ok = (dw["index_peak"] == PEAK_INDEX and dw["grew"] is True and dw["covered"] is False
              and dw["reason"] == T205_REASON and dh["passed"] is True and pr["comparison"] is None
              and f["gate"] == {"passed": False, "reasons": [f"W: {T205_REASON}"]}
              and all(f[k]["verdict"] == "INCONCLUSIVE" for k in FORECASTS))
    except (KeyError, TypeError) as e:
        raise Invalid(f"T-205 seed 1 score incomplete: {e}") from e
    if not ok:
        raise Invalid("T-205 seed 1 is not the inconclusive coverage stop at W peak index 798")
    return info, fresh


def check_series(z, dt, name, *, steps=STEPS):
    """sc.check_series on the specified diagnostic grid."""
    n_samples = len(steps)
    if z["step"].dtype.kind not in "iu" or not np.array_equal(z["step"], steps):
        raise Invalid(f"{name}: steps are not 0, 87, ..., {steps[-1]}")
    out = {"step": steps}
    for k in sc.SERIES_1D:
        a = z[k]
        if a.dtype.kind not in "fiu" or a.shape != (n_samples,):
            raise Invalid(f"{name}: {k} has shape {a.shape}, expected ({n_samples},)")
        a = a.astype(np.float64)
        if not np.all(np.isfinite(a)):
            raise Invalid(f"{name}: {k} not finite")
        out[k] = a
    if not np.array_equal(out["t"], steps * dt):
        raise Invalid(f"{name}: t != step dt")
    if np.any(out["W"] <= 0):
        raise Invalid(f"{name}: W not positive")
    kys, ky = np.asarray(z["kys"], dtype=np.float64), np.asarray(z["ky"], dtype=np.float64)
    if (ky.ndim != 1 or kys.shape != (n_samples, len(ky)) or not np.all(np.isfinite(kys))
            or not np.all(np.isfinite(ky)) or np.count_nonzero(ky == 0) != 1):
        raise Invalid(f"{name}: kys {kys.shape} / ky {ky.shape} invalid or without one k_y = 0 bin")
    out["kys"], out["ky"] = kys, ky
    return out


def load_diagnostics(path, meta, name, *, steps=STEPS):
    """t191_score.load_diagnostics on the specified diagnostic grid."""
    n_samples = len(steps)
    raw = path.read_bytes() if path.exists() else None
    if raw is None:
        raise Invalid(f"{name}: {path.name} not found")
    if sc.sha_bytes(raw) != meta.get("diagnostics_sha256"):
        raise Invalid(f"{name}: diagnostics_sha256 mismatch")
    try:
        with np.load(io.BytesIO(raw), allow_pickle=False) as f:
            if (sorted(f.files) != sorted(t191.DIAG_KEYS)
                    or sorted(f.files) != sorted(meta.get("diagnostics_keys") or [])):
                raise Invalid(f"{name}: diagnostics keys {sorted(f.files)} differ from expected or recorded")
            z = {k: np.asarray(f[k]) for k in f.files}
    except (OSError, ValueError, zipfile.BadZipFile) as e:
        raise Invalid(f"{name}: diagnostics unreadable: {e}") from e
    if z["step"].dtype.kind not in "iu" or not np.array_equal(z["step"], steps):
        raise Invalid(f"{name}: diagnostics steps are not those of the series")
    want = {**{k: ("f", (n_samples, t191.N_MY)) for k in t191.BANDS},
            **{k: ("f", (n_samples,)) for k in t191.MOMENTS},
            "ni": ("c", (n_samples, t191.N_MODES)), "ne": ("c", (n_samples, t191.N_MODES))}
    shapes, dtypes = meta.get("diagnostics_shapes") or {}, meta.get("diagnostics_dtypes") or {}
    for k, (kind, shape) in want.items():
        a = z[k]
        if a.dtype.kind != kind or a.shape != shape or not np.all(np.isfinite(a)):
            raise Invalid(f"{name}: {k} {a.dtype} {a.shape} not finite {kind}{shape}")
        if shapes.get(k) != list(shape) or dtypes.get(k) != str(a.dtype):
            raise Invalid(f"{name}: {k} shape or dtype differs from run.json")
    return z


def check_meta(meta, meta5, hi, others):
    """X run.json against the T-205 run.json: only the extension fields and run-specific records may differ."""
    if set(meta) != set(meta5):
        raise Invalid(f"X run.json keys differ from T-205's: {sorted(set(meta) ^ set(meta5))}")
    fixed = sorted(k for k in meta5 if k not in VARIABLE and not same_value(meta[k], meta5[k]))
    if fixed:
        raise Invalid(f"X run.json differs from T-205 in {fixed}")
    if meta["complete"] is not True:
        raise Invalid("X: run not complete")
    for k, v in (("n_steps", N_END), ("n_samples", N_SAMPLES)):
        if not exact(meta[k], v):
            raise Invalid(f"X: {k} = {meta[k]!r}, expected {v!r}")
    cfg, cfg5 = meta["config"], meta5["config"]
    if not isinstance(cfg, dict) or set(cfg) != set(cfg5):
        raise Invalid("X: config keys differ from T-205's")
    diff = sorted(k for k in cfg5 if not same_value(cfg[k], cfg5[k]))
    t_end = cfg["t_end"]
    if (diff != ["t_end"] or type(t_end) is not float
            or not math.isclose(t_end, N_END * meta["dt"], rel_tol=1e-12, abs_tol=0)):
        raise Invalid(f"X: config differs from T-205 in {diff} (expected only t_end = {N_END} dt), t_end {t_end!r}")
    ch, ch5 = meta["config_changes"], meta5["config_changes"]
    if (not isinstance(ch, dict) or set(ch) != set(ch5) or "t_end" not in ch or not exact(ch["t_end"], t_end)
            or not all(same_value(ch[k], ch5[k]) for k in ch5 if k != "t_end")):
        raise Invalid("X: config_changes differ from T-205's other than t_end = config t_end")
    hms = hi["matched_start"]
    devs, wall, calls = meta["devices"], meta["wall_seconds"], meta["calls"]
    if (not isinstance(devs, list) or not devs or not all(x == hms["device"] for x in devs)
            or type(calls) is not int or calls != len(devs)):
        raise Invalid(f"X: devices {devs!r} not all {hms['device']!r} or calls inconsistent")
    if type(wall) not in (int, float) or not math.isfinite(wall) or wall <= 0:
        raise Invalid(f"X: wall_seconds {wall!r}")
    for k in ("series_sha256", "diagnostics_sha256"):
        v = meta[k]
        if not isinstance(v, str) or not sc.HEX64.match(v) or v in (meta5[k], hi[k]) or v in others:
            raise Invalid(f"X: {k} missing or equal to an existing T-191/T-193/T-194/T-205 record")
    shapes5 = meta5["diagnostics_shapes"]
    if meta["diagnostics_shapes"] != {k: [N_SAMPLES, *v[1:]] for k, v in shapes5.items()}:
        raise Invalid("X: diagnostics_shapes are not T-205's with 1501 samples")
    if "paths" in meta5 and (not isinstance(meta["paths"], dict) or set(meta["paths"]) != set(meta5["paths"])):
        raise Invalid("X: paths keys differ from T-205's")


def check_sources(src, src5, parent_sha, root, d):
    """T-205's sources unchanged plus the extension launcher and the two parent records."""
    if not isinstance(src, dict) or not isinstance(src5, dict) or not src5 or set(src5) & set(ADDED):
        raise Invalid("X or T-205 sources missing or malformed")
    want = set(src5) | set(ADDED)
    if set(src) != want:
        raise Invalid(f"X source files differ from T-205's plus the extension: {sorted(set(src) ^ want)}")
    changed = sorted(k for k in src5 if src[k] != src5[k])
    if changed:
        raise Invalid(f"X sources changed from T-205: {changed[:5]}")
    t191.hex64(src, ADDED, "X sources")
    if src[PARENT_RUN] != parent_sha:
        raise Invalid("X parent/run.json hash is not that of logs/t205/seed1/run.json")
    if src[PARENT_CHECKPOINT] != CHECKPOINT_SHA256:
        raise Invalid(f"X parent/checkpoint.zip hash {src[PARENT_CHECKPOINT]!r} is not the step-85,869 checkpoint")
    parent = {}
    for name in (PARENT_RUN, PARENT_CHECKPOINT):
        p = d / name
        if p.is_file():
            if file_sha(p) != src[name]:
                raise Invalid(f"X {name} present but its SHA-256 differs from the recorded source")
            parent[name] = "present, SHA-256 verified"
        else:
            parent[name] = "not present locally; recorded SHA-256 checked"
    local = root / LAUNCHER
    return {"files_equal_to_T205": len(src5), "launcher_sha256": src[LAUNCHER],
            "launcher_matches_local": file_sha(local) == src[LAUNCHER] if local.is_file() else None,
            "parent_run_json_sha256": parent_sha, "parent_checkpoint_sha256": CHECKPOINT_SHA256,
            "parent_files": parent}


def load_extension(root, hi, meta5, plat5, w5, others):
    d = root / "logs" / "t209" / f"seed{SEED}"
    meta = sc.read_json(d / "run.json", "X run.json")
    state = sc.read_json(d / "state.json", "X state.json")
    plat = sc.read_json(d / "platform.json", "X platform.json")
    parent_sha = sc.sha_bytes((root / "logs" / "t205" / f"seed{SEED}" / "run.json").read_bytes())
    try:
        check_meta(meta, meta5, hi, others)
        start = t205.check_start(meta["matched_start"], SEED, hi["matched_start"], d / "start")
        if state.get("complete") is not True or state.get("matched_start") != meta["matched_start"]:
            raise Invalid("X: state.json not complete or start record differs")
        if set(plat) != set(plat5):
            raise Invalid(f"X platform.json keys differ from T-205's: {sorted(set(plat) ^ set(plat5))}")
        src = meta["sources"]
        if not isinstance(src, dict) or plat["sources"] != src:
            raise Invalid("X: platform.json sources differ from run.json sources")
        source_check = check_sources(src, meta5["sources"], parent_sha, root, d)
        hashes = {n: t193.source_hash(src, n, "X sources") for n in t205.SOURCES}
        if hashes != hi["sources"] or hashes != w5["sources"]:
            raise Invalid("X: solver or recorder source hash differs from H or T-205")
        if plat["test"] != TEST:
            raise Invalid(f"X: platform.json test {plat['test']!r}")
        other = sorted(k for k in plat5 if k not in ("test", "elapsed", "sources") and not same_value(plat[k], plat5[k]))
        if other:
            raise Invalid(f"X: platform.json differs from T-205 in {other} (not the same A100 and stack)")
        el = plat["elapsed"]
        if type(el) not in (int, float) or not math.isfinite(el) or el <= 0:
            raise Invalid(f"X: platform elapsed {el!r}")
    except (KeyError, TypeError, AttributeError) as e:
        raise Invalid(f"X: run.json, state.json or platform.json incomplete: {e}") from e
    z = sc.load_series(d / "series.npz", meta["series_sha256"], meta.get("series_keys"))
    missing = [k for k in ("step", *sc.SERIES_1D, "kys", "ky") if k not in z]
    if missing:
        raise Invalid(f"X: series keys missing {missing}")
    g = check_series(z, meta["dt"], "X")
    diag = load_diagnostics(d / "diagnostics.npz", meta, "X")
    wall, devs = meta["wall_seconds"], meta["devices"]
    resumed = N_END - RESUME_STEP
    return {"combo": meta["combo"], "g": g, "steps": STEPS, "diag": diag, "raw": z,
            "band_checks": t191.check_bands(g, diag, "X"), "series_sha256": meta["series_sha256"],
            "diagnostics_sha256": meta["diagnostics_sha256"], "config_check": meta["config_check"],
            "matched_start": meta["matched_start"], "config": meta["config"], "start": start, "sources": hashes,
            "source_check": source_check, "platform": {"elapsed": float(el), "versions": plat["versions"]},
            "extension": {"n_steps": N_END, "n_samples": N_SAMPLES, "t_end": meta["config"]["t_end"],
                          "resume_step": RESUME_STEP, "resume_index": RESUME_INDEX, "resumed_steps": resumed},
            "cost": {"wall_seconds": float(wall), "calls": meta["calls"], "devices": devs,
                     "elapsed": float(el), "elapsed_seconds_per_1000_resumed_steps": float(el) / resumed * 1000}}


def check_prefix(z, z5, diag, diag5):
    """Every series and diagnostics key equal to T-205's raw arrays through step 85,869; ky equal in full."""
    n = RESUME_INDEX + 1
    out = {"through_step": RESUME_STEP, "n_samples": n, "constant_equal_in_full": ["ky"]}
    for what, new, old in (("series", z, z5), ("diagnostics", diag, diag5)):
        if set(new) != set(old):
            raise Invalid(f"X {what} keys differ from T-205's: {sorted(set(new) ^ set(old))}")
        for k in sorted(old):
            a, b = np.asarray(new[k]), np.asarray(old[k])
            if a.dtype != b.dtype or a.ndim == 0 or a.ndim != b.ndim:
                raise Invalid(f"X {what} {k}: dtype or rank differs from T-205")
            if k == "ky":
                ok = a.shape == b.shape and np.array_equal(a, b)
            else:
                ok = (a.shape[1:] == b.shape[1:] and len(a) == N_SAMPLES and len(b) == sc.N_SAMPLES
                      and np.array_equal(a[:n], b[:n]))
            if not ok:
                raise Invalid(f"X {what} {k} differs from T-205 at or before step {RESUME_STEP}")
        out[what] = sorted(old)
    out["exact"] = True
    return out


def drift(z, z5, diag, diag5):
    """Absolute X - T-205 differences on the 13 shared samples after the resume (diagnostic only)."""
    def num(a):
        a = np.asarray(a)[OVERLAP]
        return a if a.dtype.kind == "c" else a.astype(np.float64)

    def one(a, b):
        a, b = num(a), num(b)
        diff = np.abs(a - b)
        r = {"max_abs": float(np.max(diff)), "at_87000_max_abs": float(np.max(diff[-1])),
             "T205_max_abs": float(np.max(np.abs(b)))}
        if diff.ndim == 1:
            r["per_sample"] = [float(v) for v in diff]
        return r

    out = {"steps": [int(STEPS[OVERLAP.start]), int(STEPS[OVERLAP.stop - 1])],
           "n_samples": OVERLAP.stop - OVERLAP.start, "diagnostic_only": True,
           "series": {k: one(z[k], z5[k]) for k in sorted(z5) if k not in ("step", "t", "ky")},
           "diagnostics": {k: one(diag[k], diag5[k]) for k in sorted(diag5) if k != "step"}}
    qe, qe5 = np.asarray(z["qe"], dtype=np.float64), np.asarray(z5["qe"], dtype=np.float64)
    for name, term in (("S_qe_plus_particle", "particle"), ("qe_plus_anchor", "anchor")):
        out[name] = one(qe[:sc.N_SAMPLES] + diag[term][:sc.N_SAMPLES], qe5 + diag5[term])
    return out


# ------------------------------------------------------------------------------------------------ scoring

def development_at(g, steps, j):
    """t205_score.global_development with the peak fixed at sample j (growth from the earlier minimum, coverage)."""
    t, w = g["t"], g["W"]
    out = {"t_peak": float(t[j]), "step_peak": int(steps[j]), "W_peak": float(w[j]), "index_peak": j,
           "window": [float(t[j] + t205.POST[0]), float(t[j] + t205.POST[1])], "record_end_t": float(t[-1])}
    if j == 0:
        out.update(W_min_before=None, t_min_before=None, ln_growth=None, grew=False)
    else:
        i = int(np.argmin(w[:j]))
        out.update(W_min_before=float(w[i]), t_min_before=float(t[i]),
                   ln_growth=float(np.log(w[j]) - np.log(w[i])))
        out["grew"] = bool(out["ln_growth"] >= t205.GROWTH)
    t0, t1 = out["window"]
    n = int(np.count_nonzero((t >= t0) & (t <= t1)))
    out["n_samples_in_window"] = n
    out["covered"] = bool(t0 >= t[0] - sc.T_TOL and t1 <= t[-1] + sc.T_TOL and n >= 2 * comp.base.N_BLOCKS)
    out["passed"] = bool(out["grew"] and out["covered"])
    out["reason"] = (None if out["passed"] else "no earlier minimum" if j == 0 else
                     "growth below exp(6)" if not out["grew"] else "peak + 130 beyond the record")
    return out


def moved(ext):
    return f"W: extended global maximum at index {ext['index_peak']}, not {PEAK_INDEX}"


def forecasts(e, devs, ext):
    """T-205 forecasts and gate, plus the extended W record's global maximum still at the original sample."""
    f = t205.forecasts(e, devs)
    if ext["index_peak"] != PEAK_INDEX:
        f["gate"] = {"passed": False, "reasons": [*f["gate"]["reasons"], moved(ext)]}
        for k in FORECASTS:
            f[k]["verdict"] = "INCONCLUSIVE"
    return f


def score(root):
    root = Path(root)
    info5, fresh5 = check_parent_score(root)
    hi, hmeta, hplat, hinfo, others = t198.load_control(root, SEED)
    w5 = t205.load_treatment(root, SEED, hi, hmeta, hplat, others)
    d5 = root / "logs" / "t205" / f"seed{SEED}"
    meta5 = sc.read_json(d5 / "run.json", "T-205 run.json")
    plat5 = sc.read_json(d5 / "platform.json", "T-205 platform.json")
    try:
        same = (meta5.get("series_sha256") == w5["series_sha256"] == fresh5["runs"]["W"]["series_sha256"]
                and meta5.get("diagnostics_sha256") == w5["diagnostics_sha256"]
                == fresh5["runs"]["W"]["diagnostics_sha256"])
    except (KeyError, TypeError) as e:
        raise Invalid(f"T-205 score incomplete: {e}") from e
    if not same:
        raise Invalid("T-205: files changed while reading")
    z5 = sc.load_series(d5 / "series.npz", meta5["series_sha256"], meta5.get("series_keys"))
    x = load_extension(root, hi, meta5, plat5, w5, others)
    prefix = check_prefix(x["raw"], z5, x["diag"], w5["diag"])
    overlap = drift(x["raw"], z5, x["diag"], w5["diag"])

    runs = {"H": hi, "W": x}
    configs = {"H": w5["configs"]["H"], "W": t205.arm_config(x["config"])}
    d = {lab: t205.own_d(configs[lab]["d"]) for lab in LABELS}
    arrays = {lab: {k: r["g"][k] for k in comp.KEYS} for lab, r in runs.items()}
    diag = {lab: r["diag"] for lab, r in runs.items()}

    ext = t205.global_development(x["g"], STEPS)
    devs = {"H": t205.global_development(hi["g"], hi["steps"]), "W": development_at(x["g"], STEPS, PEAK_INDEX)}
    stable = ext["index_peak"] == PEAK_INDEX
    if stable and ext != devs["W"]:
        raise Invalid("W: development at the original peak disagrees with the global development")
    bad = agree(plain(devs["H"]), fresh5["primary"]["development"]["H"])
    bad += agree(plain({k: devs["W"][k] for k in PEAK_KEYS}),
                 {k: fresh5["primary"]["development"]["W"][k] for k in PEAK_KEYS})
    if bad:
        raise Invalid(f"development differs from the T-205 score at {bad[:5]}")

    primary = {"clock": "matched post-peak age",
               "what": "H: own global W peak + [30, 130]; W: original T-205 peak (sample 798) + [30, 130] on the "
                       "extended record; inclusive, first 8 x floor(n/8) samples, mean of 8 block means",
               "development": devs, "extended_global_peak": dict(ext, still_at_original_index=stable),
               "peak_index_required": PEAK_INDEX}
    if not all(devs[lab]["covered"] for lab in LABELS):
        reasons = [f"{lab}: {devs[lab]['reason']}" for lab in LABELS if not devs[lab]["passed"]]
        primary.update(comparison=None, reason="post window not covered: "
                       + ", ".join(lab for lab in LABELS if not devs[lab]["covered"]))
        primary["forecasts"] = {"gate": {"passed": False, "reasons": reasons + ([] if stable else [moved(ext)])},
                                **{k: {"verdict": "INCONCLUSIVE"} for k in FORECASTS}}
    else:
        sm, used, pi = {}, {}, {}
        for lab in LABELS:
            win = devs[lab]["window"]
            ref = sc.post_stats(arrays[lab], *win)
            if ref is None:
                raise Invalid(f"{lab}: covered window refused by the authority")
            pi[lab] = comp.post_index(arrays[lab]["t"], win, lab)
            sm[lab] = t205.arm_means(arrays[lab], pi[lab], lab, d[lab], comp.block_avg, ref)
            used[lab] = {"window": win, "n_samples_used": int(len(pi[lab])),
                         "steps": [int(r) for r in runs[lab]["steps"][pi[lab][[0, -1]]]]}
        cmp_ = t198.compare(sm["H"], sm["W"])
        dg = t198.diagnostics(diag, pi)
        e = t205.energy(cmp_, dg)
        primary.update(windows=used, comparison=cmp_, diagnostics=dg, energy=e, forecasts=forecasts(e, devs, ext))

    keep = ("combo", "series_sha256", "diagnostics_sha256", "config_check", "matched_start", "band_checks")
    gate = primary["forecasts"]["gate"]
    out = {"test": TEST, "what": __doc__.strip().splitlines()[0], "seed": SEED,
           "inputs": {"t205_saved_score": info5, "t194_saved_score": hinfo, "control": f"logs/t194/seed{SEED}",
                      "parent": f"logs/t205/seed{SEED}", "treatment": f"logs/t209/seed{SEED}"},
           "labels": {"H": "A100 512/512, d = 0.2, eta_e = 0, eta_i = 0 (raw T-194 draw)",
                      "W": "T-205 A100 512/512, d = 0.16, eta_e = 0.5, eta_i = 0, resumed from its step-85,869 "
                           "checkpoint to step 130,500 (T-209), same VM stack and sources"},
           "t205_check": {"saved_agrees": True, "W_index_peak": PEAK_INDEX, "W_reason": T205_REASON,
                          "gate": fresh5["primary"]["forecasts"]["gate"],
                          "verdicts": {k: fresh5["primary"]["forecasts"][k]["verdict"] for k in FORECASTS}},
           "config_differs_H_vs_W_in": t205.CHANGED, "config": configs,
           "config_differs_T205_vs_T209_in": ["t_end", "config_changes.t_end", "n_steps", "n_samples"],
           "extension": x["extension"], "prefix_equality": prefix, "overlap_drift": overlap,
           "start": x["start"], "sources": x["sources"], "source_check": x["source_check"],
           "platform": {"H": hi["platform"], "T205_W": w5["platform"], "W": x["platform"]},
           "runs": {lab: {k: r[k] for k in keep} for lab, r in runs.items()},
           "cost": {"H": hi["cost"], "T205_W": w5["cost"], "W_extension": x["cost"],
                    "note": "The checkpoint carries forward wall_seconds, calls and devices through step 85,869. "
                            "Elapsed times the extension driver call through step 130,500, including start checks. "
                            "It excludes the preceding checkpoint assembly and file transfers."},
           "record_ends": {lab: {k: {"step0": float(r["diag"][k][0]), "end": float(r["diag"][k][-1])}
                                 for k in t191.REPORTED} for lab, r in runs.items()},
           "primary": primary,
           "stop_and_review": not gate["passed"],
           "definitions": {"D": "(gi + ge)/(2 d), d from each run's own config", "electric": "total - magnetic",
                           "magnetic": "geb, qeb; qeb - geb", "reduced": "qe_minus_ge = qe - ge",
                           "S": "qe + T-187 ion particle moment (orbit-centre alternative: qe + anchor)",
                           "ratio": "W/H", "difference": "W - H", "relative_change": "(W - H)/H for positive H",
                           "bands": "signed |m_y| spectra, sum over |m_y| = series",
                           "moments": "T-187 particle, anchor (= qi), storage (ion kinetic energy)",
                           "drift": "|T-209 - T-205| per sample on steps 85,956 .. 87,000, complex modulus for ni, ne"},
           "prediction": "T-205 seed 1, matched post-peak age, scored separately: S_falls_gt_10pct (S_W/S_H - 1 < "
                         "-0.10) and reduced_per_particle_rises ((qe - ge)/ge strictly higher in W); positive S_H, "
                         "positive ge in both arms, passed development and coverage in both arms and the extended W "
                         "global maximum still at sample 798, otherwise both INCONCLUSIVE",
           "caveat": "screening data on one A100: one draw, no pooling, no intervals; W continues a checkpointed run "
                     "and is scored at its original T-205 peak; a redistribution of density and electron temperature "
                     "slopes at fixed total pressure slope, not a single-coefficient test; flux moments in a periodic "
                     "box, no net heating or confinement claim; work and source are not integrated; overlap drift is "
                     "diagnostic only"}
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
    dst = root / "findings" / f"t209_seed{SEED}.json"
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(text, encoding="utf-8")
    tmp.replace(dst)
    p = out["primary"]
    f = p["forecasts"]
    print(TEST, f"seed{SEED}", {k: v["verdict"] for k, v in f.items() if k != "gate"}, f"gate {f['gate']}",
          f"extended global peak index {p['extended_global_peak']['index_peak']}",
          f"overlap S max |drift| {out['overlap_drift']['S_qe_plus_particle']['max_abs']:.3e}", flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
