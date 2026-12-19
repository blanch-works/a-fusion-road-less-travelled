"""T-174: same-seed repeat on the production clock (offline, numpy only, no runs).

Authorities: t172_phase_score.load (T-172 run.json, series hash, split schedule) and t169_matched_score.analyse (the
four T-169 matched-start rows, their controls, settings and flags).  Reads logs/t145_series/<key>.npz for the four
T-169 runs, logs/t169_initial/seed1_m128.npz and logs/t172/matched_start/seed1_m128.npz (initial GPU fields) and
findings/t172_phase_score.json (saved T-172 score).  Design: findings/t161_transport_audit.md, T-174.

Checks (any failure: exit 2, nothing written): every T-169 series lies on the step grid 0, 87, ..., 767 x 87 with no
gap (|t - step dt| <= 1e-8) through the comparison span; T-172's split is step 39,498 (454 x 87); the T-172
phase-zero means recomputed with t172_phase_score.score equal the plain means of its 87-grid samples and the saved
T-172 score (same series hash); both initial field archives match their recorded SHA-256; the T-169 seed 1 m128 and
T-172 ion-weight fingerprints equal the frozen T-168 value.  Their pairwise relative L2 field differences come from
t169_start.compare at limit 1e-5; above it the verdict is INCONCLUSIVE (values still recorded).

Early W: on the common 87-step grid through step 39,498, the relative difference of T-172 against T-169 seed 1 m128
(first steps above 1e-8 ... 1e-1, maximum); each run's peak by the T-172 rule (t172_phase_score.development).
Span: steps 488 x 87 through 767 x 87 inclusive, the same 280 samples in all five runs, no trimming.  Per run:
rectangular means of D = (gi + ge)/0.4, qe, qi (anchor) and qe - ge; descriptive aligned thirds (94, 93, 93 samples).
Ratios m256/m128 for both original pairs and for seed 1 with T-172 replacing m128; signed relative repeat drifts
T-172/T-169 - 1 (qe - ge also relative to |qe| of T-169).

Strict score (records/LAB_RECORD.md T-174), reported separately: repeat |drift| < 10 % for both D and qe; both
original pairs with D and qe ratios > 1.20.  Overall HIT only if both components hit.  One repeat exposes scatter and
cannot bound its distribution.

    pythonw scripts/launch.py --slot cpu --name "T-174 repeat score" --expect-seconds 60 -- scripts/t174_repeat.py
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

import t157_saved_flux as base
import t169_matched_score as t169
import t169_start
import t172_phase_score as t172


class Invalid(Exception):
    pass


CADENCE = t172.CADENCE
DT = t172.DT
SPLIT = 454 * CADENCE                    # 39,498: T-172 restart, end of the early W comparison
FIRST, LAST = 488 * CADENCE, 767 * CADENCE   # span, inclusive
N_SPAN = (LAST - FIRST) // CADENCE + 1   # 280
T_TOL = 1e-8
FIELD_LIMIT = 1e-5
REPEAT_LIMIT = 0.10
PAIR_THRESHOLD = 1.20
QUANTS = ("D", "qe", "qi", "qe_minus_ge")
PREDICTED = ("D", "qe")
W_LEVELS = (1e-8, 1e-6, 1e-4, 1e-2, 1e-1)
CLOSE = 1e-12
RUNS = ("t169_s1_m128", "t169_s1_m256", "t169_s2_m128", "t169_s2_m256", "t172_s1_m128")


def grid_steps(t, name):
    """Step indices of a saved T-169 clock; the prefix through LAST must be exactly 0, 87, ..., LAST."""
    t = np.asarray(t, dtype=np.float64)
    if t.ndim != 1 or not np.all(np.isfinite(t)) or not np.all(np.diff(t) > 0):
        raise Invalid(f"{name}: time axis not finite and increasing")
    want = np.arange(0, LAST + 1, CADENCE, dtype=np.int64)
    if len(t) < len(want):
        raise Invalid(f"{name}: series ends before step {LAST}")
    s = np.rint(t[:len(want)] / DT).astype(np.int64)
    if not np.array_equal(s, want):
        raise Invalid(f"{name}: saved steps are not 0, 87, ..., {LAST}")
    dev = float(np.max(np.abs(t[:len(want)] - want * DT)))
    if dev > T_TOL:
        raise Invalid(f"{name}: time off the step grid by {dev:.3e}")
    return want, dev


def quantities(g):
    return {"D": (g["gi"] + g["ge"]) / (2 * t172.D_DRIFT), "qe": g["qe"], "qi": g["qi"],
            "qe_minus_ge": g["qe"] - g["ge"]}


def read_t169(root, key):
    path = Path(root) / "logs" / "t145_series" / (base.safe_name(key) + ".npz")
    if not path.exists():
        raise Invalid(f"{key}: series {path.name} not found")
    try:
        with np.load(path, allow_pickle=False) as z:
            raw = {k: np.asarray(z[k], dtype=np.float64) for k in ("t", "W", "gi", "ge", "qi", "qe")}
    except (OSError, ValueError, KeyError) as e:
        raise Invalid(f"{key}: series unreadable: {e}") from e
    steps, dev = grid_steps(raw["t"], key)
    n = len(steps)
    g = {k: v[:n] for k, v in raw.items()}
    if any(v.shape != (n,) or not np.all(np.isfinite(v)) for v in g.values()) or np.any(g["W"] <= 0):
        raise Invalid(f"{key}: series short, nonfinite or W not positive")
    return {"steps": steps, "g": g, "t_grid_dev": dev, "source": key}


def read_t172(meta, steps, z):
    if meta["split_step"] != SPLIT:
        raise Invalid(f"T-172 split {meta['split_step']} != {SPLIT}")
    sel = (steps % CADENCE == 0) & (steps <= LAST)
    want = np.arange(0, LAST + 1, CADENCE, dtype=np.int64)
    if not np.array_equal(steps[sel], want):
        raise Invalid("T-172 87-step grid incomplete")
    g = {k: z[k][sel] for k in ("t", "W", "gi", "ge", "qi", "qe")}
    return {"steps": want, "g": g, "t_grid_dev": float(np.max(np.abs(g["t"] - want * DT))), "source": "logs/t172"}


def span_stats(run):
    i0 = int(np.searchsorted(run["steps"], FIRST))
    sl = slice(i0, i0 + N_SPAN)
    st = run["steps"][sl]
    if len(st) != N_SPAN or st[0] != FIRST or st[-1] != LAST or np.any(np.diff(st) != CADENCE):
        raise Invalid(f"{run['source']}: span not on the 87-step grid")
    q = {k: v[sl] for k, v in quantities(run["g"]).items()}
    parts = np.array_split(np.arange(N_SPAN), 3)
    return {"means": {k: float(np.mean(v)) for k, v in q.items()},
            "thirds": {"steps": [[int(st[p[0]]), int(st[p[-1]])] for p in parts],
                       **{k: [float(np.mean(v[p])) for p in parts] for k, v in q.items()}},
            "W_span_max": float(np.max(run["g"]["W"][sl])), "_series": q}


def early_w(rep, ref):
    n = SPLIT // CADENCE + 1
    if not (np.array_equal(rep["steps"][:n], ref["steps"][:n]) and ref["steps"][n - 1] == SPLIT):
        raise Invalid("early W grids differ")
    a, b = rep["g"]["W"][:n], ref["g"]["W"][:n]
    r = np.abs(a - b) / b
    k = int(np.argmax(r))
    first = {}
    for lv in W_LEVELS:
        hit = np.nonzero(r > lv)[0]
        first[f"{lv:g}"] = int(ref["steps"][hit[0]]) if len(hit) else None
    return {"steps": [0, SPLIT], "n_samples": n, "rel_step0": float(r[0]), "rel_at_split": float(r[-1]),
            "rel_max": float(r[k]), "rel_max_step": int(ref["steps"][k]), "first_step_above": first}


def _ratio(a, b):
    return float(a / b) if b != 0 else None


def check_initial(root, info172, info169):
    for name, info in (("T-169", info169), ("T-172", info172)):
        if not isinstance(info.get("arrays_sha256"), str):
            raise Invalid(f"{name} initial arrays_sha256 missing")
        if info.get("weights_sha256") != t172.MATCHED["weights_sha256"]:
            raise Invalid(f"{name} ion-weight fingerprint differs from T-168")
    p169 = Path(root) / "logs" / "t169_initial" / "seed1_m128.npz"
    p172 = Path(root) / "logs" / "t172" / "matched_start" / "seed1_m128.npz"
    try:
        f169 = t169_start.read_fields(p169, info169["arrays_sha256"])
        f172 = t169_start.read_fields(p172, info172["arrays_sha256"])
    except (OSError, KeyError, ValueError) as e:
        raise Invalid(f"initial fields: {e}") from e
    try:
        delta, ok = t169_start.compare(f172, f169, FIELD_LIMIT), True
    except ValueError:
        delta, ok = t169_start.compare(f172, f169, math.inf), False
    return {"files": {"t169": "logs/t169_initial/seed1_m128.npz", "t172": "logs/t172/matched_start/seed1_m128.npz"},
            "sha256": {"t169": info169["arrays_sha256"], "t172": info172["arrays_sha256"]},
            "weights_sha256": info172["weights_sha256"], "relative_l2_t172_vs_t169": delta,
            "limit": FIELD_LIMIT, "passed": ok}


def check_saved_t172(root, meta, phase0):
    p = Path(root) / "findings" / "t172_phase_score.json"
    if not p.exists():
        raise Invalid("findings/t172_phase_score.json not found")
    saved = json.loads(p.read_text(encoding="utf-8"))
    if saved.get("series_sha256") != meta["series_sha256"]:
        raise Invalid("saved T-172 score is for a different series")
    out = {}
    for k, v in phase0.items():
        s = saved.get("phase_means", {}).get(k)
        if not isinstance(s, list) or not s or not isinstance(s[0], (int, float)):
            raise Invalid(f"saved T-172 phase zero {k} missing")
        if abs(s[0] - v) > CLOSE * max(abs(v), 1e-300):
            raise Invalid(f"saved T-172 phase zero {k} {s[0]!r} != {v!r}")
        out[k] = float(s[0])
    return out


def later_start(runs, dev):
    """Post hoc sensitivity only. Keep the end fixed, drop early times in lockstep."""
    min_t = max(d["t_peak"] for d in dev.values()) + t172.PEAK_GAP
    sample_at = np.arange(FIRST, LAST + 1, CADENCE)
    keep = sample_at[sample_at * DT >= min_t]
    if not len(keep):
        return None
    values = {}
    for name, run in runs.items():
        idx = np.searchsorted(run["steps"], keep)
        values[name] = {q: float(x[idx].mean()) for q, x in quantities(run["g"]).items()}
    return {"post_hoc": True, "n": len(keep), "first_step": int(keep[0]), "means": values,
            "ratios": {f"seed{s}": {q: _ratio(values[f"t169_s{s}_m256"][q], values[f"t169_s{s}_m128"][q])
                                    for q in PREDICTED} for s in (1, 2)}}


def analyse(root):
    root = Path(root)
    try:
        controls = t169.analyse(root)
        meta, steps, z = t172.load(root)
        s172 = t172.score(z, steps)
    except (t169.Invalid, t172.Invalid) as e:
        raise Invalid(str(e)) from e
    pairs = controls["pairs"]
    keys = {"t169_s1_m128": pairs["seed1"]["keys"]["128"], "t169_s1_m256": pairs["seed1"]["keys"]["256"],
            "t169_s2_m128": pairs["seed2"]["keys"]["128"], "t169_s2_m256": pairs["seed2"]["keys"]["256"]}
    runs = {n: read_t169(root, k) for n, k in keys.items()}
    runs["t172_s1_m128"] = read_t172(meta, steps, z)
    initial = check_initial(root, meta["matched_start"], pairs["seed1"]["matched_start"]["128"])

    per = {n: span_stats(r) for n, r in runs.items()}
    rep_series = per["t172_s1_m128"].pop("_series")
    for n in RUNS[:4]:
        per[n].pop("_series")
    phase0 = {k: float(s172["phase_means"][k][0]) for k in QUANTS}
    for k in QUANTS:
        x = rep_series[k]
        if abs(phase0[k] - per["t172_s1_m128"]["means"][k]) > CLOSE * float(np.max(np.abs(x))):
            raise Invalid(f"T-172 phase-zero {k} does not equal the 87-grid span mean")
    saved0 = check_saved_t172(root, meta, phase0)

    m = {n: per[n]["means"] for n in RUNS}
    ref, rep = m["t169_s1_m128"], m["t172_s1_m128"]
    zero = any(m[n][k] == 0 for n in ("t169_s1_m128", "t169_s2_m128", "t172_s1_m128") for k in PREDICTED)
    ratios = {}
    for name, (hi, lo) in {"seed1_original": ("t169_s1_m256", "t169_s1_m128"),
                           "seed2_original": ("t169_s2_m256", "t169_s2_m128"),
                           "seed1_with_repeat": ("t169_s1_m256", "t172_s1_m128")}.items():
        ratios[name] = {k: _ratio(m[hi][k], m[lo][k]) for k in ("D", "qe", "qi")}
        ratios[name]["qe_minus_ge_difference"] = float(m[hi]["qe_minus_ge"] - m[lo]["qe_minus_ge"])
    drift = {k: (float(rep[k] / ref[k] - 1) if ref[k] != 0 else None) for k in QUANTS}
    drift["qe_minus_ge_over_qe"] = float((rep["qe_minus_ge"] - ref["qe_minus_ge"]) / abs(ref["qe"])) \
        if ref["qe"] != 0 else None
    diff = {k: float(rep[k] - ref[k]) for k in QUANTS}

    rep_hit = not zero and all(abs(drift[k]) < REPEAT_LIMIT for k in PREDICTED)
    pair_hit = not zero and all(ratios[p][k] > PAIR_THRESHOLD for p in ("seed1_original", "seed2_original")
                                for k in PREDICTED)
    if not initial["passed"]:
        verdict, why = "INCONCLUSIVE", "initial fields differ beyond 1e-5"
    elif zero:
        verdict, why = "INCONCLUSIVE", "vanishing denominator"
    else:
        verdict, why = ("HIT" if rep_hit and pair_hit else "MISS"), None

    dev = {n: t172.development(r["steps"], r["g"]["t"], r["g"]["W"]) for n, r in runs.items()}
    return t172.finite({
        "test": "T-174", "what": __doc__.strip().splitlines()[0],
        "prediction": "repeat |T-172/T-169 - 1| < 10% for D and qe; both original pairs D and qe 256/128 > 1.20",
        "verdict": verdict, "inconclusive_reason": why,
        "components": {"repeat": {"verdict": "HIT" if rep_hit else "MISS", "limit": REPEAT_LIMIT,
                                  "values": {k: drift[k] for k in PREDICTED}},
                       "original_pairs": {"verdict": "HIT" if pair_hit else "MISS", "threshold": PAIR_THRESHOLD,
                                          "values": {p: {k: ratios[p][k] for k in PREDICTED}
                                                     for p in ("seed1_original", "seed2_original")}}},
        "keys": {**keys, "t172_s1_m128": "logs/t172 (series_sha256 " + meta["series_sha256"] + ")"},
        "span": {"steps": [FIRST, LAST], "t": [FIRST * DT, LAST * DT], "n_samples": N_SPAN, "stride": CADENCE},
        "schedule": {n: {"t_grid_dev": r["t_grid_dev"]} for n, r in runs.items()},
        "initial_fields": initial,
        "t172_phase_zero": {"recomputed": phase0, "saved": saved0},
        "early_W": early_w(runs["t172_s1_m128"], runs["t169_s1_m128"]),
        "development": dev, "all_at_least_peak_plus_30": later_start(runs, dev),
        "runs": per, "ratios_256_over_128": ratios, "repeat_drift_relative": drift,
        "repeat_difference": diff,
        "t169_post_window_ratios": {s: pairs[s]["comparison"]["post"]["ratio_256_over_128"] for s in ("seed1", "seed2")},
        "history_differences": {"t172_split_step": SPLIT, "t172_split_t": SPLIT * DT,
                                "note": "T-172 restarted from its own step-39,498 snapshot and then sampled every "
                                        "step; T-169 ran uninterrupted at the 87-step cadence. Only the 87-grid "
                                        "samples are compared."},
        "caveat": "one same-seed repeat; exposes scatter, cannot bound its distribution; GPU reductions can differ "
                  "between runs; no causal attribution"})


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    a = ap.parse_args(argv)
    try:
        out = analyse(a.root)
    except Invalid as e:
        print(f"T-174: not ready: {e}; nothing written", file=sys.stderr, flush=True)
        return 2
    dst = a.root / "findings" / "t174_repeat.json"
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(out, indent=1, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(dst)
    print("T-174", out["verdict"], {k: v["verdict"] for k, v in out["components"].items()},
          "drift", out["components"]["repeat"]["values"], flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
