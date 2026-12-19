"""T-170: clock and reduced-energy sensitivity of the T-169 matched-start pairs (offline, no runs).

Authority: t169_matched_score.analyse(root, seed1_only=...) validates rows, settings, flags and series and gives
each run's peak, post-peak window [peak + 30, peak + 130] and blocked means.  This script reads the same saved series
(logs/t145_series/<key>.npz) and, per seed pair (never pooled), compares
  (a) blocked:  the T-169 8-block means on each run's own post window (ge from t157_saved_flux.stats there),
  (b) own:      exact piecewise-linear trapezoid mean over each run's own post window, endpoints interpolated,
  (c) common:   the same integral over the intersection of the two post windows on the absolute clock,
                with its duration and the means of each third (descriptive; no extrapolation).
Quantities from the same timestamps: D = (gi + ge)/0.4, qe, the qi anchor, ge and the paired qe - ge (tau = 1).
Per comparison: 256/128 ratios of D, qe (qi descriptive); signed 256 minus 128 differences dD, dQe, dGe, d(Qe-Ge)
and the closure dQe - dGe - d(Qe-Ge); shifts of the D and qe ratios from (a) to (b) and from (b) to (c).

Score (as specified in records/LAB_RECORD.md T-170, per available pair): on the common clock dD, dQe and d(Qe-Ge) all
> 0, and |ratio_common - ratio_own| <= 0.10 for both D and qe.  T-169 gates are not redefined here.
Integration rejects time reversals, coverage gaps (a sample interval inside the window wider than GAP_FACTOR times
the median series spacing), windows outside the series and nonfinite samples: exit 2, nothing written.

--seed1-only writes findings/t170_seed1_clock.json; the default needs both pairs and writes
findings/t170_common_clock.json.

    pythonw scripts/launch.py --slot cpu --name "T-170 common clock" --expect-seconds 30 -- scripts/t170_common_clock.py
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

import t157_saved_flux as base
import t169_matched_score as t169

Invalid = t169.Invalid
QUANTS = ("D", "qe", "qi", "ge", "qe_minus_ge")
RATIOS = ("D", "qe", "qi")
DIFFS = ("D", "qe", "ge", "qe_minus_ge")
SHIFT_LIMIT = 0.10
# The solver saves at a fixed step stride, with a possible shorter final step.
# One lost interior sample doubles the interval.
GAP_FACTOR = 1.5
TOL = 1e-8
EPS = 1e-12


def series(z):
    """Per-sample quantities on the saved clock; rejects reversals and nonfinite times."""
    t = np.asarray(z["t"], dtype=float)
    if t.ndim != 1 or len(t) < 2 or not np.all(np.isfinite(t)):
        raise Invalid("nonfinite or short time axis")
    if not np.all(np.diff(t) > 0):
        raise Invalid("time reversal or repeated time in series")
    g = {k: np.asarray(z[k], dtype=float) for k in ("gi", "ge", "qi", "qe")}
    if any(v.shape != t.shape for v in g.values()):
        raise Invalid("series length mismatch")
    if base.D_DRIFT != 0.2:
        raise Invalid("D normalisation is not (gi + ge)/0.4")
    y = {"D": 0.5 * (g["gi"] + g["ge"]) / base.D_DRIFT, "qe": g["qe"], "qi": g["qi"], "ge": g["ge"],
         "qe_minus_ge": g["qe"] - g["ge"]}
    return t, y


def trap_mean(t, y, a, b, *, gap_factor=GAP_FACTOR):
    """Exact mean of the piecewise-linear interpolant of y(t) over [a, b]."""
    if not b > a:
        raise Invalid(f"empty window [{a}, {b}]")
    if a < t[0] - TOL or b > t[-1] + TOL:
        raise Invalid(f"window [{a}, {b}] outside series [{t[0]}, {t[-1]}]")
    a, b = max(a, t[0]), min(b, t[-1])
    i0 = max(int(np.searchsorted(t, a, side="right")) - 1, 0)
    i1 = min(int(np.searchsorted(t, b, side="left")), len(t) - 1)
    seg = slice(i0, i1 + 1)
    if np.max(np.diff(t[seg])) > gap_factor * float(np.median(np.diff(t))) * (1 + EPS):
        raise Invalid(f"coverage gap inside [{a}, {b}]")
    inner = (t > a) & (t < b)
    knots = np.concatenate(([a], t[inner], [b]))
    out = {}
    for k, v in y.items():
        if not np.all(np.isfinite(v[seg])):
            raise Invalid(f"nonfinite {k} inside [{a}, {b}]")
        vals = np.concatenate(([np.interp(a, t, v)], v[inner], [np.interp(b, t, v)]))
        out[k] = float(np.sum(0.5 * (vals[1:] + vals[:-1]) * np.diff(knots)) / (b - a))
    return out


def _ratio(hi, lo):
    return float(hi / lo) if lo != 0 and np.isfinite(lo) and np.isfinite(hi) else None


def compare(lo, hi):
    d = {k: float(hi[k] - lo[k]) for k in DIFFS}
    return {"ratio_256_over_128": {k: _ratio(hi[k], lo[k]) for k in RATIOS},
            "diff_256_minus_128": d,
            "closure_dqe_minus_dge_minus_dreduced": d["qe"] - d["ge"] - d["qe_minus_ge"]}


def shifts(c0, c1):
    r0, r1 = c0["ratio_256_over_128"], c1["ratio_256_over_128"]
    if any(r0[k] is None or r1[k] is None for k in ("D", "qe")):
        raise Invalid("ratio undefined")
    return {k: r1[k] - r0[k] for k in ("D", "qe")}


def blocked(z, ppc, run):
    """T-169 blocked means plus ge from the same base.stats call; cross-checked against the authority."""
    p = run["post"]
    s = base.stats(z, ppc, *p["window"])
    for k in QUANTS:
        if not np.isfinite(s[k]):
            raise Invalid(f"nonfinite blocked {k}")
    for k in ("D", "qe", "qi", "qe_minus_ge"):
        if p.get(k) is None or not np.isclose(s[k], p[k], rtol=1e-12, atol=0):
            raise Invalid(f"blocked {k} disagrees with T-169")
    return {k: float(s[k]) for k in QUANTS}


def score(common_cmp, own_to_common):
    d = common_cmp["diff_256_minus_128"]
    positive = {k: d[k] > 0 for k in ("D", "qe", "qe_minus_ge")}
    stable = {k: abs(v) <= SHIFT_LIMIT + EPS for k, v in own_to_common.items()}
    hit = all(positive.values()) and all(stable.values())
    return {"text": "common clock dD, dQe, d(Qe-Ge) > 0 and |D, qe ratio shift own->common| <= 0.10",
            "positive": positive, "ratio_shift_within_0.10": stable, "verdict": "HIT" if hit else "MISS"}


def pair(root, rows, p):
    runs, windows, data = {}, {}, {}
    for m in ("128", "256"):
        key, run = p["keys"][m], p["m" + m]
        path = root / "logs" / "t145_series" / (base.safe_name(key) + ".npz")
        try:
            with np.load(path) as z:
                t, y = series(z)
                bl = blocked(z, rows[key]["ppc"], run)
        except (OSError, base.Missing, KeyError, ValueError) as e:
            raise Invalid(f"{key}: {e}") from e
        windows[m] = [float(w) for w in run["post"]["window"]]
        data[m] = (t, y)
        runs[m] = {"key": key, "peak": run["peak"], "own_window": windows[m], "blocked": bl,
                   "median_dt": float(np.median(np.diff(t))), "max_dt": float(np.max(np.diff(t))),
                   "own": trap_mean(t, y, *windows[m])}
    a = max(windows["128"][0], windows["256"][0])
    b = min(windows["128"][1], windows["256"][1])
    if not b > a:
        raise Invalid("post windows do not overlap")
    edges = np.linspace(a, b, 4)
    for m in ("128", "256"):
        t, y = data[m]
        runs[m]["common"] = trap_mean(t, y, a, b)
        runs[m]["common_thirds"] = [trap_mean(t, y, float(edges[i]), float(edges[i + 1])) for i in range(3)]
    cmp_ = {name: compare(runs["128"][name], runs["256"][name]) for name in ("blocked", "own", "common")}
    cmp_["common_thirds"] = [compare(runs["128"]["common_thirds"][i], runs["256"]["common_thirds"][i])
                             for i in range(3)]
    shift = {"blocked_to_own": shifts(cmp_["blocked"], cmp_["own"]),
             "own_to_common": shifts(cmp_["own"], cmp_["common"])}
    return {"common_window": [a, b], "common_duration": b - a,
            "common_thirds_edges": [float(e) for e in edges], "peak_offset_256_minus_128":
            runs["256"]["peak"] - runs["128"]["peak"], "m128": runs["128"], "m256": runs["256"],
            "comparison": cmp_, "ratio_shift": shift, "prediction": score(cmp_["common"], shift["own_to_common"])}


def analyse(root, seed1_only=False):
    root = Path(root)
    auth = t169.analyse(root, seed1_only=seed1_only)
    rows = json.loads((root / "findings" / "t145_lhd_box.json").read_text(encoding="utf-8"))["rows"]
    pairs = {s: pair(root, rows, p) for s, p in auth["pairs"].items()}
    want = 1 if seed1_only else len(t169.SEEDS)
    if len(pairs) != want:
        raise Invalid(f"expected {want} pair(s), got {len(pairs)}")
    verdicts = [p["prediction"]["verdict"] for p in pairs.values()]
    out = {"test": "T-170", "what": __doc__.strip().splitlines()[0], "interim_seed1_only": bool(seed1_only),
           "t169_authority": {s: {"keys": p["keys"], "flags": {m: p["m" + m]["flags"] for m in ("128", "256")},
                                  "t169_prediction": p["prediction"]["verdict"]} for s, p in auth["pairs"].items()},
           "pairs": pairs, "gap_factor": GAP_FACTOR,
           "verdict": "HIT" if all(v == "HIT" for v in verdicts) else "MISS",
           "caveat": "per-pair, not pooled; specified after seed 1 blocked means were known; T-169 rule unchanged"}
    return base.finite(out)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    ap.add_argument("--seed1-only", action="store_true", help="interim: the seed 1 pair only")
    a = ap.parse_args(argv)
    try:
        out = analyse(a.root, seed1_only=a.seed1_only)
    except Invalid as e:
        print(f"T-170: not ready: {e}; nothing written", file=sys.stderr, flush=True)
        return 2
    dst = a.root / "findings" / ("t170_seed1_clock.json" if a.seed1_only else "t170_common_clock.json")
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(out, indent=1, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(dst)
    for s, p in out["pairs"].items():
        c = p["comparison"]["common"]
        print(s, p["common_window"], c["ratio_256_over_128"], c["diff_256_minus_128"],
              p["ratio_shift"]["own_to_common"], p["prediction"]["verdict"], flush=True)
    print("verdict:", out["verdict"], flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
