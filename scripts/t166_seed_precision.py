"""T-166: precision available from three independent 256-marker starts (offline, no runs).

Authority for settings, flags and the peak + 30-130 windows: t164_seed_score.score(root, third=True).  Per draw the
saved series logs/t145_series/<key>.npz is re-read inside that window and D = <(gi + ge)/2>/0.2, qe, the qi anchor
and the paired qe - ge (formed sample by sample, tau = 1) are estimated.  Primary estimate: 8 blocks, trailing
remainder omitted (T-154 convention); it must reproduce the authority's D, qe, qi and their errors.  Reported per
draw: value, block SE, samples used, omitted count, untrimmed (full-window) mean and its shift, SE for 4/8/16 blocks.

Across draws only the three primary run means are replicates; blocks and samples are never pooled as replicates and
the within-run variance is not added to the observed scatter.  Reported: mean, range, sample SD, SE, nominal Student
t(df = 2) 95% interval, the mathematical minimum half-width given the first two draws t*|a - b|/(2 sqrt 3), and the
leave-one-out means.  Nominal coverage assumes independent Gaussian run means; the third draw was triggered by the
first two, so the interval is a sensitivity calculation.  The T-165 decision is not touched here.

Preregistered (records/LAB_RECORD.md, T-166): P166-1 the minimum half-width exceeds 13% of seed 1 for D and qe;
P166-2 keeping the block remainder shifts D and qe by < 1% in every draw; P166-3 the reduced electron mean qe - ge
is positive in all three draws.  Writes findings/t166_seed_precision.json only on success, otherwise exit 2.

    pythonw scripts/launch.py --slot cpu --name "T-166 seed precision" --expect-seconds 30 -- scripts/t166_seed_precision.py
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

import t157_saved_flux as base
import t164_seed_score as authority

D_DRIFT = 0.2
PRIMARY_BLOCKS = 8
BLOCK_SET = (4, 8, 16)
MIN_SAMPLES = 2 * max(BLOCK_SET)
QUANTITIES = ("D", "qe", "qi", "qe_minus_ge")
AUTHORITY_CHECK = ("D", "qe", "qi")
SEEDS = ("seed1", "seed2", "seed3")
FIELDS = ("t", "gi", "ge", "qi", "qe")
RTOL = 1e-10
# For df=2, F(x) = (1 + x / sqrt(x² + 2)) / 2.  F(x)=0.975 gives x²=722/39.
T95_DF2 = math.sqrt(722 / 39)
FLOOR_LIMIT = 0.13
REMAINDER_LIMIT = 0.01


class Invalid(Exception):
    pass


def block_estimate(x, n_blocks):
    """Mean and SE of n_blocks equal contiguous blocks; the trailing len(x) % n_blocks samples are omitted."""
    x = np.asarray(x, dtype=float)
    if x.ndim != 1:
        raise Invalid("series is not one-dimensional")
    if not np.all(np.isfinite(x)):
        raise Invalid("non-finite samples")
    n = len(x)
    if n < 2 * n_blocks:
        raise Invalid(f"{n} samples, need {2 * n_blocks} for {n_blocks} blocks")
    m = n // n_blocks
    b = x[: m * n_blocks].reshape(n_blocks, m).mean(axis=1)
    return {"mean": float(b.mean()), "se": float(b.std(ddof=1) / math.sqrt(n_blocks)), "n_blocks": n_blocks,
            "samples_used": m * n_blocks, "omitted": n - m * n_blocks}


def load_window(path, window):
    """Window-selected gi, ge, qi, qe from a saved series, same selection as t157_saved_flux.stats."""
    path = Path(path)
    if not path.exists():
        raise Invalid(f"{path} not found")
    with np.load(path) as z:
        missing = [k for k in FIELDS if k not in z.files]
        if missing:
            raise Invalid(f"{path.name}: missing {missing}")
        arr = {k: np.asarray(z[k], dtype=float) for k in FIELDS}
    t = arr["t"]
    if t.ndim != 1 or any(arr[k].shape != t.shape for k in FIELDS):
        raise Invalid(f"{path.name}: bad shapes {[arr[k].shape for k in FIELDS]}")
    if len(t) < 2 or not np.all(np.isfinite(t)) or not np.all(np.diff(t) > 0):
        raise Invalid(f"{path.name}: invalid chronology")
    t0, t1 = (float(v) for v in window)
    sel = (t >= t0) & (t <= t1)
    n = int(np.count_nonzero(sel))
    if n < MIN_SAMPLES:
        raise Invalid(f"{path.name}: {n} samples in [{t0}, {t1}], need {MIN_SAMPLES}")
    out = {k: arr[k][sel] for k in FIELDS if k != "t"}
    for k, v in out.items():
        if not np.all(np.isfinite(v)):
            raise Invalid(f"{path.name}: non-finite {k} in window")
    return out


def series_quantities(s):
    return {"D": 0.5 * (s["gi"] + s["ge"]) / D_DRIFT, "qe": s["qe"], "qi": s["qi"],
            "qe_minus_ge": s["qe"] - s["ge"]}


def per_draw(series):
    out = {}
    for name, x in series_quantities(series).items():
        p = block_estimate(x, PRIMARY_BLOCKS)
        full = float(np.mean(x))
        out[name] = {"value": p["mean"], "se": p["se"], "n_samples": len(x), "samples_used": p["samples_used"],
                     "omitted": p["omitted"], "untrimmed_mean": full, "untrimmed_delta": full - p["mean"],
                     "untrimmed_rel_delta": (full / p["mean"] - 1.0) if p["mean"] != 0 else None,
                     "se_by_blocks": {str(k): block_estimate(x, k)["se"] for k in BLOCK_SET}}
    return out


def check_authority(draw, post, label):
    for k in AUTHORITY_CHECK:
        for mine, theirs in ((draw[k]["value"], post[k]), (draw[k]["se"], post[k + "_err"])):
            if theirs is None or not np.isclose(mine, theirs, rtol=RTOL, atol=0):
                raise Invalid(f"{label}: {k} disagrees with t164_seed_score ({mine} vs {theirs})")


def across(values, seed1):
    """Across-run summary of three run means; seed1 is the magnitude reference."""
    v = np.asarray(values, dtype=float)
    if v.shape != (3,) or not np.all(np.isfinite(v)):
        raise Invalid(f"need three finite run means, got {values}")
    ref = abs(float(seed1))
    if not math.isfinite(ref):
        raise Invalid("non-finite seed 1 reference")
    mean = float(v.mean())
    sd = float(v.std(ddof=1))
    se = sd / math.sqrt(3)
    half = T95_DF2 * se
    floor = T95_DF2 * abs(v[0] - v[1]) / (2 * math.sqrt(3))
    if half < floor * (1 - 1e-12) - 1e-300:
        raise Invalid("half-width below its algebraic floor")
    return {"values": v.tolist(), "mean": mean, "range": float(np.ptp(v)), "sample_sd": sd, "se": se,
            "t_df2_975": T95_DF2, "halfwidth_95": half, "interval_95": [mean - half, mean + half],
            "min_halfwidth_first_two": floor, "range_over_seed1": float(np.ptp(v)) / ref if ref else None,
            "halfwidth_over_seed1": half / ref if ref else None,
            "min_halfwidth_over_seed1": floor / ref if ref else None,
            "leave_one_out_means": {f"without_{s}": float(np.delete(v, i).mean()) for i, s in enumerate(SEEDS)}}


def within_summary(draws, name):
    se = np.array([draws[s][name]["se"] for s in SEEDS])
    return {"se_per_draw": se.tolist(), "rms_within_se": float(np.sqrt(np.mean(se ** 2)))}


def verdict(ok):
    return "HIT" if ok else "MISS"


def score(summary, draws):
    p1 = {k: summary[k]["min_halfwidth_over_seed1"] for k in ("D", "qe")}
    p2 = {k: [draws[s][k]["untrimmed_rel_delta"] for s in SEEDS] for k in ("D", "qe")}
    p3 = [draws[s]["qe_minus_ge"]["value"] for s in SEEDS]
    return {"P166-1": {"text": "nominal 95% half-width floor exceeds 13% of seed 1 for D and qe",
                       "values": p1, "verdict": verdict(all(v is not None and v > FLOOR_LIMIT for v in p1.values()))},
            "P166-2": {"text": "keeping the block remainder shifts D and qe by < 1% in every draw",
                       "values": p2, "verdict": verdict(all(r is not None and abs(r) < REMAINDER_LIMIT
                                                            for rs in p2.values() for r in rs))},
            "P166-3": {"text": "reduced electron mean qe - ge positive in all three draws",
                       "values": p3, "verdict": verdict(all(v > 0 for v in p3))}}


def analyse(root):
    root = Path(root)
    try:
        auth = authority.score(root, third=True)
    except (ValueError, KeyError, IndexError, ZeroDivisionError, OSError, base.Missing) as e:
        raise Invalid(f"t164_seed_score authority: {e}") from e
    keys = dict(zip(SEEDS, (authority.KEY, authority.KEY + "|seed2", authority.KEY + "|seed3")))
    draws, meta = {}, {}
    for s in SEEDS:
        post = auth[s]["post"]
        path = root / "logs" / "t145_series" / (base.safe_name(keys[s]) + ".npz")
        draws[s] = per_draw(load_window(path, post["window"]))
        check_authority(draws[s], post, s)
        meta[s] = {"key": keys[s], "peak": auth[s]["peak"], "flags": auth[s]["flags"], "window": post["window"]}
    summary = {k: across([draws[s][k]["value"] for s in SEEDS], draws["seed1"][k]["value"]) for k in QUANTITIES}
    untrimmed = {k: across([draws[s][k]["untrimmed_mean"] for s in SEEDS], draws["seed1"][k]["untrimmed_mean"])
                 for k in QUANTITIES}
    return base.finite({
        "test": "T-166", "what": __doc__.strip().splitlines()[0], "authority": "t164_seed_score.score(root, third=True)",
        "primary_blocks": PRIMARY_BLOCKS, "block_sensitivity": list(BLOCK_SET),
        "caveat": "nominal t(df=2) coverage assumes independent Gaussian run means; seed 3 was triggered by seeds 1-2; "
                  "blocks are not replicates; within-run SE is reported beside, never added to, the across-run scatter",
        "draws": {s: {**meta[s], "quantities": draws[s]} for s in SEEDS},
        "across_primary": summary, "within_run": {k: within_summary(draws, k) for k in QUANTITIES},
        "across_untrimmed": untrimmed, "predictions": score(summary, draws)})


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    a = ap.parse_args(argv)
    try:
        out = analyse(a.root)
    except Invalid as e:
        print(f"T-166: not ready: {e}; nothing written", file=sys.stderr, flush=True)
        return 2
    dst = a.root / "findings" / "t166_seed_precision.json"
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(out, indent=1, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(dst)
    for k, v in out["across_primary"].items():
        print(k, " | ".join(f"{q} {v[q]}" for q in ("mean", "sample_sd", "halfwidth_over_seed1",
                                                     "min_halfwidth_over_seed1")), flush=True)
    for k, v in out["predictions"].items():
        print(k, v["verdict"], flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
