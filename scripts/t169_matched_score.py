"""T-169: offline score of the two matched-start marker-count pairs (128 vs 256 per cell, T-167 starts, seeds 1, 2).

Offline, no runs.  Reads findings/t145_lhd_box.json (rows), findings/t157_saved_flux.json (common_window) and
logs/t145_series/<key>.npz.  Rows S2|d0.2|m128|fixed<s> and S2|d0.2|m256|fixed<s> (s = 1, 2) must each carry
row["matched_start"] = {recipe: "T-167", seed: s, ppc: 128 or 256, passed: True, ...} and switches equal to the
baseline S2|d0.2|m256 switches plus an explicit rng_seed s.  Controlled settings (d, tau, beta, sigma, nx, box_L,
dt_lh, k_cut_rho_e, kref_key, em on, grid_fp32 as baseline) must equal the baseline row; each run must be complete
with markers_per_species = ppc nx^2.

Per run (t164_seed_score.measure): peak, flags, the post-peak window [peak + 30, peak + 130] and the T-157 absolute
common window where covered; the paired reduced electron moment qe - ge (t157_saved_flux.stats) is added in each.
Per seed pair: 256/128 ratios of D, qe and the qi anchor in the post-peak window (absolute window too, descriptive,
if both runs cover it) and the signed difference qe - ge (256 minus 128).  No pooling across seeds or pairs; no
causal attribution.

Predeclared per seed: the D and qe ratios both exceed 1.20.  Summary: both pairs with both ratios > 1.20 ->
"persistent sensitivity"; both pairs with both ratios within 10% of 1 -> "small observed gap"; otherwise "mixed".

--seed1-only scores the seed 1 pair alone and writes findings/t169_seed1_score.json (interim, no summary).  The
default needs all four runs complete and writes findings/t169_matched_score.json.  Missing or invalid input: exit 2,
nothing written.

    pythonw scripts/launch.py --slot cpu --name "T-169 matched score" --expect-seconds 30 -- scripts/t169_matched_score.py
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

import t157_saved_flux as base
import t164_seed_score as authority

BASELINE = "S2|d0.2|m256"
PPCS = (128, 256)
SEEDS = (1, 2)
CONTROLS = ("d", "tau", "beta", "sigma", "nx", "box_L", "dt_lh", "k_cut_rho_e", "kref_key")
RATIO_KEYS = ("D", "qe", "qi")
PREDICTED = ("D", "qe")
THRESHOLD = 1.20
SMALL = 0.10
EPS = 1e-12


class Invalid(Exception):
    pass


def run_key(ppc, seed):
    return f"S2|d0.2|m{ppc}|fixed{seed}"


def _ctl_equal(a, b):
    if isinstance(a, float) or isinstance(b, float):
        try:
            return bool(np.isclose(float(a), float(b), rtol=1e-12, atol=0))
        except (TypeError, ValueError):
            return False
    return a == b


def validate(rows, ppc, seed):
    """Check one matched-start row against the baseline; returns its key."""
    key = run_key(ppc, seed)
    if BASELINE not in rows:
        raise Invalid("baseline row missing: " + BASELINE)
    if key not in rows:
        raise Invalid("row missing: " + key)
    a, b = rows[BASELINE], rows[key]
    for name in CONTROLS:
        if name not in a or name not in b:
            raise Invalid(f"{key}: control {name} not recorded")
        if not _ctl_equal(a[name], b[name]):
            raise Invalid(f"{key}: changed control {name} ({b[name]} vs baseline {a[name]})")
    if b.get("complete") is not True:
        raise Invalid(f"{key}: run not complete")
    if b.get("counts") is not True:
        raise Invalid(f"{key}: failed weight criterion")
    if b.get("ppc") != ppc:
        raise Invalid(f"{key}: ppc {b.get('ppc')}, expected {ppc}")
    nx = b["nx"]
    if b.get("markers_per_species") != ppc * nx * nx:
        raise Invalid(f"{key}: markers_per_species {b.get('markers_per_species')} != {ppc}*{nx}^2")
    sw_a, sw_b = a.get("switches"), b.get("switches")
    if not isinstance(sw_a, dict) or not isinstance(sw_b, dict):
        raise Invalid(f"{key}: switches not recorded")
    if "rng_seed" not in sw_b or sw_b["rng_seed"] != seed:
        raise Invalid(f"{key}: explicit rng_seed {seed} missing")
    base_sw = {k: v for k, v in sw_a.items() if k != "rng_seed"}
    if sw_b != {**base_sw, "rng_seed": seed}:
        raise Invalid(f"{key}: switches differ from baseline plus rng_seed")
    if sw_b.get("em") is not True:
        raise Invalid(f"{key}: em not on")
    if sw_b.get("grid_fp32", False) != sw_a.get("grid_fp32", False):
        raise Invalid(f"{key}: grid precision differs from baseline")
    ms = b.get("matched_start")
    if not isinstance(ms, dict):
        raise Invalid(f"{key}: matched_start metadata missing")
    for name, want in (("recipe", "T-167"), ("seed", seed), ("ppc", ppc), ("passed", True)):
        if ms.get(name) != want:
            raise Invalid(f"{key}: matched_start {name} = {ms.get(name)!r}, expected {want!r}")
    if not str(ms.get("device")).startswith("cuda"):
        raise Invalid(f"{key}: GPU start not recorded")
    for field, limit in (("cpu_relative", 1e-5), ("paired_relative", .01)):
        if field == "paired_relative" and ppc == 128:
            continue
        values = ms.get(field)
        if (not isinstance(values, dict) or set(values) != {"phi", "db", "e"}
                or not all(isinstance(v, (int, float)) and 0 <= v < limit for v in values.values())):
            raise Invalid(f"{key}: invalid initial check {field}")
    for name in ("t_peak", "sat_window", "flags"):
        if name not in b:
            raise Invalid(f"{key}: {name} not recorded")
    return key


def validate_pair(rows, seed):
    keys = [validate(rows, p, seed) for p in PPCS]
    lo, hi = (rows[k]["matched_start"] for k in keys)
    if lo["recipe"] != hi["recipe"] or lo["seed"] != hi["seed"]:
        raise Invalid(f"seed {seed}: matched_start metadata not paired")
    return keys


def measure(root, row, key, absolute):
    """t164_seed_score.measure plus the paired qe - ge in each covered window."""
    path = root / "logs" / "t145_series" / (base.safe_name(key) + ".npz")
    if not path.exists():
        raise Invalid(f"{key}: series {path.name} not found")
    try:
        out = authority.measure(root, row, key, absolute)
        with np.load(path) as z:
            for name in ("post", "absolute"):
                if out[name] is not None:
                    a, b = out[name]["window"]
                    s = base.stats(z, row["ppc"], a, b)
                    out[name]["qe_minus_ge"] = s["qe_minus_ge"]
                    out[name]["qe_minus_ge_err"] = s["qe_minus_ge_err"]
    except (ValueError, KeyError, base.Missing) as e:
        raise Invalid(f"{key}: {e}") from e
    return out


def _ratio(hi, lo):
    if lo == 0 or not np.isfinite(lo) or not np.isfinite(hi):
        return None
    return float(hi / lo)


def compare(lo, hi):
    out = {}
    for name in ("post", "absolute"):
        if lo[name] is None or hi[name] is None:
            out[name] = None
            continue
        out[name] = {"ratio_256_over_128": {k: _ratio(hi[name][k], lo[name][k]) for k in RATIO_KEYS},
                     "qe_minus_ge_256_minus_128": float(hi[name]["qe_minus_ge"] - lo[name]["qe_minus_ge"])}
    if out["post"] is None or any(out["post"]["ratio_256_over_128"][k] is None for k in RATIO_KEYS):
        raise Invalid("post-peak ratio undefined")
    return out


def pair_prediction(ratios):
    vals = {k: ratios[k] for k in PREDICTED}
    hit = all(v > THRESHOLD + EPS for v in vals.values())
    return {"text": "D and qe 256/128 ratios both > 1.20", "values": vals, "verdict": "HIT" if hit else "MISS"}


def small_gap(ratios):
    return all(abs(ratios[k] - 1.0) <= SMALL + EPS for k in PREDICTED)


def summarise(pairs):
    rs = [p["comparison"]["post"]["ratio_256_over_128"] for p in pairs.values()]
    if len(rs) != len(SEEDS):
        raise Invalid("summary needs both pairs")
    if all(pair_prediction(r)["verdict"] == "HIT" for r in rs):
        return "persistent sensitivity"
    if all(small_gap(r) for r in rs):
        return "small observed gap"
    return "mixed"


def analyse(root, seed1_only=False):
    root = Path(root)

    def read(stem):
        p = root / "findings" / (stem + ".json")
        if not p.exists():
            raise Invalid(f"{p.name} not found")
        return json.loads(p.read_text(encoding="utf-8"))

    rows = read("t145_lhd_box").get("rows", {})
    window = read("t157_saved_flux").get("common_window")
    if not isinstance(window, list) or len(window) != 2:
        raise Invalid("t157 common_window missing")
    seeds = SEEDS[:1] if seed1_only else SEEDS
    keyed = {s: validate_pair(rows, s) for s in seeds}
    pairs = {}
    for s, (k_lo, k_hi) in keyed.items():
        lo = measure(root, rows[k_lo], k_lo, window)
        hi = measure(root, rows[k_hi], k_hi, window)
        cmp_ = compare(lo, hi)
        pairs[f"seed{s}"] = {"keys": {"128": k_lo, "256": k_hi},
                             "matched_start": {"128": rows[k_lo]["matched_start"],
                                               "256": rows[k_hi]["matched_start"]},
                             "m128": lo, "m256": hi, "comparison": cmp_,
                             "prediction": pair_prediction(cmp_["post"]["ratio_256_over_128"]),
                             "within_10pct_of_1": small_gap(cmp_["post"]["ratio_256_over_128"])}
    out = {"test": "T-169", "what": __doc__.strip().splitlines()[0], "absolute_window": window,
           "interim_seed1_only": bool(seed1_only), "pairs": pairs,
           "caveat": "two paired draws, not pooled; descriptive comparison only, no causal attribution"}
    out["summary"] = None if seed1_only else summarise(pairs)
    return base.finite(out)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    ap.add_argument("--seed1-only", action="store_true", help="interim: score the seed 1 pair only")
    a = ap.parse_args(argv)
    try:
        out = analyse(a.root, seed1_only=a.seed1_only)
    except Invalid as e:
        print(f"T-169: not ready: {e}; nothing written", file=sys.stderr, flush=True)
        return 2
    name = "t169_seed1_score.json" if a.seed1_only else "t169_matched_score.json"
    dst = a.root / "findings" / name
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(out, indent=1, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(dst)
    for s, p in out["pairs"].items():
        print(s, p["comparison"]["post"]["ratio_256_over_128"], p["prediction"]["verdict"], flush=True)
    print("summary:", out["summary"], flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
