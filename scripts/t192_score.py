"""T-192: offline score of the 512/512 electron-count screen against 512/256 of the same seed (numpy only, no runs).

For each seed separately H = 512/512 (logs/t191/seed<s>_i512_e512) is compared with L = 512/256
(logs/t191/seed<s>_i512_e256).  Both come from scripts/t191_counts.py, so both run.json files say test T-191.  No pooling.

Checks (any failure: exit 2, nothing written).
  T-191: findings/t191_score.json must be the saved final score (test T-191, both seeds, not seed-1-only).  L is
     loaded with every T-191 gate (t191_score.load_run) and must match that file: series and diagnostics hashes,
     matched start, primary means and development-clock means of N (relative 1e-12), development peak.
  H: every T-191 gate with 512 electrons per cell (test, combo, complete, dt, steps, cadence, samples, seed, config
     against T-172 and config_check keys, cuda devices, wall time, matched start, field limits, field archive,
     state.json, series and diagnostics hashes, shapes, band and anchor sums).  Its electrons must equal the T-190
     seed<s>|m512 electron fingerprint (rings included); ions and ion weights equal T-190 seed<s>|m512.
  L vs H: configs identical except n_ele; same seed, ions and ion weights; different electron fingerprints; no two
     distinct runs (L, H, both seeds) share a series or diagnostics hash.

Primary: steps 488 x 87 .. 767 x 87 (280 samples), rectangular means.  Secondary: each run's own development peak
+ [30, 130], first 8 x floor(n/8) samples, mean of 8 block means.  On both: D = (gi + ge)/0.4, qe, qi, ge and
qe - ge with electric and magnetic parts; L, H, H - L and H/L.  Also development flags, wall cost, particle, anchor
and storage moments (window ends and means, record ends) and window means of the six signed |m_y| band spectra,
with H - L.  Work and source are point samples and are not integrated here.

Forecasts per draw, fixed clock only, strict, scored separately: D_ratio_gt_1 (H/L > 1 for D) and qe_ratio_gt_110
(H/L > 1.10 for qe).  A non-positive L mean makes that forecast INCONCLUSIVE.  Screening data: no pooling, no
intervals, no qualification of either count.

--seed1-only: seed 1 only, findings/t192_seed1.json.  Default: both seeds, findings/t192_score.json.  Atomic.

    pythonw scripts/launch.py --slot cpu --name "T-192 score" --expect-seconds 60 -- scripts/t192_score.py
"""

from __future__ import annotations

import argparse
import itertools
import json
import sys
from pathlib import Path

import numpy as np

import t191_score as t191

sc, comp = t191.sc, t191.comp
Invalid = t191.Invalid
TEST = "T-192"
LOW, HIGH = 256, 512
SEEDS = t191.SEEDS
FORECASTS = t191.FORECASTS


# ------------------------------------------------------------------------------------------------- inputs

def saved_t191(root):
    p = root / "findings" / "t191_score.json"
    obj = sc.read_json(p, "T-191 score")
    if (obj.get("test") != "T-191" or obj.get("seed1_only") is not False or not isinstance(obj.get("seeds"), dict)
            or set(obj["seeds"]) != {f"seed{s}" for s in SEEDS}):
        raise Invalid("findings/t191_score.json is not the saved final T-191 score")
    return obj, sc.sha_bytes(p.read_bytes())


def high_reference(ref, seed):
    """The T-191 reference with the electron donor replaced by T-190 seed<s>|m512 (a copy; nothing global changes)."""
    t191.hex64(ref["donor"], ("electrons_sha256",), f"T-190 seed{seed}|m512")
    return dict(ref, electrons=ref["donor"]["electrons_sha256"],
                electron_source=f"findings/t190_donors.json settings seed{seed}|m512")


def run_config(root, run):
    meta = sc.read_json(root / "logs" / "t191" / run["combo"] / "run.json", run["combo"])
    if meta.get("series_sha256") != run["series_sha256"] or not isinstance(meta.get("config"), dict):
        raise Invalid(f"{run['combo']}: run.json changed while reading")
    return meta["config"]


def check_pair(root, seed, low, high):
    cl, ch = run_config(root, low), run_config(root, high)
    diff = sorted(k for k in set(cl) | set(ch) if k not in cl or k not in ch
                  or type(cl[k]) is not type(ch[k]) or cl[k] != ch[k])
    if diff != ["n_ele"]:
        raise Invalid(f"seed {seed}: L and H configs differ in {diff}, expected only n_ele")
    ml, mh = low["matched_start"], high["matched_start"]
    for k in ("seed", "ion_ppc", "ions_sha256", "weights_sha256"):
        if ml.get(k) != mh.get(k):
            raise Invalid(f"seed {seed}: L and H matched_start {k} differ")
    if ml["electrons_sha256"] == mh["electrons_sha256"]:
        raise Invalid(f"seed {seed}: L and H share an electron fingerprint")
    if low["config_check"] != high["config_check"]:
        raise Invalid(f"seed {seed}: L and H config_check differ")
    return diff


def recheck_low(seed, low, means, posts, dev, saved):
    """L against the saved T-191 N record: hashes, start, primary and development-clock means, peak."""
    s = saved["seeds"][f"seed{seed}"]
    try:
        for k in ("series_sha256", "diagnostics_sha256", "matched_start"):
            if s["run"][k] != low[k]:
                raise Invalid(f"L seed {seed}: {k} differs from findings/t191_score.json")
        for q, parts in means.items():
            for c, v in parts.items():
                if not comp.close(v, s["primary"]["comparison"][q][c]["N"]):
                    raise Invalid(f"L seed {seed}: primary {q} {c} {v!r} differs from T-191")
        sec = s["secondary"]
        if not comp.close(dev["t_peak"], sec["development"]["N"]["t_peak"]):
            raise Invalid(f"L seed {seed}: development peak differs from T-191")
        if (posts is None) != (sec["comparison"] is None):
            raise Invalid(f"L seed {seed}: development-clock coverage differs from T-191")
        if posts is not None:
            for q, parts in posts.items():
                for c, v in parts.items():
                    if not comp.close(v, sec["comparison"][q][c]["N"]):
                        raise Invalid(f"L seed {seed}: development {q} {c} {v!r} differs from T-191")
    except (KeyError, TypeError, AttributeError) as e:
        raise Invalid(f"findings/t191_score.json seed {seed} incomplete: {e}") from e
    return {"hashes": True, "matched_start": True, "primary_means": True, "development_peak": True,
            "development_means": posts is not None}


# ------------------------------------------------------------------------------------------------ scoring

def compare(ml, mh):
    return {q: {c: {"L": ml[q][c], "H": mh[q][c], "H_minus_L": mh[q][c] - ml[q][c],
                    "H_over_L": mh[q][c] / ml[q][c] if ml[q][c] != 0 else None} for c in ml[q]} for q in ml}


def forecasts(fixed):
    out = {}
    for name, q, lim in FORECASTS:
        lo, hi = fixed[q]["total"]["L"], fixed[q]["total"]["H"]
        r = {"text": f"H/L > {lim:g} for {q} on the fixed clock", "L": lo, "H": hi,
             "ratio": hi / lo if lo > 0 else None}
        r["verdict"] = "INCONCLUSIVE" if lo <= 0 else ("HIT" if hi / lo > lim else "MISS")
        out[name] = r
    return out


def diagnostics(z, idx):
    d = {lab: t191.diag_summary(z[lab], idx[lab]) for lab in ("L", "H")}
    d["H_minus_L"] = {k: {s: d["H"][k][s] - d["L"][k][s] for s in ("first", "last", "mean")} for k in t191.REPORTED}
    d["H_minus_L"]["bands_mean"] = {k: [h - lo for h, lo in zip(d["H"]["bands_mean"][k], d["L"]["bands_mean"][k])]
                                    for k in t191.BANDS}
    return d


def score_seed(root, seed, saved):
    ref = t191.reference(root, seed)
    runs = {"L": t191.load_run(root, seed, ref, electrons=LOW),
            "H": t191.load_run(root, seed, high_reference(ref, seed), electrons=HIGH)}
    diff = check_pair(root, seed, runs["L"], runs["H"])
    arrays = {lab: {k: r["g"][k] for k in comp.KEYS} for lab, r in runs.items()}
    m, idx, ctx = {}, {}, {}
    for lab, r in runs.items():
        means, ctx[lab] = sc.span(r)
        idx[lab] = comp.span_index(r["steps"], lab)
        m[lab] = comp.cell_means(arrays[lab], idx[lab], lab)[0]
        comp.check_against(m[lab], means, lab, "fixed clock")
    fixed = compare(m["L"], m["H"])
    primary = {"clock": "fixed", "span": {"steps": [sc.FIRST, sc.LAST], "n_samples": sc.N_SPAN, "stride": sc.CADENCE},
               "comparison": fixed, "context": ctx,
               "diagnostics": diagnostics({k: r["diag"] for k, r in runs.items()}, idx), "forecasts": forecasts(fixed)}

    devs = {lab: sc.development(r) for lab, r in runs.items()}
    posts = {lab: sc.post_stats(r["g"], devs[lab]["t_peak"] + sc.POST[0], devs[lab]["t_peak"] + sc.POST[1])
             for lab, r in runs.items()}
    secondary = {"clock": "development", "what": "own peak + [30, 130], first 8 x floor(n/8) samples, mean of 8 "
                                                 "block means", "development": devs,
                 "development_flags": {lab: {"passed": d.get("passed"), "reason": d.get("reason")}
                                       for lab, d in devs.items()}}
    sm = None
    if any(p is None for p in posts.values()):
        secondary["comparison"] = None
        secondary["reason"] = "post window not covered: " + ", ".join(k for k, p in posts.items() if p is None)
    else:
        sm, used, pi = {}, {}, {}
        for lab in runs:
            pi[lab] = comp.post_index(arrays[lab]["t"], posts[lab]["window"], lab)
            sm[lab] = comp.cell_means(arrays[lab], pi[lab], lab, comp.block_avg)[0]
            comp.check_against(sm[lab], posts[lab], lab, "development clock")
            used[lab] = {"window": posts[lab]["window"], "n_samples_used": int(len(pi[lab]))}
        secondary.update(windows=used, comparison=compare(sm["L"], sm["H"]),
                         diagnostics=diagnostics({k: r["diag"] for k, r in runs.items()}, pi))
    low_check = recheck_low(seed, runs["L"], m["L"], None if sm is None else sm["L"], devs["L"], saved)

    wl, wh = runs["L"]["cost"]["wall_seconds"], runs["H"]["cost"]["wall_seconds"]
    keep = ("combo", "series_sha256", "diagnostics_sha256", "config_differs_from_t172_in", "config_check",
            "matched_start", "band_checks")
    return {"seed": seed,
            "runs": {lab: {k: r[k] for k in keep} for lab, r in runs.items()},
            "config_differs_L_vs_H_in": diff, "L_vs_saved_t191": low_check,
            "wall_cost": {"L": runs["L"]["cost"], "H": runs["H"]["cost"], "H_over_L": wh / wl},
            "record_ends": {lab: {k: {"step0": float(r["diag"][k][0]), "end": float(r["diag"][k][-1])}
                                  for k in t191.REPORTED} for lab, r in runs.items()},
            "primary": primary, "secondary": secondary}


# ------------------------------------------------------------------------------------------------- driver

def analyse(root, seed1_only=False):
    root = Path(root)
    saved, saved_sha = saved_t191(root)
    seeds = (1,) if seed1_only else SEEDS
    res = {f"seed{s}": score_seed(root, s, saved) for s in seeds}
    hashes = [(f"{s} {lab}", r["runs"][lab]) for s, r in res.items() for lab in ("L", "H")]
    for (na, a), (nb, b) in itertools.combinations(hashes, 2):
        for k in ("series_sha256", "diagnostics_sha256"):
            if a[k] == b[k]:
                raise Invalid(f"{na} and {nb} share {k}")
    out = {"test": TEST, "what": __doc__.strip().splitlines()[0], "seed1_only": bool(seed1_only),
           "inputs": {"t191_score_sha256": saved_sha, "runs_written_by": "scripts/t191_counts.py (run.json test T-191)"},
           "labels": {"L": "512/256 T-191 (logs/t191/seed<s>_i512_e256)",
                      "H": "512/512 (logs/t191/seed<s>_i512_e512), T-190 m512 electrons"},
           "definitions": {"D": "(gi + ge)/0.4", "electric": "total - magnetic", "magnetic": "geb, qeb; qeb - geb",
                           "reduced": "qe_minus_ge = qe - ge", "ratio": "H/L", "difference": "H - L",
                           "bands": "signed |m_y| spectra, sum over |m_y| = series",
                           "moments": "T-187 particle, anchor, storage (ion kinetic energy)"},
           "prediction": "per draw, fixed clock: D_ratio_gt_1 (H/L > 1 for D) and qe_ratio_gt_110 (H/L > 1.10 for "
                         "qe), strict, scored separately; non-positive L mean INCONCLUSIVE",
           "seeds": res,
           "caveat": "screening data: each seed scored alone, no pooling, no intervals, no qualification of 512/512; "
                     "work and source are point samples and are not integrated; GPU reductions can differ between "
                     "runs"}
    return sc.t172.finite(out)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    ap.add_argument("--seed1-only", action="store_true", help="seed 1 only, findings/t192_seed1.json")
    a = ap.parse_args(argv)
    try:
        out = analyse(a.root, seed1_only=a.seed1_only)
        text = json.dumps(out, indent=1, allow_nan=False) + "\n"
    except (Invalid, ValueError, KeyError, TypeError, AttributeError, IndexError, OSError) as e:
        print(f"{TEST}: not ready: {e}; nothing written", file=sys.stderr, flush=True)
        return 2
    dst = a.root / "findings" / ("t192_seed1.json" if a.seed1_only else "t192_score.json")
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(text, encoding="utf-8")
    tmp.replace(dst)
    for s, r in out["seeds"].items():
        print(TEST, s, {k: (v["ratio"], v["verdict"]) for k, v in r["primary"]["forecasts"].items()},
              f"wall L {r['wall_cost']['L']['wall_seconds']:.0f} s, H {r['wall_cost']['H']['wall_seconds']:.0f} s",
              flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
