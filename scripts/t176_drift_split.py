"""T-176: electric and magnetic parts of the 128 -> 256 change in electron transport (offline, numpy only, no runs).

Design: findings/t161_transport_audit.md, T-176.  Authorities: t174_repeat.analyse (all T-174 checks, the four T-169
keys and the 280-sample span) and t172_phase_score.load (dense T-172 series, hash, split schedule).  Reads
logs/t145_series/<key>.npz (t, ge, qe, geb, qeb) for the four T-169 runs, logs/t172 and findings/t174_repeat.json.
No T-175 data.

geb and qeb are the parts of the electron particle and energy fluxes carried by the db term of the guiding-centre
velocity (lhd_box2d._diag_electrons2); the electric part is the total minus that, sample by sample.  At tau = 1 the
reduced moment qe - ge splits the same way.  Means are rectangular over steps 488 x 87 ... 767 x 87 inclusive
(280 samples on the 87-step grid), as T-174.

Checks (any failure: exit 2, nothing written): t174_repeat.analyse passes; every T-169 series holds t, ge, qe, geb and
qeb as 1D numeric arrays of one length, on the step grid through 767 x 87 and finite there; the T-172 window
[488 x 87, 768 x 87) is dense; findings/t174_repeat.json has the same keys and span, and its total qe and qe - ge
means, like the fresh T-174 means, equal those recomputed here within 1e-12 of the series scale.

Gaps 256 - 128 for seed 1, seed 2 and (sensitivity only) seed 1 with T-172 at 128: electric, magnetic and total for
qe, ge and qe - ge, with signed fractions of the total gap.  Forecasts over both T-169 pairs, scored separately; a zero
total gap in either pair makes that forecast INCONCLUSIVE:
    electric_qe:      dQe_electric / dQe > 0.5
    magnetic_reduced: |d(Qe - Ge)_magnetic| < 0.5 |d(Qe - Ge)|
Sensitivity (T-172 only, not scored): its 87 offsets give ranges of the component means and of the signed differences
seed 1 m256 - T-172(offset).  The T-169 series are 87-step samples; no offsets are assumed for them.

    pythonw scripts/launch.py --slot cpu --name "T-176 drift split" --expect-seconds 60 -- scripts/t176_drift_split.py
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import sys
import zipfile
from pathlib import Path

import numpy as np

import t157_saved_flux as base
import t172_phase_score as t172
import t174_repeat as t174

Invalid = t174.Invalid
CADENCE, FIRST, LAST, N_SPAN = t174.CADENCE, t174.FIRST, t174.LAST, t174.N_SPAN
CLOSE = 1e-12
SHARE = 0.5
FIELDS = ("t", "ge", "qe", "geb", "qeb")
PARTS = ("electric", "magnetic", "total")
QS = ("qe", "ge", "qe_minus_ge")
CHECKED = ("qe", "qe_minus_ge")
ORIGINAL = t174.RUNS[:4]
REPEAT = "t172_s1_m128"
HIGH = "t169_s1_m256"
PAIRS = {"seed1": ("t169_s1_m256", "t169_s1_m128"), "seed2": ("t169_s2_m256", "t169_s2_m128"),
         "seed1_with_repeat": (HIGH, REPEAT)}
SCORED = ("seed1", "seed2")


def split(ge, qe, geb, qeb):
    return {"qe": {"electric": qe - qeb, "magnetic": qeb, "total": qe},
            "ge": {"electric": ge - geb, "magnetic": geb, "total": ge},
            "qe_minus_ge": {"electric": (qe - qeb) - (ge - geb), "magnetic": qeb - geb, "total": qe - ge}}


def means(p):
    return {q: {c: float(np.mean(x)) for c, x in d.items()} for q, d in p.items()}


def scales(p):
    return {q: float(np.max(np.abs(p[q]["total"]))) for q in CHECKED}


def read_t169(root, key):
    path = Path(root) / "logs" / "t145_series" / (base.safe_name(key) + ".npz")
    if not path.exists():
        raise Invalid(f"{key}: series {path.name} not found")
    raw = path.read_bytes()
    try:
        with np.load(io.BytesIO(raw), allow_pickle=False) as z:
            missing = [k for k in FIELDS if k not in z.files]
            if missing:
                raise Invalid(f"{key}: series lacks {missing}")
            a = {k: np.asarray(z[k]) for k in FIELDS}
    except (OSError, ValueError, zipfile.BadZipFile) as e:
        raise Invalid(f"{key}: series unreadable: {e}") from e
    for k, v in a.items():
        if v.ndim != 1 or v.shape != a["t"].shape or v.dtype.kind not in "fiu":
            raise Invalid(f"{key}: {k} shape {v.shape} dtype {v.dtype} not aligned with t {a['t'].shape}")
    a = {k: v.astype(np.float64) for k, v in a.items()}
    steps, _ = t174.grid_steps(a["t"], key)
    n = len(steps)
    if not all(np.all(np.isfinite(v[:n])) for v in a.values()):
        raise Invalid(f"{key}: series not finite through step {LAST}")
    i0 = int(np.searchsorted(steps, FIRST))
    sl = slice(i0, i0 + N_SPAN)
    if not np.array_equal(steps[sl], np.arange(FIRST, LAST + 1, CADENCE)):
        raise Invalid(f"{key}: span not on the 87-step grid")
    return split(*(a[k][sl] for k in ("ge", "qe", "geb", "qeb"))), hashlib.sha256(raw).hexdigest()


def read_t172(root):
    try:
        meta, steps, z = t172.load(root)
    except t172.Invalid as e:
        raise Invalid(str(e)) from e
    i0 = int(np.searchsorted(steps, FIRST))
    sl = slice(i0, i0 + N_SPAN * CADENCE)
    if not np.array_equal(steps[sl], np.arange(FIRST, FIRST + N_SPAN * CADENCE)):
        raise Invalid("T-172 window not dense")
    dense = split(*(z[k][sl] for k in ("ge", "qe", "geb", "qeb")))
    rows = {q: {c: x.reshape(N_SPAN, CADENCE) for c, x in d.items()} for q, d in dense.items()}
    grid = {q: {c: np.ascontiguousarray(x[:, 0]) for c, x in d.items()} for q, d in rows.items()}
    offsets = {q: {c: x.mean(axis=0) for c, x in d.items()} for q, d in rows.items()}
    return grid, offsets, meta["series_sha256"]


def check_t174(root, fresh, m, sc):
    p = Path(root) / "findings" / "t174_repeat.json"
    if not p.exists():
        raise Invalid("findings/t174_repeat.json not found")
    raw = p.read_bytes()
    try:
        saved = json.loads(raw.decode("utf-8"))
    except ValueError as e:
        raise Invalid(f"t174_repeat.json unreadable: {e}") from e
    if saved.get("keys") != fresh["keys"] or (saved.get("span") or {}).get("steps") != [FIRST, LAST]:
        raise Invalid("saved T-174 keys or span differ from the fresh analysis")
    for label, src in (("saved", saved), ("fresh", fresh)):
        for n in t174.RUNS:
            ref = ((src.get("runs") or {}).get(n) or {}).get("means") or {}
            for q in CHECKED:
                r = ref.get(q)
                if not isinstance(r, (int, float)) or isinstance(r, bool) or \
                        abs(m[n][q]["total"] - r) > CLOSE * sc[n][q]:
                    raise Invalid(f"{n}: {q} mean {m[n][q]['total']!r} != {label} T-174 {r!r}")
    return {"verdict": fresh["verdict"], "file_sha256": hashlib.sha256(raw).hexdigest(),
            "compared": list(CHECKED), "tolerance": f"{CLOSE:g} x max |series|", "passed": True}


def gap(hi, lo):
    out = {}
    for q in QS:
        d = {c: hi[q][c] - lo[q][c] for c in PARTS}
        out[q] = {"difference": d,
                  "fraction": {c: (d[c] / d["total"] if d["total"] != 0 else None) for c in PARTS[:2]}}
    return out


def forecasts(g):
    zero_q = any(g[p]["qe"]["difference"]["total"] == 0 for p in SCORED)
    zero_r = any(g[p]["qe_minus_ge"]["difference"]["total"] == 0 for p in SCORED)
    f1 = {p: g[p]["qe"]["fraction"]["electric"] for p in SCORED}
    f2 = {p: (abs(g[p]["qe_minus_ge"]["difference"]["magnetic"]) / abs(g[p]["qe_minus_ge"]["difference"]["total"])
              if not zero_r else None) for p in SCORED}
    return {"electric_qe": {"rule": "dQe_electric / dQe > 0.5 in both T-169 pairs", "values": f1,
                            "verdict": "INCONCLUSIVE" if zero_q else
                            ("HIT" if all(v > SHARE for v in f1.values()) else "MISS")},
            "magnetic_reduced": {"rule": "|d(Qe-Ge)_magnetic| / |d(Qe-Ge)| < 0.5 in both T-169 pairs", "values": f2,
                                 "verdict": "INCONCLUSIVE" if zero_r else
                                 ("HIT" if all(v < SHARE for v in f2.values()) else "MISS")}}


def offset_sensitivity(offsets, hi):
    rng = lambda x: [float(np.min(x)), float(np.max(x))]  # noqa: E731
    diff = {q: {c: hi[q][c] - offsets[q][c] for c in PARTS} for q in QS}
    out = {"n_offsets": CADENCE, "rows": N_SPAN, "window_steps": [FIRST, FIRST + N_SPAN * CADENCE - 1],
           "mean_range": {q: {c: rng(offsets[q][c]) for c in PARTS} for q in QS},
           "difference_vs_seed1_m256_range": {q: {c: rng(diff[q][c]) for c in PARTS} for q in QS}}
    dq, dr = diff["qe"], diff["qe_minus_ge"]
    out["statistic_range"] = {
        "electric_qe": rng(dq["electric"] / dq["total"]) if np.all(dq["total"] != 0) else None,
        "magnetic_reduced": rng(np.abs(dr["magnetic"]) / np.abs(dr["total"])) if np.all(dr["total"] != 0) else None}
    return out


def analyse(root):
    root = Path(root)
    fresh = t174.analyse(root)
    keys = {n: fresh["keys"][n] for n in ORIGINAL}
    series, sha = {}, {}
    for n in ORIGINAL:
        series[n], sha[n] = read_t169(root, keys[n])
    series[REPEAT], offsets, sha[REPEAT] = read_t172(root)
    m = {n: means(p) for n, p in series.items()}
    sc = {n: scales(p) for n, p in series.items()}
    check = check_t174(root, fresh, m, sc)
    gaps = {name: gap(m[hi], m[lo]) for name, (hi, lo) in PAIRS.items()}
    fc = forecasts(gaps)
    return t172.finite({
        "test": "T-176", "what": __doc__.strip().splitlines()[0],
        "prediction": {k: v["rule"] for k, v in fc.items()}, "forecasts": fc,
        "keys": {**keys, REPEAT: "logs/t172"}, "series_sha256": sha,
        "span": {"steps": [FIRST, LAST], "t": [FIRST * t174.DT, LAST * t174.DT], "n_samples": N_SPAN,
                 "stride": CADENCE},
        "t174_check": check, "means": m, "gaps_256_minus_128": gaps,
        "t172_offsets": offset_sensitivity(offsets, m[HIGH]),
        "definitions": {"magnetic": "geb, qeb (db part of the guiding-centre velocity)",
                        "electric": "total - magnetic, per sample", "qe_minus_ge": "tau = 1 reduced moment"},
        "caveat": "particle-carried perpendicular energy on one electromagnetic trajectory per run; not field energy, "
                  "not a run without magnetic feedback; seed1_with_repeat and the T-172 offsets are sensitivity "
                  "checks only; two pairs cannot bound the distribution"})


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    a = ap.parse_args(argv)
    try:
        out = analyse(a.root)
    except Invalid as e:
        print(f"T-176: not ready: {e}; nothing written", file=sys.stderr, flush=True)
        return 2
    dst = a.root / "findings" / "t176_drift_split.json"
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(out, indent=1, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(dst)
    print("T-176", {k: (v["verdict"], v["values"]) for k, v in out["forecasts"].items()}, flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
