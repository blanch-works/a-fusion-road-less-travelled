"""T-172: production cadence test, score of all 87 save phases against the dense mean (offline, numpy only).

Reads logs/t172/run.json and logs/t172/series.npz (written by the T-172 driver).  The series holds 1D arrays t, W,
gi, ge, qi, qe, w2i, w2e, geb, qeb, phi and step at steps 0, 87, ..., split_step, then every step through 768 x 87
inclusive.  run.json must record complete = true, dt = 0.2/sqrt(3670.48), split_step (a multiple of 87 near t = 130,
no later than 488 x 87), config (BoxConfig: d 0.2, tau 1, em, grid_fp32, ion_grad_b, 96^2, n_ion = n_ele = 128 x 96^2,
rng_seed 1), matched_start (T-167, seed 1, ppc 128, passed) and series_sha256 (sha256 of the series file bytes).
Anything missing, nonfinite or off grid: exit 2, nothing written.

Development (findings/t161_transport_audit.md): peak of W on the 87-step grid from step 0 through the window start,
at least exp(6) above the earlier minimum and at least 30 Omega_i^-1 before the window; otherwise INCONCLUSIVE.
Window: steps [488 x 87, 768 x 87), 24,360 steps as 280 rows of 87.  D = (gi + ge)/(2 d); rectangular dense mean and
the 87 column (phase) means of D, qe, qe - ge and qi (descriptive).  Prediction: the worst |phase - dense| below 5 %
(strictly) of |dense D|, |dense qe|, and |dense qe| for qe - ge, and the sign of qe - ge at every phase equal to the
dense sign.  A zero dense denominator or zero dense reduced mean: INCONCLUSIVE.  Offset 0 is the regular save phase.

    pythonw scripts/launch.py --slot cpu --name "T-172 phase score" --expect-seconds 30 -- scripts/t172_phase_score.py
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

CADENCE = 87
W0, W1 = 488 * CADENCE, 768 * CADENCE          # window steps [W0, W1); the series ends at W1 inclusive
ROWS = (W1 - W0) // CADENCE                    # 280
D_DRIFT = 0.2
DT = 0.2 / math.sqrt(3670.48)
SPLIT_T = 130.0  # first batch boundary at or after this time
GROWTH = 6.0                                   # ln W growth from the earlier minimum to the peak
PEAK_GAP = 30.0                                # Omega_i^-1 before the window start
THRESHOLD = 0.05
KEYS = ("t", "W", "gi", "ge", "qi", "qe", "w2i", "w2e", "geb", "qeb", "phi")
NX, PPC = 96, 128
# T-169 fixed1 row, and the frozen T-168 seed1|m128 ion-weight fingerprint.
SIDE = 20 * math.pi / (.325 * math.sqrt(3670.48))
CONFIG = dict(d=.2, tau=1.0, beta=.3, sigma=.645, dt_lh=.2, mass_ratio=3670.48, lx=SIDE, ly=SIDE,
              eta_i=0., eta_e=0., linear=False, zero_ky0=False, shape_correction=True, modes=None,
              k_cut_abs=None, k_cut_frac=2/3, em=True, grid_fp32=True, ion_grad_b=True, nx=NX, ny=NX,
              n_ion=PPC * NX * NX, n_ele=PPC * NX * NX, rng_seed=1)
MATCHED = dict(recipe="T-167", seed=1, ppc=PPC, passed=True,
               weights_sha256="26ef88a93883cd534a9481ea84e87bac2ba5ad11d7183df51a87599e67ab48d6")


class Invalid(Exception):
    pass


def _same(a, b):
    if isinstance(b, bool) or isinstance(a, bool):
        return a is b
    if isinstance(b, float):
        return isinstance(a, (int, float)) and math.isclose(float(a), b, rel_tol=1e-12, abs_tol=0)
    return type(a) is type(b) and a == b


def check_meta(meta):
    if not isinstance(meta, dict) or meta.get("complete") is not True:
        raise Invalid("run not complete")
    dt = meta.get("dt")
    if not isinstance(dt, float) or not math.isclose(dt, DT, rel_tol=1e-12, abs_tol=0):
        raise Invalid(f"dt {dt!r} != 0.2/sqrt(3670.48)")
    s = meta.get("split_step")
    if not isinstance(s, int) or isinstance(s, bool) or s <= 0 or s % CADENCE or s > W0:
        raise Invalid(f"split_step {s!r} not a positive multiple of {CADENCE} <= {W0}")
    if s * DT < SPLIT_T:
        raise Invalid(f"split at t = {s * DT:.3f}, before {SPLIT_T}")
    cfg = meta.get("config")
    if not isinstance(cfg, dict):
        raise Invalid("config missing")
    for k, v in CONFIG.items():
        if k not in cfg or not _same(cfg[k], v):
            raise Invalid(f"config {k} = {cfg.get(k)!r}, expected {v!r}")
    ms = meta.get("matched_start")
    if not isinstance(ms, dict):
        raise Invalid("matched_start missing")
    for k, v in MATCHED.items():
        if not _same(ms.get(k), v):
            raise Invalid(f"matched_start {k} = {ms.get(k)!r}, expected {v!r}")
    rel = ms.get("cpu_relative")
    if not str(ms.get("device")).startswith("cuda") or not isinstance(rel, dict) or not all(
            type(rel.get(k)) in (float, int) and 0 <= rel[k] < 1e-5 for k in ("phi", "db", "e")):
        raise Invalid("missing or failed initial GPU field comparison")
    if not isinstance(meta.get("series_sha256"), str):
        raise Invalid("series_sha256 missing")
    return s


def expected_steps(split):
    return np.concatenate([np.arange(0, split + 1, CADENCE), np.arange(split + 1, W1 + 1)]).astype(np.int64)


def load(root):
    d = Path(root) / "logs" / "t172"
    jp, sp = d / "run.json", d / "series.npz"
    if not jp.exists() or not sp.exists():
        raise Invalid("run.json or series.npz not found")
    try:
        meta = json.loads(jp.read_text(encoding="utf-8"))
    except ValueError as e:
        raise Invalid(f"run.json unreadable: {e}") from e
    split = check_meta(meta)
    raw = sp.read_bytes()
    if hashlib.sha256(raw).hexdigest() != meta["series_sha256"]:
        raise Invalid("series_sha256 mismatch")
    steps = expected_steps(split)
    z = {}
    try:
        with np.load(io.BytesIO(raw), allow_pickle=False) as f:
            if "step" not in f.files or not np.array_equal(f["step"], steps):
                raise Invalid("saved step indices disagree with the split schedule")
            for k in KEYS:
                if k not in f.files:
                    raise Invalid(f"series key {k} missing")
                a = np.asarray(f[k])
                if a.ndim != 1 or a.dtype.kind not in "fiu" or len(a) != len(steps):
                    raise Invalid(f"series {k}: shape {a.shape} dtype {a.dtype}, expected ({len(steps)},) numeric")
                a = a.astype(np.float64)
                if not np.all(np.isfinite(a)):
                    raise Invalid(f"series {k} not finite")
                z[k] = a
    except (OSError, ValueError, zipfile.BadZipFile) as e:
        raise Invalid(f"series unreadable: {e}") from e
    if not np.allclose(z["t"], steps * DT, rtol=1e-12, atol=1e-12):
        raise Invalid("time grid does not match the step schedule")
    if np.any(z["W"] <= 0):
        raise Invalid("W not positive")
    return meta, steps, z


def development(steps, t, W):
    sel = (steps % CADENCE == 0) & (steps <= W0)
    tc, Wc = t[sel], W[sel]
    j = int(np.argmax(Wc))
    out = {"t_peak": float(tc[j]), "step_peak": int(steps[sel][j]), "W_peak": float(Wc[j]),
           "gap_to_window": float(W0 * DT - tc[j])}
    if j == 0:
        out.update(W_min_before=None, ln_growth=None, passed=False, reason="no earlier minimum")
        return out
    i = int(np.argmin(Wc[:j]))
    out.update(W_min_before=float(Wc[i]), t_min_before=float(tc[i]), ln_growth=float(np.log(Wc[j]) - np.log(Wc[i])))
    grew, early = out["ln_growth"] >= GROWTH, out["gap_to_window"] >= PEAK_GAP
    out["passed"] = bool(grew and early)
    out["reason"] = None if out["passed"] else ("growth below exp(6)" if not grew else "peak within 30 of window")
    return out


def phase(x):
    """Dense rectangular mean and the 87 column means of the window, as 280 x 87."""
    x = np.asarray(x, dtype=np.float64)
    if x.shape != (ROWS * CADENCE,) or not np.isfinite(x).all():
        raise Invalid("invalid phase window")
    p = x.reshape(ROWS, CADENCE).mean(axis=0)
    mean = float(np.mean(x))
    if not np.isfinite(p).all() or not np.isfinite(mean) or abs(p.mean() - mean) > 1e-12 * np.max(abs(x)):
        raise Invalid("phase means do not close against dense series")
    return mean, p


def score(z, steps):
    i0 = int(np.searchsorted(steps, W0))
    sl = slice(i0, i0 + ROWS * CADENCE)
    if steps[sl][0] != W0 or steps[sl][-1] != W1 - 1:
        raise Invalid("window not on the dense grid")
    g = {k: z[k][sl] for k in KEYS}
    series = {"D": (g["gi"] + g["ge"]) / (2 * D_DRIFT), "qe": g["qe"], "qe_minus_ge": g["qe"] - g["ge"], "qi": g["qi"]}
    dense, phases = {}, {}
    for k, x in series.items():
        dense[k], phases[k] = phase(x)
    denom = {"D": abs(dense["D"]), "qe": abs(dense["qe"]), "qe_minus_ge": abs(dense["qe"]), "qi": abs(dense["qi"])}
    dev = {}
    for k in series:
        if denom[k] == 0:
            dev[k] = None
            continue
        r = np.abs(phases[k] - dense[k]) / denom[k]
        w = int(np.argmax(r))
        dev[k] = {"offset0": float(r[0]), "worst": float(r[w]), "worst_offset": w,
                  "closure": float((np.mean(phases[k]) - dense[k]) / denom[k])}
    sd = int(np.sign(dense["qe_minus_ge"]))
    signs = np.sign(phases["qe_minus_ge"]).astype(int)
    k = int(np.argmax(g["W"]))
    out = {"window_steps": [W0, W1 - 1], "window_t": [float(g["t"][0]), float(g["t"][-1])], "n_steps": ROWS * CADENCE,
           "rows": ROWS, "W_window_max": {"value": float(g["W"][k]), "t": float(g["t"][k])},
           "w2_max": {s: {"window": float(np.max(g[s])), "record": float(np.max(z[s]))} for s in ("w2i", "w2e")},
           "dense": dense, "phase_means": {k: v.tolist() for k, v in phases.items()},
           "deviation": dev, "reduced_sign": {"dense": sd, "phases": signs.tolist(),
                                              "mismatches": int(np.count_nonzero(signs != sd))}}
    return out


def verdict(dev_ok, s):
    if not dev_ok:
        return "INCONCLUSIVE", "development gate failed"
    d = s["deviation"]
    if d["D"] is None or d["qe"] is None or s["reduced_sign"]["dense"] == 0:
        return "INCONCLUSIVE", "vanishing denominator or zero dense reduced mean"
    ok = all(d[k]["worst"] < THRESHOLD for k in ("D", "qe", "qe_minus_ge")) and s["reduced_sign"]["mismatches"] == 0
    return ("HIT" if ok else "MISS"), None


def finite(o):
    if isinstance(o, dict):
        return {k: finite(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [finite(v) for v in o]
    if isinstance(o, (float, np.floating)):
        return float(o) if math.isfinite(o) else None
    if isinstance(o, np.integer):
        return int(o)
    return o


def analyse(root):
    meta, steps, z = load(root)
    dev = development(steps, z["t"], z["W"])
    s = score(z, steps)
    v, why = verdict(dev["passed"], s)
    return finite({"test": "T-172", "what": __doc__.strip().splitlines()[0],
                   "prediction": "worst phase deviation < 5% of |dense| for D and qe, < 5% of |dense qe| for qe - ge, "
                                 "no sign flip of qe - ge; peak >= 30 before window with >= exp(6) growth",
                   "verdict": v, "inconclusive_reason": why, "split_step": meta["split_step"],
                   "series_sha256": meta["series_sha256"], "development": dev, **s,
                   "caveat": "87 offsets of one trajectory; spread includes endpoint timing on a drifting signal; "
                             "no bound on other realisations, marker counts or timestep error"})


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    a = ap.parse_args(argv)
    try:
        out = analyse(a.root)
    except Invalid as e:
        print(f"T-172: not ready: {e}; nothing written", file=sys.stderr, flush=True)
        return 2
    dst = a.root / "findings" / "t172_phase_score.json"
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(out, indent=1, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(dst)
    worst = {k: (v or {}).get("worst") for k, v in out["deviation"].items()}
    print("T-172", out["verdict"], "worst", worst, "sign mismatches", out["reduced_sign"]["mismatches"], flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
