"""T-186: offline score of the timestep and mesh refinements of the unperturbed T-185 base against B and R.

Design: findings/t161_transport_audit.md, section T-186.  Numpy only, no GPU, no launches.

Inputs.  R and the anchors via t185_score.reference; B via t185_score.load_arms (all four T-185 arms must pass the
T-185 reader).  Each refined arm reads logs/t186/<arm>/run.json and series.npz.  run.json: test 'T-186', arm
('time' or 'mesh'), complete True, split_step 39498, n_samples 27319, and
    time: dt = 0.1/sqrt(3670.48), n_steps 54636, config = B config with dt_lh 0.1, diag_every 2;
    mesh: dt = 0.2/sqrt(3670.48), n_steps 27318, config = B config with nx = ny = 192,
          k_cut_abs = 2/3 min(pi 96/lx, pi 96/ly) (B's lx, ly; the physical cutoff of the 96^2 grid).
devices all 'cuda...', header {branch_sha256, series_sha256 (= T-172's), driver_sha256} identical across both arms,
start as T-185 with ratio 1 and ions_sha256 and electrons_sha256 equal to B's.  Series: step = LOCAL actual int64
0..n_steps by diag_every, t = step dt (so every sample sits at B's physical time, absolute original step
39498 + index), 1D finite KEYS, W > 0, w2i[0] and w2e[0] within 1e-8 relative of B's.  Series hashes distinct from
each other and from every T-185 archive.  Any failure: exit 2, nothing written.

Score.  Original absolute steps [42456, 66816), 24,360 samples at equal weight; halves and early as T-185.
Control: R and B finite positive for D and qe and |B/R-1| < 3 % strict, else every prediction INCONCLUSIVE.
Prediction per arm and per quantity (qe, D): 0 < arm and |arm/B-1| < 5 % strict.  Shifts against B use B's mean of
SCALE[q]; shifts against R use R's.  One state, one realisation.

    pythonw scripts/launch.py --slot cpu --name "T-186 score" --expect-seconds 60 -- scripts/t186_score.py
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

import t172_phase_score as t172
import t185_score as t185

Invalid = t185.Invalid
DT = t185.DT
SPLIT, END, N_SAMPLES = t185.SPLIT, t185.END, t185.N_SAMPLES
ARMS = ("time", "mesh")
EVERY = {"time": 2, "mesh": 1}
N_STEPS = {a: t185.N_STEPS * EVERY[a] for a in ARMS}          # 54636, 27318
ARM_DT = {a: DT / EVERY[a] for a in ARMS}
ARM_TOL = 0.05
HEADER = ("branch_sha256", "series_sha256", "driver_sha256")
LABEL = {"time": "T", "mesh": "X"}


def expected_config(arm, base):
    cfg = dict(base)
    if arm == "time":
        cfg.update(dt_lh=0.1, diag_every=2)
    else:
        lx, ly = base.get("lx"), base.get("ly")
        if not all(isinstance(v, (int, float)) and not isinstance(v, bool) and v > 0 for v in (lx, ly)):
            raise Invalid("B config lx, ly invalid")
        cfg.update(nx=192, ny=192, k_cut_abs=2 / 3 * min(math.pi * 96 / lx, math.pi * 96 / ly))
    return cfg


def check_config(cfg, want, arm):
    if not isinstance(cfg, dict):
        raise Invalid(f"{arm}: config missing")
    for k in set(cfg) | set(want):
        a, b = cfg.get(k, t185._MISSING), want.get(k, t185._MISSING)
        if a is t185._MISSING or b is t185._MISSING or not t172._same(a, b):
            raise Invalid(f"{arm}: config {k} = {a if a is not t185._MISSING else 'missing'!r}, "
                          f"expected {b if b is not t185._MISSING else 'missing'!r}")


def check_start(st, arm, base_start):
    if not isinstance(st, dict) or st.get("passed") is not True or st.get("arm") != arm:
        raise Invalid(f"{arm}: start check not passed")
    for k in ("ions_sha256", "electrons_sha256"):
        if not t185._sha(st.get(k)) or st[k] != base_start[k]:
            raise Invalid(f"{arm}: start {k} missing or differs from B")
    r = st.get("ratio")
    if type(r) not in (float, int) or not abs(r - 1.0) <= t185.RATIO_TOL:
        raise Invalid(f"{arm}: start ratio {r!r} != 1")
    f, x = st.get("fields"), st.get("flux")
    if not isinstance(f, dict) or set(f) != {"E", "db"} or not all(t185._rel_ok(v) for v in f.values()):
        raise Invalid(f"{arm}: start field comparison missing or >= {t185.START_TOL}")
    if not isinstance(x, dict) or set(x) != set(t185.FLUX) or not all(t185._rel_ok(v) for v in x.values()):
        raise Invalid(f"{arm}: start flux comparison missing or >= {t185.START_TOL}")
    m = st.get("max_w")
    if type(m) not in (float, int) or not math.isfinite(m) or m >= 1:
        raise Invalid(f"{arm}: invalid maximum initial weight")


def check_meta(meta, arm, ref, base):
    if not isinstance(meta, dict) or meta.get("test") != "T-186" or meta.get("arm") != arm \
            or meta.get("complete") is not True:
        raise Invalid(f"{arm}: not a complete T-186 run")
    dt = meta.get("dt")
    if not isinstance(dt, float) or not math.isclose(dt, ARM_DT[arm], rel_tol=1e-12, abs_tol=0):
        raise Invalid(f"{arm}: dt {dt!r}")
    for k, v in (("split_step", SPLIT), ("n_steps", N_STEPS[arm]), ("n_samples", N_SAMPLES),
                 ("diag_every", EVERY[arm])):
        if not t185._is_int(meta.get(k)) or meta[k] != v:
            raise Invalid(f"{arm}: {k} {meta.get(k)!r} != {v}")
    if not t185._sha(meta.get("series_sha256")):
        raise Invalid(f"{arm}: series_sha256 missing")
    dev = meta.get("devices")
    if not isinstance(dev, list) or not dev or not all(isinstance(d, str) and d.startswith("cuda") for d in dev):
        raise Invalid(f"{arm}: devices {dev!r} not CUDA")
    h = meta.get("header")
    if not isinstance(h, dict) or not all(t185._sha(h.get(k)) for k in HEADER):
        raise Invalid(f"{arm}: header incomplete")
    if h["branch_sha256"] != ref["anchors"]["branch_sha256"] or h["series_sha256"] != ref["meta"]["series_sha256"]:
        raise Invalid(f"{arm}: header does not match T-172")
    check_config(meta.get("config"), expected_config(arm, base["meta"]["config"]), arm)
    check_start(meta.get("start"), arm, base["meta"]["start"])


def load_series(path, sha, arm):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != sha:
        raise Invalid(f"{path}: series_sha256 mismatch")
    want = np.arange(0, N_STEPS[arm] + 1, EVERY[arm], dtype=np.int64)
    z, spec = {}, {}
    try:
        with np.load(io.BytesIO(raw), allow_pickle=False) as f:
            s = np.asarray(f["step"]) if "step" in f.files else None
            if s is None or s.dtype != np.int64 or not np.array_equal(s, want):
                raise Invalid(f"{path}: step not local int64 0..{N_STEPS[arm]} by {EVERY[arm]}")
            if "t" not in f.files or np.asarray(f["t"]).shape != (N_SAMPLES,) or \
                    not np.allclose(np.asarray(f["t"], dtype=np.float64), s * ARM_DT[arm], rtol=1e-12, atol=1e-12):
                raise Invalid(f"{path}: t != local step x dt")
            for k in t185.KEYS:
                if k not in f.files:
                    raise Invalid(f"{path}: series {k} missing")
                a = np.asarray(f[k])
                if a.ndim != 1 or a.dtype.kind not in "fiu" or len(a) != N_SAMPLES:
                    raise Invalid(f"{path}: series {k} shape {a.shape} dtype {a.dtype}")
                a = a.astype(np.float64)
                if not np.isfinite(a).all():
                    raise Invalid(f"{path}: series {k} not finite")
                z[k] = a
            for k in t185.SPECTRUM:
                if k in f.files:
                    a = np.asarray(f[k])
                    spec[k] = {"shape": list(a.shape), "dtype": str(a.dtype),
                               "finite": bool(a.dtype.kind in "fiu" and np.isfinite(a.astype(np.float64)).all())}
    except (OSError, ValueError, KeyError, zipfile.BadZipFile) as e:
        raise Invalid(f"{path}: unreadable: {e}") from e
    if np.any(z["W"] <= 0):
        raise Invalid(f"{path}: W not positive")
    return z, spec


def load_refined(root, ref, t185_runs):
    base = t185_runs["base"]
    runs = {}
    for arm in ARMS:
        d = Path(root) / "logs" / "t186" / arm
        jp, sp = d / "run.json", d / "series.npz"
        if not jp.exists() or not sp.exists():
            raise Invalid(f"{arm}: run.json or series.npz not found")
        try:
            meta = json.loads(jp.read_text(encoding="utf-8"))
        except ValueError as e:
            raise Invalid(f"{arm}: run.json unreadable: {e}") from e
        check_meta(meta, arm, ref, base)
        z, spec = load_series(sp, meta["series_sha256"], arm)
        for k in ("w2i", "w2e"):
            b0 = base["z"][k][0]
            if not (b0 > 0 and abs(z[k][0] / b0 - 1) <= t185.W2_TOL):
                raise Invalid(f"{arm}: initial {k} {z[k][0]!r} differs from B {b0!r}")
        runs[arm] = {"meta": meta, "z": z, "spectrum": spec}
    if runs["time"]["meta"]["header"] != runs["mesh"]["meta"]["header"]:
        raise Invalid("time and mesh headers differ")
    shas = [r["meta"]["series_sha256"] for r in runs.values()] + [r["meta"]["series_sha256"] for r in t185_runs.values()]
    if len(set(shas)) != len(shas):
        raise Invalid("a T-186 arm shares a series archive")
    return runs


# ---------------------------------------------------------------- pure scoring

def responses(mu):
    """mu: {R, B, T, X} -> {quantity: shifts}; vs B on B's SCALE mean, vs R on R's."""
    out = {}
    for q, sc in t185.SCALE.items():
        R, B = mu["R"][q], mu["B"][q]
        b, r = mu["B"][sc], mu["R"][sc]
        o = {"scale": f"B.{sc} (vs R: R.{sc})", "base_vs_original": t185._div(B - R, r)}
        for arm in ARMS:
            v = mu[LABEL[arm]][q]
            o[arm] = t185._div(v - B, b)
            o[f"{arm}_vs_original"] = t185._div(v - R, r)
        out[q] = o
    return out


def verdicts(mu, resp):
    inc = {f"{a}_{q}": "INCONCLUSIVE" for a in ARMS for q in ("qe", "D")}
    ctl = {}
    for q in ("D", "qe"):
        if not all(math.isfinite(mu[k][q]) and mu[k][q] > 0 for k in "RB"):
            return dict(inc, control="INCONCLUSIVE", control_reason=f"R, B not both positive for {q}",
                        control_by_quantity=None)
        a = resp[q]["base_vs_original"]
        ctl[q] = {"base_vs_original": a, "passed": abs(a) < t185.CONTROL_TOL}
    ok = all(c["passed"] for c in ctl.values())
    out = {"control": "HIT" if ok else "MISS", "control_reason": None, "control_by_quantity": ctl}
    for a in ARMS:
        for q in ("qe", "D"):
            v, s = mu[LABEL[a]][q], resp[q][a]
            out[f"{a}_{q}"] = ("HIT" if v > 0 and abs(s) < ARM_TOL else "MISS") if ok else "INCONCLUSIVE"
    return out


def score(R, B, refined):
    """R: (abs steps, z); B and refined[arm]: z indexed by sample, sample i at absolute step SPLIT + i."""
    loc = np.arange(SPLIT, END + 1, dtype=np.int64)
    series = {"R": R, "B": (loc, B)}
    series.update({LABEL[a]: (loc, refined[a]) for a in ARMS})
    win = {"primary": t185.PRIMARY, "half_1": t185.HALVES[0], "half_2": t185.HALVES[1], "early": t185.EARLY}
    out = {}
    for name, (lo, hi) in win.items():
        mu = {k: t185.means(z, st, lo, hi) for k, (st, z) in series.items()}
        out[name] = {"steps": [lo, hi], "n": hi - lo, "means": mu, "responses": responses(mu)}
    out["primary"]["verdicts"] = verdicts(out["primary"]["means"], out["primary"]["responses"])
    return out


def analyse(root):
    ref = t185.reference(root)
    t185_runs = t185.load_arms(root, ref)
    runs = load_refined(root, ref, t185_runs)
    base = t185_runs["base"]
    s = score((ref["steps"], ref["z"]), base["z"], {a: r["z"] for a, r in runs.items()})
    return t185.finite({
        "test": "T-186", "what": __doc__.strip().splitlines()[0],
        "prediction": "control |B/R-1| < 3% for D and qe (else INCONCLUSIVE); per arm (time, mesh) and per qe, D: "
                      "0 < arm and |arm/B-1| < 5%, strict",
        "verdicts": s["primary"]["verdicts"],
        "header": runs["time"]["meta"]["header"],
        "base": {"series_sha256": base["meta"]["series_sha256"], "path": "logs/t185/base/series.npz",
                 "w2_initial": {k: float(base["z"][k][0]) for k in ("w2i", "w2e")}},
        "arms": {a: {"label": LABEL[a], "series_sha256": r["meta"]["series_sha256"], "devices": r["meta"]["devices"],
                     "dt": r["meta"]["dt"], "n_steps": r["meta"]["n_steps"], "diag_every": EVERY[a],
                     "nx": r["meta"]["config"]["nx"], "ny": r["meta"]["config"]["ny"],
                     "k_cut_abs": r["meta"]["config"].get("k_cut_abs"), "start": r["meta"]["start"],
                     "w2_initial": {k: float(r["z"][k][0]) for k in ("w2i", "w2e")},
                     "spectrum": r["spectrum"] or None,
                     "path": f"logs/t186/{a}/series.npz"} for a, r in runs.items()},
        "original": {"series_sha256": ref["meta"]["series_sha256"]},
        "windows": s, "descriptive": ["half_1", "half_2", "early"],
        "definitions": {"labels": "R original T-172, B T-185 base, T time refinement, X mesh refinement",
                        "timestamps": "sample i of every arm at original absolute step 39498 + i (time arm: local "
                                      "step 2 i at dt/2)",
                        "D": "(gi + ge)/0.4", "electric": "total - magnetic (geb, qeb)", "reduced": "qe - ge",
                        "scale": "arm shifts on B's mean, *_vs_original and base_vs_original on R's; qe-ge and qe "
                                 "parts scaled by qe, ge parts by ge"},
        "caveat": "one evolved state, one realisation; onset, cutoff dependence, realisation scatter and absolute "
                  "convergence left open"})


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    a = ap.parse_args(argv)
    try:
        out = analyse(a.root)
    except Invalid as e:
        print(f"T-186: not ready: {e}; nothing written", file=sys.stderr, flush=True)
        return 2
    dst = a.root / "findings" / "t186_score.json"
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(out, indent=1, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(dst)
    v = out["verdicts"]
    print("T-186 control", v["control"], *(f"{k} {v[k]}" for k in ("time_qe", "time_D", "mesh_qe", "mesh_D")),
          flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
