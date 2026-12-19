"""T-185: offline score of the invisible ion perturbation (base, twins, plus, minus) against the dense T-172 original.

Design: findings/t161_transport_audit.md, section T-185.  Numpy only, no GPU, no launches.

Inputs.  R = the original dense T-172 series via t172_phase_score.load(root) (absolute steps, dense from the split).
Each arm in ARMS reads logs/t185/<arm>/run.json and series.npz.  run.json: test 'T-185', arm, complete True,
dt = 0.2/sqrt(3670.48), split_step 39498, n_steps 27318, n_samples 27319, series_sha256 (sha256 of the file bytes),
devices (non-empty list, every entry 'cuda...'), config = R config except t_end = 27318 dt, diag_every = 1 and
n_ion doubled for twins only, header identical across arms with branch_sha256 and direction_sha256 equal to T-183's
(branch_sha256, archive_sha256.direction), series_sha256 equal to R's and a driver_sha256, and start = {passed True,
arm, ions_sha256, electrons_sha256, ratio (1 base, 1.25 otherwise, within 1e-10), fields {E, db} and flux {gi, qi,
ge_E, qe_E, ge_B, qe_B} relative errors in [0, 1e-5), max_w < 1}.  electrons_sha256 equal across
arms, four distinct series hashes.  Series: step = local int64 0..27318, t = step dt local, 1D finite W gi ge qi qe
w2i w2e geb qeb phi db_rms; optional spectrum kys, ky (described only).  w2i[0]/R.w2i(39498) within 1e-8 of the
start ratio and w2e[0]/R.w2e(39498) within 1e-8 of 1.  Any failure: exit 2, nothing written.

Score.  Primary absolute steps [42456, 66816), 24,360 samples at equal weight.  D = (gi + ge)/(2 d).  Control shifts
B/R - 1 and C/B - 1 below 3 % in magnitude (strict) for D and qe, with R, B, C finite and positive (else
INCONCLUSIVE).  Even ((P+M)/2 - B)/B < -5 % (strict) separately for qe and D; INCONCLUSIVE if the control fails.
Odd (P-M)/(2B), each sign, shifts against C reported.  qe - ge and the electric / magnetic parts are reported on the
scale of B's qe; ge parts on B's ge.  Halves of the window and the early span [39498, 42456) are descriptive.
One state, one direction, no pooled seeds.

    pythonw scripts/launch.py --slot cpu --name "T-185 score" --expect-seconds 60 -- scripts/t185_score.py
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

Invalid = t172.Invalid
DT = t172.DT
D_DRIFT = t172.D_DRIFT
SPLIT = 39498
N_STEPS = 27318
N_SAMPLES = N_STEPS + 1
END = SPLIT + N_STEPS                                     # 66816, last saved absolute step
PRIMARY = (42456, 66816)
EARLY = (SPLIT, PRIMARY[0])
HALVES = ((PRIMARY[0], 54636), (54636, PRIMARY[1]))
CONTROL_TOL, EVEN_THRESHOLD = 0.03, -0.05
START_TOL, RATIO_TOL, W2_TOL = 1e-5, 1e-10, 1e-8
ARMS = ("base", "twins", "plus", "minus")
LABEL = {"base": "B", "twins": "C", "plus": "P", "minus": "M"}
RATIO = {"base": 1.0, "twins": 1.25, "plus": 1.25, "minus": 1.25}
KEYS = ("W", "gi", "ge", "qi", "qe", "w2i", "w2e", "geb", "qeb", "phi", "db_rms")
R_KEYS = ("gi", "ge", "qi", "qe", "geb", "qeb")
FLUX = ("gi", "qi", "ge_E", "qe_E", "ge_B", "qe_B")
HEADER = ("branch_sha256", "series_sha256", "direction_sha256", "driver_sha256")
SPECTRUM = ("kys", "ky")
# quantity -> the B mean that scales its shifts
SCALE = {"D": "D", "qe": "qe", "ge": "ge", "qi": "qi", "gi": "gi", "qe_minus_ge": "qe", "qe_E": "qe", "qe_B": "qe",
         "reduced_E": "qe", "reduced_B": "qe", "ge_E": "ge", "ge_B": "ge"}
_MISSING = object()


def _is_int(x):
    return isinstance(x, int) and not isinstance(x, bool)


def _rel_ok(x):
    return type(x) in (float, int) and math.isfinite(x) and 0 <= x < START_TOL


def _sha(x):
    return isinstance(x, str) and len(x) == 64 and all(v in "0123456789abcdef" for v in x)


# ---------------------------------------------------------------- reference and metadata (fail closed)

def reference(root):
    """R absolute steps SPLIT..END dense, plus the T-183 anchors."""
    meta, steps, z = t172.load(root)
    if meta.get("split_step") != SPLIT:
        raise Invalid(f"T-172 split_step {meta.get('split_step')!r} != {SPLIT}")
    i0 = int(np.searchsorted(steps, SPLIT))
    if not np.array_equal(steps[i0:], np.arange(SPLIT, END + 1, dtype=np.int64)):
        raise Invalid("T-172 series not dense over the T-185 span")
    r = {k: z[k][i0:] for k in R_KEYS}
    p = Path(root) / "findings" / "t183_ion_projection.json"
    try:
        t183 = json.loads(p.read_text(encoding="utf-8"))
        anchors = {"branch_sha256": t183["branch_sha256"], "direction_sha256": t183["archive_sha256"]["direction"]}
    except (OSError, ValueError, KeyError, TypeError) as e:
        raise Invalid(f"T-183 anchors unreadable: {e}") from e
    if (t183.get("step") != SPLIT or not all(_sha(v) for v in anchors.values())
            or meta.get("branch_sha256") != anchors["branch_sha256"]):
        raise Invalid("T-183 anchors invalid")
    return {"meta": meta, "steps": np.arange(SPLIT, END + 1, dtype=np.int64), "z": r,
            "w2_split": {k: float(z[k][i0]) for k in ("w2i", "w2e")}, "anchors": anchors}


def check_config(cfg, ref_cfg, arm):
    if not isinstance(cfg, dict) or not isinstance(ref_cfg, dict):
        raise Invalid(f"{arm}: config missing")
    if cfg.get("diag_every") != 1 or not _is_int(cfg.get("diag_every")):
        raise Invalid(f"{arm}: diag_every {cfg.get('diag_every')!r} != 1")
    te = cfg.get("t_end")
    if not isinstance(te, (int, float)) or isinstance(te, bool) or not math.isclose(te, N_STEPS * DT, rel_tol=1e-12):
        raise Invalid(f"{arm}: t_end {te!r} != {N_STEPS} dt")
    n0 = ref_cfg.get("n_ion")
    if not _is_int(n0) or cfg.get("n_ion") != (2 * n0 if arm == "twins" else n0) or not _is_int(cfg.get("n_ion")):
        raise Invalid(f"{arm}: n_ion {cfg.get('n_ion')!r} (original {n0!r})")
    for k in (set(cfg) | set(ref_cfg)) - {"t_end", "diag_every", "n_ion"}:
        a, b = cfg.get(k, _MISSING), ref_cfg.get(k, _MISSING)
        if a is _MISSING or b is _MISSING or not t172._same(a, b):
            raise Invalid(f"{arm}: config {k} = {a if a is not _MISSING else 'missing'!r}, "
                          f"original {b if b is not _MISSING else 'missing'!r}")


def check_start(st, arm):
    if not isinstance(st, dict) or st.get("passed") is not True or st.get("arm") != arm:
        raise Invalid(f"{arm}: start check not passed")
    for k in ("ions_sha256", "electrons_sha256"):
        if not _sha(st.get(k)):
            raise Invalid(f"{arm}: start {k} missing")
    r = st.get("ratio")
    if type(r) not in (float, int) or not abs(r - RATIO[arm]) <= RATIO_TOL:
        raise Invalid(f"{arm}: start ratio {r!r} != {RATIO[arm]}")
    f, x = st.get("fields"), st.get("flux")
    if not isinstance(f, dict) or set(f) != {"E", "db"} or not all(_rel_ok(v) for v in f.values()):
        raise Invalid(f"{arm}: start field comparison missing or >= {START_TOL}")
    if not isinstance(x, dict) or set(x) != set(FLUX) or not all(_rel_ok(v) for v in x.values()):
        raise Invalid(f"{arm}: start flux comparison missing or >= {START_TOL}")
    maximum = st.get("max_w")
    if type(maximum) not in (float, int) or not math.isfinite(maximum) or maximum >= 1:
        raise Invalid(f"{arm}: invalid maximum initial weight")


def check_meta(meta, arm, ref):
    if not isinstance(meta, dict) or meta.get("test") != "T-185" or meta.get("arm") != arm \
            or meta.get("complete") is not True:
        raise Invalid(f"{arm}: not a complete T-185 run")
    dt = meta.get("dt")
    if not isinstance(dt, float) or not math.isclose(dt, DT, rel_tol=1e-12, abs_tol=0):
        raise Invalid(f"{arm}: dt {dt!r}")
    for k, v in (("split_step", SPLIT), ("n_steps", N_STEPS), ("n_samples", N_SAMPLES)):
        if not _is_int(meta.get(k)) or meta[k] != v:
            raise Invalid(f"{arm}: {k} {meta.get(k)!r} != {v}")
    if not isinstance(meta.get("series_sha256"), str):
        raise Invalid(f"{arm}: series_sha256 missing")
    dev = meta.get("devices")
    if not isinstance(dev, list) or not dev or not all(isinstance(d, str) and d.startswith("cuda") for d in dev):
        raise Invalid(f"{arm}: devices {dev!r} not CUDA")
    h = meta.get("header")
    if not isinstance(h, dict) or not all(_sha(h.get(k)) for k in HEADER):
        raise Invalid(f"{arm}: header incomplete")
    want = dict(ref["anchors"], series_sha256=ref["meta"]["series_sha256"])
    for k, v in want.items():
        if h[k] != v:
            raise Invalid(f"{arm}: header {k} does not match the original")
    check_config(meta.get("config"), ref["meta"].get("config"), arm)
    check_start(meta.get("start"), arm)


def load_series(path, sha):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != sha:
        raise Invalid(f"{path}: series_sha256 mismatch")
    z, spec = {}, {}
    try:
        with np.load(io.BytesIO(raw), allow_pickle=False) as f:
            s = np.asarray(f["step"]) if "step" in f.files else None
            if s is None or s.dtype != np.int64 or not np.array_equal(s, np.arange(N_SAMPLES, dtype=np.int64)):
                raise Invalid(f"{path}: step not local int64 0..{N_STEPS}")
            if "t" not in f.files or np.asarray(f["t"]).shape != (N_SAMPLES,) or \
                    not np.allclose(np.asarray(f["t"], dtype=np.float64), s * DT, rtol=1e-12, atol=1e-12):
                raise Invalid(f"{path}: t != local step x dt")
            for k in KEYS:
                if k not in f.files:
                    raise Invalid(f"{path}: series {k} missing")
                a = np.asarray(f[k])
                if a.ndim != 1 or a.dtype.kind not in "fiu" or len(a) != N_SAMPLES:
                    raise Invalid(f"{path}: series {k} shape {a.shape} dtype {a.dtype}")
                a = a.astype(np.float64)
                if not np.isfinite(a).all():
                    raise Invalid(f"{path}: series {k} not finite")
                z[k] = a
            for k in SPECTRUM:
                if k in f.files:
                    a = np.asarray(f[k])
                    spec[k] = {"shape": list(a.shape), "dtype": str(a.dtype),
                               "finite": bool(a.dtype.kind in "fiu" and np.isfinite(a.astype(np.float64)).all())}
    except (OSError, ValueError, KeyError, zipfile.BadZipFile) as e:
        raise Invalid(f"{path}: unreadable: {e}") from e
    if np.any(z["W"] <= 0):
        raise Invalid(f"{path}: W not positive")
    return z, spec


def load_arms(root, ref):
    runs = {}
    for arm in ARMS:
        d = Path(root) / "logs" / "t185" / arm
        jp, sp = d / "run.json", d / "series.npz"
        if not jp.exists() or not sp.exists():
            raise Invalid(f"{arm}: run.json or series.npz not found")
        try:
            meta = json.loads(jp.read_text(encoding="utf-8"))
        except ValueError as e:
            raise Invalid(f"{arm}: run.json unreadable: {e}") from e
        check_meta(meta, arm, ref)
        z, spec = load_series(sp, meta["series_sha256"])
        for k, want in (("w2i", RATIO[arm]), ("w2e", 1.0)):
            r0 = ref["w2_split"][k]
            if not (r0 > 0 and abs(z[k][0] / r0 - want) <= W2_TOL):
                raise Invalid(f"{arm}: initial {k} ratio {z[k][0] / r0 if r0 else None!r} != {want}")
        runs[arm] = {"meta": meta, "z": z, "spectrum": spec}
    first = runs[ARMS[0]]["meta"]
    for arm in ARMS[1:]:
        m = runs[arm]["meta"]
        if m["header"] != first["header"]:
            raise Invalid(f"{arm}: header differs from {ARMS[0]}")
        if m["start"]["electrons_sha256"] != first["start"]["electrons_sha256"]:
            raise Invalid(f"{arm}: electrons differ from {ARMS[0]}")
    if len({r["meta"]["series_sha256"] for r in runs.values()}) != len(ARMS):
        raise Invalid("two arms share a series archive")
    if len({r["meta"]["start"]["ions_sha256"] for r in runs.values()}) != len(ARMS):
        raise Invalid("two arms share the same ion state")
    return runs


# ---------------------------------------------------------------- pure scoring

def window_slice(steps, lo, hi):
    """Index slice of absolute steps [lo, hi), which must be present densely."""
    steps = np.asarray(steps)
    i0, i1 = int(np.searchsorted(steps, lo)), int(np.searchsorted(steps, hi))
    if i1 - i0 != hi - lo or hi <= lo or steps[i0] != lo or steps[i1 - 1] != hi - 1:
        raise Invalid(f"window [{lo}, {hi}) not dense")
    return slice(i0, i1)


def means(z, steps, lo, hi):
    s = window_slice(steps, lo, hi)
    m = {k: float(np.mean(z[k][s])) for k in R_KEYS}
    out = {"D": (m["gi"] + m["ge"]) / (2 * D_DRIFT), "gi": m["gi"], "ge": m["ge"], "qi": m["qi"], "qe": m["qe"],
           "qe_minus_ge": m["qe"] - m["ge"], "ge_E": m["ge"] - m["geb"], "ge_B": m["geb"],
           "qe_E": m["qe"] - m["qeb"], "qe_B": m["qeb"],
           "reduced_E": (m["qe"] - m["qeb"]) - (m["ge"] - m["geb"]), "reduced_B": m["qeb"] - m["geb"]}
    if not all(math.isfinite(v) for v in out.values()):
        raise Invalid(f"nonfinite mean in [{lo}, {hi})")
    return out


def _div(a, b):
    return a / b if b != 0 and math.isfinite(b) else None


def responses(mu):
    """mu: {R, B, C, P, M} -> {quantity: shifts}.  Scaled by B's mean of SCALE[quantity]."""
    out = {}
    for q, sc in SCALE.items():
        R, B, C, P, M = (mu[k][q] for k in "RBCPM")
        b, c = mu["B"][sc], mu["C"][sc]
        out[q] = {"scale": f"B.{sc}",
                  "base_vs_original": _div(B - R, mu["R"][sc]), "twins_vs_base": _div(C - B, b),
                  "plus": _div(P - B, b), "minus": _div(M - B, b),
                  "even": _div((P + M) / 2 - B, b), "odd": _div(P - M, 2 * b),
                  "plus_vs_twins": _div(P - C, c), "minus_vs_twins": _div(M - C, c),
                  "mean_vs_twins": _div((P + M) / 2 - C, c)}
    return out


def verdicts(mu, resp):
    ctl, ok = {}, True
    for q in ("D", "qe"):
        vals = [mu[k][q] for k in "RBC"]
        if not all(math.isfinite(v) and v > 0 for v in vals):
            return {"control": "INCONCLUSIVE", "control_reason": f"R, B, C not all positive for {q}",
                    "control_by_quantity": None, "even_qe": "INCONCLUSIVE", "even_D": "INCONCLUSIVE",
                    "replication_required": None}
        a, b = resp[q]["base_vs_original"], resp[q]["twins_vs_base"]
        ctl[q] = {"base_vs_original": a, "twins_vs_base": b, "passed": abs(a) < CONTROL_TOL and abs(b) < CONTROL_TOL}
        ok = ok and ctl[q]["passed"]
    out = {"control": "HIT" if ok else "MISS", "control_reason": None, "control_by_quantity": ctl}
    rep = {}
    for q in ("qe", "D"):
        e = resp[q]["even"]
        out[f"even_{q}"] = ("HIT" if e < EVEN_THRESHOLD else "MISS") if ok else "INCONCLUSIVE"
        below = [mu[k][q] < mu["B"][q] for k in "PM"]
        rep[q] = bool(e < EVEN_THRESHOLD and sum(below) == 1)
    out["replication_required"] = rep          # mean crosses -5 % with only one sign below B
    return out


def score(R, runs):
    """R: (abs steps, z); runs: {arm: z with local steps}.  Pure given the arrays."""
    loc = np.arange(SPLIT, END + 1, dtype=np.int64)
    series = {"R": R}
    series.update({LABEL[a]: (loc, runs[a]) for a in ARMS})
    win = {"primary": PRIMARY, "half_1": HALVES[0], "half_2": HALVES[1], "early": EARLY}
    out = {}
    for name, (lo, hi) in win.items():
        mu = {k: means(z, st, lo, hi) for k, (st, z) in series.items()}
        resp = responses(mu)
        out[name] = {"steps": [lo, hi], "n": hi - lo, "means": mu, "responses": resp}
    out["primary"]["verdicts"] = verdicts(out["primary"]["means"], out["primary"]["responses"])
    return out


def finite(o):
    return t172.finite(o)


def analyse(root):
    ref = reference(root)
    runs = load_arms(root, ref)
    s = score((ref["steps"], ref["z"]), {a: r["z"] for a, r in runs.items()})
    m0 = runs[ARMS[0]]["meta"]
    return finite({
        "test": "T-185", "what": __doc__.strip().splitlines()[0],
        "prediction": "|B/R-1| and |C/B-1| < 3% for D and qe; even ((P+M)/2-B)/B < -5% for qe and separately D; "
                      "strict; INCONCLUSIVE responses if the control fails",
        "verdicts": s["primary"]["verdicts"],
        "header": m0["header"],
        "arms": {a: {"label": LABEL[a], "series_sha256": r["meta"]["series_sha256"], "devices": r["meta"]["devices"],
                     "n_ion": r["meta"]["config"]["n_ion"], "start": r["meta"]["start"],
                     "w2_initial": {k: float(r["z"][k][0]) for k in ("w2i", "w2e")},
                     "spectrum": r["spectrum"] or None,
                     "path": f"logs/t185/{a}/series.npz"} for a, r in runs.items()},
        "original": {"series_sha256": ref["meta"]["series_sha256"], "w2_at_split": ref["w2_split"]},
        "windows": s, "descriptive": ["half_1", "half_2", "early"],
        "definitions": {"D": "(gi + ge)/0.4", "electric": "total - magnetic (geb, qeb)",
                        "reduced": "qe - ge", "even": "((P+M)/2 - B)/B.scale", "odd": "(P - M)/(2 B.scale)",
                        "scale": "shifts of qe-ge and qe parts use B.qe, ge parts B.ge; base_vs_original uses R"},
        "caveat": "one state, one perturbation direction, one draw; no pooled seeds; no calibration to a marker "
                  "count; not a heat-loss coefficient"})


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    a = ap.parse_args(argv)
    try:
        out = analyse(a.root)
    except Invalid as e:
        print(f"T-185: not ready: {e}; nothing written", file=sys.stderr, flush=True)
        return 2
    dst = a.root / "findings" / "t185_score.json"
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(out, indent=1, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(dst)
    v = out["verdicts"]
    print("T-185 control", v["control"], "even qe", v["even_qe"], "even D", v["even_D"], flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
