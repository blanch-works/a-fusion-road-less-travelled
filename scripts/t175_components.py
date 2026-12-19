"""T-175 components: electric/magnetic parts and signed effect contrasts of the species factorial (offline, numpy only).

Descriptive supplement to scripts/t175_species_score.py (the authority).  No scoring, no forecasts, no pooling and no
confidence or uncertainty claims.  Order: the authority's analyse(root, ion_only) must pass and match the saved score
(findings/t175_ion_only.json with --ion-only, else findings/t175_species_score.json): T-175 series SHA-256, control
keys, primary means of D, qe, qi, qe - ge for every cell and the secondary post means (I/E from the score's posts, A/B
from its recomputed T-169 posts), relative 1e-12.  Only then are ge, qe, gi, qi, geb and qeb read from the same
archives (logs/t175/<combo>/series.npz, hash as recorded; logs/t145_series/<key>.npz for A and B, hash and
magnetic means from T-176), and gi, ge, qi, qe (and T-175 geb, qeb) must equal the authority's arrays exactly. Values used
must be 1D, aligned with t and finite.

Per cell: means of D = (gi + ge)/0.4, ge, qe, qi and the reduced moment qe - ge, with electric (total - db part) and
magnetic (geb, qeb) parts for ge, qe and qe - ge; additive closure electric + magnetic = total checked to 1e-12 of the
sample scale.  Signed contrasts per quantity and part: I - A, B - A; with both runs also E - A, B - E, B - I,
B - I - E + A, ion equal-order average 0.5((I - A) + (B - E)) and electron 0.5((E - A) + (B - I)).

Primary: steps 488 x 87 .. 767 x 87 (280 samples).  Window sensitivity (primary only): leave out each of the eight
contiguous 35-sample spans, the same span for all cells together, and report min/max of the signed contrasts of D, qe
and qe - ge.  Secondary: the score's post-peak windows, peak + [30, 130], first 8 x floor(n/8) samples (the 8-block
trim of t157_saved_flux.blocks).

--ion-only: I only, findings/t175_ion_components.json.  Default: I and E, findings/t175_components.json.  Atomic.

    pythonw scripts/launch.py --slot cpu --name "T-175 components" --expect-seconds 60 -- scripts/t175_components.py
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
import t175_species_score as sc

Invalid = sc.Invalid
TOL = 1e-12
CLOSE = 1e-12
N_DROP = 8
DROP_LEN = sc.N_SPAN // N_DROP                          # 35
KEYS = ("t", "gi", "ge", "qi", "qe", "geb", "qeb")
SPLIT = ("ge", "qe", "qe_minus_ge")
PARTS = ("electric", "magnetic", "total")
ORDER = ("D", "ge", "qe", "qi", "qe_minus_ge")
SENSITIVITY = ("D", "qe", "qe_minus_ge")
assert DROP_LEN * N_DROP == sc.N_SPAN


def close(a, b):
    return (isinstance(a, (int, float)) and isinstance(b, (int, float)) and np.isfinite(a) and np.isfinite(b)
            and abs(a - b) <= TOL * max(abs(a), abs(b), 1e-300))


# ------------------------------------------------------------------------------------------------- inputs

def check_saved(root, fresh, ion_only):
    p = root / "findings" / ("t175_ion_only.json" if ion_only else "t175_species_score.json")
    if not p.exists():
        raise Invalid(f"saved score {p.name} not found")
    raw = p.read_bytes()
    try:
        saved = json.loads(raw.decode("utf-8"))
    except ValueError as e:
        raise Invalid(f"saved score unreadable: {e}") from e
    labels = ("A", "B", "I") if ion_only else ("A", "B", "I", "E")
    try:
        if saved.get("test") != "T-175" or saved.get("interim_ion_only") is not bool(ion_only):
            raise Invalid("saved score is not this T-175 mode")
        if saved["controls"] != fresh["controls"] or set(saved["runs"]) != set(fresh["runs"]):
            raise Invalid("saved score controls or runs differ")
        for lab in fresh["runs"]:
            if saved["runs"][lab]["series_sha256"] != fresh["runs"][lab]["series_sha256"]:
                raise Invalid(f"saved score {lab} series_sha256 differs")
        sp, fp = saved["primary"]["means"], fresh["primary"]["means"]
        ss, fs = saved["secondary"], fresh["secondary"]
        for lab in labels:
            for k in sc.QUANTS:
                if not close(sp[lab][k], fp[lab][k]):
                    raise Invalid(f"saved primary {lab} {k} {sp[lab][k]!r} != fresh {fp[lab][k]!r}")
            pairs = [(ss["posts"][lab], fs["posts"][lab])]
            if lab in ("A", "B"):
                pairs.append((ss["original_reference_checks"][lab]["recomputed_post"],
                              fs["original_reference_checks"][lab]["recomputed_post"]))
            for a, b in pairs:
                if (a is None) != (b is None):
                    raise Invalid(f"saved post {lab} coverage differs")
                if a is not None and not all(close(a[k], b[k]) for k in sc.QUANTS):
                    raise Invalid(f"saved post means {lab} differ")
    except (KeyError, TypeError, AttributeError) as e:
        raise Invalid(f"saved score incomplete: {e}") from e
    return {"path": f"findings/{p.name}", "sha256": hashlib.sha256(raw).hexdigest()}


def read_archive(path):
    if not path.exists():
        raise Invalid(f"{path.name} not found")
    raw = path.read_bytes()
    try:
        with np.load(io.BytesIO(raw), allow_pickle=False) as z:
            missing = [k for k in KEYS if k not in z.files]
            if missing:
                raise Invalid(f"{path.name} lacks {missing}")
            a = {k: np.asarray(z[k]) for k in KEYS}
    except (OSError, ValueError, zipfile.BadZipFile) as e:
        raise Invalid(f"{path.name} unreadable: {e}") from e
    for k, v in a.items():
        if v.ndim != 1 or v.shape != a["t"].shape or v.dtype.kind not in "fiu":
            raise Invalid(f"{path.name}: {k} shape {v.shape} dtype {v.dtype} not aligned with t {a['t'].shape}")
    return {k: v.astype(np.float64) for k, v in a.items()}, hashlib.sha256(raw).hexdigest()


def load_cell(root, lab, run, key=None):
    """Same archive as the authority; returns arrays, steps, source record."""
    if key is None:
        rel = f"logs/t175/{run['combo']}/series.npz"
        a, digest = read_archive(root / rel)
        if digest != run["series_sha256"]:
            raise Invalid(f"{lab}: series hash differs from the authority")
        same = KEYS
    else:
        rel = f"logs/t145_series/{base.safe_name(key)}.npz"
        a, digest = read_archive(root / rel)
        same = ("t", "gi", "ge", "qi", "qe")
    for k in same:
        if not np.array_equal(a[k], np.asarray(run["g"][k], dtype=np.float64)):
            raise Invalid(f"{lab}: raw {k} differs from the authority's input")
    return a, np.asarray(run["steps"]), {"path": rel, "sha256": digest}


# ------------------------------------------------------------------------------------------------ compute

def cell_means(a, idx, lab, avg=np.mean):
    x = {k: a[k][idx] for k in KEYS[1:]}
    if any(not np.all(np.isfinite(v)) for v in x.values()):
        raise Invalid(f"{lab}: non-finite input in the window")
    q = sc.quantities(x)
    parts = {"ge": {"electric": x["ge"] - x["geb"], "magnetic": x["geb"], "total": x["ge"]},
             "qe": {"electric": x["qe"] - x["qeb"], "magnetic": x["qeb"], "total": x["qe"]},
             "qe_minus_ge": {"electric": (x["qe"] - x["qeb"]) - (x["ge"] - x["geb"]),
                             "magnetic": x["qeb"] - x["geb"], "total": q["qe_minus_ge"]}}
    m = {"D": {"total": float(avg(q["D"]))}, "qi": {"total": float(avg(q["qi"]))}}
    resid = {}
    for k, d in parts.items():
        m[k] = {c: float(avg(d[c])) for c in PARTS}
        scale = max(float(np.max(np.abs(v))) for v in d.values()) or 1.0
        r = abs(m[k]["electric"] + m[k]["magnetic"] - m[k]["total"])
        if r > CLOSE * scale:
            raise Invalid(f"{lab}: {k} closure residual {r!r}")
        resid[k] = r
    r = abs(m["qe"]["total"] - m["ge"]["total"] - m["qe_minus_ge"]["total"])
    if r > CLOSE * max(float(np.max(np.abs(x["qe"]))), float(np.max(np.abs(x["ge"])))):
        raise Invalid(f"{lab}: reduced closure residual {r!r}")
    return {k: m[k] for k in ORDER}, resid


def block_avg(v):
    """Mean of the 8 block means, as t157_saved_flux.block_mean (v already trimmed to 8 x floor(n/8))."""
    return float(np.mean(base.blocks(v)))


def contrasts(m, labels):
    out = {}
    for q in ORDER:
        out[q] = {}
        for c in m["A"][q]:
            A, B, I = m["A"][q][c], m["B"][q][c], m["I"][q][c]
            r = {"I_minus_A": I - A, "B_minus_A": B - A}
            if "E" in labels:
                E = m["E"][q][c]
                r.update(E_minus_A=E - A, B_minus_E=B - E, B_minus_I=B - I, B_minus_I_minus_E_plus_A=B - I - E + A,
                         ion_equal_order_average=0.5 * ((I - A) + (B - E)),
                         electron_equal_order_average=0.5 * ((E - A) + (B - I)))
            out[q][c] = r
    return out


def span_index(steps, lab):
    i0 = int(np.searchsorted(steps, sc.FIRST))
    idx = np.arange(i0, i0 + sc.N_SPAN)
    if idx[-1] >= len(steps) or not np.array_equal(steps[idx], np.arange(sc.FIRST, sc.LAST + 1, sc.CADENCE)):
        raise Invalid(f"{lab}: span not on the 87-step grid")
    return idx


def post_index(t, window, lab):
    t0, t1 = window
    sel = np.nonzero((t >= t0) & (t <= t1))[0]
    if len(sel) < 2 * base.N_BLOCKS:
        raise Invalid(f"{lab}: post window has {len(sel)} samples")
    return sel[: (len(sel) // base.N_BLOCKS) * base.N_BLOCKS]


def check_against(m, ref, lab, what):
    for k in sc.QUANTS:
        if not close(m[k]["total"], ref[k]):
            raise Invalid(f"{lab}: {what} {k} {m[k]['total']!r} != authority {ref[k]!r}")


def analyse(root, ion_only=False):
    root = Path(root)
    fresh = sc.analyse(root, ion_only=ion_only)
    saved = check_saved(root, fresh, ion_only)
    labels = ("I",) if ion_only else ("I", "E")
    cells = ("A", "B", *labels)
    ref = sc.reference(root)
    ctl = sc.controls(root)
    previous = sc.read_json(root / "findings" / "t176_drift_split.json", "T-176")
    runs = {lab: ctl[lab]["run"] for lab in ("A", "B")}
    runs.update({lab: sc.load_t175(root, lab, ref) for lab in labels})
    data, archives = {}, {}
    for lab in cells:
        key = ctl[lab]["key"] if lab in ("A", "B") else None
        a, steps, archives[lab] = load_cell(root, lab, runs[lab], key)
        if key is not None:
            source = sc.CONTROLS[lab]
            if previous["keys"][source] != key or previous["series_sha256"][source] != archives[lab]["sha256"]:
                raise Invalid(f"{lab}: control archive differs from T-176")
        data[lab] = (a, steps)

    idx = {lab: span_index(data[lab][1], lab) for lab in cells}
    m, resid = {}, {}
    for lab in cells:
        m[lab], resid[lab] = cell_means(data[lab][0], idx[lab], lab)
        check_against(m[lab], fresh["primary"]["means"][lab], lab, "primary")
        if lab in sc.CONTROLS:
            ref_parts = previous["means"][sc.CONTROLS[lab]]
            for q in ("ge", "qe"):
                if not close(m[lab][q]["magnetic"], ref_parts[q]["magnetic"]):
                    raise Invalid(f"{lab}: magnetic {q} differs from T-176")
    drops = []
    for j in range(N_DROP):
        keep = np.r_[0:j * DROP_LEN, (j + 1) * DROP_LEN:sc.N_SPAN]
        mj = {lab: cell_means(data[lab][0], idx[lab][keep], lab)[0] for lab in cells}
        drops.append(contrasts(mj, labels))
    sens = {q: {name: {"min": min(d[q]["total"][name] for d in drops), "max": max(d[q]["total"][name] for d in drops),
                       "by_dropped_span": [d[q]["total"][name] for d in drops]}
                for name in drops[0][q]["total"]} for q in SENSITIVITY}
    primary = {"span": fresh["primary"]["span"], "means": m, "closure_abs_residual": resid,
               "contrasts": contrasts(m, labels),
               "window_sensitivity": {"what": "leave out one of eight contiguous 35-sample spans (sample offsets "
                                              "35j .. 35j+34 of the 280), same span in every cell; totals only",
                                      "contrasts": sens}}

    fs = fresh["secondary"]
    posts = {lab: (fs["original_reference_checks"][lab]["recomputed_post"] if lab in ("A", "B") else fs["posts"][lab])
             for lab in cells}
    if any(p is None for p in posts.values()):
        secondary = {"means": None, "reason": "post window not covered: "
                                              + ", ".join(lab for lab in cells if posts[lab] is None)}
    else:
        sm, sres, used = {}, {}, {}
        for lab in cells:
            a = data[lab][0]
            pi = post_index(a["t"], posts[lab]["window"], lab)
            sm[lab], sres[lab] = cell_means(a, pi, lab, block_avg)
            check_against(sm[lab], posts[lab], lab, "post")
            used[lab] = {"window": posts[lab]["window"], "n_samples_used": int(len(pi))}
        secondary = {"what": "peak + [30, 130] from the score (A/B: saved T-169 peak), first 8 x floor(n/8) samples",
                     "windows": used, "means": sm, "closure_abs_residual": sres, "contrasts": contrasts(sm, labels),
                     "score_original_reference_mismatch": fs.get("original_reference_mismatch")}

    out = {"test": "T-175 components", "what": __doc__.strip().splitlines()[0], "interim_ion_only": bool(ion_only),
           "authority": "scripts/t175_species_score.py", "saved_score": saved, "archives": archives,
           "labels": fresh["labels"],
           "definitions": {"D": "(gi + ge)/0.4", "electric": "total - magnetic", "magnetic": "geb, qeb; qeb - geb",
                           "reduced": "qe_minus_ge = qe - ge"},
           "primary": primary, "secondary": secondary,
           "caveat": "descriptive only: no scoring, no forecasts, no pooling, no confidence or uncertainty claims; "
                     "span sensitivity is window sensitivity only; one draw at seed 1"}
    return sc.t172.finite(out)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    ap.add_argument("--ion-only", action="store_true", help="I only, against findings/t175_ion_only.json")
    a = ap.parse_args(argv)
    try:
        out = analyse(a.root, ion_only=a.ion_only)
        text = json.dumps(out, indent=1, allow_nan=False) + "\n"
    except (Invalid, ValueError, KeyError, TypeError) as e:
        print(f"T-175 components: not ready: {e}; nothing written", file=sys.stderr, flush=True)
        return 2
    dst = a.root / "findings" / ("t175_ion_components.json" if a.ion_only else "t175_components.json")
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(text, encoding="utf-8")
    tmp.replace(dst)
    c = out["primary"]["contrasts"]
    print("T-175 components I-A", {q: c[q]["total"]["I_minus_A"] for q in SENSITIVITY}, flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
