"""T-157: saved flux, weight and spectrum diagnostics of the seven d 0.2 runs, and the T-155 scores.

Offline, numpy only, no runs.  Reads findings/t145_lhd_box.json (rows) and logs/t145_series/<key>.npz (the strided
series saved by scripts/t145_lhd_box.py).  Every required row and series must be on file and complete, otherwise the
script stops with exit code 2 and writes nothing.

Window: the intersection of the seven runs' own saturated windows with the T-154 common age [122.4, 227.1], whole and
in thirds of its length; means and standard errors from 8 blocks (T-154 convention).  Per run and window: D = <(Gi +
Ge)/2>/d; Gi, Ge, Qi, Qe; Qi - Gi and Qe - Ge with the paired SE of the difference series (at tau = 1 these are the
reduced perpendicular energy moments Q_perp - T Gamma, not a thermal conductivity); Qi/Gi, Qe/Ge (ratio of means,
linearised block SE); mean <w^2> by species and eps = (<w2i> + <w2e>)/2/ppc; the potential power share of
0 < |k_y| <= 14 rho_i^-1 over all nonzonal (k_y != 0) power, and the k_y = 0 fraction separately; |phi|^2 in a fixed
|k| band (TAIL_KRE, k rho_e) inside every run's cut, from the |k| bins weighted by their overlap with the band.

Scores: P155-1..4 (notes/t153_prediction.md) on the rows' own-window D and ripple_sat dn_e_rms_window against the
printed thresholds; P155-1/2 again on the common-window D (separately).  T-157 lab predictions (records/LAB_RECORD.md):
electron Qe/Ge within 0.25 of 1 at 256 and 512; relative change of the long-wave share from 128 single precision to
256 below 30 %.  Pearson r(D, long share) over all window thirds is descriptive only.

    pythonw scripts/launch.py --slot cpu --name "T-157 saved flux" --expect-seconds 60 -- scripts/t157_saved_flux.py
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

D_DRIFT = 0.2
AGE = (122.4, 227.1)                     # T-154 common age
N_BLOCKS = 8
KY_LONG = 14.0                           # rho_i^-1, the lattice long waves (Council 14 R2 brief, T-156 B)
TAIL_KRE = (0.70, 1.00)                  # k rho_e, high-|k| band; must lie inside every run's cut
M_D = 3670.48                            # as scripts/t145_lhd_box.py; rho_e = rho_i / sqrt(M_D)
RUNS = {"S2|d0.2": "128 double", "S2|d0.2|f32": "128 single", "S2|d0.2|box2": "box doubled",
        "S2|d0.2|m256": "256", "S2|d0.2|fine": "grid 1.5x finer", "S2|d0.2|m64": "64", "S2|d0.2|m512": "512"}
IX = ("IX|8mTorr", "IX|3mTorr", "IX|8mTorr|m256", "IX|3mTorr|m256")
P155 = {"P155-1": "D at 64 per cell below 7.0e-4",
        "P155-2": "D at 512 per cell in 0.87e-3 to 1.17e-3 (above: still rising; below: falling)",
        "P155-3": "8 mTorr in-window ripple at 256 is 0.8 to 1.5 times 7.79e-3",
        "P155-4": "3 mTorr in-window ripple at 256 is 0.8 to 1.5 times 1.887e-2"}


class Missing(Exception):
    pass


def safe_name(key):
    return key.replace("|", "_").replace("/", "-")


def blocks(x, n_blocks=N_BLOCKS):
    x = np.asarray(x, dtype=float)
    if len(x) < 2 * n_blocks:
        return None
    m = len(x) // n_blocks
    return x[: m * n_blocks].reshape(n_blocks, m).mean(axis=1)


def block_mean(x):
    """Mean and block-averaged SE (as opentrap.lhd_box2d.block_mean); SE nan below 16 samples."""
    b = blocks(x)
    if b is None:
        return float(np.mean(x)), float("nan")
    return float(np.mean(b)), float(np.std(b, ddof=1) / math.sqrt(len(b)))


def ratio(q, g):
    """Ratio of the same block means reported for q and g, with paired SE."""
    bq, bg = blocks(q), blocks(g)
    denom = float(np.mean(g if bg is None else bg))
    if not math.isfinite(denom) or denom == 0:
        raise Missing("undefined energy per net particle")
    r = float(np.mean(q if bq is None else bq) / denom)
    if bq is None:
        return r, float("nan")
    res = (bq - r * bg) / denom
    return r, float(np.std(res, ddof=1) / math.sqrt(len(res)))


def band_power(ks, kb_kre, band):
    """Sum of binned power over a |k| band, each bin weighted by its overlap fraction (uniform within the bin)."""
    lo, hi = kb_kre[:-1], kb_kre[1:]
    frac = np.clip((np.minimum(hi, band[1]) - np.maximum(lo, band[0])) / (hi - lo), 0.0, 1.0)
    return float(np.sum(ks * frac))


def stats(z, ppc, t0, t1):
    t = z["t"]
    sel = (t >= t0) & (t <= t1)
    n = int(np.count_nonzero(sel))
    if n < 2:
        raise Missing(f"window [{t0}, {t1}] holds {n} samples")
    g = {k: np.asarray(z[k], dtype=float)[sel] for k in ("gi", "ge", "qi", "qe", "w2i", "w2e")}
    out = {"window": [float(t0), float(t1)], "n_samples": n}
    m, e = block_mean(0.5 * (g["gi"] + g["ge"]))
    out["D"], out["D_err"] = m / D_DRIFT, e / D_DRIFT
    for k in ("gi", "ge", "qi", "qe"):
        out[k], out[k + "_err"] = block_mean(g[k])
    for s in ("i", "e"):
        out[f"q{s}_minus_g{s}"], out[f"q{s}_minus_g{s}_err"] = block_mean(g["q" + s] - g["g" + s])
        out[f"Q{s}_over_G{s}"], out[f"Q{s}_over_G{s}_err"] = ratio(g["q" + s], g["g" + s])
    out["w2i_mean"], out["w2e_mean"] = float(np.mean(g["w2i"])), float(np.mean(g["w2e"]))
    out["eps_half_sum_w2_over_ppc"] = 0.5 * (out["w2i_mean"] + out["w2e_mean"]) / ppc
    kys = np.asarray(z["kys"], dtype=float)[sel].mean(axis=0)
    ky = np.abs(np.asarray(z["ky"], dtype=float))
    nz = kys[1:].sum()
    long_ = (ky > 0) & (ky <= KY_LONG * (1 + 1e-9))
    out["long_share_nonzonal"] = float(kys[long_].sum() / nz) if nz > 0 else float("nan")
    out["ky0_fraction"] = float(kys[0] / kys.sum()) if kys.sum() > 0 else float("nan")
    ks = np.asarray(z["ks"], dtype=float)[sel].mean(axis=0)
    kb_kre = np.asarray(z["kb"], dtype=float) / math.sqrt(M_D)
    out["tail_phi2"] = band_power(ks, kb_kre, TAIL_KRE)
    out["tail_fraction"] = out["tail_phi2"] / float(ks.sum()) if ks.sum() > 0 else float("nan")
    eps = out["eps_half_sum_w2_over_ppc"]
    out["tail_over_eps"] = out["tail_phi2"] / eps if eps > 0 else None
    return out


def pearson(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 3 or np.std(x[ok]) == 0 or np.std(y[ok]) == 0:
        return float("nan")
    return float(np.corrcoef(x[ok], y[ok])[0, 1])


def verdict(ok):
    return "HIT" if ok else "MISS"


def score_p155(d64, d512, r8, r3):
    s2 = "within" if 0.87e-3 <= d512 <= 1.17e-3 else ("above (still rising)" if d512 > 1.17e-3 else "below")
    return {"P155-1": {"value": d64, "verdict": verdict(d64 < 7.0e-4)},
            "P155-2": {"value": d512, "band": s2, "verdict": verdict(s2 == "within")},
            "P155-3": None if r8 is None else {"value": r8, "ratio": r8 / 7.79e-3,
                                               "verdict": verdict(0.8 <= r8 / 7.79e-3 <= 1.5)},
            "P155-4": None if r3 is None else {"value": r3, "ratio": r3 / 1.887e-2,
                                               "verdict": verdict(0.8 <= r3 / 1.887e-2 <= 1.5)}}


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


def load(root):
    p = root / "findings" / "t145_lhd_box.json"
    if not p.exists():
        raise Missing(f"{p} not found")
    rows = json.loads(p.read_text(encoding="utf-8"))["rows"]
    series = {}
    for key in RUNS:
        r = rows.get(key)
        if r is None or r.get("complete") is not True or "D" not in r or "sat_window" not in r:
            raise Missing(f"row {key} missing, incomplete or without a saturated window")
        if r.get("d") != D_DRIFT or r.get("tau") != 1.0:
            raise Missing(f"row {key} has tau {r.get('tau')}, not 1")
        f = root / "logs" / "t145_series" / (safe_name(key) + ".npz")
        if not f.exists():
            raise Missing(f"series {f} not found")
        with np.load(f) as z:
            series[key] = {k: z[k] for k in ("t", "gi", "ge", "qi", "qe", "w2i", "w2e", "kys", "ky", "ks", "kb")}
        t = series[key]["t"]
        if len(t) < 2 or not np.all(np.diff(t) > 0):
            raise Missing(f"{key}: invalid times")
        start, end = r["sat_window"]
        if t[0] > start or t[-1] + 1.01 * np.median(np.diff(t)) < end:
            raise Missing(f"{key}: saved series does not cover its saturated window")
        if float(series[key]["kb"][-1]) / math.sqrt(M_D) < TAIL_KRE[1] - 1e-9:
            raise Missing(f"{key}: cut below the tail band {TAIL_KRE}")
    for key in IX:
        r = rows.get(key)
        if (r is None or r.get("complete") is not True or "ripple_sat" not in r
                or "dn_e_rms_window" not in r["ripple_sat"]):
            raise Missing(f"row {key} missing or without ripple_sat.dn_e_rms_window")
    return rows, series


def box_shares(root, key, row):
    """T-160, Fable RC-5. The saved ky spectrum already folds both signs."""
    path = root / "logs" / "t145_series" / (safe_name(key) + ".npz")
    if not path.exists() or "sat_window" not in row:
        raise Missing(f"{key}: missing spectrum or saturated window")
    start, end = row["sat_window"]
    with np.load(path) as z:
        t, spectrum = z["t"], z["kys"]
    if (len(t) < 2 or not np.all(np.diff(t) > 0) or t[0] > start
            or t[-1] + 1.01 * np.median(np.diff(t)) < end):
        raise Missing(f"{key}: incomplete spectrum history")
    sel = (t >= start) & (t <= end)
    power = spectrum[sel].sum(axis=0, dtype=float)
    if len(power) < 2 or not np.all(np.isfinite(power)) or np.any(power < 0) or power.sum() <= 0:
        raise Missing(f"{key}: invalid potential spectrum")
    zero, first = power[:2] / power.sum()
    return {"window": [start, end], "samples": int(sel.sum()), "ky0": float(zero),
            "ky1": float(first), "above_30_percent": bool(first > 0.30)}


def analyse(root):
    rows, series = load(root)
    t0 = max([AGE[0]] + [float(rows[k]["sat_window"][0]) for k in RUNS])
    t1 = min([AGE[1]] + [float(rows[k]["sat_window"][1]) for k in RUNS])
    if not t1 > t0:
        raise Missing(f"empty common window ({t0}, {t1})")
    h = (t1 - t0) / 3.0
    wins = {"whole": (t0, t1), "third1": (t0, t0 + h), "third2": (t0 + h, t0 + 2 * h), "third3": (t0 + 2 * h, t1)}
    runs = {}
    for key, label in RUNS.items():
        r = rows[key]
        ent = {"label": label, "ppc": r["ppc"], "row_D": r["D"], "row_D_err": r.get("D_err"),
               "row_sat_window": r["sat_window"]}
        for w, (a, b) in wins.items():
            ent[w] = stats(series[key], float(r["ppc"]), a, b)
        if ent["whole"]["n_samples"] < 2 * N_BLOCKS:
            raise Missing(f"{key}: {ent['whole']['n_samples']} samples in the common window, need {2 * N_BLOCKS}")
        runs[key] = ent
    rip = {k: rows[k]["ripple_sat"]["dn_e_rms_window"] for k in IX}
    own = score_p155(rows["S2|d0.2|m64"]["D"], rows["S2|d0.2|m512"]["D"], rip["IX|8mTorr|m256"],
                     rip["IX|3mTorr|m256"])
    cw = runs["S2|d0.2|m64"]["whole"]["D"], runs["S2|d0.2|m512"]["whole"]["D"]
    com = score_p155(cw[0], cw[1], None, None)
    com["m512_over_m256_minus_1"] = cw[1] / runs["S2|d0.2|m256"]["whole"]["D"] - 1.0
    sh128, sh256 = runs["S2|d0.2|f32"]["whole"]["long_share_nonzonal"], runs["S2|d0.2|m256"]["whole"]["long_share_nonzonal"]
    if not (sh128 > 0 and math.isfinite(sh256)):
        raise Missing("undefined long-wave share change")
    dshare = sh256 / sh128 - 1.0
    dD = runs["S2|d0.2|m256"]["whole"]["D"] / runs["S2|d0.2|f32"]["whole"]["D"] - 1.0
    qe = {k: runs[k]["whole"]["Qe_over_Ge"] for k in ("S2|d0.2|m256", "S2|d0.2|m512")}
    thirds = [(runs[k][w]["D"], runs[k][w]["long_share_nonzonal"]) for k in RUNS for w in ("third1", "third2", "third3")]
    out = {
        "test": "T-157", "what": __doc__.strip().splitlines()[0], "d": D_DRIFT, "age_window": list(AGE),
        "common_window": [t0, t1], "thirds": {w: list(v) for w, v in wins.items() if w != "whole"},
        "n_blocks": N_BLOCKS, "ky_long_rho_i": KY_LONG, "tail_band_k_rho_e": list(TAIL_KRE), "M_D": M_D,
        "units": "D in rho_i^2 Omega_i; gi, ge per marker in n rho_i Omega_i; qi, qe in n T_i rho_i Omega_i (energy "
                 "v^2/2, qe times tau as saved); q - g is Q_perp - T Gamma at tau = 1; |phi|^2 as the saved kys, ks",
        "runs": runs,
        "T160_own_window_phi2": {k: box_shares(root, k, rows[k]) for k in ("S2|d0.2|m64", "IX|3mTorr")},
        "ripple_dn_e_rms_window": rip,
        "scores_own_window": own,
        "scores_common_window": com,
        "lab_prediction_Qe_over_Ge": {"values": qe, "verdict": verdict(all(abs(v - 1.0) <= 0.25 for v in qe.values()))},
        "lab_prediction_long_share": {"share_128_single": sh128, "share_256": sh256, "rel_change": dshare,
                                      "D_rel_change": dD, "verdict": verdict(abs(dshare) < 0.30),
                                      "branch_test_motivated": bool(abs(dshare) >= 0.30 and dD * dshare > 0)},
        "pearson_r_D_long_share_thirds": pearson(*zip(*thirds)),
        "pearson_note": "descriptive only; 7 runs x 3 thirds pooled",
        "p155_text": P155,
    }
    return finite(out)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    a = ap.parse_args(argv)
    try:
        out = analyse(a.root)
    except Missing as e:
        print(f"T-157: not ready: {e}; nothing written", file=sys.stderr, flush=True)
        return 2
    dst = a.root / "findings" / "t157_saved_flux.json"
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(out, indent=1, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(dst)
    for key, e in out["runs"].items():
        w = e["whole"]
        print(key, " | ".join(f"{q} {w[q]}" for q in ("D", "D_err", "Qe_over_Ge", "long_share_nonzonal",
                                                       "ky0_fraction", "eps_half_sum_w2_over_ppc")), flush=True)
    for k, v in out["scores_own_window"].items():
        print(k, v["verdict"] if v else None, flush=True)
    print(f"wrote {dst}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
