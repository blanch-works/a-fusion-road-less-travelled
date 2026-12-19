"""T-154 convergence table: the five d 0.2 runs of stage 2 (S2|d0.2 double, |f32, |box2, |m256, |fine) over their
common saturated window and its last third, from the series that scripts/t145_lhd_box.py saved
(logs/t145_series/<key>.npz: every stride-th diagnostic, stride = len // 1500), next to the own-window values of the
rows in findings/t145_lhd_box.json.

D = block mean of (Gamma_i + Gamma_e) / 2 over the window, over d, standard error from 8 blocks (as
lhd_box2d.saturated_stats); rms quantities averaged as squares.  The series are strided, so the own-window D recomputed
here from them (own_window_from_series) is shown beside the row's value as a check of the sampling.

    pythonw scripts/launch.py --slot cpu ... -- scripts/t154_convergence.py
writes findings/t154_convergence.json.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
ROWS = ROOT / "findings" / "t145_lhd_box.json"
SERIES = ROOT / "logs" / "t145_series"
OUT = ROOT / "findings" / "t154_convergence.json"
KEYS = ("S2|d0.2", "S2|d0.2|f32", "S2|d0.2|box2", "S2|d0.2|m256", "S2|d0.2|fine")
D_DRIFT = 0.2
COMMON = (122.4, 227.1)            # the overlap of the five saturated windows (orchestrator, 2026-12-11)
N_BLOCKS = 8
ROW_FIELDS = ("D", "D_err", "D_thirds", "phi_rms_eTe", "phi_rms_eTi", "dn_rms", "Q_i", "Q_i_err", "Q_e", "Q_e_err",
              "db_rms_sat", "ky_peak_phi2_rho_e", "ky_mean_phi2_rho_e", "ky0_energy_fraction", "markers_per_species",
              "ppc", "nx", "box_L", "box_mult", "n_wave", "k_cut_rho_e", "dt_lh", "sat_window", "t_end", "t_peak",
              "steady_last_third", "w2_i_max", "counts", "wall_s", "kernel_gamma", "box_gamma_linear", "flags")


def block_mean(x, n_blocks=N_BLOCKS):
    """Mean and block-averaged standard error (as opentrap.lhd_box2d.block_mean)."""
    x = np.asarray(x, dtype=float)
    if len(x) < 2 * n_blocks:
        return float(np.mean(x)), float("nan")
    m = len(x) // n_blocks
    b = x[: m * n_blocks].reshape(n_blocks, m).mean(axis=1)
    return float(np.mean(b)), float(np.std(b, ddof=1) / math.sqrt(n_blocks))


def window_stats(z, t0, t1):
    t = z["t"]
    sel = (t >= t0) & (t <= t1)
    n = int(np.count_nonzero(sel))
    out = {"window": [float(t0), float(t1)], "n_samples": n,
           "sample_spacing": float(np.median(np.diff(t[sel]))) if n > 1 else None}
    gm = 0.5 * (z["gi"][sel] + z["ge"][sel])
    m, e = block_mean(gm)
    out["D"], out["D_err"] = m / D_DRIFT, e / D_DRIFT
    for nm, k in (("Q_i", "qi"), ("Q_e", "qe")):
        m, e = block_mean(z[k][sel])
        out[nm], out[nm + "_err"] = m, e
    out["phi_rms_eTe"] = float(np.sqrt(np.mean(z["phi"][sel] ** 2)))
    out["dn_rms"] = float(np.sqrt(np.mean(z["dn"][sel] ** 2)))
    if "dbr" in z.files and len(z["dbr"]) == len(t):
        out["db_rms"] = float(np.sqrt(np.mean(z["dbr"][sel] ** 2)))
    return out


def diff(a, ea, b, eb):
    """a against the reference b: relative difference and difference in combined standard errors."""
    if b == 0 or not (np.isfinite(ea) and np.isfinite(eb)):
        return None
    return {"rel": (a - b) / b, "in_combined_se": (a - b) / math.sqrt(ea ** 2 + eb ** 2)}


def main():
    rows = json.loads(ROWS.read_text(encoding="utf-8"))["rows"]
    t0, t1 = COMMON
    last = (t1 - (t1 - t0) / 3.0, t1)
    out = {"test": "T-154", "what": __doc__.strip().splitlines()[0], "d": D_DRIFT, "common_window": list(COMMON),
           "last_third_of_common": list(last), "n_blocks": N_BLOCKS,
           "units": "D in rho_i^2 Omega_i; Q in n T_i rho_i Omega_i per marker as the box records them; phi_rms in "
                    "e phi / T_e (grid phi), dn_rms = rms delta n_i / n_0 (ion deposit over S)",
           "source": {"rows": str(ROWS.relative_to(ROOT)), "series": str(SERIES.relative_to(ROOT)) + "/<key>.npz"},
           "runs": {}}
    for key in KEYS:
        r = rows[key]
        f = SERIES / (key.replace("|", "_").replace("/", "-") + ".npz")
        z = np.load(f)
        own = r["sat_window"]
        ent = {"row": {k: r.get(k) for k in ROW_FIELDS},
               "precision": "single-precision grid (grid_fp32)" if r.get("switches", {}).get("grid_fp32") else "double",
               "series_file": str(f.relative_to(ROOT)), "series_t_end": float(z["t"][-1]),
               "own_window_from_series": window_stats(z, own[0], own[1]),
               "common": window_stats(z, t0, t1), "common_last_third": window_stats(z, *last)}
        out["runs"][key] = ent
    for ref in ("S2|d0.2", "S2|d0.2|f32"):
        tab = {}
        for key in KEYS:
            if key == ref:
                continue
            row = {}
            for w in ("common", "common_last_third"):
                a, b = out["runs"][key][w], out["runs"][ref][w]
                row[w] = {q: diff(a[q], a[q + "_err"], b[q], b[q + "_err"]) for q in ("D", "Q_i", "Q_e")}
                row[w]["phi_rms_eTe_rel"] = a["phi_rms_eTe"] / b["phi_rms_eTe"] - 1.0
            ra, rb = out["runs"][key]["row"], out["runs"][ref]["row"]
            row["own_window"] = {"D": diff(ra["D"], ra["D_err"], rb["D"], rb["D_err"])}
            tab[key] = row
        out[f"against_{ref.replace('|', '_')}"] = tab
    OUT.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    for key in KEYS:
        e = out["runs"][key]
        c, l3, ow = e["common"], e["common_last_third"], e["own_window_from_series"]
        print(f"{key:14s} row D {e['row']['D']:.4e} +- {e['row']['D_err']:.2e} | own(series) {ow['D']:.4e} | "
              f"common {c['D']:.4e} +- {c['D_err']:.2e} (n {c['n_samples']}) | last third {l3['D']:.4e} +- "
              f"{l3['D_err']:.2e} | phi {c['phi_rms_eTe']:.4f}", flush=True)
    print(f"wrote {OUT}", flush=True)


if __name__ == "__main__":
    main()
