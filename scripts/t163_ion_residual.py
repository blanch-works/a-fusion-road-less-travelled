"""N09 T-163. Measure Opus's quadratic ion residual on saved T-157 windows."""
from pathlib import Path
import json
import numpy as np
import t157_saved_flux as base

OFFSET = 1.24e-5
LOW = "S2|d0.2|m64"
HIGH = "S2|d0.2|m512"


def residual(t, w2, gi, qe, d, kappa, window):
    """Integrate on the exact boundaries, interpolating to the two ends only."""
    lo, hi = window
    if not (t[0] <= lo < hi <= t[-1]) or not np.all(np.diff(t) > 0):
        raise ValueError("window outside valid history")
    x = np.r_[lo, t[(t > lo) & (t < hi)], hi]
    if len(x) < 16:
        raise ValueError("short window")
    source = np.interp(x, t, 2*d*(gi-kappa*qe))
    integral = np.r_[0., np.cumsum(np.diff(x)*(source[:-1]+source[1:])/2)]
    y = np.interp(x, t, w2) - integral
    return {"endpoint": float((y[-1]-y[0])/(hi-lo)), "slope": float(np.polyfit(x, y, 1)[0])}


def analyse(root):
    rows, histories = base.load(root)
    old = json.loads((root / "findings/t157_saved_flux.json").read_text(encoding="utf-8"))
    wins = {"whole": old["common_window"], **old["thirds"]}
    results = {}
    for key in base.RUNS:
        row, z = rows[key], histories[key]
        if row["tau"] != 1 or row["kappa_b"] != .15 or row["d"] != .2:
            raise ValueError(key)
        results[key] = {label: residual(z["t"], z["w2i"], z["gi"], z["qe"],
                                         row["d"], row["kappa_b"], w) for label, w in wins.items()}
    contrast = {label: {m: results[LOW][label][m]-results[HIGH][label][m]
                        for m in ("endpoint", "slope")} for label in wins}
    return dict(test="T-163", windows=wins, offset=OFFSET, runs=results, low_minus_high=contrast,
                definition="R_i = rate of <wi^2> - 2d(Gamma_i - kappa_B Qe), tau=1. "
                           "Raw R_i, before subtracting offset. Proxy only. Units Omega_i.")


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    result = analyse(root)
    (root / "findings/t163_ion_residual.json").write_text(
        json.dumps(result, allow_nan=False, indent=2)+"\n", encoding="utf-8")
    for key, row in {**result["runs"], "64-512": result["low_minus_high"]}.items():
        print(key, "whole, thirds x1e5:", [[round(1e5*v, 3) for v in a.values()] for a in row.values()])
