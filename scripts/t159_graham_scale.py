# Requires Graham2022 Figure5data.mat (not distributed).
"""T-159. Check whether Graham 2022 Fig. 5b retains the dimensional density length.
Save SOURCE as logs/t159_figure5.mat. Run this script on the CPU via scripts/launch.py.
The source contains event summaries. No spacecraft time series are reconstructed.
"""
import hashlib
import io
import json
from pathlib import Path

import numpy as np
from scipy.io import loadmat

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ("https://raw.githubusercontent.com/danbgraham/anomres/"
          "2ecd40aafe336b12782d9edf91c4835ad7421e01/data/Figure5data.mat")
SHA256 = "d247d179652aa77fa1aae923f857ed9e6897e763dea61cb2dcdda2ec689f8ae6"


def lengths_km(diffusion_m2_s, normal_km_s):
    """Equations 6 and 7 share a numerator at the peak. Retain the observed sign."""
    d, v = np.asarray(diffusion_m2_s, float), np.asarray(normal_km_s, float)
    if d.shape != v.shape or not np.isfinite(d).all() or not np.isfinite(v).all() or np.any(v == 0):
        raise ValueError("Need paired finite values and nonzero velocities")
    return -d / (1e6 * v)


def summarise(data):
    d, v = data["Dperp"], data["VNanom"]
    valid = np.isfinite(d) & np.isfinite(v) & (v != 0)
    lengths = lengths_km(d[valid], v[valid])
    if lengths.size == 0:
        raise ValueError("No usable pairs")
    times = data["datetime"]
    return {
        "test": "T-159", "source": SOURCE, "sha256": SHA256, "fields": sorted(data),
        "count": int(d.size), "finite_pairs": int(valid.sum()),
        "positive_D_negative_V": int(np.sum((d > 0) & (v < 0) & valid)),
        "negative_V_total": int((v < 0).sum()),
        "unpaired_utc": times[~valid].tolist(),
        "D_m2_s_range": [float(d[valid].min()), float(d[valid].max())],
        "normal_velocity_km_s_range_paired": [float(v[valid].min()), float(v[valid].max())],
        "Ln_km_min_q1_median_q3_max": np.percentile(lengths, [0, 25, 50, 75, 100]).tolist(),
        "Ln_km_by_utc": dict(zip(times[valid].tolist(), lengths.tolist())),
        "note": "Signed scale from a common covariance at peak flow. Selected events, no imputation. "
                "Times can cluster. No independent error propagation."
    }


def main():
    contents = (ROOT / "logs" / "t159_figure5.mat").read_bytes()
    if hashlib.sha256(contents).hexdigest() != SHA256:
        raise ValueError("Expected the pinned Figure5data.mat")
    data = loadmat(io.BytesIO(contents), simplify_cells=True)["Figure5data"]
    summary = summarise(data)
    output = json.dumps(summary, indent=2, allow_nan=False)
    (ROOT / "findings" / "t159_graham_scale.json").write_text(output + "\n", encoding="utf-8")
    print(output)


if __name__ == "__main__":
    main()
