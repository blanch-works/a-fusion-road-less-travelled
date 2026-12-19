"""T-220. Post hoc persistence check on the existing T-218 record, no new draw."""
from pathlib import Path
import hashlib
import json
import math

import numpy as np
import t218_score
from t194_score import agree


ROOT = Path(__file__).resolve().parents[1]
N = 344
SUMS = ("S_particle", "S_anchor")


def read_ion(root, saved):
    arrays = {}
    for name, keys in (("series", ("t", "W", "qe", "qeb")), ("diagnostics", ("particle", "anchor"))):
        path = root / "logs/t214/seed2" / (name + ".npz")
        with path.open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != saved["runs"]["J"][name + "_sha256"]:
                raise ValueError(name + " changed")
            f.seek(0)
            with np.load(f, allow_pickle=False) as data:
                np.testing.assert_array_equal(data["step"], 87 * np.arange(2001))
                arrays.update({k: data[k] for k in keys})
    arrays["qe_E"] = arrays["qe"] - arrays["qeb"]
    for key in ("particle", "anchor"):
        arrays["S_" + key] = arrays["qe"] + arrays[key]
    return arrays


def window(a, start):
    def means(i, n):
        return {k: math.fsum(v[i:i+n]) / n for k, v in a.items() if k != "t"}

    stop = start + N
    if start < 0 or stop > len(a["t"]):
        raise ValueError("incomplete span")
    blocks = [means(i, N // 8) for i in range(start, stop, N // 8)]
    full = means(start, N)
    for k, v in full.items():
        np.testing.assert_allclose(math.fsum(b[k] for b in blocks) / 8, v, rtol=1e-12, atol=1e-18)
    return dict(samples_inclusive=[start, stop - 1], times=[float(a["t"][i]) for i in (start, stop-1)],
                means=full, blocks=blocks)


def analyse(root):
    source = (root / "findings/t218_seed2.json").read_bytes()
    saved = json.loads(source)
    changed = agree(t218_score.score(root), saved)
    if changed:
        raise ValueError(f"T-218 changed at {changed[0]}")
    a = read_ion(root, saved)
    primary = saved["primary"]
    bounds = primary["windows"]["J"]
    lo, hi = bounds["window"]
    ix = np.flatnonzero((a["t"] >= lo) & (a["t"] <= hi))
    end = len(a["t"]) - N
    if len(ix) // 8 * 8 != N or bounds["n_samples_used"] != N or ix[-1] >= end:
        raise ValueError("age span or overlap")
    age, tail = window(a, int(ix[0])), window(a, end)
    ratios = {}
    for k in SUMS:
        baseline = primary["arms"]["W"]["energy"][k]
        np.testing.assert_allclose(age["means"][k], primary["arms"]["J"]["energy"][k],
                                   rtol=1e-12, atol=1e-18)
        if baseline <= 0:
            raise ValueError("non-positive control")
        ratio = tail["means"][k] / baseline
        ratios[k] = dict(W_age=baseline, tail_over_W_age=ratio, verdict="HIT" if ratio < .10 else "MISS")
    return dict(test="T-220", t218_sha256=hashlib.sha256(source).hexdigest(), age=age, tail=tail,
                late_below_tenth_of_W=ratios, note="Post hoc on one J trajectory. W at matched age only. "
                "Blocks are consecutive and correlated. No stationary state assumed.")


if __name__ == "__main__":
    result = analyse(ROOT)
    target = ROOT / "findings/t220_ion_tail.json"
    tmp = target.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf8")
    tmp.replace(target)
    print(result["late_below_tenth_of_W"])
