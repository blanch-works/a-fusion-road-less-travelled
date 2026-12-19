"""Descriptive influence of omitting a paired age block from the verified T-209 result."""
import hashlib
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def summaries(qe, ge, particle, anchor):
    """Return the full-window values then eight omissions, each of 43 consecutive samples."""
    x = np.stack([qe, ge, particle, anchor])
    if x.shape != (4, 344) or not np.isfinite(x).all():
        raise ValueError("expected four finite 344-sample histories")
    blocks = x.reshape(4, 8, 43).mean(axis=2)
    all_blocks = blocks.sum(axis=1, keepdims=True)
    q, g, p, a = np.column_stack((all_blocks / 8, (all_blocks - blocks) / 7))
    if np.any(g <= 0):
        raise ValueError("nonpositive mean electron flux")
    return {"qe_plus_particle": q+p, "qe_plus_anchor": q+a, "qe_minus_ge_over_ge": (q-g)/g}


def load(root, score, label, run, peak):
    raw = {}
    for name, keys in (("series", ("step", "W", "qe", "ge")), ("diagnostics", ("step", "particle", "anchor"))):
        path = root / "logs" / run / "seed1" / (name + ".npz")
        with path.open("rb") as f:
            digest = hashlib.file_digest(f, "sha256").hexdigest()
        if score["runs"][label][name+"_sha256"] != digest:
            raise ValueError(f"{path} hash")
        with np.load(path, allow_pickle=False) as data:
            np.testing.assert_array_equal(data["step"], 87*np.arange(1001 if label == "H" else 1501))
            raw.update({key: data[key] for key in keys})
    if np.argmax(raw["W"]) != peak:
        raise ValueError("peak changed")
    # Independently select the first complete saved interval at least 30 after the peak.
    age = (raw["step"] - 87*peak) * (0.2/np.sqrt(3670.48))
    ix = np.flatnonzero((age >= 30) & (age <= 130))
    if len(ix) != 348:
        raise ValueError("age coverage")
    ix = ix[:344]
    np.testing.assert_array_equal(raw["step"][ix[[0,-1]]], score["primary"]["windows"][label]["steps"])
    out = summaries(*(raw[k][ix] for k in ("qe", "ge", "particle", "anchor")))
    for k, values in out.items():
        np.testing.assert_allclose(values[0], score["primary"]["energy"][k][label], rtol=1e-12)
    return out


def main():
    score = json.loads((ROOT/"findings/t209_seed1.json").read_bytes())
    if score["test"] != "T-209" or not score["primary"]["forecasts"]["gate"]["passed"]:
        raise ValueError("need passed T-209 gates")
    h = load(ROOT, score, "H", "t194", 362)
    w = load(ROOT, score, "W", "t209", 798)
    for k in h:
        if k == "qe_minus_ge_over_ge":
            v = w[k] - h[k]
        else:
            if min(h[k]) <= 0:
                raise ValueError("nonpositive reference")
            v = w[k]/h[k] - 1
        print(k, "full", v[0], "omissions", v[1:].tolist(), "range", min(v[1:]), max(v[1:]))


if __name__ == "__main__":
    main()
