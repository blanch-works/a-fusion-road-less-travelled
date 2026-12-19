"""T-202. Compare the actual parent span with T-200, then all equal spans. CPU via launch.py."""
from pathlib import Path
import json
import math
import hashlib

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
FIRST, STOP, SPLIT = 488, 768, 56637 // 87


def windows(x):
    x = np.asarray(x, dtype=float)
    if x.shape != (STOP-FIRST,) or not np.all(np.isfinite(x)):
        raise ValueError("bad window input")
    # Each span contains 20 intervals. Endpoint weights are half the interior weights.
    return np.convolve(x, np.r_[.5, np.ones(19), .5]/20, mode="valid")


def signed(particle, anchor):
    p, a = windows(particle), windows(anchor)
    i = SPLIT-FIRST
    counts = {f"particle_{sp}_anchor_{sa}":int(((p*ip>0)&(a*ia>0)).sum())
              for ip,sp in ((1,"up"),(-1,"down")) for ia,sa in ((1,"up"),(-1,"down"))}
    n = int(((p*a)<0).sum())
    return dict(counts=counts, n=len(p), zero=len(p)-sum(counts.values()), opposite=n,
                opposite_over_tenth="HIT" if 10*n>len(p) else "MISS",
                original_span=dict(particle=float(p[i]), anchor=float(a[i])),
                ranges={k:[float(min(x)),float(max(x))] for k,x in (("particle",p),("anchor",a))})


def check_parent(parent, sparse):
    return ("HIT" if parent["particle"]>0>parent["anchor"] and all(
        abs(parent[k]-sparse[k])<=.1*abs(sparse[k]) for k in ("particle","anchor")) else "MISS")


def score(root=ROOT):
    results = {}
    hashes = {}
    for seed in (1,2):
        raw = (root/f"findings/t198_seed{seed}.json").read_bytes()
        pair = json.loads(raw)
        if pair["seed"] != seed or pair["test"] != "T-198":
            raise ValueError("wrong pair")
        hashes[str(seed)] = hashlib.sha256(raw).hexdigest()
        runs = {}
        for label, number in (("H",194), ("W",198)):
            src = root/f"logs/t{number}/seed{seed}/diagnostics.npz"
            with src.open("rb") as f:
                if hashlib.file_digest(f, "sha256").hexdigest()!=pair["runs"][label]["diagnostics_sha256"]:
                    raise ValueError("archive changed")
                f.seek(0)
                with np.load(f, allow_pickle=False) as z:
                    np.testing.assert_array_equal(z["step"], np.arange(1001)*87)
                    runs[label] = {k:z[k][FIRST:STOP] for k in ("particle","anchor")}
            for k, a in runs[label].items():
                if not math.isclose(a.mean(), pair["primary"]["diagnostics"][label][k]["mean"], rel_tol=1e-12):
                    raise ValueError("parent mean mismatch")
        result = signed(**{k:runs["W"][k]-runs["H"][k] for k in runs["H"]})
        if seed == 1:
            raw = (root/"findings/t200_score.json").read_bytes()
            hashes["t200"] = hashlib.sha256(raw).hexdigest()
            replay = json.loads(raw)
            if replay["window"]["first"] != SPLIT*87 or replay["window"]["last"] != (SPLIT+20)*87:
                raise ValueError("wrong replay span")
            result["parent_agrees"] = check_parent(result["original_span"],replay["responses"]["r1"]["sparse"])
        results[str(seed)] = result
    return dict(test="T-202", input_hashes=hashes, draws=results,
                scope="Overlapping 20-interval spans of archived samples. No independent counts or dense whole-run balance.")


if __name__ == "__main__":
    report = score()
    path = ROOT/"findings/t202_ion_windows.json"
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    tmp.replace(path)
    print(report["draws"])
