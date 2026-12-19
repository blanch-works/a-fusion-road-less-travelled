"""Independent read-only audit after T-272/273 scoring. No solver or scorer imports.

Through launch.py on the CPU slot, allow 30 s. Use --preflight before completion
or --arm W / --arm H (both arms) after the corresponding score exists.
"""
import argparse
from c17_batches import commit, encode
from hashlib import file_digest
import json
from math import fsum, isclose, log, sqrt
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
LIVE = ROOT / "logs/t272"
ARCHIVE = Path("<mirror>/t272")


def require(condition, label):
    if not condition:
        raise ValueError(label)


def sha(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def sources(table):
    require({"scripts/t272_strip.py", "lhd_box2d.py", "t191_counts.py",
             "t191_diag.py", "findings/t272_modes.json"} <= table.keys(), "missing source")
    for key, expected in table.items():
        prefix = "" if "/" in key else ("src/opentrap" if key == "lhd_box2d.py"
                  else "findings" if key.endswith(".json") else "scripts")
        require(sha(ROOT / prefix / key) == expected, key)


def lattice(cfg):
    require((cfg["nx"], cfg["ny"], cfg["zero_ky0"], cfg["k_cut_frac"],
             cfg["k_cut_abs"], cfg["modes"]) == (96, 768, False, 2/3, None, None)
            and isclose(cfg["ly"]/cfg["lx"], 768/96, rel_tol=1e-14), "grid")
    # Equal cell spacing, circular 2/3 cutoff. Count integer lattice points
    # exactly, retaining the positive x half plane with signed FFT y ordering.
    modes = [(x, y) for y in (*range(384), *range(-384, 0)) for x in range(49)
             if 0 < (8*x)**2 + y**2 <= 256**2]
    require([modes.index((0, m)) for m in (17, 21)] == [544, 672], "target columns")
    return modes


def gate(w, t, amplitude):
    peak = max(range(len(w)), key=w.__getitem__)
    growth = log(float(w[peak])/float(min(w[:peak]))) if peak else None
    power = [float(a.real)**2 + float(a.imag)**2 for a in amplitude]
    early = fsum(power[:21])/21
    largest = max((fsum(power[k-4:k+1])/5 for k in range(4, peak+1)), default=None)
    ratio = largest/early if early > 0 and largest is not None else None
    idx = [i for i, time in enumerate(t) if t[peak]+30 <= time <= t[peak]+130]
    idx = idx[:len(idx)//8*8] if t[-1] >= t[peak]+130 and len(idx) >= 16 else []
    return peak, growth, ratio, idx


def audit(arm, saved):
    folder = LIVE / arm
    mirror = ARCHIVE / arm / "completed"
    meta = read(folder / "run.json")
    state = read(folder / "state.json")
    end = read(folder / "terminal.json")
    start = meta["matched_start"]
    require(meta["test"] == {"W":"T-272","H":"T-273"}[arm] and
            meta["complete"] and state["complete"] and state["matched_start"] == start and
            start["passed"] and start["experiment"] == "T-272/273" and start["arm"] == arm and
            meta["n_steps"] == end["step"] == 87000 and meta["sources"] == state["header"]["sources"],
            "run identity")
    sources(meta["sources"])
    files = {"series.npz": meta["series_sha256"], "diagnostics.npz": meta["diagnostics_sha256"],
             "terminal.npz": end["sha256"], "run.json": end["run_sha256"],
             "state.json": sha(folder/"state.json"), "terminal.json": sha(folder/"terminal.json"),
             f"start/initial-{start['arrays_sha256']}.npz": start["arrays_sha256"]}
    for name, digest in files.items():
        require(sha(folder/name) == digest == sha(mirror/name), (arm, name))
    for key in ("diagnostics_sha256", "series_sha256"):
        require(saved[key] == meta[key], key)
    modes = lattice(meta["config"])
    m = 21 if arm == "W" else 17
    col = modes.index((0, m))
    with np.load(folder/"series.npz") as z, np.load(folder/"diagnostics.npz") as d:
        steps = np.arange(1001)*87
        require(np.array_equal(z["step"], steps) and np.array_equal(d["step"], steps), "steps")
        t = z["t"]
        np.testing.assert_allclose(t, steps * (0.2/sqrt(3670.48)), rtol=1e-12, atol=1e-14)
        n = d["ni"]
        require(n.shape == (1001, len(modes)), "mode count")
        peak, growth, ratio, idx = gate(z["W"], t, n[:, col])
        dev = saved["primary"]["development"]
        vis = saved["visibility"][f"m{m}"]
        require(dev["index_peak"] == peak and dev["covered"] == bool(idx)
                and vis["column"] == col, "development or visibility")
        for value, check in [(growth, dev["ln_growth"]), (ratio, vis["ratio"])]:
            require(value == check or (None not in (value, check) and
                    isclose(value, check, rel_tol=2e-6, abs_tol=1e-13)), "growth or power")
        new = [gate(z["W"],t,n[:,modes.index((0,j))])[2] for j in range(1,5)]
        if arm == "W":
            band = d["qe_E_my"][125:175]+d["qe_B_my"][125:175]+d["qi_my"][125:175]
            share = float(np.abs(band[:,1:5]).sum()/np.abs(band).sum())
            require(share >= .05 and isclose(read(folder/"screen_pass.json")["share"], share),
                    "early band share")
        sums = {}
        for clock, indices in [("primary", idx), ("fixed", list(range(488, 768)))]:
            if not indices:
                require(saved[clock]["summary"] is None, "uncovered")
                continue
            for moment in ("particle", "anchor"):
                flux = fsum(z["qe"][indices].astype(float) + d[moment][indices].astype(float))/len(indices)
                require(isclose(flux, saved[clock]["summary"]["S"][moment],
                                rel_tol=1e-9, abs_tol=1e-14), (clock, moment))
                sums[clock, moment] = flux
    ok = bool(idx and growth is not None and growth >= 6 and ratio is not None
              and ratio >= 100 and (arm == "H" or any(v is not None and v>=100 for v in new))
              and sums["primary", "particle"] > 0)
    require(saved["gate"]["passed"] == ok, "arm decision")
    print(arm, "peak step", 87*peak, "ln growth", growth, "target power ratio", ratio,
          "covered", bool(idx), "S", sums, "passed", ok)
    return ok, sums


def main():
    parser = argparse.ArgumentParser()
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--arm", choices=["W", "H"])
    group.add_argument("--preflight", action="store_true")
    args = parser.parse_args()
    if args.preflight:
        state = read(LIVE/"W/state.json")
        sources(state["header"]["sources"])
        modes = lattice(state["header"]["config"])
        digest = state["matched_start"]["arrays_sha256"]
        require(sha(LIVE/f"W/start/initial-{digest}.npz") == digest, "original start")
        t = np.arange(1001)*.2
        w = np.ones(len(t))
        w[100] = 1000
        a = np.ones(len(t), complex)
        a[96:101] = 10j
        a[101:] = 100
        p, g, r, idx = gate(w, t, a)
        require((p, r, len(idx)) == (100, 100, 496) and g > 6, "synthetic boundary")
        w[950] = 2000
        require(not gate(w, t, a)[3], "synthetic late peak")
        print("Sources, original W start, modes and synthetic tests passed", len(modes))
        return
    score = ROOT/"findings"/("t272_W.json" if args.arm == "W" else "t272_pair.json")
    doc = read(score)
    def record(passed):
        folder = LIVE/args.arm
        data = encode(dict(passed=passed, score_sha256=sha(score), run_sha256=sha(folder/"run.json"),
                           checker_sha256=sha(Path(__file__))))
        commit(ARCHIVE/args.arm/score.name, score.read_bytes())
        commit(ARCHIVE/args.arm/"audit.json",data)
        commit(folder/"audit.json",data)
    good, w = audit("W", doc["W"])
    if args.arm == "W":
        require(good == doc["H_launch_allowed"], "H decision")
        record(good)
        print("H gate", good)
        return
    other, h = audit("H", doc["H"])
    verdict = "INCONCLUSIVE"
    if good and other:
        ratio = w["primary", "particle"]/h["primary", "particle"]
        require(isclose(ratio, doc["forecast"]["ratio"], rel_tol=1e-9), "pair ratio")
        verdict = "HIT" if ratio < .9 else "MISS"
    require(verdict == doc["forecast"]["verdict"], "forecast")
    record(good and other)
    print("Pair", verdict)


if __name__ == "__main__":
    main()
