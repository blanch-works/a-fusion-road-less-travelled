"""T-393. Exact one-sided calibration of two T-390 threshold multipliers.

Use the Rule W CPU launcher with --self-reporting. No held-out scoring in
this step. Both bounds must exist and be committed before that can begin.
"""
import math
from pathlib import Path
import sys
import time

import numpy as np
from scipy.special import gammainc

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import t390_straight_throat_dwell as dwell  # noqa: E402
from t390_straight_throat_dwell import ROOT, MIRROR, rate, require, read  # noqa: E402
from c17_batches import commit, checked, digest, encode, sources  # noqa: E402

PLAN = "43558f0951be74a78937871a8c55d2a01c484dcf"
PARENT = "85e825b4451d1c968831d5dd5acbd71f94c8c3ceade346ea98b3765ca65eb056"
BRIEF = "notes/t390_t392_reopening_tests.md"
OUT = ROOT/"findings/t393_straight_throat_bracket.json"
CACHE, BACKUP = ROOT/"logs/t393", MIRROR/"t393"


def even_rows(data):
    starts, labels, wall, times, peak = data
    fit, _ = rate.split_pairs(labels)
    return starts[fit], labels[fit], wall[fit], times, peak


class Training:
    """One energy, common clock on both sides, separate means per side and time."""

    def __init__(self, grid, energy, data, law, check):
        starts, labels, wall, times, peak = even_rows(data)
        self.k = law["kappa_s"][str(energy)]
        self.shape = law["shape"]
        args = rate.model(grid, starts, peak)
        up, down, inside, cells, nu = args
        require(np.all(inside[cells] == 1) and np.all(times > 0) and self.k > 0, "support conditions")
        self.solver = dwell.Dwell(*args, times, check)
        self.sides = [labels == name for name in rate.NEAR]
        # Staying in the initial cell for delta is sufficient to accumulate
        # k*delta. Choose delta <= one mean holding time to avoid underflow.
        jump = nu*(up+down)[np.arange(len(cells)), cells]
        require(np.all(np.isfinite(jump) & (jump >= 0)), "invalid holding rates")
        dt = np.minimum(times, 1/np.maximum(jump[:, None], 1.))
        lower = np.exp(-jump[:, None]*dt)*gammainc(self.shape, self.k*dt)
        self.rows = []
        for name, side in zip(rate.NEAR, self.sides):
            require(side.sum() == 128, "even pair roster")
            for j, t in enumerate(times):
                hits = int((wall[side] <= t).sum())
                self.rows.append(dict(energy_keV=energy, side=name, time_ms=float(t*1000),
                                      pairs=int(side.sum()), lost=hits, direct=hits/wall[side].size,
                                      base_no_jump_lower=float(lower[side, j].mean())))

    def means(self, scale):
        p = self.solver.loss(self.shape, self.k/scale)
        return np.concatenate([p[side].mean(axis=0) for side in self.sides])


def bound(kind, direct, base, predict):
    """Closest feasible threshold scale to unity. Exact endpoints before floating point."""
    require(kind in ("P", "O"), "unknown bound")
    sign = 1 if kind == "P" else -1
    impossible = np.flatnonzero(direct == (1 if kind == "P" else 0))
    if len(impossible):
        return dict(passed=False, scale=None, impossible_rows=impossible.tolist(),
                    reason="finite Erlang CDF strictly between zero and one at each positive time")

    def failures(p):
        return np.flatnonzero(sign*(p-direct) < 0)

    if not len(failures(base)):
        return dict(passed=True, scale=1., predicted=base.tolist(), active_rows=[])
    # Increasing distance from 1 improves feasibility, in opposite directions.
    lo, hi = 0., 1.
    while True:
        y = predict(math.exp(-sign*hi))
        if not len(failures(y)):
            break
        lo, hi = hi, 2*hi
        require(hi <= 32, "could not bracket interior root")
    while hi-lo >= 5e-10:
        mid = (lo+hi)/2
        if len(failures(predict(math.exp(-sign*mid)))):
            lo = mid
        else:
            hi = mid
    s, rejected = math.exp(-sign*hi), math.exp(-sign*lo)
    predicted = predict(s)
    active = failures(predict(rejected))
    require(not len(failures(predicted)) and len(active) and abs(rejected/s-1) < 1e-9,
            "one-sided bracket failure")
    return dict(passed=True, scale=s, rejected_scale=rejected, predicted=predicted.tolist(),
                active_rows=active.tolist())


def calibrate(grid, parent, check):
    law = parent["law"]
    require(law["shape"] == 3, "T-390 shape")
    decks = [Training(grid, e, rate.archived_data(e), law, check) for e in rate.ENERGIES]
    for e, deck in zip(rate.ENERGIES, decks):
        require(sum(r["lost"] for r in deck.rows[4::5]) == parent["calibration"][str(e)]["losses"],
                "T-390 training loss mismatch")
    rows = [row for deck in decks for row in deck.rows]
    direct = np.array([r["direct"] for r in rows])

    def predict(scale):
        return np.concatenate([deck.means(scale) for deck in decks])

    base = predict(1.)
    for i, row in enumerate(rows):
        require(0 < row["base_no_jump_lower"] <= base[i] < 1, "support check at unit scale")
        row.update(index=i, base=float(base[i]))
    results = {}
    for kind in ("P", "O"):
        result = bound(kind, direct, base, predict)
        if result["passed"]:
            result["kappa_s"] = {e: k/result["scale"] for e, k in law["kappa_s"].items()}
            for row, p in zip(rows, result.pop("predicted")):
                row[kind] = p
        results[kind] = result
        print(kind, result, flush=True)
    passed = all(b["passed"] for b in results.values())
    return dict(law=law, calibration_4x=rows, bounds=results, passed=passed,
                verdict="freeze both laws before validation" if passed else "unresolved, stop at calibration")


def run():
    import argparse
    from opentrap.runctl import RunReporter, Phase, PauseRequest, lower_priority
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-first", action="store_true", help="run the synthetic CPU tests before calibration")
    args = parser.parse_args()
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    t0 = time.monotonic()
    require(Path(MIRROR.anchor).is_dir(), "D mirror unavailable")
    tests = ROOT/"tests/test_t393_straight_throat_bracket.py"
    src = {**dwell.inputs(), **sources([HERE, dwell.OUT, tests])}
    require(src[dwell.OUT.relative_to(ROOT).as_posix()] == PARENT, "wrong T-390 result")
    parent = read(dwell.OUT)["fit"]
    # The chair added T-393 to the common brief after T-390.
    require(all(src[name] == h for name, h in parent["sources"].items() if name != BRIEF),
            "T-390 source or deck changed")
    manifest = dict(test="T-393", plan_commit=PLAN, sources=src, stage="calibration")
    ident = digest(encode(manifest))
    rep = RunReporter(title="T-393 threshold bounds", uses_gpu=False, workers=1, workers_max=1,
                      run_key="t393-calibration-"+ident[:12], artifacts={"score": OUT},
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]])
    rep.plan([Phase("Bounds", keys=["even pairs"], weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError

    try:
        check()
        if args.check_first:
            import pytest
            rep.set_activity("Synthetic checks")
            require(pytest.main(["-q", str(tests)]) == 0, "synthetic checks failed")
            check()
        rep.unit_started("Bounds", "even pairs")
        for root in (CACHE, BACKUP):
            commit(root/ident/"manifest.json", encode(manifest))
        local = CACHE/ident/"result.json"
        if local.exists():
            doc = read(local)
            require(doc["identity"] == ident, "stale result")
        else:
            before = time.process_time()
            result = calibrate(rate.grids()[4], parent, check)
            doc = dict(**checked(manifest), identity=ident, **result, cpu_seconds=time.process_time(),
                       calibration_cpu_seconds=time.process_time()-before,
                       elapsed_seconds=time.monotonic()-t0, gpu_seconds=0., held_out=None, blind=None, production=None)
            commit(local, encode(doc))
        check()
        commit(BACKUP/ident/"result.json", encode(doc))
        commit(OUT, encode(doc))
        rep.unit_done("Bounds", "even pairs")
    except InterruptedError:
        rep.close("paused", "Resume the short even-pair check")
        return 3
    except Exception as exc:
        rep.close("failed", str(exc))
        raise
    rep.close("finished", doc["verdict"])
    print(doc["verdict"], doc["cpu_seconds"], flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(run())
