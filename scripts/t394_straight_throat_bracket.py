"""T-394. Even-pair upper limits, then one-sided checks of both frozen laws.

Rule W CPU launcher with --self-reporting. Run calibrate --check-first, then
validate --after <pushed calibration commit>. No blind trace in either step.
"""
import argparse
import json
from pathlib import Path
import re
import subprocess
import sys
import time

import numpy as np
from scipy.special import betaincinv

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import t393_straight_throat_bracket as br  # noqa: E402
from t393_straight_throat_bracket import ROOT, MIRROR, dwell, rate, require, read  # noqa: E402
from c17_batches import checked, commit, digest, encode, sources  # noqa: E402

PLAN = "1ac9d35d8c4c671125bb5a07e451fb676f2cb6c6"
PARENT = "46a50154949eba42dbbff4a943c6f60982c75b41928df5230cd224a2a962ce8d"
OUT = ROOT/"findings/t394_straight_throat_bracket.json"
TESTS = ROOT/"tests/test_t394_straight_throat_bracket.py"
CACHE, BACKUP = ROOT/"logs/t394", MIRROR/"t394"


def upper(lost, n):
    """One start contributes the mean of two flags. Continue the beta quantile at half counts."""
    require(n > 0 and 0 <= lost <= 2*n, "invalid paired count")

    def limit(k):
        return 1. if k == n else float(betaincinv(k+1, n-k, .975))

    return dict(k=lost/2, upper=limit(lost/2), upper_floor=limit(lost//2),
                upper_ceil=limit((lost+1)//2))


def minimum(limits, p_scale, predict):
    """Anchor T-393's monotone search at a known infeasible scale, here P."""
    p = predict(p_scale)
    require(np.any(p > limits), "P must be outside the optimistic set to bracket the root")
    result = br.bound("O", limits, p, lambda ratio: predict(p_scale*ratio))
    if result["passed"]:
        for field in ("scale", "rejected_scale"):
            result[field] *= p_scale
    return result


def calibrate(tables, check):
    parent = read(br.OUT)
    law, pess = parent["law"], parent["bounds"]["P"]
    require(law["shape"] == 3 and pess["passed"] and pess["scale"] == .6166662445379381,
            "wrong frozen law")
    decks = [br.Training(tables[4], e, rate.archived_data(e), law, check) for e in rate.ENERGIES]
    rows = [row for d in decks for row in d.rows]
    require(len(rows) == len(parent["calibration_4x"]) == 20, "training roster")
    for i, (r, old) in enumerate(zip(rows, parent["calibration_4x"])):
        require(all(r[key] == old[key] for key in ("energy_keV", "side", "pairs", "lost", "time_ms")),
                "training comparison changed")
        r.update(index=i, base=old["base"], P=old["P"], **upper(r["lost"], r["pairs"]))
        require(r["P"] >= r["direct"] and r["upper_floor"] <= r["upper"] <= r["upper_ceil"],
                "P or interval check")

    def predict(s):
        return np.concatenate([deck.means(s) for deck in decks])

    opt = minimum(np.array([r["upper"] for r in rows]), pess["scale"], predict)
    if opt["passed"]:
        opt["kappa_s"] = {e: k/opt["scale"] for e, k in law["kappa_s"].items()}
        for row, value in zip(rows, opt.pop("predicted")):
            require(0 <= value <= row["upper"] and value <= row["P"]+1e-12, "invalid O")
            row.update(O=value)
    print("O", opt, flush=True)
    return dict(law=law, bounds=dict(P=pess, O=opt), calibration_4x=rows,
                unity_passes=sum(r["base"] <= r["upper"] for r in rows),
                unity_passes_floor=sum(r["base"] <= r["upper_floor"] for r in rows),
                passed=opt["passed"], verdict="freeze before validation" if opt["passed"] else
                "unresolved, stop at calibration")


def one_sided(row, kind):
    sign = {"P": -1, "O": 1}[kind]
    return dict(row, limit_se=2., passed=sign*row["diff"] <= 2*row["gate_se"],
                mesh_passed=abs(row["mesh_shift"]) <= dwell.MESH)


def validate(tables, check, frozen):
    data = {str(e): rate.archived_data(e) for e in rate.ENERGIES}
    results = {}
    for kind in ("P", "O"):
        law = dict(shape=frozen["law"]["shape"], kappa_s=frozen["bounds"][kind]["kappa_s"])
        comparisons = {}
        for e, deck in data.items():
            groups = dwell.validate(tables, deck, law, e, check)
            comparisons[e] = {name: [one_sided(r, kind) for r in rows] for name, rows in groups.items()}
        summary = dwell.score(comparisons)
        print(kind, summary, flush=True)
        results[kind] = dict(validation=comparisons, **summary)
    passed = all(result["passed"] for result in results.values())
    return dict(**results, passed=passed, verdict="ready for blind predictions" if passed else
                "unresolved, stop at stage 1")


def predecessor(after, src):
    """Guard the held-out stage as in T-390. Require a pushed, unchanged pair of laws."""
    require(re.fullmatch("[0-9a-f]{40}", after or ""), "supply the full calibration commit")

    def git(*args):
        return subprocess.check_output(["git", *args], cwd=ROOT,
                                       creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))

    git("merge-base", "--is-ancestor", after, "origin/main")
    raw = git("show", after+":"+OUT.relative_to(ROOT).as_posix())
    prior = json.loads(raw)
    require(prior["stage"] == "calibrate" and prior["plan_commit"] == PLAN and prior["calibrate"]["passed"]
            and prior["calibrate"]["sources"] == src and OUT.read_bytes() == raw,
            "missing pass or changed laws, inputs or code")
    return prior


def run():
    from opentrap.runctl import RunReporter, Phase, PauseRequest, lower_priority
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("calibrate", "validate"))
    parser.add_argument("--after")
    parser.add_argument("--check-first", action="store_true")
    args = parser.parse_args()
    stage = args.stage
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    t0 = time.monotonic()
    require(Path(MIRROR.anchor).is_dir(), "D mirror unavailable")
    src = {**dwell.inputs(), **sources([HERE, br.HERE, br.OUT, dwell.OUT, TESTS,
                                       TESTS.with_name("test_t393_straight_throat_bracket.py")])}
    require(src[br.OUT.relative_to(ROOT).as_posix()] == PARENT, "wrong parent")
    require(all(src[k] == v for k, v in read(br.OUT)["sources"].items() if k != br.BRIEF),
            "T-393 source or deck changed")
    if stage == "calibrate":
        require(not args.after and not OUT.exists(), "preserve existing result")
        prior = {}
    else:
        prior = predecessor(args.after, src)
    manifest = dict(test="T-394", plan_commit=PLAN, sources=src, stage=stage, after=args.after)
    ident = digest(encode(manifest))
    rep = RunReporter(title="T-394 "+stage, uses_gpu=False, workers=1, workers_max=1,
                      run_key="t394-"+stage+"-"+ident[:12], artifacts={"score": OUT},
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]])
    rep.plan([Phase(stage, keys=["bounds"], weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError

    try:
        check()
        if args.check_first:
            import pytest
            rep.set_activity("Synthetic checks")
            require(pytest.main(["-q", str(TESTS)]) == 0, "synthetic checks failed")
            check()
        rep.unit_started(stage, "bounds")
        for root in (CACHE, BACKUP):
            commit(root/ident/"manifest.json", encode(manifest))
        local = CACHE/ident/"result.json"
        if local.exists():
            doc = read(local)
            require(doc[stage]["identity"] == ident, "stale result")
        else:
            before = time.process_time()
            tables = rate.grids()
            result = (calibrate(tables, check) if stage == "calibrate" else
                      validate(tables, check, prior["calibrate"]))
            doc = dict(prior, test="T-394", plan_commit=PLAN, stage=stage, verdict=result["verdict"],
                       gpu_seconds=0., blind=None, production=None)
            doc[stage] = dict(sources=checked(manifest)["sources"], identity=ident, after=args.after,
                              **result, cpu_seconds=time.process_time(), solve_cpu_seconds=time.process_time()-before,
                              elapsed_seconds=time.monotonic()-t0)
            commit(local, encode(doc))
        check()
        commit(BACKUP/ident/"result.json", encode(doc))
        dwell.replace_checked(OUT, encode(doc))
        rep.unit_done(stage, "bounds")
    except InterruptedError:
        rep.close("paused", "Resume the short calculation")
        return 3
    except Exception as exc:
        rep.close("failed", str(exc))
        raise
    rep.close("finished", doc["verdict"])
    print(doc["verdict"], doc[stage]["cpu_seconds"], flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(run())
