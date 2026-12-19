"""T-305 part A (GPU). The T-287 kinetic test-electron end-loss factor F = kinetic / Pastukhov at the barriers the
two-temperature budget uses: x = 8, 9, 10 in units of T_e.

The kernel, sampler, collision table and tally are T-287's, imported unchanged (scripts/t287_electrons.py, sealed).
Same ladder (1024 ... 16384 steps per tau_0e), same 16-32 tau_0e window and estimator (scored in t305_score.py).
Masks (R_T = 5 as in T-287): R_p 0.3 and R_p 0.05 at x = 8, 9, 10; coincident (R_p = R_T) at x = 8, 9.
x = 10 coincident (541 batches, 14 min) is dropped under the 45 GPU-minute cap (chair's rule); R_p 0.05 at x = 10 fits.

Streams (new; collide with nothing in T-271 to T-302): stream = 3,050,000 + 1000 family + batch, seed = stream
(families 0-8, batches < 1000). Part B uses 3,060,000 + 1000 family + batch and its gates 3,069,000+.
The regression unit is T-287's R_p 0.3, x = 7 on T-287's own streams (batches 0 and 1, all five rates), required
identical to the stored T-287 units bit for bit.

Sizing: batches = ceil(N_level tau_guess / (16 BATCH)), tau_guess = Pastukhov(x) times the chair's forecast F, so the
16-32 window holds about N_level escapes per step-size level (five levels): R_p 0.3 4000 per level (2e4 in all at
x = 10), R_p 0.05 2000, coincident 1500.
Modes (Rule W launcher, GPU slot): gates | run."""
import argparse
import json
import math
import sys
from functools import lru_cache
from pathlib import Path
from time import monotonic

import numpy as np
import warp as wp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from c17_batches import ROOT, MIRROR, commit, digest, encode
from t271_paths import verify_rng
import t287_electrons as te

HERE = Path(__file__).resolve()
CACHE = ROOT/"logs/t305"
BACKUP = MIRROR/"t305"
GATES = CACHE/"gates.json"
STREAM0 = 3_050_000
F_GUESS = {"rp0.3": {8: .205, 9: .195, 10: .185}, "rp0.05": {8: .160, 9: .150, 10: .142},
           "coin": {8: .66, 9: .63, 10: .60}}
N_LEVEL = {"rp0.3": 4000, "rp0.05": 2000, "coin": 1500}
DROPPED = ("coin_x10",)
ORDER = ("rp0.3_x8", "rp0.3_x9", "rp0.3_x10", "rp0.05_x8", "rp0.05_x9", "rp0.05_x10", "coin_x8", "coin_x9")
TIMING_KEY = "rp0.3_x10/16384/0"


def case_list():
    out, fam = {}, 0
    for kind, rp in (("rp0.3", .3), ("rp0.05", .05), ("coin", te.R_T)):
        for x in (8, 9, 10):
            out[f"{kind}_x{x}"] = dict(kind=kind, rt=te.R_T, rp=rp, x=float(x), sphere=False, ions=True, fam=fam)
            fam += 1
    return out


CASES = case_list()


def tau_guess(name):
    c = CASES[name]
    return te.pastukhov(c["x"])*F_GUESS[c["kind"]][int(c["x"])]


def batches(name):
    if name in DROPPED:
        return 0
    return max(8, math.ceil(N_LEVEL[CASES[name]["kind"]]*tau_guess(name)/(16*te.BATCH)))


def stream_of(name, batch):
    return STREAM0+1000*CASES[name]["fam"]+batch


def solve(key, check):
    name, rate, b = key.split("/")
    c = CASES[name]
    s = stream_of(name, int(b))
    hit, e, _ = te.sample(te.table(c["ions"]), c["rt"], c["rp"], c["x"], c["sphere"], int(rate), s, s, check)
    return te.tally(hit, e, int(rate))


@lru_cache(maxsize=None)
def compute_identity():
    import inspect
    parts = [inspect.getsource(f) for f in (stream_of, solve)] + [repr(CASES), repr(STREAM0), te.compute_identity()]
    return digest("\n".join(parts).encode())


def keys():
    out = []
    for name in ORDER:
        out += [f"{name}/{rate}/{b}" for b in range(batches(name)) for rate in te.RATES]
    return out


def unit_file(key):
    return key.replace("/", "_")+".json"


def load(key):
    p = CACHE/"units"/unit_file(key)
    if not p.exists():
        return None
    r = json.loads(p.read_bytes())
    if r["key"] != key or r["compute"] != compute_identity():
        raise ValueError(f"stale unit {key}")
    return r


def store(key, values, seconds):
    data = encode(dict(key=key, values=values, seconds=seconds, compute=compute_identity()))
    commit(CACHE/"units"/unit_file(key), data)
    commit(BACKUP/"units"/unit_file(key), data)


# ---------------------------------------------------------------- gates: regression and the timing unit
def run_gates():
    check = lambda: None
    verify_rng("cuda:0")
    t0 = monotonic()
    reg = {}
    ok = True
    for b in (0, 1):
        for rate in te.RATES:
            key = f"rp0.3_x7/{rate}/{b}"
            t = monotonic()
            v = te.solve(key, check)
            old = json.loads((ROOT/"logs/t287/units"/te.unit_file(key)).read_bytes())["values"]
            same = json.loads(encode(v)) == old
            reg[key] = dict(identical=bool(same), seconds=monotonic()-t, window_n=v["window"]["n"])
            ok &= same
    t = monotonic()
    timing = None
    if load(TIMING_KEY) is None:
        v = solve(TIMING_KEY, check)
        timing = monotonic()-t
        store(TIMING_KEY, v, timing)
    else:
        timing = load(TIMING_KEY)["seconds"]
    per_batch = timing*sum(te.RATES)/te.RATES[-1]
    plan = {n: batches(n) for n in CASES}
    g = dict(regression=dict(units=reg, passed=bool(ok)), timing_unit=dict(key=TIMING_KEY, seconds=timing,
             est_seconds_per_batch_all_levels=per_batch),
             plan_batches=plan, plan_units=len(keys()), est_minutes=per_batch*sum(plan.values())/60,
             passed=bool(ok), compute=compute_identity(), seconds=monotonic()-t0,
             device=wp.get_device("cuda:0").name)
    data = encode(json.loads(json.dumps(g, default=float)))
    CACHE.mkdir(parents=True, exist_ok=True)
    GATES.write_bytes(data)
    BACKUP.mkdir(parents=True, exist_ok=True)
    (BACKUP/"gates.json").write_bytes(data)
    if digest((BACKUP/"gates.json").read_bytes()) != digest(data):
        raise ValueError("gate readback")
    print(json.dumps(dict(regression=ok, timing=timing, per_batch=per_batch, plan=plan, est_minutes=g["est_minutes"])),
          flush=True)
    return 0 if ok else 1


# ---------------------------------------------------------------- production
def run():
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    gates = json.loads(GATES.read_bytes())
    if not gates["passed"] or gates["compute"] != compute_identity():
        raise ValueError("gates not passed for this code")
    todo = keys()
    rep = RunReporter(title="t305_electrons", kind="generic", uses_gpu=True,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"t305_electrons:{CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=todo, weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    t0 = monotonic()
    try:
        verify_rng("cuda:0")
        for key in todo:
            check()
            if load(key) is None:
                rep.unit_started("Units", key)
                rep.set_activity(key)
                t = monotonic()
                values = solve(key, check)
                store(key, values, monotonic()-t)
                rep.unit_done("Units", key)
            else:
                rep.unit_done("Units", key, already=True)
    except InterruptedError:
        rep.close(state="paused", message="Resume at first unfinished unit")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message=f"{len(todo)} units")
    print(f"done: {len(todo)} units in {monotonic()-t0:.1f} s", flush=True)
    return 0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("gates", "run"))
    mode = parser.parse_args().mode
    return run_gates() if mode == "gates" else run()


if __name__ == "__main__":
    raise SystemExit(main())
