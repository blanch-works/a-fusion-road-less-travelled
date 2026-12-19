"""T-399 direct step check, coarse decision, same-horizon fine confirmation.

Invoke one Rule W GPU segment at a time. Evidence from the preceding stage
must be committed and pushed before moving to the next. Times in seconds.
"""
import argparse
import csv
import io
import json
import math
import os
from pathlib import Path
import sys
import time

HERE = Path(__file__).resolve()
ROOT = HERE.parents[1]
CACHE = ROOT/"logs/t399"
VERDICT = CACHE/"verdict.json"
if __name__ == "__main__" and VERDICT.exists():
    raise SystemExit(0)

import numpy as np

sys.path.insert(0, str(HERE.parent))
import t398_capped_trace as m  # noqa: E402
from opentrap.launch import JOB_ENV, read_jobs_map  # noqa: E402
from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority  # noqa: E402

d, require = m.d, m.require
PLAN = "cc9effbc4095195a0c7b88494e6228c6b07b2a47"
BRIEF = "15e051c048d54fa4afac77e086f3c68fe1fedb18"
TEST = ROOT/"tests/test_t399_capped_trace.py"
OUT = ROOT/"findings/t399_capped_trace.json"
MIRROR = d.MIRROR/"t399"
N, LIMIT = 8192, 42732.  # 11.87 h
A, B, C, F = "pair_coarse", "pair_fine", "production", "confirmation"
STREAM = {A: 3990001, B: 3990001, C: 3990002, F: 3990002}
DX = {A: .1, B: .05, C: .1, F: .05}
HORIZONS = tuple(range(19, 191, 19))


def rows(tag):
    start = N if tag in (A, B) else 2*N
    return slice(start, start+N)


def selected(values, tag):
    block = values[rows(tag)]
    require(len(block) == N, "birth block incomplete")
    return block


def wells(tag):
    with np.load(d.BIRTHS) as births:
        return selected(births["lam"], tag) > 1/selected(births["H"], tag)


def well_origin(tag):
    count = int(wells(tag).sum())
    return dict(start=rows(tag).start, stop=rows(tag).stop, n=N, well=count, fraction=count/N)


def check_pair(a, b):
    pair = m.mesh_score(a, b)
    for name in ("coarse", "fine"):
        part = pair[name]
        part["peak_points"] = 100*part["max_drift"]
        part["drift_ok"] = part["peak_points"] <= .05
        pair["passed"] = pair["passed"] and part["drift_ok"]
    return pair


def flags(row):
    return [k for k, value, mark in (("hot", row["lower_hot"], 10.), ("total", row["lower"], 15.))
            if value > mark]


def coarse_decision(row, look):
    require(1 <= look <= len(HORIZONS), "out of looks")
    if flags(row):
        return "call"
    return "unresolved_no_call" if look == len(HORIZONS) else "continue"


def confirm(call, fine):
    require(flags(call) and fine["depth"] == 2*call["depth"], "unpaired confirmation")
    common = sorted(set(flags(call)) & set(flags(fine)))
    return ("resolved_miss" if common else "unresolved_disagreement"), common


def target_depth(v, tag, look=1):
    require(1 <= look <= len(HORIZONS), "invalid horizon")
    ms = 35 if tag in (A, B) else HORIZONS[look-1]
    return math.ceil(ms*.001*v/.1)*(2 if tag in (B, F) else 1)


class Paths(m.Paths):
    """T-398 threshold-history observer over the unchanged T-395 kernel."""
    def __init__(self, deck, tag, arr, below, done):
        self.tag = tag
        # Watch previous cold steps even in the validation block.
        super().__init__(deck, m.PROD, arr, below, done)

    def make(self, arr):
        return d.Batch(self.deck, arr["st"], saved=arr, dx=DX[self.tag], stream=STREAM[self.tag])


def write(name, data):
    for root in (MIRROR, CACHE):
        d.replace_checked(root/name, data)


def load(tag, key):
    path = CACHE/(tag+".npz")
    data = path.read_bytes()
    require(data == (MIRROR/path.name).read_bytes(), "state mirrors differ")
    return m.unpack(data, key+"-"+tag)


def save(p, key, looks):
    data = m.pack(p, key+"-"+p.tag, looks)
    write(p.tag+".npz", data)
    return d.digest(data)


def resume(deck, tag, key):
    name = tag+".npz"
    if (CACHE/name).exists():
        arr, below, done, looks = load(tag, key)
    else:
        require(not (MIRROR/name).exists(), "missing primary checkpoint")
        states = selected(deck.physical(rows(tag).stop), tag).copy()
        arr = dict(st=states, status=np.zeros(N, np.int32), step=np.zeros(N, np.int32))
        below, done, looks = np.zeros(N, bool), 0, []
    return Paths(deck, tag, arr, below, done), looks


def pin(after, mode):
    m.git("merge-base", "--is-ancestor", after, "origin/main")
    m.git("merge-base", "--is-ancestor", PLAN, after)
    for path in (HERE, TEST, m.HERE):
        require(path.read_bytes() == m.git("show", after+":"+path.relative_to(ROOT).as_posix()),
                "commit and push driver and tests first")
    spec = "notes/t390_t392_reopening_tests.md"
    section = m.git("show", BRIEF+":"+spec).split(b"## T-399 ")[1].strip()
    require((ROOT/spec).read_bytes().split(b"## T-399 ")[1].startswith(section), "brief changed")
    base, inputs = d.read(d.OUT), d.inputs()
    require(base["passed"] and base["units"]["mesh"]["passed"], "short controls missing")
    for name, sha in base["sources"].items():
        if not name.startswith("notes/"):
            require(inputs[name] == sha, "changed T-395 input "+name)
    manifest = dict(brief=BRIEF, plan=PLAN, stream=STREAM, dx=DX, limit=LIMIT, margin=m.Z,
                    sources=d.sources([HERE, TEST, m.HERE, d.OUT, d.BIRTHS]))
    key = d.digest(d.encode(manifest))
    for root in (MIRROR, CACHE):
        d.commit(root/"manifests"/(key+".json"), d.encode(manifest))
    if mode != "verify":
        require(d.read(CACHE/"tests.json")["identity"] == key, "untested driver")
    if mode in (C, F):
        source = "stage1.json" if mode == C else "stage2.json"
        raw = (CACHE/source).read_bytes()
        require(raw == m.git("show", after+":"+OUT.relative_to(ROOT).as_posix()), "push stage first")
        doc = json.loads(raw)
        require(doc["identity"] == key and doc["stage1"]["passed"], "failed mesh")
        require(doc["verdict"] == ("stage1_pass" if mode == C else "call"), "wrong transition")
    return key


class Budget:
    """Charge whole launcher durations including imports and any suspensions."""
    def __init__(self):
        jobs = read_jobs_map()
        job = jobs[os.environ[JOB_ENV]]
        require(job["name"].startswith("T399-G-") and job["slot"] == "gpu", "Rule W GPU name")
        self.start = job["started_at"]
        self.before = sum(j["ended_at"]-j["started_at"] for j in jobs.values()
                          if j["name"].startswith("T399-G-") and j.get("started_at") and j.get("ended_at"))

    def elapsed(self):
        return self.before+time.time()-self.start

    def exhausted(self):
        return self.elapsed() >= LIMIT-15.


def snapshot(p, budget):
    row = m.score(p.arr, p.below, wells(p.tag))
    # Limits inherited from T-398. The only admissible outcome here is a miss or unresolved.
    row.pop("verdict")
    row.update(physical_ms=1000*p.done*p.trace.dt, depth=p.done, mesh=p.tag,
               gpu_s=budget.elapsed(), physics=d.metrics(p.arr))
    return row


def publish(looks):
    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=("mesh", *m.FIELDS), extrasaction="ignore", delimiter="\t")
    writer.writeheader()
    writer.writerows(looks)
    write("checkpoints.tsv", stream.getvalue().encode())
    write("looks.json", d.encode(looks))


def finish(doc, stage, verdict):
    doc["verdict"] = verdict
    raw = d.encode(doc)
    write(stage+".json", raw)
    d.replace_checked(OUT, raw)
    if verdict not in ("stage1_pass", "call"):
        write("result.json", raw)
        write("verdict.json", d.encode(dict(verdict=verdict, result_sha256=d.digest(raw))))
    print("STAGE", stage, verdict, flush=True)


def execute(mode, deck, key, budget, advance):
    v = deck.sp["v"]
    if mode == "mesh":
        doc = dict(test="T-399", brief=BRIEF, plan=PLAN, identity=key, tests=d.read(CACHE/"tests.json"),
                   stage1=None, production=None, confirmation=None)
        tag = A
        if (CACHE/(A+".npz")).exists() and load(A, key)[2] == target_depth(v, A):
            tag = B
        look = 1
    else:
        doc = d.read(CACHE/("stage1.json" if mode == C else "stage2.json"))
        tag = mode
        look = 1 if tag == C else doc["production"]["looks"][-1]["look"]
    p, looks = resume(deck, tag, key)
    if tag == C:
        publish(looks)
        if looks and looks[-1]["verdict"] != "continue":
            terminal_coarse(doc, p, key, looks)
            return
        look = len(looks)+1
    goal = target_depth(v, tag, look)
    require(p.done <= goal, "checkpoint beyond scheduled horizon")
    # Full blocks on the shared GPU are about 60 s per coarse-equivalent ms.
    # Subdivide the two mesh arms and the confirmation without creating extra looks.
    parts = {A: 2, B: 3, C: 1, F: 2*look}[tag]
    target = next((math.ceil(goal*j/parts) for j in range(1, parts+1)
                   if math.ceil(goal*j/parts) > p.done), goal)
    if p.done < target:
        advance(p, target, looks)
    if p.done < goal or tag == A:
        if budget.exhausted():
            doc["partial"] = dict(current=snapshot(p, budget), completed_looks=looks)
            if tag == B:
                prior, _ = resume(deck, A, key)
                doc["partial"]["pair_coarse"] = snapshot(prior, budget)
            finish(doc, "cap", "unresolved_cap")
        return
    if tag == B:
        coarse, _ = resume(deck, A, key)
        pair = check_pair(coarse.arr, p.arr)
        pair.update(origins=well_origin(A), stream=STREAM[A], ms=1000*p.done*p.trace.dt,
                    coarse_steps=coarse.done, fine_steps=p.done, gpu_s=budget.elapsed(),
                    states={t: d.digest((CACHE/(t+".npz")).read_bytes()) for t in (A, B)})
        doc["stage1"] = pair
        if not pair["passed"]:
            pair["ledgers"] = [snapshot(q, budget) for q in (coarse, p)]
        verdict = "stage1_pass" if pair["passed"] else "unresolved_mesh"
        finish(doc, "stage1", "unresolved_cap" if pair["passed"] and budget.exhausted() else verdict)
        return
    row = snapshot(p, budget)
    row.update(look=look, marks=flags(row))
    if tag == C:
        row["verdict"] = coarse_decision(row, look)
        looks.append(row)
        save(p, key, looks)
        publish(looks)
        print("LOOK", {k: row[k] for k in m.FIELDS}, flush=True)
        if budget.exhausted() and row["verdict"] != "unresolved_no_call":
            doc["partial"] = dict(current=row, completed_looks=looks)
            finish(doc, "cap", "unresolved_cap")
        elif row["verdict"] != "continue":
            terminal_coarse(doc, p, key, looks)
    else:
        coarse = doc["production"]["looks"]
        verdict, common = confirm(coarse[-1], row)
        row.update(verdict=verdict, confirmed=common)
        doc["confirmation"] = dict(row=row, stream=STREAM[F], state_sha256=save(p, key, [row]))
        publish([*coarse, row])
        finish(doc, "stage3", verdict)


def terminal_coarse(doc, p, key, looks):
    doc["production"] = dict(origins=well_origin(C), stream=STREAM[C], looks=looks, margin=m.Z,
                             previous_well_fraction=float(m.well_flags(1024).mean()),
                             state_sha256=save(p, key, looks))
    finish(doc, "stage2", looks[-1]["verdict"])


def run():
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("verify", "mesh", C, F))
    parser.add_argument("--after", required=True)
    args = parser.parse_args()
    mode = args.mode
    if ((mode in ("verify", "mesh") and (CACHE/"stage1.json").exists())
            or (mode == C and (CACHE/"stage2.json").exists())):
        return 0
    budget = Budget()
    key = pin(args.after, mode)
    job = os.environ[JOB_ENV]
    rep = RunReporter(title="T-399 "+mode, uses_gpu=True, workers=1, workers_max=1,
                      run_key="t399-"+job, artifacts={"ledger": CACHE/"checkpoints.tsv", "result": OUT},
                      resume_argv=[sys.executable, str(HERE), *sys.argv[1:]])

    def check_pause():
        if pause.requested() or rep.control().pause:
            raise InterruptedError

    def advance(p, target, looks):
        start = p.done
        depth = 32768
        keys = [str(j+1) for j in range(math.ceil((target-start)/depth))]
        rep.plan([Phase(p.tag, keys=keys, weights_quality="prior")])
        stop = min(budget.before+1755., LIMIT-15.)
        try:
            for j, label in enumerate(keys):
                check_pause()
                rep.unit_started(p.tag, label)
                end = min(target, start+(j+1)*depth)
                while p.done < end:
                    if budget.elapsed() >= stop:
                        return
                    p.advance(end-p.done)
                    check_pause()
                save(p, key, looks)
                rep.unit_done(p.tag, label)
                progress = (f"{p.tag} {p.done*p.trace.dt*1000:.6f} ms, "
                            f"{p.trace.live} live, {budget.elapsed():.1f} GPU s")
                rep.set_activity(progress)
                print(progress, flush=True)
        finally:
            save(p, key, looks)

    try:
        check_pause()
        d.wp.init()
        deck = d.Deck()
        drop = m.check_decrement(deck)
        if mode == "verify":
            import pytest
            os.environ["T399_GPU_TESTS"] = "1"
            rep.plan([Phase(mode, keys=["test"], weights_quality="prior")])
            rep.unit_started(mode, "test")
            require(pytest.main(["-q", str(TEST)]) == 0, "T-399 tests failed")
            proof = dict(identity=key, commit=args.after, max_decrement_keV=drop,
                         gpu_s=budget.elapsed(), device=d.DEV)
            write("tests.json", d.encode(proof))
            rep.unit_done(mode, "test")
        else:
            execute(mode, deck, key, budget, advance)
    except InterruptedError:
        rep.close("paused", "T-399 paused with recovery state")
        return 3
    except Exception as exc:
        rep.close("failed", str(exc))
        raise
    rep.close("finished", "T-399 segment complete")
    return 0


if __name__ == "__main__":
    sys.modules.setdefault(HERE.stem, sys.modules[__name__])
    raise SystemExit(run())
