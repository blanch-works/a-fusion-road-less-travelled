"""T-400 check 4. Rule W GPU, one segment per invocation.

verify -> bridge (all counters) -> controls -> trace (one checkpointed slice).
Parent-increment units avoid rounding an irrational normalisation twice.
"""
import argparse
import json
import math
import os
from pathlib import Path
import sys
import time

HERE = Path(__file__).resolve()
ROOT = HERE.parents[1]
CACHE = ROOT/"logs/t400"
if __name__ == "__main__" and (CACHE/"verdict.json").exists():
    raise SystemExit(0)

import numpy as np
import warp as wp

sys.path.insert(0, str(HERE.parent))
import t400_review_checks as c  # noqa: E402
from t395_direct_slowing import collide, march, normals, rounded_fma, scatter  # noqa: E402
from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority  # noqa: E402
from opentrap.launch import JOB_ENV, read_jobs_map  # noqa: E402

t, d, m, require, write = c.t, c.d, c.m, c.require, c.write
TEST = ROOT/"tests/test_t400_third_step.py"
BASE = "f8c89790df9b767328a87ee210752a748b6992bb"
STREAM, EXTRA = 3990002, 4000001
N, FINE = 8192, 9901908
DEPTH = 2*FINE
LIMIT = 12600.
MODES = ("verify", "bridge", "controls", "trace")
wp.set_module_options({"enable_backward": False})


@wp.func
def increment(g: wp.vec3d, z: wp.vec3d):
    # Exact TwoSum expansion (hi, lo) of (G + signed Z)/2 in parent
    # Wiener units. The two children use opposite signs of the same Z.
    x = g*wp.float64(0.5)
    y = z*wp.float64(0.5)
    hi = x+y
    v = hi-x
    lo = (x-(hi-v))+(y-v)
    return hi, lo


@wp.func
def standardise(hi: wp.vec3d, lo: wp.vec3d):
    scale = wp.sqrt(wp.float64(2.0))
    return hi*scale+lo*scale


@wp.func
def bridge_normal(i: int, j: int, fac: int, stream: int):
    if fac != 0:
        return normals(i, j, fac, stream, 1024)
    g = normals(i, j/2, 1, stream, 1024)
    z = normals(i, j/2, 1, wp.static(EXTRA), 1024)
    if j%2 != 0:
        z = -z
    hi, lo = increment(g, z)
    return standardise(hi, lo)


@wp.kernel
def audit(start: int, stream: int, counts: wp.array(dtype=int)):
    k = wp.tid()
    i = k%8192
    j = start+k/8192
    g = normals(i, j, 1, stream, 1024)
    z = normals(i, j, 1, wp.static(EXTRA), 1024)
    plus, plus_low = increment(g, z)
    minus, minus_low = increment(g, -z)
    reconstructed = (plus+minus)+(plus_low+minus_low)
    # Include the path through the actual child step counter and parity.
    left = bridge_normal(i, 2*j, 0, stream)
    right = bridge_normal(i, 2*j+1, 0, stream)
    a = standardise(plus, plus_low)
    b = standardise(minus, minus_low)
    for axis in range(3):
        if reconstructed[axis] != g[axis]:
            wp.atomic_add(counts, 0, 1)
        if left[axis] != a[axis] or right[axis] != b[axis]:
            wp.atomic_add(counts, 1, 1)
        if plus[axis]+minus[axis] != g[axis]:
            wp.atomic_add(counts, 2, 1)


# T-395 push copied literally apart from its single slowing draw site.
# The source test pins all control flow, dynamics, event and energy arithmetic.
@wp.kernel
def push(ids: wp.array(dtype=int), st: wp.array2d(dtype=wp.float64), status: wp.array(dtype=int),
         steps: wp.array(dtype=int), tv: wp.array2d(dtype=wp.float64), td: wp.array2d(dtype=wp.float64),
         n: int, ds: wp.float64, total: wp.float64, bl: wp.float64, qm: wp.float64, a: wp.float64,
         h: wp.float64, vstar2: wp.float64, dt: wp.float64, nu: wp.float64, tau: wp.float64, stream: int,
         fac: int, mode: int, count: int, agg: wp.array(dtype=wp.vec3), el: wp.array(dtype=wp.vec3),
         de: wp.array(dtype=wp.vec3), tr: wp.array(dtype=wp.vec3)):
    i = ids[wp.tid()]
    if status[i] != 0:
        return
    zero = wp.float64(0.0)
    one = wp.float64(1.0)
    two = wp.float64(2.0)
    y = wp.vec3d(st[i, 0], st[i, 1], st[i, 2])
    vp = st[i, 3]
    mu = st[i, 4]
    t = st[i, 5]
    energy = st[i, 6]
    q = wp.vec3d(st[i, 7], st[i, 8], st[i, 9])
    bias = st[i, 10]
    drift = st[i, 11]
    peak = st[i, 12]
    env = st[i, 13]
    j = steps[i]
    if env >= one and mode >= 0:
        status[i] = 1
        return
    for it in range(count):
        yn, vn, f = march(y, vp, mu, dt, tv, td, n, ds, total, bl, qm, a, h)
        y = yn
        vp = vn
        if mode < 0:
            # Timing ablation: RK4 plus endpoint field only.
            energy = f[1]
            env = f[5]
            j = j+1
            continue
        if not (f[0] > zero and f[1] > zero):
            status[i] = 3
            break
        v2 = vp*vp+two*mu*bl*f[1]
        en = wp.float64(30.0)*(v2/vstar2)
        drift = drift+(en-energy)
        peak = wp.max(peak, wp.abs(drift))
        energy = en
        if not (en > zero and en < wp.float64(12000.0)):
            status[i] = 3
            break
        end = f[5]+wp.sqrt(two*mu*bl*f[1])/(qm*bl*f[1])
        if end >= one:
            t = t+dt*(one-env)/(end-env)
            env = end
            status[i] = 1
            j = j+1
            break
        env = end
        t = t+dt
        # At T-293's endpoint the x square rounds first, then the z square
        # is fused. Reversing this can change one pitch bit (row 1101).
        r = wp.sqrt(rounded_fma(y[2], y[2], y[1]*y[1]))
        if mode > 0 and r < a:
            sf = r*r/(a*a)
            rel = one-sf*sf
            v = wp.sqrt(v2)
            xi = vp/v
            if mode == 1:
                g = normals(i, j, fac, stream, 0)
                xi = scatter(xi, (nu*rel)*dt, g)
            else:
                g = bridge_normal(i, j, fac, stream)
                yy, ct, dq, db = collide(v2/vstar2, xi, dt*rel/tau, g, mode-2, agg, el, de, tr)
                xi = ct
                v2 = yy*vstar2
                v = wp.sqrt(v2)
                energy = wp.float64(30.0)*yy
                q = q+dq
                bias = bias+db
            vp = v*xi
            mu = v2*(one-xi*xi)/(two*bl*f[1])
            env = f[5]+wp.sqrt(two*mu*bl*f[1])/(qm*bl*f[1])
            if not (energy > zero and energy < wp.float64(12000.0)):
                status[i] = 3
            elif env >= one:
                status[i] = 1
            elif energy <= wp.float64(30.0):
                status[i] = 2
        j = j+1
        if status[i] != 0:
            break
    st[i, 0] = y[0]
    st[i, 1] = y[1]
    st[i, 2] = y[2]
    st[i, 3] = vp
    st[i, 4] = mu
    st[i, 5] = t
    st[i, 6] = energy
    st[i, 7] = q[0]
    st[i, 8] = q[1]
    st[i, 9] = q[2]
    st[i, 10] = bias
    st[i, 11] = drift
    st[i, 12] = peak
    st[i, 13] = env
    steps[i] = j


class Batch(d.Batch):
    def __init__(self, deck, z, mode=d.SLOW, stream=STREAM, dx=.025, energy=d.BIRTH, saved=None):
        super().__init__(deck, z, mode, stream, .05 if dx == .025 else dx, energy, saved)
        if dx == .025:
            require(mode == d.SLOW and stream == STREAM and energy == d.BIRTH, "bridge only in slowing")
            self.dt *= .5
            self.args[-6] = wp.float64(self.dt)
            self.args[-2] = 0

    def advance(self, count):
        if self.live:
            wp.launch(push, dim=self.live, inputs=[self.ids, *self.args, count, *self.coeff], device=d.DEV)
            self.compact(self.status.numpy())


class Paths(m.Paths):
    def make(self, arr):
        return Batch(self.deck, arr["st"], saved=arr)


def score(arr, below, old):
    saved, ref = c.state(old, t.F)
    require(ref["depth"] == FINE and t.STREAM[t.F] == STREAM, "wrong parent")
    with np.load(d.BIRTHS) as b:
        well = c.geometric(d.th.profile(15.), t.selected(b["s"], t.F), t.selected(b["lam"], t.F))
    require(well.sum() == 697, "geometric labels")
    ledger = m.score(arr, below, well)
    ledger.pop("verdict")
    physics = d.metrics(arr)
    passed = (ledger["lower_hot"] > 10. and abs(physics["ledger"]["mean_keV"]) <= 3*physics["ledger"]["se_keV"]
              and 100*physics["max_drift"] <= .05)
    delta = 100*(d.mesh_observables(arr)-d.mesh_observables(saved))
    shifts = {}
    for name, col in zip(("hits", "gross", "hot"), delta.T):
        mean, se = m.mean_se(col)
        shifts[name] = dict(shift_points=mean, paired_se_points=se)
    a, b = arr["status"] == 1, saved["status"] == 1
    require(abs(ledger["W_hot"]-ref["W_hot"]-shifts["hot"]["shift_points"]) < 1.e-10, "shift")
    return dict(passed=bool(passed), ledger=ledger, parent=ref, physics=physics,
                peak_points=100*physics["max_drift"], paired=shifts, invalid=0,
                common_hits=int((a & b).sum()), third_only=int((a & ~b).sum()), fine_only=int((~a & b).sum()))


def source_key(after):
    c.pin(after, (HERE, TEST, c.HERE, c.TEST))
    expected = m.git("show", BASE+":"+c.OUT.relative_to(ROOT).as_posix())
    require(expected == c.OUT.read_bytes() == (CACHE/"moments.json").read_bytes(), "wrong prior checks")
    require(d.read(c.OUT)["checks"]["moments"]["passed"], "collision review required")
    manifest = dict(plan=c.PLAN, parent=c.SHA, streams=[STREAM, EXTRA], depth=DEPTH, cap=LIMIT,
                    sources=d.sources([HERE, TEST, c.HERE, c.TEST, d.HERE, t.HERE, m.HERE, d.OUT, c.OUT]))
    key = d.digest(d.encode(manifest))
    for root in (c.MIRROR, CACHE):
        d.commit(root/"manifests"/(key+".json"), d.encode(manifest))
    return key


class Budget:
    def __init__(self):
        jobs = read_jobs_map()
        current = jobs[os.environ[JOB_ENV]]
        require(current["name"].startswith("T400-Q-") and current["slot"] == "gpu", "Rule W slot")
        self.start = current["started_at"]
        self.before = sum(r["ended_at"]-r["started_at"] for r in jobs.values()
                          if r["name"].startswith("T400-Q-") and r.get("started_at") and r.get("ended_at"))

    def elapsed(self):
        return self.before+time.time()-self.start


class SegmentEnd(Exception):
    pass


def resume(name, key):
    path = CACHE/name
    if not path.exists():
        require(not (c.MIRROR/name).exists(), "missing primary state")
        return None
    raw = path.read_bytes()
    require(raw == (c.MIRROR/name).read_bytes(), "mirror mismatch")
    return raw


def progress(rep, mode, total):
    keys = [str(j+1) for j in range(max(1, total))]
    rep.plan([Phase(mode, keys=keys, weights_quality="prior")])
    rep.unit_started(mode, keys[0])

    def done(index, text):
        rep.unit_done(mode, keys[index])
        rep.set_activity(text)
        if index+1 < len(keys):
            rep.unit_started(mode, keys[index+1])
        print(text, flush=True)
    return done


def audit_all(rep, key, check):
    raw = resume("audit_progress.json", key)
    if raw:
        row = json.loads(raw)
        require(row["key"] == key, "audit identity")
        start, corrected = row["start"], row["corrected"]
    else:
        start, corrected = 0, 0
    chunk, group = 4096, 64
    done = progress(rep, "bridge", math.ceil((FINE-start)/(group*chunk)))
    j = 0
    while start < FINE:
        counts = wp.zeros(3, dtype=int, device=d.DEV)
        for _ in range(group):
            check()
            size = min(chunk, FINE-start)
            wp.launch(audit, dim=N*size, inputs=[start, STREAM, counts], device=d.DEV)
            wp.synchronize_device(d.DEV)
            start += size
            if start == FINE:
                break
        wrong, parity, low = counts.numpy().astype(int).tolist()
        require(wrong == parity == 0, f"parent mismatches {wrong}, parity {parity}")
        corrected += low
        write("audit_progress.json", d.encode(dict(key=key, start=start, corrected=corrected)))
        done(j, f"checked through parent {start} of {FINE}, {corrected} low corrections")
        j += 1
    return dict(passed=True, parent_vectors=FINE*N, components=FINE*N*3,
                parent_errors=0, parity_errors=0, low_corrections=corrected)

def controls(deck, rep, key, check):
    done = progress(rep, "controls", 6)

    def block(name, z, count, **kwargs):
        path = "control_"+name+".npz"
        raw = resume(path, key)
        arr, depth, _ = d.restore(raw, key+name) if raw else (None, 0, 0.)
        q = Batch(deck, z, saved=arr, **kwargs)
        try:
            while depth < count:
                check()
                size = min(count-depth, 1024)
                q.advance(size)
                depth += size
                if depth%32768 == 0:
                    write(path, d.snapshot(q.arrays(), key+name, depth, 0.))
                    rep.set_activity(f"{name} {depth}/{count} steps")
        finally:
            write(path, d.snapshot(q.arrays(), key+name, depth, 0.))
        return q.arrays()

    evidence = {}
    for idx, energy in enumerate((3500, 1000)):
        sp = d.cal.species_at(energy)
        with np.load(d.audit.STARTS) as archive:
            rows = d.orb.paired_states(deck.table, sp, archive["S"])
            labels = archive["labels"]
        with np.load(d.audit.TRACES[energy]) as raw:
            require(np.array_equal(rows, raw["start"]), "frozen starts")
        hz = d.th.TR_HORIZON_MS[energy]*.001
        z = deck.initial(rows, energy)
        stream = d.th.STREAM0+20+d.th.TR_E.index(energy)
        result = block(str(energy), z, math.ceil(hz/(.10/sp["v"])), dx=.10, energy=energy,
                       stream=stream, mode=d.FROZEN)
        frozen = d.summary_frozen(result, labels, energy, hz)
        require(frozen["passed"] and all(v["replay"] == v["archive"] for v in frozen["counts"].values()),
                "frozen control "+str(energy))
        evidence[str(energy)] = frozen
        done(idx, f"{energy} keV archived totals exact")
    z = deck.physical(256)
    arr = block("free", z, 32768, dx=.1, stream=d.STREAM, mode=d.FREE)
    met = d.metrics(arr)
    require(np.array_equal(z[:, 4], arr["st"][:, 4]) and met["max_drift"] <= 5.e-6, "invariants")
    evidence["invariants"] = dict(constant_moment=True, max_drift=met["max_drift"])
    done(2, "magnetic moment and drift passed")
    bath = d.run_bath(deck, check)
    require(bath["passed"], "homogeneous slowing")
    evidence["bath"] = bath
    done(3, "bath clock, heats and closure passed")
    z = deck.physical(2188)
    a = block("mesh10", z, d.millisecond(), dx=.1, stream=d.STREAM+2)
    done(4, "1 ms coarse control")
    b = block("mesh05", z, 2*d.millisecond(), dx=.05, stream=d.STREAM+2)
    pair = m.mesh_score(a, b)
    require(pair["passed"] and max(pair[k]["max_drift"] for k in ("coarse", "fine")) <= 5.e-6,
            "1 ms mesh")
    evidence["mesh"] = pair
    done(5, "1 ms step and ledger passed")
    return dict(passed=True, **evidence)


def trace(deck, rep, key, check, budget, old):
    raw = resume("third.npz", key)
    if raw is None:
        arr = dict(st=t.selected(deck.physical(t.rows(t.F).stop), t.F).copy(), step=np.zeros(N, np.int32),
                   status=np.zeros(N, np.int32))
        below, depth = np.zeros(N, bool), 0
    else:
        arr, below, depth, _ = m.unpack(raw, key)
    p = Paths(deck, m.PROD, arr, below, depth)
    require(DEPTH == 2*t.target_depth(deck.sp["v"], t.F, 2) and
            DEPTH*p.trace.dt == FINE*(.05/deck.sp["v"]), "wrong endpoint")
    target = min(DEPTH, depth+math.ceil(DEPTH/6))
    done = progress(rep, "trace", math.ceil((target-depth)/32768))
    unit = 0
    try:
        while p.done < target:
            end = min(target, p.done+32768)
            while p.done < end:
                check()
                p.advance(end-p.done)
            write("third.npz", m.pack(p, key, []))
            done(unit, f"{p.done}/{DEPTH}, {1000*p.done*p.trace.dt:.6f} ms, "
                 f"{p.trace.live} live, {budget.elapsed():.2f} GPU seconds")
            unit += 1
    finally:
        write("third.npz", m.pack(p, key, []))
    if p.done < DEPTH:
        return None
    r = score(p.arr, p.below, old)
    r.update(steps=p.done, ms=1000*p.done*p.trace.dt, stream=STREAM, independent=EXTRA,
             dx=.025, state_sha256=d.digest((CACHE/"third.npz").read_bytes()))
    return r


def finish(result, key, after, budget):
    doc = d.read(c.OUT)
    result.update(identity=key, commit=after, gpu_s=budget.elapsed())
    doc["checks"]["third"] = result
    doc["controls"] = {name: d.read(CACHE/(name+".json")) for name in MODES[:-1]
                       if (CACHE/(name+".json")).exists()}
    doc["verdict"] = "verified_in_model" if all(r["passed"] for r in doc["checks"].values()) else "unresolved"
    raw = d.encode(doc)
    write("result.json", raw)
    d.replace_checked(c.OUT, raw)
    write("verdict.json", d.encode(dict(verdict=doc["verdict"], sha256=d.digest(raw))))
    print("T-400", doc["verdict"], flush=True)


def run():
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=MODES)
    ap.add_argument("--after", required=True)
    args = ap.parse_args()
    mode = args.mode
    budget = Budget()
    key = source_key(args.after)
    old = c.verified()
    if mode != "trace" and (CACHE/(mode+".json")).exists():
        return 0
    for stage in MODES[:MODES.index(mode)]:
        prior = d.read(CACHE/(stage+".json"))
        require(prior["passed"] and prior["identity"] == key, "old controls or out of order")
    rep = RunReporter(title="T-400 "+mode, uses_gpu=True, workers=1, workers_max=1,
                      run_key="t400-"+os.environ[JOB_ENV], artifacts={"result": c.OUT, "state": CACHE/"third.npz"},
                      resume_argv=[sys.executable, str(HERE), *sys.argv[1:]])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
        if budget.elapsed() >= min(LIMIT-15, budget.before+1750):
            raise SegmentEnd

    try:
        check()
        wp.init()
        if mode == "verify":
            import pytest
            done = progress(rep, mode, 1)
            os.environ["T400_GPU_TESTS"] = "1"
            os.environ["T395_GPU_TESTS"] = "1"
            require(pytest.main(["-q", str(TEST), str(d.TESTS)]) == 0, "verification failed")
            evidence = dict(passed=True, max_decrement_keV=m.check_decrement(d.Deck()))
            done(0, "source, identity, counters and restart tests passed")
        elif mode == "bridge":
            evidence = audit_all(rep, key, check)
        elif mode == "controls":
            evidence = controls(d.Deck(), rep, key, check)
        else:
            evidence = trace(d.Deck(), rep, key, check, budget, old)
        if evidence is not None:
            if mode == "trace":
                finish(evidence, key, args.after, budget)
            else:
                evidence.update(identity=key, gpu_s=budget.elapsed())
                write(mode+".json", d.encode(evidence))
                print(mode, "passed", flush=True)
    except InterruptedError:
        rep.close("paused", "T-400 saved for resume")
        return 3
    except SegmentEnd:
        if budget.elapsed() >= LIMIT-15:
            finish(dict(passed=False, reason="cap", mode=mode), key, args.after, budget)
    except Exception as exc:
        rep.close("failed", str(exc))
        raise
    rep.close("finished", "T-400 segment saved")
    return 0


if __name__ == "__main__":
    sys.modules.setdefault(HERE.stem, sys.modules[__name__])
    raise SystemExit(run())
