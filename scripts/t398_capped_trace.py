"""T-398. Rule W GPU segments. Run verify, mesh to its gate, then conditional production.

Each call takes at most one segment. The controller queues at most one more.
Only completed production segments count as looks. Recovery saves have no scores.
"""
import argparse
import csv
import io
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time

HERE = Path(__file__).resolve()
ROOT = HERE.parents[1]
CACHE = ROOT / "logs/t398"
VERDICT = CACHE / "verdict.json"
# A previously queued job must do nothing after a decision, even before Warp import.
if __name__ == "__main__" and VERDICT.exists() and sys.argv[1:] != ["desk"]:
    raise SystemExit(0)

import numpy as np

sys.path.insert(0, str(HERE.parent))
import t395_direct_slowing as d  # noqa: E402
from opentrap.launch import JOB_ENV, read_jobs_map  # noqa: E402
from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority  # noqa: E402

PLAN = "89a9fdf61391d1f08a819352a25f57059eaa7714"
BRIEF = "bdf3f640399b35bc0fc05879f143cb11c06f1207"
TEST = ROOT / "tests/test_t398_capped_trace.py"
OUT = ROOT / "findings/t398_capped_trace.json"
BACKUP = d.MIRROR / "t398"
COARSE, FINE, PROD = "coarse", "fine", "production"
MESH_STREAM, PROD_STREAM = d.STREAM+2, 3980000
N, N_MESH, K = 8192, 1024, 1024
Z = 3.21
HOT = 1000.
LIMIT_A, LIMIT_B = 4200., 43200.
SEGMENT = 1728.
MAX_LOOKS = 26
SAVE_INTERVAL = 20.
require = d.require


def write(name, data):
    for root in (BACKUP, CACHE):
        d.replace_checked(root/name, data)


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT,
                                   creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))


def pin(after, production):
    git("merge-base", "--is-ancestor", after, "origin/main")
    git("merge-base", "--is-ancestor", PLAN, after)
    for path in (HERE, TEST):
        require(path.read_bytes() == git("show", after+":"+path.relative_to(ROOT).as_posix()),
                "uncommitted driver or test")
    baseline = d.read(d.OUT)
    require(baseline["passed"] and baseline["units"]["mesh"]["passed"], "T-395 controls")
    source = d.inputs()
    for name, digest in baseline["sources"].items():
        if not name.startswith("notes/"):
            require(source[name] == digest, "T-395 input changed: "+name)
    spec = "notes/t390_t392_reopening_tests.md"
    frozen = git("show", BRIEF+":"+spec).split(b"## T-398 ")[1].strip()
    require((ROOT/spec).read_bytes().split(b"## T-398 ")[1].strip().startswith(frozen),
            "T-398 brief changed")
    manifest = dict(brief=BRIEF, plan=PLAN, source=d.sources([HERE, TEST, d.OUT]),
                    stage0=d.digest(d.OUT.read_bytes()), z=Z, streams=[MESH_STREAM, PROD_STREAM])
    key = d.digest(d.encode(manifest))
    for root in (BACKUP, CACHE):
        d.commit(root/"manifests"/(key+".json"), d.encode(manifest))
    if production:
        sealed = git("show", after+":"+OUT.relative_to(ROOT).as_posix())
        gate = json.loads(sealed)
        require(gate["stage1"]["passed"] and gate["identity"] == key and
                sealed == (CACHE/"stage1.json").read_bytes(), "missing committed stage 1 pass")
    return key


def well_flags(n):
    with np.load(d.BIRTHS) as f:
        return f["lam"][:n] > 1/f["H"][:n]


def mean_se(x):
    return float(np.mean(x)), float(np.std(x, ddof=1)/np.sqrt(len(x)))


def verdict(w, hot, upper, upper_hot, capped):
    """Each pair contains the mean and the SE of that precise observable."""
    bounds = dict(lower_hot=hot[0]-Z*hot[1], lower=w[0]-Z*w[1],
                  upper=upper[0]+Z*upper[1], upper_hot=upper_hot[0]+Z*upper_hot[1])
    if bounds["lower_hot"] > 10:
        result = "miss_hot"
    elif bounds["lower"] > 15:
        result = "miss_total"
    elif bounds["upper"] <= 15 and bounds["upper_hot"] <= 10:
        result = "pass"
    else:
        result = "unresolved" if capped else "continue"
    return result, bounds


def shape(x):
    positive = x[x > 0]
    centred = x-x.mean()
    rms = np.sqrt(np.mean(centred**2))
    return dict(zero_fraction=float(np.mean(x == 0)), n_positive=len(positive),
                skewness=float(np.mean((centred/rms)**3)) if rms else None,
                positive_percentiles_points={str(q): float(np.percentile(positive, q))
                                             for q in (0, 5, 25, 50, 75, 95, 100)} if len(positive) else {})


def score(arr, below, well, capped=False):
    e = arr["st"][:, d.E]
    wall = arr["status"] == 1
    live = arr["status"] == 0
    require(len(well) == len(e) == len(below) and np.isfinite(e).all() and
            np.all(e > 0) and np.isin(arr["status"], [0, 1, 2]).all(), "invalid ledger")
    x = np.where(wall, 100*e/d.BIRTH, 0.)
    h = np.where(e >= HOT, x, 0.)
    l = np.where(live, 100*e/d.BIRTH, 0.)
    c = np.where(live, np.maximum(100., l), 0.)
    columns = dict(W=x, W_hot=h, L=l, L_hot=np.where(e >= HOT, l, 0.), C=c, WC=x+c, HC=h+c)
    stats = {k: mean_se(v) for k, v in columns.items()}
    call, bounds = verdict(stats["W"], stats["W_hot"], stats["WC"], stats["HC"], capped)

    def split(mask):
        return dict(n=int(mask.sum()), lost=int((wall & mask).sum()), hot=int(((h > 0) & mask).sum()),
                    W=float(x[mask].sum()/len(x)), W_hot=float(h[mask].sum()/len(x)))

    bins = [0., 100., 300., HOT, 2000., 3000., d.BIRTH, 3600., 12000.]
    counts, _ = np.histogram(e[wall], bins=bins)
    points, _ = np.histogram(e[wall], bins=bins, weights=x[wall]/len(x))
    require(int(counts.sum()) == int(wall.sum()) and abs(float(points.sum())-x.mean()) < 1.e-9,
            "loss bins did not close")
    return dict(**{k: v[0] for k, v in stats.items()}, **{"se_"+k: v[1] for k, v in stats.items()},
                **bounds, verdict=call, live=int(live.sum()), births=len(x), well_fraction=float(well.mean()),
                well=split(well), other=split(~well), reheated=split(below & (h > 0)),
                max_loss_over_birth=float(x.max()/100) if wall.any() else None,
                above_birth=int((wall & (e > d.BIRTH)).sum()), shape={"x": shape(x), "h": shape(h)},
                bins=dict(edges_keV=bins, counts=counts.tolist(), wall_points=points.tolist()))


def mesh_score(coarse, fine):
    pair = d.paired_shifts(coarse, fine)
    stats = {COARSE: d.metrics(coarse), FINE: d.metrics(fine)}
    passed = all(v["upper_points"] <= 1 for v in pair.values()) and all(
        abs(v["ledger"]["mean_keV"]) <= 3*v["ledger"]["se_keV"] for v in stats.values())
    return dict(passed=bool(passed), changes=pair, **stats)


def next_depth(arr, below):
    """Do not skip a possible cold step, even if the endpoint is hot again.

    For u >= sqrt(1000/30), h <= 1.31e-6 and u < 20, the parallel
    speed decrease is at most A*h*u + sqrt(C*h)*8.2. Tangent kicks only
    increase speed. Two Box-Muller draws clipped by uniform's midpoint
    floor 2^-24 give |g| <= sqrt(2)*sqrt(48 ln 2) < 8.2. The table and
    resulting <1.6 keV one-step decrement are checked at startup. The
    cumulative orbit error can change by at most twice its absolute peak.
    Recheck the actual peak after every launch. The last step can cross.
    """
    watch = (arr["status"] == 0) & ~below
    if not watch.any():
        return K
    state = arr["st"]
    least = float(state[watch, d.E].min())
    bound = 2.+2*float(state[watch, d.PEAK].max())
    return min(K, 1+max(0, int((least-HOT)/bound)))


def check_decrement(deck):
    h = .1/deck.sp["v"]/d.TAU
    agg = deck.coeff[0].numpy()
    begin = int(np.sqrt(HOT/d.TEMP)*d.th.RES)-2
    a, c = agg[begin:, :2].max(axis=0).astype(float)*1.001
    drop = 2*d.TEMP*20*(a*h*20+math.sqrt(c*h)*8.2)
    require(h <= 1.31e-6 and drop < 1.6, "cold crossing bound")
    return float(drop)


class Paths:
    """T-395 Batch owns the entire push. Only the host observes completed steps."""
    def __init__(self, deck, kind, arr, below, done):
        self.deck, self.kind, self.arr, self.below, self.done = deck, kind, arr, below, done
        self.trace = self.make(arr)

    def make(self, arr):
        return d.Batch(self.deck, arr["st"], saved=arr, dx=.05 if self.kind == FINE else .1,
                       stream=PROD_STREAM if self.kind == PROD else MESH_STREAM)

    def advance(self, remaining):
        watch = self.kind == PROD
        size = min(remaining, next_depth(self.arr, self.below) if watch else K)
        self.trace.advance(size)
        after = self.trace.arrays()
        if watch:
            if size > 1:
                # If the reserved 0.4 keV for additional peak growth ever
                # fails, discard this unobserved block and execute one step.
                exposed = (self.arr["status"] == 0) & ~self.below
                margin = self.arr["st"][exposed, d.E]-HOT
                bound = 1.6+2*after["st"][exposed, d.PEAK]
                if np.any(margin < (size-1)*bound):
                    self.trace = self.make(self.arr)
                    self.trace.advance(1)
                    size, after = 1, self.trace.arrays()
            self.below |= (after["status"] == 0) & (after["st"][:, d.E] < HOT)
        self.arr = after
        self.done += size

def pack(paths, key, rows):
    buf = io.BytesIO()
    np.savez(buf, identity=key, done=paths.done, below=paths.below,
             rows=np.frombuffer(d.encode(rows), dtype=np.uint8), **paths.arr)
    return buf.getvalue()


def unpack(data, key):
    with np.load(io.BytesIO(data), allow_pickle=False) as z:
        require(str(z["identity"]) == key, "checkpoint identity mismatch")
        arr = {k: z[k] for k in ("st", "step", "status")}
        count = int(z["done"])
        require(np.all(arr["step"][arr["status"] == 0] == count), "lost counter synchrony")
        return arr, z["below"], count, json.loads(z["rows"].tobytes())


def resume(deck, name, identity):
    key = identity+"-"+name
    path = CACHE/(name+".npz")
    if path.exists():
        arr, below, done, rows = unpack(path.read_bytes(), key)
    else:
        require(not (BACKUP/path.name).exists(), "missing primary state, recover mirror before resuming")
        size = N if name == PROD else N_MESH
        arr = dict(st=deck.physical(size), step=np.zeros(size, np.int32), status=np.zeros(size, np.int32))
        below, done, rows = np.zeros(size, dtype=bool), 0, []
    return Paths(deck, name, arr, below, done), rows


def save(paths, identity, rows):
    data = pack(paths, identity+"-"+paths.kind, rows)
    write(paths.kind+".npz", data)
    return d.digest(data)


FIELDS = ("look", "physical_ms", "gpu_s", "W", "W_hot", "L", "L_hot", "C",
          "se_W", "se_W_hot", "se_L", "se_L_hot", "se_C", "se_WC", "se_HC",
          "lower", "lower_hot", "upper", "upper_hot", "live", "verdict")


def publish(rows):
    out = io.StringIO()
    writer = csv.DictWriter(out, fieldnames=FIELDS, extrasaction="ignore", delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    write("checkpoints.tsv", out.getvalue().encode())
    write("looks.json", d.encode(rows))


class Budget:
    """Charge launcher slot time including imports and relaunches. Queue time is free."""
    def __init__(self, production):
        jobs = read_jobs_map()
        jid = os.environ[JOB_ENV]
        prefix = "T398-B-" if production else "T398-A-"
        require(jobs[jid]["name"].startswith(prefix) and jobs[jid]["slot"] == "gpu", "wrong Rule W job")
        self.started = jobs[jid]["started_at"]
        self.before = sum(r["ended_at"]-r["started_at"] for r in jobs.values()
                          if r["name"].startswith(prefix) and r.get("ended_at") and r.get("started_at"))
        self.limit = LIMIT_B if production else LIMIT_A

    def elapsed(self):
        return self.before+time.time()-self.started

    def remaining(self):
        return self.limit-self.elapsed()


def finish(doc):
    raw = d.encode(doc)
    write("result.json", raw)
    d.replace_checked(OUT, raw)
    write("verdict.json", d.encode(dict(verdict=doc["verdict"], result_sha256=d.digest(raw))))
    print("VERDICT", doc["verdict"], flush=True)


def stage1(deck, identity, budget, run_block):
    steps = math.ceil(.020*deck.sp["v"]/.1)
    coarse, _ = resume(deck, COARSE, identity)
    if coarse.done < steps:
        run_block(coarse, steps, [])
        if coarse.done < steps or not (CACHE/"fine.npz").exists():
            return
    fine, _ = resume(deck, FINE, identity)
    target = steps if fine.done < steps else 2*steps
    run_block(fine, target, [])
    if fine.done == 2*steps:
        result = mesh_score(coarse.arr, fine.arr)
        result.update(n=N_MESH, coarse_steps=steps, fine_steps=2*steps, ms=1000*steps*coarse.trace.dt,
                      stream=MESH_STREAM, gpu_s=budget.elapsed())
        doc = dict(test="T-398", identity=identity, brief=BRIEF, plan=PLAN,
                   tests=d.read(CACHE/"tests.json"), stage1=result, production=None,
                   verdict="stage1_pass" if result["passed"] else "unresolved_mesh")
        write("stage1.json", d.encode(doc))
        d.replace_checked(OUT, d.encode(doc))
        if not result["passed"]:
            finish(doc)
        print("STAGE 1", result, flush=True)


def production(deck, identity, budget, run_block):
    paths, rows = resume(deck, PROD, identity)
    if rows:
        publish(rows)
    if not rows or rows[-1]["verdict"] == "continue":
        require(len(rows) < MAX_LOOKS, "26-look cap")
        run_block(paths, None, rows)
        exhausted = budget.remaining() <= 15
        # A partial segment (pre-emption, PAUSE or process restart) may
        # save state but cannot consume an extra statistical look.
        if not exhausted and paths.trace.live and budget.elapsed() < SEGMENT*(len(rows)+1)-1:
            return
        require(len(rows)+1 < MAX_LOOKS or exhausted or not paths.trace.live, "spare look exhausted")
        row = score(paths.arr, paths.below, well_flags(N), capped=exhausted or not paths.trace.live)
        row.update(look=len(rows)+1, gpu_s=budget.elapsed(), physical_ms=paths.done*paths.trace.dt*1000,
                   depth=paths.done, physics=d.metrics(paths.arr))
        rows.append(row)
        state_hash = save(paths, identity, rows)
        write(f"look{len(rows):02d}.json", d.encode(dict(row=row, state_sha256=state_hash)))
        publish(rows)
        print("LOOK", {key: row[key] for key in FIELDS}, flush=True)
    result = rows[-1]["verdict"]
    if result != "continue":
        doc = d.read(CACHE/"stage1.json")
        doc.update(production=dict(stream=PROD_STREAM, n=N, looks=rows, margin=Z,
                                   state_sha256=d.digest((CACHE/"production.npz").read_bytes())),
                   verdict=result)
        finish(doc)


def run():
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("verify", "mesh", "production"))
    parser.add_argument("--after", required=True)
    args = parser.parse_args()
    mode = args.mode
    prod = mode == PROD
    if not prod and (CACHE/"stage1.json").exists():
        return 0
    budget = Budget(prod)
    identity = pin(args.after, prod)
    if mode != "verify":
        require(d.read(CACHE/"tests.json")["identity"] == identity, "test the exact driver first")
    require(Path(d.MIRROR.anchor).is_dir(), "D drive absent")
    job = os.environ[JOB_ENV]
    rep = RunReporter(title="T-398 "+mode, uses_gpu=True, workers=1, workers_max=1,
                      run_key="t398-"+job, artifacts={"score": CACHE/"checkpoints.tsv", "result": OUT},
                      resume_argv=[sys.executable, str(HERE), *sys.argv[1:]])

    def paused():
        return pause.requested() or rep.control().pause

    def run_block(paths, target, rows):
        # A scheduled decision is independent of internal recovery saves.
        stop = min(budget.before+1760., budget.limit-12.)
        if prod:
            stop = min(stop, SEGMENT*(len(rows)+1))
        step0 = paths.done
        total = max(1, math.ceil((stop-budget.elapsed())/SAVE_INTERVAL) if prod
                    else math.ceil((target-step0)/32768))
        keys = [str(i+1) for i in range(total)]
        rep.plan([Phase(paths.kind, keys=keys, weights_quality="prior")])
        unit = 0
        rep.unit_started(paths.kind, keys[0])
        next_save, next_check = time.monotonic()+SAVE_INTERVAL, 0.
        try:
            while paths.trace.live and (target is None or paths.done < target):
                now = time.monotonic()
                if now >= next_check:
                    if paused():
                        raise InterruptedError
                    next_check = now+.35
                if budget.elapsed() >= stop:
                    break
                paths.advance(K if target is None else target-paths.done)
                if (prod and now >= next_save) or (not prod and paths.done-step0 >= (unit+1)*32768):
                    save(paths, identity, rows)
                    if unit < total-1:
                        rep.unit_done(paths.kind, keys[unit])
                        unit += 1
                        rep.unit_started(paths.kind, keys[unit])
                    message = (f"{paths.kind} {paths.done*paths.trace.dt*1000:.5f} ms, "
                               f"{paths.trace.live} live, {budget.elapsed():.1f} GPU s")
                    rep.set_activity(message)
                    print(message, flush=True)
                    next_save = time.monotonic()+SAVE_INTERVAL
            if paused():
                raise InterruptedError
        finally:
            save(paths, identity, rows)
        rep.unit_done(paths.kind, keys[unit])
        if budget.remaining() <= 15 and not prod and paths.done < target:
            raise TimeoutError("stage 1 cap reached with partial state")

    try:
        if budget.remaining() < 8 and not prod:
            raise TimeoutError("stage 1 cap")
        if paused():
            raise InterruptedError
        d.wp.init()
        deck = d.Deck()
        drop = check_decrement(deck)
        if mode == "verify":
            import pytest
            rep.plan([Phase("verify", keys=["tests"], weights_quality="prior")])
            rep.unit_started("verify", "tests")
            os.environ["T398_GPU_TESTS"] = "1"
            require(pytest.main(["-q", str(TEST)]) == 0, "T-398 validation failed")
            proof = dict(identity=identity, max_decrement_keV=drop, gpu_s=budget.elapsed(), device=d.DEV)
            write("tests.json", d.encode(proof))
            rep.unit_done("verify", "tests")
        elif prod:
            production(deck, identity, budget, run_block)
        else:
            stage1(deck, identity, budget, run_block)
    except InterruptedError:
        rep.close("paused", "T-398 paused, resume from saved state")
        return 3
    except Exception as exc:
        rep.close("failed", str(exc))
        raise
    rep.close("finished", "T-398 segment saved")
    return 0


def planning_power(se):
    """One pre-specified look. Gaussian plug-in powers for a ±1 point margin."""
    from scipy.special import ndtr
    width = np.maximum(0., 1/se-2)
    passed = 1-2*ndtr(-width)
    return dict(se_points=se.tolist(), pass_at_zero=passed.tolist(),
                fail_at_one=(1-(ndtr(width-1/se)-ndtr(-width-1/se))).tolist(),
                joint_zero_floor=float(max(0., 1-sum(1-passed)-4*ndtr(-3.))))


def clock_proxies(sec_ms, remaining):
    """T-395's inverse mean clock. Only birth radii, no observed wall losses."""
    from scipy.integrate import cumulative_trapezoid
    from scipy.special import erfcx
    clock = d.read(d.DESK)["closing_desk"]["clock"]
    with np.load(d.BIRTHS) as births:
        density = 1-((births["X1"]**2+births["X2"]**2)/d.th.A**2)**2
    u = np.linspace(np.sqrt(d.BIRTH/d.TEMP), 1., 65537)
    c = d.th.ta.aggregate(u)[:, 1]
    t = d.TAU*cumulative_trapezoid((1+np.sqrt(np.pi)*erfcx(u)/(2*u))/(u*c), -u, initial=0)
    energy = (u/u[0])**2
    reward = cumulative_trapezoid(energy, t, initial=0)
    hot = np.interp(HOT/d.BIRTH, energy[::-1], t[::-1])
    require(len(density) == 65536 and np.all(density > 0) and
            np.allclose([hot, t[-1], (t[-1]/density).mean()],
                        [clock["1000"]["peak_s"], clock["30"]["peak_s"], clock["30"]["birth_mean_s"]],
                        rtol=1.e-8), "T-394 clocks")

    def proxy(seconds, factor):
        cap = seconds/sec_ms/factor/1000
        local = np.minimum(cap*density, hot)
        exposure = np.interp(local, t, reward)/density
        full = np.interp(hot, t, reward)/density
        return dict(hours=seconds/3600, physical_s=cap, charge_points=float(100*np.mean(cap < t[-1]/density)),
                    hot_crossed=float(np.mean(cap >= hot/density)),
                    hot_energy_time_complete=float(exposure.sum()/full.sum()))

    return {str(factor): dict(standalone=proxy(LIMIT_B, factor),
                              after_35ms_pair=proxy(remaining-35*3*factor*sec_ms, factor))
            for factor in (1, 2)}


def desk():
    """Post-stop CPU arithmetic only. Preserve the frozen score and all checkpoints."""
    from scipy.stats import beta, binom
    raw = (CACHE/"stage1.json").read_bytes()
    result = json.loads(raw)
    require(d.digest(raw) == "b55ce11a63cdba5103d3e7aac9d419daf19607fa383fbb56253f696785f64398"
            and result["verdict"] == "unresolved_mesh", "wrong source")
    stage = result["stage1"]
    units = d.read(d.OUT)["units"]
    drift, obs, files = {}, [], {}
    for name in (COARSE, FINE):
        data = (CACHE/(name+".npz")).read_bytes()
        require(data == (BACKUP/(name+".npz")).read_bytes(), "mirror")
        files[name] = d.digest(data)
        a, _, done, rows = unpack(data, result["identity"]+"-"+name)
        require(not rows and done == stage[name+"_steps"] and d.metrics(a) == stage[name], "stage 1")
        obs.append((a["st"][:, d.T, None], d.mesh_observables(a)))
        mesh = d.CACHE/"controls"/units["mesh"]["identity"]/(name+".npz")
        with np.load(mesh) as z:
            p1 = z["st"][:N_MESH, d.PEAK]/d.BIRTH
        p = a["st"][:, d.PEAK]/d.BIRTH
        require(np.all(p >= p1), "T-395 shared prefix")
        drift[name] = dict(peak_1ms=float(p1.max()), peak_20ms=float(p.max()),
                           peak_rows=[int(p1.argmax()), int(p.argmax())],
                           median_1ms=float(np.median(p1)), median_20ms=float(np.median(p)),
                           over_reference=int((p > 5.e-6).sum()),
                           points_700ms=[float(100*p.max()*35**k) for k in (0, .5, 1.)])

    curve, variances = {}, {}
    for ms in (1, 5, 10, 15, 20):
        h = (ms if ms < 20 else stage["ms"])/1000
        coarse, fine = (np.where(t <= h, col, 0.) for t, col in obs)
        diff = 100*(coarse-fine)
        variances[ms] = diff.var(axis=0, ddof=1)
        curve[str(ms)] = dict(coarse_only=int((diff[:, 0] > 0).sum()), fine_only=int((diff[:, 0] < 0).sum()),
                              shift_points=diff.mean(0).tolist(), se_points=np.sqrt(variances[ms]/N_MESH).tolist())
    for i, name in enumerate(("hits", "gross", "hot")):
        check = stage["changes"][name]
        for field in ("shift_points", "se_points"):
            require(abs(curve["20"][field][i]-check[field]) < 1.e-10, "reconstructed gate")
    discord = curve["20"]["coarse_only"]+curve["20"]["fine_only"]
    q = discord/N_MESH
    upper = float(beta.ppf(.95, discord+1, N_MESH-discord))
    # Null model of the discrete hit gate conditional on m discordant births.
    def chance(m):
        j = np.arange(m+1)
        net = 2*j-m
        se = 100*np.sqrt((m-net**2/N_MESH)/(N_MESH*(N_MESH-1)))
        return float(binom.pmf(j, m, .5)[100*abs(net)/N_MESH+2*se <= 1].sum())

    require(binom.sf(128, N_MESH, q) < 1.e-16, "binomial tail")
    null = sum(binom.pmf(m, N_MESH, q)*chance(m) for m in range(129))
    rate = units["time8192"]["seconds_per_ms"]
    plan = {}
    for ms in (20, 35, 50, 100):
        se = np.sqrt(variances[20]*ms/20/N)
        late = np.maximum(0., variances[20]-variances[10])/10
        plan[str(ms)] = dict(base=planning_power(se), stress=planning_power(se*np.sqrt(upper/q)),
                             last_10ms_se=np.sqrt((variances[20]+(ms-20)*late)/N).tolist(),
                             pair_hours=3*ms*rate/3600)
    spent = 19.832+7.570+1614.666+1202.087+1196.522-411.539
    remaining = 13.2*3600-spent
    report = dict(stage1_sha256=d.digest(raw), states=files, columns=["hits", "gross", "hot"],
                  curve=curve, drift=drift, discordance=q, upper95=upper, conditional_hits_null=chance(discord),
                  binomial_hits_null=float(null), old=planning_power(np.sqrt(variances[20]/N_MESH)),
                  plan8192=plan, gpu_seconds_per_ms=rate, spent=spent, remaining=remaining,
                  clocks=clock_proxies(rate, remaining))
    write("desk.json", d.encode(report))
    d.replace_checked(OUT, d.encode(dict(result, desk=report)))
    print("Stage 1 reproduced. Desk arithmetic only.")
    return 0


if __name__ == "__main__":
    if sys.argv[1:] == ["desk"]:
        raise SystemExit(desk())
    sys.modules.setdefault(HERE.stem, sys.modules[__name__])
    raise SystemExit(run())
