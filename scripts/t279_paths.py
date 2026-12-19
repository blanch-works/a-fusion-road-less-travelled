"""T-279. GPU path Monte Carlo of the separated throat-and-plug loss set (cross-check of T-277, fuel ions).

The T-271 Warp kernel (scripts/t271_paths.py, imported, not edited) with the loss test generalised to three
parameters. Velocity in sqrt(2T/m), time in tau0, k = u_x^2 + u_y^2, u^2 the full squared speed:
  separated   lost if u^2 >= R_T k  and  u^2 >= x + R_p k     (equality lost)
  sphere      lost if u^2 >= x                                  (no pitch condition)
evaluated in the kernel as  v_z^2 - (R_T - 1) k >= 0  and  v_z^2 - (R_p - 1) k >= x,  which keeps the T-271
expression order, so R_T = R_p = 5 reproduces T-271/T-274 bit for bit (gate 1). Tested at birth (host FP64, as
T-271) and after every step. Collision table, Philox counters, Box-Muller, the estimator
tau = 16/ln[N(16)/N(32)] and its relative SE (tau/16) sqrt(1/N32 - 1/N16) are those of T-271/T-274; the fits
and jackknife are imported from t274_ladder.

Streams: T-271 used stream = 2 batch + species (seed 271000 + stream) and 2 (64 + batch) + species for the
closed control; the gate reruns exactly those. New work uses stream = 2,790,000 + 1000 family + 2 batch + species
(seed = stream); closed controls 2,790,000 + 1000 (10 + family) + species. Rate is the fourth counter word.

Modes (Rule W launcher, GPU slot): run (gate, production, spot points, then score) | score.
"""
import argparse
import json
import math
import sys
from functools import lru_cache
from pathlib import Path
from time import monotonic

import numpy as np
import warp as wp

from c17_batches import ROOT, MIRROR, commit, digest, encode
import t271_mirror as tm
import t274_ladder as tl
import t271_paths as tp
from t271_paths import philox, uniform, RES

HERE = Path(__file__).resolve()
SCRIPTS = HERE.parent
CODE = [HERE, SCRIPTS/"t271_paths.py", SCRIPTS/"t271_mirror.py", SCRIPTS/"t274_ladder.py",
        SCRIPTS/"t277_split.py", SCRIPTS/"c17_batches.py"]
T274_UNITS = ROOT/"logs/t274/gpu"
T277 = ROOT/"findings/t277_split.json"
T278 = ROOT/"findings/t278_map.json"
CACHE = ROOT/"logs/t279"
BACKUP = MIRROR/"t279"
OUT = ROOT/"findings/t279_paths.json"
STREAM0 = 2_790_000
X0 = 113/30
SPECIES = tuple(tm.MASS)
SPOT = (1024, 2048, 4096)
GATE_RATES = (256, 512)
# name: (species, R_T, R_p, x, sphere, rates, family)
CASES = {"design_D": ("D", 5., .3, X0, False, tl.RATES, 0),
         "design_T": ("T", 5., .3, X0, False, tl.RATES, 0),
         "x5.25_D": ("D", 5., .3, 5.25, False, SPOT, 1),
         "rp1_D": ("D", 5., 1., X0, False, SPOT, 2),
         "sphere_D": ("D", 1., 0., X0, True, SPOT, 3)}
AGREE = .03

# ---------------------------------------------------------------- loss sets (pure)

def lost_np(v, rt, rp, x, sphere):
    """Host FP64 birth test. The plug term keeps the T-271 expression order."""
    k = v[:, 0]**2+v[:, 1]**2
    if sphere:
        return v[:, 2]**2+k >= x
    return (v[:, 2]**2-(rt-1)*k >= 0) & (v[:, 2]**2-(rp-1)*k >= x)


def lost_exact(u2, k, rt, rp, x, sphere):
    """The loss set as stated: u^2 >= R_T k and u^2 >= x + R_p k, or u^2 >= x."""
    u2, k = np.asarray(u2, float), np.asarray(k, float)
    if sphere:
        return u2 >= x
    return (u2 >= rt*k) & (u2 >= x+rp*k)


def removed_reference(rt, rp, x, sphere):
    """Isotropic Maxwellian fraction inside the loss set at t = 0."""
    if sphere:
        from scipy.special import gammaincc
        return float(gammaincc(1.5, x))
    import t277_split as ts
    return ts.removed_fraction(rt, rp, x)


# ---------------------------------------------------------------- kernel

@wp.func
def escapes(v: wp.vec3, rt: float, rp: float, x: float, sphere: int):
    k = v[0]*v[0]+v[1]*v[1]
    if sphere != 0:
        if v[2]*v[2]+k >= x:
            return 1
        return 0
    if v[2]*v[2]-(rt-1.0)*k >= 0.0:
        if v[2]*v[2]-(rp-1.0)*k >= x:
            return 1
    return 0


@wp.kernel
def advance(vs: wp.array(dtype=wp.vec3), lost: wp.array(dtype=int),
            table: wp.array(dtype=wp.vec3), stream: int, rate: int, start: int, n: int,
            dt: float, rt: float, rp: float, x: float, sphere: int):
    i = wp.tid()
    if lost[i] >= 0:
        return
    v = vs[i]
    for j in range(n):
        a = wp.dot(v, v)
        pos = wp.sqrt(a)*float(wp.static(RES))
        if pos >= float(wp.static(12*RES)):
            lost[i] = -2
            break
        kk = int(pos)
        f = pos-float(kk)
        z = table[kk]*(1.0-f)+table[kk+1]*f
        p = wp.sqrt(z[1]*dt)
        t = wp.sqrt(z[2]*dt)
        u0, u1, u2, u3 = philox(i, start+j, stream, rate)
        radius = wp.sqrt(-2.0*wp.log(uniform(u0)))
        phase = 6.283185307179586*uniform(u1)
        gx = radius*wp.cos(phase)
        gy = radius*wp.sin(phase)
        gz = wp.sqrt(-2.0*wp.log(uniform(u2)))*wp.cos(6.283185307179586*uniform(u3))
        g = wp.vec3(gx, gy, gz)
        v = v*(1.0-z[0]*dt+(p-t)*wp.dot(g, v)/wp.max(a, 1.e-20))+g*t
        if escapes(v, rt, rp, x, sphere) != 0:
            lost[i] = start+j+1
            break
    vs[i] = v


@wp.kernel
def classify(vs: wp.array(dtype=wp.vec3), out: wp.array(dtype=int), rt: float, rp: float, x: float,
             sphere: int):
    i = wp.tid()
    out[i] = escapes(vs[i], rt, rp, x, sphere)


def classify_gpu(v, rt, rp, x, sphere, device="cuda:0"):
    """Device loss test on FP32 velocities (for tests)."""
    vs = wp.array(np.asarray(v, np.float32), dtype=wp.vec3, device=device)
    out = wp.zeros(len(v), dtype=int, device=device)
    wp.launch(classify, dim=len(v), inputs=[vs, out, float(rt), float(rp), float(x), int(sphere)],
              device=device)
    return out.numpy().astype(bool)


def sample(species, rt, rp, x, sphere, rate, stream, seed, check, device="cuda:0", size=tm.BATCH,
           duration=32):
    """t271_paths.sample with the generalised loss test and explicit stream and seed."""
    rng = np.random.default_rng(seed)
    v = rng.standard_normal((size, 3))/np.sqrt(2.)
    loss = np.where(lost_np(v, rt, rp, x, sphere), 0, -1).astype(np.int32)
    vs = wp.array(v.astype(np.float32), dtype=wp.vec3, device=device)
    lost = wp.array(loss, dtype=int, device=device)
    table = wp.array(tp.coefficients(species), dtype=wp.vec3, device=device)
    for start in range(0, duration*rate, tp.BLOCK):
        if start % (8*tp.BLOCK) == 0:
            wp.synchronize_device(device)
            check()
        wp.launch(advance, dim=size, inputs=[vs, lost, table, stream, rate, start,
                                         min(tp.BLOCK, duration*rate-start), 1./rate,
                                         float(rt), float(rp), float(x), int(sphere)], device=device)
    hit, final = lost.numpy(), vs.numpy().astype(float)
    if hit.min() < -1 or not np.isfinite(final).all() or np.max(np.linalg.norm(final, axis=1)) >= 12.:
        raise ValueError("velocity range")
    return hit, final


def tally(hit, rate):
    T = tm.TIMES
    return dict(counts=[int(((hit < 0) | (hit > t*rate)).sum()) for t in (0, *T)],
                exits=[int((hit == 0).sum())]+[int(((hit > a*rate) & (hit <= b*rate)).sum())
                                               for a, b in zip((0, *T), T)],
                updates=int(np.where(hit < 0, T[-1]*rate, hit).sum()))


def closed_control(species, rt, rp, sphere, rate, stream, seed, check):
    hit, v = sample(species, rt, rp, 200., sphere, rate, stream, seed, check, duration=4)
    m2 = np.sum(v*v, axis=1)
    out = dict(second=float(m2.mean()), fourth=float((m2*m2).mean()))
    if np.any(hit >= 0) or abs(m2.mean()-1.5) > .03 or abs((m2*m2).mean()-3.75) > .17:
        raise ValueError("closed Maxwellian drift")
    return out


def streams(case, batch):
    s, *_, family = CASES[case]
    sp = SPECIES.index(s)
    return STREAM0+1000*family+2*batch+sp, STREAM0+1000*(10+family)+sp


def solve(key, check):
    parts = key.split("/")
    if parts[0] == "gate":
        # T-271 streams, coincident surface, through the new kernel.
        _, label, rate, batch = parts
        rate, batch = int(rate), int(batch)
        s = tm.CASES[label][0]
        idx = 2*batch+SPECIES.index(s)
        closed = None
        if batch == 0:
            tp.verify_rng("cuda:0")
            ci = 2*(2*tm.COUNT+batch)+SPECIES.index(s)
            closed = closed_control(s, 5., 5., False, rate, ci, 271000+ci, check)
        hit, _ = sample(s, 5., 5., X0, False, rate, idx, 271000+idx, check)
        return dict(tally(hit, rate), closed=closed)
    case, rate, batch = parts
    rate, batch = int(rate), int(batch)
    s, rt, rp, x, sphere, _, _ = CASES[case]
    stream, cstream = streams(case, batch)
    closed = None
    if batch == 0:
        tp.verify_rng("cuda:0")
        closed = closed_control(s, rt, rp, sphere, rate, cstream, cstream, check)
    hit, _ = sample(s, rt, rp, x, sphere, rate, stream, stream, check)
    return dict(tally(hit, rate), closed=closed)


# ---------------------------------------------------------------- units and running

def gate_keys():
    return [f"gate/{label}/{rate}/{b}" for rate in GATE_RATES for b in range(tm.COUNT) for label in tm.CASES]


def case_keys(case):
    return [f"{case}/{rate}/{b}" for rate in CASES[case][5] for b in range(tm.COUNT)]


def keys():
    out = gate_keys()
    for rate in tl.RATES:
        for b in range(tm.COUNT):
            out += [f"{c}/{rate}/{b}" for c in ("design_D", "design_T")]
    for c in ("x5.25_D", "rp1_D", "sphere_D"):
        out += case_keys(c)
    return out


def code_hashes():
    return {p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in CODE}


@lru_cache(maxsize=None)
def compute_identity():
    """Hash of everything that decides a unit's numbers: the sealed imports and this file's compute code.
    Analysis code in this file may change without invalidating units."""
    import inspect
    parts = [inspect.getsource(f) for f in (lost_np, sample, tally, closed_control, streams, solve)]
    parts += [inspect.getsource(escapes.func), inspect.getsource(advance.func), repr(CASES), repr(STREAM0)]
    h = code_hashes()
    parts += [h[k] for k in sorted(h) if not k.endswith("t279_paths.py")]
    return digest("\n".join(parts).encode())


def unit_file(key):
    return key.replace("/", "_")+".json"


def load(key):
    p = CACHE/unit_file(key)
    if not p.exists():
        return None
    r = json.loads(p.read_bytes())
    if r["key"] != key or r["compute"] != compute_identity():
        raise ValueError(f"stale unit {key}")
    return r


def t274_unit(label, rate, batch):
    return json.loads((T274_UNITS/f"{label}_{rate}_{batch}.json").read_bytes())["values"]


def gate1(key, values):
    if not key.startswith("gate/"):
        return
    _, label, rate, batch = key.split("/")
    old = t274_unit(label, rate, batch)
    for f in ("counts", "exits", "updates", "closed"):
        if values[f] != old[f]:
            raise ValueError(f"gate 1: {key} {f} {values[f]} != T-274 {old[f]}")


def run():
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    if not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("D unavailable")
    tl.sealed()
    todo = keys()
    rep = RunReporter(title="t279_paths", kind="generic", uses_gpu=True,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"t279_paths:{CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=todo, weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    try:
        for key in todo:
            check()
            r = load(key)
            if r is None:
                rep.unit_started("Units", key)
                rep.set_activity(key)
                t0 = monotonic()
                values = solve(key, check)
                r = dict(key=key, values=values, seconds=monotonic()-t0, code=code_hashes(),
                         compute=compute_identity())
                data = encode(r)
                commit(CACHE/unit_file(key), data)
                commit(BACKUP/"units"/unit_file(key), data)
                print(key, round(r["seconds"], 3), flush=True)
                rep.unit_done("Units", key)
            else:
                rep.unit_done("Units", key, already=True)
            gate1(key, r["values"])
    except InterruptedError:
        rep.close(state="paused", message="Resume at first unfinished unit")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message=f"{len(todo)} units")
    return score()


# ---------------------------------------------------------------- analysis

def analyse_case(case, units):
    """units[rate] = list of per-batch values in batch order."""
    s, rt, rp, x, sphere, rates, _ = CASES[case]
    rates = list(rates)
    batches = [np.array([u["counts"] for u in units[r]]) for r in rates]
    rows, fits = tl.gpu_fits(rates, [b.sum(0) for b in batches])
    for name, se in tl.jackknife(rates, batches).items():
        fits[name]["se_jackknife"] = se
    levels = [dict(steps_per_tau0=r, h=1/r, **row) for r, row in zip(rates, rows)]
    free = (tl.free_power([lv["h"] for lv in levels], [lv["lifetime"] for lv in levels],
                          [lv["se"] for lv in levels]) if len(rates) >= 4 else None)
    n = tm.COUNT*tm.BATCH
    removed = 1-sum(b[0] for b in batches[0])/n
    ref = removed_reference(rt, rp, x, sphere)
    sigma = math.sqrt(ref*(1-ref)/n)
    cone = [abs(1-b[:, 0].sum()/n-ref)/sigma for b in batches]
    conserve = all(np.array_equal(tm.BATCH-np.cumsum(u["exits"]), u["counts"]) for r in rates for u in units[r])
    closed = {str(r): units[r][0]["closed"] for r in rates}
    closed_ok = all(abs(c["second"]-1.5) <= .03 and abs(c["fourth"]-3.75) <= .17 for c in closed.values())
    head = fits[tl.HEADLINE]
    return dict(species=s, R_T=rt, R_p=rp, x=x, sphere=sphere, levels=levels, fits=fits, free_power=free,
                headline=dict(fit=tl.HEADLINE, value=head["intercept"], se_jackknife=head["se_jackknife"],
                              se_formal=head["se"]),
                removed=dict(sampled=float(removed), reference=ref, sigma=sigma,
                             worst_sigmas_over_rates=float(max(cone)), within_3sigma=bool(max(cone) <= 3)),
                exit_conservation=bool(conserve), closed=closed, closed_passed=bool(closed_ok),
                max_relative_se=max(lv["relative_se"] for lv in levels),
                max_late_deviation=max(abs(lv["late_ratio"]-1) for lv in levels),
                monotone_in_dt=tl.monotone([lv["lifetime"] for lv in levels]))


def t278_compare(spot):
    if not T278.exists():
        return None
    import t278_map as tmap
    doc = json.loads(T278.read_bytes())
    out = {}
    for case, r in spot.items():
        rt, rp = (1., 0.) if r["sphere"] else (r["R_T"], r["R_p"])
        p = doc["points"].get(tmap.pid(r["x"], rp, rt))
        if p is None:
            out[case] = None
            continue
        cpu = p[r["species"]]
        g = r["headline"]["value"]
        out[case] = dict(t278_point=tmap.pid(r["x"], rp, rt), cpu_two_mesh=cpu["lifetime"],
                         cpu_three_mesh=cpu.get("three_mesh_lifetime"), gpu=g,
                         gpu_over_cpu_two_mesh=g/cpu["lifetime"]-1,
                         gpu_over_cpu_three_mesh=(g/cpu["three_mesh_lifetime"]-1
                                                  if cpu.get("three_mesh_lifetime") else None))
    return dict(sources={T278.relative_to(ROOT).as_posix(): digest(T278.read_bytes())}, points=out)


def score():
    hashes = code_hashes()
    units, seconds = {}, {}
    for key in keys():
        u = load(key)
        if u is None:
            raise ValueError(f"missing unit {key}")
        gate1(key, u["values"])
        units[key] = u["values"]
        head = key.split("/")[0] if not key.startswith("gate/") else "gate"
        seconds[head] = seconds.get(head, 0.)+u["seconds"]
    gate = dict(units=len(gate_keys()), rates=list(GATE_RATES),
                fields="counts, exits, updates and the closed control equal logs/t274/gpu per batch",
                passed=True)
    cases = {}
    for c, spec in CASES.items():
        per = {r: [units[f"{c}/{r}/{b}"] for b in range(tm.COUNT)] for r in spec[5]}
        cases[c] = analyse_case(c, per)
    t277 = json.loads(T277.read_bytes())
    design = {}
    for s in SPECIES:
        r, cpu = cases[f"design_{s}"], t277["species"][s]
        g = r["headline"]["value"]
        design[s] = dict(gpu=g, gpu_se=r["headline"]["se_jackknife"], cpu_t277=cpu["headline"],
                         cpu_finest=cpu["levels"][-1]["lifetime"],
                         cpu_richardson=cpu["extrapolation"]["richardson_check"],
                         gpu_over_cpu=g/cpu["headline"]-1,
                         gpu_over_cpu_richardson=g/cpu["extrapolation"]["richardson_check"]-1,
                         agree_3pct=bool(abs(g/cpu["headline"]-1) <= AGREE),
                         over_cohen=g/tm.cohen(s, 5., X0),
                         over_t274_coincident_gpu=g/json.loads((ROOT/"findings/t274_ladder.json").read_bytes())
                         ["checks"][s]["gpu_headline"]["value"])
    spot = {c: cases[c] for c in ("x5.25_D", "rp1_D", "sphere_D")}
    gate2 = {s: cases[f"design_{s}"]["removed"] for s in SPECIES}
    checks = dict(gate1=gate, gate2_removed_fraction=gate2,
                  gate2_passed=all(g["within_3sigma"] for g in gate2.values()),
                  removed_spot=all(r["removed"]["within_3sigma"] for r in spot.values()),
                  exit_conservation=all(r["exit_conservation"] for r in cases.values()),
                  closed_moments=all(r["closed_passed"] for r in cases.values()),
                  max_relative_se=max(r["max_relative_se"] for r in cases.values()),
                  max_late_deviation=max(r["max_late_deviation"] for r in cases.values()),
                  methods_agree_3pct=all(d["agree_3pct"] for d in design.values()))
    doc = dict(test="T-279",
               loss_set="u^2 >= R_T k and u^2 >= x + R_p k (k = u_x^2 + u_y^2), or u^2 >= x for the sphere; "
                        "equality lost; tested at birth and after every step",
               streams=dict(new=f"{STREAM0} + 1000 family + 2 batch + species, seed = stream",
                            closed=f"{STREAM0} + 1000 (10 + family) + species",
                            gate="T-271 streams 2 batch + species, seed 271000 + stream"),
               paths=dict(batches=tm.COUNT, per_batch=tm.BATCH, window="16-32 tau0", times=list(tm.TIMES)),
               checks=checks, design=design, cases=cases, t278_comparison=t278_compare(spot),
               wall_seconds=seconds, device=wp.get_device("cuda:0").name, warp=wp.__version__,
               notes=["Lifetime 16/ln[N(16)/N(32)] in tau0; relative_se (tau/16) sqrt(1/N32 - 1/N16); "
                      "headline tau = a + b sqrt(h), h = 1/steps per tau0, weighted fit over all levels of "
                      "the case, error by jackknife over the 32 batches (t274_ladder, imported).",
                      "Design: D and T at x = 113/30, R_T = 5, R_p = 0.3, five levels 256 to 4096. Spot points "
                      "D only at 1024, 2048, 4096.",
                      "Removed fraction compared with t277_split.removed_fraction (sphere: Q(3/2, x)); "
                      "sigma = sqrt(p(1-p)/N) at N = 32 x 65,536 per level, every level checked.",
                      "Path count unchanged from T-274 (2,097,152 per level): the relative SE at tau near "
                      "100 tau0 is below 0.5% without more paths."],
               sources=dict(hashes, **{p.relative_to(ROOT).as_posix(): digest(p.read_bytes())
                                       for p in (T277, ROOT/"findings/t274_ladder.json")}))
    data = encode(doc)
    for path in (OUT, BACKUP/OUT.name):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        if digest(path.read_bytes()) != digest(data):
            raise ValueError(f"readback {path}")
    print(digest(data), json.dumps({k: v for k, v in checks.items() if isinstance(v, bool)}), flush=True)
    for s, d in design.items():
        print(s, round(d["gpu"], 3), "+-", round(d["gpu_se"], 3), "T-277", round(d["cpu_t277"], 3),
              f"{100*d['gpu_over_cpu']:+.2f}%", flush=True)
    for c, r in spot.items():
        print(c, round(r["headline"]["value"], 3), "+-", round(r["headline"]["se_jackknife"], 3), flush=True)
    return 0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("run", "score"))
    return run() if parser.parse_args().mode == "run" else score()


if __name__ == "__main__":
    raise SystemExit(main())
