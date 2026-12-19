"""T-305 part B (GPU). The kinetic electron end-loss factor on the three-face envelope of the resolved end cell.

Escape set (y = u^2 and k = central perpendicular energy, both in T_e; notes/t289_end_cell_profile.md section 2):
    y >= max{ x + r_W k,  (x - delta) + r_O k,  R_T k }
at the 3 T ratios R_T = 25/3, r_O = 8/3, r_W = 0.25/3 and the 5 T ratios 5, 1.6, 0.05; delta = the wall-minus-outer-
mirror drop, 30 kV in units of T_e: 1.0 (30 keV) and 1.25 (24 keV); x = 7, 8, 9.

One trajectory set per (ratios, x) records three first-exit times: the two-face mask (R_T, r_W, x) of T-287 and the
three-face masks at delta = 1.0 and 1.25 (common paths; the three-face sets are subsets, so the path runs on until
the last mask is crossed). The velocity step is T-287's `advance` line for line (Philox counter = step index, so a
path's draws do not depend on when it is removed); the two-face test is T-287's expression; the third face adds
v_z^2 - (r_O - 1) k >= x - delta. Same ladder and 16-32 tau_0e window as T-287 (scored in t305_score.py).

Gates: (1) delta huge: both three-face hit records equal T-287's two-face sampler (t287_electrons.sample) on the
same stream bit for bit; (2) r_O = r_W: the same; (3) this kernel's two-face slot equals T-287's sampler; (4) the
prompt-loss fraction of 2^22 host Maxwellian samples against the analytic three-face cone (within 3 sigma), and the
analytic cone at delta huge against T-277's two-face removed fraction; (5) ordering hit2 <= hit(1.25) <= hit(1.0).
Streams: 3,060,000 + 1000 family + batch (families 0-5), gates 3,069,000+; seed = stream.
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
from t271_paths import philox, uniform, verify_rng
import t271_paths as tp
import t279_paths as t9
import t287_electrons as te

HERE = Path(__file__).resolve()
CACHE = ROOT/"logs/t305b"
BACKUP = MIRROR/"t305"/"b"
GATES = CACHE/"gates.json"
STREAM0 = 3_060_000
GATE_STREAM = 3_069_000
DELTAS = (1.0, 1.25)
RATIOS = {"3T": (25/3, 8/3, .25/3), "5T": (5., 1.6, .05)}
F_GUESS = {7: .17, 8: .16, 9: .15}                  # two-face r_W guess; the delta = 1 mask lives about 1/0.85 longer
N_LEVEL = 2000
RES, TOP = te.RES, te.TOP


def case_list():
    out, fam = {}, 0
    for lab, (rt, ro, rw) in RATIOS.items():
        for x in (7, 8, 9):
            out[f"{lab}_x{x}"] = dict(ratios=lab, rt=rt, ro=ro, rw=rw, x=float(x), fam=fam)
            fam += 1
    return out


CASES = case_list()


def tau_guess(name):
    c = CASES[name]
    return te.pastukhov(c["x"], c["rt"])*F_GUESS[int(c["x"])]/.85


def batches(name):
    return max(8, math.ceil(N_LEVEL*tau_guess(name)/(16*te.BATCH)))


def stream_of(name, batch):
    return STREAM0+1000*CASES[name]["fam"]+batch


# ---------------------------------------------------------------- kernel
@wp.func
def two_face(v: wp.vec3, rt: float, rp: float, x: float):
    k = v[0]*v[0]+v[1]*v[1]
    if v[2]*v[2]-(rt-1.0)*k >= 0.0:
        if v[2]*v[2]-(rp-1.0)*k >= x:
            return 1
    return 0


@wp.func
def outer_face(v: wp.vec3, ro: float, xo: float):
    k = v[0]*v[0]+v[1]*v[1]
    if v[2]*v[2]-(ro-1.0)*k >= xo:
        return 1
    return 0


@wp.kernel
def advance3(vs: wp.array(dtype=wp.vec3), lost: wp.array2d(dtype=int), ex: wp.array2d(dtype=float),
             tab: wp.array(dtype=wp.vec3), stream: int, rate: int, start: int, n: int,
             dt: float, rt: float, rw: float, x: float, ro: float, xo1: float, xo2: float):
    i = wp.tid()
    if lost[i, 0] >= 0 and lost[i, 1] >= 0 and lost[i, 2] >= 0:
        return
    v = vs[i]
    for j in range(n):
        a = wp.dot(v, v)
        pos = wp.sqrt(a)*float(wp.static(RES))
        if pos >= float(wp.static(TOP*RES)):
            for m in range(3):
                if lost[i, m] < 0:
                    lost[i, m] = -2
            break
        kk = int(pos)
        f = pos-float(kk)
        z = tab[kk]*(1.0-f)+tab[kk+1]*f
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
        if two_face(v, rt, rw, x) != 0:
            e = wp.dot(v, v)
            if lost[i, 0] < 0:
                lost[i, 0] = start+j+1
                ex[i, 0] = e
            if lost[i, 1] < 0:
                if outer_face(v, ro, xo1) != 0:
                    lost[i, 1] = start+j+1
                    ex[i, 1] = e
            if lost[i, 2] < 0:
                if outer_face(v, ro, xo2) != 0:
                    lost[i, 2] = start+j+1
                    ex[i, 2] = e
            if lost[i, 1] >= 0 and lost[i, 2] >= 0:
                break
    vs[i] = v


def lost3_np(v, rt, ro, rw, x, d):
    k = v[:, 0]**2+v[:, 1]**2
    return t9.lost_np(v, rt, rw, x, False) & (v[:, 2]**2-(ro-1)*k >= x-d)


def sample3(tab, rt, ro, rw, x, deltas, rate, stream, seed, check, size=te.BATCH, duration=32, steps=None,
            device="cuda:0"):
    rng = np.random.default_rng(seed)
    v = rng.standard_normal((size, 3))/np.sqrt(2.)
    masks = [t9.lost_np(v, rt, rw, x, False)] + [lost3_np(v, rt, ro, rw, x, d) for d in deltas]
    loss = np.column_stack([np.where(m, 0, -1) for m in masks]).astype(np.int32)
    e0 = np.sum(v*v, axis=1)
    ex0 = np.column_stack([np.where(m, e0, 0.) for m in masks]).astype(np.float32)
    vs = wp.array(v.astype(np.float32), dtype=wp.vec3, device=device)
    lost = wp.array(loss, dtype=int, device=device)
    ex = wp.array(ex0, dtype=float, device=device)
    tb = wp.array(tab, dtype=wp.vec3, device=device)
    total = duration*rate if steps is None else steps
    for start in range(0, total, tp.BLOCK):
        if start % (8*tp.BLOCK) == 0:
            wp.synchronize_device(device)
            check()
        wp.launch(advance3, dim=size, inputs=[vs, lost, ex, tb, stream, rate, start, min(tp.BLOCK, total-start),
                                              1./rate, float(rt), float(rw), float(x), float(ro),
                                              float(x-deltas[0]), float(x-deltas[1])], device=device)
    hit, e = lost.numpy(), ex.numpy().astype(float)
    if hit.min() < -1:
        raise ValueError("velocity range")
    return hit, e


def solve(key, check):
    name, rate, b = key.split("/")
    c = CASES[name]
    s = stream_of(name, int(b))
    hit, e = sample3(te.table(True), c["rt"], c["ro"], c["rw"], c["x"], DELTAS, int(rate), s, s, check)
    return {lab: te.tally(hit[:, m], e[:, m], int(rate)) for m, lab in enumerate(("two", "d1.0", "d1.25"))}


# ---------------------------------------------------------------- analytic prompt cone
def prompt_fraction(rt, ro, rw, x, d):
    """Isotropic Maxwellian fraction with v_z^2 >= max(x + (r_W - 1) k, x - d + (r_O - 1) k, (R_T - 1) k),
    k ~ Exp(1), v_z ~ N(0, 1/2): integral of e^-k erfc(sqrt(c(k)))."""
    from scipy.integrate import quad
    from scipy.special import erfc

    def c(k):
        return max(x+(rw-1)*k, x-d+(ro-1)*k, (rt-1)*k)

    def f(k):
        cc = c(k)
        return math.exp(-k)*(1.0 if cc <= 0 else float(erfc(math.sqrt(cc))))
    # kinks where two faces cross
    pts = []
    for a1, b1, a2, b2 in ((x, rw-1, x-d, ro-1), (x, rw-1, 0, rt-1), (x-d, ro-1, 0, rt-1)):
        if b1 != b2:
            k = (a2-a1)/(b1-b2)
            if 0 < k < 60:
                pts.append(k)
    edges = [0.]+sorted(pts)+[60.]
    return sum(quad(f, a, b, epsabs=1e-15, epsrel=1e-12, limit=200)[0] for a, b in zip(edges[:-1], edges[1:]))


# ---------------------------------------------------------------- gates
def gate_bit_identity(check):
    rt, ro, rw, x, rate, s = 5., 1.6, .05, 4., 1024, GATE_STREAM+1
    out, ok = {}, True
    h7, e7, _ = te.sample(te.table(True), rt, rw, x, False, rate, s, s, check, duration=8)
    for lab, (ro_, ds) in dict(delta_huge=(ro, (1e6, 2e6)), ro_equals_rw=(rw, (1.0, 1.25))).items():
        hit, e = sample3(te.table(True), rt, ro_, rw, x, ds, rate, s, s, check, duration=8)
        same = [bool(np.array_equal(hit[:, m], h7)) for m in range(3)]
        same_e = [bool(np.array_equal(e[:, m].astype(np.float32)[h7 >= 0], e7.astype(np.float32)[h7 >= 0]))
                  for m in range(3)]
        out[lab] = dict(hits_identical=same, exit_energy_identical=same_e, lost=int((h7 >= 0).sum()))
        ok &= all(same) and all(same_e) and (h7 > 0).sum() > 1000
    return dict(cases=out, passed=bool(ok))


def gate_prompt_and_order(check):
    out, ok = {}, True
    rng = np.random.default_rng(GATE_STREAM+2)
    v = rng.standard_normal((1 << 22, 3))/np.sqrt(2.)
    for lab, (rt, ro, rw) in RATIOS.items():
        for x in (2., 4.):
            for d in DELTAS:
                ref = prompt_fraction(rt, ro, rw, x, d)
                got = float(lost3_np(v, rt, ro, rw, x, d).mean())
                sig = math.sqrt(ref*(1-ref)/v.shape[0])
                out[f"{lab}/x{x:g}/d{d}"] = dict(reference=ref, sampled=got, sigmas=(got-ref)/sig)
                ok &= abs(got-ref) <= 3*sig
        huge = prompt_fraction(rt, ro, rw, 4., 1e6)
        two = t9.removed_reference(rt, rw, 4., False)
        out[f"{lab}/two_face_limit"] = dict(analytic_delta_huge=huge, t277_two_face=two, rel=huge/two-1)
        ok &= abs(huge/two-1) <= 1e-7
    s = GATE_STREAM+3
    c = CASES["3T_x7"]
    hit, _ = sample3(te.table(True), c["rt"], c["ro"], c["rw"], 4., DELTAS, 1024, s, s, check, duration=8)
    big = lambda h: np.where(h < 0, 1 << 30, h)
    order = bool(np.all(big(hit[:, 0]) <= big(hit[:, 2])) and np.all(big(hit[:, 2]) <= big(hit[:, 1])))
    out["ordering"] = dict(ok=order, lost=[int((hit[:, m] >= 0).sum()) for m in range(3)])
    return dict(cases=out, passed=bool(ok and order))


@lru_cache(maxsize=None)
def compute_identity():
    import inspect
    parts = [inspect.getsource(f) for f in (stream_of, solve, sample3, lost3_np)]
    parts += [inspect.getsource(two_face.func), inspect.getsource(outer_face.func), inspect.getsource(advance3.func),
              repr(CASES), repr((STREAM0, DELTAS)), te.compute_identity()]
    return digest("\n".join(parts).encode())


def run_gates():
    check = lambda: None
    verify_rng("cuda:0")
    t0 = monotonic()
    g = dict(bit_identity=gate_bit_identity(check), prompt_and_order=gate_prompt_and_order(check))
    g["passed"] = all(v["passed"] for v in g.values())
    t = monotonic()
    key = "3T_x9/16384/0"
    if load(key) is None:
        store(key, solve(key, check), monotonic()-t)
    timing = load(key)["seconds"]
    plan = {n: batches(n) for n in CASES}
    g.update(timing_unit=dict(key=key, seconds=timing), plan_batches=plan,
             est_minutes=timing*sum(te.RATES)/te.RATES[-1]*sum(plan.values())/60,
             compute=compute_identity(), seconds=monotonic()-t0, device=wp.get_device("cuda:0").name)
    data = encode(json.loads(json.dumps(g, default=float)))
    CACHE.mkdir(parents=True, exist_ok=True)
    GATES.write_bytes(data)
    BACKUP.mkdir(parents=True, exist_ok=True)
    (BACKUP/"gates.json").write_bytes(data)
    if digest((BACKUP/"gates.json").read_bytes()) != digest(data):
        raise ValueError("gate readback")
    print(json.dumps(dict(passed=g["passed"], bit=g["bit_identity"]["passed"], prompt=g["prompt_and_order"]["passed"],
                          timing=timing, plan=plan, est_minutes=g["est_minutes"])), flush=True)
    return 0 if g["passed"] else 1


# ---------------------------------------------------------------- units and production
def keys():
    out = []
    for name in CASES:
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
    rep = RunReporter(title="t305_threeface", kind="generic", uses_gpu=True,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"t305_threeface:{CACHE}", workers=1, workers_max=1)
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
                store(key, solve(key, check), monotonic()-t)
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
