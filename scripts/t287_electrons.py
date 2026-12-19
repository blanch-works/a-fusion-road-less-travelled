"""T-287 GPU. Kinetic test-electron end-loss time against the Cohen/Pastukhov time every budget uses.

A test electron in a fixed Maxwellian bath of electrons (n_e) and D and T ions (n_e/2 each), common temperature,
the lab's Coulomb logarithm, non-relativistic, full test-particle operator (drag, parallel and perpendicular
diffusion from each bath species, as in T-271/T-276). Velocity in sqrt(2T/m_e), time in tau_0e =
tau_0(m_e, 1, n_e, T) of scripts/estimate_stage3a_axial_potential.py, so lifetimes compare directly with
pastukhov_time(1, 1, R, x). Loss set as T-279 with the electron's own energy; lifetime from the 16-32 tau_0e
window over five step sizes, a + b sqrt(h) with the batch jackknife (T-274 ladder code).
The kernel is T-279's `advance` with one extra array, the squared speed at exit; gate `known_answer` reruns
T-279's sampler on its own D table and requires identical hit records.
Modes (Rule W launcher, GPU slot): gates | run | score."""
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
import t271_mirror as tm
import t271_paths as tp
import t274_ladder as tl
import t279_paths as t9

HERE = Path(__file__).resolve()
CODE = [HERE, *(ROOT/f"scripts/{n}.py" for n in ("t271_paths", "t271_mirror", "t274_ladder", "t279_paths"))]
CACHE = ROOT/"logs/t287"
BACKUP = MIRROR/"t287"
OUT = ROOT/"findings/t287_electrons.json"
GATES = CACHE/"gates.json"
M_E = 5.48579909065e-4                             # electron mass, u
MASS = {"e": M_E, "D": tm.MASS["D"], "T": tm.MASS["T"]}
WEIGHT = {"e": 1., "D": .5, "T": .5}               # n_j Z_j^2 / n_e
RES, TOP = 1024, 12                                 # table nodes per unit speed, top speed
RATES = (1024, 2048, 4096, 8192, 16384)            # shifted finer: 256 and 512 heat the closed Maxwellian
BATCH = 32768
STREAM0 = 2870000
R_T = 5.
SIZE_TARGET = .0095                                 # relative SE per level the batch count is sized for
F_GUESS = {"coin": .8, "rp1": .4, "rp0.3": .3, "rp0.05": .25, "sphere": .08, "anchor": 1.4}


def case_list():
    out = {}
    fam = 0
    for x in (4, 5, 6, 7):
        out[f"coin_x{x}"] = dict(kind="coin", rt=R_T, rp=R_T, x=float(x), sphere=False, ions=True, fam=fam)
        fam += 1
    for rp, kind in ((1., "rp1"), (.3, "rp0.3"), (.05, "rp0.05")):
        for x in (5, 6, 7):
            out[f"{kind}_x{x}"] = dict(kind=kind, rt=R_T, rp=rp, x=float(x), sphere=False, ions=True, fam=fam)
            fam += 1
    for x in (5, 6, 7):
        out[f"sphere_x{x}"] = dict(kind="sphere", rt=1., rp=0., x=float(x), sphere=True, ions=True, fam=fam)
        fam += 1
    out["anchor_ionsoff_x5"] = dict(kind="anchor", rt=R_T, rp=R_T, x=5., sphere=False, ions=False, fam=fam)
    return out


CASES = case_list()


def pastukhov(x, R=R_T, Z=1.):
    """pastukhov_time(tau_0e = 1, Z, R, x) of estimate_stage3a_axial_potential.py (copied; checked in tests)."""
    from scipy.special import erfcx
    s = math.sqrt(1+1/(Z*R))
    G = s*math.log((s+1)/(s-1))
    return .25*math.sqrt(math.pi)/Z*G*x*math.exp(x)/(1+.5*math.sqrt(math.pi/x)*float(erfcx(math.sqrt(x))))


def batches(name):
    c = CASES[name]
    tau = pastukhov(c["x"])*F_GUESS[c["kind"]]
    need = tau/(16*SIZE_TARGET**2)                    # rel SE^2 = tau / (16 N) for tau >> 16
    return max(8, math.ceil(need/BATCH))


# ---------------------------------------------------------------- coefficients
def coefficients_f64(ions=True, u=None):
    """Columns: friction/velocity A, parallel variance rate C, one transverse variance rate B (tau_0e units)."""
    from scipy.special import erf, gammainc
    u = np.arange(TOP*RES+1, dtype=float)/RES if u is None else np.asarray(u, float)
    v = np.maximum(u, 1e-300)
    out = np.zeros((u.size, 3))
    for s, m in MASS.items():
        if s != "e" and not ions:
            continue
        q2 = m/M_E
        q = math.sqrt(q2)
        with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
            c = gammainc(1.5, q2*u*u)/(q2*v**3)
            b = erf(q*u)/v-.5*c
        c = np.where(u == 0, 4*q/(3*math.sqrt(math.pi)), c)
        b = np.where(u == 0, 4*q/(3*math.sqrt(math.pi)), b)
        out += WEIGHT[s]*np.column_stack([(1+q2)*c, c, b])
    return out


def coefficients_quad(u, ions=True):
    """Independent route: P(3/2, z) and erf by quadrature of their integrands."""
    from scipy.integrate import quad
    out = np.zeros(3)
    for s, m in MASS.items():
        if s != "e" and not ions:
            continue
        q2 = m/M_E
        q = math.sqrt(q2)
        P = 4/math.sqrt(math.pi)*quad(lambda t: t*t*math.exp(-t*t), 0, q*u, epsabs=0, epsrel=1e-13)[0]
        E = 2/math.sqrt(math.pi)*quad(lambda t: math.exp(-t*t), 0, q*u, epsabs=0, epsrel=1e-13)[0]
        c = P/(q2*u**3)
        out += WEIGHT[s]*np.array([(1+q2)*c, c, E/u-.5*c])
    return out


@lru_cache(maxsize=None)
def table(ions=True):
    t = coefficients_f64(ions)
    if not np.all(t > 0):
        raise ValueError("invalid collision tensor")
    return t.astype(np.float32)


# ---------------------------------------------------------------- kernel (T-279 advance plus exit energy)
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
def advance(vs: wp.array(dtype=wp.vec3), lost: wp.array(dtype=int), ex: wp.array(dtype=float),
            tab: wp.array(dtype=wp.vec3), stream: int, rate: int, start: int, n: int,
            dt: float, rt: float, rp: float, x: float, sphere: int):
    i = wp.tid()
    if lost[i] >= 0:
        return
    v = vs[i]
    for j in range(n):
        a = wp.dot(v, v)
        pos = wp.sqrt(a)*float(wp.static(RES))
        if pos >= float(wp.static(TOP*RES)):
            lost[i] = -2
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
        if escapes(v, rt, rp, x, sphere) != 0:
            lost[i] = start+j+1
            ex[i] = wp.dot(v, v)
            break
    vs[i] = v


def sample(tab, rt, rp, x, sphere, rate, stream, seed, check, size=BATCH, duration=32, v0=None, steps=None,
           device="cuda:0"):
    rng = np.random.default_rng(seed)
    v = rng.standard_normal((size, 3))/np.sqrt(2.) if v0 is None else np.asarray(v0, float)
    loss = np.where(t9.lost_np(v, rt, rp, x, sphere), 0, -1).astype(np.int32)
    e0 = np.where(loss == 0, np.sum(v*v, axis=1), 0.).astype(np.float32)
    vs = wp.array(v.astype(np.float32), dtype=wp.vec3, device=device)
    lost = wp.array(loss, dtype=int, device=device)
    ex = wp.array(e0, dtype=float, device=device)
    tb = wp.array(tab, dtype=wp.vec3, device=device)
    total = duration*rate if steps is None else steps
    for start in range(0, total, tp.BLOCK):
        if start % (8*tp.BLOCK) == 0:
            wp.synchronize_device(device)
            check()
        wp.launch(advance, dim=size, inputs=[vs, lost, ex, tb, stream, rate, start, min(tp.BLOCK, total-start),
                                             1./rate, float(rt), float(rp), float(x), int(sphere)], device=device)
    hit, final, e = lost.numpy(), vs.numpy().astype(float), ex.numpy().astype(float)
    if hit.min() < -1 or not np.isfinite(final).all() or np.max(np.linalg.norm(final, axis=1)) >= TOP:
        raise ValueError("velocity range")
    return hit, e, final


def tally(hit, e, rate):
    T = tm.TIMES
    win = (hit > 16*rate) & (hit <= 32*rate)
    late = hit > 0
    return dict(counts=[int(((hit < 0) | (hit > t*rate)).sum()) for t in (0, *T)],
                exits=[int((hit == 0).sum())]+[int(((hit > a*rate) & (hit <= b*rate)).sum())
                                               for a, b in zip((0, *T), T)],
                updates=int(np.where(hit < 0, T[-1]*rate, hit).sum()),
                window=dict(n=int(win.sum()), e=float(e[win].sum()), e2=float((e[win]**2).sum())),
                late=dict(n=int(late.sum()), e=float(e[late].sum())))


def stream_of(name, batch):
    return STREAM0+1000*CASES[name]["fam"]+batch


# ---------------------------------------------------------------- gates
def gate_coefficients():
    us = np.array([1e-3, .01, .05, .2, .7, 1., 1.5, 2.2, 3., 4.5, 7., 11.5])
    worst = 0.
    for ions in (True, False):
        a = coefficients_f64(ions, us)
        b = np.array([coefficients_quad(u, ions) for u in us])
        worst = max(worst, float(np.max(np.abs(a/b-1))))
    t64, t32 = coefficients_f64(True), table(True).astype(float)
    nodes = np.arange(TOP*RES+1)/RES
    mid = (nodes[:-1]+nodes[1:])/2
    exact = coefficients_f64(True, mid[::7])
    lin = .5*(t32[:-1]+t32[1:])[::7]
    interp = float(np.max(np.abs(lin/exact-1)[mid[::7] > .05]))
    return dict(quadrature_worst_rel=worst, table_f32_worst_rel=float(np.max(np.abs(t32[1:]/t64[1:]-1))),
                interp_midpoint_worst_rel_above_u005=interp,
                passed=bool(worst <= 1e-9))


def gate_known_answer(check):
    """T-279's sampler and this kernel on T-279's D table and a T-279 stream: identical hit records."""
    rt, rp, x, sphere, rate, stream = 5., .3, 113/30, False, 256, 999
    h9, _ = t9.sample("D", rt, rp, x, sphere, rate, stream, stream, check, size=16384)
    h7, e7, _ = sample(tp.coefficients("D"), rt, rp, x, sphere, rate, stream, stream, check, size=16384)
    lostd = h7 > 0
    ok_e = bool(lostd.any() and e7[lostd].min() >= x*(1-1e-6))
    return dict(identical=bool(np.array_equal(h9, h7)), lost=int(lostd.sum()),
                exit_energy_min_over_x=float(e7[lostd].min()/x) if lostd.any() else None, passed=bool(
                    np.array_equal(h9, h7) and lostd.any() and ok_e))


def gate_closed(check):
    """Closed Maxwellian over 4 tau_0e per level. The linear drag step heats by about A^2 h^2 y per step, large at
    low speed through the heavy-ion drag, so the drift must extrapolate to zero in h (3 SE) and the three finest
    levels must sit inside the T-279 limits."""
    out = {}
    n = 65536
    for rate in RATES:
        hit, _, v = sample(table(True), R_T, R_T, 200., False, rate, STREAM0+900000+rate, 7, check, size=n,
                           duration=4)
        m2 = np.sum(v*v, axis=1)
        out[str(rate)] = dict(second=float(m2.mean()), fourth=float((m2*m2).mean()), lost=int((hit >= 0).sum()))
    h = 1/np.asarray(RATES, float)
    fit = tl.wls(h, [out[str(r)]["second"]-1.5 for r in RATES], [math.sqrt(1.5/n)]*len(RATES), (0, 1))
    fine = [out[str(r)] for r in RATES[2:]]
    ok = (all(r["lost"] == 0 for r in out.values()) and abs(fit["intercept"]) <= 3*fit["se"]
          and all(abs(r["second"]-1.5) <= .03 and abs(r["fourth"]-3.75) <= .17 for r in fine))
    return dict(levels=out, drift_fit_in_h=fit, passed=bool(ok))


def gate_kicks(check):
    out, ok = {}, True
    n = 262144
    for u in (.5, 1.5, 3.):
        for rate in (256, 4096):
            U = np.tile([0., 0., u], (n, 1))
            hit, _, v = sample(table(True), R_T, R_T, 200., False, rate, STREAM0+910000+rate, 1, check, size=n,
                               v0=U, steps=1)
            A, C, B = coefficients_f64(True, [u])[0]
            h = 1/rate
            dz, dx = v[:, 2]-u, v[:, 0]
            rows = dict(mean=(float(dz.mean()), -A*h*u), var_par=(float(dz.var()), C*h),
                        var_perp=(float(v[:, :2].var(0).mean()), B*h))
            se = dict(mean=math.sqrt(C*h/n), var_par=C*h*math.sqrt(2/n), var_perp=B*h*math.sqrt(1/n))
            good = {k: abs(a-b) <= 5*se[k]+2e-5*abs(b)+1e-9 for k, (a, b) in rows.items()}
            out[f"u{u}/{rate}"] = dict(rows=rows, se=se, passed=good)
            ok &= all(good.values())
    return dict(cases=out, passed=bool(ok))


def run_gates():
    check = lambda: None
    verify_rng("cuda:0")
    t0 = monotonic()
    g = dict(coefficients=gate_coefficients(), known_answer=gate_known_answer(check), closed=gate_closed(check),
             kicks=gate_kicks(check))
    g["passed"] = all(v["passed"] for v in g.values() if isinstance(v, dict))
    g.update(compute=compute_identity(), seconds=monotonic()-t0, device=wp.get_device("cuda:0").name)
    data = encode(json.loads(json.dumps(g, default=float)))
    commit(GATES, data) if not GATES.exists() else GATES.write_bytes(data)
    BACKUP.mkdir(parents=True, exist_ok=True)
    (BACKUP/"gates.json").write_bytes(data)
    if digest((BACKUP/"gates.json").read_bytes()) != digest(data):
        raise ValueError("gate readback")
    print(json.dumps({k: (v["passed"] if isinstance(v, dict) else v) for k, v in g.items()}), flush=True)
    return 0 if g["passed"] else 1


# ---------------------------------------------------------------- units
def code_hashes():
    return {p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in CODE}


@lru_cache(maxsize=None)
def compute_identity():
    import inspect
    parts = [inspect.getsource(f) for f in (coefficients_f64, table, sample, tally, stream_of, solve)]
    parts += [inspect.getsource(escapes.func), inspect.getsource(advance.func), repr(CASES), repr(STREAM0),
              repr((MASS, WEIGHT, RES, TOP, BATCH))]
    h = code_hashes()
    parts += [h[k] for k in sorted(h) if not k.endswith("t287_electrons.py")]
    return digest("\n".join(parts).encode())


def keys():
    out = []
    for name in CASES:
        out += [f"{name}/{rate}/{b}" for b in range(batches(name)) for rate in RATES]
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


def solve(key, check):
    name, rate, b = key.split("/")
    c = CASES[name]
    s = stream_of(name, int(b))
    hit, e, _ = sample(table(c["ions"]), c["rt"], c["rp"], c["x"], c["sphere"], int(rate), s, s, check)
    return tally(hit, e, int(rate))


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
    rep = RunReporter(title="t287_electrons", kind="generic", uses_gpu=True,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"t287_electrons:{CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=todo, weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    try:
        verify_rng("cuda:0")
        for key in todo:
            check()
            if load(key) is None:
                rep.unit_started("Units", key)
                rep.set_activity(key)
                t0 = monotonic()
                values = solve(key, check)
                data = encode(dict(key=key, values=values, seconds=monotonic()-t0, compute=compute_identity()))
                commit(CACHE/"units"/unit_file(key), data)
                commit(BACKUP/"units"/unit_file(key), data)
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
    return 0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("gates", "run", "score"))
    mode = parser.parse_args().mode
    if mode == "gates":
        return run_gates()
    if mode == "run":
        rc = run()
        if rc:
            return rc
    import t287_score
    return t287_score.score()


if __name__ == "__main__":
    raise SystemExit(main())
