"""T-277. Fuel-ion direct loss with the throat and the plug apart (part E layout).

An ion is lost only past both surfaces: the throat at field ratio R = 50/10 and zero potential,
mu^2 >= 1 - 1/R, and the plug at field ratio RP = 3/10 and potential x, u^2 (RP mu^2 - RP + 1) >= x.
RP = R gives the T-271 coincident surface u^2 (R mu^2 - R + 1) >= x exactly.
CPU finite volumes with the T-271/T-274 time stepping: t271_mirror.solve_cpu runs unchanged, with its
operator, MESH and TIMES replaced at run time by `operator` below (the sealed function with the live mask
as a parameter), the T-274 ladder meshes and the output times.

Modes (Rule W launcher, CPU slot): run (units, then score) | score.
"""
import argparse
import json
import math
import sys
from contextlib import contextmanager
from pathlib import Path
from time import monotonic

import numpy as np
from scipy.integrate import quad
from scipy.sparse import coo_matrix
from scipy.special import erfc

from c17_batches import ROOT, MIRROR, commit, digest, encode
import t271_mirror as tm
import t274_ladder as tl

HERE = Path(__file__).resolve()
R_THROAT = 5.                       # 50 T over 10 T
R_PLUG = .3                         # 3 T over 10 T
LADDER = tl.LADDER[:3]
BASE_TIMES = tuple(tm.TIMES)
EXTENDED = (8, 16, 24, 32, 40, 48, 56, 64)
EXTEND_LEVELS = (0, 1)
CACHE = ROOT/"logs/t277"
BACKUP = MIRROR/"t277"
OUT = ROOT/"findings/t277_split.json"
T274 = ROOT/"findings/t274_ladder.json"
T275 = ROOT/"findings/t275_closure.json"
CODE = [HERE, ROOT/"scripts/t271_mirror.py", ROOT/"scripts/t274_ladder.py",
        ROOT/"scripts/t275_closure.py", ROOT/"scripts/c17_batches.py"]
INPUTS = [T274, T275, ROOT/"findings/t249_density.json"]
TOL = dict(removed=3e-4, regression=1e-12, late=.02)
CLOSURE = {}


# ---------------------------------------------------------------- loss surface and operator

def lost_mask(u, mu, r, rp, x):
    """Lost cells: past the throat at zero potential and over the plug potential x at field ratio rp.
    The plug term keeps t271_mirror.operator's expression order, so rp = r reproduces it bit for bit."""
    throat = np.broadcast_to((mu**2 >= 1-1/r)[None, :], (u.size, mu.size))
    plug = u[:, None]**2*(rp*mu**2-rp+1) >= x
    return throat & plug


def coincident_lost(u, mu, r, x):
    """The T-271 surface as written in t271_mirror.operator."""
    return ~(u[:, None]**2*(r*mu**2-r+1) < x)


def removed_fraction(r, rp, x):
    """Maxwellian fraction lost at t = 0. Perpendicular energy k (units of T) has weight exp(-k);
    an ion is lost if |u_par| >= sqrt(max[(r-1)k, x-(1-rp)k])."""
    f = lambda k: math.exp(-k)*erfc(math.sqrt(max((r-1)*k, x-(1-rp)*k, 0.)))
    s = (r-1)+(1-rp)
    cuts = [0., x/s, math.inf] if s > 0 else [0., math.inf]
    return sum(quad(f, a, b, epsabs=0, epsrel=1e-12, limit=200)[0] for a, b in zip(cuts, cuts[1:]))


def operator(case, mesh, rp):
    """t271_mirror.operator with the live mask as a parameter. rp = r reproduces it exactly."""
    species, r, x = case
    nu, nm, limit, _ = mesh
    du, dm = limit/nu, 1/nm
    u, mu = (np.arange(nu)+.5)*du, (np.arange(nm)+.5)*dm
    alive = ~lost_mask(u, mu, r, rp, x)
    mass = np.broadcast_to((u*u*np.exp(-u*u))[:, None], alive.shape).copy()
    v = np.sqrt(mass[alive])
    ids = np.full(alive.shape, -1, dtype=int)
    ids[alive] = np.arange(v.size)
    uf, mf = u[:-1]+du/2, mu[:-1]+dm/2
    g = uf**2*np.exp(-uf**2)*tm.diffusion(uf, species)[0]/(2*du**2)
    h = np.exp(-u*u)*tm.diffusion(u, species)[1]/(2*dm**2)
    a = np.r_[ids[:-1].ravel(), ids[:, :-1].ravel()]
    b = np.r_[ids[1:].ravel(), ids[:, 1:].ravel()]
    f = np.r_[np.repeat(g, nm), np.outer(h, 1-mf**2).ravel()]
    mask = (a >= 0) & (b >= 0)
    i, j = a[mask], b[mask]
    off = -f[mask]/(v[i]*v[j])
    diag = sum(np.bincount(k[k >= 0], weights=f[k >= 0], minlength=v.size) for k in (a, b))/v**2
    ix = np.arange(v.size)
    K = coo_matrix((np.r_[diag, off, off], (np.r_[ix, i, j], np.r_[ix, j, i]))).tocsc()
    sink = f[(a >= 0) ^ (b >= 0)].sum()
    residual = abs(v @ (K @ v)-sink)/max(1., sink)
    CLOSURE[(species, mesh, rp)] = float(residual)
    if residual > 1e-7:
        raise ValueError("boundary flux closure")
    return K, v/np.linalg.norm(v), float(1-mass[alive].sum()/mass.sum())


@contextmanager
def patched(rp, times):
    saved = tm.operator, tm.MESH, tm.TIMES
    tm.operator = lambda case, mesh: operator(case, mesh, rp)
    tm.MESH, tm.TIMES = LADDER, times
    try:
        yield
    finally:
        tm.operator, tm.MESH, tm.TIMES = saved


def solve(key, check):
    arm, label, i = key.split("/")
    i = int(i)
    split = arm == "split"
    rp = R_PLUG if split else R_THROAT
    times = EXTENDED if split and i in EXTEND_LEVELS else BASE_TIMES
    case = tm.CASES[label]
    with patched(rp, times):
        out = tm.solve_cpu(f"{label}_{i}", check)
    out.update(times=list(times), plug_ratio=rp,
               closure_residual=CLOSURE[(case[0], LADDER[i], rp)])
    return out


# ---------------------------------------------------------------- analysis (pure)

def windows(times, y):
    """Lifetimes from survival windows (tau0)."""
    s = dict(zip(times, y))
    out = {"16-32": 16/math.log(s[16]/s[32]), "24-32": 8/math.log(s[24]/s[32])}
    if 64 in s:
        out.update({"32-64": 32/math.log(s[32]/s[64]), "48-64": 16/math.log(s[48]/s[64]),
                    "16-64": 48/math.log(s[16]/s[64])})
    return out


def analyse(split, coincident, cohen):
    """split[s] = [(mesh, times, survival)], coincident[s] = [lifetime per T-274 mesh], CPU headline
    in coincident[s + '_headline']; cohen[s] in tau0."""
    out = {}
    for s in cohen:
        rows = []
        for mesh, times, y in split[s]:
            base = [y[times.index(t)] for t in BASE_TIMES]
            level = tl.cpu_level(base)
            rows.append(dict(mesh=list(mesh), times=list(times), survival=list(y),
                             strictly_falling=tl.monotone(list(y)), windows=windows(list(times), list(y)),
                             **{k: level[k] for k in ("lifetime", "late_ratio")}))
        tau = [r["lifetime"] for r in rows]
        ext = tl.cpu_extrapolation(tau)
        co = coincident[s]
        late = max(abs(r["late_ratio"]-1) for r in rows)
        out[s] = dict(levels=rows, extrapolation=ext, headline=ext["headline"],
                      ratio_to_coincident_by_mesh=[a/b for a, b in zip(tau, co)],
                      ratio_to_coincident_headline=ext["headline"]/coincident[s+"_headline"],
                      coincident_headline=coincident[s+"_headline"], cohen=cohen[s],
                      over_cohen=ext["headline"]/cohen[s],
                      previous_pair_over_cohen=ext["previous_pair"]/cohen[s],
                      max_late_deviation=late, extension_triggered=bool(late > TOL["late"]),
                      monotone_in_mesh=tl.monotone(tau))
    return out


# ---------------------------------------------------------------- units and running

def code_hashes():
    return {p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in CODE}


def unit_path(key):
    return key.replace("/", "_")+".json"


def load(key):
    p = CACHE/unit_path(key)
    if not p.exists():
        return None
    r = json.loads(p.read_bytes())
    if r["key"] != key or r["code"]["scripts/t271_mirror.py"] != code_hashes()["scripts/t271_mirror.py"]:
        raise ValueError(f"stale unit {key}")
    return r


def keys():
    return ([f"coincident/{a}/{i}" for i in (0, 1) for a in tm.CASES] +
            [f"split/{a}/{i}" for i in range(len(LADDER)) for a in tm.CASES])


def run():
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    if not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("D unavailable")
    ref = json.loads(T274.read_bytes())["checks"]
    todo = keys()
    rep = RunReporter(title="t277_split", kind="generic", uses_gpu=False,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"t277_split:{CACHE}", workers=1, workers_max=1)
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
                r = dict(key=key, values=values, seconds=monotonic()-t0, code=code_hashes())
                data = encode(r)
                commit(CACHE/unit_path(key), data)
                commit(BACKUP/"units"/unit_path(key), data)
                print(key, round(r["seconds"], 3), flush=True)
                rep.unit_done("Units", key)
            else:
                rep.unit_done("Units", key, already=True)
            arm, label, i = key.split("/")
            if arm == "coincident":
                old = ref[tm.CASES[label][0]]["cpu"][int(i)]
                y = r["values"]["survival"]
                d = max(abs(a-b) for a, b in zip(y, old["survival"]))
                d = max(d, abs(tm.lifetime(y)-old["lifetime"])/old["lifetime"])
                if d > TOL["regression"]:
                    raise ValueError(f"regression gate: {key} differs from T-274 by {d}")
    except InterruptedError:
        rep.close(state="paused", message="Resume at first unfinished unit")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message=f"{len(todo)} units")
    return score()


def reprice(mult):
    """Old-style four cases and the T-275 closure at the given (D, T) multipliers."""
    import t275_closure as tc
    ref = tc.reference()
    pair = tc.pair_energy_over_t(tc.T_KEV)["total"]
    m = (mult["D"], mult["T"])
    closure, zero = {}, {}
    for drain, pump in ref["pumps"].items():
        for dep, v in tc.DEPOSITIONS.items():
            for phi in (0., 1.):
                for e_loc in ((1.5, 2.5) if phi == 0 else (1.5,)):
                    closure[f"{drain}_{dep}_phi{phi:g}_eloc{e_loc:g}"] = \
                        tc.closure(ref, m, pump, v, phi, e_loc, pair)["margin"]/1e6
        for phi in (0., 1.):
            zero[f"{drain}_phi{phi:g}"] = tc.zero_deposition(ref, m, pump, phi, 1.5, pair)
    return dict(multipliers=mult, old_style_after40_MW=tm.reprice(mult), t275_after40_MW=closure,
                t275_zero_margin_deposition=zero, pair_energy_over_T=pair), (ref, pair)


def t275_anchor(ref, pair):
    """Reproduce one archived T-275 case through the imported closure."""
    import t275_closure as tc
    doc = json.loads(T275.read_bytes())
    row, = [c for c in doc["cases"] if c["pair"] == "chair_0.79_0.76" and c["drain"] == "nominal"
            and c["deposition"] == "partial70" and c["phi"] == 1. and c["e_loc"] == 1.5]
    mine = tc.closure(ref, (.79, .76), ref["pumps"]["nominal"], .7, 1., 1.5, pair)["margin"]/1e6
    return abs(mine-row["margin_after40_MW"])


def score():
    t274 = json.loads(T274.read_bytes())["checks"]
    split, coincident, units, checks = {}, {}, {}, {}
    removed, closure, masks = [], [], []
    for label, case in tm.CASES.items():
        s, r, x = case
        split[s] = []
        for i, mesh in enumerate(LADDER):
            u = load(f"split/{label}/{i}")
            if u is None:
                raise ValueError(f"missing unit split/{label}/{i}")
            val = u["values"]
            split[s].append((mesh, val["times"], val["survival"]))
            units[f"split/{label}/{i}"] = dict(seconds=u["seconds"], initial_loss=val["initial_loss"],
                                               closure_residual=val["closure_residual"],
                                               code=u["code"])
            q = removed_fraction(r, R_PLUG, x)
            removed.append(dict(species=s, mesh=list(mesh), mesh_value=val["initial_loss"], quadrature=q,
                                difference=val["initial_loss"]-q))
            closure.append(val["closure_residual"])
            nu, nm, limit, _ = mesh
            uu, mu = (np.arange(nu)+.5)*limit/nu, (np.arange(nm)+.5)/nm
            same = bool(np.array_equal(lost_mask(uu, mu, r, r, x), coincident_lost(uu, mu, r, x)))
            contains = bool(np.all(lost_mask(uu, mu, r, R_PLUG, x) >= coincident_lost(uu, mu, r, x)))
            masks.append(dict(species=s, mesh=list(mesh), plug_ratio_5_equals_coincident=same,
                              split_contains_coincident=contains))
        for i in (0, 1):
            u = load(f"coincident/{label}/{i}")
            units[f"coincident/{label}/{i}"] = dict(seconds=u["seconds"],
                                                    closure_residual=u["values"]["closure_residual"])
        coincident[s] = [lv["lifetime"] for lv in t274[s]["cpu"][:3]]
        coincident[s+"_headline"] = t274[s]["cpu_headline"]
    regression = max(
        max(max(abs(a-b) for a, b in zip(load(f"coincident/{lab}/{i}")["values"]["survival"],
                                         t274[c[0]]["cpu"][i]["survival"])),
            abs(tm.lifetime(load(f"coincident/{lab}/{i}")["values"]["survival"]) /
                t274[c[0]]["cpu"][i]["lifetime"]-1))
        for lab, c in tm.CASES.items() for i in (0, 1))
    cohen = {c[0]: tm.cohen(*c) for c in tm.CASES.values()}
    result = analyse(split, coincident, cohen)
    quad_coincident = max(abs(removed_fraction(c[1], c[1], c[2])-tm.initial_loss(c[1], c[2]))
                          for c in tm.CASES.values())
    mult = {s: r["over_cohen"] for s, r in result.items()}
    prices, (ref, pair) = reprice(mult)
    prices_previous = reprice({s: r["previous_pair_over_cohen"] for s, r in result.items()})[0]
    anchor = t275_anchor(ref, pair)
    checks = dict(
        removed_fraction_vs_quadrature=dict(worst=max(abs(e["difference"]) for e in removed),
                                            limit=TOL["removed"], rows=removed),
        quadrature_reproduces_t271_initial_loss=quad_coincident,
        plug_ratio_5_recovers_coincident_mask=all(m["plug_ratio_5_equals_coincident"] for m in masks),
        split_lost_set_contains_coincident=all(m["split_contains_coincident"] for m in masks),
        coincident_levels_1_2_vs_t274=regression,
        boundary_flux_closure_worst=max(closure+[u["closure_residual"] for u in units.values()]),
        strictly_falling_survival=all(lv["strictly_falling"] for r in result.values()
                                      for lv in r["levels"]),
        late_window_worst=max(r["max_late_deviation"] for r in result.values()),
        t275_anchor_MW=anchor)
    passed = dict(removed=checks["removed_fraction_vs_quadrature"]["worst"] <= TOL["removed"],
                  quadrature=quad_coincident <= 1e-10,
                  mask=checks["plug_ratio_5_recovers_coincident_mask"],
                  contains=checks["split_lost_set_contains_coincident"],
                  regression=regression <= TOL["regression"],
                  closure=checks["boundary_flux_closure_worst"] <= 1e-7,
                  falling=checks["strictly_falling_survival"],
                  t275_anchor=anchor <= 1e-6)
    checks["passed"] = {k: bool(v) for k, v in passed.items()}
    doc = dict(test="T-277", surface=dict(throat_ratio=R_THROAT, plug_ratio=R_PLUG, x=113/30,
                                          lost="mu^2 >= 1 - 1/R and u^2 (RP mu^2 - RP + 1) >= x"),
               checks=checks, species=result, reprice_headline=prices,
               reprice_previous_pair=prices_previous, units=units,
               notes=["Lifetimes in tau0 from 16/ln[S(16)/S(32)]; headline = first-order extrapolation "
                      "from the finest mesh pair, 2 tau_448 - tau_224.",
                      "Coincident values are the T-274 CPU levels and headline (same meshes and stepping).",
                      "Multipliers = headline over Cohen, applied to the T-249 direct ion lifetimes.",
                      "T-275 closure: local ash electrons at 1.5T (2.5T also at phi = 0); margins after 40 MW.",
                      "zero_margin_deposition: linear root of the T-275 margin in deposition at fixed phi."],
               sources={p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in CODE+INPUTS})
    data = encode(doc)
    for path in (OUT, BACKUP/OUT.name):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        if digest(path.read_bytes()) != digest(data):
            raise ValueError(f"readback {path}")
    print(digest(data), json.dumps(checks["passed"]), flush=True)
    return 0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("run", "score"))
    return run() if parser.parse_args().mode == "run" else score()


if __name__ == "__main__":
    raise SystemExit(main())
