"""T-278. Direct fuel-ion lifetime against barrier height x, plug-peak field ratio R_p and throat ratio R_T.

Loss set (t277_split.lost_mask): u^2 >= R_T k and u^2 >= x + R_p k, k = u^2 (1 - mu^2), i.e.
mu^2 >= 1 - 1/R_T and u^2 (R_p mu^2 - R_p + 1) >= x. R_T = 1, R_p = 0 is the pure energy sphere u^2 >= x.
CPU finite volumes: t271_mirror.solve_cpu unchanged, its operator, MESH and TIMES replaced at run time by
t277_split.operator for the point, the mesh and the output times. Nothing in the sealed files changes.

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

from c17_batches import ROOT, MIRROR, commit, digest, encode
import t271_mirror as tm
import t274_ladder as tl
import t277_split as ts

HERE = Path(__file__).resolve()
XS = (3., 113/30, 4.5, 5.25, 6.)            # x = 7 trimmed: full grid estimated at about 16 min
RPS = (.3, .6, 1., 2., 5.)
RTS = (3., 10., 20.)
X0 = 113/30
MESHES = ((112, 160, 5, 8), (224, 320, 5, 16), (448, 640, 5, 32))
SPEED_MESHES = ((112, 160, 5, 8), (140, 160, 6.25, 8))
SPEED_POINT = dict(x=7., rp=5., rt=5.)
BASE = tuple(tm.TIMES)
EXT = (8, 16, 24, 32, 40, 48, 56, 64)
LONG, LATE = 2000., .01
CACHE = ROOT/"logs/t278"
BACKUP = MIRROR/"t278"
OUT = ROOT/"findings/t278_map.json"
T274, T277 = ROOT/"findings/t274_ladder.json", ROOT/"findings/t277_split.json"
CODE = [HERE, ROOT/"scripts/t277_split.py", ROOT/"scripts/t271_mirror.py", ROOT/"scripts/t274_ladder.py",
        ROOT/"scripts/t275_closure.py", ROOT/"scripts/c17_batches.py"]
INPUTS = [T274, T277, ROOT/"findings/t275_closure.json", ROOT/"findings/t249_density.json"]


# ---------------------------------------------------------------- grid

def pid(x, rp, rt):
    return f"x{x:.4f}_Rp{rp:g}_RT{rt:g}"


def grid():
    pts = {}
    for x in XS:
        for rp in RPS:
            pts[pid(x, rp, 5.)] = dict(x=x, rp=rp, rt=5., block="RT5")
    for x in (X0, 5.25):
        for rt in RTS:
            pts[pid(x, .3, rt)] = dict(x=x, rp=.3, rt=rt, block="RT")
        pts[pid(x, 0., 1.)] = dict(x=x, rp=0., rt=1., block="sphere")
    return pts


CALIBRATION = [pid(x, rp, 5.) for x in (X0, 5.25) for rp in (.3, 1.)]


# ---------------------------------------------------------------- solving

@contextmanager
def patched(p, species, mesh, times):
    saved = tm.operator, tm.MESH, tm.TIMES
    tm.operator = lambda case, m: ts.operator((species, p["rt"], p["x"]), m, p["rp"])
    tm.MESH, tm.TIMES = (mesh,), times
    try:
        yield
    finally:
        tm.operator, tm.MESH, tm.TIMES = saved


def solve(p, label, mesh, times, check):
    species = tm.CASES[label][0]
    with patched(p, species, mesh, times):
        out = tm.solve_cpu(f"{label}_0", check)
    return dict(mesh=list(mesh), times=list(times), survival=out["survival"],
                initial_loss=out["initial_loss"], closure_residual=ts.CLOSURE[(species, mesh, p["rp"])])


def level(r):
    """Lifetime from 16-32 (or 32-64 when run to 64) and the late ratio of the window's second half."""
    s = dict(zip(r["times"], r["survival"]))
    if 64 in s:
        tau = 32/math.log(s[32]/s[64])
        late = 16/math.log(s[48]/s[64])/tau
    else:
        tau = 16/math.log(s[16]/s[32])
        late = 8/math.log(s[24]/s[32])/tau
    return dict(lifetime=tau, late_ratio=late, window="32-64" if 64 in s else "16-32",
                strictly_falling=tl.monotone(r["survival"]))


def trigger(r):
    lv = level(r)
    return lv["lifetime"] > LONG or abs(lv["late_ratio"]-1) > LATE


def unit_point(p, label, check):
    times = BASE
    r0 = solve(p, label, MESHES[0], times, check)
    if trigger(r0):
        times = EXT
        r0 = solve(p, label, MESHES[0], times, check)
    r1 = solve(p, label, MESHES[1], times, check)
    if times == BASE and trigger(r1):
        times = EXT
        r0 = solve(p, label, MESHES[0], times, check)
        r1 = solve(p, label, MESHES[1], times, check)
    return dict(point=p, horizon=times[-1], meshes=[r0, r1])


def unit_calibration(p, label, horizon, check):
    return dict(point=p, mesh=solve(p, label, MESHES[2], EXT if horizon == 64 else BASE, check))


def unit_speed(label, check):
    return dict(point=SPEED_POINT, meshes=[solve(SPEED_POINT, label, m, EXT, check) for m in SPEED_MESHES])


# ---------------------------------------------------------------- analysis (pure)

def extrapolate(taus):
    """First order from the last adjacent pair (refinement ratio 2)."""
    return 2*taus[-1]-taus[-2]


def fit_rt5(points):
    """ln tau - x = c0 + c1 L + c2 L^2 + a ln x (L = ln R_p), and with a + a1 L. Max relative error."""
    x = np.array([p["x"] for p in points])
    L = np.log([p["rp"] for p in points])
    y = np.log([p["tau"] for p in points])-x
    out = {}
    for name, cols in (("C(L)_x^a_e^x", [np.ones_like(x), L, L*L, np.log(x)]),
                       ("C(L)_x^(a0+a1L)_e^x", [np.ones_like(x), L, L*L, np.log(x), L*np.log(x)])):
        A = np.column_stack(cols)
        beta, *_ = np.linalg.lstsq(A, y, rcond=None)
        err = np.exp(A @ beta-y)-1
        out[name] = dict(coefficients=beta.tolist(), max_relative_error=float(np.max(np.abs(err))),
                         rms_relative_error=float(np.sqrt(np.mean(err**2))))
    return out


def crossing(xs, taus, target):
    """x at which tau(x) = target, by monotone cubic interpolation of ln tau against x."""
    from scipy.interpolate import PchipInterpolator
    from scipy.optimize import brentq
    f = PchipInterpolator(np.asarray(xs, float), np.log(np.asarray(taus, float)))
    g = lambda z: float(f(z))-math.log(target)
    lo, hi = min(xs), max(xs)
    if g(lo)*g(hi) > 0:
        return None
    return brentq(g, lo, hi, xtol=1e-10)


# ---------------------------------------------------------------- units and running

def code_hashes():
    return {p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in CODE}


def unit_file(key):
    return key.replace("/", "__")+".json"


def load(key):
    p = CACHE/unit_file(key)
    if not p.exists():
        return None
    r = json.loads(p.read_bytes())
    sealed = ("scripts/t271_mirror.py", "scripts/t277_split.py")
    if r["key"] != key or any(r["code"][k] != code_hashes()[k] for k in sealed):
        raise ValueError(f"stale unit {key}")
    return r


def keys():
    pts = grid()
    return ([f"point/{k}/{a}" for k in pts for a in tm.CASES] +
            [f"cal/{k}/{a}" for k in CALIBRATION for a in tm.CASES] +
            [f"speed/{a}" for a in tm.CASES])


def solve_key(key, check):
    parts = key.split("/")
    if parts[0] == "point":
        return unit_point(grid()[parts[1]], parts[2], check)
    if parts[0] == "cal":
        horizon = load(f"point/{parts[1]}/{parts[2]}")["values"]["horizon"]
        return unit_calibration(grid()[parts[1]], parts[2], horizon, check)
    return unit_speed(parts[1], check)


def regression():
    """Coincident x = 113/30 against T-274 levels 0-1; R_p = 0.3 against T-277 levels 0-1 (8-32 tau0)."""
    t274 = json.loads(T274.read_bytes())["checks"]
    t277 = json.loads(T277.read_bytes())["species"]
    worst = 0.
    for label, case in tm.CASES.items():
        s = case[0]
        for rp, ref in ((5., [t274[s]["cpu"][i]["survival"] for i in (0, 1)]),
                        (.3, [t277[s]["levels"][i]["survival"][:4] for i in (0, 1)])):
            u = load(f"point/{pid(X0, rp, 5.)}/{label}")["values"]
            for m, old in zip(u["meshes"], ref):
                y = dict(zip(m["times"], m["survival"]))
                worst = max(worst, max(abs(y[t]-o) for t, o in zip(BASE, old)))
    return worst


def run():
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    if not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("D unavailable")
    todo = keys()
    rep = RunReporter(title="t278_map", kind="generic", uses_gpu=False,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"t278_map:{CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=todo, weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    try:
        for key in todo:
            check()
            if load(key) is None:
                rep.unit_started("Units", key)
                rep.set_activity(key)
                t0 = monotonic()
                values = solve_key(key, check)
                data = encode(dict(key=key, values=values, seconds=monotonic()-t0, code=code_hashes()))
                commit(CACHE/unit_file(key), data)
                commit(BACKUP/"units"/unit_file(key), data)
                print(key, round(monotonic()-t0, 3), flush=True)
                rep.unit_done("Units", key)
            else:
                rep.unit_done("Units", key, already=True)
            if key == f"point/{pid(X0, 5., 5.)}/design_T":  # both regression points done by then
                d = regression()
                if d != 0.:
                    raise ValueError(f"regression gate: {d}")
    except InterruptedError:
        rep.close(state="paused", message="Resume at first unfinished unit")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message=f"{len(todo)} units")
    return score()


def reprice(mult):
    import t275_closure as tc
    ref = tc.reference()
    pair = tc.pair_energy_over_t(tc.T_KEV)["total"]
    m, pump = (mult["D"], mult["T"]), ref["pumps"]["nominal"]
    out = {f"nominal_{dep}_phi{phi:g}": tc.closure(ref, m, pump, v, phi, 1.5, pair)["margin"]/1e6
           for dep, v in tc.DEPOSITIONS.items() for phi in (0., 1.)}
    out.update({f"zero_deposition_nominal_phi{phi:g}": tc.zero_deposition(ref, m, pump, phi, 1.5, pair)
                ["deposition"] for phi in (0., 1.)})
    return out


def score():
    pts = grid()
    rows, seconds, removed, closure, falling = {}, 0., [], [], True
    for k, p in pts.items():
        rows[k] = dict(p)
        for label, case in tm.CASES.items():
            s = case[0]
            u = load(f"point/{k}/{label}")
            seconds += u["seconds"]
            lv = [level(m) for m in u["values"]["meshes"]]
            falling &= all(v["strictly_falling"] for v in lv)
            q = ts.removed_fraction(p["rt"], p["rp"], p["x"])
            removed.append(max(abs(m["initial_loss"]-q) for m in u["values"]["meshes"]))
            closure += [m["closure_residual"] for m in u["values"]["meshes"]]
            tau = extrapolate([v["lifetime"] for v in lv])
            in_range = p["rp"] == p["rt"]
            rows[k][s] = dict(horizon=u["values"]["horizon"], window=lv[0]["window"],
                              mesh_lifetimes=[v["lifetime"] for v in lv],
                              late_ratios=[v["late_ratio"] for v in lv], lifetime=tau,
                              removed_fraction_quadrature=q,
                              removed_fraction_mesh=[m["initial_loss"] for m in u["values"]["meshes"]],
                              over_cohen_RT=tau/tm.cohen(s, p["rt"], p["x"]),
                              over_cohen_Rp=tau/tm.cohen(s, p["rp"], p["x"]) if p["rp"] > 0 else None,
                              cohen_in_range=in_range,
                              over_old_budget=tau/tm.cohen(s, 5., X0))
    for k, p in pts.items():
        co = pid(p["x"], 5., 5.)
        for s in ("D", "T"):
            rows[k][s]["over_coincident_same_x_RT5"] = (rows[k][s]["lifetime"]/rows[co][s]["lifetime"]
                                                       if co in rows else None)
    # Calibration of the two-mesh extrapolation against three meshes.
    cal = {}
    for k in CALIBRATION:
        for label, case in tm.CASES.items():
            s = case[0]
            u = load(f"cal/{k}/{label}")
            seconds += u["seconds"]
            taus = rows[k][s]["mesh_lifetimes"]+[level(u["values"]["mesh"])["lifetime"]]
            three = tl.cpu_extrapolation(taus)
            cal[f"{k}/{s}"] = dict(mesh_lifetimes=taus, two_mesh=rows[k][s]["lifetime"],
                                   three_mesh=three["headline"], observed_order=three["observed_order"],
                                   richardson=three["richardson_check"],
                                   two_over_three=rows[k][s]["lifetime"]/three["headline"]-1,
                                   two_over_finest=rows[k][s]["lifetime"]/taus[-1]-1)
            rows[k][s]["three_mesh_lifetime"] = three["headline"]
    uncertainty = max(abs(c["two_over_three"]) for c in cal.values())
    # Speed cut.
    speed = {}
    for label, case in tm.CASES.items():
        u = load(f"speed/{label}")
        seconds += u["seconds"]
        a, b = (level(m)["lifetime"] for m in u["values"]["meshes"])
        speed[case[0]] = dict(limit5=a, limit6_25=b, relative=b/a-1)
    # (a) closed form, (b) crossings, (c) reprice at x = 113/30.
    fits, cross, prices = {}, {}, {}
    for s in ("D", "T"):
        block = [dict(x=p["x"], rp=p["rp"], tau=rows[k][s]["lifetime"]) for k, p in pts.items()
                 if p["block"] == "RT5"]
        fits[s] = fit_rt5(block)
        target = tm.cohen(s, 5., X0)
        for rp in (.3, 1.):
            taus = [rows[pid(x, rp, 5.)][s]["lifetime"] for x in XS]
            xc = crossing(XS, taus, target)
            cross[f"{s}_Rp{rp:g}"] = dict(target_tau0=target, x=xc, plug_kV_at_30keV=None if xc is None
                                          else 30*xc, monotone_in_x=tl.monotone(taus[::-1]))
    sets = {f"Rp{rp:g}_RT5": pid(X0, rp, 5.) for rp in RPS}
    sets.update({f"Rp0.3_RT{rt:g}": pid(X0, .3, rt) for rt in RTS})
    sets["sphere"] = pid(X0, 0., 1.)
    for name, k in sets.items():
        mult = {s: rows[k][s]["over_old_budget"] for s in ("D", "T")}
        prices[name] = dict(multipliers=mult, after40_MW=reprice(mult))
    monotone_rp = {f"{s}_x{x:.4f}": tl.monotone([rows[pid(x, rp, 5.)][s]["lifetime"] for rp in RPS][::-1])
                   for s in ("D", "T") for x in XS}
    reg = regression()
    checks = dict(regression_vs_t274_t277=reg, removed_fraction_worst=max(removed),
                  closure_worst=max(closure), strictly_falling=bool(falling),
                  lifetime_rises_with_Rp=monotone_rp)
    doc = dict(test="T-278", loss_set="mu^2 >= 1 - 1/R_T and u^2 (R_p mu^2 - R_p + 1) >= x; sphere R_T = 1, R_p = 0",
               grid=dict(x=list(XS), Rp=list(RPS), RT=list(RTS), trimmed="x = 7 (estimate about 16 min)"),
               points=rows, calibration=cal, map_uncertainty=uncertainty, speed_cut=speed,
               fit_RT5=fits, old_budget_crossing=cross, reprice_x_113_30=prices, checks=checks,
               cpu_seconds=seconds,
               notes=["Lifetime in tau0: 16/ln[S(16)/S(32)], or 32/ln[S(32)/S(64)] where tau > 2000 or "
                      "the late ratio is off by more than 1%; extrapolated first order from 112x160/8 and "
                      "224x320/16.",
                      "map_uncertainty: largest |two-mesh / three-mesh first-order - 1| over the four "
                      "calibration points.",
                      "over_cohen_*: t271_mirror.cohen at R = R_T or R_p; the formula assumes the potential "
                      "peak at the field maximum (R_p = R_T), so cohen_in_range is false elsewhere.",
                      "over_old_budget: lifetime over Cohen at R = 5, x = 113/30 (the T-249 assumption); "
                      "reprice is the T-275 closure, nominal drain, local electrons 1.5T, after 40 MW.",
                      "fit coefficients: [c0, c1, c2, a(, a1)] for ln tau - x = c0 + c1 L + c2 L^2 + (a + a1 L) "
                      "ln x, L = ln R_p."],
               sources={p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in CODE+INPUTS})
    data = encode(doc)
    for path in (OUT, BACKUP/OUT.name):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        if digest(path.read_bytes()) != digest(data):
            raise ValueError(f"readback {path}")
    print(digest(data), flush=True)
    return 0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("run", "score"))
    return run() if parser.parse_args().mode == "run" else score()


if __name__ == "__main__":
    raise SystemExit(main())
