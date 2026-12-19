"""T-271. Direct escape only. Velocity in sqrt(2T/m), time in tau0 at total ion density.
CPU and GPU use independent discretisations and evaluate the same finite-time survival.
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.special import erf, erfc, erfcx, gammainc
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import splu
from scipy.optimize import brentq

from c17_batches import ROOT, MIRROR, campaign, checked, commit, encode, sources

MASS = {"D": 2.013553, "T": 3.015501}
CASES = {"design_"+s: (s, 5., 113/30) for s in MASS}
TIMES = (8, 16, 24, 32)
# Keep the radial spacing fixed in the independent tail comparison.
MESH = ((112, 160, 5, 8), (224, 320, 5, 16), (140, 160, 6.25, 8))
BATCH, COUNT = 65536, 32
RATES = (256, 512)
HERE = Path(__file__).resolve()
GPU = HERE.with_name("t271_paths.py")
BUDGET = ROOT/"findings/t249_density.json"
PRIOR = ROOT/"findings/t271_sensitivity.json"


def cohen(species, r, x):
    drag = sum(MASS[species]/m for m in MASS.values())/2
    z = .5/drag
    s = math.sqrt(1+1/(z*r))
    return math.sqrt(math.pi)/2*s*math.log((s+1)/(s-1))*x*math.exp(x)/(1+.5*math.sqrt(math.pi/x)*erfcx(math.sqrt(x)))


def initial_loss(r, x):
    # Integrate Maxwellian parallel velocities times perpendicular cone acceptance.
    return float(erfc(math.sqrt(x))-math.sqrt((r-1)/r)*math.exp(-x)*erfcx(math.sqrt(x*r/(r-1))))


def diffusion(u, species):
    par = np.zeros_like(u, dtype=float)
    perp = np.zeros_like(par)
    for mass in MASS.values():
        q2 = mass/MASS[species]
        c = gammainc(1.5, q2*u**2)/(q2*u**3)
        par += c/2
        perp += (erf(np.sqrt(q2)*u)/u-c/2)/2
    return par, perp


def operator(case, mesh, closed=False):
    """Positive symmetric decay matrix. Reflect at speed cut, pitch poles and equator."""
    species, r, x = case
    nu, nm, limit, _ = mesh
    du, dm = limit/nu, 1/nm
    u, mu = (np.arange(nu)+.5)*du, (np.arange(nm)+.5)*dm
    alive = u[:, None]**2*(r*mu**2-r+1) < x
    if closed:
        alive[:] = True
    mass = np.broadcast_to((u*u*np.exp(-u*u))[:, None], alive.shape).copy()
    v = np.sqrt(mass[alive])
    ids = np.full(alive.shape, -1, dtype=int)
    ids[alive] = np.arange(v.size)
    uf, mf = u[:-1]+du/2, mu[:-1]+dm/2
    g = uf**2*np.exp(-uf**2)*diffusion(uf, species)[0]/(2*du**2)
    h = np.exp(-u*u)*diffusion(u, species)[1]/(2*dm**2)
    a = np.r_[ids[:-1].ravel(), ids[:, :-1].ravel()]
    b = np.r_[ids[1:].ravel(), ids[:, 1:].ravel()]
    f = np.r_[np.repeat(g, nm), np.outer(h, 1-mf**2).ravel()]
    mask = (a >= 0) & (b >= 0)
    i, j = a[mask], b[mask]
    off = -f[mask]/(v[i]*v[j])
    diag = sum(np.bincount(k[k>=0], weights=f[k>=0], minlength=v.size) for k in (a,b))/v**2
    ix = np.arange(v.size)
    K = coo_matrix((np.r_[diag, off, off], (np.r_[ix,i,j], np.r_[ix,j,i]))).tocsc()
    sink = f[(a >= 0) ^ (b >= 0)].sum()
    if abs(v @ (K @ v)-sink) > 1e-7*max(1., sink):
        raise ValueError("boundary flux closure")
    return K, v/np.linalg.norm(v), float(1-mass[alive].sum()/mass.sum())


def solve_cpu(key, check):
    label, k = key.rsplit("_", 1)
    mesh = MESH[int(k)]
    K, v, lost = operator(CASES[label], mesh)
    check()
    n = mesh[3]
    # Two implicit half steps smooth the initial discontinuity, then Crank-Nicolson.
    lu = splu(eye(v.size, format="csc")+K/(2*n), permc_spec="MMD_AT_PLUS_A")
    y = v.copy()
    history = []
    for step in range(1, TIMES[-1]*n+1):
        if step % n == 1:
            check()
        y = lu.solve(lu.solve(y)) if step == 1 else 2*lu.solve(y)-y
        if step % n == 0 and step//n in TIMES:
            history.append(float(v @ y))
    return dict(initial_loss=lost, survival=history)


def lifetime(y):
    if len(y) != 4 or not all(1 >= a > b > 0 for a,b in zip(y, y[1:])):
        raise ValueError("invalid survival")
    return 16/math.log(y[1]/y[3])


def summarise(rows):
    return {k:lifetime(row["survival"]) for k,row in rows.items()}


def reprice(mult):
    """Only rescale direct ion lifetimes. Rebalance electron current at fixed pump drain."""
    doc = json.loads(BUDGET.read_bytes())
    row, = [p for p in doc["rows"] if p["case"]["n_central_m3"] == 5e19]
    if not row["score"]["eligible"] or row["case"]["phi_p_V"] != 113000 or row["case"]["T_fuel_keV"] != 30:
        raise ValueError("reference point")
    b = row["score"]["budgets"]
    d = b["direct_only"]
    n = 5e19
    nt = n*30*1.602176634e-16
    ends = .5*sum(1/d[f"tau_{s}_s"]/mult[s] for s in MASS)
    base = .5*sum(1/d[f"tau_{s}_s"] for s in MASS)
    def shape(x):
        return x*math.exp(x)/(1+.5*math.sqrt(math.pi/x)*erfcx(math.sqrt(x)))
    V = 3e9/b["full"]["fusion_W_m3"]
    out = {}
    for q in row["score"]["results"]:
        pump = n/q["n_tau"]
        x = brentq(lambda z: shape(z)*(ends+pump)-shape(d["electron_x"])*base, .1, 40.)
        loss = nt*((1+113/30)*ends+1.5*pump+(1+x)*(ends+pump))
        free = (b[q["deposition"]]["available_W_m3"]-loss)*V
        if all(a == 1 for a in mult.values()) and not math.isclose(free, q["remaining_W"], abs_tol=1., rel_tol=1e-8):
            raise ValueError("T-249 reference")
        out[q["rate"]+"_"+q["deposition"]] = (free-40e6)/1e6
    return out


def sensitivity():
    return {str(f):reprice(dict.fromkeys(MASS, f)) for f in (.6,.8,1.,1.2,1.4)}


def prior():
    rows = sensitivity()
    flips = [name for name in rows["1.0"] if min(row[name] for row in rows.values()) <= 0
             < max(row[name] for row in rows.values())]
    return dict(after40_MW=rows, flips=flips, sources=sources([HERE,GPU,BUDGET]))


def require_prior():
    expected = prior()
    if not expected["flips"] or not all(p.read_bytes() == encode(expected)
                                        for p in (PRIOR,MIRROR/"t271"/PRIOR.name)):
        raise ValueError("unverified or immaterial sensitivity")


def assess(cpu, gpu):
    report, multipliers = {}, {}
    for label, case in CASES.items():
        species, r, x = case
        theory = cohen(*case)
        fv = [lifetime(cpu[f"{label}_{i}"]["survival"]) for i in range(len(MESH))]
        if any(abs(cpu[f"{label}_{i}"]["initial_loss"]-initial_loss(r,x)) > .0003
               for i in range(len(MESH))):
            raise ValueError("finite-volume cone")
        times, errors, histories = [], [], []
        for rate in RATES:
            part = [gpu[f"{label}_{rate}_{j}"] for j in range(COUNT)]
            closed = part[0]["closed"]
            if not (abs(closed["second"]-1.5) <= .03 and abs(closed["fourth"]-3.75) <= .17):
                raise ValueError("closed moments")
            counts = np.sum([p["counts"] for p in part], axis=0)
            if any(len(p["exits"]) != len(TIMES)+1 or min(p["exits"]) < 0 or
                   not np.array_equal(BATCH-np.cumsum(p["exits"]),p["counts"]) for p in part):
                raise ValueError("particle accounting")
            y = counts[1:]/counts[0]
            tau = lifetime(y)
            histories.append(y.tolist())
            times.append(tau)
            errors.append(float(tau/16*math.sqrt(1/counts[-1]-1/counts[2])))
            if abs(1-counts[0]/(COUNT*BATCH)-initial_loss(r,x)) > .0003:
                raise ValueError("Maxwellian cone fraction")
        ref = times[-1]
        tail = 8/math.log(histories[-1][2]/histories[-1][3])
        bounds = dict(mesh=abs(fv[0]/fv[1]-1), speed_cut=abs(fv[2]/fv[0]-1),
                      dt=abs(times[0]/ref-1), methods=abs(ref/fv[1]-1), late=abs(tail/ref-1))
        good = bool(bounds["mesh"] <= .03 and bounds["speed_cut"] <= .005 and
                    bounds["dt"] <= .02 and bounds["methods"] <= .05 and bounds["late"] <= .05
                    and max(errors) <= .01)
        report[species] = dict(cpu=fv, gpu=times, relative_se=errors, cohen=theory,
                               gpu_over_cohen=ref/theory, within_20pct=bool(abs(ref/theory-1) <= .2),
                               relative_changes=bounds, passed=good, survival=histories)
        multipliers[species] = ref/theory
    passed = all(d["passed"] for d in report.values())
    return dict(checks=report, passed=passed, sensitivity_MW=sensitivity(),
                conditional_gpu_MW=reprice(multipliers) if passed else None,
                conditional_cpu_MW=reprice({s:r["cpu"][1]/r["cohen"] for s,r in report.items()})
                if passed else None)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("cpu","score","sensitivity"))
    mode = parser.parse_args().mode
    if mode == "sensitivity":
        report = prior()
        commit(MIRROR/"t271"/PRIOR.name, encode(report))
        commit(PRIOR, encode(report))
        print(report)
        return
    require_prior()
    if mode == "cpu":
        keys = [f"{a}_{i}" for a in CASES for i in range(len(MESH))]
        return campaign("t271_cpu", keys, [HERE,PRIOR], solve_cpu, summarise)
    paths = [ROOT/f"findings/t271_{k}.json" for k in ("cpu","gpu")]
    docs = [checked(json.loads(p.read_bytes())) for p in paths]
    for doc, p in zip(docs, paths):
        if doc["name"] != p.stem or p.read_bytes() != (MIRROR/p.stem/p.name).read_bytes():
            raise ValueError(p.name)
    result = assess(*(d["rows"] for d in docs))
    out = ROOT/"findings/t271_score.json"
    data = encode(dict(result, sources=sources([HERE, GPU, *paths, ROOT/"findings/t249_density.json"])))
    commit(MIRROR/"t271"/out.name, data)
    commit(out, data)
    print(data.decode())


if __name__ == "__main__":
    raise SystemExit(main())
