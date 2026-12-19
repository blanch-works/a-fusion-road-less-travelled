"""T-376: helium-debt audit follow-ups (notes/publication/audit_t350_t362.md section 4, checks 1 and 3).

Check 1 (independent author): thermal He2+ mean first exit on the separated host (R_t 20, R_p 3.07) at x = 2
(barrier chi = 2x = 4), with this file's own finite-volume assembly (t277_split.operator is not called):
  * staircase / midpoint  - dead neighbour held at zero at its own centre, midpoint face coefficients: the T-362
    convention re-derived here (control: archived meshes 224x320 and 448x640), plus the unsolved mesh 896x1280;
  * cut / midpoint        - zero placed at the analytic first intersection of each live-to-dead edge with the
    loss surface, conductance coefficient/(theta h) with the coefficient at the half-way point;
  * cut / averaged        - as cut, with cell masses and mu-face coefficients averaged over the cell's speed
    extent (3-point Gauss), the independent face integration.
Generator: m dg/dt = -L g, m = u^2 exp(-u^2), u-faces G = u^2 exp(-u^2) par(u)/2, mu-faces
E = exp(-u^2) perp(u) (1 - mu^2)/2, D/T bath weights 0.5 each, helium test mass (audit section 1, Diffusion).
Mean exit tau = m . L^-1 s (s: isotropic 45 keV source split linearly between two speed centres); principal
lifetime from L x = lambda M x.  Gates: source flux out = 1 +- 1e-7; sphere test (loss u >= 2) against the 1-D
integral tau = int_{u45}^{2} 2 [int_0^u m] / [m par] du within 1 %.
Check 3: the coincident capped row re-priced at kappa = 0 inside the refined cap (x grid with both endpoints),
control at the original cap (min P_ext 1281.11 MW, A5 0.71390 / 0.69643), four product verdicts before and after.

Modes (Rule W launcher, CPU): check1 --mesh {1,2,3} | sphere | check3 | collect.
"""
import argparse
import json
import math
import sys
from pathlib import Path
from time import process_time

import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import LinearOperator, eigsh, splu
from scipy.special import erf

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import t362_helium_debt as H  # noqa: E402  (constants, P_H and the archive paths only; no assembly)
import t350_plant_ledger as PL  # noqa: E402

ROOT = HERE.parent.parent
OUT = ROOT/"findings/t376_helium_debt_checks.json"
CACHE = ROOT/"logs/t376"
J362 = ROOT/"findings/t362_helium_debt.json"
MASS = {"D": 2.013553, "T": 3.015501}                     # t271_mirror.MASS
M_HE = H.M_HE
RT, RP, X = 20., 3.07, 2.                                 # separated host, x = 2
MESHES = {1: (224, 320), 2: (448, 640), 3: (896, 1280)}   # T-278 meshes 1, 2 and T-362's MESH3; limit u = 5
LIMIT = 5.
VARIANTS = ("staircase_mid", "cut_mid", "cut_avg")
GL = (np.array([-math.sqrt(.6), 0., math.sqrt(.6)])/2, np.array([5., 8., 5.])/18.)  # cell units


# ---------------------------------------------------------------- collision coefficients (independent form)
def psi(z):
    """erf(sqrt z) - 2 sqrt(z/pi) exp(-z), with the series P(3/2, z) for small z."""
    z = np.asarray(z, float)
    big = erf(np.sqrt(z))-2*np.sqrt(z/math.pi)*np.exp(-z)
    term, ser = np.ones_like(z), np.ones_like(z)
    for k in range(1, 12):
        term = term*z/(1.5+k)
        ser = ser+term
    small = z**1.5*np.exp(-z)/math.gamma(2.5)*ser
    return np.where(z < 1e-2, small, big)


def coeffs(u):
    """par = sum_b .5 c_b, perp = sum_b .5 b_perp,b; c = psi/(z u), b_perp = erf(sqrt z)/u - c/2, z = (m_b/m_He) u^2."""
    u = np.asarray(u, float)
    par, perp = np.zeros_like(u), np.zeros_like(u)
    for mb in MASS.values():
        q2 = mb/M_HE
        z = q2*u*u
        c = psi(z)/(z*u)
        par += .5*c
        perp += .5*(erf(np.sqrt(z))/u-c/2)
    return par, perp


def G(u):                                                  # u-face flux coefficient per unit gradient
    return u*u*np.exp(-u*u)*coeffs(u)[0]/2


def E(u):                                                  # mu-face coefficient without (1 - mu^2)
    return np.exp(-u*u)*coeffs(u)[1]/2


# ---------------------------------------------------------------- loss surface
def lost(u, mu, rt=RT, rp=RP, chi=2*X):
    return (mu**2 >= 1-1/rt) & (u**2*(rp*mu**2-rp+1) >= chi)


def u_cross(mu, rp=RP, chi=2*X):
    """Speed where the plug condition is met at pitch mu (throat condition assumed met)."""
    return np.sqrt(chi/(rp*mu**2-rp+1))


def mu_cross(u, rt=RT, rp=RP, chi=2*X):
    """Pitch where both conditions first hold at speed u."""
    mp = np.sqrt(np.clip((chi/u**2-1+rp)/rp, 0., None))
    return np.maximum(math.sqrt(1-1/rt), mp)


# ---------------------------------------------------------------- assembly
def assemble(nu, nm, variant, sphere=False):
    """Conductance matrix L on live cells, cell masses m, live mask, boundary conductance per live cell."""
    du, dm = LIMIT/nu, 1/nm
    u, mu = (np.arange(nu)+.5)*du, (np.arange(nm)+.5)*dm
    U, MU = np.meshgrid(u, mu, indexing="ij")
    dead = (U >= 2.) if sphere else lost(U, MU)
    alive = ~dead
    avg = variant == "cut_avg"
    cut = variant != "staircase_mid"
    if avg:
        uu = u[:, None]+GL[0][None, :]*du
        mcol = (uu*uu*np.exp(-uu*uu)*GL[1]).sum(1)
        ecol = (E(uu)*GL[1]).sum(1)
    else:
        mcol, ecol = u*u*np.exp(-u*u), E(u)
    mass = np.broadcast_to(mcol[:, None], alive.shape)
    ids = np.full(alive.shape, -1)
    ids[alive] = np.arange(alive.sum())
    n = int(alive.sum())
    rows, cols, vals = [], [], []
    bnd = np.zeros(n)
    # u faces: (i, k) - (i+1, k)
    uf = u[:-1]+du/2
    gu = np.broadcast_to((G(uf)/du**2)[:, None], (nu-1, nm))
    a, b = ids[:-1, :], ids[1:, :]
    both = (a >= 0) & (b >= 0)
    rows += [a[both], b[both], a[both], b[both]]
    cols += [a[both], b[both], b[both], a[both]]
    w = gu[both]
    vals += [w, w, -w, -w]
    edge = (a >= 0) & (b < 0)                              # loss set is an up-set: dead side has larger u
    assert not ((a < 0) & (b >= 0)).any()
    ia, ka = np.nonzero(edge)
    if cut:
        us = np.full(ia.size, 2.) if sphere else u_cross(mu[ka])
        th = (us-u[ia])/du
        wb = G(.5*(u[ia]+us))/(du**2*th)
    else:
        th = np.ones(ia.size)
        wb = gu[edge]
    np.add.at(bnd, ids[ia, ka], wb)
    thetas = [th]
    # mu faces: (i, k) - (i, k+1)
    mf = mu[:-1]+dm/2
    gm = ecol[:, None]*(1-mf[None, :]**2)/dm**2
    a, b = ids[:, :-1], ids[:, 1:]
    both = (a >= 0) & (b >= 0)
    rows += [a[both], b[both], a[both], b[both]]
    cols += [a[both], b[both], b[both], a[both]]
    w = gm[both]
    vals += [w, w, -w, -w]
    edge = (a >= 0) & (b < 0)
    assert not ((a < 0) & (b >= 0)).any()
    ia, ka = np.nonzero(edge)
    if ia.size:
        if cut:
            ms = mu_cross(u[ia])
            th = (ms-mu[ka])/dm
            wb = ecol[ia]*(1-(.5*(mu[ka]+ms))**2)/(dm**2*th)
        else:
            th = np.ones(ia.size)
            wb = gm[edge]
        np.add.at(bnd, ids[ia, ka], wb)
        thetas.append(th)
    th = np.concatenate(thetas)
    if cut and (th.min() <= 0 or th.max() > 1+1e-12):
        raise ValueError(f"theta out of range {th.min()} {th.max()}")
    r, c, vv = np.concatenate(rows), np.concatenate(cols), np.concatenate(vals)
    L = coo_matrix((vv, (r, c)), shape=(n, n)).tocsc()+diags(bnd).tocsc()
    return dict(L=L, m=mass[alive].copy(), alive=alive, bnd=bnd, du=du, n=n, theta_min=float(th.min()))


def source(nu, nm, alive):
    du = LIMIT/nu
    src = np.zeros((nu, nm))
    s = H.U45/du-.5
    i = int(s)
    src[i] += (1-(s-i))/nm
    src[i+1] += (s-i)/nm
    return src[alive], float(src[~alive].sum())


def lifetimes(nu, nm, variant, sphere=False, principal=True):
    A = assemble(nu, nm, variant, sphere)
    s, prompt = source(nu, nm, A["alive"])
    lu = splu(A["L"])
    T = lu.solve(s)
    mean = float(A["m"] @ T)
    flux_out = float(A["bnd"] @ T)
    out = dict(nu=nu, nm=nm, variant=variant, cells=A["n"], mean_exit=mean, flux_out=flux_out,
               flux_error=abs(flux_out-s.sum()), prompt_loss=prompt, theta_min=A["theta_min"])
    if principal:
        Minv = 1/A["m"]
        # L x = lam M x  <=>  (M^-1/2 L M^-1/2) y = lam y; shift-invert through the same factor
        r = np.sqrt(Minv)
        op = LinearOperator(A["L"].shape, matvec=lambda y: lu.solve(y/r)/r, dtype=float)
        K = diags(r) @ A["L"] @ diags(r)
        lam = eigsh(K, k=1, sigma=0, which="LM", OPinv=op, return_eigenvectors=False)[0]
        out["principal"] = 1/float(lam)
    return out


def sphere_reference():
    """1-D radial integral for an absorbing sphere at u = 2 (clocks)."""
    mass = lambda s: s*s*math.exp(-s*s)
    inner = lambda u: quad(mass, 0, u, epsabs=0, epsrel=1e-13)[0]
    f = lambda u: 2*inner(u)/(mass(u)*float(coeffs(np.array([u]))[0][0]))
    return quad(f, H.U45, 2., epsabs=0, epsrel=1e-12, limit=200)[0]


# ---------------------------------------------------------------- ash bookkeeping
def ash_constants():
    m = PL.machine()
    ph = H.P_H(m, X)
    return dict(a=m["a"], P_H=ph, tau_allow_s=H.ASH/(m["a"]*ph), clock_s=H.CLOCK_HE)


def extrapolate(t):
    """Observed order from three meshes (ratio 2) and Richardson to it; first order from the last pair."""
    t1, t2, t3 = t
    out = dict(first_order=2*t3-t2)
    d1, d2 = t1-t2, t2-t3
    if d1*d2 > 0 and d1 != d2:
        p = math.log2(d1/d2)
        out.update(order=p, richardson=t3-d2/(2**p-1) if p > 0 else None)
    else:
        out.update(order=None, richardson=None)
    return out


def verdict(taus_s, tau_allow):
    """Audit pass mark: independent (cut) and extrapolated times within 1 % of each other and on the same side
    of tau_allow with 1 % clearance; otherwise unresolved."""
    if len(taus_s) < 2:
        return "unresolved (need at least two estimates)"
    lo, hi = min(taus_s), max(taus_s)
    if hi/lo-1 > .01:
        return "unresolved (estimates differ by more than 1 %)"
    if lo > 1.01*tau_allow:
        return "excluded"
    if hi < .99*tau_allow:
        return "admitted"
    return "unresolved (within 1 % of the allowance)"


# ---------------------------------------------------------------- check 3: re-price at the refined cap
def best_endpoints(fun, x_rng, T_rng=PL.TE_RANGE, dT=2.5, dx=.1):
    """PL.best's grid then Nelder-Mead, with both x endpoints on the grid and the x = cap line minimised in T_e."""
    Ts = np.arange(T_rng[0], T_rng[1]+1e-9, dT)
    xs = np.unique(np.r_[np.arange(x_rng[0], x_rng[1]+1e-9, dx), x_rng[1]])
    vals = np.array([[fun(T, x)[0] for x in xs] for T in Ts])
    i, k = np.unravel_index(int(np.nanargmin(vals)), vals.shape)

    def f(v):
        T, x = v
        if not (T_rng[0] <= T <= T_rng[1] and x_rng[0] <= x <= x_rng[1]):
            return 1e12
        return fun(T, x)[0]
    cands = [(vals[i, k], (Ts[i], xs[k]))]
    r = minimize(f, x0=[Ts[i], xs[k]], method="Nelder-Mead",
                 options=dict(xatol=1e-4, fatol=1e-7, initial_simplex=[[Ts[i], xs[k]], [Ts[i]+dT, xs[k]],
                                                                       [Ts[i], xs[k]-dx]]))
    cands.append((r.fun, tuple(r.x)))
    r2 = minimize(lambda t: f((t[0], x_rng[1])), x0=[Ts[i]], method="Nelder-Mead",
                  options=dict(xatol=1e-5, fatol=1e-8))
    cands.append((r2.fun, (float(r2.x[0]), x_rng[1])))
    obj, v = min(cands, key=lambda c: c[0])
    o, row = fun(*v)
    return dict(row, objective=o)


def reprice(x_cap, h, m):
    df = lambda x: PL.d_host(h, x)
    rng = (H.LOW_X[0], x_cap)
    p = best_endpoints(lambda T, x: (lambda r: (r["P_ext"], r))(PL.ledger(m, T, x, 0., df(x))), rng)
    out = dict(x_cap=x_cap, min_P_ext=p["P_ext"], at=dict(T_e=p["T_e"], x=p["x"]))
    for anchor in PL.ANCHORS:
        a = best_endpoints(lambda T, x: (lambda r: (-PL.a5(r, anchor)[0], r))(PL.ledger(m, T, x, 0., df(x))), rng)
        H2, B4 = PL.h2_b4_pmax(8.)-anchor, PL.h2_b4_pmax(6.)-anchor
        out[f"anchor_{anchor:g}"] = dict(
            A5_best=PL.a5(a, anchor)[0], A5_at=dict(T_e=a["T_e"], x=a["x"]),
            verdicts=dict(H2=bool(p["P_ext"] < H2), B4=bool(p["P_ext"] <= B4), D3=bool(p["P_ext"] <= 750.),
                          A5=bool(PL.a5(a, anchor)[0] >= 1.10)),
            limits=dict(H2=H2, B4=B4, D3=750., A5=1.10))
    return out


def coincident_host():
    j = json.loads(J362.read_bytes())
    full = json.loads(H.T350_FULL.read_bytes())
    host = full["hosts"]["R20_coincident"]
    low = j["fuel_knots_low"]["R20_coincident"]
    h = {"x": list(low["x"])+list(host["x"])}
    for s in PL.SPECIES:
        h[s] = dict(lifetime=list(low["lifetime"][s])+list(host[s]["lifetime"]))
    caps = dict(original=j["reopt"]["R20_coincident"]["x_range"][1],
                refined=j["refine"]["R20_coincident"]["caps"]["mean_exit"]["x_max"])
    ref = dict(min_P_ext=j["reopt"]["R20_coincident"]["min_P_ext"],
               A5_0=j["reopt"]["R20_coincident"]["anchor_0"]["A5"]["best"],
               A5_50=j["reopt"]["R20_coincident"]["anchor_50"]["A5"]["best"])
    return h, caps, ref


# ---------------------------------------------------------------- driver
def save(name, obj):
    CACHE.mkdir(parents=True, exist_ok=True)
    (CACHE/f"{name}.json").write_text(json.dumps(obj, indent=1, default=float))


def load(name):
    p = CACHE/f"{name}.json"
    return json.loads(p.read_text()) if p.exists() else None


def collect():
    c = ash_constants()
    doc = dict(test="T-376", constants=c, check1={}, notes="mean exit and principal in helium clocks and seconds")
    sph = load("sphere")
    if sph:
        doc["sphere"] = sph
    arch = dict(mesh1=322.5175400883307, mesh2=308.2746228781478, mean_exit_s=8.445434230298396)
    doc["archive_T362_separated_x2"] = arch
    for var in VARIANTS:
        pts = [load(f"m{k}_{var}") for k in MESHES]
        pts = [p for p in pts if p]
        row = dict(points=pts)
        if pts:
            taus = [p["mean_exit"]*c["clock_s"] for p in pts]
            row["mean_exit_s"] = taus
            row["ash"] = [t/c["tau_allow_s"]*H.ASH for t in taus]
        if len(pts) == 3:
            e = extrapolate([p["mean_exit"] for p in pts])
            row["extrapolated"] = {k: (v*c["clock_s"] if k != "order" and v is not None else v) for k, v in e.items()}
            row["ash_extrapolated"] = {k: v/c["tau_allow_s"]*H.ASH for k, v in row["extrapolated"].items()
                                       if k != "order" and v is not None}
        doc["check1"][var] = row
    st = doc["check1"].get("staircase_mid", {}).get("points", [])
    if len(st) >= 2:
        doc["control"] = dict(mesh1_rel=st[0]["mean_exit"]/arch["mesh1"]-1, mesh2_rel=st[1]["mean_exit"]/arch["mesh2"]-1)
    cut = doc["check1"].get("cut_avg", {})
    if "extrapolated" in cut:
        ests = [cut["mean_exit_s"][-1]]
        mid = doc["check1"]["cut_mid"]
        if "extrapolated" in mid:
            ests.append(mid["mean_exit_s"][-1])
        stair = doc["check1"]["staircase_mid"].get("extrapolated", {})
        ests.extend(stair[k] for k in ("first_order", "richardson") if stair.get(k) is not None)
        if cut["extrapolated"].get("richardson") is not None:
            ests.append(cut["extrapolated"]["richardson"])
        doc["verdict_estimates_s"] = ests
        doc["verdict"] = verdict(ests, c["tau_allow_s"])
        best = cut["extrapolated"].get("richardson") or cut["mean_exit_s"][-1]
        doc["ash_best"] = best/c["tau_allow_s"]*H.ASH
        doc["check2_needed"] = bool(abs(doc["ash_best"]/H.ASH-1) <= .03)
    rp = load("check3")
    if rp:
        doc["check3"] = rp
    OUT.write_text(json.dumps(doc, indent=1, default=float))
    print("wrote", OUT, doc.get("verdict"), doc.get("ash_best"), flush=True)


def main(argv=None):
    from opentrap.runctl import PauseRequest, lower_priority
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("check1", "sphere", "check3", "collect"))
    ap.add_argument("--mesh", type=int, default=1)
    ap.add_argument("--variants", default=",".join(VARIANTS))
    args = ap.parse_args(argv)
    if PauseRequest().requested():
        sys.exit(3)
    lower_priority("idle")
    c0 = process_time()
    if args.mode == "check1":
        nu, nm = MESHES[args.mesh]
        for var in args.variants.split(","):
            if PauseRequest().requested():
                sys.exit(3)
            r = lifetimes(nu, nm, var)
            r["cpu_s"] = process_time()-c0
            save(f"m{args.mesh}_{var}", r)
            print(var, args.mesh, json.dumps(r), flush=True)
    elif args.mode == "sphere":
        ref = sphere_reference()
        rows = []
        for k in (1, 2):
            for var in ("staircase_mid", "cut_mid", "cut_avg"):
                r = lifetimes(*MESHES[k], var, sphere=True, principal=False)
                r["rel_to_1d"] = r["mean_exit"]/ref-1
                rows.append(r)
                print(json.dumps(r), flush=True)
        save("sphere", dict(reference_1d=ref, rows=rows, cpu_s=process_time()-c0))
    elif args.mode == "check3":
        h, caps, ref = coincident_host()
        m = PL.machine()
        out = dict(caps=caps, archive=ref, before=reprice(caps["original"], h, m))
        out["control"] = dict(P_ext_dev=out["before"]["min_P_ext"]-ref["min_P_ext"],
                              A5_0_dev=out["before"]["anchor_0"]["A5_best"]-ref["A5_0"],
                              A5_50_dev=out["before"]["anchor_50"]["A5_best"]-ref["A5_50"])
        out["after"] = reprice(caps["refined"], h, m)
        out["cpu_s"] = process_time()-c0
        save("check3", out)
        print(json.dumps(out["control"]), out["after"]["min_P_ext"], flush=True)
    collect()


if __name__ == "__main__":
    main()
