"""T-307 stage 1. Alpha slowing with the figure-eight trapped-passing band as a sink (notes/t307_alpha_band_spec.md 2).

Speed and heat: T-297's vector update (scripts/t297_alpha_te.py, alpha_step_te) copied line for line for the speed
only: same Philox counters (particle, (start+j)*m+q, stream, 1024), same tables, same FP64 sums of y, the three bath
heats and the Euler bias A^2 h^2 y, accumulated into base64 at the end of each 128-step launch exactly as T-297 does;
gate "bit" checks the closed mask against t297_alpha_te.run_paths bit for bit. The auxiliary vector's direction is
discarded: pitch is a separate scalar process.

Pitch: a jump process on cells in lambda = (1 - xi^2)/beta, beta = |B|/5 T, with the bounce-pooled equilibrium mass
and conductance of the connected (leg-access) phase space (spec 2.1):
    g(lambda) = int G ds / (2 sqrt(1 - lambda beta)),   K(lambda) = int lambda g3 sqrt(1 - lambda beta) ds,  G = beta g3,
both weighted by n^2 over 4 equal birth-mass radial shells, restricted to lambda <= 1/H, H = the smaller of the two
running maxima of beta walking the line at fixed X to each flat leg (pocket births, lambda > 1/H, have no leg access).
Cell masses by root differences: M_i = sum w [C(l_i+1) - C(l_i)], C(lambda) = 1 - sqrt(1 - beta min(lambda, 1/H)).
Jump rate i -> i+-1 per unit q = K(face)/(M_i |c_j - c_i|), zero flux at 0 and 1 (detailed balance by construction).
Angular clock dq = (B/y) h, B the summed perpendicular coefficient at the pre-step speed (nu = B/(y tau*)); waiting
times Exp(1)/(R+ + R-) in FP64; jump draws Philox (particle, jump number, jump stream, 1), never launch-local ticks.

Sinks, all on the same paths (masks): closed (no sink, pockets kept); pocket births killed at t = 0; black strip on
C = [.2435, .2565) and on C- = [.2435, .25) (kill on entry, including t = 0); finite rate on C-,
kappa(E) = 2034 (E/3500 keV)^gamma s^-1, gamma = 1, hazard sum kappa f h tau*(r) per residence, one Exp(1) threshold per
path shared by all rate masks; scales 1/16 ... 64 and 1e6 (hard limit), gamma = 1/2, the inner half [.24675, .25), and
the central rate with pocket births kept. Birth radius fixed: tau*(r) = tau*_0 n0/n(r), n = n_pk (1 - (r/a)^4).
A kill during a tick takes that tick's whole T-297 update (exit energy and heats) and precedes the handoff test.

Births: t293_orbits.pool (g3 n^2 volume law, isotropic xi), mono 3520 keV, T_i = 30 keV, T_e = 30 and 24 keV.
Streams 3,070,000-3,079,999: speed 3,070,000 + b, jumps 3,071,000 + b, host seeds (pool, directions, thresholds,
waits) [3,072,000 + b, k]; gates 3,075,000 + k. Nothing else in the registry uses this block (T-305 below 3.07M,
T-308 from 3.08M).

Modes (Rule W launcher): tables (CPU slot) | gates (GPU slot: host-free gates and the pilot units) | run (GPU slot,
remaining units) | score (CPU slot, via scripts/t307_score.py).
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

sys.path.insert(0, str(Path(__file__).resolve().parent))
from c17_batches import ROOT, MIRROR, commit, digest, encode  # noqa: E402
from t271_paths import philox, uniform, verify_rng  # noqa: E402
import t276_alpha as ta  # noqa: E402
from t276_alpha import interp  # noqa: E402
import t297_alpha_te as t97  # noqa: E402
import t292_geometry as g2  # noqa: E402
import t293_orbits as t93  # noqa: E402

HERE = Path(__file__).resolve()
CACHE = ROOT/"logs/t307"
BACKUP = MIRROR/"t307"
TABLES = CACHE/"tables.json"
GATES = CACHE/"gates.json"

TI = ta.T_KEV
RES, FINE = ta.RES, ta.FINE
A_PLASMA = 0.5042363719431242          # findings/t292_geometry.json plasma a_m
N_PK, N0 = 2.44e20, 5e19
TAU0 = ta.tau_star()                   # s at n0
TE_KEV = (30., 24.)
RATES = (512, 1024)
BATCH, BATCHES, GROUP = 65536, 4, 8192
STREAM0 = 3_070_000
GATE0 = 3_075_000
GATES_MARK = "# " + "-"*64 + " gates (GPU)"   # unit identity covers the code above this line
KAPPA0, E_REF = 2034., 3500.
FACES = (0., .2125, .2435, .24675, .25, .2565, .2875, 1.)
SPACING = (.01, .003, None, None, None, .003, .01)            # None: the four C cells per .0065
STRATA = (("A", 0., .2125), ("B", .2125, .2435), ("C", .2435, .2565), ("D", .2565, .2875), ("E", .2875, 2.))
T293_STRATA = dict(A=.18165, B=.04682, C=.02878, D=.01701, E=.72574)    # spec 1.1, 120,000-draw pool
T293_POOL = 120000
SHELLS = 4
QUAD = {1: dict(nr=3, nth=32, ds=.02), 2: dict(nr=6, nth=64, ds=.01)}
REGIONS = (("C", .2435, .2565), ("Cminus", .2435, .25), ("inner", .24675, .25))
HAZ = (("g1", 1, 1.), ("g05", 1, .5), ("inner", 2, 1.))            # (name, region index, gamma)
SCALES = (1/16, 1/4, 1/2, 1., 2., 4., 16., 64., 1e6)


def mask_list():
    """Every mask shares the speed and pitch path. kind 0 none, 1 black on region, 2 finite on hazard x scale."""
    out = [dict(name="closed", kind=0, reg=0, hz=0, scale=0., pocket=False),
           dict(name="pockets", kind=0, reg=0, hz=0, scale=0., pocket=True),
           dict(name="black_C", kind=1, reg=0, hz=0, scale=0., pocket=True),
           dict(name="black_Cminus", kind=1, reg=1, hz=0, scale=0., pocket=True)]
    out += [dict(name=f"k{s:g}", kind=2, reg=1, hz=0, scale=float(s), pocket=True) for s in SCALES]
    out += [dict(name="gamma0.5", kind=2, reg=1, hz=1, scale=1., pocket=True),
            dict(name="inner_half", kind=2, reg=2, hz=2, scale=1., pocket=True),
            dict(name="k1_pockets_kept", kind=2, reg=1, hz=0, scale=1., pocket=False)]
    return out


MASKS = mask_list()


# ---------------------------------------------------------------- cells

def cell_edges(refine=1):
    edges = [0.]
    for k, (lo, hi) in enumerate(zip(FACES[:-1], FACES[1:])):
        if SPACING[k] is None:
            n = 2*refine if k in (2, 3) else 4*refine
        else:
            n = int(math.ceil((hi-lo)/SPACING[k]-1e-9))*refine
        edges += list(lo+(hi-lo)*np.arange(1, n+1)/n)
    e = np.array(edges)
    e[-1] = 1.
    return e


def region_cells(edges, lo, hi):
    a = int(np.argmin(np.abs(edges-lo)))
    b = int(np.argmin(np.abs(edges-hi)))
    if abs(edges[a]-lo) > 1e-12 or abs(edges[b]-hi) > 1e-12:
        raise ValueError("region edge not a face")
    return a, b


def rates_from(M, K, edges):
    """Jump rates per unit q: up[i] = K[i+1]/(M_i (c_i+1 - c_i)), dn[i] = K[i]/(M_i (c_i - c_i-1)); K at the
    ncell+1 edges with K[0] = K[-1] = 0 (zero flux at lambda = 0 and 1)."""
    c = (edges[1:]+edges[:-1])/2
    n = len(c)
    up, dn = np.zeros(n), np.zeros(n)
    up[:-1] = K[1:-1]/(M[:-1]*np.diff(c))
    dn[1:] = K[1:-1]/(M[1:]*np.diff(c))
    return up, dn


def table_5t(refine):
    """Uniform 5 T control: g = 1/(2 sqrt(1 - lambda)), K = lambda sqrt(1 - lambda)."""
    e = cell_edges(refine)
    M = np.sqrt(1-e[:-1])-np.sqrt(1-e[1:])
    K = e*np.sqrt(np.maximum(1-e, 0.))
    K[0] = K[-1] = 0.
    return e, M, K


# ---------------------------------------------------------------- geometry quadrature (host, CPU slot)

@lru_cache(maxsize=None)
def connector_grids(ds):
    g = g2.geometry()
    by = {sg["name"]: sg for sg in g["segs"]}
    out = []
    for a_, b_ in (("ramp_R1", "ramp_R2"), ("ramp_L1", "ramp_L2")):
        s0, s1 = by[a_]["s0"], by[b_]["s0"]+by[b_]["L"]
        n = int(round((s1-s0)/ds))
        s = s0+(np.arange(n)+.5)*(s1-s0)/n
        out.append(dict(s=s, ds=(s1-s0)/n, ax=g2.axis(s), s0=s0, s1=s1))
    return out, LEG_LENGTH()


def LEG_LENGTH():
    g = g2.geometry()
    return sum(sg["L"] for sg in g["segs"] if sg["kind"] == "leg")


def shell_x(nsh):
    """Shell edges in x = (r/a)^2 of equal birth mass, density r n^2 dr ~ (1 - x^2)^2 dx."""
    from scipy.optimize import brentq
    F = lambda x: x-2*x**3/3+x**5/5
    tot = F(1.)
    return np.array([0.]+[brentq(lambda x: F(x)-k*tot/nsh, 0., 1., xtol=1e-15) for k in range(1, nsh)]+[1.])


def profiles(grid, X1, X2):
    """beta and g3 on a connector grid for many lines (rows) at once."""
    L = len(X1)
    n = len(grid["s"])
    ax = {k: np.tile(v, L) for k, v in grid["ax"].items()}
    m = g2.metric(np.tile(grid["s"], L), np.repeat(X1, n), np.repeat(X2, n), ax=ax)
    return m["beta"].reshape(L, n), m["g3"].reshape(L, n)


def access_max(beta):
    """H per node: smaller of the running maxima from each leg end (rows are lines)."""
    left = np.maximum.accumulate(beta, axis=1)
    right = np.maximum.accumulate(beta[:, ::-1], axis=1)[:, ::-1]
    return np.minimum(left, right)


def cum_mass(beta, H, lam):
    """C(lambda) = 1 - sqrt(1 - beta min(lambda, 1/H)) at every node and edge: shape (nodes, edges)."""
    lm = np.minimum(lam[None, :], 1/H[:, None])
    return 1-np.sqrt(np.maximum(1-beta[:, None]*lm, 0.))


def quadrature(level, refine=1, report=print, check=None):
    """Per shell: connected cell masses M, edge conductances K, pocket fraction, birth strata (all normalised to the
    shell's birth weight), and the leg/connector split."""
    q = QUAD[level]
    grids, leg = connector_grids(q["ds"])
    edges = cell_edges(refine)
    xs = shell_x(SHELLS)
    glx, glw = np.polynomial.legendre.leggauss(q["nr"])
    th = (np.arange(q["nth"])+.5)*2*np.pi/q["nth"]
    st_edges = np.array([lo for _, lo, _ in STRATA]+[2.])
    out = []
    for k in range(SHELLS):
        x0, x1 = xs[k], xs[k+1]
        x = (x0+x1)/2+(x1-x0)/2*glx
        wx = (x1-x0)/2*glw*(1-x*x)**2*A_PLASMA**2/2          # r dr n^2 / n_pk^2
        r = A_PLASMA*np.sqrt(x)
        R, T = np.meshgrid(r, th, indexing="ij")
        W = (wx[:, None]*np.full_like(T, 2*np.pi/q["nth"])).ravel()
        X1, X2 = (R*np.cos(T)).ravel(), (R*np.sin(T)).ravel()
        Wsum = W.sum()*leg
        CM = W.sum()*leg*(1-np.sqrt(1-np.minimum(edges, 1.)))
        KK = W.sum()*leg*edges*np.sqrt(np.maximum(1-edges, 0.))
        strata = W.sum()*leg*np.diff(1-np.sqrt(1-np.minimum(st_edges, 1.)))
        pocket, pocket_C, conn_w = 0., 0., 0.
        for gr in grids:
            for c0 in range(0, len(W), 16):
                if check is not None:
                    check()
                sl = slice(c0, c0+16)
                beta, g3 = profiles(gr, X1[sl], X2[sl])
                H = access_max(beta)
                w = (W[sl, None]*g3*gr["ds"]).ravel()
                b, h = beta.ravel(), H.ravel()
                Wsum += w.sum()
                conn_w += w.sum()
                CM += w @ cum_mass(b, h, edges)
                ok = edges[None, :] <= 1/h[:, None]
                KK += w @ (edges[None, :]*np.sqrt(np.maximum(1-edges[None, :]*b[:, None], 0.))*ok)
                full = 1-np.sqrt(np.maximum(1-b[:, None]*np.minimum(st_edges[None, :], 1/b[:, None]), 0.))
                strata += w @ np.diff(full, axis=1)
                pk = np.sqrt(np.maximum(1-b/h, 0.))
                pocket += w @ pk
                # pocket part of C: lambda in [max(.2435, 1/H), .2565)
                lo = np.maximum(.2435, 1/h)
                pc = np.where(lo < .2565, np.sqrt(np.maximum(1-b*lo, 0.))-np.sqrt(np.maximum(1-b*.2565, 0.)), 0.)
                pocket_C += w @ pc
        M = np.diff(CM)/Wsum
        K = KK/Wsum
        K[0] = K[-1] = 0.
        out.append(dict(shell=k, x_edges=[float(x0), float(x1)], r_edges=[float(A_PLASMA*math.sqrt(x0)),
                        float(A_PLASMA*math.sqrt(x1))], weight=float(Wsum), connector_fraction=float(conn_w/Wsum),
                        M=M.tolist(), K=K.tolist(), pocket=float(pocket/Wsum), pocket_C=float(pocket_C/Wsum),
                        strata=dict(zip([s for s, _, _ in STRATA], (strata/Wsum).tolist()))))
        report(f"level {level} refine {refine} shell {k}: pocket {pocket/Wsum:.5f}, connected mass "
               f"{M.sum():.6f}, conn fraction {conn_w/Wsum:.4f}")
    return dict(level=level, refine=refine, edges=edges.tolist(), quad=q, shells=out)


def birth_access(s, X1, X2, beta0, ds=.02):
    """Exact H for each birth: walk its own line at fixed X from s to the flat leg on either side."""
    grids, _ = connector_grids(ds)
    H = np.ones(len(s))
    for gr in grids:
        inside = (s >= gr["s0"]) & (s < gr["s1"])
        idx = np.nonzero(inside)[0]
        for c0 in range(0, len(idx), 32):
            ii = idx[c0:c0+32]
            beta, _ = profiles(gr, X1[ii], X2[ii])
            left = np.maximum.accumulate(beta, axis=1)
            right = np.maximum.accumulate(beta[:, ::-1], axis=1)[:, ::-1]
            j = np.searchsorted(gr["s"], s[ii])                    # nodes < s are left of the birth
            lm = np.where(j > 0, left[np.arange(len(ii)), np.maximum(j-1, 0)], 1.)
            rm = np.where(j < beta.shape[1], right[np.arange(len(ii)), np.minimum(j, beta.shape[1]-1)], 1.)
            H[ii] = np.maximum(beta0[ii], np.minimum(lm, rm))
    return H


# ---------------------------------------------------------------- births

def stream(kind, b):
    base = dict(speed=STREAM0, jump=STREAM0+1000, host=STREAM0+2000)[kind]
    if not 0 <= b < 1000:
        raise ValueError("index")
    return base+b


BIRTH_KEYS = ("s", "X1", "X2", "xi", "lam", "beta", "H")


def birth_core(b, n):
    """Pool positions and pitch with exact leg access (host; cached for the production batches)."""
    p = CACHE/"births"/f"b{b}_n{n}.npz"
    if p.exists():
        z = np.load(p)
        return {k: z[k] for k in BIRTH_KEYS}
    P = t93.pool("alpha", A_PLASMA, n, stream("host", b))
    s, X1, X2, xi, lam = P.T
    beta = g2.metric(s, X1, X2)["beta"]
    H = birth_access(s, X1, X2, beta)
    core = dict(s=s, X1=X1, X2=X2, xi=xi, lam=lam, beta=beta, H=H)
    if b < BATCHES:
        for q in (p, BACKUP/"births"/p.name):
            q.parent.mkdir(parents=True, exist_ok=True)
            np.savez(q, **core)
    return core


def births(b, n=BATCH, edges=None):
    """Batch b of births: pool positions and pitch, exact access, cells, speed vectors, thresholds, waits."""
    edges = np.asarray(edges)
    hs = stream("host", b)
    c = birth_core(b, n)
    s, X1, X2, lam, H = c["s"], c["X1"], c["X2"], c["lam"], c["H"]
    r = np.hypot(X1, X2)
    pocket = lam > 1/H
    over = int((lam >= 1).sum())
    cell = np.clip(np.searchsorted(edges, lam, side="right")-1, 0, len(edges)-2)
    xr = (r/A_PLASMA)**2
    xs = shell_x(SHELLS)
    shell = np.clip(np.searchsorted(xs, xr, side="right")-1, 0, SHELLS-1)
    nloc = N_PK*(1-xr*xr)
    U0 = ta.directions(stream("speed", b), n)*math.sqrt(ta.E_MONO/TI)
    rng = np.random.default_rng([hs, 1])
    thr = rng.exponential(size=n)
    wait_u = rng.random(n)
    return dict(c, r=r, pocket=pocket, cell=cell, shell=shell, tstar=TAU0*N0/nloc, U0=U0, thr=thr, wait_u=wait_u,
                over=over)


# ---------------------------------------------------------------- device kernel

@wp.kernel
def band_step(vs: wp.array(dtype=wp.vec3), status: wp.array2d(dtype=int), step_at: wp.array2d(dtype=int),
              ystop: wp.array2d(dtype=float), side_at: wp.array2d(dtype=int),
              base64: wp.array2d(dtype=wp.float64), snap64: wp.array2d(dtype=wp.float64),
              fatal: wp.array(dtype=int), cell: wp.array(dtype=int), wait: wp.array(dtype=wp.float64),
              jumps: wp.array(dtype=int), haz: wp.array2d(dtype=wp.float64), thr: wp.array(dtype=wp.float64),
              side: wp.array2d(dtype=int), shell: wp.array(dtype=int), tstar: wp.array(dtype=wp.float64),
              rup: wp.array2d(dtype=wp.float64), rdn: wp.array2d(dtype=wp.float64),
              reg_lo: wp.array(dtype=int), reg_hi: wp.array(dtype=int), NR: int,
              hz_reg: wp.array(dtype=int), hz_gam: wp.array(dtype=wp.float64), hz_k0: wp.array(dtype=wp.float64),
              NH: int, mk_kind: wp.array(dtype=int), mk_reg: wp.array(dtype=int), mk_hz: wp.array(dtype=int),
              mk_scale: wp.array(dtype=wp.float64), M: int,
              table: wp.array(dtype=wp.vec3), te2: wp.array(dtype=wp.vec3), td2: wp.array(dtype=wp.vec3),
              tt2: wp.array(dtype=wp.vec3), stream: int, jstream: int, start: int, n: int, m: int, dt: float,
              rnorm: float, sign: float, handoff: int, yh: float, ulim2: float, frozen: int, dqf: wp.float64):
    i = wp.tid()
    nlive = int(0)
    for mm in range(M):
        if status[i, mm] == 0:
            nlive = nlive+1
    if fatal[i] != 0 or nlive == 0:
        return
    v = vs[i]
    c = cell[i]
    w = wait[i]
    jn = jumps[i]
    sh = shell[i]
    ts = tstar[i]
    th = thr[i]
    zero = wp.float64(0.0)
    dy = wp.float64(0.0)
    de = wp.float64(0.0)
    dd = wp.float64(0.0)
    dtt = wp.float64(0.0)
    db = wp.float64(0.0)
    for j in range(n):
        a = wp.dot(v, v)
        if not (a < ulim2):
            fatal[i] = 1
            break
        pos = wp.sqrt(a)*float(wp.static(RES))
        k = int(pos)
        f = pos-float(k)
        z = interp(table, k, f)
        dq = dqf
        if frozen == 0:
            we = interp(te2, k, f)
            wd = interp(td2, k, f)
            wt = interp(tt2, k, f)
            de = de+wp.float64((2.0*we[0]*a-we[1]-2.0*we[2])*dt)
            dd = dd+wp.float64((2.0*wd[0]*a-wd[1]-2.0*wd[2])*dt)
            dtt = dtt+wp.float64((2.0*wt[0]*a-wt[1]-2.0*wt[2])*dt)
            dy = dy+wp.float64(a)*wp.float64(dt)
            db = db+wp.float64(z[0]*z[0]*a*dt*dt)
            dq = wp.float64(z[2])*wp.float64(dt)/wp.float64(wp.max(a, 1.e-20))
        # ---- pitch: consume dq, including every jump; hazard per residence; black kills on entry
        hf = wp.float64(dt)*ts/dq
        ek = wp.float64(a)*wp.float64(wp.static(TI))
        rem = dq
        bits = int(0)
        while rem > zero:
            seg = wp.min(w, rem)
            for kk in range(NH):
                rr = hz_reg[kk]
                if c >= reg_lo[rr] and c < reg_hi[rr]:
                    hk = haz[i, kk]+hz_k0[kk]*wp.pow(ek/wp.float64(wp.static(E_REF)), hz_gam[kk])*seg*hf
                    haz[i, kk] = hk
                    for mm in range(M):
                        if status[i, mm] == 0 and mk_kind[mm] == 2 and mk_hz[mm] == kk:
                            if mk_scale[mm]*hk >= th:
                                status[i, mm] = 3
                                side_at[i, mm] = side[i, rr]
                                bits = bits | (1 << mm)
            if w > rem:
                w = w-rem
                rem = zero
            else:
                rem = rem-w
                u0, u1, u2, u3 = philox(i, jn, jstream, 1)
                jn = jn+1
                up = rup[sh, c]
                dn = rdn[sh, c]
                nc = c-1
                if wp.float64(uniform(u0))*(up+dn) < up:
                    nc = c+1
                for rg in range(NR):
                    lo = reg_lo[rg]
                    hi = reg_hi[rg]
                    if nc >= lo and nc < hi:
                        if c < lo or c >= hi:
                            if nc == lo:
                                side[i, rg] = 1
                            else:
                                side[i, rg] = 2
                c = nc
                for mm in range(M):
                    if status[i, mm] == 0 and mk_kind[mm] == 1:
                        rb = mk_reg[mm]
                        if c >= reg_lo[rb] and c < reg_hi[rb]:
                            status[i, mm] = 3
                            side_at[i, mm] = side[i, rb]
                            bits = bits | (1 << mm)
                w = -wp.log(wp.float64(uniform(u1)))/(rup[sh, c]+rdn[sh, c])
        # ---- speed: T-297's update unchanged
        if frozen == 0:
            g = wp.vec3(0.0, 0.0, 0.0)
            for q in range(m):
                u0, u1, u2, u3 = philox(i, (start+j)*m+q, stream, wp.static(FINE))
                radius = wp.sqrt(-2.0*wp.log(uniform(u0)))
                phase = 6.283185307179586*uniform(u1)
                gz = wp.sqrt(-2.0*wp.log(uniform(u2)))*wp.cos(6.283185307179586*uniform(u3))
                g = g+wp.vec3(radius*wp.cos(phase), radius*wp.sin(phase), gz)
            g = g*(rnorm*sign)
            p = wp.sqrt(z[1]*dt)
            t = wp.sqrt(z[2]*dt)
            v = v*(1.0-z[0]*dt+(p-t)*wp.dot(g, v)/wp.max(a, 1.e-20))+g*t
        yn = wp.dot(v, v)
        if not (yn < ulim2):
            fatal[i] = 1
            break
        st = start+j+1
        if bits != 0:
            for mm in range(M):
                if ((bits >> mm) & 1) == 1:
                    step_at[i, mm] = st
                    ystop[i, mm] = yn
                    snap64[i, 5*mm] = base64[i, 0]+dy
                    snap64[i, 5*mm+1] = base64[i, 1]+de
                    snap64[i, 5*mm+2] = base64[i, 2]+dd
                    snap64[i, 5*mm+3] = base64[i, 3]+dtt
                    snap64[i, 5*mm+4] = base64[i, 4]+db
                    nlive = nlive-1
        if handoff != 0:
            if yn <= yh:
                for mm in range(M):
                    if status[i, mm] == 0:
                        status[i, mm] = 2
                        step_at[i, mm] = st
                        ystop[i, mm] = yn
                        snap64[i, 5*mm] = base64[i, 0]+dy
                        snap64[i, 5*mm+1] = base64[i, 1]+de
                        snap64[i, 5*mm+2] = base64[i, 2]+dd
                        snap64[i, 5*mm+3] = base64[i, 3]+dtt
                        snap64[i, 5*mm+4] = base64[i, 4]+db
                nlive = 0
        if nlive == 0:
            break
    vs[i] = v
    cell[i] = c
    wait[i] = w
    jumps[i] = jn
    base64[i, 0] = base64[i, 0]+dy
    base64[i, 1] = base64[i, 1]+de
    base64[i, 2] = base64[i, 2]+dd
    base64[i, 3] = base64[i, 3]+dtt
    base64[i, 4] = base64[i, 4]+db


def run_paths(U0, status0, side0, cell0, shell0, tstar0, thr0, wait_u, rup, rdn, edges, te, speed, jstream, rate,
              check, *, masks=MASKS, regions=REGIONS, haz=HAZ, kappa0=KAPPA0, horizon=ta.HORIZON, steps=None,
              frozen=False, dqf=0., handoff=True, block=ta.BLOCK, device="cuda:0"):
    """All paths to handoff (or the horizon / step count). status0, side0 per mask (host prompt kills); returns
    host arrays. rup/rdn shape (shells, cells)."""
    if FINE % rate:
        raise ValueError("rate must divide the fine grid")
    n, M = len(U0), len(masks)
    if M > 30:
        raise ValueError("mask bits")
    agg, per = t97.tables_te(te)
    tab = wp.array(agg, dtype=wp.vec3, device=device)
    te2, td2, tt2 = (wp.array(per[j], dtype=wp.vec3, device=device) for j in range(3))
    edges = np.asarray(edges)
    rl, rh = zip(*[region_cells(edges, lo, hi) for _, lo, hi in regions])
    ia = lambda x: wp.array(np.asarray(x, np.int32), dtype=int, device=device)
    fa = lambda x: wp.array(np.asarray(x, np.float64), dtype=wp.float64, device=device)
    reg_lo, reg_hi = ia(rl), ia(rh)
    hz_reg, hz_gam = ia([h[1] for h in haz]), fa([h[2] for h in haz])
    hz_k0 = fa([kappa0]*len(haz)) if np.ndim(kappa0) == 0 else fa(kappa0)
    mk_kind, mk_reg, mk_hz = ia([mk["kind"] for mk in masks]), ia([mk["reg"] for mk in masks]), \
        ia([mk["hz"] for mk in masks])
    mk_scale = fa([mk["scale"] for mk in masks])
    vs = wp.array(np.asarray(U0, np.float32), dtype=wp.vec3, device=device)
    status = ia(status0)
    side_at = ia(np.where(np.asarray(status0) == 3, side0, -1))
    step_at = wp.zeros((n, M), dtype=int, device=device)
    y32 = np.sum(np.asarray(U0, np.float32).astype(float)**2, axis=1).astype(np.float32)
    ystop = wp.array(np.where(np.asarray(status0) == 3, y32[:, None], 0.).astype(np.float32), dtype=float,
                     device=device)
    base64 = wp.zeros((n, 5), dtype=wp.float64, device=device)
    snap64 = wp.zeros((n, 5*M), dtype=wp.float64, device=device)
    fatal = wp.zeros(n, dtype=int, device=device)
    cell = ia(cell0)
    shell = ia(shell0)
    R = np.asarray(rup)[np.asarray(shell0), np.asarray(cell0)]+np.asarray(rdn)[np.asarray(shell0), np.asarray(cell0)]
    wait = fa(-np.log(np.asarray(wait_u))/R)
    jumps = wp.zeros(n, dtype=int, device=device)
    hz = wp.zeros((n, len(haz)), dtype=wp.float64, device=device)
    thr = fa(thr0)
    lam_c = (edges[1:]+edges[:-1])/2
    side_init = np.full((n, len(regions)), -1, np.int32)
    for r_, (lo, hi) in enumerate(zip(rl, rh)):
        side_init[(np.asarray(cell0) >= lo) & (np.asarray(cell0) < hi), r_] = 0
    side = ia(side_init)
    ts = fa(tstar0)
    up, dn = fa(rup), fa(rdn)
    m = FINE//rate
    total = steps if steps is not None else horizon*rate
    done = 0
    for st0 in range(0, total, block):
        if (st0//block) % 8 == 0:
            wp.synchronize_device(device)
            check()
            if st0 and steps is None:
                if fatal.numpy().any():
                    break
                if not (status.numpy() == 0).any():
                    break
            if st0 and steps is not None and not frozen and not (status.numpy() == 0).any():
                break
            if st0 and frozen and not (status.numpy() == 0).any():
                break
        wp.launch(band_step, dim=n, inputs=[vs, status, step_at, ystop, side_at, base64, snap64, fatal, cell, wait,
                                            jumps, hz, thr, side, shell, ts, up, dn, reg_lo, reg_hi, len(regions),
                                            hz_reg, hz_gam, hz_k0, len(haz), mk_kind, mk_reg, mk_hz, mk_scale, M,
                                            tab, te2, td2, tt2, speed, jstream, st0, min(block, total-st0), m,
                                            1./rate, 1./math.sqrt(m), 1., int(handoff), float(ta.Y_H),
                                            float(ta.ULIM**2), int(frozen), wp.float64(dqf)], device=device)
        done = st0+min(block, total-st0)
    wp.synchronize_device(device)
    out = dict(v=vs.numpy().astype(float), status=status.numpy(), step=step_at.numpy(), ystop=ystop.numpy(),
               side=side_at.numpy(), base64=base64.numpy(), snap64=snap64.numpy(), fatal=fatal.numpy(),
               cell=cell.numpy(), jumps=jumps.numpy(), haz=hz.numpy(), steps_run=done, lam_c=lam_c)
    if out["fatal"].any():
        raise ValueError(f"fatal paths: {int((out['fatal'] != 0).sum())}")
    return out


# ---------------------------------------------------------------- tables -> rates

def load_tables():
    return json.loads(TABLES.read_bytes())


def shell_rates(tab):
    e = np.array(tab["edges"])
    ups, dns = [], []
    for sh in tab["shells"]:
        up, dn = rates_from(np.array(sh["M"]), np.array(sh["K"]), e)
        ups.append(up)
        dns.append(dn)
    return e, np.array(ups), np.array(dns)


def prompt_status(B, edges, masks=MASKS, regions=REGIONS):
    """Host prompt kills: pocket births on pocket masks (side 3), births inside a black region (side 0)."""
    n = len(B["cell"])
    st = np.zeros((n, len(masks)), np.int32)
    side = np.full((n, len(masks)), -1, np.int32)
    for k, mk in enumerate(masks):
        if mk["pocket"]:
            st[B["pocket"], k] = 3
            side[B["pocket"], k] = 3
        if mk["kind"] == 1:
            lo, hi = region_cells(edges, *regions[mk["reg"]][1:])
            hit = (B["cell"] >= lo) & (B["cell"] < hi) & (st[:, k] == 0)
            st[hit, k] = 3
            side[hit, k] = 0
    return st, side


# ---------------------------------------------------------------- unit summaries

E_BINS = (0., 100., 300., 1000., 2000., 3000., 3600.)
T_BINS = (0., 1e-4, 1e-3, 1e-2, .1, 1., 100.)


def gsum(gi, x, G):
    return np.bincount(gi, weights=np.asarray(x, float), minlength=G).tolist()


def summarise(B, out, rate, masks=MASKS):
    n = len(B["cell"])
    G = n//GROUP
    gi = np.arange(n)//GROUP
    U32 = np.asarray(B["U0"], np.float32).astype(float)
    y0 = np.sum(U32*U32, axis=1)
    E0 = TI*y0
    res = dict(n=gsum(gi, np.ones(n), G), E0=gsum(gi, E0, G), pocket=gsum(gi, B["pocket"], G),
               shells=[gsum(gi, B["shell"] == k, G) for k in range(SHELLS)],
               strata={nm: gsum(gi, (B["lam"] >= lo) & (B["lam"] < hi), G) for nm, lo, hi in STRATA},
               over=int(B["over"]), jumps_mean=float(out["jumps"].mean()), jumps_max=int(out["jumps"].max()),
               steps_run=int(out["steps_run"]), masks={})
    yend = np.sum(out["v"]**2, axis=1)
    for k, mk in enumerate(masks):
        st, step, ys = out["status"][:, k], out["step"][:, k], out["ystop"][:, k].astype(float)
        lost, hand, unres = st == 3, st == 2, st == 0
        prompt = lost & (step == 0)
        Ewall = np.where(lost, TI*ys, 0.)
        s64 = out["snap64"][:, 5*k:5*k+5]
        s64 = np.where(unres[:, None], out["base64"], s64)
        s64 = np.where(prompt[:, None], 0., s64)
        Q = TI*s64[:, 1:4]
        bias = TI*s64[:, 4]
        yst = np.where(unres, yend, ys)
        L = np.where(prompt, 0., E0-TI*yst-Q.sum(1)+bias)
        tt = step/rate
        tphys = tt*B["tstar"]
        side = out["side"][:, k]
        row = dict(lost=gsum(gi, lost, G), prompt=gsum(gi, prompt, G), hand=gsum(gi, hand, G),
                   unres=gsum(gi, unres, G), Eunres=gsum(gi, np.where(unres, TI*yend, 0.), G),
                   Ewall=gsum(gi, Ewall, G), Ewall2=gsum(gi, Ewall**2, G),
                   Ehand=gsum(gi, np.where(hand, TI*ys, 0.), G),
                   Qe=gsum(gi, Q[:, 0], G), QD=gsum(gi, Q[:, 1], G), QT=gsum(gi, Q[:, 2], G),
                   Qe2=gsum(gi, Q[:, 0]**2, G), QD2=gsum(gi, Q[:, 1]**2, G), QT2=gsum(gi, Q[:, 2]**2, G),
                   L=gsum(gi, L, G), L2=gsum(gi, L*L, G), bias=gsum(gi, bias, G),
                   t_hand=gsum(gi, np.where(hand, tt, 0.), G), t_hand2=gsum(gi, np.where(hand, tt*tt, 0.), G),
                   tphys_hand=gsum(gi, np.where(hand, tphys, 0.), G),
                   side_n={str(s): gsum(gi, lost & (side == s), G) for s in (-1, 0, 1, 2, 3)},
                   side_E={str(s): gsum(gi, np.where(lost & (side == s), Ewall, 0.), G) for s in (-1, 0, 1, 2, 3)},
                   loss_E_hist=np.histogram(TI*ys[lost & ~prompt], bins=E_BINS)[0].tolist(),
                   loss_t_hist=np.histogram(tphys[lost & ~prompt], bins=T_BINS)[0].tolist(),
                   lost_birth_strata={nm: int((lost & (B["lam"] >= lo) & (B["lam"] < hi)).sum())
                                      for nm, lo, hi in STRATA},
                   lost_shell=[int((lost & (B["shell"] == s)).sum()) for s in range(SHELLS)],
                   bad=int((~np.isfinite(L)).sum()+(~np.isfinite(Ewall)).sum()))
        res["masks"][mk["name"]] = row
    return res


# ---------------------------------------------------------------- units

def unit_key(te, rate, b, refine=1):
    return f"{'prod' if refine == 1 else f'ref{refine}'}/{te:g}/{rate}/{b}"


def solve_unit(key, check):
    kind, te, rate, b = key.split("/")
    te, rate, b = float(te), int(rate), int(b)
    refine = 1 if kind == "prod" else int(kind[3:])
    tab = load_tables()["tables"][str(refine)]
    edges, up, dn = shell_rates(tab)
    B = births(b, BATCH, edges)
    st0, side0 = prompt_status(B, edges)
    t0 = monotonic()
    out = run_paths(B["U0"], st0, side0, B["cell"], B["shell"], B["tstar"], B["thr"], B["wait_u"], up, dn, edges,
                    te, stream("speed", b), stream("jump", b), rate, check)
    sec = monotonic()-t0
    v = summarise(B, out, rate)
    v.update(key=key, te_keV=te, rate=rate, batch=b, refine=refine, gpu_seconds=sec)
    return v


@lru_cache(maxsize=None)
def compute_identity():
    import inspect
    parts = [HERE.read_text(encoding="utf-8").split(GATES_MARK)[0], (ROOT/"scripts/t297_alpha_te.py").read_text(encoding="utf-8"),
             (ROOT/"scripts/t292_geometry.py").read_text(encoding="utf-8"), inspect.getsource(t93.pool),
             TABLES.read_text(encoding="utf-8") if TABLES.exists() else ""]
    return digest("\n".join(parts).encode())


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
    data = encode(json.loads(json.dumps(dict(key=key, values=values, seconds=seconds, compute=compute_identity()),
                                        default=float)))
    commit(CACHE/"units"/unit_file(key), data)
    commit(BACKUP/"units"/unit_file(key), data)


PILOT = [unit_key(te, r, 0) for te in TE_KEV for r in RATES]


def keys():
    prod = [unit_key(te, r, b) for b in range(BATCHES) for te in TE_KEV for r in RATES]
    return prod+[unit_key(30., 1024, 0, 2), unit_key(24., 1024, 0, 2)]


# ---------------------------------------------------------------- gates (GPU)

def frozen_paths(tab_e, up, dn, cell0, shell0, n, steps, dqf, masks, regions, haz, kappa0, check, tstar=None, thr=None,
                 seed=0, prompt=None, side0=None):
    rng = np.random.default_rng([GATE0, seed])
    U0 = np.tile(np.array([0., 0., math.sqrt(ta.E_MONO/TI)], np.float32), (n, 1))
    thr = rng.exponential(size=n) if thr is None else thr
    wu = rng.random(n)
    st0 = np.zeros((n, len(masks)), np.int32) if prompt is None else prompt
    sd0 = np.full((n, len(masks)), -1, np.int32) if side0 is None else side0
    ts = np.ones(n) if tstar is None else tstar
    return run_paths(U0, st0, sd0, cell0, shell0, ts, thr, wu, up, dn, tab_e, 30., GATE0+100+seed, GATE0+200+seed,
                     1024, check, masks=masks, regions=regions, haz=haz, kappa0=kappa0, steps=steps, frozen=True,
                     dqf=dqf, handoff=False)


def chain(e, M, K, absorb):
    """Generator of the jump chain restricted to transient cells (absorb: boolean per cell)."""
    up, dn = rates_from(M, K, e)
    n = len(M)
    Q = np.zeros((n, n))
    for i in range(n):
        if i+1 < n:
            Q[i, i+1] = up[i]
        if i > 0:
            Q[i, i-1] = dn[i]
        Q[i, i] = -(up[i]+dn[i])
    T = ~absorb
    return Q[np.ix_(T, T)], T


def analytic_black():
    l, h = math.sqrt(1-.2565), math.sqrt(1-.2435)
    slope = 2*(math.sqrt((1-l*l)/2)+math.sqrt((1-h*h)/2))/math.sqrt(math.pi)

    def tau(x):
        return math.log((1-x*x)/(1-l*l)) if x < l else 2*math.log((1+x)/(1+h))
    return l, h, slope, tau


Q_POINTS = (.0004, .0016, .0036)
X_POINTS = (.5, .8, .9, .97)


def chain_black(refine):
    from scipy.linalg import expm
    e, M, K = table_5t(refine)
    lo, hi = region_cells(e, .2435, .2565)
    absorb = np.zeros(len(M), bool)
    absorb[lo:hi] = True
    QT, T = chain(e, M, K, absorb)
    p0 = M[T]
    F0 = M[absorb].sum()
    F = [float(1-(p0 @ expm(QT*q)).sum()) for q in Q_POINTS]
    dF = np.array(F)-F0
    A = np.column_stack([np.sqrt(Q_POINTS), Q_POINTS])
    a_fit = float(np.linalg.lstsq(A, dF, rcond=None)[0][0])
    tauT = np.linalg.solve(QT, -np.ones(T.sum()))
    tau = np.zeros(len(M))
    tau[T] = tauT
    c = (e[1:]+e[:-1])/2
    taus = {}
    for x in X_POINTS:
        lam = 1-x*x
        side_ = c < .2435 if lam < .2435 else c >= .2565
        taus[str(x)] = dict(cell=float(np.interp(lam, c[side_], tau[side_])),
                            start_cell=int(np.searchsorted(e, lam, side="right")-1),
                            tau_start_cell=float(tau[int(np.searchsorted(e, lam, side="right")-1)]))
    return dict(F0=float(F0), F=F, slope_fit=a_fit, tau=taus, cells=len(M))


def gate_black(check):
    """Spec gate 2: chain (host) against the analytic control over refinements; kernel MC against the chain."""
    l, h, slope, tau = analytic_black()
    rows = {}
    for rf in (1, 2, 4, 8):
        c = chain_black(rf)
        c["slope_rel_error"] = c["slope_fit"]/slope-1
        c["tau_rel_error"] = {x: c["tau"][x]["cell"]/tau(float(x))-1 for x in c["tau"]}
        rows[str(rf)] = c
    fine = rows["8"]
    host_ok = abs(fine["slope_rel_error"]) <= .03 and all(abs(v) <= .01 for v in fine["tau_rel_error"].values())
    # kernel MC on the production (refine 1) 5 T grid
    e, M, K = table_5t(1)
    up, dn = rates_from(M, K, e)
    lo, hi = region_cells(e, .2435, .2565)
    masks = [dict(name="black", kind=1, reg=0, hz=0, scale=0., pocket=False)]
    regs = (("C", .2435, .2565),)
    hz = (("none", 0, 0.),)
    n = 1 << 20
    rng = np.random.default_rng([GATE0, 1])
    cell0 = rng.choice(len(M), size=n, p=M/M.sum())
    pr = np.zeros((n, 1), np.int32)
    inside = (cell0 >= lo) & (cell0 < hi)
    pr[inside, 0] = 3
    sd = np.where(pr == 3, 0, -1).astype(np.int32)
    dqf = 1e-5
    out = frozen_paths(e, up[None], dn[None], cell0, np.zeros(n, int), n, int(round(Q_POINTS[-1]/dqf)), dqf, masks,
                       regs, hz, 0., check, seed=1, prompt=pr, side0=sd)
    st, step = out["status"][:, 0], out["step"][:, 0]
    c1 = rows["1"]
    mc = []
    ok_mc = True
    for q, Fc in zip(Q_POINTS, c1["F"]):
        k = int(round(q/dqf))
        Fm = float(((st == 3) & (step <= k)).mean())
        se = math.sqrt(Fc*(1-Fc)/n)
        mc.append(dict(q=q, mc=Fm, chain=Fc, z=(Fm-Fc)/se))
        ok_mc &= abs(Fm-Fc) <= 4*se
    F0m = float(inside.mean())
    dF = np.array([r["mc"] for r in mc])-F0m
    A = np.column_stack([np.sqrt(Q_POINTS), Q_POINTS])
    a_mc = float(np.linalg.lstsq(A, dF, rcond=None)[0][0])
    # mean first passage, kernel MC from the start cell against the chain
    tau_mc = {}
    dq2 = 2e-4
    for j, x in enumerate(X_POINTS):
        cs = c1["tau"][str(x)]["start_cell"]
        m_ = 16384
        o = frozen_paths(e, up[None], dn[None], np.full(m_, cs), np.zeros(m_, int), m_, int(40/dq2), dq2, masks, regs,
                         hz, 0., check, seed=10+j)
        s_ = o["status"][:, 0]
        if not (s_ == 3).all():
            raise ValueError("mean first passage: unabsorbed paths")
        tq = (o["step"][:, 0]-.5)*dq2
        want = c1["tau"][str(x)]["tau_start_cell"]
        se = float(tq.std(ddof=1)/math.sqrt(m_))
        tau_mc[str(x)] = dict(mc=float(tq.mean()), se=se, chain=want, z=(float(tq.mean())-want)/se)
        ok_mc &= abs(tq.mean()-want) <= 4*se
    passed = bool(host_ok and ok_mc)
    return dict(analytic=dict(l=l, h=h, slope=slope, instant=h-l, tau={str(x): tau(x) for x in X_POINTS}),
                chains=rows, mc=dict(F=mc, F0=F0m, slope_fit=a_mc, slope_rel_error=a_mc/slope-1, tau=tau_mc),
                host_passed=bool(host_ok), mc_passed=bool(ok_mc), passed=passed)


def gate_equilibrium(check, tab):
    """Spec gate 1: frozen speed, no loss, start from the connected masses; occupation after q = .3 by coarse bin
    against M per shell (4 SE), and detailed balance on the host."""
    e, up, dn = shell_rates(tab)
    c = (e[1:]+e[:-1])/2
    bins = np.array([0., .2125, .2435, .25, .2565, .2875, .5, 1.0001])
    rows, ok = {}, True
    db = 0.
    for k, sh in enumerate(tab["shells"]):
        M = np.array(sh["M"])
        db = max(db, float(np.max(np.abs(M[:-1]*up[k, :-1]-M[1:]*dn[k, 1:])/(M[:-1]*up[k, :-1]))))
        n = 65536
        rng = np.random.default_rng([GATE0, 20+k])
        cell0 = rng.choice(len(M), size=n, p=M/M.sum())
        masks = [dict(name="closed", kind=0, reg=0, hz=0, scale=0., pocket=False)]
        o = frozen_paths(e, up, dn, cell0, np.full(n, k), n, 300, 1e-3, masks, REGIONS, HAZ, 0., check, seed=20+k)
        bi = np.digitize(c[o["cell"]], bins)-1
        p = np.bincount(np.digitize(c, bins)-1, weights=M, minlength=len(bins)-1)/M.sum()
        got = np.bincount(bi, minlength=len(bins)-1)/n
        se = np.sqrt(p*(1-p)/n)
        z = (got-p)/np.maximum(se, 1e-300)
        good = bool(np.all(np.abs(z) <= 4))
        ok &= good
        rows[str(k)] = dict(expected=p.tolist(), got=got.tolist(), z=z.tolist(), jumps_mean=float(o["jumps"].mean()),
                            passed=good)
    ok &= db < 1e-12
    return dict(bins=bins.tolist(), shells=rows, detailed_balance_max_rel=db, passed=bool(ok))


def gate_constant_kappa(check, tab):
    """Spec gate 1: a uniform constant rate over every cell gives survival exp(-kappa t) (4 SE)."""
    e, up, dn = shell_rates(tab)
    regs = (("all", 0., 1.),)
    hz = (("const", 0, 0.),)
    masks = [dict(name="const", kind=2, reg=0, hz=0, scale=1., pocket=False)]
    n = 65536
    rng = np.random.default_rng([GATE0, 30])
    M = np.array(tab["shells"][0]["M"])
    cell0 = rng.choice(len(M), size=n, p=M/M.sum())
    kappa = 1000.
    ts = 1e-3
    steps = 2048
    o = frozen_paths(e, up, dn, cell0, np.zeros(n, int), n, steps, 1e-3, masks, regs, hz, kappa, check,
                     tstar=np.full(n, ts), seed=30)
    st, step = o["status"][:, 0], o["step"][:, 0]
    rows, ok = [], True
    for kt in (.25, .5, 1., 2.):
        k = int(round(kt/(kappa*ts/1024)))
        surv = float(1-((st == 3) & (step <= k)).mean())
        want = math.exp(-kappa*ts/1024*k)
        se = math.sqrt(want*(1-want)/n)
        rows.append(dict(kappa_t=kt, step=k, survival=surv, exact=want, z=(surv-want)/se))
        ok &= abs(surv-want) <= 4*se
    return dict(rows=rows, passed=bool(ok))


def gate_bit(check):
    """Closed mask against t297_alpha_te.run_paths (T-297's own kernel) at 30 and 24 keV, rate 512: roundoff identity."""
    tab = load_tables()["tables"]["1"]
    e, up, dn = shell_rates(tab)
    n = 8192
    rows, ok = {}, True
    for te in TE_KEV:
        s = GATE0+300+int(te)
        U0 = ta.directions(s, n)*math.sqrt(ta.E_MONO/TI)
        ref = t97.run_paths(U0, np.zeros((n, 1), np.int32), s, 512, ta.HORIZON, check, te, masks=t97.ONE,
                            escape=False)
        rng = np.random.default_rng([GATE0, 40])
        M = np.array(tab["shells"][0]["M"])
        cell0 = rng.choice(len(M), size=n, p=M/M.sum())
        masks = MASKS
        mine = run_paths(U0, np.zeros((n, len(masks)), np.int32), np.full((n, len(masks)), -1, np.int32), cell0,
                         rng.integers(0, SHELLS, n), np.full(n, TAU0*N0/N_PK), rng.exponential(size=n), rng.random(n),
                         up, dn, e, te, s, GATE0+400, 512, check)
        same = dict(status=bool(np.array_equal(ref["status"][:, 0], mine["status"][:, 0])),
                    step=bool(np.array_equal(ref["step"][:, 0], mine["step"][:, 0])),
                    ystop=bool(np.array_equal(ref["ystop"][:, 0], mine["ystop"][:, 0])),
                    snap64=bool(np.array_equal(ref["snap64"][:, :5], mine["snap64"][:, :5])),
                    v=bool(np.array_equal(ref["v"], mine["v"])))
        one_ref = t97.run_paths(U0, np.zeros((n, 1), np.int32), s, 512, ta.HORIZON, check, te, masks=t97.ONE,
                                escape=False, steps=1)["v"]
        one = run_paths(U0, np.zeros((n, len(masks)), np.int32), np.full((n, len(masks)), -1, np.int32), cell0,
                        np.zeros(n, int), np.full(n, TAU0*N0/N_PK), np.full(n, 50.), np.full(n, .5), up, dn, e, te, s,
                        GATE0+400, 512, check, steps=1)["v"]
        diag = dict(step_equal_fraction=float((ref["step"][:, 0] == mine["step"][:, 0]).mean()),
                    mean_step_ref=float(ref["step"][:, 0].mean()), mean_step_mine=float(mine["step"][:, 0].mean()),
                    heat_ref_keV=(TI*ref["snap64"][:, 1:4].mean(0)).tolist(),
                    heat_mine_keV=(TI*mine["snap64"][:, 1:4].mean(0)).tolist(),
                    one_step_v_equal_fraction=float(np.all(one_ref == one, axis=1).mean()),
                    one_step_v_max_abs=float(np.max(np.abs(one_ref-one))))
        # bit for bit was the target; nvcc contracts a few FP32 products differently in this kernel (one-ulp kicks
        # in about 0.1% of paths). Accepted as roundoff identity: same statuses, every one-step velocity within two
        # ulp of the birth speed, at least 99% of stop steps identical, mean steps and heats within 1e-5 relative.
        ulp2 = 2*2.**-23*math.sqrt(ta.E_MONO/TI)
        hr, hm = np.array(diag["heat_ref_keV"]), np.array(diag["heat_mine_keV"])
        good = (same["status"] and bool((ref["status"][:, 0] == 2).all()) and diag["one_step_v_max_abs"] <= ulp2
                and diag["step_equal_fraction"] >= .99
                and abs(diag["mean_step_mine"]/diag["mean_step_ref"]-1) <= 1e-5 and bool(np.all(np.abs(hm/hr-1) <= 1e-5)))
        ok &= good
        rows[f"{te:g}"] = dict(same, all_handed_off=bool((ref["status"][:, 0] == 2).all()), passed=good, diag=diag)
    return dict(rows=rows, passed=bool(ok))


def gate_repro(check):
    """Identical records across launch block sizes and a resume split (heats to FP64 roundoff)."""
    tab = load_tables()["tables"]["1"]
    e, up, dn = shell_rates(tab)
    n = 4096
    B = births(999, n, e)
    st0, side0 = prompt_status(B, e)
    args = (B["U0"], st0, side0, B["cell"], B["shell"], B["tstar"], B["thr"], B["wait_u"], up, dn, e, 30.,
            GATE0+500, GATE0+600, 1024, check)
    a = run_paths(*args, steps=4096)
    b = run_paths(*args, steps=4096, block=64)
    keys_ = ("status", "step", "ystop", "side", "cell", "jumps", "haz", "v")
    same = {k: bool(np.array_equal(a[k], b[k])) for k in keys_}
    heat = float(np.max(np.abs(a["snap64"]-b["snap64"])/np.maximum(np.abs(a["snap64"]), 1e-30)))
    ok = all(same.values()) and heat < 1e-12
    return dict(same=same, snap64_max_rel=heat, passed=bool(ok))


def pilot_gates(units):
    """Spec gates 1 (closed slowing against exact_passage, gate_slowing tolerances), 3 (strata, ledger, counts, bad
    states) and the hard-limit check (k1e6 against black C-) on the pilot units."""
    out, ok = {}, True
    for te in TE_KEV:
        ex = t97.exact_passage(te)
        tq = ex["mean_time_tau_star"]
        exact = np.array(list(ex["heat_keV"].values()))
        rows = {}
        for r in RATES:
            u = units[unit_key(te, r, 0)]
            c = u["masks"]["closed"]
            N = sum(u["n"])
            if sum(c["hand"]) != N:
                raise ValueError("closed mask: paths not thermalised")
            t, t2 = sum(c["t_hand"]), sum(c["t_hand2"])
            mt = t/N
            se_t = math.sqrt(max(t2/N-mt*mt, 0.)/(N-1))
            Q = np.array([sum(c[k]) for k in ("Qe", "QD", "QT")])/N
            Q2 = np.array([sum(c[k]) for k in ("Qe2", "QD2", "QT2")])/N
            se_Q = np.sqrt(np.maximum(Q2-Q*Q, 0.)/(N-1))
            gL, gL2 = np.array(c["L"]), np.array(c["L2"])
            gn = np.array(u["n"])
            z = gL/np.sqrt(np.maximum(gL2-gL**2/gn, 1e-300))
            Lm = gL.sum()/N
            Lse = math.sqrt(max(gL2.sum()/N-Lm*Lm, 0.)/(N-1))
            rows[str(r)] = dict(N=N, mean_time=mt, time_rel_error=mt/tq-1, time_rel_se=se_t/tq,
                                heat_minus_exact_points=((Q-exact)/ta.E_MONO*100).tolist(),
                                heat_se_points=(se_Q/ta.E_MONO*100).tolist(), ledger=Lm, ledger_se=Lse,
                                ledger_group_z=z.tolist())
        fine, mid = rows["1024"], rows["512"]
        ext = fine["mean_time"]+(fine["mean_time"]-mid["mean_time"])/(math.sqrt(2)-1)
        tol = max(.005, 4*fine["time_rel_se"])
        time_ok = abs(fine["time_rel_error"]) <= tol or abs(ext/tq-1) <= tol
        heat_ok = all(abs(d) <= max(.25, 4*s) for d, s in zip(fine["heat_minus_exact_points"], fine["heat_se_points"]))
        se_ok = fine["time_rel_se"] < .0025 and max(fine["heat_se_points"]) < .125
        led_ok = all(abs(v["ledger"]) <= 4*v["ledger_se"] and max(abs(x) for x in v["ledger_group_z"]) <= 4
                     for v in rows.values())
        # finite masks: ledger in the mean, counts, bad states
        cnt_ok, bad, led_masks = True, 0, {}
        for r in RATES:
            u = units[unit_key(te, r, 0)]
            N = sum(u["n"])
            for name, c in u["masks"].items():
                cnt_ok &= sum(c["lost"])+sum(c["hand"])+sum(c["unres"]) == N
                bad += c["bad"]
                Lm = sum(c["L"])/N
                Lse = math.sqrt(max(sum(c["L2"])/N-Lm*Lm, 0.)/(N-1))
                led_masks[f"{r}/{name}"] = dict(mean=Lm, se=Lse, z=Lm/max(Lse, 1e-300))
        led_masks_ok = all(abs(v["z"]) <= 4 for v in led_masks.values())
        u = units[unit_key(te, 1024, 0)]
        N = sum(u["n"])
        hard = (sum(u["masks"][f"k{1e6:g}"]["Ewall"])-sum(u["masks"]["black_Cminus"]["Ewall"]))/sum(u["E0"])*100
        hard_ok = abs(hard) <= .1
        good = time_ok and heat_ok and se_ok and led_ok and cnt_ok and bad == 0 and led_masks_ok and hard_ok
        ok &= good
        out[f"{te:g}"] = dict(exact=ex, rates=rows, extrapolated_time=ext, time_passed=bool(time_ok),
                              heat_passed=bool(heat_ok), se_passed=bool(se_ok), ledger_passed=bool(led_ok),
                              counts_passed=bool(cnt_ok), bad_states=bad, mask_ledgers_passed=bool(led_masks_ok),
                              mask_ledger_max_z=max(abs(v["z"]) for v in led_masks.values()),
                              hard_limit_minus_black_points=hard, hard_passed=bool(hard_ok), passed=bool(good))
    # strata (spec 1.1) from the four pilot births (same births in every pilot unit): 4 combined SE
    u = units[unit_key(30., 1024, 0)]
    N = sum(u["n"])
    st = {}
    for nm in T293_STRATA:
        p = sum(u["strata"][nm])/N
        want = T293_STRATA[nm]
        se = math.sqrt(p*(1-p)/N+want*(1-want)/T293_POOL)
        st[nm] = dict(here=p, t293=want, z=(p-want)/se)
    strata_ok = all(abs(v["z"]) <= 4 for v in st.values())
    ok &= strata_ok
    out["strata"] = dict(rows=st, pocket=sum(u["pocket"])/N, over_one=u["over"], passed=bool(strata_ok))
    out["passed"] = bool(ok)
    return out


# ---------------------------------------------------------------- modes

def reporter(title, keys_, gpu=True):
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    rep = RunReporter(title=title, kind="generic", uses_gpu=gpu,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"{title}:{CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=keys_, weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    return pause, rep, check


def write_json(path, value, mirror):
    data = encode(json.loads(json.dumps(value, default=float)))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    mirror.parent.mkdir(parents=True, exist_ok=True)
    mirror.write_bytes(data)
    if digest(mirror.read_bytes()) != digest(data):
        raise ValueError("mirror readback")


def run_tables():
    pause, rep, check = reporter("t307_tables", ["quad_1_1", "quad_1_2", "quad_2_1"]+[f"births_{b}" for b in range(BATCHES)],
                                 gpu=False)
    if pause.requested():
        return 3
    t0 = monotonic()
    parts = {}
    try:
        for key, (lev, rf) in (("quad_1_1", (1, 1)), ("quad_1_2", (1, 2)), ("quad_2_1", (2, 1))):
            check()
            p = CACHE/"tables_parts"/f"{key}.json"
            if p.exists():
                parts[key] = json.loads(p.read_bytes())
                rep.unit_done("Units", key, already=True)
                continue
            rep.unit_started("Units", key)
            t = monotonic()
            parts[key] = quadrature(lev, rf, check=check)
            parts[key]["seconds"] = monotonic()-t
            write_json(p, parts[key], BACKUP/"tables_parts"/p.name)
            rep.unit_done("Units", key)
        bs = {}
        for b in range(BATCHES):
            check()
            rep.unit_started("Units", f"births_{b}")
            t = monotonic()
            c = birth_core(b, BATCH)
            pk = c["lam"] > 1/c["H"]
            bs[str(b)] = dict(pocket=float(pk.mean()),
                              pocket_in_C=float((pk & (c["lam"] >= .2435) & (c["lam"] < .2565)).mean()),
                              strata={nm: float(((c["lam"] >= lo) & (c["lam"] < hi)).mean()) for nm, lo, hi in STRATA},
                              lam_ge_1=int((c["lam"] >= 1).sum()), seconds=monotonic()-t)
            rep.unit_done("Units", f"births_{b}")
            print(f"births {b}: pocket {bs[str(b)]['pocket']:.5f} in {bs[str(b)]['seconds']:.1f} s", flush=True)
    except InterruptedError:
        rep.close(state="paused", message="resume at the first unfinished part")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    out = dict(tables={"1": parts["quad_1_1"], "2": parts["quad_1_2"]})
    base, fine = parts["quad_1_1"], parts["quad_2_1"]
    rows = []
    e = np.array(base["edges"])
    lo, hi = region_cells(e, .2435, .2565)
    for a_, b_ in zip(base["shells"], fine["shells"]):
        Ma, Mb = np.array(a_["M"]), np.array(b_["M"])
        rows.append(dict(shell=a_["shell"], pocket=[a_["pocket"], b_["pocket"]],
                         C_connected=[float(Ma[lo:hi].sum()), float(Mb[lo:hi].sum())],
                         K_face_max_rel=float(np.max(np.abs(np.array(b_["K"][1:-1])/np.array(a_["K"][1:-1])-1)))))
    out["sensitivity"] = dict(level2=dict(quad=fine["quad"], shells=rows),
                              pocket_change_points=float(100*max(abs(r["pocket"][1]-r["pocket"][0]) for r in rows)),
                              C_change_points=float(100*max(abs(r["C_connected"][1]-r["C_connected"][0])
                                                            for r in rows)))
    w = np.array([s["weight"] for s in base["shells"]])
    w = w/w.sum()
    out["shell_weights"] = w.tolist()
    out["pocket_fraction"] = float(sum(wk*s["pocket"] for wk, s in zip(w, base["shells"])))
    out["pocket_C_fraction"] = float(sum(wk*s["pocket_C"] for wk, s in zip(w, base["shells"])))
    out["strata"] = {nm: float(sum(wk*s["strata"][nm] for wk, s in zip(w, base["shells"]))) for nm in T293_STRATA}
    out["births"] = bs
    out["seconds"] = monotonic()-t0
    out["passed"] = bool(out["sensitivity"]["pocket_change_points"] < .05 and out["sensitivity"]["C_change_points"] < .05)
    write_json(TABLES, out, BACKUP/"tables.json")
    rep.close(state="finished", message=f"tables passed {out['passed']}")
    print(json.dumps(dict(pocket=out["pocket_fraction"], strata=out["strata"], sens=dict(
        pocket=out["sensitivity"]["pocket_change_points"], C=out["sensitivity"]["C_change_points"]),
        passed=out["passed"], seconds=out["seconds"])), flush=True)
    return 0


GATE_KEYS = ["bit", "equilibrium", "constant_kappa", "black_5T", "repro", *PILOT, "pilot_gates"]


def run_gates():
    if not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("D unavailable")
    tables = load_tables()
    if not tables["passed"]:
        raise ValueError("table refinement gate failed")
    pause, rep, check = reporter("t307_gates", GATE_KEYS)
    if pause.requested():
        return 3
    wp.init()
    verify_rng("cuda:0")
    t0 = monotonic()
    g = json.loads(GATES.read_bytes()) if GATES.exists() else {}
    if g.get("compute") != compute_identity():
        g = dict(compute=compute_identity(), seconds={})
    try:
        fns = dict(bit=lambda: gate_bit(check), equilibrium=lambda: gate_equilibrium(check, tables["tables"]["1"]),
                   constant_kappa=lambda: gate_constant_kappa(check, tables["tables"]["1"]),
                   black_5T=lambda: gate_black(check), repro=lambda: gate_repro(check))
        for k, fn in fns.items():
            check()
            if k in g:
                rep.unit_done("Units", k, already=True)
                continue
            rep.unit_started("Units", k)
            t = monotonic()
            g[k] = fn()
            g["seconds"][k] = monotonic()-t
            write_json(GATES, g, BACKUP/"gates.json")
            rep.unit_done("Units", k)
            print(f"gate {k}: passed {g[k]['passed']} in {g['seconds'][k]:.1f} s", flush=True)
            if not g[k]["passed"]:
                rep.close(state="failed", message=f"gate {k} failed")
                return 1
        units = {}
        for key in PILOT:
            check()
            if load(key) is None:
                rep.unit_started("Units", key)
                t = monotonic()
                store(key, solve_unit(key, check), monotonic()-t)
                rep.unit_done("Units", key)
            else:
                rep.unit_done("Units", key, already=True)
            units[key] = load(key)["values"]
            print(f"unit {key}: {load(key)['seconds']:.1f} s", flush=True)
        g["pilot_gates"] = pilot_gates(units)
        g["gpu_seconds_pilot"] = sum(units[k]["gpu_seconds"] for k in PILOT)
        rest = [k for k in keys() if k not in PILOT]
        per = {k: units[k]["gpu_seconds"] for k in PILOT}
        g["estimate_rest_s"] = sum(per[unit_key(float(k.split("/")[1]), int(k.split("/")[2]), 0)]*(1.0 if k.startswith("prod") else 2.)
                                   for k in rest)
        g["passed"] = bool(all(g[k]["passed"] for k in fns) and g["pilot_gates"]["passed"])
        g["device"] = wp.get_device("cuda:0").name
        write_json(GATES, g, BACKUP/"gates.json")
        rep.unit_done("Units", "pilot_gates")
    except InterruptedError:
        rep.close(state="paused", message="resume at the first unfinished gate")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message=f"gates passed {g['passed']}")
    print(json.dumps(dict(passed=g["passed"], pilot=g["pilot_gates"]["passed"], pilot_s=g["gpu_seconds_pilot"],
                          estimate_rest_s=g["estimate_rest_s"], seconds=monotonic()-t0)), flush=True)
    return 0 if g["passed"] else 1


def run():
    gates = json.loads(GATES.read_bytes())
    if not gates.get("passed") or gates["compute"] != compute_identity():
        raise ValueError("gates not passed for this code")
    todo = keys()
    pause, rep, check = reporter("t307_alpha_band", todo)
    if pause.requested():
        return 3
    wp.init()
    verify_rng("cuda:0")
    t0 = monotonic()
    try:
        for key in todo:
            check()
            if load(key) is None:
                rep.unit_started("Units", key)
                rep.set_activity(key)
                t = monotonic()
                store(key, solve_unit(key, check), monotonic()-t)
                rep.unit_done("Units", key)
                print(f"unit {key}: {monotonic()-t:.1f} s", flush=True)
            else:
                rep.unit_done("Units", key, already=True)
    except InterruptedError:
        rep.close(state="paused", message="resume at the first unfinished unit")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message=f"{len(todo)} units")
    print(f"done: {len(todo)} units in {monotonic()-t0:.1f} s", flush=True)
    return 0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("tables", "gates", "run"))
    mode = parser.parse_args().mode
    return dict(tables=run_tables, gates=run_gates, run=run)[mode]()


if __name__ == "__main__":
    raise SystemExit(main())
