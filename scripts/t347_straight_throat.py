"""T-347. Straight-throat figure-eight (council 18 seat D, entry 1; notes/council18_seat_D.md lines 14-42).

Profile. The T-292 centreline is kept; only b(s) = |B|/5 T on the axis changes. On each of the four straight ends the
field rises from the 3 T leg over L_up = 8 m (T-292's ramp form b = b_lo exp(A F(u)), F' = (8/3) sin^4 pi u, A the log
of the ramp ratio), stays at 25 T on a 2 m straight plateau, and falls to the connector field B_c = 7.5, 10 or 15 T
over L_dn = 6 m that end where the S support starts. The connector (S, arc, S) is uniform B_c and fully curved;
everything before it is straight. The ramps and plateau take the last 8 m of each leg (uniform 3 T legs: 168 m). The
flux tube is T-292's (a = 0.504 in the flux coordinate X; physical radius a/sqrt(b)); the wall is T-293's 1 m tube.

How T-307/T-311 treat the bend: lambda-cell flags and clocks, no followed orbits. Births with lambda > 1/H (no leg
access) die at t = 0; the band C = [.2435, .2565) round 1/b_max = 0.25 carries an orbit-calibrated rate (T-307) or
dwell clock (T-311, thresholds measured on T-292 orbits, faces hard-coded); passing alphas are assumed confined. In
the straight throat the trapped-passing boundary 1/b_pk = 0.2 sits on a straight plateau, so C and its clocks mean
nothing here; instead a new connector well holds alphas with 1/b_pk < lambda < 1/B_c between the plateaus.

Pipeline here.
 1. Tables: T-307's quadrature (masses, conductances, pocket fraction per shell) copied with the leg field as a
    parameter and run on this profile's lines; old parameters return T-307's tables.json bit for bit (gate 2).
 2. Cells in lambda with a face at lambda_f = 1/H_max (H_max the largest access maximum over all quadrature nodes,
    25 T up to roundoff), .0025 wide within .03 of it, .01 elsewhere, up to 1/b_leg.
 3. Connector-trapped births (lambda > 1/H) die at t = 0 (T-307 pocket flag, now the connector well; the followed
    orbits below test that they are lost). A passing alpha whose pitch jump crosses lambda_f upwards dies with
    probability p_split = K_well / K at that face (K_well: conductance of nodes between the plateaus whose leg access
    ends inside the next cell): the jump kernel is T-307's band_step copied, with this split (Philox u2 of the same
    jump draw) and a summed-hazard mask added.
 4. Followed orbits (T-293 tracer, imported): alphas at 3.5 and 1.0 MeV (horizons 1.0 and 3.5 ms, step 0.10 m,
    pitch scattering at fixed energy as T-307 stage 2) in five classes per B_c: connector-trapped births, passing
    births, supply-weighted starts within .005 below and above lambda_f, leg-trapped births. Losses of paths that
    never turned between the plateaus become per-time hazards on the passing, face and leg cells (T-307's
    kappa0 (E/3500)^gamma form, fitted through the two energies); the "orbits" mask carries them on top of the bend.
 5. Slowing-down and heat: T-297's speed update exactly as T-307/T-311 (same births streams and speed/jump Philox
    streams as T-307 batch 0, so every row is paired with T-311's batch 0).

Gates. (1) T-311 production unit 30 keV batch 0 rerun through t311.run_dwell on this script's old-profile tables and
births equals the archived unit field for field, so the T-311 retentions are reproduced to their stored digits.
(2) The builder with T-292's parameters returns g2.axis, T-293's table, T-307's tables.json and T-307's batch-0
births bit for bit; with connectors raised to 25 T the connector well vanishes. (3) Step halving (1024 -> 512 per
tau*) and path-count halving move retention by less than 1 point. (4) The energy ledger closes in the mean for every
mask (T-307's L = E0 - E_stop - sum Q + bias), |z| < 3. Kernel copy: with the split off it equals band_step bit for
bit on frozen paths and to roundoff on full paths (T-311's criterion); with p_split = 1 it equals a black strip on
the cell above the face for paths born below it.

Thermal pilot (best B_c): D and T Maxwellian at 30 keV (T-344's fuel path on this table, D37 plasma n 5e19), zero
field and +120 kV/m linear rotation, to 20 ms; radial spread at 10-20 ms against 0.05 and 0.10 m^2/s.

Streams: births, speed and jumps on T-307's batch-0 streams (paired with T-307/T-311); tracers 3,470,000 + 10 k + e,
tracer start seeds [3,474,000, k], pilot pools 3,474,900 + j, gates 3,479,000 + k; pilot Philox T-293 case 89
(2,938,900-2,938,999 is T-344's numpy block, case 89 is 2,938,9xx in Philox space: disjoint counters).

Modes (Rule W launcher): prep (CPU slot: gate 2, tables, births, tracer starts, pilot pools) | run (GPU slot).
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

SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
from c17_batches import ROOT, MIRROR, digest  # noqa: E402
from t271_paths import philox, uniform, verify_rng  # noqa: E402
import t276_alpha as ta  # noqa: E402
from t276_alpha import interp  # noqa: E402
import t292_geometry as g2  # noqa: E402
import t293_orbits as t93  # noqa: E402
import t297_alpha_te as t97  # noqa: E402
import t307_alpha_band as band  # noqa: E402

HERE = Path(__file__).resolve()
CACHE = ROOT/"logs/t347"
BACKUP = MIRROR/"t347"
OUT = ROOT/"findings/t347_straight_throat.json"
DEVICE = "cuda:0"

RES, FINE, TI, E_REF = band.RES, band.FINE, band.TI, band.E_REF
A = band.A_PLASMA
B_LEG_T, B_PK_T = 3., 25.
BC_T = (7.5, 10., 15.)
CUT_BC = 15.
L_UP, L_PLAT, L_DN = 8., 2., 6.
TE_KEV = (30., 24.)
RATE = 1024
FACE_HALF = .005
NEAR, SP_NEAR, SP_FAR = .03, .0025, .01
STREAM0 = 3_470_000
GATE0 = 3_479_000
CASE_PILOT = 89
PILOT_FIELD = 1.2e5
TR_E = (3500., 1000.)
TR_HORIZON_MS = {3500.: 1.0, 1000.: 3.5}
TR_DT_M = .10
TR_CLASSES = (("conn_trap", 256), ("passing", 256), ("face_pass", 256), ("face_trap", 256), ("leg_trap", 128))
HZ_CLASSES = (("pass", ("passing",)), ("face", ("face_pass", "face_trap")), ("leg", ("leg_trap",)))
CAP_S = 30*60.
PASS_RET, PASS_HI_PTS, FAIL_RET = 88., 10., 85.
OPEN_MIRROR = (84.9, 87.9)
SIDES = {"-1": "unknown", "3": "bend_birth", "4": "bend_scatter", "10": "passing_hazard", "11": "face_hazard",
         "12": "leg_hazard"}
GATES_MARK = "# " + "-"*64 + " device"


# ---------------------------------------------------------------- profile

def profile(bc_t=None):
    """T-292's parameters (bc_t None) or the straight throat with connectors at bc_t tesla."""
    if bc_t is None:
        return dict(name="t292", b_leg=1., b_pk=g2.RM, b_c=g2.RM, l_up=g2.RAMP, l_plat=0., l_dn=0.)
    return dict(name=f"bc{bc_t:g}", b_leg=B_LEG_T/g2.BL, b_pk=B_PK_T/g2.BL, b_c=bc_t/g2.BL, l_up=L_UP, l_plat=L_PLAT,
                l_dn=L_DN)


def layout(p):
    """Per connector side: up-ramp start a0, plateau a1, down-ramp a2, curved connector a3 .. c3, then mirrored c2,
    c1, c0 (end of the down-ramp to the leg)."""
    g = g2.geometry()
    by = {sg["name"]: sg for sg in g["segs"]}
    off = g2.RAMP-(p["l_up"]+p["l_plat"]+p["l_dn"])
    out = {}
    for X in "RL":
        a0 = by[f"ramp_{X}1"]["s0"]+off
        a1 = a0+p["l_up"]
        a2 = a1+p["l_plat"]
        a3 = by[f"S_{X}1"]["s0"]
        c3 = by[f"ramp_{X}2"]["s0"]
        c2 = c3+p["l_dn"]
        c1 = c2+p["l_plat"]
        c0 = c1+p["l_up"]
        out[X] = (a0, a1, a2, a3, c3, c2, c1, c0)
    return out


def leg_length(p):
    return band.LEG_LENGTH()-4*(p["l_up"]+p["l_plat"]+p["l_dn"]-g2.RAMP)


def ramp(sr, L, amp, rising, base):
    """b and four s-derivatives on a ramp of length L and log ratio amp from base (T-292's form, rescaled)."""
    q = g2.RAMP/L
    g = g2.ramp_g(sr*q, rising)
    sc = amp/g2.LN_R
    g = [gk*(sc*q**k) for k, gk in enumerate(g)]
    return [base*x for x in g2.b_from_g(g)]


B_KEYS = ("b", "b1", "b2", "b3", "b4")


def make_axis(p):
    lay = layout(p)
    a_up = math.log(p["b_pk"]/p["b_leg"])
    a_dn = math.log(p["b_pk"]/p["b_c"])

    def fn(s):
        out = g2.axis(s)
        s_, _ = g2.locate(s)
        bb = {k: np.zeros_like(s_) for k in B_KEYS}
        bb["b"][:] = p["b_leg"]

        def put(m, lo, L, amp, rising, base):
            if m.any():
                for k, v in zip(B_KEYS, ramp(s_[m]-lo, L, amp, rising, base)):
                    bb[k][m] = v
        for a0, a1, a2, a3, c3, c2, c1, c0 in lay.values():
            put((s_ >= a0) & (s_ < a1), a0, p["l_up"], a_up, True, p["b_leg"])
            bb["b"][(s_ >= a1) & (s_ < a2)] = p["b_pk"]
            put((s_ >= a2) & (s_ < a3), a2, p["l_dn"], a_dn, False, p["b_c"])
            bb["b"][(s_ >= a3) & (s_ < c3)] = p["b_c"]
            put((s_ >= c3) & (s_ < c2), c3, p["l_dn"], a_dn, True, p["b_c"])
            bb["b"][(s_ >= c2) & (s_ < c1)] = p["b_pk"]
            put((s_ >= c1) & (s_ < c0), c1, p["l_up"], a_up, False, p["b_leg"])
        out.update(bb)
        return out
    return fn


def place(p, s):
    """Location class of axis points: 0 leg, 1 flank (up-ramp and plateau), 2 throat (down-ramp), 3 bend (curved)."""
    s_, _ = g2.locate(s)
    out = np.zeros(len(s_), np.int32)
    for a0, a1, a2, a3, c3, c2, c1, c0 in layout(p).values():
        out[((s_ >= a0) & (s_ < a2)) | ((s_ >= c2) & (s_ < c0))] = 1
        out[((s_ >= a2) & (s_ < a3)) | ((s_ >= c3) & (s_ < c2))] = 2
        out[(s_ >= a3) & (s_ < c3)] = 3
    return out


PLACES = ("leg", "flank", "throat", "bend")


def throat_table(p, ds=.01):
    """T-293 table: regions 1 (R) and 2 (L) from up-ramp start to the far down-ramp end; kind 2 between the
    plateaus (down-ramps and curved connector: turning points there are connector-well bounces), kind 1 on the
    leg-side ramps and plateaus, 0 on the legs. Old parameters give t293.fig8_table's tags."""
    lay = layout(p)
    tot = g2.geometry()["total"]

    def region(s):
        s_, _ = g2.locate(s)
        out = np.zeros(len(s_), np.int32)
        for k, (a0, *_, c0) in enumerate(lay.values()):
            out[(s_ >= a0) & (s_ < c0)] = k+1
        return out

    def kind(s, a):
        pl = place(p, s)
        return np.where(pl >= 2, 2, np.where(pl == 1, 1, 0))
    t = t93.table_from_axis(make_axis(p), tot, ds, region, kind)
    t["conn_len"] = np.array([0.]+[v[7]-v[0] for v in lay.values()])
    return t


# ---------------------------------------------------------------- tables (T-307 quadrature, generalised)

def grids_p(p, ds):
    fn = make_axis(p)
    out = []
    for a0, *_, c0 in layout(p).values():
        s0, s1 = a0, c0
        n = int(round((s1-s0)/ds))
        s = s0+(np.arange(n)+.5)*(s1-s0)/n
        out.append(dict(s=s, ds=(s1-s0)/n, ax=fn(s), s0=s0, s1=s1))
    return out


def edges_p(lam_f, top, refine=1):
    faces = (0., lam_f-NEAR, lam_f, lam_f+NEAR, top)
    sp = (SP_FAR, SP_NEAR, SP_NEAR, SP_FAR)
    e = [0.]
    for k in range(4):
        lo, hi = faces[k], faces[k+1]
        n = int(math.ceil((hi-lo)/sp[k]-1e-9))*refine
        blk = list(lo+(hi-lo)*np.arange(1, n+1)/n)
        blk[-1] = hi
        e += blk
    return np.array(e)


def regions_p(lam_f, top):
    return (("pass", 0., lam_f-FACE_HALF), ("face", lam_f-FACE_HALF, lam_f+FACE_HALF), ("leg", lam_f+FACE_HALF, top))


def quadrature_p(p, level, edges, lam_f=None, check=None, report=print, quad=None):
    """T-307 quadrature on profile p (masses M, conductances K, pocket per shell, normalised to the shell's birth
    weight); with lam_f, the well conductance at that face and p_split. Old parameters: T-307's numbers bit for bit."""
    q = band.QUAD[level] if quad is None else quad
    grids = grids_p(p, q["ds"])
    leg = leg_length(p)
    bl = p["b_leg"]
    xs = band.shell_x(band.SHELLS)
    glx, glw = np.polynomial.legendre.leggauss(q["nr"])
    th = (np.arange(q["nth"])+.5)*2*np.pi/q["nth"]
    st_edges = np.array([lo for _, lo, _ in band.STRATA]+[2.])
    f = None if lam_f is None else int(np.argmin(np.abs(edges-lam_f)))
    out = []
    hmax = 0.
    for k in range(band.SHELLS):
        x0, x1 = xs[k], xs[k+1]
        x = (x0+x1)/2+(x1-x0)/2*glx
        wx = (x1-x0)/2*glw*(1-x*x)**2*A**2/2
        r = A*np.sqrt(x)
        R, T = np.meshgrid(r, th, indexing="ij")
        W = (wx[:, None]*np.full_like(T, 2*np.pi/q["nth"])).ravel()
        X1, X2 = (R*np.cos(T)).ravel(), (R*np.sin(T)).ravel()
        WL = W.sum()*leg/bl
        Wsum = WL
        CM = WL*(1-np.sqrt(1-bl*np.minimum(edges, 1/bl)))
        KK = WL*edges*np.sqrt(np.maximum(1-bl*edges, 0.))
        strata = WL*np.diff(1-np.sqrt(1-bl*np.minimum(st_edges, 1/bl)))
        pocket, pocket_C, conn_w, Kw, hk = 0., 0., 0., 0., 0.
        for gr in grids:
            for c0 in range(0, len(W), 16):
                if check is not None:
                    check()
                sl = slice(c0, c0+16)
                beta, g3 = band.profiles(gr, X1[sl], X2[sl])
                H = band.access_max(beta)
                w = (W[sl, None]*g3*gr["ds"]).ravel()
                b, h = beta.ravel(), H.ravel()
                hk = max(hk, float(h.max()))
                Wsum += w.sum()
                conn_w += w.sum()
                CM += w @ band.cum_mass(b, h, edges)
                ok = edges[None, :] <= 1/h[:, None]
                KK += w @ (edges[None, :]*np.sqrt(np.maximum(1-edges[None, :]*b[:, None], 0.))*ok)
                full = 1-np.sqrt(np.maximum(1-b[:, None]*np.minimum(st_edges[None, :], 1/b[:, None]), 0.))
                strata += w @ np.diff(full, axis=1)
                pk = np.sqrt(np.maximum(1-b/h, 0.))
                pocket += w @ pk
                lo = np.maximum(.2435, 1/h)
                pc = np.where(lo < .2565, np.sqrt(np.maximum(1-b*lo, 0.))-np.sqrt(np.maximum(1-b*.2565, 0.)), 0.)
                pocket_C += w @ pc
                if f is not None:
                    ef, eg = edges[f], edges[f+1]
                    well = (h > b) & (ef <= 1/h) & (1/h < eg)
                    Kw += w @ (ef*np.sqrt(np.maximum(1-ef*b, 0.))*well)
        hmax = max(hmax, hk)
        M = np.diff(CM)/Wsum
        K = KK/Wsum
        K[0] = K[-1] = 0.
        row = dict(shell=k, x_edges=[float(x0), float(x1)], r_edges=[float(A*math.sqrt(x0)), float(A*math.sqrt(x1))],
                   weight=float(Wsum), connector_fraction=float(conn_w/Wsum), M=M.tolist(), K=K.tolist(),
                   pocket=float(pocket/Wsum), pocket_C=float(pocket_C/Wsum),
                   strata=dict(zip([s for s, _, _ in band.STRATA], (strata/Wsum).tolist())), h_max=hk)
        if f is not None:
            row.update(face=f, K_face=float(K[f]), K_well=float(Kw/Wsum), p_split=float(Kw/KK[f]))
        out.append(row)
        report(f"{p['name']} level {level} shell {k}: pocket {pocket/Wsum:.5f}, mass {M.sum():.6f}, "
               f"conn {conn_w/Wsum:.4f}" + ("" if f is None else f", p_split {row['p_split']:.5f}"))
    return dict(level=level, edges=edges.tolist(), quad=q, shells=out, h_max=hmax, profile=p)


def tables_for(p, level=1, check=None, report=print, quad=None):
    """Face at 1/H_max: first pass at 1/b_pk, repeated at 1/H_max when some node exceeds b_pk."""
    top = 1/p["b_leg"]
    lam_f = 1/p["b_pk"]
    for _ in range(3):
        e = edges_p(lam_f, top)
        tab = quadrature_p(p, level, e, lam_f, check, report, quad)
        if tab["h_max"]*lam_f <= 1.:
            break
        lam_f = (1/tab["h_max"])*(1-1e-12)
    tab.update(lam_f=lam_f, top=top)
    w = np.array([s["weight"] for s in tab["shells"]])
    w = w/w.sum()
    tab["shell_weights"] = w.tolist()
    tab["pocket_fraction"] = float(w @ [s["pocket"] for s in tab["shells"]])
    tab["p_split"] = [s["p_split"] for s in tab["shells"]]
    tab["connector_fraction"] = float(w @ [s["connector_fraction"] for s in tab["shells"]])
    return tab


def shell_rates(tab):
    e = np.array(tab["edges"])
    ups, dns = [], []
    for sh in tab["shells"]:
        up, dn = band.rates_from(np.array(sh["M"]), np.array(sh["K"]), e)
        ups.append(up)
        dns.append(dn)
    return e, np.array(ups), np.array(dns)


# ---------------------------------------------------------------- births (T-307 / T-293 copies on profile p)

def pool_p(sp_name, a, n, seed, p):
    """t293_orbits.pool on profile p (rejection bound scaled by the smallest b; old parameters: identical draws)."""
    rng = np.random.default_rng(seed)
    fn = make_axis(p)
    bmin = min(p["b_leg"], p["b_c"])
    tot = g2.geometry()["total"]
    rows = []
    power = 2 if sp_name == "alpha" else 1
    got = 0
    while got < n:
        m = 4*n
        s = rng.uniform(0, tot, m)
        rr = a*np.sqrt(rng.uniform(0, 1, m))
        th = rng.uniform(0, 2*np.pi, m)
        X1, X2 = rr*np.cos(th), rr*np.sin(th)
        mm = g2.metric(s, X1, X2, ax=fn(s))
        w = mm["g3"]*t93.density(rr, a)**power*bmin
        keep = rng.uniform(0, 1.1, m) < w
        if np.any(w > 1.1):
            raise ValueError("rejection bound")
        xi = rng.uniform(-1, 1, m)
        lam = (1-xi*xi)/mm["beta"]
        rows.append(np.stack([s, X1, X2, xi, lam], 1)[keep])
        got += int(keep.sum())
    return np.concatenate(rows)[:n]


def birth_access_p(p, s, X1, X2, beta0, ds=.02):
    grids = grids_p(p, ds)
    H = np.ones(len(s))
    for gr in grids:
        inside = (s >= gr["s0"]) & (s < gr["s1"])
        idx = np.nonzero(inside)[0]
        for c0 in range(0, len(idx), 32):
            ii = idx[c0:c0+32]
            beta, _ = band.profiles(gr, X1[ii], X2[ii])
            left = np.maximum.accumulate(beta, axis=1)
            right = np.maximum.accumulate(beta[:, ::-1], axis=1)[:, ::-1]
            j = np.searchsorted(gr["s"], s[ii])
            lm = np.where(j > 0, left[np.arange(len(ii)), np.maximum(j-1, 0)], 1.)
            rm = np.where(j < beta.shape[1], right[np.arange(len(ii)), np.minimum(j, beta.shape[1]-1)], 1.)
            H[ii] = np.maximum(beta0[ii], np.minimum(lm, rm))
    if p["b_leg"] != 1.:
        out = np.nonzero(~np.any([(s >= gr["s0"]) & (s < gr["s1"]) for gr in grids], axis=0))[0]
        H[out] = np.maximum(beta0[out], p["b_leg"])
    return H


def birth_core_p(p, b, n, check=None):
    path = CACHE/"births"/f"{p['name']}_b{b}_n{n}.npz"
    if path.exists():
        z = np.load(path)
        return {k: z[k] for k in band.BIRTH_KEYS}
    P = pool_p("alpha", A, n, band.stream("host", b), p)
    s, X1, X2, xi, lam = P.T
    beta = g2.metric(s, X1, X2, ax=make_axis(p)(s))["beta"]
    H = birth_access_p(p, s, X1, X2, beta)
    core = dict(s=s, X1=X1, X2=X2, xi=xi, lam=lam, beta=beta, H=H)
    for q in (path, BACKUP/"births"/path.name):
        q.parent.mkdir(parents=True, exist_ok=True)
        np.savez(q, **core)
    return core


def births_p(p, b, edges, n=band.BATCH):
    """band.births on profile p: same streams, cells on these edges, top 1/b_leg."""
    edges = np.asarray(edges)
    hs = band.stream("host", b)
    c = birth_core_p(p, b, n)
    s, X1, X2, lam, H = c["s"], c["X1"], c["X2"], c["lam"], c["H"]
    r = np.hypot(X1, X2)
    pocket = lam > 1/H
    over = int((lam >= 1/p["b_leg"]).sum())
    cell = np.clip(np.searchsorted(edges, lam, side="right")-1, 0, len(edges)-2)
    xr = (r/A)**2
    xs = band.shell_x(band.SHELLS)
    shell = np.clip(np.searchsorted(xs, xr, side="right")-1, 0, band.SHELLS-1)
    nloc = band.N_PK*(1-xr*xr)
    U0 = ta.directions(band.stream("speed", b), n)*math.sqrt(ta.E_MONO/TI)
    rng = np.random.default_rng([hs, 1])
    thr = rng.exponential(size=n)
    wait_u = rng.random(n)
    return dict(c, r=r, pocket=pocket, cell=cell, shell=shell, tstar=band.TAU0*band.N0/nloc, U0=U0, thr=thr,
                wait_u=wait_u, over=over)


# ---------------------------------------------------------------- tracer starts and hazards (host)

def tracer_starts(core, lam_f, seed):
    rng = np.random.default_rng([STREAM0+4000, seed])
    s, X1, X2, xi, lam, beta, H = (core[k] for k in band.BIRTH_KEYS)
    pocket = lam > 1/H
    nrel = np.clip(1-(np.hypot(X1, X2)/A)**4, 0., None)
    phys = dict(conn_trap=pocket, passing=~pocket & (lam < lam_f-FACE_HALF), leg_trap=~pocket & (lam >= lam_f+FACE_HALF))
    rows, labels = [], []
    for name, k in TR_CLASSES:
        if name in phys:
            idx = np.nonzero(phys[name])[0]
            pick = rng.choice(idx, size=k, replace=len(idx) < k)
            rows += [[s[j], X1[j], X2[j], xi[j], lam[j]] for j in pick]
        else:
            lo, hi = (lam_f-FACE_HALF, lam_f) if name == "face_pass" else (lam_f, lam_f+FACE_HALF)
            for _ in range(k):
                lm = rng.uniform(lo, hi)
                ok = (lm*beta < 1) & (lm*H <= 1)
                arg = np.where(ok, 1-lm*beta, 1.)
                w = np.where(ok, lm*np.sqrt(arg)*nrel, 0.)
                j = rng.choice(len(s), p=w/w.sum())
                rows.append([s[j], X1[j], X2[j], math.sqrt(1-lm*beta[j]), lm])
        labels += [name]*k
    return np.array(rows), np.array(labels)


def rate_of(k, n, horizon_s):
    return 0. if k == 0 else -math.log(max(1-k/n, 1e-12))/horizon_s


def hazard_fit(r35, r10):
    """kappa0 (E/3500)^gamma through the two tracer energies; gamma 1 (drift) when one rate is zero."""
    if r35 > 0 and r10 > 0:
        return r35, math.log(r35/r10)/math.log(3.5)
    if r35 > 0:
        return r35, 1.
    if r10 > 0:
        return r10*3.5, 1.
    return 0., 1.


def tracer_summary(res, labels, table, p, horizon_s, v):
    """Per class: losses by horizon, how many turned between the plateaus first, where they leave, and the
    passing-orbit excursion (flux-coordinate radius / a = fraction of the local tube radius)."""
    lab2 = np.repeat(labels, 2)
    ev, st, cnt, kick = res["ev"], res["state"], res["cnt"], res["kick"]
    tw = ev[:, 1]
    lost = (tw >= 0) & (tw <= horizon_s)
    centre = res["status"] == 1
    pl = np.where(centre, place(p, st[:, 0]), -1)
    bend_turn = cnt[:, 1] > 0
    r0 = np.hypot(res["start"][:, 1], res["start"][:, 2])
    lam_end = 2*st[:, 4]*g2.BL/(v*v)
    out = {}
    for name, _ in TR_CLASSES:
        c = lab2 == name
        n = int(c.sum())
        L = lost & c
        row = dict(paths=n, lost=int(L.sum()), lost_fraction=float(L.sum()/n),
                   lost_after_well_turn=int((L & bend_turn).sum()), lost_no_well_turn=int((L & ~bend_turn).sum()),
                   where={nm: int((L & (pl == k)).sum()) for k, nm in enumerate(PLACES)} | {
                       "envelope_only": int((L & (pl < 0)).sum())},
                   median_loss_ms=float(np.median(tw[L])*1e3) if L.any() else None,
                   p90_loss_ms=float(np.quantile(tw[L], .9)*1e3) if L.any() else None,
                   well_turn_fraction=float((bend_turn & c).sum()/n),
                   survivors_lam_end_below_face=int((~lost & c & (lam_end < 1/p["b_pk"])).sum()),
                   max_energy_drift=float(ev[c, 6].max()), bad=int((res["status"][c] == 2).sum()))
        tr = kick[c, 0]
        if tr.sum() > 0:
            per = np.sqrt(np.where(tr > 0, kick[c, 2]/np.maximum(tr, 1), 0.))
            row["transits"] = int(tr.sum())
            row["rms_dr_per_transit_over_a"] = float(math.sqrt(kick[c, 2].sum()/tr.sum())/A)
            row["p95_path_rms_dr_over_a"] = float(np.quantile(per[tr > 0], .95)/A)
        exc = (ev[c, 8]-r0[c])/A
        row["max_excursion_over_a"] = dict(median=float(np.median(exc)), p95=float(np.quantile(exc, .95)),
                                           max=float(exc.max()))
        out[name] = row
    return out


def hazards_from(trs):
    """(kappa0, gamma) per hazard region from the no-well-turn losses of its classes at the two energies."""
    out = []
    for hz, classes in HZ_CLASSES:
        rates = {}
        for E in TR_E:
            t = trs[f"{E:g}"]
            k = sum(t["classes"][c]["lost_no_well_turn"] for c in classes)
            n = sum(t["classes"][c]["paths"] for c in classes)
            rates[E] = rate_of(k, n, t["horizon_s"])
        k0, gam = hazard_fit(rates[3500.], rates[1000.])
        out.append(dict(name=hz, rate_3500=rates[3500.], rate_1000=rates[1000.], kappa0=k0, gamma=gam))
    return out


# ---------------------------------------------------------------- unit summaries (host)

def gsum(gi, x, G):
    return np.bincount(gi, weights=np.asarray(x, float), minlength=G).tolist()


def summ(B, out, rate, masks):
    n = len(B["cell"])
    G = n//band.GROUP
    gi = np.arange(n)//band.GROUP
    U32 = np.asarray(B["U0"], np.float32).astype(float)
    E0 = TI*np.sum(U32*U32, axis=1)
    yend = np.sum(out["v"]**2, axis=1)
    res = dict(n=gsum(gi, np.ones(n), G), E0=gsum(gi, E0, G), pocket=gsum(gi, B["pocket"], G), over=int(B["over"]),
               jumps_mean=float(out["jumps"].mean()), steps_run=int(out["steps_run"]), masks={})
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
        side = out["side"][:, k]
        res["masks"][mk["name"]] = dict(
            lost=gsum(gi, lost, G), prompt=gsum(gi, prompt, G), hand=gsum(gi, hand, G), unres=gsum(gi, unres, G),
            Ewall=gsum(gi, Ewall, G), Ewall_hi=gsum(gi, np.where(Ewall >= 1000., Ewall, 0.), G),
            Qe=gsum(gi, Q[:, 0], G), QD=gsum(gi, Q[:, 1], G), QT=gsum(gi, Q[:, 2], G),
            L=gsum(gi, L, G), L2=gsum(gi, L*L, G),
            side_n={c: int((lost & (side == int(c))).sum()) for c in SIDES},
            side_E={c: float(Ewall[lost & (side == int(c))].sum()) for c in SIDES},
            loss_E_hist=np.histogram(TI*ys[lost & ~prompt], bins=band.E_BINS)[0].tolist(),
            bad=int((~np.isfinite(L)).sum()+(~np.isfinite(Ewall)).sum()))
    return res


def stats(v, mask, sl=None):
    sl = slice(None) if sl is None else sl
    E0 = np.array(v["E0"])[sl]
    r = v["masks"][mask]
    Ew = np.array(r["Ewall"])[sl]
    G = len(E0)
    fg = 1-Ew/E0
    n = np.array(v["n"])[sl].sum()
    L, L2 = np.array(r["L"])[sl].sum(), np.array(r["L2"])[sl].sum()
    Lm = L/n
    Lse = math.sqrt(max(L2/n-Lm*Lm, 0.)/(n-1))
    row = dict(groups=G, births=int(n), retained=float(100*(1-Ew.sum()/E0.sum())),
               se=float(100*fg.std(ddof=1)/math.sqrt(G)), hi_points=float(100*np.array(r["Ewall_hi"])[sl].sum()/E0.sum()),
               lost_fraction=float(np.array(r["lost"])[sl].sum()/n), prompt_fraction=float(np.array(r["prompt"])[sl].sum()/n),
               ledger_keV=float(Lm), ledger_se=float(Lse), ledger_z=float(Lm/Lse) if Lse > 0 else 0.,
               heat={b: float(np.array(r[f])[sl].sum()/E0.sum()) for b, f in (("e", "Qe"), ("D", "QD"), ("T", "QT"))})
    row["hw95"] = 1.96*row["se"]
    if sl == slice(None):
        row["where_points"] = {SIDES[c]: float(100*r["side_E"][c]/E0.sum()) for c in SIDES}
    return row


# ---------------------------------------------------------------- masks

def mk(name, kind=0, reg=0, hz=0, scale=0., pocket=True, split=0, hset=0):
    return dict(name=name, kind=kind, reg=reg, hz=hz, scale=float(scale), pocket=pocket, split=split, set=hset)


MASKS = [mk("closed", pocket=False), mk("pockets"), mk("bend", split=1), mk("orbits", kind=3, scale=1., split=1, hset=7)]
MAIN = "orbits"


# ---------------------------------------------------------------- device (band_step copied; split and summed hazards added)

@wp.kernel
def throat_step(vs: wp.array(dtype=wp.vec3), status: wp.array2d(dtype=int), step_at: wp.array2d(dtype=int),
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
                rnorm: float, sign: float, handoff: int, yh: float, ulim2: float, frozen: int, dqf: wp.float64,
                sf: int, psplit: wp.array(dtype=wp.float64), mk_split: wp.array(dtype=int),
                mk_set: wp.array(dtype=int)):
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
                    for mm in range(M):
                        if status[i, mm] == 0 and mk_kind[mm] == 3 and ((mk_set[mm] >> kk) & 1) == 1:
                            tot = wp.float64(0.0)
                            for k2 in range(NH):
                                if ((mk_set[mm] >> k2) & 1) == 1:
                                    tot = tot+haz[i, k2]
                            if mk_scale[mm]*tot >= th:
                                status[i, mm] = 3
                                side_at[i, mm] = 10+kk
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
                if c == sf-1 and nc == sf:
                    if wp.float64(uniform(u2)) < psplit[sh]:
                        for mm in range(M):
                            if status[i, mm] == 0 and mk_split[mm] == 1:
                                status[i, mm] = 3
                                side_at[i, mm] = 4
                                bits = bits | (1 << mm)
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


def run_throat(U0, status0, side0, cell0, shell0, tstar0, thr0, wait_u, rup, rdn, edges, te, speed, jstream, rate,
               check, *, masks, regions, haz, kappa0, psplit, sf, horizon=ta.HORIZON, steps=None, frozen=False,
               dqf=0., handoff=True, block=ta.BLOCK, device=DEVICE):
    """band.run_paths with the split face sf (cell index of the first cell above lambda_f), p_split per shell and
    summed-hazard masks (kind 3, hazard bit set)."""
    if FINE % rate:
        raise ValueError("rate must divide the fine grid")
    n, M = len(U0), len(masks)
    if M > 30:
        raise ValueError("mask bits")
    agg, per = t97.tables_te(te)
    tab = wp.array(agg, dtype=wp.vec3, device=device)
    te2, td2, tt2 = (wp.array(per[j], dtype=wp.vec3, device=device) for j in range(3))
    edges = np.asarray(edges)
    rl, rh = zip(*[band.region_cells(edges, lo, hi) for _, lo, hi in regions])
    ia = lambda x: wp.array(np.asarray(x, np.int32), dtype=int, device=device)  # noqa: E731
    fa = lambda x: wp.array(np.asarray(x, np.float64), dtype=wp.float64, device=device)  # noqa: E731
    reg_lo, reg_hi = ia(rl), ia(rh)
    hz_reg, hz_gam = ia([h[1] for h in haz]), fa([h[2] for h in haz])
    hz_k0 = fa([kappa0]*len(haz)) if np.ndim(kappa0) == 0 else fa(kappa0)
    mk_kind, mk_reg, mk_hz = ia([x["kind"] for x in masks]), ia([x["reg"] for x in masks]), ia([x["hz"] for x in masks])
    mk_scale = fa([x["scale"] for x in masks])
    mk_split, mk_set = ia([x.get("split", 0) for x in masks]), ia([x.get("set", 0) for x in masks])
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
    side_init = np.full((n, len(regions)), -1, np.int32)
    for r_, (lo, hi) in enumerate(zip(rl, rh)):
        side_init[(np.asarray(cell0) >= lo) & (np.asarray(cell0) < hi), r_] = 0
    side = ia(side_init)
    ts = fa(tstar0)
    up, dn = fa(rup), fa(rdn)
    ps = fa(psplit)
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
        wp.launch(throat_step, dim=n, inputs=[vs, status, step_at, ystop, side_at, base64, snap64, fatal, cell, wait,
                                              jumps, hz, thr, side, shell, ts, up, dn, reg_lo, reg_hi, len(regions),
                                              hz_reg, hz_gam, hz_k0, len(haz), mk_kind, mk_reg, mk_hz, mk_scale, M,
                                              tab, te2, td2, tt2, speed, jstream, st0, min(block, total-st0), m,
                                              1./rate, 1./math.sqrt(m), 1., int(handoff), float(ta.Y_H),
                                              float(ta.ULIM**2), int(frozen), wp.float64(dqf), int(sf), ps, mk_split,
                                              mk_set], device=device)
        done = st0+min(block, total-st0)
    wp.synchronize_device(device)
    out = dict(v=vs.numpy().astype(float), status=status.numpy(), step=step_at.numpy(), ystop=ystop.numpy(),
               side=side_at.numpy(), base64=base64.numpy(), snap64=snap64.numpy(), fatal=fatal.numpy(),
               cell=cell.numpy(), jumps=jumps.numpy(), haz=hz.numpy(), steps_run=done)
    if out["fatal"].any():
        raise ValueError(f"fatal paths: {int((out['fatal'] != 0).sum())}")
    return out


# ---------------------------------------------------------------- records

def write_json(path, value, mirror):
    band.write_json(path, json.loads(json.dumps(value, default=lambda o: o.tolist() if hasattr(o, "tolist")
                                                else float(o))), mirror)


def load_json(path):
    return json.loads(path.read_bytes()) if path.exists() else None


@lru_cache(maxsize=None)
def identity():
    names = ("t347_straight_throat.py", "t307_alpha_band.py", "t311_alpha_dwell.py", "t293_orbits.py",
             "t292_geometry.py", "t297_alpha_te.py", "t276_alpha.py", "t344_ash_sieve.py", "t309_resonance.py",
             "t323_tracer.py", "t306_efield.py")
    return digest(b"".join((SCRIPTS/f).read_bytes() for f in names))


def reporter(title, keys_, gpu):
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


def pieces(prefix):
    d = CACHE/prefix
    d.mkdir(parents=True, exist_ok=True)
    return d


# ---------------------------------------------------------------- prep (CPU)

def gate2_axis():
    g = g2.geometry()
    bounds = np.array([sg["s0"] for sg in g["segs"]]+[g["total"]])
    s = np.unique(np.r_[np.linspace(0., g["total"], 400001), bounds, bounds-1e-9, bounds+1e-9])
    s = s[(s >= 0) & (s < g["total"])]
    mine, ref = make_axis(profile())(s), g2.axis(s)
    bad = {k: int(np.sum(mine[k] != ref[k])) for k in g2.AXIS_KEYS}
    return dict(points=int(len(s)), mismatches=bad, bitwise=bool(all(v == 0 for v in bad.values())))


def gate2_table():
    mine, ref = throat_table(profile()), t93.fig8_table()
    eq = {k: bool(np.array_equal(mine[k], ref[k])) for k in ("val", "der", "reg", "kind")}
    eq["n"] = mine["n"] == ref["n"] and mine["ds"] == ref["ds"] and mine["total"] == ref["total"]
    cl = float(np.max(np.abs(mine["conn_len"]-ref["conn_len"])))
    return dict(equal=eq, conn_len_max_diff_m=cl, bitwise=bool(all(eq.values()) and cl < 1e-9))


def gate2_quad(check):
    ref = json.loads(band.TABLES.read_bytes())["tables"]["1"]
    mine = quadrature_p(profile(), 1, band.cell_edges(1), None, check)
    mine = json.loads(json.dumps(mine, default=float))
    rows = []
    for a_, b_ in zip(mine["shells"], ref["shells"]):
        rows.append({k: a_[k] == b_[k] for k in ("M", "K", "pocket", "pocket_C", "weight", "connector_fraction",
                                                 "strata", "x_edges", "r_edges")})
    ok = mine["edges"] == ref["edges"] and all(all(r.values()) for r in rows)
    return dict(shells=rows, edges_equal=mine["edges"] == ref["edges"], bitwise=bool(ok)), mine


def gate2_births():
    mine = birth_core_p(profile(), 0, band.BATCH)
    z = np.load(band.CACHE/"births"/f"b0_n{band.BATCH}.npz")
    eq = {k: bool(np.array_equal(mine[k], z[k])) for k in band.BIRTH_KEYS}
    return dict(equal=eq, bitwise=bool(all(eq.values())))


def prep():
    keys = ["gate2_axis", "gate2_table", "gate2_quad", "gate2_births", "raised"]+[f"tables_{bc:g}" for bc in BC_T] + \
        [f"sens_{bc:g}" for bc in BC_T]+[f"births_{bc:g}" for bc in BC_T]+[f"pools_{bc:g}" for bc in BC_T]+["write"]
    pause, rep, check = reporter("t347_prep", keys, gpu=False)
    if pause.requested():
        return 3
    if not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("D unavailable")
    d = pieces("prep")
    t0 = monotonic()

    def piece(key, fn):
        check()
        path = d/f"{key}.json"
        got = load_json(path)
        if got is not None and got.get("identity") == identity():
            rep.unit_done("Units", key, already=True)
            return got["value"]
        rep.unit_started("Units", key)
        t = monotonic()
        val = fn()
        write_json(path, dict(identity=identity(), seconds=monotonic()-t, value=val), BACKUP/"prep"/path.name)
        rep.unit_done("Units", key)
        print(f"{key}: {monotonic()-t:.1f} s", flush=True)
        return val
    try:
        doc = dict(test="T-347 prep")
        doc["gate2_axis"] = piece("gate2_axis", gate2_axis)
        doc["gate2_table"] = piece("gate2_table", gate2_table)

        def quad_old():
            g, mine = gate2_quad(check)
            return dict(gate=g, table=mine)
        q = piece("gate2_quad", quad_old)
        doc["gate2_quad"] = q["gate"]
        doc["gate2_births"] = piece("gate2_births", gate2_births)

        def raised():
            p = dict(profile(B_PK_T), name="raised")
            tab = quadrature_p(p, 1, edges_p(1/p["b_pk"], 1/p["b_leg"]), None, check)
            w = np.array([s["weight"] for s in tab["shells"]])
            w = w/w.sum()
            return dict(pocket_fraction=float(w @ [s["pocket"] for s in tab["shells"]]), h_max=tab["h_max"],
                        t307_pocket_fraction=json.loads(band.TABLES.read_bytes())["pocket_fraction"])
        doc["raised"] = piece("raised", raised)
        for bc in BC_T:
            p = profile(bc)
            tab = piece(f"tables_{bc:g}", lambda p=p: tables_for(p, 1, check))
            doc[f"tables_{bc:g}"] = {k: tab[k] for k in ("lam_f", "top", "h_max", "pocket_fraction", "p_split",
                                                         "connector_fraction", "shell_weights")}

            def sens(p=p, tab=tab):
                e = np.array(tab["edges"])
                t2 = quadrature_p(p, 2, e, tab["lam_f"], check)
                w = np.array(tab["shell_weights"])
                return dict(pocket_level2=float(w @ [s["pocket"] for s in t2["shells"]]),
                            p_split_level2=[s["p_split"] for s in t2["shells"]],
                            pocket_change_points=float(100*abs(w @ [s["pocket"] for s in t2["shells"]]-tab["pocket_fraction"])),
                            K_face_rel=[float(s2["K_face"]/s1["K_face"]-1) for s1, s2 in zip(tab["shells"], t2["shells"])])
            doc[f"sens_{bc:g}"] = piece(f"sens_{bc:g}", sens)

            def births(p=p, tab=tab):
                c = birth_core_p(p, 0, band.BATCH)
                pk = c["lam"] > 1/c["H"]
                S, lab = tracer_starts(c, tab["lam_f"], BC_T.index(bc))
                for q in (d, BACKUP/"prep"):
                    q.mkdir(parents=True, exist_ok=True)
                    np.savez(q/f"starts_{p['name']}.npz", S=S, labels=lab)
                return dict(pocket=float(pk.mean()), over=int((c["lam"] >= 1/p["b_leg"]).sum()),
                            lam_f=tab["lam_f"], starts=int(len(S)),
                            place_share={nm: float((place(p, c["s"]) == k).mean()) for k, nm in enumerate(PLACES)},
                            pocket_by_place={nm: float((pk & (place(p, c["s"]) == k)).sum()/max(pk.sum(), 1))
                                             for k, nm in enumerate(PLACES)})
            doc[f"births_{bc:g}"] = piece(f"births_{bc:g}", births)

            def pools(p=p):
                import t309_resonance as t9
                import t344_ash_sieve as t44
                out = {}
                for j, sp in enumerate(("D", "T")):
                    P = pool_p(sp, A, t93.POOL_N, STREAM0+4900+j, p)
                    probs, S, labels = t93.stratify(P, t44.alloc(t44.FUEL_SCALE), STREAM0+4910+j)
                    q, eT = t9.energies(len(S), STREAM0+4920+j)
                    np.savez(d/f"pool_{p['name']}_{sp}.npz", S=S, labels=labels, q=q, eT=eT)
                    out[sp] = dict(probs=probs, n=int(len(S)))
                return out
            doc[f"pools_{bc:g}"] = piece(f"pools_{bc:g}", pools)
        doc["gate2_passed"] = bool(doc["gate2_axis"]["bitwise"] and doc["gate2_table"]["bitwise"] and
                                   doc["gate2_quad"]["bitwise"] and doc["gate2_births"]["bitwise"])
        doc["seconds"] = monotonic()-t0
        write_json(CACHE/"prep.json", doc, BACKUP/"prep.json")
        rep.unit_done("Units", "write")
    except InterruptedError:
        rep.close(state="paused", message="resume at the first unfinished piece")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message=f"gate 2 {doc['gate2_passed']}")
    print(json.dumps({k: v for k, v in doc.items() if k.startswith(("gate2", "raised", "tables", "sens", "births"))},
                     default=float), flush=True)
    return 0


def prep_table(name):
    if name == "t292":
        return load_json(CACHE/"prep"/"gate2_quad.json")["value"]["table"]
    bc = float(name[2:])
    return load_json(CACHE/"prep"/f"tables_{bc:g}.json")["value"]


# ---------------------------------------------------------------- GPU stages

def gate1(check):
    """T-311 unit prod/30/1024/0 through t311.run_dwell on this script's old-profile tables and births."""
    import t311_alpha_dwell as dw
    tab = prep_table("t292")
    edges, up, dn = band.shell_rates(tab)
    B = births_p(profile(), 0, edges)
    out = dw.run_dwell(B, 0, edges, up, dn, 30., 1024, check)
    v = json.loads(json.dumps(dw.summarise(B, out, 1024), default=float))
    ref = json.loads((dw.CACHE/"units"/"prod_30_1024_0.json").read_bytes())["values"]
    skip = ("key", "te_keV", "rate", "batch", "gpu_seconds")
    diff = sorted(k for k in set(ref) | set(v) if k not in skip and ref.get(k) != v.get(k))
    ref1 = json.loads((dw.CACHE/"units"/"prod_30_1024_1.json").read_bytes())["values"]
    arch = json.loads((ROOT/"findings/t311_alpha_dwell.json").read_bytes())["results"]["30"]
    rows = {}
    import t307_score as s7
    units = {"a": dict(values=v), "b": dict(values=ref1)}
    for name in ("cum", "walk", "reset", "reset_redraw", "closed", "pockets"):
        fg = s7.mask_stats(units, ["a", "b"], name)["f_g"]
        rows[name] = dict(mine=100*fg, archived=100*arch[name]["f_g"], equal=bool(fg == arch[name]["f_g"]))
    return dict(unit_fields_differing=diff, unit_identical=not diff, retention_30keV=rows,
                passed=bool(not diff and all(r["equal"] for r in rows.values())))


def compare(a, ka, b_, kb):
    sa, sb = a["status"][:, ka], b_["status"][:, kb]
    pa, pb = a["step"][:, ka], b_["step"][:, kb]
    ya, yb = a["ystop"][:, ka], b_["ystop"][:, kb]
    xa, xb = a["snap64"][:, 5*ka:5*ka+5], b_["snap64"][:, 5*kb:5*kb+5]
    same = (sa == sb) & (pa == pb)
    bit = same & (ya == yb) & np.all(xa == xb, axis=1)
    Ea = np.where(sa == 3, ya.astype(float), 0.).sum()
    Eb = np.where(sb == 3, yb.astype(float), 0.).sum()
    E0 = len(sa)*ta.E_MONO/TI
    return dict(paths=len(sa), same_status_step=float(same.mean()), same_status=float((sa == sb).mean()),
                bitwise=float(bit.mean()), lost_a=int((sa == 3).sum()), lost_b=int((sb == 3).sum()),
                f_g_diff_points=float(100*(Ea-Eb)/E0))


def gate_kernel(check, name):
    """throat_step against band_step on this profile's tables (split off), and split p = 1 against a black cell."""
    tab = prep_table(name)
    e, up, dn = shell_rates(tab)
    lam_f, top = tab["lam_f"], tab["top"]
    f = int(np.argmin(np.abs(e-lam_f)))
    regs = regions_p(lam_f, top)+(("cellf", e[f], e[f+1]),)
    haz = (("pass", 0, 1.), ("face", 1, 1.), ("leg", 2, 1.))
    k0 = [band.KAPPA0, band.KAPPA0, band.KAPPA0]
    ref_masks = [dict(name="closed", kind=0, reg=0, hz=0, scale=0., pocket=False),
                 dict(name="pockets", kind=0, reg=0, hz=0, scale=0., pocket=True),
                 dict(name="black_face", kind=1, reg=1, hz=0, scale=0., pocket=True),
                 dict(name="k_pass", kind=2, reg=0, hz=0, scale=1., pocket=True),
                 dict(name="k_face", kind=2, reg=1, hz=1, scale=1., pocket=True)]
    mine_masks = ref_masks+[mk("sum3", kind=3, scale=1., split=1, hset=7)]
    n = 16384
    rng = np.random.default_rng([GATE0, 1])
    M0 = np.array(tab["shells"][0]["M"])
    cell0 = rng.choice(len(M0), size=n, p=M0/M0.sum())
    shell0 = rng.integers(0, band.SHELLS, n)
    U0 = np.tile(np.array([0., 0., math.sqrt(ta.E_MONO/TI)], np.float32), (n, 1))
    thr = rng.exponential(size=n)
    wu = rng.random(n)
    zero_split = np.zeros(band.SHELLS)
    st_r, sd_r = np.zeros((n, len(ref_masks)), np.int32), np.full((n, len(ref_masks)), -1, np.int32)
    st_m, sd_m = np.zeros((n, len(mine_masks)), np.int32), np.full((n, len(mine_masks)), -1, np.int32)
    fz = dict(steps=4096, frozen=True, dqf=1e-3, handoff=False)
    args = (U0, None, None, cell0, shell0, np.ones(n), thr, wu, up, dn, e, 30., GATE0+100, GATE0+200, 1024, check)

    def ref_run(st, sd, **kw):
        a = list(args)
        a[1], a[2] = st, sd
        return band.run_paths(*a, masks=ref_masks, regions=regs, haz=haz, kappa0=k0, **kw)

    def my_run(st, sd, masks, ps, **kw):
        a = list(args)
        a[1], a[2] = st, sd
        return run_throat(*a, masks=masks, regions=regs, haz=haz, kappa0=k0, psplit=ps, sf=f, **kw)
    rf = ref_run(st_r, sd_r, **fz)
    mf = my_run(st_m, sd_m, mine_masks, zero_split, **fz)
    frozen = {x["name"]: compare(rf, k, mf, k) for k, x in enumerate(ref_masks)}
    ok_frozen = all(r["bitwise"] == 1. for r in frozen.values()) and frozen["k_pass"]["lost_a"] > 0
    # split p = 1 against a black cell above the face, paths born below the face
    below = cell0 < f
    one = np.ones(band.SHELLS)
    bm = [dict(name="black_cellf", kind=1, reg=3, hz=0, scale=0., pocket=False)]
    sm = [mk("split1", pocket=False, split=1)]
    a1 = list(args)
    a1[1], a1[2] = np.zeros((n, 1), np.int32), np.full((n, 1), -1, np.int32)
    rb = band.run_paths(*a1, masks=bm, regions=regs, haz=haz, kappa0=k0, **fz)
    ms = run_throat(*a1, masks=sm, regions=regs, haz=haz, kappa0=k0, psplit=one, sf=f, **fz)
    sp = compare(dict((k, v[below]) for k, v in rb.items() if isinstance(v, np.ndarray) and len(v) == n), 0,
                 dict((k, v[below]) for k, v in ms.items() if isinstance(v, np.ndarray) and len(v) == n), 0)
    ok_split = sp["same_status_step"] == 1. and sp["lost_a"] > 0
    # full paths (speed on): roundoff identity as T-311
    rfull = ref_run(st_r, sd_r)
    mfull = my_run(st_m, sd_m, mine_masks, zero_split)
    full = {x["name"]: compare(rfull, k, mfull, k) for k, x in enumerate(ref_masks)}
    ok_full = all(r["same_status"] >= .999 and abs(r["f_g_diff_points"]) <= .01 for r in full.values()) and \
        full["closed"]["same_status_step"] >= .99
    return dict(profile=name, face=f, frozen=frozen, frozen_bitwise=bool(ok_frozen), split_vs_black=sp,
                split_ok=bool(ok_split), full=full, full_bitwise=bool(all(r["bitwise"] == 1. for r in full.values())),
                full_roundoff=bool(ok_full), passed=bool(ok_frozen and ok_split and ok_full))


def run_tracers(name, check, clock):
    """Followed orbits for one profile at the two energies, side by side on two CUDA streams."""
    import t307_calibrate as cal
    p = profile(float(name[2:]))
    table = throat_table(p)
    z = np.load(CACHE/"prep"/f"starts_{name}.npz")
    S, labels = z["S"], z["labels"]
    k = BC_T.index(float(name[2:]))
    trs = []
    for ei, E in enumerate(TR_E):
        sp = cal.species_at(E)
        rows = t93.paired_states(table, sp, S)
        tr = t93.Tracer(table, sp, rows, a=A, Ea=0., dt_m=TR_DT_M, nu_on=True, nu_mode=0, nu_pk=sp["nu_pk"],
                        stream=STREAM0+10*k+ei)
        trs.append(dict(tr=tr, E=E, sp=sp, left=int(math.ceil(TR_HORIZON_MS[E]*1e-3/tr.dt))))
    streams = [wp.Stream(DEVICE) for _ in trs]
    t_prev = monotonic()
    while any(x["left"] for x in trs):
        for x, st in zip(trs, streams):
            if x["left"]:
                kk = min(1024, x["left"])
                with wp.ScopedStream(st, sync_enter=False):
                    wp.launch(t93.push, dim=x["tr"].n, inputs=[
                        x["tr"].st, x["tr"].tt, x["tr"].status, x["tr"].ev, x["tr"].cnt, x["tr"].kick, x["tr"].conn,
                        x["tr"].snap, x["tr"].snapk, x["tr"].lim, x["tr"].tv, x["tr"].td, x["tr"].reg, x["tr"].kind,
                        x["tr"].conn_len, table["n"], wp.float64(table["ds"]), wp.float64(table["total"]),
                        x["tr"].snap_dev, len(x["tr"].snap_t), wp.float64(g2.BL), wp.float64(x["sp"]["qm"]),
                        wp.float64(0.), wp.float64(A), wp.float64(x["tr"].hs), wp.float64(x["tr"].hX),
                        wp.float64(x["tr"].dt), wp.float64(x["tr"].nu_pk), 0, wp.float64(x["tr"].xi_exit),
                        wp.float64(t93.LAM_LO), wp.float64(t93.LAM_HI), wp.float64(t93.WALL), x["tr"].stream,
                        x["tr"].fac, x["tr"].steps, kk], device=DEVICE)
                x["tr"].steps += kk
                x["left"] -= kk
        wp.synchronize_device(DEVICE)
        now = monotonic()
        clock.add(now-t_prev)
        t_prev = now
        check()
    out = dict(profile=name, lam_f=float(prep_table(name)["lam_f"]))
    for x in trs:
        res = x["tr"].read()
        hz = TR_HORIZON_MS[x["E"]]*1e-3
        out[f"{x['E']:g}"] = dict(E_keV=x["E"], nu_pk=x["sp"]["nu_pk"], horizon_s=hz, dt_s=x["tr"].dt,
                                  steps=x["tr"].steps,
                                  classes=tracer_summary(res, labels, table, p, hz, x["sp"]["v"]))
        np.savez_compressed(pieces("tracers")/f"{name}_E{x['E']:g}.npz", ev=res["ev"], cnt=res["cnt"],
                            kick=res["kick"], state=res["state"], status=res["status"], start=res["start"])
    out["hazards"] = hazards_from(out)
    return out


def chain_unit(name, te, check, hazards, rate=RATE, b=0):
    tab = prep_table(name)
    e, up, dn = shell_rates(tab)
    lam_f, top = tab["lam_f"], tab["top"]
    f = int(np.argmin(np.abs(e-lam_f)))
    p = profile(float(name[2:]))
    B = births_p(p, b, e)
    regs = regions_p(lam_f, top)
    haz = tuple((h["name"], k, h["gamma"]) for k, h in enumerate(hazards))
    k0 = [h["kappa0"] for h in hazards]
    st0, side0 = band.prompt_status(B, e, MASKS, regs)
    t = monotonic()
    out = run_throat(B["U0"], st0, side0, B["cell"], B["shell"], B["tstar"], B["thr"], B["wait_u"], up, dn, e, te,
                     band.stream("speed", b), band.stream("jump", b), rate, check, masks=MASKS, regions=regs, haz=haz,
                     kappa0=k0, psplit=tab["p_split"], sf=f)
    v = summ(B, out, rate, MASKS)
    v.update(profile=name, te_keV=te, rate=rate, batch=b, gpu_seconds=monotonic()-t, hazards=hazards, face=f,
             lam_f=lam_f, p_split=tab["p_split"])
    return v


def pilot_units(name, fig, pools):
    import t309_resonance as t9
    import t323_tracer as t3
    import t344_ash_sieve as t44
    units = []
    for j, sp in enumerate(("D", "T")):
        P = pools[sp]
        for edge in (0., PILOT_FIELD):
            u = dict(key=f"{sp}_E{edge/1e3:g}", sp=sp, shape="linear", maxwell=True, field=t44.ea_kernel("linear", edge),
                     case=CASE_PILOT, spi0=4*j, bins=t44.fuel_bins(sp, P["q"], P["eT"]), eT=P["eT"], t_end=t44.FUEL_T,
                     snaps=tuple(t for t in t44.FUEL_SNAPS if t <= t44.FUEL_T*(1+1e-12)))
            parts = t9.build_unit(u, fig, A, P["S"], sp)
            part = t3.merge_parts(parts, t3.kernel_module("linear"))
            meta = dict(bins=[dict(bin=b["bin"], n=len(b["starts"]), u=b["u"], nu=b["nu"], dt_m=b["dt_m"])
                              for b in u["bins"]], t_end=u["t_end"], snaps=list(u["snaps"]))
            units.append(t44.Unit(u["key"], "fuel", sp, "linear", edge, part, 2*len(P["S"]), meta))
    return units


def load_pools(name, probs):
    out = {}
    for sp in ("D", "T"):
        z = np.load(CACHE/"prep"/f"pool_{name}_{sp}.npz", allow_pickle=False)
        out[sp] = dict(S=z["S"], labels=z["labels"], q=z["q"], eT=z["eT"], probs=probs[sp]["probs"])
    return out


def row_table(units):
    rows = {}
    for key, v in units.items():
        if not key.startswith("chain_"):
            continue
        rows[key] = {m_["name"]: stats(v, m_["name"]) for m_ in MASKS}
    return rows


def verdict(ret, hi):
    if ret >= PASS_RET and hi <= PASS_HI_PTS:
        return "pass"
    if ret < FAIL_RET:
        return "fail"
    return "no better than the open mirror"


def run():
    import t306_efield as t6
    import t344_ash_sieve as t44
    if not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("D unavailable")
    prep_doc = load_json(CACHE/"prep.json")
    if prep_doc is None or not prep_doc.get("gate2_passed"):
        raise RuntimeError("prep missing or gate 2 failed")
    names = [f"bc{bc:g}" for bc in BC_T]
    keys = ["gate1", "gate_kernel"]+[f"tracers_{n}" for n in names]+[f"chain_{n}_{te:g}" for te in TE_KEV
                                                                      for n in names]+["gate3", "pilot", "write"]
    pause, rep, check = reporter("t347_straight_throat", keys, gpu=True)
    if pause.requested():
        return 3
    wp.init()
    verify_rng(DEVICE)
    udir = pieces("units")
    spent = [0.]
    doc = dict(test="T-347", identity=identity(), cap_s=CAP_S, profiles={n: profile(float(n[2:])) for n in names},
               prep={k: v for k, v in prep_doc.items()}, units={}, dropped=[])

    def cached(k):
        got = load_json(udir/f"{k}.json")
        if got is not None and got.get("identity") == identity():
            return got
        return None

    def step(k, fn, gpu_s=None):
        check()
        got = cached(k)
        if got is not None:
            rep.unit_done("Units", k, already=True)
            spent[0] += got["seconds"]
            doc["units"][k] = got["value"]
            return got["value"]
        rep.unit_started("Units", k)
        rep.set_activity(k)
        t = monotonic()
        val = fn()
        sec = monotonic()-t if gpu_s is None else gpu_s()
        write_json(udir/f"{k}.json", dict(identity=identity(), seconds=sec, value=val), BACKUP/"units"/f"{k}.json")
        rep.unit_done("Units", k)
        spent[0] += sec
        doc["units"][k] = val
        print(json.dumps(dict(done=k, seconds=round(sec, 1), spent=round(spent[0], 1))), flush=True)
        return val
    try:
        g1 = step("gate1", lambda: gate1(check))
        print(json.dumps(dict(gate1=g1["passed"], differing=g1["unit_fields_differing"])), flush=True)
        if not g1["passed"]:
            rep.close(state="failed", message="gate 1 failed")
            return 1
        gk = step("gate_kernel", lambda: gate_kernel(check, "bc10"))
        print(json.dumps(dict(gate_kernel=gk["passed"], frozen=gk["frozen_bitwise"], split=gk["split_ok"],
                              full=gk["full_roundoff"])), flush=True)
        if not gk["passed"]:
            rep.close(state="failed", message="kernel gate failed")
            return 1
        t_tr, t_ch = [], []
        live = list(names)
        hz = {}
        for n in names:
            if n in doc["dropped"]:
                continue
            clock = t6.Clock()
            tr = step(f"tracers_{n}", lambda n=n, clock=clock: run_tracers(n, check, clock), lambda c=clock: c.active)
            t_tr.append(cached(f"tracers_{n}")["seconds"])
            hz[n] = tr["hazards"]
            print(json.dumps(dict(tracers=n, hazards=tr["hazards"],
                                  lost={E: {c: tr[E]["classes"][c]["lost_fraction"] for c, _ in TR_CLASSES}
                                        for E in ("3500", "1000")})), flush=True)
            ch = step(f"chain_{n}_30", lambda n=n: chain_unit(n, 30., check, hz[n]))
            t_ch.append(cached(f"chain_{n}_30")["seconds"])
            s = stats(ch, MAIN)
            print(json.dumps(dict(chain=n, te=30, retained=round(s["retained"], 2), hw=round(s["hw95"], 2),
                                  hi=round(s["hi_points"], 2))), flush=True)
            # cut order: drop 15 T first, then the 24 keV rows
            left_bc = [x for x in names[names.index(n)+1:]]
            est = spent[0]+len(left_bc)*(np.mean(t_tr)+np.mean(t_ch))+len(live)*np.mean(t_ch)+.7*np.mean(t_ch)+300.
            if est > .95*CAP_S and f"bc{CUT_BC:g}" in left_bc:
                doc["dropped"].append(f"bc{CUT_BC:g}")
                live = [x for x in live if x != f"bc{CUT_BC:g}"]
                rep.unit_done("Units", f"tracers_bc{CUT_BC:g}", already=True)
                rep.unit_done("Units", f"chain_bc{CUT_BC:g}_30", already=True)
                print(json.dumps(dict(cut="drop 15 T", estimate_s=est)), flush=True)
        for n in names:
            if n in doc["dropped"]:
                rep.unit_done("Units", f"chain_{n}_24", already=True)
        best = max(live, key=lambda n: stats(doc["units"][f"chain_{n}_30"], MAIN)["retained"])
        doc["best"] = best
        est24 = spent[0]+len(live)*np.mean(t_ch)+.7*np.mean(t_ch)+300.
        do24 = est24 <= .95*CAP_S or cached(f"chain_{best}_24") is not None
        for n in live:
            if do24:
                step(f"chain_{n}_24", lambda n=n: chain_unit(n, 24., check, hz[n]))
            else:
                rep.unit_done("Units", f"chain_{n}_24", already=True)
        if not do24:
            doc["dropped"].append("24 keV rows")

        def gate3():
            half = chain_unit(best, 30., check, hz[best], rate=512)
            full = doc["units"][f"chain_{best}_30"]
            G = len(full["E0"])
            rows = {}
            for m_ in MASKS:
                a_, b_ = stats(full, m_["name"]), stats(half, m_["name"])
                h1, h2 = stats(full, m_["name"], slice(0, G//2)), stats(full, m_["name"], slice(G//2, G))
                rows[m_["name"]] = dict(rate1024=a_["retained"], rate512=b_["retained"],
                                        step_shift=b_["retained"]-a_["retained"], half1=h1["retained"],
                                        half2=h2["retained"], path_shift=h1["retained"]-a_["retained"],
                                        halves_diff=h2["retained"]-h1["retained"])
            ok = all(abs(r["step_shift"]) < 1 and abs(r["path_shift"]) < 1 and abs(r["halves_diff"]) < 1
                     for r in rows.values())
            return dict(profile=best, rows=rows, passed=bool(ok), unit512=half)
        g3 = step("gate3", gate3)
        print(json.dumps(dict(gate3=g3["passed"], main=g3["rows"][MAIN])), flush=True)

        def pilot(clock):
            p = profile(float(best[2:]))
            fig = throat_table(p)
            pools = load_pools(best, prep_doc[f"pools_{best[2:]}"])
            pdir = pieces("pilot")
            res = {}
            for sp in ("D", "T"):
                for edge in (0., PILOT_FIELD):
                    got = load_json(pdir/f"{best}_{sp}_E{edge/1e3:g}.json")
                    if got is not None and got.get("identity") == identity():
                        res[f"{sp}_E{edge/1e3:g}"] = got["value"]
            units = [u for u in pilot_units(best, fig, pools) if u.key not in res]
            state = pdir/f"{best}_state.npz"
            t44.load_state(units, state, identity())

            def done(u, r):
                res[u.key] = t44.fuel_summary(r, u, pools)
                write_json(pdir/f"{best}_{u.key}.json", dict(identity=identity(), value=res[u.key]),
                           BACKUP/"pilot"/f"{best}_{u.key}.json")
            t44.run_units(units, check, done, clock, ckpt=lambda: t44.save_state(units, state, identity()))
            return dict(profile=best, units=res, field_V_m=PILOT_FIELD)
        clk = t6.Clock()
        step("pilot", lambda: pilot(clk), lambda: clk.active)
    except InterruptedError:
        rep.close(state="paused", message="resume at the first unfinished unit")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    doc["gpu_active_s"] = spent[0]
    doc["rows"] = row_table(doc["units"])
    write_json(OUT, doc, BACKUP/OUT.name)
    rep.unit_done("Units", "write")
    rep.close(state="finished", message=f"best {doc['best']}, spent {spent[0]:.0f} s")
    print(json.dumps(dict(best=doc["best"], spent=spent[0], dropped=doc["dropped"])), flush=True)
    return 0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("prep", "run"))
    a = parser.parse_args()
    return prep() if a.mode == "prep" else run()


if __name__ == "__main__":
    raise SystemExit(main())
