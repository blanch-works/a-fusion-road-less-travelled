"""T-325: can any non-negative mixture of closed positive D orbits, with the electrons and fuel that the potential
allows, make the whole end cell charge-neutral?

Specification: notes/t320_open_end_ideas.md section 5 (Astra desk 2: reproduction, variations, stop rule) and
notes/t324_direction_memo.md section 4.1 (Astra desk 1: sign test first, orbit family, tolerance, dual certificate),
with the chair's rulings in the T-325 lab-record row (4.1 wins on the orbit family and tolerance, desk 2 on the
variations). Sealed modules are imported, never edited: t298_geometry, t304_host, t308_selective, and the T-322 mesh
and section 4.1 population integrals (scripts/t322_charge.py: mesh, populations, contents, RI).

Inputs, so the fit can be rerun on T-322's converged fields: the potential on the 257 faces (kV), the face table and
regions (a T-322 Mesh) and the thermal populations (T-322 populations dict). Electrons are never fitted bin by bin:
they are what the potential gives (one global amplitude for the conditional trapped-reservoir variation only).

Charge content per region j (n0 m^3, both ends): Q_j = int (n_e - n_fuel) dV, T-322's contents(). A positive
population x_l >= 0 (inventory, n0 m^3) on closed orbit l adds x_l A_jl, A_jl = time in region j / whole orbit time
(exact face-model flight times, 2 dz/(sqrt F1 + sqrt F2) clipped to F >= 0). Tolerance delta_j = max(.0005,
min(.005, .05 n_e/n0)) (T-322). Minimise t with |A x - Q|_j <= t V_j delta_j over the bins (32, or the 64 half bins)
and the b05 / p05 windows; feasible means t <= 1 with both station errors within 10%.

Orbit family (T-324 4.1): t = 30 keV / W in [0, .5], lambda = k / y, F = 1 - lambda r - t phi (parallel energy / W);
closed orbits containing b: F_b > 0, F_T < 0 and min F on p..O < 0. Grid: n_t x n_lambda interior points, plus the
face-turn lines (a turn exactly on each face), the limit lines next to both family edges, and the source band
(W = 445 keV, eps 13-25 keV at p on 32 Gauss nodes); doubled and refined near the support of the optimum.

Dual certificate (4.1): c with c.Q + sum |c_j| V_j delta_j < 0 and c.A_l >= 0 for every orbit proves infeasibility.
A single region with Q_j < -delta_j V_j is such a certificate (c = e_j) for every positive population. For a
mixed-sign c the continuum is checked by interval bounds on (t, lambda) boxes with a five-minute cap; without that it
is a sampled no.

Modes (every start through scripts/launch.py, Rule W): run (CPU slot) writes findings/t325_charge_fit.json.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from time import monotonic

import numpy as np
from scipy.optimize import linprog
from scipy.special import erfc, erfcx

from c17_batches import ROOT, digest, encode
import t298_geometry as G
import t304_host as H
import t308_selective as T8
import t322_charge as C2

HERE = Path(__file__).resolve()
OUT = ROOT/"findings/t325_charge_fit.json"
CACHE = ROOT/"logs/t325/cases"
T308_JSON = ROOT/"findings/t308_selective.json"
HOST_GATES = ROOT/"logs/t304/units/host_gates.json"
TE = C2.TE
IB05, IP05 = C2.RI("b05"), C2.RI("p05")
T_MAX, LAM_MIN, LAM_CAP = .5, .2, 5.
W_SRC = 445.
GRID = (64, 128)
PROOF_CAP = 300.
CHUNK = 6144


# ---------------------------------------------------------------- profiles

def drawn_phi(M):
    return 30.*np.asarray(H.geometry("base", M.refine).phi, float)


def outer0_phi(M):
    return np.asarray(M.phi0, float).copy()


def flank_phi(M, phi_kv, a):
    """Bounded smooth displacement of the b->p rise: Phi_new(z) = Phi_M(zeta(z)), zeta = z_b + L (s + a sin(pi s)/pi),
    s = (z - z_b)/L; monotone for |a| < 1, anchors and the flat top at p kept; the flank moves by up to a L / pi."""
    g = M.g
    b, p = g.b_face, g.p_face
    z = np.asarray(g.z, float)
    zb, zp = z[b], z[p]
    s = (z[b+1:p]-zb)/(zp-zb)
    zeta = zb+(zp-zb)*(s+a*np.sin(math.pi*s)/math.pi)
    out = np.asarray(phi_kv, float).copy()
    out[b+1:p] = 30.*G.profile("M").phi(zeta)
    return out


# ---------------------------------------------------------------- electron variations (section 4.1 integrals)

def sag_points(sag_kv, n=221):
    """Upstream matching sag on C->T (T-300 'ct' segment, same shape): Phi = -sag 4(R - rr)(rr - 1)/(R - 1)^2,
    rr = B/3 T, B from 3 to 25 T; returned as face-unit r = B/5 and Phi (kV)."""
    Bs = np.linspace(3., 25., n)[1:-1]
    R, rr = 25./3., Bs/3.
    return Bs/5., -sag_kv*4*(R-rr)*(rr-1)/(R-1)**2


def ne_connected(M, phi_kv, sag_kv=0., n=2048, prefix="all"):
    """Connected cold electrons (n0) with the upstream sag points in the access prefix (T-322 formula otherwise).
    prefix 'all': every face T..i (the actual access); 'T': the T face only (the T-only cut ceiling)."""
    r = np.asarray(M.g.r, float)
    k, w = C2.nodes(n)
    Hm = r[None, :]*k[:, None]-np.asarray(phi_kv, float)[None, :]/TE
    if prefix == "all":
        pre = np.maximum.accumulate(Hm, axis=1)
    else:
        pre = np.maximum(Hm, Hm[:, :1])
    if sag_kv > 0:
        rs, ps = sag_points(sag_kv)
        hs = np.max(rs[None, :]*k[:, None]-ps[None, :]/TE, axis=1)
        pre = np.maximum(pre, hs[:, None])
    return r*(w@(np.exp(-pre)*erfcx(np.sqrt(pre-Hm))))


def nw_variant(M, phi_kv, caps="drawn", n=2048):
    """Warm electrons (n0, b..O) with the pitch clipping varied: 'drawn' (b and O caps, T-322), 'noO' (O cap
    removed), 'nob' (b cap removed), 'uncut' (no clipping: .38282 exp((Phi - 180)/120), a non-physical ceiling)."""
    g = M.g
    r = np.asarray(g.r, float)
    ph = np.asarray(phi_kv, float)
    b, p, O = g.b_face, g.p_face, g.nf-1
    if caps == "uncut":
        out = H.N_T_WARM*np.exp((ph-180.)/H.T_WARM)
        out[:b] = 0.
        return out
    k, w = C2.nodes(n)
    Hm = r[None, :]*k[:, None]-ph[None, :]/H.T_WARM
    C = np.zeros_like(Hm)
    seg = Hm[:, b:p+1]
    C[:, b:p+1] = np.maximum.accumulate(seg[:, ::-1], axis=1)[:, ::-1]-seg
    seg = Hm[:, p:]
    C[:, p:] = np.maximum.accumulate(seg, axis=1)-seg
    cap = {"drawn": np.minimum(Hm[:, b], Hm[:, O]), "noO": Hm[:, b], "nob": Hm[:, O]}[caps]
    D = cap[:, None]-Hm
    ok = D > C
    val = np.where(ok, erfc(np.sqrt(np.where(ok, C, 0.)))-erfc(np.sqrt(np.where(ok, D, 0.))), 0.)
    out = H.N_T_WARM*r*(w@(np.exp(-1.5-Hm)*val))
    out[:b] = 0.
    return out


def trapped_reservoir(M, phi_kv, n=2048):
    """Conditional new reservoir: cold electrons not connected to T on the T->b leg, filled to the Boltzmann level of
    the connected source, exp(Phi/T_e) - (T-only cut); zero beyond b."""
    ph = np.asarray(phi_kv, float)
    full = np.exp(np.minimum(ph, 0.)/TE)
    out = np.maximum(full-ne_connected(M, ph, prefix="T", n=n), 0.)
    out[M.g.b_face+1:] = 0.
    out[ph > 0] = 0.
    return out


# ---------------------------------------------------------------- orbit columns (exact face-model flight times)

def gfun(a, b):
    """Flight per unit length over a linear-F segment clipped to F >= 0: (sqrt a+ - sqrt b+)/(a - b)."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    sa, sb = np.sqrt(np.maximum(a, 0.)), np.sqrt(np.maximum(b, 0.))
    both = (a > 0) & (b > 0)
    one = (a > 0) ^ (b > 0)
    d = np.where(one, a-b, 1.)
    return np.where(both, 1./np.where(both, sa+sb, 1.), np.where(one, (sa-sb)/d, 0.))


def pieces(M, regions):
    z = np.asarray(M.g.z, float)
    out = []
    for q in regions:
        lo, hi = M.zlo[q], M.zhi[q]
        cs, s0, s1 = [], [], []
        for c in range(M.g.nf-1):
            a0, a1 = max(lo, z[c]), min(hi, z[c+1])
            if a1 > a0:
                dz = z[c+1]-z[c]
                cs.append(c)
                s0.append((a0-z[c])/dz)
                s1.append((a1-z[c])/dz)
        cs, s0, s1 = np.array(cs), np.array(s0), np.array(s1)
        out.append((cs, s0, s1, bool(np.all(s0 == 0.) and np.all(s1 == 1.))))
    return out


def columns(M, phi_kv, tt, ll, regions, pcs=None):
    """A (regions x orbits): time fraction per region; also the total flight (metres per sqrt(F), per pass)."""
    pcs = pcs if pcs is not None else pieces(M, regions)
    g = M.g
    r = np.asarray(g.r, float)
    ph = np.asarray(phi_kv, float)/30.
    b = g.b_face
    dz = np.diff(np.asarray(g.z, float))
    cid = np.arange(g.nf-1)
    A = np.zeros((len(regions), len(tt)))
    tot = np.zeros(len(tt))
    for s in range(0, len(tt), CHUNK):
        t, lam = np.asarray(tt[s:s+CHUNK], float), np.asarray(ll[s:s+CHUNK], float)
        F = 1.-lam[:, None]*r[None, :]-t[:, None]*ph[None, :]
        if np.any(F[:, b] <= 0) or np.any(F[:, 0] >= 0) or np.any(np.min(F[:, g.p_face:], axis=1) >= 0):
            raise ValueError("orbit outside the closed family")
        i0 = b-1-np.argmax((F[:, :b] <= 0)[:, ::-1], axis=1)
        o0 = b+1+np.argmax(F[:, b+1:] <= 0, axis=1)
        inside = (cid[None, :] >= i0[:, None]) & (cid[None, :] <= o0[:, None]-1)
        ct = np.where(inside, 2*dz[None, :]*gfun(F[:, :-1], F[:, 1:]), 0.)
        tot[s:s+CHUNK] = ct.sum(1)
        for q, (cs, s0, s1, al) in enumerate(pcs):
            if al:
                A[q, s:s+CHUNK] = ct[:, cs].sum(1)
            else:
                Fa = F[:, cs]*(1-s0)+F[:, cs+1]*s0
                Fb = F[:, cs]*(1-s1)+F[:, cs+1]*s1
                tq = 2*(s1-s0)*dz[cs]*gfun(Fa, Fb)
                A[q, s:s+CHUNK] = np.where(inside[:, cs], tq, 0.).sum(1)
    return A/tot[None, :], tot


def lam_range(M, phi_kv, t):
    r = np.asarray(M.g.r, float)
    ph = np.asarray(phi_kv, float)/30.
    b, p = M.g.b_face, M.g.p_face
    lo = max((1.-t*ph[0])/r[0], float(np.min((1.-t*ph[p:])/r[p:])), LAM_MIN)
    hi = min((1.-t*ph[b])/r[b], LAM_CAP)
    return lo, hi


def source_band(n=32):
    ee, we = H.V.gl(n, H.EPS_LO, H.EPS_HI)
    y = W_SRC/30.
    k = 5*(265.-ee)/4.15/30.
    return np.full(n, 30./W_SRC), k/y, we


def family(M, phi_kv, nt, nl, faces=True):
    """(t, lambda, tag) of the sampled closed family: tag 0 interior, 1 face-turn line, 2 limit line, 3 source."""
    r = np.asarray(M.g.r, float)
    ph = np.asarray(phi_kv, float)/30.
    T, L, K = [], [], []
    for t in np.linspace(0., T_MAX, nt):
        lo, hi = lam_range(M, phi_kv, t)
        if hi <= lo:
            continue
        lam = lo+(hi-lo)*(np.arange(nl)+.5)/nl
        T.append(np.full(nl, t)), L.append(lam), K.append(np.zeros(nl, int))
        if faces:
            lf = (1.-t*ph)/r
            lf = np.unique(lf[(lf > lo*(1+1e-12)) & (lf < hi*(1-1e-12))])
            T.append(np.full(len(lf), t)), L.append(lf), K.append(np.ones(len(lf), int))
        lim = np.array([lo+(hi-lo)*1e-9, hi-(hi-lo)*1e-9])
        T.append(np.full(2, t)), L.append(lim), K.append(np.full(2, 2))
    ts, ls, _ = source_band()
    T.append(ts), L.append(ls), K.append(np.full(len(ts), 3))
    return np.concatenate(T), np.concatenate(L), np.concatenate(K)


def refine_near(M, phi_kv, tt, ll, sel, nt, nl, m=5):
    """Local m x m grids at a quarter of the base spacing around the selected orbits, clipped to the family."""
    dt = T_MAX/(nt-1)
    T, L = [], []
    for i in sel:
        for a in np.linspace(-1, 1, m):
            t = float(np.clip(tt[i]+a*dt/2, 0., T_MAX))
            lo, hi = lam_range(M, phi_kv, t)
            if hi <= lo:
                continue
            dl = (hi-lo)/nl
            lam = np.clip(ll[i]+np.linspace(-1, 1, m)*dl/2, lo+(hi-lo)*1e-9, hi-(hi-lo)*1e-9)
            T.append(np.full(m, t)), L.append(lam)
    if not T:
        return np.zeros(0), np.zeros(0)
    return np.concatenate(T), np.concatenate(L)


# ---------------------------------------------------------------- linear programmes

def solve(A, Q, tol, extra=None):
    """min t s.t. |A x - Q - a E| <= t tol, x >= 0 (and 0 <= a <= 1 for an extra electron column E). Returns the
    optimum, x, a, residual and the dual c (c_j > 0: binding with positive charge in excess)."""
    nr, no = A.shape
    cols = [A] if extra is None else [A, -extra[:, None]]
    M_ = np.hstack(cols)
    nv = M_.shape[1]
    A_ub = np.vstack([np.hstack([M_, -tol[:, None]]), np.hstack([-M_, -tol[:, None]])])
    b_ub = np.concatenate([Q, -Q])
    cost = np.zeros(nv+1)
    cost[-1] = 1.
    bounds = [(0, None)]*no+([(0, 1)] if extra is not None else [])+[(0, None)]
    res = linprog(cost, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    if res.status != 0:
        raise RuntimeError(f"linprog: {res.message}")
    x = res.x[:no]
    a = float(res.x[no]) if extra is not None else 0.
    resid = A@x-Q-(a*extra if extra is not None else 0.)
    mg = -np.asarray(res.ineqlin.marginals, float)
    c = mg[:nr]-mg[nr:]
    return dict(t=float(res.x[-1]), x=x, a=a, resid=resid, c=c, ysum=float(np.sum((mg[:nr]+mg[nr:])*tol)))


def binding(sol, names, rows, Q, V, tol, A, M):
    out = []
    t = sol["t"]
    for i, q in enumerate(rows):
        if abs(sol["c"][i]) > 1e-12 or abs(abs(sol["resid"][i])-t*tol[i]) <= 1e-9*max(t*tol[i], 1e-30):
            out.append(dict(region=names[q], z=[float(M.zlo[q]), float(M.zhi[q])],
                            sign="excess positive (negative charge missing)" if sol["resid"][i] > 0
                            else "positive charge missing",
                            resid_n0=float(sol["resid"][i]/V[i]), need_n0=float(Q[i]/V[i]),
                            beam_n0=float((A[i]@sol["x"])/V[i]), delta=float(tol[i]/V[i]),
                            dual_share=float(abs(sol["c"][i])*tol[i]), dual_sign=int(np.sign(sol["c"][i]))))
    out.sort(key=lambda d: -d["dual_share"])
    return out


# ---------------------------------------------------------------- certificate on the continuum (interval bounds)

def verify(M, phi_kv, cvec, regions, cap, check=lambda: None, init=(32, 64), min_w=1e-7, edge_w=2e-4):
    """Prove c.A(t, lambda) >= 0 for every closed orbit by interval bounds on (t, lambda) boxes, subdividing; a box is
    skipped when no member is in the family. Returns status 'proved', 'counterexample' or 'unresolved'."""
    g = M.g
    r = np.asarray(g.r, float)
    ph = np.asarray(phi_kv, float)/30.
    z = np.asarray(g.z, float)
    dz = np.diff(z)
    b, p, nf = g.b_face, g.p_face, g.nf
    pcs = pieces(M, regions)
    Qi = np.concatenate([np.full(len(cs), q) for q, (cs, _, _, _) in enumerate(pcs)])
    Ci = np.concatenate([cs for cs, _, _, _ in pcs])
    S0 = np.concatenate([s0 for _, s0, _, _ in pcs])
    S1 = np.concatenate([s1 for _, _, s1, _ in pcs])
    near = np.where(Ci < b, Ci+1, Ci)
    Lp = 2*(S1-S0)*dz[Ci]
    dr, dp = (r[Ci]-r[Ci+1])*(S1-S0), (ph[Ci]-ph[Ci+1])*(S1-S0)
    cvec = np.asarray(cvec, float)
    cq = cvec[Qi]
    tg = np.linspace(0, T_MAX, init[0]+1)
    lg = np.linspace(LAM_MIN, LAM_CAP, init[1]+1)
    boxes = [(tg[i], tg[i+1], lg[j], lg[j+1]) for i in range(init[0]) for j in range(init[1])]
    area0 = T_MAX*(LAM_CAP-LAM_MIN)
    t_start = monotonic()
    done = skipped = 0
    edge = []
    worst = None
    while boxes:
        check()
        if monotonic()-t_start > cap:
            break
        batch, boxes = boxes[:2048], boxes[2048:]
        B = np.array(batch)
        t0, t1, l0, l1 = B[:, 0:1], B[:, 1:2], B[:, 2:3], B[:, 3:4]
        Flo = 1.-l1*r[None, :]-np.maximum(t0*ph[None, :], t1*ph[None, :])
        Fhi = 1.-l0*r[None, :]-np.minimum(t0*ph[None, :], t1*ph[None, :])
        skip = (Fhi[:, b] <= 0) | (Flo[:, 0] >= 0) | (np.min(Flo[:, p:], axis=1) >= 0)
        sure = np.zeros((len(B), nf), bool)
        poss = np.zeros((len(B), nf), bool)
        sure[:, :b+1] = np.minimum.accumulate(Flo[:, b::-1], axis=1)[:, ::-1] > 0
        poss[:, :b+1] = np.minimum.accumulate(Fhi[:, b::-1], axis=1)[:, ::-1] > 0
        sure[:, b:] = np.minimum.accumulate(Flo[:, b:], axis=1) > 0
        poss[:, b:] = np.minimum.accumulate(Fhi[:, b:], axis=1) > 0
        alo = Flo[:, Ci]*(1-S0)+Flo[:, Ci+1]*S0
        ahi = Fhi[:, Ci]*(1-S0)+Fhi[:, Ci+1]*S0
        blo = Flo[:, Ci]*(1-S1)+Flo[:, Ci+1]*S1
        bhi = Fhi[:, Ci]*(1-S1)+Fhi[:, Ci+1]*S1
        gmin = np.minimum(np.minimum(gfun(alo, blo), gfun(alo, bhi)), np.minimum(gfun(ahi, blo), gfun(ahi, bhi)))
        dc = np.stack([-l*dr[None, :]-t*dp[None, :] for t in (t0, t1) for l in (l0, l1)])
        dmin, dmax = dc.min(0), dc.max(0)
        dabs = np.where(dmin > 0, dmin, np.where(dmax < 0, -dmax, 0.))
        mlo = np.maximum(alo, blo)
        with np.errstate(divide="ignore"):
            gmax = np.minimum(np.where(mlo > 0, 1/np.sqrt(np.maximum(mlo, 1e-300)), np.inf),
                              np.where(dabs > 0, 1/np.sqrt(np.maximum(dabs, 1e-300)), np.inf))
        gmax = np.maximum(gmax, gmin)
        tlo = np.where(sure[:, near], Lp*gmin, 0.)
        thi = np.where(poss[:, near], Lp*gmax, 0.)
        with np.errstate(invalid="ignore"):
            contrib = np.where(cq > 0, cq*tlo, np.where(cq < 0, cq*thi, 0.))
        Slo = contrib.sum(1)
        ok = skip | (Slo > 0)
        done += int(ok.sum())
        skipped += int(skip.sum())
        mo_lo, mo_hi = np.min(Flo[:, p:], axis=1), np.min(Fhi[:, p:], axis=1)
        straddle = (((Flo[:, b] <= 0) & (Fhi[:, b] > 0)) | ((Flo[:, 0] < 0) & (Fhi[:, 0] >= 0))
                    | ((mo_lo < 0) & (mo_hi >= 0)))
        bad = np.nonzero(~ok)[0]
        ew = [i for i in bad if straddle[i] and (B[i, 1]-B[i, 0]) < edge_w and (B[i, 3]-B[i, 2]) < edge_w]
        edge += [batch[i] for i in ew]
        bad = np.array([i for i in bad if i not in set(ew)], int)
        small = [i for i in bad if (B[i, 1]-B[i, 0]) < min_w and (B[i, 3]-B[i, 2]) < min_w]
        if len(bad):
            tc = .5*(B[bad, 0]+B[bad, 1])
            lc = .5*(B[bad, 2]+B[bad, 3])
            adm = []
            for t, l in zip(tc, lc):
                lo, hi = lam_range(M, phi_kv, t)
                adm.append(lo < l < hi)
            adm = np.array(adm)
            if np.any(adm):
                Ac, _ = columns(M, phi_kv, tc[adm], lc[adm], regions, pcs)
                v = cvec@Ac
                if np.any(v < 0):
                    i = int(np.argmin(v))
                    return dict(status="counterexample", t=float(tc[adm][i]), lam=float(lc[adm][i]),
                                cA=float(v[i]), boxes_proved=done, seconds=monotonic()-t_start)
        if small:
            worst = "boxes below the width floor without a counterexample"
        for i in bad:
            if i in small:
                continue
            ta, tb_, la, lb = B[i]
            tm, lm = .5*(ta+tb_), .5*(la+lb)
            boxes += [(ta, tm, la, lm), (tm, tb_, la, lm), (ta, tm, lm, lb), (tm, tb_, lm, lb)]
    left = sum((bx[1]-bx[0])*(bx[3]-bx[2]) for bx in boxes)
    # edge strips: exact c.A at the admissible centres and corners of the edge boxes (samples, not a proof)
    emin, ens = None, 0
    if edge:
        pts = [(t, l) for bx in edge for t in (bx[0], .5*(bx[0]+bx[1]), bx[1])
               for l in (bx[2], .5*(bx[2]+bx[3]), bx[3])]
        keep = []
        for t, l in pts:
            lo, hi = lam_range(M, phi_kv, t)
            if lo < l < hi:
                keep.append((t, l))
        if keep:
            kt, kl = np.array(keep).T
            Ac, _ = columns(M, phi_kv, kt, kl, regions, pcs)
            v = cvec@Ac
            emin, ens = float(v.min()), len(v)
    if boxes or worst is not None:
        status = "unresolved"
    elif edge:
        status = "proved off the family edges; edge strips sampled" if (emin is None or emin >= 0) \
            else "counterexample at an edge sample"
    else:
        status = "proved"
    return dict(status=status, boxes_proved=done, boxes_skipped=skipped, boxes_left=len(boxes),
                area_left_frac=left/area0, edge_boxes=len(edge),
                edge_area_frac=sum((bx[1]-bx[0])*(bx[3]-bx[2]) for bx in edge)/area0,
                edge_min_cA=emin, edge_samples=ens, note=worst, seconds=monotonic()-t_start)


# ---------------------------------------------------------------- one case

def regions_of(nbins):
    return (list(range(32)) if nbins == 32 else list(range(32, 96)))+[IB05, IP05]


def charge(M, phi_kv, pop, rows, ftr_scale=1., drop_transmitted=False):
    Qc, El = C2.contents(M, pop, ftr_scale=ftr_scale, drop_transmitted=drop_transmitted)
    V = M.V[rows]
    ne = El[rows]/V
    delta = np.maximum(.0005, np.minimum(.005, .05*ne))
    return Qc[rows], V, delta


def case(M, name, phi_kv, *, nbins=32, grid=GRID, refine=False, sag=0., warm="drawn", ftr_scale=1.,
         drop_transmitted=False, reservoir=False, proof=0., check=lambda: None, keep_cert=False):
    t_c = monotonic()
    pop = C2.populations(M, phi_kv, transmitted=drop_transmitted)
    if sag > 0:
        pop["ne"] = ne_connected(M, phi_kv, sag)
    if warm != "drawn":
        pop["nw"] = nw_variant(M, phi_kv, warm)
    rows = regions_of(nbins)
    names = M.names
    Q, V, delta = charge(M, phi_kv, pop, rows, ftr_scale, drop_transmitted)
    tol = V*delta
    sign = [dict(region=names[q], z=[float(M.zlo[q]), float(M.zhi[q])], Q_over_V=float(Q[i]/V[i]),
                 delta=float(delta[i]), ratio=float(-Q[i]/tol[i]))
            for i, q in enumerate(rows) if Q[i] < -tol[i]]
    nt, nl = grid
    tt, ll, tag = family(M, phi_kv, nt, nl)
    pcs = pieces(M, rows)
    A, _ = columns(M, phi_kv, tt, ll, rows, pcs)
    E = None
    if reservoir:
        E = M.Wf[rows]@trapped_reservoir(M, phi_kv)
    sol = solve(A, Q, tol, E)
    if refine and E is None:
        sup = np.nonzero(sol["x"] > 1e-9*max(sol["x"].max(), 1e-300))[0]
        low = np.argsort(sol["c"]@A)[:16]
        t2, l2 = refine_near(M, phi_kv, tt, ll, np.unique(np.concatenate([sup, low])), nt, nl)
        if len(t2):
            A2, _ = columns(M, phi_kv, t2, l2, rows, pcs)
            tt, ll = np.concatenate([tt, t2]), np.concatenate([ll, l2])
            tag = np.concatenate([tag, np.full(len(t2), 4)])
            A = np.hstack([A, A2])
            sol = solve(A, Q, tol)
    out = dict(name=name, nbins=nbins, grid=list(grid), refine=refine, sag_kV=sag, warm=warm, ftr_scale=ftr_scale,
               drop_transmitted=drop_transmitted, reservoir=reservoir, n_orbits=int(len(tt)),
               n_by_tag={str(k): int(np.sum(tag == k)) for k in range(5)}, sign_test=sign)
    st = {}
    for nm, q in (("b05", IB05), ("p05", IP05)):
        i = rows.index(q)
        st[nm] = dict(Q_over_V=float(Q[i]/V[i]), err_rel=float(sol["resid"][i]/Q[i]) if Q[i] != 0 else None)
    out["norm"] = dict(t=sol["t"], a=sol["a"], dual_norm=sol["ysum"], stations=st,
                       feasible=bool(sol["t"] <= 1 and all(abs(v["err_rel"] or 0) <= .1 for v in st.values())),
                       binding=binding(sol, names, rows, Q, V, tol, A, M)[:12],
                       resid_n0=[float(v) for v in sol["resid"]/V],
                       support=support(sol["x"], tt, ll, A, V))
    if E is not None:
        out["norm"]["reservoir_n0"] = [float(v) for v in E/V]
        out["seconds"] = monotonic()-t_c
        return out
    # certificate on the sampled columns
    c = sol["c"]
    cert = dict(margin=float(-(c@Q)-np.sum(np.abs(c)*tol)), min_cA=float(np.min(c@A)), nonneg=bool(np.all(c >= 0)))
    out["norm"]["certificate"] = cert
    # absolute minimax residual (n0)
    sa = solve(A, Q, V.copy())
    out["abs"] = dict(t_n0=sa["t"], binding=binding(sa, names, rows, Q, V, V, A, M)[:12],
                      resid_n0=[float(v) for v in sa["resid"]/V])
    # beam side: the regions the sign test does not already exclude
    keep = [i for i in range(len(rows)) if Q[i] >= -tol[i]]
    sb = solve(A[keep], Q[keep], tol[keep])
    cb = sb["c"]
    rows_b = [rows[i] for i in keep]
    certb = dict(margin=float(-(cb@Q[keep])-np.sum(np.abs(cb)*tol[keep])), min_cA=float(np.min(cb@A[keep])),
                 nonneg=bool(np.all(cb >= 0)))
    out["beam_side"] = dict(t=sb["t"], excluded=[names[rows[i]] for i in range(len(rows)) if i not in keep],
                            binding=binding(sb, names, rows_b, Q[keep], V[keep], tol[keep], A[keep], M)[:12],
                            stations={nm: float(sb["resid"][rows_b.index(q)]/Q[keep][rows_b.index(q)])
                                      for nm, q in (("b05", IB05), ("p05", IP05)) if q in rows_b},
                            support=support(sb["x"], tt, ll, A[keep], V[keep]), certificate=certb)
    # proofs: single-region sign certificates are proofs for every positive population
    out["proof"] = dict(all_regions="proved by sign test (c = e_j)" if sign else
                        ("proved (c >= 0)" if cert["nonneg"] and cert["margin"] > 0 else "sampled only"))
    if proof > 0:
        for key, cc, qq, tl_, rr, s_ in (("beam_side", cb, Q[keep], tol[keep], rows_b, sb),):
            if s_["t"] <= 1:
                out["proof"][key] = "no certificate: sampled columns fit"
                continue
            v = np.zeros(len(rr))
            nb_ = [i for i, q in enumerate(rr) if q not in (IB05, IP05)]
            v[nb_] = 1./(len(nb_)*tl_[nb_])
            marg = -(cc@qq)-np.sum(np.abs(cc)*tl_)
            eps = .5*marg/(abs(v@qq)+np.sum(v*tl_))
            c2 = cc+eps*v
            m2 = -(c2@qq)-np.sum(np.abs(c2)*tl_)
            rep = verify(M, phi_kv, c2, rr, proof, check)
            rep.update(eps=float(eps), margin=float(m2), min_cA_sampled=float(np.min(c2@A[keep])))
            out["proof"][key] = rep
            if keep_cert:
                out["proof"][key+"_c"] = [float(x) for x in c2]
    out["seconds"] = monotonic()-t_c
    return out


def support(x, tt, ll, A, V):
    s = np.nonzero(x > 1e-9*max(float(x.max()), 1e-300))[0]
    s = s[np.argsort(-x[s])][:12]
    return [dict(W_keV=(30./tt[i] if tt[i] > 0 else math.inf), t=float(tt[i]), lam=float(ll[i]),
                 x_n0m3=float(x[i])) for i in s]


# ---------------------------------------------------------------- reproduction

def reproduction(M):
    gb = H.geometry("base", 1)
    fb = H.face_baths(gb, TE)
    nz = T8.bin_requirements(gb, fb)
    ref = json.loads(T308_JSON.read_bytes())["profiles"]
    hg = json.loads(HOST_GATES.read_bytes())["report"]
    st = H.station_densities(gb, TE, H.fuel_field()[0], fb=fb)
    out = dict(n_req_z=nz.tolist(),
               n_req_z_vs_t308=dict(base=float(np.max(np.abs(nz-np.array(ref["base"]["bins"]["n_req"])))),
                                    outer0=float(np.max(np.abs(nz-np.array(ref["outer0"]["bins"]["n_req"]))))),
               station=dict(b=st["b"]["n_req"], p=st["p"]["n_req"]),
               station_vs_t304=dict(b=st["b"]["n_req"]-hg["stations"]["24"]["b"]["n_req"],
                                    p=st["p"]["n_req"]-hg["stations"]["24"]["p"]["n_req"]))
    el = fb["ne"]+fb["nw"]+fb["nh"]-fb["fp"]
    Qs = M.Wf@el-M.Vc@M.ftr_half
    out["n_req_V_sealed"] = (Qs/M.V)[:32].tolist()
    out["window_V_sealed"] = dict(b05=float(Qs[IB05]/M.V[IB05]), p05=float(Qs[IP05]/M.V[IP05]))
    for nm, ph in (("drawn", drawn_phi(M)), ("outer0", outer0_phi(M))):
        pop = C2.populations(M, ph)
        Qc, El = C2.contents(M, pop)
        out[f"n_req_V_kappa_{nm}"] = (Qc/M.V)[:32].tolist()
        out[f"window_V_kappa_{nm}"] = dict(b05=float(Qc[IB05]/M.V[IB05]), p05=float(Qc[IP05]/M.V[IP05]))
        out[f"halves_V_kappa_{nm}"] = (Qc/M.V)[32:96].tolist()
    # template: H.template against the same fractions from the vectorised columns on the source band
    tm = H.template(gb, 32)
    ts, ls, we = source_band(32)
    rows = list(range(32))+[IB05, IP05]
    A, tot = columns(M, drawn_phi(M), ts, ls, rows)
    wt = we*tot
    f = (A@wt)/wt.sum()
    vol, vb = H.volumes(gb)
    out["template"] = dict(f_b05=float(f[-2]), f_p05=float(f[-1]), host_b05=tm["f"]["b05"], host_p05=tm["f"]["p05"],
                           stored_b05=hg["template"]["f"]["b05"], stored_p05=hg["template"]["f"]["p05"],
                           max_dev_bins=float(np.max(np.abs(f[:32]-tm["f_bins"]))),
                           max_dev_windows=float(max(abs(f[-2]-tm["f"]["b05"]), abs(f[-1]-tm["f"]["p05"]))),
                           density_b05=float(f[-2]*H.N_TEMPLATE/(M.V[IB05]*H.N0)),
                           density_p05=float(f[-1]*H.N_TEMPLATE/(M.V[IP05]*H.N0)),
                           V_vs_host=float(max(abs(M.V[IB05]/vol["b05"]-1), abs(M.V[IP05]/vol["p05"]-1),
                                               float(np.max(np.abs(M.V[:32]/vb-1))))))
    # template alone at the current that holds p05: residual density per bin, both conventions
    Qd = np.array(out["n_req_V_kappa_drawn"])*M.V[:32]
    Qp = out["window_V_kappa_drawn"]["p05"]*M.V[IP05]
    x = Qp/f[-1]
    out["template_at_Ip_V"] = ((x*f[:32]-Qd)/M.V[:32]).tolist()
    out["template_beam_V"] = (x*f[:32]/M.V[:32]).tolist()
    xz = st["p"]["n_req"]*vol["p05"]/tm["f"]["p05"]
    out["template_at_Ip_z"] = (xz*tm["f_bins"]/vb-nz).tolist()
    return out


# ---------------------------------------------------------------- plan and run

def plan(M):
    d, o = drawn_phi(M), outer0_phi(M)
    P = []
    for nm, ph in (("drawn", d), ("outer0", o)):
        P.append((f"{nm}_main", nm, ph, dict()))
        P.append((f"{nm}_refined", nm, ph, dict(grid=(128, 256), refine=True, proof=PROOF_CAP/2, keep_cert=True)))
        P.append((f"{nm}_64bins", nm, ph, dict(nbins=64, grid=(128, 256))))
        for s in (1., 2.):
            P.append((f"{nm}_sag{s:g}", nm, ph, dict(sag=s)))
        for w in ("noO", "nob", "uncut"):
            P.append((f"{nm}_warm_{w}", nm, ph, dict(warm=w)))
        for a in (-.6, -.3, .3, .6):
            P.append((f"{nm}_flank{a:+g}", nm, flank_phi(M, ph, a), dict()))
        P.append((f"{nm}_ftr0", nm, ph, dict(ftr_scale=0.)))
        P.append((f"{nm}_ftr2", nm, ph, dict(ftr_scale=2.)))
        P.append((f"{nm}_notrans", nm, ph, dict(drop_transmitted=True)))
        P.append((f"{nm}_reservoir", nm, ph, dict(reservoir=True)))
    return P


def code_identity():
    return {p.name: digest(p.read_bytes())[:16] for p in
            [HERE, ROOT/"scripts/t322_charge.py", ROOT/"scripts/t304_host.py", ROOT/"scripts/t308_selective.py",
             ROOT/"scripts/t298_geometry.py"]}


def clean(o):
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, float) and not math.isfinite(o):
        return None
    if isinstance(o, np.generic):
        return clean(o.item())
    return o


def mode_run(args):
    from opentrap.runctl import PauseRequest, RunReporter, Phase, lower_priority
    lower_priority()
    pause = PauseRequest()
    M = C2.mesh(1)
    P = plan(M)
    rep = RunReporter(title="T-325 positive-orbit charge fit", kind="generic", uses_gpu=False,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"T-325:{CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Cases", keys=["repro"]+[p[0] for p in P], weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    CACHE.mkdir(parents=True, exist_ok=True)
    ident = code_identity()

    def cached(key, fn):
        p = CACHE/f"{key}.json"
        if p.exists():
            d = json.loads(p.read_bytes())
            if d.get("identity") == ident:
                rep.unit_done("Cases", key)
                return d
        check()
        rep.unit_started("Cases", key)
        d = clean(fn())
        d["identity"] = ident
        p.write_bytes(encode(d))
        rep.unit_done("Cases", key)
        print(key, json.dumps(summary_line(d))[:400], flush=True)
        return d
    t0 = monotonic()
    try:
        doc = dict(test="T-325", identity=ident)
        doc["reproduction"] = cached("repro", lambda: reproduction(M))
        doc["cases"] = {}
        for key, prof, ph, kw in P:
            doc["cases"][key] = cached(key, lambda: dict(case(M, key, ph, check=check, **kw), profile=prof))
    except InterruptedError:
        rep.close("paused", "PAUSE requested")
        return 75
    doc["seconds"] = monotonic()-t0
    OUT.write_bytes(encode(clean(doc)))
    rep.close("finished", "")
    return 0


def summary_line(d):
    if "norm" not in d:
        return dict(template=d.get("template", {}).get("max_dev_windows"))
    return dict(t=d["norm"]["t"], abs=d.get("abs", {}).get("t_n0"), sign=[s["region"] for s in d["sign_test"]],
                beam=d.get("beam_side", {}).get("t"), proof=d.get("proof"), s=d.get("seconds"))


# ---------------------------------------------------------------- T-322 fields (t324 section 4.1, last item)

T322_UNITS = ROOT/"logs/t322/units"
T322_CHAINS = (("on_orig", 0), ("on_flat", 1), ("off_orig", 2), ("off_flat", 3))
CACHE322 = ROOT/"logs/t325/t322_fields"


def t322_fields(M):
    """Final walked potential of each T-322 chain (last walk's knots through C2.phi_of) and the chain's candidate
    (smallest walked Q, validated by T-322 as v<ci>); stored phi_kV checked against phi_of."""
    out = []
    for nm, ci in T322_CHAINS:
        ch = json.loads((T322_UNITS/f"chain{ci}.json").read_bytes())
        last = ch["walks"][-1]["name"]
        for role, unit in (("final", last), ("candidate", f"v{ci}")):
            u = json.loads((T322_UNITS/f"{unit}.json").read_bytes())
            ph = C2.phi_of(M, u["x"])
            dev = float(np.max(np.abs(ph-np.asarray(u["phi_kV"], float))))
            out.append(dict(chain=nm, role=role, unit=unit, phi=ph, phi_dev_kV=dev,
                            x_max_kV=float(np.max(np.abs(u["x"])))))
    return out


def mode_t322(args):
    from opentrap.runctl import PauseRequest, lower_priority
    lower_priority()
    pause = PauseRequest()

    def check():
        if pause.requested():
            raise InterruptedError
    M = C2.mesh(1)
    F = t322_fields(M)
    CACHE322.mkdir(parents=True, exist_ok=True)
    ident = code_identity()
    rows = {}
    t0 = monotonic()
    try:
        for f in F:
            kws = [("main", dict())]
            if f["role"] == "final":
                kws += [("refined", dict(grid=(128, 256), refine=True, proof=PROOF_CAP/4)),
                        ("64bins", dict(nbins=64, grid=(128, 256)))]
            for tag, kw in kws:
                key = f"{f['chain']}_{f['role']}_{tag}"
                p = CACHE322/f"{key}.json"
                if p.exists() and json.loads(p.read_bytes()).get("identity") == ident:
                    d = json.loads(p.read_bytes())
                else:
                    check()
                    d = clean(dict(case(M, key, f["phi"], check=check, **kw), chain=f["chain"], role=f["role"],
                                   unit=f["unit"], phi_dev_kV=f["phi_dev_kV"], x_max_kV=f["x_max_kV"]))
                    d["identity"] = ident
                    p.write_bytes(encode(d))
                rows[key] = d
                print(key, json.dumps(summary_line(d))[:400], flush=True)
    except InterruptedError:
        return 75
    doc = json.loads(OUT.read_bytes())
    doc["t322_fields"] = dict(source="T-322 chains: last walked knots (final) and the validated candidate (v<ci>)",
                              proof_cap_s_each=PROOF_CAP/4, identity=ident, cases=rows,
                              seconds=monotonic()-t0)
    OUT.write_bytes(encode(clean(doc)))
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("run", "t322"))
    a = ap.parse_args()
    return mode_run(a) if a.mode == "run" else mode_t322(a)


if __name__ == "__main__":
    sys.exit(main())
