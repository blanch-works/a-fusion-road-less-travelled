"""T-354: split plug with a captive positive reservoir, and trapped hot-electron ballast (Council 18 kill round batch Q).

Specification: notes/council18_kill_round.md rows Q · 08,22 and Q · 22 change (lines 97-98), verdict rows 08 and 22
(lines 53, 67), header lines 1-5 and the section 3 preamble (line 75); ideas A3 (notes/council18_seat_A.md lines 47-64),
C9 (notes/council18_seat_C.md rank 9) and D5 (notes/council18_seat_D.md lines 133-159). Sealed modules are imported,
never edited: t325_charge_fit (columns, pieces, solve, charge, family) and t322_charge (mesh, populations, contents).

The question: T-325 proved that no non-negative mixture of closed positive D orbits containing the dip b neutralises
the end cell (bin 2 misses by 0.0479 n0 against 0.005 on frozen baths; the beam side binds bins 22-23 against the
inner flank 8-12). Does a disconnected family of orbits admit a neutral solution at all, and at what power?

What changes against T-325 (each switch separately):
  * geometry (G): a field variant with no upstream sag, and every closed orbit interval of the face model kept as its
    own column (T-325 kept only the interval containing b):
      ridge: a 12 T pre-peak ridge on b->p (cos^2 bump centred on bin 21, half width 0.30 m; seat A's peak bottle);
      bump:  an 8 T inner-flank bump on T->b with a 4 T pocket on its T side (cos^2, half width 0.80 m; seat C9).
    Passing fuel and the kappa electron baths (T-322 section 4.1) are recomputed on each field; the potential Phi(z)
    on the faces is the drawn profile, unchanged (Phi at the ridge is what the profile gives there).
  * upstream electrons (U): independently supplied electrons on closed relativistic orbits whose T-side turning point
    lies in bins 0-4, p_par^2 c^2 = (W + e Phi)^2 - m^2 c^4 - 2 m mu B c^2 (W with rest energy), time weight
    (W + e Phi) dz / (p_par c^2), face model (p_par^2 linear in z across a cell, (W + e Phi) at the cell mean).
  * ring electrons (R): the same orbits with the T-side turning point in bins 5-15 (the rest of T->b; C9 and D5).
  * trapped fuel: the T-298 M_iii field frozen (scale 1) or removed (scale 0), the two brackets.
Electrons enter the minimax LP as non-negative columns of negative charge; everything else is T-325's LP (delta_j,
stations b05 / p05, 32 bins or 64 half bins).

Gates: T-325 recovered (drawn: minimax 14.61 / 0.0622 n0, bin 2 at -0.0479 n0, outer 0 kV 14.25 / 0.0601); bin doubling
32 -> 64 moves the minimax by < 5%. Mark (row Q · 08,22): minimax <= 0.005 n0 (t <= 1) with both stations within 10%
on 32 and 64 bins; A3 at 0.2 s plus electron support < 120 MW. Row Q · 22 change only on a row passing the charge gate:
electron columns priced for drag, pitch escape and escaping synchrotron (UNCHECKED hand formulae, bracketed), C9 <= 50
MW both ends with J > 0, D5 <= 40 MW per end and <= 0.15 n0. Every row here is on frozen baths: a pass is reported as
needing a new pump solve.

Modes (every start through scripts/launch.py, Rule W): run (CPU slot) writes findings/t354_split_plug.json.
"""
from __future__ import annotations

import argparse
import dataclasses
import json
import math
import shutil
import sys
from pathlib import Path
from time import monotonic

import numpy as np
from scipy.optimize import brentq, linprog

from c17_batches import ROOT, MIRROR, digest, encode
import t298_geometry as G
import t304_host as H
import t322_charge as C2
import t325_charge_fit as T5

HERE = Path(__file__).resolve()
OUT = ROOT/"findings/t354_split_plug.json"
CACHE = ROOT/"logs/t354/cases"
BACKUP = MIRROR/"t354"
T325_JSON = ROOT/"findings/t325_charge_fit.json"

MEC2 = H.MEC2
N0 = H.N0
KEV = 1.602176634e-16
E_CH = 1.602176634e-19
C_L = 299792458.
MU0 = 4e-7*math.pi
R_E = 2.8179403262e-15
SIGMA_T = 6.6524587321e-29
LNL = 20.
ME_J = MEC2*KEV

ROWS_ALL = list(range(96))+[T5.IB05, T5.IP05]     # regions: 32 bins, 64 half bins, b05, p05
POS32 = list(range(32))+[96, 97]
POS64 = list(range(32, 96))+[96, 97]
GRID_X = (128, 512)                               # generic (t, lambda) grid for the runs T-325's family lacks
EGRID = (96, 2)                                   # electron energies, kappa points per face-turn interval
X2 = dict(family=(128, 256), generic=(256, 1024), egrid=(192, 4))   # doubled orbit sets (refinement check)
K_E = (1., 3000.)                                 # keV, kinetic energy at Phi = 0
RIDGE = dict(B=12., half=.30, bin=21)
BUMP = dict(B=8., Bmin=4., half=.80)
TAU_R = .2                                        # s, A3's replacement time
F_SYNC_CREDIT = math.sqrt(1-.8)                   # C9's wall credit (R_w = 0.8) as the optimistic synchrotron bracket
CHUNK = 4096
FIELDS = ("base", "ridge", "bump")


# ---------------------------------------------------------------- fields

def B0_of(z):
    return 5.*G.profile("M").r(np.asarray(z, float))


def shape(z, zc, half):
    x = (np.asarray(z, float)-zc)/half
    return np.where(np.abs(x) < 1, np.cos(.5*math.pi*x)**2, 0.)


def ridge_field(M):
    """12 T ridge on b->p centred on bin 21: B = B_drawn + a cos^2, a set so that max B = 12 T."""
    q, h = RIDGE["bin"], RIDGE["half"]
    zc = .5*(M.zlo[q]+M.zhi[q])
    zz = np.linspace(zc-h, zc+h, 8001)
    b0, s = B0_of(zz), shape(zz, zc, h)
    a = brentq(lambda a: float(np.max(b0+a*s))-RIDGE["B"], 0., 40., xtol=1e-12)
    z = np.asarray(M.g.z, float)
    r = np.asarray(M.g.r, float)+a*shape(z, zc, h)/5.
    return r, dict(zc_m=float(zc), half_m=h, amplitude_T=float(a))


def bump_field(M):
    """8 T bump on T->b with a 4 T pocket on its T side: B = B_drawn + a cos^2, (zc, a) solved for max 8 T and
    pocket minimum 4 T."""
    h = BUMP["half"]

    def a_of(zc):
        zz = np.linspace(zc-h, zc+h, 8001)
        b0, s = B0_of(zz), shape(zz, zc, h)
        return brentq(lambda a: float(np.max(b0+a*s))-BUMP["B"], 0., 60., xtol=1e-12)

    def pocket(zc):
        a = a_of(zc)
        zz = np.linspace(0., zc+h, 40001)
        B = B0_of(zz)+a*shape(zz, zc, h)
        i = int(np.argmax(np.where(zz >= zc-h, B, -np.inf)))
        return float(np.min(B[:i+1]))
    lo = brentq(lambda zc: float(B0_of(zc-h))-7.9, 2.+h, 5.9-h)
    zc = brentq(lambda zc: pocket(zc)-BUMP["Bmin"], lo, 6.-h-.05, xtol=1e-10)
    a = a_of(zc)
    z = np.asarray(M.g.z, float)
    r = np.asarray(M.g.r, float)+a*shape(z, zc, h)/5.
    return r, dict(zc_m=float(zc), half_m=h, amplitude_T=float(a))


def field_mesh(M, r_new):
    """T-322 Mesh with the field replaced: region weights, volumes, ceilings and B ranges recomputed exactly as in
    t322_charge.build_mesh (same regions and Gauss rule)."""
    g = dataclasses.replace(M.g, r=np.asarray(r_new, float).copy())
    z, B = np.asarray(g.z, float), 5*np.asarray(g.r, float)
    nf, nreg = g.nf, len(M.names)
    Wf, Vc, ceil = np.zeros((nreg, nf)), np.zeros((nreg, nf-1)), np.zeros(nreg)
    Bmin, Bmax = np.zeros(nreg), np.zeros(nreg)
    xs, ws = np.polynomial.legendre.leggauss(8)
    area = lambda bb: 2*math.pi*H.A_C**2*H.B_C/bb
    for q in range(nreg):
        lo, hi = M.zlo[q], M.zhi[q]
        bs = []
        for c in range(nf-1):
            a0, a1 = max(lo, z[c]), min(hi, z[c+1])
            if a1 <= a0:
                continue
            zz = a0+(a1-a0)*.5*(xs+1)
            t = (zz-z[c])/(z[c+1]-z[c])
            Bz = B[c]+(B[c+1]-B[c])*t
            w = .5*(a1-a0)*ws*area(Bz)
            Wf[q, c] += float(np.sum(w*(1-t)))
            Wf[q, c+1] += float(np.sum(w*t))
            Vc[q, c] += float(np.sum(w))
            ceil[q] += float(np.sum(w*C2.ceil_beta(Bz/25.)))
            bs += [B[c]+(B[c+1]-B[c])*(a0-z[c])/(z[c+1]-z[c]), B[c]+(B[c+1]-B[c])*(a1-z[c])/(z[c+1]-z[c])]
        Bmin[q], Bmax[q] = min(bs), max(bs)
    return dataclasses.replace(M, g=g, Wf=Wf, Vc=Vc, V=Vc.sum(1), ceil=ceil, Bmin=Bmin, Bmax=Bmax)


def field_info(Mf, info):
    g = Mf.g
    z, B = np.asarray(g.z, float), 5*np.asarray(g.r, float)
    b, p = g.b_face, g.p_face
    out = dict(info)
    out["anchors_T"] = dict(T=float(B[0]), b=float(B[b]), p=float(B[p]), O=float(B[-1]))
    if "zc_m" in info and info["zc_m"] < z[b]:
        leg = slice(0, b+1)
        i = int(np.argmax(np.where((z[leg] >= info["zc_m"]-info["half_m"]), B[leg], -np.inf)))
        out["face_max_T"] = float(B[i])
        out["face_pocket_min_T"] = float(np.min(B[:i+1]))
        out["pocket_z_m"] = [float(z[int(np.argmin(B[:i+1]))]), float(z[i])]
    elif "zc_m" in info:
        leg = slice(b, p+1)
        out["face_max_T"] = float(np.max(B[leg]))
        i = b+int(np.argmax(B[leg]))
        out["bottle_min_T"] = float(np.min(B[i:]))
        out["ridge_z_m"] = float(z[i])
    return out


# ---------------------------------------------------------------- closed runs and their columns

def closed_runs(P):
    """(row, first face, last face) of every maximal run of P > 0 that touches neither end face (T, O)."""
    pos = P > 0
    nf = pos.shape[1]
    d = np.diff(np.pad(pos, ((0, 0), (1, 1))).astype(np.int8), axis=1)
    rs, s = np.nonzero(d == 1)
    re, e1 = np.nonzero(d == -1)
    if not np.array_equal(rs, re):
        raise RuntimeError("run bookkeeping")
    e = e1-1
    ok = (s > 0) & (e < nf-1)
    return rs[ok], s[ok], e[ok]


def run_columns(M, P, s, e, pcs, wcell=None):
    """Time fractions per region (rows of pcs) for runs given by their face values P (runs x faces) and first / last
    faces; flight 2 dz w / (sqrt P1 + sqrt P2) clipped to P >= 0 (T-325's gfun); w = per-cell weight or 1.
    Returns A (regions x runs) and the per-cell time fractions (runs x cells)."""
    dz = np.diff(np.asarray(M.g.z, float))
    cid = np.arange(len(dz))
    inside = (cid[None, :] >= (s-1)[:, None]) & (cid[None, :] <= e[:, None])
    w = 1. if wcell is None else wcell
    ct = np.where(inside, 2*dz[None, :]*T5.gfun(P[:, :-1], P[:, 1:])*w, 0.)
    tot = ct.sum(1)
    A = np.zeros((len(pcs), len(s)))
    for q, (cs, s0, s1, al) in enumerate(pcs):
        if al:
            A[q] = ct[:, cs].sum(1)
        else:
            Fa = P[:, cs]*(1-s0)+P[:, cs+1]*s0
            Fb = P[:, cs]*(1-s1)+P[:, cs+1]*s1
            tq = 2*(s1-s0)*dz[cs]*T5.gfun(Fa, Fb)*(1. if wcell is None else wcell[:, cs])
            A[q] = np.where(inside[:, cs], tq, 0.).sum(1)
    return A/tot[None, :], ct/tot[:, None]


def ion_columns(Mf, phi_kv, tt, ll, pcs, mode, check=lambda: None):
    """Closed ion runs of F = 1 - lambda r - t phi. mode 'b': the run containing b (T-325's family, one per point);
    'rest': every other closed run plus b-runs outside T-325's lambda window on this field."""
    g = Mf.g
    r = np.asarray(g.r, float)
    ph = np.asarray(phi_kv, float)/30.
    phc = .5*(ph[:-1]+ph[1:])*30.
    b = g.b_face
    out = dict(A=[], t=[], lam=[], s=[], e=[], b_in=[], K=[])
    for c0 in range(0, len(tt), CHUNK):
        check()
        t, lam = np.asarray(tt[c0:c0+CHUNK], float), np.asarray(ll[c0:c0+CHUNK], float)
        F = 1.-lam[:, None]*r[None, :]-t[:, None]*ph[None, :]
        ro, s, e = closed_runs(F)
        b_in = (s <= b) & (e >= b)
        if mode == "b":
            keep = b_in
            if np.any(np.bincount(ro[keep], minlength=len(t)) > 1):
                raise RuntimeError("two b-runs on one orbit")
        else:
            tu, inv = np.unique(t[ro], return_inverse=True)
            lo_hi = np.array([T5.lam_range(Mf, phi_kv, tv) for tv in tu]).reshape(-1, 2)[inv]
            win = (lam[ro] > lo_hi[:, 0]) & (lam[ro] < lo_hi[:, 1])
            keep = ~(b_in & win)
        ro, s, e, b_in = ro[keep], s[keep], e[keep], b_in[keep]
        if not len(ro):
            continue
        A, ctf = run_columns(Mf, F[ro], s, e, pcs)
        with np.errstate(divide="ignore"):
            W = np.where(t[ro] > 0, 30./np.where(t[ro] > 0, t[ro], 1.), np.inf)
        out["A"].append(A)
        out["t"].append(t[ro]), out["lam"].append(lam[ro]), out["s"].append(s), out["e"].append(e)
        out["b_in"].append(b_in), out["K"].append(W-ctf@phc)
    if not out["A"]:
        return dict(A=np.zeros((len(pcs), 0)), t=np.zeros(0), lam=np.zeros(0), s=np.zeros(0, int),
                    e=np.zeros(0, int), b_in=np.zeros(0, bool), K=np.zeros(0))
    return {k: (np.hstack(v) if k == "A" else np.concatenate(v)) for k, v in out.items()}


def generic_grid(Mf, phi_kv, nt=GRID_X[0], nl=GRID_X[1]):
    r = np.asarray(Mf.g.r, float)
    ph = np.asarray(phi_kv, float)/30.
    T, L = [], []
    for t in np.linspace(0., T5.T_MAX, nt):
        hi = min(float(np.max((1.-t*ph)/r)), T5.LAM_CAP)
        if hi <= T5.LAM_MIN:
            continue
        T.append(np.full(nl, t)), L.append(T5.LAM_MIN+(hi-T5.LAM_MIN)*(np.arange(nl)+.5)/nl)
    return np.concatenate(T), np.concatenate(L)


def electron_rates(Ec, kap, rc, Bc, nloc):
    """Per electron, per cell: drag (W), gross synchrotron (W), 90-degree deflection rate (1/s), kinetic energy (keV).
    Ec total energy (keV), p_perp^2 c^2 = kap rc (keV^2), nloc bath electron density (m^-3). UNCHECKED hand forms:
    drag 4 pi r_e^2 m c^3 n lnL / beta on the bath electrons; synchrotron 2 sigma_T c (B^2 / 2 mu0) (p_perp / m c)^2;
    deflection (1 + Z) 4 pi r_e^2 c n lnL / (gamma^2 beta^3), Z = 1."""
    gam = np.maximum(Ec/MEC2, 1.+1e-12)
    beta = np.sqrt(1.-1./gam**2)
    drag = 4*math.pi*R_E**2*ME_J*C_L*nloc*LNL/beta
    sync = 2*SIGMA_T*C_L*(Bc**2/(2*MU0))*np.maximum(kap[:, None]*rc[None, :], 0.)/MEC2**2
    nud = 2*4*math.pi*R_E**2*C_L*nloc*LNL/(gam**2*beta**3)
    return drag, sync, nud, Ec-MEC2


def electron_levels(u, r, per):
    """kappa levels per energy row: `per` points inside every interval between consecutive distinct face values of
    u / r (u > 0), so every turning-face topology of the face model is sampled (the turns near the 25 T choke occupy a
    sliver of a uniform kappa range)."""
    fr = (np.arange(per)+1.)/(per+1.)
    W, K = [], []
    for i in range(u.shape[0]):
        v = np.unique((u[i]/r)[u[i] > 0])
        v = np.concatenate([[0.], v])
        k = (v[:-1, None]+np.diff(v)[:, None]*fr[None, :]).ravel()
        W.append(np.full(len(k), i)), K.append(k)
    return np.concatenate(W), np.concatenate(K)


def electron_columns(Mf, phi_kv, pcs, pop, grid=EGRID, check=lambda: None):
    """Closed relativistic electron runs, classified by the bin of the T-side turning cell: 'up' bins 0-4, 'ring'
    bins 5-15; runs turning beyond b on both sides are not proposed by any seat and are dropped."""
    g = Mf.g
    r = np.asarray(g.r, float)
    B = 5*r
    ph = np.asarray(phi_kv, float)
    rc, Bc = .5*(r[:-1]+r[1:]), .5*(B[:-1]+B[1:])
    nb = (pop["ne"]+pop["nw"]+pop["nh"])*N0
    nloc = .5*(nb[:-1]+nb[1:])
    Ks = np.geomspace(K_E[0], K_E[1], grid[0])
    W = MEC2+Ks
    E = W[:, None]+ph[None, :]
    u = E**2-MEC2**2
    wi, kap = electron_levels(u, r, grid[1])
    out = {c: dict(A=[], K_inf=[], kap=[], s=[], e=[], K=[], drag=[], sync=[], nud=[], Rmax=[], Rmin=[])
           for c in ("up", "ring")}
    for c0 in range(0, len(wi), CHUNK):
        check()
        iw, kp = wi[c0:c0+CHUNK], kap[c0:c0+CHUNK]
        scale = (W[iw]**2-MEC2**2)
        P = (u[iw]-kp[:, None]*r[None, :])/scale[:, None]
        ro, s, e = closed_runs(P)
        cell = g.bin_of[s-1]
        cls = np.where(cell <= 4, 0, np.where(cell <= 15, 1, 2))
        for ci, cname in ((0, "up"), (1, "ring")):
            m = cls == ci
            if not np.any(m):
                continue
            o, ss, ee = ro[m], s[m], e[m]
            Er = E[iw[o]]
            Ec = .5*(Er[:, :-1]+Er[:, 1:])
            A, ctf = run_columns(Mf, P[o], ss, ee, pcs, wcell=Ec)
            drag, sync, nud, Kc = electron_rates(Ec, kp[o], rc, Bc, nloc[None, :])
            fid = np.arange(g.nf)
            inrun = (fid[None, :] >= ss[:, None]) & (fid[None, :] <= ee[:, None])
            bmin = np.min(np.where(inrun, B[None, :], np.inf), axis=1)
            bt = np.stack([B[ss-1], B[ee+1]], axis=1)
            d = out[cname]
            d["A"].append(A), d["K_inf"].append(Ks[iw[o]]), d["kap"].append(kp[o]), d["s"].append(ss)
            d["e"].append(ee), d["K"].append(np.sum(ctf*Kc, 1)), d["drag"].append(np.sum(ctf*drag, 1))
            d["sync"].append(np.sum(ctf*sync, 1)), d["nud"].append(np.sum(ctf*nud, 1))
            d["Rmax"].append(bt.max(1)/bmin), d["Rmin"].append(bt.min(1)/bmin)
    res = {}
    for cname, d in out.items():
        if d["A"]:
            res[cname] = {k: (np.hstack(v) if k == "A" else np.concatenate(v)) for k, v in d.items()}
        else:
            res[cname] = dict(A=np.zeros((len(pcs), 0)), **{k: np.zeros(0) for k in d if k != "A"})
    return res


def electron_cost(d, opt):
    """MW per n0 m^3 of inventory: drag + escaping synchrotron + pitch escape (kinetic energy per escape over the
    Post-type time log10(R_m) / nu_d). opt True: C9's wall credit on synchrotron and R_m from the stronger turn;
    False: no credit and R_m from the weaker turn (floor 1.05)."""
    Rm = np.maximum(d["Rmax"] if opt else d["Rmin"], 1.05)
    pitch = d["K"]*KEV*d["nud"]/np.log10(Rm)
    sync = d["sync"]*(F_SYNC_CREDIT if opt else 1.)
    return N0*(d["drag"]+sync+pitch)/1e6


# ---------------------------------------------------------------- one field

def build_field(M, name, phi_kv, pcs, check=lambda: None, x2=False):
    t0 = monotonic()
    fam, gen, eg = (X2["family"], X2["generic"], X2["egrid"]) if x2 else (T5.GRID, GRID_X, EGRID)
    if name == "base":
        r, info = np.asarray(M.g.r, float).copy(), {}
    elif name == "ridge":
        r, info = ridge_field(M)
    elif name == "bump":
        r, info = bump_field(M)
    else:
        raise KeyError(name)
    Mf = field_mesh(M, r)
    pop = C2.populations(Mf, phi_kv)
    tt, ll, _ = T5.family(Mf, phi_kv, *fam)
    I1 = ion_columns(Mf, phi_kv, tt, ll, pcs, "b", check)
    gt, gl = generic_grid(Mf, phi_kv, *gen)
    I2 = ion_columns(Mf, phi_kv, gt, gl, pcs, "rest", check)
    E = electron_columns(Mf, phi_kv, pcs, pop, grid=eg, check=check)
    info = field_info(Mf, info)
    info.update(n_ion_b=int(I1["A"].shape[1]), n_ion_rest=int(I2["A"].shape[1]),
                n_ion_rest_disconnected=int(np.sum(~I2["b_in"])), n_e_up=int(E["up"]["A"].shape[1]),
                n_e_ring=int(E["ring"]["A"].shape[1]), seconds=monotonic()-t0)
    if name == "ridge":
        ph = np.asarray(phi_kv, float)
        i = int(np.argmin(np.abs(np.asarray(Mf.g.z)-info["ridge_z_m"])))
        info["phi_ridge_kV"] = float(ph[i])
        info["Kperp_min_actual_keV"] = float((180.-ph[i])/(12./4.15-1))
        info["Kperp_min_actual_bottle_keV"] = float((180.-ph[i])/(12./info["bottle_min_T"]-1))
    return dict(name=name, Mf=Mf, pop=pop, I1=I1, I2=I2, E=E, info=info)


# ---------------------------------------------------------------- one case

def rows_of(nb):
    return POS32 if nb == 32 else POS64


def case(M, F, phi_kv, *, geo, up, ring, ftr, nb, price=False):
    pos = rows_of(nb)
    rows = [ROWS_ALL[i] for i in pos]
    Mf = F["Mf"]
    Q, V, delta = T5.charge(Mf, phi_kv, F["pop"], rows, ftr_scale=float(ftr))
    tol = V*delta
    blocks = [("ion_b", F["I1"]["A"][pos], 1.)]
    if geo:
        blocks.append(("ion_rest", F["I2"]["A"][pos], 1.))
    if up:
        blocks.append(("e_up", F["E"]["up"]["A"][pos], -1.))
    if ring:
        blocks.append(("e_ring", F["E"]["ring"]["A"][pos], -1.))
    Acomb = np.hstack([sg*a for _, a, sg in blocks])
    cuts = np.cumsum([0]+[a.shape[1] for _, a, _ in blocks])
    names = [M.names[q] for q in rows]
    sol = T5.solve(Acomb, Q, tol)
    sa = T5.solve(Acomb, Q, V.copy())
    ib, ip = len(rows)-2, len(rows)-1
    st = {nm: float(sol["resid"][i]/Q[i]) for nm, i in (("b05", ib), ("p05", ip))}
    sign = [dict(region=names[i], need_n0=float(Q[i]/V[i]), ratio=float(-Q[i]/tol[i]))
            for i in range(len(rows)) if Q[i] < -tol[i]]
    score = np.abs(sol["resid"])/tol
    top = np.argsort(-score)[:6]
    inv = {nm: float(np.sum(sol["x"][cuts[k]:cuts[k+1]])) for k, (nm, _, _) in enumerate(blocks)}
    dens = {}
    for k, (nm, a, sg) in enumerate(blocks):
        cont = a@sol["x"][cuts[k]:cuts[k+1]]/V
        dens[nm] = dict(peak_n0=float(np.max(cont[:-2])), at=names[int(np.argmax(cont[:-2]))])
    out = dict(geo=geo, up=up, ring=ring, ftr=ftr, nbins=nb, n_cols=int(Acomb.shape[1]),
               t=sol["t"], t_abs_n0=sa["t"], stations=st,
               worst=[dict(region=names[i], resid_n0=float(sol["resid"][i]/V[i]), need_n0=float(Q[i]/V[i]),
                           ratio=float(score[i])) for i in top],
               sign_test=sign, inventory_n0m3=inv, peak_density=dens)
    if nb == 32:
        out["resid_n0"] = [float(v) for v in sol["resid"]/V]
        out["need_n0"] = [float(v) for v in Q/V]
    # the gate: t <= 1 with the stations held to 10% as well
    gate = None
    if sol["t"] <= 1.:
        tol2 = tol.copy()
        for i in (ib, ip):
            tol2[i] = min(tol[i], .1*abs(Q[i]))
        gate = T5.solve(Acomb, Q, tol2)["t"]
        out["t_gate"] = gate
        fin = finite_mask(F, blocks)
        out["t_gate_finite"] = T5.solve(Acomb[:, fin], Q, tol2)["t"]
        out["passes_finite"] = bool(out["t_gate_finite"] <= 1.)
        if price:
            out["power"] = power(F, blocks, cuts, Acomb, Q, tol2, pos, V, names)
    out["passes"] = bool(gate is not None and gate <= 1.)
    return out


def finite_mask(F, blocks):
    """Columns with finite energy: T-325's family includes t = 0 (W infinite), which no power can supply."""
    m = []
    for nm, a, _ in blocks:
        if nm == "ion_b":
            m.append(F["I1"]["t"] > 0)
        elif nm == "ion_rest":
            m.append(F["I2"]["t"] > 0)
        else:
            m.append(np.ones(a.shape[1], bool))
    return np.concatenate(m)


def block_data(F, nm):
    return {"ion_b": F["I1"], "ion_rest": F["I2"], "e_up": F["E"]["up"], "e_ring": F["E"]["ring"]}[nm]


def power(F, blocks, cuts, Acomb, Q, tol2, pos, V, names):
    """Least power among the neutral solutions (MW, both ends): ions at their orbit-mean kinetic energy over 0.2 s
    (A3's ideal replacement; W infinite columns dropped), electrons at electron_cost (two brackets)."""
    res = {}
    for opt in (True, False):
        cost = []
        for nm, a, _ in blocks:
            d = block_data(F, nm)
            cost.append(N0*d["K"]*KEV/TAU_R/1e6 if nm.startswith("ion") else electron_cost(d, opt))
        cost = np.concatenate(cost)
        fin = np.isfinite(cost)
        A_ = Acomb[:, fin]
        r = linprog(cost[fin], A_ub=np.vstack([A_, -A_]), b_ub=np.concatenate([Q+tol2, tol2-Q]),
                    bounds=(0, None), method="highs")
        key = "optimistic" if opt else "conservative"
        if r.status != 0:
            res[key] = dict(status=r.message)
            continue
        x = np.zeros(len(cost))
        x[fin] = r.x
        parts = {nm: float(cost[cuts[k]:cuts[k+1]][fin[cuts[k]:cuts[k+1]]]@x[cuts[k]:cuts[k+1]][fin[cuts[k]:cuts[k+1]]])
                 for k, (nm, _, _) in enumerate(blocks)}
        inv = {nm: float(np.sum(x[cuts[k]:cuts[k+1]])) for k, (nm, _, _) in enumerate(blocks)}
        used = {}
        for k, (nm, a, _) in enumerate(blocks):
            xs = x[cuts[k]:cuts[k+1]]
            if xs.sum() <= 0:
                continue
            d = block_data(F, nm)
            on = xs > 1e-9*xs.max()
            cont = a@xs/V
            used[nm] = dict(peak_n0=float(np.max(cont[:-2])), peak_at=names[int(np.argmax(cont[:-2]))],
                            K_mean_keV=float(xs[on]@d["K"][on]/xs[on].sum()), K_range_keV=[float(d["K"][on].min()),
                                                                                 float(d["K"][on].max())],
                            n_used=int(on.sum()))
            if nm.startswith("ion"):
                used[nm]["W_max_keV"] = float(30./d["t"][on].min())
                used[nm]["disconnected_share"] = float(xs[~d["b_in"]].sum()/xs.sum())
        res[key] = dict(total_MW=float(r.fun), parts_MW=parts, inventory_n0m3=inv, used=used)
    return res


# ---------------------------------------------------------------- hand numbers (every one UNCHECKED in the note)

def hand_numbers(M):
    area = lambda B, Bc: 2*math.pi*1.644**2*Bc/B          # two ends
    e5 = area(4.15, 5.)*1.*.25*N0*200.*KEV
    e3 = area(4.15, 3.)*1.*.25*N0*200.*KEV
    g3 = 1+300./MEC2
    g2 = 1+200./MEC2
    ub4, ub7 = 16./(2*MU0), 49./(2*MU0)
    p_e300 = 2*SIGMA_T*C_L*ub4*(g3**2-1)
    p_e200 = 2*SIGMA_T*C_L*ub7*(g2**2-1)
    pv300 = (g3**2-1)/g3*MEC2
    v812 = float(np.sum(M.V[8:13]))
    n_c9 = 4.1e19
    return dict(
        Kperp_min_full_descent_keV=210./(12./4.15-1),
        E_bottles_5T_MJ=e5/1e6, P_bottles_5T_MW=e5/TAU_R/1e6,
        E_bottles_3T_MJ=e3/1e6, P_bottles_3T_MW=e3/TAU_R/1e6,
        D5_charge_C=.410*N0*E_CH, D5_electrons=.410*N0, D5_energy_MJ_per_end=.410*N0*200.*KEV/1e6,
        D5_power_MW_per_end_100ms_10ms=[.410*N0*200.*KEV/.1/1e6, .410*N0*200.*KEV/.01/1e6],
        D5_sync_7T_200keV_MW_per_end=.410*N0*p_e200/1e6,
        C9_energy_MJ=n_c9*300.*KEV/1e6, C9_sync_gross_4T_MW=n_c9*p_e300/1e6,
        C9_volume_m3_at_012=n_c9/(.12*N0), V_bins_8_12_m3=v812,
        beta_perp_012_4T_300keV_relativistic=.12*N0*pv300/2*KEV/ub4,
        beta_perp_012_4T_300keV_nonrel=.12*N0*300.*KEV/ub4,
        C9_drag_time_s_at_0073n0=300.*KEV/(4*math.pi*R_E**2*ME_J*C_L*.073*N0*LNL/math.sqrt(1-1/g3**2)))


# ---------------------------------------------------------------- run

def code_identity():
    return {p.name: digest(p.read_bytes())[:16] for p in
            [HERE, ROOT/"scripts/t325_charge_fit.py", ROOT/"scripts/t322_charge.py", ROOT/"scripts/t304_host.py",
             ROOT/"scripts/t298_geometry.py"]}


def case_keys():
    keys = []
    for f in FIELDS:
        for up in (0, 1):
            for ring in (0, 1):
                for ftr in (1, 0):
                    for nb in (32, 64):
                        keys.append(f"{f}_U{up}_R{ring}_f{ftr}_n{nb}")
    return keys+["base_all_U0_R0_f1_n32", "outer0_U0_R0_f1_n32", "x2_ridge_U0_R1_f0_n32", "x2_ridge_U0_R1_f0_n64"]


def stored_t325():
    d = json.loads(T325_JSON.read_bytes())["cases"]
    out = {}
    for k in ("drawn_main", "outer0_main", "drawn_64bins"):
        c = d[k]
        out[k] = dict(t=c["norm"]["t"], t_abs=c["abs"]["t_n0"],
                      sign=[(s["region"], s["Q_over_V"], s["ratio"]) for s in c["sign_test"]])
    return out


def mode_run(args):
    from opentrap.runctl import PauseRequest, RunReporter, Phase, lower_priority
    lower_priority()
    pause = PauseRequest()
    M = C2.mesh(1)
    keys = case_keys()
    rep = RunReporter(title="T-354 split plug charge fit", kind="generic", uses_gpu=False,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"T-354:{CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Fields", keys=list(FIELDS)+["outer0", "ridge_x2"], weights_quality="prior"),
              Phase("Cases", keys=keys, weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    CACHE.mkdir(parents=True, exist_ok=True)
    ident = code_identity()
    t0 = monotonic()
    drawn = T5.drawn_phi(M)
    pcs = T5.pieces(M, ROWS_ALL)
    doc = dict(test="T-354", identity=ident, hand=hand_numbers(M), t325_stored=stored_t325(), fields={}, cases={})
    Fs = {}
    try:
        for f in FIELDS:
            check()
            rep.unit_started("Fields", f)
            Fs[f] = build_field(M, f, drawn, pcs, check)
            doc["fields"][f] = Fs[f]["info"]
            rep.unit_done("Fields", f)
            print("field", f, json.dumps(Fs[f]["info"])[:400], flush=True)
        rep.unit_started("Fields", "outer0")
        o0 = T5.outer0_phi(M)
        Fo = dict(Mf=M, pop=C2.populations(M, o0), I1=ion_columns(M, o0, *T5.family(M, o0, *T5.GRID)[:2], pcs, "b"))
        rep.unit_done("Fields", "outer0")
        for key in keys:
            p = CACHE/f"{key}.json"
            if p.exists():
                d = json.loads(p.read_bytes())
                if d.get("identity") == ident:
                    doc["cases"][key] = d
                    rep.unit_done("Cases", key)
                    continue
            check()
            rep.unit_started("Cases", key)
            parts = key.split("_")
            if key.startswith("outer0"):
                d = case(M, Fo, o0, geo=False, up=False, ring=False, ftr=1, nb=32)
            elif key.startswith("x2_"):
                if "ridge_x2" not in Fs:
                    rep.unit_started("Fields", "ridge_x2")
                    Fs["ridge_x2"] = build_field(M, "ridge", drawn, pcs, check, x2=True)
                    doc["fields"]["ridge_x2"] = Fs["ridge_x2"]["info"]
                    rep.unit_done("Fields", "ridge_x2")
                    print("field ridge_x2", json.dumps(Fs["ridge_x2"]["info"])[:400], flush=True)
                d = case(M, Fs["ridge_x2"], drawn, geo=True, up=False, ring=True, ftr=0, nb=int(parts[-1][1:]),
                         price=True)
            elif key.startswith("base_all"):
                d = case(M, Fs["base"], drawn, geo=True, up=False, ring=False, ftr=1, nb=32)
            else:
                f = parts[0]
                d = case(M, Fs[f], drawn, geo=(f != "base"), up=parts[1] == "U1", ring=parts[2] == "R1",
                         ftr=int(parts[3][1:]), nb=int(parts[4][1:]), price=True)
            d["identity"] = ident
            p.write_bytes(encode(T5.clean(d)))
            doc["cases"][key] = T5.clean(d)
            rep.unit_done("Cases", key)
            print(key, f"t {d['t']:.4g} abs {d['t_abs_n0']:.4g} st {d['stations']} pass {d['passes']}", flush=True)
    except InterruptedError:
        rep.close("paused", "PAUSE requested")
        return 75
    doc["summary"] = summarise(doc)
    doc["seconds"] = monotonic()-t0
    OUT.write_bytes(encode(T5.clean(doc)))
    BACKUP.mkdir(parents=True, exist_ok=True)
    shutil.copy2(OUT, BACKUP/OUT.name)
    rep.close("finished", "")
    return 0


def summarise(doc):
    C = doc["cases"]
    st = doc["t325_stored"]
    s = {}
    b = C["base_U0_R0_f1_n32"]
    s["recovery"] = dict(drawn_t=b["t"], drawn_t_stored=st["drawn_main"]["t"], drawn_abs=b["t_abs_n0"],
                         drawn_abs_stored=st["drawn_main"]["t_abs"], sign_test=b["sign_test"],
                         outer0_t=C["outer0_U0_R0_f1_n32"]["t"], outer0_t_stored=st["outer0_main"]["t"],
                         outer0_abs=C["outer0_U0_R0_f1_n32"]["t_abs_n0"], outer0_abs_stored=st["outer0_main"]["t_abs"],
                         base_all_t=C["base_all_U0_R0_f1_n32"]["t"])
    s["recovery"]["pass"] = bool(abs(b["t"]/st["drawn_main"]["t"]-1) < 1e-4 and
                                 abs(C["outer0_U0_R0_f1_n32"]["t"]/st["outer0_main"]["t"]-1) < 1e-4)
    tab, dbl = [], []
    for f in FIELDS:
        for up in (0, 1):
            for ring in (0, 1):
                for ftr in (1, 0):
                    a, c = C[f"{f}_U{up}_R{ring}_f{ftr}_n32"], C[f"{f}_U{up}_R{ring}_f{ftr}_n64"]
                    mv = 0. if max(a["t"], c["t"]) < 1e-9 else c["t"]/max(a["t"], 1e-9)-1
                    dbl.append(abs(mv))
                    tab.append(dict(field=f, up=up, ring=ring, ftr=ftr, t32=a["t"], t64=c["t"], abs32=a["t_abs_n0"],
                                    abs64=c["t_abs_n0"], doubling=mv, st32=a["stations"], st64=c["stations"],
                                    passes=bool(a["passes"] and c["passes"]),
                                    passes_finite=bool(a.get("passes_finite") and c.get("passes_finite")),
                                    t_gate_finite=[a.get("t_gate_finite"), c.get("t_gate_finite")],
                                    power32=a.get("power"), power64=c.get("power")))
    s["table"] = tab
    s["doubling_max"] = max(dbl)
    s["doubling_pass"] = bool(max(dbl) < .05)
    s["any_pass"] = any(r["passes"] for r in tab)
    s["doubling_passing_rows"] = max([abs(r["doubling"]) for r in tab if r["passes"]] or [0.])
    s["x2_ridge"] = {k: C[k] for k in ("x2_ridge_U0_R1_f0_n32", "x2_ridge_U0_R1_f0_n64")}
    return s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("run",))
    a = ap.parse_args()
    return mode_run(a)


if __name__ == "__main__":
    sys.exit(main())
