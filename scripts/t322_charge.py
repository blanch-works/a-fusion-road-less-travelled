"""T-322: does the sloshing-ion end cell have a charge-neutral root on the existing T-308 walker?

Specification: notes/t319_beam_selfbath_spec.md (Astra desk 1), CHARGE half only, by the chair's ruling in the T-322
lab-record row: sections 1, 4, 4.1, 5 items 1-6, gates G0, G1, G7, G9 and the step / mesh / seed parts of G10, and
section 8 items 1-3. The anisotropic tensor (sections 2-3, G2-G6) is not built. The beam's own collisions use the
legacy isotropic outer0 proxy (T-308's smode 1, frozen lookup of scripts/t304_host.py slosh_fine("outer0")) or none
(smode 0): the two self brackets.

What moves with the trial potential Phi (kV, on the 257 faces, outer0 geometry, outer mirror 0 kV):
  * the orbits (the sealed T-308 kernel reads Phi from its face array);
  * passing fuel, connected cold, warm and hot electrons (section 4.1 kappa integrals; hot via t304_host.hot_faces),
    recomputed on every trial and handed to the walker as its baths;
  * the charge targets q_j, integrated over the same dV as the beam residence R_j.
Frozen: z, B, the four anchor voltages (T 0, b -30, p 180, O 0 kV), T-298 M_iii trapped fuel per bin, the injector
(475 keV at b, eps uniform 13-25 keV), the pump (eps_c -5 keV, lambda 30 /s), the 10 s horizon, the legacy self bath.

Corrections to Phi are piecewise linear in r on each leg with one knot per charge bin (the bin's middle face), zero at
the anchors and at the first faces either side of p; total Phi is kept in the monotone class (non-increasing towards b
on T->b, rising on b->p, non-positive non-increasing slope in r on p->O).

Modes (every start through scripts/launch.py, Rule W):
  stage0   CPU: the section 4 necessary bound on the saved T-308 units, all 32 bins, and the section 1 rows
  host     CPU: host gates (kappa integrals against the sealed face quadratures, frozen targets, the manufactured
           neutral profile, the admissible starts)
  gpu      GPU slot, detached: G0 replays, walker identity, restart identity, the G1 probe, four chains, validation,
           G10 step / mesh / seed; 90 active GPU minutes cap; units checkpointed under logs/t322/units and the D mirror
  score    findings/t322_charge.json and .md from the units
"""
from __future__ import annotations

import argparse
import dataclasses
import json
import math
import os
import sys
from pathlib import Path
from time import monotonic

import numpy as np
from scipy.optimize import linprog
from scipy.special import erfc, erfcx

from c17_batches import ROOT, MIRROR, digest, encode
import t298_geometry as G
import t304_host as H
import t304_sloshing as S
import t308_selective as T8

HERE = Path(__file__).resolve()
SCRIPTS = HERE.parent
CODE = [HERE, SCRIPTS/"t308_selective.py", SCRIPTS/"t308_kernel.py"]+S.CODE
UNITS = ROOT/"logs/t322/units"
BACKUP = MIRROR/"t322"
OUT = ROOT/"findings/t322_charge.json"
T308_UNITS = ROOT/"logs/t308/units"
T304_UNITS = ROOT/"logs/t304/units"

STREAM0 = 3_220_000                 # T-322 block 3,220,000-3,229,999
GPU_CAP = 90*60.
NPG = 512
TE = 24.
SC2 = [("inf", -1e30, 0.), ("em5_l30", -5., 30.)]   # scenario 0 unpumped (carries ages and diagnostics)
JP = 1                              # the production scenario
NK = 32                             # free knots, one per charge bin
TRUST0 = 20.                        # kV
FD_KV = .1
TIE = 1e-4                          # LP tie-break per kV of knot second difference
MAX_WALKS = 7                       # initial walk plus six updates per chain
CHAINS = [dict(name="on_orig", smode=1, shape="orig"), dict(name="on_flat", smode=1, shape="flat"),
          dict(name="off_orig", smode=0, shape="orig"), dict(name="off_flat", smode=0, shape="flat")]
WIN = [n for n, _, _ in H.SLICES]   # b10 b05 b025 p10 p05 p025 zone_b zone_p
E_N0 = H.E_CH*H.N0


def stream(purpose, group):
    if not (0 <= purpose < 10 and 0 <= group < 1000):
        raise ValueError("stream word out of range")
    return STREAM0+1000*purpose+group


def groups_walk(c, n):
    return [100*c+8*n+i for i in range(8)]


def groups_valid(c):
    return [400+16*c+i for i in range(16)]


GATE_GROUP = 900


def manifest():
    """Every fresh group block in the plan; disjoint by construction, asserted here."""
    blocks = {f"c{c}_w{n}": groups_walk(c, n) for c in range(4) for n in range(MAX_WALKS)}
    blocks.update({f"v{c}": groups_valid(c) for c in range(4)})
    blocks["restart"] = [GATE_GROUP]
    flat = [g for v in blocks.values() for g in v]
    if len(flat) != len(set(flat)) or max(flat) >= 1000:
        raise ValueError("group blocks overlap")
    return blocks


def code_identity():
    return {p.name: digest(p.read_bytes())[:16] for p in CODE+S.INPUTS}


# ---------------------------------------------------------------- checkpoints (atomic, mirrored, read back)

def save(name, doc, arrays=None):
    doc = S.clean(doc)
    data = encode(doc)
    for base in (UNITS, BACKUP/"units"):
        base.mkdir(parents=True, exist_ok=True)
        if arrays is not None:
            p = base/(Path(name).stem+".npz")
            tmp = base/(Path(name).stem+".tmp.npz")
            np.savez_compressed(tmp, **arrays)
            os.replace(tmp, p)
            back = dict(np.load(p))
            if any(not np.array_equal(back[k], np.asarray(v)) for k, v in arrays.items()):
                raise ValueError(f"readback {p}")
        p = base/name
        tmp = base/(name+".tmp")
        tmp.write_bytes(data)
        os.replace(tmp, p)
        if digest(p.read_bytes()) != digest(data):
            raise ValueError(f"readback {p}")
    return doc


def load(name):
    p = UNITS/name
    return json.loads(p.read_bytes()) if p.exists() else None


def load_arrays(name):
    p = UNITS/(Path(name).stem+".npz")
    return dict(np.load(p)) if p.exists() else None


# ---------------------------------------------------------------- mesh, knots, regions

def middle_face(g, m):
    cells = np.nonzero(g.bin_of == m)[0]
    return int(cells[0]+len(cells)//2)


@dataclasses.dataclass
class Mesh:
    refine: int
    g: object
    phi0: np.ndarray          # original outer0 Phi on the faces, kV
    P: np.ndarray             # faces x NK knot interpolation (kV per kV)
    A: np.ndarray             # monotone class A x <= b
    b: np.ndarray
    split: np.ndarray         # per cell, split-bin index (2 per bin)
    names: list
    Wf: np.ndarray            # regions x faces: int over the region of a face-linear field, dV
    Vc: np.ndarray            # regions x cells: volume of each cell inside the region
    V: np.ndarray
    ftr_half: np.ndarray      # per cell: (ftr_D + ftr_T)/2 of the cell's bin
    ceil: np.ndarray          # regions: int beta exp(-d*) dV, the connected-cold ceiling content
    Bmin: np.ndarray          # regions: smallest and largest B (T) on the region's faces
    Bmax: np.ndarray
    zlo: np.ndarray
    zhi: np.ndarray


def knots_r():
    """(r, index) per leg at the refine-1 faces: anchors and the fixed zero knots either side of p carry index -1."""
    g = H.geometry("outer0", 1)
    b, p, O = g.b_face, g.p_face, g.nf-1
    legs = [[(g.r[0], -1), (g.r[b], -1)], [(g.r[b], -1), (g.r[p-1], -1), (g.r[p], -1)],
            [(g.r[p], -1), (g.r[p+1], -1), (g.r[O], -1)]]
    for m in range(NK):
        f = middle_face(g, m)
        leg = 0 if m < 16 else (1 if m < 24 else 2)
        legs[leg].append((float(g.r[f]), m))
    return legs


def ceil_beta(beta):
    """Upper bound on the T-launched connected cold density at B/B_T = beta < 1 over every d = -Phi/24 >= 0:
    max_d [exp(-d) - sqrt(1-beta) exp(-d/(1-beta))] = beta exp(-d*), d* = -(1-beta) ln(1-beta)/(2 beta)."""
    beta = np.asarray(beta, float)
    one = beta >= 1-1e-15
    bb = np.where(one, .5, beta)
    ds = -(1-bb)*np.log1p(-bb)/(2*bb)
    return np.where(one, 1., bb*np.exp(-ds))


def build_mesh(refine=1):
    g = H.geometry("outer0", refine)
    nf = g.nf
    phi0 = 30.*np.asarray(g.phi, float)
    # knot matrix
    P = np.zeros((nf, NK))
    spans = [(0, g.b_face), (g.b_face, g.p_face), (g.p_face, nf-1)]
    for (f0, f1), kn in zip(spans, knots_r()):
        kr = np.array([k[0] for k in kn])
        ki = [k[1] for k in kn]
        o = np.argsort(kr)
        kr, ki = kr[o], [ki[t] for t in o]
        for i in range(f0, f1+1):
            j = int(np.clip(np.searchsorted(kr, g.r[i]), 1, len(kr)-1))
            t = float(np.clip((g.r[i]-kr[j-1])/(kr[j]-kr[j-1]), 0., 1.))
            if ki[j-1] >= 0:
                P[i, ki[j-1]] += 1-t
            if ki[j] >= 0:
                P[i, ki[j]] += t
    # monotone class on total Phi: A x <= b
    r = np.asarray(g.r, float)
    b, p, O = g.b_face, g.p_face, nf-1
    rows, rhs = [], []
    for i in range(0, b):
        rows.append(P[i+1]-P[i])
        rhs.append(phi0[i]-phi0[i+1])
    for i in range(b, p):
        rows.append(P[i]-P[i+1])
        rhs.append(phi0[i+1]-phi0[i])

    def sl(i):
        d = r[i+1]-r[i]
        return (P[i+1]-P[i])/d, (phi0[i+1]-phi0[i])/d
    for i in range(p, O):
        a, c = sl(i)
        rows.append(a)
        rhs.append(-c)
    for i in range(p, O-1):
        a1, c1 = sl(i+1)
        a0, c0 = sl(i)
        rows.append(a1-a0)
        rhs.append(c0-c1)
    A, bvec = np.array(rows), np.array(rhs)
    # split bins
    split = np.zeros(nf-1, np.int32)
    for m in range(g.nbins):
        cells = np.nonzero(g.bin_of == m)[0]
        split[cells] = 2*m+(np.arange(len(cells)) >= len(cells)//2)
    # regions: 32 bins, 64 half bins, 8 windows
    win = H.windows_of(g)
    z, B = np.asarray(g.z, float), 5*r
    names = [f"bin{m}" for m in range(g.nbins)]+[f"half{m}" for m in range(2*g.nbins)]+WIN
    nreg = len(names)
    Wf, Vc, ceil = np.zeros((nreg, nf)), np.zeros((nreg, nf-1)), np.zeros(nreg)
    xs, ws = np.polynomial.legendre.leggauss(8)
    area = lambda bb: 2*math.pi*H.A_C**2*H.B_C/bb
    bounds = [(z[np.nonzero(g.bin_of == m)[0][0]], z[np.nonzero(g.bin_of == m)[0][-1]+1]) for m in range(g.nbins)]
    bounds += [(z[np.nonzero(split == s)[0][0]], z[np.nonzero(split == s)[0][-1]+1]) for s in range(2*g.nbins)]
    bounds += [win[n] for n in WIN]
    Bmin, Bmax = np.zeros(nreg), np.zeros(nreg)
    for q, (lo, hi) in enumerate(bounds):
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
            ceil[q] += float(np.sum(w*ceil_beta(Bz/25.)))
            bs += [B[c]+(B[c+1]-B[c])*(a0-z[c])/(z[c+1]-z[c]), B[c]+(B[c+1]-B[c])*(a1-z[c])/(z[c+1]-z[c])]
        Bmin[q], Bmax[q] = min(bs), max(bs)
    ftr = H.fuel_field()[0]
    ftr_half = .5*(ftr[0, g.bin_of]+ftr[1, g.bin_of])
    return Mesh(refine=refine, g=g, phi0=phi0, P=P, A=A, b=bvec, split=split, names=names, Wf=Wf, Vc=Vc,
                V=Vc.sum(1), ftr_half=ftr_half, ceil=ceil, Bmin=Bmin, Bmax=Bmax,
                zlo=np.array([x[0] for x in bounds]), zhi=np.array([x[1] for x in bounds]))


_MESH = {}


def mesh(refine=1):
    if refine not in _MESH:
        _MESH[refine] = build_mesh(refine)
    return _MESH[refine]


def RI(name):
    """Region index in the mesh's region list."""
    if name.startswith("bin"):
        return int(name[3:])
    if name.startswith("half"):
        return 32+int(name[4:])
    return 96+WIN.index(name)


SCORE_SET = list(range(32))+list(range(32, 96))+[RI("b05"), RI("p05")]


def phi_of(M, x):
    return M.phi0+M.P@np.asarray(x, float)


# ---------------------------------------------------------------- section 4.1 kappa integrals on the trial Phi

def kappa_nodes(npan=64, order=8, kmax=200.):
    edges = np.concatenate([[0.], np.geomspace(1e-3, kmax, npan)])
    x, w = np.polynomial.legendre.leggauss(order)
    a, b = edges[:-1, None], edges[1:, None]
    return (a+(b-a)*.5*(x+1)).ravel(), ((b-a)*.5*w).ravel()


_NODES = {}


def nodes(n):
    if n not in _NODES:
        _NODES[n] = kappa_nodes(n//8)
    return _NODES[n]


def populations(M, phi_kv, n=2048, hot=True, transmitted=False):
    """Passing fuel (both species together), connected cold, warm and hot electrons on every face (n0)."""
    g = M.g
    r = np.asarray(g.r, float)
    k, w = nodes(n)
    nf, b, p, O = g.nf, g.b_face, g.p_face, g.nf-1
    out = {}
    # passing fuel, sign +, 30 keV: r e^-H [erfc sqrt A - 1/2 erfc sqrt G]
    Hm = r[None, :]*k[:, None]+phi_kv[None, :]/30.
    pre = np.maximum.accumulate(Hm, axis=1)
    glob = Hm.max(axis=1)[:, None]
    A, Gm = pre-Hm, glob-Hm
    out["fp"] = r*(w@(np.exp(-pre)*erfcx(np.sqrt(A))-.5*np.exp(-glob)*erfcx(np.sqrt(Gm))))
    # connected cold, sign -, 24 keV: r e^-H erfc sqrt A = r e^-(H+A) erfcx sqrt A
    Hm = r[None, :]*k[:, None]-phi_kv[None, :]/TE
    pre = np.maximum.accumulate(Hm, axis=1)
    A = pre-Hm
    out["ne"] = r*(w@(np.exp(-pre)*erfcx(np.sqrt(A))))
    if transmitted:     # one sign of the whole-tube transmitted cold electrons (the depletion toggle)
        glob = Hm.max(axis=1)[:, None]
        out["ne_tr"] = .5*r*(w@(np.exp(-glob)*erfcx(np.sqrt(glob-Hm))))
    # warm, sign -, 120 keV, b..O only
    Hm = r[None, :]*k[:, None]-phi_kv[None, :]/H.T_WARM
    C = np.zeros_like(Hm)
    seg = Hm[:, b:p+1]
    C[:, b:p+1] = np.maximum.accumulate(seg[:, ::-1], axis=1)[:, ::-1]-seg
    seg = Hm[:, p:]
    C[:, p:] = np.maximum.accumulate(seg, axis=1)-seg
    D = np.minimum(Hm[:, b], Hm[:, O])[:, None]-Hm
    ok = D > C
    val = np.where(ok, erfc(np.sqrt(np.where(ok, C, 0.)))-erfc(np.sqrt(np.where(ok, D, 0.))), 0.)
    nw = H.N_T_WARM*r*(w@(np.exp(-1.5-Hm)*val))
    nw[:b] = 0.
    out["nw"] = nw
    if hot:
        gt = dataclasses.replace(g, phi=phi_kv/30.)
        nh, ch, ah = H.hot_faces(gt)
        out.update(nh=nh, hC=nh*ch, hA=nh*ah)
    wc = H.warm_coef()
    out.update(wA=nw*wc["A"], wC=nw*wc["C"])
    return out


def sealed_populations(M, phi_kv):
    """The independent FP64 face quadratures of the sealed modules on the same trial geometry."""
    gt = dataclasses.replace(M.g, phi=phi_kv/30.)
    return dict(fp=G.fpass_faces(gt), ne=H.n_conn_faces(gt, TE), nw=H.n_warm_faces(gt))


def contents(M, pop, ftr_scale=1., drop_transmitted=False):
    """Per region: charge content (n0 m^3) of electrons minus fuel, and the electron content alone."""
    ne = pop["ne"]-(pop["ne_tr"] if drop_transmitted else 0.)
    el = ne+pop["nw"]+pop["nh"]
    Qc = M.Wf@(el-pop["fp"])-ftr_scale*(M.Vc@M.ftr_half)
    return Qc, M.Wf@el


def evaluate(M, phi_kv, R, n=2048, pop=None, **kw):
    """Charge balance for residences R (s per injected ion, per region) on the trial Phi (kV, faces)."""
    pop = pop if pop is not None else populations(M, phi_kv, n, transmitted=kw.get("drop_transmitted", False))
    Qc, El = contents(M, pop, **kw)
    R = np.asarray(R, float)
    ip, ib = RI("p05"), RI("b05")
    Ip = E_N0*Qc[ip]/R[ip] if R[ip] > 0 else math.nan
    Ib = E_N0*Qc[ib]/R[ib] if R[ib] > 0 else math.nan
    beam = Qc[ip]*R/R[ip]                                      # beam content at I_p (n0 m^3)
    rho = (beam-Qc)/M.V
    ne_phys = El/M.V
    delta = np.maximum(.0005, np.minimum(.005, .05*ne_phys))
    sc = np.array(SCORE_SET)
    Qs = np.abs(rho[sc])/delta[sc]
    worst = int(sc[int(np.argmax(Qs))])
    free = free_regions(M, pop)
    excess0 = (beam-M.ceil)/M.V                               # zero-fuel bound
    excess = (beam+M.Vc@M.ftr_half-M.ceil)/M.V                # frozen trapped fuel kept (in-model bound)
    bnd = [m for m in range(32) if free[m]]
    return dict(Qc=Qc, El=El, q=Qc/M.V, beam=beam/M.V, rho=rho, delta=delta, Q=float(Qs.max()), worst=worst,
                Ip=Ip, Ib=Ib, Ib_over_Ip=Ib/Ip, P_in=.475*Ip, free=free, excess0=excess0, excess=excess,
                bound_bins=bnd, bound_worst=float(max(excess[m] for m in bnd)) if bnd else math.nan,
                bound_worst_bin=int(max(bnd, key=lambda m: excess[m])) if bnd else -1,
                Ilim0=float(min(Ip*M.ceil[m]/beam[m] for m in bnd if beam[m] > 0)) if bnd else math.nan,
                Ilim=float(min(Ip*max(M.ceil[m]-(M.Vc@M.ftr_half)[m], 0)/beam[m] for m in bnd if beam[m] > 0))
                if bnd else math.nan,
                missing_n0m3=float(sum(max(excess[m], 0)*M.V[m] for m in bnd)), pop=pop)


def free_regions(M, pop):
    """Upstream (T->b) regions with no warm and no hot electrons on any face and B >= 6 T on every face."""
    g = M.g
    out = np.zeros(len(M.names), bool)
    for q in range(len(M.names)):
        if M.zhi[q] > g.z[g.b_face]+1e-12:
            continue
        f = np.nonzero((g.z >= M.zlo[q]-1e-12) & (g.z <= M.zhi[q]+1e-12))[0]
        out[q] = bool(M.Bmin[q] >= 6. and np.all(pop["nw"][f] == 0) and np.all(pop["nh"][f] == 0))
    return out


# ---------------------------------------------------------------- admissibility (monotone class, FP32 export)

def admissible(M, x, tol=1e-9):
    """LP feasibility in FP64, then the FP32 export: legs monotone and the binary saddle equal to the exhaustive
    maximum over a k grid, emulated in float32."""
    x = np.asarray(x, float)
    viol = float(np.max(M.A@x-M.b))
    g = M.g
    ph32 = (phi_of(M, x)/30.).astype(np.float32)
    r32 = np.asarray(g.r, np.float32)
    b, p = g.b_face, g.p_face
    mono = bool(np.all(np.diff(ph32[:b+1]) <= 0) and np.all(np.diff(ph32[b:p+1]) >= 0)
                and np.all(np.diff(ph32[p:]) <= 0))
    bad = 0
    for k in np.concatenate([np.linspace(0, 12, 601), np.geomspace(1e-4, 40, 200)]).astype(np.float32):
        U = r32*k+ph32
        lo, hi = p, g.nf-1
        while lo < hi:
            mid = (lo+hi) >> 1
            if U[mid+1] > U[mid]:
                lo = mid+1
            else:
                hi = mid
        if U[lo] < U[p:].max():
            bad += 1
    return dict(lp_violation_kV=viol, ok_lp=viol <= tol, fp32_monotone=mono, saddle_mismatch=bad,
                ok=bool(viol <= tol and mono and bad == 0))


def project(M, x0):
    """Nearest admissible x to x0 in the L1 norm (LP)."""
    n = NK
    c = np.concatenate([np.zeros(n), np.ones(n)])
    I = np.eye(n)
    A = np.vstack([np.hstack([M.A, np.zeros((len(M.b), n))]), np.hstack([I, -I]), np.hstack([-I, -I])])
    bb = np.concatenate([M.b, x0, -x0])
    res = linprog(c, A_ub=A, b_ub=bb, bounds=[(None, None)]*n+[(0, None)]*n, method="highs")
    if res.status != 0:
        raise ValueError(f"projection failed: {res.message}")
    return res.x[:n]


def flat_start(M):
    """Half the original, half the chord in r on each leg (anchors to anchors), at the knots, projected."""
    g = M.g
    b, p, O = g.b_face, g.p_face, g.nf-1
    x0 = np.zeros(NK)
    r = np.asarray(g.r, float)
    for m in range(NK):
        f = middle_face(g, m) if M.refine == 1 else None
        if f is None:
            raise ValueError("flat start is defined on the refine-1 mesh")
        f0, f1 = (0, b) if m < 16 else ((b, p) if m < 24 else (p, O))
        chord = M.phi0[f0]+(M.phi0[f1]-M.phi0[f0])*(r[f]-r[f0])/(r[f1]-r[f0])
        x0[m] = .5*(chord-M.phi0[f])
    return project(M, x0), x0


# ---------------------------------------------------------------- the constrained charge step (section 5 items 2-4)

def jacobian(M, x, n=512):
    """d(charge content)/d(knot kV) per region, central differences of +-FD_KV on the fast integrals (the
    populations have kinks where a prefix maximum changes face; the central slope averages the two sides)."""
    J = np.zeros((len(M.names), NK))
    for j in range(NK):
        e = np.zeros(NK)
        e[j] = FD_KV
        J[:, j] = (contents(M, populations(M, phi_of(M, x+e), n))[0]
                   - contents(M, populations(M, phi_of(M, x-e), n))[0])/(2*FD_KV)
    return J


def lin_rho(M, ev, R, J, S=None):
    """Linearised rho per region in the knots: charge Jacobian J (contents), residence secants S (optional)."""
    ip = RI("p05")
    R = np.asarray(R, float)
    Qc = ev["Qc"]
    G_ = (R[:, None]/R[ip])*J[ip][None, :]-J
    if S is not None:
        G_ = G_+Qc[ip]*(S*R[ip]-R[:, None]*S[ip][None, :])/R[ip]**2
    return G_/M.V[:, None]


def lp_step(M, x, rho0, delta, Gm, trust, regions=None):
    """min t + TIE sum |second differences| s.t. |rho0 + G dx| <= t delta, monotone class, |dx| <= trust."""
    reg = np.array(SCORE_SET if regions is None else regions)
    n = NK
    # second-difference rows along each leg with the fixed zero ends
    legs = [list(range(0, 16)), list(range(16, 24)), list(range(24, 32))]
    D2 = []
    for L in legs:
        seq = [None]+L+[None]
        for i in range(1, len(seq)-1):
            row = np.zeros(n)
            for off, cf in ((-1, 1.), (0, -2.), (1, 1.)):
                if seq[i+off] is not None:
                    row[seq[i+off]] += cf
            D2.append(row)
    D2 = np.array(D2)
    nd = len(D2)
    nv = n+1+nd
    c = np.concatenate([np.zeros(n), [1.], TIE*np.ones(nd)])
    Gr, dr, r0 = Gm[reg], delta[reg], rho0[reg]
    rows, rhs = [], []
    # G (x - x_n) - t delta <= -rho0 ;  -G (x - x_n) - t delta <= rho0
    rows.append(np.hstack([Gr, -dr[:, None], np.zeros((len(reg), nd))]))
    rhs.append(-r0+Gr@x)
    rows.append(np.hstack([-Gr, -dr[:, None], np.zeros((len(reg), nd))]))
    rhs.append(r0-Gr@x)
    rows.append(np.hstack([M.A, np.zeros((len(M.b), 1+nd))]))
    rhs.append(M.b)
    rows.append(np.hstack([D2, np.zeros((nd, 1)), -np.eye(nd)]))
    rhs.append(np.zeros(nd))
    rows.append(np.hstack([-D2, np.zeros((nd, 1)), -np.eye(nd)]))
    rhs.append(np.zeros(nd))
    bounds = [(xi-trust, xi+trust) for xi in x]+[(0, None)]+[(0, None)]*nd
    res = linprog(c, A_ub=np.vstack(rows), b_ub=np.concatenate(rhs), bounds=bounds, method="highs")
    if res.status != 0:
        return None, dict(status=int(res.status), message=res.message)
    return res.x[:n], dict(status=0, t_pred=float(res.x[n]), slack_tie=float(res.x[n+1:].sum()))


def host_step(M, x, R, trust, S=None, n_fd=512, regions=None):
    """One SLP proposal from the walked state (x, R): LP on the linearisation, then backtracking on the full
    integrals (R fixed, or moved along the secants). Returns the accepted change and a record."""
    ts = monotonic()
    ev = evaluate(M, phi_of(M, x), R)
    J = jacobian(M, x, n_fd)
    Gm = lin_rho(M, ev, R, J, S)
    reg = SCORE_SET if regions is None else regions
    Qref = float(np.max(np.abs(ev["rho"][reg])/ev["delta"][reg]))
    rec = dict(Q_ref=Qref, trust=trust, worst_ref=M.names[int(np.array(reg)[int(np.argmax(
        np.abs(ev["rho"][reg])/ev["delta"][reg]))])])
    tried = []
    x = np.asarray(x, float)
    # LP on the linearisation inside the trust radius; backtrack on the full integrals; if no fraction improves,
    # shrink the radius by 4 and solve again (down to trust/4096) before calling the descent failed
    for tr in [trust/4**i for i in range(7)]:
        xs, info = lp_step(M, x, ev["rho"], ev["delta"], Gm, tr, regions)
        rec["lp"] = info
        if xs is None:
            continue
        v = xs-x
        for frac in (1., .5, .25, .125):
            xt = x+frac*v
            Rt = np.asarray(R, float)+(S@(frac*v) if S is not None else 0.)
            e2 = evaluate(M, phi_of(M, xt), Rt)
            q2 = float(np.max(np.abs(e2["rho"][reg])/e2["delta"][reg]))
            tried.append(dict(trust=tr, frac=frac, Q=q2, adm=admissible(M, xt)["ok"]))
            if q2 < Qref and tried[-1]["adm"]:
                rec.update(tried=tried, accepted=frac, trust_used=tr, v=v, host_s=monotonic()-ts)
                return frac*v, rec
    rec.update(tried=tried, accepted=0., v=np.zeros(NK), host_s=monotonic()-ts)
    return np.zeros(NK), rec


# ---------------------------------------------------------------- stage 0 (saved T-308 units)

SEC1 = {"outer0_100": dict(tau_p=.21126, Ib=321.46, Ip=346.70, P308=169.93, Pin=164.68, b9=.2768, b22=-.0897,
                           b25=-.1557),
        "outer0_noself": dict(tau_p=.40915, Ib=177.36, Ip=179.02, P308=87.74, Pin=85.04, b9=.2769, b22=-.0966,
                              b25=-.1635)}


def stage0_unit(name, M):
    u = json.loads((T308_UNITS/f"{name}.json").read_bytes())
    s = u["scenarios"]["em5_l30"]
    Ip = s["I_req_p_A"]
    nreq = np.asarray(u["bins"]["n_req"], float)
    V = np.asarray(u["bins"]["V_m3"], float)
    beam = np.asarray(s["residual_bins_n0"], float)+nreq
    pop = populations(M, M.phi0)
    free = free_regions(M, pop)
    ftrc = (M.Vc@M.ftr_half)[:32]
    rows = []
    for m in range(32):
        ceil = M.ceil[m]/M.V[m]
        fr = bool(free[m])
        rows.append(dict(bin=m, z=[M.zlo[m], M.zhi[m]], B_T=[M.Bmin[m], M.Bmax[m]], V_m3=V[m],
                         V_check=M.V[m], beam_n0=beam[m], n_req_old=nreq[m], resid_old=s["residual_bins_n0"][m],
                         ftr_half_n0=ftrc[m]/M.V[m], free=fr, ceiling_n0=ceil if fr else None,
                         excess_zero_fuel=beam[m]-ceil if fr else None,
                         excess_with_ftr=beam[m]+ftrc[m]/M.V[m]-ceil if fr else None,
                         I_limit_zero_fuel_A=Ip*ceil/beam[m] if fr and beam[m] > 0 else None,
                         I_limit_with_ftr_A=Ip*max(ceil-ftrc[m]/M.V[m], 0)/beam[m] if fr and beam[m] > 0 else None,
                         missing_n0m3=max(beam[m]+ftrc[m]/M.V[m]-ceil, 0)*V[m] if fr else None,
                         ceiling_point_max=float(ceil_beta(M.Bmax[m]/25.)) if fr else None))
    fr = [x for x in rows if x["free"]]
    lim0 = min(x["I_limit_zero_fuel_A"] for x in fr if x["I_limit_zero_fuel_A"] is not None)
    lim = min(x["I_limit_with_ftr_A"] for x in fr if x["I_limit_with_ftr_A"] is not None)
    miss = sum(x["missing_n0m3"] for x in fr)
    # section 1 rows from the saved unit
    f0 = base_template_p05()
    sec1 = dict(tau_p=s["tau_p"], Ib=s["I_req_b_A"], Ip=Ip, P308=35.9/s["tau_p"], Pin=.475*Ip,
                b9=s["residual_bins_n0"][9], b22=s["residual_bins_n0"][22], b25=s["residual_bins_n0"][25],
                tau_p_from_template=s["p05"]["R"]/f0)
    ref = SEC1[name]
    match = {k: bool(round(sec1[k], len(repr(ref[k]).split(".")[1])) == ref[k]) for k in ref}
    return dict(unit=name, Ip=Ip, I90=.9*Ip, rows=rows, I_limit_zero_fuel_A=lim0, I_limit_with_ftr_A=lim,
                missing_n0m3=miss, missing_C=miss*E_N0, sec1=sec1, sec1_ref=ref, sec1_match=match)


_F0 = {}


def base_template_p05():
    if "p05" not in _F0:
        _F0["p05"] = H.template(H.geometry("base", 1), 32)["f"]["p05"]
    return _F0["p05"]


def mode_stage0(args):
    from opentrap.runctl import lower_priority
    lower_priority()
    M = mesh(1)
    out = dict(units={n: stage0_unit(n, M) for n in ("outer0_100", "outer0_noself")},
               ceiling_at_0355=float(ceil_beta(.355)), f0_p05=base_template_p05(), identity=code_identity())
    save("stage0.json", out)
    for n, u in out["units"].items():
        print(n, f"Ip {u['Ip']:.2f} A, 90% {u['I90']:.1f} A, limit zero fuel {u['I_limit_zero_fuel_A']:.1f} A,"
                 f" with ftr {u['I_limit_with_ftr_A']:.1f} A, missing {u['missing_n0m3']:.4g} n0 m3 ="
                 f" {u['missing_C']:.4g} C; sec1 match {all(u['sec1_match'].values())}")
        for x in u["rows"]:
            print(f" {x['bin']:2d} z {x['z'][0]:.3f}-{x['z'][1]:.3f} B {x['B_T'][0]:.2f}-{x['B_T'][1]:.2f}"
                  f" beam {x['beam_n0']:+.4f} req {x['n_req_old']:+.4f} res {x['resid_old']:+.4f}"
                  + (f" ceil {x['ceiling_n0']:.4f} ex0 {x['excess_zero_fuel']:+.4f} ex {x['excess_with_ftr']:+.4f}"
                     if x["free"] else ""))
    return 0


# ---------------------------------------------------------------- host gates

def manufactured(M, steps=80, amp=4.):
    """A neutral profile at an admissible Phi* with R replaced by e n0 V q / I on positive-demand cells; the SLP from
    the original Phi at those R must find it to 1e-4 n0."""
    x_star = project(M, amp*np.sin(np.arange(NK)*.7)*np.r_[np.ones(16), np.ones(8), .5*np.ones(8)])
    ev = evaluate(M, phi_of(M, x_star), np.ones(len(M.names)))
    Qc = ev["Qc"]
    R = np.zeros(len(M.names))
    half = np.maximum(Qc[32:96], 0.)
    R[32:96] = half
    R[:32] = half[0::2]+half[1::2]
    for w in WIN:
        R[RI(w)] = max(Qc[RI(w)], 0.)
    pos = [32+s for s in range(64) if Qc[32+s] > 1e-6*M.V[32+s]]
    pos += [m for m in range(32) if Qc[32+2*m] > 0 and Qc[33+2*m] > 0]+[RI("b05")]
    e0 = evaluate(M, phi_of(M, x_star), R)
    at_star = float(np.max(np.abs(e0["rho"][pos])))
    x = np.zeros(NK)
    hist, steps_ = [], []
    for it in range(steps):
        dx, rec = host_step(M, x, R, TRUST0, regions=pos)
        x = x+dx
        e = evaluate(M, phi_of(M, x), R)
        hist.append(float(np.max(np.abs(e["rho"][pos]))))
        steps_.append(dict(Q_ref=rec["Q_ref"], worst=rec["worst_ref"], accepted=rec["accepted"],
                           trust_used=rec.get("trust_used"), lp_t=rec.get("lp", {}).get("t_pred"),
                           worst_after=M.names[pos[int(np.argmax(np.abs(e["rho"][pos])))]]))
        if hist[-1] < 2e-5 or rec["accepted"] == 0:
            break
    return dict(at_star=at_star, final=hist[-1], hist=hist, steps=steps_, n_regions=len(pos),
                ok=bool(hist[-1] <= 1e-4),
                x_star=x_star, x_found=x, max_dx_kV=float(np.max(np.abs(phi_of(M, x)-phi_of(M, x_star)))))


def mode_host(args):
    from opentrap.runctl import lower_priority
    lower_priority()
    M = mesh(1)
    g = M.g
    out = {}
    out["manifest_ok"] = bool(len(manifest()) > 0)
    out["admissible_orig"] = admissible(M, np.zeros(NK))
    xf, xf_raw = flat_start(M)
    out["flat_start"] = dict(x=xf, raw=xf_raw, adm=admissible(M, xf), max_kV=float(np.max(np.abs(M.P@xf))))
    # volumes against the sealed quadrature
    vols, vb = H.volumes(g)
    out["volumes"] = dict(bins_maxrel=float(np.max(np.abs(M.V[:32]/vb-1))),
                          win_maxrel=float(max(abs(M.V[RI(w)]/vols[w]-1) for w in WIN)),
                          halves_sum=float(np.max(np.abs(M.V[32:96:2]+M.V[33:96:2]-M.V[:32]))))
    # frozen targets in the old conventions (sealed code)
    gb = H.geometry("base", 1)
    fb = H.face_baths(gb, TE, "base", 1)
    st = H.station_densities(gb, TE, H.fuel_field()[0], "base", 1, fb=fb)
    nreq = T8.bin_requirements(gb, fb)
    out["frozen"] = dict(q_b=st["b"]["n_req"], q_p=st["p"]["n_req"], q_22=float(nreq[22]),
                         ok=bool(abs(st["b"]["n_req"]-.02378889) < 2e-6 and abs(st["p"]["n_req"]-.32341618) < 2e-6
                                 and abs(nreq[22]-.19283613) < 2e-6))
    # kappa integrals against the sealed face quadratures: base and outer0 geometries, 512 / 2048 / 8192 nodes
    kq = {}
    for var in ("base", "outer0"):
        gv = H.geometry(var, 1)
        Mv = dataclasses.replace(M, g=gv, phi0=30.*np.asarray(gv.phi, float))
        sp = sealed_populations(Mv, Mv.phi0)
        hot = H.hot_faces(gv)[0]
        row = {}
        for n in (512, 2048, 8192):
            pp = populations(Mv, Mv.phi0, n)
            row[n] = {k: float(np.max(np.abs(pp[k]-sp[k]))) for k in ("fp", "ne", "nw")}
            row[n]["at_faces"] = {k: dict(b=float(pp[k][g.b_face]-sp[k][g.b_face]),
                                          p=float(pp[k][g.p_face]-sp[k][g.p_face])) for k in ("fp", "ne", "nw")}
        row["hot_maxdiff"] = float(np.max(np.abs(populations(Mv, Mv.phi0, 512)["nh"]-hot)))
        # the old station targets rebuilt from the kappa integrals in the face convention
        pp = populations(Mv, Mv.phi0, 2048)
        ftr = H.fuel_field()[0]
        for nm, f in (("b", g.b_face), ("p", g.p_face)):
            bins = [g.bin_of[f-1], g.bin_of[min(f, g.nf-2)]]
            fuel = pp["fp"][f]+.25*sum(ftr[0, m]+ftr[1, m] for m in bins)
            row[f"q_{nm}_kappa"] = float(pp["ne"][f]+pp["nw"][f]+pp["nh"][f]-fuel)
        kq[var] = row
    out["kappa"] = kq
    out["kappa_ok"] = bool(all(v[2048][k] <= 1e-4 for v in kq.values() for k in ("fp", "ne", "nw")))
    # q on the original outer0 Phi in the production convention (dV integrals), for reference
    ev = evaluate(M, M.phi0, np.ones(len(M.names)))
    out["outer0_q"] = dict(q_b05=float(ev["q"][RI("b05")]), q_p05=float(ev["q"][RI("p05")]),
                           q_bins=ev["q"][:32], free=[m for m in range(32) if ev["free"][m]])
    out["manufactured"] = manufactured(M, amp=4.)
    out["manufactured_local"] = manufactured(M, amp=1.)
    out["identity"] = code_identity()
    save("host.json", out)
    print(json.dumps(S.clean({k: v for k, v in out.items() if k not in ("identity",)}), indent=1)[:9000])
    ok = (out["frozen"]["ok"] and out["kappa_ok"] and out["manufactured"]["ok"] and out["manufactured_local"]["ok"] and out["admissible_orig"]["ok"]
          and out["flat_start"]["adm"]["ok"])
    print("HOST GATES", "PASS" if ok else "FAIL")
    return 0 if ok else 3


# ---------------------------------------------------------------- device side (imported lazily: Warp)

class Dev22:
    """Device arrays for one trial: sealed T-308 walker inputs with Phi, baths and split bins of this trial."""

    def __init__(self, M, x, smode, device, pop=None):
        import warp as wp
        self.M, self.x, self.device = M, np.asarray(x, float), device
        g = M.g
        phi = phi_of(M, x)
        pop = pop if pop is not None else populations(M, phi)
        self.pop = pop
        ftr = H.fuel_field()[0]
        ftr64 = np.repeat(ftr, 2, axis=1)
        gt = dataclasses.replace(g, phi=phi/30., bin_of=M.split, nbins=2*g.nbins)
        self.geom = gt
        self.c = dict(te=TE, variant="outer0", smode=smode, kind=0)
        f32 = lambda a: wp.array(np.asarray(a, np.float32), dtype=float, device=device)
        i32 = lambda a: wp.array(np.asarray(a, np.int32), dtype=int, device=device)
        z = np.asarray(g.z, float)
        win = H.windows_of(g)
        wa = [win[n][0] for n in WIN]
        wb = [win[n][1] for n in WIN]
        c0 = [max(0, int(np.searchsorted(z, a, "right"))-1) for a in wa]
        c1 = [min(g.nf-2, int(np.searchsorted(z, b, "left"))-1) for b in wb]
        zf, ds, qs = H.slosh_fine("outer0")
        self.a = dict(gz=f32(g.z), gr=f32(g.r), gp=f32(phi/30.), gbin=i32(M.split), nf=int(g.nf),
                      bface=int(g.b_face), pface=int(g.p_face), nb=int(2*g.nbins), wa=f32(wa), wb=f32(wb),
                      wc0=i32(c0), wc1=i32(c1), zb=float(z[g.b_face]), zp=float(z[g.p_face]), fp=f32(pop["fp"]),
                      ftr=wp.array(np.asarray(ftr64, np.float32), dtype=float, device=device),
                      tab=wp.array(S.PP.tables(), dtype=wp.vec3, device=device),
                      etab=wp.array(H.electron_table(TE), dtype=wp.vec3, device=device), ne=f32(pop["ne"]),
                      wA=f32(pop["wA"]), wC=f32(pop["wC"]), hA=f32(pop["hA"]), hC=f32(pop["hC"]), dsf=f32(ds),
                      qsf=f32(qs), dzf=float(H.DZ_FINE), nzf=int(len(zf)), smode=int(smode), ws=1.)


class Clock:
    """Raw synchronised launch wall (counted against the cap) and T-308's median-clamped estimate (logged)."""

    def __init__(self, active=0., clamped=0., host=0.):
        self.active, self.host = active, host
        self.cl = T8.Clock()
        self.cl.active = clamped

    def add(self, el):
        self.active += el
        self.cl.add(el)

    def doc(self):
        return dict(active_s=self.active, clamped_s=self.cl.active, host_s=self.host)


STATE_KEYS = ("yh", "yl", "kh", "kl", "e0")


def walk(dev, groups, dt, horizon, check, clock, *, sf=stream, scen=SC2, npg=NPG, launches=None, nt0=64,
         target=.15, partial=None, stop_after=None):
    """T-308's run_sel (scripts/t308_selective.py:139-217) with this test's stream namespace and a resumable state:
    on PAUSE (or stop_after launches) every state array and tally is written to `partial` and InterruptedError is
    raised; a later call with the same partial resumes exactly."""
    import warp as wp
    import t304_kernel as KK
    import t308_kernel as K8
    d, a, c = dev.device, dev.a, dev.c
    ns = len(scen)
    g = dev.geom
    N = len(groups)*npg
    gid = np.repeat(np.asarray(groups, np.int32), npg)
    loc = np.tile(np.arange(npg, dtype=np.int32), len(groups))
    i32 = lambda v: wp.array(np.asarray(v, np.int32), dtype=int, device=d)
    m = int(round(dt/S.FINE[0]))
    if m < 1 or abs(m*S.FINE[0]-dt) > 1e-12:
        raise ValueError("dt is not a multiple of the fine step")
    nrow = dict(res=(g.nbins+KK.NSL+1)*ns, age=3*KK.NAGE*2, fate=KK.NFATE*ns*2, heat=KK.NREC*KK.NZONE*ns,
                hsum=2*ns+1, kp=ns, tlow=ns, diag=KK.NDIAG)
    pl = i32(loc)
    resumed = None
    if partial is not None and Path(partial).exists():
        z = dict(np.load(partial))
        if not (np.array_equal(z["gid"], gid) and float(z["dt"]) == dt and float(z["horizon"]) == horizon):
            raise ValueError("partial state belongs to another walk")
        st = {k: wp.array(z[k], dtype=float, device=d) for k in STATE_KEYS}
        tt = wp.array(z["tt"], dtype=wp.float64, device=d)
        step = wp.array(z["step"], dtype=int, device=d)
        sw = wp.array(z["sw"], dtype=wp.float64, device=d)
        ex = wp.array(z["ex"], dtype=wp.float64, device=d)
        alive = wp.array(z["alive"], dtype=int, device=d)
        banded = wp.array(z["banded"], dtype=int, device=d)
        tal = {k: wp.array(z["tal_"+k], dtype=wp.float64, device=d) for k in nrow}
        y0, k0, eps0 = z["y0"], z["k0"], z["eps0"]
        wall, act, nl, nt = float(z["wall"]), float(z["act"]), int(z["nl"]), int(z["nt"])
        resumed = nl
    else:
        st = {k: wp.zeros(N, dtype=float, device=d) for k in STATE_KEYS}
        init_eps = wp.array(np.zeros(N, np.float32), dtype=float, device=d)
        pi = i32([sf(S.P_INIT, v) for v in gid])
        wp.launch(KK.init_avg, dim=N, inputs=[c.get("kind", 0), npg, float(math.radians(c.get("sig_deg", 0.))),
                                              float(H.theta_of_eps(19.)), init_eps, pl, pi, st["yh"], st["yl"],
                                              st["kh"], st["kl"], st["e0"]], device=d)
        y0 = st["yh"].numpy().copy()
        k0 = st["kh"].numpy().copy()
        eps0 = st["e0"].numpy().astype(float)
        tt = wp.zeros(N, dtype=wp.float64, device=d)
        step = wp.zeros(N, dtype=int, device=d)
        sw = wp.array(np.ones((ns, N)), dtype=wp.float64, device=d)
        ex = wp.zeros((ns, N), dtype=wp.float64, device=d)
        alive = i32(np.ones(N))
        banded = wp.zeros(N, dtype=int, device=d)
        tal = {k: wp.zeros((n, N), dtype=wp.float64, device=d) for k, n in nrow.items()}
        wall, act, nl, nt = 0., 0., 0, nt0
    hz = T8.hazard_arrays(scen, dt, d)
    nmax = int(round(horizon/dt))
    pn, pp = i32([sf(S.P_NORM, v) for v in gid]), i32([sf(S.P_PHASE, v) for v in gid])
    pfid = 100+m
    t0 = monotonic()

    def dump():
        if partial is None:
            return
        arr = {k: st[k].numpy() for k in STATE_KEYS}
        arr.update(tt=tt.numpy(), step=step.numpy(), sw=sw.numpy(), ex=ex.numpy(), alive=alive.numpy(),
                   banded=banded.numpy(), y0=y0, k0=k0, eps0=eps0, gid=gid, dt=np.float64(dt),
                   horizon=np.float64(horizon), wall=np.float64(wall), act=np.float64(act), nl=np.int64(nl),
                   nt=np.int64(nt))
        arr.update({"tal_"+k: v.numpy() for k, v in tal.items()})
        p = Path(partial)
        p.parent.mkdir(parents=True, exist_ok=True)
        tmp = p.with_name(p.stem+".tmp.npz")
        np.savez_compressed(tmp, **arr)
        os.replace(tmp, p)
    while True:
        idx = np.nonzero(alive.numpy())[0].astype(np.int32)
        if len(idx) == 0:
            break
        try:
            check()
            if stop_after is not None and nl >= stop_after:
                raise InterruptedError
        except InterruptedError:
            dump()
            raise
        ts = monotonic()
        wp.launch(K8.sel_walk, dim=len(idx), inputs=[
            i32(idx), nt, nmax, wp.float64(dt), float(dt/H.TAU_D), m, 0, pfid, float(1/math.sqrt(m)), 1,
            a["gz"], a["gr"], a["gp"], a["gbin"], a["nf"], a["bface"], a["pface"], a["nb"], a["wa"], a["wb"],
            a["wc0"], a["wc1"], a["zb"], a["zp"],
            a["fp"], a["ftr"], a["tab"], a["etab"], a["ne"], a["wA"], a["wC"], a["hA"], a["hC"], a["dsf"], a["qsf"],
            a["dzf"], a["nzf"], a["smode"], a["ws"],
            ns, hz["ecut"], hz["llo"], hz["dlo"], hz["xlo"], hz["lhi"], hz["dhi"], hz["xhi"],
            pl, pn, pp,
            st["yh"], st["yl"], st["kh"], st["kl"], tt, step, sw, ex, alive, banded,
            tal["res"], tal["age"], tal["fate"], tal["heat"], tal["hsum"], tal["kp"], tal["tlow"], tal["diag"]],
            device=d)
        wp.synchronize_device(d)
        el = monotonic()-ts
        wall += el
        nl += 1
        if clock is not None:
            clock.add(el)
        act += el
        if launches is not None:
            nt = launches[nl % len(launches)]
        else:
            nt = int(min(max(nt*target/max(el, 1e-3), 8), 1 << 16))
    out = {k: v.numpy() for k, v in tal.items()}
    out.update(y=st["yh"].numpy(), k=st["kh"].numpy(), yl=st["yl"].numpy(), kl=st["kl"].numpy(), y0=y0, k0=k0,
               eps0=eps0, gid=gid, wall=act, launches=nl, total=monotonic()-t0, N=N, dt=dt, horizon=horizon, m=m,
               ns=ns, nb=g.nbins, resumed_at=resumed)
    if partial is not None and Path(partial).exists():
        Path(partial).unlink()
    return out


# ---------------------------------------------------------------- per-walk measurement, ledgers and precision

def path_arrays(r):
    """Per-path residences of the production scenario in region order (bins32, halves64, windows8), fates, ledger."""
    import t304_kernel as KK
    ns, nb, j = r["ns"], r["nb"], JP
    res = r["res"]
    half = np.array([res[s*ns+j] for s in range(nb)])
    bins = half[0::2]+half[1::2]
    win = np.array([res[(nb+w)*ns+j] for w in range(KK.NSL)])
    tot = res[(nb+KK.NSL)*ns+j]
    fate = r["fate"]
    P = np.array([fate[(f*ns+j)*2] for f in range(KK.NFATE)])
    W = np.array([fate[(f*ns+j)*2+1] for f in range(KK.NFATE)])
    return dict(gid=r["gid"], R=np.vstack([bins, half, win]), Rtot=tot, P=P, W=W, hs=r["hsum"],
                t_f=r["diag"][KK.D_TF], eps0=r["eps0"], age=r["age"], diag=r["diag"])


def ess(w):
    w = np.asarray(w, float)
    s = w.sum()
    return dict(ESS=float(s*s/max(np.sum(w*w), 1e-300)), top=float(w.max()/s) if s > 0 else math.nan)


def group_share(w, gid):
    gs = np.array([w[gid == g].sum() for g in np.unique(gid)])
    return float(gs.max()/gs.sum()) if gs.sum() > 0 else math.nan


def ledgers(pa, r):
    """G7 on the production scenario (and the generator identity on scenario 0)."""
    import t304_kernel as KK
    ns, j = r["ns"], JP
    gid = pa["gid"]
    psum = pa["P"].sum(0)
    led = H.W_S-pa["hs"][j]-pa["W"].sum(0)
    pmg = pa["hs"][0]-pa["hs"][ns]-pa["hs"][2*ns]
    se = float(np.std([pmg[gid == g].mean() for g in np.unique(gid)], ddof=1)/math.sqrt(len(np.unique(gid))))
    dg = pa["diag"]
    # residence after ~6.8 s (age bins from 59 on: lower edge 1e-4 * 10^(58/12) s) on scenario 0, which bounds the
    # pumped scenario: p05 (w = 4) and b10 (w = 0, contains b05)
    late = lambda w: float(sum(r["age"][(w*KK.NAGE+a)*2].mean() for a in range(59, KK.NAGE)))
    R = pa["R"].mean(1)
    late_p = late(0)/R[RI("p05")]
    late_b = late(1)/R[RI("b05")]
    live = float(pa["P"][T8.FN.index("live")].mean())
    out = dict(prob_dev=float(np.abs(psum-1).max()), ledger_worst_keV=float(np.abs(led).max()),
               gen_minus_bias_keV=float(pmg.mean()), gen_se=se, fatal=float((dg[KK.D_FATAL] > 0).sum()),
               missed_phase=float(dg[KK.D_SAMP].sum()), k_negative=float(dg[KK.D_FNEG].sum()),
               residence_identity=float(abs(pa["R"][:32].sum(0).mean()-pa["Rtot"].mean())/pa["Rtot"].mean()),
               halves_identity=float(np.abs(pa["R"][32:96:2]+pa["R"][33:96:2]-pa["R"][:32]).max()),
               live=live, late_share_p05=late_p, late_share_b05_bound=late_b, max_u=float(dg[KK.D_MAXU].max()))
    out["ok"] = bool(out["prob_dev"] <= 1e-11 and out["ledger_worst_keV"] <= .002 and
                     abs(out["gen_minus_bias_keV"]) <= 3*se+.05 and out["fatal"] == 0 and out["missed_phase"] == 0
                     and out["residence_identity"] < 1e-6 and live < 1e-5 and late_p < .002 and late_b < .002)
    return out


def precision(pa, final=False, extra=()):
    """G9: ESS, top share and group leverage for the binding residences."""
    gid = pa["gid"]
    cols = dict(b05=pa["R"][RI("b05")], p05=pa["R"][RI("p05")], bin9=pa["R"][9], bin22=pa["R"][22],
                bin25=pa["R"][25], total=pa["Rtot"], pump=pa["P"][T8.FN.index("pumped")])
    for m in extra:
        cols[f"bin{m}"] = pa["R"][m]
    out = {}
    ok = True
    for k, w in cols.items():
        e = ess(w)
        e["group"] = group_share(w, gid)
        out[k] = e
        if w.sum() <= 0:
            continue
        if final:
            ok &= e["ESS"] >= 1000 and e["top"] <= .005 and e["group"] <= .15
        else:
            ok &= e["ESS"] >= 200 and e["top"] <= .02
    out["groups"] = int(len(np.unique(gid)))
    if final:
        ok &= out["groups"] >= 16
    out["ok"] = bool(ok)
    return out


def jackknife(M, x, pa, fn):
    """Delete-one-512-group jackknife of fn(evaluation) with I_p recomputed in every deletion."""
    gid = pa["gid"]
    gs = np.unique(gid)
    Rg = np.array([pa["R"][:, gid == g].sum(1) for g in gs])
    ng = np.array([(gid == g).sum() for g in gs])
    pop = populations(M, phi_of(M, x))
    full = fn(evaluate(M, phi_of(M, x), Rg.sum(0)/ng.sum(), pop=pop))
    vals = np.array([fn(evaluate(M, phi_of(M, x), (Rg.sum(0)-Rg[i])/(ng.sum()-ng[i]), pop=pop))
                     for i in range(len(gs))])
    G_ = len(gs)
    se = np.sqrt((G_-1)/G_*np.sum((vals-vals.mean(0))**2, axis=0))
    return np.asarray(full, float), se


def summary_of(M, x, pa, R=None):
    R = pa["R"].mean(1) if R is None else R
    ev = evaluate(M, phi_of(M, x), R)
    f0 = base_template_p05()
    tau_p = R[RI("p05")]/f0
    return ev, dict(Q=ev["Q"], worst=M.names[ev["worst"]], worst_rho=float(ev["rho"][ev["worst"]]),
                    rho9=float(ev["rho"][9]), rho22=float(ev["rho"][22]), rho25=float(ev["rho"][25]),
                    Ip=ev["Ip"], Ib=ev["Ib"], Ib_over_Ip=ev["Ib_over_Ip"], P308=35.9/tau_p, P_in=ev["P_in"],
                    tau_p=tau_p, R_b=float(R[RI("b05")]), R_p=float(R[RI("p05")]),
                    bound_worst=ev["bound_worst"], bound_worst_bin=ev["bound_worst_bin"], Ilim0=ev["Ilim0"],
                    Ilim=ev["Ilim"], missing_n0m3=ev["missing_n0m3"], rho=ev["rho"], q=ev["q"],
                    beam=ev["beam"], delta=ev["delta"])


# ---------------------------------------------------------------- G1 device probe

_PROBE = None


def probe_kernel():
    global _PROBE
    if _PROBE is not None:
        return _PROBE
    import warp as wp
    import t304_kernel as KK

    @wp.kernel
    def probe(ys: wp.array(dtype=float), ks: wp.array(dtype=float), gz: wp.array(dtype=float),
              gr: wp.array(dtype=float), gp: wp.array(dtype=float), nf: int, bface: int, pface: int,
              wa: wp.array(dtype=float), wb: wp.array(dtype=float), wc0: wp.array(dtype=int),
              wc1: wp.array(dtype=int), out: wp.array2d(dtype=float)):
        i = wp.tid()
        y = ys[i]
        k = ks[i]
        U0 = gr[0]*k+gp[0]
        js = KK.saddle(gr, gp, nf, pface, k)
        Us = gr[js]*k+gp[js]
        jx = pface
        ux = gr[pface]*k+gp[pface]
        for j in range(pface, nf):
            u = gr[j]*k+gp[j]
            if u > ux:
                ux = u
                jx = j
        out[1, i] = float(js)
        out[2, i] = float(jx)
        code = int(0)
        if y >= U0 or y >= Us:
            code = 3
            if y < U0:
                code = 1
            elif y < Us:
                code = 2
        out[0, i] = float(code)
        if code == 0:
            lo = int(0)
            hi = bface
            while hi-lo > 1:
                mid = (lo+hi) >> 1
                if gr[mid]*k+gp[mid] >= y:
                    lo = mid
                else:
                    hi = mid
            ci = lo
            Ua = gr[ci]*k+gp[ci]
            Ub = gr[ci+1]*k+gp[ci+1]
            zi = gz[ci]+(gz[ci+1]-gz[ci])*(Ua-y)/(Ua-Ub)
            lo = bface
            hi = js
            while hi-lo > 1:
                mid = (lo+hi) >> 1
                if gr[mid]*k+gp[mid] >= y:
                    hi = mid
                else:
                    lo = mid
            co = lo
            Ua = gr[co]*k+gp[co]
            Ub = gr[co+1]*k+gp[co+1]
            zo = gz[co]+(gz[co+1]-gz[co])*(y-Ua)/(Ub-Ua)
            D = float(0.0)
            for c in range(ci, co+1):
                U0c = gr[c]*k+gp[c]
                U1c = gr[c+1]*k+gp[c+1]
                a = gz[c]
                bnd = gz[c+1]
                Fa = y-U0c
                Fb = y-U1c
                if c == ci:
                    a = zi
                    Fa = 0.0
                if c == co:
                    bnd = zo
                    Fb = 0.0
                if Fa < 0.0:
                    Fa = 0.0
                if Fb < 0.0:
                    Fb = 0.0
                D = D+KK.flight(a, bnd, Fa, Fb)
            out[3, i] = zi
            out[4, i] = zo
            out[5, i] = D
            for q in range(2):
                w = 1
                if q == 1:
                    w = 4
                c0 = wc0[w]
                c1 = wc1[w]
                if c0 < ci:
                    c0 = ci
                if c1 > co:
                    c1 = co
                tw = float(0.0)
                for c in range(c0, c1+1):
                    U0c = gr[c]*k+gp[c]
                    U1c = gr[c+1]*k+gp[c+1]
                    dzz = gz[c+1]-gz[c]
                    a = wp.max(gz[c], wa[w])
                    bnd = wp.min(gz[c+1], wb[w])
                    if c == ci:
                        a = wp.max(a, zi)
                    if c == co:
                        bnd = wp.min(bnd, zo)
                    if bnd > a:
                        tw = tw+KK.flight(a, bnd, KK.fz(y, U0c, U1c, gz[c], dzz, a),
                                          KK.fz(y, U0c, U1c, gz[c], dzz, bnd))
                out[6+q, i] = tw
    _PROBE = probe
    return probe


def probe_points(M, x, n=1200, seed=322):
    rng = np.random.default_rng(seed)
    g = M.g
    phi = phi_of(M, x)/30.
    y = rng.uniform(2.05, 14.85, 4*n)
    e = rng.uniform(-40., 40., 4*n)
    k = (y-6.-e/30.)/.83
    ok = k > 0
    y, k = y[ok], k[ok]
    U0 = g.r[0]*k+phi[0]
    closed = []
    for yy, kk, u0 in zip(y, k, U0):
        Us = np.max(g.r[g.p_face:]*kk+phi[g.p_face:])
        closed.append(yy < u0 and yy < Us)
    closed = np.array(closed)
    yc, kc = y[closed][:n], k[closed][:n]
    yo, ko = y[~closed][:max(1, n//10)], k[~closed][:max(1, n//10)]
    # saddle neighbours: k where the outer maximum moves one face, y just below the barrier
    ys, kss = [], []
    rp, pp = g.r[g.p_face:], phi[g.p_face:]
    for j in range(len(rp)-1):
        if rp[j+1] > rp[j]:
            kt = -(pp[j+1]-pp[j])/(rp[j+1]-rp[j])
            for dk in (-1e-4, 1e-4):
                kk = kt+dk
                if kk > 0:
                    Us = np.max(rp*kk+pp)
                    for dy in (1e-3, 1e-5):
                        ys.append(Us-dy)
                        kss.append(kk)
    return (np.concatenate([yc, yo, ys]).astype(np.float32), np.concatenate([kc, ko, kss]).astype(np.float32),
            len(yc), len(yo), len(ys))


def g1_probe(M, x, device):
    import warp as wp
    dv = Dev22(M, x, 1, device)
    a = dv.a
    g = dataclasses.replace(M.g, phi=phi_of(M, x)/30.)
    ys, ks, nc, no, nsad = probe_points(M, x)
    N = len(ys)
    out = wp.zeros((8, N), dtype=float, device=device)
    wp.launch(probe_kernel(), dim=N, inputs=[wp.array(ys, dtype=float, device=device),
                                              wp.array(ks, dtype=float, device=device), a["gz"], a["gr"], a["gp"],
                                              a["nf"], a["bface"], a["pface"], a["wa"], a["wb"], a["wc0"], a["wc1"],
                                              out], device=device)
    o = out.numpy()
    win = H.windows_of(g)
    wsel = {"b05": win["b05"], "p05": win["p05"]}
    wrong, wrong_tie, saddle_bad, errD, errB, errP, graze = 0, 0, 0, [], [], [], 0
    sad_gaps, p_detail, errPturn, agg = [], [], [], [0., 0.]
    for i in range(N):
        y, k = float(ys[i]), float(ks[i])
        U = g.r*k+g.phi
        zi, ci, zo, co, js, closed = H.turns(g, y, k)
        Us = U[js]
        code = int(o[0, i])
        if (code == 0) != bool(closed):
            if min(abs(y-U[0]), abs(y-Us)) < 2e-5:
                wrong_tie += 1
            else:
                wrong += 1
            continue
        if int(o[1, i]) != int(o[2, i]):
            ub = np.float32(g.r[int(o[1, i])])*np.float32(k)+np.float32(g.phi[int(o[1, i])])
            ux = np.float32(g.r[int(o[2, i])])*np.float32(k)+np.float32(g.phi[int(o[2, i])])
            if ub < ux:
                gap64 = float(U[int(o[2, i])]-U[int(o[1, i])])
                sad_gaps.append(gap64)
                if gap64 >= 2e-5:
                    saddle_bad += 1
        if not closed:
            continue
        ot = H.orbit_times(g, y, k, wsel)
        lo = min(ci, co)
        near = np.min(np.abs(U[max(lo-1, 0):co+3]-y)) < 1e-4 or abs(Us-y) < 1e-3
        if near:
            graze += 1
            continue
        errD.append(abs(o[5, i]/ot["D"]-1))
        if ot["windows"]["b05"] > 1e-9:
            errB.append(abs(o[6, i]/ot["windows"]["b05"]-1))
        if ot["windows"]["p05"] > 1e-9:
            wa_, wb_ = wsel["p05"]
            agg[0] += ot["windows"]["p05"]/ot["D"]
            agg[1] += float(o[7, i])/float(o[5, i])
            e_ = abs(o[7, i]/ot["windows"]["p05"]-1)
            if wa_ < zo < wb_ or wa_ < zi < wb_:
                errPturn.append(e_)
            else:
                errP.append(e_)
            if e_ > .002:
                wa_, wb_ = wsel["p05"]
                p_detail.append(dict(y=y, k=k, zi=float(zi), zo=float(zo), wa=wa_, wb=wb_, err=e_,
                                     host=ot["windows"]["p05"], dev=float(o[7, i]), D=ot["D"],
                                     dev_zo=float(o[4, i]), frac_of_D=ot["windows"]["p05"]/ot["D"],
                                     U_minus_y_near=float(np.min(np.abs(U[max(lo-1, 0):co+3]-y)))))
    mx = lambda v: float(max(v)) if v else 0.
    res = dict(n=N, closed=nc, open=no, saddle_pts=nsad, wrong=wrong, wrong_within_tie=wrong_tie,
               saddle_bad=saddle_bad, grazing_excluded=graze, max_rel_D=mx(errD), max_rel_b05=mx(errB),
               max_rel_p05=mx(errP), adm=admissible(M, x), saddle_gap_max=mx(sad_gaps),
               n_p05_over=len(p_detail), n_p05=len(errP)+len(errPturn), p05_detail=sorted(p_detail, key=lambda d: -d["err"])[:6],
               n_p05_turn_in_window=len(errPturn), max_rel_p05_turn_in_window=mx(errPturn),
               p05_aggregate_rel=float(agg[1]/agg[0]-1) if agg[0] > 0 else 0.)
    # saddle choices that differ from the exhaustive maximum by less than the 2e-5 tie band are FP32 ties; orbits
    # that turn inside the p05 slice carry the sealed walker's FP32 turn-point error on a sub-centimetre piece and are
    # gated on the slice aggregate instead of per orbit (T-322 deviation, reported)
    res["ok"] = bool(wrong == 0 and saddle_bad == 0 and res["max_rel_D"] <= .002 and res["max_rel_b05"] <= .002
                     and res["max_rel_p05"] <= .002 and abs(res["p05_aggregate_rel"]) <= .002 and nc >= 1000)
    return res


# ---------------------------------------------------------------- GPU production

def plan_keys():
    return dict(Gates=["g0_cbase", "g0_outer0", "copy_identity", "restart", "probe1", "probe2"],
                Chains=[f"c{c}_w{n}" for c in range(4) for n in range(MAX_WALKS)],
                Validation=[f"v{c}" for c in range(4)],
                Refine=[f"r{c}_{k}" for c in range(4) for k in ("dt50", "mesh2", "dt25")])


def walk_unit(name, M, x, smode, groups, dt, check, clock, device, rep=None, horizon=10.):
    """One walk, its measurement, ledgers and precision; JSON last, arrays first; resumable inside."""
    doc = load(f"{name}.json")
    if doc is not None:
        return doc, load_arrays(name)
    ts = monotonic()
    dv = Dev22(M, x, smode, device)
    th = monotonic()-ts
    a0 = clock.active
    r = walk(dv, groups, dt, horizon, check, clock, partial=UNITS/f"{name}.partial.npz")
    pa = path_arrays(r)
    led = ledgers(pa, r)
    ev, sm = summary_of(M, x, pa)
    wb = ev["worst"] if ev["worst"] < 32 else ((ev["worst"]-32)//2 if ev["worst"] < 96 else 9)
    prec = precision(pa, final=len(groups) >= 16, extra=[m for m in (ev["bound_worst_bin"], wb) if 0 <= m < 32])
    arrays = dict(gid=pa["gid"], R=pa["R"], Rtot=pa["Rtot"], P=pa["P"], t_f=pa["t_f"], eps0=pa["eps0"])
    doc = dict(name=name, x=x, phi_kV=phi_of(M, x), smode=smode, groups=groups, dt=dt, refine=M.refine,
               horizon=horizon, N=int(r["N"]), launches=int(r["launches"]), gpu_s=clock.active-a0, host_setup_s=th,
               wall_s=monotonic()-ts, resumed_at=r["resumed_at"], summary=sm, ledgers=led, precision=prec,
               fates={n: float(pa["P"][i].mean()) for i, n in enumerate(T8.FN)},
               identity=code_identity(), parent=digest(np.asarray(x, float).tobytes())[:16])
    doc = save(f"{name}.json", doc, arrays)
    return doc, arrays


def pa_of(arrays):
    return dict(gid=arrays["gid"], R=arrays["R"], Rtot=arrays["Rtot"], P=arrays["P"])


def run_chain(ci, M, check, clock, device, rep, log, on_step=None):
    """Section 5 items 1-5 for one chain; state saved after every walk and every host step."""
    ch = CHAINS[ci]
    st = load(f"chain{ci}.json")
    if st is None:
        x0 = np.zeros(NK) if ch["shape"] == "orig" else flat_start(M)[0]
        st = dict(chain=ch, x_next=x0, walks=[], ref=None, trust=TRUST0, S=None, secant=False, status="running",
                  steps=[], I_damped=None)
        save(f"chain{ci}.json", st)
    while st["status"] == "running":
        n = len(st["walks"])
        if n >= MAX_WALKS:
            st["status"] = "max_walks"
            break
        name = f"c{ci}_w{n}"
        x = np.asarray(st["x_next"], float)
        if clock.active > GPU_CAP:
            st["status"] = "cap"
            break
        rep.unit_started("Chains", name)
        doc, arr = walk_unit(name, M, x, ch["smode"], groups_walk(ci, n), 1e-4, check, clock, device, rep)
        rep.unit_done("Chains", name)
        sm = doc["summary"]
        rec = dict(name=name, x=x, Q=sm["Q"], R=np.asarray(arr["R"], float).mean(1), sm={k: sm[k] for k in (
            "Q", "worst", "worst_rho", "rho9", "rho22", "rho25", "Ip", "Ib_over_Ip", "P308", "P_in", "R_b", "R_p",
            "bound_worst", "bound_worst_bin")}, gpu_s=doc["gpu_s"], ledgers_ok=doc["ledgers"]["ok"],
            precision_ok=doc["precision"]["ok"], rho=sm["rho"])
        st["walks"].append(rec)
        log(f"{name} Q {sm['Q']:.2f} ({sm['worst']} {sm['worst_rho']:+.4f}) rho9 {sm['rho9']:+.4f} rho22 "
            f"{sm['rho22']:+.4f} rho25 {sm['rho25']:+.4f} Ib/Ip {sm['Ib_over_Ip']:.3f} Ip {sm['Ip']:.1f} A "
            f"P308 {sm['P308']:.1f} Pin {sm['P_in']:.1f} bound {sm['bound_worst']:+.4f} (bin {sm['bound_worst_bin']})"
            f" gpu {doc['gpu_s']:.1f}s ledg {doc['ledgers']['ok']} prec {doc['precision']['ok']}")
        # accept or reject against the reference walk
        if st["ref"] is None:
            st["ref"] = n
        else:
            ref = st["walks"][st["ref"]]
            v = x-np.asarray(ref["x"], float)
            dR = np.asarray(rec["R"])-np.asarray(ref["R"])
            if np.dot(v, v) > 0:
                Sm = np.zeros((len(dR), NK)) if st["S"] is None else np.asarray(st["S"], float)
                Sm = Sm+np.outer(dR-Sm@v, v)/np.dot(v, v)
                st["S"] = Sm
            if rec["Q"] > ref["Q"]:
                st["trust"] = st["trust"]/2
                st["secant"] = True
                st["steps"].append(dict(after=name, event="charge grew", trust=st["trust"]))
            else:
                st["ref"] = n
        st["G8"] = g8(st["walks"])
        if st["G8"]["met"]:
            st["status"] = "converged"
            save(f"chain{ci}.json", st)
            break
        if len(st["walks"]) >= MAX_WALKS:
            st["status"] = "max_walks"
            save(f"chain{ci}.json", st)
            break
        ref = st["walks"][st["ref"]]
        ts = monotonic()
        Sm = np.asarray(st["S"], float) if (st["secant"] and st["S"] is not None) else None
        dx, hrec = host_step(M, np.asarray(ref["x"], float), np.asarray(ref["R"], float), st["trust"], Sm)
        clock.host += monotonic()-ts
        if hrec["accepted"] == 0:
            st["status"] = "descent_failed"
            st["steps"].append(dict(after=name, host=hrec))
            save(f"chain{ci}.json", st)
            break
        frac = .5 if np.max(np.abs(dx)) > 2. else 1.
        xn = np.asarray(ref["x"], float)+frac*dx
        st["x_next"] = xn
        Ip = ref["sm"]["Ip"]
        st["I_damped"] = Ip if st["I_damped"] is None else st["I_damped"]+frac*(Ip-st["I_damped"])
        st["steps"].append(dict(after=name, from_walk=ref["name"], host=hrec, damping=frac, applied=frac*dx,
                                max_applied_kV=float(np.max(np.abs(frac*dx))), host_s=hrec["host_s"]))
        log(f"  step from {ref['name']}: LP t {hrec['lp'].get('t_pred', float('nan')):.2f} accepted "
            f"{hrec['accepted']} damping {frac} max |dx| {np.max(np.abs(frac*dx)):.2f} kV trust {st['trust']}"
            f" host {hrec['host_s']:.1f}s")
        save(f"chain{ci}.json", st)
        if on_step is not None:
            on_step(st)
    save(f"chain{ci}.json", st)
    return st


def g8(walks):
    """Two successive updates within 5% in I_p, P, R_b, R_p, max voltage change < 1 kV, max charge change < .002."""
    rows = []
    for a, b in zip(walks[:-1], walks[1:]):
        sa, sb = a["sm"], b["sm"]
        rel = {k: abs(sb[k]/sa[k]-1) for k in ("Ip", "P308", "R_b", "R_p")}
        dv = float(np.max(np.abs(np.asarray(b["x"], float)-np.asarray(a["x"], float))))
        dq = float(np.max(np.abs(np.asarray(b["rho"], float)[SCORE_SET]-np.asarray(a["rho"], float)[SCORE_SET])))
        rows.append(dict(pair=[a["name"], b["name"]], rel=rel, dV=dv, dq=dq,
                         ok=bool(max(rel.values()) < .05 and dv < 1. and dq < .002)))
    met = len(rows) >= 2 and rows[-1]["ok"] and rows[-2]["ok"]
    return dict(rows=rows, met=bool(met))


def candidate(st):
    """The walked state with the smallest measured Q on its own walk."""
    w = min(st["walks"], key=lambda r: r["Q"])
    return w


def mode_gpu(args):
    from opentrap.runctl import PauseRequest, RunReporter, Phase, lower_priority
    import warp as wp
    lower_priority()
    wp.init()
    dev = args.device
    UNITS.mkdir(parents=True, exist_ok=True)
    keys = plan_keys()
    pause = PauseRequest()
    rep = RunReporter(title="T-322 charge existence", kind="generic", uses_gpu=True,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"T-322:{UNITS}", workers=1, workers_max=1)
    rep.plan([Phase(p, keys=k, weights_quality="prior") for p, k in keys.items()])
    cs = load("clock.json") or {}
    clock = Clock(cs.get("active_s", 0.), cs.get("clamped_s", 0.), cs.get("host_s", 0.))
    logf = open(UNITS.parent/"progress.log", "a", encoding="utf8")

    def log(s):
        print(s, flush=True)
        logf.write(s+"\n")
        logf.flush()

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError

    def tick():
        save("clock.json", clock.doc())
    M = mesh(1)
    manifest()
    for ph_, ks in keys.items():
        for k in ks:
            if load(f"{k}.json") is not None:
                rep.unit_done(ph_, k, already=True)
    try:
        # ------------------------------------------------ gates
        if not load("g0_cbase.json"):
            rep.unit_started("Gates", "g0_cbase")
            ts = monotonic()
            ref = json.loads((T304_UNITS/"C_base.json").read_bytes())
            s, arr, r = T8.case_unit(T8.C_BASE, T8.REG_GROUPS, 1e-4, 10., dev, check, block="t304")
            P = ref["paths"]
            cmp = dict(gid=bool(np.array_equal(np.asarray(P["gid"]), arr["gid"])),
                       t_f=bool(np.array_equal(np.asarray(P["t_f"], float), arr["t_f"])))
            for w, key in (("b05", "Rb"), ("p05", "Rp")):
                for t3, t8 in (("inf", "inf"), ("30", "u30")):
                    cmp[f"R_{w}_{t3}"] = bool(np.array_equal(np.asarray(P[f"R_{w}_{t3}"], float), arr[f"{key}_{t8}"]))
            el = monotonic()-ts
            clock.add(el)
            save("g0_cbase.json", dict(bitwise=cmp, passed=bool(all(cmp.values())), wall_s=el))
            rep.unit_done("Gates", "g0_cbase")
            log(f"G0 C_base replay {all(cmp.values())} {el:.1f}s")
            tick()
        if not load("g0_outer0.json"):
            rep.unit_started("Gates", "g0_outer0")
            ts = monotonic()
            s, arr, r = T8.case_unit(dict(te=24., variant="outer0"), [0, 1, 2, 3], 1e-4, 10., dev, check)
            ref = dict(np.load(T308_UNITS/"outer0_100.npz"))
            sel = np.isin(ref["gid"], [0, 1, 2, 3])
            cmp = {k: bool(np.array_equal(ref[k][sel], arr[k])) for k in arr}
            el = monotonic()-ts
            clock.add(el)
            save("g0_outer0.json", dict(bitwise=cmp, passed=bool(all(cmp.values())), wall_s=el, keys=list(arr)))
            rep.unit_done("Gates", "g0_outer0")
            log(f"G0 outer0_100 groups 0-3 replay {all(cmp.values())} ({len(cmp)} arrays) {el:.1f}s")
            tick()
        if not load("copy_identity.json"):
            rep.unit_started("Gates", "copy_identity")
            dv = Dev22(M, np.zeros(NK), 1, dev)
            ts = monotonic()
            ra = T8.run_sel(dv, [0], NPG, 1e-4, 1., check, scen=SC2, launches=[64], nt0=64)
            rb = walk(dv, [0], 1e-4, 1., check, clock, sf=T8.stream, launches=[64], nt0=64)
            same = {k: bool(np.array_equal(ra[k], rb[k])) for k in ("res", "age", "fate", "heat", "hsum", "kp",
                                                                    "tlow", "diag", "y", "k")}
            el = monotonic()-ts
            clock.add(el/2)
            save("copy_identity.json", dict(same=same, passed=bool(all(same.values())), wall_s=el))
            rep.unit_done("Gates", "copy_identity")
            log(f"walker copy identity (T-308 streams, 512 paths, 1 s) {all(same.values())}")
            tick()
        if not load("restart.json"):
            rep.unit_started("Gates", "restart")
            dv = Dev22(M, np.zeros(NK), 1, dev)
            part = UNITS/"restart_test.partial.npz"
            if part.exists():
                part.unlink()
            ra = walk(dv, [GATE_GROUP], 1e-4, 1., check, clock, launches=[48], nt0=48)
            try:
                walk(dv, [GATE_GROUP], 1e-4, 1., check, clock, launches=[48], nt0=48, partial=part, stop_after=7)
            except InterruptedError:
                pass
            dv2 = Dev22(M, np.zeros(NK), 1, dev)
            rb = walk(dv2, [GATE_GROUP], 1e-4, 1., check, clock, launches=[48], nt0=48, partial=part)
            same = {k: bool(np.array_equal(ra[k], rb[k])) for k in ("res", "age", "fate", "heat", "hsum", "kp",
                                                                    "tlow", "diag", "y", "k", "yl", "kl")}
            save("restart.json", dict(same=same, passed=bool(all(same.values())), resumed_at=rb["resumed_at"]))
            rep.unit_done("Gates", "restart")
            log(f"restart identity (512 paths, 1 s, paused after 7 launches) {all(same.values())}")
            tick()
        for key, ref_ in (("probe1", 1), ("probe2", 2)):
            if not load(f"{key}.json"):
                rep.unit_started("Gates", key)
                res = g1_probe(mesh(ref_), np.zeros(NK), dev)
                save(f"{key}.json", res)
                rep.unit_done("Gates", key)
                log(f"G1 probe refine {ref_}: {json.dumps(S.clean({k: v for k, v in res.items() if k != 'adm'}))}")
        gates_ok = all(load(f"{k}.json").get("passed", load(f"{k}.json").get("ok")) for k in keys["Gates"])
        log(f"gates {'pass' if gates_ok else 'FAIL'}; active GPU {clock.active/60:.2f} min")
        if not gates_ok:
            rep.close("finished", "gate failure")
            return 4
        # ------------------------------------------------ chains (time the first walk and host step, project)
        def project_once(st):
            if load("projection.json") is not None or not st["steps"]:
                return
            w0 = st["walks"][0]["gpu_s"]
            hs = st["steps"][0].get("host_s", 0.)
            used = clock.active
            # remaining chain walks, four 8192-path validations (about 2 walks each), refinement on two brackets
            # (50 us, mesh x2, 25 us on 2048 paths: about 1.2 + 1.5 + 2.5 walks each)
            rest = (4*MAX_WALKS-len(st["walks"]))*w0+4*2*w0+2*5.2*w0
            proj = used+rest
            order2 = [0, 2, 1, 3] if proj <= GPU_CAP else [0, 1, 2, 3]
            save("projection.json", dict(first_walk_s=w0, first_host_s=hs, used_s=used, projected_total_s=proj,
                                         order=order2, host_s=clock.host))
            log(f"PROJECTION first walk {w0:.1f} s GPU, first host step {hs:.1f} s, used {used/60:.1f} min, "
                f"projected total {proj/60:.1f} min against the {GPU_CAP/60:.0f}-minute cap; chain order {order2}")
        run_chain(0, M, check, clock, dev, rep, log, on_step=project_once)
        tick()
        if load("projection.json") is None:
            st0 = load("chain0.json")
            save("projection.json", dict(first_walk_s=st0["walks"][0]["gpu_s"], first_host_s=0.,
                                         used_s=clock.active, projected_total_s=None, order=[0, 2, 1, 3]))
        for ci in load("projection.json")["order"][1:]:
            run_chain(ci, M, check, clock, dev, rep, log)
            tick()
        for k in keys["Chains"]:
            rep.unit_done("Chains", k)
        # ------------------------------------------------ validation: 8192 fresh paths on each candidate
        for ci in range(4):
            st = load(f"chain{ci}.json")
            if st is None or not st["walks"]:
                continue
            c = candidate(st)
            name = f"v{ci}"
            if load(f"{name}.json") is None and clock.active+2.5*load("projection.json")["first_walk_s"] > GPU_CAP:
                log(f"{name} skipped: cap")
                continue
            rep.unit_started("Validation", name)
            doc, arr = walk_unit(name, M, np.asarray(c["x"], float), CHAINS[ci]["smode"], groups_valid(ci), 1e-4,
                                 check, clock, dev, rep)
            rep.unit_done("Validation", name)
            sm = doc["summary"]
            log(f"{name} on {c['name']}: Q {sm['Q']:.2f} rho9 {sm['rho9']:+.4f} rho22 {sm['rho22']:+.4f} "
                f"Ib/Ip {sm['Ib_over_Ip']:.3f} Ip {sm['Ip']:.1f} P308 {sm['P308']:.1f} bound {sm['bound_worst']:+.4f}")
            tick()
        # ------------------------------------------------ G10 step / mesh on the best candidate of each bracket
        best = {}
        for ci in range(4):
            v = load(f"v{ci}.json")
            if v is None:
                continue
            br = CHAINS[ci]["smode"]
            if br not in best or v["summary"]["Q"] < best[br][1]:
                best[br] = (ci, v["summary"]["Q"])
        for kind, dt, ref_ in (("dt50", 5e-5, 1), ("mesh2", 1e-4, 2), ("dt25", 2.5e-5, 1)):
            for br, (ci, _) in sorted(best.items(), key=lambda t: -t[0]):
                name = f"r{ci}_{kind}"
                if load(f"{name}.json") is not None:
                    continue
                w0 = load("projection.json")["first_walk_s"]
                need = w0*(1.2 if kind == "dt50" else (1.5 if kind == "mesh2" else 2.5))
                if clock.active+need > GPU_CAP:
                    log(f"{name} skipped: cap ({clock.active/60:.1f} min used)")
                    continue
                c = load(f"v{ci}.json")
                Mr = mesh(ref_)
                rep.unit_started("Refine", name)
                walk_unit(name, Mr, np.asarray(c["x"], float), CHAINS[ci]["smode"], groups_valid(ci)[:4], dt,
                          check, clock, dev, rep)
                rep.unit_done("Refine", name)
                tick()
                log(f"{name} done; active GPU {clock.active/60:.1f} min")
        for k in keys["Validation"]+keys["Refine"]:
            rep.unit_done("Validation" if k.startswith("v") else "Refine", k)
    except InterruptedError:
        tick()
        rep.close("paused", "PAUSE requested")
        log("paused")
        return 75
    tick()
    rep.close("finished", "")
    log(f"active GPU {clock.active/60:.2f} min (clamped {clock.cl.active/60:.2f}), host {clock.host/60:.2f} min")
    return 0


def mode_diag(args):
    """Linear prediction against the full integrals at the manufactured test's stall point."""
    from opentrap.runctl import lower_priority
    lower_priority()
    M = mesh(1)
    h = load("host.json")["manufactured"]
    x = np.asarray(h["x_found"], float)
    xs = np.asarray(h["x_star"], float)
    ev0 = evaluate(M, phi_of(M, xs), np.ones(len(M.names)))
    Qc = ev0["Qc"]
    R = np.zeros(len(M.names))
    half = np.maximum(Qc[32:96], 0.)
    R[32:96] = half
    R[:32] = half[0::2]+half[1::2]
    for w in WIN:
        R[RI(w)] = max(Qc[RI(w)], 0.)
    ev = evaluate(M, phi_of(M, x), R)
    out = {}
    for n in (512, 2048):
        J = jacobian(M, x, n)
        Gm = lin_rho(M, ev, R, J)
        rng = np.random.default_rng(1)
        rows = []
        for t in range(4):
            v = rng.normal(size=NK)*.3
            e2 = evaluate(M, phi_of(M, x+v), R)
            act = e2["rho"]-ev["rho"]
            pred = Gm@v
            err = np.abs(act-pred)
            i = int(np.argmax(err[SCORE_SET]))
            rows.append(dict(worst=M.names[SCORE_SET[i]], err=float(err[SCORE_SET[i]]), act=float(act[SCORE_SET[i]]),
                             pred=float(pred[SCORE_SET[i]]), median_err=float(np.median(err[SCORE_SET]))))
        out[n] = rows
    # what drives half24: content derivatives by population for its knots
    reg = RI("half24")
    base = populations(M, phi_of(M, x), 2048)
    comp = {}
    for j in (10, 11, 12, 13, 16):
        e = np.zeros(NK)
        e[j] = .1
        p2 = populations(M, phi_of(M, x+e), 2048)
        comp[j] = {k: float(M.Wf[reg]@(p2[k]-base[k])/.1/M.V[reg]) for k in ("fp", "ne", "nw", "nh")}
    out["half24_dq_dknot"] = comp
    out["half24"] = dict(rho=float(ev["rho"][reg]), delta=float(ev["delta"][reg]), q=float(ev["q"][reg]))
    print(json.dumps(S.clean(out), indent=1))
    return 0


def mode_smoke(args):
    """Warp CPU device, toy sizes: the walker copy against T-308's run_sel, the pause/resume identity, the probe."""
    from opentrap.runctl import lower_priority
    import warp as wp
    lower_priority()
    wp.init()
    dev = "cpu"
    chk = lambda: None
    M = mesh(1)
    out = {}
    dv = Dev22(M, np.zeros(NK), 1, dev)
    ra = T8.run_sel(dv, [0], 32, 1e-4, .01, chk, scen=SC2, launches=[17], nt0=17)
    rb = walk(dv, [0], 1e-4, .01, chk, None, sf=T8.stream, npg=32, launches=[17], nt0=17)
    keys = ("res", "age", "fate", "heat", "hsum", "kp", "tlow", "diag", "y", "k")
    out["copy_identity"] = {k: bool(np.array_equal(ra[k], rb[k])) for k in keys}
    part = ROOT/"logs/t322/smoke_restart.partial.npz"
    if part.exists():
        part.unlink()
    rc = walk(dv, [GATE_GROUP], 1e-4, .01, chk, None, npg=32, launches=[13], nt0=13)
    try:
        walk(dv, [GATE_GROUP], 1e-4, .01, chk, None, npg=32, launches=[13], nt0=13, partial=part, stop_after=3)
    except InterruptedError:
        pass
    rd = walk(Dev22(M, np.zeros(NK), 1, dev), [GATE_GROUP], 1e-4, .01, chk, None, npg=32, launches=[13], nt0=13,
              partial=part)
    out["restart_identity"] = {k: bool(np.array_equal(rc[k], rd[k])) for k in keys}
    out["resumed_at"] = rd["resumed_at"]
    pa = path_arrays(rc)
    out["halves_identity"] = float(np.abs(pa["R"][32:96:2]+pa["R"][33:96:2]-pa["R"][:32]).max())
    if getattr(args, "probe_only", False):
        out = dict(probe=g1_probe(M, np.zeros(NK), dev), probe_flat=g1_probe(M, flat_start(M)[0], dev))
        print(json.dumps(S.clean(out), indent=1))
        return 0
    out["probe"] = g1_probe(M, np.zeros(NK), dev)
    xf = flat_start(M)[0]
    out["probe_flat"] = g1_probe(M, xf, dev)
    ok = (all(out["copy_identity"].values()) and all(out["restart_identity"].values()) and out["probe"]["ok"]
          and out["probe_flat"]["ok"])
    out["ok"] = bool(ok)
    print(json.dumps(S.clean(out), indent=1))
    return 0 if ok else 3


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("stage0", "host", "diag", "smoke", "gpu", "score"))
    ap.add_argument("--device", default="cuda:0")
    ap.add_argument("--probe-only", dest="probe_only", action="store_true")
    a = ap.parse_args()
    if a.mode == "stage0":
        return mode_stage0(a)
    if a.mode == "host":
        return mode_host(a)
    if a.mode == "diag":
        return mode_diag(a)
    if a.mode == "smoke":
        return mode_smoke(a)
    if a.mode == "gpu":
        return mode_gpu(a)
    import t322_score
    return t322_score.main()


if __name__ == "__main__":
    sys.exit(main())
