"""T-292. Figure-eight geometry first (notes/t288_figure_eight.md sections 2, 5.2, 6.1 item 1, 6.4 item 1).

Closed axis: two 100 m flat 5 T legs (high at z = +2.5 m along t1 = (cos a, sin a, 0), low at z = -2.5 m along
t2 = (-cos a, sin a, 0), midpoints over the origin), each with 8 m straight ramps b = 4^F(u), F' = (8/3) sin^4(pi u),
to a uniform 20 T connector: a vertical S down (or up) 2.5 m in the leg's tangent plane, a horizontal arc through
pi + 2a (clockwise at the +x end, counterclockwise at the -x end) and a second S. Every sharp signed-curvature
pattern (S: +-1/d then -+1/d, arc: -+1/d, d = 10 m) is convolved with 8 cos^4(pi s / 2 sigma)/(3 * 2 sigma) on
|s| <= sigma = 1.5 m; supports just touch, ramps end where a support starts. Two roots: the S pattern half-length
ell (drop 2.5 m) and a (y closure (L + 2P) sin a + dy_arc = 0, L = 116 m).

Bishop frame (e1, e2, t): e2 = z on every horizontal piece, e1 = z x t; in an S, e1 is constant and e2 = t x e1.
kappa1 (horizontal arcs) and kappa2 (S pieces) are signed components of t' on e1, e2. Return map is the identity.

Map (section 2.2): U = X/sqrt(b), w = kappa.U, c = 3|kappa|^2/64 + b''/(16 b),
  x = U (1 - w/4 + c |U|^2) - kappa |U|^2/8,   r = C(s) + e_i x_i,   D = det dx/dX,   h = 1 - kappa.x,
  g3 = h D = r_s.(r_1 x r_2),   G = |r_s| = sqrt(h^2 + |x_s|^2),   |B|/B_L = G/g3,   B = B_L r_s/g3.

Modes (Rule W launcher, CPU slot): run.
"""
import argparse
import json
import math
import sys
from functools import lru_cache
from pathlib import Path
from time import monotonic

import numpy as np
from scipy.optimize import brentq

SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
from c17_batches import ROOT, MIRROR, digest, encode  # noqa: E402

HERE = Path(__file__).resolve()
OUT = ROOT/"findings/t292_geometry.json"
CACHE = ROOT/"logs/t292"
BACKUP = MIRROR/"t292"
NOTE = ROOT/"notes/t288_figure_eight.md"

BL, D_ARC, SIG, LEG, RAMP, RM, DROP = 5., 10., 1.5, 100., 8., 4., 2.5
L_STRAIGHT = LEG+2*RAMP
VOL = 200.
P_PK = 2.633e6*math.sqrt(159.25/200)
MU0 = 4e-7*math.pi
LN_R = math.log(RM)
WALL = 1.0
RADII = (.25, .5, .8, .95)
ANGLES = 16
SPECIES = {"D": (2.013553, 1, 30.), "T": (3.015501, 1, 30.), "alpha": (4.001506, 2, 3500.)}
AMU, QE = 1.66053906660e-27, 1.602176634e-19
Z = np.array([0., 0., 1.])


# ---------------------------------------------------------------- smoothing kernel

def kern(t, order):
    """Unit-area 8 cos^4(pi t/2 sigma)/(3 * 2 sigma) on |t| <= sigma. order -2: double integral, -1: integral,
    0: kernel, 1: first derivative, 2: second derivative."""
    t = np.asarray(t, float)
    a = math.pi/(2*SIG)
    th = np.clip(t, -SIG, SIG)*a
    inside = np.abs(t) <= SIG
    c, sn = np.cos(th), np.sin(th)
    if order == 0:
        return np.where(inside, 4/(3*SIG)*c**4, 0.)
    if order == 1:
        return np.where(inside, -16/(3*SIG)*a*c**3*sn, 0.)
    if order == 2:
        return np.where(inside, 4/(3*SIG)*a*a*(12*c*c*sn*sn-4*c**4), 0.)
    if order == -1:
        v = 8/(3*math.pi)*(3*th/8+np.sin(2*th)/4+np.sin(4*th)/32+3*math.pi/16)
        return np.where(t < -SIG, 0., np.where(t > SIG, 1., v))
    if order == -2:
        c0 = -3*math.pi**2/64+15/128
        v = 16*SIG/(3*math.pi**2)*(3*th*th/16-np.cos(2*th)/8-np.cos(4*th)/128+3*math.pi*th/16-c0)
        return np.where(t < -SIG, 0., np.where(t > SIG, t, v))
    raise ValueError(order)


def pattern(s, blocks, order):
    """Smoothed piecewise-constant pattern sum amp [start, end). order -1 angle, 0 value, 1..3 derivatives."""
    s = np.asarray(s, float)
    out = np.zeros_like(s)
    for a, b, amp in blocks:
        out = out+amp*(kern(s-a, order-1)-kern(s-b, order-1))
    return out


GLX, GLW = np.polynomial.legendre.leggauss(24)


def panel_edges(L, blocks=(), panel=.25):
    """Panel edges on [0, L], broken at every kernel support edge of the blocks."""
    br = {0., float(L)}
    for a, b, _ in blocks:
        for e in (a-SIG, a+SIG, b-SIG, b+SIG):
            if 0 < e < L:
                br.add(float(e))
    br = sorted(br)
    out = [0.]
    for a, b in zip(br[:-1], br[1:]):
        m = max(1, int(math.ceil((b-a)/panel)))
        out.extend(np.linspace(a, b, m+1)[1:].tolist())
    return np.array(out)


def panel_integrals(f, edges):
    """Per-panel 24-point Gauss-Legendre integrals of f (f returns (..., n) on a flat point array)."""
    mid, half = (edges[1:]+edges[:-1])/2, (edges[1:]-edges[:-1])/2
    pts = (mid[:, None]+half[:, None]*GLX[None, :]).ravel()
    v = np.asarray(f(pts))
    v = v.reshape(v.shape[:-1]+(len(mid), len(GLX)))
    return (v*(half[:, None]*GLW[None, :])).sum(-1)


def tangent_seg(sg, sr):
    sr = np.asarray(sr, float)
    k = sg["kind"]
    if k == "S":
        th = pattern(sr, sg["blocks"], -1)
        return sg["tL"].reshape((3,)+(1,)*sr.ndim)*np.cos(th)-Z.reshape((3,)+(1,)*sr.ndim)*np.sin(th)
    if k == "arc":
        phi = sg["phi0"]+pattern(sr, sg["blocks"], -1)
        return np.stack([np.cos(phi), np.sin(phi), 0*phi])
    return sg["t"].reshape((3,)+(1,)*sr.ndim)*np.ones_like(sr)


# ---------------------------------------------------------------- ramp

def ramp_g(sr, rising):
    """ln b and its first four s-derivatives on an 8 m ramp (local coordinate sr in [0, RAMP])."""
    u = np.asarray(sr, float)/RAMP
    v = u if rising else 1-u
    sg = 1. if rising else -1.
    tp = 2*math.pi
    F = [v-2*np.sin(tp*v)/(3*math.pi)+np.sin(2*tp*v)/(12*math.pi),
         1-4/3*np.cos(tp*v)+np.cos(2*tp*v)/3,
         8*math.pi/3*np.sin(tp*v)-4*math.pi/3*np.sin(2*tp*v),
         16*math.pi**2/3*(np.cos(tp*v)-np.cos(2*tp*v)),
         -32*math.pi**3/3*np.sin(tp*v)+64*math.pi**3/3*np.sin(2*tp*v)]
    return [LN_R*F[k]*(sg**k)/RAMP**k for k in range(5)]


def b_from_g(g):
    g0, g1, g2, g3, g4 = g
    b = np.exp(g0)
    return [b, b*g1, b*(g2+g1*g1), b*(g3+3*g1*g2+g1**3), b*(g4+4*g1*g3+3*g2*g2+6*g1*g1*g2+g1**4)]


# ---------------------------------------------------------------- roots and layout

def s_blocks(ell, down):
    sg = 1. if down else -1.
    return [(SIG, SIG+ell, sg/D_ARC), (SIG+ell, SIG+2*ell, -sg/D_ARC)]


def s_drop_run(ell):
    bl = s_blocks(ell, True)
    e = panel_edges(2*ell+2*SIG, bl)
    drop = float(panel_integrals(lambda s: np.sin(pattern(s, bl, -1)), e).sum())
    run = float(panel_integrals(lambda s: np.cos(pattern(s, bl, -1)), e).sum())
    return drop, run


def arc_blocks(alpha, cw):
    la = D_ARC*(math.pi+2*alpha)
    return [(SIG, SIG+la, (-1. if cw else 1.)/D_ARC)], la


def arc_dxy(alpha):
    bl, la = arc_blocks(alpha, True)
    e = panel_edges(la+2*SIG, bl)
    v = panel_integrals(lambda s: np.stack([np.cos(alpha+pattern(s, bl, -1)), np.sin(alpha+pattern(s, bl, -1))]), e)
    return float(v[0].sum()), float(v[1].sum())


@lru_cache(maxsize=None)
def geometry():
    ell = brentq(lambda e: s_drop_run(e)[0]-DROP, 3., 8., xtol=1e-14, rtol=1e-15)
    drop, P = s_drop_run(ell)
    alpha = brentq(lambda a: (L_STRAIGHT+2*P)*math.sin(a)+arc_dxy(a)[1], .05, .3, xtol=1e-15, rtol=1e-15)
    _, la = arc_blocks(alpha, True)
    t1 = np.array([math.cos(alpha), math.sin(alpha), 0.])
    t2 = np.array([-math.cos(alpha), math.sin(alpha), 0.])
    LS, LA = 2*ell+2*SIG, la+2*SIG
    spec = [("leg_hi_b", "leg", LEG/2, dict(t=t1)),
            ("ramp_R1", "ramp_up", RAMP, dict(t=t1)),
            ("S_R1", "S", LS, dict(tL=t1, blocks=s_blocks(ell, True))),
            ("arc_R", "arc", LA, dict(phi0=alpha, blocks=arc_blocks(alpha, True)[0])),
            ("S_R2", "S", LS, dict(tL=t2, blocks=s_blocks(ell, True))),
            ("ramp_R2", "ramp_dn", RAMP, dict(t=t2)),
            ("leg_lo", "leg", LEG, dict(t=t2)),
            ("ramp_L1", "ramp_up", RAMP, dict(t=t2)),
            ("S_L1", "S", LS, dict(tL=t2, blocks=s_blocks(ell, False))),
            ("arc_L", "arc", LA, dict(phi0=math.pi-alpha, blocks=arc_blocks(alpha, False)[0])),
            ("S_L2", "S", LS, dict(tL=t1, blocks=s_blocks(ell, False))),
            ("ramp_L2", "ramp_dn", RAMP, dict(t=t1)),
            ("leg_hi_a", "leg", LEG/2, dict(t=t1))]
    segs, s0 = [], 0.
    for name, kind, L, extra in spec:
        segs.append(dict(name=name, kind=kind, s0=s0, L=L, **extra))
        s0 += L
    r = np.array([0., 0., DROP])
    for sg in segs:
        sg["r0"] = r.copy()
        if sg["kind"] in ("S", "arc"):
            sg["edges"] = panel_edges(sg["L"], sg["blocks"])
            seg_ = sg
            parts = panel_integrals(lambda q: tangent_seg(seg_, q), sg["edges"])
            sg["cum"] = np.concatenate([np.zeros((3, 1)), np.cumsum(parts, axis=1)], axis=1)
        r = r+seg_integral(sg, np.array([sg["L"]]))[:, 0]
    return dict(ell=ell, drop=drop, P=P, alpha=alpha, arc_angle=math.pi+2*alpha, arc_len=la, S_len=LS,
                arc_support=LA, total=s0, segs=segs, r_end=r)


def seg_integral(sg, sr):
    """Integral of the tangent from the segment start to local arclength sr (3, len(sr)): cumulative panel
    table plus one 24-point Gauss-Legendre rule inside the last panel."""
    sr = np.atleast_1d(np.asarray(sr, float))
    if sg["kind"] not in ("S", "arc"):
        return sg["t"][:, None]*sr[None, :]
    e = sg["edges"]
    i = np.clip(np.searchsorted(e, sr, side="right")-1, 0, len(e)-2)
    a = e[i]
    half = (sr-a)/2
    pts = (a+half)[:, None]+half[:, None]*GLX[None, :]
    part = (tangent_seg(sg, pts)*(half[:, None]*GLW[None, :])).sum(-1)
    return sg["cum"][:, i]+part


def frame_seg(sg, sr):
    """C, t, e1, e2 from one segment's own formulas at local arclength sr (may equal the segment length)."""
    sr = np.atleast_1d(np.asarray(sr, float))
    C = sg["r0"][:, None]+seg_integral(sg, sr)
    t = tangent_seg(sg, sr)
    if sg["kind"] == "S":
        th = pattern(sr, sg["blocks"], -1)
        e1 = np.cross(Z, sg["tL"])[:, None]*np.ones_like(sr)
        e2 = Z[:, None]*np.cos(th)+sg["tL"][:, None]*np.sin(th)
    elif sg["kind"] == "arc":
        phi = sg["phi0"]+pattern(sr, sg["blocks"], -1)
        e1 = np.stack([-np.sin(phi), np.cos(phi), 0*phi])
        e2 = Z[:, None]*np.ones_like(sr)
    else:
        e1 = np.cross(Z, sg["t"])[:, None]*np.ones_like(sr)
        e2 = Z[:, None]*np.ones_like(sr)
    return C, t, e1, e2


def locate(s):
    g = geometry()
    s = np.mod(np.asarray(s, float), g["total"])
    starts = np.array([sg["s0"] for sg in g["segs"]])
    idx = np.clip(np.searchsorted(starts, s, side="right")-1, 0, len(starts)-1)
    return s, idx


# ---------------------------------------------------------------- axis functions

AXIS_KEYS = ("b", "b1", "b2", "b3", "b4", "k1", "k2", "k1p", "k2p", "k1pp", "k2pp", "k1ppp", "k2ppp")


def axis(s):
    """b and four derivatives; kappa_1, kappa_2 and three derivatives (all in s, metres)."""
    g = geometry()
    s, idx = locate(s)
    out = {k: np.zeros_like(s) for k in AXIS_KEYS}
    out["b"][:] = 1.
    for i, sg in enumerate(g["segs"]):
        m = idx == i
        if not m.any():
            continue
        sr = s[m]-sg["s0"]
        if sg["kind"] in ("ramp_up", "ramp_dn"):
            bb = b_from_g(ramp_g(sr, sg["kind"] == "ramp_up"))
            for k, v in zip(("b", "b1", "b2", "b3", "b4"), bb):
                out[k][m] = v
        elif sg["kind"] in ("S", "arc"):
            out["b"][m] = RM
            comp, sgn = ("2", -1.) if sg["kind"] == "S" else ("1", 1.)
            for suf, order in (("", 0), ("p", 1), ("pp", 2), ("ppp", 3)):
                out[f"k{comp}{suf}"][m] = sgn*pattern(sr, sg["blocks"], order)
    out["seg"] = idx
    return out


def frame(s):
    """Axis position C and the Bishop frame t, e1, e2, each (3, n)."""
    g = geometry()
    s, idx = locate(s)
    n = len(s)
    C, t, e1, e2 = (np.zeros((3, n)) for _ in range(4))
    for i, sg in enumerate(g["segs"]):
        m = idx == i
        if not m.any():
            continue
        C[:, m], t[:, m], e1[:, m], e2[:, m] = frame_seg(sg, s[m]-sg["s0"])
    return C, t, e1, e2


# ---------------------------------------------------------------- map and metric

def metric(s, X1, X2, ax=None):
    """Section 2.2 map at (s, X): x, J = dx/dX, x_s, h, D, g3, G, beta = |B|/B_L. Arrays broadcast; flat out."""
    s, X1, X2 = (np.ravel(v) for v in np.broadcast_arrays(np.asarray(s, float), np.asarray(X1, float),
                                                           np.asarray(X2, float)))
    a = axis(s) if ax is None else ax
    b = a["b"]
    rb = np.sqrt(b)
    U = np.stack([X1, X2])/rb
    k = np.stack([a["k1"], a["k2"]])
    kp = np.stack([a["k1p"], a["k2p"]])
    w = (k*U).sum(0)
    u2 = (U*U).sum(0)
    c = 3*(k*k).sum(0)/64+a["b2"]/(16*b)
    cs = 6*(k*kp).sum(0)/64+(a["b3"]/b-a["b2"]*a["b1"]/b**2)/16
    f = 1-w/4+c*u2
    x = U*f-k*u2/8
    M = np.empty((2, 2, len(s)))
    for i in range(2):
        for j in range(2):
            M[i, j] = (i == j)*f+U[i]*(-k[j]/4+2*c*U[j])-k[i]*U[j]/4
    Us = -(a["b1"]/(2*b))*U
    xs = np.einsum("ijn,jn->in", M, Us)-U*(U*kp).sum(0)/4-kp*u2/8+u2*U*cs
    J = M/rb
    D = J[0, 0]*J[1, 1]-J[0, 1]*J[1, 0]
    h = 1-(k*x).sum(0)
    G = np.sqrt(h*h+(xs*xs).sum(0))
    g3 = h*D
    return dict(x=x, J=J, xs=xs, h=h, D=D, g3=g3, G=G, beta=G/g3, U=U, ax=a)


def position(s, X1, X2):
    """Cartesian r(s, X) and the coordinate basis r_s, r_X1, r_X2 (each (3, n))."""
    m = metric(s, X1, X2)
    C, t, e1, e2 = frame(np.ravel(np.broadcast_arrays(s, X1, X2)[0]))
    r = C+e1*m["x"][0]+e2*m["x"][1]
    rs = t*m["h"]+e1*m["xs"][0]+e2*m["xs"][1]
    r1 = e1*m["J"][0, 0]+e2*m["J"][1, 0]
    r2 = e1*m["J"][0, 1]+e2*m["J"][1, 1]
    return r, rs, r1, r2, m


def b_field(s, X1, X2):
    r, rs, r1, r2, m = position(s, X1, X2)
    return BL*rs/m["g3"], r


def invert(P, s0, X0, iters=30):
    """Newton inverse of r(s, X) = P from a nearby guess (one point per column)."""
    s, X = np.array(s0, float), np.array(X0, float)
    for _ in range(iters):
        r, rs, r1, r2, _ = position(s, X[0], X[1])
        F = r-P
        Jm = np.stack([rs, r1, r2], axis=1).transpose(2, 0, 1)
        d = np.linalg.solve(Jm, -F.T[:, :, None])[:, :, 0].T
        s, X = s+d[0], X+d[1:]
        if np.max(np.abs(d)) < 1e-13:
            break
    return s, X


# ---------------------------------------------------------------- quadrature on the axis

@lru_cache(maxsize=None)
def axis_nodes(panel=.25, n=16):
    """Gauss-Legendre nodes on panels that break at every segment start and every kernel support edge."""
    g = geometry()
    br = set()
    for sg in g["segs"]:
        br.add(sg["s0"])
        for a, b, _ in sg.get("blocks", ()):
            for e in (a-SIG, a+SIG, b-SIG, b+SIG):
                br.add(sg["s0"]+e)
    br.add(g["total"])
    br = np.array(sorted(br))
    x, w = np.polynomial.legendre.leggauss(n)
    S, W = [], []
    for a, b in zip(br[:-1], br[1:]):
        m = max(1, int(math.ceil((b-a)/panel)))
        e = np.linspace(a, b, m+1)
        mid, half = (e[1:]+e[:-1])/2, (e[1:]-e[:-1])/2
        S.append((mid[:, None]+half[:, None]*x[None, :]).ravel())
        W.append((half[:, None]*w[None, :]).ravel())
    return np.concatenate(S), np.concatenate(W)


def connector_mask(s, side):
    names = {"R": ("ramp_R1", "S_R1", "arc_R", "S_R2", "ramp_R2"), "L": ("ramp_L1", "S_L1", "arc_L", "S_L2", "ramp_L2")}
    g = geometry()
    _, idx = locate(s)
    ok = [i for i, sg in enumerate(g["segs"]) if sg["name"] in names[side]]
    return np.isin(idx, ok)


# ---------------------------------------------------------------- checks: geometry

def check_geometry():
    g = geometry()
    out = dict(ell_m=g["ell"], S_half_angle_rad=g["ell"]/D_ARC, alpha_rad=g["alpha"], arc_angle_rad=g["arc_angle"],
               S_horizontal_run_m=g["P"], S_drop_m=g["drop"], S_length_m=g["S_len"], arc_length_m=g["arc_support"],
               total_length_m=g["total"], segments=[dict(name=sg["name"], kind=sg["kind"], s0=sg["s0"], length=sg["L"])
                                                    for sg in g["segs"]])
    C0 = frame(np.array([0.]))[0]
    out["closure_position_m"] = float(np.linalg.norm(g["r_end"]-C0[:, 0]))
    out["closure_vector_m"] = (g["r_end"]-C0[:, 0]).tolist()
    # Every join, cyclic: the end of segment i by its own formulas against the start of segment i+1.
    jt, jf, jp = 0., 0., 0.
    segs = g["segs"]
    for i, sg in enumerate(segs):
        nx = segs[(i+1) % len(segs)]
        Ce, te, ae, be = (v[:, 0] for v in frame_seg(sg, [sg["L"]]))
        Cn, tn, an, bn = (v[:, 0] for v in frame_seg(nx, [0.]))
        jt = max(jt, float(np.linalg.norm(te-tn)))
        jf = max(jf, float(np.linalg.norm(ae-an)), float(np.linalg.norm(be-bn)))
        if i < len(segs)-1:
            jp = max(jp, float(np.linalg.norm(Ce-Cn)))
    out["closure_tangent_rad"] = jt
    out["closure_frame_rad"] = jf
    out["join_position_m"] = jp
    # Arc symmetry: zero net x displacement.
    out["arc_dx_m"] = arc_dxy(g["alpha"])[0]
    # Sharp reference.
    qs = math.acos(1-DROP/(2*D_ARC))
    P0 = 2*D_ARC*math.sin(qs)
    a0_ = math.atan(2*D_ARC/(L_STRAIGHT+2*P0))
    out["sharp"] = dict(S_half_angle_rad=qs, horizontal_run_m=P0, alpha_rad=a0_,
                        C1=2*(math.pi+2*a0_)/D_ARC, C2=4*2*qs/D_ARC)
    # Curvature radius, Bishop relations, separation.
    s = np.arange(0, g["total"], .002)
    ax = axis(s)
    kap = np.hypot(ax["k1"], ax["k2"])
    out["min_curvature_radius_m"] = float(1/kap.max())
    C, t, e1, e2 = frame(s)
    orth = max(float(np.max(np.abs((t*e1).sum(0)))), float(np.max(np.abs((t*e2).sum(0)))),
               float(np.max(np.abs((e1*e2).sum(0)))), float(np.max(np.abs(np.cross(e1.T, e2.T).T-t))))
    out["frame_orthonormal_worst"] = orth
    hs = 1e-4
    sm = np.arange(.37, g["total"], .37)
    Cp, tp_, e1p, e2p = frame(sm+hs)
    Cm, tm_, e1m, e2m = frame(sm-hs)
    C0_, t0_, e10, e20 = frame(sm)
    a_ = axis(sm)
    out["bishop_residual"] = float(max(
        np.max(np.abs((tp_-tm_)/(2*hs)-(a_["k1"]*e10+a_["k2"]*e20))),
        np.max(np.abs((e1p-e1m)/(2*hs)+a_["k1"]*t0_)), np.max(np.abs((e2p-e2m)/(2*hs)+a_["k2"]*t0_)),
        np.max(np.abs((Cp-Cm)/(2*hs)-t0_))))
    sc = np.arange(0, g["total"], .25)
    Cs = frame(sc)[0]
    d2 = np.sqrt(((Cs[:, :, None]-Cs[:, None, :])**2).sum(0))
    ds = np.abs(sc[:, None]-sc[None, :])
    ds = np.minimum(ds, g["total"]-ds)
    nonlocal_ = ds > 2*D_ARC
    i, j = np.unravel_index(np.argmin(np.where(nonlocal_, d2, np.inf)), d2.shape)
    _, idx = locate(np.array([sc[i], sc[j]]))
    out["min_nonlocal_separation_m"] = float(d2[i, j])
    out["min_separation_at"] = [g["segs"][idx[0]]["name"], float(sc[i]), g["segs"][idx[1]]["name"], float(sc[j])]
    out["nonlocal_definition"] = "axis points more than 2 d = 20 m apart along the circuit"
    out["builds_clearance_m"] = float(d2[i, j]-2*(WALL+1.))
    out["checks"] = {"closure_below_1e-6_m": out["closure_position_m"] < 1e-6,
                     "tangent_frame_below_1e-8_rad": out["closure_tangent_rad"] < 1e-8 and out["closure_frame_rad"] < 1e-8,
                     "separation_above_4_m": out["min_nonlocal_separation_m"] > 4,
                     "curvature_radius_at_least_10_m": out["min_curvature_radius_m"] >= D_ARC*(1-1e-9),
                     "bishop_below_1e-6": out["bishop_residual"] < 1e-6}
    return out


def check_map(a_plasma):
    g = geometry()
    out = {}
    # Positive g3, h, D out to the physical wall (|U| up to 1.05 m) everywhere.
    s = np.arange(0, g["total"], .05)
    worst = dict(g3b=np.inf, h=np.inf, D=np.inf)
    for ur in (.25, .5, .75, 1., 1.05):
        for th in np.linspace(0, 2*math.pi, 32, endpoint=False):
            ax = axis(s)
            rb = np.sqrt(ax["b"])
            m = metric(s, ur*math.cos(th)*rb, ur*math.sin(th)*rb, ax)
            worst["g3b"] = min(worst["g3b"], float((m["g3"]*ax["b"]).min()))
            worst["h"] = min(worst["h"], float(m["h"].min()))
            worst["D"] = min(worst["D"], float((m["D"]*ax["b"]).min()))
    out["min_over_wall"] = worst
    # Physical radius of |U| = 1 m (the wall image) and of the plasma edge X = a.
    # Interpolation: cubic Hermite tables at 0.01 m against direct evaluation.
    tab_s = np.arange(0, g["total"]+.005, .01)
    tab = axis(tab_s)
    q = np.sort(np.random.default_rng(292).uniform(0, tab_s[-1], 20000))
    direct = axis(q)
    i = np.clip(np.searchsorted(tab_s, q)-1, 0, len(tab_s)-2)
    hh = tab_s[i+1]-tab_s[i]
    tt = (q-tab_s[i])/hh
    h00, h10, h01, h11 = 2*tt**3-3*tt**2+1, tt**3-2*tt**2+tt, -2*tt**3+3*tt**2, tt**3-tt**2
    err = {}
    for f, df in (("b", "b1"), ("b1", "b2"), ("b2", "b3"), ("b3", "b4"), ("k1", "k1p"), ("k2", "k2p"),
                  ("k1p", "k1pp"), ("k2p", "k2pp")):
        v = h00*tab[f][i]+h10*hh*tab[df][i]+h01*tab[f][i+1]+h11*hh*tab[df][i+1]
        err[f] = float(np.max(np.abs(v-direct[f])))
    out["hermite_0.01m_max_error"] = err
    end = axis(np.array([0., g["total"]-1e-12]))
    out["periodic_join_max"] = float(max(abs(end[k][0]-end[k][1]) for k in AXIS_KEYS))
    # Volume: exact g3 over the disk |X| <= a against pi a^2 int ds/b.
    sn, sw = axis_nodes(.5, 12)
    ax = axis(sn)
    inv_b = float((sw/ax["b"]).sum())
    xr, wr = np.polynomial.legendre.leggauss(16)
    rr = a_plasma*(xr+1)/2
    wrr = a_plasma*wr/2*rr
    th = np.linspace(0, 2*math.pi, 48, endpoint=False)
    V = 0.
    for r_, w_ in zip(rr, wrr):
        for t_ in th:
            m = metric(sn, r_*math.cos(t_), r_*math.sin(t_), ax)
            V += w_*(2*math.pi/len(th))*float((sw*m["g3"]).sum())
    out["int_ds_over_b_m"] = inv_b
    out["volume_exact_m3"] = V
    out["volume_leading_m3"] = math.pi*a_plasma**2*inv_b
    out["volume_rel_diff"] = V/out["volume_leading_m3"]-1
    # Divergence by Cartesian finite differences through the inverse map.
    pts = [("arc_R mid, outside", "arc_R", .5, (-.3, 0.)), ("arc_R mid, inside", "arc_R", .5, (.3, .1)),
           ("S_R1 first block", "S_R1", .3, (.1, .25)), ("ramp_R1 mid", "ramp_R1", .5, (.2, -.2)),
           ("S_R1/arc_R join", "arc_R", .0, (-.2, .2)), ("leg_lo", "leg_lo", .5, (.3, .3))]
    div = {}
    for label, name, frac, X0 in pts:
        sg = [q_ for q_ in g["segs"] if q_["name"] == name][0]
        s0 = sg["s0"]+frac*sg["L"]+(.01 if frac == 0 else 0.)
        Bc, P0 = b_field(np.array([s0]), X0[0], X0[1])
        rows = []
        for dl in (.04, .02, .01, .005):
            acc = 0.
            for k in range(3):
                e = np.zeros(3)
                e[k] = dl
                vals = []
                for sgn in (1, -1):
                    P = P0[:, 0]+sgn*e
                    ss, XX = invert(P[:, None], np.array([s0]), np.array([[X0[0]], [X0[1]]]))
                    Bv, _ = b_field(ss, XX[0], XX[1])
                    vals.append(Bv[k, 0])
                acc += (vals[0]-vals[1])/(2*dl)
            rows.append(dict(step_m=dl, div_T_per_m=acc))
        div[label] = dict(B_T=float(np.linalg.norm(Bc[:, 0])), rows=rows)
    out["divergence_fd"] = div
    out["divergence_note"] = "B = B_L grad X1 x grad X2 = B_L r_s/g3: B.grad X_i = 0 and div B = 0 identically"
    return out


def curl(s, X1, X2, hX=2e-4, hs=2e-4):
    """Current density |curl B|/mu0 (A/m^2) from covariant components by 4th-order differences in (s, X)."""
    def cov(s_, a_, b_):
        m = metric(s_, a_, b_)
        Bs = BL*m["G"]**2/m["g3"]
        B1 = BL*(m["xs"]*m["J"][:, 0]).sum(0)/m["g3"]
        B2 = BL*(m["xs"]*m["J"][:, 1]).sum(0)/m["g3"]
        return Bs, B1, B2

    def d(fn, axis_, h):
        sh = [np.zeros_like(s), np.zeros_like(X1), np.zeros_like(X2)]
        res = 0
        for c_, k in ((8, 1), (-8, -1), (-1, 2), (1, -2)):
            sh2 = [s.copy(), X1.copy(), X2.copy()]
            sh2[axis_] = sh2[axis_]+k*h
            res = res+c_*np.stack(fn(*sh2))
        return res/(12*h)
    ds_, d1, d2 = d(cov, 0, hs), d(cov, 1, hX), d(cov, 2, hX)
    m = metric(s, X1, X2)
    g3 = m["g3"]
    Js = (d1[2]-d2[1])/g3
    J1 = (d2[0]-ds_[2])/g3
    J2 = (ds_[1]-d1[0])/g3
    rs = np.stack([m["h"], m["xs"][0], m["xs"][1]])
    r1 = np.stack([0*g3, m["J"][0, 0], m["J"][1, 0]])
    r2 = np.stack([0*g3, m["J"][0, 1], m["J"][1, 1]])
    vec = rs*Js+r1*J1+r2*J2
    return np.sqrt((vec*vec).sum(0))/MU0


def check_curl(a_plasma):
    g = geometry()
    out = {}
    probe = {}
    for name, frac in (("arc_R", .5), ("S_R1", .3), ("ramp_R1", .5), ("arc_R", .03), ("S_R1", .5)):
        sg = [q for q in g["segs"] if q["name"] == name][0]
        s0 = sg["s0"]+frac*sg["L"]
        rows = []
        for r in (.02, .04, .08, .16):
            th = np.linspace(0, 2*math.pi, 16, endpoint=False)
            j = curl(np.full(16, s0), r*np.cos(th), r*np.sin(th))
            rows.append(float(j.max()))
        slope = float(np.polyfit(np.log([.02, .04, .08, .16]), np.log(np.maximum(rows, 1e-300)), 1)[0])
        probe[f"{name}@{frac:g}"] = dict(radii_m=[.02, .04, .08, .16], max_current_A_m2=rows, loglog_slope=slope)
    out["near_axis_order"] = probe
    s = np.arange(0, g["total"], .1)
    for lab, r in (("half_radius", a_plasma/2), ("edge", a_plasma)):
        best, where = 0., None
        for th in np.linspace(0, 2*math.pi, 16, endpoint=False):
            j = curl(s, np.full(len(s), r*math.cos(th)), np.full(len(s), r*math.sin(th)))
            k = int(np.argmax(j))
            if j[k] > best:
                best, where = float(j[k]), (float(s[k]), float(th))
        _, idx = locate(np.array([where[0]]))
        out[f"max_model_current_{lab}_A_m2"] = best
        out[f"at_{lab}"] = dict(s=where[0], angle=where[1], segment=g["segs"][idx[0]]["name"])
    return out


# ---------------------------------------------------------------- section 5.2

def section52(a_plasma):
    g = geometry()
    sn, sw = axis_nodes()
    ax = axis(sn)
    b = ax["b"]
    k = np.stack([ax["k1"], ax["k2"]])
    out = {}
    regions = {"R": connector_mask(sn, "R"), "L": connector_mask(sn, "L"), "circuit": np.ones(len(sn), bool)}

    def Vp(X1, X2, sel):
        m = metric(sn[sel], X1, X2, {kk: v[sel] for kk, v in ax.items()})
        return float((sw[sel]*m["g3"]).sum())
    for name, sel in regions.items():
        w = sw*sel
        vec = (k*w/b**1.5).sum(1)
        C = np.array([[(w*(1.5*k[i]*k[j]+.25*(k*k).sum(0)*(i == j))/b**2).sum() for j in range(2)] for i in range(2)])
        ramp = float((w*ax["b2"]/(4*b**3)).sum())
        ramp_parts = float((w*.75*ax["b1"]**2/b**4).sum())
        Cq = C+ramp*np.eye(2)
        num = {}
        dl = .02
        v0 = Vp(0., 0., sel)
        grad = [(Vp(dl, 0., sel)-Vp(-dl, 0., sel))/(2*dl), (Vp(0., dl, sel)-Vp(0., -dl, sel))/(2*dl)]
        q11 = (Vp(dl, 0., sel)+Vp(-dl, 0., sel)-2*v0)/(2*dl*dl)
        q22 = (Vp(0., dl, sel)+Vp(0., -dl, sel)-2*v0)/(2*dl*dl)
        q12 = (Vp(dl, dl, sel)-Vp(dl, -dl, sel)-Vp(-dl, dl, sel)+Vp(-dl, -dl, sel))/(4*dl*dl)
        num = dict(V0_m=v0, gradient=grad, c11=q11, c22=q22, c12_coefficient_of_X1X2=q12, step_m=dl)
        C1 = float((w*k[0]**2).sum())
        C2 = float((w*k[1]**2).sum())
        out[name] = dict(int_kappa_over_b32=vec.tolist(), partial_gradient_analytic=(-2*vec).tolist(),
                         partial_gradient_magnitude=float(2*np.linalg.norm(vec)), C1=C1, C2=C2,
                         quadratic_analytic=dict(c11=float(Cq[0, 0]), c22=float(Cq[1, 1]), c12=float(2*Cq[0, 1]),
                                                 ramp_term=ramp, ramp_term_by_parts=ramp_parts,
                                                 difference_c11_minus_c22=float(Cq[0, 0]-Cq[1, 1])),
                         numerical=num)
    # Currents implied by the partial gradient, for p = p_pk (1 - r^4/a^4).
    res = {}
    for lab, aa in (("a_computed", a_plasma), ("a_note", .505)):
        rows = {}
        for where, r in (("half_radius", aa/2), ("edge", aa)):
            dp = 4*P_PK*r**3/aa**4
            G = out["R"]["partial_gradient_magnitude"]
            dj = G*dp/BL
            dc = abs(out["circuit"]["quadratic_analytic"]["difference_c11_minus_c22"])
            rows[where] = dict(r_m=r, dp_dr_Pa_m=dp, delta_j_parallel_MA_m2=dj/1e6,
                               shared_halves_MA_m2=dj/2e6, field_scale_T=MU0*r*dj/2,
                               field_scale_over_BL=MU0*r*dj/2/BL,
                               solvability_residual_per_circuit_MA_m2=dp*r*dc/BL/1e6)
        res[lab] = dict(a_m=aa, **rows)
    out["currents"] = res
    out["pressure_profile"] = "p = p_pk (1 - |X|^4/a^4), p_pk = 2.633 MPa sqrt(159.25/200) = %.6g Pa" % P_PK
    return out


# ---------------------------------------------------------------- bounce action

def species_rho():
    out = {}
    for name, (m, z, e) in SPECIES.items():
        v = math.sqrt(2*e*1e3*QE/(m*AMU))
        out[name] = m*AMU*v/(z*QE*BL)
    return out


def line_label(s_lo, s_hi):
    """Region tag of a well [s_lo, s_hi] (s_hi may exceed the total for a wrapped well)."""
    g = geometry()
    tot = g["total"]
    legs, conns = [], []
    for side, names in (("R", ("ramp_R1", "S_R1", "arc_R", "S_R2", "ramp_R2")),
                        ("L", ("ramp_L1", "S_L1", "arc_L", "S_L2", "ramp_L2"))):
        segs = [q for q in g["segs"] if q["name"] in names]
        a, b = segs[0]["s0"], segs[-1]["s0"]+segs[-1]["L"]
        if any(s_lo <= a+k*tot and b+k*tot <= s_hi for k in (0, 1)):
            conns.append(side)
    for name, a, b in (("hi", g["segs"][-1]["s0"]-tot, g["segs"][0]["L"]), ("lo", g["segs"][6]["s0"], g["segs"][6]["s0"]+LEG)):
        mid = (a+b)/2
        if any(s_lo <= mid+k*tot <= s_hi for k in (0, 1, -1)):
            legs.append(name)
    if legs or conns:
        return "legs[" + ",".join(legs) + "]" + ("+conn[" + ",".join(conns) + "]" if conns else "")
    mid = (s_lo+s_hi)/2
    _, idx = locate(np.array([mid]))
    sg = g["segs"][idx[0]]
    blk = ""
    if sg["kind"] in ("S", "arc"):
        sr = np.mod(mid, tot)-sg["s0"]
        blk = "/b%d" % (0 if sg["kind"] == "arc" or sr < SIG+g["ell"] else 1)
    return f"pocket:{sg['name']}{blk}" if sg["kind"] in ("S", "arc") else f"local:{sg['name']}"


@lru_cache(maxsize=None)
def u_nodes(panels):
    """Composite 24-point Gauss-Legendre nodes and weights on u in [0, pi/2] (s = s- + (s+ - s-) sin^2 u)."""
    e = np.linspace(0, math.pi/2, panels+1)
    mid, half = (e[1:]+e[:-1])/2, (e[1:]-e[:-1])/2
    return (mid[:, None]+half[:, None]*GLX[None, :]).ravel(), (half[:, None]*GLW[None, :]).ravel()


COMMON_LAMBDA = np.unique(np.r_[np.linspace(0., .24, 25), np.linspace(.243, .257, 57), np.linspace(.26, .995, 30)])
GRAD_STEP = 1e-5


def line_profile(X1, X2, grid=.01):
    """|B|/B_L on a uniform s grid along one line and its extrema (plateaus flagged at their first point)."""
    tot = geometry()["total"]
    s = np.arange(0, tot, grid)
    beta = metric(s, X1, X2)["beta"]
    db = np.diff(np.r_[beta, beta[0]])
    sg = np.sign(np.where(np.abs(db) > 1e-13*beta, db, 0.))
    nz = np.nonzero(sg)[0]
    ext = []
    for a_, b_ in zip(nz, np.r_[nz[1:], nz[0]+len(s)]):
        if sg[a_] != sg[b_ % len(s)]:
            j = (a_+1) % len(s)
            ext.append(dict(s=float(s[j]), beta=float(beta[j]), kind="max" if sg[a_] > 0 else "min"))
    return dict(s=s, beta=beta, grid=grid, extrema=ext, beta_min=float(beta.min()), beta_max=float(beta.max()))


def line_wells(X1, X2, lams, prof):
    """Per lambda, the wells of one line: turning points by bisection, one-way action L = int sqrt(1 - lam beta) G ds
    and Tb = int G/sqrt(1 - lam beta) ds (metres), and s_min, the grid point of lowest |B| inside the well."""
    tot = geometry()["total"]
    s, beta, grid = prof["s"], prof["beta"], prof["grid"]
    n = len(s)
    masks = lams[:, None]*beta[None, :] < 1
    br = []
    for li, mk in enumerate(masks):
        if mk.all() or not mk.any():
            continue
        for j in np.nonzero(mk != np.roll(mk, -1))[0]:
            br.append((li, int(j), bool(mk[j])))
    roots = {}
    if br:
        li = np.array([b[0] for b in br])
        lo = s[np.array([b[1] for b in br])].astype(float)
        hi = lo+grid
        lam = lams[li]
        flo = lam*metric(lo, X1, X2)["beta"]-1
        for _ in range(60):
            mid = (lo+hi)/2
            fm = lam*metric(mid, X1, X2)["beta"]-1
            left = np.sign(fm) == np.sign(flo)
            lo, flo = np.where(left, mid, lo), np.where(left, fm, flo)
            hi = np.where(left, hi, mid)
        for k_, (l_, j, inside) in enumerate(br):
            roots.setdefault(l_, []).append(((lo[k_]+hi[k_])/2, inside, j))
    sn, sw = axis_nodes()
    mp = None
    out = []
    for li, lam in enumerate(lams):
        wells = []
        if masks[li].all():
            if mp is None:
                mp = metric(sn, X1, X2)
            wells.append(dict(passing=True, st=0., en=tot, s_min=None,
                              L=float((sw*np.sqrt(1-lam*mp["beta"])*mp["G"]).sum()),
                              Tb=float((sw*mp["G"]/np.sqrt(1-lam*mp["beta"])).sum())))
        elif li in roots:
            rr = sorted(roots[li], key=lambda q: q[2])
            ends = [(q[0], q[2]) for q in rr if q[1]]
            for st, js in ((q[0], q[2]) for q in rr if not q[1]):
                cand = [e for e in ends if e[0] > st]
                en, je = cand[0] if cand else (ends[0][0]+tot, ends[0][1]+n)
                idx = np.arange(js+1, je+1) % n
                smin = float(s[idx[np.argmin(beta[idx])]])
                u, wu = u_nodes(int(min(400, max(4, math.ceil((en-st)/1.2)))))
                ssn = st+(en-st)*np.sin(u)**2
                jac = (en-st)*np.sin(2*u)*wu
                mw = metric(ssn, X1, X2)
                arg = np.maximum(1-lam*mw["beta"], 0.)
                wells.append(dict(passing=False, st=float(st), en=float(en), s_min=smin,
                                  L=float((jac*np.sqrt(arg)*mw["G"]).sum()),
                                  Tb=float((jac*mw["G"]/np.sqrt(np.maximum(arg, 1e-300))).sum())))
        out.append(wells)
    return out


def same_well(w, cands):
    """The candidate well that is the same well as w: passing to passing, else the one containing w's s_min."""
    tot = geometry()["total"]
    for c in cands:
        if w["passing"] or c["passing"]:
            if w["passing"] and c["passing"]:
                return c
            continue
        if (w["s_min"]-c["st"]) % tot <= (c["en"]-c["st"]):
            return c
    return None


def action_line(X1, X2, lams_common, adaptive=True, grad=True):
    """Wells, actions and bounce lengths on one line, with the gradient of L in X taken within the same well
    (central differences of step GRAD_STEP along the local radial and angular directions)."""
    prof = line_profile(X1, X2)
    lams = list(lams_common)
    if adaptive:
        for e in prof["extrema"]:
            for j in (2, 3, 4, 5):
                for sgn in (-1, 1):
                    lams.append((1+sgn*10.**-j)/e["beta"])
    lams = np.array(sorted(set(l_ for l_ in lams if 0 <= l_ < 1/prof["beta_min"])))
    base = line_wells(X1, X2, lams, prof)
    shifted = None
    if grad:
        r = math.hypot(X1, X2)
        er, et = np.array([X1, X2])/r, np.array([-X2, X1])/r
        shifted = []
        for d in (er, -er, et, -et):
            Y1, Y2 = X1+GRAD_STEP*d[0], X2+GRAD_STEP*d[1]
            shifted.append(line_wells(Y1, Y2, lams, line_profile(Y1, Y2)))
    rows = []
    for li, lam in enumerate(lams):
        wells = []
        for w in base[li]:
            row = dict(label="passing" if w["passing"] else line_label(w["st"], w["en"]), s_lo=w["st"], s_hi=w["en"],
                       s_min=w["s_min"], L=w["L"], Tb=w["Tb"], g_r=None, g_t=None)
            if shifted is not None:
                m = [same_well(w, sh[li]) for sh in shifted]
                if all(q is not None for q in m):
                    row["g_r"] = (m[0]["L"]-m[1]["L"])/(2*GRAD_STEP)
                    row["g_t"] = (m[2]["L"]-m[3]["L"])/(2*GRAD_STEP)
            wells.append(row)
        rows.append(dict(lam=float(lam), wells=wells))
    return dict(extrema=prof["extrema"], beta_min=prof["beta_min"], beta_max=prof["beta_max"], rows=rows)


def species_speed():
    return {name: math.sqrt(2*e*1e3*QE/(m*AMU)) for name, (m, z, e) in SPECIES.items()}


def action_radius(a_plasma, fr, report=None):
    """The 16 lines at one radius."""
    r = fr*a_plasma
    out = []
    for k in range(ANGLES):
        th = 2*math.pi*k/ANGLES
        if report:
            report(f"action r={fr:g}a angle {k}")
        out.append(action_line(r*math.cos(th), r*math.sin(th), COMMON_LAMBDA))
    return out


def action_map(a_plasma, report=None, per_radius=None):
    """Radii 0.25, 0.5, 0.8, 0.95 a, 16 angles. per_radius: optional {fr: list of 16 lines} already computed.

    Per transit (one way between turning points, or one circuit for passing), the bounce-averaged displacement in X is
    rho_L J2 grad L up to the orientation convention: radial part rho_L g_t with g_t = (1/r) dL/dtheta, angular part
    rho_L g_r. Radial drift speed v_r = v rho_L |g_t| / Tb (X metres per second; physical metres in a bend are X/2),
    crossing time of the plasma radius a / v_r. A passing orbit follows a contour of L, so its radial width is about
    (max - min of L over the 16 angles) / mean |g_r|."""
    common = COMMON_LAMBDA
    rho, vel = species_rho(), species_speed()
    lines = {}
    for fr in RADII:
        got = (per_radius or {}).get(fr) or action_radius(a_plasma, fr, report)
        for k in range(ANGLES):
            lines[(fr, k)] = got[k]
    summary, grid_map = {}, {}
    for fr in RADII:
        r = fr*a_plasma
        labs = {}
        best = {}
        for k in range(ANGLES):
            for row in lines[(fr, k)]["rows"]:
                lam = row["lam"]
                on_grid = bool(np.min(np.abs(common-lam)) < 1e-15)
                for w in row["wells"]:
                    lab = w["label"]
                    b = best.setdefault(lab, dict(max_abs_g_t=0., at=None, max_v_r={sp: 0. for sp in rho},
                                                  v_r_at=None, wells_seen=0, wells_without_gradient=0))
                    b["wells_seen"] += 1
                    if w["g_t"] is None:
                        b["wells_without_gradient"] += 1
                    else:
                        if abs(w["g_t"]) > b["max_abs_g_t"]:
                            b.update(max_abs_g_t=abs(w["g_t"]), at=dict(lam=lam, angle=k, L=w["L"], Tb=w["Tb"],
                                                                        g_r=w["g_r"], on_common_grid=on_grid))
                        vr = {sp: vel[sp]*rho[sp]*abs(w["g_t"])/w["Tb"] for sp in rho}
                        if vr["D"] > b["max_v_r"]["D"]:
                            b.update(max_v_r=vr, v_r_at=dict(lam=lam, angle=k, L=w["L"], Tb=w["Tb"], g_t=w["g_t"],
                                                             on_common_grid=on_grid))
                    if on_grid:
                        d = labs.setdefault(lab, {}).setdefault(round(lam, 12), [None]*ANGLES)
                        if d[k] is None:
                            d[k] = (w["L"], w["g_r"], w["g_t"])
        summ = {}
        for lab, d in labs.items():
            b = best[lab]
            row = dict(lambda_points=len(d), full_angle_lambda_points=0, max_angles_present=0,
                       max_abs_spread_m=0., max_rel_spread=0., lam_at_max_spread=None,
                       orbit_width_m=0., lam_at_orbit_width=None, fourier_vs_fd_g_t_max=0.,
                       max_abs_g_t=b["max_abs_g_t"], g_t_at=b["at"],
                       per_transit_radial_step_m={sp: rho[sp]*b["max_abs_g_t"] for sp in rho},
                       max_radial_drift_speed_X_m_s=b["max_v_r"], v_r_at=b["v_r_at"],
                       min_radius_crossing_time_s={sp: (a_plasma/v if v > 0 else None) for sp, v in b["max_v_r"].items()},
                       wells_seen=b["wells_seen"], wells_without_gradient=b["wells_without_gradient"])
            for lam, vals in d.items():
                present = [v for v in vals if v is not None]
                row["max_angles_present"] = max(row["max_angles_present"], len(present))
                if len(present) < ANGLES:
                    continue
                row["full_angle_lambda_points"] += 1
                Lv = np.array([v[0] for v in vals])
                spread = float(Lv.max()-Lv.min())
                if spread > row["max_abs_spread_m"]:
                    row.update(max_abs_spread_m=spread, lam_at_max_spread=lam)
                row["max_rel_spread"] = max(row["max_rel_spread"], spread/abs(float(Lv.mean())) if Lv.mean() else 0.)
                gr = [v[1] for v in vals]
                gt = [v[2] for v in vals]
                if all(g is not None for g in gr):
                    mg = float(np.mean(np.abs(gr)))
                    if mg > 0 and spread/mg > row["orbit_width_m"]:
                        row.update(orbit_width_m=spread/mg, lam_at_orbit_width=lam)
                if all(g is not None for g in gt):
                    f = np.fft.rfft(Lv)
                    f[-1] = 0.
                    dv = np.fft.irfft(1j*np.arange(len(f))*f, n=ANGLES)/r
                    row["fourier_vs_fd_g_t_max"] = max(row["fourier_vs_fd_g_t_max"],
                                                       float(np.max(np.abs(dv-np.array(gt)))))
            summ[lab] = row
        ext_n = [len(lines[(fr, k)]["extrema"]) for k in range(ANGLES)]
        bmx = [lines[(fr, k)]["beta_max"] for k in range(ANGLES)]
        bmn = [lines[(fr, k)]["beta_min"] for k in range(ANGLES)]
        summ["_lines"] = dict(extrema_per_line=ext_n, beta_max_by_angle=bmx, beta_min_by_angle=bmn)
        summary[f"{fr:g}a"] = summ
        grid_map[f"{fr:g}a"] = {lab: {str(l_): v for l_, v in sorted(d.items())} for lab, d in labs.items()}
    adaptive = {f"{fr:g}a/{k}": v for (fr, k), v in lines.items()}
    return dict(common_lambda=common.tolist(), map_L_gr_gt=grid_map, summary=summary, gyroradius_full_speed_m=rho,
                speed_m_s=vel, grad_step_m=GRAD_STEP), adaptive


def passing_hessian(a_plasma):
    """Passing-orbit quadratic coefficients of L(X) at p = 4 lam against the section 3a formula."""
    sn, sw = axis_nodes()
    ax = axis(sn)
    b = ax["b"]
    C1 = float((sw*ax["k1"]**2).sum())
    C2 = float((sw*ax["k2"]**2).sum())
    rows = {}
    for p in (0., .5, .8, .85, .9):
        lam = p/RM

        def L(X1, X2):
            m = metric(sn, X1, X2, ax)
            return float((sw*np.sqrt(1-lam*m["beta"])*m["G"]).sum())
        L0 = L(0., 0.)
        est = {}
        for r in (.02, .04):
            est[r] = [(L(r, 0.)+L(-r, 0.)-2*L0)/(2*r*r), (L(0., r)+L(0., -r)-2*L0)/(2*r*r),
                      (L(r, r)-L(r, -r)-L(-r, r)+L(-r, -r))/(4*r*r)]
        num = [(4*est[.02][i]-est[.04][i])/3 for i in range(3)]
        H = (1-p/2)/math.sqrt(1-p)
        H2 = -p*p/(4*(1-p)**1.5)
        ramp_mask = (ax["b1"] != 0)
        Aramp = float((sw*ramp_mask*ax["b1"]**2/(16*b**3)*(2-3*lam*b)/(1-lam*b)**1.5).sum())
        an = [Aramp+(H*(C1+C2)/8+(H/4+H2/2)*C)/RM for C in (C1, C2)]
        rows[f"{p:g}"] = dict(lam=lam, numerical_A1=num[0], numerical_A2=num[1], numerical_A12=num[2],
                              analytic_A1=an[0], analytic_A2=an[1], A_ramp=Aramp,
                              sign_A1A2_numerical=int(np.sign(num[0]*num[1])),
                              sign_A1A2_analytic=int(np.sign(an[0]*an[1])))
    return dict(C1=C1, C2=C2, rows=rows)


# ---------------------------------------------------------------- run

def forecast(sec, geo):
    sh = geo["sharp"]
    sharp_diff = 3*(sh["C1"]-sh["C2"])/(2*RM**2)
    gR = sec["R"]["partial_gradient_analytic"]
    gL = sec["L"]["partial_gradient_analytic"]
    cur = sec["currents"]["a_computed"]
    sharp_grad = 2*(math.pi+2*sh["alpha_rad"])/RM**1.5
    smooth_grad = sec["R"]["partial_gradient_magnitude"]
    within = lambda v, c, tol=.10: bool(abs(v/c-1) <= tol)
    return dict(
        tolerance="'about' scored as within 10%",
        quadratic_difference_before_smoothing=dict(forecast=.026, value=sharp_diff, hit=within(sharp_diff, .026)),
        quadratic_difference_smoothed=dict(value=sec["circuit"]["quadratic_analytic"]["difference_c11_minus_c22"]),
        partial_gradient=dict(forecast=.855, value_R=gR, value_L=gL, magnitude=smooth_grad,
                              opposite=bool(np.dot(gR, gL) < 0
                                            and abs(np.linalg.norm(gR)/np.linalg.norm(gL)-1) < 1e-6),
                              hit=within(smooth_grad, .855) and bool(np.dot(gR, gL) < 0)),
        current_half_radius=dict(forecast=.40, value=cur["half_radius"]["delta_j_parallel_MA_m2"],
                                 hit=within(cur["half_radius"]["delta_j_parallel_MA_m2"], .40)),
        current_edge=dict(forecast=3.2, value=cur["edge"]["delta_j_parallel_MA_m2"],
                          hit=within(cur["edge"]["delta_j_parallel_MA_m2"], 3.2)),
        round_profile_fails=dict(value=sec["circuit"]["quadratic_analytic"]["difference_c11_minus_c22"],
                                 numerical=sec["circuit"]["numerical"]["c11"]-sec["circuit"]["numerical"]["c22"],
                                 hit=bool(abs(sec["circuit"]["numerical"]["c11"]-sec["circuit"]["numerical"]["c22"]) > 1e-4)),
        fable_smoothing_changes_gradient_lt_20pct=dict(sharp=sharp_grad, smoothed=smooth_grad,
                                                       change=smooth_grad/sharp_grad-1,
                                                       hit=bool(abs(smooth_grad/sharp_grad-1) < .2)))


def run():
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    if not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("D unavailable")
    steps = ["geometry", "map", "curl", "section52", "hessian", *[f"action_{fr:g}" for fr in RADII], "write"]
    ident = digest(HERE.read_bytes())
    rep = RunReporter(title="t292_geometry", kind="generic", uses_gpu=False,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"t292_geometry:{CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Steps", keys=steps, weights_quality="prior")])
    doc, sec_t, per_radius = {}, {}, {}

    def cached(st):
        p = CACHE/"units"/f"{st}.json"
        if p.exists():
            row = json.loads(p.read_text())
            if row.get("identity") == ident:
                return row
        return None

    def save(st, value, seconds):
        p = CACHE/"units"/f"{st}.json"
        p.parent.mkdir(parents=True, exist_ok=True)
        data = encode(json.loads(json.dumps(dict(identity=ident, seconds=seconds, value=value), default=float)))
        p.write_bytes(data)
        (BACKUP/"units").mkdir(parents=True, exist_ok=True)
        (BACKUP/"units"/p.name).write_bytes(data)
    try:
        t0 = monotonic()
        for st in steps:
            if pause.requested() or rep.control().pause:
                raise InterruptedError
            got = cached(st) if st != "write" else None
            if got is not None:
                value, sec_t[st] = got["value"], got["seconds"]
                rep.unit_done("Steps", st, already=True)
            else:
                rep.unit_started("Steps", st)
                rep.set_activity(st)
                t = monotonic()
                if st == "geometry":
                    sn, sw = axis_nodes()
                    b_ = axis(sn)["b"]
                    inv_b = float((sw/b_).sum())
                    a_ = math.sqrt(VOL/(math.pi*inv_b))
                    value = dict(geometry=check_geometry(),
                                 plasma=dict(volume_m3=VOL, int_ds_over_b_m=inv_b, a_m=a_, a_bend_m=a_/2, p_pk_Pa=P_PK,
                                             curved_volume_fraction=float((sw*(b_ == RM)/RM).sum()/inv_b)))
                elif st == "map":
                    value = check_map(a_plasma)
                elif st == "curl":
                    value = check_curl(a_plasma)
                elif st == "section52":
                    value = section52(a_plasma)
                elif st == "hessian":
                    value = passing_hessian(a_plasma)
                elif st.startswith("action_"):
                    value = action_radius(a_plasma, float(st[7:]), report=rep.set_activity)
                else:
                    value = None
                    act, adaptive = action_map(a_plasma, per_radius=per_radius)
                    doc["action"] = act
                    doc["forecast"] = forecast(doc["section52"], doc["geometry"])
                    g = doc["geometry"]["checks"]
                    mp = doc["map"]
                    ok_g3 = bool(mp["min_over_wall"]["g3b"] > 0)
                    ok_vol = bool(abs(mp["volume_rel_diff"]) < .002)
                    doc["checks"] = {"geometry": g, "g3_positive_through_wall": ok_g3, "volume_within_0.2pct": ok_vol,
                                     "passed": bool(all(g.values()) and ok_g3 and ok_vol)}
                    doc["seconds"] = sec_t
                    doc["sources"] = {p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in (HERE, NOTE)}
                    data = encode(json.loads(json.dumps(doc, default=float)))
                    adata = encode(json.loads(json.dumps(adaptive, default=float)))
                    for path, d in ((OUT, data), (BACKUP/OUT.name, data), (CACHE/"action_adaptive.json", adata),
                                    (BACKUP/"action_adaptive.json", adata)):
                        path.parent.mkdir(parents=True, exist_ok=True)
                        path.write_bytes(d)
                        if digest(path.read_bytes()) != digest(d):
                            raise ValueError(f"readback {path}")
                    print(digest(data), json.dumps(doc["checks"]), flush=True)
                sec_t[st] = monotonic()-t
                if st != "write":
                    save(st, value, sec_t[st])
                print(st, round(sec_t[st], 2), flush=True)
                rep.unit_done("Steps", st)
            if st == "geometry":
                doc.update(value)
                a_plasma = value["plasma"]["a_m"]
            elif st == "map":
                doc["map"] = value
            elif st == "curl":
                doc["curl"] = value
            elif st == "section52":
                doc["section52"] = value
            elif st == "hessian":
                doc["passing_hessian"] = value
            elif st.startswith("action_"):
                per_radius[float(st[7:])] = value
    except InterruptedError:
        rep.close(state="paused", message="resume at the first unfinished step")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message=f"{monotonic()-t0:.0f} s")
    return 0


def main():
    p = argparse.ArgumentParser()
    p.add_argument("mode", choices=("run",))
    p.parse_args()
    return run()


if __name__ == "__main__":
    raise SystemExit(main())
