"""T-312. Locally compensated return: geometry and current check (notes/t310_options.md section 2.1).

Closed axis with two 150 m legs at 3 T (b = B/B_L = 1) joined at each end by three consecutive pi-turns at
b = 4 (12 T), with identical 16 m log-B ramps on both straight sides of each connector.

Bend 1 (s = 0 at its start, incoming frame F = I, tangent +z). Arc i = 0, 1, 2 is a rotation of the Bishop frame
about the body axis n_i = (cos phi_i, sin phi_i, 0), phi_i = 0, 120, 240 degrees, taken in the frame at the start
of the arc: F(s) = F_in,i Rot(n_i, theta(s)), theta' = k(s), so the tangent is r' = F e3 and the Bishop curvature
components are kappa = k(s) (sin phi_i, -cos phi_i). k is the T-292 normalised compact convolution
(g2.kern, half-support 1.5 m) of a 1/12 per metre block of length 12 pi m; each arc has its own support
12 pi + 3 m with zero ends, so the supports do not overlap and each arc turns exactly pi.

Bend 2 by the reflection rule: P2 = D - L e3 with L = 150 + 2 x 16 m, r2(s) = P2 - r1(s), F2,perp = F1,perp H,
t2 = -t1, H the reflection about the 120 degree line; then kappa2 = -H kappa1 and the frame after bend 2 is I.
Straight 2 runs from D down to P2 in the frame that leaves bend 1, straight 1 from P2 - D = -L e3 up to the origin.

The field model is T-292's (section 2.2 map): x = U (1 - w/4 + c|U|^2) - kappa|U|^2/8, U = X/sqrt(b),
g3 = h D, B = B_L r_s/g3 = B_L grad X1 x grad X2. g2.metric is used unchanged with this module's axis functions.
Flux coordinates X are leg-referred (|X| = r in the legs); the plasma is |X| <= a.

Everything here is deterministic FP64 quadrature on the CPU (no random numbers). Importable for the follow-on
tracer: axis(s), frame(s), position(s, X1, X2), metric(s, X1, X2), region(s), kind(s), TOTAL, conn_len(),
response(...).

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

SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
import t292_geometry as g2  # noqa: E402
from c17_batches import ROOT, MIRROR, digest, encode  # noqa: E402

HERE = Path(__file__).resolve()
NOTE = ROOT/"notes/t310_options.md"
OUT = ROOT/"findings/t312_return_geometry.json"
BACKUP = MIRROR/"t312"

B_L = 3.0                       # leg field (T)
RM = 4.0                        # b in the turns (12 T)
K0 = 1/12.                      # block curvature (1/m)
SIG = g2.SIG                    # 1.5 m kernel half-support
L_BLOCK = 12*math.pi            # block length: one pi-turn
LA = L_BLOCK+2*SIG              # support of one arc
LB = 3*LA                       # one bend (three arcs)
RAMP, LEG = 16., 150.
L_STRAIGHT = LEG+2*RAMP
TOTAL = 2*LB+2*L_STRAIGHT
PHI = (0., 2*math.pi/3, 4*math.pi/3)
BLOCK = ((SIG, SIG+L_BLOCK, K0),)
A_PL = 1.644                    # plasma radius in the legs (m), the T-310 ruler at 3 T
P_PK0 = .55e6                   # peak pressure (Pa) at n_pk = n0
N0 = 5e19
WALL_GAP, FILAMENT = .5, 1.     # wall at a/sqrt(b) + 0.5 m; filament allowance 1 m per side
E3 = np.array([0., 0., 1.])
M_LINE = np.array([math.cos(2*math.pi/3), math.sin(2*math.pi/3)])
H = 2*np.outer(M_LINE, M_LINE)-np.eye(2)       # reflection about the 120 degree line
AXIS_KEYS = g2.AXIS_KEYS
MU0, AMU, QE = g2.MU0, g2.AMU, g2.QE
SPECIES = {"D": (2.013553, 30.), "T": (3.015501, 30.)}   # mass (u), energy (keV): T-292/T-293 thermal speeds


# ---------------------------------------------------------------- pieces

def theta(sr, order=-1):
    """Arc angle (order -1), curvature k (0) and its derivatives (1..3) at local arc coordinate sr."""
    return g2.pattern(sr, BLOCK, order)


def rot(n, th):
    """Rotation matrices about the unit axis n by angles th: (len(th), 3, 3)."""
    th = np.atleast_1d(np.asarray(th, float))
    K = np.array([[0., -n[2], n[1]], [n[2], 0., -n[0]], [-n[1], n[0], 0.]])
    return np.eye(3)[None]+np.sin(th)[:, None, None]*K[None]+(1-np.cos(th))[:, None, None]*(K@K)[None]


def ramp_g(sr, rising, ln_r=g2.LN_R):
    """ln b and four s-derivatives on a 16 m ramp: the T-292 8 m ramp (b = 4^F, F' = (8/3) sin^4 pi u) at s/2."""
    f = g2.RAMP/RAMP
    g = g2.ramp_g(np.asarray(sr, float)*f, rising)
    return [gk*f**k*(ln_r/g2.LN_R) for k, gk in enumerate(g)]


RAMP_SHAPES = ("logB", "inv_b")


def ramp_b(sr, rising, ln_r=g2.LN_R, shape="logB"):
    """b and four s-derivatives on a ramp. logB (baseline, T-310): ln b = ln_r F. inv_b: 1/b = 1 + (e^-ln_r - 1) F,
    linear in 1/b up to the same smoothed step F (F' = (8/3) sin^4 pi u), the variational minimiser of
    int b'^2/b^4 ds once F is replaced by u."""
    if shape == "logB":
        return g2.b_from_g(ramp_g(sr, rising, ln_r))
    if shape != "inv_b":
        raise ValueError(shape)
    F = ramp_g(sr, rising, 1.)                       # F and its s-derivatives
    dy = math.exp(-ln_r)-1
    y, y1, y2, y3, y4 = 1+dy*F[0], dy*F[1], dy*F[2], dy*F[3], dy*F[4]
    return [1/y, -y1/y**2, -y2/y**2+2*y1**2/y**3, -y3/y**2+6*y1*y2/y**3-6*y1**3/y**4,
            -y4/y**2+(8*y1*y3+6*y2**2)/y**3-36*y1**2*y2/y**4+24*y1**4/y**5]


@lru_cache(maxsize=None)
def arc_table():
    edges = g2.panel_edges(LA, BLOCK)
    parts = g2.panel_integrals(lambda q: np.stack([np.sin(theta(q)), np.cos(theta(q))]), edges)
    return edges, np.concatenate([np.zeros((2, 1)), np.cumsum(parts, axis=1)], axis=1)


def arc_int(sr):
    """(int sin theta, int cos theta) from the arc start to sr: cumulative panels plus one 24-point rule."""
    sr = np.atleast_1d(np.asarray(sr, float))
    e, cum = arc_table()
    i = np.clip(np.searchsorted(e, sr, side="right")-1, 0, len(e)-2)
    a = e[i]
    half = (sr-a)/2
    pts = (a+half)[:, None]+half[:, None]*g2.GLX[None, :]
    th = theta(pts)
    w = half[:, None]*g2.GLW[None, :]
    return cum[:, i]+np.stack([(np.sin(th)*w).sum(-1), (np.cos(th)*w).sum(-1)])


# ---------------------------------------------------------------- layout

@lru_cache(maxsize=None)
def geometry():
    S_end, C_end = arc_int([LA])[:, 0]
    arcs, F, r = [], np.eye(3), np.zeros(3)
    for ph in PHI:
        n = np.array([math.cos(ph), math.sin(ph), 0.])
        kap = np.array([math.sin(ph), -math.cos(ph)])
        arcs.append(dict(F_in=F.copy(), r_in=r.copy(), n=n, kap=kap))
        r = r+F@np.array([kap[0]*S_end, kap[1]*S_end, C_end])
        F = F@rot(n, math.pi)[0]
    D, F1 = r, F
    P2 = D-L_STRAIGHT*E3
    F2 = np.column_stack([F1[:, :2]@H, -F1[:, 2]])
    segs, s0 = [], 0.

    def add(**kw):
        nonlocal s0
        segs.append(dict(s0=s0, **kw))
        s0 += kw["L"]

    def straight(side, start, Fr):
        t = Fr[:, 2]
        add(name=f"ramp{side}_dn", kind="ramp_dn", L=RAMP, side=int(side), r0=start, F=Fr)
        add(name=f"leg{side}", kind="leg", L=LEG, side=0, r0=start+RAMP*t, F=Fr)
        add(name=f"ramp{side}_up", kind="ramp_up", L=RAMP, side=int(side), r0=start+(RAMP+LEG)*t, F=Fr)
    for i in range(3):
        add(name=f"B1_arc{i}", kind="arc", L=LA, side=1, bend=1, arc=i, **arcs[i])
    straight("2", D, F1)
    for i in range(3):
        add(name=f"B2_arc{i}", kind="arc", L=LA, side=2, bend=2, arc=i, **arcs[i])
    straight("1", P2-D, F2)
    return dict(D=D, F1=F1, F2=F2, P2=P2, segs=segs, total=s0, S_end=float(S_end), C_end=float(C_end))


def frame_seg(sg, sr):
    """C, t, e1, e2 (each (3, n)) from one segment's own formulas at local arclength sr."""
    sr = np.atleast_1d(np.asarray(sr, float))
    if sg["kind"] != "arc":
        F = sg["F"]
        C = sg["r0"][:, None]+F[:, 2][:, None]*sr[None, :]
        one = np.ones_like(sr)
        return C, F[:, 2][:, None]*one, F[:, 0][:, None]*one, F[:, 1][:, None]*one
    Fb = sg["F_in"][None]@rot(sg["n"], theta(sr))                     # bend-1 frame (n, 3, 3)
    S, Cc = arc_int(sr)
    C1 = sg["r_in"][:, None]+sg["F_in"]@np.stack([sg["kap"][0]*S, sg["kap"][1]*S, Cc])
    if sg["bend"] == 1:
        return C1, Fb[:, :, 2].T, Fb[:, :, 0].T, Fb[:, :, 1].T
    g = geometry()
    E = Fb[:, :, :2]@H
    return g["P2"][:, None]-C1, -Fb[:, :, 2].T, E[:, :, 0].T, E[:, :, 1].T


def locate(s):
    g = geometry()
    s = np.mod(np.asarray(s, float), g["total"])
    starts = np.array([sg["s0"] for sg in g["segs"]])
    return s, np.clip(np.searchsorted(starts, s, side="right")-1, 0, len(starts)-1)


def frame(s):
    g = geometry()
    s, idx = locate(np.atleast_1d(s))
    n = len(s)
    C, t, e1, e2 = (np.zeros((3, n)) for _ in range(4))
    for i, sg in enumerate(g["segs"]):
        m = idx == i
        if m.any():
            C[:, m], t[:, m], e1[:, m], e2[:, m] = frame_seg(sg, s[m]-sg["s0"])
    return C, t, e1, e2


def axis(s, ln_r=g2.LN_R, ramp="logB"):
    """b and four derivatives; kappa_1, kappa_2 and three derivatives, in s (m). ln_r sets the turn field
    (ln 4 for 12 T; ln(25/3) only for the radiation control)."""
    g = geometry()
    s, idx = locate(np.atleast_1d(s))
    out = {k: np.zeros_like(s) for k in AXIS_KEYS}
    out["b"][:] = 1.
    for i, sg in enumerate(g["segs"]):
        m = idx == i
        if not m.any():
            continue
        sr = s[m]-sg["s0"]
        if sg["kind"] in ("ramp_up", "ramp_dn"):
            for k, v in zip(("b", "b1", "b2", "b3", "b4"), ramp_b(sr, sg["kind"] == "ramp_up", ln_r, ramp)):
                out[k][m] = v
        elif sg["kind"] == "arc":
            out["b"][m] = math.exp(ln_r)
            kap = sg["kap"] if sg["bend"] == 1 else -H@sg["kap"]
            for suf, order in (("", 0), ("p", 1), ("pp", 2), ("ppp", 3)):
                v = theta(sr, order)
                out[f"k1{suf}"][m] = kap[0]*v
                out[f"k2{suf}"][m] = kap[1]*v
    out["seg"] = idx
    return out


def metric(s, X1, X2, ax=None):
    return g2.metric(s, X1, X2, axis(np.ravel(np.broadcast_arrays(s, X1, X2)[0])) if ax is None else ax)


def position(s, X1, X2):
    """Cartesian r(s, X) and the coordinate basis r_s, r_X1, r_X2 (as g2.position, for this axis)."""
    m = metric(s, X1, X2)
    C, t, e1, e2 = frame(np.ravel(np.broadcast_arrays(s, X1, X2)[0]))
    r = C+e1*m["x"][0]+e2*m["x"][1]
    rs = t*m["h"]+e1*m["xs"][0]+e2*m["xs"][1]
    r1 = e1*m["J"][0, 0]+e2*m["J"][1, 0]
    r2 = e1*m["J"][0, 1]+e2*m["J"][1, 1]
    return r, rs, r1, r2, m


def region(s):
    """0 on the legs, 1 on connector 1 (ramp2_dn is its downstream ramp, ramp1_up its upstream one), 2 on
    connector 2; matches the T-293 table convention (region tag per node)."""
    g = geometry()
    _, idx = locate(np.atleast_1d(s))
    tag = np.array([0 if sg["kind"] == "leg" else (1 if sg["name"] in ("ramp1_up", "B1_arc0", "B1_arc1", "B1_arc2",
                                                                       "ramp2_dn") else 2) for sg in g["segs"]])
    return tag[idx].astype(np.int32)


def kind(s, a=None):
    """2 in the turns, 1 on ramps, 0 on legs (T-293 convention)."""
    g = geometry()
    _, idx = locate(np.atleast_1d(s))
    k = np.array([2 if sg["kind"] == "arc" else (1 if sg["kind"].startswith("ramp") else 0) for sg in g["segs"]])
    return k[idx].astype(np.int32)


def conn_len():
    """Connector lengths (ramp + three arcs + ramp) indexed by region tag, as T-293's fig8_table."""
    return np.array([0., LB+2*RAMP, LB+2*RAMP])


def table(ds=.01):
    """The T-293 Hermite axis table for this circuit (imports the GPU module lazily)."""
    import t293_orbits as t3
    t = t3.table_from_axis(axis, TOTAL, ds, region, kind)
    t["conn_len"] = conn_len()
    return t


@lru_cache(maxsize=None)
def axis_nodes(panel=.25, n=16):
    """Gauss-Legendre nodes on panels broken at every segment start and arc kernel support edge."""
    g = geometry()
    br = {g["total"]}
    for sg in g["segs"]:
        br.add(sg["s0"])
        if sg["kind"] == "arc":
            for e in (0., 2*SIG, L_BLOCK, L_BLOCK+2*SIG):
                br.add(sg["s0"]+e)
    br = np.array(sorted(br))
    x, w = np.polynomial.legendre.leggauss(n)
    S, W = [], []
    for a, b in zip(br[:-1], br[1:]):
        m = max(1, int(math.ceil((b-a)/panel-1e-9)))
        e = np.linspace(a, b, m+1)
        mid, half = (e[1:]+e[:-1])/2, (e[1:]-e[:-1])/2
        S.append((mid[:, None]+half[:, None]*x[None, :]).ravel())
        W.append((half[:, None]*w[None, :]).ravel())
    return np.concatenate(S), np.concatenate(W)


def wall_radius(b):
    """Physical wall radius a/sqrt(b) + 0.5 m."""
    return A_PL/np.sqrt(b)+WALL_GAP


# ---------------------------------------------------------------- section 5.2 integrals (T-292 formulas)

def kappa_integrals(sw, ax, sel=None):
    """int kappa/b^1.5 ds and C = int [1.5 kk^T + .25|k|^2 I] ds/b^2 + I int b''/(4 b^3) ds (by parts
    .75 int b'^2/b^4 ds), over the selected nodes. Returns the vector, C (2x2) and its parts."""
    w = sw if sel is None else sw*sel
    b = ax["b"]
    k = np.stack([ax["k1"], ax["k2"]])
    vec = (k*w/b**1.5).sum(1)
    Cb = np.array([[(w*(1.5*k[i]*k[j]+.25*(k*k).sum(0)*(i == j))/b**2).sum() for j in range(2)] for i in range(2)])
    ramp = float((w*ax["b2"]/(4*b**3)).sum())
    ramp_parts = float((w*.75*ax["b1"]**2/b**4).sum())
    return vec, Cb+ramp*np.eye(2), dict(bends=Cb, ramp=ramp, ramp_by_parts=ramp_parts)


def check_t292():
    """Regression gate: the same integrals on the T-292 figure-eight reproduce +-0.4271 and 0.0307 /m."""
    sn, sw = g2.axis_nodes()
    ax = g2.axis(sn)
    out = {}
    for name, sel in (("R", g2.connector_mask(sn, "R")), ("L", g2.connector_mask(sn, "L")), ("circuit", None)):
        vec, C, _ = kappa_integrals(sw, ax, sel)
        out[name] = dict(int_kappa_over_b32=vec.tolist(), c11_minus_c22=float(C[0, 0]-C[1, 1]))
    out["pass"] = bool(abs(out["R"]["int_kappa_over_b32"][0]+.4271) < 1e-3
                       and abs(out["L"]["int_kappa_over_b32"][0]-.4271) < 1e-3
                       and abs(out["circuit"]["c11_minus_c22"]-.0307) < 1e-3)
    return out


# ---------------------------------------------------------------- geometry checks

def check_geometry():
    g = geometry()
    segs = g["segs"]
    out = dict(total_m=g["total"], bend_length_m=LB, arc_support_m=LA, straight_m=L_STRAIGHT)
    D = g["D"]
    out["D_smoothed_m"] = D.tolist()
    out["D_sharp_m"] = [12*math.sqrt(3), -60., 0.]
    out["leg_separation_m"] = float(np.linalg.norm(D[:2]))
    out["arc_chord_m"] = g["S_end"]
    out["arc_longitudinal_advance_m"] = g["C_end"]
    # joins: end of each segment by its own formulas against the start of the next (cyclic)
    jp, jf = 0., 0.
    for i, sg in enumerate(segs):
        nx = segs[(i+1) % len(segs)]
        a = [v[:, 0] for v in frame_seg(sg, [sg["L"]])]
        b = [v[:, 0] for v in frame_seg(nx, [0.])]
        jp = max(jp, float(np.linalg.norm(a[0]-b[0])))
        jf = max(jf, *(float(np.linalg.norm(x-y)) for x, y in zip(a[1:], b[1:])))
    out["closure_position_m"] = jp
    out["closure_frame_rad"] = jf
    F1 = g["F1"]
    out["bend1_exit_frame_vs_reflection_rad"] = float(max(np.abs(F1[:2, :2]-H).max(), abs(F1[2, 2]+1),
                                                       np.abs(F1[:2, 2]).max(), np.abs(F1[2, :2]).max()))
    out["bend2_exit_frame_vs_identity_rad"] = float(np.abs(g["F2"]-np.eye(3)).max())
    C_end, t_end, a_end, b_end = (v[:, 0] for v in frame(np.array([g["total"]-1e-9])))
    out["return_map_frame_rad"] = float(max(np.abs(a_end-[1, 0, 0]).max(), np.abs(b_end-[0, 1, 0]).max(),
                                            np.abs(t_end-[0, 0, 1]).max()))
    # arc turn: int k ds per arc
    e, _ = arc_table()
    out["int_k_ds_per_arc"] = float(g2.panel_integrals(lambda q: theta(q, 0)[None], e).sum())
    out["int_k_ds_minus_pi"] = out["int_k_ds_per_arc"]-math.pi
    # Bishop relations by central differences, frame orthonormality, curvature radius
    sm = np.arange(.137, g["total"], .29)
    hs = 1e-4
    Cp, tp, e1p, e2p = frame(sm+hs)
    Cm, tm, e1m, e2m = frame(sm-hs)
    C0, t0, e10, e20 = frame(sm)
    ax = axis(sm)
    out["bishop_residual"] = float(max(
        np.abs((tp-tm)/(2*hs)-(ax["k1"]*e10+ax["k2"]*e20)).max(), np.abs((e1p-e1m)/(2*hs)+ax["k1"]*t0).max(),
        np.abs((e2p-e2m)/(2*hs)+ax["k2"]*t0).max(), np.abs((Cp-Cm)/(2*hs)-t0).max()))
    out["frame_orthonormal_worst"] = float(max(np.abs((t0*e10).sum(0)).max(), np.abs((t0*e20).sum(0)).max(),
                                               np.abs((e10*e20).sum(0)).max(),
                                               np.abs(np.cross(e10.T, e20.T).T-t0).max()))
    s = np.arange(0, g["total"], .002)
    a2 = axis(s)
    out["min_curvature_radius_m"] = float(1/np.hypot(a2["k1"], a2["k2"]).max())
    sn, sw = axis_nodes()
    axn = axis(sn)
    out["int_ds_over_b_m"] = float((sw/axn["b"]).sum())
    parts = {}
    for lab, ks in (("legs", ("leg",)), ("ramps", ("ramp_up", "ramp_dn")), ("turns", ("arc",))):
        sel = np.isin(np.array([segs[i]["kind"] for i in axn["seg"]]), ks)
        parts[lab] = float((sw*sel/axn["b"]).sum())
    out["int_ds_over_b_parts_m"] = parts
    out["checks"] = {"closure_below_1e-6_m": jp < 1e-6, "frame_below_1e-8_rad": jf < 1e-8
                     and out["return_map_frame_rad"] < 1e-8, "bishop_below_1e-6": out["bishop_residual"] < 1e-6,
                     "int_k_equals_pi_1e-12": abs(out["int_k_ds_minus_pi"]) < 1e-12}
    return out


def check_overlap(grid=.25, fine=.05, band=24.):
    """Swept-tube clearance: envelope radius a/sqrt(b) + 0.5 m wall + 1 m filament allowance per side. Pairs
    closer than `band` metres along the circuit are local (curvature radius >= 12 m > envelope radius)."""
    g = geometry()
    tot = g["total"]

    def env(s):
        return A_PL/np.sqrt(axis(s)["b"])+WALL_GAP+FILAMENT

    def clearance(sa, sb):
        Ca, Cb = frame(sa)[0], frame(sb)[0]
        d = np.sqrt(((Ca[:, :, None]-Cb[:, None, :])**2).sum(0))
        ds = np.abs(sa[:, None]-sb[None, :])
        ds = np.minimum(ds, tot-ds)
        return np.where(ds > band, d-env(sa)[:, None]-env(sb)[None, :], np.inf), d
    from scipy.ndimage import minimum_filter
    s = np.arange(0, tot, grid)
    cl, d = clearance(s, s)
    i, j = np.unravel_index(np.argmin(cl), cl.shape)
    band_min = float(cl[i, j])
    # doubly critical pairs: off-diagonal local minima of the centre-line distance (where two tube sections face
    # each other); a swept tube self-intersects only there or where the envelope radius exceeds the curvature radius
    ds = np.abs(s[:, None]-s[None, :])
    ds = np.minimum(ds, tot-ds)
    lm = (d <= minimum_filter(d, size=3, mode="wrap")) & (ds > 2.)
    env_s = env(s)
    crit = np.where(lm, d-env_s[:, None]-env_s[None, :], np.inf)
    i, j = np.unravel_index(np.argmin(crit), crit.shape)
    sa = np.arange(s[i]-.5, s[i]+.5+1e-9, fine)
    sb = np.arange(s[j]-.5, s[j]+.5+1e-9, fine)
    Ca, Cb = frame(np.mod(sa, tot))[0], frame(np.mod(sb, tot))[0]
    df = np.sqrt(((Ca[:, :, None]-Cb[:, None, :])**2).sum(0))
    cf = df-env(np.mod(sa, tot))[:, None]-env(np.mod(sb, tot))[None, :]
    k, l_ = np.unravel_index(np.argmin(cf), cf.shape)
    _, idx = locate(np.mod(np.array([sa[k], sb[l_]]), tot))
    n_crit = int(np.isfinite(crit).sum()//2)
    # the nearest approach between different segments that are not neighbours (non-adjacent arcs, ramps, legs)
    segs = g["segs"]
    near = {}
    for a_ in range(len(segs)):
        for b_ in range(a_+2, len(segs)):
            if a_ == 0 and b_ == len(segs)-1:
                continue
            A, B = segs[a_], segs[b_]
            sa_ = A["s0"]+np.arange(0, A["L"]+1e-9, .5)
            sb_ = B["s0"]+np.arange(0, B["L"]+1e-9, .5)
            Ca, Cb = frame(np.minimum(sa_, tot-1e-9))[0], frame(np.minimum(sb_, tot-1e-9))[0]
            dd = np.sqrt(((Ca[:, :, None]-Cb[:, None, :])**2).sum(0))
            near[f"{A['name']}|{B['name']}"] = float(dd.min())
    worst_pairs = dict(sorted(near.items(), key=lambda kv: kv[1])[:6])
    rho_min = float(1/np.hypot(*(lambda a: (a["k1"], a["k2"]))(axis(np.arange(0, tot, .01)))).max())
    env_turn = float(A_PL/2+WALL_GAP+FILAMENT)
    return dict(envelope="a/sqrt(b) + 0.5 m wall + 1 m filament allowance", doubly_critical_pairs=n_crit,
                min_clearance_m=float(cf[k, l_]), centre_distance_m=float(df[k, l_]),
                at=[segs[idx[0]]["name"], float(np.mod(sa[k], tot)), segs[idx[1]]["name"], float(np.mod(sb[l_], tot))],
                band_definition_min_clearance_m=band_min, band_m=band,
                nearest_nonadjacent_segments_centre_distance_m=worst_pairs,
                envelope_radius_turn_m=env_turn, envelope_radius_leg_m=float(A_PL+WALL_GAP+FILAMENT),
                min_curvature_radius_m=rho_min, local_embedding=bool(rho_min > env_turn),
                no_overlap=bool(cf[k, l_] > 0 and band_min > 0 and rho_min > env_turn))


# ---------------------------------------------------------------- map and V'

def g3_at(points, sn, sw, ax, chunk=1_500_000):
    """V'(X) = sum_nodes w g3(s, X) for each point X (points: (k, 2)); also min h, bD, bg3 if asked."""
    n = len(sn)
    per = max(1, chunk//n)
    out = []
    for c in range(0, len(points), per):
        P = points[c:c+per]
        k = len(P)
        axt = {key: np.tile(v, k) for key, v in ax.items() if key != "seg"}
        m = g2.metric(np.tile(sn, k), np.repeat(P[:, 0], n), np.repeat(P[:, 1], n), axt)
        out.append((m["g3"].reshape(k, n)*sw[None, :]).sum(1))
    return np.concatenate(out)


def map_positivity(sn, ax):
    """min h, b D and b g3 over |X| <= a (the plasma) and out to the wall |U| = a/sqrt(b) + 0.5 m."""
    res = {}
    b = ax["b"]
    rb = np.sqrt(b)
    for lab, fracs in (("plasma", (.25, .5, .75, 1.)), ("to_wall", (.25, .5, .75, 1.))):
        worst = dict(h=np.inf, bD=np.inf, bg3=np.inf)
        for fr in fracs:
            for th in np.linspace(0, 2*math.pi, 32, endpoint=False):
                if lab == "plasma":
                    X1, X2 = fr*A_PL*math.cos(th), fr*A_PL*math.sin(th)
                    m = g2.metric(sn, np.full(len(sn), X1), np.full(len(sn), X2), ax)
                else:                                   # physical |U| from the plasma edge out to the wall
                    Uw = A_PL/rb+fr*WALL_GAP
                    m = g2.metric(sn, Uw*rb*math.cos(th), Uw*rb*math.sin(th), ax)
                worst["h"] = min(worst["h"], float(m["h"].min()))
                worst["bD"] = min(worst["bD"], float((m["D"]*b).min()))
                worst["bg3"] = min(worst["bg3"], float((m["g3"]*b).min()))
        res[lab] = worst
    res["pass_plasma_above_0.5"] = bool(min(res["plasma"].values()) > .5)
    res["pass_wall_above_0.5"] = bool(min(res["to_wall"].values()) > .5)
    return res


def vprime_scan(sn, sw, ax):
    radii = (.25, .5, .8, .95, 1.)
    V0 = float((sw/ax["b"]).sum())
    out = dict(V0_axis_m=V0, radii_over_a=list(radii), by_azimuths={})
    for nth in (32, 64):
        th = np.arange(nth)*2*math.pi/nth
        rows = []
        for fr in radii:
            r = fr*A_PL
            P = np.stack([r*np.cos(th), r*np.sin(th)], 1)
            V = g3_at(P, sn, sw, ax)
            c = np.fft.rfft(V)/nth
            amp = 2*np.abs(c)
            amp[0] /= 2
            m = np.arange(len(c))
            dth = np.fft.irfft(1j*m*c*nth, n=nth)          # dV'/dtheta, all harmonics
            # radial derivative at each azimuth (central difference in r)
            dr = .005*A_PL
            Vp_ = g3_at(np.stack([(r+dr)*np.cos(th), (r+dr)*np.sin(th)], 1), sn, sw, ax)
            Vm_ = g3_at(np.stack([(r-dr)*np.cos(th), (r-dr)*np.sin(th)], 1), sn, sw, ax)
            dVr = (Vp_-Vm_)/(2*dr)
            dV0 = float(dVr.mean())
            disp = -(V-V.mean())/dV0                       # radial shift putting the round surface on V' contour
            rows.append(dict(r_over_a=fr, r_m=r, V_mean_m=float(V.mean()), V_minus_V0_m=float(V.mean()-V0),
                             harmonic_amplitude_m={str(k): float(amp[k]) for k in range(min(9, len(amp)))},
                             m3_phase_rad=float(np.angle(c[3])), max_abs_dV_dtheta_m=float(np.abs(dth).max()),
                             dV0_dr=dV0, min_dV_dr_over_azimuth=float(dVr.min()),
                             max_reshaping_m=float(np.abs(disp).max()),
                             max_reshaping_over_a=float(np.abs(disp).max()/A_PL)))
        out["by_azimuths"][str(nth)] = rows
    a32 = out["by_azimuths"]["32"]
    a64 = out["by_azimuths"]["64"]
    out["azimuth_convergence_max_rel"] = float(max(abs(x["harmonic_amplitude_m"]["3"]-y["harmonic_amplitude_m"]["3"])
                                                   / max(y["harmonic_amplitude_m"]["3"], 1e-300) for x, y in zip(a32, a64)))
    # closed nested contours: dV'/dr > 0 along every ray on a fine radial grid
    th = np.arange(32)*2*math.pi/32
    rr = np.linspace(.04, 1., 25)*A_PL
    grid = np.array([g3_at(np.stack([r*np.cos(th), r*np.sin(th)], 1), sn, sw, ax) for r in rr])
    out["radial_monotone_on_every_ray"] = bool((np.diff(grid, axis=0) > 0).all())
    out["radial_grid_over_a"] = (rr/A_PL).tolist()
    # numerical quadratic coefficients at the axis against the analytic C
    dl = .02
    pts = np.array([[0, 0], [dl, 0], [-dl, 0], [0, dl], [0, -dl], [dl, dl], [dl, -dl], [-dl, dl], [-dl, -dl]])
    v = g3_at(pts, sn, sw, ax)
    out["numerical_quadratic"] = dict(c11=float((v[1]+v[2]-2*v[0])/(2*dl*dl)), c22=float((v[3]+v[4]-2*v[0])/(2*dl*dl)),
                                      c12=float((v[5]-v[6]-v[7]+v[8])/(4*dl*dl)),
                                      gradient=[float((v[1]-v[2])/(2*dl)), float((v[3]-v[4])/(2*dl))], step_m=dl)
    return out


def density_integrals(sn, sw, ax, nr=12, nth=24):
    """Exact volume and int (1 - r^4/a^4)^2 dV over the plasma |X| <= a (Gauss in r, uniform in angle)."""
    xr, wr = np.polynomial.legendre.leggauss(nr)
    rr = A_PL*(xr+1)/2
    wrr = A_PL*wr/2*rr
    th = np.arange(nth)*2*math.pi/nth
    V = I2 = I1h = 0.
    for r_, w_ in zip(rr, wrr):
        g = g3_at(np.stack([r_*np.cos(th), r_*np.sin(th)], 1), sn, sw, ax)
        q = w_*(2*math.pi/nth)*g.sum()
        f = 1-(r_/A_PL)**4
        V += q
        I2 += q*f*f
        I1h += q*math.sqrt(f)
    return dict(volume_m3=float(V), int_profile2_m3=float(I2), int_sqrt_profile_m3=float(I1h))


# ---------------------------------------------------------------- currents, radiation, stability

def prefix_currents(sn, sw, ax):
    """Cumulative int kappa/b^1.5 ds from each connector's start, worst over s (and azimuth, = its magnitude)."""
    g = geometry()
    segs = g["segs"]
    out = {}
    for bend in (1, 2):
        sel = np.array([segs[i]["kind"] == "arc" and segs[i]["bend"] == bend for i in ax["seg"]])
        order = np.argsort(sn[sel])
        w = sw[sel][order]
        k = np.stack([ax["k1"][sel][order], ax["k2"][sel][order]])
        b = ax["b"][sel][order]
        cum = np.cumsum(k*w/b**1.5, axis=1)
        mag = np.hypot(cum[0], cum[1])
        i = int(np.argmax(mag))
        out[f"bend{bend}"] = dict(worst_prefix=float(mag[i]), at_s_m=float(sn[sel][order][i]),
                                  worst_azimuth_rad=float(math.atan2(cum[1, i], cum[0, i])),
                                  end_residual=float(mag[-1]), end_vector=cum[:, -1].tolist())
    out["sharp_reference"] = math.pi/8
    return out


def tf_sync(Te):
    """T-300 thick-rule temperature factor relative to 30 keV."""
    return (Te/30)**2.5*(1+2.5*Te/511)/(1+2.5*30/511)


def radiation(sn, sw, nprof_factor, Te=24.):
    """T-300 thick-cylinder synchrotron stress per metre 3.17 MW (B/25 T)^1.75 at uniform n0 and 30 keV,
    integrated over the arcs, ramps and legs for 12 T turns and the 25 T control, plus the thin-emission cap."""
    import t300_veto_check as v3
    g = geometry()
    segs = g["segs"]
    res = {}
    for lab, ln_r in (("12T", math.log(RM)), ("25T_control", math.log(25/3))):
        ax = axis(sn, ln_r)
        kinds = np.array([segs[i]["kind"] for i in ax["seg"]])
        per_m = v3.SYNC_C*(B_L*ax["b"]/25)**1.75*tf_sync(Te)
        parts = {k: float((sw*per_m*np.isin(kinds, ks)).sum()) for k, ks in
                 (("arcs", ("arc",)), ("ramps", ("ramp_up", "ramp_dn")), ("legs", ("leg",)))}
        Bt = B_L*math.exp(ln_r)
        pc = 23.29e6/(math.pi*v3.A_C**2*300.)
        thick = pc*(Bt/v3.B0)**2.5*math.sqrt(v3.A_C/float(v3.radius(Bt)))*tf_sync(Te)
        thin = 6.21e-17*Bt*Bt*v3.N_EC*N0*Te
        res[lab] = dict(uniform_n0_MW=parts, uniform_n0_total_MW=sum(parts.values()),
                        profile_npk_MW={k: v*nprof_factor for k, v in parts.items()},
                        profile_npk_total_MW=sum(parts.values())*nprof_factor,
                        thick_over_thin_turn=thick/thin)
    res["Te_keV"] = Te
    res["rule"] = "3.17 MW/m (B/25 T)^1.75 tf(Te), uniform n0 (T-300 item 4); profile factor int sqrt(n/n0) dA / (pi a^2)"
    res["arc_length_m"] = 6*LA
    return res


def currents(prefix, p_pk):
    """Leg-referred and local j_par, field scale and dB/B (T-292 section 5.2 formula, local scale only)."""
    P = max(prefix["bend1"]["worst_prefix"], prefix["bend2"]["worst_prefix"])
    out = {}
    for lab, r in (("edge", A_PL), ("half_radius", A_PL/2)):
        dp = 4*p_pk*r**3/A_PL**4
        j_leg = 2*P*dp/B_L
        j_loc = RM*j_leg
        r_loc = r/math.sqrt(RM)
        dB = MU0*r_loc*j_loc/2
        out[lab] = dict(dp_dr_Pa_m=dp, j_leg_MA_m2=j_leg/1e6, j_local_MA_m2=j_loc/1e6, local_radius_m=r_loc,
                        field_scale_T=dB, dB_over_B=dB/(B_L*RM))
    end = max(prefix["bend1"]["end_residual"], prefix["bend2"]["end_residual"])
    out["leg_residual_j_MA_m2"] = 2*end*4*p_pk/A_PL/B_L/1e6
    out["peak_pressure_Pa"] = p_pk
    return out


def stability(C_iso, V0, p_pk, dV0dr_num=None):
    r = A_PL/2
    dlnV = 2*C_iso*r/V0
    dlnp = 4*r**3/A_PL**4/(1-(r/A_PL)**4)
    rho = N0*(SPECIES["D"][0]+SPECIES["T"][0])/2*AMU
    dp = 4*p_pk*r**3/A_PL**4
    out = dict(r_m=r, dlnVp_dr=dlnV, five_thirds_dlnVp_dr=5/3*dlnV, abs_dlnp_dr=dlnp,
               entropy_test_passes=bool(5/3*dlnV >= dlnp), extra_isotropic_well_to_flip_sign_per_m=-C_iso,
               positive_C_for_entropy_test_per_m=dlnp*V0/(2*r*5/3), rho_m_kg_m3=rho,
               gamma_drive_per_s=math.sqrt(dp*dlnV/rho),
               rOmegaprime_r4_potential_20kVm_per_s=4*20e3*(r/A_PL)**2/(A_PL*B_L))
    if dV0dr_num is not None:
        out["dlnVp_dr_numerical"] = dV0dr_num/V0
    return out


# ---------------------------------------------------------------- rotation response for the follow-on (6.1)

def species_speed(name):
    m, e = SPECIES[name]
    return math.sqrt(2*e*1e3*QE/(m*AMU))


@lru_cache(maxsize=None)
def response_nodes(panel=1., n=16):
    sn, sw = axis_nodes(panel, n)
    ax = axis(sn)
    g = geometry()
    segs = g["segs"]
    kinds = np.array([segs[i]["kind"] for i in ax["seg"]])
    bend = np.array([segs[i].get("bend", 0) for i in ax["seg"]])
    names = np.array([segs[i]["name"] for i in ax["seg"]])
    return sn, sw, ax, kinds, bend, names


def response(E_kVm, lam, direction, name):
    """Complex transverse-centre response of a thin passing line (T-310 6.1, CPU seed), in units of the leg
    Larmor radius v/omega_c(B_L), up to a constant phase: R = int (k1 + i k2)(1 - lam b/2)/[sqrt(b) sqrt(1 - lam b)]
    exp(-i Omega t(s)) ds with dt = ds/[v sqrt(1 - lam b)], Omega = -E_a/(a B_L) the signed E x B angular velocity
    about the field (E_a > 0: outward radial field at r = a, rigid rotation). direction +1 follows s, -1 runs
    against it. Returns dict(c1, c2, both) of complex arrays over E_kVm (connector 1, connector 2, one circuit),
    and the transit times."""
    E = np.atleast_1d(np.asarray(E_kVm, float))*1e3
    Om = -E/(A_PL*B_L)
    v = species_speed(name)
    sn, sw, ax, kinds, bend, names = response_nodes()
    b = ax["b"]
    u = v*np.sqrt(1-lam*b)
    kc = ax["k1"]+1j*ax["k2"]
    f = (1-lam*b/2)/(np.sqrt(b)*np.sqrt(1-lam*b))
    g = geometry()
    T_seg = {}
    for sg in g["segs"]:
        T_seg[sg["name"]] = float((sw/u)[names == sg["name"]].sum())
    T_bend = sum(T_seg[f"B1_arc{i}"] for i in range(3))
    T_12 = T_bend+T_seg["ramp2_dn"]+T_seg["leg2"]+T_seg["ramp2_up"]
    T_circ = 2*T_bend+sum(T_seg[f"ramp{k}_{d}"] for k in "12" for d in ("dn", "up"))+T_seg["leg1"]+T_seg["leg2"]
    out = {}
    for j in (1, 2):
        sel = bend == j
        s0 = g["segs"][[i for i, sg in enumerate(g["segs"]) if sg.get("bend") == j][0]]["s0"]
        loc = sn[sel]-s0
        ub = u[sel]
        t = loc/ub if direction > 0 else (LB-loc)/ub      # b is constant (4) through the turns
        out[f"c{j}"] = ((sw*kc*f)[sel][None, :]*np.exp(-1j*Om[:, None]*t[None, :])).sum(1)
    out["both"] = out["c1"]+np.exp(-1j*Om*T_12)*out["c2"]
    out.update(T_bend_s=T_bend, T_12_s=T_12, T_circuit_s=T_circ)
    return out


def response_tables():
    E_tab = np.arange(-120., 120.+1e-9, 2.)
    E_fine = np.arange(-120., 120.+1e-9, .1)
    lams = {str(p): p/4 for p in (0., .25, .5, .75, .9, .96, .99)}
    tab, peaks = {}, []
    for name in SPECIES:
        v = species_speed(name)
        for d, dlab in ((1, "forward"), (-1, "backward")):
            for plab, lam in lams.items():
                rt = response(E_tab, lam, d, name)
                rf = response(E_fine, lam, d, name)
                key = f"{name}|{dlab}|p={plab}"
                tab[key] = {part: np.stack([rt[part].real, rt[part].imag], 1).round(6).tolist()
                            for part in ("c1", "c2", "both")}
                tab[key]["T_circuit_s"] = rt["T_circuit_s"]
                tab[key]["circuit_frequency_field_kVm"] = 2*math.pi/rt["T_circuit_s"]*A_PL*B_L/1e3
                for part in ("c1", "c2", "both"):
                    mag = np.abs(rf[part])
                    for sgn, msk in (("+", E_fine > 0), ("-", E_fine < 0)):
                        i = int(np.argmax(np.where(msk, mag, -1)))
                        peaks.append(dict(species=name, direction=dlab, p=float(plab), part=part, sign=sgn,
                                          E_peak_kVm=float(E_fine[i]), abs_peak=float(mag[i]),
                                          abs_at_0=float(mag[np.argmin(np.abs(E_fine))]),
                                          abs_at_20=float(mag[np.argmin(np.abs(E_fine-(20. if sgn == "+" else -20.)))]),
                                          abs_at_60=float(mag[np.argmin(np.abs(E_fine-(60. if sgn == "+" else -60.)))])))
    return dict(E_grid_kVm=E_tab.tolist(), table=tab, peaks=peaks,
                convention="Omega = -E_a/(a B_L), E_a > 0 outward; kick rotated by exp(-i Omega t); units of the leg "
                           "Larmor radius v/omega_c(3 T); constant phase arbitrary; thermal speeds at 30 keV",
                speeds_m_s={k: species_speed(k) for k in SPECIES})


# ---------------------------------------------------------------- run

def run():
    t0 = monotonic()
    res = dict(test="T-312", note=str(NOTE.relative_to(ROOT)), code={HERE.name: digest(HERE.read_bytes()),
               "t292_geometry.py": digest((SCRIPTS/"t292_geometry.py").read_bytes())},
               parameters=dict(B_L_T=B_L, b_turn=RM, k_block_per_m=K0, block_length_m=L_BLOCK, sigma_m=SIG,
                               ramp_m=RAMP, leg_m=LEG, a_m=A_PL, p_pk0_Pa=P_PK0, n0=N0, phi_deg=[0, 120, 240]))
    res["regression_t292"] = check_t292()
    res["geometry"] = check_geometry()
    res["overlap"] = check_overlap()
    sn, sw = axis_nodes()
    ax = axis(sn)
    segs = geometry()["segs"]
    res["map_positivity"] = map_positivity(sn, ax)
    ints = {}
    for lab, sel in (("bend1", np.array([segs[i].get("bend") == 1 for i in ax["seg"]])),
                     ("bend2", np.array([segs[i].get("bend") == 2 for i in ax["seg"]])),
                     ("circuit", None)):
        vec, C, parts = kappa_integrals(sw, ax, sel)
        ints[lab] = dict(int_kappa_over_b32=vec.tolist(), int_kappa_over_b32_abs=float(np.linalg.norm(vec)),
                         C=C.tolist(), c11_minus_c22=float(C[0, 0]-C[1, 1]), c12=float(C[0, 1]),
                         C_iso=float(np.trace(C)/2), C_bends_iso=float(np.trace(parts["bends"])/2),
                         C_ramps=parts["ramp"], C_ramps_by_parts=parts["ramp_by_parts"])
    res["integrals"] = ints
    shapes = {}
    for shape in RAMP_SHAPES:                      # chair's addition: ramp shape at 16 m, same smoothed step F
        axs = axis(sn, ramp=shape)
        _, Cs, ps = kappa_integrals(sw, axs)
        shapes[shape] = dict(C_ramps_075_int_bp2_over_b4=ps["ramp_by_parts"], C_ramps_int_bpp_over_4b3=ps["ramp"],
                             C_bends=float(np.trace(ps["bends"])/2), C_total_iso=float(np.trace(Cs)/2),
                             int_ds_over_b_m=float((sw/axs["b"]).sum()))
    dy = 1/RM-1
    shapes["inv_b_unsmoothed_reference"] = dict(C_ramps_075_int_bp2_over_b4=4*.75*dy*dy/RAMP,
                                                note="1/b exactly linear in s (kinked ends): the variational minimum")
    res["ramp_shapes"] = shapes
    res["prefix"] = prefix_currents(sn, sw, ax)
    res["vprime"] = vprime_scan(sn, sw, ax)
    di = density_integrals(sn, sw, ax)
    V0 = res["vprime"]["V0_axis_m"]
    ref = math.pi*A_PL**2*300.
    n_pk = N0*math.sqrt(ref/di["int_profile2_m3"])
    n_pk_lead = N0*math.sqrt(300/(V0*8/15))
    p_pk = P_PK0*n_pk/N0
    res["normalisation"] = dict(**di, volume_leading_m3=math.pi*A_PL**2*V0, reference_volume_m3=ref,
                                n_pk=n_pk, n_pk_leading=n_pk_lead, p_pk_Pa=p_pk,
                                note="n_pk^2 int (n/n_pk)^2 dV = n0^2 pi a^2 300 m (3 GW ruler); p_pk = 0.55 MPa n_pk/n0")
    res["currents_at_0.55MPa"] = currents(res["prefix"], P_PK0)
    res["currents_at_npk"] = currents(res["prefix"], p_pk)
    nprof = di["int_sqrt_profile_m3"]/di["volume_m3"]*math.sqrt(n_pk/N0)
    res["radiation"] = radiation(sn, sw, nprof)
    res["radiation"]["profile_factor"] = nprof
    dV0 = next(r for r in res["vprime"]["by_azimuths"]["64"] if r["r_over_a"] == .5)["dV0_dr"]
    res["stability"] = stability(ints["circuit"]["C_iso"], V0, p_pk, dV0)
    res["response"] = response_tables()
    g = res["geometry"]["checks"]
    worst_reshape = max(r["max_reshaping_over_a"] for r in res["vprime"]["by_azimuths"]["64"])
    dBB = res["currents_at_npk"]["edge"]["dB_over_B"]
    res["gates"] = {
        "t292_regression_within_0.001": res["regression_t292"]["pass"],
        "closure_below_1e-6_m": g["closure_below_1e-6_m"], "frame_below_1e-8_rad": g["frame_below_1e-8_rad"],
        "each_bend_int_kappa_over_b32_below_1e-7": max(ints["bend1"]["int_kappa_over_b32_abs"],
                                                       ints["bend2"]["int_kappa_over_b32_abs"]) < 1e-7,
        "C_anisotropy_below_1e-6_per_m": max(abs(ints["circuit"]["c11_minus_c22"]), abs(ints["circuit"]["c12"])) < 1e-6,
        "map_h_bD_bg3_above_0.5_plasma": res["map_positivity"]["pass_plasma_above_0.5"],
        "no_tube_overlap": res["overlap"]["no_overlap"]}
    res["cuts"] = {"contours_closed_nested": res["vprime"]["radial_monotone_on_every_ray"]
                   and min(r["min_dV_dr_over_azimuth"] for r in res["vprime"]["by_azimuths"]["64"]) > 0,
                   "reshaping_over_a_max": worst_reshape, "reshaping_below_0.1a": worst_reshape < .1,
                   "dB_over_B_at_npk": dBB, "dB_over_B_below_0.10": dBB < .10}
    res["seconds"] = monotonic()-t0
    data = encode(res)
    for p in (OUT, BACKUP/OUT.name):
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(data)
        if digest(p.read_bytes()) != digest(data):
            raise ValueError(f"readback {p}")
    summary = {k: res[k] for k in ("gates", "cuts", "seconds")}
    summary["D"] = res["geometry"]["D_smoothed_m"]
    print(json.dumps(summary, indent=1, default=float), flush=True)
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("run",))
    ap.parse_args()
    return run()


if __name__ == "__main__":
    raise SystemExit(main())
