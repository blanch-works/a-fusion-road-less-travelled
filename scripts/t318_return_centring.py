"""T-318. Return centring and shaped-winding screen (notes/t315_return_stability.md sections 1, 2, 2.1 #1, 3 items 1-4
and section 7 rows 0-1), on the T-312 return (scripts/t312_return_geometry.py, imported, never edited).

(i)   Debt by segment in the T-315 convention: G_j = -a^4 C_j, J_j = P G_j at uniform P = 2 p_pk, and the leg-trapped
      part with f(q) = (3q + q^3)/4, q = sqrt(1 - b/4) (ramps by parts with weight (3q + 1/q)/4 and directly with f).
      Independent check: the field-line curvature integral (a^4/r) < int g3 kappa_line . R_r ds >_theta on the T-292
      paraxial map (t312.position), r -> 0, per segment. Rigid and local growth rulers from the energy quotients.
(ii)  Centring: curvature moments M0 = int kappa ds, M1 = int (s - s_mid) kappa ds by pulse and per return (also
      field-weighted, kappa/b^1.5). Thin string in leg labels Y = sqrt(b) dx, Y'' = -beta_leg kappa/(6 b^1.5), periodic
      round the circuit with common homogeneous constants (A + B s), at 0, 1/2 and full pressure. Five-semicircle control
      (curvature directions 144, -72, 0, 72, -144 deg, centre spacings d, phi d, phi d, d) built with the same machinery.
(iii) Shaped-winding grid on the 2 m slope-cap ramp: transverse Hessian H = B diag(s', -s'), T_xxx/B = 3t/4 + c,
      T_xyy/B = t/4 - c, t = kappa s' - kappa'; v' = D v, w' = D w + T[v,v]/(2B) - 2 (kappa.v) D v; quadratic U piece
      int [(kappa.v)^2 - 2 kappa.w - v^T D' v/2] ds/b, propagated through both returns (RK4 between breakpoints).

Everything is deterministic FP64 on the CPU. Modes (Rule W launcher, CPU slot): run.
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
import t312_return_geometry as r12  # noqa: E402
from c17_batches import ROOT, MIRROR, digest, encode  # noqa: E402

HERE = Path(__file__).resolve()
NOTE = ROOT/"notes/t315_return_stability.md"
T312_JSON = ROOT/"findings/t312_return_geometry.json"
OUT = ROOT/"findings/t318_return_centring.json"
BACKUP = MIRROR/"t318"

A = r12.A_PL
A4 = A**4
B_L, RM, LA, LB, SIG = r12.B_L, r12.RM, r12.LA, r12.LB, r12.SIG
B_TURN = B_L*RM
MU0, AMU = r12.MU0, r12.AMU
M_ION = (r12.SPECIES["D"][0]+r12.SPECIES["T"][0])/2*AMU
GOLD = (1+math.sqrt(5))/2
CUT_CENTRE = .1                                   # park the uncorrected construction above 0.1 a (leg labels)
C_TARGET = -.147                                  # buffered well, /m (T-315 section 3)
DBB_MAX = .10
HARM_FLAG_T = 5.
R_COIL = A/math.sqrt(RM)+r12.WALL_GAP+r12.FILAMENT   # 2.322 m winding radius in the turns
WALL_TURN = float(r12.wall_radius(RM))            # 1.322 m nominal wall in the turns
DELTA_CAP = 2.                                    # slope-cap length on each ramp end (m)
DQ_GRID = (.25, .40, .50)
K_GRID = (0., .2, .4, .6, .8, 1.)


@lru_cache(maxsize=None)
def baseline():
    """T-312 machine outputs used here (read only)."""
    raw = T312_JSON.read_bytes()
    d = json.loads(raw)
    nm = d["normalisation"]
    return dict(n_pk=nm["n_pk"], p_pk=nm["p_pk_Pa"], profile_factor=d["radiation"]["profile_factor"],
                prefix=d["prefix"], C_iso=d["integrals"]["circuit"]["C_iso"],
                gamma_proxy=d["stability"]["gamma_drive_per_s"], dBB_npk=d["currents_at_npk"]["edge"]["dB_over_B"],
                V0=d["vprime"]["V0_axis_m"], digest=digest(raw))


def beta_leg(p_pk):
    return 2*MU0*p_pk/B_L**2


# ================================================================ (i) debt by segment

def seg_names(ax, segs):
    return np.array([segs[i]["name"] for i in ax["seg"]])


def trapped_weights(b):
    """f(q) and the by-parts weight f + Z f_Z/3 = (3q + 1/q)/4 (zero where q = 0, i.e. in the 12 T turns)."""
    q = np.sqrt(np.clip(1-b/RM, 0., None))
    f = (3*q+q**3)/4
    qs = np.where(q > 0, q, 1.)
    wbp = np.where(q > 0, (3*qs+1/qs)/4, 0.)
    return q, f, wbp


def debt_rows(sn, sw, ax, P):
    """Per segment and grouped: U0, C (iso, tensor parts), G = -a^4 C, J = P G, trapped G and J."""
    segs = r12.geometry()["segs"]
    names = seg_names(ax, segs)
    b, b1, b2 = ax["b"], ax["b1"], ax["b2"]
    q, f, wbp = trapped_weights(b)
    iso_direct = -b2/(2*b**3)+.75*b1**2/b**4                     # Z^3 Z'' with Z = b^-1/2 (ramp part)
    groups = {sg["name"]: [sg["name"]] for sg in segs}
    groups.update({"legs": ["leg1", "leg2"], "four_ramps": ["ramp1_dn", "ramp1_up", "ramp2_dn", "ramp2_up"],
                   "six_semicircles": [f"B{j}_arc{i}" for j in (1, 2) for i in range(3)],
                   "total": [sg["name"] for sg in segs]})
    out = {}
    for lab, members in groups.items():
        sel = np.isin(names, members).astype(float)
        _, C, parts = r12.kappa_integrals(sw, ax, sel)
        C_iso = float(np.trace(C)/2)
        Cb = float(np.trace(parts["bends"])/2)
        G = -A4*C_iso
        # ramp debt directly (a^4 int Z^3 Z'') and by parts (-a^4 .75 int b'^2/b^4); bends add -a^4 C_bends
        G_dir = A4*float((sw*sel*iso_direct).sum())-A4*Cb
        G_tr_bp = -A4*.75*float((sw*sel*wbp*b1**2/b**4).sum())
        G_tr_dir = A4*float((sw*sel*f*iso_direct).sum())          # f = 0 in the turns: no trapped turn credit
        out[lab] = dict(U0_m=float((sw*sel/b).sum()), C_iso_per_m=C_iso, C_bends_per_m=Cb,
                        C_ramps_per_m=parts["ramp"], C_ramps_by_parts_per_m=parts["ramp_by_parts"],
                        c11_minus_c22=float(C[0, 0]-C[1, 1]), c12=float(C[0, 1]),
                        G_m3=G, G_direct_form_m3=G_dir, J_MJ=P*G/1e6,
                        G_trapped_by_parts_m3=G_tr_bp, G_trapped_direct_m3=G_tr_dir, J_trapped_MJ=P*G_tr_bp/1e6)
    return out


def direct_fieldline(radii=(.01, .02, .04), nth=16, panel=1., n=16, h=1e-3):
    """(a^4/r) < int_j (3 T/B) kappa_line . R_r dl >_theta = (a^4/r) < int_j g3 (dt/ds)/|R_s| . R_r ds >_theta on the
    T-292 paraxial map of the T-312 return, per segment, at small r (leg-referred), with t = R_s/|R_s| differenced
    centrally (step h). Extrapolated to r = 0 assuming an error linear in r (Richardson with r and 2r)."""
    sn, sw = r12.axis_nodes(panel, n)
    ax = r12.axis(sn)
    segs = r12.geometry()["segs"]
    names = seg_names(ax, segs)
    th = np.arange(nth)*2*math.pi/nth
    per_r = {}
    for r in radii:
        acc = np.zeros(len(sn))
        for t in th:
            X1, X2 = r*math.cos(t), r*math.sin(t)
            _, rs, r1, r2, m = r12.position(sn, X1, X2)
            rsp = r12.position(sn+h, X1, X2)[1]
            rsm = r12.position(sn-h, X1, X2)[1]
            tp = rsp/np.linalg.norm(rsp, axis=0)
            tm = rsm/np.linalg.norm(rsm, axis=0)
            kl = (tp-tm)/(2*h)/np.linalg.norm(rs, axis=0)
            Rr = r1*math.cos(t)+r2*math.sin(t)
            acc += m["g3"]*(kl*Rr).sum(0)
        acc /= nth
        per_r[r] = {sg["name"]: A4/r*float((sw*acc*(names == sg["name"])).sum()) for sg in segs}
    r1_, r2_ = radii[0], radii[1]
    extrap = {k: 2*per_r[r1_][k]-per_r[r2_][k] for k in per_r[r1_]}
    return dict(radii_m=list(radii), by_radius={str(r): v for r, v in per_r.items()}, extrapolated=extrap,
                nodes=len(sn), angles=nth, fd_step_m=h)


def rulers(C, p_pk, n_pk, sn, sw, ax, V0, gamma_proxy):
    """Leading rigid and local Rayleigh quotients (T-315 section 1) with the machine inertia I = int ds/b^2."""
    I = float((sw/ax["b"]**2).sum())
    rho = n_pk*M_ION
    xg, wg = np.polynomial.legendre.leggauss(64)
    x, w = (xg+1)/2, wg/2
    num = 2*C*float((w*4*p_pk*x**5*A**2).sum())                    # 2C int (-p_r) r^2 dr
    den = 2*I*float((w*rho*(1-x**4)*x*A**2).sum())                 # 2 I int rho r dr
    g1 = math.sqrt(num/den)
    g1_closed = math.sqrt(2*C*p_pk/(rho*I))
    loc = {str(xx): math.sqrt(8*C*(p_pk/rho)*xx**4/((1-xx**4)*I)) for xx in (.5, .8)}
    rho0 = r12.N0*M_ION
    st = r12.stability(C, V0, p_pk)
    # T-312 proxy at a/2: gamma^2 = 8 C p x^4/(V0 rho0); local quotient 8 C p x^4/((1-x^4) I rho_pk)
    ratio2 = (V0*rho0)/((1-.5**4)*I*rho)
    return dict(I_m=I, rho_pk_kg_m3=rho, beta_leg_pk=beta_leg(p_pk), gamma_rigid_per_s=g1,
                gamma_rigid_closed_form_per_s=g1_closed, gamma_local_per_s=loc,
                t312_proxy_per_s=st["gamma_drive_per_s"], t312_proxy_json_per_s=gamma_proxy,
                proxy_vs_local_half_radius=dict(
                    local_over_proxy=math.sqrt(ratio2), factor_1_over_1_minus_x4=1/(1-.5**4), factor_V0_over_I=V0/I,
                    factor_rho0_over_rho_pk=rho0/rho,
                    note="T-312: gamma^2 = p'(a/2) dlnV'/dr / rho with V0 = int ds/b (398 m) for inertia and n0 in rho; "
                         "the local quotient uses I = int ds/b^2, rho at n_pk and the 1/(1-x^4) profile factor"))


# ================================================================ (ii) centring

def moments(sn, sw, ax, seg_list=None):
    """M0, M1 about each pulse centre and per return about the return centre, unweighted and kappa/b^1.5."""
    segs = r12.geometry()["segs"] if seg_list is None else seg_list
    k = np.stack([ax["k1"], ax["k2"]])
    b = ax["b"]
    out = {}
    for wlab, fac in (("unweighted", np.ones_like(b)), ("field_weighted", 1/b**1.5)):
        rows = {}
        for i, sg in enumerate(segs):
            if sg["kind"] != "arc":
                continue
            m = ax["seg"] == i
            mid = sg["s0"]+sg["L"]/2
            M0 = (sw*fac*k*m).sum(1)
            M1 = (sw*fac*(sn-mid)*k*m).sum(1)
            rows[sg["name"]] = dict(M0=M0.tolist(), M1=M1.tolist(), M1_abs=float(np.linalg.norm(M1)))
        for bend in (1, 2):
            idx = [i for i, sg in enumerate(segs) if sg.get("bend") == bend]
            m = np.isin(ax["seg"], idx)
            s0 = segs[idx[0]]["s0"]
            L = sum(segs[i]["L"] for i in idx)
            M0 = (sw*fac*k*m).sum(1)
            M1 = (sw*fac*(sn-(s0+L/2))*k*m).sum(1)
            rows[f"return{bend}"] = dict(M0=M0.tolist(), M0_abs=float(np.linalg.norm(M0)), M1=M1.tolist(),
                                         M1_abs=float(np.linalg.norm(M1)), length_m=L)
        out[wlab] = rows
    return out


def min_circle(P):
    """Smallest enclosing circle of a few 2-D points (brute force over pairs and triples)."""
    P = np.asarray(P, float)
    best = None

    def ok(c, R):
        return np.all(np.linalg.norm(P-c, axis=1) <= R*(1+1e-12)+1e-15)
    n = len(P)
    for i in range(n):
        for j in range(i+1, n):
            c = (P[i]+P[j])/2
            R = np.linalg.norm(P[i]-c)
            if ok(c, R) and (best is None or R < best[1]):
                best = (c, R)
            for k in range(j+1, n):
                a, b_, cc = P[i], P[j], P[k]
                d = 2*(a[0]*(b_[1]-cc[1])+b_[0]*(cc[1]-a[1])+cc[0]*(a[1]-b_[1]))
                if abs(d) < 1e-300:
                    continue
                ux = ((a@a)*(b_[1]-cc[1])+(b_@b_)*(cc[1]-a[1])+(cc@cc)*(a[1]-b_[1]))/d
                uy = ((a@a)*(cc[0]-b_[0])+(b_@b_)*(a[0]-cc[0])+(cc@cc)*(b_[0]-a[0]))/d
                c3 = np.array([ux, uy])
                R3 = np.linalg.norm(a-c3)
                if ok(c3, R3) and (best is None or R3 < best[1]):
                    best = (c3, R3)
    if best is None:
        return P[0], 0.
    return best


def thin_string(sn, sw, ax, beta, segs, total):
    """Y'' = -beta kappa/(6 b^1.5) round the circuit in Bishop components (leg labels), periodic with common A + B s.
    Returns per-return forced shift and slope, best matching (min enclosing circle of the leg offsets), tilt, edge
    displacement of the uniform matching, in-turn excursion and the steering fields."""
    k = np.stack([ax["k1"], ax["k2"]])
    b = ax["b"]
    S = -beta*k/(6*b**1.5)
    I0 = np.cumsum(sw*S, axis=1)
    I1 = np.cumsum(sw*sn*S, axis=1)
    Yp = sn*I0-I1
    YL = total*I0[:, -1]-I1[:, -1]
    B = -YL/total
    out = dict(beta_leg=beta, Yp_end_m=YL.tolist(), slope_end=I0[:, -1].tolist(), B_homogeneous=B.tolist())
    rets = {}
    for bend in (1, 2):
        idx = [i for i, sg in enumerate(segs) if sg.get("bend") == bend]
        m = np.isin(ax["seg"], idx)
        s0 = segs[idx[0]]["s0"]
        L = sum(segs[i]["L"] for i in idx)
        se = s0+L
        dY = (sw*(se-sn)*S*m).sum(1)
        dYp = (sw*S*m).sum(1)
        # local cancellation: correction slope = -(I0(s) - I0(start)) through the return (physical slope / sqrt b)
        i_start = np.argmax(m)
        base0 = I0[:, i_start-1] if i_start > 0 else np.zeros(2)
        base_y = Yp[:, i_start-1] if i_start > 0 else np.zeros(2)
        base_s = sn[i_start-1] if i_start > 0 else 0.
        slope = I0[:, m]-base0[:, None]
        exc = Yp[:, m]-base_y[:, None]-base0[:, None]*(sn[m]-base_s)
        bt = float(b[m].max())
        rets[f"return{bend}"] = dict(shift_m=dY.tolist(), shift_abs_m=float(np.linalg.norm(dY)),
                                     shift_over_a=float(np.linalg.norm(dY)/A), slope_change=dYp.tolist(),
                                     length_m=L, b_turn=bt,
                                     max_in_turn_excursion_physical_m=float(np.linalg.norm(exc, axis=0).max()/math.sqrt(bt)),
                                     steering_local_cancellation_peak_T=float(B_L*bt*np.linalg.norm(slope, axis=0).max()
                                                                              / math.sqrt(bt)),
                                     steering_constant_tilt_over_return_T=float(B_L*bt*np.linalg.norm(dY)/math.sqrt(bt)/L),
                                     steering_constant_tilt_over_leg_3T_T=float(B_L*np.linalg.norm(dY)/r12.LEG))
    out["returns"] = rets
    legs = {}
    pts = []
    for i, sg in enumerate(segs):
        if sg["kind"] != "leg":
            continue
        m = ax["seg"] == i
        Y = Yp[:, m]+B[:, None]*sn[m]
        legs[sg["name"]] = Y
        pts += [Y[:, 0], Y[:, -1]]
    c, R = min_circle(np.array(pts))
    Acon = -c
    off = {k_: float(np.linalg.norm(Y+Acon[:, None], axis=0).max()) for k_, Y in legs.items()}
    nocorr = {k_: float(np.linalg.norm(Y, axis=0).max()) for k_, Y in legs.items()}
    tilt = 0.
    edge = 0.
    for i, sg in enumerate(segs):
        if sg["kind"] != "leg":
            continue
        m = ax["seg"] == i
        tilt = max(tilt, float(np.linalg.norm(I0[:, m]+B[:, None], axis=0).max()))
        edge = max(edge, float(np.linalg.norm(Acon[:, None]+B[:, None]*sn[m], axis=0).max()))
    out.update(best_A_m=Acon.tolist(), best_max_leg_offset_m=float(R), best_max_leg_offset_over_a=float(R/A),
               best_leg_offsets_m=off, uncorrected_A0_leg_offsets_over_a={k_: v/A for k_, v in nocorr.items()},
               leg_tilt_rad=tilt, edge_displacement_of_uniform_matching_over_a=edge/A,
               park_uncorrected=bool(R/A > CUT_CENTRE))
    return out


# ---------------------------------------------------------------- generic return builder (three or five pulses)

class Circuit:
    """Two returns joined by the T-312 straights (16 m log-B ramps, 150 m legs). A return is a list of pulses
    ("arc", phi) (pi-turn about the body axis (cos phi, sin phi, 0) in the frame at its start, the T-312 kernel) and
    ("ins", L) (a straight insert at 12 T). Return 2 by the T-312 reflection rule with Hm = F1[:2, :2]."""

    def __init__(self, items, label):
        self.label = label
        S_end, C_end = r12.arc_int([LA])[:, 0]
        F, r = np.eye(3), np.zeros(3)
        pcs = []
        for it in items:
            if it[0] == "arc":
                ph = it[1]
                n = np.array([math.cos(ph), math.sin(ph), 0.])
                kap = np.array([math.sin(ph), -math.cos(ph)])
                pcs.append(dict(kind="arc", L=LA, F_in=F.copy(), r_in=r.copy(), n=n, kap=kap))
                r = r+F@np.array([kap[0]*S_end, kap[1]*S_end, C_end])
                F = F@r12.rot(n, math.pi)[0]
            else:
                pcs.append(dict(kind="ins", L=float(it[1]), F_in=F.copy(), r_in=r.copy()))
                r = r+it[1]*F[:, 2]
        self.D, self.F1 = r, F
        self.Hm = F[:2, :2].copy()
        self.P2 = r-r12.L_STRAIGHT*r12.E3
        self.F2 = np.column_stack([F[:, :2]@self.Hm, -F[:, 2]])
        segs, s0 = [], 0.

        def add(**kw):
            nonlocal s0
            segs.append(dict(s0=s0, **kw))
            s0 += kw["L"]

        def straight(side, start, Fr):
            t = Fr[:, 2]
            add(name=f"ramp{side}_dn", kind="ramp_dn", L=r12.RAMP, r0=start, F=Fr)
            add(name=f"leg{side}", kind="leg", L=r12.LEG, r0=start+r12.RAMP*t, F=Fr)
            add(name=f"ramp{side}_up", kind="ramp_up", L=r12.RAMP, r0=start+(r12.RAMP+r12.LEG)*t, F=Fr)
        for bend in (1, 2):
            for i, pc in enumerate(pcs):
                add(name=f"B{bend}_{pc['kind']}{i}", bend=bend, **pc)
            if bend == 1:
                straight("2", self.D, F)
        straight("1", self.P2-self.D, self.F2)
        self.segs, self.total = segs, s0
        self.return_length = sum(pc["L"] for pc in pcs)

    def frame_seg(self, sg, sr):
        sr = np.atleast_1d(np.asarray(sr, float))
        if sg["kind"] in ("leg", "ramp_up", "ramp_dn"):
            F = sg["F"]
            one = np.ones_like(sr)
            return sg["r0"][:, None]+F[:, 2][:, None]*sr[None, :], F[:, 2][:, None]*one, F[:, 0][:, None]*one, \
                F[:, 1][:, None]*one
        if sg["kind"] == "arc":
            Fb = sg["F_in"][None]@r12.rot(sg["n"], r12.theta(sr))
            S, Cc = r12.arc_int(sr)
            C1 = sg["r_in"][:, None]+sg["F_in"]@np.stack([sg["kap"][0]*S, sg["kap"][1]*S, Cc])
        else:
            Fb = np.repeat(sg["F_in"][None], len(sr), 0)
            C1 = sg["r_in"][:, None]+sg["F_in"][:, 2][:, None]*sr[None, :]
        if sg["bend"] == 1:
            return C1, Fb[:, :, 2].T, Fb[:, :, 0].T, Fb[:, :, 1].T
        E = Fb[:, :, :2]@self.Hm
        return self.P2[:, None]-C1, -Fb[:, :, 2].T, E[:, :, 0].T, E[:, :, 1].T

    def locate(self, s):
        s = np.mod(np.asarray(s, float), self.total)
        starts = np.array([sg["s0"] for sg in self.segs])
        return s, np.clip(np.searchsorted(starts, s, side="right")-1, 0, len(starts)-1)

    def frame(self, s):
        s, idx = self.locate(np.atleast_1d(s))
        n = len(s)
        C, t, e1, e2 = (np.zeros((3, n)) for _ in range(4))
        for i, sg in enumerate(self.segs):
            m = idx == i
            if m.any():
                C[:, m], t[:, m], e1[:, m], e2[:, m] = self.frame_seg(sg, s[m]-sg["s0"])
        return C, t, e1, e2

    def axis(self, s, ln_r=g2.LN_R):
        s, idx = self.locate(np.atleast_1d(s))
        out = {k: np.zeros_like(s) for k in r12.AXIS_KEYS}
        out["b"][:] = 1.
        for i, sg in enumerate(self.segs):
            m = idx == i
            if not m.any():
                continue
            sr = s[m]-sg["s0"]
            if sg["kind"] in ("ramp_up", "ramp_dn"):
                for k, v in zip(("b", "b1", "b2", "b3", "b4"), r12.ramp_b(sr, sg["kind"] == "ramp_up", ln_r)):
                    out[k][m] = v
            elif sg["kind"] in ("arc", "ins"):
                out["b"][m] = math.exp(ln_r)
                if sg["kind"] == "arc":
                    kap = sg["kap"] if sg["bend"] == 1 else -self.Hm@sg["kap"]
                    for suf, order in (("", 0), ("p", 1), ("pp", 2), ("ppp", 3)):
                        v = r12.theta(sr, order)
                        out[f"k1{suf}"][m] = kap[0]*v
                        out[f"k2{suf}"][m] = kap[1]*v
        out["seg"] = idx
        return out

    def nodes(self, panel=.25, n=16):
        br = {self.total}
        for sg in self.segs:
            br.add(sg["s0"])
            if sg["kind"] == "arc":
                for e in (0., 2*SIG, r12.L_BLOCK, LA):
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


def three_items():
    return [("arc", p) for p in r12.PHI]


def five_items():
    """Curvature directions psi (Bishop components) 144, -72, 0, 72, -144 deg: phi = psi + 90 deg; centre spacings
    d, phi d, phi d, d with d = LA (abutting supports), i.e. straight 12 T inserts (phi - 1) d between pulses 2-3, 3-4."""
    ph = [math.radians(p+90.) for p in (144., -72., 0., 72., -144.)]
    ins = (GOLD-1)*LA
    return [("arc", ph[0]), ("arc", ph[1]), ("ins", ins), ("arc", ph[2]), ("ins", ins), ("arc", ph[3]), ("arc", ph[4])]


def circuit_checks(cc):
    """Joins, return map, exit-frame structure, overlap (non-adjacent pieces), pulse cancellation identities."""
    out = dict(total_m=cc.total, return_length_m=cc.return_length, D_m=cc.D.tolist(),
               leg_separation_m=float(np.linalg.norm(cc.D[:2])))
    jp = jf = 0.
    for i, sg in enumerate(cc.segs):
        nx = cc.segs[(i+1) % len(cc.segs)]
        a = [v[:, 0] for v in cc.frame_seg(sg, [sg["L"]])]
        b = [v[:, 0] for v in cc.frame_seg(nx, [0.])]
        jp = max(jp, float(np.linalg.norm(a[0]-b[0])))
        jf = max(jf, *(float(np.linalg.norm(x-y)) for x, y in zip(a[1:], b[1:])))
    out["closure_position_m"], out["closure_frame_rad"] = jp, jf
    out["exit_frame_structure_rad"] = float(max(abs(cc.F1[2, 2]+1), np.abs(cc.F1[:2, 2]).max(),
                                                np.abs(cc.F1[2, :2]).max(), abs(np.linalg.det(cc.Hm)+1),
                                                np.abs(cc.Hm-cc.Hm.T).max()))
    out["Hm_reflection_line_deg"] = float(math.degrees(math.atan2(cc.Hm[1, 0], cc.Hm[0, 0]))/2)
    out["return_map_frame_rad"] = float(np.abs(cc.F2-np.eye(3)).max())
    # overlap: centre-line distance between pieces more than 24 m apart along the circuit, against both envelopes
    s = np.arange(0, cc.total, .5)
    C = cc.frame(s)[0]
    env = A/np.sqrt(cc.axis(s)["b"])+r12.WALL_GAP+r12.FILAMENT
    d = np.sqrt(((C[:, :, None]-C[:, None, :])**2).sum(0))
    ds = np.abs(s[:, None]-s[None, :])
    ds = np.minimum(ds, cc.total-ds)
    cl = np.where(ds > 24., d-env[:, None]-env[None, :], np.inf)
    i, j = np.unravel_index(np.argmin(cl), cl.shape)
    _, idx = cc.locate(np.array([s[i], s[j]]))
    out["min_clearance_beyond_24m_m"] = float(cl[i, j])
    out["min_clearance_at"] = [cc.segs[idx[0]]["name"], float(s[i]), cc.segs[idx[1]]["name"], float(s[j])]
    out["no_overlap"] = bool(cl[i, j] > 0)
    return out


def circuit_integrals(cc, sn, sw, ax, P):
    segs = cc.segs
    res = {}
    for lab, pick in (("return1", lambda sg: sg.get("bend") == 1), ("return2", lambda sg: sg.get("bend") == 2),
                      ("circuit", lambda sg: True)):
        sel = np.isin(ax["seg"], [i for i, sg in enumerate(segs) if pick(sg)]).astype(float)
        vec, C, parts = r12.kappa_integrals(sw, ax, sel)
        res[lab] = dict(int_kappa_over_b32=vec.tolist(), int_kappa_over_b32_abs=float(np.linalg.norm(vec)),
                        c11_minus_c22=float(C[0, 0]-C[1, 1]), c12=float(C[0, 1]), C_iso=float(np.trace(C)/2),
                        C_bends=float(np.trace(parts["bends"])/2), C_ramps=parts["ramp_by_parts"])
    res["U0_int_ds_over_b_m"] = float((sw/ax["b"]).sum())
    res["G_m3"] = -A4*res["circuit"]["C_iso"]
    res["J_MJ"] = P*res["G_m3"]/1e6
    return res


def circuit_radiation(cc, sn, sw, nprof, Te=24.):
    """The T-312 rule (3.17 MW/m (B/25 T)^1.75 tf(Te) at uniform n0, T-300 SYNC_C) on this circuit's nodes."""
    import t300_veto_check as v3
    ax = cc.axis(sn)
    kinds = np.array([cc.segs[i]["kind"] for i in ax["seg"]])
    per_m = v3.SYNC_C*(B_L*ax["b"]/25)**1.75*r12.tf_sync(Te)
    parts = {k: float((sw*per_m*np.isin(kinds, ks)).sum()) for k, ks in
             (("arcs", ("arc",)), ("inserts", ("ins",)), ("ramps", ("ramp_up", "ramp_dn")), ("legs", ("leg",)))}
    tot = sum(parts.values())
    return dict(uniform_n0_MW=parts, uniform_n0_total_MW=tot, profile_frozen_total_MW=tot*nprof,
                profile_frozen_MW={k: v*nprof for k, v in parts.items()}, profile_factor=nprof, Te_keV=Te)


def three_vs_t312():
    """Gate: the generic builder with the T-312 pulses reproduces the T-312 frame and axis."""
    cc = Circuit(three_items(), "three")
    s = np.arange(0., r12.TOTAL, .37)+.011
    a, b = cc.frame(s), r12.frame(s)
    fa, fb = cc.axis(s), r12.axis(s)
    return dict(total_diff_m=abs(cc.total-r12.TOTAL),
                frame_max_diff=float(max(np.abs(x-y).max() for x, y in zip(a, b))),
                axis_max_diff=float(max(np.abs(fa[k]-fb[k]).max() for k in r12.AXIS_KEYS)),
                seg_names_equal=[sg["name"] for sg in cc.segs] == [f"B1_arc{i}" for i in range(3)]+["ramp2_dn", "leg2",
                                 "ramp2_up"]+[f"B2_arc{i}" for i in range(3)]+["ramp1_dn", "leg1", "ramp1_up"])


# ================================================================ (iii) shaped-winding grid

def Fcap(v, order=0):
    """The T-292 smoothed step F (F' = (8/3) sin^4 pi v) and derivatives on [0, 1]."""
    tp = 2*math.pi
    if order == 0:
        return v-2*np.sin(tp*v)/(3*math.pi)+np.sin(2*tp*v)/(12*math.pi)
    if order == 1:
        return 1-4/3*np.cos(tp*v)+np.cos(2*tp*v)/3
    if order == 2:
        return 8*math.pi/3*np.sin(tp*v)-4*math.pi/3*np.sin(2*tp*v)
    if order == 3:
        return 16*math.pi**2/3*(np.cos(tp*v)-np.cos(2*tp*v))
    raise ValueError(order)


def slope_cap_ramp(L=r12.RAMP, delta=DELTA_CAP, n=64):
    """u = 1/b with u' = -S phi(s): phi rises with F over delta, is 1 inside and falls with F over the last delta.
    C per ramp = 0.75 int u'^2 ds; closed form 0.75 (0.75)^2 [L - 2 delta + 2 delta int F^2]/(L - delta)^2."""
    x, w = np.polynomial.legendre.leggauss(n)
    v, wv = (x+1)/2, w/2
    iF2 = float((wv*Fcap(v)**2).sum())
    iF = float((wv*Fcap(v)).sum())
    int_phi = L-2*delta+2*delta*iF
    int_phi2 = L-2*delta+2*delta*iF2
    du = 1-1/RM
    S = du/int_phi
    C_one = .75*S*S*int_phi2
    closed = .75*du*du*(L-2*delta+2*delta*iF2)/(L-delta)**2
    # field derivatives on a dense grid (rising ramp)
    s = np.linspace(0, L, 16001)
    phi = np.where(s < delta, Fcap(np.clip(s/delta, 0, 1)), np.where(s > L-delta, Fcap(np.clip((L-s)/delta, 0, 1)), 1.))
    dphi = np.where(s < delta, Fcap(np.clip(s/delta, 0, 1), 1)/delta,
                    np.where(s > L-delta, -Fcap(np.clip((L-s)/delta, 0, 1), 1)/delta, 0.))
    d2phi = np.where(s < delta, Fcap(np.clip(s/delta, 0, 1), 2)/delta**2,
                     np.where(s > L-delta, Fcap(np.clip((L-s)/delta, 0, 1), 2)/delta**2, 0.))
    cum = np.concatenate([[0.], np.cumsum((phi[1:]+phi[:-1])/2*np.diff(s))])
    u = 1-S*cum
    u1, u2, u3 = -S*phi, -S*dphi, -S*d2phi
    b1 = -u1/u**2
    b2 = -u2/u**2+2*u1**2/u**3
    b3 = -u3/u**2+6*u1*u2/u**3-6*u1**3/u**4
    lg = r12.ramp_b(s, True)
    return dict(L_m=L, delta_m=delta, int_F=iF, int_F2=iF2, C_per_ramp=C_one, C_four_ramps=4*C_one,
                C_four_ramps_closed_form=4*closed, u_end=float(u[-1]), b_end=float(1/u[-1]),
                max_b1_per_m=float(np.abs(b1).max()), max_b2_per_m2=float(np.abs(b2).max()),
                max_b3_per_m3=float(np.abs(b3).max()),
                logB_ramp_max_b1_b2_b3=[float(np.abs(lg[1]).max()), float(np.abs(lg[2]).max()), float(np.abs(lg[3]).max())])


def gcos(s, a, b, order):
    """Unit-area raised cosine on [a, b]: order -1 cumulative (0..1), 0 value, 1 derivative."""
    L = b-a
    x = np.clip((s-a)/L, 0., 1.)
    inside = (s > a) & (s < b)
    if order == -1:
        return x-np.sin(2*math.pi*x)/(2*math.pi)
    if order == 0:
        return np.where(inside, (1-np.cos(2*math.pi*x))/L, 0.)
    if order == 1:
        return np.where(inside, 2*math.pi*np.sin(2*math.pi*x)/L**2, 0.)
    raise ValueError(order)


def winding(sr, dq, K):
    """sigma', sigma'', sigma and c at local arc coordinate sr (scalar) for arrays dq, K (T-315 section 3 item 1):
    first half sigma' = -dq g[4,10], c = K exp(-dq) g[0,4] - K g[10,14]; mirrored with reversed signs."""
    first = sr <= LA/2
    m = sr if first else LA-sr
    s1 = -dq*gcos(m, 4., 10., 0)
    s2 = -dq*gcos(m, 4., 10., 1)
    s0 = -dq*gcos(m, 4., 10., -1)
    c = K*np.exp(-dq)*gcos(m, 0., 4., 0)-K*gcos(m, 10., 14., 0)
    if first:
        return s1, s2, s0, c
    return -s1, s2, s0, -c


def arc_breaks():
    return sorted({0., 2*SIG, 4., 10., 14., LA/2, LA-14., LA-10., LA-4., r12.L_BLOCK, LA})


def rhs(sr, y, dq, K):
    """y: (R, 3 rays, 6) = v (2), w (2), U (quadratic accumulator), Ul (linear accumulator), local arc frame."""
    kap = float(r12.theta(sr, 0))
    kp = float(r12.theta(sr, 1))
    s1, s2, _, c = winding(sr, dq, K)
    s1, s2, c = s1[:, None], s2[:, None], c[:, None]
    t = kap*s1-kp
    vx, vy, wx, wy = y[..., 0], y[..., 1], y[..., 2], y[..., 3]
    d = np.empty_like(y)
    d[..., 0] = s1*vx
    d[..., 1] = -s1*vy
    d[..., 2] = s1*wx+((3*t/4+c)*vx*vx+(t/4-c)*vy*vy)/2-2*kap*vx*(s1*vx)
    d[..., 3] = -s1*wy+(t/4-c)*vx*vy-2*kap*vx*(-s1*vy)
    d[..., 4] = (kap*kap*vx*vx-2*kap*wx-s2*(vx*vx-vy*vy)/2)/RM
    d[..., 5] = kap*vx/RM
    return d


def rot2(u):
    return np.array([[u[0], -u[1]], [u[1], u[0]]])


def tensors(y):
    """First-order matrix M (columns v(e1), v(e2)) and the quadratic tensor W (W11, W12, W22 vectors), per row."""
    M = np.stack([y[:, 0, 0:2], y[:, 1, 0:2]], axis=2)
    W11, W22 = y[:, 0, 2:4], y[:, 1, 2:4]
    W12 = y[:, 2, 2:4]-(W11+W22)/2
    return M, W11, W12, W22


EDGE_TH = np.arange(64)*2*math.pi/64
DISC = [(rf*A*math.cos(t), rf*A*math.sin(t)) for rf in (.25, .5, .75, 1.) for t in np.arange(32)*2*math.pi/32]


def edge_radius(M, W11, W12, W22):
    X1, X2 = A*np.cos(EDGE_TH), A*np.sin(EDGE_TH)
    x = np.einsum("rij,jt->rit", M, np.stack([X1, X2]))+W11[:, :, None]*X1**2+2*W12[:, :, None]*X1*X2 \
        + W22[:, :, None]*X2**2
    return np.linalg.norm(x, axis=1).max(1)


def det_ratio(M, W11, W12, W22):
    dM = M[:, 0, 0]*M[:, 1, 1]-M[:, 0, 1]*M[:, 1, 0]
    worst = np.full(len(M), np.inf)
    for X1, X2 in DISC:
        c1 = M[:, :, 0]+2*(W11*X1+W12*X2)
        c2 = M[:, :, 1]+2*(W12*X1+W22*X2)
        worst = np.minimum(worst, (c1[:, 0]*c2[:, 1]-c1[:, 1]*c2[:, 0])/dM)
    return worst


def winding_grid(rows, h=.02, record=True):
    """Propagate the three basis rays (X = e1, e2, (e1 + e2)/sqrt 2, v0 = X/sqrt b) through both returns for every
    (dq, K) row at once. Returns per-row C tensor, map residuals, prefix and partial-quadratic maxima, edge radius,
    single-valuedness, harmonic peaks and the thin-lens centroid ratio."""
    dq = np.array([r[0] for r in rows], float)
    K = np.array([r[1] for r in rows], float)
    R = len(rows)
    X0 = np.array([[1., 0.], [0., 1.], [1/math.sqrt(2), 1/math.sqrt(2)]])
    y = np.zeros((R, 3, 6))
    y[:, :, 0:2] = X0[None]/math.sqrt(RM)
    dirs = {1: [np.array([math.sin(p), -math.cos(p)]) for p in r12.PHI]}
    dirs[2] = [-r12.H@u for u in dirs[1]]
    br = arc_breaks()
    out = dict(max_edge_radius=np.zeros(R), min_det_ratio=np.full(R, np.inf), P_eff={}, P_lin={}, Q_tl_edge={},
               residual={}, centroid_mid=None)
    for bend in (1, 2):
        U0b = y[:, :, 4].copy()
        L0b = y[:, :, 5].copy()
        Pe = np.zeros(R)
        Pl = np.zeros(R)
        Qe = np.zeros(R)
        for ia, u in enumerate(dirs[bend]):
            Rm = rot2(u)
            yl = y.copy()
            yl[..., 0:2] = yl[..., 0:2]@Rm            # to local: v_loc = R^T v (row vectors times R)
            yl[..., 2:4] = yl[..., 2:4]@Rm
            for a, b in zip(br[:-1], br[1:]):
                n = max(1, int(math.ceil((b-a)/h-1e-9)))
                dh = (b-a)/n
                for k in range(n):
                    s = a+k*dh
                    k1 = rhs(s, yl, dq, K)
                    k2 = rhs(s+dh/2, yl+dh/2*k1, dq, K)
                    k3 = rhs(s+dh/2, yl+dh/2*k2, dq, K)
                    k4 = rhs(s+dh, yl+dh*k3, dq, K)
                    yl = yl+dh/6*(k1+2*k2+2*k3+k4)
                    # prefix (from the return start, Bishop basis of X) and partial quadratic, every step
                    lin = yl[:, 0:2, 5]-L0b[:, 0:2]
                    Q = yl[:, :, 4]-U0b
                    q11, q22 = Q[:, 0], Q[:, 1]
                    q12 = Q[:, 2]-(q11+q22)/2
                    qtl = np.hypot((q11-q22)/2, q12)
                    pl = np.linalg.norm(lin, axis=1)
                    Pl = np.maximum(Pl, pl)
                    Qe = np.maximum(Qe, A*qtl)
                    Pe = np.maximum(Pe, pl+A*qtl)
                    if record:
                        M, W11, W12, W22 = tensors(yl)
                        out["max_edge_radius"] = np.maximum(out["max_edge_radius"], edge_radius(M, W11, W12, W22))
                        out["min_det_ratio"] = np.minimum(out["min_det_ratio"], det_ratio(M, W11, W12, W22))
                    if bend == 1 and ia == 0 and abs(s+dh-LA/2) < 1e-9:
                        M, W11, W12, W22 = tensors(yl)
                        out["centroid_mid"] = (W11[:, 0]+W22[:, 0])*A*A/2   # theta-mean inward w_x at |X| = a
            y = yl.copy()
            y[..., 0:2] = yl[..., 0:2]@Rm.T
            y[..., 2:4] = yl[..., 2:4]@Rm.T
        out["P_eff"][bend], out["P_lin"][bend], out["Q_tl_edge"][bend] = Pe, Pl, Qe
        M, W11, W12, W22 = tensors(y)
        lin_end = np.linalg.norm(y[:, 0:2, 5]-L0b[:, 0:2], axis=1)
        # leg labels: V = sqrt(b) v, W = sqrt(b) w; theta-mean and the rest of 2 W[X, X] at |X| = a
        X1, X2 = A*np.cos(EDGE_TH), A*np.sin(EDGE_TH)
        Wx = math.sqrt(RM)*(W11[:, :, None]*X1**2+2*W12[:, :, None]*X1*X2+W22[:, :, None]*X2**2)
        mean = Wx.mean(2)
        resh = np.linalg.norm(Wx-mean[:, :, None], axis=1).max(1)
        first = np.abs(math.sqrt(RM)*M-np.eye(2)[None]).max((1, 2))
        out["residual"][bend] = dict(first_order=first, centring_over_a=np.linalg.norm(mean, axis=1)/A,
                                     reshaping_over_a=resh/A, prefix_end=lin_end)
    Q = y[:, :, 4]
    q11, q22 = Q[:, 0], Q[:, 1]
    q12 = Q[:, 2]-(q11+q22)/2
    out["C_bends_iso"] = (q11+q22)/2
    out["anisotropy"] = np.maximum(np.abs(q11-q22), np.abs(q12))
    return out


def harmonics(rows, n=8001):
    sr = np.linspace(0., LA, n)
    out = []
    for dq_, K_ in rows:
        q = s = sw_ = 0.
        for x in sr:
            s1, _, _, c = winding(x, np.array([dq_]), np.array([K_]))
            kap = float(r12.theta(x, 0))
            kp = float(r12.theta(x, 1))
            q = max(q, abs(float(s1[0])))
            s = max(s, abs(float(c[0])+(kap*float(s1[0])-kp)/4))
            sw_ = max(sw_, abs(float(c[0])+kap*float(s1[0])/4))
        out.append(dict(quadrupole_T=B_TURN*q*R_COIL, sextupole_T=B_TURN*s*R_COIL**2/2,
                        sextupole_winding_only_T=B_TURN*sw_*R_COIL**2/2))
    return out


def dbb(P, p_pk):
    pre = {f"bend{j}": dict(worst_prefix=P, end_residual=0.) for j in (1, 2)}
    return r12.currents(pre, p_pk)["edge"]["dB_over_B"]


def grid_report(p_pk, C_ramps_cap, C_ramps_logB):
    rows = [(0., 0.)]+[(d, k) for d in DQ_GRID for k in K_GRID]
    t0 = monotonic()
    base = winding_grid(rows, h=.02, record=True)
    t1 = monotonic()
    fine = winding_grid(rows, h=.01, record=False)
    t2 = monotonic()
    harm = harmonics(rows)
    thin = {}
    k0 = {d: i for i, (d, k) in enumerate(rows) if k == 0.}
    table = []
    for i, (d, k) in enumerate(rows):
        Cb = float(base["C_bends_iso"][i])
        Ct = Cb+C_ramps_cap
        P = float(max(base["P_eff"][1][i], base["P_eff"][2][i]))
        res = {j: {kk: float(v[i]) for kk, v in base["residual"][j].items()} for j in (1, 2)}
        cent = max(res[1]["centring_over_a"], res[2]["centring_over_a"])
        resh = max(res[1]["reshaping_over_a"], res[2]["reshaping_over_a"])
        Rmax = float(base["max_edge_radius"][i])
        dB = dbb(P, p_pk)
        P_lin = float(max(base["P_lin"][1][i], base["P_lin"][2][i]))
        h_ = harm[i]
        hmax = max(h_["quadrupole_T"], h_["sextupole_T"])
        ok = dict(well=Ct <= C_TARGET, centring=cent <= CUT_CENTRE, reshaping=resh <= CUT_CENTRE, dBB=dB <= DBB_MAX,
                  single_valued=bool(base["min_det_ratio"][i] > 0), wall=Rmax < WALL_TURN)
        passes = all(ok.values())
        # clearance regained at a larger winding radius: keep the 0.5 m gap and 1 m filament allowance
        rc2 = max(R_COIL, Rmax+r12.WALL_GAP+r12.FILAMENT)
        row = dict(dq=d, K=k, C_bends=Cb, C_total=Ct, C_total_logB_ramps=Cb+C_ramps_logB,
                   C_total_halved_step_diff=abs(float(fine["C_bends_iso"][i])-Cb),
                   anisotropy=float(base["anisotropy"][i]), prefix_end_max=max(res[1]["prefix_end"], res[2]["prefix_end"]),
                   first_order_residual=max(res[1]["first_order"], res[2]["first_order"]),
                   centring_over_a=cent, reshaping_over_a=resh, P_eff=P,
                   P_linear=P_lin, dB_over_B_linear_only=dbb(P_lin, p_pk),
                   aQ_traceless=float(max(base["Q_tl_edge"][1][i], base["Q_tl_edge"][2][i])),
                   dB_over_B=dB, max_edge_radius_m=Rmax, wall_m=WALL_TURN, clearance_m=WALL_TURN-Rmax,
                   min_det_ratio=float(base["min_det_ratio"][i]), **h_, harmonic_flag=bool(hmax > HARM_FLAG_T),
                   r_coil_for_clearance_m=rc2, sextupole_at_that_radius_T=h_["sextupole_T"]*(rc2/R_COIL)**2,
                   checks=ok, passes_rejection_rule=passes, passes_with_5T_harmonic=bool(passes and hmax <= HARM_FLAG_T))
        if k > 0 and base["centroid_mid"] is not None:
            meas = float(base["centroid_mid"][i]-base["centroid_mid"][k0[d]])/k
            est = (A/math.sqrt(RM))**2*math.sinh(2*d)/2
            row["inward_shift_per_K_m2"] = meas
            row["thin_lens_per_K_m2"] = est
            row["ratio_to_thin_lens"] = meas/est
            thin[f"{d}|{k}"] = meas/est
        table.append(row)
    return dict(rows=table, seconds=dict(base=t1-t0, halved=t2-t1), steps=dict(base_h_m=.02, halved_h_m=.01),
                r_coil_m=R_COIL, wall_m=WALL_TURN, thin_lens_ratios=thin)


# ================================================================ run

def run():
    t0 = monotonic()
    bl = baseline()
    p_pk, n_pk = bl["p_pk"], bl["n_pk"]
    P = 2*p_pk
    res = dict(test="T-318", note=str(NOTE.relative_to(ROOT)),
               code={HERE.name: digest(HERE.read_bytes()),
                     "t312_return_geometry.py": digest((SCRIPTS/"t312_return_geometry.py").read_bytes()),
                     "t292_geometry.py": digest((SCRIPTS/"t292_geometry.py").read_bytes())},
               inputs={"findings/t312_return_geometry.json": bl["digest"]},
               parameters=dict(a_m=A, p_pk_Pa=p_pk, n_pk=n_pk, P_Pa=P, beta_leg_pk=beta_leg(p_pk), r_coil_m=R_COIL,
                               wall_turn_m=WALL_TURN, cut_centre_over_a=CUT_CENTRE, C_target=C_TARGET))
    sn, sw = r12.axis_nodes()
    ax = r12.axis(sn)
    segs = r12.geometry()["segs"]
    # (i)
    debt = debt_rows(sn, sw, ax, P)
    dfl = direct_fieldline()
    cmp_ = {}
    for name, v in dfl["extrapolated"].items():
        G = debt[name]["G_m3"]
        cmp_[name] = dict(G_formula_m3=G, G_fieldline_m3=v, rel_diff=(v-G)/G if abs(G) > 1e-12 else None,
                          abs_diff_m3=v-G)
    for grp in ("legs", "four_ramps", "six_semicircles", "total"):
        names = {"legs": ["leg1", "leg2"], "four_ramps": ["ramp1_dn", "ramp1_up", "ramp2_dn", "ramp2_up"],
                 "six_semicircles": [f"B{j}_arc{i}" for j in (1, 2) for i in range(3)],
                 "total": [sg["name"] for sg in segs]}[grp]
        v = sum(dfl["extrapolated"][n] for n in names)
        G = debt[grp]["G_m3"]
        cmp_[grp] = dict(G_formula_m3=G, G_fieldline_m3=v, rel_diff=(v-G)/G if abs(G) > 1e-12 else None,
                         abs_diff_m3=v-G)
    worst = max(abs(c["rel_diff"]) for k, c in cmp_.items() if c["rel_diff"] is not None and abs(c["G_formula_m3"]) > 1e-3)
    res["debt"] = dict(rows=debt, fieldline=dfl, compare=cmp_, worst_rel_diff=worst, within_2pc=bool(worst < .02),
                       rulers=rulers(debt["total"]["C_iso_per_m"], p_pk, n_pk, sn, sw, ax, bl["V0"], bl["gamma_proxy"]))
    # (ii)
    res["moments_three"] = moments(sn, sw, ax)
    res["thin_string_three"] = {str(fr): thin_string(sn, sw, ax, fr*beta_leg(p_pk), segs, r12.TOTAL)
                                for fr in (0., .5, 1.)}
    res["builder_gate"] = three_vs_t312()
    c5 = Circuit(five_items(), "five")
    sn5, sw5 = c5.nodes()
    ax5 = c5.axis(sn5)
    res["five"] = dict(checks=circuit_checks(c5), integrals=circuit_integrals(c5, sn5, sw5, ax5, P),
                       moments=moments(sn5, sw5, ax5, seg_list=c5.segs),
                       thin_string={str(fr): thin_string(sn5, sw5, ax5, fr*beta_leg(p_pk), c5.segs, c5.total)
                                    for fr in (.5, 1.)},
                       radiation=circuit_radiation(c5, sn5, sw5, bl["profile_factor"]),
                       roots=dict(sum_e_i_psi=float(abs(sum(np.exp(1j*np.radians([144, -72, 0, 72, -144]))))),
                                  sum_e_2i_psi=float(abs(sum(np.exp(2j*np.radians([144, -72, 0, 72, -144])))))))
    c3 = Circuit(three_items(), "three")
    res["three_radiation"] = circuit_radiation(c3, sn, sw, bl["profile_factor"])
    res["three_integrals"] = circuit_integrals(c3, sn, sw, ax, P)
    # (iii)
    cap = slope_cap_ramp()
    res["slope_cap_ramp"] = cap
    C_logB = debt["four_ramps"]["C_ramps_by_parts_per_m"]
    res["grid"] = grid_report(p_pk, cap["C_four_ramps"], C_logB)
    rnd = res["grid"]["rows"][0]
    res["grid_verification"] = dict(
        round_C_bends=rnd["C_bends"], t312_C_bends=debt["six_semicircles"]["C_bends_per_m"],
        round_C_diff=abs(rnd["C_bends"]-debt["six_semicircles"]["C_bends_per_m"]),
        round_C_within_1e_3=bool(abs(rnd["C_bends"]-debt["six_semicircles"]["C_bends_per_m"]) < 1e-3),
        round_dBB_linear=rnd["dB_over_B_linear_only"], round_dBB_with_m2=rnd["dB_over_B"], t312_dBB=bl["dBB_npk"],
        halved_step_max_C_diff=max(r["C_total_halved_step_diff"] for r in res["grid"]["rows"]),
        angular_cancellation_max=max(r["anisotropy"] for r in res["grid"]["rows"]),
        angular_cancellation_below_1e_6=bool(max(r["anisotropy"] for r in res["grid"]["rows"]) < 1e-6),
        prefix_end_max=max(r["prefix_end_max"] for r in res["grid"]["rows"]))
    rows = res["grid"]["rows"][1:]
    passing = [r for r in rows if r["passes_rejection_rule"]]
    best = min(rows, key=lambda r: r["C_total"])
    cheapest = min(passing, key=lambda r: max(r["quadrupole_T"], r["sextupole_T"])) if passing else None
    res["grid_verdict"] = dict(best_C_row=best, cheapest_passing_row=cheapest, n_passing=len(passing),
                               n_passing_with_5T=sum(r["passes_with_5T_harmonic"] for r in rows),
                               n_reaching_well=sum(r["checks"]["well"] for r in rows))
    ts = res["thin_string_three"]["1.0"]
    res["cuts"] = dict(debt_recovered_within_2pc=res["debt"]["within_2pc"],
                       uncorrected_best_leg_offset_over_a=ts["best_max_leg_offset_over_a"],
                       park_uncorrected=ts["park_uncorrected"],
                       five_best_leg_offset_over_a=res["five"]["thin_string"]["1.0"]["best_max_leg_offset_over_a"],
                       winding_rows_passing=len(passing))
    res["seconds"] = monotonic()-t0
    data = encode(res)
    for p in (OUT, BACKUP/OUT.name):
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(data)
        if digest(p.read_bytes()) != digest(data):
            raise ValueError(f"readback {p}")
    print(json.dumps(dict(cuts=res["cuts"], verification=res["grid_verification"], seconds=res["seconds"]),
                     indent=1, default=float), flush=True)
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("run",))
    ap.parse_args()
    return run()


if __name__ == "__main__":
    raise SystemExit(main())
