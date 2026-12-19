"""T-353 · Guarded, deliberately empty bends (Council 18 kill round G · 07, G · 07 follow) and the B5 / C3
transit-map ash ideas (G · 14).

Specification: notes/council18_kill_round.md rows G · 07, G · 07 follow and G · 14 (lines 86-88), verdict rows 07
and 14 (lines 52, 59), §3 preamble (line 75); seat A entry 2 (notes/council18_seat_A.md lines 29-46), seat B
entry 5 (notes/council18_seat_B.md lines 78-90), seat C rank 3; the chair's T-353 brief.

Part 1 (CPU). Two hosts, each with 25 T guards on 2 m straight plateaus and the bend at B_bend = 7.5 / 10 / 12 /
15 T between them (8 m up-ramp from the leg, 2 m plateau, 6 m down-ramp, T-292's ramp form, as T-347):
  * T-312 return: the T-312 centreline and 3 T legs; the 16 m ramp space is split 8 + 2 + 6 m, so the legs keep
    their 150 m; the three semicircles sit at B_bend.
  * T-292 centreline: the T-347 profile (3 T legs, b(s) only), T-292's flux (a 0.504 m at 5 T).
Flux radius, ramps and the 3 GW normalisation are recomputed. The T-318 thin string is run with the local
curvature drive weighted by W = F + u (1 - F), F = 1 - (3q + q^3)/4, q = sqrt(1 - B/25 T), where u is the
(p_par + p_perp)/2-weighted refill of the pocket (trapped between the guards). The anisotropic-stress check, the
passing and trapped current moments, the per-return current jump and the periodic solvability are reported.
The refill the plasma produces comes from a bounce-averaged Lorentz pitch-diffusion boundary layer in the pocket
(Dirichlet f = 1 at the trapped-passing boundary, bounce integrals over the flat bend and both 6 m down-ramps),
with a sink that is either the pocket's own bounce-averaged curvature drift (T-292 centreline) or an adjustable
uniform rate (the T-312 return, whose trapped orbits are drift-closed per return), and charge-matched exhaust
(the electron sink is set so the electron flux equals the ion flux). The alpha side is read from T-347.

Part 3 (CPU). Transit map: for a passing particle of speed v and leg pitch xi, the circuit transit time T(xi) and
the complex kick C = (v / 2 Omega_leg) sum ds kappa (1 + xi_s^2) / (sqrt(b) xi_s) exp(-i Omega_E t(s)) (leg-label
radial step per circuit, phases of the E x B rotation); D(xi) = |C|^2/(4T) sinh(g)/(cosh(g) - cos(Omega_E T)),
g = g0 + pitch-scattering phase diffusion. The amplitude, g0 and a flat background are fitted to the T-344
helium curve at 140 kV/m and checked at 120 and 160 kV/m; the hosts (B5: T-312 return; C3: T-292 centreline with
connector/leg field ratio 1.3 and 1.5) are then convolved with T-344's slowing-down first passage.

Modes (Rule W launcher, CPU slot): part1, part3.
"""
import argparse
import json
import math
import sys
from pathlib import Path
from time import monotonic

import numpy as np
from scipy.special import erf

SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
from c17_batches import ROOT, MIRROR, digest, encode  # noqa: E402
import t292_geometry as g2  # noqa: E402
import t312_return_geometry as r12  # noqa: E402
import t318_return_centring as t18  # noqa: E402
import t347_straight_throat as t47  # noqa: E402
import t276_alpha as ta  # noqa: E402

HERE = Path(__file__).resolve()
OUT = ROOT/"findings/t353_guarded_bends.json"
BACKUP = MIRROR/"t353"
CACHE = ROOT/"logs/t353"
T347_JSON = ROOT/"findings/t347_straight_throat.json"
T344_JSON = ROOT/"findings/t344_ash_sieve.json"
T318_JSON = ROOT/"findings/t318_return_centring.json"
T312_JSON = ROOT/"findings/t312_return_geometry.json"

B_G = 25.                                  # guard field (T)
B_BENDS = (7.5, 10., 12., 15.)
L_UP, L_PLAT, L_DN = t47.L_UP, t47.L_PLAT, t47.L_DN     # 8 + 2 + 6 m (T-347)
CUT_OFFSET, CUT_RESID, CUT_MW = .1, .01, 100.
U_GRID = (0., .02, .04, .1, .2, .5, 1.)
DESK = {"12": .094, "10": .102}            # the kill round's hand values (UNCHECKED there)
BETA_T318 = 2*r12.MU0*json.loads(T312_JSON.read_bytes())["normalisation"]["p_pk_Pa"]/r12.B_L**2   # T-318 beta_leg
EXIT_FRAC = 8/(3*math.pi)                  # mean distance to the edge along a fixed direction in a disc, / a

AMU, QE, EPS0, ME = ta.AMU, ta.E_CH, ta.EPS0, ta.M_E*ta.AMU
LNL, TKEV = ta.LNL, ta.T_KEV
MASS = {"D": r12.SPECIES["D"][0]*AMU, "T": r12.SPECIES["T"][0]*AMU, "e": ME, "He": ta.M_ALPHA*AMU}
CHARGE = {"D": 1, "T": 1, "e": -1, "He": 2}
EPS_GRID = np.geomspace(.02, 25., 48)       # E / T for the Maxwellian
NXI = 600
SIGMA_SCAN = np.geomspace(1e-1, 1e7, 81)   # adjustable ion sink rate (1/s), T-312 return
MULT_SCAN = np.geomspace(1e-6, 1e3, 46)    # multiplier on the natural drift sink, T-292 centreline


# ================================================================ profiles and axes

def b_rel_312(bend_t):
    """(b_bend, b_guard) relative to the 3 T leg."""
    return bend_t/r12.B_L, B_G/r12.B_L


def axis_312(sn, bend_t=None):
    """T-312 axis; with bend_t the 16 m ramps become 8 m up (3 -> 25 T), 2 m at 25 T, 6 m down to bend_t and the
    arcs sit at bend_t. b relative to 3 T; curvature untouched."""
    ax = r12.axis(sn)
    if bend_t is None:
        return ax
    ax = {k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in ax.items()}
    bb, bg = b_rel_312(bend_t)
    segs = r12.geometry()["segs"]
    s_, idx = r12.locate(sn)
    keys = ("b", "b1", "b2", "b3", "b4")

    def put(m, sr, L, amp, rising, base):
        if m.any():
            for k, v in zip(keys, t47.ramp(sr[m], L, amp, rising, base)):
                ax[k][m] = v
    for i, sg in enumerate(segs):
        m = idx == i
        if not m.any():
            continue
        sr = s_-sg["s0"]
        if sg["kind"] == "arc":
            ax["b"][m] = bb
            for k in keys[1:]:
                ax[k][m] = 0.
        elif sg["kind"] == "ramp_up":                       # leg -> turn
            put(m & (sr < L_UP), sr, L_UP, math.log(bg), True, 1.)
            mp = m & (sr >= L_UP) & (sr < L_UP+L_PLAT)
            ax["b"][mp] = bg
            for k in keys[1:]:
                ax[k][mp] = 0.
            put(m & (sr >= L_UP+L_PLAT), sr-(L_UP+L_PLAT), L_DN, math.log(bg/bb), False, bb)
        elif sg["kind"] == "ramp_dn":                       # turn -> leg
            put(m & (sr < L_DN), sr, L_DN, math.log(bg/bb), True, bb)
            mp = m & (sr >= L_DN) & (sr < L_DN+L_PLAT)
            ax["b"][mp] = bg
            for k in keys[1:]:
                ax[k][mp] = 0.
            put(m & (sr >= L_DN+L_PLAT), sr-(L_DN+L_PLAT), L_UP, math.log(bg), False, 1.)
    return ax


def pockets_312(sn):
    """Masks of the two pockets (between the plateaus): bend 1 = end of ramp1_up, B1 arcs, start of ramp2_dn."""
    g = r12.geometry()
    by = {sg["name"]: sg for sg in g["segs"]}
    tot = g["total"]
    s = np.mod(sn, tot)
    out = []
    for up, dn in (("ramp1_up", "ramp2_dn"), ("ramp2_up", "ramp1_dn")):
        lo = by[up]["s0"]+L_UP+L_PLAT
        hi = by[dn]["s0"]+L_DN
        out.append(((s >= lo) & (s < hi)) if lo < hi else ((s >= lo) | (s < hi)))
    return out


def legs_312(sn):
    segs = r12.geometry()["segs"]
    _, idx = r12.locate(sn)
    return [idx == i for i, sg in enumerate(segs) if sg["kind"] == "leg"]


def flat_312(sn):
    segs = r12.geometry()["segs"]
    _, idx = r12.locate(sn)
    return np.isin(idx, [i for i, sg in enumerate(segs) if sg["kind"] == "arc"])


def host_312(bend_t):
    sn, sw = r12.axis_nodes()
    ax = axis_312(sn, bend_t)
    bl, bg = (r12.RM, None) if bend_t is None else b_rel_312(bend_t)
    return dict(name="t312", sn=sn, sw=sw, b=ax["b"], k=ax["k1"]+1j*ax["k2"], ax=ax, total=r12.TOTAL,
                legs=legs_312(sn), pockets=pockets_312(sn), flat=flat_312(sn), b_bend=bl, b_guard=bg,
                a_leg=r12.A_PL, B_leg=r12.B_L, L_flat=r12.LB, wall_gap=r12.WALL_GAP)


def host_292(bend_t):
    """T-292 centreline with the T-347 profile (3 T legs); b re-referred to the 3 T leg."""
    p = t47.profile(bend_t)
    sn, sw = g2.axis_nodes()
    ax = t47.make_axis(p)(sn)
    bl = p["b_leg"]
    lay = t47.layout(p)
    pk, fl = [], []
    for a0, a1, a2, a3, c3, c2, c1, c0 in lay.values():
        pk.append((sn >= a2) & (sn < c2))
        fl.append((sn >= a3) & (sn < c3))
    pl = t47.place(p, sn)
    legs = runs(pl == 0)
    L_flat = float(np.mean([c3-a3 for a0, a1, a2, a3, c3, c2, c1, c0 in lay.values()]))
    return dict(name="t292", sn=sn, sw=sw, b=ax["b"]/bl, k=ax["k1"]+1j*ax["k2"], ax=ax, total=g2.geometry()["total"],
                legs=legs, pockets=pk, flat=fl[0] | fl[1], b_bend=p["b_c"]/bl, b_guard=p["b_pk"]/bl,
                a_leg=t47.A/math.sqrt(bl), B_leg=g2.BL*bl, L_flat=L_flat, wall_gap=None, profile=p)


def runs(mask):
    """Contiguous runs of a boolean mask (nodes sorted in s) as separate masks."""
    idx = np.flatnonzero(mask)
    if idx.size == 0:
        return []
    cut = np.flatnonzero(np.diff(idx) > 1)
    out = []
    for a, b in zip(np.r_[0, cut+1], np.r_[cut, idx.size-1]):
        m = np.zeros_like(mask)
        m[idx[a]:idx[b]+1] = True
        out.append(m)
    return out


# ================================================================ pressure weights

def q_of(b, bg):
    """Minimum passing pitch cosine at field b below the guard (0 at or above it)."""
    return np.sqrt(np.clip(1-np.asarray(b, float)/bg, 0., None))


def F_of(q):
    """Passing share of (p_par + p_perp)/2 for an isotropic leg population truncated at |xi| >= q."""
    q = np.asarray(q, float)
    return 1-(3*q+q**3)/4


def pitch_moments(q, n=4001):
    """Passing shares of density, p_par, p_perp and (p_par + p_perp)/2 by pitch quadrature (gate on F)."""
    xi = np.linspace(q, 1., n)
    w = np.full(n, (1-q)/(n-1))
    w[0] *= .5
    w[-1] *= .5
    dens = w.sum()
    ppar = 3*(w*xi*xi).sum()
    pperp = 1.5*(w*(1-xi*xi)).sum()
    return dict(density=dens, p_par=ppar, p_perp=pperp, curvature=(ppar+pperp)/2)


def cgl_check(h, nds=2001):
    """Parallel force balance dp_par/ds = (p_par - p_perp) d ln b/ds for the passing-only population along a pocket
    down-ramp (analytic passing moments at each s), relative residual."""
    bb, bg = h["b_bend"], h["b_guard"]
    s = np.linspace(0., L_DN, nds)
    b = t47.ramp(s, L_DN, math.log(bg/bb), True, bb)[0]
    q = q_of(b, bg)
    # passing population at s: xi_s in [q(s), 1] with the leg normalisation (isotropic, so f = 1 on passing)
    ppar = 1-q**3
    pperp = 1.5*(1-q)-(1-q**3)/2
    dppar = np.gradient(ppar, s)
    rhs = (ppar-pperp)*np.gradient(np.log(b), s)
    sl = slice(5, -5)
    return dict(max_abs_residual=float(np.abs(dppar-rhs)[sl].max()), scale=float(np.abs(dppar)[sl].max()),
                relative=float(np.abs(dppar-rhs)[sl].max()/np.abs(dppar)[sl].max()))


# ================================================================ thin string (generic, gated on T-318)

def thin_string(h, W, beta):
    """Y'' = -beta W kappa/(6 b^1.5) round the circuit (leg labels, b relative to the leg), periodic with A + B s;
    best matching = smallest circle enclosing the leg end offsets (T-318's construction)."""
    sn, sw, b = h["sn"], h["sw"], h["b"]
    k = np.stack([h["k"].real, h["k"].imag])
    S = -beta*W*k/(6*b**1.5)
    I0 = np.cumsum(sw*S, axis=1)
    I1 = np.cumsum(sw*sn*S, axis=1)
    Yp = sn*I0-I1
    tot = h["total"]
    YL = tot*I0[:, -1]-I1[:, -1]
    B = -YL/tot
    pts = []
    for m in h["legs"]:
        Y = Yp[:, m]+B[:, None]*sn[m]
        pts += [Y[:, 0], Y[:, -1]]
    c, R = t18.min_circle(np.array(pts))
    return dict(best_offset_m=float(R), best_offset_over_a=float(R/h["a_leg"]), slope_end=I0[:, -1].tolist())


def weight(h, u):
    """W(s) = F(q(s)) + u (1 - F(q(s))) inside the pockets, 1 elsewhere."""
    W = np.ones_like(h["b"])
    if h["b_guard"] is None:
        return W
    q = q_of(h["b"], h["b_guard"])
    pk = h["pockets"][0] | h["pockets"][1]
    F = F_of(q)
    W[pk] = F[pk]+u*(1-F[pk])
    return W


def moments_closure(h, u, p_pk):
    """Passing and trapped current sources int W kappa/b^1.5 ds: per pocket, per circuit; closure residuals against
    the unsigned moments; per-return current jump (leg-referred j_par at a/2 and a, T-312's formula)."""
    sn, sw, b, k = h["sn"], h["sw"], h["b"], h["k"]
    if h["b_guard"] is None:
        F = np.ones_like(b)
    else:
        F = np.where(h["pockets"][0] | h["pockets"][1], F_of(q_of(b, h["b_guard"])), 1.)
    Wp, Wt = F, u*(1-F)
    src_p, src_t, uns = sw*Wp*k/b**1.5, sw*Wt*k/b**1.5, sw*(Wp+Wt)*np.abs(k)/b**1.5
    out = dict(pockets=[])
    for m in h["pockets"]:
        jp, jt, un = complex(src_p[m].sum()), complex(src_t[m].sum()), float(uns[m].sum())
        jump = abs(jp+jt)
        cur = {}
        for lab, r in (("half_radius", h["a_leg"]/2), ("edge", h["a_leg"])):
            dp = 4*p_pk*r**3/h["a_leg"]**4
            cur[lab] = 2*jump*dp/h["B_leg"]/1e6
        out["pockets"].append(dict(passing_abs=abs(jp), trapped_abs=abs(jt), unsigned=un, jump_abs=jump,
                                   trapped_residual=abs(jt)/un if un > 0 else 0., j_par_leg_MA_m2=cur))
    cp, ct, cu = complex(src_p.sum()), complex(src_t.sum()), float(uns.sum())
    out.update(circuit_passing_abs=abs(cp), circuit_trapped_abs=abs(ct), circuit_unsigned=cu,
               passing_residual=abs(cp)/cu, total_residual=abs(cp+ct)/cu,
               trapped_residual=max(p["trapped_residual"] for p in out["pockets"]))
    return out


# ================================================================ normalisation (3 GW ruler)

def vlead(h, nu=None):
    """int nu(s)^2 ds / b (leg units): the leading-order volume / (pi a_leg^2) weighted by the density squared."""
    nu = np.ones_like(h["b"]) if nu is None else nu
    return float((h["sw"]*nu*nu/h["b"]).sum())


def density_fraction(h, u_n):
    """nu(s) = 1 - q(s) (1 - u_n) inside the pockets (density share kept), 1 elsewhere."""
    nu = np.ones_like(h["b"])
    if h["b_guard"] is None:
        return nu
    q = q_of(h["b"], h["b_guard"])
    pk = h["pockets"][0] | h["pockets"][1]
    nu[pk] = 1-q[pk]*(1-u_n)
    return nu


def baselines():
    d312 = json.loads(T312_JSON.read_bytes())["normalisation"]
    h0 = host_312(None)
    h92 = dict(sn=g2.axis_nodes()[0], sw=g2.axis_nodes()[1], b=g2.axis(g2.axis_nodes()[0])["b"])
    return dict(n_pk_312=d312["n_pk"], p_pk_312=d312["p_pk_Pa"], n_pk_lead_312=d312["n_pk_leading"],
                V0_312=vlead(h0), V0_292=vlead(h92), p_pk_292=g2.P_PK)


def normalise(h, base, u_n):
    """p_pk at 3 GW for this host: n_pk scales as V_lead^-1/2 against the host's own baseline."""
    nu = density_fraction(h, u_n)
    V = vlead(h, nu)
    if h["name"] == "t312":
        n_pk = base["n_pk_312"]*math.sqrt(base["V0_312"]/V)
        p_pk = r12.P_PK0*n_pk/r12.N0
    else:
        # T-292's own volume is in 5 T leg units: re-refer this host's b (3 T units) to 5 T: ds/b5 = ds b_leg/b3
        V5 = V/(t47.B_LEG_T/g2.BL)
        p_pk = base["p_pk_292"]*math.sqrt(base["V0_292"]/V5)
        n_pk = r12.N0*p_pk/r12.P_PK0
    beta = 2*r12.MU0*p_pk/h["B_leg"]**2
    return dict(V_lead=V, n_pk=n_pk, p_pk_Pa=p_pk, beta_leg=beta)


# ================================================================ pocket bounce integrals

def ramp_b(s, h):
    return t47.ramp(np.asarray(s, float), L_DN, math.log(h["b_guard"]/h["b_bend"]), True, h["b_bend"])[0]


def bounce_tables(h, xi, nw=48):
    """For bend pitch cosines xi in (0, q): lambda, T_b = int ds/xi_s and I = int xi_s/b ds over one pass of the
    pocket (flat bend plus both 6 m down-ramps to the turning points), by w-substitution at the turning point."""
    bb, bg = h["b_bend"], h["b_guard"]
    lam = (1-xi*xi)/bb
    btp = 1/lam                                                # field at the turning point
    lo, hi = np.zeros_like(xi), np.full_like(xi, L_DN)
    for _ in range(80):
        mid = .5*(lo+hi)
        up = ramp_b(mid, h) < btp
        lo, hi = np.where(up, mid, lo), np.where(up, hi, mid)
    st = .5*(lo+hi)
    x, w = np.polynomial.legendre.leggauss(nw)
    W = np.sqrt(st)
    wq = .5*(x+1)[None, :]*W[:, None]                          # w in (0, sqrt(st))
    ww = .5*w[None, :]*W[:, None]
    s = st[:, None]-wq*wq
    b = ramp_b(s, h)
    xs = np.sqrt(np.clip(1-lam[:, None]*b, 0., None))
    # ds = 2 w dw; integrand of int ds/xi_s regular as 2 w / xi_s -> 2/sqrt(lam b')
    with np.errstate(divide="ignore", invalid="ignore"):
        tb_r = np.where(xs > 0, 2*wq/xs, 0.)
    tb_r = np.nan_to_num(tb_r)
    Tb_ramp = (ww*tb_r).sum(1)
    I_ramp = (ww*2*wq*xs/b).sum(1)
    L = h["L_flat"]
    Tb = L/xi+2*Tb_ramp
    I = L*xi/bb+2*I_ramp
    return dict(lam=lam, Tb=Tb, I=I, s_turn=st, Tb_ramp=Tb_ramp, I_ramp=I_ramp)


def xi_grid(q, n=NXI):
    """Cell faces clustered at the trapped-passing boundary xi = q (boundary layer) and centres."""
    eta = np.linspace(0., 1., n+1)
    faces = q*np.sin(.5*math.pi*eta)
    cen = .5*(faces[1:]+faces[:-1])
    return faces, cen


def pocket_coeffs(h, n=NXI):
    """a(xi)/nu = b_c lam I / xi at faces, c(xi) = 2 xi T_b / b_c at centres (see module text)."""
    q = math.sqrt(1-h["b_bend"]/h["b_guard"])
    faces, cen = xi_grid(q, n)
    f_in = faces[1:-1]
    tf = bounce_tables(h, f_in)
    tc = bounce_tables(h, cen)
    a_over_nu = h["b_bend"]*tf["lam"]*tf["I"]/f_in
    a0 = h["L_flat"]*1/h["b_bend"]                              # xi -> 0 limit (flux zero there anyway)
    c = 2*cen*tc["Tb"]/h["b_bend"]
    # natural drift: |<v_d>| / (v^2/(2 Omega_leg)) = (1 + xi^2) |K| / (sqrt(b_c) xi T_b)
    drift = (1+cen*cen)/(math.sqrt(h["b_bend"])*cen*tc["Tb"])
    return dict(q=q, faces=faces, cen=cen, dxi=np.diff(faces), a_over_nu=np.r_[a0, a_over_nu], c=c, drift=drift,
                Tb=tc["Tb"], lam=tc["lam"])


def thomas(lo, di, up, rhs):
    """Batched tridiagonal solve along the last axis (lo[..., 0] and up[..., -1] unused)."""
    n = di.shape[-1]
    cp = np.empty_like(di)
    dp = np.empty_like(rhs)
    cp[..., 0] = up[..., 0]/di[..., 0]
    dp[..., 0] = rhs[..., 0]/di[..., 0]
    for i in range(1, n):
        m = di[..., i]-lo[..., i]*cp[..., i-1]
        cp[..., i] = up[..., i]/m if i < n-1 else 0.
        dp[..., i] = (rhs[..., i]-lo[..., i]*dp[..., i-1])/m
    x = np.empty_like(rhs)
    x[..., -1] = dp[..., -1]
    for i in range(n-2, -1, -1):
        x[..., i] = dp[..., i]-cp[..., i]*x[..., i+1]
    return x


def solve_pocket(pc, nu, sig):
    """Steady d/dxi(a df/dxi) = c sig f, f(q) = 1, zero flux at xi = 0. nu: (B,) deflection rates; sig: (B, N)
    sink rates. Returns f (B, N), the boundary flux and the sink total (both in xi-units, per unit nu-free)."""
    faces, cen, dxi = pc["faces"], pc["cen"], pc["dxi"]
    n = len(cen)
    a = nu[:, None]*pc["a_over_nu"][None, :]                       # (B, n) faces 0..n-1 (face n is the boundary)
    hc = np.diff(cen)                                              # centre spacings (n-1)
    # face i (between centre i-1 and i) for i = 1..n-1 uses a[:, i]; face 0 flux zero; face n Dirichlet
    gl = np.zeros_like(a)
    gl[:, 1:] = a[:, 1:]/hc[None, :]
    gr = np.zeros_like(a)
    gr[:, :-1] = gl[:, 1:]
    a_b = nu*h_boundary_a(pc)
    gb = a_b/(faces[-1]-cen[-1])
    lo = -gl
    up = -gr
    di = gl+gr+(pc["c"]*dxi)[None, :]*sig
    di[:, -1] += gb
    rhs = np.zeros_like(di)
    rhs[:, -1] = gb
    f = thomas(lo, di, up, rhs)
    flux = gb*(1-f[:, -1])
    sink = ((pc["c"]*dxi)[None, :]*sig*f).sum(1)
    return f, flux, sink


def h_boundary_a(pc):
    """a/nu at the boundary face xi = q (lambda = 1/b_g), from the bounce tables at the face."""
    return pc["a_q"]


def finish_coeffs(h, pc):
    q = pc["q"]
    t = bounce_tables(h, np.array([q*(1-1e-9)]))
    pc["a_q"] = float(h["b_bend"]*t["lam"][0]*t["I"][0]/q)
    return pc


def local_moments(pc, f):
    """Refill fractions at the flat bend from f(xi): density, p_par, p_perp and (p_par + p_perp)/2 weighted."""
    cen, dxi = pc["cen"], pc["dxi"]
    out = {}
    for lab, w in (("n", np.ones_like(cen)), ("par", cen*cen), ("perp", (1-cen*cen)/2), ("curv", (1+cen*cen)/2)):
        out[lab] = (f*(w*dxi)[None, :]).sum(1)/(w*dxi).sum()
    return out


# ================================================================ collisions

def nu_D(sp, v, n_e):
    """Deflection rate of species sp at speed v (array) on Maxwellian e, D, T baths at TKEV (n_D = n_T = n_e/2)."""
    v = np.asarray(v, float)
    ma, za = MASS[sp], abs(CHARGE[sp])
    tot = np.zeros_like(v)
    for b, nb, zb in (("e", n_e, 1), ("D", n_e/2, 1), ("T", n_e/2, 1)):
        vt = math.sqrt(2*TKEV*1e3*QE/MASS[b])
        x = v/vt
        G = (erf(x)-2*x/math.sqrt(math.pi)*np.exp(-x*x))/(2*x*x)
        tot += nb*za**2*zb**2*QE**4*LNL/(4*math.pi*EPS0**2*ma**2*v**3)*(erf(x)-G)
    return tot


def speed(sp, e_kev):
    return np.sqrt(2*np.asarray(e_kev, float)*1e3*QE/MASS[sp])


def maxwell_weights(eps=EPS_GRID):
    """Density weights of the energy grid (trapezoid in ln eps of 2 sqrt(eps/pi) e^-eps d eps), normalised."""
    le = np.log(eps)
    g = 2*np.sqrt(eps/math.pi)*np.exp(-eps)*eps
    w = np.zeros_like(eps)
    d = np.diff(le)
    w[:-1] += .5*d*g[:-1]
    w[1:] += .5*d*g[1:]
    return w/w.sum()


# ================================================================ pocket balance with charge-matched exhaust

class Pocket:
    """One pocket of a host at one bend field: per species, energy-gridded boundary-layer solutions, batched over
    a stack of sink settings."""

    def __init__(self, h, n_bar, nu_scale=1.):
        self.h = h
        self.pc = finish_coeffs(h, pocket_coeffs(h))
        self.n_bar = n_bar
        self.wn = maxwell_weights()
        self.wp = self.wn*EPS_GRID
        self.wp = self.wp/self.wp.sum()
        self.E = EPS_GRID*TKEV                                       # keV
        self.nu = {sp: nu_scale*nu_D(sp, speed(sp, self.E), n_bar) for sp in ("D", "T", "e")}
        self.v = {sp: speed(sp, self.E) for sp in ("D", "T", "e")}
        self.K = abs(complex((h["sw"]*h["k"]*h["flat"]*h["pockets"][0]).sum()))     # |int kappa ds| over a flat
        self.iso = .5*float((self.pc["c"]*self.pc["dxi"]).sum())      # int ds q/b per pocket (leg units)
        self.area = math.pi*h["a_leg"]**2

    def natural(self, sp):
        """Natural sink rate (1/s), (n_E, n_xi): bounce-averaged curvature drift over EXIT_FRAC a_leg."""
        h = self.h
        om = abs(CHARGE[sp])*QE*h["B_leg"]/MASS[sp]
        vd = (self.v[sp]**2/(2*om))[:, None]*self.K*self.pc["drift"][None, :]
        return vd/(EXIT_FRAC*h["a_leg"])

    def uniform(self):
        return np.ones((len(self.E), len(self.pc["cen"])))

    def solve(self, sp, sig, chunk=64):
        """sig: (S, n_E, n_xi). Per setting: Gamma (1/s, one pocket), P_W, refills u (pressure-weighted over E) and
        the worst flux / sink mismatch."""
        sig = np.asarray(sig, float)
        S, nE, N = sig.shape
        n_s = self.n_bar*(.5 if sp in ("D", "T") else 1.)
        G, P, cons = np.zeros(S), np.zeros(S), np.zeros(S)
        U = {k: np.zeros(S) for k in ("n", "par", "perp", "curv", "n_density_weighted")}
        for a in range(0, S, chunk):
            b = min(S, a+chunk)
            sg = sig[a:b].reshape(-1, N)
            nu = np.tile(self.nu[sp], b-a)
            f, flux, sink = solve_pocket(self.pc, nu, sg)
            mom = local_moments(self.pc, f)
            flux = flux.reshape(b-a, nE)
            sink = sink.reshape(b-a, nE)
            gam = n_s*self.area*.5*flux
            G[a:b] = (self.wn[None, :]*gam).sum(1)
            P[a:b] = (self.wn[None, :]*gam*self.E[None, :]*1e3*QE).sum(1)
            cons[a:b] = np.max(np.abs(flux-sink)/np.maximum(np.abs(flux), 1e-300), axis=1)
            for k in ("n", "par", "perp", "curv"):
                U[k][a:b] = (self.wp[None, :]*mom[k].reshape(b-a, nE)).sum(1)
            U["n_density_weighted"][a:b] = (self.wn[None, :]*mom["n"].reshape(b-a, nE)).sum(1)
        return dict(Gamma=G, P_W=P, u=U, conservation=cons)

    def matched(self, sigD, sigT, form_e, ngrid=241):
        """Ions at sinks sigD, sigT (S, n_E, n_xi); electron sink g * form_e with g chosen per setting so that
        Gamma_e = Gamma_D + Gamma_T (tabulate Gamma_e(g) on a log grid, interpolate, solve again, report error)."""
        rD, rT = self.solve("D", sigD), self.solve("T", sigT)
        G = rD["Gamma"]+rT["Gamma"]
        lg = np.linspace(-14., 14., ngrid)
        tab = self.solve("e", 10**lg[:, None, None]*form_e[None])["Gamma"]
        ok = tab > 0
        lt = np.log(np.maximum(tab, 1e-300))
        target = np.log(np.maximum(G, 1e-300))
        g = 10**np.interp(target, lt[ok], lg[ok])
        re = self.solve("e", g[:, None, None]*form_e[None])
        return dict(D=rD, T=rT, e=re, Gamma_i=G, P_W=rD["P_W"]+rT["P_W"]+re["P_W"], P_ion_W=rD["P_W"]+rT["P_W"],
                    match_rel=np.abs(re["Gamma"]-G)/np.maximum(G, 1e-300), electron_factor=g,
                    electron_table_range=[float(tab.min()), float(tab.max())])


def u_total(res, key="curv"):
    """Pressure-weighted refill: D and T at n/2 each and electrons at n, all at TKEV (arrays over settings)."""
    return (.5*res["D"]["u"][key]+.5*res["T"]["u"][key]+res["e"]["u"][key])/2


# ================================================================ alpha side from T-347

def alpha_side():
    d = json.loads(T347_JSON.read_bytes())
    out = {}
    for bc in ("7.5", "10", "15"):
        r = d["rows"][f"chain_bc{bc}_30"]["orbits"]
        wp = r["where_points"]
        R, Pb, Ps = r["retained"], wp["bend_birth"], wp["bend_scatter"]
        out[bc] = dict(retained=R, hi_points=r["hi_points"], bend_birth_points=Pb, bend_scatter_points=Ps,
                       p_split=d["prep"][f"tables_{bc}"]["p_split"],
                       empty_additive=R+Pb, empty_renormalised=100*R/(100-Pb),
                       retained_24=d["rows"][f"chain_bc{bc}_24"]["orbits"]["retained"])
    # 12 T was not run in T-347: linear interpolation in B_c between 10 and 15 T (flagged)
    a, b = out["10"], out["15"]
    t = (12-10)/(15-10)
    out["12"] = {k: (a[k]+t*(b[k]-a[k]) if isinstance(a[k], float) else None) for k in a}
    out["12"]["interpolated"] = True
    return out


def alpha_with_density(al, nu_pocket):
    """Retained with pocket births scaled by the thermal density squared in the pocket (births ~ n^2)."""
    R, Pb = al["retained"], al["bend_birth_points"]
    removed = Pb*(1-nu_pocket**2)
    return 100*R/(100-removed)


# ================================================================ part 1

def gates_part1(base):
    out = {}
    h0 = host_312(None)
    beta0 = t18.beta_leg(base["p_pk_312"])
    sn, sw = h0["sn"], h0["sw"]
    ts = t18.thin_string(sn, sw, h0["ax"], beta0, r12.geometry()["segs"], r12.TOTAL)
    mine = thin_string(h0, np.ones_like(h0["b"]), beta0)
    arch = json.loads(T318_JSON.read_bytes())["thin_string_three"]["1.0"]["best_max_leg_offset_over_a"]
    out["g1_t318"] = dict(t318_module=ts["best_max_leg_offset_over_a"], generic=mine["best_offset_over_a"],
                          archive=arch, module_vs_archive=abs(ts["best_max_leg_offset_over_a"]-arch),
                          generic_vs_module=abs(mine["best_offset_over_a"]-ts["best_max_leg_offset_over_a"]),
                          passes=bool(abs(ts["best_max_leg_offset_over_a"]-arch) < 1e-12
                                      and abs(mine["best_offset_over_a"]-ts["best_max_leg_offset_over_a"]) < 1e-10))
    # desk: the same arcs and beta, arcs at B_bend, weight F (u = 0)
    desk = {}
    for bt in (12., 10., 15., 7.5):
        ax = {k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in h0["ax"].items()}
        arc = flat_312(sn)
        bb = bt/r12.B_L
        F = float(F_of(q_of(bb, B_G/r12.B_L)))
        ax["b"][arc] = bb
        ax["k1"] = ax["k1"]*np.where(arc, F, 1.)
        ax["k2"] = ax["k2"]*np.where(arc, F, 1.)
        v = t18.thin_string(sn, sw, ax, beta0, r12.geometry()["segs"], r12.TOTAL)["best_max_leg_offset_over_a"]
        hand = .256*F*(12/bt)**1.5
        row = dict(F=F, computed=v, hand_formula=hand)
        if f"{bt:g}" in DESK:
            row.update(desk=DESK[f"{bt:g}"], rel_diff=(v-DESK[f"{bt:g}"])/DESK[f"{bt:g}"],
                       within_5pc=bool(abs(v-DESK[f"{bt:g}"]) <= .05*DESK[f"{bt:g}"]))
        desk[f"{bt:g}"] = row
    out["g2_desk"] = desk
    # normalisation baseline
    d312 = json.loads(T312_JSON.read_bytes())
    out["g_norm"] = dict(V0_mine=base["V0_312"], V0_t312=d312["vprime"]["V0_axis_m"],
                         rel=abs(base["V0_312"]-d312["vprime"]["V0_axis_m"])/d312["vprime"]["V0_axis_m"],
                         n_pk_lead_mine=r12.N0*math.sqrt(300/(base["V0_312"]*8/15)),
                         n_pk_lead_t312=base["n_pk_lead_312"])
    # pitch moments and parallel force balance
    pm = {}
    for bt in B_BENDS:
        q = float(q_of(bt/B_G*1., 1.))
        m = pitch_moments(q)
        pm[f"{bt:g}"] = dict(q=q, F=float(F_of(q)), quadrature=m["curvature"], diff=abs(m["curvature"]-float(F_of(q))),
                             density_share=m["density"], p_par_share=m["p_par"], p_perp_share=m["p_perp"])
    out["g_pitch"] = pm
    out["g_cgl"] = {f"{bt:g}": cgl_check(host_312(bt)) for bt in (7.5, 15.)}
    # solver: flat-only Lorentz with uniform sink, (1/2) d/dxi((1 - xi^2) f') = sigma f, against its even power
    # series f = sum a_j xi^(2j), a_(j+1) = a_j (2 sigma + 2j(2j+1)) / ((2j+2)(2j+1)), normalised at xi = q; and a
    # grid halving on the full pocket coefficients
    h = host_312(12.)
    pc = pocket_coeffs(h)
    q = pc["q"]
    L = h["L_flat"]
    flat = dict(pc)
    flat["a_over_nu"] = L*(1-pc["faces"][:-1]**2)/h["b_bend"]
    flat["c"] = np.full_like(pc["cen"], 2*L/h["b_bend"])
    flat["a_q"] = L*(1-q*q)/h["b_bend"]
    rows = []
    for ratio in (1., 30., 1000.):
        nu = np.array([1.])
        sig = np.full((1, len(pc["cen"])), ratio)
        f, flux, sink = solve_pocket(flat, nu, sig)
        exact = even_series(ratio, pc["cen"])/even_series(ratio, np.array([q]))[0]
        rows.append(dict(sigma_over_nu=ratio, max_abs_err=float(np.abs(f[0]-exact).max()),
                         conservation=float(abs(flux[0]-sink[0])/flux[0])))
    full = finish_coeffs(h, pocket_coeffs(h))
    half = finish_coeffs(h, pocket_coeffs(h, NXI//2))
    conv = []
    for ratio in (1., 30., 1000.):
        u = []
        for p_ in (full, half):
            f, _, _ = solve_pocket(p_, np.array([1.]), np.full((1, len(p_["cen"])), ratio))
            u.append(float(local_moments(p_, f)["curv"][0]))
        conv.append(dict(sigma_over_nu=ratio, u_full=u[0], u_half=u[1], diff=abs(u[0]-u[1])))
    out["g_solver"] = dict(rows=rows, halving=conv,
                           passes=bool(max(r["max_abs_err"] for r in rows) < 2e-3
                                       and max(r["conservation"] for r in rows) < 1e-9
                                       and max(c["diff"] for c in conv) < 1e-3))
    # helium deflection rate against T-344's (same t276 baths and ln Lambda)
    import t344_ash_sieve as t44
    mine = float(nu_D("He", speed("He", 3500.), t44.N_D37))
    theirs = t44.nu_helium(3.5)
    out["g_nu"] = dict(mine=mine, t344=theirs, ratio=mine/theirs, passes=bool(abs(mine/theirs-1) < .02))
    return out


def even_series(sig, xi, nmax=20000):
    """Even solution of (1/2) d/dxi((1 - xi^2) f') = sig f with f(0) = 1 (power series, |xi| < 1)."""
    xi = np.asarray(xi, float)
    x2 = xi*xi
    term = np.ones_like(xi)
    tot = term.copy()
    a = 1.
    for j in range(nmax):
        a_next = (2*sig+2*j*(2*j+1))/((2*j+2)*(2*j+1))
        term = term*a_next*x2
        tot += term
        if j > 10 and np.all(np.abs(term) < 1e-17*np.abs(tot)):
            break
    return tot


def host(name, bt):
    return host_312(bt) if name == "t312" else host_292(bt)


def scan_rows(h, pk, base):
    """Ion sink scan with charge-matched electrons: refill, offset (beta from the 3 GW normalisation at this row's
    density refill), closure, removed power (two pockets); also the ions-only bound (electrons drained at no cost,
    both species at the ion refill, power the ion part)."""
    if h["name"] == "t312":
        vals = SIGMA_SCAN
        U = pk.uniform()
        sD = vals[:, None, None]*U[None]
        res = pk.matched(sD, sD, U)
        kind = "uniform_per_s"
    else:
        vals = MULT_SCAN
        res = pk.matched(vals[:, None, None]*pk.natural("D")[None], vals[:, None, None]*pk.natural("T")[None],
                         pk.natural("e"))
        kind = "natural_multiplier"
    uc, un = u_total(res), u_total(res, "n")
    upar, uperp = u_total(res, "par"), u_total(res, "perp")
    ui = .5*(res["D"]["u"]["curv"]+res["T"]["u"]["curv"])
    uin = .5*(res["D"]["u"]["n"]+res["T"]["u"]["n"])
    rows = []
    for i, val in enumerate(vals):
        nrm = normalise(h, base, float(un[i]))
        nri = normalise(h, base, float(uin[i]))
        mc = moments_closure(h, uc[i], nrm["p_pk_Pa"])
        rows.append(dict(kind=kind, value=float(val), u_curv=float(uc[i]), u_n=float(un[i]), u_par=float(upar[i]),
                         u_perp=float(uperp[i]),
                         u_species={sp: float(res[sp]["u"]["curv"][i]) for sp in ("D", "T", "e")},
                         beta_leg=nrm["beta_leg"],
                         offset_over_a=thin_string(h, weight(h, uc[i]), nrm["beta_leg"])["best_offset_over_a"],
                         offset_over_a_with_u_n=thin_string(h, weight(h, un[i]), nrm["beta_leg"])["best_offset_over_a"],
                         offset_ions_only=thin_string(h, weight(h, ui[i]), nri["beta_leg"])["best_offset_over_a"],
                         trapped_residual=mc["trapped_residual"], passing_residual=mc["passing_residual"],
                         P_MW=float(2*res["P_W"][i]/1e6), P_ion_MW=float(2*res["P_ion_W"][i]/1e6),
                         Gamma_i=float(2*res["Gamma_i"][i]), match_rel=float(res["match_rel"][i]),
                         electron_factor=float(res["electron_factor"][i]),
                         conservation=float(max(res[sp]["conservation"][i] for sp in ("D", "T", "e")))))
    return rows


def natural_row(h, pk, base):
    """The refill the T-292-centreline pocket produces with its own drift sink (multiplier 1), electrons matched."""
    res = pk.matched(pk.natural("D")[None], pk.natural("T")[None], pk.natural("e"))
    uc, un = float(u_total(res)[0]), float(u_total(res, "n")[0])
    nrm = normalise(h, base, un)
    return dict(u_curv=uc, u_n=un, u_species={sp: float(res[sp]["u"]["curv"][0]) for sp in ("D", "T", "e")},
                P_MW=float(2*res["P_W"][0]/1e6), P_ion_MW=float(2*res["P_ion_W"][0]/1e6),
                Gamma_i=float(2*res["Gamma_i"][0]), beta_leg=nrm["beta_leg"],
                electron_factor=float(res["electron_factor"][0]), match_rel=float(res["match_rel"][0]),
                offset_over_a=thin_string(h, weight(h, uc), nrm["beta_leg"])["best_offset_over_a"],
                trapped_residual=moments_closure(h, uc, nrm["p_pk_Pa"])["trapped_residual"],
                ion_drift_exit_ms_thermal=float(1e3/np.median(pk.natural("D")[np.argmin(np.abs(EPS_GRID-1.5))])))


def crossing(rows, key, target):
    """Power (MW) at which key falls to target along the scan (log-interpolated), or None."""
    for a, b in zip(rows[:-1], rows[1:]):
        if (a[key]-target)*(b[key]-target) <= 0 and a[key] != b[key]:
            t = (target-a[key])/(b[key]-a[key])
            la, lb = math.log(max(a["P_MW"], 1e-30)), math.log(max(b["P_MW"], 1e-30))
            return math.exp(la+t*(lb-la))
    return None


def at_power(rows, key, P):
    """Value of key at removed power P (MW) along the scan (log-interpolated in P), or the end values."""
    Ps = np.array([r["P_MW"] for r in rows])
    vals = np.array([r[key] for r in rows])
    order = np.argsort(Ps)
    Ps, vals = Ps[order], vals[order]
    if P <= Ps[0]:
        return float(vals[0])
    if P >= Ps[-1]:
        return float(vals[-1])
    return float(np.interp(math.log(P), np.log(np.maximum(Ps, 1e-30)), vals))


def part1():
    t0 = monotonic()
    base = baselines()
    res = dict(test="T-353", part=1, gates=gates_part1(base), base=base)
    al = alpha_side()
    res["alpha_t347"] = al
    hosts = {}
    for hn in ("t312", "t292"):
        rows = {}
        for bt in B_BENDS:
            h = host(hn, bt)
            # 3 GW normalisation with the pocket emptied (u_n = 0) for the scans; the full-pocket value reported
            ne = normalise(h, base, 0.)
            pk_all = h["pockets"][0] | h["pockets"][1]
            row = dict(B_bend=bt, b_bend=h["b_bend"], q=float(q_of(h["b_bend"], h["b_guard"])),
                       F=float(F_of(q_of(h["b_bend"], h["b_guard"]))), a_leg=h["a_leg"],
                       a_bend=h["a_leg"]/math.sqrt(h["b_bend"]), L_flat=h["L_flat"],
                       norm_empty=ne, norm_full=normalise(h, base, 1.),
                       K_flat=abs(complex((h["sw"]*h["k"]*h["flat"]*h["pockets"][0]).sum())),
                       kappa_outside_flat=float(np.abs(h["k"][pk_all & ~h["flat"]]).max()),
                       b_flat_spread=float(np.ptp(h["b"][h["flat"]])))
            row["u_grid"] = []
            for u in U_GRID:
                nu_ = normalise(h, base, u)
                mc = moments_closure(h, u, nu_["p_pk_Pa"])
                row["u_grid"].append(dict(u=u, beta_leg=nu_["beta_leg"],
                                          offset_over_a=thin_string(h, weight(h, u), nu_["beta_leg"])["best_offset_over_a"],
                                          passing_residual=mc["passing_residual"], trapped_residual=mc["trapped_residual"],
                                          total_residual=mc["total_residual"], jump=mc["pockets"][0]))
            # kinetic refill and removed power, field density full and passing-only
            n_bar = ne["n_pk"]*2/3
            scans = {}
            for lab, scale in (("full_density", 1.), ("passing_density", 1-row["q"])):
                scans[lab] = scan_rows(h, Pocket(h, n_bar, scale), base)
            row["scans"] = scans
            if hn == "t292":
                row["natural"] = natural_row(h, Pocket(h, n_bar), base)
            else:
                row["natural"] = dict(u_curv=1., P_MW=0., offset_over_a=row["u_grid"][-1]["offset_over_a"],
                                      note="no first-order drift out of the pocket (per-return int kappa ds = 0): "
                                           "with no sink the pocket fills, u = 1")
            dec = {}
            for lab, sc in scans.items():
                dec[lab] = dict(P_for_offset_0p1_MW=crossing(sc, "offset_over_a", CUT_OFFSET),
                                offset_at_100MW=at_power(sc, "offset_over_a", CUT_MW),
                                u_at_100MW=at_power(sc, "u_curv", CUT_MW),
                                u_e_at_100MW=at_power([dict(P_MW=r["P_MW"], v=r["u_species"]["e"]) for r in sc], "v", CUT_MW),
                                trapped_residual_at_100MW=at_power(sc, "trapped_residual", CUT_MW),
                                min_offset=min(r["offset_over_a"] for r in sc),
                                max_P_MW=max(r["P_MW"] for r in sc),
                                passes=any(r["offset_over_a"] <= CUT_OFFSET and r["trapped_residual"] <= CUT_RESID
                                           and r["passing_residual"] <= CUT_RESID and r["P_MW"] <= CUT_MW for r in sc),
                                offset_mark_any_power=any(r["offset_over_a"] <= CUT_OFFSET for r in sc),
                                ions_only_P_ion_for_offset_0p1_MW=crossing([dict(P_MW=r["P_ion_MW"], v=r["offset_ions_only"]) for r in sc], "v", CUT_OFFSET),
                                ions_only_offset_at_100MW_ion=at_power([dict(P_MW=r["P_ion_MW"], v=r["offset_ions_only"]) for r in sc], "v", CUT_MW),
                                offset_at_beta_t318_at_100MW=at_power([dict(P_MW=r["P_MW"], v=r["offset_over_a"]*BETA_T318/r["beta_leg"]) for r in sc], "v", CUT_MW))
            row["decision"] = dec
            row["passing_side"] = passing_side(h, n_bar, scans["full_density"])
            row["confinement"] = confinement(h, ne, scans["full_density"], row["natural"].get("P_MW") if hn == "t292" else None,
                                             row["natural"].get("Gamma_i"))
            if hn == "t292":
                a = al[f"{bt:g}"]
                nu_p = 1-row["q"]*(1-row["natural"]["u_n"])
                row["alpha"] = dict(t347=a, retained_with_pocket_density=alpha_with_density(a, nu_p),
                                    pocket_density_fraction=nu_p)
            rows[f"{bt:g}"] = row
        hosts[hn] = rows
    res["hosts"] = hosts
    res["mark"] = {hn: any(r["decision"][lab]["passes"] for r in rows.values() for lab in r["decision"])
                   for hn, rows in hosts.items()}
    res["seconds"] = monotonic()-t0
    return res


def passing_side(h, n_bar, scan):
    """Relative depletion of f at the boundary needed to carry the pocket flux through the passing region
    (from lambda_b/2 to lambda_b, full-circuit bounce coefficient), at the 100 MW point (or the scan end)."""
    lam_b = 1/h["b_guard"]
    lam = np.linspace(.5*lam_b, lam_b*(1-1e-6), 200)
    b = h["b"]
    xs = np.sqrt(np.clip(1-lam[:, None]*b[None, :], 0., None))
    I = (h["sw"][None, :]*xs/b[None, :]).sum(1)
    nu_th = float(nu_D("D", speed("D", TKEV), n_bar))
    yv = 1/(2*nu_th*lam*I)
    R = float(((yv[1:]+yv[:-1])*np.diff(lam)).sum()/2)   # f-drop per unit lambda-flux
    # pocket flux in the same units: Gamma per pocket / (n_D area / 2) ~ boundary flux (D, thermal)
    P_target = CUT_MW
    G = at_power(scan, "Gamma_i", P_target)/2            # per pocket
    flux = G/(n_bar*math.pi*h["a_leg"]**2/2)
    return dict(R_per_flux=float(R), pocket_flux=float(flux), depletion=float(flux*R), at_MW=P_target)


def confinement(h, norm, scan, P_nat=None, G_nat=None):
    """Pocket particle and energy confinement against the 3 GW point (alpha heating 600 MW)."""
    nu = density_fraction(h, 0.)
    V = math.pi*h["a_leg"]**2*float((h["sw"]*nu/h["b"]).sum())
    n_bar = norm["n_pk"]*2/3
    N = n_bar*V                                              # ions (D + T)
    W = 1.5*norm["p_pk_Pa"]*2/3*V
    out = dict(volume_m3=V, ions=N, W_J=W, tau_E_required_s=W/600e6)
    if P_nat is not None:
        out["at_natural"] = dict(P_MW=P_nat, Gamma_i=G_nat, tau_p_s=N/G_nat, tau_E_s=W/(P_nat*1e6))
    for lab, P in (("at_100MW", CUT_MW), ("at_offset_0p1", crossing(scan, "offset_over_a", CUT_OFFSET))):
        if P is None:
            out[lab] = None
            continue
        G = at_power(scan, "Gamma_i", P)
        Pi = at_power(scan, "P_ion_MW", P)
        out[lab] = dict(P_MW=P, P_ion_MW=Pi, Gamma_i=G, tau_p_s=N/G if G > 0 else None, tau_E_s=W/(P*1e6))
    return out


# ================================================================ part 3: transit maps (G · 14)

FIELDS_P3 = (1e5, 1.2e5, 1.4e5, 1.6e5, 2e5, 2.5e5, 3e5)
CAL_FIELD = 1.4e5
CHECK_FIELDS = (1.2e5, 1.6e5)
CONTROL_FIELDS = (1.2e5, 1.4e5, 1.6e5)              # the T-292 control is scored only where T-344 measured
HE_GRID = np.geomspace(.03, 3.5, 28)                    # MeV
FUEL_EPS = np.geomspace(.1, 8., 12)
N_XI = 240
PANEL_P3 = (2., 8)
SHEAR_X = 4                                             # Gauss radii for the r^4 (sheared) profile
G0_SET = (.02, .1, .3, 1., 3.)
C3_RATIOS = (1.3, 1.5)
J0 = 2.404825557695773
C3_MARK = dict(band=.75, heat=.85, fuel=.04)
B5_MARK = dict(wall_s=.05, band=(.2, .8), fuel=.05, fuel_hard=.10)
WINDOW_DROP = 3.                                        # a window needs D to fall by 3x above the band
T306 = dict(T60=.22309, D120=.01933)                    # 5 ms values from the T-344 regression gate (T-306 units)


def transit_host(name):
    """Axis data for a transit host: b relative to its leg field, curvature, leg field and tube radius."""
    if name.startswith("t292") or name.startswith("c3"):
        sn, sw = g2.axis_nodes(*PANEL_P3)
        ax = g2.axis(sn)
        b = ax["b"]
        if name.startswith("c3"):
            r = float(name.split("_")[1])
            b = b**(math.log(r)/g2.LN_R)
        return dict(name=name, sn=sn, sw=sw, b=b, k=ax["k1"]+1j*ax["k2"], B_leg=g2.BL, a=t47.A,
                    total=g2.geometry()["total"])
    if name == "b5":
        sn, sw = r12.axis_nodes(*PANEL_P3)
        ax = r12.axis(sn)
        return dict(name=name, sn=sn, sw=sw, b=ax["b"], k=ax["k1"]+1j*ax["k2"], B_leg=r12.B_L, a=r12.A_PL,
                    total=r12.TOTAL)
    raise ValueError(name)


def transit_tables(th, n=N_XI):
    """Pitch grid over the passing leg pitches (clustered at the boundary), circuit transit integral tau = int
    ds/xi_s, tau at the kick nodes, the drift weight g = (1 + xi_s^2)/(sqrt(b) xi_s) there and d tau/d xi."""
    b = th["b"]
    bmax = float(b.max())
    xmin = math.sqrt(1-1/bmax)
    eta = (np.arange(n)+.5)/n
    xi = xmin+(1-xmin)*eta*eta
    dxi = 2*(1-xmin)*eta/n
    xs = np.sqrt(np.clip(1-(1-xi[:, None]**2)*b[None, :], 1e-300, None))
    inc = th["sw"][None, :]/xs
    tau = np.cumsum(inc, axis=1)-.5*inc
    tot = inc.sum(1)
    kk = np.abs(th["k"]) > 0
    return dict(xi=xi, dxi=dxi, xi_min=xmin, tau_tot=tot, tau_k=tau[:, kk],
                g_k=(1+xs[:, kk]**2)/(np.sqrt(b[kk])[None, :]*xs[:, kk]), w_k=th["sw"][kk]*th["k"][kk],
                dtau_dxi=np.gradient(tot, xi), n_kick=int(kk.sum()))


def kick_parts(tt, th, sp, e_kev, Om, n_pk):
    """Vectorised over energies e_kev (array) at one rotation rate Om: per energy and pitch the direction-averaged
    random-walk value |C|^2/(4T) (m^2/s), the phase Omega T and the scattering decorrelation."""
    m_, z = MASS[sp], abs(CHARGE[sp])
    e_kev = np.atleast_1d(np.asarray(e_kev, float))
    v = speed(sp, e_kev)
    om_leg = z*QE*th["B_leg"]/m_
    k = Om/v
    pre = v/(2*om_leg)
    gw = tt["g_k"]*tt["w_k"][None, :]
    Cf = np.einsum("xn,exn->ex", gw, np.exp(-1j*k[:, None, None]*tt["tau_k"][None]))
    Cb = np.einsum("xn,exn->ex", gw, np.exp(-1j*k[:, None, None]*(tt["tau_tot"][:, None]-tt["tau_k"])[None]))
    T = tt["tau_tot"][None, :]/v[:, None]
    nu = nu_D(sp, v, n_pk)
    gs = nu[:, None]*(1-tt["xi"]**2)[None, :]*T*(k[:, None]*tt["dtau_dxi"][None, :])**2/2
    base = (pre**2)[:, None]*.5*(np.abs(Cf)**2+np.abs(Cb)**2)/(4*T)
    return dict(base=base, phi=k[:, None]*tt["tau_tot"][None, :], gs=gs, dxi=tt["dxi"])


def resonance(phi, g):
    """sinh g/(cosh g - cos phi) in a stable form."""
    e1 = np.exp(-g)
    return (1-e1*e1)/(1+e1*e1-2*e1*np.cos(phi))


def d_of(parts, g0):
    """Pitch-integrated resonant D per energy (isotropic leg pitches; trapped carry none)."""
    return (parts["base"]*resonance(parts["phi"], g0+parts["gs"])*parts["dxi"][None, :]).sum(1)


def shear_nodes(weight="birth"):
    x, w = np.polynomial.legendre.leggauss(SHEAR_X)
    x = .5*(x+1)
    w = .5*w*x*((1-x**4)**2 if weight == "birth" else (1-x**4))
    return x, w/w.sum()


def parts_for(th, tt, sp, energies_kev, edge, shear, n_pk):
    """List of (weight, parts): rigid rotation (one) or the r^4 profile at SHEAR_X radii."""
    om = edge/(th["a"]*th["B_leg"])
    if not shear:
        return [(1., kick_parts(tt, th, sp, energies_kev, om, n_pk))]
    xs, ws = shear_nodes("birth" if sp == "He" else "density")
    return [(w, kick_parts(tt, th, sp, energies_kev, om*x*x, n_pk)) for x, w in zip(xs, ws)]


def d_curve(plist, g0):
    return sum(w*d_of(p, g0) for w, p in plist)


def fuel_value(th, tt, sp, edge, g0, shear, n_pk):
    """Maxwellian (TKEV) particle- and energy-weighted resonant D (amplitude 1)."""
    wn = maxwell_weights(FUEL_EPS)
    d = d_curve(parts_for(th, tt, sp, FUEL_EPS*TKEV, edge, shear, n_pk), g0)
    we = wn*FUEL_EPS
    return float((wn*d).sum()), float((we*d).sum()/we.sum())


def t344_data():
    d = json.loads(T344_JSON.read_bytes())
    he = {}
    for f in (1.2e5, 1.4e5, 1.6e5):
        u = d["units"][f"He_lin{f/1e3:g}"]
        rows = sorted(u["energies"].values(), key=lambda r: r["E_MeV"])
        fu = {sp: d["units"][f"{sp}_lin{f/1e3:g}"]["windows"]["0.02"]["D"] for sp in ("D", "T")}
        he[f] = (np.array([r["E_MeV"] for r in rows]), np.array([r["D_5ms"] for r in rows]), fu)
    u = d["units"]["He_sr4140"]
    rows = sorted(u["energies"].values(), key=lambda r: r["E_MeV"])
    sr4 = (np.array([r["E_MeV"] for r in rows]), np.array([r["D_5ms"] for r in rows]))
    return he, sr4


def calibrate(th, tt):
    """Helium: fit amplitude A_He, decorrelation g0 and a flat background to T-344's 140 kV/m D (5 ms) up to
    2 MeV, in log D; check at 120 and 160 kV/m and on the r^4 140 kV/m case. Fuel: amplitude A_fuel from T-306's
    resonant +60 kV/m tritium value (5 ms), checked on T-306's +120 kV/m deuterium trough; fuel background = mean
    positive residual against T-344's 20 ms values at 120-160 kV/m."""
    from scipy.optimize import least_squares
    import t344_ash_sieve as t44
    n_pk = t44.N_D37
    he, sr4 = t344_data()
    E, Dm, _ = he[CAL_FIELD]
    sel = E <= 2.
    pl = parts_for(th, tt, "He", E[sel]*1e3, CAL_FIELD, False, n_pk)

    def res(p):
        A, g0, bg = math.exp(p[0]), math.exp(p[1]), math.exp(p[2])
        return np.log(A*d_curve(pl, g0)+bg)-np.log(Dm[sel])
    best = None
    for g_init in (.01, .1, 1.):
        r = least_squares(res, x0=[0., math.log(g_init), math.log(.02)], bounds=([-20, -12, -12], [20, 5, 0]))
        if best is None or r.cost < best.cost:
            best = r
    A, g0, bg = (math.exp(v) for v in best.x)
    out = dict(A_He=A, g0=g0, bg_He=bg, rms_log_fit=float(np.sqrt(np.mean(best.fun**2))),
               fit=dict(E=E[sel].tolist(), measured=Dm[sel].tolist(), model=(np.exp(best.fun)*Dm[sel]).tolist()))
    chk = {}
    for f in CHECK_FIELDS:
        E2, D2, _ = he[f]
        s2 = E2 <= 2.
        mod = A*d_curve(parts_for(th, tt, "He", E2[s2]*1e3, f, False, n_pk), g0)+bg
        chk[f"{f/1e3:g}"] = dict(E=E2[s2].tolist(), measured=D2[s2].tolist(), model=mod.tolist(),
                                 rms_log=float(np.sqrt(np.mean((np.log(mod)-np.log(D2[s2]))**2))))
    mod = A*d_curve(parts_for(th, tt, "He", sr4[0]*1e3, CAL_FIELD, True, n_pk), g0)+bg
    chk["sr4_140"] = dict(E=sr4[0].tolist(), measured=sr4[1].tolist(), model=mod.tolist(),
                          rms_log=float(np.sqrt(np.mean((np.log(mod)-np.log(sr4[1]))**2))))
    t60 = fuel_value(th, tt, "T", 6e4, g0, False, n_pk)[0]
    A_f = T306["T60"]/t60
    d120 = A_f*fuel_value(th, tt, "D", 1.2e5, g0, False, n_pk)[0]
    fu = {}
    for f in (1.2e5, 1.4e5, 1.6e5):
        meas = he[f][2]
        fu[f"{f/1e3:g}"] = {}
        for sp in ("D", "T"):
            raw_ = fuel_value(th, tt, sp, f, g0, False, n_pk)[0]
            fu[f"{f/1e3:g}"][sp] = dict(measured_20ms=meas[sp], model_A_He=A*raw_, model_A_fuel=A_f*raw_)
    # lower bracket: helium amplitude plus the mean positive residual against T-344 at 20 ms; upper: fuel amplitude
    bgf = {sp: float(np.mean([max(fu[k][sp]["measured_20ms"]-fu[k][sp]["model_A_He"], 0.) for k in fu])) for sp in ("D", "T")}
    out.update(checks=chk, A_fuel=A_f, fuel=fu, fuel_background=bgf,
               t306_check=dict(T_60_raw=t60, T_60_with_A_He=A*t60, T_60_t306=T306["T60"], D_120_model_A_fuel=d120,
                               D_120_model_A_He=d120*A/A_f, D_120_t306=T306["D120"], ratio=d120/T306["D120"]),
               amplitude_ratio_fuel_over_He=A_f/A)
    return out


def host_verdict(name, th, tt, cal, fields=FIELDS_P3):
    """Helium D(E) (rigid and sheared, with and without T-344's background), the window test across the g0 set,
    fuel D, slowing convolution and the marks, per field."""
    import t344_ash_sieve as t44
    n_pk = t44.N_D37
    A, g0, bg = cal["A_He"], cal["g0"], cal["bg_He"]
    band = (HE_GRID >= .15) & (HE_GRID <= .6)
    wb = (HE_GRID >= B5_MARK["band"][0]) & (HE_GRID <= B5_MARK["band"][1])
    rows = {}
    for f in fields:
        row = {}
        for shear in (False, True):
            lab = "r4" if shear else "rigid"
            pl = parts_for(th, tt, "He", HE_GRID*1e3, f, shear, n_pk)
            raw = d_curve(pl, g0)
            win = {}
            for gg in G0_SET:
                r_ = d_curve(pl, gg)
                win[f"{gg:g}"] = dict(D2_over_band=float(np.interp(math.log(2.), np.log(HE_GRID), r_)/r_[band].max()),
                                      D35_over_band=float(r_[-1]/r_[band].max()))
            row[f"{lab}_window_g0"] = win
            for bgl, bgv in (("no_bg", 0.), ("t344_bg", bg)):
                D = A*raw+bgv
                conv = t44.convolution(HE_GRID, D)
                dband = float(D[band].max())
                d2 = float(np.interp(math.log(2.), np.log(HE_GRID), D))
                twall = t44.R_PLASMA**2/(J0**2*D[wb])
                row[f"{lab}_{bgl}"] = dict(D=D.tolist(), leave_in_band=conv["leave_in_band"],
                                           leave_above_band=conv["leave_above_band"], remain=conv["remain_at_stop"],
                                           heat_retained=1-conv["heat_forgone"], mean_exit_MeV=conv["mean_exit_MeV"],
                                           D_band_max=dband, D_2MeV=d2, D_3p5MeV=float(D[-1]),
                                           window=bool(d2 <= dband/WINDOW_DROP and D[-1] <= dband/WINDOW_DROP),
                                           t_wall_max_s_0p2_0p8=float(twall.max()),
                                           t_wall_min_s_0p2_0p8=float(twall.min()))
            row[f"{lab}_fuel"] = {}
            for sp in ("D", "T"):
                pv, ev = fuel_value(th, tt, sp, f, g0, shear, n_pk)
                b_ = cal["fuel_background"][sp]
                row[f"{lab}_fuel"][sp] = dict(particle=A*pv+b_, energy=A*ev+b_, resonant_only=A*pv,
                                              upper_particle=cal["A_fuel"]*pv, upper_energy=cal["A_fuel"]*ev)
        if name.startswith("c3"):
            ok = []
            for lab in ("rigid", "r4"):
                fuel_ok = max(row[f"{lab}_fuel"][sp]["particle"] for sp in ("D", "T")) <= C3_MARK["fuel"]
                for bgl in ("no_bg", "t344_bg"):
                    r = row[f"{lab}_{bgl}"]
                    ok.append(r["leave_in_band"] >= C3_MARK["band"] and r["heat_retained"] >= C3_MARK["heat"] and fuel_ok)
            row["passes"] = bool(any(ok))
        else:
            ok, hard = [], []
            for lab in ("rigid", "r4"):
                fmax = max(row[f"{lab}_fuel"][sp]["particle"] for sp in ("D", "T"))
                hard.append(fmax > B5_MARK["fuel_hard"])
                for bgl in ("no_bg", "t344_bg"):
                    ok.append(row[f"{lab}_{bgl}"]["t_wall_max_s_0p2_0p8"] < B5_MARK["wall_s"] and fmax <= B5_MARK["fuel"])
            row["passes"] = bool(any(ok))
            row["fuel_hard_fail"] = bool(all(hard))
        rows[f"{f/1e3:g}"] = row
    return rows


def resonance_map(th, tt, edge):
    """Full-speed resonance energies for Omega T = 2 pi m, m = 1..3, and the passing pitch boundary."""
    out = {}
    v_full = (edge/(th["a"]*th["B_leg"]))*th["total"]/(2*math.pi)
    for m_ in (1, 2, 3):
        v_res = v_full/m_
        out[str(m_)] = dict(v_par_res=v_res, E_He_MeV=.5*MASS["He"]*v_res**2/QE/1e6,
                            E_D_keV=.5*MASS["D"]*v_res**2/QE/1e3, E_T_keV=.5*MASS["T"]*v_res**2/QE/1e3)
    out["xi_min"] = tt["xi_min"]
    return out


def part3():
    t0 = monotonic()
    th0 = transit_host("t292")
    tt0 = transit_tables(th0)
    cal = calibrate(th0, tt0)
    res = dict(test="T-353", part=3, calibration=cal, hosts={}, maps={})
    for name in ("t292", "c3_1.3", "c3_1.5", "b5"):
        th = th0 if name == "t292" else transit_host(name)
        tt = tt0 if name == "t292" else transit_tables(th)
        res["maps"][name] = {f"{f/1e3:g}": resonance_map(th, tt, f) for f in FIELDS_P3}
        res["maps"][name]["n_kick_nodes"] = tt["n_kick"]
        res["hosts"][name] = host_verdict(name, th, tt, cal, CONTROL_FIELDS if name == "t292" else FIELDS_P3)
    res["he_grid_MeV"] = HE_GRID.tolist()
    s = {}
    for name, rows in res["hosts"].items():
        s[name] = dict(any_pass=any(r["passes"] for r in rows.values()),
                       any_window=any(r[k]["window"] for r in rows.values() for k in r
                                      if isinstance(r[k], dict) and "window" in r[k]),
                       any_window_any_g0=any(min(w["D2_over_band"], w["D35_over_band"]) <= 1/WINDOW_DROP and
                                             max(w["D2_over_band"], w["D35_over_band"]) <= 1/WINDOW_DROP
                                             for r in rows.values() for lab in ("rigid", "r4")
                                             for w in r[f"{lab}_window_g0"].values()))
    res["summary"] = dict(hosts=s, calibration=dict(A_He=cal["A_He"], g0=cal["g0"], bg_He=cal["bg_He"],
                                                    A_fuel=cal["A_fuel"], rms=cal["rms_log_fit"],
                                                    checks={k: v["rms_log"] for k, v in cal["checks"].items()},
                                                    t306_ratio=cal["t306_check"]["ratio"]),
                          seconds=monotonic()-t0)
    res["seconds"] = monotonic()-t0
    return res


# ================================================================ output

def write(doc, key):
    cur = json.loads(OUT.read_bytes()) if OUT.exists() else dict(test="T-353")
    cur[key] = doc
    cur["code"] = {HERE.name: digest(HERE.read_bytes())}
    for nm in ("t292_geometry.py", "t312_return_geometry.py", "t318_return_centring.py", "t347_straight_throat.py",
               "t344_ash_sieve.py", "t276_alpha.py"):
        cur["code"][nm] = digest((SCRIPTS/nm).read_bytes())
    cur["inputs"] = {str(p.relative_to(ROOT)): digest(p.read_bytes()) for p in (T347_JSON, T344_JSON, T318_JSON,
                                                                                 T312_JSON)}
    data = encode(cur)
    for p in (OUT, BACKUP/OUT.name):
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(data)
        if digest(p.read_bytes()) != digest(data):
            raise ValueError(f"readback {p}")


def strip(doc):
    """Drop per-row arrays before writing."""
    if isinstance(doc, dict):
        return {k: strip(v) for k, v in doc.items() if k != "f"}
    if isinstance(doc, list):
        return [strip(v) for v in doc]
    if isinstance(doc, np.ndarray):
        return doc.tolist()
    if isinstance(doc, (np.floating, np.integer)):
        return doc.item()
    return doc


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("part1", "part3"))
    a = ap.parse_args()
    if a.mode == "part1":
        res = part1()
    else:
        res = part3()
    write(strip(res), a.mode)
    print(json.dumps(strip(summary(res)), indent=1, default=float), flush=True)
    return 0


def summary(res):
    if res.get("part") == 1:
        out = dict(gates={k: v.get("passes", v) if isinstance(v, dict) else v for k, v in res["gates"].items()},
                   mark=res["mark"], seconds=res["seconds"])
        for hn, rows in res["hosts"].items():
            for bt, r in rows.items():
                out[f"{hn}_{bt}"] = dict(u0=r["u_grid"][0]["offset_over_a"], u1=r["u_grid"][-1]["offset_over_a"],
                                         natural=r["natural"].get("u_curv"), nat_off=r["natural"]["offset_over_a"],
                                         dec=r["decision"]["full_density"], dec_pass=r["decision"]["passing_density"])
        return out
    return res.get("summary", res)


if __name__ == "__main__":
    sys.exit(main())
