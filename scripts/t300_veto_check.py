"""T-300. Machine check of the hand integrals behind the T-299 desk verdict (notes/t299_veto.md, section 7 ranks 1 to 4).

Geometry: notes/t289_end_cell_profile.md section 1 moved to a 3 T central field with the physical ends held fixed
(25 T choke T, 1.5 T dip b at -30 kV, 4.15 T peak p at +180 kV, 8 T outer mirror O at -180 kV, 0.25 T wall W at -210 kV,
L = 6 m, I = L sqrt(2 ln(25/3)/A), J = L sqrt(2 D/A), E = 40 m, a = 1.644 sqrt(3/B)).  Deterministic FP64 quadrature only:
no GPU, no random numbers.  Energies in keV, potentials in kV, pressures in MPa, lengths in m, n in units of n0 = 5e19.

Items (numbers as in the T-300 brief):
  1. Inlet charge on C->T.  The sag d = -e Phi / T_i = delta 4 (R - r)(r - 1)/(R - 1)^2 (r = B/3, R = 25/3, delta = sag depth at
     r_m = (R + 1)/2, B = 14 T).  Ion effective potential U(r) = r k - d(r) is convex in r on C->T, so the prefix and suffix
     maxima sit at the end points and the occupied pitch sets are exact intervals:
        outward ray at station r_s occupied (reached from C)   iff  xi^2 >= a = 1 - r_s (1 - d_s / y)
        it turns back before T                                 iff  xi^2 <  b = 1 - (r_s / R)(1 - d_s / y)
     (y = local kinetic energy / T_i, xi = v_par / v).  The local distribution on occupied orbits is exp(d_s) times the
     zero-potential Maxwellian (Liouville).  Two closures for ions that pass T: all return (reflecting plug; every orbit
     reached from C is occupied in both signs) and none return (inward sign only for rays turning before T).  Orbits not
     reached from C (trapped in the sag) are empty in both closures.  Electrons: the filled upper bound n_ec exp(-d T_i/T_e).
  2. Sloshing-ion inventory between the true turning points for uniform orbit flux in eps = E_par at p over 13-25 keV.
  3. Geometric weights G = a^4 (l'^2/4 - l''/2), l = ln B, by segment; G.P on the T-299 section 2.2 surrogate, with the beam
     replaced by the orbit-weighted one from item 2, and with each pressure component switched off; the section 2.4
     electron-connection measure.
  4. Choke radiation, T-299 section 5 (first half of rank 4 only).

Usage: t300_veto_check.py [--out findings/t300_veto_check.json]
"""
import argparse
import functools
import hashlib
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import erfc

ROOT = Path(__file__).resolve().parents[1]

# ---------------------------------------------------------------- geometry at 3 T, physical ends fixed
B0, BT, BB, BP, BO, BW = 3.0, 25.0, 1.5, 4.15, 8.0, 0.25
TI = 30.0
R = BT/B0
RB = BB/B0
RM = (R + 1)/2
L = 6.0
A = math.log(BT/BB)
D = math.log(BO/BB)
I_LEN = L*math.sqrt(2*math.log(R)/A)
J_LEN = L*math.sqrt(2*D/A)
E_LEN = 40.0
A_C = 1.644
Q = 360.0/(BO - BP)**2                       # kV/T^2 on p->O
U_P = (2/math.pi)*math.acos((math.log(BO/BP)/D)**0.25)
Z_P = L + U_P*J_LEN
Z_O = L + J_LEN
C_POLY = (BP - BB)/(7*(BT - BB))             # F'(0) matches the T->b slope
A2_POLY = (Q/TI)*(BP - BB)**2/7              # F''(1) = -2 a2 matches the p->O curvature
DELTA_M = (R - 1)/(4*(R - RB))               # 0.23404, the C2 continuation of the T->b slope
DELTA_OLD = 1/4.7                            # 0.21277, the old T-289 amplitude (-6.38 kV) at r = 3 of 5 T
N_EC = 1.0322
ALPHA_C = N_EC - 1.0                         # fast-alpha charge at C carried by n_ec

# sloshing D (T-284 reference ray, T-299 sections 2.2 and 3.2)
W_S = 445.0
EPERP_B = 265.0*BB/BP                        # 95.78 keV at b (note rounds to 95.8)
EPAR_B = 475.0 - EPERP_B                     # 379.2 keV at b (note rounds to 379)
NS_B = 0.0264
KEV_MPA = 0.00801                            # n0 keV in MPa (5e19 * 1.602e-16 J)
PTH_C, PFAST_C = 0.962, 1.26 - 0.962         # core P on C->T, thermal and fast parts


def radius(B):
    return A_C*np.sqrt(B0/np.asarray(B, float))


def hfun(s):
    c = np.cos(np.pi*s/2)
    return c**4, -2*np.pi*c**3*np.sin(np.pi*s/2), np.pi**2*c**2*(3 - 4*c**2)


def poly(t):
    return 3*t**2 - 2*t**3 + C_POLY*t*(1 - t)**2 + (3 - C_POLY - A2_POLY)*t**2*(1 - t)**2


def seg(name, u, delta=DELTA_M):
    """Field, ln B derivatives in z, z and potential on one segment, u in [0, 1]:
    ct from C (0) to T (1); tb from T to b; bp and pO are the two pieces of b->O split at the peak (u over b->O);
    oW from O to W.  Returns dict(B, lz, lzz, z, phi, ell) with ell the segment length per unit u."""
    u = np.asarray(u, float)
    if name == "ct":
        h, h1, h2 = hfun(1 - u)                      # s = -z/I = 1 - u
        B = B0*np.exp(math.log(R)*h)
        lz = math.log(R)*h1*(-1/I_LEN)
        lzz = math.log(R)*h2/I_LEN**2
        r = B/B0
        phi = -TI*delta*4*(R - r)*(r - 1)/(R - 1)**2
        return dict(B=B, lz=lz, lzz=lzz, z=-I_LEN*(1 - u), phi=phi, ell=I_LEN)
    if name == "tb":
        B = BT*np.exp(-A*np.sin(np.pi*u/2)**2)
        lz = -A*(np.pi/(2*L))*np.sin(np.pi*u)
        lzz = -A*np.pi**2/(2*L**2)*np.cos(np.pi*u)
        return dict(B=B, lz=lz, lzz=lzz, z=L*u, phi=-TI*(BT - B)/(BT - BB), ell=L)
    if name in ("bp", "pO", "bO"):
        h, h1, h2 = hfun(u)
        B = BO*np.exp(-D*h)
        lz = -D*h1/J_LEN
        lzz = -D*h2/J_LEN**2
        phi = np.where(u <= U_P, TI*(-1 + 7*poly(np.clip((B - BB)/(BP - BB), 0, 1))), 180.0 - Q*(B - BP)**2)
        return dict(B=B, lz=lz, lzz=lzz, z=L + J_LEN*u, phi=phi, ell=J_LEN)
    if name == "oW":
        Z = 1 + 31*u**4
        B = BO/Z
        lu = -124*u**3/Z
        luu = -372*u**2/Z + (124*u**3)**2/Z**2
        return dict(B=B, lz=lu/E_LEN, lzz=luu/E_LEN**2, z=Z_O + E_LEN*u, phi=-180.0 - TI*(BO - B)/7.75, ell=E_LEN)
    raise KeyError(name)


SEG_U = {"ct": (0.0, 1.0), "tb": (0.0, 1.0), "bp": (0.0, U_P), "pO": (U_P, 1.0), "oW": (0.0, 1.0)}
SEG_GEOM = {"ct": "ct", "tb": "tb", "bp": "bO", "pO": "bO", "oW": "oW"}


def G_u(name, u):
    """Geometric weight per unit u, m^3: a^4 (l_z^2/4 - l_zz/2) times the segment length."""
    g = seg(SEG_GEOM[name], u)
    return radius(g["B"])**4*(g["lz"]**2/4 - g["lzz"]/2)*g["ell"]


def G_z_at(z):
    """Geometric weight per metre of z on T->b, b->p and p->O."""
    z = np.asarray(z, float)
    out = np.empty_like(z)
    m = z <= L
    g = seg("tb", z[m]/L)
    out[m] = radius(g["B"])**4*(g["lz"]**2/4 - g["lzz"]/2)
    g = seg("bO", (z[~m] - L)/J_LEN)
    out[~m] = radius(g["B"])**4*(g["lz"]**2/4 - g["lzz"]/2)
    return out


def B_phi_at(z):
    z = np.asarray(z, float)
    B = np.empty_like(z)
    phi = np.empty_like(z)
    m = z <= L
    g = seg("tb", z[m]/L)
    B[m], phi[m] = g["B"], g["phi"]
    g = seg("bO", (z[~m] - L)/J_LEN)
    B[~m], phi[~m] = g["B"], g["phi"]
    return B, phi


def z_of_B_tb(B):
    return (2*L/math.pi)*math.asin(math.sqrt(math.log(BT/B)/A))


def z_of_B_bO(B):
    return L + J_LEN*(2/math.pi)*math.acos((math.log(BO/B)/D)**0.25)


# ---------------------------------------------------------------- item 1: inlet charge
def w_y(y):
    return 2/math.sqrt(math.pi)*np.sqrt(y)*np.exp(-y)


def d_local(rs, delta):
    return delta*4*(R - rs)*(rs - 1)/(R - 1)**2


def pitch(y, ds, rs):
    """(outward occupied measure, inward measure turning before T) over |xi| in [0, 1] for local energy y."""
    if y <= ds:
        return 0.0, 0.0
    a = 1 - rs*(1 - ds/y)
    b = 1 - (rs/R)*(1 - ds/y)
    sa = math.sqrt(a) if a > 0 else 0.0
    sb = math.sqrt(min(b, 1.0)) if b > 0 else 0.0
    return 1 - sa, max(sb - sa, 0.0)


def ion_density(rs, delta, closure):
    """Full collisionless fuel density at station r_s for sag depth delta (at r_m); closure 'all' or 'none'."""
    ds = d_local(rs, delta)
    y0 = ds/(1 - 1/rs)
    if closure == "all":
        f = lambda y: w_y(y)*pitch(y, ds, rs)[0]
    else:
        f = lambda y: w_y(y)*0.5*sum(pitch(y, ds, rs))
    pts = [ds, y0] if y0 > ds else [ds]
    val = 0.0
    edges = pts + [max(pts[-1], 1.0) + 40.0]
    for lo, hi in zip(edges[:-1], edges[1:]):
        val += quad(f, lo, hi, epsabs=1e-14, epsrel=1e-12, limit=200)[0]
    val += quad(f, edges[-1], np.inf, epsabs=1e-16, limit=200)[0]
    return math.exp(ds)*val


def lb_note(rs, delta):
    """The T-299 section 1 lower bound: y >= y0, outward all, inward |xi| < sqrt(1 - r_s/R)."""
    ds = d_local(rs, delta)
    y0 = ds/(1 - 1/rs)
    g = erfc(math.sqrt(y0)) + 2/math.sqrt(math.pi)*math.sqrt(y0)*math.exp(-y0)
    return math.exp(ds)*(1 + math.sqrt(1 - rs/R))/2*g


def lb_tight(rs, delta):
    """Same subset with the exact turn-before-T pitch sqrt(b) (= sqrt(.44 + .56 d/y) at r_m)."""
    ds = d_local(rs, delta)
    y0 = ds/(1 - 1/rs)
    f = lambda y: w_y(y)*0.5*(1 + math.sqrt(min(1.0, 1 - (rs/R)*(1 - ds/y))))
    lo = max(y0, 1e-300)
    return math.exp(ds)*(quad(f, lo, lo + 40, epsabs=1e-14, epsrel=1e-12, limit=200)[0]
                         + quad(f, lo + 40, np.inf, epsabs=1e-16)[0])


def ne_up(rs, delta, Te, nec=N_EC):
    return nec*math.exp(-d_local(rs, delta)*TI/Te)


def alpha_map(rs):
    """Fast-alpha charge at r_s for an isotropic trapped population with an empty loss cone (kV potentials negligible)."""
    return ALPHA_C*math.sqrt(1 - rs/R)/math.sqrt(1 - 1/R)


def first_cross(fun, lo, hi, n=121):
    """Smallest root of fun on [lo, hi] by a grid then brentq, or None."""
    xs = np.linspace(lo, hi, n)
    vs = [fun(x) for x in xs]
    for i in range(n - 1):
        if vs[i] == 0:
            return float(xs[i])
        if vs[i]*vs[i + 1] < 0:
            return float(brentq(fun, xs[i], xs[i + 1], xtol=1e-12))
    return None


def item1():
    out = {}
    TES = [34, 30, 25, 24, 20, 15]
    out["delta_m"] = DELTA_M
    out["phi_m_kV"] = -TI*DELTA_M
    out["y0_m"] = DELTA_M/(1 - 1/RM)
    out["fuel_lower_bound_note"] = {f"{d:.4f}": lb_note(RM, d) for d in (DELTA_M, DELTA_OLD)}
    out["fuel_lower_bound_tight"] = {f"{d:.4f}": lb_tight(RM, d) for d in (DELTA_M, DELTA_OLD)}
    out["fuel_full_none_return_m"] = {f"{d:.4f}": ion_density(RM, d, "none") for d in (DELTA_M, DELTA_OLD)}
    out["fuel_full_all_return_m"] = {f"{d:.4f}": ion_density(RM, d, "all") for d in (DELTA_M, DELTA_OLD)}
    out["electron_upper_m"] = {f"{d:.4f}": {str(t): {"1.0322": ne_up(RM, d, t), "1.1322": ne_up(RM, d, t, 1.1322)}
                                             for t in TES} for d in (DELTA_M, DELTA_OLD)}
    # (a) bounds against delta at 30 and 24 keV, station m
    grid = np.round(np.arange(0, 0.3001, 0.01), 4)
    out["scan_m"] = [dict(delta=float(d), lb_note=lb_note(RM, d), lb_tight=lb_tight(RM, d),
                          none=ion_density(RM, d, "none"), all=ion_density(RM, d, "all"),
                          ne30=ne_up(RM, d, 30), ne24=ne_up(RM, d, 24)) for d in grid]
    cross = {}
    for Te in TES:
        cross[str(Te)] = dict(
            lb_note=first_cross(lambda d: lb_note(RM, d) - ne_up(RM, d, Te), 0, 0.30, 61),
            lb_tight=first_cross(lambda d: lb_tight(RM, d) - ne_up(RM, d, Te), 0, 0.30, 61),
            none=first_cross(lambda d: ion_density(RM, d, "none") - ne_up(RM, d, Te), 0, 0.30, 61))
    out["largest_delta_lb_below_ne_m"] = cross
    # (b) windows by station: n_none <= n_e <= n_all, two electron normalisations
    stations = {"2": 2.0, "4.667": RM, "7": 7.0}
    win = {}
    dgrid = np.round(np.arange(0, 0.3001, 0.0025), 5)
    for sname, rs in stations.items():
        rows = []
        for d in dgrid:
            rows.append(dict(delta=float(d), d_local=d_local(rs, d), none=ion_density(rs, d, "none"),
                             all=ion_density(rs, d, "all")))
        res = {"r": rs, "B_T": rs*B0, "alpha_charge": alpha_map(rs), "scan_every_0.01": [r for r in rows if abs(r["delta"]*100 - round(r["delta"]*100)) < 1e-9]}
        for Te in (30, 24):
            for lab, nec, alp in (("fuel_only_nec1", 1.0, 0.0), ("nec1.0322_with_alpha", N_EC, alpha_map(rs))):
                lo_f = lambda d: ion_density(rs, d, "all") + alp - ne_up(rs, d, Te, nec)    # >= 0 needed
                hi_f = lambda d: ne_up(rs, d, Te, nec) - ion_density(rs, d, "none") - alp  # >= 0 needed
                ok = [(r["all"] + alp - ne_up(rs, r["delta"], Te, nec) >= -1e-12) and
                      (ne_up(rs, r["delta"], Te, nec) - r["none"] - alp >= -1e-12) for r in rows]
                if any(ok):
                    i0 = ok.index(True)
                    i1 = len(ok) - 1 - ok[::-1].index(True)
                    lo = 0.0 if i0 == 0 and lo_f(0.0) >= -1e-12 else brentq(lo_f, dgrid[i0 - 1], dgrid[i0], xtol=1e-12)
                    hi = 0.30 if i1 == len(ok) - 1 else brentq(hi_f, dgrid[i1], dgrid[i1 + 1], xtol=1e-12)
                    w = dict(delta_lo=float(lo), delta_hi=float(hi), kV_lo=-TI*float(lo), kV_hi=-TI*float(hi),
                             d_local_lo=d_local(rs, lo), d_local_hi=d_local(rs, hi),
                             kV_local_hi=-TI*d_local(rs, hi), contiguous=all(ok[i0:i1 + 1]),
                             margin_at_0=dict(all_minus_ne=lo_f(0.0), ne_minus_none=hi_f(0.0)))
                else:
                    w = None
                res[f"window_{Te}keV_{lab}"] = w
        win[sname] = res
    out["windows"] = win
    return out


# ---------------------------------------------------------------- item 2: sloshing inventory
@functools.lru_cache(maxsize=None)
def _leggauss(n):
    return np.polynomial.legendre.leggauss(n)


def gl(n, a, b):
    x, w = _leggauss(n)
    return 0.5*(b - a)*x + 0.5*(b + a), 0.5*(b - a)*w


def slosh_F(z, eps):
    mu = (265.0 - eps)/BP
    B, phi = B_phi_at(z)
    return W_S - phi - mu*B, B, phi, mu


def turns(eps):
    mu = (265.0 - eps)/BP
    B1 = (W_S + TI*BT/(BT - BB))/(mu + TI/(BT - BB))
    dB1 = 2*eps/(mu + math.sqrt(mu*mu - 4*Q*eps))
    B2 = BP + dB1
    return z_of_B_tb(B1), z_of_B_bO(B2), B1, B2, mu


def inventory(n_eps, n_z):
    """Per-end inventory integrals for uniform orbit flux in eps on [13, 25]."""
    ee, we = gl(n_eps, 13.0, 25.0)
    tt, wt = gl(n_z, 0.0, math.pi/2)
    zz, wz = gl(n_z, 0.0, 1.0)
    acc = {k: 0.0 for k in ("I0_tb", "I0_bp", "I0_pt", "Ik", "IG_tb", "IG_bp", "IG_pt")}
    nb = 0.0
    np_p = 0.0
    turn_rows = []
    for eps, w in zip(ee, we):
        z1, z2, B1, B2, mu = turns(eps)
        nb += w/math.sqrt(W_S + 30.0 - mu*BB)
        np_p += w/math.sqrt(eps)
        turn_rows.append((float(eps), z1, z2, B1, B2))
        pieces = {
            "tb": (z1 + (L - z1)*np.sin(tt)**2, (L - z1)*np.sin(2*tt)*wt),
            "bp": (L + (Z_P - L)*zz, (Z_P - L)*wz),
            "pt": (Z_P + (z2 - Z_P)*np.sin(tt)**2, (z2 - Z_P)*np.sin(2*tt)*wt),
        }
        for k, (z, dz) in pieces.items():
            F, B, phi, _ = slosh_F(z, eps)
            F = np.maximum(F, 1e-300)
            inv = dz/np.sqrt(F)
            acc["I0_" + k] += w*inv.sum()
            acc["Ik"] += w*(inv*(W_S - phi)).sum()
            acc["IG_" + k] += w*(inv*G_z_at(z)*(B/BB)*(mu*B + 2*F)).sum()
    res = {k: v/nb for k, v in acc.items()}
    res["L_eff"] = res["I0_tb"] + res["I0_bp"] + res["I0_pt"]
    res["n_p"] = NS_B*(BP/BB)*np_p/nb
    res["turns"] = turn_rows
    return res


def slosh_at(z, n=400):
    """Fixed-z orbit-weighted slosh density and P = p_perp + p_par (MPa) by the eps integral over connected orbits."""
    ee, we = gl(n, 13.0, 25.0)
    nb = float(np.sum(we/np.sqrt(W_S + 30.0 - (265.0 - ee)/BP*BB)))
    mu = (265.0 - ee)/BP
    B, phi = B_phi_at(np.array([z]))
    B, phi = float(B[0]), float(phi[0])
    F0 = W_S - phi - 265.0*B/BP                       # F = F0 + eps B / 4.15
    lo, hi = 13.0, 25.0
    if z < L or z > Z_P:
        lo = max(lo, -F0*BP/B)                      # F >= 0 here (F rises towards b on T->b)
    if z > Z_P:
        hi = min(hi, 265.0 - 2*Q*BP*(B - BP))          # still before the outer saddle: B - 4.15 <= mu/2q
    if lo >= hi:
        return dict(B=B, n=0.0, P=0.0, connected=False)
    s, ws = gl(n, 0.0, 1.0)                            # eps = lo + (hi - lo) s^2 removes the root at lo
    eps = lo + (hi - lo)*s**2
    dw = 2*(hi - lo)*s*ws
    F = np.maximum(F0 + eps*B/BP, 1e-300)
    m = (265.0 - eps)/BP
    if z > Z_P:
        ok = (B - BP) <= m/(2*Q)
        dw = dw*ok
    n_rel = float(np.sum(dw/np.sqrt(F)))/nb
    P_rel = float(np.sum(dw*(m*B + 2*F)/np.sqrt(F)))/nb
    return dict(B=B, n=NS_B*(B/BB)*n_rel, P=KEV_MPA*NS_B*(B/BB)*P_rel, connected=True)


def item2():
    lo = inventory(16, 32)
    hi = inventory(32, 64)
    coef = 2*math.pi*radius(BB)**2*NS_B*KEV_MPA*475.0
    kin = 2*math.pi*radius(BB)**2*NS_B*KEV_MPA
    out = {}
    for lab, r in (("16x32", lo), ("32x64", hi)):
        out[lab] = dict(L_eff=r["L_eff"], L_tb=r["I0_tb"], L_bp=r["I0_bp"], L_p_to_turn=r["I0_pt"],
                        U_inj_MJ=coef*r["L_eff"], MW_at_0p3s=coef*r["L_eff"]/0.3, U_kin_MJ=kin*r["Ik"],
                        n_b=NS_B, n_p=r["n_p"],
                        J_beam_orbit_MJ_per_end=dict(tb=KEV_MPA*NS_B*r["IG_tb"], bp=KEV_MPA*NS_B*r["IG_bp"],
                                                     pt=KEV_MPA*NS_B*r["IG_pt"]))
    out["coef_MJ_per_m"] = coef
    out["rel_change_L_eff"] = hi["L_eff"]/lo["L_eff"] - 1
    out["rel_change_U_kin"] = hi["Ik"]/lo["Ik"] - 1
    jl = sum(out["16x32"]["J_beam_orbit_MJ_per_end"].values())
    jh = sum(out["32x64"]["J_beam_orbit_MJ_per_end"].values())
    out["rel_change_J_beam"] = jh/jl - 1
    t = hi["turns"]
    out["turn_range"] = dict(inner_B=[min(r[3] for r in t), max(r[3] for r in t)],
                             inner_z=[min(r[1] for r in t), max(r[1] for r in t)],
                             outer_B=[min(r[4] for r in t), max(r[4] for r in t)],
                             outer_z_minus_zp=[min(r[2] for r in t) - Z_P, max(r[2] for r in t) - Z_P])
    # disconnected outer branch: where F > 0 again beyond the saddle, up to O, for eps = 13 and 25
    dis = {}
    for eps in (13.0, 25.0):
        mu = (265.0 - eps)/BP
        dB2 = (mu + math.sqrt(mu*mu - 4*Q*eps))/(2*Q)
        dis[str(eps)] = dict(reopens_at_B=BP + dB2, F_at_O=eps - mu*(BO - BP) + Q*(BO - BP)**2,
                             length_m=(Z_O - z_of_B_bO(BP + dB2)) if BP + dB2 < BO else 0.0, counted=False)
    out["disconnected_outer_branch"] = dis
    # station profile of the orbit-weighted beam against the surrogate
    zc = z_of_B_tb(6.12)
    st = {}
    for name, z in (("b", L), ("p", Z_P), ("connector_6.12T", zc), ("O", Z_O)):
        s = slosh_at(z)
        sn, sp = surrogate_slosh(z)
        st[name] = dict(s, surrogate_n=sn, surrogate_P=sp)
    out["stations"] = st
    return out


# ---------------------------------------------------------------- item 3: G and G.P
def slosh_surrogate_from(B, phi, cap_stress=False):
    s = B/BB
    K = W_S - phi
    eperp = EPERP_B*s
    epar = K - eperp
    if epar < -1e-9:
        return 0.0, 0.0
    epar = max(epar, 0.0)
    n = NS_B*s*math.sqrt(EPAR_B/max(epar, 18.8))
    P = KEV_MPA*n*(eperp + 2*(max(epar, 18.8) if cap_stress else epar))
    return n, P


def surrogate_slosh(z):
    B, phi = B_phi_at(np.array([z]))
    if z > Z_P + 1e-12:
        return 0.0, 0.0
    return slosh_surrogate_from(float(B[0]), float(phi[0]))


def pressure(segname, u, comps, beam="surrogate", cap_stress=False):
    """Surrogate P (MPa) at u on a segment as a dict of components."""
    if segname == "ct":
        return {"core_thermal": PTH_C, "core_fast": PFAST_C}
    g = seg(SEG_GEOM[segname], np.array([u]))
    B, phi, z = float(g["B"][0]), float(g["phi"][0]), float(g["z"][0])
    s = B/BB
    out = {}
    hot = 0.10*math.sqrt(max(0.0, 4 - 3*s))
    if segname == "tb":
        out["cold"] = 0.04 + 0.96*(B - BB)/(BT - BB)
        out["hot"] = hot
        out["beam"] = slosh_surrogate_from(B, phi, cap_stress)[1] if beam == "surrogate" else 0.0
        out["warm"] = 0.0
    elif segname == "bp":
        F = (phi + 30)/210
        out["cold"] = 0.04*(1 - F)
        out["hot"] = hot
        out["beam"] = slosh_surrogate_from(B, phi, cap_stress)[1] if beam == "surrogate" else 0.0
        out["warm"] = 0.39*F
    elif segname == "pO":
        if beam == "surrogate":
            out["warm"] = 1.1*math.exp(-(z - Z_P)/0.28)      # the note's total on p->O, beam included
        else:
            out["warm"] = 0.39*math.exp(-(z - Z_P)/0.28)     # warm part only; the beam comes from the orbits
        out["cold"] = out["hot"] = out["beam"] = 0.0
    else:
        out = {"cold": 0.0, "hot": 0.0, "beam": 0.0, "warm": 0.0}
    return {k: v for k, v in out.items() if k in comps}


def u_of_B(segname, B):
    if segname == "tb":
        return z_of_B_tb(B)/L
    return (z_of_B_bO(B) - L)/J_LEN


def breakpoints(segname):
    pts = []
    if segname == "tb":
        # inner turn of the reference ray: 445 - Phi(B) = EPERP_B B/1.5 with Phi = -30 (25 - B)/23.5
        Bt = (W_S + TI*BT/(BT - BB))/(EPERP_B/BB + TI/(BT - BB))
        Bc = (W_S + TI*BT/(BT - BB) - 18.8)/(EPERP_B/BB + TI/(BT - BB))
        pts += [u_of_B("tb", Bt), u_of_B("tb", Bc), u_of_B("tb", 2.0)]
    if segname == "bp":
        pts.append(u_of_B("bp", 2.0))
        f = lambda uu: float(W_S - seg("bO", np.array([uu]))["phi"][0] - EPERP_B*float(seg("bO", np.array([uu]))["B"][0])/BB) - 18.8
        try:
            pts.append(brentq(f, 1e-9, U_P - 1e-9, xtol=1e-13))
        except ValueError:
            pass
    lo, hi = SEG_U[segname]
    return sorted(p for p in pts if lo < p < hi)


def seg_integral(segname, fun):
    lo, hi = SEG_U[segname]
    edges = [lo] + breakpoints(segname) + [hi]
    return sum(quad(fun, a, b, epsabs=1e-12, epsrel=1e-11, limit=400)[0] for a, b in zip(edges[:-1], edges[1:]))


COMPS = ("core_thermal", "core_fast", "cold", "beam", "hot", "warm")


def item3(beam_orbit):
    out = {}
    gint = {s: seg_integral(s, lambda u, s=s: float(G_u(s, np.array([u]))[0])) for s in ("ct", "tb", "bp", "pO", "oW")}
    out["intG_m3"] = gint
    out["intG_ct_identity"] = -3*A_C**4/(4*I_LEN)*quad(
        lambda u: float(((np.exp(-math.log(R)*hfun(u)[0]))*(-math.log(R))*hfun(u)[1])**2), 0, 1, epsabs=1e-13)[0]
    out["intG_oW_exact"] = radius(BO)**4/40*(62 + 1922/7)
    out["intG_bO_hand_check_at_u"] = {f"{u:.4f}": float(G_u("bp", np.array([u]))[0]) for u in (0, 1/16, 2/16, 3/16, 4/16, 5/16, 6/16, U_P)}
    out["intG_tb_at_eighths"] = [float(G_u("tb", np.array([k/8]))[0]) for k in range(9)]

    def by_comp(segname, comp, beam="surrogate", cap=False):
        return seg_integral(segname, lambda u: float(G_u(segname, np.array([u]))[0])
                            * pressure(segname, u, (comp,), beam, cap).get(comp, 0.0))
    table = {}
    for segname in ("ct", "tb", "bp", "pO"):
        table[segname] = {c: by_comp(segname, c) for c in COMPS}
    out["GP_surrogate_MJ"] = table
    tot = {s: sum(v.values()) for s, v in table.items()}
    out["GP_surrogate_by_segment"] = tot
    out["GP_surrogate_total"] = sum(tot.values())
    out["GP_surrogate_total_cap_stress"] = sum(by_comp(s, "beam", cap=True) - table[s]["beam"] for s in ("tb", "bp")) + out["GP_surrogate_total"]
    out["switch_off_surrogate"] = {c: out["GP_surrogate_total"] - sum(table[s][c] for s in table) for c in COMPS}
    out["thermal_only_core"] = out["GP_surrogate_total"] - sum(table[s]["core_fast"] for s in table)
    # orbit-weighted beam replacing the surrogate beam (p->O keeps only the warm .39 part)
    orb = {}
    for segname in ("ct", "tb", "bp", "pO"):
        orb[segname] = {c: (table[segname][c] if c not in ("beam", "warm") or segname != "pO" else 0.0) for c in COMPS}
        orb[segname]["beam"] = 0.0
    orb["pO"]["warm"] = by_comp("pO", "warm", beam="orbit")
    orb["tb"]["beam"] = beam_orbit["tb"]
    orb["bp"]["beam"] = beam_orbit["bp"]
    orb["pO"]["beam"] = beam_orbit["pt"]
    out["GP_orbit_MJ"] = orb
    out["GP_orbit_by_segment"] = {s: sum(v.values()) for s, v in orb.items()}
    out["GP_orbit_total"] = sum(out["GP_orbit_by_segment"].values())
    out["switch_off_orbit"] = {c: out["GP_orbit_total"] - sum(orb[s][c] for s in orb) for c in COMPS}
    # section 2.4 electron-connection measure
    kev_J, n0 = 1.602176634e-16, 5e19
    a2 = quad(lambda u: float(radius(seg("oW", np.array([u]))["B"][0])**2)*E_LEN, 0, 1, epsabs=1e-12)[0]
    conn = {}
    for Te in (30.0, 24.0):
        flat = Te*kev_J*N_EC*n0*math.exp(-180.0/Te)*a2/1e6
        prof = Te*kev_J*N_EC*n0*quad(lambda u: float(radius(seg("oW", np.array([u]))["B"][0])**2
                                                    * math.exp(float(seg("oW", np.array([u]))["phi"][0])/Te))*E_LEN,
                                     0, 1, epsabs=1e-14)[0]/1e6
        conn[str(int(Te))] = dict(bound_MJ_at_minus180=flat, with_Phi_profile_MJ=prof,
                                  required_MJ_4J_surrogate=4*abs(out["GP_surrogate_total"]),
                                  shortfall_factor=4*abs(out["GP_surrogate_total"])/flat)
    out["int_a2_OW_m3"] = a2
    out["electron_connection"] = conn
    return out


# ---------------------------------------------------------------- item 4: choke radiation
SYNC_C = 23.29/300.0*(BT/B0)**1.75     # MW per metre at the 25 T reference (T-290 central 23.29 MW at 3 T)


def choke(Te, density=True):
    def ct(u):
        g = seg("ct", np.array([u]), DELTA_M)
        bt = float(g["B"][0])/BT
        dens = math.exp(float(g["phi"][0])/Te) if density else 1.0        # exp(-d 30/Te)
        return bt**1.75*math.sqrt(dens)

    def tb(u):
        g = seg("tb", np.array([u]))
        bt = float(g["B"][0])/BT
        if not density or bt >= 1.0:
            return bt**1.75
        de = TI*(1 - bt)/((BT - BB)/BT)/Te
        n = math.exp(-de) - math.sqrt(1 - bt)*math.exp(-de/(1 - bt))
        return bt**1.75*math.sqrt(max(n, 0.0))
    mct = quad(ct, 0, 1, epsabs=1e-13)[0]
    mtb = quad(tb, 0, 1, epsabs=1e-13)[0]
    L25 = 2*(I_LEN*mct + L*mtb)
    tf = (Te/TI)**2.5*(1 + 2.5*Te/511)/(1 + 2.5*TI/511)
    # thin-emission cap: ratio of the thick local rule to 6.21e-17 B^2 n T, normalised to the 3 T centre
    pc = 23.29e6/(math.pi*A_C**2*300.0)
    worst = 0.0
    for name in ("ct", "tb"):
        for u in np.linspace(0, 1, 401):
            g = seg(name, np.array([u]), DELTA_M)
            B = float(g["B"][0])
            thick = pc*(B/B0)**2.5*math.sqrt(A_C/float(radius(B)))*tf
            thin = 6.21e-17*B*B*N_EC*5e19*Te
            worst = max(worst, thick/thin)
    tb8 = [tb(k/8) for k in range(9)]
    ct8 = [ct(1 - k/8) for k in range(9)]
    return dict(mean_T_to_C=mct, mean_T_to_b=mtb, metres_T_to_C=I_LEN*mct, metres_T_to_b=L*mtb, L25_both_ends=L25,
                P_MW=SYNC_C*L25*tf, thick_over_thin_max_full_density=worst, integrand_T_to_C_eighths=ct8,
                integrand_T_to_b_eighths=tb8)


def item4():
    return dict(coef_MW_per_m=SYNC_C,
                **{f"{t}keV": choke(float(t)) for t in (30, 24, 20)},
                full_density_30keV=choke(30.0, density=False))


# ---------------------------------------------------------------- main
def sha(p):
    return hashlib.sha256((ROOT/p).read_bytes()).hexdigest()[:16]


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="findings/t300_veto_check.json")
    args = ap.parse_args(argv)
    t0 = time.perf_counter()
    res = dict(test="T-300", geometry=dict(B0=B0, R=R, r_m=RM, I=I_LEN, J=J_LEN, L=L, E=E_LEN, u_p=U_P, z_p=Z_P,
                                           a={k: float(radius(v)) for k, v in
                                              (("C", B0), ("T", BT), ("b", BB), ("p", BP), ("O", BO), ("W", BW))},
                                           poly_c=C_POLY, poly_a2=A2_POLY, q_kV_T2=Q))
    t = time.perf_counter()
    res["item1"] = item1()
    res["seconds_item1"] = time.perf_counter() - t
    t = time.perf_counter()
    res["item2"] = item2()
    res["seconds_item2"] = time.perf_counter() - t
    t = time.perf_counter()
    res["item3"] = item3(res["item2"]["32x64"]["J_beam_orbit_MJ_per_end"])
    res["seconds_item3"] = time.perf_counter() - t
    t = time.perf_counter()
    res["item4"] = item4()
    res["seconds_item4"] = time.perf_counter() - t
    res["seconds_total"] = time.perf_counter() - t0
    res["sources"] = {p: sha(p) for p in ("scripts/t300_veto_check.py", "notes/t299_veto.md",
                                           "notes/t289_end_cell_profile.md")}
    out = ROOT/args.out
    out.write_text(json.dumps(res, indent=1, sort_keys=True, default=float) + "\n", encoding="utf-8")
    i1, i2, i3, i4 = res["item1"], res["item2"], res["item3"], res["item4"]
    print("item1 LB note", i1["fuel_lower_bound_note"], "tight", i1["fuel_lower_bound_tight"])
    print("item1 none", i1["fuel_full_none_return_m"], "all", i1["fuel_full_all_return_m"])
    print("item1 cross", json.dumps(i1["largest_delta_lb_below_ne_m"]))
    for s, w in i1["windows"].items():
        print("item1 window", s, {k: (None if v is None else (round(v["delta_lo"], 4), round(v["delta_hi"], 4)))
                                   for k, v in w.items() if k.startswith("window")})
    print("item2", json.dumps(i2["32x64"]), "dL", i2["rel_change_L_eff"])
    print("item3 G", json.dumps(i3["intG_m3"]), "GP", i3["GP_surrogate_total"], "orbit", i3["GP_orbit_total"])
    print("item3 by seg", json.dumps(i3["GP_surrogate_by_segment"]), json.dumps(i3["GP_orbit_by_segment"]))
    print("item3 switch", json.dumps(i3["switch_off_surrogate"]), json.dumps(i3["switch_off_orbit"]))
    print("item4", {k: (v["L25_both_ends"], v["P_MW"]) for k, v in i4.items() if isinstance(v, dict)})
    print(f"done: {res['seconds_total']:.2f} s -> {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
