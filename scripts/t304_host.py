"""T-304 host module (FP64): end-cell profiles, baths, source, the static template on slices, the face-sum orbit
oracle, charge targets and the analytic gate references.

Specification: notes/t304_sloshing_spec.md (the Astra desk), with the chair's rulings in the T-304 lab-record row.
Units are T-298's (scripts/t298_geometry.py): r = B/5 T, phi = Phi/30 kV, y = W/30 keV, k = 5 mu/30 (mu in keV/T),
kinetic K/30 = u^2 = y - phi, F_par/30 = y - r k - phi, speeds in v* = vstar("D"), times in seconds. The geometry is
the sealed T-298 M profile; its fields are physical at the ends (T 25 T, b 1.5 T, p 4.15 T, O 8 T), so a 3 T centre
only changes the cross-section: two-end area 2 pi 1.644^2 (3 T / B). Sealed modules are imported, never edited:
t298_geometry, t298_pump_profile (fuel tables), t300_veto_check (orbit, inventory and slosh oracle), t276_alpha
(small-argument series), t284 reference numbers quoted from the spec.
"""
from __future__ import annotations

import json
import math
from functools import lru_cache

import numpy as np
from scipy.integrate import quad
from scipy.special import erf, erfcx, gammainc, kve

from c17_batches import ROOT
import t298_geometry as G
import t300_veto_check as V
from t276_alpha import series

# ---------------------------------------------------------------- constants
T0 = G.T_KEV                                   # 30 keV
N0 = G.N0                                      # 5e19 m^-3
E_CH = G.E_CH
VSTAR = G.vstar("D")
TAU_D = G.tau0("D")
E_INJ = 475.                                   # keV, injected kinetic energy at b
W_S = 445.                                     # keV, total energy (central reference zero)
EPS_LO, EPS_HI = 13., 25.                      # source band of eps = E_par at p
EPS_STAR = 32.35                               # outward saddle value at W = 445 (spec section 1)
Q_HILL = 360./3.85**2                          # kV/T^2 on p->O (24.29)
M_E = 5.48579909065e-4                         # electron mass, u
ME_MD = M_E/G.MASS["D"]
MEC2 = 510.99895                               # keV
C_LIGHT = 299792458.
BETA_STAR = VSTAR/C_LIGHT
A_C, B_C = 1.644, 3.0                          # plasma radius at the centre (m) and central field (T)
N_T_WARM, T_WARM = .38282, 120.                # warm electrons at the peak: uncut normalisation (n0), keV
N_HOT_B, K_HOT_B = .02, 820.                   # hot band at b (n0), keV
NS_B = V.NS_B                                  # .0264 template beam density at b
N_TEMPLATE = 35.9e6/(E_INJ*1e3*E_CH)           # 4.72e20 ions, T-300's 35.9 MJ at 475 keV
Q_TEMPLATE = N_TEMPLATE*E_CH                   # 75.6 C
U_TEMPLATE_MJ = 35.9
T298 = ROOT/"findings/t298_pump_profile.json"
T300 = ROOT/"findings/t300_veto_check.json"
LNL = 20.

SLICES = (("b10", "b", .10), ("b05", "b", .05), ("b025", "b", .025),
          ("p10", "p", .10), ("p05", "p", .05), ("p025", "p", .025),
          ("zone_b", "b", 1.5), ("zone_p", "p", .56))


# ---------------------------------------------------------------- geometry

def geometry(variant="base", refine=1, bin_refine=1):
    """The sealed T-298 M full geometry; variant 'outer0' replaces the p->O hill by the same quadratic in B ending at
    0 kV at the outer mirror: phi = 6 - (Q_/2)(r - .83)^2 (chair's control ii; C1 at p, curvature halved)."""
    g = G.full_geometry("M", refine, bin_refine)
    if variant == "outer0":
        ph = g.phi.copy()
        sl = slice(g.p_face, None)
        ph[sl] = 6.-.5*G.Q_*(g.r[sl]-.83)**2
        ph[g.p_face], ph[-1] = 6., 0.
        g = G.Geometry(name="M_full_outer0", z=g.z, r=g.r, phi=ph, r_x=1.60, phi_x=0., kick=g.kick, bin_of=g.bin_of,
                       nbins=g.nbins, Vp=g.Vp, full=True, p_face=g.p_face, b_face=g.b_face, L=g.L,
                       meta=dict(g.meta, variant="outer0"))
    elif variant != "base":
        raise KeyError(variant)
    g.meta.setdefault("variant", variant)
    return g


def q_hill(variant):
    return Q_HILL*(.5 if variant == "outer0" else 1.)


def phi_analytic(z, variant="base"):
    """Physical B (T) and Phi (kV) on the analytic T-300 profile (T at z = 0, b at 6 m, p, O)."""
    B, ph = V.B_phi_at(np.atleast_1d(np.asarray(z, float)))
    if variant == "outer0":
        far = np.atleast_1d(z) > V.Z_P
        ph = np.where(far, 180.-.5*V.Q*(B-V.BP)**2, ph)
    return B, ph


# ---------------------------------------------------------------- sloshing beam (frozen isotropic proxy)

def slosh_n(z, variant="base", n=400):
    """Orbit-weighted beam density (n0) at z: T-300's slosh_at algorithm with the variant's Phi and hill curvature
    (base: identical to V.slosh_at, checked in G0)."""
    ee, we = V.gl(n, EPS_LO, EPS_HI)
    nb = float(np.sum(we/np.sqrt(W_S+30.-(265.-ee)/V.BP*V.BB)))
    B, ph = phi_analytic(np.array([z]), variant)
    B, ph = float(B[0]), float(ph[0])
    F0 = W_S-ph-265.*B/V.BP
    lo, hi = EPS_LO, EPS_HI
    if z < V.L or z > V.Z_P:
        lo = max(lo, -F0*V.BP/B)
    if z > V.Z_P:
        hi = min(hi, 265.-2*q_hill(variant)*V.BP*(B-V.BP))
    if lo >= hi:
        return 0.
    s, ws = V.gl(n, 0., 1.)
    eps = lo+(hi-lo)*s**2
    dw = 2*(hi-lo)*s*ws
    F = np.maximum(F0+eps*B/V.BP, 1e-300)
    return NS_B*(B/V.BB)*float(np.sum(dw/np.sqrt(F)))/nb


DZ_FINE = .005


@lru_cache(maxsize=None)
def slosh_fine(variant="base", dz=DZ_FINE, n=400):
    """Fine uniform-z lookup (5 mm) of the beam density (n0) and q_s = sqrt(30/T_s), T_s = 2(445 - Phi)/3 keV."""
    zO = V.Z_O
    zf = np.arange(0., zO+dz, dz)
    if variant == "base":
        ds = np.array([V.slosh_at(float(z), n)["n"] for z in zf])
    else:
        ds = np.array([slosh_n(float(z), variant, n) for z in zf])
    _, ph = phi_analytic(zf, variant)
    Ts = 2*(W_S-ph)/3
    return zf, ds, np.sqrt(T0/Ts)


def slosh_integral(variant="base", dz=DZ_FINE):
    """Per-end n_rel integral of the lookup, int n (1.5/B) dz / .0264, against T-300's L_eff (10.53 m)."""
    zf, ds, _ = slosh_fine(variant, dz)
    B, _ = phi_analytic(zf, variant)
    f = ds*(V.BB/B)/NS_B
    return float(np.sum(.5*(f[1:]+f[:-1])*np.diff(zf)))


def slosh_n2_integral(variant="base", dz=DZ_FINE):
    """int n_s^2 dV over both ends (n0^2 m^3), the scattering-relevant integral of G1."""
    zf, ds, _ = slosh_fine(variant, dz)
    B, _ = phi_analytic(zf, variant)
    a = 2*math.pi*A_C**2*B_C/B
    f = ds**2*a
    return float(np.sum(.5*(f[1:]+f[:-1])*np.diff(zf)))


# ---------------------------------------------------------------- collision triples (unit density)

def triple(u, m_ratio, theta=1.):
    """(A, C, B_v) per unit density for a test D at speed u (v*) in a Maxwellian of mass ratio m_j/m_D at T_j = theta T0
    (spec section 3.1): q^2 = m_ratio/theta, C = P(3/2, q^2u^2)/(q^2u^3), B = erf(qu)/u - C/2, A = (1/theta + q^2) C."""
    u = np.atleast_1d(np.asarray(u, float))
    q2 = m_ratio/theta
    q = math.sqrt(q2)
    z = q2*u*u
    safe = np.where(u > 0, u, 1.)
    small = z <= .05
    c = np.where(small, 4*q*series(z, 3)/math.sqrt(math.pi), gammainc(1.5, z)/(q2*safe**3))
    e = np.where(small, 2*q*series(z, 1)/math.sqrt(math.pi), erf(q*u)/safe)
    b = e-c/2
    return np.column_stack([(1/theta+q2)*c, c, b])


def triple_quad(u, m_ratio, theta=1.):
    """Independent route for G0: P(3/2, x) by quadrature of (2/sqrt(pi)) sqrt(t) e^-t."""
    q2 = m_ratio/theta
    x = q2*u*u
    cuts = [0.]+[c for c in (1., 5., 20., 60.) if c < x]+[x]
    psi = sum(quad(lambda t: 2/math.sqrt(math.pi)*math.sqrt(t)*math.exp(-t), lo, hi, epsabs=0, epsrel=1e-13,
                   limit=400)[0] for lo, hi in zip(cuts, cuts[1:]))
    c = psi/(q2*u**3)
    b = math.erf(math.sqrt(q2)*u)/u-c/2
    return np.array([(1/theta+q2)*c, c, b])


RES, NTAB = 1024, 20*1024+1


@lru_cache(maxsize=None)
def electron_table(te):
    """(NTAB, 3) FP32 unit-density electron triple at T_e (keV), lnL = 20 (spec section 3.1)."""
    u = np.arange(NTAB)/RES
    t = triple(u, ME_MD, te/T0)
    if not (np.all(np.isfinite(t)) and np.all(t > 0)):
        raise ValueError("invalid electron table")
    return t.astype(np.float32)


def mj_inv_beta(Te):
    """<1/beta_e> of a Maxwell-Juttner electron gas at T_e (keV): (1 + 2 Th + 2 Th^2)/kve(2, 1/Th)."""
    th = Te/MEC2
    return (1+2*th+2*th*th)/kve(2, 1/th)


def warm_coef():
    """Slow-ion limit per unit warm density: C = B_v = (2/3) beta* <1/beta_e>, A/C = T0/T_p (relativistic),
    and the nonrelativistic comparison 4 q/(3 sqrt pi)."""
    c = 2/3*BETA_STAR*mj_inv_beta(T_WARM)
    q = math.sqrt(ME_MD/(T_WARM/T0))
    return dict(C=c, A=c*T0/T_WARM, C_nonrel=4*q/(3*math.sqrt(math.pi)))


# ---------------------------------------------------------------- end-cell baths on faces

def fuel_field():
    """T-298 M_iii frozen trapped field (2 x 32) and the stored passing bins."""
    c = json.loads(T298.read_bytes())["cases"]["M_iii"]
    return np.asarray(c["field_ftr"], float), np.asarray(c["fpass_bins"], float)


@lru_cache(maxsize=None)
def fpass(variant="base", refine=1, bin_refine=1):
    return G.fpass_faces(geometry(variant, refine, bin_refine))


def _x_nodes(x0, xmax=60., panels=2400, order=8):
    """Composite Gauss-Legendre on [0, xmax] with a graded cluster at the kink x0."""
    gr = [x0+d*2.**-m for m in range(0, 40) for d in (1., -1.)]
    edges = np.unique(np.concatenate([np.linspace(0, xmax, panels+1), [x0], gr]))
    edges = edges[(edges >= 0) & (edges <= xmax)]
    x, w = np.polynomial.legendre.leggauss(order)
    a, b = edges[:-1, None], edges[1:, None]
    return (a+(b-a)*.5*(x+1)).ravel(), ((b-a)*.5*w).ravel()


def n_conn_faces(geom, te, endpoint_only=False, xmax=60.):
    """Connected cold electrons (units n_ec = n0) on every face (spec section 3.4): T-launched filled elastic upper
    occupancy, V_in = max(0, max over the prefix T..z of L(z, z'; x, T_e)),
    n/n_ec = int exp(Phi/T_e - x - V) erfcx(sqrt V) dx. endpoint_only: prefix restricted to the faces T and b."""
    B, Ph = 5*np.asarray(geom.r, float), T0*np.asarray(geom.phi, float)
    out = np.zeros(geom.nf)
    for i in range(geom.nf):
        js = np.arange(i+1)
        if endpoint_only:
            js = np.array(sorted({0, min(i, geom.b_face), i}))
        a = B[js]/B[i]-1                       # slope in x
        c = (Ph[i]-Ph[js])/te                  # offset
        # kink: smallest x where max_j (a x + c) >= 0
        f = lambda x: np.max(a*x+c)
        if f(0.) >= 0:
            x0 = 0.
        elif f(xmax) < 0:
            x0 = xmax
        else:
            lo, hi = 0., xmax
            for _ in range(200):
                mid = .5*(lo+hi)
                lo, hi = (lo, mid) if f(mid) >= 0 else (mid, hi)
            x0 = hi
        x, w = _x_nodes(x0, xmax)
        Vin = np.maximum(0., np.max(a[:, None]*x[None, :]+c[:, None], axis=0))
        out[i] = float(np.dot(w, np.exp(Ph[i]/te-x-Vin)*erfcx(np.sqrt(Vin))))
    return out


def n_warm_faces(geom, nt=N_T_WARM, tp=T_WARM, xmax=60.):
    """Warm electrons truncated to the p-connected, b- and O-confined well (spec section 3.5), units n0."""
    B, Ph = 5*np.asarray(geom.r, float), T0*np.asarray(geom.phi, float)
    b, p, O = geom.b_face, geom.p_face, geom.nf-1
    out = np.zeros(geom.nf)
    for i in range(b, O+1):
        L = lambda j, x: (B[j]/B[i]-1)*x+(Ph[i]-Ph[j])/tp
        lo, hi = sorted((i, p))
        js = np.arange(lo, hi+1)
        x, w = _x_nodes(0., xmax)
        # extra breakpoints: where V_h crosses zero and the crossing of the two caps
        brk = []
        for j in (b, O):
            a = B[j]/B[i]-1
            if a != 0:
                brk.append(-(Ph[i]-Ph[j])/tp/a)
        if brk:
            xs = [v for v in brk if 0 < v < xmax]
            if xs:
                e2 = np.unique(np.concatenate([np.linspace(0, xmax, 2401)]+[np.array(xs)]+
                                              [np.array([v+d*2.**-m for m in range(40) for d in (1., -1.)])
                                               for v in xs]))
                e2 = e2[(e2 >= 0) & (e2 <= xmax)]
                gx, gw = np.polynomial.legendre.leggauss(8)
                aa, bb = e2[:-1, None], e2[1:, None]
                x, w = (aa+(bb-aa)*.5*(gx+1)).ravel(), ((bb-aa)*.5*gw).ravel()
        Vl = np.maximum(0., np.max(np.array([L(j, x) for j in js]), axis=0))
        Vh = np.minimum(L(b, x), L(O, x))
        ok = Vh > Vl
        val = np.where(ok, erf(np.sqrt(np.where(ok, Vh, 0.)))-erf(np.sqrt(np.where(ok, Vl, 0.))), 0.)
        out[i] = nt*math.exp((Ph[i]-180.)/tp)*float(np.dot(w, np.exp(-x)*val))
    return out


def hot_faces(geom):
    """Hot band (spec section 3.6): density (n0) and the isotropised-shell coefficients per unit density at the
    local energy: C/w = (2/3) beta*/beta_h, A/C = 2 T0/(511 gamma_h)."""
    B, Ph = 5*np.asarray(geom.r, float), T0*np.asarray(geom.phi, float)
    b = geom.b_face
    Kh = K_HOT_B+Ph+30.
    gam = 1+Kh/MEC2
    vh = np.sqrt(np.maximum(1-1/gam**2, 0.))
    vhb = vh[b]
    R = (B/1.5)*K_HOT_B*(K_HOT_B+2*MEC2)/np.maximum(Kh*(Kh+2*MEC2), 1e-300)
    n = np.zeros(geom.nf)
    for i in range(geom.nf):
        lo, hi = sorted((i, b))
        Rmax = float(np.max(R[lo:hi+1]))
        xl2 = max(0., 1-1/Rmax)
        if xl2 >= .25 or Kh[i] <= 0:
            continue
        Ri = R[i]
        prim = lambda x2: 2*math.sqrt(max(1-Ri*(1-x2), 0.))/Ri
        n[i] = N_HOT_B*(B[i]/1.5)*(vhb/vh[i])*(prim(.25)-prim(xl2))
    c = 2/3*BETA_STAR/np.where(vh > 0, vh, 1.)
    a = c*2*T0/(MEC2*gam)
    return n, c, a


# ---------------------------------------------------------------- source

def theta_of_eps(eps):
    """Pitch angle at b (radians) for eps at p at W = 445: sin^2 = (265 - eps) 1.5/(4.15 x 475)."""
    return math.asin(math.sqrt((265.-eps)*1.5/(4.15*E_INJ)))


def yk_of_eps(eps):
    mu = (265.-np.asarray(eps, float))/4.15
    return W_S/T0+0*mu, 5*mu/T0


def eps_of_yk(y, k):
    return T0*(np.asarray(y, float)-6.-.83*np.asarray(k, float))


# ---------------------------------------------------------------- face-sum orbit oracle (FP64 host mirror)

def turns(geom, y, k):
    """Inner turn on T->b and outer turn on b->saddle for a closed (y, k): (z_in, c_in, z_out, c_out, j_s, closed)."""
    U = geom.r*k+geom.phi
    js = geom.p_face+int(np.argmax(U[geom.p_face:]))
    Us = U[js] if js < geom.nf-1 else geom.r_x*k+geom.phi_x
    closed = y < U[0] and y < Us
    b = geom.b_face
    # inner: largest i < b with U_i >= y (U decreasing from T to b)
    i = b
    while i > 0 and U[i] < y:
        i -= 1
    ci = i                                     # turn inside cell (i, i+1)
    zi = geom.z[i]+(geom.z[i+1]-geom.z[i])*(U[i]-y)/(U[i]-U[i+1])
    o = b
    while o < js and U[o] < y:
        o += 1
    co = o-1
    zo = geom.z[o-1]+(geom.z[o]-geom.z[o-1])*(y-U[o-1])/(U[o]-U[o-1])
    return zi, ci, zo, co, js, closed


def flight(z1, z2, F1, F2):
    den = math.sqrt(max(F1, 0.))+math.sqrt(max(F2, 0.))
    return 2*(z2-z1)/den if den > 0 and z2 > z1 else 0.


def orbit_times(geom, y, k, windows):
    """Exact face-model flight times (metres of v* flight per pass) per cell, per leg, per window and in total."""
    U = geom.r*k+geom.phi
    zi, ci, zo, co, js, closed = turns(geom, y, k)
    z = geom.z
    Fz = lambda c, zz: y-(U[c]+(U[c+1]-U[c])*(zz-z[c])/(z[c+1]-z[c]))
    d = np.zeros(geom.nf-1)
    for c in range(ci, co+1):
        a, bnd = max(z[c], zi), min(z[c+1], zo)
        d[c] = flight(a, bnd, Fz(c, a), Fz(c, bnd))
    wt = {}
    for name, (wa, wb) in windows.items():
        t = 0.
        for c in range(ci, co+1):
            a, bnd = max(z[c], zi, wa), min(z[c+1], zo, wb)
            if bnd > a:
                t += flight(a, bnd, Fz(c, a), Fz(c, bnd))
        wt[name] = t
    b, p = geom.b_face, geom.p_face
    return dict(D=float(d.sum()), cells=d, z_in=zi, z_out=zo, closed=closed,
                legs=(float(d[:b].sum()), float(d[b:p].sum()), float(d[p:].sum())), windows=wt,
                bins=np.bincount(geom.bin_of, weights=d, minlength=geom.nbins))


def windows_of(geom):
    zb, zp = geom.z[geom.b_face], geom.z[geom.p_face]
    out = {}
    for name, at, w in SLICES:
        c = zb if at == "b" else zp
        out[name] = (c-w/2, c+w/2)
    return out


def template(geom, n_eps=32):
    """Static template on the face mesh: uniform orbit flux in eps over [13, 25]; f_w = int T_w / int D per window
    and per bin, plus legs; GL in eps (16/32 for G1)."""
    win = windows_of(geom)
    ee, we = V.gl(n_eps, EPS_LO, EPS_HI)
    tot, legs, nb = 0., np.zeros(3), 0.
    tw = {k: 0. for k in win}
    tb = np.zeros(geom.nbins)
    for e, w in zip(ee, we):
        y, k = yk_of_eps(e)
        o = orbit_times(geom, float(y), float(k), win)
        tot += w*o["D"]
        legs += w*np.array(o["legs"])
        tb += w*o["bins"]
        nb += w/math.sqrt(W_S+30.-(265.-e)/V.BP*V.BB)
        for n in tw:
            tw[n] += w*o["windows"][n]
    # T-300 convention: sum_eps w int dz/sqrt(F[keV]) over sum_eps w/sqrt(F_b[keV]); D is int dz/sqrt(F/30)
    norm = math.sqrt(T0)*nb
    return dict(f={n: v/tot for n, v in tw.items()}, f_bins=tb/tot, L_eff=tot/norm,
                legs=(legs/norm).tolist(), windows=win)


def template_analytic(n_eps=32, n_z=64):
    """The same slice fractions on T-300's analytic profile (slices at b and p contain no turn)."""
    inv = V.inventory(n_eps, n_z)
    win = {n: w for n, w in windows_of(geometry()).items() if n not in ("zone_b", "zone_p")}
    ee, we = V.gl(n_eps, EPS_LO, EPS_HI)
    num = {n: 0. for n in win}
    nb = 0.
    for e, w in zip(ee, we):
        nb += w/math.sqrt(W_S+30.-(265.-e)/V.BP*V.BB)
        for n, (a, b) in win.items():
            zz, wz = V.gl(n_z, a, b)
            F, _, _, _ = V.slosh_F(zz, e)
            num[n] += w*float(np.sum(wz/np.sqrt(F)))
    tot = inv["L_eff"]*nb
    return dict(f={n: v/tot for n, v in num.items()}, L_eff=inv["L_eff"],
                legs=[inv["I0_tb"], inv["I0_bp"], inv["I0_pt"]], n_p=inv["n_p"])


def volumes(geom):
    """Two-end volume (m^3) per window and per bin on the face mesh (B linear in z between faces)."""
    z, B = geom.z, 5*geom.r
    area = lambda bb: 2*math.pi*A_C**2*B_C/bb

    def vol(a, b):
        tot = 0.
        for c in range(geom.nf-1):
            lo, hi = max(a, z[c]), min(b, z[c+1])
            if hi > lo:
                f = lambda zz: B[c]+(B[c+1]-B[c])*(zz-z[c])/(z[c+1]-z[c])
                xs, ws = np.polynomial.legendre.leggauss(8)
                zz = lo+(hi-lo)*.5*(xs+1)
                tot += float(np.sum(.5*(hi-lo)*ws*area(f(zz))))
        return tot
    win = windows_of(geom)
    vb = np.array([vol(z[np.nonzero(geom.bin_of == m)[0][0]], z[np.nonzero(geom.bin_of == m)[0][-1]+1])
                   for m in range(geom.nbins)])
    return {n: vol(a, b) for n, (a, b) in win.items()}, vb


# ---------------------------------------------------------------- face arrays for the device

def face_baths(geom, te, variant="base", refine=1):
    """Per-face arrays handed to the kernel (FP32 there): passing fuel, connected electrons, warm and hot
    coefficients (A, C per unit time at unit tau_D, density included). geom must be geometry(variant, refine)."""
    fp = fpass(variant, refine)
    if len(fp) != geom.nf:
        raise ValueError("passing faces do not match the geometry")
    ne = n_conn_faces(geom, te)
    nw = n_warm_faces(geom)
    wc = warm_coef()
    nh, ch, ah = hot_faces(geom)
    return dict(fp=fp, ne=ne, nw=nw, wC=nw*wc["C"], wA=nw*wc["A"], nh=nh, hC=nh*ch, hA=nh*ah)


def station_densities(geom, te, ftr, variant="base", refine=1, fb=None):
    """Charge target n_s,req = n_conn + n_w + n_h - n_D - n_T at b and p (face values; fuel bins either side
    averaged at b), plus the 24 keV warm rescaling."""
    fb = fb if fb is not None else face_baths(geom, te, variant, refine)
    b, p = geom.b_face, geom.p_face
    out = {}
    for name, f in (("b", b), ("p", p)):
        bins = [geom.bin_of[f-1], geom.bin_of[min(f, geom.nf-2)]]
        fuel = fb["fp"][f]+.25*sum(ftr[0, m]+ftr[1, m] for m in bins)
        out[name] = dict(n_conn=fb["ne"][f], n_warm=fb["nw"][f], n_hot=fb["nh"][f], fuel=fuel,
                         n_req=fb["ne"][f]+fb["nw"][f]+fb["nh"][f]-fuel)
    nconn_b = fb["ne"][b]
    nt_scaled = nconn_b*math.sqrt(T_WARM/te)*math.exp(210./T_WARM)
    out["warm_rescaled"] = dict(N_t=nt_scaled, n_warm_p=fb["nw"][p]*nt_scaled/N_T_WARM,
                                n_req_p=out["p"]["n_req"]+fb["nw"][p]*(nt_scaled/N_T_WARM-1))
    return out


# ---------------------------------------------------------------- charge exchange (spec section 4.2)

def sigma_cx(E):
    """Janev & Smith p. 78 atomic hydrogen equal-speed estimate, E in keV/u, m^2."""
    return 3.2345e-20*math.log(235.88/E+2.3713)/(1+.038371*E+3.8068e-6*E**3.5+1.1832e-10*E**5.4)


@lru_cache(maxsize=None)
def cx_table(ng):
    """lambda_CX (1/s) against u (v*) at neutral density ng: ng sigma(K/2.013553) v* u, K = 30 u^2."""
    u = np.arange(NTAB)/RES
    out = np.zeros(NTAB)
    for i, uu in enumerate(u):
        if uu > 0:
            out[i] = ng*sigma_cx(T0*uu*uu/G.MASS["D"])*VSTAR*uu
    return out.astype(np.float32)


# ---------------------------------------------------------------- analytic gate references

def g2_reference(te):
    """Small-q electron bath at n_e = n0: c0, a0, t_s, K_eq, <K(t_s/2)>, drag-only value, and the mean first-passage
    time to 90 keV from 475 keV with the full triple (1-D backward equation)."""
    th = te/T0
    c0 = 4*math.sqrt(ME_MD/th)/(3*math.sqrt(math.pi))
    a0 = c0/th
    ts = TAU_D/a0
    Keq = 1.5*T0*c0/a0
    Kh = Keq+(E_INJ-Keq)*math.exp(-1.)
    return dict(c0=c0, a0=a0, t_s=ts, K_eq=Keq, K_half=Kh, drag_only_half=E_INJ/math.e,
                fpt_90=fpt_backward(te, 10.), fpt_90_top14=fpt_backward(te, 14.))


def fpt_backward(te, top, n=200000):
    """[(C/2) t'' + (-A u + B/u) t'] = -tau_D, t(sqrt 3) = 0, t'(top) = 0; returns t(sqrt(475/30))."""
    th = te/T0
    u = np.linspace(math.sqrt(3.), top, n+1)
    tr = triple(u, ME_MD, th)
    A, C, B = tr[:, 0], tr[:, 1], tr[:, 2]
    g = 2*(-A*u+B/u)/C
    # integrating factor E(u) = exp(int_sqrt3^u g)
    lg = np.concatenate([[0.], np.cumsum(.5*(g[1:]+g[:-1])*np.diff(u))])
    src = 2*TAU_D/C*np.exp(lg)
    # t'(u) E(u) = int_u^top src
    tail = np.concatenate([np.cumsum((.5*(src[1:]+src[:-1])*np.diff(u))[::-1])[::-1], [0.]])
    dt = tail*np.exp(-lg)
    t = np.concatenate([[0.], np.cumsum(.5*(dt[1:]+dt[:-1])*np.diff(u))])
    return float(np.interp(math.sqrt(E_INJ/T0), u, t))


def g3_reference(nu=.010, eps0=19.):
    """Pitch diffusion at fixed B = 1.5 T, K = 475 keV: mean exit time from [13, 25] and upper-edge probability."""
    xi = lambda e: math.sqrt(1-(265.-e)*1.5/(4.15*E_INJ))
    x1, x2 = xi(EPS_LO), xi(EPS_HI)
    L = lambda x: math.log1p(-x*x)
    H = lambda x: math.atanh(x)
    t = lambda x: (L(x)-L(x1)-(L(x2)-L(x1))*(H(x)-H(x1))/(H(x2)-H(x1)))/nu
    x0 = xi(eps0)
    ee, we = V.gl(64, EPS_LO, EPS_HI)
    tu = float(np.sum(we*np.array([t(xi(e)) for e in ee])))/(EPS_HI-EPS_LO)
    return dict(xi1=x1, xi2=x2, xi0=x0, t_mean=t(x0), p_upper=(H(x0)-H(x1))/(H(x2)-H(x1)), t_uniform=tu)
