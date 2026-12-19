"""T-298 host module: end-cell geometry, envelopes, passing density and reference numbers (FP64).

Specification: notes/t289_end_cell_profile.md (the Astra desk) sections 1-3, with the chair's rulings in the
T-298 lab-record row. Units: metres, central potential zero, T = 30 keV, r = B/B0 with B0 = 5 T (the kernel keeps
the 5 T ratios; other central fields are a host unit change, section 5 "Transfer"), phi = e Phi / T,
y = W/T (total energy), k = mu B0 / T, U = r k + phi, F_par = y - U.

Geometries handed to the kernel are piecewise linear in z between faces for r and phi (so U is linear in z in each
cell for every k). Face 0 is the choke T (absorbing for an inward crossing: returned). The last face is an exit
test: a particle arriving outward leaves if y - (r_x k + phi_x) > 0, otherwise it is reflected specularly there.
For the full profile the last face is the outer mirror O with (r_x, phi_x) = (r_O, phi_O), so any arrival leaves.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from scipy.special import erfcx, kve, k0e, k1e

# ---------------------------------------------------------------- constants
T_KEV = 30.
AMU = 1.66053906660e-27
E_CH = 1.602176634e-19
EPS0 = 8.8541878128e-12
N0 = 5e19
LNL = 20.
MASS = {"D": 2.013553, "T": 3.015501}           # scripts/t271_mirror.py
SPECIES = ("D", "T")
L_C = 300.                                      # central cell length (T-282)
TAU_PUMP = 0.010                                # 10 ms pump, on accumulated closed time
B0_REF = 5.                                     # tesla; the kernel's reference central field
R_T = 5.                                        # 25 T choke at 5 T
F_T282 = 0.02684                                # T-282's converged scatterer density at 180 kV
P_T282 = 0.0763                                 # T-282's pump rate at 180 kV (s^-1)
FPASS_B_OLD = 0.021114                          # old .30 step, x = 6, one sign subtracted (T-284)

A_ = math.log(5/.30)
D_ = math.log(1.60/.30)
Q_ = 12/(1.60-.83)**2
C_ = .53/(7*4.7)
A2_ = Q_*.53**2/7
SP_ = (2/math.pi)*math.acos((1-math.log(.83/.30)/D_)**.25)
E_EXP = 40.


def vstar(s):
    return math.sqrt(2*T_KEV*1e3*E_CH/(MASS[s]*AMU))


def tau0(s):
    """4 pi eps0^2 m^2 v*^3 / (n0 e^4 lnL), seconds (Z = 1)."""
    m = MASS[s]*AMU
    return 4*math.pi*EPS0**2*m*m*vstar(s)**3/(N0*E_CH**4*LNL)


def nu_entry(s, l_c=L_C, r_t=R_T):
    """Entries per second per central ion at both ends: v* / (sqrt(pi) R_T L_c)."""
    return vstar(s)/(math.sqrt(math.pi)*r_t*l_c)


# ---------------------------------------------------------------- analytic profile (section 1)

def h4(s):
    return np.cos(.5*np.pi*s)**4


@dataclass(frozen=True)
class Profile:
    name: str
    L: float

    @property
    def J(self):
        return self.L*math.sqrt(2*D_/A_)

    @property
    def I(self):
        return self.L*math.sqrt(2*math.log(5)/A_)

    @property
    def z_b(self):
        return self.L

    @property
    def z_p(self):
        return self.L+SP_*self.J

    @property
    def z_O(self):
        return self.L+self.J

    def r(self, z):
        z = np.asarray(z, float)
        L, J = self.L, self.J
        out = np.where(z <= L, 5*np.exp(-A_*np.sin(.5*np.pi*np.clip(z, 0, L)/L)**2),
                       1.60*np.exp(-D_*h4(np.clip((z-L)/J, 0, 1))))
        far = z > L+J
        if np.any(far):
            out = np.where(far, 1.60/(1+31*((z-L-J)/E_EXP)**4), out)
        return out

    def phi(self, z):
        z = np.asarray(z, float)
        r = self.r(z)
        L, J = self.L, self.J
        t = (r-.30)/.53
        Fp = 3*t*t-2*t**3+C_*t*(1-t)**2+(3-C_-A2_)*t*t*(1-t)**2
        inner = -(5-r)/4.7
        rise = -1+7*Fp
        hill = 6-Q_*(r-.83)**2
        out = np.where(z <= L, inner, np.where(z <= self.z_p, rise, hill))
        far = z > L+J
        if np.any(far):
            out = np.where(far, -6-(1.60-r)/1.55, out)
        return out


def case_length(name):
    if name == "M":
        return 6.
    if name == "S":
        return 6/(1+SP_*math.sqrt(2*D_/A_))
    if name == "Lg":
        return 11.
    raise KeyError(name)


def profile(name):
    return Profile(name, case_length(name))


# ---------------------------------------------------------------- envelopes (section 2)

H_STAR = 12/(4.17+math.sqrt(4.17**2-6/Q_))


def h_outer(k, Z=1):
    """Outer barrier from b: the clipped concave quadratic (one moving saddle, r_s <= 1.60)."""
    k = np.asarray(k, float)
    rs = .83+np.minimum(k/(2*Q_*Z), .77)
    return rs*k+Z*(6-Q_*(rs-.83)**2)


def h_plus(k, Z=1):
    k = np.asarray(k, float)
    return np.maximum(5*k, h_outer(k, Z))


# ---------------------------------------------------------------- kernel geometries

@dataclass
class Geometry:
    name: str
    z: np.ndarray            # faces (NF)
    r: np.ndarray
    phi: np.ndarray
    r_x: float               # exit test at the last face
    phi_x: float
    kick: np.ndarray         # per cell, 1 = collisions on
    bin_of: np.ndarray       # per cell, density bin index
    nbins: int
    Vp: np.ndarray           # per bin, integral dz / r (analytic where available)
    full: bool               # outer saddle search between p_face and the last face
    p_face: int
    b_face: int
    L: float                 # tick length scale (Delta t = L / (ticks v*))
    meta: dict = field(default_factory=dict)

    @property
    def nf(self):
        return len(self.z)

    def U(self, k):
        return self.r*k+self.phi


def _vp(fr, z0, z1, n=4001):
    zz = np.linspace(z0, z1, n)
    yy = 1/fr(zz)
    w = np.ones(n)
    w[1:-1:2] = 4
    w[2:-1:2] = 2
    return (z1-z0)/(n-1)/3*np.dot(w, yy)


def _segments(edges, counts):
    """Faces: the first segment (T to b) clustered quadratically towards the stationary maximum of U at T,
    z = a + (b - a)[.75 (1 - cos(pi s / 2)) + .25 s] (first cell about 0.2% of the segment, so r still
    decreases by hundreds of FP32 ulps across it); later segments equal in z."""
    z = [np.array([edges[0]])]
    for i, ((a, b), n) in enumerate(zip(zip(edges[:-1], edges[1:]), counts)):
        s = np.arange(1, n+1)/n
        z.append(a+(b-a)*((.75*(1-np.cos(.5*np.pi*s))+.25*s) if i == 0 else s))
    z = np.concatenate(z)
    z[np.cumsum([0]+list(counts))] = edges
    return z


def full_geometry(name, refine=1, bin_refine=1):
    """Full profile T..O. 128/64/64 cells on T-b, b-p, p-O (times refine); 16/8/8 bins (times bin_refine)."""
    pr = profile(name)
    n = (128*refine, 64*refine, 64*refine)
    nb = (16*bin_refine, 8*bin_refine, 8*bin_refine)
    z = _segments([0., pr.z_b, pr.z_p, pr.z_O], n)
    r = pr.r(z)
    ph = pr.phi(z)
    nf = len(z)
    b_face, p_face = n[0], n[0]+n[1]
    r[0], ph[0] = 5., 0.
    r[b_face], ph[b_face] = .30, -1.
    r[p_face], ph[p_face] = .83, 6.
    r[-1], ph[-1] = 1.60, -6.
    bin_of = np.concatenate([np.repeat(np.arange(nb[0]), n[0]//nb[0]),
                             nb[0]+np.repeat(np.arange(nb[1]), n[1]//nb[1]),
                             nb[0]+nb[1]+np.repeat(np.arange(nb[2]), n[2]//nb[2])]).astype(np.int32)
    if len(bin_of) != nf-1:
        raise ValueError("bins must align with cells")
    nbins = sum(nb)
    Vp = np.zeros(nbins)
    for m in range(nbins):
        cells = np.nonzero(bin_of == m)[0]
        Vp[m] = _vp(pr.r, z[cells[0]], z[cells[-1]+1])
    return Geometry(name=f"{name}_full", z=z, r=r, phi=ph, r_x=1.60, phi_x=-6., kick=np.ones(nf-1, np.int32),
                    bin_of=bin_of, nbins=nbins, Vp=Vp, full=True, p_face=p_face, b_face=b_face, L=pr.L,
                    meta=dict(case=name, L=pr.L, J=pr.J, z_p=pr.z_p, z_O=pr.z_O, cells=list(n), bins=list(nb)))


def step_geometry(name, x=6., refine=1, bin_refine=1):
    """Model (i): the T-to-b ramp of the case, then the abrupt absorbing step at b (U = 0.30 k + x)."""
    pr = profile(name)
    n = 128*refine
    nb = 16*bin_refine
    z = _segments([0., pr.z_b], [n])
    r = pr.r(z)
    ph = pr.phi(z)
    r[0], ph[0], r[-1], ph[-1] = 5., 0., .30, -1.
    bin_of = np.repeat(np.arange(nb), n//nb).astype(np.int32)
    Vp = np.array([_vp(pr.r, z[np.nonzero(bin_of == m)[0][0]], z[np.nonzero(bin_of == m)[0][-1]+1])
                   for m in range(nb)])
    return Geometry(name=f"{name}_step", z=z, r=r, phi=ph, r_x=.30, phi_x=x, kick=np.ones(n, np.int32),
                    bin_of=bin_of, nbins=nb, Vp=Vp, full=False, p_face=n, b_face=n, L=pr.L,
                    meta=dict(case=name, L=pr.L, x=x, cells=[n], bins=[nb]))


def bridge_geometry(x=6., ramp=.05, plateau=6., n_ramp=16, n_plat=64, refine=1):
    """Plateau bridge (chair's ruling 1): T-to-b ramp of length `ramp`, a plateau (0.30, -1) of length `plateau`,
    absorbing step y - 0.30 k > x at the plateau end, specular otherwise; collisions on the plateau only."""
    pr = Profile("bridge", ramp)
    nr, npl = n_ramp*refine, n_plat*refine
    z = _segments([0., ramp, ramp+plateau], [nr, npl])
    r = np.where(z <= ramp, pr.r(np.minimum(z, ramp)), .30)
    ph = np.where(z <= ramp, pr.phi(np.minimum(z, ramp)), -1.)
    r[0], ph[0] = 5., 0.
    r[nr:], ph[nr:] = .30, -1.
    kick = np.concatenate([np.zeros(nr, np.int32), np.ones(npl, np.int32)])
    nbp = 16
    bin_of = np.concatenate([np.zeros(nr, np.int32), 1+np.repeat(np.arange(nbp), npl//nbp).astype(np.int32)])
    Vp = np.concatenate([[_vp(pr.r, 0., ramp)], np.full(nbp, plateau/nbp/.30)])
    return Geometry(name="bridge", z=z, r=r, phi=ph, r_x=.30, phi_x=x, kick=kick, bin_of=bin_of, nbins=nbp+1,
                    Vp=Vp, full=False, p_face=len(z)-1, b_face=nr, L=plateau,
                    meta=dict(case="bridge", ramp=ramp, plateau=plateau, x=x, cells=[nr, npl]))


# ---------------------------------------------------------------- discrete envelope helpers (host mirror)

def saddle_face(geom, k):
    """Face index of the discrete outer maximum of U (full profile: p..O, unimodal); last face otherwise."""
    if not geom.full:
        return geom.nf-1
    U = geom.r[geom.p_face:]*k+geom.phi[geom.p_face:]
    return geom.p_face+int(np.argmax(U))


def outer_value(geom, k):
    j = saddle_face(geom, k)
    if j == geom.nf-1:
        return geom.r_x*k+geom.phi_x
    return geom.r[j]*k+geom.phi[j]


# ---------------------------------------------------------------- passing density (section 3)

def _gl(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return .5*(x+1), .5*w


def w_nodes(breaks, wmax=60., panels=1600, order=8):
    """Composite Gauss-Legendre nodes on [0, wmax] with panel edges at the given breakpoints."""
    grade = (wmax/panels)*2.**-np.arange(1, 25)
    edges = np.unique(np.concatenate([np.linspace(0, wmax, panels+1), np.asarray(breaks, float), grade]))
    edges = edges[(edges >= 0) & (edges <= wmax)]
    x, w = _gl(order)
    a, b = edges[:-1, None], edges[1:, None]
    return (a+(b-a)*x).ravel(), ((b-a)*w).ravel()


def fpass_faces(geom, panels=1600, order=8, wmax=60.):
    """Collisionless passing density per central species density at every face (both streams), from T-launched
    rays w e^-w dw d eta, eta = R_T k / w in [0, 1]. Strict crossing; exact eta integrals; FP64.
    The exit test at the last face is part of the suffix maximum (step geometries)."""
    r, ph = geom.r, geom.phi
    nf = geom.nf
    brk = list(ph)+[geom.phi_x]
    w, ww = w_nodes(brk, wmax, panels, order)
    # k_max(w, z): smallest (w - phi_f) / r_f over the prefix T..z; k_D: over the suffix z..exit.
    g = (w[None, :]-ph[:, None])/r[:, None]
    kmax = np.minimum.accumulate(g, axis=0)
    gx = (w-geom.phi_x)/geom.r_x
    kD = np.minimum.accumulate(np.vstack([g, gx[None, :]])[::-1], axis=0)[::-1][:nf]
    out = np.zeros(nf)
    for i in range(nf):
        a = w-ph[i]                         # F = a - b eta with b = r k / eta = r w / R_T
        b = r[i]*w/R_T
        em = np.clip(R_T*kmax[i]/np.maximum(w, 1e-300), 0, 1)
        em = np.where(kmax[i] < 0, 0., em)
        ed = np.clip(R_T*kD[i]/np.maximum(w, 1e-300), 0, 1)

        def seg(e1, e2):
            e2 = np.maximum(e2, e1)
            F1 = np.maximum(a-b*e1, 0)
            F2 = np.maximum(a-b*e2, 0)
            den = np.sqrt(F1)+np.sqrt(F2)
            return np.where(e2 > e1, 2*(e2-e1)/np.where(den > 0, den, 1), 0.)
        val = seg(np.zeros_like(w), em)+seg(np.minimum(ed, em), em)
        out[i] = r[i]/(10*math.sqrt(math.pi))*np.dot(ww, w*np.exp(-w)*val)*(5/R_T)
    return out


def fpass_bins(geom, fp_faces):
    """dz/r weighted cell averages per bin (trapezoid in z on the faces, consistent with the kernel's linear r)."""
    z, r = geom.z, geom.r
    num = np.zeros(geom.nbins)
    den = np.zeros(geom.nbins)
    for c in range(geom.nf-1):
        dz = z[c+1]-z[c]
        a0, a1 = fp_faces[c]/r[c], fp_faces[c+1]/r[c+1]
        num[geom.bin_of[c]] += .5*dz*(a0+a1)
        den[geom.bin_of[c]] += .5*dz*(1/r[c]+1/r[c+1])
    return num/den


def f_both(r):
    """T-to-b two-sign passing density neglecting the transmitted tail (section 3 closed form)."""
    d = (5-r)/4.7
    s = 1-r/5
    return erfcx(math.sqrt(d))-math.sqrt(s)*erfcx(math.sqrt(d/s))


# ---------------------------------------------------------------- gate 3 layer formula (independent)

def p_layer(f=F_T282, x=6., tau=TAU_PUMP, H=5/.30, Lb=6., nquad=20000):
    """notes/t289 section 4.5 gate 3: the plane-plus-curvature layer estimate for the flat model."""
    from scipy.special import k0e as K0e, k1e as K1e
    out = {}
    wstar = x/(1-.30/5)
    p = 0.
    for s in SPECIES:
        t0 = tau0(s)
        v = vstar(s)
        xs, ws = _gl(16)
        edges = np.linspace(0, wstar, nquad//16+1)
        wq = (edges[:-1, None]+(edges[1:, None]-edges[:-1, None])*xs).ravel()
        wt = ((edges[1:, None]-edges[:-1, None])*ws).ravel()
        thc = np.arcsin(np.sqrt(wq/(H*(wq+1))))
        Dth = f/(2*t0*(wq+1)**1.5)
        ell = np.sqrt(Dth*tau)
        C = K1e(thc/ell)/K0e(thc/ell)
        integ = np.dot(wt, np.sqrt(wq)*np.exp(-wq)*(wq+1)**-.75*C)
        P = 4*Lb*math.sqrt(H)/v*math.sqrt(f/(2*t0*tau))*integ
        out[s] = P
        p += .5*nu_entry(s)*P
    out["p"] = p
    return out


def layer_crosscheck():
    """D, w = 1, f = .025, tau = .01: theta_c, D_theta, ell and the two-pass rms (notes/t289 gate 3)."""
    H = 5/.30
    w = 1.
    thc = math.asin(math.sqrt(w/(H*(w+1))))
    Dth = .025/(2*tau0("D")*(w+1)**1.5)
    ell = math.sqrt(Dth*.01)
    # two one-way passes of 6 m at v_par in the barrier: variance 2 x 0.5 nu L / v, nu = 2 f / (tau0 u^3)
    u = math.sqrt(w+1)
    v = vstar("D")*u
    nu = 2*.025/(tau0("D")*u**3)
    rms = math.sqrt(2*.5*nu*6/(v*math.cos(thc)))
    return dict(theta_c=thc, D_theta=Dth, ell=ell, two_pass_rms=rms)


# ---------------------------------------------------------------- transfer to other central fields

def transfer(B0):
    """Section 5: at fixed physical fields downstream of the 25 T choke, kappa = R_T k is invariant, R_T = 25/B0.
    Returns the factors that change: R_T, nu_j and V'_m scale with B0/5; the device inputs (r k products, source
    law in (w, eta)) are unchanged; p(B0) = p(5 T) B0 / 5 T."""
    rt = 25./B0
    return dict(R_T=rt, nu_scale=B0/B0_REF, vp_scale=B0/B0_REF, p_scale=B0/B0_REF)
