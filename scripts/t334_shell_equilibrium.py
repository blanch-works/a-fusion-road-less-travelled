"""T-334. Does a regularised hollow ("thin shell") FRC equilibrium exist with the promised orbit protection?

Spec: notes/t330_frc_line_review.md section 3 (first block) and section 5 rank 2; geometry of T-137
(scripts/screen_closed_line_heirs.py thin_shell) and T-231 (scripts/t231_equilibrium.py).

Stage 1 (this file so far), cylinder, a = 1 m:
  gates on the note's hand numbers: proton-row shell width Delta = r_1^2 / a = 2 rho_p (14.7 MeV, 5 T); D-T alpha
  sizing r_1^2 = 2 a rho_alpha at 3.5 T; step proxy x = sqrt(a^2 + r_1^2) - a against the literal outward ramp
  B_z = B0 (r - a) / Delta, flux balance a x^2 / Delta + 2 x^3 / (3 Delta) = r_1^2; share of the needed outward
  flux inside the step radius; equatorial outer swing of a u = 1 birth beyond the ramp,
  (a + x)^2 / 2 - a^2 / 2 - a Delta / 2 - Delta^2 / 6 = rho_alpha (2 a + x); necessary throat-access share
  rho_t / (4 a) of isotropic births at B_t = B0.
  regularised profile: B_z = -B0 inside r_1, a residual reversed field -eps B0 on r_1 < r < a (in place of the
  exact zero), then a linear rise from -eps B0 at a to +B0 at a + x; x from the flux quadrature (total reversed
  flux = outward flux), pressure from 1D balance p = (B0^2 - B_z^2) / (2 mu0); midplane area fraction (inside the
  separatrix radius where psi returns to zero) with abs(B) <= 0.05 B0.
Stage 2, two-ended Grad-Shafranov inside the fixed Hill ellipse (see the block above stage2()).

Modes (Rule W launcher, CPU slot): stage1, stage2.
"""
import argparse
import json
import math

import numpy as np
from scipy.optimize import brentq

from c17_batches import ROOT, MIRROR, digest, encode

HERE = ROOT/"scripts/t334_shell_equilibrium.py"
OUT1 = ROOT/"findings/t334_stage1.json"
BACKUP = MIRROR/"t334"
E_CH = 1.602176634e-19
C_LIGHT = 2.99792458e8
MP_C2_MEV = 938.27208816
M_ALPHA = 6.6446573357e-27
MU0 = 4e-7*math.pi
EPS = (0., .01, .02, .05)


def rho_proton(B, E_MeV=14.7):
    """As T-137 (relativistic momentum)."""
    pc = math.sqrt(E_MeV**2+2*E_MeV*MP_C2_MEV)*1e6*E_CH
    return pc/C_LIGHT/(E_CH*B)


def rho_alpha(B, E_MeV=3.5):
    v = math.sqrt(2*E_MeV*1e6*E_CH/M_ALPHA)
    return M_ALPHA*v/(2*E_CH*B)


def ramp_x(a, delta, r1sq):
    return brentq(lambda x: a*x*x/delta+2*x**3/(3*delta)-r1sq, 0., 10*a, xtol=1e-14)


def swing_x(a, delta, rho):
    return brentq(lambda x: (a+x)**2/2-a*a/2-a*delta/2-delta**2/6-rho*(2*a+x), 0., 10*a, xtol=1e-14)


def gates(a=1.):
    rp = rho_proton(5.)
    prot = dict(rho_p=rp, Delta=2*rp, note=.222)
    ra = rho_alpha(3.5)
    r1sq = 2*a*ra
    delta = r1sq/a
    x_step = math.sqrt(a*a+r1sq)-a
    x_ramp = ramp_x(a, delta, r1sq)
    share = (a*x_step**2/delta+2*x_step**3/(3*delta))/r1sq
    sw = swing_x(a, delta, ra)
    return dict(proton=prot,
                alpha=dict(rho_alpha=ra, r1=math.sqrt(r1sq), r1sq=r1sq, Delta=delta,
                           note=dict(r1=.392, r1sq=.154, Delta=.154)),
                step_vs_ramp=dict(x_step=x_step, x_ramp=x_ramp, share_inside_step=share,
                                  note=dict(x_step=.074, x_ramp=.147, share=.24)),
                swing=dict(x_ramp=sw, x_step_note=.154, note=.227),
                throat_share=dict(value=ra/(4*a), note=.0193))


def regularised(eps, a=1., B0=1., n=20001):
    """Cylinder profile with residual reversed field eps B0 on the old plateau; returns x, areas and checks."""
    ra = rho_alpha(3.5)
    r1sq = 2*a*ra
    r1 = math.sqrt(r1sq)
    rev = r1sq+eps*(a*a-r1sq)                     # reversed flux / (pi B0)

    def out_flux(x):                              # outward flux of the ramp from a to a + x, / (pi B0)
        # B = B0 [-eps + (1 + eps)(r - a)/x]; integral of B 2 r dr
        k = (1+eps)/x
        return 2*(-eps*(a*x+x*x/2)+k*(a*x*x/2+x**3/3))
    # choose the ramp length so the flux returns to zero exactly at r = a + x (outer separatrix)
    x = brentq(lambda x: out_flux(x)-rev, 1e-6, 10*a, xtol=1e-14)
    r = np.linspace(0., a+x, n)
    Bz = np.where(r < r1, -B0, np.where(r < a, -eps*B0, B0*(-eps+(1+eps)*(r-a)/x)))
    psi = np.concatenate([[0.], np.cumsum(.5*(Bz[1:]*r[1:]+Bz[:-1]*r[:-1])*np.diff(r))])  # psi = int B r dr
    p = (B0**2-Bz**2)/(2*MU0)
    w = 2*r
    low = np.abs(Bz) <= .05*B0+1e-15
    frac = float(np.trapezoid(w*low, r)/np.trapezoid(w, r))
    nulls = int(np.sum(np.diff(np.sign(Bz[np.abs(Bz) > 0])) != 0))
    return dict(eps=eps, x=x, r_sep=a+x, psi_end_rel=float(psi[-1]/abs(psi).max()), low_field_area_frac=frac,
                sign_changes=nulls, p_max_rel=float(p.max()*2*MU0/B0**2),
                note="eps = 0 has a zero-field plateau, not a regular equilibrium (unique continuation, T-330 §3)")


def stage1():
    from opentrap.runctl import PauseRequest
    if PauseRequest().requested():
        return 3
    doc = dict(test="T-334", stage=1, gates=gates(), regularised=[regularised(e) for e in EPS],
               sources={HERE.relative_to(ROOT).as_posix(): digest(HERE.read_bytes())})
    data = encode(doc)
    for path in (OUT1, BACKUP/OUT1.name):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    print(json.dumps(doc["gates"]), json.dumps(doc["regularised"]), flush=True)
    return 0


# ================================================================ Stage 2: two-ended Grad-Shafranov (fixed ellipse)
# Scaled coordinates x = r / a, s = z / c on the half disc x >= 0, x^2 + s^2 <= 1 (the Hill separatrix), even in s.
# psi = sum c_lk phi_lk, phi_lk = x^2 (1 - x^2 - s^2) Re((x + i s)^(2l)) P_k^(0,2l)(2 rho^2 - 1), l + k <= N (Zernike-type;
# the same space as x^(2m) s^(2n), m + n <= N, which as a Chebyshev product basis was too ill conditioned on the disc to
# factor at N = 12; the Hill solution is the (0, 0) element). Ritz-Galerkin with weight 1/r (symmetric positive definite):
#   sum_j c_j int (1/x)[phi_i,x phi_j,x / a^2 + phi_i,s phi_j,s / c^2] dx ds = -int (1/x) phi_i f dx ds,
# f = Delta* psi = -mu0 r^2 p'(psi), p = p0 P(y), y = psi / psi_null, P = delta y + (1 - delta)[1 - (1 - y)^j].
# Normalisation: B_z = +B0 on the separatrix midplane (r = a, z = 0); p0 follows as the eigenvalue.
# Quadrature: Gauss-Legendre in polar coordinates of the unit half disc (x = rho cos t, s = rho sin t).

from scipy.special import eval_jacobi
from scipy.optimize import minimize

OUT = ROOT/"findings/t334_shell_equilibrium.json"
A_M, B0_T, T_KEV = 1., 3.5, 12.
M_E = 9.1093837015e-31
DELTAS, JS, ES = (.01, .05), (2, 4, 8, 16), (5., 10.)
NS = tuple(range(16, 41, 2))
AMU = 1.66053906660e-27


def modes(N):
    """(l, k): harmonic order 2l in the (x, s) plane times a Jacobi polynomial of degree k in rho^2, l + k <= N."""
    return [(l, k) for l in range(N+1) for k in range(N+1-l)]


def basis(N, x, s, second=False):
    """phi = x^2 w g, g = Re((x + i s)^(2l)) P_k^(0, 2l)(2 rho^2 - 1) (Zernike-type: spans every polynomial even in x
    and s of degree <= 2N, well conditioned on the disc); returns phi, Fx = phi_x / x, Fs = phi_s / x and, if second,
    the Delta* pieces Lr = phi_xx - phi_x / x, Ls = phi_ss; shape (K, P)."""
    x, s = np.asarray(x, float), np.asarray(s, float)
    t = x*x+s*s
    u = 2*t-1
    z = x+1j*s
    zp = [np.ones_like(z)]
    for _ in range(2*N):
        zp.append(zp[-1]*z)
    md = modes(N)
    K, P = len(md), len(x)
    out = {k: np.empty((K, P)) for k in (("phi", "Fx", "Fs")+(("Lr", "Ls") if second else ()))}
    w = 1-t
    q = x*x*w
    qx_x, qxx, qs, qss = 2-4*x*x-2*s*s, 2-12*x*x-2*s*s, -2*x*x*s, -2*x*x
    for i, (l, k) in enumerate(md):
        H = zp[2*l].real
        if l:
            Hx, Hs = 2*l*zp[2*l-1].real, -2*l*zp[2*l-1].imag
            Hxx = 2*l*(2*l-1)*zp[2*l-2].real
        else:
            Hx = Hs = Hxx = 0.
        Q = eval_jacobi(k, 0, 2*l, u)
        Qt = (k+2*l+1)*eval_jacobi(k-1, 1, 2*l+1, u) if k >= 1 else 0.*u
        Qx, Qs = 2*x*Qt, 2*s*Qt
        g = H*Q
        gx, gs = Hx*Q+H*Qx, Hs*Q+H*Qs
        out["phi"][i] = q*g
        out["Fx"][i] = qx_x*g+x*w*gx
        out["Fs"][i] = -2*x*s*g+x*w*gs
        if second:
            Qtt = (k+2*l+1)*(k+2*l+2)*eval_jacobi(k-2, 2, 2*l+2, u) if k >= 2 else 0.*u
            Qxx, Qss = 2*Qt+4*x*x*Qtt, 2*Qt+4*s*s*Qtt
            gxx = Hxx*Q+2*Hx*Qx+H*Qxx
            gss = -Hxx*Q+2*Hs*Qs+H*Qss
            out["Lr"][i] = qxx*g+2*x*qx_x*gx+q*gxx-out["Fx"][i]
            out["Ls"][i] = qss*g+2*qs*gs+q*gss
    return out


def quadrature(n):
    """Half disc x >= 0, s >= 0 quarter doubled (even in s): nodes and weights for dx ds."""
    gr, wr = np.polynomial.legendre.leggauss(n)
    rho, wrho = .5*(gr+1), .5*wr
    gt, wt = np.polynomial.legendre.leggauss(n)
    th, wth = .25*np.pi*(gt+1), .25*np.pi*wt
    R, Th = np.meshgrid(rho, th, indexing="ij")
    W = np.outer(wrho*rho, wth)*2.
    return (R*np.cos(Th)).ravel(), (R*np.sin(Th)).ravel(), W.ravel()


def prof(y, delta, j, der=0):
    """P (der 0), P' (1), P'' (2) of p / p0 = delta y + (1 - delta)[1 - (1 - y)^j]; j = 1 is the linear (Hill) profile."""
    u = np.maximum(1-y, 0.)
    if der == 0:
        return delta*y+(1-delta)*(1-u**j)
    if der == 1:
        return delta+(1-delta)*j*u**(j-1)
    return -(1-delta)*j*(j-1)*u**(j-2) if j >= 2 else 0.*y


def P_of(y, delta, j):
    return prof(y, delta, j, 0)


def dP_of(y, delta, j):
    return prof(y, delta, j, 1)


class Solver:
    def __init__(self, N, E, nq=None, a=A_M, B0=B0_T):
        self.N, self.E, self.a, self.c, self.B0 = N, E, a, E*a, B0
        self.nq = nq or 4*N+48
        self.x, self.s, self.w = quadrature(self.nq)
        b = basis(N, self.x, self.s)
        self.phi, self.Fx, self.Fs = b["phi"], b["Fx"], b["Fs"]
        xw = self.x*self.w
        Kmat = (self.Fx*xw)@self.Fx.T/a**2+(self.Fs*xw)@self.Fs.T/self.c**2
        self.Kmat = Kmat
        del self.Fx, self.Fs                                       # only the stiffness needs them
        self.rhs_w = (self.phi/np.maximum(self.x, 1e-300))*self.w     # (1/x) phi_i dx ds, phi has x^2 so finite
        self.Fx1 = basis(N, np.array([1.]), np.array([0.]))["Fx"][:, 0]  # psi_x / x at (1, 0)
        self.xg = np.linspace(1e-3, 1-1e-3, 2001)                        # midplane search grid for the null
        self.phig = basis(N, self.xg, np.zeros_like(self.xg))["phi"]
        self.idx = {m: i for i, m in enumerate(modes(N))}

    def null_mid(self, c):
        """Midplane O-point: grid minimum, then Newton on psi_x = x Fx with psi_xx = Lr + Fx (bracketed)."""
        g = c@self.phig
        i = int(np.argmin(g))
        lo, hi = self.xg[max(i-1, 0)], self.xg[min(i+1, len(self.xg)-1)]
        xn = self.xg[i]
        for _ in range(8):
            b = basis(self.N, np.array([xn]), np.array([0.]), True)
            fx = float(c@b["Fx"][:, 0])
            pxx = float(c@b["Lr"][:, 0])+fx
            if pxx <= 0:
                break
            step = xn*fx/pxx
            xn = min(max(xn-step, lo), hi)
            if abs(step) < 1e-15:
                break
        b = basis(self.N, np.array([xn]), np.array([0.]))
        return float(c@b["phi"][:, 0]), float(xn), b["phi"][:, 0]

    def lift(self, c, other):
        """Coefficients of another Solver's expansion in this one's (l, k) modes (zero-padded or truncated)."""
        out = np.zeros(len(self.idx))
        for m, i in other.idx.items():
            if m in self.idx:
                out[self.idx[m]] = c[i]
        return out

    def at(self, c, x, s, second=False, chunk=8000):
        x, s = np.atleast_1d(np.asarray(x, float)), np.atleast_1d(np.asarray(s, float))
        keys = ("psi", "Bz", "Br")+(("dstar",) if second else ())
        out = {k: np.empty(len(x)) for k in keys}
        for i in range(0, len(x), chunk):
            sl = slice(i, i+chunk)
            b = basis(self.N, x[sl], s[sl], second)
            out["psi"][sl] = c@b["phi"]
            out["Bz"][sl] = c@b["Fx"]/self.a**2
            out["Br"][sl] = -(c@b["Fs"])/(self.a*self.c)
            if second:
                out["dstar"][sl] = c@b["Lr"]/self.a**2+c@b["Ls"]/self.c**2
        return out

def hill_c(sol):
    """Hill / T-231 coefficients: c_00 = -B0 a^2 / 2."""
    c = np.zeros(len(modes(sol.N)))
    c[0] = -sol.B0*sol.a**2/2
    return c


def newton(sol, delta, mix, c, lam, tol=1e-11, itmax=25):
    """Newton on (c, lambda): K c + lambda b(c) = 0, b_i = int (phi_i / x)(x a)^2 P'(y) dx ds, y = psi / psi_null,
    with B_z(a, 0) = B0; Delta* psi = lambda r^2 P'(y), so p0 = lambda (-psi_null) / mu0.  mix = [(weight, j), ...]
    blends profiles for continuation.  The null is stationary, so d psi_null / d c_k = phi_k(null)."""
    K = len(c)
    xa2 = (sol.x*sol.a)**2
    hist = []
    for it in range(itmax):
        psin, xn, phin = sol.null_mid(c)
        y = (c@sol.phi)/psin
        P1 = sum(w*prof(y, delta, j, 1) for w, j in mix)
        P2 = sum(w*prof(y, delta, j, 2) for w, j in mix)
        b = sol.rhs_w@(xa2*P1)
        R = np.r_[sol.Kmat@c+lam*b, sol.Fx1@c-sol.B0*sol.a**2]
        M = sol.rhs_w*(xa2*P2/psin)
        Jm = np.zeros((K+1, K+1))
        Jm[:K, :K] = sol.Kmat+lam*(M@sol.phi.T-np.outer(M@y, phin))
        Jm[:K, K] = b
        Jm[K, :K] = sol.Fx1
        try:
            d = np.linalg.solve(Jm, -R)
        except np.linalg.LinAlgError:
            break
        if not np.all(np.isfinite(d)):
            break
        c, lam = c+d[:K], lam+d[K]
        step = float(max(np.max(np.abs(d[:K]))/np.max(np.abs(c)), abs(d[K])/abs(lam)))
        hist.append(step)
        if step < tol:
            psin, xn, _ = sol.null_mid(c)
            return dict(c=c, lam=float(lam), psi_null=psin, null_xs=[xn, 0.], p0=float(lam*(-psin)/MU0),
                        iterations=it+1, converged=True, last_change=step)
        if step > 10 or lam <= 0:
            break
    return dict(converged=False, iterations=len(hist), last_change=hist[-1] if hist else np.inf)


def continue_to(sol, delta, j0, j1, c, lam, dt0=.25, dt_min=1e-3):
    """Homotopy P = (1 - t) P_j0 + t P_j1 from a converged (c, lam) at j0 to j1; returns the j1 branch or a failure
    with the t reached."""
    t, dt, steps = 0., dt0, 0
    br = None
    while t < 1:
        t1 = min(1., t+dt)
        r = newton(sol, delta, [(1-t1, j0), (t1, j1)], c, lam)
        steps += 1
        if r["converged"]:
            c, lam, t, br = r["c"], r["lam"], t1, r
            dt = min(dt*1.5, 1.)
        else:
            dt /= 2
            if dt < dt_min:
                return dict(converged=False, t_reached=t, steps=steps)
    br.update(t_reached=1., steps=steps)
    return br


def hill_lam(sol):
    return sol.B0*(4/sol.a**2+1/sol.c**2)


def diagnostics(sol, br, delta, j, n_mid=8001, n_grid=301, seed=334):
    a, c_, B0 = sol.a, sol.c, sol.B0
    c, p0, psin = br["c"], br["p0"], br["psi_null"]
    pB = B0**2/(2*MU0)
    # strong-form residual on held-out points
    rng = np.random.default_rng(seed)
    rr, tt = np.sqrt(rng.random(4000))*.999, rng.random(4000)*np.pi/2
    hx, hs = rr*np.cos(tt), rr*np.sin(tt)
    h = sol.at(c, hx, hs, second=True)
    rhs = -MU0*(hx*a)**2*p0*dP_of(h["psi"]/psin, delta, j)/psin
    resid = float(np.max(np.abs(h["dstar"]-rhs))/np.max(np.abs(rhs)))
    # midplane profiles
    xm = np.linspace(0., 1., n_mid)
    m = sol.at(c, xm, np.zeros_like(xm))
    ym = m["psi"]/psin
    p = p0*P_of(ym, delta, j)
    J = xm*a*p0*dP_of(ym, delta, j)/psin                 # J_phi = r p'(psi)
    area = float(np.trapezoid((np.abs(m["Bz"]) <= .05*B0)*2*xm, xm))
    beta_mid = float(np.trapezoid(p*2*xm, xm)/pB)
    # current layers on the midplane: widths at half maximum of abs(J)
    aJ = np.abs(J)
    half = aJ >= .5*aJ.max()
    edges = np.flatnonzero(np.diff(half.astype(int)))
    segs = []
    st = 0 if half[0] else None
    for e in edges:
        if half[e+1]:
            st = e+1
        else:
            segs.append((st, e))
            st = None
    if st is not None:
        segs.append((st, n_mid-1))
    widths = [float((xm[b]-xm[a_])*a) for a_, b in segs]
    res_len = a/(2*(sol.N+2))
    rho_i = math.sqrt(2.5*AMU*T_KEV*1e3*E_CH)/(E_CH*B0)         # thermal D-T ion Larmor radius at B0
    sheet = bool(min(widths) < 2*rho_i) if widths else True
    # drift speed against electron thermal speed where p >= 1% p0 (n_e = p / 2T)
    TJ = T_KEV*1e3*E_CH
    ok = p >= .01*p0
    vd = aJ[ok]/(E_CH*p[ok]/(2*TJ))
    vte = math.sqrt(TJ/M_E)
    # off-midplane: field, nulls, sign of psi on a grid over the full disc (x > 0, s in (-1, 1))
    gx = (np.arange(n_grid)+.5)/n_grid
    gs = (np.arange(2*n_grid)+.5)/n_grid-1.
    X, S = np.meshgrid(gx, gs, indexing="ij")
    inside = X*X+S*S < 1
    G = sol.at(c, X[inside], S[inside])
    Bz = np.full(X.shape, np.nan)
    Br = np.full(X.shape, np.nan)
    Ps = np.full(X.shape, np.nan)
    Bz[inside], Br[inside], Ps[inside] = G["Bz"], G["Br"], G["psi"]
    def chg(F):
        cs = [F[:-1, :-1], F[1:, :-1], F[:-1, 1:], F[1:, 1:]]
        mx, mn = np.maximum.reduce(cs), np.minimum.reduce(cs)
        return (mx > 0) & (mn < 0)
    cells = chg(Bz) & chg(Br)
    from scipy.ndimage import label
    nulls = int(label(cells)[1])
    pos_psi = float(np.nanmax(Ps)/abs(psin))
    y_max = float(np.nanmax(Ps/psin))                    # > 1 means a deeper minimum off the midplane null
    # Bz on the full grid for the 1%-density drift test off the midplane
    Pg = p0*P_of(Ps[inside]/psin, delta, j)
    Jg = np.abs(X[inside]*a*p0*dP_of(Ps[inside]/psin, delta, j)/psin)
    okg = Pg >= .01*p0
    vdg = Jg[okg]/(E_CH*Pg[okg]/(2*TJ))
    # tangential field on the separatrix
    th = np.linspace(-np.pi/2, np.pi/2, 2001)[1:-1]
    bx, bs = np.cos(th)*(1-1e-12), np.sin(th)*(1-1e-12)
    bt = sol.at(c, bx, bs)
    Bt = np.hypot(bt["Bz"], bt["Br"])/B0
    # 3.5 MeV alpha births weighted by p^2 dV, barred from a uniform +B0 throat at Phi = 0:
    # accessible iff P_phi >= -m v rho_t / 2, i.e. u >= u* = (-rho_t / 2 - psi / (B0 rho_t)) / r
    rho = rho_alpha(B0)
    psiq = c@sol.phi
    pq = p0*P_of(psiq/psin, delta, j)
    r_q = sol.x*a
    ustar = (-rho/2-psiq/(B0*rho))/np.maximum(r_q, 1e-300)
    acc = np.clip((1-ustar)/2, 0., 1.)
    wq = pq**2*sol.x*sol.w
    barred = float(1-np.sum(wq*acc)/np.sum(wq))
    # equatorial outer swing of u = +1 births at midplane radius r_b (p >= 1% p0): psi(r) - psi(r_b) = B0 rho (r + r_b)
    # with psi outside the separatrix from a uniform +B0 field, psi = B0 (r^2 - a^2) / 2
    def psi_mid(r):
        r = np.atleast_1d(r)
        inn = r <= a
        out = np.empty_like(r)
        if inn.any():
            out[inn] = sol.at(c, r[inn]/a, np.zeros(inn.sum()))["psi"]
        out[~inn] = B0*(r[~inn]**2-a*a)/2
        return out
    rb = xm[ok]*a
    rr_ = np.linspace(0., 3*a, 30001)
    pr = psi_mid(rr_)
    psb = m["psi"][ok]
    rout = []
    pick = np.unique(np.r_[np.arange(0, len(rb), 40), len(rb)-1])
    for r0, p0b in zip(rb[pick], psb[pick]):
        g = pr-p0b-B0*rho*(rr_+r0)
        sel = np.flatnonzero((rr_ > r0) & (g >= 0))
        rout.append(rr_[sel[0]] if len(sel) else np.inf)
    rout = np.array(rout)
    r_swing = float(np.max(rout))
    xs2 = 2*(1-beta_mid)
    r_wall = a/math.sqrt(xs2) if xs2 > 0 else math.inf
    return dict(residual=resid, low_field_area=area, beta_mid=beta_mid, p0_over_pB=p0/pB, nulls=nulls,
                psi_pos_rel=pos_psi, J_layers_m=widths, res_len_m=res_len, rho_i_m=rho_i, current_sheet=sheet,
                J_peak=float(aJ.max()), vd_over_vte=float(max(vd.max(), vdg.max())/vte), barred=barred,
                r_swing=r_swing, r_wall=r_wall, Bt_min=float(Bt.min()), Bt_max=float(Bt.max()),
                null_x=br["null_xs"][0], null_s=br["null_xs"][1], y_max=y_max)


KEYS = ("low_field_area", "barred", "r_swing", "beta_mid", "p0_over_pB", "J_peak", "vd_over_vte", "Bt_min",
        "Bt_max")


def verdict(d):
    cond = dict(one_null=bool(d["nulls"] == 1 and d["psi_pos_rel"] <= 1e-9 and d["y_max"] <= 1+1e-9), low_field=bool(d["low_field_area"] >= .5),
                no_sheet=not d["current_sheet"], barred=bool(d["barred"] >= .9), wall=bool(d["r_wall"] > d["r_swing"]),
                drift=bool(d["vd_over_vte"] < 1.))
    return cond, bool(all(cond.values()))


def hill_gate(E, N=12):
    """Linear profile (delta = 1, or j = 1): Newton returns c_00 only and T-231's psi and p_max to 1e-10."""
    import t231_equilibrium as h231
    sol = Solver(N, E)
    c0 = hill_c(sol)
    c0[1:] = 1e-3*c0[0]                                # start off the answer so the gate tests the solve
    br = newton(sol, 1., [(1., 1)], c0, .9*hill_lam(sol))
    rng = np.random.default_rng(1)
    rr, tt = np.sqrt(rng.random(500))*.99, rng.random(500)*np.pi-np.pi/2
    x, s = rr*np.cos(tt), rr*np.sin(tt)
    mine = sol.at(br["c"], x, s)["psi"]
    xyz = np.stack([x*sol.a, np.zeros_like(x), s*sol.c], axis=-1)
    ref = h231.flux(xyz, sol.a, sol.c, sol.B0)
    others = float(np.max(np.abs(br["c"][1:]))/abs(br["c"][0]))
    pmax = h231.p_max(sol.a, sol.c, sol.B0)
    return dict(E=E, N=N, psi_rel_err=float(np.max(np.abs(mine-ref))/np.max(np.abs(ref))), other_coeffs_rel=others,
                p0_rel_err=br["p0"]*MU0/(pmax*h231.MU0)-1,              # T-231 uses CODATA 2022 mu0
                iterations=br["iterations"], converged=br["converged"])


FRACTIONS = ("low_field_area", "barred", "Bt_min", "Bt_max")


def finite(o):
    """JSON copy with non-finite floats as None (r_wall is infinite when <beta> >= 1: no flux-conserver radius)."""
    if isinstance(o, dict):
        return {k: finite(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [finite(v) for v in o]
    if isinstance(o, float) and not math.isfinite(o):
        return None
    return o


def changes(d1, d2):
    """Relative change of each retained diagnostic (fractions against max(abs, 0.01))."""
    out = {}
    for k in KEYS:
        if not (math.isfinite(d1[k]) and math.isfinite(d2[k])):
            out[k] = 0. if d1[k] == d2[k] else 1.
            continue
        den = max(abs(d2[k]), .01) if k in FRACTIONS else abs(d2[k])
        out[k] = float(abs(d1[k]-d2[k])/den) if den > 0 else 0.
    return out


N_CONT = 16


def ladder(E, delta, j, solvers, sol0, c0, lam0):
    """N ladder from the continued state: Newton at each N from the previous N's (lifted) solution until every
    retained diagnostic changes by < 1% from N - 2; then quadrature doubling at the final N."""
    rows, prev, prev_sol, c, lam = [], None, sol0, c0, lam0
    for N in NS:
        sol = solvers(N)
        br = newton(sol, delta, [(1., j)], sol.lift(c, prev_sol), lam)
        if not br["converged"]:
            rows.append(dict(N=N, converged=False, iterations=br["iterations"], last_change=br["last_change"]))
            print(json.dumps(dict(E=E, delta=delta, j=j, N=N, conv=False)), flush=True)
            break
        c, lam, prev_sol = br["c"], br["lam"], sol
        d = diagnostics(sol, br, delta, j)
        d.update(N=N, iterations=br["iterations"], converged=True, last_change=br["last_change"], p0_Pa=br["p0"],
                 psi_null=br["psi_null"], lam=br["lam"])
        if prev is not None:
            d["change_from_N_minus_2"] = changes(prev, d)
            d["max_change"] = max(d["change_from_N_minus_2"].values())
        rows.append(d)
        print(json.dumps(dict(E=E, delta=delta, j=j, N=N, it=br["iterations"], res=d["residual"],
                              maxch=d.get("max_change"), area=d["low_field_area"], barred=d["barred"],
                              nulls=d["nulls"], ymax=d["y_max"])), flush=True)
        if prev is not None and d["max_change"] < .01 and d["residual"] <= .01:
            break
        prev = d
    good = [r for r in rows if r.get("converged")]
    if not good:
        return dict(E=E, delta=delta, j=j, found=True, solved_at_N=False, ladder=rows, resolved=False, passes=False)
    fin = good[-1]
    nconv = bool(fin.get("max_change", 1.) < .01)
    solq = Solver(fin["N"], E, nq=2*prev_sol.nq)
    brq = newton(solq, delta, [(1., j)], solq.lift(c, prev_sol), lam)
    if brq["converged"]:
        qch = changes(fin, diagnostics(solq, brq, delta, j))
        qmax = max(qch.values())
    else:
        qch, qmax = None, 1.
    cond, ok = verdict(fin)
    # each condition over the last three solved rungs: "pass" or "fail" if all agree, else "mixed"
    last = [verdict(r)[0] for r in good[-3:]]
    robust = {k: ("pass" if all(v[k] for v in last) else "fail" if not any(v[k] for v in last) else "mixed")
              for k in cond}
    resolved = bool(nconv and fin["residual"] <= .01 and qmax < .01)
    return dict(E=E, delta=delta, j=j, found=True, final=fin, ladder=rows, N_converged=nconv, quadrature_doubling=qch,
                quadrature_max_change=qmax, resolved=resolved, conditions=cond, conditions_last3=robust, passes=bool(ok and resolved),
                passes_if_resolved=ok)


def family(E, delta, skip=(), emit=None, stop=None):
    """Continuation in j at N_CONT from Hill (j = 1, exact for any delta) through 2, 4, 8, 16, then each ladder.
    Ladders for j in skip are not rerun (resume; the continuation itself is cheap); emit(row) is called per branch
    (checkpoint); stop() returning True ends the family early (pause)."""
    cache = {}

    def solvers(N):
        if N not in cache:
            cache[N] = Solver(N, E)
        return cache[N]
    sc = solvers(N_CONT)
    c, lam, j0 = hill_c(sc), hill_lam(sc), 1
    out = []
    for j in JS:
        cont = continue_to(sc, delta, j0, j, c, lam)
        how = dict(from_j=j0, t_reached=cont.get("t_reached"), steps=cont.get("steps"))
        if not cont["converged"] and j0 != 1:                    # retry straight from Hill
            cont = continue_to(sc, delta, 1, j, hill_c(sc), hill_lam(sc))
            how["retry_from_hill"] = dict(t_reached=cont.get("t_reached"), steps=cont.get("steps"))
        if not cont["converged"]:
            out.append(dict(E=E, delta=delta, j=j, found=False, continuation=how, resolved=False, passes=False))
            print(json.dumps(out[-1]), flush=True)
            if emit is not None and j not in skip:
                emit(out[-1])
            continue
        c, lam, j0 = cont["c"], cont["lam"], j
        if j in skip:
            continue
        if stop is not None and stop():
            break
        r = ladder(E, delta, j, solvers, sc, c, lam)
        r["continuation"] = how
        out.append(r)
        if emit is not None:
            emit(r)
        for N in [k for k in cache if k != N_CONT]:                 # memory: keep only the continuation solver
            del cache[N]
    return out


def stage2():
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    import sys
    import time
    lower_priority()
    if PauseRequest().requested():
        return 3
    keys = ["gates"]+[f"E{E:g}_d{d}" for E in ES for d in DELTAS]
    rep = RunReporter(title="t334_shell_equilibrium stage2", kind="generic", uses_gpu=False,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), "stage2"],
                      run_key="t334_shell_equilibrium_stage2", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=keys, weights_quality="prior")])
    ck = BACKUP/"t334_stage2_checkpoint.json"
    doc = json.loads(ck.read_text(encoding="utf-8")) if ck.exists() else dict(test="T-334", stage=2, branches=[],
                                                                              cpu_seconds=0.)

    def save(final=False):
        data = encode(finite(doc))
        ck.parent.mkdir(parents=True, exist_ok=True)
        ck.write_bytes(data)
        if final:
            for path in (OUT, BACKUP/OUT.name):
                path.write_bytes(data)
    rep.unit_started("Units", "gates")
    if "gates" not in doc:
        t0 = time.process_time()
        hg = [hill_gate(E, N) for E in ES for N in (12, 24)]
        doc["gates"] = dict(hill=hg, hill_passed=bool(all(g["converged"] and abs(g["psi_rel_err"]) < 1e-10 and
                                                          g["other_coeffs_rel"] < 1e-10 and abs(g["p0_rel_err"]) < 1e-10
                                                          for g in hg)))
        doc["cpu_seconds"] += time.process_time()-t0
        print(json.dumps(doc["gates"]), flush=True)
        save()
    rep.unit_done("Units", "gates")
    def paused():
        return bool(rep.control().pause or PauseRequest().requested())
    clock = [time.process_time()]

    def emit(row):                                                  # checkpoint after every branch
        doc["branches"].append(row)
        now = time.process_time()
        doc["cpu_seconds"] += now-clock[0]
        clock[0] = now
        save()
    for E in ES:
        for delta in DELTAS:
            key = f"E{E:g}_d{delta}"
            skip = {b["j"] for b in doc["branches"] if b["E"] == E and b["delta"] == delta}
            if len(skip) == len(JS):
                rep.unit_done("Units", key)
                continue
            if paused():
                rep.close(state="paused", message="paused before "+key)
                return 3
            rep.unit_started("Units", key)
            clock[0] = time.process_time()
            family(E, delta, skip, emit, paused)
            if paused():
                rep.close(state="paused", message="paused in "+key)
                return 3
            rep.unit_done("Units", key)
    doc["branches"].sort(key=lambda b: (b["E"], b["delta"], b["j"]))
    br = doc["branches"]
    doc.update(n_branches=len(br), n_found=sum(b["found"] for b in br), n_resolved=sum(b["resolved"] for b in br),
               n_pass=sum(b["passes"] for b in br),
               low_field_one_null=[f'E{b["E"]:g} d{b["delta"]} j{b["j"]}' for b in br if b.get("conditions")
                                   and b["conditions"]["one_null"] and b["conditions"]["low_field"]],
               method=dict(
                   basis="psi = x^2 (1 - x^2 - s^2) sum c_lk Re((x + i s)^(2l)) P_k^(0,2l)(2 rho^2 - 1), l + k <= N, "
                         "x = r / a, s = z / c; Ritz-Galerkin with weight 1 / r; polar Gauss-Legendre quadrature with "
                         "(4N + 48)^2 nodes on the quarter disc",
                   solve="Newton on (c, lambda) with Delta* psi = lambda r^2 P'(y); p0 = lambda (-psi_null) / mu0; "
                         "continuation in j at N = %d by homotopy P = (1 - t) P_j0 + t P_j1 from Hill (j = 1) through "
                         "2, 4, 8, 16; then N = 16, 18, ..., 40 until every retained diagnostic changes < 1%% from N - 2 and the strong residual is <= 1%%; "
                         "quadrature doubling at the final N" % N_CONT,
                   retained=list(KEYS)),
               assumptions=dict(
                   a_m=A_M, B0_T=B0_T, T_keV=T_KEV,
                   normalisation="B_z = +B0 on the separatrix midplane (r = a, z = 0); p0 is the eigenvalue",
                   exterior="uniform +B0 outside the separatrix on the midplane, psi = B0 (r^2 - a^2) / 2 "
                            "(the note's throat convention; a non-Hill interior changes the tangential field on the "
                            "ellipse, so Bt_min / Bt_max is what an external coil set would have to match)",
                   wall="flux conserver at r_w = a / x_s with x_s^2 = 2 (1 - <beta>), <beta> the midplane-area "
                        "average of p / (B0^2 / 2 mu0) (Steinhauer Eq 9 relation, my assumption); <beta> >= 1 gives "
                        "no radius (r_wall null in the JSON) and the condition then counts as met (wall at infinity)",
                   current_sheet="a midplane half-maximum layer of abs(J_phi) narrower than 2 thermal ion Larmor "
                                 "radii (2.5 amu, 12 keV, B0; about 5 mm each), where a p(psi) fluid layer stops "
                                 "being credible (my criterion; resolution is judged by the residual)",
                   drift="abs(J_phi) / (e n_e), n_e = p / (2 T), T_e = T_i = 12 keV, over points with p >= 1% p0",
                   barring="isotropic births weighted by p^2 dV; accessible iff u = v_phi / v >= "
                           "(-rho_t / 2 - psi / (B0 rho_t)) / r, rho_t = rho_alpha(3.5 MeV, B0)",
                   null_count="cells of a 301 x 602 grid on the full disc where both B_r and B_z change sign, "
                              "clustered; psi > 0 anywhere inside counts as a negative-y region; y > 1 anywhere "
                              "means a deeper off-midplane minimum"),
               sources={HERE.relative_to(ROOT).as_posix(): digest(HERE.read_bytes())})
    save(final=True)
    rep.close(state="finished", message=f"{doc['n_pass']} pass of {len(br)}, {doc['n_resolved']} resolved")
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("stage1", "stage2"))
    args = ap.parse_args()
    return stage1() if args.mode == "stage1" else stage2()


if __name__ == "__main__":
    raise SystemExit(main())
