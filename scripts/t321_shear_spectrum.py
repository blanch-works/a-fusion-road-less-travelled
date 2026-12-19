"""T-321. Sheared counter-rotation as a stabiliser for the compensated return (notes/t315_return_stability.md section 4,
section 7 row 3), on the T-312 return (C, I and the 3 GW profiles from the T-312 / T-318 modules, imported unchanged).

The note's incompressible cylindrical displacement problem, perturbations exp(i m theta - i omega t),
D = -i(omega - m Omega) = lambda + i m Omega (lambda = -i omega, growth rate Re lambda):
    (r u_r)' + i m u_theta = 0,                 D df = -u_r f'  (f = p, rho)
    rho (D u_r - 2 Omega u_theta) = -dPi' + r Omega^2 drho + (2 C r / I) dp
    rho [D u_theta + (2 Omega + r Omega') u_r] = -i m dPi / r
With u_r = i m psi / r, u_theta = -psi' the continuity equation holds identically and the momentum equations give the
conservative vorticity form
    (r rho D psi' - i m rho W psi)' - m^2 rho D psi / r + 2 i m rho Omega psi' - i m q = 0,   W = 2 Omega + r Omega'
    D q = -i m psi (r Omega^2 rho' + g p') / r,   q = r Omega^2 drho + g dp,   g = 2 C r / I
where the flux r rho D psi' - i m rho W psi = i m dPi. Boundaries: regular axis (psi = 0); either the free outer
boundary with zero Lagrangian total pressure, dPi + xi Pi0' = 0, D xi = u_r (Pi0' = rho r Omega^2 in the edge layer),
or an ideal conducting wall (psi = 0) outside the 0.5 m gap.
Gyroviscosity: gyroviscous-cancellation model; the inertial Doppler operator becomes D* = lambda + i m (Omega + k Omega_*i)
(Omega_*i = p_i'/(e n B r), p_i = p/2) while dp, drho and xi are advected at Omega; locally this is
nu (nu - m k Omega_*) + N^2 = 0, the classical FLR condition |m k Omega_*| > 2N. k = 0, 0.5, 1, 2.
Profiles: p = p_pk (1 - x^4), rho = rho_pk (1 - x^4 + eps) inside the plasma, rho = eps rho_pk and p = 0 in the edge
continuation (thin layer of 0.05 a for the free boundary, out to the wall for the conducting case).
Discretisation: finite volumes on nodes r_j = j h (psi and q at nodes, fluxes at half nodes), a linear pencil
(A0 + lambda A1) x = 0 solved densely at 128 cells; every growing candidate is re-found at 64 and 256 cells and
counts as resolved only if its eigenvalue and growth rate drift less than 5%; the rest are flagged (continuum).

Deterministic FP64 on the CPU. Modes (Rule W launcher, CPU slot, --self-reporting): run.
"""
import argparse
import json
import math
import sys
from functools import lru_cache
from pathlib import Path
from time import monotonic

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import brentq

SCRIPTS = Path(__file__).resolve().parent
ROOT_ = SCRIPTS.parent
for p_ in (SCRIPTS, ROOT_/"src"):
    if str(p_) not in sys.path:
        sys.path.insert(0, str(p_))
import t312_return_geometry as r12  # noqa: E402
import t318_return_centring as t18  # noqa: E402
from c17_batches import ROOT, MIRROR, digest, encode  # noqa: E402

HERE = Path(__file__).resolve()
NOTE = ROOT/"notes/t315_return_stability.md"
OUT = ROOT/"findings/t321_shear_spectrum.json"
BACKUP = MIRROR/"t321"
CACHE = ROOT/"logs"/"t321"

A = r12.A_PL
B_L = r12.B_L
QE = r12.QE
OM_REF = 1e5                       # time unit 1e-5 s; lengths in a; densities in rho_pk
OMEGA0 = 1.825e5                   # note's counter-rotation amplitude (/s)
C_NULL = 8/15
EPS = .01                          # edge-continuation density floor (fraction of rho_pk)
DELTA_E = .05                      # free-boundary edge layer thickness (a)
X_WALL = (A+r12.WALL_GAP)/A        # conducting wall in leg labels (1.304 a)
GAMMA_TOL = 50.                    # /s
DRIFT = .05
MS = tuple(range(1, 41))
KAPPAS = (0., .5, 1., 2.)
N_BASE, N_LO, N_HI = 128, 64, 256
ROOM_MW = 30.
OMEGA_RF = 1e5                     # note's |omega/m| for the base profile


@lru_cache(maxsize=None)
def machine():
    bl = t18.baseline()
    sn, sw = r12.axis_nodes()
    ax = r12.axis(sn)
    _, C, _ = r12.kappa_integrals(sw, ax)
    C_iso = float(np.trace(C)/2)
    I = float((sw/ax["b"]**2).sum())
    rho_pk = bl["n_pk"]*t18.M_ION
    return dict(C=C_iso, I=I, p_pk=bl["p_pk"], n_pk=bl["n_pk"], rho_pk=rho_pk,
                P_hat=bl["p_pk"]/(rho_pk*A*A*OM_REF**2), g_hat=2*C_iso*A*A/I,
                omstar_hat=2*bl["p_pk"]/(QE*bl["n_pk"]*B_L*A*A)/OM_REF)


# ---------------------------------------------------------------- profiles (nondimensional: x = r/a, Omega/OM_REF)

class Profile:
    """kind: none | counter (s Omega0 scale (x^2 - 8/15)) | quartic (E_eq) | control (const rho, Omega, no drive)."""

    def __init__(self, kind, amp=0., kappa=0., eps=EPS, label=None):
        self.kind, self.amp, self.kappa, self.eps = kind, float(amp), float(kappa), float(eps)
        self.label = label or f"{kind}:{amp:g}"
        self.mc = machine()

    def omega(self, x):
        """Omega/OM_REF and d/dx."""
        x = np.asarray(x, float)
        if self.kind == "none":
            return 0*x, 0*x
        if self.kind == "counter":
            w = self.amp*OMEGA0/OM_REF
            return w*(x*x-C_NULL), 2*w*x
        if self.kind == "quartic":
            w = -2*self.amp/(A*B_L)/OM_REF
            return w*x*x, 2*w*x
        if self.kind in ("control", "control_free"):
            return self.amp/OM_REF+0*x, 0*x
        raise ValueError(self.kind)

    def rho(self, x):
        x = np.asarray(x, float)
        if self.kind.startswith("control"):
            return 1+0*x, 0*x
        inside = x <= 1
        return np.where(inside, 1-x**4+self.eps, self.eps), np.where(inside, -4*x**3, 0.)

    def dp(self, x):
        x = np.asarray(x, float)
        if self.kind.startswith("control"):
            return 0*x
        return np.where(x <= 1, -4*self.mc["P_hat"]*x**3, 0.)

    def g(self, x):
        if self.kind.startswith("control"):
            return 0*np.asarray(x, float)
        return self.mc["g_hat"]*np.asarray(x, float)

    def omstar(self, x):
        """k Omega_*i / OM_REF = k p_i'/(e n B r): p_i = p/2, n = rho/m_i (zero in the pressure-free layer)."""
        x = np.asarray(x, float)
        if self.kappa == 0 or self.kind.startswith("control"):
            return 0*x
        r, _ = self.rho(x)
        return np.where(x <= 1, -self.kappa*self.mc["omstar_hat"]*x*x/r, 0.)


# ---------------------------------------------------------------- assembly

def grid(N, bc):
    xb = 1+DELTA_E if bc == "free" else X_WALL
    h = xb/N
    npsi = N if bc == "free" else N-1
    return xb, h, npsi


def assemble(prof, m, N, bc):
    """Sparse A0, A1 with (A0 + lambda A1) x = 0; x = (psi_1..psi_n, q_1..q_n[, xi])."""
    xb, h, n = grid(N, bc)
    free = bc == "free"
    j = np.arange(1, n+1)
    x = j*h
    xp, xm = x+h/2, x-h/2
    rho_j, drho_j = prof.rho(x)
    rho_p, _ = prof.rho(xp)
    rho_m, _ = prof.rho(xm)
    Om_j, dOm_j = prof.omega(x)
    Om_p, dOm_p = prof.omega(xp)
    Om_m, dOm_m = prof.omega(xm)
    Os_j, Os_p, Os_m = Om_j+prof.omstar(x), Om_p+prof.omstar(xp), Om_m+prof.omstar(xm)
    W_p = rho_p*(2*Om_p+xp*dOm_p)
    W_m = rho_m*(2*Om_m+xm*dOm_m)
    ap, am = xp*rho_p/h**2, xm*rho_m/h**2
    im = 1j*m
    size = 2*n+(1 if free else 0)
    R0, C0, V0, R1, C1, V1 = [], [], [], [], [], []

    def put(R, Cc, V, r_, c_, v_):
        R.append(np.atleast_1d(r_))
        Cc.append(np.atleast_1d(c_))
        V.append(np.atleast_1d(v_).astype(complex))
    rows = j-1
    interior = rows if not free else rows[:-1]
    s = interior
    # psi rows (interior): A1 and A0
    put(R1, C1, V1, s, s, -ap[s]-am[s]-m*m*rho_j[s]/x[s])
    put(R0, C0, V0, s, s, im*(-ap[s]*Os_p[s]-am[s]*Os_m[s]-W_p[s]/(2*h)+W_m[s]/(2*h)-m*m*rho_j[s]*Os_j[s]/x[s]))
    up = s[s+1 < n] if not free else s
    put(R1, C1, V1, up, up+1, ap[up])
    put(R0, C0, V0, up, up+1, im*(ap[up]*Os_p[up]-W_p[up]/(2*h)+rho_j[up]*Om_j[up]/h))
    dn = s[s >= 1]
    put(R1, C1, V1, dn, dn-1, am[dn])
    put(R0, C0, V0, dn, dn-1, im*(am[dn]*Os_m[dn]+W_m[dn]/(2*h)-rho_j[dn]*Om_j[dn]/h))
    put(R0, C0, V0, s, n+s, -im*np.ones(len(s)))
    if free:
        k = n-1                                   # boundary node r_N = r_b
        a2 = 2*xm[k]*rho_m[k]/h**2
        put(R1, C1, V1, k, k, -a2-m*m*rho_j[k]/x[k])
        put(R1, C1, V1, k, k-1, a2)
        put(R0, C0, V0, k, k, im*(-a2*Os_m[k]+W_m[k]/h-m*m*rho_j[k]*Os_j[k]/x[k]+2*rho_j[k]*Om_j[k]/h))
        put(R0, C0, V0, k, k-1, im*(a2*Os_m[k]+W_m[k]/h-2*rho_j[k]*Om_j[k]/h))
        put(R0, C0, V0, k, n+k, -im)
        Pi0p = rho_j[k]*x[k]*Om_j[k]**2
        put(R0, C0, V0, k, 2*n, -im*Pi0p*2/h)
        put(R1, C1, V1, 2*n, 2*n, 1.)
        put(R0, C0, V0, 2*n, 2*n, im*Om_j[k])
        put(R0, C0, V0, 2*n, k, -im/x[k])
    # q rows
    src = (x*Om_j**2*drho_j+prof.g(x)*prof.dp(x))/x
    put(R1, C1, V1, n+rows, n+rows, np.ones(n))
    put(R0, C0, V0, n+rows, n+rows, im*Om_j)
    put(R0, C0, V0, n+rows, rows, im*src)
    A0 = sp.csr_matrix((np.concatenate(V0), (np.concatenate(R0), np.concatenate(C0))), shape=(size, size))
    A1 = sp.csr_matrix((np.concatenate(V1), (np.concatenate(R1), np.concatenate(C1))), shape=(size, size))
    return A0, A1


def spectrum(prof, m, N, bc):
    A0, A1 = assemble(prof, m, N, bc)
    M = -np.linalg.solve(A1.toarray(), A0.toarray())
    return sla.eigvals(M, overwrite_a=True, check_finite=False)


def nearest(prof, m, N, bc, sigma, k=6):
    """The eigenvalue nearest sigma (shift-invert; dense below 300 unknowns)."""
    A0, A1 = assemble(prof, m, N, bc)
    n = A0.shape[0]
    if n < 300:
        lam = sla.eigvals(-np.linalg.solve(A1.toarray(), A0.toarray()))
        return complex(lam[np.argmin(np.abs(lam-sigma))])
    s = sigma*(1+1e-9)+1e-12
    lu = spla.splu((A0+s*A1).tocsc())
    op = spla.LinearOperator((n, n), matvec=lambda v: lu.solve(A1@v), dtype=complex)
    try:
        mu = spla.eigs(op, k=min(k, n-2), which="LM", v0=np.ones(n, complex), return_eigenvectors=False, tol=1e-12,
                       maxiter=5000)
        lam = s-1/mu
    except spla.ArpackNoConvergence:
        lam = sla.eigvals(-np.linalg.solve(A1.toarray(), A0.toarray()))
    return complex(lam[np.argmin(np.abs(lam-sigma))])


def eigvec(prof, m, N, bc, lam):
    A0, A1 = assemble(prof, m, N, bc)
    n = A0.shape[0]
    s = lam*(1+1e-10)+1e-13
    lu = spla.splu((A0+s*A1).tocsc())
    v = np.ones(n, complex)
    for _ in range(8):
        v = lu.solve(A1@v)
        v /= np.linalg.norm(v)
    return v


def budget(prof, m, N, bc, lam, v):
    """Energy transfer: Re(lam) int rho |u|^2 = W_curv + W_cent + W_KH + W_bdy (nondimensional), radius of peak energy."""
    xb, h, n = grid(N, bc)
    free = bc == "free"
    x = np.arange(1, n+1)*h
    psi = v[:n]
    ext = np.concatenate([[0.], psi, [0.] if not free else [psi[-1]+(psi[-1]-psi[-2])]])
    dpsi = (ext[2:]-ext[:-2])/(2*h)
    ur = 1j*m*psi/x
    ut = -dpsi
    rho, drho = prof.rho(x)
    Om, dOm = prof.omega(x)
    D = lam+1j*m*Om
    dp = -1j*m*psi*prof.dp(x)/(x*D)
    dr = -1j*m*psi*drho/(x*D)
    w = np.full(n, h)
    if free:
        w[-1] = h/2
    dens = x*rho*(np.abs(ur)**2+np.abs(ut)**2)
    K = float((w*dens).sum())
    Wc = float(np.real((w*x*prof.g(x)*dp*np.conj(ur)).sum()))
    We = float(np.real((w*x*x*Om**2*dr*np.conj(ur)).sum()))
    Wk = float(-np.real((w*x*rho*x*dOm*ur*np.conj(ut)).sum()))
    Wb = 0.
    if free:
        xi = v[2*n]
        Pi0p = rho[-1]*x[-1]*Om[-1]**2
        Wb = float(-np.real(x[-1]*(-Pi0p*xi)*np.conj(ur[-1])))
    tot = Wc+We+Wk+Wb
    lhs = lam.real*K
    parts = dict(flute=Wc, centrifugal=We+Wb, kelvin_helmholtz=Wk)
    mech = max(parts, key=parts.get)
    return dict(mechanism=mech, W_flute=Wc/lhs, W_centrifugal_bulk=We/lhs, W_centrifugal_surface=Wb/lhs,
                W_kelvin_helmholtz=Wk/lhs, closure=(tot-lhs)/lhs, x_peak=float(x[np.argmax(dens)]),
                resonant=bool(np.min(np.abs(-lam.imag/m-Om)) < .02*max(np.abs(Om).max(), 1e-12)))


def scan_m(prof, m, bc, max_checks=8):
    """Spectrum at 128; growing candidates re-found at 64 and 256; the fastest resolved one, flagged count."""
    lam = spectrum(prof, m, N_BASE, bc)
    tol = GAMMA_TOL/OM_REF
    cand = sorted([l for l in lam if l.real > tol], key=lambda l: -l.real)
    out = dict(m=m, top_raw_per_s=float(max(lam.real)*OM_REF), n_growing_raw=len(cand), flagged=0, resolved=None)
    for c in cand[:max_checks]:
        lo = nearest(prof, m, N_LO, bc, c)
        hi = nearest(prof, m, N_HI, bc, c)
        d_lam = max(abs(lo-c), abs(hi-c))/abs(c)
        d_g = max(abs(lo.real-c.real), abs(hi.real-c.real))/c.real
        if d_lam < DRIFT and d_g < DRIFT and hi.real > tol:
            b = budget(prof, m, N_BASE, bc, c, eigvec(prof, m, N_BASE, bc, c))
            out["resolved"] = dict(gamma_per_s=hi.real*OM_REF, gamma_128_per_s=c.real*OM_REF,
                                   gamma_64_per_s=lo.real*OM_REF, omega_r_per_s=-hi.imag*OM_REF,
                                   drift_lambda=d_lam, drift_gamma=d_g, **b)
            break
        out["flagged"] += 1
    out["flagged"] += max(0, len(cand)-max_checks) if out["resolved"] is None else 0
    return out


def run_variant(prof, bc):
    rows = [scan_m(prof, m, bc) for m in MS]
    res = [r for r in rows if r["resolved"]]
    top = max(res, key=lambda r: r["resolved"]["gamma_per_s"]) if res else None
    drifts = [r["resolved"]["drift_lambda"] for r in res]
    return dict(label=prof.label, kind=prof.kind, amp=prof.amp, kappa=prof.kappa, eps=prof.eps, bc=bc, rows=rows,
                unstable_m=[r["m"] for r in res], fastest=None if top is None else dict(m=top["m"], **top["resolved"]),
                flagged_total=sum(r["flagged"] for r in rows), max_resolved_drift=max(drifts) if drifts else None)


# ---------------------------------------------------------------- verification

def quotient(prof, m, psi_fn, N=20000, xmax=1.):
    """Discrete Rayleigh quotient of the zero-flow operator: m^2 int (-g p') |psi|^2/x / int (x rho |psi'|^2 + m^2 rho
    |psi|^2/x), on the plasma x <= xmax."""
    h = xmax/N
    x = np.arange(1, N+1)*h
    psi = psi_fn(x)
    rho, _ = prof.rho(x)
    num = (h*m*m*(-prof.g(x)*prof.dp(x))*psi**2/x).sum()
    xh = np.arange(0, N)*h+h/2
    pe = np.concatenate([[0.], psi])
    rh, _ = prof.rho(xh)
    den = (h*xh*rh*((pe[1:]-pe[:-1])/h)**2).sum()+(h*m*m*rho*psi**2/x).sum()
    return math.sqrt(num/den)*OM_REF


def verification():
    mc = machine()
    p0 = Profile("none", eps=0.)
    rigid = quotient(p0, 1, lambda x: x)
    rho_pk = mc["rho_pk"]
    g1 = math.sqrt(2*mc["C"]*mc["p_pk"]/(rho_pk*mc["I"]))
    loc = {}
    for x0 in (.5, .8):
        q = quotient(p0, 4000, lambda x: x*np.exp(-(x-x0)**2/(2*.003**2)), N=40000)
        ref = math.sqrt(8*mc["C"]*(mc["p_pk"]/rho_pk)*x0**4/((1-x0**4)*mc["I"]))
        loc[str(x0)] = dict(quotient_per_s=q, formula_per_s=ref, rel=(q-ref)/ref)
    out = dict(rigid_quotient_per_s=rigid, rigid_formula_per_s=g1, rigid_rel=(rigid-g1)/g1, local=loc,
               t318_targets=dict(rigid=69321.42297232611, local_05=35797.42889429597, local_08=115479.33232063388))
    # zero-flow eigenvalues (free boundary, eps) for orientation: m = 1 and 40
    pa = Profile("none")
    for m in (1, 2, 40):
        lam = spectrum(pa, m, N_BASE, "free")
        out[f"zero_flow_top_m{m}_per_s"] = float(lam.real.max()*OM_REF)
    # force-free control: constant density, solid rotation, no drive, conducting wall -> omega = m Omega exactly
    Oc = 1e5
    pc = Profile("control", amp=Oc)
    worst_g, worst_w = 0., 0.
    for m in (1, 2, 5, 10, 20, 40):
        lam = spectrum(pc, m, N_BASE, "wall")
        worst_g = max(worst_g, float(np.abs(lam.real).max()*OM_REF))
        worst_w = max(worst_w, float(np.abs(-lam.imag*OM_REF-m*Oc).max()/(m*Oc)))
    out["control_neutral"] = dict(Omega_per_s=Oc, max_abs_growth_per_s=worst_g, max_rel_freq_error=worst_w)
    # free-surface control: the same column with a free boundary has the centrifugal surface mode Omega sqrt(m - 1)
    pf = Profile("control_free", amp=Oc)
    fs = {}
    for m in (2, 5, 10, 20):
        for N in (N_BASE, N_HI):
            lam = spectrum(pf, m, N, "free")
            fs[f"m{m}_N{N}"] = dict(gamma_per_s=float(lam.real.max()*OM_REF), analytic_per_s=Oc*math.sqrt(m-1))
    out["control_free_surface"] = fs
    return out


# ---------------------------------------------------------------- profile metrics

def trap(y, x):
    return float(((y[1:]+y[:-1])/2*np.diff(x)).sum())


def metrics(prof):
    mc = machine()
    x = np.linspace(0, 1, 20001)
    Om, dOm = (v*OM_REF for v in prof.omega(x))
    rho = mc["rho_pk"]*(1-x**4)
    I = mc["I"]
    phi = B_L*A*A*np.concatenate([[0.], np.cumsum((x[1:]*Om[1:]+x[:-1]*Om[:-1])/2*np.diff(x))])
    r = A*x
    stored = .5*I*trap(rho*(r*Om)**2*2*math.pi*r, r)
    pvis = I*trap(rho*(x*dOm)**2*2*math.pi*r, r)
    torque = np.abs(2*math.pi*I*rho*r**2*(x*dOm))
    Lang = I*trap(rho*r*r*Om*2*math.pi*r, r)
    omax = float(np.abs(Om).max())
    w_rf = OMEGA_RF*omax/(OMEGA0*C_NULL) if omax > 0 else 0.
    prf = 2*float(torque.max())*w_rf
    out = dict(peak_to_trough_kV=float((phi.max()-phi.min())/1e3), edge_field_kV_m=float(B_L*A*abs(Om[-1])/1e3),
               edge_speed_km_s=float(A*abs(Om[-1])/1e3), stored_flow_MJ=float(stored/1e6),
               viscous_MW_per_nuM=float(pvis/1e6), peak_viscous_torque_Nm_per_nuM=float(torque.max()),
               rf_phase_speed_per_s=w_rf, rf_pair_MW_per_nuM=prf/1e6,
               nuM_limit_for_30MW=(ROOM_MW*1e6/prf) if prf > 0 else None,
               net_angular_momentum_kg_m2_s=float(Lang), max_abs_Omega_per_s=omax)
    # differential rotation against twice the local growth rate
    gl = lambda xx: math.sqrt(8*mc["C"]*(mc["p_pk"]/mc["rho_pk"])*xx**4/((1-xx**4)*mc["I"]))  # noqa: E731
    sh = {}
    for xx in (.5, .73, .8, .9):
        _, d = prof.omega(np.array([xx]))
        sh[str(xx)] = float(abs(xx*d[0]*OM_REF)/(2*gl(xx)))
    out["shear_over_2gamma_loc"] = sh
    return out


def circuit_crossings(prof):
    """Radii where a B |Omega(x)| equals T-312's circuit-frequency fields (D and T, 4 lambda = 0 ... 0.99)."""
    d = json.loads((ROOT/"findings/t312_return_geometry.json").read_text(encoding="utf-8"))
    tab = d["response"]["table"]
    out = {}
    xs = np.linspace(0, 1, 4001)
    for sp_ in ("D", "T"):
        for p in ("0.0", "0.25", "0.5", "0.75", "0.9", "0.96", "0.99"):
            E = tab[f"{sp_}|forward|p={p}"]["circuit_frequency_field_kVm"]

            def f(xx):
                return A*B_L*abs(prof.omega(np.array([xx]))[0][0]*OM_REF)/1e3-E
            v = A*B_L*np.abs(prof.omega(xs)[0]*OM_REF)/1e3-E
            roots = [brentq(f, xs[i], xs[i+1], xtol=1e-12) for i in range(len(xs)-1) if v[i]*v[i+1] < 0]
            out[f"{sp_}|4lambda={p}"] = dict(E_kV_m=E, x=[round(float(z), 4) for z in roots])
    return out


# ---------------------------------------------------------------- run

def variants():
    main = [("a_none", Profile("none")), ("b_plus", Profile("counter", 1.)), ("b_minus", Profile("counter", -1.)),
            ("b_half", Profile("counter", .5)), ("c_150", Profile("quartic", 150e3)), ("c_450", Profile("quartic", 450e3)),
            ("d_x2", Profile("counter", 2.)), ("d_x4", Profile("counter", 4.))]
    out = []
    for name, p in main:
        for k in KAPPAS:
            out.append((f"{name}|k{k:g}|free|e{EPS:g}", Profile(p.kind, p.amp, k), "free"))
    for name, p in main[:6]:
        for k in (0., 1.):
            out.append((f"{name}|k{k:g}|wall|e{EPS:g}", Profile(p.kind, p.amp, k), "wall"))
    for name, p in main[:2]:
        for k in (0., 1.):
            for e in (.005, .02):
                out.append((f"{name}|k{k:g}|free|e{e:g}", Profile(p.kind, p.amp, k, eps=e), "free"))
    return out


def run():
    from opentrap.runctl import PauseRequest, RunReporter, Phase, lower_priority
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    t0 = monotonic()
    vs = variants()
    keys = [k for k, _, _ in vs]
    rep = RunReporter(title="t321_shear_spectrum", kind="generic", artifacts={"score": OUT},
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), "run"], run_key="t321", workers=1,
                      workers_max=1)
    rep.plan([Phase("Verification", keys=["verification"]), Phase("Variants", keys=keys)])
    CACHE.mkdir(parents=True, exist_ok=True)
    code = digest(HERE.read_bytes())
    try:
        rep.unit_started("Verification", "verification")
        ver = verification()
        rep.unit_done("Verification", "verification")
        results = {}
        for key, prof, bc in vs:
            if pause.requested() or rep.control().pause:
                rep.close("paused", "PAUSE set")
                return 3
            path = CACHE/(key.replace("|", "_")+".json")
            if path.exists():
                r = json.loads(path.read_text(encoding="utf-8"))
                if r.get("code") == code:
                    results[key] = r["result"]
                    rep.unit_done("Variants", key, already=True)
                    continue
            rep.unit_started("Variants", key)
            rep.set_activity(key)
            t1 = monotonic()
            res = run_variant(prof, bc)
            res["seconds"] = monotonic()-t1
            path.write_bytes(encode(dict(code=code, result=res)))
            results[key] = res
            print(key, round(res["seconds"], 2), res["unstable_m"][:6], flush=True)
            rep.unit_done("Variants", key)
        mc = machine()
        profs = dict(a_none=Profile("none"), b_plus=Profile("counter", 1.), b_minus=Profile("counter", -1.),
                     b_half=Profile("counter", .5), c_150=Profile("quartic", 150e3), c_450=Profile("quartic", 450e3),
                     d_x05=Profile("counter", .5), d_x1=Profile("counter", 1.), d_x2=Profile("counter", 2.),
                     d_x4=Profile("counter", 4.))
        met = {k: metrics(p) for k, p in profs.items()}
        cross = {k: circuit_crossings(p) for k, p in profs.items() if k in ("b_plus", "b_half", "c_150", "c_450", "d_x2")}
        # (d): smallest scale with no resolved growing branch, per m and kappa
        scan = {}
        for k in KAPPAS:
            per_m = {}
            for m in MS:
                ok = None
                for sc, nm in ((.5, "b_half"), (1., "b_plus"), (2., "d_x2"), (4., "d_x4")):
                    rr = results[f"{nm}|k{k:g}|free|e{EPS:g}"]
                    if m not in rr["unstable_m"]:
                        ok = sc
                        break
                per_m[str(m)] = ok if ok is not None else "none up to 4x"
            scan[f"k{k:g}"] = per_m
        summary = {}
        for key, r in results.items():
            summary[key] = dict(fastest=r["fastest"], unstable_m=r["unstable_m"], flagged=r["flagged_total"],
                                max_resolved_drift=r["max_resolved_drift"])
        base_reject = results[f"b_plus|k1|free|e{EPS:g}"]["unstable_m"]
        res = dict(test="T-321", note=str(NOTE.relative_to(ROOT)),
                   code={HERE.name: code, "t318_return_centring.py": digest((SCRIPTS/"t318_return_centring.py").read_bytes()),
                         "t312_return_geometry.py": digest((SCRIPTS/"t312_return_geometry.py").read_bytes())},
                   parameters=dict(**mc, Omega0=OMEGA0, c=C_NULL, eps=EPS, delta_edge=DELTA_E, x_wall=X_WALL,
                                   gamma_tol=GAMMA_TOL, drift=DRIFT, N=[N_LO, N_BASE, N_HI], kappas=list(KAPPAS)),
                   verification=ver, variants=results, summary=summary, metrics=met, circuit_crossings=cross,
                   shear_scan=scan,
                   rejection=dict(resolved_growing_branch_at_proposed_profile=bool(base_reject),
                                  unstable_m_nominal_flr=base_reject,
                                  unstable_m_no_flr=results[f"b_plus|k0|free|e{EPS:g}"]["unstable_m"],
                                  rf_pair_MW_per_nuM=met["b_plus"]["rf_pair_MW_per_nuM"],
                                  nuM_limit_for_30MW=met["b_plus"]["nuM_limit_for_30MW"]))
        res["seconds"] = monotonic()-t0
        data = encode(res)
        for p in (OUT, BACKUP/OUT.name):
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes(data)
            if digest(p.read_bytes()) != digest(data):
                raise ValueError(f"readback {p}")
        rep.close("finished")
    except Exception as exc:
        rep.close("failed", repr(exc))
        raise
    print(json.dumps(dict(rejection=res["rejection"], seconds=res["seconds"]), indent=1, default=float), flush=True)
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("run",))
    ap.parse_args()
    return run()


if __name__ == "__main__":
    raise SystemExit(main())
