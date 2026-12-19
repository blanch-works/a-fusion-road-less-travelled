"""T-358 stage 0: first contact of the steady T-356 alpha-wave spectrum (B3 multibounce, R180).

Spec: notes/t358_b3_multibounce_spec.md section 2.2 orders 0a-0d (Astra desk 1), with the definitions it cites
(section 3.1 eigenmode checks, 3.3 trapping cap, 4.4 collision operator, 4.5-4.6 transit integral).  Nothing from
section 4 onward is built: no walker, no pusher, no GPU.

0a  Read the T-356 full archive; keep the growing (g > 1e-8), alpha-emitting, kinetic slowing-down rows at
    T_e 30 then 24 keV, fraction 0.01 then 0.005, n = 1-4; recover each eigenvector at its complex root.
0b  Union contact set per temperature on a (u, xi) grid: |w - l Om - k_par v_par| <= 6.4 g + 4 pi |v_par|/L
    + 4 |k_par| sigma_v + l Om E/(m c^2), l = 0-6, both signs of v_par.
0c  Backward hitting problem with the adjoint of T-297's operator,
    L0 h = (c/2) h_uu + (b/u - a u) h_u + b/(2u^2) d_xi[(1 - xi^2) h_xi] = 0 (tau* units),
    h = 1 at contact or u = 1.3 u_birth, 0 at 45 keV, the actual 0/1 score on the escape set (contact wins ties);
    160^2 and 320^2; twice the contact width; the sidelobe stress.  Score = mean of h over xi at u_birth.
0d  Per host and fraction, after the leakage cut 2 gamma > nu_out, only if a screen survives.

Readings that are mine (stated in the finding): the doubled width doubles the whole right-hand side; a cell is in
contact if the resonance band meets the cell's v_par interval (conservative for an upper bound); the sidelobe kick
uses the total line amplitude A at the kappa = 3.2 trapping cap without power cuts; the union screen uses the
fraction-0.005 bath densities (0.495 n0 each), the control uses T-297's 0.5 n0.

Modes (Rule W launcher, CPU slot): run; d0 (order 0d again from the saved JSON); t360 (T-360: 0a-0d on the three
T-350 plain-tandem rows from the T-356 script's t360 archive, 1.25 T, L 300 m, per-row two-face mask, score =
births leaving axially before the 45 keV handoff, plus the birth-energy fraction they carry out).
"""
import argparse
import json
import math
import shutil
import sys
from time import monotonic, process_time

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.special import erf, gammainc, jv

from c17_batches import ROOT, MIRROR, digest, encode
import t356_alpha_waves as W

HERE = ROOT/"scripts/t358_first_contact.py"
OUT = ROOT/"findings/t358_first_contact.json"
BACKUP = MIRROR/"t358"
AMU, E, EPS0, C = 1.66053906660e-27, 1.602176634e-19, 8.8541878128e-12, 299792458.
M_A = 4.0015*AMU
MASS = dict(e=0.00054858, D=2.013553, T=3.015501)            # t276_alpha.BATHS, t271_mirror.MASS
TI, N0, LNL, SMALL_Z = 30., 5e19, 20., .05
L_PK, A_R, T_SLOW = 60., 1.644, 2.30
E_B, E_H = 3520., 45.
MASK = dict(rt=25/3, rp=4.15/3, phi_kV=180., Z=2)             # T-291 / T-297 two-face mask at 3 T
HOSTS = ("B3D2_Te30", "B3D2_Te24")
FRACS = (.01, .005)
EXPECT = {("B3D2_Te30", .01): (3, 1, 5, 2)}
VSTAR = math.sqrt(2*TI*1e3*E/M_A)
TAU = 4*math.pi*EPS0**2*M_A**2*VSTAR**3/(N0*4*E**4*LNL)
UB = math.sqrt(E_B/TI)
OM_A = 2*E*3./M_A
T360_OUT = ROOT/"findings/t360_plain_tandem_alpha_exit.json"
T360_CPU_CAP = 7.5*60.


def configure(B=3., L=60., t_slow=2.30):
    """Host parameters read by contact, sigma_v, sidelobe, recover and reflectivity (defaults: T-358's 3 T host)."""
    global OM_A, L_PK, T_SLOW
    OM_A, L_PK, T_SLOW = 2*E*B/M_A, L, t_slow


def slow_time(te, fuel, n=20000):
    """Deterministic no-loss slowing time birth -> 45 keV (s): integral du / (a u - b/u) in tau* units."""
    u = np.linspace(math.sqrt(E_H/TI), UB, n+1)
    a, c, b = coeffs(u, te, fuel)
    return float(np.trapezoid(1/(a*u-b/u), u))*TAU


# ---------------------------------------------------------------- collisions (T-297 triples_te, copied)
def series(z, m):
    return sum((-z)**k/(math.factorial(k)*(2*k+m)) for k in range(9))


def coeffs(u, te, fuel=.5):
    """Summed (a, c, b) over e, D, T baths at speeds u, tau* units, T-297 form."""
    u = np.asarray(u, float)
    a = np.zeros_like(u); c = np.zeros_like(u); b = np.zeros_like(u)
    for name, w in (("e", 1.), ("D", fuel), ("T", fuel)):
        th = te/TI if name == "e" else 1.
        q2 = MASS[name]/4.0015/th
        q = math.sqrt(q2)
        z = q2*u*u
        small = z <= SMALL_Z
        cc = np.where(small, 4*w*q*series(z, 3)/math.sqrt(math.pi), w*gammainc(1.5, z)/(q2*u**3))
        ee = np.where(small, 2*q*series(z, 1)/math.sqrt(math.pi), erf(q*u)/u)
        a += (1/th+q2)*cc; c += cc; b += w*ee-cc/2
    return a, c, b


# ---------------------------------------------------------------- exit mask (parameter)
def escapes(Kpar, Kperp, mask=MASK):
    """Two-face escape at the centre (keV): W >= rt K_perp and W >= rp K_perp + Z phi."""
    W_ = Kpar+Kperp
    return (W_ >= mask["rt"]*Kperp) & (W_ >= mask["rp"]*Kperp+mask["Z"]*mask["phi_kV"])


def perp_removal(W_exit=400., mask=MASK):
    """Fraction of isotropic births leaving at W >= W_exit if K_perp is drained at fixed K_par (two-face)."""
    def W_out(kp):
        kq = min(kp/(mask["rt"]-1), (kp-mask["Z"]*mask["phi_kV"])/(mask["rp"]-1))
        return kp+kq if kq >= 0 else -1.
    lo, hi = 0., E_B
    for _ in range(100):
        mid = .5*(lo+hi)
        lo, hi = (lo, mid) if W_out(mid) >= W_exit else (mid, hi)
    return 1-math.sqrt(hi/E_B), hi


# ---------------------------------------------------------------- 0a: archive rows and eigenvectors
def read_rows(full, pairs=None, expect=EXPECT):
    U = full["units"]
    out, stops, counts = [], [], {}
    for host, frac in (pairs or [(h, f) for h in HOSTS for f in FRACS]):
        for n in (1, 2, 3, 4):
            key = W.ukey((host, "slowing", frac, n))
            if key not in U:
                stops.append(f"missing {key}"); continue
            grow = [r for r in U[key]["rows"] if r["g"] > 1e-8]
            counts[key] = len(grow)
            for r in grow:
                ph = r.get("phys") or {}
                out.append(dict(host=host, frac=frac, row=r, ok_archive=bool(
                    ph.get("kinetic") and (ph.get("diss") or {}).get("alpha_kinetic_drive"))))
    for (host, frac), exp in expect.items():
        got = tuple(counts.get(W.ukey((host, "slowing", frac, n)), -1) for n in (1, 2, 3, 4))
        if got != exp:
            stops.append(f"count mismatch {host} {frac}: {got} against {exp}")
    return out, stops, counts


def recover(item, ems):
    """Section 3.1: eigenvector at the complex root, closure, kinetic flags, dissipated shares within 0.01."""
    r, host, frac = item["row"], item["host"], item["frac"]
    em = ems.setdefault((host, frac), W.build(host, frac, "slowing"))
    sc = W.scales(host)
    w = complex(r["w"], r["g"])*sc["OmA"]
    info = em.polarization_and_power(w, r["kperp"], r["kpar"])
    e = np.asarray(info["e_hat"], complex)
    e = e/np.linalg.norm(e)
    i = int(np.argmax(np.abs(e)))
    e = e*np.exp(-1j*np.angle(e[i]))
    d = W.diss_split(em, r, sc["OmA"])
    ad = r["phys"]["diss"]
    shares_ok = all(abs((d[k] or 0)-(ad[k] or 0)) < .01 for k in ("eta_DT", "eta_e"))
    ph = r["phys"]
    vc = ph.get("vg_complex") or {}
    vgp, vgz = abs(vc.get("vg_perp") or ph["vg_perp"]), abs(vc.get("vg_par") or ph["vg_par"])
    nu_out = vgp/A_R+vgz/(3*L_PK/8)
    n = r["n"]
    v_r = (r["w"]-n)*sc["OmA"]/r["kpar"]
    valid = bool(info["min_singular_ratio"] < 1e-9 and info["closure_rel_error"] < 1e-4 and ph["kinetic"]
                 and ph["herm_resid"] < 1e-3 and ph["energy_sign"] > 0 and d["alpha_kinetic_drive"] and shares_ok)
    return dict(host=host, frac=frac, n=n, w=r["w"], g=r["g"], kperp=r["kperp"], kpar=r["kpar"], kr=r["kr"],
                v_r=v_r, K_r_MeV=.5*M_A*v_r**2/E/1e6, eps=1-r["w"]/n, vg_perp=vgp, vg_par=vgz, nu_out=nu_out,
                two_gamma=2*r["g"]*sc["OmA"], absorb=-2*ph["g_abs_over_OmA"]*sc["OmA"], eta_e=d["eta_e"],
                eta_DT=d["eta_DT"], sv=info["min_singular_ratio"], closure=info["closure_rel_error"],
                shares_ok=shares_ok, valid=valid, funded_leak=bool(2*r["g"]*sc["OmA"] > nu_out),
                e=[[float(x.real), float(x.imag)] for x in e])


# ---------------------------------------------------------------- 0b: contact set
def grid(nu, nx):
    u = np.linspace(math.sqrt(E_H/TI), 1.3*UB, nu+1)
    xf = np.linspace(0., 1., nx+1)
    return u, xf, .5*(xf[1:]+xf[:-1])


def sigma_v(u, xi, te, fuel):
    _, c, b = coeffs(u, te, fuel)
    D = c[:, None]*xi[None, :]**2+b[:, None]*(1-xi[None, :]**2)
    vpar = np.maximum(u[:, None]*VSTAR*xi[None, :], 1.)
    t = np.minimum(np.minimum(L_PK/vpar, T_SLOW), (L_PK**2*TAU/(VSTAR**2*D))**(1/3))
    return VSTAR*np.sqrt(D*t/TAU)


def contact(lines, u, xf, xi, te, fuel, scale=1., dK=0.):
    """Cells (u node, xi cell) whose v_par interval meets a resonance band of any line, l = 0..6."""
    du = u[1]-u[0]
    v_lo, v_hi = np.maximum(u-du/2, 0)*VSTAR, (u+du/2)*VSTAR
    vp_lo, vp_hi = v_lo[:, None]*xf[None, :-1], v_hi[:, None]*xf[None, 1:]
    if dK > 0:                                                  # inflate by dK keV in K_par
        vp_lo = np.sqrt(np.maximum(vp_lo**2-2*dK*1e3*E/M_A, 0)); vp_hi = np.sqrt(vp_hi**2+2*dK*1e3*E/M_A)
    vc = u[:, None]*VSTAR*xi[None, :]
    sig = sigma_v(u, xi, te, fuel)
    Ek = (u**2*TI*1e3*E)[:, None]
    hit = np.zeros(vc.shape, bool)
    for ln in lines:
        w, g, k = ln["w"]*OM_A, ln["g"]*OM_A, abs(ln["kpar"])
        for l in range(7):
            width = scale*(6.4*g+4*math.pi*vc/L_PK+4*k*sig+l*OM_A*Ek/(M_A*C*C))
            off = abs(w-l*OM_A)
            hit |= (off >= k*vp_lo-width) & (off <= k*vp_hi+width)
    return hit


# ---------------------------------------------------------------- 0c: backward hitting problem
def solve(u, xf, xi, te, fuel, hit, scores, esc, hitvals=None, tops=None):
    """h on nodes u[1:-1] x xi cells; Dirichlet: contact 1 (or hitvals[k]), escape set -> scores[k], u[0] 0,
    u[-1] 1 (or tops[k])."""
    nu, nx = len(u)-1, len(xi)
    du, dx = u[1]-u[0], xf[1]-xf[0]
    a, c, b = coeffs(u, te, fuel)
    drift = b/u-a*u
    Ff = 1-xf**2
    fixed = np.zeros((nu+1, nx), bool); fixed[0] = fixed[-1] = True
    fixed |= esc | hit
    idx = -np.ones((nu+1, nx), int)
    free = np.argwhere(~fixed)
    idx[~fixed] = np.arange(len(free))
    rows, cols, vals = [], [], []
    rhs = np.zeros((len(free), len(scores)))
    vals_fixed = []
    for q, s in enumerate(scores):
        v = np.zeros((nu+1, nx)); v[-1] = 1. if tops is None else tops[q]
        v[esc] = s[esc]; v[hit] = 1. if hitvals is None or hitvals[q] is None else hitvals[q][hit]
        vals_fixed.append(v)
    I, J = free[:, 0], free[:, 1]
    diag = np.zeros(len(free))
    nb = []
    cu, dd, bb, uu = c[I], drift[I], b[I], u[I]
    up = cu/(2*du*du)+np.where(dd > 0, dd/du, 0.)
    dn = cu/(2*du*du)+np.where(dd < 0, -dd/du, 0.)
    nb += [(I+1, J, up), (I-1, J, dn)]
    ang = bb/(2*uu*uu*dx*dx)
    nb += [(I, J+1, ang*Ff[J+1]*(J+1 < nx)), (I, J-1, ang*Ff[J]*(J > 0))]
    k = np.arange(len(free))
    for (ii, jj, cf) in nb:
        jj = np.clip(jj, 0, nx-1)
        diag -= cf
        tgt = idx[ii, jj]
        m = tgt >= 0
        rows += [k[m]]; cols += [tgt[m]]; vals += [cf[m]]
        for q, v in enumerate(vals_fixed):
            rhs[~m, q] -= cf[~m]*v[ii[~m], jj[~m]]
    rows += [k]; cols += [k]; vals += [diag]
    A = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(len(free),)*2)
    sol = splu(A).solve(rhs)
    out = []
    for q, v in enumerate(vals_fixed):
        h = v.copy(); h[~fixed] = sol[:, q]
        out.append(h)
    return out


def birth_score(u, h):
    i = np.searchsorted(u, UB)-1
    f = (UB-u[i])/(u[i+1]-u[i])
    return float(np.mean((1-f)*h[i]+f*h[i+1]))


def exit_scores(u, xi, mask=MASK, slack=0.):
    Ek = (u**2*TI)[:, None]
    Kpar, Kperp = Ek*xi[None, :]**2, Ek*(1-xi[None, :]**2)
    esc = escapes(Kpar+slack, np.maximum(Kperp-slack, 0), mask)
    r180 = (esc & (Ek+slack >= 400)).astype(float)
    sieve = (esc & (Ek+slack >= 150) & (Ek-slack <= 600)).astype(float)
    return esc, [r180, sieve, esc.astype(float)]


def targets(u, xi, mask, slack, kind):
    """Boundary data per score.  r180: T-358's R180 and sieve.  exit (T-360): any axial exit before 45 keV, and the
    birth-energy fraction carried out, upper (a contact leaves with its whole energy) and lower (K_perp drained at
    fixed K_par to the escape boundary, at least the plug potential energy)."""
    esc, sc = exit_scores(u, xi, mask, slack)
    if kind == "r180":
        return esc, sc[:2], ("R180", "sieve"), None, None
    Ek = (u**2*TI)[:, None]*np.ones((1, len(xi)))
    Kq = Ek*xi[None, :]**2
    zp = mask["Z"]*mask["phi_kV"]
    kq = np.minimum(Kq/(mask["rt"]-1), (Kq-zp)/(mask["rp"]-1))
    drain = np.minimum(np.maximum(Kq+np.maximum(kq, 0), zp), Ek)
    top = u[-1]**2*TI/E_B
    if kind == "w2":                                            # T-364 W2: exits that leave above 150 keV
        e150 = (esc & (Ek >= 150.)).astype(float)
        return (esc, [e150, e150, sc[2], Ek/E_B, Ek/E_B], ("exit150_hi", "exit150_lo", "exit", "E_out_hi", "E_out_lo"),
                [(Ek >= 150.).astype(float), (drain >= 150.).astype(float), None, Ek/E_B, drain/E_B],
                [1., 1., 1., top, top])
    return esc, [sc[2], Ek/E_B, Ek/E_B], ("exit", "E_out_hi", "E_out_lo"), [None, Ek/E_B, drain/E_B], [1., top, top]


# ---------------------------------------------------------------- sidelobe stress (sections 3.3, 4.5)
def Cl(e, l, kperp, vperp, vpar):
    bk = kperp*vperp/OM_A
    ex, ey, ez = e
    return vpar*ez*jv(l, bk)+vperp*((ex+1j*ey)*jv(l-1, bk)+(ex-1j*ey)*jv(l+1, bk))/2


def cstar(ln, m=256):
    e = np.array([complex(*x) for x in ln["e"]])
    vb = UB*VSTAR

    def mx(m):
        v = np.linspace(0, 1.15*vb, m)[:, None]
        mu = np.linspace(-1, 1, m)[None, :]
        return float(np.max(np.abs(Cl(e, ln["n"], ln["kperp"], v*np.sqrt(1-mu**2), v*mu))))
    a, b = mx(m), mx(2*m)
    return b, abs(b/a-1)


def sidelobe(lines, u, xi, kappa=3.2):
    """sqrt(N) x quadrature sum of the maximum single-pass kicks (keV) in K_perp and K_par, Hann bound, and the
    birth half-packet impulse (incomplete integral bounded by 4/|Delta|)."""
    v = u[:, None]*VSTAR
    vpar, vperp = v*xi[None, :], v*np.sqrt(1-xi[None, :]**2)
    sp_, sz, bp, bz = (np.zeros(vpar.shape) for _ in range(4))
    for ln in lines:
        e = np.array([complex(*x) for x in ln["e"]])
        w, g, k = ln["w"]*OM_A, ln["g"]*OM_A, abs(ln["kpar"])
        A = M_A*w*(kappa*g)**2/(2*E*k*k*ln["cstar"])
        for l in range(7):
            delta = np.minimum(abs(l*OM_A+k*vpar-w), abs(l*OM_A-k*vpar-w))
            T = np.minimum(L_PK/(2*np.maximum(vpar, 1.)), T_SLOW)
            y = delta*L_PK/(2*np.maximum(vpar, 1.))
            env = np.where(y <= math.pi, 1., np.minimum(1., math.pi**2/np.maximum(y*(y*y-math.pi**2), 1e-300)))
            cl = np.abs(Cl(e, l, ln["kperp"], vperp, vpar))
            dW = 2*E*A*cl*T*env/(1e3*E)
            dWb = 2*E*A*cl*np.minimum(T, 4/np.maximum(delta, 1e-300))/(1e3*E)
            sp_ += (l*OM_A/w*dW)**2; sz += ((1-l*OM_A/w)*dW)**2
            bp += (l*OM_A/w*dWb)**2; bz += ((1-l*OM_A/w)*dWb)**2
    N = np.sqrt(np.maximum(T_SLOW*vpar/600., 1.))
    return N*np.sqrt(np.maximum(sp_, sz)), np.sqrt(bp), np.sqrt(bz)


# ---------------------------------------------------------------- run
def screen(lines, te, fuel, nu, mask=MASK, stress=False, kind="r180"):
    u, xf, xi = grid(nu, nu)
    res = {}
    esc, sc, names, hv, top = targets(u, xi, mask, 0., kind)
    for name, scale in (("base", 1.), ("double", 2.)):
        hit = contact(lines, u, xf, xi, te, fuel, scale)
        h = solve(u, xf, xi, te, fuel, hit, sc, esc & ~hit, hv, top)
        res[name] = dict(zip(names, (birth_score(u, x) for x in h)), contact_cells=int(hit.sum()))
    if stress:
        kick, bp, bz = sidelobe(lines, u, xi)
        hit = contact(lines, u, xf, xi, te, fuel, 1., dK=2.) | (kick > 1.)
        esc2, sc2, _, hv2, top2 = targets(u, xi, mask, 2., kind)
        h = solve(u, xf, xi, te, fuel, hit, sc2, esc2 & ~hit, hv2, top2)
        i = np.searchsorted(u, UB)
        inside = L_PK/300.                                      # packet over the 300 m central cell
        birth = []
        for q in range(len(names)):
            row = h[q][i]
            # births in the packet: best h within the impulse box (in xi at u_birth)
            dK = np.maximum(bp[i], bz[i])
            dxi = np.minimum(dK/(2*E_B*np.maximum(xi, 1e-3)), 1.)
            best = np.array([row[(xi >= x-d) & (xi <= x+d)].max() for x, d in zip(xi, dxi)])
            birth.append((1-inside)*birth_score(u, h[q])+inside*float(np.mean(best)))
        res["stress"] = dict(zip(names, birth), contact_cells=int(hit.sum()),
                             kick_cells=int((kick > 1.).sum()), max_kick_keV=float(kick.max()),
                             max_birth_impulse_keV=float(max(bp[i].max(), bz[i].max())))
    return res


def control(te, nu, mask=MASK):
    u, xf, xi = grid(nu, nu)
    esc, sc = exit_scores(u, xi, mask)
    h = solve(u, xf, xi, te, .5, np.zeros_like(esc), [sc[2]], esc)
    return birth_score(u, h[0])


def mode_run(args):
    from opentrap.runctl import PauseRequest, lower_priority
    lower_priority()
    pause = PauseRequest()
    t0, c0 = monotonic(), process_time()
    doc = dict(test="T-358", stage=0, identity=digest(HERE.read_bytes())[:16], mask=MASK,
               constants=dict(vstar=VSTAR, tau_star=TAU, u_birth=UB, L=L_PK, a=A_R, t_slow=T_SLOW))
    full = json.loads(W.FULL.read_bytes())
    items, stops, counts = read_rows(full)
    doc["counts"] = counts
    doc["perp_removal"] = dict(zip(("frac", "Kpar_min"), perp_removal()))
    if stops:
        doc["verdict"] = "DATA STOP: "+"; ".join(stops)
        OUT.write_bytes(encode(W.clean(doc))); print(doc["verdict"]); return 0
    ems = {}
    lines = [recover(it, ems) for it in items]
    for ln in lines:
        ln["cstar"], ln["cstar_refine"] = cstar(ln) if ln["valid"] else (None, None)
        print(json.dumps({k: (round(v, 6) if isinstance(v, float) else v) for k, v in ln.items() if k != "e"}),
              flush=True)
    doc["lines"] = lines
    if pause.requested():
        return 75
    doc["controls"] = {f"te{te:g}_{nu}": control(te, nu) for te in (30., 24.) for nu in (160, 320)}
    print("controls", doc["controls"], flush=True)
    doc["screens"] = {}
    for host in HOSTS:
        te = W.HOSTS[host]["Te_keV"]
        L = [ln for ln in lines if ln["host"] == host and ln["valid"]]
        for nu in (160, 320):
            if pause.requested():
                return 75
            doc["screens"][f"{host}_union_{nu}"] = screen(L, te, .495, nu, stress=True)
            print(host, nu, json.dumps(doc["screens"][f"{host}_union_{nu}"]), flush=True)
    doc["decision"] = decide(doc)
    if doc["decision"]["survivors"]:
        doc["order_0d"] = order_0d(doc)
    doc["cpu_seconds"] = process_time()-c0
    doc["seconds"] = monotonic()-t0
    OUT.write_bytes(encode(W.clean(doc)))
    BACKUP.mkdir(parents=True, exist_ok=True)
    shutil.copy2(OUT, BACKUP/OUT.name)
    print("decision", json.dumps(doc["decision"]), "cpu", doc["cpu_seconds"], flush=True)
    return 0


def reflectivity(ln):
    """Section 3.4: radial power return needed, max[0, 1 - a(2 gamma - |v_par g|/(3L/8))/|v_perp g|]; > 1 needs
    axial return too."""
    return max(0., 1-A_R*(ln["two_gamma"]-ln["vg_par"]/(3*L_PK/8))/ln["vg_perp"])


def order_0d(doc):
    """Per surviving host and fraction at 160^2: funded lines only (2 gamma > nu_out), and the perfect-retention
    boundary (all valid lines of that one bath, no leakage cut) with each line's required return."""
    out = {}
    for host, frac in doc["decision"]["survivors"]:
        te = W.HOSTS[host]["Te_keV"]
        bath = [ln for ln in doc["lines"] if ln["host"] == host and ln["frac"] == frac and ln["valid"]]
        funded = [ln for ln in bath if ln["funded_leak"]]
        out[f"{host}_{frac}"] = dict(
            funded=[(ln["n"], ln["w"]) for ln in funded],
            funded_scores=screen(funded, te, .5-frac, 160, stress=True) if funded else None,
            funded_scores_320=screen(funded, te, .5-frac, 320, stress=True) if funded else None,
            retention_scores=screen(bath, te, .5-frac, 160, stress=True) if bath else None,
            required_return=[dict(n=ln["n"], w=ln["w"], g=ln["g"], kr=ln["kr"], radial_return=reflectivity(ln))
                             for ln in bath if not ln["funded_leak"]])
        print("0d", host, frac, json.dumps({k: v for k, v in out[f"{host}_{frac}"].items()
                                            if k != "required_return"}), flush=True)
    return out


def mode_d0():
    """Recompute order 0d from the saved stage-0 JSON (lines, screens, decision) without re-reading the archive."""
    from opentrap.runctl import lower_priority
    lower_priority()
    c0 = process_time()
    doc = json.loads(OUT.read_bytes())
    doc["order_0d"] = order_0d(doc)
    doc["cpu_seconds_0d"] = process_time()-c0
    doc["identity_0d"] = digest(HERE.read_bytes())[:16]
    OUT.write_bytes(encode(W.clean(doc)))
    BACKUP.mkdir(parents=True, exist_ok=True)
    shutil.copy2(OUT, BACKUP/OUT.name)
    print("cpu_0d", doc["cpu_seconds_0d"], flush=True)
    return 0


def decide(doc):
    out, surv = {}, []
    for host in HOSTS:
        a, b = doc["screens"][f"{host}_union_160"], doc["screens"][f"{host}_union_320"]
        r = {}
        for key, thr in (("R180", .70), ("sieve", .75)):
            drift = max(abs(a[v][key]-b[v][key]) for v in ("base", "double", "stress"))
            top = max(b[v][key] for v in ("base", "double", "stress"))
            r[key] = dict(upper=top, drift=drift, bound=top+drift+.02, threshold=thr, closed=bool(top+drift+.02 < thr),
                          width_dependent=bool(b["base"][key]+drift+.02 < thr <= top+drift+.02))
        out[host] = r
        if not (r["R180"]["closed"] and r["sieve"]["closed"]):
            surv += [(host, f) for f in FRACS]
    return dict(per_host=out, survivors=surv, closed=not surv)


# ---------------------------------------------------------------- T-360: plain-tandem rows
def t360_mask(h, fr):
    """Two-face alpha mask: W >= max[20 K_perp, r_p K_perp + 2 e Phi_i], e Phi_i = x T_i from the T-350 row;
    r_p 20 on the coincident row P (plug at the choke), 3.07 on the separated rows."""
    return dict(rt=20., rp=20. if fr[h]["src"] == "R20_coincident" else 3.07, phi_kV=fr[h]["ePhi_keV"], Z=2)


def bounds(sc, key, marks):
    """T-358 stop arithmetic: largest variant at 320^2 + largest 160->320 shift + 0.02, against each mark."""
    a, b = sc[160], sc[320]
    drift = max(abs(a[v][key]-b[v][key]) for v in ("base", "double", "stress"))
    top = max(b[v][key] for v in ("base", "double", "stress"))
    bd = max(b[v][key] for v in ("base", "double"))+drift+.02
    return dict(upper=top, drift=drift, bound=top+drift+.02, clears={f"{m:g}": bool(top+drift+.02 >= m) for m in marks},
                bound_no_stress=bd, clears_no_stress={f"{m:g}": bool(bd >= m) for m in marks},
                base_clears={f"{m:g}": bool(b["base"][key]-drift-.02 >= m) for m in marks})


def t360_row(h, fr, lines, mask, check):
    frac, te = fr[h]["frac_used"], fr[h]["T_e"]
    fuel = .5-frac
    configure(1.25, 300., 2.30*slow_time(te, fuel)/slow_time(30., .5))
    bath = [ln for ln in lines if ln["host"] == h and ln["valid"]]
    funded = [ln for ln in bath if ln["funded_leak"]]
    marks = (.70, .94 if h == "PT_P" else .998)
    out = dict(mask=mask, t_slow=T_SLOW, slow_time_s=slow_time(te, fuel), fuel=fuel, marks=marks,
               funded_lines=[(ln["n"], ln["w"]) for ln in funded], n_lines=len(bath),
               required_return=[dict(n=ln["n"], w=ln["w"], g=ln["g"], kr=ln["kr"], radial_return=reflectivity(ln))
                                for ln in bath if not ln["funded_leak"]])
    for name, L in (("control", []), ("funded", funded), ("all", bath)):
        if name != "control" and not L:
            out[name] = None
            continue
        sc = {}
        for nu in (160, 320):
            check()
            sc[nu] = screen(L, te, fuel, nu, mask, stress=bool(L), kind="exit")
            if not L:
                sc[nu]["stress"] = sc[nu]["base"]
            print(h, name, nu, json.dumps(sc[nu]), flush=True)
        out[name] = dict(scores=sc, exit=bounds(sc, "exit", marks))
    return out


def mode_t360():
    from opentrap.runctl import PauseRequest, lower_priority
    lower_priority()
    pause = PauseRequest()
    t0, c0 = monotonic(), process_time()

    def check():
        if pause.requested():
            raise InterruptedError
        if process_time()-c0 > T360_CPU_CAP:
            raise TimeoutError
    W.t360_register()
    full = json.loads((W.T360_DIR/"t360_waves_full.json").read_bytes())
    fr = full["hand"]
    doc = dict(test="T-360", step=2, identity=digest(HERE.read_bytes())[:16], fractions=fr,
               constants=dict(vstar=VSTAR, tau_star=TAU, u_birth=UB, L=300., a=A_R, B=1.25))
    items, stops, counts = read_rows(full, [(h, fr[h]["frac_used"]) for h in W.T360_ROWS], expect={})
    doc["counts"] = counts
    if stops:
        doc["verdict"] = "DATA STOP: "+"; ".join(stops)
        T360_OUT.write_bytes(encode(W.clean(doc))); print(doc["verdict"]); return 0
    configure(1.25, 300., 2.30)
    ems = {}
    lines = [recover(it, ems) for it in items]
    for ln in lines:
        ln["cstar"], ln["cstar_refine"] = cstar(ln) if ln["valid"] else (None, None)
        print(json.dumps({k: (round(v, 6) if isinstance(v, float) else v) for k, v in ln.items() if k != "e"}),
              flush=True)
    doc["lines"], doc["rows"] = lines, {}
    try:
        for h in W.T360_ROWS:
            doc["rows"][h] = t360_row(h, fr, lines, t360_mask(h, fr), check)
        m = dict(t360_mask("PT_P", fr), rp=3.07)
        doc["rows"]["PT_P_rp3.07"] = t360_row("PT_P", fr, lines, m, check)
    except InterruptedError:
        doc["stopped"] = "PAUSE"
    except TimeoutError:
        doc["stopped"] = "CPU cap"
    doc["cpu_seconds"] = process_time()-c0
    doc["seconds"] = monotonic()-t0
    T360_OUT.write_bytes(encode(W.clean(doc)))
    BACKUP.parent.joinpath("t360").mkdir(parents=True, exist_ok=True)
    shutil.copy2(T360_OUT, BACKUP.parent/"t360"/T360_OUT.name)
    print("cpu", doc["cpu_seconds"], doc.get("stopped"), flush=True)
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("run", "d0", "t360"))
    a = ap.parse_args()
    return mode_d0() if a.mode == "d0" else mode_t360() if a.mode == "t360" else mode_run(a)


if __name__ == "__main__":
    sys.exit(main())
