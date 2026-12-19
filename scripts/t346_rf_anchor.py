"""T-346. Phaedrus-style RF radial anchor: can an ion-cyclotron-range standing wave give a restoring (ponderomotive)
radial force that cancels the lab's flute drive in a hot D-T mirror, at an affordable real power?

Spec: notes/t343_obscure_variants_triage.md entry "7 . RF" and section B (Astra desk), blocks B0-B5 built literally
and in order.  Every hand number of section B is UNCHECKED until B0 reproduces it.

Hosts (section B item 1), leg labels x = r / a, a = 1.644 m, pressure and density share f(x):
  open   D = 2 abs(J) / a^4 with J the T-300 debt per end (-3.80 MJ), n = 5e19 /m^3, T_e = 30 keV, p_pk 0.630 MPa
  closed D = P_pk C with the T-312 circuit (C = 0.313035 /m, P_pk = 2 p_pk = 1.30655 MPa), n = 5.939e19, T_e = 24 keV,
         p_pk 0.653 MPa
  ("T_e = 30/24 keV" and "p_pk = .630/.653 MPa" are read as open/closed, the note's slash convention); fuel half D half
  T, T_i = 30 keV, driven length L = 300 m of 3 T.
  K_bad = D int (-f') x^2 dx;  K_RF = (n L / a^2) int (-f') x Psibar' dx, Psibar = (Psi_D + Psi_T) / 2,
  Psi_s = e^2 E0^2 g / [4 m_s (omega^2 - Omega_s^2)], q = omega / Omega_D(3 T).
Blocks: B0 gates, B1 amplitude and ordering cuts, B2 slip friction, B3 hot propagation (opentrap.disp_em, Maxwellian
D, T, e; capped at eight tuples, cached), B4 eigenvector force, true quivers, absorbed power and wave energy, B5 decision.

Readings that are mine (labelled in the finding): v_star_s = sqrt(2 T_i / m_s) for each ion; the excursion cut
"max abs(v_s+-)/omega < .1a/s" is read as 0.1 a / s with s the envelope exponent; the field-depression B model is solved
for a (host, f, q, k_par) only after its uniform-B twin gives a transmissive branch (and is charged to the cap); for
sharp f it equals the uniform model inside the plasma, so it is not solved twice.

Modes (Rule W launcher, CPU slot): run.
"""
import argparse
import json
import math
import sys
import time

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

from c17_batches import ROOT, MIRROR, digest, encode

sys.path.insert(0, str(ROOT/"src"))
from opentrap.species import E_CHARGE as E, EPS0, MU0, C_LIGHT, M_ELECTRON as M_E, make_species  # noqa: E402

HERE = ROOT/"scripts/t346_rf_anchor.py"
OUT = ROOT/"findings/t346_rf_anchor.json"         # slim: per-tuple summaries only
FULL = MIRROR/"t346"/"t346_rf_anchor_full.json"     # full radial paths, D-archive only
BACKUP = MIRROR/"t346"
M_D = make_species("D", 1.).mass
M_T = make_species("T", 1.).mass
A = 1.644
B0 = 3.
L = 300.
TI_KEV = 30.
LNL = 20.
LZ = 30.
QS = (.72, .75, .80, .857, .90, .95, 1.005, 1.02, 1.05, 1.10, 1.20, 1.35, 1.60)
SS = (2, 8, 16, 32)
KPARS = (1., 3., .2, .05, 10., 20.)               # the order in which B3 spends its tuples
CAP = 8
CPU_CAP_S = 11*60.                                 # stop scheduling hot solves before the 12 CPU-minute cap
OM_D = E*B0/M_D
TI = TI_KEV*1e3*E


def hosts():
    t300 = json.loads((ROOT/"findings/t300_veto_check.json").read_text(encoding="utf-8"))
    t312 = json.loads((ROOT/"findings/t312_return_geometry.json").read_text(encoding="utf-8"))
    t318 = json.loads((ROOT/"findings/t318_return_centring.json").read_text(encoding="utf-8"))

    def find(d, key):
        if isinstance(d, dict):
            if key in d:
                return d[key]
            for v in d.values():
                r = find(v, key)
                if r is not None:
                    return r
        if isinstance(d, list):
            for v in d:
                r = find(v, key)
                if r is not None:
                    return r
        return None
    J = find(t300, "GP_surrogate_total")
    C = t312["integrals"]["circuit"]["C_iso"]
    p_pk = t312["normalisation"]["p_pk_Pa"]
    n_pk = t312["normalisation"]["n_pk"]
    g318 = find(t318, "gamma_rigid_closed_form_per_s")
    I318 = find(t318, "I_m")
    rho318 = find(t318, "rho_pk_kg_m3")
    return dict(
        open=dict(name="open", D=2*abs(J)*1e6/A**4, n=5e19, Te_keV=30., p_pk=.630e6, J_MJ=J),
        closed=dict(name="closed", D=2*p_pk*C, n=5.939e19, Te_keV=24., p_pk=.653e6, C=C, P_pk=2*p_pk, n_pk=n_pk,
                    gamma1=g318, I=I318, rho_pk=rho318))


# ---------------------------------------------------------------- profiles and envelopes
class Prof:
    """f(x): 'sharp' (f = 1 inside, edge derivative a unit delta at x = 1-) or 1 - x^m."""
    def __init__(self, kind, m=4):
        self.kind, self.m = kind, m
        self.label = "sharp" if kind == "sharp" else f"1-x^{m}"

    def f(self, x):
        return np.ones_like(x) if self.kind == "sharp" else 1-x**self.m

    def mfp(self, x):                               # -f'
        return np.zeros_like(x) if self.kind == "sharp" else self.m*x**(self.m-1)

    def edge(self, h, nodes=64):
        """int (-f') h dx on [0, 1]; for sharp f, h at the interior edge."""
        if self.kind == "sharp":
            return float(h(np.array([1.]))[0])
        xg, wg = np.polynomial.legendre.leggauss(nodes)
        x, w = (xg+1)/2, wg/2
        return float(np.sum(w*self.mfp(x)*h(x)))

    def vol(self, h, nodes=64):
        """int h(x) 2x dx on [0, 1] (h already carries f where it should)."""
        xg, wg = np.polynomial.legendre.leggauss(nodes)
        x, w = (xg+1)/2, wg/2
        return float(np.sum(w*2*x*h(x)))


class Env:
    def __init__(self, s, rising):
        self.s, self.rising = s, rising
        self.label = f"x^{s}" if rising else f"1-x^{s}"

    def g(self, x):
        return x**self.s if self.rising else 1-x**self.s

    def dg(self, x):
        return (1 if self.rising else -1)*self.s*x**(self.s-1)


PROFS = (Prof("sharp"), Prof("smooth", 4))
ENVS = tuple(Env(s, r) for r in (True, False) for s in SS)


# ---------------------------------------------------------------- cold force, quivers, friction (B1, B2)
def species_list(host):
    """(name, signed charge, mass, density fraction of n) for D, T, e."""
    return (("D", E, M_D, .5), ("T", E, M_T, .5), ("e", -E, M_E, 1.))


def Cq(q, electrons=False, B=B0):
    """Psibar / (E0^2 g) per fuel ion, J m^2/V^2: sum_s (n_s / n) q_s^2 / [4 m_s (omega^2 - Omega_s^2)]."""
    w = q*OM_D
    out = 0.
    for name, qs, m, fr in species_list(None):
        if name == "e" and not electrons:
            continue
        Om = qs*B/m
        out += fr*qs*qs/(4*m*(w*w-Om*Om))
    return out


def vpm(qs, m, q, Eamp, B=B0):
    """Peak circular velocities v+- = Omega E / [2 B (omega -+ Omega)], signed Omega."""
    w = q*OM_D
    Om = qs*B/m
    return Om*Eamp/(2*B*(w-Om)), Om*Eamp/(2*B*(w+Om))


def nu_pair(ma, mb, nb):
    """T-135 momentum-exchange rate of a on b scatterers alone (Z = 1, lnL fixed), /s."""
    denom = 12*math.pi**1.5*EPS0**2*math.sqrt(ma)*TI**1.5
    return nb*E**4*LNL*math.sqrt(2*mb/(ma+mb))/denom


def nu_ei(ne, Te_keV):
    """NRL electron collision rate 2.91e-6 n_cm lnL / T_eV^1.5 (/s)."""
    return 2.91e-6*ne*1e-6*LNL/(Te_keV*1e3)**1.5


def b1_row(host, prof, env, q):
    """Analytic amplitude for K_RF = K_bad, quiver and excursion cuts, stored and apparent powers, slip (B1, B2)."""
    n = host["n"]
    Kbad = host["D"]*prof.edge(lambda x: x*x)
    O = prof.edge(lambda x: x*env.dg(x))
    cq = Cq(q)
    row = dict(host=host["name"], f=prof.label, g=env.label, s=env.s, rising=env.rising, q=q, K_bad=Kbad, overlap=O,
               Cq=cq)
    E2 = Kbad*A*A/(n*L*cq*O) if cq*O != 0 else -1.
    cqe = Cq(q, electrons=True)
    E2e = Kbad*A*A/(n*L*cqe*O) if cqe*O != 0 else -1.
    row["E0_with_electrons_over_E0"] = math.sqrt(E2e/E2) if E2 > 0 and E2e > 0 else None
    if E2 <= 0:
        row.update(restoring=False, verdict="no restoring force")
        return row
    E0 = math.sqrt(E2)
    row.update(restoring=True, E0=E0)
    quiv, exc = {}, 0.
    for name, qs, m, fr in species_list(host)[:2]:
        vp, vm = vpm(qs, m, q, E0)                  # envelope maximum: max sqrt(g) = 1 in [0, 1]
        quiv[name] = (abs(vp)+abs(vm))/math.sqrt(2*TI/m)
        exc = max(exc, abs(vp)/(q*OM_D), abs(vm)/(q*OM_D))
    row.update(quiver_over_vstar=quiv, quiver_max=max(quiv.values()), excursion_m=exc, excursion_cut_m=.1*A/env.s,
               quiver_half_L=max(quiv.values())*math.sqrt(2))
    # stored quiver energy, apparent and travelling powers
    vol = math.pi*A*A*L

    def dens_v2(x, name, qs, m, fr):
        vp, vm = vpm(qs, m, q, 1.)
        return fr*n*prof.f(x)*m*(vp*vp+vm*vm)/2*E2*env.g(x)
    U = sum(vol*prof.vol(lambda x, a_=sp: dens_v2(x, *a_)) for sp in species_list(host)[:2])
    vA = B0/math.sqrt(MU0*n*(M_D+M_T)/2)
    row.update(U_osc_J=U, P_apparent_W=q*OM_D*U, P_travelling_W=U*vA/L, vA=vA, Q_needed_100MW=q*OM_D*U/1e8)
    row["slip"] = slip_cold(host, prof, env, q, E2)
    row["P_slip_W"] = row["slip"]["total"]
    cut_q = row["quiver_max"] <= .5
    cut_x = exc < .1*A/env.s
    row.update(quiver_ok=cut_q, excursion_ok=cut_x)
    if not cut_q:
        row["verdict"] = "fails quiver ordering"
    elif not cut_x:
        row["verdict"] = "fails excursion"
    elif .5*row["P_slip_W"] > 3e8:
        row["verdict"] = "robust miss > 300 MW at half friction"
    else:
        row["verdict"] = "survives B1-B2"
    return row


def slip_cold(host, prof, env, q, E2):
    """B2: pair friction m_a n_a nu_ab sum+- (v_a+- - v_b+-)^2 over 2 pi a^2 L x dx, D-T plus e-D and e-T."""
    n, vol = host["n"], math.pi*A*A*L
    sp = {nm: (qs, m, fr) for nm, qs, m, fr in species_list(host)}
    v = {nm: vpm(qs, m, q, 1.) for nm, (qs, m, fr) in sp.items()}
    kDT = nu_pair(M_D, M_T, 1.)                       # per unit scatterer density
    check = abs(M_D*.5*n*kDT*.5*n-M_T*.5*n*nu_pair(M_T, M_D, 1.)*.5*n)/(M_D*.5*n*kDT*.5*n)
    dDT = sum((v["D"][i]-v["T"][i])**2 for i in (0, 1))
    P_DT = vol*prof.vol(lambda x: M_D*.5*n*prof.f(x)*kDT*.5*n*prof.f(x)*dDT*E2*env.g(x))
    out = dict(DT=P_DT, symmetry_check=check)
    ke = nu_ei(1., host["Te_keV"])                    # per unit electron density
    for s in ("D", "T"):
        d = sum((v["e"][i]-v[s][i])**2 for i in (0, 1))
        out["e"+s] = vol*prof.vol(lambda x: M_E*n*prof.f(x)*ke*n*prof.f(x)*.5*d*E2*env.g(x))
    out["total"] = out["DT"]+out["eD"]+out["eT"]
    return out


# ---------------------------------------------------------------- B0
def b0(H):
    op, cl = H["open"], H["closed"]
    out = dict(J_MJ=op["J_MJ"], J_ok=abs(op["J_MJ"]/-3.80-1) < .01, D_open=op["D"],
               C=cl["C"], C_ok=abs(cl["C"]/.313035-1) < .01, P_pk=cl["P_pk"], P_pk_ok=abs(cl["P_pk"]/1.30655e6-1) < .01,
               D_closed=cl["D"], gamma1=cl["gamma1"])
    sm = Prof("smooth", 4)
    g2 = cl["D"]*sm.edge(lambda x: x*x)/(cl["rho_pk"]*cl["I"]*sm.vol(lambda x: sm.f(x)))
    out.update(gamma1_ruler=math.sqrt(g2), gamma1_ok=abs(math.sqrt(g2)/69300-1) < .01 and abs(cl["gamma1"]/69300-1) < .01,
               rho_pk_check=cl["n_pk"]*(M_D+M_T)/2/cl["rho_pk"]-1)
    try:                                              # T-321 normalisation (the machine it loads, read only)
        import t321_shear_spectrum as t321
        mc = t321.machine()
        out["t321"] = {k: float(v) for k, v in mc.items() if isinstance(v, (int, float))}
        out["t321_OM_REF"] = t321.OM_REF
    except Exception as ex:                           # noqa: BLE001
        out["t321_error"] = repr(ex)
    # overlaps: increasing g gives s (sharp) or 4s/(s+4) (1 - x^4), falling g the negative; quadrature to 1e-5
    ov = []
    for prof in PROFS:
        for env in ENVS:
            want = (1 if env.rising else -1)*(env.s if prof.kind == "sharp" else 4*env.s/(env.s+4))
            for nodes in (64, 128):
                got = prof.edge(lambda x: x*env.dg(x), nodes)
                ov.append(dict(f=prof.label, g=env.label, nodes=nodes, got=got, want=want, err=abs(got-want)))
    out["overlaps"] = ov
    out["overlaps_ok"] = all(o["err"] < 1e-5 for o in ov)
    # section B item 4 (sharp f, g = x^2, constant density out to a)
    sh, x2 = Prof("sharp"), Env(2, True)
    hand = {"open": {1.005: dict(E0=.141e6, U=1.2e9, wU=170e15, trav=23e12, Q=1.7e9, quivD=4.7e6),
                     1.20: dict(E0=.83e6, U=28e6, wU=4.9e15, trav=.55e12, Q=4.9e7, quivD=.69e6, slip=1e8)},
            "closed": {1.005: dict(E0=.081e6), 1.20: dict(E0=.48e6)}}
    rep = []
    for hn, by_q in hand.items():
        for q, want in by_q.items():
            r = b1_row(H[hn], sh, x2, q)
            vp, _ = vpm(E, M_D, q, r["E0"])
            got = dict(E0=r["E0"], U=r["U_osc_J"], wU=r["P_apparent_W"], trav=r["P_travelling_W"],
                       Q=r["Q_needed_100MW"], quivD=abs(vp), slip=r["slip"]["DT"])
            for k, wv in want.items():
                tol = .10 if k == "slip" else .05
                rep.append(dict(host=hn, q=q, item=k, hand=wv, machine=got[k], rel=got[k]/wv-1, ok=abs(got[k]/wv-1) <= tol))
    psi = {hn: H[hn]["D"]*A*A/(2*H[hn]["n"]*L)/E for hn in H}
    rep += [dict(host="open", q=None, item="Psibar(1) eV", hand=585., machine=psi["open"], rel=psi["open"]/585-1,
                 ok=abs(psi["open"]/585-1) <= .05),
            dict(host="closed", q=None, item="Psibar(1) eV", hand=194., machine=psi["closed"], rel=psi["closed"]/194-1,
                 ok=abs(psi["closed"]/194-1) <= .05),
            dict(host="open", q=None, item="v_star_D", hand=1.70e6, machine=math.sqrt(2*TI/M_D),
                 rel=math.sqrt(2*TI/M_D)/1.70e6-1, ok=abs(math.sqrt(2*TI/M_D)/1.70e6-1) <= .05)]
    r2, r16 = b1_row(H["open"], sh, x2, 1.2), b1_row(H["open"], sh, Env(16, True), 1.2)
    rep.append(dict(host="open", q=1.2, item="slip drop sharp s 2 -> 16", hand=36., machine=r2["P_slip_W"]/r16["P_slip_W"],
                    rel=r2["P_slip_W"]/r16["P_slip_W"]/36-1, ok=abs(r2["P_slip_W"]/r16["P_slip_W"]/36-1) <= .05))
    out["section_B4"] = rep
    out["section_B4_ok"] = all(r["ok"] for r in rep)
    out["slip_symmetry"] = r2["slip"]["symmetry_check"]
    # equal q/m gives zero pair heating
    out["equal_qm_zero"] = equal_qm_zero()
    out["passed"] = bool(out["J_ok"] and out["C_ok"] and out["P_pk_ok"] and out["gamma1_ok"] and out["overlaps_ok"]
                         and out["slip_symmetry"] < 1e-8 and out["equal_qm_zero"] == 0.)
    return out


def equal_qm_zero():
    q = 1.2
    a = vpm(E, M_D, q, 1.)
    b = vpm(2*E, 2*M_D, q, 1.)
    return float(sum((a[i]-b[i])**2 for i in (0, 1)))


# ---------------------------------------------------------------- B3 hot propagation
def plasma(host, dens, B, nmax_mult=1, T_scale=1.):
    from opentrap.disp_em import ElectromagneticDispersion
    from opentrap.disp_es import DispersionSpecies
    n = host["n"]*dens
    sp = [make_species("D", n/2, T_eV=TI_KEV*1e3*T_scale), make_species("T", n/2, T_eV=TI_KEV*1e3*T_scale),
          make_species("e", n, T_eV=host["Te_keV"]*1e3*T_scale)]
    if nmax_mult == 1:
        ents = [DispersionSpecies(s) for s in sp]
    else:
        ents = []
        for s in sp:
            from opentrap.disp_em import _get_maxwellian_species_cache
            ents.append(DispersionSpecies(s, n_max=nmax_mult*max(4, _get_maxwellian_species_cache(s, 400., B, None).n_base)))
    return ElectromagneticDispersion(ents, B)


def MH(em, w, k, kp):
    M, Q = em.wave_matrix(complex(w, 0.), k, kp)
    return .5*(M+M.conj().T), Q


def det_h(em, w, k, kp):
    return float(np.prod(np.linalg.eigvalsh(MH(em, w, k, kp)[0])))


def cold_fast(host, dens, B, w, kp):
    S, Dd = 1., 0.
    for name, qs, m, fr in species_list(host):
        wp2 = fr*host["n"]*dens*qs*qs/(EPS0*m)
        Om = qs*B/m
        S -= wp2/(w*w-Om*Om)
        Dd += Om*wp2/(w*(w*w-Om*Om))
    R, Lc = S+Dd, S-Dd
    n2 = (kp*C_LIGHT/w)**2
    N2 = (R-n2)*(Lc-n2)/(S-n2)
    return (w/C_LIGHT)*math.sqrt(N2) if N2 > 0 else float("nan"), dict(R=R, L=Lc, S=S)


def roots_at(em, w, kp, ks):
    d = np.array([det_h(em, w, k, kp) for k in ks])
    out = []
    for i in range(len(ks)-1):
        if not (np.isfinite(d[i]) and np.isfinite(d[i+1])) or d[i]*d[i+1] >= 0:
            continue
        k = brentq(lambda kk: det_h(em, w, kk, kp), ks[i], ks[i+1], xtol=1e-12*ks[i+1], rtol=1e-14, maxiter=200)
        ev = np.linalg.eigvalsh(MH(em, w, k, kp)[0])
        if np.min(np.abs(ev)) < 1e-7*np.max(np.abs(ev)):           # a root, not a pole
            out.append(float(k))
    return out


def wave_at(em, w, k, kp):
    H, Q = MH(em, w, k, kp)
    ev, vec = np.linalg.eigh(H)
    i = int(np.argmin(np.abs(ev)))
    e = vec[:, i]

    def lam(ww, kk):
        return float(np.vdot(e, MH(em, ww, kk, kp)[0] @ e).real)
    dk, dw = 1e-4*k, 1e-5*w
    dl_dk = (lam(w, k+dk)-lam(w, k-dk))/(2*dk)
    dl_dw = (lam(w+dw, k)-lam(w-dw, k))/(2*dw)
    im_q = {nm: float(np.vdot(e, Qs @ e).imag) for nm, Qs in Q.items()}
    return dict(e=e, im_q=im_q, dl_dk=dl_dk, dl_dw=dl_dw, kappa=2*sum(im_q.values())/abs(dl_dk),
                im_w=-sum(im_q.values())/dl_dw, vg=-dl_dk/dl_dw, resid=float(np.min(np.abs(ev))/np.max(np.abs(ev))))


def Bfield(host, prof, bmodel, x):
    if bmodel == "uniform" or prof.kind == "sharp":
        return B0*np.ones_like(np.atleast_1d(x))
    return np.sqrt(B0**2+2*MU0*host["p_pk"]*(1-prof.f(np.atleast_1d(x))))


def resonant(host, prof, bmodel, q, kp, xs):
    """Cold-ion-force validity: abs(omega - Omega_s) > 3 max(k_par, 1/L_z) sqrt(T_s / m_s) for D and T at every node."""
    w = q*OM_D
    worst = math.inf
    for x in xs:
        B = float(Bfield(host, prof, bmodel, x)[0])
        for m in (M_D, M_T):
            worst = min(worst, abs(w-E*B/m)/(3*max(kp, 1/LZ)*math.sqrt(TI/m)))
    return worst <= 1., worst


def propagate(host, prof, q, kp, bmodel, nx=24, nk=64):
    """Inward fast branch on x = .05 ... .995, tracked from outside by eigenvector overlap."""
    w = q*OM_D
    xs = np.linspace(.05, .995, nx)
    rhoD = math.sqrt(2*TI/M_D)/OM_D
    ks = np.linspace(4e-3/rhoD, 4/rhoD, nk)            # k_perp = 0 ... 4 / rho_D (first node just above 0)
    uniform = prof.kind == "sharp" or bmodel == "uniform" and prof.kind == "sharp"
    nodes = {}
    cache = {}
    for i in range(nx-1, -1, -1):
        x = xs[i]
        dens = float(prof.f(np.array([x]))[0])
        B = float(Bfield(host, prof, bmodel, x)[0])
        key = (round(dens, 12), round(B, 12)) if not uniform else "u"
        if key not in cache:
            em = plasma(host, dens, B)
            cache[key] = (em, roots_at(em, w, kp, ks), cold_fast(host, dens, B, w, kp)[0])
        nodes[i] = dict(x=float(x), dens=dens, B=B, key=key)
    # start: outermost node with a root within 15% of the cold fast wave
    path, prev_e, prev_k, prev_kc, start = {}, None, None, None, None
    unresolved = []
    for i in range(nx-1, -1, -1):
        em, rts, kc = cache[nodes[i]["key"]]
        if prev_e is None:
            if not rts or not np.isfinite(kc):
                continue
            j = int(np.argmin([abs(r-kc) for r in rts]))
            if abs(rts[j]-kc) > .15*kc:
                continue
            k = rts[j]
            start = i
        else:
            if not rts:
                break
            cands = []
            for r in rts:
                wv = wave_at(em, w, r, kp)
                cands.append((abs(np.vdot(prev_e, wv["e"])), r))
            ov, k = max(cands)
            # continuity of the branch normalised to the local cold fast wave (raw k rises steeply with density)
            if np.isfinite(kc) and np.isfinite(prev_kc):
                if abs(k/kc-prev_k/prev_kc) > .25*prev_k/prev_kc:
                    break
            elif abs(k-prev_k) > .25*prev_k+.02/rhoD:
                break
            close = [r for r in rts if r != k and abs(r-k) < .02*k]
            if close:
                unresolved.append(f"merging roots at x={nodes[i]['x']:.3f}")
        wv = wave_at(em, w, k, kp)
        path[i] = dict(x=nodes[i]["x"], k=k, dens=nodes[i]["dens"], B=nodes[i]["B"], kappa=wv["kappa"],
                       kappa_over_k=wv["kappa"]/k, vg_sign=float(np.sign(wv["vg"])), resid=wv["resid"],
                       e=[[c.real, c.imag] for c in wv["e"]], im_q=wv["im_q"], dl_dw=wv["dl_dw"], dl_dk=wv["dl_dk"])
        prev_e, prev_k, prev_kc = wv["e"], k, kc
    out = dict(q=q, k_par=kp, bmodel=bmodel, nx=nx, nk=nk, start_index=start, path=[path[i] for i in sorted(path)])
    idx = sorted(path)
    out["reaches_x"] = path[idx[0]]["x"] if idx else None
    out["starts_x"] = path[idx[-1]]["x"] if idx else None
    out["continuous"] = bool(idx and idx[0] == 0 and idx[-1] == nx-1 and len(idx) == nx)
    if idx and idx[-1] < nx-1:                          # edge gap: cold evanescence between the antenna side and start
        xg = [nodes[i]["x"] for i in range(idx[-1], nx)]
        kap = []
        for i in range(idx[-1], nx):
            S_, Dd = 1., 0.
            for name, qs, m, fr in species_list(host):
                wp2 = fr*host["n"]*nodes[i]["dens"]*qs*qs/(EPS0*m)
                Om = qs*nodes[i]["B"]/m
                S_ -= wp2/(w*w-Om*Om)
                Dd += Om*wp2/(w*(w*w-Om*Om))
            n2 = (kp*C_LIGHT/w)**2
            N2 = (S_+Dd-n2)*(S_-Dd-n2)/(S_-n2)
            kap.append((w/C_LIGHT)*math.sqrt(max(-N2, 0.)))
        out["edge_gap"] = dict(from_x=xg[0], to_x=xg[-1],
                               cold_evanescent_amplitude_efolds=float(np.trapezoid(kap, A*np.array(xg))))
    if idx and idx[0] > 0:
        out["inner_end_x"] = path[idx[0]]["x"]
    if idx and any(path[i]["kappa_over_k"] > .05 for i in idx):
        unresolved.append("kappa/k_perp > 0.05")
    if idx and len({path[i]["vg_sign"] for i in idx}) > 1:
        unresolved.append("group velocity changes sign along the branch")
    if idx and max(path[i]["resid"] for i in idx) >= 1e-7:
        unresolved.append("root residual >= 1e-7")
    out["unresolved"] = unresolved
    out["attenuation_power_efolds"] = float(np.trapezoid([path[i]["kappa"] for i in idx], [A*path[i]["x"] for i in idx])) \
        if len(idx) > 1 else 0.
    # doubled harmonic cap at the outermost and innermost tracked nodes
    hc = []
    for i in ([idx[0], idx[-1]] if idx else []):
        em2 = plasma(host, path[i]["dens"], path[i]["B"], nmax_mult=2)
        wv = wave_at(em2, w, path[i]["k"], kp)
        hc.append(dict(x=path[i]["x"], dk_over_k=abs(float(np.vdot(np.array([complex(*c) for c in path[i]["e"]]),
                                                         MH(em2, w, path[i]["k"], kp)[0] @ np.array([complex(*c) for c in path[i]["e"]])).real)
                                              / wv["dl_dk"])/path[i]["k"]))
    out["harmonic_cap_doubled"] = hc
    return out


def cold_limit_check(host):
    """1 eV species: hot tensor against cold R, L, S away from the poles, within 1%."""
    res = []
    for q in (.80, 1.20, 1.60):
        w = q*OM_D
        em = plasma(host, 1., B0, T_scale=1/(TI_KEV*1e3))
        M, _ = em.wave_matrix(complex(w, 0.), 1e-3, 0.)
        _, c = cold_fast(host, 1., B0, w, 0.)
        S_hot = M[0, 0].real
        D_hot = (1j*M[0, 1]).real                   # Stix K_xy = -i D
        res.append(dict(q=q, S_rel=abs(S_hot/c["S"]-1), D_rel=abs(D_hot/((c["R"]-c["L"])/2)-1)))
    return dict(rows=res, ok=all(r["S_rel"] < .01 and r["D_rel"] < .01 for r in res))


# ---------------------------------------------------------------- B4 eigenvector force and powers, B5 decision
def b4(host, prof, env, q, prop, force_species=("D", "T")):
    """Revised force with the eigenvector intensities, true complex quivers, slip, absorbed power and wave energy.
    force_species: the species whose ponderomotive potential enters the force (T-346 B4: D, T; T-349: D, T, e)."""
    w = q*OM_D
    pts = prop["path"]
    if len(pts) < 2:
        return None
    xs = np.array([p["x"] for p in pts])
    ev = np.array([[complex(*c) for c in p["e"]] for p in pts])           # (P, 3) unit Hermitian eigenvectors
    Ep = (ev[:, 0]+1j*ev[:, 1])/math.sqrt(2)
    Em = (ev[:, 0]-1j*ev[:, 1])/math.sqrt(2)
    Ez = ev[:, 2]
    Bn = np.array([p["B"] for p in pts])
    spl = {k: CubicSpline(xs, v, bc_type="natural") for k, v in (("p", np.abs(Ep)**2), ("m", np.abs(Em)**2),
                                                                   ("z", np.abs(Ez)**2), ("B", Bn))}

    def clamp(x):
        return np.clip(x, xs[0], xs[-1])

    def ival(name, x):
        return spl[name](clamp(x))

    def dval(name, x):                         # one-sided extension: constant beyond the end nodes
        inside = (x >= xs[0]) & (x <= xs[-1])
        return np.where(inside, spl[name](clamp(x), 1), 0.)
    sp2 = species_list(host)[:2]                 # ions: quiver and excursion cuts
    spf = [s for s in species_list(host) if s[0] in force_species]

    def coef(x, part):
        """sum_s (n_s/n) q_s^2 / (4 m_s) x [1/(omega(omega -+ Omega_s)) or 1/omega^2]; Omega at the local field."""
        Bx = ival("B", x)
        tot = 0.
        for name, qs, m, fr in spf:
            Om = qs*Bx/m
            tot = tot+fr*qs*qs/(4*m)*(1/(w*(w-Om)) if part == "p" else 1/(w*(w+Om)) if part == "m" else 1/w**2)
        return tot

    def h(x):                                  # Psibar / E0^2
        return env.g(x)*sum(coef(x, pt)*ival(pt, x) for pt in ("p", "m", "z"))

    def dh(x):                                 # differentiate intensities only (magnetisation omitted)
        return sum(coef(x, pt)*(env.dg(x)*ival(pt, x)+env.g(x)*dval(pt, x)) for pt in ("p", "m", "z"))
    n = host["n"]
    Kbad = host["D"]*prof.edge(lambda x: x*x)
    if prof.kind == "sharp":                   # analytic one-sided intensity derivative at the interior edge
        O = float(dh(np.array([1.]))[0])           # inner limit: intensities constant, g' at x = 1
        O_lin = Cq(q)*env.dg(1.)
    else:
        O = prof.edge(lambda x: x*dh(x), 128)
        O_lin = Cq(q)*prof.edge(lambda x: x*env.dg(x), 128)
    res = dict(revised_overlap=O, linear_overlap=O_lin, overlap_ratio=O/O_lin if O_lin else None)
    if O <= 0:
        res.update(restoring=False)
        return res
    E2 = Kbad*A*A/(n*L*O)
    E0 = math.sqrt(E2)
    res.update(restoring=True, E0=E0)
    # true quivers (rms phasors) at each node; cuts on the envelope maximum
    xg, wg = np.polynomial.legendre.leggauss(128)
    xq, wq = (xg+1)/2, wg/2
    vol = math.pi*A*A*L

    def quiv(x, qs, m):
        Bx = ival("B", x)
        Om = qs*Bx/m
        ep = np.interp(x, xs, Ep.real)+1j*np.interp(x, xs, Ep.imag)
        em_ = np.interp(x, xs, Em.real)+1j*np.interp(x, xs, Em.imag)
        ez = np.interp(x, xs, Ez.real)+1j*np.interp(x, xs, Ez.imag)
        amp = E0*np.sqrt(env.g(x))
        return (1j*qs*amp*ep/(math.sqrt(2)*m*(w-Om)), 1j*qs*amp*em_/(math.sqrt(2)*m*(w+Om)),
                1j*qs*amp*ez/(math.sqrt(2)*m*w))
    xx = np.linspace(0, 1, 401)
    qv, exc = {}, 0.
    for name, qs, m, fr in sp2:
        vp, vm, vz = quiv(xx, qs, m)
        speed = np.abs(vp)+np.abs(vm)+np.abs(vz)*math.sqrt(2)   # circular amplitudes; parallel rms -> peak
        qv[name] = float(np.max(speed)/math.sqrt(2*TI/m))
        exc = max(exc, float(np.max(np.abs(vp)/w)), float(np.max(np.abs(vm)/w)))
    res.update(quiver_over_vstar=qv, quiver_max=max(qv.values()), excursion_m=exc, excursion_cut_m=.1*A/env.s,
               quiver_ok=max(qv.values()) <= .5, excursion_ok=exc < .1*A/env.s)
    # slip with complex relative phases
    V = {nm: quiv(xq, qs, m) for nm, qs, m, fr in species_list(host)}
    fq = prof.f(xq)
    kDT = nu_pair(M_D, M_T, 1.)
    ke = nu_ei(1., host["Te_keV"])

    def d2(a, b):
        return sum(np.abs(V[a][i]-V[b][i])**2 for i in range(3))
    P = dict(DT=vol*float(np.sum(wq*2*xq*M_D*.5*n*fq*kDT*.5*n*fq*d2("D", "T"))),
             eD=vol*float(np.sum(wq*2*xq*M_E*n*fq*ke*n*fq*.5*d2("e", "D"))),
             eT=vol*float(np.sum(wq*2*xq*M_E*n*fq*ke*n*fq*.5*d2("e", "T"))))
    P["total"] = P["DT"]+P["eD"]+P["eT"]
    res["slip"] = P
    # absorbed power and wave energy, E^2 = E0^2 g(x); node quantities interpolated, constant beyond the end nodes
    imq = {s: np.array([p["im_q"][s] for p in pts]) for s in pts[0]["im_q"]}
    dl = np.array([p["dl_dw"] for p in pts])
    loc_abs = {s: EPS0*w*E2*env.g(xq)*np.interp(xq, xs, v)/2 for s, v in imq.items()}
    res["P_abs_by_species_W"] = {s: vol*float(np.sum(wq*2*xq*v)) for s, v in loc_abs.items()}
    res["P_abs_W"] = sum(res["P_abs_by_species_W"].values())
    loc_U = EPS0*w*E2*env.g(xq)*np.interp(xq, xs, dl)/4
    res["U_wave_J"] = vol*float(np.sum(wq*2*xq*loc_U))
    res["U_positive"] = bool(np.all(dl > 0))
    imw = -np.array([sum(p["im_q"].values()) for p in pts])/dl
    lhs = -2*imw*EPS0*w*dl/4
    rhs = EPS0*w*np.array([sum(p["im_q"].values()) for p in pts])/2
    res["local_power_identity_max_rel"] = float(np.max(np.abs(lhs-rhs)/np.maximum(np.abs(rhs), 1e-300)))
    # B1 = k x E / omega at the edge node (diagnostic), circular components, spin layer
    pe = pts[-1]
    kv = np.array([pe["k"], 0., prop["k_par"]])
    Bv = np.cross(kv, ev[-1])/w
    res["edge_B1_over_E"] = dict(abs=float(np.linalg.norm(Bv)), B_plus=float(abs((Bv[0]+1j*Bv[1])/math.sqrt(2))),
                                 B_minus=float(abs((Bv[0]-1j*Bv[1])/math.sqrt(2))))
    Bmin, Bmax = float(Bn.min()), float(Bn.max())
    res["spin_layer"] = dict(rule="omega = 0.857 Omega_D(B)", q_spin_range=[.857*Bmin/B0, .857*Bmax/B0],
                             inside=bool(.857*Bmin/B0 <= q <= .857*Bmax/B0))
    return res


def b5(row, r4, prop, refined):
    """P_in = P_slip + P_abs + omega U / Q_ext; pass needs <= 100 MW at a finite Q_ext, 10% stability, transmission."""
    q = row["q"]
    w = q*OM_D
    if r4 is None:
        return dict(verdict="fail: no inward fast branch beyond the outermost node" if not prop["unresolved"]
                    else "unresolved: " + "; ".join(prop["unresolved"]))
    if not r4.get("restoring"):
        return dict(verdict="fail: no restoring force with the eigenvector polarisation")
    Pr = r4["slip"]["total"]+r4["P_abs_W"]
    out = dict(P_real_W=Pr, P_in_W={str(Q): Pr+(w*r4["U_wave_J"]/Q if Q else 0.) for Q in (1e4, 1e6, 1e8, None)})
    out["Q_ext_min"] = w*r4["U_wave_J"]/(1e8-Pr) if Pr < 1e8 else None
    out["Q_ext_min_300MW"] = w*r4["U_wave_J"]/(3e8-Pr) if Pr < 3e8 else None
    out["omega_U_W"] = w*r4["U_wave_J"]
    out["attenuation_power_efolds"] = prop["attenuation_power_efolds"]
    out["attenuation_flag"] = prop["attenuation_power_efolds"] > 1
    stab = None
    if refined is not None and refined.get("restoring"):
        stab = max(abs(refined["E0"]**2/r4["E0"]**2-1),
                   abs((refined["slip"]["total"]+refined["P_abs_W"])/max(Pr, 1e-300)-1))
    out["refinement_change"] = stab
    trans = prop["continuous"] and not prop["unresolved"]
    out["transmissive"] = trans
    ok_power = out["Q_ext_min"] is not None and out["Q_ext_min"] <= 1e8
    cuts = r4["quiver_ok"] and r4["excursion_ok"]
    if not cuts:
        out["verdict"] = "fail: true quivers break the ordering"
    elif Pr > 3e8:
        out["verdict"] = "robust miss > 300 MW"
    elif not trans:
        out["verdict"] = "unresolved: no transmissive inward branch" if prop["unresolved"] else "fail: no transmissive inward branch"
    elif not ok_power:
        out["verdict"] = "fail: above 100 MW at every finite Q_ext"
    elif stab is None or stab > .1:
        out["verdict"] = "unresolved: not stable to 10% under refinement"
    else:
        out["verdict"] = "conditional pass (prescribed envelope" + (", sharp f" if row["f"] == "sharp" else "") + ")"
    return out


# ---------------------------------------------------------------- driver
def schedule(rows, H):
    """Round-robin by host and gradient sign, then ascending nominal friction, k_par in order 1, 3, .2, .05, 10, 20;
    tuples (host, f, q, k_par, B model) shared by envelopes; resonant tuples are not solved (unresolved)."""
    groups = {}
    for r in rows:
        if r["verdict"] != "survives B1-B2":
            continue
        groups.setdefault((r["host"], r["rising"]), []).append(r)
    for g in groups.values():
        g.sort(key=lambda r: r["P_slip_W"])
    cand = {gk: [(r, kp) for r in g for kp in KPARS] for gk, g in groups.items()}
    return [gk for gk in sorted(cand)], cand


def run():
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    if PauseRequest().requested():
        return 3
    t_start = time.process_time()
    rep = RunReporter(title="t346_rf_anchor", kind="generic", uses_gpu=False,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), "run"], run_key="t346_rf_anchor",
                      workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=["B0-B2"]+[f"tuple{i}" for i in range(CAP)]+["B4-B5"], weights_quality="prior")])
    ck = BACKUP/"t346_checkpoint.json"
    doc = json.loads(ck.read_text(encoding="utf-8")) if ck.exists() else dict(test="T-346", tuples={})

    def save(final=False):
        data = encode(doc)
        ck.parent.mkdir(parents=True, exist_ok=True)
        ck.write_bytes(data)
        if final:
            write_out(doc)
    H = hosts()
    rep.unit_started("Units", "B0-B2")
    doc["B0"] = b0(H)
    doc["cold_limit"] = cold_limit_check(H["open"])
    rows = [b1_row(H[hn], prof, env, q) for hn in ("open", "closed") for prof in PROFS for env in ENVS for q in QS]
    doc["B1_B2_rows"] = rows
    save()
    rep.unit_done("Units", "B0-B2")
    print(json.dumps(dict(B0=doc["B0"]["passed"], B4=doc["B0"]["section_B4_ok"], cold=doc["cold_limit"]["ok"],
                          survivors=sum(r["verdict"] == "survives B1-B2" for r in rows))), flush=True)
    order, cand = schedule(rows, H)
    profs = {p.label: p for p in PROFS}
    solved, ptr, used, log = doc["tuples"], {gk: 0 for gk in order}, 0, []
    used = len(solved)
    pending2 = []                                      # field-depression twins earned by a transmissive uniform solve

    def tkey(hn, fl, q, kp, bm):
        return f"{hn}|{fl}|{q}|{kp}|{bm}"
    active = [gk for gk in order if cand[gk]]
    gi = 0
    while used < CAP and active:
        if time.process_time()-t_start > CPU_CAP_S:
            log.append("CPU cap reached: remaining tuples unresolved")
            break
        if rep.control().pause or PauseRequest().requested():
            rep.close(state="paused", message="paused between tuples")
            return 3
        gk = active[gi % len(active)]
        if pending2 and pending2[0][0] == gk:
            _, hn, fl, q, kp = pending2.pop(0)
            bm = "depressed"
        else:
            while ptr[gk] < len(cand[gk]):
                r, kp = cand[gk][ptr[gk]]
                ptr[gk] += 1
                k = tkey(r["host"], r["f"], r["q"], kp, "uniform")
                if k in solved:
                    continue
                prof = profs[r["f"]]
                res, worst = resonant(H[r["host"]], prof, "uniform", r["q"], kp, np.linspace(.05, .995, 24))
                if res:
                    solved.setdefault("resonant", {})[k] = worst
                    continue
                hn, fl, q, bm = r["host"], r["f"], r["q"], "uniform"
                break
            else:
                active.remove(gk)
                continue
        k = tkey(hn, fl, q, kp, bm)
        prof = profs[fl]
        if bm == "depressed":
            res, worst = resonant(H[hn], prof, bm, q, kp, np.linspace(.05, .995, 24))
            if res:
                solved.setdefault("resonant", {})[k] = worst
                gi += 1
                continue
        rep.unit_started("Units", f"tuple{used}")
        t0 = time.process_time()
        p1 = propagate(H[hn], prof, q, kp, bm, 24, 64)
        p2 = propagate(H[hn], prof, q, kp, bm, 48, 128) if p1["path"] else None
        solved[k] = dict(host=hn, f=fl, q=q, k_par=kp, bmodel=bm, coarse=p1, fine=p2, cpu_s=time.process_time()-t0)
        rep.unit_done("Units", f"tuple{used}")
        used += 1
        print(json.dumps(dict(tuple=k, cont=p1["continuous"], reaches=p1["reaches_x"], unres=p1["unresolved"],
                              att=p1["attenuation_power_efolds"], cpu=round(time.process_time()-t0, 1))), flush=True)
        if bm == "uniform" and prof.kind != "sharp" and p1["continuous"] and not p1["unresolved"]:
            pending2.append((gk, hn, fl, q, kp))
        save()
        gi += 1
    doc["schedule_log"] = log
    doc["tuples_solved"] = used
    # B4-B5 per row that has a solved tuple
    rep.unit_started("Units", "B4-B5")
    out_rows = []
    for r in rows:
        r = dict(r)
        r["hot"] = []
        if r["verdict"] == "survives B1-B2":
            for kp in KPARS:
                for bm in ("uniform", "depressed"):
                    k = tkey(r["host"], r["f"], r["q"], kp, bm)
                    if k in solved.get("resonant", {}):
                        r["hot"].append(dict(k_par=kp, bmodel=bm, verdict="unresolved: cold-ion force resonant",
                                             margin=solved["resonant"][k]))
                        continue
                    t = solved.get(k)
                    if t is None or not isinstance(t, dict) or "coarse" not in t:
                        continue
                    env = next(e for e in ENVS if e.label == r["g"])
                    prof = profs[r["f"]]
                    r4 = b4(H[r["host"]], prof, env, r["q"], t["coarse"])
                    r4f = b4(H[r["host"]], prof, env, r["q"], t["fine"]) if t["fine"] and t["fine"]["path"] else None
                    r5 = b5(r, r4, t["coarse"], r4f)
                    r["hot"].append(dict(k_par=kp, bmodel=bm, B4=r4, B4_fine=r4f, B5=r5, verdict=r5["verdict"]))
            r["final"] = final_verdict(r)
        else:
            r["final"] = r["verdict"]
        out_rows.append(r)
    doc["rows"] = out_rows
    doc.pop("B1_B2_rows", None)
    rep.unit_done("Units", "B4-B5")
    doc["cpu_seconds"] = time.process_time()-t_start
    doc["summary"] = summary(out_rows)
    doc["sources"] = {HERE.relative_to(ROOT).as_posix(): digest(HERE.read_bytes())}
    save(final=True)
    rep.close(state="finished", message=json.dumps(doc["summary"]["counts"]))
    print(json.dumps(doc["summary"]["counts"]), flush=True)
    return 0


def final_verdict(r):
    if not r["hot"]:
        return "unresolved: no hot tuple solved (cap)"
    vs = [h["verdict"] for h in r["hot"]]
    if any(v.startswith("conditional pass") for v in vs):
        return next(v for v in vs if v.startswith("conditional pass"))
    if all(v.startswith("fail") or v.startswith("robust") for v in vs):
        return "fail (hot): " + "; ".join(sorted(set(vs)))
    return "unresolved: " + "; ".join(sorted(set(vs)))


def summary(rows):
    counts = {}
    for r in rows:
        key = r["final"].split(":")[0]
        counts[key] = counts.get(key, 0)+1
    best = {}
    for hn in ("open", "closed"):
        cand = [r for r in rows if r["host"] == hn and r.get("restoring")]
        cand.sort(key=lambda r: r.get("P_slip_W", math.inf))
        best[hn] = [dict(f=r["f"], g=r["g"], q=r["q"], E0=r["E0"], quiver=r.get("quiver_max"), P_slip=r.get("P_slip_W"),
                         P_apparent=r.get("P_apparent_W"), Q_needed=r.get("Q_needed_100MW"), final=r["final"])
                    for r in cand[:5]]
    return dict(counts=counts, best_cold=best)


def slim_prop(p):
    """Per-tuple summary: drop the radial path (nodes, eigenvectors), keep its extent and the verdict fields."""
    if not isinstance(p, dict):
        return p
    out = {k: v for k, v in p.items() if k not in ("path", "harmonic_cap_doubled")}
    path = p.get("path") or []
    out["path_nodes"] = len(path)
    if path:
        out["x_range"] = [min(n["x"] for n in path), max(n["x"] for n in path)]
        out["max_kappa_over_k"] = max(abs(n.get("kappa_over_k", 0.)) for n in path)
    hc = p.get("harmonic_cap_doubled") or []
    out["harmonic_cap_doubled_max_dk_over_k"] = max((h.get("dk_over_k", 0.) for h in hc), default=None)
    return out


def write_out(doc):
    """Full document (radial paths) to the D-archive; slim document (per-tuple summaries) to findings/."""
    FULL.parent.mkdir(parents=True, exist_ok=True)
    FULL.write_bytes(encode(doc))
    slim = dict(doc)
    slim["tuples"] = {k: (v if k == "resonant" else {kk: (slim_prop(vv) if kk in ("coarse", "fine") else vv)
                                                     for kk, vv in v.items()})
                      for k, v in doc["tuples"].items()}
    slim["full_paths"] = str(FULL)
    data = encode(slim)
    for p_ in (OUT, BACKUP/OUT.name):
        p_.write_bytes(data)


def reslim():
    """Rewrite the slim findings JSON from the current (full) one; the full copy goes to the mirror."""
    doc = json.loads((FULL if FULL.exists() else OUT).read_text(encoding="utf-8"))
    write_out(doc)
    return 0


# ---------------------------------------------------------------- extension (chair lifted the eight-tuple cap)
EXT_KPARS = (.2, .05)
EXT_TREND = (10., 20.)
EXT_CPU_S = 9.5*60                                  # hard cap 10 CPU minutes


def ferron(host, prof, bmodel, q, kp):
    """Ferron transit condition k_par v_par < abs(omega - Omega_s) at one sigma (v_par = sqrt(T_s / m_s)): the
    margin abs(omega - Omega_s) / (k_par v_par), minimised over D, T and the nodes; > 1 meets it. Also the screen's
    version with the 1/L_z floor (> 3 is the B3 cold-force test)."""
    w = q*OM_D
    m1 = m2 = math.inf
    for x in np.linspace(.05, .995, 24):
        B = float(Bfield(host, prof, bmodel, x)[0])
        for m in (M_D, M_T):
            d, v = abs(w-E*B/m), math.sqrt(TI/m)
            m1, m2 = min(m1, d/(kp*v)), min(m2, d/(max(kp, 1/LZ)*v))
    return dict(k_par_only=m1, with_Lz_floor=m2, met=m1 > 1.)


def models(f_label):
    return ("uniform",) if f_label == "sharp" else ("uniform", "depressed")


def hot_entries(r, H, solved, profs):
    out = []
    for kp in sorted({float(t.split("|")[3]) for t in list(solved) + list(solved.get("resonant", {}))
                      if t != "resonant" and t.startswith(f"{r['host']}|{r['f']}|{r['q']}|")}):
        for bm in models(r["f"]):
            k = f"{r['host']}|{r['f']}|{r['q']}|{kp}|{bm}"
            prof = profs[r["f"]]
            fm = ferron(H[r["host"]], prof, bm, r["q"], kp)
            if k in solved.get("resonant", {}):
                out.append(dict(k_par=kp, bmodel=bm, ferron_margin=fm, verdict="unresolved: cold-ion force resonant"))
                continue
            t = solved.get(k)
            if t is None or "coarse" not in t:
                continue
            env = next(e for e in ENVS if e.label == r["g"])
            r4 = b4(H[r["host"]], prof, env, r["q"], t["coarse"])
            r4f = b4(H[r["host"]], prof, env, r["q"], t["fine"]) if t["fine"] and t["fine"]["path"] else None
            r5 = b5(r, r4, t["coarse"], r4f)
            ent = dict(k_par=kp, bmodel=bm, ferron_margin=fm, B4=r4, B4_fine=r4f, B5=r5, verdict=r5["verdict"],
                       transmissive=bool(t["coarse"]["continuous"] and not t["coarse"]["unresolved"]),
                       axial_wavelength_m=2*math.pi/kp, wavelengths_in_L=L*kp/(2*math.pi))
            if r4 and r4.get("restoring"):
                ent["antinode_quiver"] = r4["quiver_max"]*math.sqrt(2)      # standing wave cos(k z): peak sqrt(2) x mean
            out.append(ent)
    return out


def qualifies(ent, Q):
    """B5 pass (cuts, transmission, 10% refinement stability) with real input <= 100 MW at this external Q."""
    if not ent["verdict"].startswith("conditional pass"):
        return False
    return ent["B5"]["P_in_W"][str(Q)] <= 1e8


def extend():
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    if PauseRequest().requested():
        return 3
    t_start = time.process_time()
    doc = json.loads((FULL if FULL.exists() else OUT).read_text(encoding="utf-8"))
    H = hosts()
    profs = {p.label: p for p in PROFS}
    rows = doc["rows"]
    surv = sorted([r for r in rows if r["verdict"] == "survives B1-B2"], key=lambda r: r["P_slip_W"])
    best = {hn: next(r for r in surv if r["host"] == hn) for hn in ("closed", "open")}
    tasks = []
    for hn in ("closed", "open"):
        b = best[hn]
        tasks += [(b, kp, bm) for kp in EXT_TREND for bm in models(b["f"])]
    tasks += [(r, kp, bm) for r in surv for kp in EXT_KPARS for bm in models(r["f"])]
    keys, seen = [], set()
    for r, kp, bm in tasks:
        k = f"{r['host']}|{r['f']}|{r['q']}|{kp}|{bm}"
        if k not in seen:
            seen.add(k)
            keys.append((k, r, kp, bm))
    rep = RunReporter(title="t346_rf_anchor extension", kind="generic", uses_gpu=False,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), "extend"], run_key="t346_rf_anchor_ext",
                      workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=[k for k, *_ in keys]+["B4-B5"], weights_quality="prior")])
    ck = BACKUP/"t346_ext_checkpoint.json"
    ext = json.loads(ck.read_text(encoding="utf-8")) if ck.exists() else dict(tuples={}, resonant={}, cpu_s=0.)
    solved = doc["tuples"]
    solved.setdefault("resonant", {})
    stopped = []
    t_loop = time.process_time()
    for k, r, kp, bm in keys:
        if k in ext["tuples"] or k in ext["resonant"]:
            rep.unit_done("Units", k)
            continue
        if k in solved or k in solved["resonant"]:
            rep.unit_done("Units", k)
            continue
        if ext["cpu_s"]+time.process_time()-t_loop > EXT_CPU_S:
            stopped.append(k)
            continue
        if rep.control().pause or PauseRequest().requested():
            ext["cpu_s"] += time.process_time()-t_loop
            ck.write_bytes(encode(ext))
            rep.close(state="paused", message="paused between tuples")
            return 3
        rep.unit_started("Units", k)
        prof = profs[r["f"]]
        res, worst = resonant(H[r["host"]], prof, bm, r["q"], kp, np.linspace(.05, .995, 24))
        if res:
            ext["resonant"][k] = worst
        else:
            t0 = time.process_time()
            p1 = propagate(H[r["host"]], prof, r["q"], kp, bm, 24, 64)
            p2 = propagate(H[r["host"]], prof, r["q"], kp, bm, 48, 128) if p1["path"] else None
            ext["tuples"][k] = dict(host=r["host"], f=r["f"], q=r["q"], k_par=kp, bmodel=bm, coarse=p1, fine=p2,
                                    cpu_s=time.process_time()-t0)
            print(json.dumps(dict(tuple=k, cont=p1["continuous"], unres=p1["unresolved"],
                                  att=p1["attenuation_power_efolds"], cpu=round(time.process_time()-t0, 1))), flush=True)
        ck.parent.mkdir(parents=True, exist_ok=True)
        now = time.process_time()
        ext["cpu_s"] += now-t_loop
        t_loop = now
        ck.write_bytes(encode(ext))
        rep.unit_done("Units", k)
    ext["cpu_s"] += time.process_time()-t_loop
    solved.update(ext["tuples"])
    solved["resonant"].update(ext["resonant"])
    rep.unit_started("Units", "B4-B5")
    for r in rows:
        if r["verdict"] != "survives B1-B2":
            continue
        r["hot"] = hot_entries(r, H, solved, profs)
        r["final"] = final_verdict(r)
    # extension summary
    QX = (1e4, 1e6, 1e8, None)
    counts = {hn: {str(Q): dict(uniform=0, both_models=0) for Q in QX} for hn in ("closed", "open")}
    passing = []
    for r in rows:
        for Q in QX:
            u = [e for e in r.get("hot", []) if e["bmodel"] == "uniform" and qualifies(e, Q)]
            d = [e for e in r.get("hot", []) if e["bmodel"] == "depressed" and qualifies(e, Q)]
            if u:
                counts[r["host"]][str(Q)]["uniform"] += 1
            if u and (d or r["f"] == "sharp"):
                counts[r["host"]][str(Q)]["both_models"] += 1
        if any(qualifies(e, 1e8) for e in r.get("hot", [])):
            passing.append(r)
    for r in passing:
        same = [x for x in passing if (x["host"], x["f"], x["g"]) == (r["host"], r["f"], r["g"])]
        tags = ["prescribed envelope"]
        if r["f"] == "sharp":
            tags.append("sharp f")
        if len({x["q"] for x in same}) == 1:
            tags.append("one detuning")
        kps = sorted({e["k_par"] for e in r["hot"] if qualifies(e, 1e8)})
        r["conditional_on"] = tags
        r["passing_k_par"] = kps
    trend = {}
    for hn, b in best.items():
        rb = b
        trend[hn] = dict(row=dict(f=rb["f"], g=rb["g"], q=rb["q"]), by_k_par=[
            dict(k_par=e["k_par"], bmodel=e["bmodel"], verdict=e["verdict"], ferron_margin=e.get("ferron_margin"),
                 overlap_ratio=(e.get("B4") or {}).get("overlap_ratio"), E0=(e.get("B4") or {}).get("E0"),
                 P_slip=((e.get("B4") or {}).get("slip") or {}).get("total"),
                 P_abs_by_species=(e.get("B4") or {}).get("P_abs_by_species_W"),
                 omega_U=(e.get("B5") or {}).get("omega_U_W"), Q_min_100=(e.get("B5") or {}).get("Q_ext_min"),
                 Q_min_300=(e.get("B5") or {}).get("Q_ext_min_300MW"),
                 attenuation=(e.get("B5") or {}).get("attenuation_power_efolds"), transmissive=e.get("transmissive"),
                 refinement_change=(e.get("B5") or {}).get("refinement_change"))
            for e in sorted(rb.get("hot", []), key=lambda e: (e["k_par"], e["bmodel"]))])
    doc["extension"] = dict(k_par=list(EXT_KPARS), trend_k_par=list(EXT_TREND), tuples_solved=len(ext["tuples"]),
                            resonant=len(ext["resonant"]), stopped_at_cap=stopped, cpu_s=ext["cpu_s"],
                            counts_le_100MW=counts, n_passing_rows=len(passing), trend=trend,
                            passing=[dict(host=r["host"], f=r["f"], g=r["g"], q=r["q"], k_par=r["passing_k_par"],
                                          conditional_on=r["conditional_on"]) for r in passing])
    doc["summary"] = summary(rows)
    doc["cpu_seconds_total"] = doc.get("cpu_seconds", 0.)+ext["cpu_s"]
    doc["sources"] = {HERE.relative_to(ROOT).as_posix(): digest(HERE.read_bytes())}
    write_out(doc)
    rep.unit_done("Units", "B4-B5")
    rep.close(state="finished", message=f"{len(passing)} rows pass at Q_ext <= 1e8")
    print(json.dumps(dict(solved=len(ext["tuples"]), resonant=len(ext["resonant"]), stopped=len(stopped),
                          passing=len(passing), cpu=round(ext["cpu_s"], 1))), flush=True)
    return 0


# ---------------------------------------------------------------- T-349 stage 0: the electron ponderomotive term
ALL = ("D", "T", "e")
# desk hand numbers (notes/t349_rf_anchor_stage2.md section 1a), all UNCHECKED
HAND_CORE = {.75: (.025, .56, -.39), 1.1: (.007, .47, -.52), 1.6: (.083, .41, -.42)}   # w+, C_ions, C_all
HAND_REF = (dict(host="closed", f="1-x^4", g="x^32", q=.75, bmodel="depressed", k_par=.2, edge_wplus=.00113,
                 O_ion=1.81, bound=-1.41, kind="upper bound"),
            dict(host="open", f="1-x^4", g="x^32", q=1.1, bmodel="uniform", edge_wplus=.00780, bound=-1.81,
                 kind="approximate upper bound"),
            dict(host="closed", f="1-x^4", g="x^32", q=1.6, bmodel="uniform", edge_wplus=.0928, bound=-1.29,
                 kind="approximate upper bound"))


def o_unit(q, B=B0):
    """The desk's overlap unit e / (4 B omega) per E0^2 (intensities normalised to one)."""
    return E/(4*B*q*OM_D)


def coef_circ(q, wplus, species, B=B0, me=M_E, ez2=0.):
    """sum_j (n_j/n) q_j^2/(4 m_j) [w+/(w(w - Om_j)) + (1 - w+ - ez2)/(w(w + Om_j)) + ez2/w^2], signed Om_j."""
    w = q*OM_D
    tot = 0.
    for name, qs, m, fr in species_list(None):
        if name not in species:
            continue
        m = me if name == "e" else m
        Om = qs*B/m
        tot += fr*qs*qs/(4*m)*(wplus/(w*(w-Om))+(1-wplus-ez2)/(w*(w+Om))+ez2/w**2)
    return tot


def cold_core(q, n, B=B0):
    """Section 1a hand chain (A+-, F, L_c, R_c, w+, C_ions, C_all) and the exact cold Stix values with electron
    inertia; the perpendicular fast-wave weight is w+ = R^2/(R^2 + L^2), L the ion-resonant (E+) element."""
    t = M_D/M_T
    w = q*OM_D
    Ap = q*(1/(q-1)+1/(q-t))/2
    Am = -q*(1/(q+1)+1/(q+t))/2
    F = n*E/(EPS0*B*w)
    Lc, Rc = 1-F*Ap, 1-F*Am
    wp = Rc**2/(Rc**2+Lc**2)
    C_all = wp*Ap+(1-wp)*Am
    R = L = 1.
    for name, qs, m, fr in species_list(None):
        Om = qs*B/m
        wp2 = fr*n*qs*qs/(EPS0*m)
        R -= wp2/(w*(w+Om))
        L -= wp2/(w*(w-Om))
    wx = R**2/(R**2+L**2)
    u = o_unit(q, B)
    return dict(q=q, n=n, A_plus=Ap, A_minus=Am, F=F, wplus_hand_chain=wp, C_all_hand_chain=C_all,
                C_ions_hand_chain=C_all-(2*wp-1), wplus_exact=wx,
                C_all_exact=coef_circ(q, wx, ALL, B)/u, C_ions_exact=coef_circ(q, wx, ("D", "T"), B)/u)


def edge_checks(prop):
    """Edge circular weight, eigenvector norm and spline positivity of the three intensities."""
    pts = prop["path"]
    xs = np.array([p["x"] for p in pts])
    ev = np.array([[complex(*c) for c in p["e"]] for p in pts])
    Ip = np.abs(ev[:, 0]+1j*ev[:, 1])**2/2
    Im_ = np.abs(ev[:, 0]-1j*ev[:, 1])**2/2
    Iz = np.abs(ev[:, 2])**2
    xf = np.linspace(xs[0], xs[-1], 4001)
    mins = {k: float(CubicSpline(xs, v, bc_type="natural")(xf).min()) for k, v in (("p", Ip), ("m", Im_), ("z", Iz))}
    return dict(edge_x=float(xs[-1]), edge_wplus=float(Ip[-1]/(Ip[-1]+Im_[-1])), edge_ez2=float(Iz[-1]),
                norm_max_dev=float(np.max(np.abs(Ip+Im_+Iz-1))), spline_min=mins)


def electrons():
    """Rescore every saved hot tuple with the all-species (D, T, e) ponderomotive overlap, ion-only alongside."""
    from opentrap.runctl import PauseRequest, lower_priority
    lower_priority()
    if PauseRequest().requested():
        return 3
    t0 = time.process_time()
    doc = json.loads(FULL.read_text(encoding="utf-8"))
    H = hosts()
    profs = {p.label: p for p in PROFS}
    envs = {e.label: e for e in ENVS}
    tuples = doc["tuples"]
    sm = profs["1-x^4"]
    gates = dict(K_bad_closed=H["closed"]["D"]*sm.edge(lambda x: x*x), K_bad_open=H["open"]["D"]*sm.edge(lambda x: x*x),
                 gamma1=doc["B0"]["gamma1_ruler"])
    gates["rulers_ok"] = bool(abs(gates["K_bad_closed"]/2.727e5-1) < .01 and abs(gates["K_bad_open"]/6.939e5-1) < .01
                              and abs(gates["gamma1"]/69321-1) < .01)
    lin = []
    for q in QS:
        a, b = coef_circ(q, .5, ALL), Cq(q, electrons=True)
        i = coef_circ(q, .5, ("D", "T"))
        tiny = coef_circ(q, .5, ALL, me=M_E*1e-6)
        lin.append(dict(q=q, all_vs_B1_linear_check=abs(a/b-1), all_vs_ions=abs(a/i-1), all_vs_ions_me_to_0=abs(tiny/i-1)))
    gates["linear"] = lin
    gates["linear_ok"] = bool(max(r["all_vs_B1_linear_check"] for r in lin) < 1e-10
                              and max(r["all_vs_ions_me_to_0"] for r in lin) < 1e-8)
    core = []
    for q, (wh, ci, ca) in HAND_CORE.items():
        for hn in ("open", "closed"):
            c = cold_core(q, H[hn]["n"])
            c.update(host=hn, hand=dict(wplus=wh, C_ions=ci, C_all=ca))
            c["within_5pct"] = bool(all(abs(c[k]/v-1) < .05 for k, v in (("wplus_hand_chain", wh), ("C_ions_hand_chain", ci),
                                                                           ("C_all_hand_chain", ca))))
            core.append(c)
    gates["core"] = core
    n_res = n_rows = 0
    for r in doc["rows"]:
        if not r.get("hot"):
            continue
        n_rows += 1
        prof, env = profs[r["f"]], envs[r["g"]]
        for e in r["hot"]:
            k = f"{r['host']}|{r['f']}|{r['q']}|{e['k_par']}|{e['bmodel']}"
            t = tuples.get(k)
            if not t or "coarse" not in t or not t["coarse"]["path"]:
                e["all_species"] = dict(verdict="unresolved: cold-ion force resonant" if k in tuples.get("resonant", {})
                                        else "no saved vector")
                n_res += 1
                continue
            H_ = H[r["host"]]
            r4a = b4(H_, prof, env, r["q"], t["coarse"], ALL)
            r4af = b4(H_, prof, env, r["q"], t["fine"], ALL) if t.get("fine") and t["fine"]["path"] else None
            r4i = b4(H_, prof, env, r["q"], t["coarse"])
            if r4a is None or r4i is None:
                e["all_species"] = dict(verdict="no saved vector")
                n_res += 1
                continue
            u = o_unit(r["q"])
            out = dict(overlap_ion=r4i["revised_overlap"], overlap_all=r4a["revised_overlap"],
                       overlap_ion_units=r4i["revised_overlap"]/u, overlap_all_units=r4a["revised_overlap"]/u,
                       overlap_all_fine_units=r4af["revised_overlap"]/u if r4af else None,
                       restoring=bool(r4a["revised_overlap"] > 0), **edge_checks(t["coarse"]))
            if r4a.get("restoring"):
                r5a = b5(r, r4a, t["coarse"], r4af)
                out.update(B4=r4a, B5=r5a, verdict=r5a["verdict"])
            else:
                out["verdict"] = "fail: no restoring force with electrons"
            e["all_species"] = out
    for r in doc["rows"]:                       # row verdict with the electron force (T-346 "final" stays ion-only B4)
        if r.get("hot"):
            r["final_all_species"] = final_verdict(dict(hot=[dict(verdict=e["all_species"]["verdict"]) for e in r["hot"]]))
    # reference cases
    refs = []
    for h in HAND_REF:
        r = next(x for x in doc["rows"] if (x["host"], x["f"], x["g"], x["q"]) == (h["host"], h["f"], h["g"], h["q"]))
        for e in r["hot"]:
            if e["bmodel"] != h["bmodel"] or "overlap_all_units" not in e.get("all_species", {}):
                continue
            a = e["all_species"]
            refs.append(dict(hand=h, k_par=e["k_par"], O_ion_units=a["overlap_ion_units"], O_all_units=a["overlap_all_units"],
                             O_all_fine_units=a["overlap_all_fine_units"], edge_wplus=a["edge_wplus"], norm=a["norm_max_dev"],
                             spline_min=a["spline_min"], within_bound=bool(a["overlap_all_units"] <= h["bound"]+.02),
                             signs_agree_fine=bool(a["overlap_all_fine_units"] is None
                                                   or (a["overlap_all_fine_units"] > 0) == (a["overlap_all_units"] > 0))))
    # counts
    def passes(x):
        return x.get("verdict", "").startswith("conditional pass")
    prev = [r for r in doc["rows"] if any(passes(e) for e in r.get("hot", []))]
    keep_sign = [r for r in prev if any(passes(e) and e["all_species"].get("restoring") for e in r["hot"])]
    keep_pass = [r for r in prev if any(passes(e.get("all_species", {})) for e in r["hot"])]
    falling = [r for r in doc["rows"] if r.get("hot") and not r["rising"]]
    fall_gain = [r for r in falling if any(e.get("all_species", {}).get("restoring") for e in r["hot"])]
    any_rest = [r for r in doc["rows"] if any(e.get("all_species", {}).get("restoring") for e in r.get("hot", []))]
    surv = []
    for r in doc["rows"]:
        for e in r.get("hot", []):
            a = e.get("all_species", {})
            if a.get("restoring"):
                b4a, b5a = a["B4"], a["B5"]
                surv.append(dict(host=r["host"], f=r["f"], g=r["g"], q=r["q"], k_par=e["k_par"], bmodel=e["bmodel"],
                                 O_all_units=a["overlap_all_units"], O_ion_units=a["overlap_ion_units"],
                                 E0=b4a["E0"], quiver=b4a["quiver_max"], quiver_ok=b4a["quiver_ok"],
                                 excursion_ok=b4a["excursion_ok"], slip=b4a["slip"]["total"], P_abs=b4a["P_abs_W"],
                                 omega_U=b5a.get("omega_U_W"), Q_ext_min_100=b5a.get("Q_ext_min"),
                                 Q_ext_min_300=b5a.get("Q_ext_min_300MW"), P_in_1e6=(b5a.get("P_in_W") or {}).get("1000000.0"),
                                 verdict=b5a["verdict"]))
    entries = [e for r in doc["rows"] for e in r.get("hot", []) if "overlap_all" in e.get("all_species", {})]
    res = dict(gates=gates, references=refs, rows_with_hot=n_rows, entries_rescored=len(entries), entries_unresolved=n_res,
               previous_conditional_passes=len(prev), keep_restoring_sign=len(keep_sign), keep_B5_pass=len(keep_pass),
               falling_rows_with_hot=len(falling), falling_rows_gaining_sign=len(fall_gain),
               rows_restoring_all_species=len(any_rest), entries_restoring_all_species=len(surv),
               rows_B5_pass_all_species=sum(r.get("final_all_species", "").startswith("conditional pass") for r in doc["rows"]),
               survivors=surv, cpu_s=time.process_time()-t0)
    res["ion_ratio_check_max"] = max(abs(e["all_species"]["overlap_ion"]/e["B4"]["revised_overlap"]-1)
                                     for e in entries if e.get("B4") and e["B4"].get("revised_overlap"))
    doc["T349_stage0"] = res
    doc["sources"] = {HERE.relative_to(ROOT).as_posix(): digest(HERE.read_bytes())}
    write_out(doc)
    print(json.dumps({k: v for k, v in res.items() if k not in ("survivors", "gates", "references")}), flush=True)
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("run", "extend", "slim", "electrons"))
    a = ap.parse_args()
    return dict(run=run, extend=extend, slim=reslim, electrons=electrons)[a.mode]()


if __name__ == "__main__":
    raise SystemExit(main())
