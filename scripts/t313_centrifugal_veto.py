"""T-313: cheap veto for a centrifugal D-T annulus (notes/t310_options.md section 3.1; outputs feed section 6.2).

Annulus r_i = 2.50 m, r_o = sqrt(2.50^2 + 1.644^2) m, 3 T x 300 m, 25 T neck (R = 25/3), n0 = 5e19 fuel ions,
T_i = 30 keV, equal D and T. Inner-edge K_D = m_D Omega^2 r_i^2 / 2; K_s scales with mass and r^2; 8 and 16
equal-area shells at their mean r^2 (exact for the source-weighted mean of K).

Potential: quasineutral rotating Maxwellians upstream, V(b) = e(Phi_c - Phi_b) > 0 for a drop, g = 1 - 1/b;
x_s(b) = [g K_s - Z_s V]/T_i, x_e = V/T_e. With ash, n_He = 0.05 n0 at the centre and n_e0 = 1.1 n0.
Lifetimes: the sealed T-271 finite-volume operator (scripts/t271_mirror.py lines 42-104, imported, D/T Maxwellian
background, no electron drag), coincident mask u^2 >= x + R k, lifetime = 1/(smallest eigenvalue) in tau0,
two meshes and first-order extrapolation (T-278 convention), tabulated in x and splined in ln tau - x. Helium uses
the same operator with the test mass replaced (background unchanged). tau0: D 0.0815 s, scaled by sqrt(m)/Z^2.
Torque, favourable case: power = Omega x net outward angular-momentum flux; a corotating particle leaving on its
own field line at b carries m Omega r^2 / b, so costs 2K/b (qpsi cancels on the same line). Neutrons leave at
birth (b = 1), thermal He at b_a, fast alphas and fuel at the neck. Zero viscosity, CX and leakage.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.sparse.linalg import eigsh

import t271_mirror as M
from c17_batches import ROOT, MIRROR, encode, digest

E_CH, AMU, MU0 = 1.602176634e-19, 1.66053906660e-27, 1.25663706212e-6
MD, MT, MHE, MN = M.MASS["D"], M.MASS["T"], 4.001506, 1.008665
RI, A_C, B0, BN, LEN, N0 = 2.50, 1.644, 3.0, 25.0, 300.0, 5e19
RO = math.sqrt(RI**2+A_C**2)
R_NECK = BN/B0
TI = 30.
I_PAIR = 170.45                                # A, pair-rate equivalent at 3 GW (common ruler)
VOL = math.pi*A_C**2*LEN
EN = N0*VOL*E_CH                               # C, all fuel ions
TAU0 = {"D": .0815, "T": .0815*math.sqrt(MT/MD), "He": .0815*math.sqrt(MHE/MD)/4}
ASH_SRC = .00835                               # thermal ash per fuel ion per second at P_H = 1
KD_LIST, TE_LIST = (220., 260., 290., 320., 360.), (21.6, 24., 30.)
BA_LIST = (1.25, 1.5, 1.75, 2., 2.5, 3., R_NECK)
PH_LIST = (.6, .75, 1.)
LEVER = (1., 2., 4.)
OUT = ROOT/"findings/t313_centrifugal_veto.json"
CACHE = ROOT/"logs/t313/tables.json"


# ---------------------------------------------------------------- potentials and barriers

def shells(n):
    e2 = RI**2+np.arange(n+1)*(RO**2-RI**2)/n
    return .5*(e2[:-1]+e2[1:])                 # mean r^2 of each equal-area shell


def potential(g, kd, te, ash=0.):
    """V (keV) at g = 1 - 1/b for inner-edge-scaled K_D = kd at this radius."""
    kt, kh = kd*MT/MD, kd*MHE/MD
    if ash == 0.:
        return -math.log(.5*(math.exp(-g*kd/TI)+math.exp(-g*kt/TI)))/(1/te+1/TI)
    ne0 = 1+2*ash
    f = lambda v: (ne0*math.exp(-v/te)-.5*math.exp(v/TI)*(math.exp(-g*kd/TI)+math.exp(-g*kt/TI))
                   - 2*ash*math.exp((2*v-g*kh)/TI))
    return brentq(f, -50., 2000., xtol=1e-12)


def barriers(b, kd, te, ash=0.):
    g = 1-1/b
    v = potential(g, kd, te, ash)
    return dict(V=v, D=(g*kd-v)/TI, T=(g*kd*MT/MD-v)/TI, He=(g*kd*MHE/MD-2*v)/TI, e=v/te)


def profile(kd, te, ash, nb=241):
    bb = np.linspace(1., R_NECK, nb)
    rows = [barriers(b, kd, te, ash) for b in bb]
    return bb, {k: np.array([r[k] for r in rows]) for k in rows[0]}


def monotone(kd, te, ash):
    """Where x_s(b) (ions) or V(b) decreases on 1 <= b <= R, and whether the neck is the envelope maximum."""
    bb, p = profile(kd, te, ash)
    out = {}
    for s in ("D", "T", "He", "V"):
        d = np.diff(p[s])
        bad = bb[1:][d < -1e-12]
        out[s] = dict(monotone=bool(bad.size == 0), first_fail_b=float(bad[0]) if bad.size else None,
                      neck_is_max=bool(p[s][-1] >= p[s].max()-1e-12))
    return out


# ---------------------------------------------------------------- lifetimes from the T-271 operator

def tau_fv(species, r, x, mesh):
    """Lifetime in tau0 = 1/lambda_min of the T-271 decay operator, coincident mask (r, x)."""
    if species == "He":
        keep = M.diffusion

        def he(u, _s):                         # T-271 diffusion with the helium test mass, D/T background
            par, perp = np.zeros_like(u, dtype=float), np.zeros_like(u, dtype=float)
            for mass in (MD, MT):
                q2 = mass/MHE
                c = M.gammainc(1.5, q2*u**2)/(q2*u**3)
                par += c/2
                perp += (M.erf(np.sqrt(q2)*u)/u-c/2)/2
            return par, perp
        M.diffusion = he
        try:
            K, _, lost = M.operator(("D", r, x), mesh)
        finally:
            M.diffusion = keep
    else:
        K, _, lost = M.operator((species, r, x), mesh)
    lam = eigsh(K, k=1, sigma=0., which="LM", return_eigenvectors=False)[0]
    return 1/float(lam), lost


def tau_ext(species, r, x):
    t0, l0 = tau_fv(species, r, x, M.MESH[0])
    t1, l1 = tau_fv(species, r, x, M.MESH[1])
    return 2*t1-t0, dict(coarse=t0, fine=t1, lost=l1, cone=M.initial_loss(r, x))


class Table:
    """ln tau - x on a 0.5 grid in x, cubic spline; one per (species, R)."""

    def __init__(self, species, r, xs, check):
        self.species, self.r = species, r
        self.x = np.arange(math.floor(min(xs)*2)/2-.5, math.ceil(max(xs)*2)/2+.51, .5)
        self.rows = []
        for x in self.x:
            check()
            t, info = tau_ext(species, r, float(x))
            self.rows.append(dict(x=float(x), tau=t, **info))
        self.y = np.array([math.log(q["tau"])-q["x"] for q in self.rows])
        self.spline = CubicSpline(self.x, self.y)
        xm = float(self.x[len(self.x)//2]+.25)    # interpolation check at a node midpoint (coarse mesh)
        tc = tau_fv(species, r, xm, M.MESH[0])[0]
        sc = CubicSpline(self.x, [math.log(q["coarse"])-q["x"] for q in self.rows])
        self.interp_rel = float(abs(math.exp(float(sc(xm))+xm)/tc-1))

    def __call__(self, x):
        if not self.x[0] <= x <= self.x[-1]:
            raise ValueError(f"x {x} outside table {self.species} R {self.r}")
        return math.exp(float(self.spline(x))+x)


def ruler_flags(species, r, x):
    """Outside what T-278 checked: x in [3, 6], R_T in [3, 20], coincident only at R = 5, D/T only."""
    f = []
    if species == "He":
        f.append("helium mass (no T-27x check)")
    if not 3 <= x <= 6:
        f.append("x outside 3-6")
    if abs(r-5) > 1e-9:
        f.append("coincident R != 5")
    return f


# ---------------------------------------------------------------- hurdles

def omega(kd):
    return math.sqrt(2*kd*1e3*E_CH/(MD*AMU))/RI


def case(kd, te, ash, ns, tabs):
    """Fuel lifetimes and currents, helium lifetimes and inventory per b_a, torque at every (P_H, b_a)."""
    r2 = shells(ns)
    kds = kd*r2/RI**2
    fuel = {}
    for s, m in (("D", MD), ("T", MT)):
        xs = [barriers(R_NECK, k, te, ash)[s] for k in kds]
        tau = np.array([tabs[(s, R_NECK)](x)*TAU0[s] for x in xs])
        I = float(np.sum(.5*EN/ns/tau))
        fuel[s] = dict(x_neck=[min(xs), max(xs)], tau_eff_s=.5*EN/I, I_A=I,
                       torque_MW=float(np.sum(.5*EN/ns/tau*2*kds*m/MD/R_NECK))*1e-3,
                       flags=sorted({f for x in xs for f in ruler_flags(s, R_NECK, x)}))
    he = {}
    for ba in BA_LIST:
        lo, hi = [], []
        for k in kds:
            bb = np.linspace(1., ba, 81)
            xb = np.array([barriers(b, k, te, ash)["He"] for b in bb])
            lo.append(tabs[("He", ba)](xb[-1])*TAU0["He"])
            hi.append(tabs[("He", ba)](float(xb.max()))*TAU0["He"])
        tlo, thi = float(np.mean(lo)), float(np.mean(hi))
        he[f"{ba:g}"] = dict(tau_s=tlo, tau_upper_s=thi, envelope_at_b_a=bool(abs(thi/tlo-1) < 1e-9),
                             inventory_n0={f"{p:g}": ASH_SRC*p*tlo for p in PH_LIST},
                             inventory_upper_n0={f"{p:g}": ASH_SRC*p*thi for p in PH_LIST})
    mk = float(np.mean(kds))
    p_n = I_PAIR*2*MN/MD*mk*1e-3
    p_he = I_PAIR*2*MHE/MD*mk*1e-3
    p_fuel = fuel["D"]["torque_MW"]+fuel["T"]["torque_MW"]
    rows = []
    for p in PH_LIST:
        for ba in BA_LIST:
            h = he[f"{ba:g}"]
            tq = p_n+p_he*(p/ba+(1-p)/R_NECK)
            rows.append(dict(P_H=p, b_a=ba, neutron_MW=p_n, he_thermal_MW=p_he*p/ba, he_fast_MW=p_he*(1-p)/R_NECK,
                             fuel_MW=p_fuel, total_MW={f"x{l:g}": tq+l*p_fuel for l in LEVER},
                             ash_ok=bool(h["inventory_n0"][f"{p:g}"] <= .05),
                             ash_ok_upper=bool(h["inventory_upper_n0"][f"{p:g}"] <= .05)))
    return dict(K_D=kd, T_e=te, ash=ash, shells=ns, Omega=omega(kd), fuel=fuel, helium=he, torque=rows,
                neutron_MW=p_n, he_all_birth_MW=p_he, he_all_neck_MW=p_he/R_NECK)


def field(kd):
    """Hurdle 3 at inner K_D: Omega, edge E, bias, Omega/Omega_cD, mass load, outside field, alpha gyroradius."""
    w = omega(kd)
    rho = .5*N0*(MD+MT)*AMU
    load = rho*w**2*(RO**2-RI**2)/2
    v_a = math.sqrt(2*3.52e6*E_CH/(MHE*AMU))
    rg = MHE*AMU*v_a/(2*E_CH*B0)
    wid = RO-RI
    return dict(Omega=w, v_inner=w*RI, E_inner_MV_m=w*RI*B0/1e6, E_outer_MV_m=w*RO*B0/1e6,
                bias_MV=B0*w*(RO**2-RI**2)/2/1e6, Omega_over_OmegacD=w*MD*AMU/(E_CH*B0), rho_m=rho,
                mass_load_MPa=load/1e6, B_outside_T=math.sqrt(B0**2+2*MU0*load), alpha_gyroradius_m=rg,
                gyro_over_width=rg/wid, width_m=wid, D_he_min_m2s={f"{p:g}": wid**2/12/(.05/(ASH_SRC*p))
                                                                  for p in PH_LIST})


def lab_check(kd):
    """Rotating-frame bookkeeping against a lab energy balance: per particle E_lab - E' = Omega P_phi
    (mechanical; the q psi term cancels on the exit field line); gyrophase-averaged over 64 phases."""
    w = omega(kd)
    out = {}
    for name, m, b in (("neutron", MN, 1.), ("He_b1.5", MHE, 1.5), ("He_neck", MHE, R_NECK), ("D_neck", MD, R_NECK)):
        r = math.sqrt((RI**2+RO**2)/2/b)
        mass = m*AMU
        vrel = 2e6 if name != "neutron" else math.sqrt(2*14.07e6*E_CH/mass)
        ph = 2*math.pi*(np.arange(64)+.5)/64
        vphi = vrel*np.cos(ph)                  # relative velocity component along phi
        e_lab = .5*mass*(vrel**2+2*vphi*w*r+(w*r)**2)
        e_rot = .5*mass*vrel**2-.5*mass*(w*r)**2
        lhs = float(np.mean(e_lab-e_rot))/E_CH/1e3
        out[name] = dict(lab_minus_rotating_keV=lhs, torque_keV=mass*w**2*r**2/E_CH/1e3,
                         agree=bool(abs(lhs/(mass*w**2*r**2/E_CH/1e3)-1) < 1e-9))
    return out


def hand(kd=320., te=24.):
    """The memo's hand values (section 3.1) recomputed with this module's functions."""
    x = barriers(R_NECK, kd, te)
    mk = kd*(RI**2+RO**2)/2/RI**2
    f = field(kd)
    he = I_PAIR*2*MHE/MD*mk*1e-3
    fuel78 = 2*.5*EN/78*(MD+MT)/2/MD*2*mk/R_NECK*1e-3
    n = I_PAIR*2*MN/MD*mk*1e-3
    he141 = he*(.75/1.5+.25/R_NECK)
    return {"g K_D": ((1-1/R_NECK)*kd, 282.), "V": (x["V"], 134.), "x_D": (x["D"], 4.9), "x_T": (x["T"], 9.6),
            "x_He": (x["He"], 9.7), "x_e": (x["e"], 5.6), "neutrons MW": (n, 66.), "He all birth MW": (he, 265.),
            "He all neck MW": (he/R_NECK, 32.), "He P_H .75 b_a 1.5 MW": (he141, 141.), "fuel 78 s MW": (fuel78, 31.),
            "total MW": (n+he141+fuel78, 238.), "bias MV": (f["bias_MV"], 9.0), "E_i MV/m": (f["E_inner_MV_m"], 16.6),
            "mass load MPa": (f["mass_load_MPa"], 1.38), "outside field T": (f["B_outside_T"], 3.53),
            "x_He at b_a 1.5": (barriers(1.5, kd, te)["He"], 3.3)}


# ---------------------------------------------------------------- driver

def main():
    from opentrap.runctl import PauseRequest, lower_priority
    lower_priority()
    pause = PauseRequest()

    def check():
        if pause.requested():
            raise InterruptedError
    hv = {k: dict(computed=a, memo=b, rel=a/b-1, flag=bool(abs(a/b-1) > .03)) for k, (a, b) in hand().items()}
    # regression of the eigen lifetime against T-278's coincident cell (R_T = R_p = 5, x = 113/30)
    reg = {s: tau_ext(s, 5., 113/30)[0] for s in ("D", "T")}
    reg = dict(D=reg["D"], T=reg["T"], t278=dict(D=321.4, T=286.2), rel=dict(D=reg["D"]/321.4-1, T=reg["T"]/286.2-1))
    # barrier ranges needed, then the tables
    need = {}
    for kd in KD_LIST:
        for te in TE_LIST:
            for ash in (0., .05):
                for k in kd*shells(16)/RI**2:
                    for s in ("D", "T"):
                        need.setdefault((s, R_NECK), []).append(barriers(R_NECK, k, te, ash)[s])
                    for ba in BA_LIST:
                        xb = [barriers(b, k, te, ash)["He"] for b in np.linspace(1., ba, 81)]
                        need.setdefault(("He", ba), []).extend([xb[-1], max(xb)])
    try:
        tabs = {key: Table(key[0], key[1], xs, check) for key, xs in need.items()}
    except InterruptedError:
        return 75
    cases = [case(kd, te, ash, ns, tabs) for kd in KD_LIST for te in TE_LIST for ash in (0., .05) for ns in (8, 16)]
    mono = {f"{kd:g}_{te:g}_{ash:g}": monotone(kd, te, ash) for kd in KD_LIST for te in TE_LIST for ash in (0., .05)}
    # scoring: favourable torque (lever x1) at accessible b_a; primary = 16 shells with 5% ash
    acc, mins = {}, {}
    for c in cases:
        if c["shells"] != 16:
            continue
        for row in c["torque"]:
            key = f"{c['K_D']:g}_{c['T_e']:g}_{c['ash']:g}_{row['P_H']:g}"
            acc.setdefault(key, [])
            if not row["ash_ok"]:
                continue
            acc[key].append(row["b_a"])
            for mk in (f"ash{c['ash']:g}", f"ash{c['ash']:g}_PH{row['P_H']:g}"):
                if mk not in mins or row["total_MW"]["x1"] < mins[mk]["total_MW"]:
                    mins[mk] = dict(K_D=c["K_D"], T_e=c["T_e"], b_a=row["b_a"], P_H=row["P_H"],
                                    total_MW=row["total_MW"]["x1"], lever2_MW=row["total_MW"]["x2"],
                                    lever4_MW=row["total_MW"]["x4"], fuel_tau_D_s=c["fuel"]["D"]["tau_eff_s"],
                                    fuel_tau_T_s=c["fuel"]["T"]["tau_eff_s"], parts=row)
    best = mins.get("ash0.05")
    verdict = ("no accessible b_a" if best is None else "park (above 300 MW at every accessible b_a)"
               if best["total_MW"] > 300 else "260-300: name what replaces the 40 MW reserve"
               if best["total_MW"] >= 260 else "below 260: owes extraction point, charge/power balances, bias source")
    doc = dict(test="T-313", status="PRELIMINARY", hand_values=hv, regression_t278=reg,
               tables={f"{k[0]}_R{k[1]:g}": dict(rows=t.rows, interp_rel=t.interp_rel,
                                                 flags=sorted({f for q in t.rows for f in ruler_flags(k[0], k[1], q["x"])}))
                       for k, t in tabs.items()},
               field={f"{kd:g}": field(kd) for kd in KD_LIST}, lab_check=lab_check(320.), monotonicity=mono,
               cases=cases, accessible_b_a=acc, minimum=best, minima=mins, verdict=verdict,
               constants=dict(r_i=RI, r_o=RO, R=R_NECK, T_i=TI, I_pair=I_PAIR, eN_C=EN, tau0=TAU0))
    data = encode(json.loads(json.dumps(doc, default=float)))
    for p in (OUT, MIRROR/"t313"/OUT.name):
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(data)
    print("sha", digest(data)[:16], "verdict", verdict)
    print(json.dumps(dict(hand=hv, regression=reg, minima=mins), indent=1, default=float))
    return 0


if __name__ == "__main__":
    sys.exit(main())
