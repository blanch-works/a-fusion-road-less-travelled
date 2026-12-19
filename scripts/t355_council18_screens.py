"""T-355. First screens for the nine Council 18 clusters below the kill-round cut.

Spec: notes/council18_kill_round.md section 2 verdict rows 03, 05, 09, 13, 19, 20, 24, 25, 26 (lines 44-71) and the
section 3 rows S 09, S 25, R 05, J 20, K 19, D 03, M 24, Z 26 (lines 99-109); chair's brief. Every number in the note
is UNCHECKED; each block reports
  (a) whether the desk's deciding numbers reproduce within 3% (else the computed value),
  (b) the first inequality of the row's mark,
  (c) a verdict: DEAD / FAILS MARK / OPEN (on what missing input) / PASSES FIRST SCREEN.
No conditional second stages are built.

Blocks (switchable with --blocks; each checkpoints to logs/t355/<block>.json; PAUSE is honoured between blocks, exit 3):
  b09 modulated neutron probe   tensor limit of the T-327 angular law, alignment for 1.5 modulation, lab kinematics, yield
  b25 spin-preserving return    Breit-Rabi transfer (D, T) from one polarised electron, neutraliser return matrix,
                                T-333 six-substate balance with the reset replaced by nu (R - I) N
  b13 channelled ash            pitch-budget ceiling with perpendicular removal only (T-291 mask law), D2 ion heating
  b05 orbit-charged rotor       exact transverse alpha turning points in the rigid-rotor potential (H and P_phi), both
                                walls, signed 2e dPhi against the 126-187 MW torque, 3 GW volume restored, heat ledger
  b20 cold FRC jacket           edge-density multiplier, pressure ratio, source and power against the multiplier
  b19 bumpy torus               relativistic ring synchrotron per volume, allowed ring volume, ring volume for the well
  b03 dipole thermal store      OpenStar rows scaled to 3 GW, 2 h stores, shield, winding temperature, tile temperature
  b24 muon return               X = 1/(omega_eff + lambda0/lambda_c), delay loss, both marks, R cap
  b26 degenerate p-11B          cold-sea energy per fuel ion, density, Lindhard low-speed stopping and the ion share

Run (Rule W launcher, CPU slot):
  .venv/Scripts/pythonw.exe scripts/launch.py --slot cpu --name "t355 screens" --expect-seconds N
      --log logs/t355/run.log -- -X utf8 scripts/t355_council18_screens.py [--blocks b09,...] [--force]
"""
import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import erf

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
ROOT = HERE.parent.parent
sys.path.insert(0, str(ROOT/"src"))
CACHE = ROOT/"logs/t355"

QE = 1.602176634e-19
ME = 9.1093837015e-31
AMU = 1.66053906660e-27
CL = 2.99792458e8
EPS0 = 8.8541878128e-12
MU0 = 1.25663706212e-6
HBAR = 1.054571817e-34
KEV = 1e3*QE
MEC2 = 510.99895          # keV
SIGMA_T = 6.6524587321e-29
MD, MT, MHE, MN, MP, MB11 = 2.013553, 3.015501, 4.001506, 1.008665, 1.007276, 11.006562   # nuclear masses, amu
I_PAIR = 170.45           # A, reactions per second x e at 3 GW (T-329 / T-313 common ruler)
P_ALPHA = 3000.*3.5/17.6  # MW of alpha births at 3 GW (3.5 MeV convention), 596.6


def rel(x, ref):
    return float(x/ref-1.)


def desk(name, value, claim, tol=.03):
    r = rel(value, claim)
    return dict(item=name, claim=claim, ours=float(value), rel=r, reproduces=bool(abs(r) <= tol))


# ================================================================ 09 modulated neutron probe

def b09():
    from t327_polarised_alphas import pitch_density
    g = lambda xi, q: float(pitch_density(xi, 0., q, 0.))          # unpolarised T, D tensor q, no vector
    ratio = lambda q: g(1., q)/g(0., q)                                # alignment along vs across the detector line
    q15 = brentq(lambda q: ratio(q)-1.5, -2., -1e-9, xtol=1e-14)
    norm = {f"{q:g}": quad(lambda x: g(x, q), -1, 1)[0] for q in (-2., -1., -4/7, 0., 1.)}
    # beam-target kinematics at 200 keV D on T at rest: lab 90 deg detector
    ED = 200.
    Ecm = ED*MT/(MD+MT)
    vD = math.sqrt(2*ED*KEV/(MD*AMU))
    V = vD*MD/(MD+MT)
    Q = 17589.3
    En_cm = (Q+Ecm)*MHE/(MN+MHE)
    u = math.sqrt(2*En_cm*KEV/(MN*AMU))
    xi1 = math.sqrt(1-(V/u)**2)                                         # cos of the tilt from the transverse axis
    lab = {f"{q:g}": g(xi1, q)/g(0., q) for q in (-2., -1., q15)}
    per_uA = 2e10/250.                                                  # Dalton & Woodley 1986: 2e10 /s at 250 uA
    d = [desk("ratio at q_D = -1 (unpolarised T)", ratio(-1.), 2.),
         desk("-q_D for 1.5 modulation", -q15, 4/7),
         desk("beam power at 1 uA, 200 kV (W)", 1e-6*200e3, .2),
         desk("fresh-target yield at 1 uA (/s)", per_uA, 8e7),
         desk("centre-of-mass energy at 200 keV D (keV)", Ecm, 120.)]
    return dict(
        ratio_vs_q={f"{q:g}": ratio(q) for q in (-2., -1.5, -1., -.8, -4/7, -.5)},
        q_for_1p5=q15, ideal_limit_ratio=ratio(-2.), normalisation=norm,
        kinematics=dict(E_cm_keV=Ecm, V_over_u=V/u, tilt_deg=math.degrees(math.asin(V/u)), lab_ratio=lab),
        yield_per_uA=per_uA, current_for_1e7_uA=1e7/per_uA,
        integrated_variation="0 by symmetry for two alignment axes both transverse to the beam (S-wave law); "
                             "Hupin et al. 2019: unpolarised anisotropy <= 1.6%",
        dilution_needed={"P_zz -2": (4/7)/2, "P_zz -1.5": (4/7)/1.5, "P_zz -1": 4/7},
        missing="measured D-T tensor analysing power A_zz(theta, E) over E_D 0-200 keV (E_cm 0-120 keV): Hupin et al. "
                "2019 report only the theta_cm = 0 value measured in this energy region, so the dilution of the "
                "effective alignment by non-J=3/2 partial waves over the slowing interval is unmeasured; also "
                "beam tensor polarisation delivered and retained in a tritide target",
        first_inequality=dict(statement="ideal S-wave limit reaches 1.5 modulation at >= 1e7 /s", ratio_max=ratio(-2.),
                              passes=bool(ratio(-2.) >= 1.5 and 1e7/per_uA <= 100.)),
        verdict="PASSES FIRST SCREEN (ideal limit 4:1, needs effective -P_zz >= 4/7; 0.125 uA for 1e7 /s); "
                "OPEN on analysing-power data over the slowing interval",
        desk=d)


# ================================================================ 25 spin-preserving return

MUB_H = 13.996245042e9      # Hz/T
MUN_H = 7.6225932291e6      # Hz/T
GE = 2.00231930436
ATOMS = {"D": dict(I=1., A=327.384352522e6/1.5, gI=.8574382338),
         "T": dict(I=.5, A=1516.701470773e6, gI=5.957924931)}


def spin_ops(j):
    m = np.arange(j, -j-1, -1)
    n = m.size
    jz = np.diag(m)
    jp = np.zeros((n, n))
    for k in range(1, n):
        jp[k-1, k] = math.sqrt(j*(j+1)-m[k]*(m[k]+1))
    return jz, jp, jp.T


def hamiltonian(atom, B):
    """Hz; basis |m_I> x |m_S>, m_I descending, m_S (+1/2, -1/2)."""
    a = ATOMS[atom]
    Iz, Ip, Im = spin_ops(a["I"])
    Sz, Sp, Sm = spin_ops(.5)
    nI = Iz.shape[0]
    eI, eS = np.eye(nI), np.eye(2)
    IS = np.kron(Iz, Sz)+.5*(np.kron(Ip, Sm)+np.kron(Im, Sp))
    return a["A"]*IS+GE*MUB_H*B*np.kron(eI, Sz)-a["gI"]*MUN_H*B*np.kron(Iz, eS)


def nuclear_projectors(atom):
    nI = int(round(2*ATOMS[atom]["I"]+1))
    return [np.kron(np.diag(np.eye(nI)[k]), np.eye(2)) for k in range(nI)]


def transfer(atom, B, tmax=200e-9, nt=20001, rho0=None):
    """Nuclear populations vs time after a fully polarised electron meets a random nucleus at field B."""
    nI = int(round(2*ATOMS[atom]["I"]+1))
    if rho0 is None:
        rho0 = np.kron(np.eye(nI)/nI, np.diag([1., 0.]))
    E, V = np.linalg.eigh(hamiltonian(atom, B))
    r = V.T@rho0@V
    t = np.linspace(0., tmax, nt)
    ph = np.exp(-2j*np.pi*np.subtract.outer(E, E)[..., None]*t)          # (a, b, t)
    pops = []
    for P in nuclear_projectors(atom):
        Pp = V.T@P@V
        pops.append(np.real(np.einsum("ab,ba,abt->t", r, Pp, ph)))
    avg = [float(np.real(np.sum(np.diag(r)*np.diag(V.T@P@V)))) +
           float(np.real(sum(r[a, b]*(V.T@P@V)[b, a] for a in range(len(E)) for b in range(len(E))
                             if a != b and abs(E[a]-E[b]) < 1e-3)))
           for P in nuclear_projectors(atom)]
    return t, np.array(pops), np.array(avg)


def vector(atom, pops):
    if atom == "D":
        return pops[0]-pops[2]
    return pops[0]-pops[1]


def best_transfer(atom, fields):
    best = dict(value=-1.)
    for B in fields:
        t, pops, _ = transfer(atom, B)
        v = vector(atom, pops)
        k = int(np.argmax(v))
        if v[k] > best["value"]:
            best = dict(value=float(v[k]), B_T=float(B), t_ns=float(t[k]*1e9), pops=pops[:, k].tolist())
    return best


def return_matrix(atom, B):
    """Columns: time-averaged nuclear populations after neutralising a pure nuclear state with a random electron."""
    nI = int(round(2*ATOMS[atom]["I"]+1))
    R = np.zeros((nI, nI))
    for k in range(nI):
        rho0 = np.kron(np.diag(np.eye(nI)[k]), np.eye(2)/2)
        R[:, k] = transfer(atom, B, tmax=1e-9, nt=3, rho0=rho0)[2]
    return R


def balance_return(srcD, srcT, RD, RT, h_ret, nu=None, k=None, it=20000, tol=1e-15):
    """T-333 six-substate balance; the reset is replaced by a return matrix: a fraction h_ret of the lost ions comes
    back through R (spin-preserving return), the rest comes back random; burned ions replaced at the source state."""
    import t333_spin_supply as s
    nu = s.NU if nu is None else nu
    k = s.K0 if k is None else k
    srcD, srcT = np.asarray(srcD, float), np.asarray(srcT, float)
    uD, uT = np.full(3, 1/3), np.full(2, .5)

    def steady(rates, src, R, uni):
        n = src.size
        M = -np.diag(rates+nu)+np.outer(src, rates)+nu*h_ret*R+nu*(1-h_ret)*np.outer(uni, np.ones(n))
        A = np.vstack([M[:-1], np.ones(n)])
        b = np.zeros(n)
        b[-1] = 1.
        return np.linalg.solve(A, b)
    d = t = 0.
    for n in range(it):
        kd = k*(1+s.MD*t/2)
        kt = k*(1+s.ST*d/2)
        Nd, Nt = steady(kd, srcD, RD, uD), steady(kt, srcT, RT, uT)
        d2, t2 = Nd[0]-Nd[2], Nt[0]-Nt[1]
        if abs(d2-d) < tol and abs(t2-t) < tol:
            d, t = d2, t2
            break
        d, t = d2, t2
    return dict(d=float(d), t=float(t), G=float(1+d*t/2), N_D=Nd.tolist(), N_T=Nt.tolist(), iterations=n+1)


def b25():
    import t333_spin_supply as s
    fD = np.linspace(-.04, .04, 161)
    fT = np.linspace(-.12, .12, 161)
    bestD, bestT = best_transfer("D", fD), best_transfer("T", fT)
    zero = {a: transfer(a, 0.)[2].tolist() for a in ("D", "T")}
    zero_max = {a: float(vector(a, transfer(a, 0.)[1]).max()) for a in ("D", "T")}
    # neutraliser return matrices and vector retentions
    RN = {}
    for B in (.01, .03, .1, .3, 1., 3.):
        RD, RT = return_matrix("D", B), return_matrix("T", B)
        RN[f"{B:g}"] = dict(R_D=RD.tolist(), R_T=RT.tolist(), ret_D=float(RD[0, 0]-RD[2, 0]),
                            ret_T=float(RT[0, 0]-RT[1, 0]), ret_D_tensor=float(RD[0, 0]+RD[2, 0]-2*RD[1, 0]))
    # gates: T-333 recovered, identity and random limits
    gates = {}
    for h, P in ((.8, .9), (.663, 1.), (.5, .8)):
        ref = s.balance(h, P, P)
        RDh = h*np.outer(s.d_source(P), np.ones(3))+(1-h)*np.full((3, 3), 1/3)
        RTh = h*np.outer(s.t_source(P), np.ones(2))+(1-h)*np.full((2, 2), .5)
        ours = balance_return(s.d_source(P), s.t_source(P), RDh, RTh, 1.)
        gates[f"t333_h{h:g}_P{P:g}"] = abs(ours["G"]-ref["G"])
    I3, I2 = np.eye(3), np.eye(2)
    a = balance_return(s.d_source(.9), s.t_source(.9), I3, I2, 1.)
    b = balance_return(s.d_source(.9), s.t_source(.9), I3, I2, 1., nu=10*s.NU)
    gates["identity_nu_independent"] = abs(a["G"]-b["G"])
    rnd = balance_return(s.d_source(.9), s.t_source(.9), np.full((3, 3), 1/3), np.full((2, 2), .5), 1.)
    gates["random_equals_h0"] = abs(rnd["G"]-s.balance(0., .9, .9)["G"])
    # desk arithmetic (no selective burn): p = P k G / (k G + nu (1 - h))
    kG = s.K0*1.25
    p_desk = .9*kG/(kG+s.NU*.2)
    h_need = 1-(.9*kG/math.sqrt(.5)-kG)/s.NU
    # cases with the computed return matrices
    srcD_photo = np.array(bestD["pops"])
    srcT_photo = np.array(bestT["pops"])
    cases = {}
    for B in ("0.1", "1", "3"):
        RD, RT = np.array(RN[B]["R_D"]), np.array(RN[B]["R_T"])
        for h in (.8, .9, .95, 1.):
            cases[f"ideal0.9_B{B}_h{h:g}"] = balance_return(s.d_source(.9), s.t_source(.9), RD, RT, h)
            cases[f"photo_B{B}_h{h:g}"] = balance_return(srcD_photo, srcT_photo, RD, RT, h)
    best_photo = max((v["G"], k) for k, v in cases.items() if k.startswith("photo"))
    best_ideal = max((v["G"], k) for k, v in cases.items() if k.startswith("ideal"))
    d = [desk("one-electron bound on D vector polarisation", bestD["value"], 2/3),
         desk("vector at P 0.9, h 0.8, G 1.25 (no selective burn)", p_desk, .52),
         desk("h needed for G 1.25 at P 0.9", h_need, .927),
         desk("make-up per species (/s)", I_PAIR/QE, 1.07e21)]
    first = dict(statement="source P >= 0.9 for both species (one polarised electron per atom)",
                 P_D_max=bestD["value"], P_T_max=bestT["value"], passes=bool(bestD["value"] >= .9 and bestT["value"] >= .9))
    return dict(best_transfer=dict(D=bestD, T=bestT), zero_field_average=zero, zero_field_max=zero_max,
                neutraliser=RN, gates=gates, desk_p=p_desk, h_needed=h_need, cases=cases,
                best_G_photo=dict(G=best_photo[0], case=best_photo[1]), best_G_ideal=dict(G=best_ideal[0], case=best_ideal[1]),
                first_inequality=first,
                verdict="FAILS MARK: one polarised electron gives the D nucleus at most d = 2/3 (P >= 0.9 needs a second "
                        "transfer or state selection); see cases for G",
                desk=d)


# ================================================================ 13 channelled ash (pitch budget only)

def ceiling(RT, Rp, phi_kv=180., E0=3520., Eexit=400., Z=2):
    """Largest isotropic-birth fraction that can leave above Eexit by perpendicular-energy removal at fixed K_par.
    T-291 separated-surface mask: lost when K_par >= (R_T - 1) K_perp and K_par >= (R_p - 1) K_perp + Z e phi."""
    zphi = Z*phi_kv

    def thr(E):
        a = E*(1-1/RT)
        b = E-(E-zphi)/Rp if zphi > 0 else -np.inf
        return max(a, b)
    Es = np.linspace(Eexit, E0, 40001)
    th = np.array([thr(E) for E in Es])
    need = th.min()
    return dict(K_par_needed=float(need), at_E=float(Es[int(np.argmin(th))]), fraction=float(1-math.sqrt(need/E0)))


def ceiling_mc(RT, Rp, phi_kv=180., E0=3520., Eexit=400., n=400000, seed=13):
    rng = np.random.default_rng(seed)
    xi = rng.uniform(-1, 1, n)
    kp = E0*xi*xi
    ok = np.zeros(n, bool)
    for E in np.linspace(Eexit, E0, 801):
        kperp = E-kp
        valid = kperp >= 0
        lost = (kp >= (RT-1)*kperp) & (kp >= (Rp-1)*kperp+2*phi_kv)
        ok |= valid & lost
    return float(ok.mean())


def b13():
    masks = {"3T rt8.33 rp1.38": (25/3, 4.15/3), "4T rt6.25 rp1.04": (6.25, 4.15/4), "5T rt5 rp0.83": (5., .83)}
    out = {}
    for k, (rt, rp) in masks.items():
        c = ceiling(rt, rp)
        z = ceiling(rt, rp, phi_kv=0.)
        out[k] = dict(plug=c, zero_plug=z, mc_plug=ceiling_mc(rt, rp), mc_zero=ceiling_mc(rt, rp, phi_kv=0.))
    m3 = out["3T rt8.33 rp1.38"]
    # B3: mean energy to waves for isotropic births at R 8.33 if every alpha walks into the cone at fixed K_par
    R = 25/3
    exit_mean = 3520./3*R/(R-1)
    to_waves = 3520.-exit_mean
    ion0 = .307
    d2_gain = (.5-ion0)*P_ALPHA
    d = [desk("ceiling with plug (fraction)", m3["plug"]["fraction"], .675),
         desk("ceiling at zero plug", m3["zero_plug"]["fraction"], .684),
         desk("K_par needed at the plug (keV)", m3["plug"]["K_par_needed"], 371.),
         desk("D2 extra ion heating 0.307 -> 0.50 (MW)", d2_gain, 115.),
         desk("B3 energy to waves per alpha (MeV)", to_waves/1e3, 2.17),
         desk("B3 exit energy (MeV)", exit_mean/1e3, 1.33),
         desk("alpha births at 3 GW (MW)", P_ALPHA, 596.6)]
    first = dict(statement="B3: >= 70% of births can leave above 0.4 MeV by perpendicular removal alone",
                 ceiling_plug=m3["plug"]["fraction"], ceiling_zero=m3["zero_plug"]["fraction"],
                 passes=bool(m3["plug"]["fraction"] >= .70))
    return dict(masks=out, B3_exit_MeV=exit_mean/1e3, B3_to_waves_MeV=to_waves/1e3,
                D2=dict(ion_share_now=ion0, target=.5, gain_MW=d2_gain, seat_MW=180., seat_figure_is=ion0*P_ALPHA),
                first_inequality=first,
                verdict="FAILS MARK (B3): pure perpendicular removal caps the >0.4 MeV exit at 67.5% (68.4% at zero plug) "
                        "against 70%; needs pitch change or parallel work. D2's gain is 115 MW, not 180",
                desk=d)


# ================================================================ 05 orbit-charged rotor

def rotor_geometry(width, ri=2.5, area=1.644**2, restore="length"):
    if restore == "length":
        ro = ri+width
        L = 300.*area/(ro**2-ri**2)
    else:
        ri = (area-width**2)/(2*width)
        ro = ri+width
        L = 300.
    return ri, ro, L


def turning(rb, vr, vth, q, m, B, Om):
    """Exact radial turning points in uniform B along z with Phi = Om B r^2 / 2 (rigid E x B rotation)."""
    Pphi = m*rb*vth+q*B*rb**2/2
    Hp = .5*m*(vr**2+vth**2)+q*Om*B*rb**2/2
    a = -(q*B)**2/(8*m)-q*Om*B/2
    b = Hp+q*B*Pphi/(2*m)
    c = -Pphi**2/(2*m)
    disc = np.sqrt(np.maximum(b*b-4*a*c, 0.))
    s1, s2 = (-b+disc)/(2*a), (-b-disc)/(2*a)
    smin, smax = np.minimum(s1, s2), np.maximum(s1, s2)
    return np.sqrt(np.maximum(smin, 0.)), np.sqrt(smax), Pphi, Hp


def rotor_point(width, B, KD=220., n=200000, seed=5, restore="length", E_a=3520.):
    ri, ro, L = rotor_geometry(width, restore=restore)
    md, ma = MD*AMU, MHE*AMU
    q = 2*QE
    Om = math.sqrt(2*KD*KEV/(md*ri**2))
    rng = np.random.default_rng(seed)
    rb = np.sqrt(ri**2+rng.uniform(0, 1, n)*(ro**2-ri**2))
    v = math.sqrt(2*E_a*KEV/ma)
    mu = rng.uniform(-1, 1, n)
    ph = rng.uniform(0, 2*np.pi, n)
    vperp = v*np.sqrt(1-mu*mu)
    vr = vperp*np.cos(ph)
    vth = Om*rb+vperp*np.sin(ph)
    rmin, rmax, Pphi, Hp = turning(rb, vr, vth, q, ma, B, Om)
    phi = lambda r: Om*B*r*r/2
    out_first = vr > 0
    hit_out = np.where(out_first, rmax >= ro, (rmin > ri) & (rmax >= ro))
    hit_in = np.where(out_first, (rmax < ro) & (rmin <= ri), rmin <= ri)
    dphi = np.where(hit_out, phi(ro)-phi(rb), np.where(hit_in, phi(ri)-phi(rb), 0.))
    rate = I_PAIR/QE                                                   # births per second
    P_signed = rate*q*float(np.mean(dphi))/1e6
    P_outer = rate*q*float(np.mean(np.where(hit_out, dphi, 0.)))/1e6
    P_inner = rate*q*float(np.mean(np.where(hit_in, dphi, 0.)))/1e6
    # angular-momentum identity: Omega x (-dL_mech) = q dPhi for each wall hit
    rw = np.where(hit_out, ro, ri)
    vth_w = (Pphi-q*B*rw**2/2)/(ma*rw)
    dL = ma*rw*vth_w-ma*rb*vth
    sel = hit_out | hit_in
    ident = float(np.max(np.abs(Om*(-dL[sel])-q*dphi[sel]))/(q*np.max(np.abs(dphi[sel])))) if sel.any() else 0.
    # kinetic energy left at the wall (heat to the wall), lab frame
    ke_w = Hp-q*phi(rw)-.5*ma*0.  # perpendicular part; axial unchanged
    f_out, f_in = float(hit_out.mean()), float(hit_in.mean())
    rho = ma*v/(q*B)
    return dict(width=width, B=B, K_D=KD, r_i=ri, r_o=ro, L=L, Omega=Om, dPhi_MV=Om*B*(ro**2-ri**2)/2/1e6,
                rho_alpha=rho, width_over_rho=width/rho, f_outer=f_out, f_inner=f_in, f_wall=f_out+f_in,
                P_outer_MW=P_outer, P_inner_MW=P_inner, P_signed_MW=P_signed, ident=ident,
                mean_KE_at_wall_MeV=float(np.mean((ke_w[sel]+.5*ma*0.)/KEV/1e3)) if sel.any() else 0.)


def boris_check(n=6, seed=9):
    """Integrate a few transverse orbits with the full Lorentz force; compare H, P_phi and turning radii."""
    rng = np.random.default_rng(seed)
    width, B, KD = .49, 3., 220.
    ri, ro, _ = rotor_geometry(width)
    ma, q = MHE*AMU, 2*QE
    Om = math.sqrt(2*KD*KEV/(MD*AMU*ri**2))
    v = math.sqrt(2*3520*KEV/ma)
    worst = dict(H=0., P=0., r=0.)
    for k in range(n):
        rb = math.sqrt(ri**2+rng.uniform()*(ro**2-ri**2))
        ph = rng.uniform(0, 2*np.pi)
        vx, vy = v*math.cos(ph), Om*rb+v*math.sin(ph)               # at (rb, 0): x radial, y azimuthal
        def f(t, s):
            x, y, ux, uy = s
            Ex, Ey = -Om*B*x, -Om*B*y                                # E = -grad(Om B r^2 / 2)
            return [ux, uy, q/ma*(Ex+uy*B), q/ma*(Ey-ux*B)]
        T = 2*2*np.pi*ma/(q*B)
        sol = solve_ivp(f, (0, T), [rb, 0., vx, vy], rtol=1e-11, atol=1e-13, max_step=T/4000, dense_output=False)
        x, y, ux, uy = sol.y
        r = np.hypot(x, y)
        H = .5*ma*(ux**2+uy**2)+q*Om*B*r**2/2
        Pp = ma*(x*uy-y*ux)+q*B*r**2/2
        rmin, rmax, P0, H0 = turning(np.array([rb]), np.array([vx]), np.array([vy]), q, ma, B, Om)
        worst["H"] = max(worst["H"], float(np.max(np.abs(H/H0[0]-1))))
        worst["P"] = max(worst["P"], float(np.max(np.abs(Pp/P0[0]-1))))
        worst["r"] = max(worst["r"], float(abs(r.max()/rmax[0]-1)), float(abs(r.min()/rmin[0]-1)))
    return worst


def b05():
    widths = (.13, .15, .19, .25, .35, .49)
    fields = (.8, 1., 1.2, 1.5, 2., 3.)
    grid = [rotor_point(w, B) for w in widths for B in fields]
    radius = [rotor_point(w, 3., restore="radius") for w in (.13, .25, .49)]
    k260 = [rotor_point(w, B, KD=260.) for w in (.13, .49) for B in (.8, 3.)]
    gate = boris_check()
    ref = [g for g in grid if g["width"] == .49 and g["B"] == 3.][0]
    T_LOW, T_HIGH, PH0 = 126., 187., .6
    rows = []
    for g in grid:
        heat_lost = g["f_wall"]*PH0*P_ALPHA
        ext = max(0., T_LOW-g["P_signed_MW"])+heat_lost
        rows.append(dict(width=g["width"], B=g["B"], P_signed=g["P_signed_MW"], P_outer=g["P_outer_MW"],
                         f_wall=g["f_wall"], charges_126=bool(g["P_signed_MW"] >= T_LOW),
                         charges_126_outer_only=bool(g["P_outer_MW"] >= T_LOW),
                         heat_lost_MW=heat_lost, external_MW=ext, closes_300=bool(ext <= 300.)))
    any_signed = [r for r in rows if r["charges_126"]]
    any_outer = [r for r in rows if r["charges_126_outer_only"]]
    both = [r for r in any_outer if r["heat_lost_MW"]+max(0., T_LOW-r["P_outer"]) <= 300.]
    d = [desk("126 MW over 341 A of births (MV)", 126e6/(2*I_PAIR)/1e6, .370),
         desk("B2's 14% would need (MV per hit)", 126e6/(2*I_PAIR)/.14/1e6, 2.64),
         desk("uniform-in-Phi ceiling at K_D 220 (MW)", 2*I_PAIR*(1.76/ref["dPhi_MV"])*.88e6/1e6, 71.),
         desk("volume kept at 0.15 m, fixed inner radius", ((2.5+.15)**2-2.5**2)/1.644**2, .29),
         desk("bias across the drawn annulus at K_D 220 (MV)", ref["dPhi_MV"], 7.4),
         desk("B2 collected fraction at 0.49 m, 3 T (outer wall)", ref["f_outer"], .14),
         desk("B2 charging at 0.49 m, 3 T (MW, outer wall only)", ref["P_outer_MW"], 48.)]
    first = dict(statement="signed charging >= 126 MW (torque) with both walls, 3 GW volume restored",
                 max_signed_MW=max(r["P_signed"] for r in rows), max_outer_only_MW=max(r["P_outer"] for r in rows),
                 passes=bool(any_signed))
    return dict(grid=grid, rows=rows, radius_restore=radius, K_D260=k260, boris_gate=gate,
                torque_MW=[T_LOW, T_HIGH], P_H=PH0, charging_points_signed=any_signed,
                charging_points_outer_only=any_outer, charging_and_heat_close_outer_only=both,
                first_inequality=first, desk=d)


# ================================================================ 20 cold FRC jacket

def lambda_ii(T_eV, n_m3, mu=2.5):
    n = n_m3*1e-6
    lnL = 23-math.log((1/T_eV)*math.sqrt(2*n/T_eV))                 # NRL like-ion, Z = 1
    tau = 2.09e7*T_eV**1.5*math.sqrt(mu)/(n*lnL)
    v = math.sqrt(T_eV*QE/(mu*AMU))
    return v*tau, lnL


def b20():
    n0, Ts, Tc = 1.32e21, .4, 12.
    lam, lnL = lambda_ii(400., 1.3e20)
    lam30, _ = lambda_ii(30e3, 5e19)
    base = 1e-4
    mults = (20., 50.)
    raised = [base*m for m in mults]
    target = .10
    pressure = target*Ts/Tc
    a, dsol = 1., .25
    area = math.pi*((a+dsol)**2-a**2)
    mi = 2.5*AMU
    cs = math.sqrt(2*Ts*KEV/mi)
    rows = []
    for L_frc, lab in ((14.25, "3 GW similarity (T-330)"), (41.5, "long ellipse (T-335, 39-44 m)")):
        Lc = L_frc/2+20.
        N = target*n0*area*(L_frc+40.)
        for M in (20., 50., 200., 1000.):
            tau = M*Lc/cs
            G = N/tau
            for gam in (5., 7.):
                P = G*gam*Ts*KEV/1e6
                rows.append(dict(L_frc=L_frc, label=lab, M=M, tau_s=tau, source_per_s=G, source_kA=G*QE/1e3,
                                 gamma=gam, P_MW=P))
    Mneed = {f"{r['L_frc']:g}_g{r['gamma']:g}": r["M"]*r["P_MW"]/80. for r in rows if r["M"] == 50.}
    v_rot = 10e3/dsol/3.5
    rot_MW = max(r["source_per_s"] for r in rows if r["M"] == 50.)*.5*mi*v_rot**2/1e6
    d = [desk("SOL ion mean free path (m)", lam, 14.),
         desk("cells per mean free path (1.5 m cells)", lam/1.5, 9.),
         desk("20x multiplier on 1e-4", raised[0], .002),
         desk("50x multiplier on 1e-4", raised[1], .005),
         desk("pressure ratio at 0.10 and 0.4/12 keV", pressure, .0033),
         desk("R141 mean free path at 30 keV, 5e19 (km)", lam30/1e3, 213.)]
    first = dict(statement="n_s/n_0 >= 0.10 at <= 80 MW with d <= 0.25 m, a = 1 m",
                 at_seat_multiplier=raised, multiplier_needed_fixed_source=target/base,
                 P_at_M50_MW={f"{r['L_frc']:g}_g{r['gamma']:g}": r["P_MW"] for r in rows if r["M"] == 50.},
                 multiplier_for_80MW=Mneed, passes=False)
    return dict(lambda_m=lam, lnL=lnL, rows=rows, pressure_ratio=pressure, c_s=cs, sol_area_m2=area,
                rotation_energy_floor_MW=rot_MW, first_inequality=first,
                missing="the helical-pump flux law (axial flux against rotation and cell number) is unmeasured; "
                        "the multiplier M is an input here",
                verdict="FAILS MARK at the seat's 20-50x: holding 0.10 n_0 costs 0.3-1.6 GW of SOL power at M 50; "
                        "80 MW needs M of several hundred to 1,000, beyond any shown flux law",
                desk=d)


# ================================================================ 19 bumpy torus

def b19():
    B, T, n = 7., 18., 1.5e20
    UB = B*B/(2*MU0)
    beta = 2*n*T*KEV/UB
    n08 = n*.08/beta
    Ekin = 300.
    g = 1+Ekin/MEC2
    pperp = MEC2*(g*g-1)/(2*g)*KEV
    nring = .30*UB/pperp
    P_e = 2*SIGMA_T*CL*UB*(g*g-1)
    PV = P_e*nring/1e6
    Vallow = 150./PV
    beta_v = math.sqrt(1-1/g**2)
    drag_per_e = 4*math.pi*r_e2()*ME*CL**3*20./beta_v               # W per ring electron per (background e /m^3)
    rows = []
    for N in (24, 36):
        for dr in (.1,):
            for ell in (dr, 2*dr, .5):
                V = N*2*math.pi*1.*dr*ell
                rows.append(dict(N=N, Delta=dr, ell=ell, V_ring=V, P_MW=V*PV, escape_needed=min(1., Vallow/V)))
    d = [desk("core beta at 7 T, 18 keV, 1.5e20", beta, .044),
         desk("density for beta 0.08", n08, 2.70e20),
         desk("ring synchrotron per volume (MW/m^3)", PV, 177.),
         desk("ring volume allowed at 150 MW (m^3)", Vallow, .85)]
    vmin = min(r["V_ring"] for r in rows)
    first = dict(statement="ring synchrotron <= 150 MW for the ring volume a local well at beta_core 0.08 needs",
                 V_allowed=Vallow, V_min_square_section=vmin, passes=bool(vmin <= Vallow))
    return dict(beta_core=beta, n_for_08=n08, gamma=g, pperp_keV=pperp/KEV, n_ring=nring, P_per_e_W=P_e,
                P_per_V_MW=PV, V_allowed=Vallow, rows=rows,
                drag_per_e_per_unit_density=drag_per_e,
                drag_over_sync_at_core_density=drag_per_e*n/P_e,
                first_inequality=first,
                missing="synchrotron escape fraction (wall reflection, self-absorption) and the ring axial length; "
                        "the ring needs escape <= 0.56 even at a square 0.1 m section and 24 sectors",
                verdict="FAILS MARK optically thin (1.5-2.3 m^3 of ring for the well against 0.85 m^3 allowed); "
                        "OPEN only if <= 56% of the ring emission escapes and drag is negligible",
                desk=d)


def r_e2():
    re = QE**2/(4*math.pi*EPS0*ME*CL**2)
    return re*re


# ================================================================ 03 dipole thermal store

def b03():
    A = dict(P=667., cryo=14.1, shield=90., d=475., Acm=320., q=.753, coil=8.05e10, life=1.2, float_min=45.5, Rcm=7.1, Tmax=1950.)
    Bb = dict(P=237., cryo=7.67, shield=30., d=449., Acm=221., q=.350, coil=6.97e10, life=1.4, float_min=46.1, Rcm=6.1, Tmax=1540.)
    PAR = 2.3                                    # kW, P_Omega 1.3 + P_kappa 1.0 (Table 2)
    s = 3000./A["P"]
    hrs = 7200.
    slush = .6*1440.*16.6e3                      # J/m^3
    alcu = .6*5560.*406e3
    cold = (A["cryo"]*s+PAR)*1e3*hrs
    hot = .1*A["shield"]*s*1e6*hrs
    life = A["life"]/s
    # two-row fits (geometry differs between rows: no pass may rest on these)
    lam_cryo = (A["d"]-Bb["d"])/math.log((Bb["cryo"]/(Bb["Acm"]*Bb["q"]))/(A["cryo"]/(A["Acm"]*A["q"])))
    lam_coil = (A["d"]-Bb["d"])/math.log((Bb["coil"]/Bb["q"])/(A["coil"]/A["q"]))
    lam_fast = A["d"]/math.log(1e4)              # paper: 475 mm cuts fast flux by four orders
    flux_1y = 3e18/(365.25*86400)
    need_d = {k: A["d"]+lam*math.log(A["coil"]*s/flux_1y) for k, lam in
              (("coil_fit", lam_coil), ("cryo_fit", lam_cryo), ("fast_4_orders", lam_fast))}
    stores = {}
    for k, dd in need_d.items():
        lam = lam_cryo if k == "cryo_fit" else (lam_coil if k == "coil_fit" else lam_fast)
        cryo = A["cryo"]*s*math.exp(-(dd-A["d"])/lam)
        U = (cryo+PAR)*1e3*hrs
        stores[k] = dict(shield_mm=dd, cryo_kW=cryo, cold_MJ=U/1e6, cold_m3=U/slush)
    hot_m3 = hot/alcu
    hot_t = hot_m3*.6*5560./1e3
    # OpenStar A's own stores, lower bounds from its 45.5 min float
    tA = A["float_min"]*60
    cold_A = tA*(A["cryo"]+PAR)*1e3/slush
    hot_A = tA*.1*A["shield"]*1e6/alcu
    # core magnet torus volume from R_cm and surface area
    Rc, S = A["Rcm"], A["Acm"]
    am = (Rc-math.sqrt(Rc*Rc-4*S/(4*math.pi**2)))/2
    R0 = Rc-am
    Vcm = 2*math.pi**2*R0*am*am
    # tile temperature at fixed area (radiated share scales with power): T ~ P^(1/4)
    T3 = A["Tmax"]*s**.25
    area_for_2500 = A["Acm"]*s*(A["Tmax"]/2500.)**4
    float_scaled = A["float_min"]/s
    d = [desk("cold store energy for 2 h (MJ)", cold/1e6, 473.),
         desk("slush volume (m^3)", cold/slush, 33.),
         desk("hot store energy for 2 h (GJ)", hot/1e9, 291.),
         desk("sacrificial lifetime at 3 GW (y)", life, .27),
         desk("OpenStar float (min)", A["float_min"], 45.5),
         desk("OpenStar shield (m)", A["d"]/1e3, .475)]
    first = dict(statement="both stores > 2 h at 3 GW",
                 float_in_OpenStar_A_envelope_min=float_scaled, passes_in_envelope=bool(float_scaled >= 120.),
                 hot_store_m3=hot_m3, hot_store_t=hot_t, core_magnet_volume_m3=Vcm)
    return dict(scale=s, cold_MJ=cold/1e6, cold_m3=cold/slush, hot_GJ=hot/1e9, hot_m3=hot_m3, hot_solid_t=hot_t,
                lifetime_y=life, lam_mm=dict(cryo_fit=lam_cryo, coil_fit=lam_coil, fast_4_orders=lam_fast),
                shield_for_1y=need_d, stores_with_thicker_shield=stores,
                openstar_A_stores=dict(cold_m3_min=cold_A, hot_m3_min=hot_A),
                core_magnet=dict(minor_m=am, major_m=R0, volume_m3=Vcm),
                tile_T_at_3GW_same_area=T3, area_for_2500K=area_for_2500, dock_duty_2h=120/125.,
                winding=dict(slush_melt_K=24.6, operating_K=30., passes_40K=True),
                first_inequality=first,
                missing="space and mass on the core magnet: the 2 h hot store alone is ~215 m^3 (~720 t of Al-Cu), "
                        "about the whole torus volume of OpenStar A's core magnet; the tile limit needs ~1.66x its area; "
                        "attenuation beyond the two rows is a single-length extrapolation",
                verdict="OPEN: 10 min float in OpenStar A's envelope at 3 GW; stores sized (hot ~215 m^3, cold 10-33 m^3), "
                        "shield ~0.53-0.54 m for a one-year coil (extrapolated), winding at 30 K; fit on a larger magnet unshown",
                desk=d)


# ================================================================ 24 muon return

def b24():
    lam0 = 1/2.1969811e-6
    X = lambda w, lc: 1/(w+lam0/lc)
    lc_C12 = lam0/(1/400-.0012)
    delay = .0078*(1-math.exp(-lam0*300e-9))
    lc_C12_delay = lam0/(1/400-.0012-delay)
    lc_D8 = lam0/(1/1000-.0008)
    cap = 1/(.009*(1-.75))
    R_need_inf = 1-.001/.009
    # Kou & Chen 2026 (papers/muCF_2026...): S0 0.857%, R_col 0.35, S_eff 0.557%, N = 112.6 -> lambda_c
    S0, Rc = 8.57e-3, .35
    Seff = S0*(1-Rc)
    lc_ref = brentq(lambda lc: X(Seff, lc)-112.6, 1e6, 1e12)
    X_C12_ref = X(.0012, lc_ref)
    X_D8_ref = X(.0008, lc_ref)
    d = [desk("lambda_0 (/s)", lam0, 4.55e5),
         desk("C12 lambda_c for X 400 at 0.12% (/s)", lc_C12, 3.50e8),
         desk("delay loss per cycle at 300 ns", delay, .0010),
         desk("C12 lambda_c with delay excluded from omega_eff (/s)", lc_C12_delay, 1.5e9),
         desk("D8 lambda_c for X 1000 at 0.08% (/s)", lc_D8, 2.28e9),
         desk("X cap at R 0.75, 0.9% initial sticking", cap, 444.)]
    first = dict(C12=dict(statement="X >= 400 at omega_eff 0.12%", lambda_c_needed=lc_C12, with_delay=lc_C12_delay,
                          X_at_reference_rate=X_C12_ref, passes_at_reference=bool(X_C12_ref >= 400)),
                 D8=dict(statement="X >= 1000 and R >= 0.75", X_cap_at_R075=cap, R_needed_at_infinite_rate=R_need_inf,
                         lambda_c_needed=lc_D8, X_at_reference_rate=X_D8_ref, passes=False))
    return dict(lambda0=lam0, reference=dict(S0=S0, R_col=Rc, S_eff=Seff, N=112.6, lambda_c=lc_ref,
                                             ordinary_formation=1.1e8, resonant_peak_scale=1e10),
                first_inequality=first,
                verdict="C12 FAILS MARK at the on-file reference rate (X 222 at 0.12%; needs 3.5e8-1.5e9 /s against "
                        "1.37e8); D8 DEAD at its own R 0.75 (X <= 444 < 1000; needs R >= 0.89 and 2.3e9 /s)",
                desk=d)


# ================================================================ 26 degenerate p-11B

def fermi(ne):
    pF = HBAR*(3*math.pi**2*ne)**(1/3)
    pc = pF*CL/KEV
    EF = math.sqrt(pc**2+MEC2**2)-MEC2
    return pF, pc, EF


def ne_for_EF(EF):
    pc = math.sqrt((EF+MEC2)**2-MEC2**2)
    return (pc*KEV/(HBAR*CL))**3/(3*math.pi**2)


def mean_ke(ne):
    _, pc, EF = fermi(ne)
    f = lambda x: (math.sqrt((x*pc)**2+MEC2**2)-MEC2)*x*x
    return 3*quad(f, 0, 1)[0], EF


def e_stop_rate(E_keV, Z, M_amu, ne, rel_factor=1.):
    """Lindhard low-velocity stopping (Son & Fisch 2006 Eq. 2 with C(chi), Eq. 17): dE/dt (keV/s), T_e = 0."""
    pF, pc, EF = fermi(ne)
    g = (EF+MEC2)/MEC2
    vF = pF/(g*ME)
    chi2 = (QE**2/(4*math.pi*EPS0))/(HBAR*vF)
    C = .5*(math.log(1+1/chi2)-1/(1+chi2))
    e4 = (QE**2/(4*math.pi*EPS0))**2
    v = math.sqrt(2*E_keV*KEV/(M_amu*AMU))
    dEdx = 4*Z*Z*e4*ME*ME*v/(3*math.pi*HBAR**3)*2*C                       # J/m
    return rel_factor*dEdx*v/KEV, v/vF


def i_stop_rate(E_keV, Za, Ma, species, Ti, ne):
    """Fast ion on Maxwellian ions: dE/dt = -(Za^2 Zb^2 e^4 n_b lnL / (4 pi eps0^2 m_b v)) [erf x - (1 + m_b/m_a) 2x/sqrt(pi) e^-x^2]."""
    _, _, EF = fermi(ne)
    lamTF = math.sqrt(2*EPS0*EF*KEV/(3*ne*QE**2))
    ma = Ma*AMU
    v = math.sqrt(2*E_keV*KEV/ma)
    tot = 0.
    for Zb, Mb, nb in species:
        mb = Mb*AMU
        mu = ma*mb/(ma+mb)
        vth = math.sqrt(2*Ti*KEV/mb)
        vrel = math.sqrt(v*v+1.5*vth*vth)
        bmin = max(Za*Zb*QE**2/(4*math.pi*EPS0*mu*vrel**2), HBAR/(2*mu*vrel))
        lnL = max(.5*math.log(1+(lamTF/bmin)**2), 1.)
        x = v/vth
        br = erf(x)-(1+mb/ma)*2*x/math.sqrt(math.pi)*math.exp(-x*x)
        tot += Za**2*Zb**2*QE**4*nb*lnL/(4*math.pi*EPS0**2*mb*v)*br
    return tot/KEV


def ion_share(ne, Ti=300., E0=2900., rel_factor=1.):
    n = ne/6.
    sp = ((1, MP, n), (5, MB11, n))
    Eend = 1.5*Ti*1.2
    Es = np.geomspace(E0, Eend, 4000)
    fe = fi = 0.
    for a, b in zip(Es[:-1], Es[1:]):
        Em = math.sqrt(a*b)
        re, _ = e_stop_rate(Em, 2, MHE, ne, rel_factor)
        ri = max(i_stop_rate(Em, 2, MHE, sp, Ti, ne), 0.)
        dE = a-b
        fe += dE*re/(re+ri)
        fi += dE*ri/(re+ri)
    return fi/(fe+fi)


def b26():
    ne30 = ne_for_EF(30.)
    ke, EF = mean_ke(ne30)
    per_ion = 3*ke
    nonrel = 3*.6*30.
    rho = ne30/3*(MP+MB11)/2*AMU/1e3                                       # g/cm^3
    _, vratio = e_stop_rate(2900., 2, MHE, ne30)
    shares = {}
    for ne in (1e33, 3e33, 1e34, ne30, 5e34, 1e35):
        shares[f"{ne:.3g}"] = dict(rel1=ion_share(ne), rel085=ion_share(ne, rel_factor=.85), rel070=ion_share(ne, rel_factor=.70),
                                   EF_keV=fermi(ne)[2])
    # cross-check against Son & Fisch Eq. 3: nu_ie = 3.47e13 Z^2/mu /s at n_e = 1e28 cm^-3
    r1, _ = e_stop_rate(1000., 1, MP*1.0, 1e34)
    nu_ours = r1/1000.
    d = [desk("n_e for E_F 30 keV (m^-3)", ne30, 2.4e34),
         desk("cold electron energy per fuel ion (keV)", per_ion, 54.),
         desk("ion energy at 300 keV (keV)", 1.5*300., 450.),
         desk("ratio cold sea / ion energy", per_ion/450., .12),
         desk("mass density (g/cm^3)", rho, 8e4),
         desk("alpha v / v_F", vratio, .13)]
    s30 = shares[f"{ne30:.3g}"]
    # burn-up at which the alpha energy given to electrons equals the cold sea's energy (8.68 MeV of alphas per 2 fuel ions)
    burn_up_to_heat_sea = {k: per_ion/((1-v)*8680./2) for k, v in s30.items() if k.startswith("rel")}
    first = dict(statement="ion share of alpha energy >= 0.8 at E_F <= 30 keV, T_i <= 300 keV (T_e = 0, Lindhard)",
                 ion_share=s30, passes=bool(s30["rel085"] >= .8), seat_fail_line=.5)
    return dict(ne30=ne30, EF=EF, mean_ke_keV=ke, per_ion_keV=per_ion, nonrel_per_ion_keV=nonrel, rho_gcc=rho,
                shares=shares, burn_up_to_heat_sea=burn_up_to_heat_sea,
                son_fisch_nu_ie=dict(ours=nu_ours, paper=3.47e13, ratio=nu_ours/3.47e13),
                first_inequality=first, desk=d)


BLOCKS = dict(b09=b09, b25=b25, b13=b13, b05=b05, b20=b20, b19=b19, b03=b03, b24=b24, b26=b26)


def main():
    from opentrap.runctl import PauseRequest, lower_priority
    ap = argparse.ArgumentParser()
    ap.add_argument("--blocks", default=",".join(BLOCKS))
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    pause = PauseRequest()
    if pause.requested():
        sys.exit(3)
    lower_priority("idle")
    CACHE.mkdir(parents=True, exist_ok=True)
    for name in args.blocks.split(","):
        path = CACHE/f"{name}.json"
        if path.exists() and not args.force:
            print("cached", name, flush=True)
            continue
        if pause.requested():
            print("PAUSE before block", name, flush=True)
            sys.exit(3)
        t0 = time.process_time()
        w0 = time.time()
        res = BLOCKS[name]()
        res["cpu_s"] = time.process_time()-t0
        res["wall_s"] = time.time()-w0
        path.write_text(json.dumps(res, default=float))
        print("block", name, f"{res['cpu_s']:.1f} cpu s", flush=True)
    print("done: blocks", args.blocks, flush=True)


if __name__ == "__main__":
    main()
