# Requires Slough1995 Table I text extraction (not distributed).
"""T-337. Can ordinary Coulomb scattering feed the measured LSX exhaust?  Stages 0-1 (CPU, host, FP64).
Spec: notes/t337_ion_leakage_spec.md.  Built literally, in its blocking order (section 5).

Stage 0, value and provenance (spec 1.1-1.3, gate 0).  The two Slough 1995 Table I snapshots, the derived
  N, P_nr, eps_req and nonradiative times, the D self collision time of T-135 (scripts/bubble_kinetic_ceiling.py,
  collision_time, NRL mixed log), A_2, the reactor ruler (2.5 u ion, n Z^2 = 1.2 n_eff, ln L 19.5; s_D = a/(8 rho)),
  the p = 0, 1, 2 projections, the T-236 mixture and peak-density stress (T-236 mix: D, T, He, C), the residual
  breakpoints and the 1.3 value thresholds, the SDE normalisation tau_0/tau_ii = 2 sqrt2/(3 sqrt pi).  The
  Gamma_sat and pair-power part of gate 0 needs the stage 1 end-plane density and is computed there.

Stage 1, one prescribed equilibrium family (spec 2, gate 1).  Rigid-rotor midplane, smooth-step ends, outer slope
  k_o, end-coil field B_v(z), density, SOL electron taper, potential and drifts as written in spec 2 steps 1-6, for
  both rows and the eight shared scenarios.  Gate 1 checks by 128^2 and 256^2 Gauss-Legendre quadrature and by
  independent central differences.

Run (Rule W): .venv/Scripts/pythonw.exe scripts/launch.py --slot cpu --name "T-337 stages 0-1" --expect-seconds 120
  --log logs/t337/s01.log -- scripts/t337_ion_leakage.py --stage 01 > logs/t337/s01.out 2>&1
"""
from __future__ import annotations

import argparse
import json
import math
import os
import re
import sys
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np  # noqa: E402
from scipy.optimize import brentq  # noqa: E402

_HERE = Path(__file__).resolve().parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))
import bubble_kinetic_ceiling as t135  # noqa: E402  (T-135 collision_time, NRL mixed ion-ion log)
import zero_d_advanced_fuels as zfuel  # noqa: E402  (NRL electron log, line 270)

ROOT = _HERE.parent
OUT = ROOT/"findings/t337_ion_leakage.json"
MIRROR = Path(r"<mirror>\t337")

E = 1.602176634e-19
M_D = 3.3435837768e-27          # deuteron, as scripts/spin_push.py
M_E = 9.1093837015e-31
MU0 = 1.25663706212e-6
EPS0 = 8.8541878128e-12
AMU = t135.AMU

# ---------------------------------------------------------------- spec 1.1 snapshots (Slough 1995 Table I)
ROWS = {
    "H": dict(s=1.8, t_ms=0.05, W=20.8e3, n=1.0e21, T_tot=800., Te=253., a=0.18, tauN=0.21e-3, tauPsi=0.15e-3,
              tauE=0.10e-3, P_rad=30e6),
    "C": dict(s=4.7, t_ms=0.1, W=45.1e3, n=1.25e21, T_tot=280., Te=135., a=0.245, tauN=0.70e-3, tauPsi=0.53e-3,
              tauE=0.30e-3, P_rad=40e6),
}
TABLE_ORDER = ("s", "W", "n", "T_tot", "Te", "a", "tauN", "tauPsi", "tauE", "P_rad")
TABLE_SCALE = dict(s=1, W=1e-3, n=1e-21, T_tot=1, Te=1, a=100, tauN=1e3, tauPsi=1e3, tauE=1e3, P_rad=1e-6)
# Printed spec values, checked to 5 % (gate 0).
PRINTED = {
    "H": dict(Ti=547, P_nr=178e6, half=89e6, N=1.082e20, eps_req=2157, t_nr=117e-6, tau_ii=25.4e-6, ratio=4.6,
              A2=1.42, tauE_p=(0.010, 0.19, 3.8)),
    "C": dict(Ti=145, P_nr=110.33e6, half=55.17e6, N=6.70e20, eps_req=719, t_nr=409e-6, tau_ii=3.23e-6, ratio=127,
              A2=5.7, tauE_p=(0.27, 2.0, 15.)),
}
# Reactor ruler (spec 1.2) and requirements (spec 1.3, T-330 section 2).
RULER = dict(A=2.5, nZ2_factor=1.2, lnL=19.5, n_peak=1.3244e21, n_eff_ratio=0.6465, T_eV=12e3, B=3.5, a=1.425,
             tau_print=2.15e-3, sD_print=35.3)
T236_MIX = dict(zeff=1.2, ash=0.05)   # T-330 section 2: 5 He per 100 electrons, Z_eff 1.2 with carbon, D = T
TAU_REQ = (0.311, 0.474, 0.578)
TAU_OLD = (0.0057, 0.0081)
F_PRINT = {0.474: dict(ten=(0.83, 0.88), close=(0.983, 0.988))}

# LSX hardware (Hoffman and Slough 1993): coil radius, tube radius, coil ends, end coils from 1.5 m.
R_COIL, R_WALL, Z_COIL, Z_ENDCOIL, ENDCOIL_W = 0.45, 0.40, 2.25, 1.5, 0.75
# Spec 2 step 6: (j, w, b, Z, eta, d, g); cases 0..7 in this order.
CASES = {
    "base": (2, 3., 0., 2.25, 1., 0., .6),
    "open": (2, 1., -.15, 2.25, 0., -1., 1.),
    "retarding": (2, 5., .25, 3., 1., 1., .4),
    "long": (2, 3., 0., 3., 1., 0., .6),
    "stationary": (2, 3., 0., 2.25, 0., 0., .6),
    "shape": (4, 3., 0., 2.25, 1., 0., .6),
    "base_d-1": (2, 3., 0., 2.25, 1., -1., .6),
    "base_d+1": (2, 3., 0., 2.25, 1., 1., .6),
}
# Measured-corner neighbours (notes/frc_measured_corner.md rows 37 and 39): B_e, r_s, l_s.
NEIGHBOUR = {"H": dict(B_e=0.75, a=0.15, two_c=1.5, row="LSX Z-PI 2.5 mTorr"),
             "C": dict(B_e=0.41, a=0.24, two_c=3.8, row="LSX Theta-PI 8 mTorr")}


def rel(a, b):
    return abs(a/b-1.)


# ================================================================ stage 0
def table_provenance():
    """Every copied input against the Table I text of the Slough 1995 extract."""
    txt = (ROOT/"notes/Slough_1995_PoP2_Transport_Energy_Balance_Large_FRC_LSX.txt").read_text(encoding="utf8")
    i = txt.index("TABLE I. FRC parameters")
    j = txt.index("be calculated from the magnetic field", i)
    block = re.sub(r"\([^)]*\)", " ", txt[i:j].split("Radiated power P rad (MW)", 1)[1])
    nums = [float(x) for x in re.findall(r"\d+(?:\.\d+)?", block)]
    want = [ROWS[k][f]*TABLE_SCALE[f] for k in ("H", "C") for f in TABLE_ORDER]
    ok = len(nums) == len(want) and all(abs(x-y) < 1e-9*max(1., abs(y)) for x, y in zip(nums, want))
    return dict(table_numbers=nums, copied=want, exact=bool(ok))


def tau_self(n, Ti):
    """T-135 D self momentum time at density n, Ti (eV), own NRL log."""
    tau, logs = t135.collision_time("D", {"D": (1, zfuel.SPECIES["D"][1], n)}, Ti*1e-3)
    return tau, logs["D"]


def sde_tau0(n, Ti, lnL, mass):
    """SDE normalisation tau_0 = 4 pi eps0^2 m^2 v*^3/(n e^4 lnL), v* = sqrt(2 e Ti/m) (spec 4.1 step 1)."""
    vs = math.sqrt(2*E*Ti/mass)
    return 4*math.pi*EPS0**2*mass**2*vs**3/(n*E**4*lnL)


def mixture(n_e):
    """T-236 mixture (T-330 section 2) at electron density n_e: species (Z, A, n)."""
    zeff, ash = T236_MIX["zeff"], T236_MIX["ash"]
    carbon = (zeff-1-2*ash)/30
    dt = 1-2*ash-6*carbon
    sp = {"D": (1, zfuel.SPECIES["D"][1], dt/2*n_e), "T": (1, zfuel.SPECIES["T"][1], dt/2*n_e),
          "He": (2, zfuel.SPECIES["alpha"][1], ash*n_e), "C": (6, 12.0-6*M_E/AMU, carbon*n_e)}
    charge = sum(Z*nn for Z, _, nn in sp.values())/n_e
    z2 = sum(Z*Z*nn for Z, _, nn in sp.values())/n_e
    if abs(charge-1) > 1e-12 or abs(z2-zeff) > 1e-12:
        raise ArithmeticError("mixture charge balance")
    return sp


def tau_ratio_residual(tau_leak, f, tau_old):
    """1/tau_tot = f/tau_leak + (1-f)/tau_old."""
    return 1/(f/tau_leak+(1-f)/tau_old)


def stage0():
    prov = table_provenance()
    out = dict(provenance=prov, rows={}, checks={})
    fails = [] if prov["exact"] else ["copied inputs differ from the Table I text"]
    # ruler
    R = RULER
    n_eff = R["n_eff_ratio"]*R["n_peak"]
    tau_D, _ = t135.collision_time("X", {"X": (1, R["A"], R["nZ2_factor"]*n_eff)}, R["T_eV"]*1e-3,
                                   lnL_fixed=R["lnL"])
    mR = R["A"]*AMU
    rho_D = math.sqrt(mR*E*R["T_eV"])/(E*R["B"])
    sD = R["a"]/(8*rho_D)
    ruler = dict(n_eff=n_eff, tau_ii_D=tau_D, s_D=sD, rho_D=rho_D)
    for k, v, p in (("tau_ii_D", tau_D, R["tau_print"]), ("s_D", sD, R["sD_print"])):
        if rel(v, p) > .05:
            fails.append(f"ruler {k} {v} vs {p}")
    # mixture stress: harmonic mean of the two fuel times, own NRL logs, at n_eff and n_peak
    mix = {}
    for lab, ne in (("n_eff", n_eff), ("n_peak", R["n_peak"])):
        sp = mixture(ne)
        tD, lD = t135.collision_time("D", sp, R["T_eV"]*1e-3)
        tT, lT = t135.collision_time("T", sp, R["T_eV"]*1e-3)
        mix[lab] = dict(n_e=ne, tau_D=tD, tau_T=tT, tau_transfer=2/(1/tD+1/tT), logs_D=lD, logs_T=lT)
    ruler["mixture"] = mix
    out["ruler"] = ruler
    proj = {}
    for k, r in ROWS.items():
        P = PRINTED[k]
        Ti = r["T_tot"]-r["Te"]
        N = r["W"]/(1.5*E*r["T_tot"])
        P_nr = r["W"]/r["tauE"]-r["P_rad"]
        eps = P_nr*r["tauN"]/(E*N)
        t_nr = r["W"]/P_nr
        tau_ii, lnL = tau_self(r["n"], Ti)
        A2 = t_nr/(tau_ii*r["s"]**2)
        tauE_p = [t_nr*(tau_D/tau_ii)*(sD/r["s"])**p for p in (0, 1, 2)]
        stress = {lab: [t_nr*(m["tau_transfer"]/tau_ii)*(sD/r["s"])**p for p in (0, 1, 2)] for lab, m in mix.items()}
        tau0 = sde_tau0(r["n"], Ti, lnL, zfuel.SPECIES["D"][1]*AMU)
        sde = tau0/tau_ii
        row = dict(Ti=Ti, N=N, P_nr=P_nr, half=P_nr/2, eps_req_eV=eps, t_nr=t_nr, tau_ii=tau_ii, lnL_ii=lnL,
                   ratio=t_nr/tau_ii, A2=A2, tauE_p=tauE_p, tauE_p_mixture=stress, tau0=tau0, sde_ratio=sde,
                   Gamma_meas=N/r["tauN"], P_conv_1995=None)
        for f in ("Ti", "P_nr", "half", "N", "eps_req", "t_nr", "tau_ii", "ratio", "A2"):
            got = row["eps_req_eV" if f == "eps_req" else f]
            if rel(got, P[f]) > .05:
                fails.append(f"{k} {f} {got} vs printed {P[f]}")
        for p in range(3):
            if rel(tauE_p[p], P["tauE_p"][p]) > .05:
                fails.append(f"{k} tauE p={p} {tauE_p[p]} vs {P['tauE_p'][p]}")
        if abs(sde-2*math.sqrt(2)/(3*math.sqrt(math.pi))) > 1e-12:
            fails.append(f"{k} SDE ratio {sde}")
        out["rows"][k] = row
        proj[k] = tauE_p
    # residual breakpoints (spec 1.3)
    brk = {}
    for tr in TAU_REQ:
        brk[str(tr)] = dict(ten=[1-to/(tr/10) for to in TAU_OLD], close=[1-to/tr for to in TAU_OLD],
                            f_half_gain=[tau_ratio_residual(math.inf, .5, to)/to for to in TAU_OLD])
    for tr, P in F_PRINT.items():
        b = brk[str(tr)]
        for key in ("ten", "close"):
            if max(abs(sorted(b[key])[i]-P[key][i]) for i in (0, 1)) > .005:
                fails.append(f"breakpoint {tr} {key} {b[key]} vs {P[key]}")
    out["breakpoints"] = brk
    # value thresholds: a shared p (and scenario: the ruler and the two mixture stresses) clearing tau_req/10 on
    # each anchor; the optimistic residual model is f = 1 (leakage carries all of P_nr), so it is the same test.
    scen = {"ruler": {k: out["rows"][k]["tauE_p"] for k in ROWS}}
    for lab in mix:
        scen[f"mixture_{lab}"] = {k: out["rows"][k]["tauE_p_mixture"][lab] for k in ROWS}
    scen["ruler_halved"] = {k: [x/2 for x in out["rows"][k]["tauE_p"]] for k in ROWS}
    gate = {}
    for tr in TAU_REQ:
        gate[str(tr)] = {s: [p for p in range(3) if all(v[k][p] >= tr/10 for k in ROWS)] for s, v in scen.items()}
    out["value_gate"] = dict(thresholds=[tr/10 for tr in TAU_REQ], shared_p_clearing=gate, scenarios=scen,
                             p0_stress={k: proj[k][0] for k in ROWS})
    passes = all(len(gate[str(tr)]["ruler"]) > 0 for tr in TAU_REQ)
    out["value_gate"]["pass"] = passes
    if not passes:
        fails.append("no shared p clears the 1.3 value threshold on both anchors")
    out["fails"] = fails
    out["pass"] = not fails
    return out


# ================================================================ stage 1: the prescribed equilibrium family
def logcosh(y):
    y = np.abs(y)
    return y+np.log1p(np.exp(-2*y))-math.log(2.)


def sech2(y):
    """sech^2 without overflow."""
    q = np.exp(-2*np.abs(y))
    return 4*q/(1+q)**2


def smooth(x):
    """D(x): 0 below 0, 1 above 1, 10x^3 - 15x^4 + 6x^5 between."""
    x = np.clip(x, 0., 1.)
    return x**3*(10-15*x+6*x*x)


def dsmooth(x):
    xc = np.clip(x, 0., 1.)
    return np.where((x > 0) & (x < 1), 30*xc*xc*(1-xc)**2, 0.)


def solve_K(beta):
    return brentq(lambda K: math.tanh(K)/K-beta, 1e-8, 50., xtol=1e-15, rtol=1e-15)


class Equilibrium:
    """Spec 2 steps 1-5 for one row and one case (SI; potentials in volts; temperatures in eV)."""

    def __init__(self, row: str, case: str = "base", q_order=(128, 128)):
        r = ROWS[row]
        self.row, self.case = row, case
        self.j, self.w, self.b, self.Z, self.eta, self.d, self.g = CASES[case]
        self.a = r["a"]
        self.Te = r["Te"]
        self.Ti = r["T_tot"]-r["Te"]
        self.T_tot = r["T_tot"]
        self.n_avg = r["n"]
        self.N = r["W"]/(1.5*E*r["T_tot"])
        self.beta = 1-(self.a/R_COIL)**2/2
        self.K = solve_K(self.beta)
        self.V = self.N/self.n_avg
        self.c = self.V*(self.j+1)/(2*math.pi*self.a**2*self.j)
        if not 0 < self.c < self.Z:
            raise ValueError(f"c = {self.c} outside (0, Z = {self.Z})")
        self.n_m0 = self.n_avg/self.beta
        self.B_e0 = math.sqrt(2*MU0*E*self.n_m0*self.T_tot)
        self.q_order = q_order
        self._set_field(self.B_e0)
        hist = []
        for _ in range(60):
            I = self.core_integral(*q_order)
            n_m = self.N/I
            B_e = math.sqrt(2*MU0*E*n_m*self.T_tot)
            hist.append(B_e)
            done = abs(B_e/self.B_e-1) < 1e-8
            self._set_field(B_e)
            self.n_m = n_m
            if done:
                break
        else:
            raise ArithmeticError("B_e iteration")
        self.iterations = len(hist)

    def _set_field(self, B_e):
        self.B_e = B_e
        self.rho = math.sqrt(M_D*E*self.Ti)/(E*B_e)
        self.L = self.w*self.rho
        self.k_o = self.a/(8*self.L*math.tanh(self.K))
        self.kappa = 8*self.K/(B_e*self.a**2)
        self.lam = B_e*self.a*math.tanh(self.K)*self.L
        self.Omega = -self.eta*self.kappa*self.Ti
        self.Omega_e = self.Omega+self.kappa*self.T_tot
        self.s_psi = self.a/(4*self.rho)*math.log(math.cosh(self.K))/self.K

    # ---- profile functions
    def F(self, x):
        K, ko = self.K, self.k_o
        ax = np.abs(x)
        inner = logcosh(K*ax)/K
        outer = logcosh(K)/K+(logcosh(K+ko*np.maximum(ax-1, 0.))-logcosh(K))/ko
        return np.where(ax <= 1, inner, outer)

    def F1(self, x):
        K, ko = self.K, self.k_o
        ax = np.abs(x)
        return np.sign(x)*np.where(ax <= 1, np.tanh(K*ax), np.tanh(K+ko*np.maximum(ax-1, 0.)))

    def F2(self, x):
        K, ko = self.K, self.k_o
        ax = np.abs(x)
        return np.where(ax <= 1, K*sech2(K*ax), ko*sech2(K+ko*np.maximum(ax-1, 0.)))

    def h(self, z):
        return 1-(np.abs(z)/self.c)**self.j

    def dh(self, z):
        return -self.j*np.abs(z)**(self.j-1)*np.sign(z)/self.c**self.j

    def Bv(self, z):
        return self.B_e*(1+self.b*smooth((np.abs(z)-Z_ENDCOIL)/ENDCOIL_W))

    def dBv(self, z):
        return self.B_e*self.b*dsmooth((np.abs(z)-Z_ENDCOIL)/ENDCOIL_W)*np.sign(z)/ENDCOIL_W

    def _diffs(self, r, z):
        """(F(u) - F(-h))/delta and (F'(u) - F'(-h))/delta, delta = 2 r^2/a^2, with series for small delta."""
        h = self.h(z)
        delta = 2*r*r/self.a**2
        u = delta-h
        small = delta < 1e-6
        dsafe = np.where(small, 1., delta)
        mid = -h+delta/2
        q0 = np.where(small, self.F1(-h)+self.F2(mid)*delta/2, (self.F(u)-self.F(-h))/dsafe)
        q1 = np.where(small, self.F2(mid), (self.F1(u)-self.F1(-h))/dsafe)
        return h, u, delta, q0, q1

    def psi(self, r, z):
        r, z = np.broadcast_arrays(np.asarray(r, float), np.asarray(z, float))
        h, u, delta, q0, _ = self._diffs(r, z)
        return self.Bv(z)*self.a**2*q0*delta/4

    def field(self, r, z):
        """(B_r, B_z) [T]."""
        r, z = np.broadcast_arrays(np.asarray(r, float), np.asarray(z, float))
        h, u, delta, q0, q1 = self._diffs(r, z)
        Bv = self.Bv(z)
        # psi/r and dF/r, each = (.../delta) * 2 r / a^2
        psi_r = Bv*self.a**2*q0/4*(2*r/self.a**2)
        dF_r = q1*(2*r/self.a**2)
        dzpsi_r = self.dBv(z)/Bv*psi_r-Bv*self.a**2*self.dh(z)*dF_r/4
        return -dzpsi_r, Bv*self.F1(u)

    def density(self, r, z):
        p = self.psi(r, z)
        ns = self.n_m/math.cosh(self.K)**2
        return np.where(p <= 0, ns*np.exp(-self.kappa*np.minimum(p, 0.)), ns*np.exp(-np.maximum(p, 0.)/self.lam))

    def Te_of(self, r, z):
        p = self.psi(r, z)
        return np.where(p <= 0, self.Te, self.Te*(1-(1-self.g)*smooth(np.maximum(p, 0.)/self.lam)))

    def psit(self, p):
        return np.where(p <= 0, p, self.lam*np.tanh(np.maximum(p, 0.)/self.lam))

    def dpsit(self, p):
        return np.where(p <= 0, 1., 1/np.cosh(np.maximum(p, 0.)/self.lam)**2)

    def end_ramp(self, z):
        return smooth((np.abs(z)-self.c)/(self.Z-self.c))

    def phi(self, r, z):
        r, z = np.broadcast_arrays(np.asarray(r, float), np.asarray(z, float))
        p = self.psi(r, z)
        return ((1-self.eta)*self.kappa*self.Ti*self.psit(p)+M_D*self.Omega**2*r*r/(2*E)
                + self.d*self.Ti*self.end_ramp(z))

    def efield(self, r, z):
        """(E_r, E_z) [V/m] = -grad Phi, analytic."""
        r, z = np.broadcast_arrays(np.asarray(r, float), np.asarray(z, float))
        p = self.psi(r, z)
        Br, Bz = self.field(r, z)
        g = (1-self.eta)*self.kappa*self.Ti*self.dpsit(p)
        Er = -(g*r*Bz+M_D*self.Omega**2*r/E)
        Ez = -(g*(-r*Br)+self.d*self.Ti*dsmooth((np.abs(z)-self.c)/(self.Z-self.c))*np.sign(z)/(self.Z-self.c))
        return Er, Ez

    def drifts(self, r, z):
        """(Omega_i, Omega_e) rad/s: rigid inside, both tapered by exp(-psi/lam) outside."""
        p = self.psi(r, z)
        taper = np.where(p <= 0, 1., np.exp(-np.maximum(p, 0.)/self.lam))
        return self.Omega*taper, self.Omega_e*taper

    # ---- quadratures
    def core_integral(self, nz, nt):
        """Int_{psi<0} (n/n_m) dV, with r^2 = a^2 h t; depends on B_v/B_e only."""
        xz, wz = np.polynomial.legendre.leggauss(nz)
        xt, wt = np.polynomial.legendre.leggauss(nt)
        z = self.c*xz
        t = (xt+1)/2
        Z, T = np.meshgrid(z, t, indexing="ij")
        h = self.h(Z)
        u = h*(2*T-1)
        kpsi = 2*self.K*(self.Bv(Z)/self.B_e)*(self.F(u)-self.F(-h))
        f = np.exp(-kpsi)/math.cosh(self.K)**2
        return float(np.einsum("i,j,ij->", wz*self.c, wt/2, math.pi*self.a**2*h*f))

    def core_volume(self, nz):
        xz, wz = np.polynomial.legendre.leggauss(nz)
        return float(np.sum(wz*self.c*math.pi*self.a**2*self.h(self.c*xz)))

    def midplane_means(self, nr):
        """Midplane area means over r < a: beta = <n e T_tot>/(B_e^2/2mu0) and <n>."""
        xr, wr = np.polynomial.legendre.leggauss(nr)
        r2 = self.a**2*(xr+1)/2
        r = np.sqrt(r2)
        n = self.density(r, 0*r)
        mean_n = float(np.sum(wr/2*n))
        return mean_n*E*self.T_tot/(self.B_e**2/(2*MU0)), mean_n


# ---------------------------------------------------------------- stage 1 checks
def fd_checks(eq: Equilibrium, rng):
    """Independent central differences: div B, curl E, Jphi residual, substitution, GS departure."""
    a, c, Z = eq.a, eq.c, eq.Z
    hstep = 1e-5*a
    pts = []
    while len(pts) < 4000:
        r = rng.uniform(0.02*a, R_WALL*0.98)
        z = rng.uniform(-0.98*Z, 0.98*Z)
        # away from joins: psi = 0, |u| = 1, end-coil ramp ends, z = +-c ramp start, SOL taper end
        p = float(eq.psi(r, z))
        u = 2*r*r/a**2-float(eq.h(z))
        joins = [abs(p)/(eq.B_e*a*a), abs(abs(u)-1), abs(abs(z)-Z_ENDCOIL)/a, abs(abs(z)-Z_ENDCOIL-ENDCOIL_W)/a,
                 abs(abs(z)-c)/a, abs(p-eq.lam)/(eq.B_e*a*a)]
        if min(joins) > 2e-3:
            pts.append((r, z))
    r, z = np.array(pts).T

    def br_bz(rr, zz):
        return eq.field(rr, zz)

    Br_p, _ = br_bz(r+hstep, z)
    Br_m, _ = br_bz(r-hstep, z)
    _, Bz_p = br_bz(r, z+hstep)
    _, Bz_m = br_bz(r, z-hstep)
    divB = ((r+hstep)*Br_p-(r-hstep)*Br_m)/(2*hstep*r)+(Bz_p-Bz_m)/(2*hstep)
    Er_zp, _ = eq.efield(r, z+hstep)
    Er_zm, _ = eq.efield(r, z-hstep)
    _, Ez_rp = eq.efield(r+hstep, z)
    _, Ez_rm = eq.efield(r-hstep, z)
    curlE = (Er_zp-Er_zm)/(2*hstep)-(Ez_rp-Ez_rm)/(2*hstep)
    # B from psi by differences (independent of the analytic derivative)
    Br_fd = -(eq.psi(r, z+hstep)-eq.psi(r, z-hstep))/(2*hstep*r)
    Bz_fd = (eq.psi(r+hstep, z)-eq.psi(r-hstep, z))/(2*hstep*r)
    Br, Bz = eq.field(r, z)
    Bderiv = np.max(np.hypot(Br_fd-Br, Bz_fd-Bz))/eq.B_e
    Er_fd = -(eq.phi(r+hstep, z)-eq.phi(r-hstep, z))/(2*hstep)
    Ez_fd = -(eq.phi(r, z+hstep)-eq.phi(r, z-hstep))/(2*hstep)
    Er, Ez = eq.efield(r, z)
    Ederiv = np.max(np.hypot(Er_fd-Er, Ez_fd-Ez))*a/eq.Ti
    # J_phi from curl B vs e n (V_i - V_e)
    _, Bz_rp = br_bz(r+hstep, z)
    _, Bz_rm = br_bz(r-hstep, z)
    Br_zp, _ = br_bz(r, z+hstep)
    Br_zm, _ = br_bz(r, z-hstep)
    J = ((Br_zp-Br_zm)-(Bz_rp-Bz_rm))/(2*hstep*MU0)
    n = eq.density(r, z)
    Oi, Oe = eq.drifts(r, z)
    Jk = E*n*(Oi-Oe)*r
    p = eq.psi(r, z)
    core = p < 0
    Jscale = 4*eq.B_e*eq.K/(MU0*a*a)*a
    res = np.abs(J-Jk)/Jscale
    near_mid = np.abs(z) < 0.05*c
    # substitution: inside, n/n_s = exp(-(e Phi - e Omega psi - m Omega^2 r^2/2)/(e Ti)) (d-term zero for |z| < c)
    ns = eq.n_m/math.cosh(eq.K)**2
    inside = core & (np.abs(z) < c)
    expo = (eq.phi(r, z)-eq.Omega*p-M_D*eq.Omega**2*r*r/(2*E))/eq.Ti
    subst = np.max(np.abs(n[inside]/ns/np.exp(-expo[inside])-1)) if inside.any() else 0.
    # Grad-Shafranov: Delta* psi = mu0 r^2 kappa p inside
    d2r = (eq.psi(r+hstep, z)-2*p+eq.psi(r-hstep, z))/hstep**2
    d1r = (eq.psi(r+hstep, z)-eq.psi(r-hstep, z))/(2*hstep)
    d2z = (eq.psi(r, z+hstep)-2*p+eq.psi(r, z-hstep))/hstep**2
    dstar = d2r-d1r/r+d2z
    gs_rhs = MU0*r*r*eq.kappa*n*E*eq.T_tot
    gs = np.abs(dstar-gs_rhs)/np.maximum(np.abs(gs_rhs), 1e-300)
    return dict(n_points=int(len(r)), divB=float(np.max(np.abs(divB))*a/eq.B_e),
                curlE=float(np.max(np.abs(curlE))*a*a/eq.Ti), B_vs_psi_differences=float(Bderiv),
                E_vs_phi_differences=float(Ederiv),
                Jphi_residual_midplane_core=float(np.max(res[core & near_mid])) if (core & near_mid).any() else None,
                Jphi_residual_core_q50_q95=[float(np.quantile(res[core], q)) for q in (.5, .95)],
                Jphi_residual_sol_q50_q95=[float(np.quantile(res[~core], q)) for q in (.5, .95)],
                substitution=float(subst),
                gs_departure_core_q50_q95=[float(np.quantile(gs[core & (np.abs(z) < .8*c)], q)) for q in (.5, .95)])


def join_checks(eq: Equilibrium):
    """One-sided limits of psi, Phi and their first derivatives across each join (natural units)."""
    a = eq.a
    eps = 1e-9*a
    worst = 0.
    nat = dict(psi=eq.B_e*a*a, phi=eq.Ti, dpsi=eq.B_e*a, dphi=eq.Ti/a)
    tests = []
    for z0 in (0., 0.3*eq.c, 0.7*eq.c):
        rs = a*math.sqrt(max(eq.h(z0), 0.))      # psi = 0 surface
        r1 = a*math.sqrt((1+eq.h(z0))/2)          # u = +1
        tests += [("r", rs, z0), ("r", r1, z0)]
    for zj in (Z_ENDCOIL, Z_ENDCOIL+ENDCOIL_W, eq.c):
        if zj < eq.Z:
            tests.append(("z", 0.6*R_WALL, zj))
    for kind, x0, y0 in tests:
        vals = []
        for sgn in (-1, 1):
            if kind == "r":
                r, z = x0+sgn*eps, y0
            else:
                r, z = x0, y0+sgn*eps
            Br, Bz = eq.field(r, z)
            Er, Ez = eq.efield(r, z)
            vals.append(np.array([float(eq.psi(r, z))/nat["psi"], float(eq.phi(r, z))/nat["phi"],
                                  float(r*Bz)/nat["dpsi"], float(-r*Br)/nat["dpsi"],
                                  float(Er)/nat["dphi"], float(Ez)/nat["dphi"]]))
        jump = float(np.max(np.abs(vals[1]-vals[0])))
        tests_worst = jump
        worst = max(worst, tests_worst)
    return dict(n_joins=len(tests), max_jump=worst)


def topology(eq: Equilibrium):
    """Midplane O ring (B_z = 0 inside a) and on-axis X points (B_z(0, z) = 0) in (-Z, Z)."""
    r = np.linspace(1e-4*eq.a, R_WALL, 40001)
    _, bz = eq.field(r, 0*r)
    o_ring = r[:-1][np.sign(bz[:-1]) != np.sign(bz[1:])]
    z = np.linspace(-eq.Z, eq.Z, 80001)
    rr = 1e-6*eq.a+0*z
    _, bza = eq.field(rr, z)
    xs = z[:-1][np.sign(bza[:-1]) != np.sign(bza[1:])]
    psi_mid = eq.psi(r, 0*r)
    return dict(o_ring_r=o_ring.tolist(), o_ring_expected=eq.a/math.sqrt(2), x_points_z=xs.tolist(),
                psi_O=float(psi_mid.min()), psi_O_analytic=-eq.B_e*eq.a**2*math.log(math.cosh(eq.K))/(4*eq.K))


def pressure_closure(eq: Equilibrium):
    r = np.linspace(0, eq.a, 2001)
    _, bz = eq.field(r, 0*r)
    tot = bz*bz/(2*MU0)+eq.density(r, 0*r)*E*eq.T_tot
    return float(np.max(np.abs(tot/(eq.B_e**2/(2*MU0))-1)))


def tip_balance(eq: Equilibrium):
    z = np.linspace(0, 0.999*eq.c, 400)
    r = 1e-4*eq.a+0*z
    br, bz = eq.field(r, z)
    tot = (br*br+bz*bz)/(2*MU0)+eq.density(r, z)*E*eq.T_tot
    return dict(axis_total_over_Be_pressure_min=float(tot.min()/(eq.B_e**2/(2*MU0))),
                axis_total_over_Be_pressure_max=float(tot.max()/(eq.B_e**2/(2*MU0))))


def gamma_sat(eq: Equilibrium, nr=4000):
    """Sum over both ends of Int_0^Rw 2 pi r n(r, Z) sqrt(e T_es/(2 pi m_e)) dr, psi >= 0 only (spec 4.3 step 1)."""
    T_es = eq.g*eq.Te
    vth = math.sqrt(E*T_es/(2*math.pi*M_E))
    x, w = np.polynomial.legendre.leggauss(nr)
    r = R_WALL*(x+1)/2
    tot = 0.
    quart = []
    for zs in (eq.Z, -eq.Z):
        p = eq.psi(r, zs+0*r)
        n = np.where(p >= 0, eq.density(r, zs+0*r), 0.)
        f = 2*math.pi*r*n*vth*R_WALL/2*w
        tot += float(f.sum())
        quart.append(f)
    cum = np.cumsum(quart[0]+quart[1])
    cum /= cum[-1]
    edges = [0.]+[float(r[np.searchsorted(cum, q)]) for q in (.25, .5, .75)]+[R_WALL]
    return tot, T_es, edges


def pair_power(eq: Equilibrium, row: dict, s0row: dict):
    G_sat, T_es, edges = gamma_sat(eq)
    G = s0row["Gamma_meas"]
    us = math.log(G_sat/G)
    out = dict(Gamma_sat=G_sat, Gamma_meas=G, u_s=us, T_es=T_es, annulus_edges_m=edges,
               unphysical_charge=bool(G_sat < G), eps_req_eV=s0row["eps_req_eV"])
    e_rules = {"sheath(2+u_s)": (2+us)*T_es, "2.5": 2.5*T_es, "3.5": 3.5*T_es, "4.4": 4.4*T_es}
    out["eps_e_eV"] = e_rules
    out["P_pair_MW"] = {f"{k_i}Ti+{ke}": G*(k_i*eq.Ti+ee)*E/1e6 for k_i in (1.5, 2.5, 4) for ke, ee in e_rules.items()}
    out["P_pair_max_MW"] = max(out["P_pair_MW"].values())
    out["eps_i_required_over_Ti"] = {ke: (s0row["eps_req_eV"]-ee)/eq.Ti for ke, ee in e_rules.items()}
    return out


def stage1(s0):
    rng = np.random.default_rng(337)
    res = {}
    fails = []
    for row in ROWS:
        for case in CASES:
            lab = f"{row}/{case}"
            try:
                eq = Equilibrium(row, case, (128, 128))
                eq2 = Equilibrium(row, case, (256, 256))
            except ValueError as exc:
                res[lab] = dict(admitted=False, reason=str(exc))
                fails.append(f"{lab}: {exc}")
                continue
            V128, V256 = eq.core_volume(128), eq.core_volume(256)
            I128, I256 = eq.core_integral(128, 128), eq.core_integral(256, 256)
            beta128, nmid128 = eq.midplane_means(128)
            beta256, nmid256 = eq.midplane_means(256)
            W = 1.5*E*eq.T_tot*eq.n_m*I256
            top = topology(eq)
            fd = fd_checks(eq, rng)
            jn = join_checks(eq)
            pc = pressure_closure(eq)
            # n/n_m <= 1 throughout (grid)
            rr, zz = np.meshgrid(np.linspace(0, R_WALL, 401), np.linspace(-eq.Z, eq.Z, 801), indexing="ij")
            nmax = float(eq.density(rr, zz).max()/eq.n_m)
            nb = NEIGHBOUR[row]
            d = dict(admitted=True, j=eq.j, w=eq.w, b=eq.b, Z=eq.Z, eta=eq.eta, d=eq.d, g=eq.g,
                     K=eq.K, beta_target=eq.beta, B_e_initial=eq.B_e0, B_e=eq.B_e, B_e_256=eq2.B_e, n_m=eq.n_m,
                     c=eq.c, two_c=2*eq.c, N=eq.N, V=eq.V, rho_i=eq.rho, L=eq.L, k_o=eq.k_o, kappa=eq.kappa,
                     lam=eq.lam, Omega=eq.Omega, Omega_e=eq.Omega_e, s_psi=eq.s_psi,
                     s_table=ROWS[row]["s"], s_ratio=eq.s_psi/ROWS[row]["s"], iterations=eq.iterations,
                     volume_rel_err=rel(V256, eq.V), volume_shift=rel(V128, V256), N_shift=rel(I128, I256),
                     W_rel_err=rel(W, ROWS[row]["W"]), beta_mid=beta256, beta_shift=rel(beta128, beta256),
                     beta_rel_err=rel(beta256, eq.beta), n_mid_over_navg=nmid256/eq.n_avg,
                     pressure_closure=pc, topology=top, differences=fd, joins=jn, n_over_nm_max=nmax,
                     tips=tip_balance(eq),
                     neighbour=dict(row=nb["row"], a=eq.a/nb["a"]-1, B_e=eq.B_e/nb["B_e"]-1,
                                    two_c=2*eq.c/nb["two_c"]-1))
            d["pair_power"] = pair_power(eq, ROWS[row], s0["rows"][row])
            g = []
            if max(d["volume_rel_err"], d["W_rel_err"], d["beta_rel_err"], pc) >= .01:
                g.append("quadrature or closure >= 1%")
            if max(d["volume_shift"], d["N_shift"], d["beta_shift"], rel(eq.B_e, eq2.B_e)) >= .005:
                g.append("128->256 shift >= 0.5%")
            if len(top["o_ring_r"]) != 1 or rel(top["o_ring_r"][0], top["o_ring_expected"]) > 1e-3:
                g.append("O ring")
            if len(top["x_points_z"]) != 2 or max(abs(abs(x)-eq.c) for x in top["x_points_z"]) > 1e-3*eq.c:
                g.append("X points")
            if not (top["psi_O"] < 0 and eq.n_m > 0):
                g.append("core not finite positive")
            if abs(d["s_ratio"]-1) > .25:
                g.append("s_psi beyond 25% of tabulated s")
            if abs(d["n_mid_over_navg"]-1) > .15:
                g.append("midplane mean n beyond 15%")
            if max(abs(d["neighbour"][k]) for k in ("a", "B_e", "two_c")) > .35:
                g.append("neighbour beyond 35%")
            if fd["divB"] >= 1e-4 or fd["curlE"] >= 1e-4:
                g.append("div B or curl E >= 1e-4")
            if jn["max_jump"] >= 1e-5:
                g.append("join jump >= 1e-5")
            if fd["substitution"] > 1e-9:
                g.append("substitution check")
            if nmax > 1+1e-12:
                g.append("n/n_m > 1")
            if d["pair_power"]["unphysical_charge"]:
                g.append("Gamma_sat < measured Gamma (flag)")
            d["gate_fails"] = g
            d["gate_pass"] = not [x for x in g if "flag" not in x]
            if g:
                fails += [f"{lab}: {x}" for x in g]
            res[lab] = d
    base_ok = all(res[f"{r}/base"].get("gate_pass") for r in ROWS)
    admitted = [k for k, v in res.items() if v.get("gate_pass")]
    return dict(cases=res, fails=fails, base_pass=base_ok, admitted=admitted, pass_=base_ok)


# ================================================================ source (spec 4.2) and hard closure (spec 3.2 step 1)
CASE_INDEX = {k: i for i, k in enumerate(CASES)}
ROW_INDEX = {"H": 0, "C": 1}


def source(eq: Equilibrium, n, batch, control=False):
    """First n accepted points of one scrambled 6-D Sobol net, key (337, case, row, batch) (control: 338).

    Coordinates 1-2 uniform in r^2 and z over the enclosing cylinder r <= a, abs(z) <= c; keep psi < 0; accept at
    n/n_m with coordinate 3; coordinates 4-6 give N(V_i, e Ti/m I) with V_i = Omega r e_phi; azimuth zero."""
    from scipy.stats import norm, qmc
    key = [337 if not control else 338, CASE_INDEX[eq.case], ROW_INDEX[eq.row], int(batch)]
    sob = qmc.Sobol(d=6, scramble=True, rng=np.random.default_rng(np.random.SeedSequence(key)))
    vt = math.sqrt(E*eq.Ti/M_D)
    keep = []
    got = 0
    while got < n:
        U = sob.random(4096)
        r = eq.a*np.sqrt(U[:, 0])
        z = eq.c*(2*U[:, 1]-1)
        ok = (eq.psi(r, z) < 0) & (U[:, 2] < eq.density(r, z)/eq.n_m)
        keep.append(np.column_stack([r, z, U[:, 3:]])[ok])
        got += int(ok.sum())
    S = np.concatenate(keep)[:n]
    r, z = S[:, 0], S[:, 1]
    g = norm.ppf(np.clip(S[:, 2:], 1e-300, 1-1e-16))
    Oi, _ = eq.drifts(r, z)
    x = np.column_stack([r, 0*r, z])
    v = vt*g
    v[:, 1] += Oi*r
    return x, v


def invariants(eq: Equilibrium, x, v):
    """H = m v^2/2 + e Phi, P = m (x v_y - y v_x) + e psi."""
    r = np.hypot(x[:, 0], x[:, 1])
    H = 0.5*M_D*np.sum(v*v, 1)+E*eq.phi(r, x[:, 2])
    P = M_D*(x[:, 0]*v[:, 1]-x[:, 1]*v[:, 0])+E*eq.psi(r, x[:, 2])
    return H, P


class Closure:
    """Hard closure: H < min_r U_P at the terminal planes z = +-Z (symmetric) and H < min_z U_P at r = R_w."""

    def __init__(self, eq: Equilibrium, nr=4001, nz=4001):
        self.eq = eq
        self.r = np.linspace(R_WALL/nr, R_WALL, nr)
        self.psi_end = eq.psi(self.r, eq.Z+0*self.r)
        self.phi_end = eq.phi(self.r, eq.Z+0*self.r)
        self.z = np.linspace(-eq.Z, eq.Z, nz)
        self.psi_w = eq.psi(R_WALL+0*self.z, self.z)
        self.phi_w = eq.phi(R_WALL+0*self.z, self.z)

    def _refine(self, f, grid, vals, lo, hi):
        from scipy.optimize import minimize_scalar
        best = vals.min()
        idx = [i for i in range(len(vals)) if (i == 0 or vals[i] <= vals[i-1]) and
               (i == len(vals)-1 or vals[i] <= vals[i+1])]
        for i in idx:
            if vals[i] > best+abs(best)*1e-3+1e-30:
                continue
            a_, b_ = grid[max(i-2, 0)], grid[min(i+2, len(grid)-1)]
            res = minimize_scalar(f, bounds=(max(a_, lo), min(b_, hi)), method="bounded",
                                  options=dict(xatol=1e-12))
            best = min(best, float(res.fun), float(f(grid[i])))
        return best

    def umin(self, P):
        eq = self.eq
        Ue = (P-E*self.psi_end)**2/(2*M_D*self.r**2)+E*self.phi_end
        Uw = (P-E*self.psi_w)**2/(2*M_D*R_WALL**2)+E*self.phi_w
        fe = lambda rr: float((P-E*eq.psi(rr, eq.Z))**2/(2*M_D*rr*rr)+E*eq.phi(rr, eq.Z))
        fw = lambda zz: float((P-E*eq.psi(R_WALL, zz))**2/(2*M_D*R_WALL**2)+E*eq.phi(R_WALL, zz))
        return (self._refine(fe, self.r, Ue, self.r[0], R_WALL),
                self._refine(fw, self.z, Uw, -eq.Z, eq.Z))

    def closed(self, H, P, margin=0.01):
        out = np.zeros(len(H), bool)
        mins = np.zeros((len(H), 2))
        for i, (h, p) in enumerate(zip(H, P)):
            mins[i] = self.umin(p)
            out[i] = h < mins[i].min()-margin*E*self.eq.Ti
        return out, mins


# ================================================================ driver
def load_out():
    return json.loads(OUT.read_text(encoding="utf8")) if OUT.exists() else {}


def save_out(obj):
    tmp = OUT.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(obj, indent=1, allow_nan=False, default=float)+"\n", encoding="utf8")
    tmp.replace(OUT)
    try:
        MIRROR.mkdir(parents=True, exist_ok=True)
        (MIRROR/OUT.name).write_text(OUT.read_text(encoding="utf8"), encoding="utf8")
    except OSError:
        pass


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="01")
    args = ap.parse_args(argv)
    out = load_out()
    out.setdefault("test", "T-337")
    out.setdefault("spec", "notes/t337_ion_leakage_spec.md")
    if args.stage == "01":
        s0 = stage0()
        out["stage0"] = s0
        print("stage 0", "PASS" if s0["pass"] else "FAIL", s0["fails"], flush=True)
        for k, r in s0["rows"].items():
            print(k, {x: r[x] for x in ("Ti", "N", "P_nr", "eps_req_eV", "t_nr", "tau_ii", "A2", "tauE_p")},
                  flush=True)
        if s0["pass"]:
            s1 = stage1(s0)
            out["stage1"] = s1
            print("stage 1", "PASS" if s1["pass_"] else "FAIL", s1["fails"], flush=True)
            for k, v in s1["cases"].items():
                if v.get("admitted"):
                    print(k, dict(B_e=round(v["B_e"], 4), c=round(v["c"], 4), s_psi=round(v["s_psi"], 3),
                                  nmid=round(v["n_mid_over_navg"], 4), u_s=round(v["pair_power"]["u_s"], 3),
                                  Pmax=round(v["pair_power"]["P_pair_max_MW"], 1), fails=v["gate_fails"]),
                          flush=True)
        save_out(out)
        return 0 if s0["pass"] and out.get("stage1", {}).get("pass_") else 1
    raise SystemExit(f"unknown stage {args.stage}")


if __name__ == "__main__":
    raise SystemExit(main())
