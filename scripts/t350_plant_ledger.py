"""T-350. One plant ledger for the Council 18 "change the product" proposals (kill round batch L, clusters 02, 18, 11).

H2, A5, A7, B4, C2, C7, C10 and D3 all lean on the parked plain density tandem of T-285 (notes/t285_plain_tandem.md,
a desk estimate). This script
  1. recovers T-285's 551 / 695 / 836 MW (kappa = 0, 0.5, 1 at 90/30 keV, x = 4.5, R = 20) in desk mode;
  2. solves fuel-ion lifetimes on the sealed T-277/T-278 operator (t277_split.operator) at R_T = 20 with R_p = 20
     (coincident) and 3.07 (separated), and at Frank's R_T = 11.93, R_p = 1.83, x = 2-6: fundamental eigenvalue on
     T-278 meshes 0 and 1, first-order extrapolation as t278_map.extrapolate;
  3. minimises the two-bath external input over T_e and x at each kappa (no credit for any surplus: the ion or
     electron excess needs a sink, reported, never converted);
  4. applies each product's own ledger and mark as written in the kill-round rows (M, breeding ratio and prices
     are inputs, never credited as feasible), with a 0 and a 50 MW anchor shown separately;
  5. L 11: the ideal stage (lossless fuel return to 78 s, transparent helium) and, only if it passes, a
     bidirectional loss boundary on the same operator (per-crossing return probability, recrossings, wave work).

Ledger per machine (T-285 sections 2-5; MW; K = n V T_i; t = T_e / 30 keV; T_i 30 keV unless stated):
  d = sum_s 1/2 / tau_s,  tau_s = (lifetime in tau0_s) tau0_s (T_i/30)^1.5 (5e19/n),  tau0 D .0815 s, T .0997 s
  j = d + 2a,  S(y) = C_R(R) (n/5e19) / (j t^1.5),  C_R = S(x0) d0 G(5)/G(R),  P_e = K (T_e/T_i) j (1+y)
  f_g, P_H = .8069, .6767 x sqrt[1 - (1 - 2xT_i/3520)/R] / .902;  H = D[(3520+share) f_g - 45 P_H];
  A = D[E_pair + ((1+2x)T_i - 45) P_H];  h_e = 1.0438 x Stix electron share at E_c = 985 t keV (T-285 2.2)
  X = t228_exchange into ions (desk: its cgs approximation; full: the NRL form), Putvinski brems, capped Trubnikov
  F_e = P_e + P_brem + P_syn + X - h_e H,   F_i = K d (1+x) + A - (1-h_e) H - X
  beam N = (n/1e20) exp(xT_i/T_e), P_F = 40 (a_m/.25)^2 (N/1.6)^2 (r/6.51) ln 6.51/ln r, P_drag = 2U(1-1.5T_e/E)/tau_s,
  P = max(P_F, P_drag) absorbed, plug radiation on V2 = 4pi/3 a_m^2 r L_p, j' = j + kappa P T_i/(K E),
  F_e' = F_e + P_e' - P_e + kappa P x T_i/E + P_rad,plugs - P_drag,   P_ext = P/capture + [F_e']+ + [F_i]+.
Q = P_fus / P_ext; the anchor is priced separately in every product.

Modes (Rule W launcher, CPU slot): run.
"""
import argparse
import functools
import json
import math
import sys
import time

import numpy as np
from scipy.optimize import brentq, minimize
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigs, eigsh

from c17_batches import ROOT, MIRROR, digest, encode
import t228_exchange as tx
import t271_mirror as tm
import t275_closure as tc
import t277_split as ts
import t278_map as t8
import t283_budget as t3
import t296_species as t6
import t301_budget as t1
import zero_d_advanced_fuels as fuel

HERE = ROOT/"scripts/t350_plant_ledger.py"
OUT = ROOT/"findings/t350_plant_ledger.json"
BACKUP = MIRROR/"t350"
CKPT = BACKUP/"t350_checkpoint.json"
T278 = ROOT/"findings/t278_map.json"
T274 = ROOT/"findings/t274_ladder.json"

KEV, MEV, MU0 = fuel.KEV, fuel.MEV, 4e-7*math.pi
T_I, N0, L0, PF0 = 30., tc.N, 300., 3000.
BM, R_W, LP, E_B, R_LOC = 25., .8, 4.5, 403., 6.51
TAU0 = {"D": .0815, "T": .0997}                 # T-271 analysis, total ion density 5e19 (t293_orbits.TAU0_5E19)
F_G0, P_H0, RET0 = .8069, .6767, .902           # T-276 at 113 kV, R = 5, and its prompt ceiling (T-285 2.2)
HE_T1 = .50745/.7983                            # T-276 electron heat share at t = 1 (T-285 2.2)
KAPPAS = (0., .25, .5, 1.)
KGRID = tuple(np.round(np.arange(0., 1.0001, .05), 2))
XS = (2., 3., 113/30, 4.5, 5.25, 6.)
HOSTS = {"R20_coincident": (20., 20.), "R20_separated": (20., 3.07), "frank": (11.93, 1.83)}
DESK = {0.: 551., .5: 695., 1.: 836.}
TE_RANGE, X_RANGE = (30., 180.), (2., 6.)
ANCHORS = (0., 50.)
TAU_FUEL = 78.                                  # s, A7 / L 11 fuel-lifetime target
SPECIES = ("D", "T")

REF = tc.reference()
SV30 = fuel.bosch_hale_sv("DT", T_I)
V0 = REF["V"]
pos = t1.pos


# ---------------------------------------------------------------- shared pieces

def G(z):
    w = math.sqrt(1+1/z)
    return w*math.log((w+1)/(w-1))


def C_R(R):
    """Electron rate constant of T-285 2.1 (T-275 nonrelativistic Cohen solve), s^-1 at n = 5e19."""
    return tc.shape(REF["x0"])*REF["d0"]*G(5.)/G(R)


@functools.lru_cache(maxsize=None)
def pair_keV(T_i):
    """Reacting-pair kinetic energy and the T-283 alpha share term (keV), as t283_budget.constants at 30 keV."""
    p = tc.pair_energy_over_t(T_i)["total"]
    return p*T_i, t3.KAPPA*1.5*T_i+(1-t3.KAPPA)*(p-1.5)*T_i


@functools.lru_cache(maxsize=None)
def stix_e(T_e):
    return 1-fuel.stix_ion_fraction(3520., 985.*T_e/30.)


def h0(T_e):
    """T-285 2.2 electron share of alpha heat: Stix partition times T-276's t = 1 ratio (1.04)."""
    return stix_e(T_e)*HE_T1/stix_e(30.)


def machine(T_i=T_I, n=N0, L=L0, P_f=PF0, R=20., r=R_LOC):
    p_f = REF["fusion"]*(n/N0)**2*fuel.bosch_hale_sv("DT", T_i)/SV30
    V = P_f*1e6/p_f
    a_c = math.sqrt(V/(math.pi*L))
    a_m = a_c/math.sqrt(R)
    e_pair, share = pair_keV(T_i)
    return dict(T_i=T_i, n=n, L=L, P_f=P_f, R=R, r=r, V=V, a_c=a_c, a_m=a_m, b_c=BM/R, b_p=BM/r,
                a_p=a_m*math.sqrt(r), V2=4*math.pi/3*a_m**2*r*LP, K=n*V*T_i*KEV/1e6,
                a=P_f*1e6/(17.6*MEV*n*V), D=P_f/17600., e_pair=e_pair, share=share)


def y_of(j, T_e, m):
    rhs = C_R(m["R"])*(m["n"]/N0)/(j*(T_e/30.)**1.5)
    if rhs <= tc.shape(1e-3):
        return 1e-3
    return brentq(lambda z: tc.shape(z)-rhs, 1e-3, 120., xtol=1e-13, rtol=1e-13)


def beam(m, T_e, x, n_c=None):
    """Plug pair: density N, absorbed beam P = max(P_F, P_drag), drag, plug radiation, plug field and beta."""
    T_i, n = m["T_i"], m["n"] if n_c is None else n_c
    t = T_e/30.
    N = n/1e20*math.exp(x*T_i/T_e)
    P_F = (40*(m["a_m"]/.25)**2*(N/1.6)**2*(LP/4.5)*math.sqrt(403/E_B)*(m["r"]/6.51)
           * math.log(6.51)/math.log(m["r"]))
    U = N*1e20*m["V2"]*E_B*KEV/1e6
    drag = 2*U*(1-1.5*T_e/E_B)/(3.26*2*(.5/N)*t**1.5)
    plug = (fuel.brems_W_m3(N*1e20, 1., T_e)+fuel.sync_W_m3(N*1e20, T_e, m["b_p"], m["a_p"], R_W))*m["V2"]/1e6
    B0p = math.sqrt(m["b_p"]**2+2*MU0*1e20*KEV*N*(T_e+E_B*math.sin(math.radians(50.))**2))
    return dict(N=N, P_F=P_F, drag=drag, P=max(P_F, drag), plug_rad=plug, B0p=B0p, beta_p=1-m["b_p"]**2/B0p**2)


def electrons(m, T_e, j, kappa, P, x):
    j2 = j+kappa*P*m["T_i"]/(m["K"]*E_B)
    y2 = y_of(j2, T_e, m)
    return j2, y2, m["K"]*T_e/m["T_i"]*j2*(1+y2), kappa*P*x*m["T_i"]/E_B


def ledger(m, T_e, x, kappa, d, mode="full", h_e=None, capture=1., d_charge=None, drag_credit=1.):
    """Two-bath ledger (MW). d: fuel loss rate (s^-1); d_charge: ion charge loss for the end current (default d)."""
    T_i, K, V, n = m["T_i"], m["K"], m["V"], m["n"]
    t = T_e/30.
    j = (d if d_charge is None else d_charge)+2*m["a"]
    y = y_of(j, T_e, m)
    P_e = K*T_e/T_i*j*(1+y)
    ceil = math.sqrt(1-(1-2*x*T_i/3520.)/m["R"])
    f_g, P_H = F_G0*ceil/RET0, P_H0*ceil/RET0
    H = m["D"]*((3520.+m["share"])*f_g-45.*P_H)
    A = m["D"]*(m["e_pair"]+((1+2*x)*T_i-45.)*P_H)
    hs = h0(T_e)
    he = hs if h_e is None else h_e(hs)
    X = tx.exchange(n, T_i, T_e)[1 if mode == "desk" else 0]*V/1e6
    brem = fuel.brems_W_m3(n, 1., T_e)*V/1e6
    syn = fuel.sync_W_m3(n, T_e, m["b_c"], m["a_c"], R_W)*V/1e6
    F_e = P_e+brem+syn+X-he*H
    F_i = K*d*(1+x)+A-(1-he)*H-X
    b = beam(m, T_e, x)
    j2, y2, P_e2, climb = electrons(m, T_e, j, kappa, b["P"], x)
    F_e2 = F_e+P_e2-P_e+climb+b["plug_rad"]-drag_credit*b["drag"]
    P_inc = b["P"]/capture
    P_ext = P_inc+pos(F_e2)+pos(F_i)
    p_fast = .134e6*t**1.5*(hs/.636)*(H/486.)*(V0/V)*(N0/n)
    p_c = n*KEV*(T_i+T_e)+p_fast
    return dict(T_e=T_e, x=x, kappa=kappa, d=d, j=j, y=y, P_e=P_e, j2=j2, y2=y2, P_e2=P_e2, climb=climb, f_g=f_g,
                P_H=P_H, H=H, A=A, h_e=he, exchange=X, brems=brem, sync=syn, F_e=F_e, F_e2=F_e2, F_i=F_i,
                P_F=b["P_F"], drag=b["drag"], P_beam=b["P"], P_beam_incident=P_inc, plug_rad=b["plug_rad"],
                N=b["N"], B0p=b["B0p"], beta_p=b["beta_p"], P_ext=P_ext, sink=-min(F_e2, 0.)-min(F_i, 0.),
                Q=m["P_f"]/P_ext, beta_c=2*MU0*p_c/(m["b_c"]**2+2*MU0*p_c), p_c_MPa=p_c/1e6,
                a_m=m["a_m"], a_c=m["a_c"])


def surplus_as_fuel_loss(m, T_e, x, kappa, d, **kw):
    """Council 19 kill round L2 (T-362): the ion surplus -F_i leaves as extra axial fuel loss.  Delta d =
    -F_i / [K (1 + x)] is added once to d, hence to j and j'; ledger re-solves both electron voltages by the Cohen
    shape at the same T_e, x, kappa and beam.  Priced as the change in the end-electron exhaust P_e2."""
    r0 = ledger(m, T_e, x, kappa, d, **kw)
    dd = max(0., -r0["F_i"])/(m["K"]*(1+x))
    r1 = ledger(m, T_e, x, kappa, d+dd, **kw)
    added = r1["P_e2"]-r0["P_e2"]
    return dict(surplus_MW=max(0., -r0["F_i"]), delta_d=dd, extra_A=dd*m["n"]*m["V"]*1.602176634e-19,
                y2_old=r0["y2"], y2_new=r1["y2"], added_frozen_MW=m["K"]*T_e/m["T_i"]*dd*(1+r0["y2"]),
                added_MW=added, per_MW=added/max(-r0["F_i"], 1e-12), F_i_new=r1["F_i"],
                current_closure=abs(r1["j2"]-r0["j2"]-dd), P_ext_old=r0["P_ext"], P_ext_new=r1["P_ext"],
                absorbed_50=r1["P_ext"]+50.)

# ---------------------------------------------------------------- lifetimes

def desk_knots():
    """T-285 2.1 knots: T-278 coincident R_T = 5 lifetimes (x = 3, 4.5, 5.25, 6) and T-274 at 113 kV, seconds."""
    pts = json.loads(T278.read_bytes())["points"]
    lad = json.loads(T274.read_bytes())["checks"]
    out = {}
    for x in (3., 113/30, 4.5, 5.25, 6.):
        if x == 113/30:
            out[x] = {s: lad[s]["over_cohen"]["gpu_sqrt_h"]*REF["tau"][i] for i, s in enumerate(SPECIES)}
        else:
            out[x] = {s: pts[t8.pid(x, 5., 5.)][s]["lifetime"]*TAU0[s] for s in SPECIES}
    return out


@functools.lru_cache(maxsize=None)
def _desk_table(R):
    kn = desk_knots()
    xs = sorted(kn)
    g = {s: tm.cohen(s, R, 1.)/tm.cohen(s, 5., 1.) for s in SPECIES}
    return xs, [math.log(sum(.5/(kn[x][s]*g[s]) for s in SPECIES)) for x in xs]


def desk_d(x, R=20.):
    """T-285 2.1: d log-interpolated between knots, G-scaled to R; end segments extended."""
    xs, ld = _desk_table(R)
    i = max(0, min(len(xs)-2, sum(1 for v in xs if v <= x)-1))
    return math.exp(ld[i]+(ld[i+1]-ld[i])*(x-xs[i])/(xs[i+1]-xs[i]))


def eig_lifetime(species, rt, rp, x, mesh):
    K, v, lost = ts.operator((species, rt, x), mesh, rp)
    lam = eigsh(K, k=1, sigma=0, which="LM", return_eigenvectors=False)[0]
    return 1/float(lam), float(lost), int(v.size)


def solve_host(rt, rp, xs=XS):
    """Meshes 0, 1, 2 of T-278; lifetime extrapolated from meshes 1-2 (T-278 used 0-1, kept as lifetime_01)."""
    out = {s: dict(mesh=[], lifetime=[], lifetime_01=[]) for s in SPECIES}
    for s in SPECIES:
        for x in xs:
            taus = [eig_lifetime(s, rt, rp, x, mesh)[0] for mesh in t8.MESHES[:3]]
            out[s]["mesh"].append(taus)
            out[s]["lifetime"].append(t8.extrapolate(taus[1:]))
            out[s]["lifetime_01"].append(t8.extrapolate(taus[:2]))
    out["x"] = list(xs)
    return out


def tau_s(host, s, x, T_i=T_I, n=N0):
    """Lifetime in seconds: log-linear in x between solved knots, clocks scaled by T_i^1.5 / n."""
    lt = np.log(host[s]["lifetime"])
    return float(np.exp(np.interp(x, host["x"], lt)))*TAU0[s]*(T_i/30.)**1.5*(N0/n)


def d_host(host, x, T_i=T_I, n=N0, cap=None):
    return sum(.5/(tau_s(host, s, x, T_i, n) if cap is None else max(cap, tau_s(host, s, x, T_i, n)))
               for s in SPECIES)


# ---------------------------------------------------------------- optimiser

def best(fun, T_rng=TE_RANGE, x_rng=X_RANGE, dT=2.5, dx=.1):
    """Minimise fun(T_e, x) on a grid, then Nelder-Mead inside the box. fun returns (objective, row)."""
    Ts = np.arange(T_rng[0], T_rng[1]+1e-9, dT)
    xs = np.arange(x_rng[0], x_rng[1]+1e-9, dx)
    vals = np.array([[fun(T, x)[0] for x in xs] for T in Ts])
    i, k = np.unravel_index(int(np.nanargmin(vals)), vals.shape)

    def f(v):
        T, x = v
        if not (T_rng[0] <= T <= T_rng[1] and x_rng[0] <= x <= x_rng[1]):
            return 1e12
        return fun(T, x)[0]
    r = minimize(f, x0=[Ts[i], xs[k]], method="Nelder-Mead",
                 options=dict(xatol=1e-4, fatol=1e-7, initial_simplex=[[Ts[i], xs[k]], [Ts[i]+dT, xs[k]],
                                                                       [Ts[i], xs[k]+dx]]))
    v = r.x if r.fun <= vals[i, k] else (Ts[i], xs[k])
    obj, row = fun(*v)
    return dict(row, objective=obj, at_edge=bool(abs(v[0]-T_rng[0]) < 1e-3 or abs(v[0]-T_rng[1]) < 1e-3
                                                or abs(v[1]-x_rng[0]) < 1e-3 or abs(v[1]-x_rng[1]) < 1e-3))


def min_input(m, dfun, kappa, **kw):
    def fun(T, x):
        r = ledger(m, T, x, kappa, dfun(x), **kw)
        return r["P_ext"], r
    return best(fun)


KEEP = ("T_e", "x", "kappa", "P_ext", "Q", "P_beam", "P_e2", "climb", "F_e2", "F_i", "sink", "h_e", "exchange",
        "brems", "sync", "plug_rad", "drag", "d", "y2", "f_g", "beta_c", "beta_p", "B0p", "a_m", "objective",
        "at_edge")


def keep(r, extra=()):
    return {k: (float(r[k]) if isinstance(r[k], (float, np.floating, int)) and not isinstance(r[k], bool) else r[k])
            for k in KEEP+tuple(extra) if k in r}


# ---------------------------------------------------------------- products (kill-round row "L 02 products")

def h2_b4_pmax(M, P_f=PF0):
    """Both marks reduce to bought/gross <= .25 (H2: export/bought > 3) with eta_t .40, eta_aux .50:
    .4[(.2+.8M) P_f + P] >= 4 (P/.5)  ->  P <= (.2+.8M) P_f / 19."""
    return (.2+.8*M)*P_f/19.


def m_needed(P_abs, P_f=PF0):
    return (19.*P_abs/P_f-.2)/.8


def a5(r, anchor, P_f=PF0):
    """Seat A prices: beam 25 %, other absorbed heating 40 %, 150 MW auxiliaries; steam = .9 of neutron heat
    + .35 of the remaining fusion and absorbed heating."""
    P_abs = r["P_ext"]+anchor
    bought = r["P_beam_incident"]/.25+(P_abs-r["P_beam_incident"])/.40+150.
    steam = .9*.8*P_f+.35*(.2*P_f+P_abs)
    return steam/bought, steam, bought


def d3(P_abs, P_f=PF0):
    """Seat D prices: thermal .8 P_f x 1.2 + .2 P_f + P_abs at 35 %, recirculation P_abs / .4."""
    gross = .35*(.8*P_f*1.2+.2*P_f+P_abs)
    return dict(gross_MWe=gross, recirc_MWe=P_abs/.4, net_import_MWe=P_abs/.4-gross)


def tritium_kg_y(P_f, per_reaction=1., avail=1., e_mev=17.6):
    return P_f*1e6/(e_mev*MEV)*per_reaction*3.01605*1.66054e-27*3.15576e7*avail


def crossing(curve, ok):
    """Largest kappa on the grid curve [(kappa, value)] at which ok(value) holds, linear between grid points."""
    ks, vs = zip(*curve)
    good = [ok(v) for v in vs]
    if not good[0]:
        return None
    if all(good):
        return 1.
    i = good.index(False)
    f = lambda k: float(np.interp(k, ks, vs))
    return float(_bisect(lambda k: ok(f(k)), ks[i-1], ks[i]))


def _bisect(ok, lo, hi, n=40):
    for _ in range(n):
        mid = .5*(lo+hi)
        lo, hi = (mid, hi) if ok(mid) else (lo, mid)
    return lo


# ---------------------------------------------------------------- C7 (50 m, 350 MW, Frank R, R_p)

def n_at_beta(T_i, T_e, x, L, P_f, R, r, beta=.6):
    """Density at which beta_c (thermal + T-285 fast-alpha proxy, both linear in n at fixed P_f) equals beta."""
    m = machine(T_i, N0, L, P_f, R, r)
    ceil = math.sqrt(1-(1-2*x*T_i/3520.)/R)
    H = m["D"]*((3520.+m["share"])*F_G0*ceil/RET0-45.*P_H0*ceil/RET0)
    per_n = KEV*(T_i+T_e)+.134e6*(T_e/30.)**1.5*(h0(T_e)/.636)*(H/486.)*(V0/m["V"])/N0
    p_max = beta/(1-beta)*m["b_c"]**2/(2*MU0)
    return p_max/per_n


def c7_point(host, T_i, kappa, beta=.6, a_max=.35, L=50., P_f=350.):
    R, rp = HOSTS["frank"]
    r = R/rp

    def fun(T, x):
        n = n_at_beta(T_i, T, x, L, P_f, R, r, beta)
        m = machine(T_i, n, L, P_f, R, r)
        row = ledger(m, T, x, kappa, d_host(host, x, T_i, n))
        row.update(n=n, T_i=T_i)
        return row["P_ext"]+(1e5*(m["a_m"]-a_max) if m["a_m"] > a_max else 0.), row
    return best(fun, dT=5., dx=.2)


# ---------------------------------------------------------------- C10 (pure D-D, 50 m, 25 T)

E_DD = dict(T=1010., p=3020., He3=820., alpha=3500.)


def dd_ledger(m, T_e, x, kappa, d, f_if=0., beam_on=True):
    """Pure-D plain tandem (MW): DDp -> T + p, DDn -> He3 + n, T removed on thermalisation (option c), a fraction
    f_if of the tritons burns in flight (17.6 MeV, alpha 3.5 MeV charged). Prompt-ceiling retention only."""
    T_i, n, V, K = m["T_i"], m["n"], m["V"], m["K"]
    sp, sn = fuel.bosch_hale_sv("DDp", T_i)*1e-6, fuel.bosch_hale_sv("DDn", T_i)*1e-6
    Rp, Rn = .5*n*n*sp*V, .5*n*n*sn*V
    P_fus = (Rp*(1.01+3.02)+Rn*(.82+2.45)+f_if*Rp*17.59)*MEV/1e6
    prods = [("T", 3.016, 1, Rp*(1-f_if)), ("p", 1.00728, 1, Rp), ("He3", 3.016, 2, Rn), ("alpha", 4.0026, 2, f_if*Rp)]
    Ec = lambda A: fuel.critical_energy_keV(A, T_e, [(n, 1., 2.01355)], n)
    He = Hi = debit = 0.
    for name, A, Z, rate in prods:
        E0 = E_DD[name]
        ret = math.sqrt(max(0., 1-(1-min(1., Z*x*T_i/E0))/m["R"]))
        w = rate*E0*ret*KEV/1e6
        fe = 1-fuel.stix_ion_fraction(E0, Ec(A))
        He += w*fe
        Hi += w*(1-fe)
        exit_keV = 1.5*T_i if name == "T" else (1+Z*x)*T_i
        debit += rate*ret*exit_keV*KEV/1e6
    debit += (Rp+Rn)*pair_keV(T_i)[0]*KEV/1e6
    a = 2*(Rp+Rn)/(n*V)
    j = d+a
    y = y_of(j, T_e, m)
    P_e = K*T_e/T_i*j*(1+y)
    X = 1.2*tx.exchange(n, T_i, T_e)[0]*V/1e6
    brem = fuel.brems_W_m3(n, 1., T_e)*V/1e6
    syn = fuel.sync_W_m3(n, T_e, m["b_c"], m["a_c"], R_W)*V/1e6
    F_e = P_e+brem+syn+X-He
    F_i = K*d*(1+x)+debit-Hi-X
    if beam_on:
        b = beam(m, T_e, x)
        j2, y2, P_e2, climb = electrons(m, T_e, j, kappa, b["P"], x)
        F_e2 = F_e+P_e2-P_e+climb+b["plug_rad"]-b["drag"]
        P_b = b["P"]
    else:
        F_e2, P_b = F_e, 0.
    P_ext = P_b+pos(F_e2)+pos(F_i)
    pooled = max(1e-9, P_b+F_e2+F_i)
    return dict(T_e=T_e, x=x, T_i=T_i, n=n, P_fus=P_fus, P_ext=P_ext, Q_DD=P_fus/P_ext, Q_DD_pooled=P_fus/pooled,
                P_beam=P_b, F_e2=F_e2, F_i=F_i, charged_e=He, charged_i=Hi, brems=brem, sync=syn, P_e=P_e,
                branch_p=Rp/(Rp+Rn), reactions_per_s=Rp+Rn, d=d)


def dd_machine(T_i, n, L=50., a_c=.86, R=20., r=R_LOC):
    V = math.pi*a_c**2*L
    a_m = a_c/math.sqrt(R)
    return dict(T_i=T_i, n=n, L=L, P_f=0., R=R, r=r, V=V, a_c=a_c, a_m=a_m, b_c=BM/R, b_p=BM/r,
                a_p=a_m*math.sqrt(r), V2=4*math.pi/3*a_m**2*r*LP, K=n*V*T_i*KEV/1e6)


def c10_point(host, T_i, kappa, f_if=0., beta=.6, beam_on=True, pooled=False, x_fixed=None):
    R = 20.
    b_c = BM/R
    p_max = beta/(1-beta)*b_c**2/(2*MU0)
    key = "Q_DD_pooled" if pooled else "Q_DD"

    def fun(T, x):
        x = x if x_fixed is None else x_fixed
        n = p_max/(KEV*(T_i+T))
        m = dd_machine(T_i, n)
        tau = tau_s(host, "D", x, T_i, n)
        row = dd_ledger(m, T, x, kappa, 1/tau, f_if, beam_on)
        return -row[key], row
    return best(fun, dT=5., dx=.2)


def c10_mark():
    """Q x (net T per reaction) at which the electricity cost of tritium is 12 M USD/kg (seat C: 50 USD/MWh,
    eta_aux .5, 3.65 MeV per D-D reaction)."""
    usd_per_J = 50./3.6e9
    kg_per_reaction = 3.01605*1.66054e-27
    return usd_per_J*3.65*MEV/(.5*kg_per_reaction)/12e6


def net_t(branch_p, rec, y_blanket, f_if):
    return branch_p*(1-f_if)*rec+y_blanket*((1-branch_p)+branch_p*f_if)


# ---------------------------------------------------------------- L 11 bidirectional boundary

def return_operator(species, rt, rp, x, mesh, rho, q):
    """t277_split.operator with a fraction rho of each boundary face's outflow returned at the same speed with
    v_par -> q v_par (wave-frame energy conserved at u_ph = 0). Returns the symmetric-variable generator A
    (decay matrix, non-symmetric for rho > 0), sqrt(mass) v, per-face data for rates and work."""
    nu, nm, limit, _ = mesh
    du, dm = limit/nu, 1/nm
    u, mu = (np.arange(nu)+.5)*du, (np.arange(nm)+.5)*dm
    alive = ~ts.lost_mask(u, mu, rt, rp, x)
    mass = np.broadcast_to((u*u*np.exp(-u*u))[:, None], alive.shape).copy()
    v = np.sqrt(mass[alive])
    ids = np.full(alive.shape, -1, dtype=int)
    ids[alive] = np.arange(v.size)
    uf, mf = u[:-1]+du/2, mu[:-1]+dm/2
    g = uf**2*np.exp(-uf**2)*tm.diffusion(uf, species)[0]/(2*du**2)
    h = np.exp(-u*u)*tm.diffusion(u, species)[1]/(2*dm**2)
    a = np.r_[ids[:-1].ravel(), ids[:, :-1].ravel()]
    b = np.r_[ids[1:].ravel(), ids[:, 1:].ravel()]
    f = np.r_[np.repeat(g, nm), np.outer(h, 1-mf**2).ravel()]
    both = (a >= 0) & (b >= 0)
    i, j = a[both], b[both]
    off = -f[both]/(v[i]*v[j])
    diag = sum(np.bincount(k[k >= 0], weights=f[k >= 0], minlength=v.size) for k in (a, b))/v**2
    sink = (a >= 0) ^ (b >= 0)
    src = np.where(a[sink] >= 0, a[sink], b[sink])
    fs = f[sink]
    iu, im = np.divmod(np.flatnonzero(alive.ravel())[src], nm)
    upar = u[iu]*mu[im]
    tgt = ids[iu, np.minimum((q*mu[im]/dm).astype(int), nm-1)]
    ok = tgt >= 0
    ix = np.arange(v.size)
    rows = np.r_[ix, i, j, tgt[ok]]
    cols = np.r_[ix, j, i, src[ok]]
    vals = np.r_[diag, off, off, -rho*fs[ok]/(v[tgt[ok]]*v[src[ok]])]
    A = coo_matrix((vals, (rows, cols)), shape=(v.size, v.size)).tocsc()
    return A, v, dict(src=src, fs=fs, ok=ok, upar=upar)


def bidir(species, rt, rp, x, mesh, rho, q):
    A, v, fc = return_operator(species, rt, rp, x, mesh, rho, q)
    if rho == 0.:
        lam, vec = eigsh(A, k=1, sigma=0, which="LM")
    else:
        lam, vec = eigs(A, k=1, sigma=-1e-7, which="LM")
    lam, y = float(np.real(lam[0])), np.real(vec[:, 0])
    y = y if y.sum() > 0 else -y
    gsrc = y[fc["src"]]/v[fc["src"]]
    pop = float(v @ y)
    out_rate = float(fc["fs"] @ gsrc)/pop
    ret = fc["ok"]*fc["fs"]*gsrc*rho
    ret_rate = float(ret.sum())/pop
    # Energy per return over T_i per unit inward phase speed u_ph = v_ph / sqrt(2T/m): Delta E = m v_ph Delta v_par.
    # q < 1: pitch kick into the trapped region keeping the outward sense, v_par -> q v_par, factor (1 - q);
    # q = 1: specular reversal v_par -> -v_par (same cell in the abs(mu) mesh), factor 2.
    fac = 2. if q == 1. else 1-q
    work = float((ret*2*fac*fc["upar"]).sum()/ret.sum()) if ret.sum() > 0 else 0.
    return dict(lifetime_tau0=1/lam if lam > 0 else math.inf, out_rate=out_rate, return_rate=ret_rate,
                lam=lam, work_per_return_per_uph=work)


def rho_needed(species, rt, rp, x, q, target_tau0, mesh):
    f = lambda r: math.log(bidir(species, rt, rp, x, mesh, r, q)["lifetime_tau0"]/target_tau0)
    if f(0.) >= 0:
        return 0.
    hi = 1-1e-9
    if f(hi) < 0:
        return None
    return brentq(f, 0., hi, xtol=1e-6, rtol=1e-8)


# ---------------------------------------------------------------- stages

def gates(hosts):
    g = {}
    c = t3.constants()
    m = machine()
    g["t283_constants"] = dict(D=m["D"]/c["D"]-1, share=m["share"]-c["share"], e_pair=m["e_pair"]-c["e_pair"],
                               a=m["a"]/c["a"]-1, share_keV=m["share"], e_pair_keV=m["e_pair"], K_MJ=m["K"],
                               V_m3=m["V"], a_per_s=m["a"])
    c6 = dict(ref=REF)
    g["t296_exchange"] = max(abs(tx.exchange(N0, T_I, T)[0]*V0/1e6+t6.exchange_MW(c6, T)) for T in (45., 90., 120.))
    g["C_R"] = {str(R): C_R(R) for R in (5., 10., 20.)}
    g["desk_d"] = {str(R): {f"{x:.4g}": desk_d(x, R) for x in (3., 113/30, 4.5, 5.25, 6., 2.)} for R in (5., 10., 20.)}
    rows = {}
    for k in DESK:
        r = ledger(m, 90., 4.5, k, desk_d(4.5), mode="desk")
        rows[str(k)] = dict(P_ext=r["P_ext"], target=DESK[k], rel=r["P_ext"]/DESK[k]-1, j2=r["j2"], y2=r["y2"],
                            P_e2=r["P_e2"], climb=r["climb"], Q=r["Q"], ion_surplus_converted=r["P_ext"]+r["F_i"])
    r = ledger(m, 90., 4.5, 0., desk_d(4.5), mode="desk")
    g["desk_chain"] = {k: float(r[k]) for k in ("d", "j", "y", "P_e", "exchange", "H", "A", "h_e", "brems", "sync",
                                                "F_e", "F_i", "P_F", "drag", "plug_rad", "beta_c", "beta_p", "B0p",
                                                "f_g", "P_H", "N")}
    g["desk_rows"] = rows
    g["desk_ok"] = all(abs(v["rel"]) <= .03 for v in rows.values())
    rr = ledger(m, 90., 4.5, .25, desk_d(4.5), mode="desk", h_e=lambda hs: .80)
    g["receiver_desk_365"] = dict(P_ext=rr["P_ext"], linear=551+288*.25-526*(.80-.31))
    # eigenvalue lifetimes against stored T-278 points
    pts = json.loads(T278.read_bytes())["points"]
    worst = 0.
    for (x, rp, rt) in ((4.5, 5., 5.), (113/30, .3, 20.), (5.25, .3, 20.)):
        for s in SPECIES:
            taus = [eig_lifetime(s, rt, rp, x, mesh)[0] for mesh in t8.MESHES[:2]]
            worst = max(worst, abs(t8.extrapolate(taus)/pts[t8.pid(x, rp, rt)][s]["lifetime"]-1))
    g["eigen_vs_t278"] = worst
    # bidirectional operator: rho = 0 equals the sealed operator; full same-cell return closes the box
    mesh = t8.MESHES[0]
    K, _, _ = ts.operator(("D", 20., 2.), mesh, 20.)
    A, _, _ = return_operator("D", 20., 20., 2., mesh, 0., 1.)
    g["return_rho0"] = float(abs(K-A).max()/abs(K).max())
    g["return_closed_lambda"] = bidir("D", 20., 20., 2., mesh, 1., 1.)["lam"]
    g["mesh_change_1_to_2"] = {h: max(abs(mm[2]/mm[1]-1) for s in SPECIES for mm in hosts[h][s]["mesh"])
                               for h in hosts}
    g["extrapolation_01_vs_12"] = {h: max(abs(a/b-1) for s in SPECIES for a, b in
                                          zip(hosts[h][s]["lifetime_01"], hosts[h][s]["lifetime"])) for h in hosts}
    # hand numbers of the verdict rows (U)
    g["hand"] = dict(H2_Q_at_M8=PF0/h2_b4_pmax(8.), B4_Pmax_M6=h2_b4_pmax(6.),
                     A5_seat=(.9*.8*PF0+.35*(.2*PF0+807.))/(155/.25+652/.4+150.),
                     D3_Q_neutral=PF0/brentq(lambda P: d3(P)["net_import_MWe"], 1., 3000.),
                     D3_kg_y=tritium_kg_y(PF0, .3, .7),
                     C7_Q_at_22pct=350./brentq(lambda P: 2*P/(.4*((.2+.8*10)*350+P))-.22, 1., 1000.),
                     C10_mark=c10_mark(), C10_seat_kg_y=tritium_kg_y(25., 1., 1., 3.65),
                     L11_rho_desk=1-1/(TAU_FUEL*desk_d(2.)), L11_d_desk=desk_d(2.))
    g["ok"] = bool(g["desk_ok"] and g["t296_exchange"] < 1e-9 and g["eigen_vs_t278"] < 2e-3
                   and g["return_rho0"] < 1e-12 and abs(g["return_closed_lambda"]) < 1e-9
                   and abs(g["t283_constants"]["D"]) < 1e-12 and abs(g["t283_constants"]["share"]) < 1e-9)
    return g


def sweep(hosts):
    m = machine()
    dfun = {"desk_full": lambda x: desk_d(x),
            "R20_coincident": lambda x: d_host(hosts["R20_coincident"], x),
            "R20_separated": lambda x: d_host(hosts["R20_separated"], x)}
    out = {}
    for name, df in dfun.items():
        out[name] = {f"{k:g}": keep(min_input(m, df, k), ("j2",)) for k in KGRID}
    out["capture_0.8_coincident"] = {f"{k:g}": keep(min_input(m, dfun["R20_coincident"], k, capture=.8))
                                     for k in KAPPAS}
    out["no_drag_credit_coincident"] = {f"{k:g}": keep(min_input(m, dfun["R20_coincident"], k, drag_credit=0.))
                                        for k in KAPPAS}
    out["at_90_4.5"] = {name: {f"{k:g}": keep(ledger(m, 90., 4.5, k, df(4.5))) for k in KAPPAS}
                        for name, df in dfun.items()}
    return out


def a5_curve(hosts, host, anchor):
    m = machine()
    df = lambda x: d_host(hosts[host], x)
    cur = []
    for k in KGRID[::2]:
        def fun(T, x):
            r = ledger(m, T, x, k, df(x))
            return -a5(r, anchor)[0], r
        r = best(fun)
        ratio, steam, bought = a5(r, anchor)
        cur.append(dict(kappa=float(k), ratio=ratio, steam=steam, bought=bought, T_e=r["T_e"], x=r["x"],
                        P_ext=r["P_ext"]))
    return cur


def products(sw, hosts):
    out = {}
    for host in ("R20_coincident", "R20_separated"):
        curve = [(float(k), sw[host][f"{k:g}"]["P_ext"]) for k in KGRID]
        P = dict(curve)
        res = {}
        for anchor in ANCHORS:
            a = f"anchor_{anchor:g}"
            H2 = h2_b4_pmax(8.)-anchor
            B4 = h2_b4_pmax(6.)-anchor
            res[a] = dict(
                H2=dict(P_ext_max=H2, kappa_needed=crossing(curve, lambda p: p < H2),
                        at={f"{k:g}": dict(P_abs=P[k]+anchor, M_needed=m_needed(P[k]+anchor),
                                           export_over_bought_M8=(.4*((.2+.8*8)*PF0+P[k]+anchor)-2*(P[k]+anchor))
                                           / (2*(P[k]+anchor))) for k in KAPPAS}),
                B4=dict(P_ext_max=B4, kappa_needed=crossing(curve, lambda p: p <= B4),
                        at={f"{k:g}": dict(bought_over_gross_M6=2*(P[k]+anchor)/(.4*((.2+.8*6)*PF0+P[k]+anchor)),
                                           M_needed=m_needed(P[k]+anchor)) for k in KAPPAS}))
            cur = a5_curve(hosts, host, anchor)
            res[a]["A5"] = dict(kappa_needed=crossing([(c["kappa"], c["ratio"]) for c in cur], lambda v: v >= 1.10),
                                at={f"{c['kappa']:g}": c for c in cur if c["kappa"] in KAPPAS})
        res["D3"] = dict(P_ext_max=800.-50., kappa_needed=crossing(curve, lambda p: p <= 750.),
                         at={f"{k:g}": dict(P_ext=P[k], with_anchor_50=P[k]+50., **d3(P[k]+50.),
                                            net_import_anchor_0=d3(P[k])["net_import_MWe"]) for k in KAPPAS},
                         tritium_kg_y_conditional=tritium_kg_y(PF0, .3, .7))
        out[host] = res
    return out


def c7(hosts):
    host = hosts["frank"]
    out = {}
    for k in (1., 0.):
        rows = [c7_point(host, Ti, k) for Ti in (20., 30., 40., 57., 75., 100.)]
        b = min(rows, key=lambda r: r["objective"])
        lo = max(20., b["T_i"]-10.)
        rows2 = [c7_point(host, Ti, k) for Ti in np.arange(lo, min(100., b["T_i"]+10.)+1e-9, 2.5)]
        b = min(rows+rows2, key=lambda r: r["objective"])
        out[f"kappa_{k:g}"] = dict(keep(b, ("n", "T_i")), Q_needed=2.65,
                                   f_recirc_M10={f"anchor_{a:g}": 2*(b["P_ext"]+a)/(.4*((.2+.8*10)*350.+b["P_ext"]+a))
                                                 for a in ANCHORS},
                                   by_T_i=[dict(T_i=r["T_i"], P_ext=r["P_ext"], Q=r["Q"], a_m=r["a_m"]) for r in rows])
    out["seat_C7_P_ext_claim"] = 95.
    out["pass"] = bool(out["kappa_1"]["Q"] >= 2.65 and out["kappa_1"]["a_m"] <= .35 + 1e-9
                       and out["kappa_1"]["beta_c"] <= .6 + 1e-6)
    return out


def c10(hosts):
    out = {}
    for hname in ("R20_coincident", "R20_separated"):
        host = hosts[hname]
        res = {}
        for label, kw in (("kappa_0", dict(kappa=0.)), ("kappa_1", dict(kappa=1.)),
                          ("kappa_0_reburn_0.07", dict(kappa=0., f_if=.07)),
                          ("kappa_0_pooled", dict(kappa=0., pooled=True)),
                          ("open_mirror_bound_x2_no_beam", dict(kappa=0., beam_on=False, x_fixed=2.)),
                          ("open_mirror_bound_pooled", dict(kappa=0., beam_on=False, x_fixed=2., pooled=True))):
            rows = [c10_point(host, Ti, **kw) for Ti in (30., 45., 60., 80., 100.)]
            b = min(rows, key=lambda r: r["objective"])
            res[label] = dict({k: float(b[k]) for k in ("T_i", "T_e", "x", "n", "Q_DD", "Q_DD_pooled", "P_fus",
                                                         "P_ext", "P_beam", "F_e2", "F_i", "brems", "sync",
                                                         "branch_p")},
                              at_edge=b["at_edge"], by_T_i=[dict(T_i=r["T_i"], Q_DD=r["Q_DD"],
                                                                 Q_DD_pooled=r["Q_DD_pooled"]) for r in rows])
        out[hname] = res
    best_q = max(max(v["Q_DD"], v["Q_DD_pooled"]) for h in out.values() for v in h.values())
    bp = out["R20_coincident"]["kappa_0"]["branch_p"]
    out["net_T_per_reaction"] = {"seat_1.0": 1.0, "rec1_blanket1_if0": net_t(bp, 1., 1., 0.),
                                 "rec0.7_blanket1_if0.07": net_t(bp, .7, 1., .07),
                                 "rec0.7_blanket0_if0.07": net_t(bp, .7, 0., .07)}
    out["mark_product"] = c10_mark()
    out["best_Q_any_branch"] = best_q
    out["pass"] = bool(best_q >= .40 and best_q*1.0 > c10_mark())
    return out


def receiver(hosts):
    m = machine()
    out = {}
    for hname in ("R20_coincident", "R20_separated"):
        df = lambda x, h=hosts[hname]: d_host(h, x)
        res = {}
        for eta in (.75, .80, .85, 1.):
            he = (lambda hs, e=eta: hs+(e-hs))           # f = 1
            cur = [(float(k), min_input(m, df, k, h_e=he)) for k in KGRID[::2] if k <= .5+1e-9]
            res[f"eta_{eta:g}"] = dict(P_ext={f"{k:g}": r["P_ext"] for k, r in cur},
                                       kappa_max_300=crossing([(k, r["P_ext"]) for k, r in cur], lambda p: p <= 300.),
                                       at_0=keep(cur[0][1]), at_0_3=keep(dict(cur)[.3]))
        for eta in ((.80, .85) if hname == "R20_coincident" else ()):
            for kap in (0., .3):
                def ok(f, e=eta, k=kap):
                    return min_input(m, df, k, h_e=lambda hs: hs+f*(e-hs))["P_ext"] <= 300.
                res[f"f_needed_eta_{eta:g}_kappa_{kap:g}"] = (None if not ok(1.) else
                                                             (0. if ok(0.) else 1-_bisect(lambda s: ok(1-s), 0., 1., 14)))
        out[hname] = res
    co = out["R20_coincident"]
    out["pass_energy_alone"] = bool(any(co[f"eta_{e:g}"]["kappa_max_300"] is not None
                                        and co[f"eta_{e:g}"]["kappa_max_300"] >= 0. for e in (.75, .80, .85)))
    out["pass_at_kappa_0.3"] = bool(any(co[f"eta_{e:g}"]["at_0_3"]["P_ext"] <= 300. for e in (.75, .80, .85)))
    return out


def reflector_ideal(hosts):
    m = machine()
    out = {}
    for hname in ("desk", "R20_coincident", "R20_separated"):
        if hname == "desk":
            nat = {s: None for s in SPECIES}
            d_nat = desk_d(2.)
            d_eff = 1/TAU_FUEL if d_nat > 1/TAU_FUEL else d_nat
        else:
            nat = {s: tau_s(hosts[hname], s, 2.) for s in SPECIES}
            d_nat = d_host(hosts[hname], 2.)
            d_eff = d_host(hosts[hname], 2., cap=TAU_FUEL)
        rows = {}
        for k in KAPPAS:
            r = ledger(m, 45., 2., k, d_eff)
            W = 1.5*m["K"]*(1+45./T_I)
            tauE = W/(r["H"]+r["P_ext"])
            rows[f"{k:g}"] = dict(keep(r), wave_work_max=300.-r["P_ext"], tau_E=tauE, He_limit_s=3*tauE)
        out[hname] = dict(natural_lifetime_s=nat, d_natural=d_nat, d_with_return=d_eff,
                          net_return_needed={s: (1-nat[s]/TAU_FUEL if nat[s] is not None else 1-1/(TAU_FUEL*d_nat))
                                             for s in SPECIES},
                          rows=rows)
    co = out["R20_coincident"]["rows"]
    out["pass_ideal"] = bool(co["0"]["P_ext"] <= 300.)
    out["pass_ideal_kappa_1"] = bool(co["1"]["P_ext"] <= 300.)
    return out


def reflector_bidirectional(ideal, hosts):
    out = {}
    for hname in ("R20_coincident", "R20_separated"):
        rt, rp = HOSTS[hname]
        res = {}
        for q in (1., .5, 0.):
            sp = {}
            for s in SPECIES:
                target = TAU_FUEL/TAU0[s]
                rho = rho_needed(s, rt, rp, 2., q, target, t8.MESHES[1])
                if rho is None:
                    sp[s] = dict(rho_needed=None)
                    continue
                b0 = bidir(s, rt, rp, 2., t8.MESHES[0], rho, q)
                b1 = bidir(s, rt, rp, 2., t8.MESHES[1], rho, q)
                nat = tau_s(hosts[hname], s, 2.)/TAU0[s]
                sp[s] = dict(rho_needed=rho, net_return=1-nat/target, lifetime_mesh0_tau0=b0["lifetime_tau0"],
                             lifetime_mesh1_tau0=b1["lifetime_tau0"], returns_per_net_loss=b1["return_rate"]/b1["lam"],
                             crossings_per_s=b1["out_rate"]/TAU0[s], returns_per_s=b1["return_rate"]/TAU0[s],
                             work_per_return_over_Ti_per_uph=b1["work_per_return_per_uph"],
                             balance=(b1["out_rate"]-b1["return_rate"])/b1["lam"]-1)
            K = machine()["K"]
            pw = sum(.5*K*sp[s]["returns_per_s"]*sp[s]["work_per_return_over_Ti_per_uph"]
                     for s in SPECIES if sp[s].get("rho_needed") is not None) if all(
                sp[s].get("rho_needed") is not None for s in SPECIES) else None
            W0 = ideal[hname]["rows"]["0"]["wave_work_max"]
            W1 = ideal[hname]["rows"]["1"]["wave_work_max"]
            sp["wave_power_MW_per_unit_uph"] = pw
            sp["uph_max_kappa_0"] = (W0/pw if pw and pw > 0 and W0 > 0 else None)
            sp["uph_max_kappa_1"] = (W1/pw if pw and pw > 0 and W1 > 0 else None)
            res[f"q_{q:g}"] = sp
        out[hname] = res
    out["He_note"] = ("He2+ q/m = 0.4997 vs D+ 0.4966 (0.6 % apart): a D-resonant cyclotron return also returns "
                      "thermal helium unless Doppler-discriminated; transparent helium stays a grant, not a result")
    return out


# ---------------------------------------------------------------- run

UNITS = ("hosts", "gates", "sweep", "products", "C7", "C10", "receiver", "reflector_ideal", "reflector_bidirectional",
         "robustness")


def robustness(sw):
    """The four plant-arithmetic marks on the minimum-input rows without drag credit and with 80 % beam capture
    (coincident host). A5 is evaluated on these rows, not re-optimised for its own prices: a lower bound on its ratio."""
    out = {}
    for name in ("no_drag_credit_coincident", "capture_0.8_coincident", "R20_separated"):
        res = {}
        for k in KAPPAS:
            r = dict(sw[name][f"{k:g}"])
            r["P_beam_incident"] = r["P_ext"]-pos(r["F_e2"])-pos(r["F_i"])
            res[f"{k:g}"] = {f"anchor_{a:g}": dict(P_abs=r["P_ext"]+a, H2=r["P_ext"]+a < h2_b4_pmax(8.),
                                                   B4=r["P_ext"]+a <= h2_b4_pmax(6.), A5_ratio=a5(r, a)[0],
                                                   A5=a5(r, a)[0] >= 1.10, D3=r["P_ext"]+50. <= 800.,
                                                   M_needed=m_needed(r["P_ext"]+a))
                             for a in ANCHORS}
        out[name] = res
    return out


def run():
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    if PauseRequest().requested():
        return 3
    t0 = time.process_time()
    rep = RunReporter(title="t350_plant_ledger", kind="generic", uses_gpu=False,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), "run"], run_key="t350_plant_ledger",
                      workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=list(UNITS), weights_quality="prior")])
    BACKUP.mkdir(parents=True, exist_ok=True)
    doc = json.loads(CKPT.read_text(encoding="utf-8")) if CKPT.exists() else dict(test="T-350")
    doc.setdefault("cpu_seconds_units", {})
    for key in UNITS:
        if rep.control().pause or PauseRequest().requested():
            CKPT.write_bytes(encode(doc))
            rep.close(state="paused", message="paused between units")
            return 3
        rep.unit_started("Units", key)
        if key not in doc:
            u0 = time.process_time()
            if key == "hosts":
                doc[key] = {h: solve_host(*HOSTS[h]) for h in HOSTS}
            elif key == "gates":
                doc[key] = gates(doc["hosts"])
            elif key == "sweep":
                doc[key] = sweep(doc["hosts"])
            elif key == "products":
                doc[key] = products(doc["sweep"], doc["hosts"])
            elif key == "C7":
                doc[key] = c7(doc["hosts"])
            elif key == "C10":
                doc[key] = c10(doc["hosts"])
            elif key == "receiver":
                doc[key] = receiver(doc["hosts"])
            elif key == "reflector_ideal":
                doc[key] = reflector_ideal(doc["hosts"])
            elif key == "robustness":
                doc[key] = robustness(doc["sweep"])
            elif key == "reflector_bidirectional":
                doc[key] = (reflector_bidirectional(doc["reflector_ideal"], doc["hosts"])
                            if doc["reflector_ideal"]["pass_ideal"] else dict(skipped="ideal mark failed"))
            doc["cpu_seconds_units"][key] = time.process_time()-u0
            CKPT.write_bytes(encode(doc))
        rep.unit_done("Units", key)
        print(key, round(time.process_time()-t0, 1), flush=True)
    doc["cpu_seconds"] = sum(doc["cpu_seconds_units"].values())
    doc["sources"] = {p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in
                      (HERE, T278, T274, ROOT/"scripts/t277_split.py", ROOT/"scripts/t271_mirror.py",
                       ROOT/"scripts/t228_exchange.py", ROOT/"scripts/zero_d_advanced_fuels.py",
                       ROOT/"scripts/t275_closure.py", ROOT/"scripts/t283_budget.py")}
    (BACKUP/"t350_plant_ledger_full.json").write_bytes(encode(doc))
    data = encode(slim(doc))
    for p in (OUT, BACKUP/OUT.name):
        p.write_bytes(data)
    rep.close(state="finished", message=f"gates {doc['gates']['ok']}")
    print(json.dumps(dict(gates_ok=doc["gates"]["ok"], cpu=doc["cpu_seconds"])), flush=True)
    return 0


def slim(doc):
    """Findings copy: sweep rows at kappa = 0, .25, .5, 1 only, fewer columns; the full document stays in the mirror."""
    out = json.loads(json.dumps(doc))
    cols = ("T_e", "x", "P_ext", "Q", "P_beam", "drag", "F_e2", "F_i", "sink", "beta_c", "beta_p", "B0p", "at_edge")
    out["sweep"] = {name: {k: {c: v[k][c] for c in cols if c in v[k]} for k in ("0", "0.25", "0.5", "1") if k in v}
                    for name, v in doc["sweep"].items()}
    out["full_document"] = "D:/Fusion Lab/Checkpoints/c17/t350/t350_plant_ledger_full.json"
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("run",))
    ap.parse_args()
    return run()


if __name__ == "__main__":
    sys.exit(main())
