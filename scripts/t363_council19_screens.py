"""T-363 Council 19 first screens (CPU only).

One function per screen, each recovering its parent first and printing its regression number.  Parents are
imported, never edited: T-350 `t350_plant_ledger` (archived full JSON on the D: mirror for rows and host
lifetimes), T-352 `t352_pulse_batch` (a6_cycle, a8_run heavy20), T-304 `sigma_cx`, T-333 `balance`.

Blocks: e1 (cluster 01), e4 (17, 23; 14 held), e5 (19), v2 (20), v1 (15), e3 (07), e2 (06), s1 (18),
bounds (24, 21, 08, 22), c16 (16).  Every plain-tandem verdict also carries "conditional on a helium exhaust
(T-362)": T-362 found He held 85 / 2,254 / 1,993 s on P / S / F against 8.17 s allowed.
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

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import t350_plant_ledger as L  # noqa: E402

ROOT = L.ROOT
CACHE = ROOT/"logs/t363"
OUT = ROOT/"findings/t363_council19_screens.json"
ARCH = L.MIRROR/"t350"/"t350_plant_ledger_full.json"
QE, AMU, EPS0 = 1.602176634e-19, 1.66053906660e-27, 8.8541878128e-12
MD, MT, MHE = 2.013553, 3.015501, 4.001506
HE = "conditional on a helium exhaust (T-362)"
ROWS = {"P": ("R20_coincident", "0"), "S": ("R20_separated", "0.5"), "F": ("R20_separated", "1")}
SQMU = {"fuel": .5*(math.sqrt(MD*AMU/QE)+math.sqrt(MT*AMU/QE)), "He": math.sqrt(MHE*AMU/(2*QE)),
        "beam": math.sqrt(MD*AMU/QE)}            # sqrt(m/q) per species (fuel D/T 50/50 by current)
GAP, B_COLL = 2., .02                           # kill-round reference gap (m) and collector field (T)
_A = {}


def arch():
    if not _A:
        _A.update(json.loads(ARCH.read_text()))
    return _A


def parent(h):
    host, k = ROWS[h]
    a = arch()["sweep"][host][k]
    m = L.machine()
    r = L.ledger(m, a["T_e"], a["x"], a["kappa"], a["d"])
    return m, r, a


def verdict(word, factor=None, note=""):
    return dict(word=word, miss_factor=factor, note=note)


# ---------------------------------------------------------------- E1 (cluster 01): end collector

def currents(m, r):
    env = QE*m["n"]*m["V"]
    I = dict(fuel=r["d"]*env, He=2*m["a"]*env, beam=r["kappa"]*r["P_beam"]/L.E_B*1e3)
    tot = r["j2"]*env
    phi, Ti, x = r["y2"]*r["T_e"], m["T_i"], r["x"]
    Eq = dict(fuel=phi+(1+x)*Ti, He=phi+(1+2*x)*Ti/2, beam=phi+x*Ti)
    P = {s: I[s]*Eq[s]/1e3 for s in I}
    ref = m["K"]*r["d"]*(1+x)+m["K"]*m["a"]*(1+2*x)+r["climb"]+phi*tot/1e3
    return dict(I_A=I, I_total_A=tot, charge_closure=abs(sum(I.values())-tot)/tot, phi_kV=phi,
                E_per_q_kV=Eq, E_min_kV=phi+x*Ti, P_wall_MW=P, P_wall_total_MW=sum(P.values()),
                power_closure=abs(sum(P.values())-ref)/ref)


def cl_J(V_kV, d, sqmu):
    return 4*EPS0/9*math.sqrt(2)*(V_kV*1e3)**1.5/(d*d*sqmu)


def collector(m, c, V, species, d=GAP, B=B_COLL, energy="retard"):
    I = sum(c["I_A"][s] for s in species)
    sqmu = sum(c["I_A"][s]*SQMU[s] for s in species)/I
    A = math.pi*m["a_c"]**2*m["b_c"]/B
    J, Jcl = I/2/A, cl_J(V, d, sqmu)
    I_sc = min(I, 2*A*Jcl)
    W = V*I/1e3 if energy == "retard" else sum(c["P_wall_MW"][s] for s in species)
    return dict(species=list(species), I_A=I, V_kV=V, A_end_m2=A, J_A_m2=J, J_CL_A_m2=Jcl, I_SC_A=I_sc,
                W_full_MW=W, W_SC_MW=W*I_sc/I, gap_needed_m=d*math.sqrt(Jcl/J), B_coll_max_T=B*Jcl/J,
                reflected=[s for s in species if c["E_min_kV"] < V-1e-9])


def e1():
    rows, out = {}, {}
    for h in "PSF":
        m, r, a = parent(h)
        c = currents(m, r)
        c.update(P_ext=r["P_ext"], regression_P_ext=r["P_ext"]-a["P_ext"], a_c=m["a_c"], b_c=m["b_c"])
        rows[h] = (m, r, c)
        out[f"row_{h}"] = c
    # A2: all-charge cut on F at 600 kV, mark 522 MWe
    m, r, c = rows["F"]
    a2 = collector(m, c, 600., ("fuel", "He", "beam"))
    a2nb = collector(m, c, 600., ("fuel", "He"))
    a2.update(mark_MWe=522., eta_needed=522./a2["W_SC_MW"], no_beam_branch=a2nb,
              no_beam_miss=522./a2nb["W_SC_MW"])
    a2["verdict"] = (verdict("FAILS", 522./a2["W_SC_MW"], HE) if a2["W_SC_MW"] < 522 else
                     verdict("PASSES FIRST SCREEN", None, f"ceiling {a2['W_SC_MW']:.0f} MWe at the space-charge "
                             f"limit vs 522 only with the row's kappa 1 beam branch (without it FAILS "
                             f"x{a2['no_beam_miss']:.2f}); owes conversion efficiency >= {a2['eta_needed']:.3f}; {HE}"))
    out["A2"] = a2
    # D3 seat: fuel only on S at 403 kV; mark (1.1 bought - steam)/.75 (seat D convention, heat debit .35 X)
    m, r, c = rows["S"]
    _, steam, bought = L.a5(r, 50.)
    need = (1.1*bought-steam)/.75
    d3 = collector(m, c, 403., ("fuel",))
    W = d3["W_SC_MW"]
    d3.update(steam_MW=steam, bought_MWe=bought, mark_MWe=need, ceiling_eta1_MWe=W,
              eta_needed_seat=need/W, eta_needed_strict=(1.1*bought-steam+.35*W)/(1.1*W),
              fuel_reflected=c["E_min_kV"] < 403.)
    d3["verdict"] = (verdict("PASSES FIRST SCREEN", None, f"ceiling {W:.1f} MWe at the space-charge limit vs "
                             f"{need:.1f}; owes conversion efficiency >= {d3['eta_needed_strict']:.3f} (heat debit of "
                             f"all collected power) and the virtual-electrode check; {HE}")
                     if W >= need else verdict("FAILS", need/W, HE))
    out["D3"] = d3
    # H1: collector as injector rail, 25 % saving = 0.2 x recirculation (406 MWe kill round), all species 403 kV
    h1 = collector(m, c, 403., ("fuel", "He", "beam"))
    mark = .2*L.d3(r["P_ext"]+50.)["recirc_MWe"]
    usable = min(h1["W_SC_MW"], r["P_beam"])
    h1.update(mark_MWe=mark, beam_load_MW=r["P_beam"], usable_MWe=usable, miss_full=mark/h1["W_SC_MW"])
    h1["verdict"] = verdict("FAILS", mark/usable, f"beam load {r['P_beam']:.1f} MW is all the rail can displace; "
                            f"even the full {h1['W_SC_MW']:.0f} MW misses x{mark/h1['W_SC_MW']:.2f}; {HE}")
    out["H1"] = h1
    # B3: graded rings collect every species' mean wall energy (most favourable); rescore B4 (M 6) and A5 at .60
    b3 = collector(m, c, c["E_min_kV"], ("fuel", "He", "beam"), energy="graded")
    P_abs = r["P_ext"]+50.
    cap0 = L.h2_b4_pmax(6.)
    b4_need = max(0., (P_abs-cap0)/(2./7.6))           # P <= cap0 + (4 x .6 - .4) W / 7.6
    a5_need = (1.1*bought-steam)/(1.1*.6-.35)
    Wb = b3["W_SC_MW"]
    b3.update(P_abs=P_abs, B4_cap0=cap0, B4_W_needed=b4_need, A5_W_needed=a5_need,
              B4_pass=bool(Wb >= b4_need), A5_pass=bool(Wb >= a5_need),
              A5_ratio=(steam-.35*Wb)/(bought-.6*Wb), B4_cap=cap0+2.*Wb/7.6)
    b3["verdict"] = (verdict("PASSES FIRST SCREEN", None, f"W {Wb:.0f} MW at the space-charge limit clears B4 "
                             f"({b4_need:.0f}) and A5 ({a5_need:.0f}) at .60; owes the ring grading and "
                             f"current-free bias; {HE}") if (b3["B4_pass"] and b3["A5_pass"])
                     else verdict("FAILS", max(b4_need, a5_need)/Wb, HE))
    out["B3"] = b3
    return out


# ---------------------------------------------------------------- E4 (clusters 17, 23; 14 held)

def c7_point_res(host, T_i, kappa, dT, dx, beta=.6, a_max=.35, Lm=50., P_f=350.):
    """t350.c7_point with the optimiser step as an argument (for the resolution doubling)."""
    R, rp = L.HOSTS["frank"]
    r = R/rp

    def fun(T, x):
        n = L.n_at_beta(T_i, T, x, Lm, P_f, R, r, beta)
        m = L.machine(T_i, n, Lm, P_f, R, r)
        row = L.ledger(m, T, x, kappa, L.d_host(host, x, T_i, n))
        row.update(n=n, T_i=T_i)
        return row["P_ext"]+(1e5*(m["a_m"]-a_max) if m["a_m"] > a_max else 0.), row
    return L.best(fun, dT=dT, dx=dx)


P_BL = 483.3        # seat C7: (.2 + .8 M) x 350 MW blanket + alpha heat, M 1.476
T_KG_H = 1.4546e-3  # seat C7 net tritium, kg/h


def c7_price(P_ext):
    P_abs = P_ext+50.
    net = P_abs/.5-.35*(P_BL+P_abs)
    return dict(P_abs=P_abs, net_MWe=net, M_USD_per_kg=net*50./T_KG_H/1e6)


def e4():
    host = arch()["hosts"]["frank"]
    reg = c7_point_res(host, 27.5, 0., 5., .2)
    out = dict(C7_regression=dict(P_ext=reg["P_ext"], archived=arch()["C7"]["kappa_0"]["P_ext"],
                                  diff=reg["P_ext"]-arch()["C7"]["kappa_0"]["P_ext"],
                                  price=c7_price(arch()["C7"]["kappa_0"]["P_ext"])))
    rows = [c7_point_res(host, Ti, .5, 5., .2) for Ti in (20., 30., 40., 57., 75., 100.)]
    b = min(rows, key=lambda q: q["objective"])
    lo = max(20., b["T_i"]-10.)
    rows += [c7_point_res(host, Ti, .5, 5., .2) for Ti in np.arange(lo, min(100., b["T_i"]+10.)+1e-9, 2.5)]
    b = min(rows, key=lambda q: q["objective"])
    dbl = min((c7_point_res(host, Ti, .5, 2.5, .1) for Ti in (b["T_i"]-1.25, b["T_i"], b["T_i"]+1.25)
               if Ti >= 20.), key=lambda q: q["objective"])
    pr, prd = c7_price(b["P_ext"]), c7_price(dbl["P_ext"])
    p_max = (12e6*T_KG_H/50.+.35*P_BL)/1.65-50.
    out["C7_kappa_0.5"] = dict(T_i=b["T_i"], T_e=b["T_e"], x=b["x"], n=b["n"], a_m=b["a_m"], beta_c=b["beta_c"],
                               P_ext=b["P_ext"], price=pr, doubled=dict(T_i=dbl["T_i"], P_ext=dbl["P_ext"],
                                                                         price=prd), P_ext_max_for_12M=p_max,
                               by_T_i=[(q["T_i"], q["P_ext"]) for q in rows])
    worst = max(pr["M_USD_per_kg"], prd["M_USD_per_kg"])
    out["C7_kappa_0.5"]["verdict"] = (
        verdict("FAILS", worst/12., "price at kappa .5 over 12 M USD/kg (holds at doubled resolution)")
        if min(pr["M_USD_per_kg"], prd["M_USD_per_kg"]) > 12. else
        verdict("PASSES FIRST SCREEN", None, "price; payback <= 6 months needs a capital figure the lab lacks"))
    # H2 on P: W needed at M 1.8 (and 1.75), against the E1 all-species ceiling on P
    m, r, a = parent("P")
    c = currents(m, r)
    col = collector(m, c, c["E_min_kV"], ("fuel", "He"))
    P_abs = r["P_ext"]+50.
    need = {f"M_{M:g}": (1.86*P_abs-.14*(.2+.8*M)*3000.)/.86 for M in (1.8, 1.75)}
    out["H2_P"] = dict(P_abs=P_abs, W_needed=need, ceiling=col, eta_needed=need["M_1.8"]/col["W_SC_MW"],
                       regression_P_ext=r["P_ext"]-a["P_ext"])
    out["H2_P"]["verdict"] = (
        verdict("PASSES FIRST SCREEN", None, f"current ceiling {col['W_SC_MW']:.0f} MW vs {need['M_1.8']:.0f} MWe at "
                f"M 1.8; owes the independent neutron balance (M, breeding >= 1.05) and collector efficiency >= "
                f"{out['H2_P']['eta_needed']:.2f}; {HE}") if col["W_SC_MW"] >= need["M_1.8"] else
        verdict("FAILS", need["M_1.8"]/col["W_SC_MW"], HE))
    out["C3"] = dict(verdict=verdict("HELD", None, "fission fleet credit held for the owner; not built"))
    return out


# ---------------------------------------------------------------- E5 (cluster 19): synchrotron reflection on S

def with_rw(R, fn):
    old = L.R_W
    L.R_W = R
    try:
        return fn()
    finally:
        L.R_W = old


def e5():
    m, r, a = parent("S")
    hs = arch()["hosts"]["R20_separated"]
    fix = lambda R: with_rw(R, lambda: L.ledger(m, a["T_e"], a["x"], .5, a["d"]))  # noqa: E731
    reopt = lambda R, dT=2.5, dx=.1: with_rw(R, lambda: L.best(  # noqa: E731
        lambda T, x: (lambda q: (q["P_ext"], q))(L.ledger(m, T, x, .5, L.d_host(hs, x))), dT=dT, dx=dx))
    base = reopt(.8)
    target = 22.62
    R_fix = brentq(lambda R: r["P_ext"]-fix(R)["P_ext"]-target, .8, .99999, xtol=1e-10)
    R_opt = brentq(lambda R: base["P_ext"]-reopt(R)["P_ext"]-target, .8, R_fix, xtol=1e-5)
    dbl = reopt(R_opt, 1.25, .05)
    base_d = reopt(.8, 1.25, .05)
    f = m["a_m"]**2/(m["a_c"]*m["L"])                   # both throats' black area over the bore wall at r = a_c
    R_wall = R_opt/(1-f)
    perfect = r["P_ext"]-fix(1.)["P_ext"]
    out = dict(regression_P_ext=r["P_ext"]-a["P_ext"], reopt_regression=base["P_ext"]-a["P_ext"], sync_MW=r["sync"],
               R_needed_fixed=R_fix, R_needed_reopt=R_opt, saving_doubled=base_d["P_ext"]-dbl["P_ext"],
               throat_black_fraction=f, R_wall_needed=R_wall, saving_at_R1_fixed=perfect,
               coupon_black_view_max=1-R_opt/.985)
    out["verdict"] = verdict("OPEN", None, f"in-service wall reflectivity (lab has none): need R_wall >= {R_wall:.4f} "
                             f"with the throats black ({f:.1e} of the wall); ideal R 1 saves {perfect:.1f} MW; "
                             f"no port geometry is filed; {HE}")
    return out


# ---------------------------------------------------------------- V2 (cluster 20): last-stroke gas work

def a6_credit(PB, tauE, beta, bdef, eta, c_gas, ash_max=.05, n0=1e21, tk=15., ohm=True, t_max=5., a=.5, mua=3.2,
              npts=2001):
    """t352.a6_cycle with a once-only credit c_gas x thermal energy at the dump subtracted from the input."""
    KEV, MU0 = PB.KEV, PB.MU0
    p0 = 2*n0*tk*KEV
    W0 = 1.5*p0
    rb = PB.bfm_ratio(mua)["B2_over_Btheta2"]
    WB = p0/beta*(1 if bdef == "tot" else rb)
    Bth = math.sqrt(2*MU0*p0/beta) if bdef == "theta" else math.sqrt(2*MU0*p0/beta/rb)
    eta_sp = 5.2e-5*17/(tk*1e3)**1.5
    pohm = eta_sp*(2*Bth/(MU0*a))**2 if ohm else 0.

    def rhs(_, y):
        n, na = y[0], y[1]
        ne = n+2*na
        r = (n/2)**2*PB.sv1(tk)
        w = 1.5*(ne+n+na)*tk*KEV
        pbr = PB.CBR*ne*(n+4*na)*math.sqrt(tk)
        heat = max(w/tauE+pbr-PB.ALPHA*PB.EF*r, pohm)
        return [-2*r, r, r*PB.EF, heat]
    ts = np.linspace(0, t_max, npts)
    s = solve_ivp(rhs, (0, t_max), [n0, 0, 0, 0], t_eval=ts, method="DOP853", rtol=1e-10, atol=[1e6, 1e6, 1e-3, 1e-3])
    n, na, Y, H = s.y
    ash = na/(n+2*na)
    Wth = 1.5*(n+2*na+n+na)*tk*KEV
    Q = Y/(W0+(1-eta)*WB+H-c_gas*Wth)
    ok = ash <= ash_max
    i = int(np.argmax(np.where(ok, Q, -1)))
    return dict(Q=float(Q[i]), t_dump=float(ts[i]), ash=float(ash[i]), credit_over_input=float(
        c_gas*Wth[i]/(W0+(1-eta)*WB+H[i])), input_J_m3=float(W0+(1-eta)*WB+H[i]))


def v2():
    import t352_pulse_batch as PB
    reg = PB.a6_cycle(1e6, .15, "theta", .9, mua=2.55)["Q"]
    reg25 = PB.a6_cycle(.25, .15, "theta", .9, mua=2.55)["Q"]
    c13 = 1-1.3**(-4/3)
    out = dict(regression_Q_inf=reg, archived=9.738938390469935, regression_diff=reg-9.738938390469935,
               own_copy_diff_tau025=a6_credit(PB, .25, .15, "theta", .9, 0., mua=2.55)["Q"]-reg25, c_1p3=c13)
    for tau in (.25, 1e6):
        for lab, c in (("none", 0.), ("lossless_1p3", c13), ("all_thermal", 1.)):
            out[f"tau{tau:g}_{lab}"] = a6_credit(PB, tau, .15, "theta", .9, c, mua=2.55)
            out[f"tau{tau:g}_{lab}_doubled"] = a6_credit(PB, tau, .15, "theta", .9, c, mua=2.55, npts=4001)["Q"]
    out["tau0.25_seat_0.975"] = a6_credit(PB, .25, .15, "theta", .9, .975*c13, mua=2.55)
    out["eta_field_for_Q10_lossless_1p3"] = brentq(
        lambda e: a6_credit(PB, .25, .15, "theta", e, c13, mua=2.55)["Q"]-10., .5, .999, xtol=1e-7)
    out["eta_field_for_Q10_seat_0.975"] = brentq(
        lambda e: a6_credit(PB, .25, .15, "theta", e, .975*c13, mua=2.55)["Q"]-10., .5, .999, xtol=1e-7)
    q = out["tau0.25_all_thermal"]["Q"]
    q13 = out["tau0.25_lossless_1p3"]["Q"]
    out["verdict"] = (verdict("FAILS", 10./q, f"even all thermal energy credited at tau_E .25 s gives Q {q:.3f}; "
                              f"the 1.3 stroke gives {q13:.3f}") if q < 10 else
                      verdict("PASSES FIRST SCREEN", None, f"energy only: 1.3 stroke lossless Q {q13:.3f} (seat .975: "
                              f"{out['tau0.25_seat_0.975']['Q']:.3f}), needs field recovery >= "
                              f"{out['eta_field_for_Q10_seat_0.975']:.4f}; linked flux, reversal and two circuits "
                              f"still owed (the 130-line V2 stage, not built)"))
    return out


# ---------------------------------------------------------------- V1 (cluster 15): cold-mass piston face

def find_key(o, key):
    if isinstance(o, dict):
        if key in o:
            return o[key]
        for v in o.values():
            f = find_key(v, key)
            if f is not None:
                return f
    return None


def v1():
    import t352_pulse_batch as PB
    cfg = dict(PB.A8_BASE, travel=.05/20)
    base = PB.a8_run(cfg)
    dbl = PB.a8_run(cfg, dt_scale=.5)
    arc = find_key(json.loads((ROOT/"logs/t352/p12.json").read_text()), "heavy20")
    keys = ("E_wall", "E_Y", "Q_driver_eta0.9", "Q_driver_eta0", "ablated_kg_m2", "t_end")
    reg = {k: base[k]-arc[k] for k in keys}
    sig_cap, h = 2.5, cfg["h_abl"]
    cap = PB.a8_run(dict(cfg, h_abl=sig_cap*h/base["sigma"]))
    cap_d = PB.a8_run(dict(cfg, h_abl=sig_cap*h/base["sigma"]), dt_scale=.5)
    T_burn = cfg["T0"]
    heat_per_kg = 3*T_burn*1e3*QE/(2.5*AMU)            # isochoric 3T per D-T pair member
    fill = cfg["n0"]*cfg["L0"]/2*2.5*AMU
    c5 = dict(cap_kg_m2=sig_cap, cap_needed_kg_m2=base["ablated_kg_m2"], cap_miss=base["ablated_kg_m2"]/sig_cap,
              t_exposed=cap["t_burnthrough"], t_end=base["t_end"], Q_at_exposure_eta0_9=cap["Q_burnthrough_eta0.9"],
              Q_at_exposure_eta0=cap["Q_burnthrough_eta0"], Q_at_exposure_doubled=cap_d["Q_burnthrough_eta0.9"],
              heat_admitted_mass_J_m2=base["ablated_kg_m2"]*heat_per_kg, yield_J_m2=base["E_Y"],
              fill_kg_m2=fill)
    c5["verdict"] = verdict("FAILS", 10./max(c5["Q_at_exposure_eta0_9"], 1e-12),
                            f"the 2.5 kg/m2 cap is gone at {cap['t_burnthrough']*1e6:.1f} us of "
                            f"{base['t_end']*1e6:.1f}; no exposure needs {base['ablated_kg_m2']:.0f} kg/m2 "
                            f"(x{c5['cap_miss']:.0f}), and heating that mass to {T_burn} keV costs "
                            f"{c5['heat_admitted_mass_J_m2']/base['E_Y']:.0f}x the yield")
    # D6: 1 m intrusion of 10 eV vapour at the column pressure (p0 and p_max): allowed face mass and diversion
    Tv = cfg["Tw"]*1e3*QE
    d6 = {}
    for lab, p in (("p0", base["p0"]), ("p_max", base["p0"]*base["p_max_over_p0"])):
        m_allow = p*1.*MD*AMU/(2*Tv)
        d6[lab] = dict(p_Pa=p, mass_allowed_kg_m2=m_allow, diversion_needed=1-m_allow*h/base["E_wall"])
    sT4 = 5.670374419e-8*(100*QE/1.380649e-23)**4
    d6.update(bb100_W_m2=sT4, bore_areas_at_100eV=d6["p0"]["diversion_needed"]*base["E_wall"]/(sT4*base["t_end"]),
              Q_eta0_9_if_diverted=base["Q_driver_eta0.9"], Q_eta0_if_diverted=base["Q_driver_eta0"])
    d6["verdict"] = verdict("OPEN", None, f"radiative escape fraction of the vapour layer (lab has no opacity): "
                            f"needs >= {d6['p0']['diversion_needed']:.3f} of the conducted heat sideways "
                            f"({d6['bore_areas_at_100eV']:.3f} bore areas of perfect 100 eV escape); Q at zero "
                            f"buffer {base['Q_driver_eta0.9']:.2f} / {base['Q_driver_eta0']:.2f}")
    return dict(regression=reg, closure=base["closure"], doubled_Q=dbl["Q_driver_eta0.9"],
                doubled_E_wall_rel=dbl["E_wall"]/base["E_wall"]-1, sigma=base["sigma"], C5=c5, D6=d6)


# ---------------------------------------------------------------- E3 (cluster 07): neutral heat drain on P

def e3():
    import t304_host as H4
    Ti = 30.

    def sv_cx(A, wE):
        f = lambda E: 2*math.sqrt(E/math.pi)*Ti**-1.5*math.exp(-E/Ti)  # noqa: E731
        v = lambda E: math.sqrt(2*E*1e3*QE/(A*AMU))  # noqa: E731
        return quad(lambda E: f(E)*H4.sigma_cx(E/A)*v(E)*(E if wE else 1.), 0, 40*Ti, limit=200)[0]
    rates = {s: sv_cx(A, False) for s, A in (("D", MD), ("T", MT))}
    sv = .5*(rates["D"]+rates["T"])
    E_mean = .5*(sv_cx(MD, True)+sv_cx(MT, True))/sv
    m, r, a = parent("P")
    c = currents(m, r)
    out = dict(regression_P_ext=r["P_ext"]-a["P_ext"], F_i=r["F_i"], sv_cx_m3_s=sv, E_swap_keV=E_mean,
               allowed_ionisations_A=c["I_total_A"])
    for lab, E in (("45keV", 45.), ("30keV", 30.), ("cx_weighted", E_mean)):
        S = -r["F_i"]*1e3/E
        out[lab] = dict(swaps_A=S, swaps_per_failed_atom=S/c["I_total_A"],
                        sv_ion_max_m3_s=sv*c["I_total_A"]/S)
    out["verdict"] = verdict("OPEN", None, f"ionisation rate coefficient (lab has none): need <sigma v>_ion <= "
                             f"{out['cx_weighted']['sv_ion_max_m3_s']:.2e} m3/s against <sigma v>_cx {sv:.2e} with "
                             f"every hot neutral escaping (CX-weighted swap energy {E_mean:.1f} keV); {HE}")
    return out


# ---------------------------------------------------------------- E2 (cluster 06): spent-beam fuelling on S

def e2_mc(N, dl, Ec, beta, E0, Eend, xi0, xib, seed):
    rng = np.random.default_rng(seed)
    xi = np.full(N, xi0)
    alive = np.ones(N, bool)
    lnE = math.log(E0)
    while lnE > math.log(Eend):
        u = (Ec/math.exp(lnE))**1.5
        nu = 2*beta*u*dl/(2*(1+u))                   # nu dt with nu = 2 beta (Ec/E)^1.5 / tau_s (upper choice)
        z = rng.standard_normal(N)
        xi = np.clip(xi-nu*xi+np.sqrt(np.maximum(nu*(1-xi*xi), 0.))*z, -1., 1.)
        alive &= np.abs(xi) < xib
        lnE -= dl
    return 1-alive.mean()


def e2():
    m, r, a = parent("S")
    Te = r["T_e"]
    Z = .5*MD/MD+.5*MD/MT
    Ec = 14.8*Te*2*(.5/2+.5/3)**(2/3)
    beta = 1./(2*Z)
    I_beam = r["P_beam"]/L.E_B*1e3
    xib = math.sqrt(.776)
    out = dict(regression_P_ext=r["P_ext"]-a["P_ext"], E_c_keV=Ec, beta=beta, I_beam_A=I_beam, mark_A=340.,
               mark_fraction=340./I_beam, window_first_draw=(math.sqrt(.846)-math.sqrt(.776))/2)
    for lab, Eend in (("Eend45", 45.), ("Eend30", 30.)):
        f = e2_mc(40000, 2e-3, Ec, beta, L.E_B, Eend, math.cos(math.radians(50)), xib, 1)
        f2 = e2_mc(80000, 1e-3, Ec, beta, L.E_B, Eend, math.cos(math.radians(50)), xib, 2)
        out[lab] = dict(captured_fraction=f, doubled=f2, captured_A=f*I_beam, captured_A_doubled=f2*I_beam)
    out["half_nu_Eend30_A"] = e2_mc(40000, 2e-3, Ec, beta/2, L.E_B, 30., math.cos(math.radians(50)), xib, 3)*I_beam
    best = min(out["Eend30"]["captured_A"], out["Eend30"]["captured_A_doubled"])
    out["verdict"] = (verdict("FAILS", 340./best, f"even perfect capture of every ion reaching the inner loss "
                              f"boundary before 30 keV gives {best:.0f} A; {HE}") if best < 340 else
                      verdict("PASSES FIRST SCREEN", None, f"marginal: {best:.0f} A reach the inner boundary before "
                              f"30 keV at the upper scattering rate; {out['Eend45']['captured_A']:.0f} A before 45 keV "
                              f"and {out['half_nu_Eend30_A']:.0f} A at half the rate miss; owes capture and the "
                              f"789.5 MW heat ledger; {HE}"))
    return out


# ---------------------------------------------------------------- S1 (cluster 18): solid polarised supply

def spin_machine(G):
    m = L.machine(n=L.N0/math.sqrt(G), P_f=L.PF0/G)
    m.update(P_f=L.PF0, a=L.PF0*1e6/(17.6*L.MEV*m["n"]*m["V"]), D=L.PF0/17600.)
    return m


def s1():
    import t333_spin_supply as SS
    m1 = spin_machine(1.)
    m0, r0, a0 = parent("P")
    reg = L.ledger(m1, a0["T_e"], a0["x"], 0., a0["d"])["P_ext"]-a0["P_ext"]
    out = dict(regression_P_ext=reg, V_ratio=spin_machine(1.35)["V"]/m0["V"],
               t333_G=float(SS.balance(0, .9, .9)["G"]),
               t333_regression=float(SS.balance(0, .8, .8)["G"])-1.0087003348556118)
    G = 1.35
    m = spin_machine(G)
    for hn in ("R20_coincident", "R20_separated"):
        h = arch()["hosts"][hn]
        for k in (0., .25):
            fun = lambda T, x: (lambda q: (q["P_ext"], q))(L.ledger(m, T, x, k, L.d_host(h, x, n=m["n"])))  # noqa
            b = L.best(fun)
            out[f"{hn}_k{k:g}"] = dict(P_ext=b["P_ext"], T_e=b["T_e"], x=b["x"], drag=b["drag"], at_edge=b["at_edge"])
    hc = arch()["hosts"]["R20_coincident"]
    fun = lambda T, x: (lambda q: (q["P_ext"], q))(L.ledger(m, T, x, 0., L.d_host(hc, x, n=m["n"])))  # noqa
    out["coincident_k0_doubled"] = L.best(fun, dT=1.25, dx=.05)["P_ext"]
    best = min(out["R20_coincident_k0"]["P_ext"], out["coincident_k0_doubled"])
    out["verdict"] = (verdict("PASSES FIRST SCREEN", None, f"{best:.0f} MW at G 1.35, kappa 0 (ideal source); owes "
                              f"a named spin source (T-333 supply G {out['t333_G']:.4f}) and tau_spin; {HE}")
                      if best <= 300. else verdict("FAILS", best/300., f"ideal source G 1.35; {HE}"))
    return out


# ---------------------------------------------------------------- item 7: ideal-limit kill bounds

def bounds():
    m, r, a = parent("S")
    c = currents(m, r)
    dI = c["I_total_A"]*20./r["T_e"]
    rho = m["n"]*2.5*AMU
    C = 2*math.pi*rho*m["L"]/m["b_c"]**2                 # polarisation capacitance, ln(r2/r1) = 1
    j4 = dict(I_axial_A=c["I_total_A"], dI_A=dI, power_MW=dI*20e3/1e6, C_pol_F=C, gamma_max_s=dI/(C*20e3))
    j4["verdict"] = verdict("OPEN", None, f"J0 growth rate (lab has none): the {dI:.0f} A differential current "
                            f"holds 20 kV only for gamma <= {j4['gamma_max_s']:.0f} /s; power {j4['power_MW']:.1f} MW "
                            f"< 50; {HE}")
    t_b = .05/(.00835*.60)
    v3 = {}
    for lab, hand in (("handoff_0.60", .60), ("handoff_0.733", .733)):
        tb = .05/(.00835*hand)
        s = t_b/tb
        v3[lab] = dict(batch_s=tb, ideal_MW=137.3+872*s*0.+178*s*(1-.60), seat_MW=137.3+872*s*.05+178*s*.40)
    v3["verdict"] = verdict("PASSES FIRST SCREEN", None, f"ideal bound {v3['handoff_0.733']['ideal_MW']:.1f} MW "
                            f"<= 260 at perfect spin exchange and 60% expansion work; not built further (V3 is a "
                            f"different batch product; the 78 s residence objection stands)")
    births = 3000.*3.5/17.6
    w4 = dict(perp_reservoir_MW=births*2/3, needed_MW=146.5/.5, pressure_share=.203/(.203+.120))
    w4["shared_MW"] = w4["perp_reservoir_MW"]*w4["pressure_share"]
    w4["verdict"] = verdict("PASSES FIRST SCREEN", None, f"ideal bound {w4['perp_reservoir_MW']:.1f} >= "
                            f"{w4['needed_MW']:.0f} MW only if D fundamental absorption is avoided (Doppler "
                            f"selection); shared by perpendicular pressure it is {w4['shared_MW']:.0f} (x"
                            f"{w4['needed_MW']/w4['shared_MW']:.2f} short); W4 not built")
    om = QE*m["b_c"]/(MD*AMU)
    w5 = dict(omega_rad_s=om, U_max_J=20e12/om, overlap_needed=.163)
    w5["verdict"] = verdict("OPEN", None, f"J0 restoring-work debt (lab has none): the 20 TW cap allows "
                            f"U <= {w5['U_max_J']/1e6:.2f} MJ at the D fundamental; overlap 1 meets 0.163")
    return dict(J4=j4, V3=v3, W4=w4, W5=w5)


# ---------------------------------------------------------------- cluster 16: hydrogen blanket check

def c16():
    out = {}
    for lab, P_ext in (("kappa0", arch()["sweep"]["R20_coincident"]["0"]["P_ext"]),
                       ("kappa0.5_coincident", arch()["sweep"]["R20_coincident"]["0.5"]["P_ext"])):
        P_abs = P_ext+50.
        net = 2*P_abs+150.-.38*(414.6+600.+P_abs)
        out[lab] = dict(P_abs=P_abs, net_purchase_MWe=net, ratio=1057.2/net)
    out["verdict"] = verdict("FAILS", 1.8/out["kappa0.5_coincident"]["ratio"], "dead as priced (kill round)")
    return out


BLOCKS = dict(e1=e1, e4=e4, e5=e5, v2=v2, v1=v1, e3=e3, e2=e2, s1=s1, bounds=bounds, c16=c16)


def main():
    from opentrap.runctl import PauseRequest, lower_priority
    ap = argparse.ArgumentParser()
    ap.add_argument("--blocks", default=",".join(BLOCKS))
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--assemble", action="store_true")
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
        t0, w0 = time.process_time(), time.time()
        res = BLOCKS[name]()
        res["cpu_s"], res["wall_s"] = time.process_time()-t0, time.time()-w0
        path.write_text(json.dumps(res, default=float, indent=1))
        print("block", name, f"{res['cpu_s']:.1f} cpu s", flush=True)
    if args.assemble:
        res = {n: json.loads((CACHE/f"{n}.json").read_text()) for n in BLOCKS if (CACHE/f"{n}.json").exists()}
        res["cpu_seconds"] = sum(v["cpu_s"] for v in res.values() if isinstance(v, dict))
        OUT.write_text(json.dumps(res, default=float, indent=1))
        print("wrote", OUT, flush=True)
    print("done: blocks", args.blocks, flush=True)


if __name__ == "__main__":
    main()
