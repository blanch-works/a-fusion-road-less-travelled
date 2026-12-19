"""T-284 inverse feasibility screen of the raised plug (Astra desk, notes/t281_plug_support.md section 8,
formulas from sections 2 to 7). No particle histories: archived JSON, scipy quadrature and scalar algebra.

Inputs: T-282 pump rates, passing and trapped fuel, pumped-ion energies (findings/t282_pump.json); T-280 direct
lifetimes, exit energies and its budget function (findings/t280_reprice.json, scripts/t280_reprice.py); T-276
retention and thermal fractions (findings/t276_alpha.json). Densities in n0 = 5e19 m^-3, energies in keV, MW both
ends. Fields are imposed vacuum fields in the pressure test and an initial trajectory approximation elsewhere.
Mode: run (Rule W launcher, CPU slot, seconds)."""
import argparse
import itertools
import json
import math
import sys
from functools import lru_cache
from pathlib import Path

from scipy.integrate import quad
from scipy.special import erf, erfcx

sys.path.insert(0, str(Path(__file__).resolve().parent))
from c17_batches import ROOT, MIRROR, digest, encode
import t275_closure as tc
import t280_reprice as t80

HERE = Path(__file__).resolve()
T280, T282, T276 = (ROOT/f"findings/{n}.json" for n in ("t280_reprice", "t282_pump", "t276_alpha"))
OUT = ROOT/"findings/t284_screen.json"
BACKUP = MIRROR/"t284"
TC, D, R_T, R_B = 30., 1., 5., .3               # keV, dip depth in T, throat and barrier field ratios to centre
H = R_T/R_B
N0, KEV, MU0, ME = 5e19, 1.602176634e-16, 4e-7*math.pi, 510.999
A_C = math.pi*1.6442197**2                        # central flux-tube area, m^2
V_P = lambda rp: 2*A_C*.56/rp                     # peak zone, both ends, 0.56 m full width per end
V_B = 2*A_C*1.5/R_B                               # barrier zone, both ends, 1.5 m per end
V_MARS_P, V_MARS_B = 2*math.pi*.49**2*(4.7/3.9)*.56, 2*math.pi*.49**2*(4.7/3)*1.5
E_B, E_H, PHI_OUT, R_OUT = 475., 820., -200., 6.  # beam at b, hot electrons, outer saddle sensitivity
VOLTS = {"113": 113/30, "157.5": 5.25, "180": 6.}
DECIDE = ("157.5", "180")
RPS, FIELDS, TEPS, HOTS, SPREADS = (.3, .83, .39), (5., 10.), (60., 120., 240.), (0., .02, .05), (1., 5., 20.)
MASK = {("157.5", .3): "x5.25_Rp0.3", ("180", .3): "x6_Rp0.3", ("157.5", .83): "x5.25_Rp0.83",
        ("180", .83): "x6_Rp0.83"}
T280KEY = {("113", .3): "x3.7667_Rp0.3", ("157.5", .3): "x5.2500_Rp0.3", ("180", .3): "x6.0000_Rp0.3",
           ("157.5", .83): "x5.2500_Rp0.83", ("180", .83): "x6.0000_Rp0.83"}
TOL = [1e-11]                                     # quadrature epsabs/epsrel; the tight pass reruns at 1e-13


def q(f, a, b, pts=()):
    edges = sorted({a, b, *[p for p in pts if a < p < b]})
    return sum(quad(f, lo, hi, epsabs=TOL[0], epsrel=TOL[0], limit=400)[0] for lo, hi in zip(edges, edges[1:]))


# ---------------------------------------------------------------- section 2: the dip
@lru_cache(maxsize=None)
def ion_pass(x, rp, d=D, both=False, tol=None):
    """Passing fuel density at the dip over n_c: one transit above the eta split, two below (both: all two)."""
    bo = rp/R_T

    def f(w):
        a, b = w+d, w/H
        seg = lambda e1, e2: 2*(e2-e1)/(math.sqrt(a-b*e1)+math.sqrt(a-b*e2))
        es = 0. if both or w <= 0 else min(max((1-x/w)/bo, 0.), 1.)
        return w*math.exp(-w)*(seg(0., es)+2*seg(es, 1.))
    return q(f, 0., 80., () if both else (x, x/(1-bo)))/(2*math.sqrt(math.pi)*H)


def ion_both_closed(d=D):
    return erfcx(math.sqrt(d))-math.sqrt(1-1/H)*erfcx(math.sqrt(d*H/(H-1)))


def e_conn(d=D):
    return math.exp(-d)*(1-math.sqrt(1-1/H)*math.exp(-d/(H-1)))


def e_flux_in(d=D):                                # one-way flux over n0 v*e
    return math.exp(-d)*(1-(1-1/H)*math.exp(-d/(H-1)))/(2*math.sqrt(math.pi))


def e_mean_in(d=D):                                # mean incident energy at the dip over T_c
    c, a = 1-1/H, d/(H-1)
    return (2-c*math.exp(-a)*(2+a))/(1-c*math.exp(-a))


def convexity_floor(d=D):                          # incident half plus the smallest equal-flux return density
    return e_conn(d)/2+e_flux_in(d)/math.sqrt(e_mean_in(d))


# ---------------------------------------------------------------- section 3: the peak
@lru_cache(maxsize=None)
def e_peak(x, rp, tol=None):
    s, h, A = R_B/rp, R_T/rp, x+D

    def f(k):
        U = max(A+(s-1)*k, x+(h-1)*k, 0.)
        return math.exp(x-k-U)*erfcx(math.sqrt(U))
    return q(f, 0., 200., (D/(h-s),))


def i_peak(x, rp):
    h = R_T/rp
    return .5*math.exp(-x)*(1-math.sqrt(1-1/h)*math.exp(-x/(h-1)))


def ratio(tep, x, rp, kind):
    lam, A, s = tep/TC, x+D, R_B/rp
    r = math.sqrt(lam)*math.exp(A/lam)
    if kind == "eq26" and s < 1:
        r *= 1+(lam-1)*math.exp(-A*s/(1-s))
    return r


@lru_cache(maxsize=None)
def clip(tep, x, rp, j, open_=False, tol=None):
    """C_j: density (j = 0) and transverse pressure (j = 1) fractions of a warm Maxwellian locally trapped at p."""
    z, s, uo = (x+D)*TC/tep, R_B/rp, (x*TC-PHI_OUT)/tep

    def f(k):
        if open_:
            return k**j*math.exp(-k)
        u = min(z+(s-1)*k, uo+(R_OUT-1)*k)
        return k**j*math.exp(-k)*erf(math.sqrt(max(u, 0.)))
    return q(f, 0., 200., (z/(1-s),) if s < 1 else ())


# ---------------------------------------------------------------- section 5: exchange and radiation
@lru_cache(maxsize=None)
def F_exch(x, rp, caps=True, tol=None):
    s, h, A = R_B/rp, R_T/rp, x+D

    def f(w):
        l = min(1., w/(s*(A+w)), (w+D)/(h*(A+w))) if caps else 1.
        return math.exp(-w)*(1-math.sqrt(max(1-l, 0.)))
    return q(f, 0., 80., tuple(v for v in (s*D/(h-s), s*A/(1-s) if s < 1 else 0.) if v > 0))


def P_V(x, rp, tep, nt):
    lam = tep/TC
    if nt <= 0:
        return 0.
    tau0e = .001345*lam**1.5/nt
    return 4/math.sqrt(math.pi)*N0*math.exp(-D)*lam**1.5*(tep-TC)*KEV*F_exch(x, rp, tol=TOL[0])/tau0e*V_P(rp)/1e6


def thin(n, V, B, g2):                              # isotropic optically thin cyclotron, MW
    return .1058*(n*N0/1e19)*V*B*B*g2


def rel_turn_ratio(E, dphi):                        # minimum field ratio to turn a perpendicular electron
    return (E+dphi)*(E+dphi+2*ME)/(E*(E+2*ME))


# ---------------------------------------------------------------- budget (sections 6 and 7)
def load_inputs():
    a, b, c = (json.loads(p.read_bytes()) for p in (T280, T282, T276))
    ref, pair = tc.reference(), tc.pair_energy_over_t(tc.T_KEV)["total"]
    old = dict(zip(("D", "T"), ref["tau"]))
    pump = {}
    for kv in VOLTS:
        fp = b["fixed_point"][kv]
        p, se, f, tp = fp["p"]["value"], fp["p"]["se"], fp["f"]["value"], fp["trapped_over_passing"]["value"]
        f_tr = .075*p
        pump[kv] = dict(p=p, se=se, f_b=f, f_pass=f-f_tr, f_tr=f_tr, trapped_over_passing=tp,
                        eps_pump=b["pumped_energy_over_T"][kv]["value"], f_pass_t280=a["drain"][kv]["f_pass"],
                        identity_rel=abs(tp*(f-f_tr)/.075/p-1), t280_p=a["drain"][kv]["pump_rate_per_s"]["nominal"],
                        t280_identity_rel=abs(a["drain"][kv]["f_trapped"]/.075/a["drain"][kv]["pump_rate_per_s"]["nominal"]-1))
    geo = {}
    for (kv, rp), key in T280KEY.items():
        tau = [old[s]*a["lifetimes"][f"{key}/{s}"]["value"]/a["cohen_R5_x113"][s] for s in ("D", "T")]
        eps = [a["exit_energy"][f"{key}/{s}"]["mean_exit_energy"] for s in ("D", "T")]
        geo[kv, rp] = dict(tau=tau, eps=eps)
    ret = {k: dict(f_g=c["masks"][m]["selected"]["f_g"]["value"], P_H=c["masks"][m]["selected"]["P_H"]["value"])
           for k, m in MASK.items()}
    ac = c["budget"]["checks"]
    return a, b, ref, pair, pump, geo, ret, dict(alpha_share=ac["alpha_share_keV"], E_pair=ac["E_pair_keV"])


def margin(ctx, kv, rp, p, dep, phi, eps_pump):
    ref, pair, geo = ctx["ref"], ctx["pair"], ctx["geo"][kv, rp]
    return t80.budget(ref, pair, geo["tau"], geo["eps"], p, dep, phi, eps_pump=eps_pump)["margin_MW"]


def allowances(ctx, kv, rp):
    """M_allow = 40 + margin after 40 at deposition f_g (1.5T pump convention) + measured pumped energy
    + corrected alpha/ash proxy with helium out at 45 keV (local) or (1+2x)T (axial). P_radial = 0, flagged."""
    pm, r, al = ctx["pump"][kv], ctx["ret"][kv, rp], ctx["alpha"]
    Dmw = ref_D(ctx)
    out = {}
    for phi, ash, pname in itertools.product((0., 1.), ("local", "axial"), ("p-2se", "p", "p+2se")):
        p = pm["p"]+{"p-2se": -2, "p": 0, "p+2se": 2}[pname]*pm["se"]
        base = margin(ctx, kv, rp, p, r["f_g"], phi, 1.5)
        adj_pump = margin(ctx, kv, rp, p, r["f_g"], phi, pm["eps_pump"])-base
        e_out = 45. if ash == "local" else (1+2*VOLTS[kv])*TC
        adj_alpha = Dmw*((3520-3500+al["alpha_share"]-.2*al["E_pair"])*r["f_g"]+45.-r["P_H"]*e_out)
        out[f"phi{phi:g}/{ash}/{pname}"] = dict(after40=base, adj_pump=adj_pump, adj_alpha=adj_alpha,
                                                M_allow=40+base+adj_pump+adj_alpha)
    return out


def ref_D(ctx):
    return ctx["ref"]["fusion"]*ctx["ref"]["V"]/(17600.*1e6)


# ---------------------------------------------------------------- one screened case
def case(ctx, kv, rp, B0, tep, kind, closure, nh, pop):
    x = VOLTS[kv]
    A, dphi, g = x+D, (x+D)*TC, rp/R_B
    pm = ctx["pump"][kv]
    nt = ratio(tep, x, rp, kind)*(e_conn() if closure == "integrated" else math.exp(-D))
    C0, C1 = (1., 1.) if pop == "full" else (clip(tep, x, rp, 0, tol=TOL[0]), clip(tep, x, rp, 1, tol=TOL[0]))
    ni_b = ion_pass(x, rp, tol=TOL[0])+pm["f_tr"]
    ns_b = e_conn()+nh-ni_b
    ns_b_flat = e_conn()+nh-pm["f_b"]
    ne_p, ni_p = e_peak(x, rp, tol=TOL[0]), i_peak(x, rp)
    ns_p = ne_p+C0*nt-ni_p
    charge_ok = ns_b > 0 and ns_p > 0
    floor = dphi+x*TC*rp/(R_T-rp)
    sin2 = (1-dphi/E_B)/g
    beam_ok = g > 1 and E_B > floor and 0 <= sin2 <= 1
    epar_b = E_B-(E_B-dphi)/g
    comp = ns_p/ns_b if charge_ok else None
    e_eff = epar_b*(g/comp)**2 if charge_ok and beam_ok else None
    gam = 1+E_H/ME
    pres_p = (C1*nt*tep+max(ns_p, 0.)*(E_B-dphi))*N0*KEV/1e6
    pres_b = (max(ns_b, 0.)*(E_B-dphi)/g+nh*E_H*(gam+1)/(2*gam))*N0*KEV/1e6
    lim_p, lim_b = (rp*B0)**2/(2*MU0)/1e6, (R_B*B0)**2/(2*MU0)/1e6
    pressure_ok = pres_p < lim_p and pres_b < lim_b
    g_dep = (math.sqrt((rp*B0)**2-2*MU0*pres_p*1e6)/math.sqrt((R_B*B0)**2-2*MU0*pres_b*1e6)
             if pressure_ok else None)
    hot_turn = rel_turn_ratio(E_H, dphi)
    turning_ok = g > 1 and (nh == 0 or (g_dep is not None and g_dep >= hot_turn))
    feasible = charge_ok and beam_ok and pressure_ok and turning_ok and e_eff is not None and e_eff >= SPREADS[0]
    n_w = C0*nt
    Nw, Nh, Nscb = n_w*N0/2.54e19, nh*N0/2.4e19, (e_conn()+nh)*N0/2.4e19
    P_peak = 6.6*V_P(rp)/V_MARS_P*Nw*Nw*math.sqrt(123/tep)
    P_bC = 77*V_B/V_MARS_B*Nh*Nscb
    P_brad = 77*V_B/V_MARS_B*Nh*(R_B*B0/3)**2
    rad_p = thin(n_w, V_P(rp), rp*B0, 3*tep/ME)
    rad_b = thin(nh, V_B, R_B*B0, gam*gam-1)
    U_s = (V_P(rp)*max(ns_p, 0.)+V_B*max(ns_b, 0.))*N0*E_B*KEV/1e6          # MJ
    row = dict(kv=kv, R_p=rp, B0=B0, T_ep=tep, ratio=kind, closure=closure, n_hot_b=nh, pop=pop,
               mixed_geometry=rp == .83, p=pm["p"], n_t=nt, C0=C0, C1=C1, n_i_b=ni_b, n_s_b=ns_b,
               n_s_b_flat_fuel=ns_b_flat, n_e_pass_p=ne_p, n_i_pass_p=ni_p, n_s_p=ns_p, charge_ok=charge_ok,
               beam_floor_keV=floor, sin2_theta_b=sin2, theta_b_deg=math.degrees(math.asin(math.sqrt(sin2)))
               if 0 <= sin2 <= 1 else None, beam_ok=beam_ok, g=g, E_par_b=epar_b, compression=comp,
               E_par_p_eff=e_eff, spreads_admitted=[s for s in SPREADS if e_eff is not None and e_eff >= s],
               pressure_p_MPa=pres_p, pressure_b_MPa=pres_b, vac_p_MPa=lim_p, vac_b_MPa=lim_b,
               pressure_ok=pressure_ok, g_depressed=g_dep, hot_turn_ratio=hot_turn, turning_ok=turning_ok,
               feasible=feasible, F=F_exch(x, rp, tol=TOL[0]), P_V_MW=P_V(x, rp, tep, n_w), thin_p_MW=rad_p,
               thin_b_MW=rad_b, P_peak_C_MW=P_peak, P_b_C_MW=P_bC, P_b_rad_MW=P_brad, P_abs_MW=P_peak+P_bC,
               U_s_MJ=U_s, P_radial_MW="0 (unchecked)")
    row["binding"] = [n for n, ok in (("charge", charge_ok), ("beam", beam_ok), ("pressure", pressure_ok),
                                       ("turning", turning_ok)) if not ok] or \
        ([] if feasible else ["spread below 1 keV"])
    if (kv, rp) in ctx["allow"]:
        al = ctx["allow"][kv, rp]
        dec, worst = al["phi1/local/p"]["M_allow"], min(v["M_allow"] for v in al.values())
        best = max(v["M_allow"] for v in al.values())
        Pabs = row["P_abs_MW"]
        Pmax = max(Pabs, P_peak+P_brad)                       # both barrier transfers are branches
        row.update(M_allow_decision=dec, M_allow_worst=worst, M_allow_best=best,
                   return_needed_MW=max(0., Pabs-dec), return_fraction=max(0., Pabs-dec)/Pabs if Pabs > 0 else 0.,
                   P_abs_le_300=Pabs <= 300., tau_s_min_s=U_s/dec if dec > 0 else None,
                   max_photon_escape=dec/(rad_p+rad_b) if rad_p+rad_b > 0 else None,
                   P_abs_worst_transfer_MW=Pmax, survives_all_branches=feasible and Pmax <= worst,
                   tau_s_min_worst_s=U_s/(worst-Pmax) if worst > Pmax else None)
    return row


def screen(ctx):
    rows = []
    for kv, rp, B0, tep, kind, closure, nh, pop in itertools.product(
            DECIDE, RPS, FIELDS, TEPS, ("nu_half", "eq26"), ("integrated", "on_ray"), HOTS, ("full", "clipped")):
        rows.append(case(ctx, kv, rp, B0, tep, kind, closure, nh, pop))
    return rows


# ---------------------------------------------------------------- acceptance
def acceptance(ctx, a, b):
    chk = {}
    pm = ctx["pump"]
    chk["f_pass_rel"] = {kv: abs(ion_pass(VOLTS[kv], .3, tol=TOL[0])/pm[kv]["f_pass_t280"]-1) for kv in VOLTS}
    chk["t282_f_pass_equals_t280"] = {kv: abs(pm[kv]["f_pass"]/pm[kv]["f_pass_t280"]-1) for kv in VOLTS}
    chk["both_closed_abs"] = abs(ion_pass(1., .3, both=True, tol=TOL[0])-ion_both_closed())
    chk["d0_ion_both"] = abs(ion_pass(1., .3, d=0., both=True, tol=TOL[0])-(1-math.sqrt(.94)))
    chk["d0_e_conn"] = abs(e_conn(0.)-(1-math.sqrt(.94)))
    chk["identity_t282_rel"] = {kv: pm[kv]["identity_rel"] for kv in VOLTS}
    chk["identity_t280_rel"] = {kv: pm[kv]["t280_identity_rel"] for kv in VOLTS}
    chk["F_caps_removed"] = abs(F_exch(5.25, .83, caps=False, tol=TOL[0])-1)
    chk["C_open"] = max(abs(clip(120., 5.25, .83, j, open_=True, tol=TOL[0])-1) for j in (0, 1))
    chk["P_V_lambda1"] = abs(P_V(5.25, .83, TC, .3))
    chk["rad_factor4"] = abs(thin(.02, V_B, 3., 5.78)/thin(.02, V_B, 1.5, 5.78)-4)
    # T-282 saved margins: every row, every deposition
    worst = 0.
    for key, blk in b["budget"].items():
        kv, var = key.split("/")
        rp = .83 if "0.83" in var else .3
        for r in blk["rows"]:
            for dep, m in r["margin_after40_MW"].items():
                worst = max(worst, abs(margin(ctx, kv, rp, r["p"], float(dep), r["phi"], r["eps_pump_value"])-m))
    chk["t282_saved_margins_MW"] = worst
    worst = 0.
    for key, blk in a["budget"].items():
        kv, var = key.split("/")
        tau = [o*blk["multipliers"][s] for o, s in zip(ctx["ref"]["tau"], ("D", "T"))]
        for r in blk["rows"]:
            m = t80.budget(ctx["ref"], ctx["pair"], tau, r["eps_values"], r["p"], .8, r["phi"])["margin_MW"]
            worst = max(worst, abs(m-r["margin_after40_MW"]["0.8"]))
    chk["t280_saved_80pct_margins_MW"] = worst
    sec6 = {("157.5", .3): (53.6, .4), ("180", .3): (49.5, -3.2), ("157.5", .83): (106.4, 52.6),
            ("180", .83): (76.5, 23.5)}
    dev, lin = 0., 0.
    for (kv, rp), want in sec6.items():
        p0, fg = pm[kv]["t280_p"], ctx["ret"][kv, rp]["f_g"]
        for phi, w in zip((0., 1.), want):
            got = 40+margin(ctx, kv, rp, p0, fg, phi, 1.5)
            m8 = margin(ctx, kv, rp, p0, .8, phi, 1.5)
            m1 = margin(ctx, kv, rp, p0, 1., phi, 1.5)
            dev = max(dev, abs(got-w))
            lin = max(lin, abs(got-40-(m8+(m1-m8)/.2*(fg-.8))))
    chk["sec6_room_vs_note_MW"] = dev
    chk["sec6_linear_interpolation_MW"] = lin
    return chk


def passed(chk, tight):
    return dict(
        f_pass=max(chk["f_pass_rel"].values()) <= 2e-4, both=chk["both_closed_abs"] <= 1e-7,
        d0=max(chk["d0_ion_both"], chk["d0_e_conn"]) <= 1e-9, identity_t282=max(chk["identity_t282_rel"].values()) <= 1e-6,
        F_caps=chk["F_caps_removed"] <= 1e-9, C_open=chk["C_open"] <= 1e-9, P_V=chk["P_V_lambda1"] == 0.,
        rad4=chk["rad_factor4"] <= 1e-12, t282_margins=chk["t282_saved_margins_MW"] <= .01,
        t280_margins=chk["t280_saved_80pct_margins_MW"] <= .01, sec6=chk["sec6_room_vs_note_MW"] <= .2,
        tight_density=tight["density"] <= 1e-6, tight_MW=tight["MW"] <= .05)


# ---------------------------------------------------------------- forecast scoring
def forecasts(rows, pump):
    sel = lambda **k: [r for r in rows if all(r[a] == v for a, v in k.items())]
    out = {}
    short = {kv: pump[kv]["f_b"] < e_conn() for kv in DECIDE}
    out["astra_1_bare_fuel_short_elastic"] = dict(fuel=[pump[kv]["f_b"] for kv in DECIDE], needed=e_conn(),
                                                  hit=all(short.values()))
    conv = {kv: pump[kv]["f_b"] >= convexity_floor() for kv in DECIDE}
    out["astra_2_repairs_pass_convexity"] = dict(fuel=[pump[kv]["f_b"] for kv in DECIDE], floor=convexity_floor(),
                                                 hit=all(conv.values()))
    base = dict(R_p=.83, T_ep=120., ratio="nu_half", closure="integrated", B0=5.)
    hot = {kv: (sel(kv=kv, n_hot_b=.02, pop="full", **base)[0]["E_par_p_eff"],
                sel(kv=kv, n_hot_b=.02, pop="clipped", **base)[0]["E_par_p_eff"]) for kv in DECIDE}
    cold = {kv: sel(kv=kv, n_hot_b=0., pop="full", **base)[0]["E_par_p_eff"] for kv in DECIDE}
    ok = all(f is not None and c is not None and 5 <= f <= 40 and c >= f for f, c in hot.values()) and \
        all(e is not None and .3 <= e <= 3 for e in cold.values())
    out["astra_3_kinematic_spreads"] = dict(hot_full_clipped_keV=hot, cold_full_keV=cold, hit=ok,
                                            rule="0.02 hot: full in [5, 40] keV and clipped at least as wide; "
                                                 "no hot: full in [0.3, 3] keV (order 1 keV)")
    onray = {kv: sel(kv=kv, R_p=.83, T_ep=120., ratio="nu_half", closure="on_ray", B0=5., n_hot_b=0., pop="full")[0]
             for kv in DECIDE}
    pk = {kv: r["pressure_p_MPa"] for kv, r in onray.items()}
    out["astra_4_full_onray_pressure"] = dict(peak_MPa=pk, vacuum_MPa=onray["157.5"]["vac_p_MPa"],
                                              hit=all(11 <= v <= 13 and v >= onray[kv]["vac_p_MPa"] for kv, v in pk.items()))
    surv = [r for r in rows if r.get("survives_all_branches")]
    out["astra_5_no_fixed_40MW_survives"] = dict(rows_surviving_all_branches=len(surv), hit=not surv)
    out["fable_1_full_proxy_fails_pressure_5T"] = dict(peak_MPa=pk, hit=all(not r["pressure_ok"] for r in onray.values()))
    cand = [r for r in sel(kv="180", R_p=.83, B0=10., pop="clipped") if r["feasible"]]
    good = [r for r in cand if .2 <= r["return_fraction"] <= .5]
    out["fable_2_clipped_180_083_10T_survivor"] = dict(
        feasible_rows=len(cand), with_return_20_50pct=len(good),
        return_fractions=sorted({round(r["return_fraction"], 4) for r in cand}), hit=bool(good))
    return out


def run():
    a, b, ref, pair, pump, geo, ret, alpha = load_inputs()
    ctx = dict(ref=ref, pair=pair, pump=pump, geo=geo, ret=ret, alpha=alpha, allow={})
    ctx["allow"] = {k: allowances(ctx, *k) for k in MASK}
    rows = screen(ctx)
    TOL[0] = 1e-13                                      # tight repeat for quadrature residuals
    tight_rows = screen(ctx)
    TOL[0] = 1e-11
    dens = ("n_t", "C0", "C1", "n_i_b", "n_s_b", "n_e_pass_p", "n_s_p", "F")
    mw = ("P_V_MW", "thin_p_MW", "thin_b_MW", "P_peak_C_MW", "P_abs_MW")
    tight = dict(density=max(abs(r[k]-t[k]) for r, t in zip(rows, tight_rows) for k in dens),
                 MW=max(abs(r[k]-t[k]) for r, t in zip(rows, tight_rows) for k in mw))
    chk = acceptance(ctx, a, b)
    ok = passed(chk, tight)
    n = len(rows)
    tally = {c: sum(c in r["binding"] for r in rows) for c in ("charge", "beam", "pressure", "turning",
                                                               "spread below 1 keV")}
    doc = dict(test="T-284", spec="notes/t281_plug_support.md section 8", checks=chk, checks_passed=ok,
               tight_quadrature=tight, all_checks_passed=all(ok.values()),
               dip=dict(e_conn=e_conn(), e_flux_in=e_flux_in(), e_mean_in=e_mean_in(), convexity_floor=convexity_floor(),
                        ion_both=ion_both_closed(),
                        ion_pass_fresh={f"{kv}/{rp}": ion_pass(VOLTS[kv], rp, tol=TOL[0]) for kv in VOLTS for rp in RPS}),
               pump=pump, allowances={f"{k[0]}/{k[1]}": v for k, v in ctx["allow"].items()},
               retention={f"{k[0]}/{k[1]}": v for k, v in ret.items()}, alpha_inputs=alpha, rows=rows, rows_total=n, feasible=sum(r["feasible"] for r in rows),
               rejected_by=tally, forecast=forecasts(rows, pump),
               notes=["Densities over n0; pressures MPa; powers MW both ends; P_radial set to 0 and unchecked.",
                      "R_p = 0.83 rows combine the flat-cell T-282 pump with the 0.83 direct losses (mixed geometry); "
                      "trapped fuel at b kept at its flat archived value (sensitivity flag); passing fuel at b "
                      "recomputed for the actual R_p, n_s_b_flat_fuel uses the archived flat total.",
                      "R_p = 0.39 rows are a field and charge check only (no budget).",
                      "M_allow decision branch: phi = 1, nominal p, measured pumped energy, helium out at 45 keV."],
               sources={p.relative_to(ROOT).as_posix(): digest(p.read_bytes())
                        for p in (HERE, T280, T282, T276, ROOT/"scripts/t280_reprice.py", ROOT/"scripts/t275_closure.py")})
    if not doc["all_checks_passed"]:
        print(json.dumps(dict(checks=chk, passed=ok, tight=tight), default=str), flush=True)
        raise SystemExit("T-284 acceptance failed: nothing written")
    data = encode(json.loads(json.dumps(doc, default=lambda o: o.item() if hasattr(o, "item") else str(o))))
    for path in (OUT, BACKUP/OUT.name):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        if digest(path.read_bytes()) != digest(data):
            raise ValueError(f"readback {path}")
    print(digest(data), json.dumps(dict(feasible=doc["feasible"], rows=n, rejected_by=tally)), flush=True)
    return 0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("run",))
    parser.parse_args()
    return run()


if __name__ == "__main__":
    raise SystemExit(main())
