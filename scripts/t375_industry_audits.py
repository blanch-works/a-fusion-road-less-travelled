"""T-375: six cheap industry audits (notes/t374_sweep_revisit.md, "Cheap audits in order").

Checks of published arithmetic and of whether each paper addresses the item; not verdicts on the companies.
Every input carries paper, page and table / equation / text location.  Each mode reproduces a printed number in
the authors' own convention where the paper prints one (TAE prints none: only a nominal comparison), then runs
the lab check, and states the margin against the paper's own claim with the one assumption that would flip it.

Modes (Rule W launcher, CPU): realta | pacific | novatron | zap | zapq | tae | gf | collect.
Realta uses the lab's helium operator and clock (t362_helium_debt.lifetimes: T-277 mask, T-313 helium tensor on
the D/T bath, isotropic thermal source at 1.5 T_i, T-278 meshes 1-2 extrapolated as T-350 does); no T-350 host.
"""
import argparse
import json
import math
import sys
from pathlib import Path
from time import process_time

from scipy.optimize import brentq

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import zero_d_advanced_fuels as fuel  # noqa: E402

ROOT = HERE.parent.parent
OUT = ROOT/"findings/t375_industry_audits.json"
CACHE = ROOT/"logs/t375"
E = 1.602176634e-19

FRANK25 = "Frank et al. 2025, J. Plasma Phys. 91, E110"
FRANKC = "Frank et al. 2026, J. Plasma Phys. 92, E94 (corrigendum)"
AMPS = "Pacific Fusion 2025, arXiv:2504.10680 (AMPS), page numbers of the PDF"
SCH = "Scheffel et al. 2025, Nucl. Fusion 65, 066011"
ZHANG = "Zhang et al. 2019, Phys. Rev. Lett. 122, 135001 (arXiv:1806.05894v4 pages)"
GOTA = "Gota et al. 2024, Nucl. Fusion 64, 112014"
HOWARD = "Howard et al. 2026, Nucl. Fusion 67, 026048"


def inp(value, paper, page, where):
    return dict(value=value, paper=paper, page=page, where=where)


def vals(I):
    return {k: d["value"] for k, d in I.items()}


# ================================================================ 1 Realta (Frank 2025 + corrigendum)
def realta_inputs():
    t1 = "table 1"
    return dict(
        a0=inp(1.62, FRANKC, 3, t1+", central cell a0 [m]"),
        length=inp(50., FRANKC, 3, t1+", central cell length [m]"),
        Bm=inp(25., FRANKC, 3, t1+", Bm [T] (throat)"),
        B0c=inp(1.62, FRANKC, 3, t1+", central cell B0 [T]"),
        B0p=inp(6.5, FRANKC, 3, t1+", end plug B0 [T]"),
        nc=inp(5.1e19, FRANKC, 3, t1+", central cell ne0 [m^-3]"),
        np=inp(2.03e20, FRANKC, 3, t1+", end plug ne0 [m^-3]"),
        Ti=inp(42., FRANKC, 3, t1+", central cell Ti [keV]"),
        Te=inp(50., FRANKC, 3, t1+", central cell Te [keV]"),
        phip=inp(230., FRANKC, 3, t1+", end plug phi [kV]"),
        phic=inp(160., FRANKC, 3, t1+", central cell phi [kV]"),
        Pfus=inp(633., FRANKC, 3, t1+", Pfus [MW]"),
        PRF=inp(20., FRANKC, 3, t1+", central cell PRF [MW]"),
        PNBI=inp(35., FRANKC, 3, t1+", end plug PNBI [MW]"),
        Q=inp(7.0, FRANKC, 3, t1+", Q"))


def stix_fast_time(n_e, Te, Ti):
    """Fast-alpha slowing time 3.52 MeV -> 1.5 T_i on electrons and D/T (t276_alpha.stix IPP forms, lab lnL)."""
    lnl = fuel.coulomb_log_e(n_e, Te)
    ts = 6.27e8*(4.001506/4)*(Te*1e3)**1.5/(n_e*1e-6*lnl)
    ec = 14.8*Te*4.001506*(.5/2.013553+.5/3.015501)**(2/3)
    t = ts/3*math.log((1+(3520./ec)**1.5)/(1+(1.5*Ti/ec)**1.5))
    return dict(lnL=lnl, t_s=ts, E_c_keV=ec, t_slow=t)


def realta(check=lambda: None, meshes=(1, 2)):
    import t362_helium_debt as H
    I = realta_inputs()
    v = vals(I)
    control = dict(
        Q=dict(printed=v["Q"], ours=v["Pfus"]/(2*v["PNBI"]+v["PRF"]),
               convention="Q = P_fus / (2 P_NBI + P_RF), two end plugs (corrigendum table 1)"),
        potential_kV=dict(printed=v["phip"]-v["phic"], ours=v["Te"]*math.log(v["np"]/v["nc"]),
                          convention="Boltzmann electrons, e(phi_p - phi_c) = T_e ln(n_p / n_c)"))
    V = math.pi*v["a0"]**2*v["length"]
    births = v["Pfus"]*1e6/(17.6e6*E)
    allow = .05*v["nc"]*V/births
    x = (v["phip"]-v["phic"])/v["Ti"]                     # fuel barrier in T_i units; He sees 2x
    rt, rp = v["Bm"]/v["B0c"], v["B0p"]/v["B0c"]
    clock = H.CLOCK_HE*(v["Ti"]/30.)**1.5*(5e19/v["nc"])
    brackets = {"throat_at_zero_potential": (rt, rp), "full_potential_at_throat": (rt, rt)}
    res = {}
    for name, (r, p) in brackets.items():
        pts = []
        for k in meshes:
            check()
            pts.append(H.lifetimes("He", r, p, x, H.t8.MESHES[k]))
        tau = [q["mean_exit"]*clock for q in pts]
        ext = 2*tau[-1]-tau[-2] if len(tau) > 1 else tau[-1]
        prin = [q["principal"]*clock for q in pts]
        res[name] = dict(rt=r, rp=p, chi_He=2*x, meshes=[list(H.t8.MESHES[k]) for k in meshes], points=pts,
                         placement="assumed field placement (lab scenario, vacuum ratios; no ordering around the real "
                                   "finite-beta profile is guaranteed)",
                         mean_exit_s=tau, principal_s=prin, mean_exit_extrap_s=ext,
                         mesh_shift=abs(tau[-1]/tau[-2]-1) if len(tau) > 1 else None,
                         ratio_to_thermal_allowance_if_all_thermalise=ext/allow,
                         arrival_fraction_permitted_thermal_only=min(1., allow/ext))
    fast = stix_fast_time(v["nc"], v["Te"], v["Ti"])
    fast_inventory = births*fast["t_slow"]
    allow_fast = (.05*v["nc"]*V-fast_inventory)/births
    lo = min(r["mean_exit_extrap_s"] for r in res.values())
    return dict(inputs=I, control=control, volume_m3=V, births_per_s=births,
                thermal_allowance_if_all_thermalise_s=allow,
                allowance_note="the 5 % thermal ash cap is the lab's, not the paper's",
                clock_He_s=clock, barrier_fuel_Ti=x, brackets=res,
                model="lab axial-only, trace, ion-only helium estimate at the corrected design point; no radial or "
                      "driven exhaust term (the T-374 radial term is absent); table averages used as uniform values",
                fast=dict(fast, inventory=fast_inventory, fraction_of_ash_budget=fast_inventory/(.05*v["nc"]*V),
                          note="only if every birth is retained to handoff; for partial escape subtract the mean fast "
                               "time over all births; not to be combined with the thermal-only allowance"),
                allowance_if_every_birth_retained_s=allow_fast,
                margin=dict(axial_estimate_lower_placement_s=lo,
                            claim="the paper recognises central-cell alpha accumulation and proposes drift pumping "
                                  "without sizing it (Frank 2025 section 3, p. 18)"),
                paper_addresses=dict(Frank2025="Section 3, p. 18: 'Alpha particles are well confined in the central cell "
                                     "by the end plug's ambipolar potential. Without a method to deconfine them, they will "
                                     "accumulate.' Drift pumping is proposed; no removal rate, inventory or power is given.",
                                     corrigendum="No helium or ash item."),
                flip="radial or driven helium exhaust (absent from the lab model, not sized in the paper), or fewer "
                     "alphas reaching the thermal population (the thermal-only cap permits arrival fractions up to "
                     "'arrival_fraction_permitted_thermal_only')")


# ================================================================ 2 Pacific Fusion (AMPS)
def pacific_inputs():
    t = "table 1"
    return dict(
        E_store=inp(80., AMPS, 15, t+", energy stored in capacitors (Be and Al DS) [MJ]"),
        E_target_Be=inp(8.3, AMPS, 15, t+", energy delivered to target, Be [MJ]"),
        E_target_Al=inp(8.4, AMPS, 15, t+", energy delivered to target, Al [MJ]"),
        Y_Be=inp(109., AMPS, 15, t+", nuclear energy yield, Be [MJ]"),
        Y_Al=inp(380., AMPS, 15, t+", nuclear energy yield, Al [MJ]"),
        Gf_Be=inp(1.36, AMPS, 15, t+", facility gain, Be"),
        Gf_Al=inp(4.75, AMPS, 15, t+", facility gain, Al"),
        Y_plant=inp(816., AMPS, 15, "text below table 1: 65 MA scaling, 816 MJ, Q_f >~ 7 (an inequality; the text "
                                    "extract loses the sign); the stored energy for that case is not given"),
        pulse_fraction=inp(.9, AMPS, 7, "section 2.3 text: ~90 % of stored energy to the electrical pulse (separate "
                                        "from charger efficiency)"))


def pacific():
    I = pacific_inputs()
    v = vals(I)
    control = dict(Gf_Be=dict(printed=v["Gf_Be"], ours=v["Y_Be"]/v["E_store"]),
                   Gf_Al=dict(printed=v["Gf_Al"], ours=v["Y_Al"]/v["E_store"]),
                   convention="facility gain = fusion yield / energy stored in the capacitors")

    def net(Y, eta_th=.4, M=1., eta_ch=1., r=0.):
        return eta_th*M*Y-(1-r)*v["E_store"]/eta_ch
    rows = []
    for case in ("Be", "Al"):
        Y = v["Y_"+case]
        rows.append(dict(case=case, Y=Y, base=net(Y),
                         eta_charger={str(e): net(Y, eta_ch=e) for e in (1., .9, .8)},
                         recovery={str(r): net(Y, r=r) for r in (0., .25, .5)},
                         blanket_M={str(m): net(Y, M=m) for m in (1., 1.15)},
                         recovery_for_zero=max(0., 1-.4*Y/v["E_store"]),
                         eta_th_M_for_zero=v["E_store"]/Y))
    plant = dict(Y=v["Y_plant"], note="65 MA scaling with Q_f >~ 7; its stored energy is not given, so no plant "
                                      "electricity balance follows (not computed)")
    return dict(inputs=I, control=control, conventions=dict(eta_th=.4, blanket_M=1., charger=1., recovery=0.,
                                                            auxiliaries=0.,
                                                            source="lab convention (T-374 note), not the paper's; "
                                                                   "results are before other loads"),
                rows=rows, plant_scaling=plant,
                margin=dict(Be_MJ_per_shot=rows[0]["base"], Al_MJ_per_shot=rows[1]["base"],
                            claim="facility gain > 1 on the DS (table 1); a separate 65 MA scaling with Q_f >~ 7 "
                                  "(p. 15)"),
                paper_addresses="The paper does not give a per-shot electricity balance, a thermal conversion "
                                "efficiency, a blanket multiplier or stored-energy recovery; 'energy recovery and heat "
                                "exchange' is listed as a chamber design item (p. 25) without numbers.",
                flip="recovering at least the 'recovery_for_zero' share of the stored energy each shot, or "
                     "eta_th x M >= 0.73 at 109 MJ")


# ================================================================ 3 Novatron (Scheffel 2025)
def novatron_inputs():
    return dict(
        Q_target=inp(30., SCH, 2, "abstract: Q >= 30 of fusion power to heating power"),
        R_M=inp(10., SCH, 11, "Eq. (41)-(42) text: R_M = 10"),
        X25=inp(2.5, SCH, 11, "Eq. (41): (e dphi + Psi)/T_i = 2.5 gives tau_i = 92 tau_ii"),
        tau41=inp(92., SCH, 11, "Eq. (41)"),
        tau42=inp(2.2e3, SCH, 11, "Eq. (42), (e dphi + Psi)/T_i = 5"),
        dphi_Tic=inp(5., SCH, 12, "Eq. (46) text: e dphi / T_ic = 5"),
        np_nM=inp(10., SCH, 12, "Eq. (46) text: n_p0 / n_M = 10 (and 100)"),
        Tep_Tec=inp(2.5, SCH, 12, "Eq. (46): T_ep / T_ec = 2.5 (1.9 at 100)"),
        Tc=inp(20., SCH, 11, "Eq. (43): T = 20 keV case"),
        Q43_DT=inp(340., SCH, 11, "Eq. (43): D-T Q = 3.4e2 at 20 keV"),
        Tec_eq_Tic=inp(1., SCH, 11, "Eq. (44): T_ec = T_ic; Eq. (45) assumes n_p0 = n_c0"),
        Q_def=inp("P_fus / (3 n T / tau_E)", SCH, 6, "Eq. (14): Q = P_fus / P_in, P_in = 3 n T / tau_E"))


def novatron():
    I = novatron_inputs()
    v = vals(I)
    rm = v["R_M"]

    def tau40(X):
        return math.sqrt(math.pi)/2*(rm+1)/rm*math.log(2*rm+2)*X*math.exp(X)
    control = dict(Eq46=dict(printed=[2.5, 1.9], ours=[1+5/(1+math.log(10)), 1+5/(1+math.log(100))]),
                   Eq41_42=dict(printed=[v["tau41"], v["tau42"]], ours=[tau40(2.5), tau40(5.)]),
                   convention="Eq. (45) T_ep/T_ec = 1 + (e dphi/T_ic)/(1 + ln(n_p0/n_M)); Eq. (40) Cohen-Pastukhov")
    Tep = [v["Tc"]*q for q in control["Eq46"]["ours"]]          # 50.3 / 37.8 keV for the chosen centre
    return dict(inputs=I, control=control, T_ep_keV=Tep,
                heating_allowance_MW_per_GW_fusion=1e3/v["Q_target"],
                allowance_note="all heating at Q >= 30 (an aim, p. 2); plug and wave demand unresolved",
                open_items=["plug volumes and operating profiles (relative peak densities only are given)",
                            "plug electron heating and ponderomotive (wave) barrier power",
                            "electrostatic isolation of plug electrons (discussed, p. 12)",
                            "plug ion supply and end losses"],
                blocked="blocked on input: plug volume, plug density profile and plug drive power; the paper gives "
                        "none, so no plug demand is computed",
                margin=dict(claim="Q >= 30 aim (abstract, p. 2); Eq. (43) D-T Q ~ 3.4e2 at 20 keV",
                            note="Eq. (14) counts P_in = 3nT/tau_E of the central cell; plug and wave demand are "
                                 "outside it"),
                paper_addresses="The paper does not size plug heating or the wave barrier power; it allows extra wave "
                                "support and discusses electrostatic isolation (p. 12).",
                flip="plug and wave demand together below 33.3 MW per GW of fusion (with the central heating)")


# ================================================================ 4 Zap (Zhang 2019)
def zap_inputs():
    return dict(
        Y=inp(1.25e5, ZHANG, 4, "text: (1.25 +- 0.45) x 10^5 neutrons/pulse, 36 % uncertainty"),
        Y_rel_err=inp(.36, ZHANG, 4, "text: 36 % uncertainty"),
        tau=inp(5e-6, ZHANG, 4, "text: neutron-emission pulse length 5 us"),
        ni0=inp(1e23, ZHANG, 4, "Eq. (1) parameters: peak ion density 10^17 cm^-3"),
        fD=inp(.2, ZHANG, 4, "Eq. (1) parameters: n_D = 0.2 n_i"),
        r0=inp(3e-3, ZHANG, 4, "Eq. (1) parameters: pinch radius r0 = 0.3 cm"),
        length=inp(.5, ZHANG, 4, "Eq. (1) parameters: pinch length 50 cm"),
        T_meas=inp([1., 2.], ZHANG, 1, "abstract: plasma temperatures of 1-2 keV (Fig. 4(b), p. 3)"),
        T_inferred=inp([1.1, 1.3], ZHANG, 4, "text: Eq. (1) gives an ion temperature of 1.1-1.3 keV"),
        profile=inp("n_i(r) = n_i0 / [1 + (r/r0)^2]", ZHANG, 4, "Bennett-type profile as printed (exponent 1)"))


def zap():
    I = zap_inputs()
    v = vals(I)
    nD0 = v["fD"]*v["ni0"]
    profiles = {"as_printed_exp1": math.pi*v["r0"]**2*nD0**2}   # printed law, full radial integral; variants in zapq

    def sv(T):
        return fuel.bosch_hale_sv("DDn", T)*1e-6

    def T_for(Y, prof):
        need = 2*Y/(profiles[prof]*v["length"]*v["tau"])
        return brentq(lambda T: sv(T)-need, .2, 100.), need
    control = {}
    for prof in profiles:
        lo, _ = T_for(v["Y"]*(1-v["Y_rel_err"]), prof)
        mid, need = T_for(v["Y"], prof)
        hi, _ = T_for(v["Y"]*(1+v["Y_rel_err"]), prof)
        control[prof] = dict(T_keV=[lo, mid, hi], sv_needed_m3_s=need)
    control["printed_ion_keV"] = v["T_inferred"]
    control["convention"] = ("Eq. (1): Y = 1/2 int n_D^2 <sv>_DD->n 2 pi r dr l tau, Bosch-Hale D(d,n)3He, uniform "
                             "temperature, full radial integration over the 50 cm column")
    return dict(inputs=I, control=control,
                statement="With the printed density law and dimensions, a uniform-temperature full-column evaluation "
                          "of Eq. (1) gives 0.63-0.70 keV from the count uncertainty, below the printed 1.1-1.3 keV "
                          "ion temperature (p. 4).",
                margin=dict(claim="yield consistent with thermonuclear production at the measured temperature (p. 4)"),
                paper_addresses="Eq. (1) is the paper's own check; it gives no radial integration limit and no "
                                "temperature profile, and no shot-matched density and temperature history for the "
                                "yield ensemble.",
                charitable_readings=["a small hot region (e.g. a hot radius of about 0.56 mm under the printed density "
                                     "law at 1.2 keV, hand estimate)",
                                     "a different joint density and temperature history over the neutron plateau"],
                flip="the emitting integral (radial limit, temperature profile, joint density-temperature history), "
                     "which the measurements leave open")


def zap_quadrature():
    """Note check 2: printed profile frozen; direct radial quadrature and the tabulated D(d,n) rate (B&H table VIII)."""
    from scipy.integrate import quad
    v = vals(zap_inputs())
    nD0, r0 = v["fD"]*v["ni0"], v["r0"]
    tab = {.5: 1.169e-24, 1.: 9.933e-23, 1.5: 8.284e-22, 2.: 3.110e-21}   # cm^3/s, as tests/test_zero_d_advanced_fuels
    Ts = sorted(tab)

    def sv_tab(T):                                               # ln(sv) linear in T^(-1/3) (Gamow form), m^3/s
        i = max(k for k in range(len(Ts)-1) if Ts[k] <= T) if T >= Ts[0] else 0
        a, b = Ts[i], Ts[i+1]
        g, ga, gb = T**(-1/3), a**(-1/3), b**(-1/3)
        return math.exp(math.log(tab[a])+(g-ga)/(gb-ga)*math.log(tab[b]/tab[a]))*1e-6
    out = dict(fit_over_table={str(T): fuel.bosch_hale_sv("DDn", T)/tab[T]-1 for T in Ts})
    for name, p, b in (("printed_p1_b_r0", 1, r0), ("fixed_half_width_p2", 2, r0/math.sqrt(math.sqrt(2)-1))):
        area = quad(lambda r: 2*math.pi*r*(nD0/(1+(r/b)**2)**p)**2, 0, math.inf, limit=200)[0]
        row = dict(p=p, b_m=b, area_quad=area, area_analytic=math.pi*b*b*nD0**2/(2*p-1))
        row["quad_rel"] = row["area_quad"]/row["area_analytic"]-1
        for lab, f in (("fit", lambda T: fuel.bosch_hale_sv("DDn", T)*1e-6), ("table", sv_tab)):
            row["T_keV_"+lab] = [brentq(lambda T: f(T)-2*y/(area*v["length"]*v["tau"]), .5, 2.)
                                 for y in (v["Y"]*(1-v["Y_rel_err"]), v["Y"], v["Y"]*(1+v["Y_rel_err"]))]
        out[name] = row
    out["printed_ion_keV"] = v["T_inferred"]
    return out


# ================================================================ 5 TAE (Gota 2024)
def tae_inputs():
    return dict(
        W=inp(13e3, GOTA, 2, "abstract: approximate total plasma energy ~13 kJ (also p. 13); a separate summary from "
                             "the 40 ms duration"),
        P_max=inp(20e6, GOTA, 4, "section 2: injected neutral power up to ~20 MW (includes neutralisation); a ceiling"),
        P_15=inp(13e6, GOTA, 4, "section 2: ~13 MW with all 15 keV beams"),
        shine=inp(.15, GOTA, 9, "section 3.3: shine-through 15 +- 5 % for the figure 8(a) data set (not used)"),
        beams=inp([8, 140., 15e3], GOTA, 4, "section 2: eight injectors, ~140 A each, 15 keV (four tunable 15-40)"),
        pairing=inp("figure 4 pairs peak total energy with injected neutral power", GOTA, 5, "figure 4 (pp. 5-7)"))


def tae():
    I = tae_inputs()
    v = vals(I)
    nb, amp, volt = v["beams"]
    control = dict(ion_source_MW=nb*amp*volt/1e6, printed_input_MW=v["P_15"]/1e6,
                   ratio=v["P_15"]/(nb*amp*volt),
                   printed_number_to_reproduce=False,
                   convention="no printed derived number to reproduce; only a nominal comparison of 8 x 140 A x 15 kV "
                              "with the stated ~13 MW")
    W = v["W"]
    bounds = dict(W_over_P_at_least_ms_20MW_ceiling=W/v["P_max"]*1e3, W_over_P_at_13MW_ms=W/v["P_15"]*1e3,
                  note="inequality: injected neutral power, not electrical and not absorbed; neither stored energy "
                       "nor injected power fixes the loss power")
    return dict(inputs=I, control=control, bounds=bounds,
                blocked="blocked on input: absolute absorbed (or injected) power per figure 8(a) bin; the figure gives "
                        "I_inj normalised to I_nominal after duct losses, so no per-bin W/P pairing can be made",
                margin=dict(claim="~13 kJ and sustainment to ~40 ms (separate summaries)",
                            W_over_P_lower_bound_ms=bounds["W_over_P_at_least_ms_20MW_ceiling"]),
                paper_addresses="Figure 4 relates peak stored energy to injected neutral power; the paper gives no "
                                "absorbed-power pairing for figure 8 and no energy confinement time.",
                flip="13 kJ reached well below the 20 MW ceiling, which raises the W/P scale")


# ================================================================ 6 General Fusion (Howard 2026)
def gf_inputs():
    t2 = "table 2 (filtered AXUV ratios)"
    return dict(
        LMC9=inp(dict(t0=3.50, Te0=239., s0=57., t1=6.38, Te1=546., s1=100.), HOWARD, 25, t2+", LMC-9"),
        LMC11=inp(dict(t0=2.49, Te0=210., s0=53., t1=5.47, Te1=667., s1=134.), HOWARD, 25, t2+", LMC-11"),
        dens9=inp(dict(factor=8., t=6.55), HOWARD, 20, "section 3.2: core density x8 for LMC-9 at 6.55 ms"),
        dens11=inp(dict(factor=10., t=5.36), HOWARD, 20, "section 3.2: core density x10 for LMC-11 at 5.36 ms"),
        claim=inp("more than a three-fold increase in electron temperature, ten-fold density", HOWARD, 2, "abstract"),
        model=inp("pV^(5/3) constant in the ideal adiabatic case", HOWARD, 53, "appendix, ISM-plasma Eqs. (22)-(23)"))


def gf():
    I = gf_inputs()
    v = vals(I)
    control = dict(max_Te_ratio_table2=v["LMC11"]["Te1"]/v["LMC11"]["Te0"], printed="more than three-fold",
                   convention="T_e(final) / T_e(initial) from table 2")
    rows = []
    for shot, dk in (("LMC9", "dens9"), ("LMC11", "dens11")):
        s, d = v[shot], v[dk]
        ratio = s["Te1"]/s["Te0"]
        need = d["factor"]**(2/3)
        rows.append(dict(shot=shot, density_factor=d["factor"], Te_ratio=ratio, ideal_ratio=need,
                         fraction_of_ideal=ratio/need, time_mismatch_ms=s["t1"]-d["t"]))
    return dict(inputs=I, control=control, rows=rows,
                margin=dict(claim="over three-fold electron heating with ten-fold density (abstract)",
                            fraction_of_ideal=[r["fraction_of_ideal"] for r in rows],
                            note="ratios against the ideal (n2/n1)^(2/3) from nearby core-density measurements, with "
                                 "unmatched sampling and timing; the paper's uncertainties are not independent "
                                 "standard errors, so no significance is attached"),
                paper_addresses="The paper's model (section 4.5, pp. 39-42) already includes compression, Ohmic "
                                "heating, exchange and transport; it does not set the measured ratio against the "
                                "ideal (n2/n1)^(2/3) factor.",
                flip="a smaller core density rise where the AXUV ratios sample (x3.45 / x5.66 would close the two "
                     "gaps)")


# ================================================================ driver
MODES = dict(realta=realta, pacific=pacific, novatron=novatron, zap=zap, zapq=zap_quadrature, tae=tae, gf=gf)


def save(name, obj):
    CACHE.mkdir(parents=True, exist_ok=True)
    (CACHE/f"{name}.json").write_text(json.dumps(obj, indent=1, default=float))


def collect():
    doc = dict(test="T-375", note="checks of published arithmetic, not verdicts on the companies")
    for m in MODES:
        p = CACHE/f"{m}.json"
        if p.exists():
            doc[m] = json.loads(p.read_text())
    OUT.write_text(json.dumps(doc, indent=1, default=float))
    print("wrote", OUT, [m for m in MODES if m in doc], flush=True)


def main():
    from opentrap.runctl import PauseRequest, lower_priority
    ap = argparse.ArgumentParser()
    ap.add_argument("modes", nargs="*", default=[m for m in MODES])
    args = ap.parse_args()
    pause = PauseRequest()
    if pause.requested():
        sys.exit(3)
    lower_priority("idle")

    def check():
        if pause.requested():
            raise InterruptedError("PAUSE")
    for m in args.modes:
        if m == "collect":
            continue
        check()
        c0 = process_time()
        r = MODES[m](check) if m == "realta" else MODES[m]()
        r["cpu_s"] = process_time()-c0
        save(m, r)
        print(m, f"{r['cpu_s']:.2f} cpu s", flush=True)
    collect()


if __name__ == "__main__":
    main()
