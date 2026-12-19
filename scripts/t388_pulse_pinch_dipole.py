# Requires Simpson2026b Table 9 text via T-369 (not distributed).
"""T-388 items 2 (including 2b), 7, 8 and 9. Rule W CPU, --mode all --save.
Use --mode 2, 7, 8 or 9 for one item on stdout. A control failure stops
that item before scoring. The saved file requires a complete successful run.
"""
import argparse
import json
import math
from pathlib import Path
import sys
import time

import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import frc_measured_corner as corner
import t240_pulse as pulse
import t342_extrap_window as pinch
import t355_council18_screens as screens
import t369_industry_power_checks as power
import t375_industry_audits as audit
import t386_review4_checks as review
import zero_d_advanced_fuels as fuel

OUT = ROOT / "findings/t388_pulse_pinch_dipole.json"


def check(label, x, expected, *, tol=None, rel=1e-6):
    if not math.isfinite(x) or not math.isclose(
        x, expected, abs_tol=tol or 0., rel_tol=rel if tol is None else 0.
    ):
        raise ValueError(f"{label}: {x} vs {expected}")


def score(lo, hi):
    """Closed endpoints, allowing an infinite supremum. Preserve the small miss."""
    if not 0 <= lo <= hi:
        raise ValueError("invalid burden interval")
    if hi <= 1:
        return "M"
    if lo >= 2:
        return "O"
    return "D" if lo <= 1 else "miss"


def bank_controls():
    lab = power.bank()
    check("bank ledger", lab["worst_closure"], 0, tol=1e-6)
    check("50 MW q", lab["q_needed_r95_50MW_eta06"], .25)
    rows = [row for row in lab["rows"] if row["b"] == 0 and row["eta_f"] == .6]
    tests = []
    for q, mw, r in ((.01, 0, .994), (.25, 50, .95)):
        row, = [x for x in rows if x["q"] == q and x["P_target_MW"] == mw]
        check("bank return", row["r_required"], r)
        tests.append(row)
    return tests


def yield_for_net(bank_J, net_J, r0, eta):
    """r0 counts the total return from a zero-fusion shot."""
    return (net_J + (1-r0)*bank_J)/eta


def illustration():
    bank, hz, net, transfer = 1e9, 10., 100e6, 10e6
    target = net/hz
    check("electric output per pulse", target, 10e6)
    check("transfer fraction", transfer/bank, .01)
    check("circuit Q floor", bank/target, 100)
    check("strict return threshold", 1-target/bank, .99)
    check("lossless", yield_for_net(bank, 0., 1., 1.), 0.)
    markers = []
    for eta in (.4, .6, .8, 1.):
        for r0 in (0., .99, 1.):
            y = yield_for_net(bank, target, r0, eta)
            ref = power.bank([y/bank], [0], [eta], [net], bank, hz)["rows"][0]
            check("return inverse", ref["r_required"], r0, tol=1e-12)
            check("output closure", eta*y-(1-r0)*bank, target)
            markers.append(dict(eta_f=eta, r0=r0, yield_required_J=y))
    splits = []
    for circuit, other in ((10e6, 0.), (5e6, 5e6)):
        r0 = 1-(circuit+other)/bank
        splits.append(dict(circuit_loss_J=circuit, other_loss_J=other, r0=r0,
                           r_circuit=1-circuit/bank, Q_circuit=bank/circuit,
                           circuit_pass=circuit < target, eta_f=.6,
                           yield_required_J=yield_for_net(bank, target, r0, .6)))
    return dict(bank_J=bank, output_W=net, rate_Hz=hz, transfer_J=transfer,
                r_circuit_strictly_above=.99, circuit_Q_strictly_above=100,
                r0_interval="[0,1]", eta_f_interval="(0,1]", markers=markers,
                same_r0_different_circuit_losses=splits,
                verdict="D", unknown="fusion yield and zero-fusion recovery, conversion")


GEOMETRY = {"large": (10., 1., .5), "small": (2., .25, .3)}
FIELD, TI, ETA = 20., 50., .1
COIL, ANCHOR = .45, .143
# Hoffman & Slough PDF p 10, energy lifetime, no additional parameters.
# The prefactor cancels when normalising to the same hot D observation.
FITS = {"fig10": (.75, 1.97, -.985), "table_iii": (.43, 2.16, -1.48)}


def scale(fit, x_ratio, radius_ratio, rho_ratio):
    a, b, c = FITS[fit]
    return x_ratio**a * radius_ratio**b * rho_ratio**c


def ring_sensitivity(lab):
    """T-386 A keeps a/r_coil fixed (T-330 line 78) and uses printed deposition."""
    a, t = lab["anchor"], lab["target"]
    ti0 = (a["T_sum_eV"]-a["Te_eV"])/1000
    rho = (a["B_kG"]*.1/t["B_T"])*math.sqrt(t["mass_u"]*t["Ti_keV"]/(a["mass_u"]*ti0))
    radius = t["radius_m"]/(a["radius_cm"]*.01)
    check("T386 Fig 10", scale("fig10", 1., radius, rho), lab["factor"])
    factor = scale("table_iii", 1., radius, rho)
    times = [us*1e-6*factor for us in lab["anchor_us"]]
    result = dict(target=t, x_ratio=1., x_s=ANCHOR/COIL, implied_coil_m=t["radius_m"]*COIL/ANCHOR,
                  rho_ratio=rho, radius_ratio=radius, factor=factor, fit_s=times,
                  convention="T-330 line 78 fixed a/r_coil, T-386 A rounded deposition")
    for key in ("corrected_total_loss", "old_allocated_channel"):
        rows = []
        for case in lab[key]["cases"]:
            bounds = [case["required_s"]/s for s in reversed(times)]
            for x, y in zip(bounds, case["shortfall"], strict=True):
                check("T386 rescaling", x*factor, y*lab["factor"])
            rows.append(dict(case, shortfall=bounds))
        result[key] = dict(cases=rows, shortfall=[rows[0]["shortfall"][0], rows[-1]["shortfall"][1]])
    return result


def coeff(mult):
    return 3e-15*(mult/(2*fuel.MU0*fuel.KEV))**.6


def frc_controls():
    lab = review.part_a()
    check("T386 factor", lab["factor"], 109.92, tol=.005)
    for k, bounds in (("corrected_total_loss", (28.10, 69.41)),
                      ("old_allocated_channel", (38.27, 101.22))):
        for x, y in zip(lab[k]["shortfall"], bounds, strict=True):
            check(k, x, y, tol=.005)
    check("LSX radius", lab["anchor"]["radius_cm"]*.01, ANCHOR)
    check("LSX coil", COIL*2, .90)
    check("LSX size exponent", lab["exponent"], 1.97)
    for key, value in dict(B_kG=7.6, T_sum_eV=1500., Te_eV=500., tau_us=63., spread_us=11.).items():
        check(key, lab["anchor"][key], value)
    check("keV", fuel.KEV, 1.602176634e-16)
    check("MeV", fuel.MEV, 1000*fuel.KEV)
    check("pressure", power.PB, FIELD**2/(2*fuel.MU0))
    bh = {f"{t:g} {k}": fuel.bosch_hale_sv(k, t)/v-1
          for t, d in power.BH_PUBLISHED.items() for k, v in d.items()}
    check("Bosch-Hale", max(map(abs, bh.values())), 0, tol=.01)
    table = {"brems_10": (12e9, 12e9), "fusion_10": (8e9, 2.2e9),
             "fusion_50": (140e9, 16e9)}
    if table != power.TABLE1:
        raise ValueError("Nicolas Table 1 columns")
    states = []
    for ti, ch, br, tol in ((10., 1.58, 15., .05), (50., 12.44, 1.36, .005)):
        s = power.slice_(ti, ETA)
        check("charged GW/m3", s["charged_W_m3"]/1e9, ch, tol=.005)
        check("radiation GW/m3", s["brems_rel"]/1e9, br, tol=tol)
        states.append(s)
    ex = power.exchange_si(states[1]["n"], TI, TI*ETA)
    check("exchange SI/cgs", ex["rel_dev"], 0., tol=.02)
    check("exchange us", ex["clock_s"]*1e6, 58, tol=.5)
    eq28 = 1.4*(2+3*ETA)**2/FIELD**2
    check("Eq 28 ms", eq28*1e3, 18.5, tol=.05)
    c15 = 1.5*math.sqrt(2)/(2*fuel.MU0*.021)
    check("Eq 14 species coefficient", coeff(1), .021, rel=.1)
    check("Eq 15", c15, 4.1e7, rel=.1)
    cs = {}
    for name, (length, rc, x) in GEOMETRY.items():
        beta = 1-x*x/2
        check("beta", beta, .875 if name == "large" else .955)
        c = c15*length**(-.5)*x**(-2.4)*rc**(-1.6)*beta**.4*(2+3*ETA)**.6
        check("Eqs 16-17", c, 1.1e8 if name == "large" else 7.7e9, rel=.1)
        cs[name] = c
    return dict(t386_factor=lab["factor"], t386_total=lab["corrected_total_loss"]["shortfall"],
                t386_allocated=lab["old_allocated_channel"]["shortfall"], anchor=lab["anchor"],
                bh_relative_errors=bh, table1_W_m3=table, beta1=states, exchange=ex, eq28_s=eq28,
                eq15=c15, eq16_17=cs, eq14_electron=coeff(3), eq14_species=coeff(1),
                ratio=coeff(3)/coeff(1), bank=bank_controls(), t386_table_iii=ring_sensitivity(lab))


def lifetime(rs, x, required, fixed, fit_name):
    # Endpoints suffice: lifetime rises with anchor time and falls with rigidity.
    rows = []
    for ion, A, Z in (("D", 2, 1), ("He3", 3, 2)):
        rho = corner.f_rho_i(1000*TI, FIELD, A)/Z/corner.f_rho_i(1000, .76, 2)
        check("rigidity", rho, .76/FIELD*math.sqrt(A*TI/2)/Z)
        factor = scale(fit_name, 1. if fixed else x/(ANCHOR/COIL), rs/ANCHOR, rho)
        exponent = FITS[fit_name][1]
        for t in (52e-6, 74e-6):
            fit = t*factor
            b = required/fit
            radius = rs*b**(1/exponent)
            check("fixed x inverse", fit*(radius/rs)**exponent, required)
            rows.append(dict(ion=ion, rho_ratio=rho, anchor_s=t, fit_s=fit,
                             multiplier=b, margin_s=fit-required, radius_at_fixed_x_m=radius))
    bounds = [f(r["multiplier"] for r in rows) for f in (min, max)]
    return dict(fit=fit_name, fixed_x=fixed, rows=rows, burden=bounds, verdict=score(*bounds))


def geometry(name, c):
    length, rc, x = GEOMETRY[name]
    rs, beta = rc*x, 1-x*x/2
    p = beta*FIELD**2/(2*fuel.MU0)
    u = 1.5*p
    n = p/((2+3*ETA)*TI*fuel.KEV)
    ref = power.slice_(TI, ETA, beta)
    check("charge", n+2*n, ref["n_e"])
    check("fill", u, 1.5*(2*n*TI+3*n*TI*ETA)*fuel.KEV)
    sv = {k: fuel.bosch_hale_sv(k, TI)*1e-6 for k in ("DHe3", "DDp", "DDn")}
    ch = n*n*(18.3*sv["DHe3"]+(4.03*sv["DDp"]+.82*sv["DDn"])/2)*fuel.MEV
    check("charged", ch, ref["charged_W_m3"])
    rad = dict(eq18=8e-36*n*n*math.sqrt(ETA*TI),
               relativistic=fuel.brems_W_m3(3*n, 5/3, ETA*TI))
    check("brems", rad["relativistic"], ref["brems_rel"])
    shape = math.sqrt(length/(2*rs))*x**.8*rs**2.1
    reduced = shape*(beta*FIELD**2/(TI*(2+3*ETA)))**.6
    clocks = {"eq13_ne": 3e-15*shape*(3*n)**.6, "eq13_n": 3e-15*shape*n**.6,
              "eq14_printed": .021*reduced}
    for k, mult in (("eq13_ne", 3), ("eq13_n", 1)):
        check("density reduction", clocks[k], coeff(mult)*reduced)
    check("Eq 14 inversion", u/clocks["eq14_printed"], c*FIELD**.8*TI**.6)
    transport = {}
    for key, tau in clocks.items():
        loss = u/tau
        cases = {}
        for label, br in rad.items():
            burden = (loss+br)/ch
            threshold = u/(ch-br) if ch > br else math.inf
            check("transport inverse", u/threshold+br, ch)
            cases[label] = dict(radiation_W_m3=br, total_W_m3=loss+br, margin_W_m3=ch-loss-br,
                                burden=burden, verdict=score(burden, burden),
                                minimum_s=threshold, minimum_coefficient=threshold/reduced)
        transport[key] = dict(tau_s=tau, transport_W_m3=loss, cases=cases)
    branches = {}
    for fit_name in FITS:
        for fixed in (False, True):
            key = "fixed_x" if fixed else "scaled_x"
            if fit_name == "table_iii":
                key = "table_iii_"+key
            branches[key] = lifetime(rs, x, u/ch, fixed, fit_name)
    bounds = [f(b["burden"][i] for b in branches.values()) for i, f in enumerate((min, max))]
    return dict(length_m=length, rc_m=rc, x=x, rs_m=rs, beta=beta, p_Pa=p, u_J_m3=u,
                n_each_m3=n, ne_m3=3*n, sv_m3_s=sv, charged_W_m3=ch, transport=transport,
                required_total_s=u/ch, both_fits=dict(burden=bounds, verdict=score(*bounds)), **branches)


def frc():
    controls = frc_controls()
    bank = illustration()
    return dict(controls=controls, B_T=FIELD, Ti_keV=TI, Te_keV=TI*ETA, x0=ANCHOR/COIL,
                coil_m=COIL, bank=bank, exponents_x_radius_rho=FITS,
                **{k: geometry(k, controls["eq16_17"][k]) for k in GEOMETRY})


def parcel(z, shaped, order):
    # y = 1/(1+r²/a²), so initial ions are uniform in y and local n = n0 y².
    nodes, weights = np.polynomial.legendre.leggauss(order)
    y = (1+nodes)/2
    density = y**2 if shaped else np.ones_like(y)
    check("radial normalisation", weights.sum()/2, 1.)
    check("power integral", weights @ density/2, 1/3 if shaped else 1.)

    def burned(t):
        return float(weights @ (t*density/(1+t*density))/2)

    check("zero time", burned(0.), 0.)
    root = brentq(lambda t: burned(t)-z, 0., 100., xtol=1e-14)
    exact = root/(1+root)
    if shaped and root > 0:
        exact = 1-math.atan(math.sqrt(root))/math.sqrt(root)
    check("burn inverse", exact, z)
    return root


def hot_pass():
    current, ti, length, a, q = 2e6, 32., .75, 120e-6, 29.
    lab = pinch.sfs_comparison()
    line = pinch.bennett_N(current, ti)
    n = line/(math.pi*a*a)
    energy = 3*line*ti*fuel.KEV*length
    speed = pinch.speeds(current, ti)
    drift = pinch.drift_gate(current, ti, a)
    check("Bennett N", line, fuel.MU0*current**2/(16*math.pi*ti*fuel.KEV))
    check("density", n/1e26, 4.31149, tol=.000005)
    check("radius", speed["a_over_rho_i"], 13.851, tol=.0005)
    check("drift", speed["v_d"]/speed["v_th"], drift["two_rho_over_a"])
    check("drift gate", drift["rel"], 0., tol=1e-6)
    old = pulse.burn(1.4e25, 15., 15., 7.04e-6)
    check("T240", old["Q_fill"], 5.210573052829445)
    sv = fuel.bosch_hale_sv("DT", ti)*1e-6
    rates = pinch.rates(ti)
    check("D-T energy", rates["alpha"]+rates["neutron"], sv*pulse.EF/4)
    powers = {}
    for profile, g, tw in (("flat", 1., 3.119), ("bennett", 1/3, 1.040)):
        ref = pinch.point(current, ti, a, profile, 2.)
        pf = (n/2)**2*sv*pulse.EF*math.pi*a*a*length*g
        check(profile, pf/1e12, tw, tol=.0005)
        check("T342", pf, lab[f"P_fus_{profile}_W"])
        check("power", pf, ref["P_fus_W_per_m"]*length)
        check("thermal", energy, ref["W_J_per_m"]*length)
        powers[profile] = pf
    check("poster TW", powers["flat"]/1e12, 3.1, tol=.05)
    b = q*3*(ti+ti)/17600
    check("consumption", b*line*length, 2*q*energy/pulse.EF)
    check("lossless burn", pulse.EF, 17600*fuel.KEV)
    cases = []
    for profile, pf in powers.items():
        roots = [parcel(b, profile == "bennett", k)*2/(n*sv) for k in (64, 128)]
        if profile == "flat":
            check("T240 at 29", pulse.burn(n, ti, 2*ti, roots[1])["Q_fill"], q)
        for refill, t in ((True, q*energy/pf), (False, roots[1])):
            if refill:
                check("refill fuel", 2*pf*t/pulse.EF, b*line*length)
            for j in (1, 2):
                limit = length/(j*t)
                max_b = speed["c_s"]/limit
                delta = 0. if refill else abs(roots[1]/roots[0]-1)
                if delta >= min(.01, abs(max_b-1)/(2*max_b)):
                    raise ValueError("unresolved radial integral")
                check("pass inverse", length/(j*limit), t)
                cases.append(dict(profile=profile, refill=refill, exits=j, required_s=t,
                                  limit_m_s=limit, sonic_margin_m_s=limit-speed["c_s"],
                                  burden=[0., max_b], verdict=score(0., max_b),
                                  parcel_64_128_s=None if refill else roots, refinement=delta))
    return dict(controls=dict(t342=lab, t240=old, drift=drift), current_A=current, Ti_keV=ti,
                Te_keV=ti, length_m=length, radius_m=a, Q_per_fill=q, N_m_inv=line,
                n0_m3=n, thermal_J=energy, sv_m3_s=sv, powers_W=powers, parcel_burn=b,
                speeds_SI=speed, mean_speed_m_s=[0., speed["c_s"]], cases=cases)


MATERIALS = {"neon": (1440., 16.6e3), "AlCu": (5560., 406e3)}
SOLID = .6


def reservoir(load, flight, dock, material):
    rho, latent = MATERIALS[material]
    heat = load*flight
    mass = heat/latent
    size = mass/(SOLID*rho)
    removal = heat/dock
    check("dock heat", removal*dock, size*SOLID*rho*latent)
    return dict(load_W=load, heat_J=heat, solid_kg=mass, volume_m3=size, removal_W=removal,
                flight_s=size*SOLID*rho*latent/load if load else None)


def store_controls():
    old = screens.b03()
    for material, load, key, quoted, tol in (
        ("neon", 16400., "cold_m3_min", 3.1, .05), ("AlCu", 9e6, "hot_m3_min", 18., .5)
    ):
        v = reservoir(load, 45.5*60, 300., material)["volume_m3"]
        check(key, v, old["openstar_A_stores"][key])
        check(key, v, quoted, tol=tol)
    stress = reservoir(9e6*3000/667, 7200., 300., "AlCu")
    for k, x, quoted in (("hot_GJ", stress["heat_J"]/1e9, 291),
                         ("hot_m3", stress["volume_m3"], 215),
                         ("hot_solid_t", stress["solid_kg"]/1000, 718)):
        check(k, x, old[k])
        check(k, x, quoted, tol=.5)
    check("old torus", old["core_magnet"]["volume_m3"], 229, tol=.5)
    x = power.journal_inputs()
    ref = power.openstar_journal()
    if len(ref["conventions"]) != 64 or ref["conventions_both_ok"]:
        raise ValueError("Eq 9 convention search")
    for k, value in dict(t_dock=5, eta_th=.4, eta_aux=.7, eta_cryo=.0125,
                         P_kappa_kW=3, P_ohm_kW=1.3, f_r=.1).items():
        check(k, x[k]["value"], value)
    pairs = dict(float_min=(45.5, 46.1), P_ns_t8=(90, 30), P_th=(741, 264),
                 cm_kW=(18.4, 12.), shield=(7.76, 2.65), duty=(90.1, 90.2),
                 P_fus=(667, 237), aux=(44.5, 15.8), U_p=(543, 263),
                 tau_printed=(3.5, 5.9), net_t5=(208, 74.4), net=(208, 74.4))
    controls = dict(old_A=old["openstar_A_stores"], stress=stress,
                    eq9_conventions=64, eq9_joint_matches=0)
    for i, r in enumerate("AB"):
        for key, values in pairs.items():
            check(key, x[key][r], values[i])
        row = ref["reactors"][r]
        cold = (14.1, 7.67)[i]+x["P_kappa_kW"]["value"]+x["P_ohm_kW"]["value"]
        check("cold kW", cold, x["cm_kW"][r], tol=.05)
        check("Q", x["P_fus"][r]/x["aux"][r], 15, tol=.5)
        check("duty", row["duty"]*100, (90.10, 90.22)[i], tol=.005)
        check("printed duty", row["duty"]*100, x["duty"][r], tol=.05)
        net = power.net_eq20(x, r, row["duty"])[0]
        check("journal MWe", net, x["net"][r], tol=2.)
        check("T369 MWe", net, (208.45, 74.04)[i], tol=.005)
        tau = power.tau_eq9(x, r)[0]
        check("Eq 9 mismatch", tau, (3.993, 5.656)[i], tol=.0005)
        sweep = row["sweep"][0]
        for k, value, tol in (("hot_GJ", (21.2, 7.33), (.05, .005)[i]),
                              ("cold_MJ", (50.2, 33.2), .05), ("hot_MW", (70.6, 24.4), .05),
                              ("cold_kW", (167, 111), .5), ("fridge_at_dock_MWe", (13.4, 8.9), .05)):
            check(k, (row["dock_store"] | sweep)[k], value[i], tol=tol)
        controls[r] = dict(duty=row["duty"], net_MWe=net, tau_eq9_s=tau,
                           cold_sum_kW=cold, dock=sweep, **row["dock_store"])
    return controls, x


def dipole():
    controls, x = store_controls()
    dock = x["t_dock"]["value"]*60
    result = dict(controls=controls, dock_s=dock, solid_fraction=SOLID,
                  materials_kg_m3_J_kg=MATERIALS, journal=x)
    for r, outer, area, kg in (("A", 7.1, 320., 2560e3), ("B", 6.1, 221., 1490e3)):
        minor = (outer-math.sqrt(outer**2-area/math.pi**2))/2
        vol = area*minor/2
        check("torus", vol, 2*math.pi**2*(outer-minor)*minor**2)
        flight = x["float_min"][r]*60
        row = dict(flight_s=flight, outer_m=outer, area_m2=area, core_kg=kg,
                   nuclear_cold_W=14100. if r == "A" else 7670.,
                   torus_m3=vol, minor_m=minor)
        for source, mw in (("table9", x["shield"][r]),
                           ("tenth_table8", x["P_ns_t8"][r]*x["f_r"]["value"])):
            cold = reservoir(x["cm_kW"][r]*1e3, flight, dock, "neon")
            hot = reservoir(mw*1e6, flight, dock, "AlCu")
            check("T369 dock", hot["removal_W"]/1e6,
                  controls[r]["dock"]["hot_MW" if source == "table9" else "hot_MW_10pct_rule"])
            recovered = min(cold["flight_s"], hot["flight_s"])
            duty = recovered/(recovered+dock)
            check("flight", recovered, flight)
            check("duty", duty, controls[r]["duty"])
            for store in (cold, hot):
                store.update(core_share=store["solid_kg"]/kg, torus_share=store["volume_m3"]/vol)
            m = cold["core_share"]+hot["core_share"]
            v = cold["torus_share"]+hot["torus_share"]
            row[source] = dict(neon=cold, AlCu=hot, core_share=m, torus_share=v,
                               mass_verdict=score(m, m), volume_verdict=score(v, v),
                               gross_mass_minus_solid_kg=kg*(1-m), torus_minus_stores_m3=vol*(1-v),
                               combined_solid_kg=kg*m, combined_m3=vol*v,
                               inverse_flight_s=recovered, inverse_duty=duty,
                               installed_capacity="unknown")
        # Tables 2, 3 and 6. Keep the Table 9 volumes fixed, change only the
        # shield load in the limiting-time calculation (Eqs 21 to 25).
        fb, fr = .8, x["f_r"]["value"]
        dt, dd = x["P_n_DT"][r], (.51 if r == "A" else .18)
        check("Table 6 DT MW", dt, 532. if r == "A" else 189.)
        load = fr*(1-fb)*(dt+dd)*1e6
        hot_s = row["table9"]["AlCu"]["heat_J"]/load
        duration = min(row["table9"]["neon"]["flight_s"], hot_s)
        check("Eq 24 load ratio", hot_s/flight, x["shield"][r]*1e6/load)
        row["eq24_at_table9_volumes"] = dict(f_b=fb, f_r=fr, DT_MW=dt, DD_MW=dd,
                                             shield_W=load, hot_s=hot_s, flight_s=duration,
                                             duty=duration/(duration+dock), fraction=duration/flight)
        result[r] = row
    return result


def recharge(bank, simulated, eta, r):
    gain = simulated/bank
    debit = (1-r)*bank/eta
    credit = .4*simulated
    threshold = 1-.4*eta*gain
    if gain > 0:
        fraction = (1-r)/(.4*eta*gain)
        check("yield inverse", credit*fraction, debit)
    else:
        fraction = math.inf if debit else 1.
    check("return inverse", (1-threshold)*bank/eta, credit)
    check("cycle", credit-debit, (r-threshold)*bank/eta, tol=1e-6*bank)
    return dict(eta=eta, r=r, net_J=credit-debit, debit_J=debit, credit_J=credit,
                raw_r_star=threshold, minimum_r=max(0., threshold), y_star=fraction,
                yield_required_J=debit/.4, verdict=score(fraction, fraction))


def implosion():
    lab = audit.pacific()
    v = audit.vals(lab["inputs"])
    checks = bank_controls()
    check("stored MJ", v["E_store"], 80.)
    check("discharged", v["pulse_fraction"], .9)
    check("65 MA scaling MJ", v["Y_plant"], 816.)
    bank = v["E_store"]*1e6
    for i, name in enumerate(("Be", "Al")):
        row = lab["rows"][i]
        check("target MJ", v["E_target_"+name], (8.3, 8.4)[i])
        check("simulated MJ", row["Y"], (109., 380.)[i])
        gain = row["Y"]*1e6/bank
        check("printed gain", gain, (1.36, 4.75)[i], tol=.005)
        check("facility gain", gain, (1.3625, 4.75)[i])
        check("ideal net MJ", row["base"], (-36.4, 72.)[i])
        check("charger penalty", row["eta_charger"]["0.8"], row["base"]-20.)
        check("recovery", row["recovery_for_zero"], (.455, 0.)[i])
    result = dict(controls=dict(bank=checks, pacific=lab), bank_J=bank, conversion=.4,
                  blanket_multiplier=1., eta_interval="(0,1]", r_interval="[0,1]",
                  scaling_65_MA=dict(nominal_gain_floor=7, simulated_J=816e6,
                                     sufficient_eta_at_zero_return=1/(.4*7),
                                     sufficient_eta="(1-r)/2.8", verdict="D"))
    for row in lab["rows"]:
        y = row["Y"]*1e6
        markers = [recharge(bank, y, eta, r) for eta in (1., .8) for r in (0., 1.)]
        for m in markers:
            if m["r"] == 0:
                check("net MJ", m["net_J"]/1e6, row["eta_charger"][str(m["eta"])])
        result[row["case"]] = dict(simulated_J=y, gain=y/bank, markers=markers,
                                   eta_min_at_zero_return=bank/(.4*y),
                                   burden_interval="[0,infinity)", verdict=score(0., math.inf))
    return result


MODES = {"2": frc, "7": hot_pass, "8": dipole, "9": implosion}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=["all", *MODES], default="all")
    parser.add_argument("--save", action="store_true")
    args = parser.parse_args()
    if args.save and args.mode != "all":
        parser.error("only a complete run may replace the archive")
    results, failed = {}, []
    for k, run in MODES.items():
        if args.mode in ("all", k):
            try:
                results[k] = run()
            except (ValueError, AssertionError) as exc:
                failed.append(f"{k}: {exc}")
    print(f"CPU seconds including imports {time.process_time():.4f}", file=sys.stderr)
    if failed:
        raise SystemExit("\n".join(failed))
    data = json.dumps(results, indent=2, allow_nan=False)+"\n"
    if args.save:
        OUT.write_text(data, encoding="utf-8")
    else:
        print(data, end="")


if __name__ == "__main__":
    main()
