# Requires Simpson2026a and Simpson2026b text extractions (not distributed).
"""T-369 industry look: two power audits of published arithmetic (T-368 queue rows 1 and 2).
Mode `openstar`: Simpson et al. v1 (arXiv 2602.20564, text extract in notes/).  Every input is parsed from the
extract with its line number.  Eq. 9 (tau_e = U_p / [f_sh f_a P_fus + P_aux - P_rad]) on the table 9 power flows,
Eq. 20 (net electric) and Eq. 21 (duty), a convention enumeration against the printed 3.5 s / 5.9 s, the dock sweep
(5/10/15 min, 0/100 % recovery of extra heating), the 15 % inner-deposition sensitivity and the dock service.

Mode `helion`: D-3He fixed-state slices (labelled as such, not a pulse) at 20 T, beta 1, n_D = n_He3 = n,
n = B^2 / [2 mu0 (2 T_i + 3 T_e)], with zero_d_advanced_fuels Bosch-Hale rates and bremsstrahlung, against Kirtley &
Milroy and Nicolas table 1; ion-electron exchange in the T-228 SI form (D-3He mixture) against the NRL cgs form;
bank recovery r_required = 1 + b + P_target/(nu D) - eta_f q.  Shared scripts are imported, not changed.
"""
import argparse
import json
import math
import re
import sys
import time
from pathlib import Path

import numpy as np
from scipy.constants import e as QE, epsilon_0, m_e, m_p
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import zero_d_advanced_fuels as fuel  # noqa: E402

ROOT = HERE.parent.parent
SIMPSON = ROOT/"notes/Simpson_2026_DT_Levitated_Dipole_Power_Plants_2602.20564.txt"
OUT = ROOT/"findings/t369_industry_power_checks.json"
CACHE = ROOT/"logs/t369"

# ================================================================ OpenStar (Simpson v1)


def _numbers(s):
    s = s.replace("−", "-").replace("−", "-")
    s = re.sub(r"(\d),\s(\d{3})", r"\1\2", s)          # "4, 020" -> 4020
    return [float(x) for x in re.findall(r"-?\d+(?:\.\d+)?", s)]


def grab(lines, label, start, stop=None, n=2):
    """First line in [start, stop) (1-based) beginning with label; the last n numbers on it and its line number."""
    stop = stop or len(lines)+1
    for i in range(start-1, stop-1):
        if lines[i].startswith(label):
            v = _numbers(lines[i][len(label):])
            if len(v) >= n:
                return dict(A=v[-n], B=v[-n+1] if n == 2 else None, line=i+1, text=lines[i].strip())
    raise KeyError(f"{label} not found in lines {start}-{stop}")


def find(lines, pattern, start=1):
    for i in range(start-1, len(lines)):
        if re.search(pattern, lines[i]):
            return i+1
    raise KeyError(pattern)


def simpson_inputs():
    """v1 inputs; line numbers are file lines (split on newline only, not splitlines, which also breaks on U+2028 etc.)."""
    L = SIMPSON.read_text(encoding="utf-8").split("\n")
    t9 = find(L, r"^Name Reactor A Reactor B Units", find(L, r"Plasma Heating Wall Power")-60)
    fw, ns = find(L, r"^First Wall \d", t9), find(L, r"^Neutron Shield \d", t9)
    cm, pl = find(L, r"^Core Magnet \d", t9), find(L, r"^Plant MW", t9)
    t6 = find(L, r"^Plasma stored energy Up")-20
    t5 = find(L, r"^Core magnet duty cycle")-6
    x = {
        "RBC": grab(L, "RBC 4He heating", t9, fw), "RGC": grab(L, "RGC 4He heating", t9, fw),
        "aux": grab(L, "Auxiliary heating", t9, fw), "rad": grab(L, "Plasma Radiation", t9, fw),
        "cond": grab(L, "Conduction", t9, fw), "first_wall": grab(L, "First Wall", fw, ns),
        "fw_rad": grab(L, "Plasma Radiation", fw, ns), "fw_bb": grab(L, "Core Magnet Black Body Radiation", fw, ns),
        "shield": grab(L, "Neutron Shield", ns, cm), "ns_free": grab(L, "Neutron Free Power", ns, cm),
        "ns_endo": grab(L, "Endothermic Effects", ns, cm), "ns_rad": grab(L, "Plasma Radiation", ns, cm),
        "ns_prompt": grab(L, "Prompt 4He Heating", ns, cm), "ns_bb": grab(L, "Black Body Radiation", ns, cm),
        "cm_kW": grab(L, "Core Magnet", cm, pl), "P_fus": grab(L, "Fusion Power", pl),
        "P_th": grab(L, "Thermal Power", pl), "P_el": grab(L, "Total Electrical Power", pl),
        "cryo_MW": grab(L, "Cryogenic Cooling", pl), "heat_wall": grab(L, "Plasma Heating Wall Power", pl),
        "net": grab(L, "Net Electric Power", pl),
        "U_p": grab(L, "Plasma stored energy Up", t6), "tau_printed": grab(L, "Energy confinement time", t6),
        "P_brem": grab(L, "Bremsstrahlung power Pbrem", t6), "P_n_DT": grab(L, "14.1 MeV neutron power", t6),
        "duty": grab(L, "Core magnet duty cycle fd", t5), "net_t5": grab(L, "Net electric power Pnet", t5),
        "float_min": grab(L, "Float time tfloat", find(L, r"^Float time tfloat")),
        "P_ns_t8": grab(L, "Total Neutron Shield Heating Pns", find(L, r"^Total Neutron Shield Heating")),
        "f_b_t8": grab(L, "Blanket Neutron Energy Fraction fb", find(L, r"^Blanket Neutron Energy Fraction")),
    }
    for key, lab in (("eta_th", "Thermal Efficiency ηth"), ("eta_aux", "Auxiliary Heating Efficiency ηaux"),
                     ("eta_cryo", "Cryogenic Efficiency ηcryo"), ("t_dock", "Core Magnet Docked Time tdock"),
                     ("f_r", "Neutron Power Fraction fr")):
        g = grab(L, lab, find(L, "^"+re.escape(lab)), n=1)
        x[key] = dict(value=g["A"], line=g["line"], text=g["text"])
    ln = find(L, r"assumed that 15 %")
    x["f_gcr"] = dict(value=.15, line=ln, text=L[ln-1].strip())
    return x


JOURNAL_RAW = ROOT/"notes/Simpson_2026_FED230_115864_tables_raw.txt"           # pdftotext -raw, pages 13-16, 19, 21
JOURNAL_TXT = ROOT/"notes/Simpson_2026_FED230_115864_DT_Levitated_Dipole_Power_Plants.txt"  # layout extract (garbled)
# key: (journal label, table, n); table 9 sub-regions as in v1
J_LABELS = {
    "RBC": ("RBC", "9p", 2), "RGC": ("RGC", "9p", 2), "aux": ("Auxiliary heating", "9p", 2),
    "rad": ("Plasma radiation", "9p", 2), "cond": ("Conduction", "9p", 2), "first_wall": ("First wall", "9fw", 2),
    "fw_rad": ("Plasma radiation", "9fw", 2), "fw_bb": ("Core magnet black body radiation", "9fw", 2),
    "shield": ("Neutron shield", "9ns", 2), "ns_free": ("Neutron free power", "9ns", 2),
    "ns_endo": ("Endothermic effects", "9ns", 2), "ns_rad": ("Plasma radiation", "9ns", 2),
    "ns_prompt": ("Prompt 4He heating", "9ns", 2), "ns_bb": ("Black body radiation", "9ns", 2),
    "cm_kW": ("Core magnet", "9cm", 2), "P_fus": ("Fusion power", "9pl", 2), "P_th": ("Thermal power", "9pl", 2),
    "P_el": ("Total electrical power", "9pl", 2), "cryo_MW": ("Cryogenic cooling", "9pl", 2),
    "heat_wall": ("Plasma heating wall power", "9pl", 2), "net": ("Net electric power", "9pl", 2),
    "U_p": ("Plasma stored energy", "6", 2), "tau_printed": ("Energy confinement time", "6", 2),
    "P_brem": ("Bremsstrahlung power", "6", 2), "P_n_DT": ("14.1 MeV neutron power", "6", 2),
    "duty": ("Plasma duty cycle", "5", 2), "net_t5": ("Net electric power", "5", 2),
    "float_min": ("Float time", "7", 2), "P_ns_t8": ("Total neutron shield heating", "8", 2),
    "f_b_t8": ("Blanket neutron energy fraction", "8", 2), "eta_th": ("Thermal efficiency", "2", 1),
    "eta_aux": ("Auxiliary heating efficiency", "2", 1), "eta_cryo": ("Cryogenic efficiency", "2", 1),
    "t_dock": ("Core magnet docked time", "2", 1), "P_kappa_kW": ("Shield conduction heating", "2", 1),
    "P_ohm_kW": ("Electrical heating", "2", 1), "f_r": ("Neutron power fraction", "3", 1)}


def jgrab(lines, label, start, stop, n):
    """Journal raw text: the label line, or the next lines when pdftotext puts the values below it."""
    for i in range(start-1, stop-1):
        if lines[i].startswith(label):
            for k in range(i, min(i+3, stop-1)):
                vals = _numbers(lines[k][len(label):] if k == i else lines[k])
                if len(vals) >= n:
                    return dict(A=vals[-n], B=vals[-n+1] if n == 2 else None, line=i+1,
                                text=" / ".join(s.strip() for s in lines[i:k+1]))
    raise KeyError(f"{label} not found in lines {start}-{stop}")


def journal_inputs():
    """Journal version inputs from the pdftotext -raw pages; layout-extract line of each label recorded alongside."""
    L = JOURNAL_RAW.read_text(encoding="utf-8", errors="replace").split("\n")
    T = JOURNAL_TXT.read_text(encoding="utf-8", errors="replace").split("\n")
    tab = {k: find(L, rf"^Table {k}$") for k in "2345678"}
    t9 = find(L, r"^Table 9$")
    fw, ns = find(L, r"^First wall \d", t9), find(L, r"^Neutron shield \d", t9)
    cm, pl = find(L, r"^Core magnet \d", t9), find(L, r"^Plant MW", t9)
    region = {"9p": (t9, fw), "9fw": (fw, ns), "9ns": (ns, cm), "9cm": (cm, pl), "9pl": (pl, len(L)+1)}
    region.update({k: (tab[k], tab[str(int(k)+1)] if str(int(k)+1) in tab else t9) for k in "2345678"})
    ttab = {k: find(T, rf"(^|\s{{2,}})Table {k}(\s{{2,}}|$)") for k in "23456789"}
    tsub = {s: find(T, p, ttab["9"]) for s, p in (("9fw", r"^First wall\s{2,}\d"), ("9ns", r"^Neutron shield\s{2,}\d"),
                                                   ("9cm", r"^Core magnet\s{2,}\d"), ("9pl", r"^Plant\s{2,}MW"))}
    x = {}
    for key, (lab, t, n) in J_LABELS.items():
        g = jgrab(L, lab, *region[t], n)
        pat = re.escape(lab.replace("RBC", "RBC4He heating").replace("RGC", "RGC4He heating"))
        g["extract_line"] = None
        lo = tsub.get(t, ttab[t[0]])
        hi = min([v_ for v_ in list(ttab.values())+list(tsub.values()) if v_ > lo], default=len(T))
        for p in (pat+r"\s{2,}[-\d]", pat+r"(\s{2,}|$)"):           # label with its values, else the label alone
            hit = [i+1 for i in range(lo-1, hi-1) if re.search(p, T[i])]
            if hit:
                g["extract_line"] = hit[0]
                break
        if n == 1:
            g = dict(value=g["A"], line=g["line"], text=g["text"], extract_line=g["extract_line"])
        x[key] = g
    ln = find(T, r"assumed that 15 %")
    x["f_gcr"] = dict(value=.15, line=None, extract_line=ln, text=T[ln-1].strip())
    return x


def version_changes(a, b):
    """Every parsed input whose value differs between v1 (a) and the journal (b)."""
    out = []
    for k in b:
        if k not in a:
            out.append(dict(key=k, v1=None, journal=b[k].get("value", (b[k].get("A"), b[k].get("B")))))
            continue
        va = a[k].get("value", (a[k].get("A"), a[k].get("B")))
        vb = b[k].get("value", (b[k].get("A"), b[k].get("B")))
        if va != vb:
            out.append(dict(key=k, v1=va, journal=vb, v1_line=a[k]["line"], journal_raw_line=b[k]["line"],
                            journal_extract_line=b[k].get("extract_line")))
    return out


def openstar_journal():
    out = openstar("journal")
    out["source"] = "Fusion Eng. Des. 230 (2026) 115864, journal version"
    a = simpson_inputs()
    L1 = SIMPSON.read_text(encoding="utf-8").split("\n")
    for key, lab in (("P_kappa_kW", "Shield Conduction Heating P"), ("P_ohm_kW", "Electrical Heating P")):
        g = grab(L1, lab, find(L1, "^"+re.escape(lab)), n=1)
        a[key] = dict(value=g["A"], line=g["line"], text=g["text"])
    out["changes_from_v1"] = version_changes(a, journal_inputs())
    return out


def v(x, k, r):
    return x[k][r]


def tau_eq9(x, r, f_gcr=None, aux=None, drop_gcr_rad=False):
    """Eq. 9 with table 9 flows; f_gcr re-splits the deposited alpha power (prompt excluded), cancelling RGC."""
    alpha = v(x, "RBC", r)+v(x, "RGC", r)
    rgc = v(x, "RGC", r) if f_gcr is None else f_gcr*alpha
    rbc = alpha-rgc
    Paux = v(x, "aux", r) if aux is None else aux
    Prad = v(x, "P_brem", r)+(0. if drop_gcr_rad else rgc)
    loss = rbc+rgc+Paux-Prad
    return v(x, "U_p", r)/loss, loss


def net_eq20(x, r, duty, dP=0., rec=0.):
    """Eq. 20: f_d [eta_th (P_th + rec dP) - cryo - (P_aux + dP)/eta_aux]; dP = extra plasma heating."""
    eta_th, eta_aux, eta_c = x["eta_th"]["value"], x["eta_aux"]["value"], x["eta_cryo"]["value"]
    cryo = v(x, "cm_kW", r)*1e-3/eta_c
    return duty*(eta_th*(v(x, "P_th", r)+rec*dP)-cryo-(v(x, "aux", r)+dP)/eta_aux), cryo


def conventions(x):
    """Enumerate stated-term conventions: loss = a RBC + g RGC + h P_aux - c P_brem - k RGC, h on the plasma (1),
    the eta_h-scaled (0.7), or the electric (1/0.7) heater power; report which reproduce 3.5 s and 5.9 s within 2 %."""
    rows = []
    for a in (0, 1):
        for g in (0, 1):
            for c in (0, 1):
                for k in (0, 1):
                    for hl, h in (("none", 0.), ("plasma", 1.), ("eta_h_scaled", .7), ("electric", 1/.7)):
                        t = {}
                        for r in "AB":
                            loss = (a*v(x, "RBC", r)+g*v(x, "RGC", r)+h*v(x, "aux", r)-c*v(x, "P_brem", r)
                                    - k*v(x, "RGC", r))
                            t[r] = v(x, "U_p", r)/loss if loss > 0 else math.inf
                        dA = t["A"]/v(x, "tau_printed", "A")-1
                        dB = t["B"]/v(x, "tau_printed", "B")-1
                        rows.append(dict(alpha_bad=a, alpha_good=g, heater=hl, brems=c, good_as_radiation=k,
                                         tau_A=t["A"], tau_B=t["B"], dev_A=dA, dev_B=dB,
                                         A_ok=bool(abs(dA) <= .02), B_ok=bool(abs(dB) <= .02)))
    return rows


def openstar(version="v1"):
    x = simpson_inputs() if version == "v1" else journal_inputs()
    out = dict(inputs={k: d for k, d in x.items()}, reactors={})
    for r in "AB":
        tl, td = v(x, "float_min", r), x["t_dock"]["value"]
        duty = tl/(tl+td)
        net, cryo = net_eq20(x, r, duty)
        tau, loss = tau_eq9(x, r)
        tp = v(x, "tau_printed", r)
        dP = v(x, "U_p", r)/tp-loss                         # extra plasma heating to hold the printed time
        closure_plasma = v(x, "RBC", r)+v(x, "RGC", r)+v(x, "aux", r)+v(x, "rad", r)+v(x, "cond", r)
        th_sum = v(x, "first_wall", r)+v(x, "shield", r)
        R = dict(duty=duty, duty_printed=v(x, "duty", r)/100, duty_dev_points=100*duty-v(x, "duty", r),
                 cryo_MW=cryo, cryo_printed=-v(x, "cryo_MW", r), heat_wall_MW=v(x, "aux", r)/x["eta_aux"]["value"],
                 net=net, net_printed=v(x, "net", r), net_dev=net-v(x, "net", r),
                 thermal_sum=th_sum, thermal_printed=v(x, "P_th", r), plasma_closure_MW=closure_plasma,
                 alpha_total=v(x, "RBC", r)+v(x, "RGC", r)+v(x, "ns_prompt", r),
                 alpha_from_fusion=v(x, "P_fus", r)*3.5/17.6,
                 tau_eq9=tau, loss_MW=loss, tau_printed=tp, tau_dev=tau/tp-1, cross_gate_2pct=bool(abs(tau/tp-1) <= .02),
                 loss_needed_for_printed=v(x, "U_p", r)/tp, U_needed_for_printed=tp*loss,
                 U_needed_dev=tp*loss/v(x, "U_p", r)-1, extra_heating_MW=dP,
                 Q_at_printed=v(x, "P_fus", r)/(v(x, "aux", r)+dP))
        # dock sweep
        sweep = []
        for tdk in (5., 10., 15.):
            d = tl/(tl+tdk)
            row = dict(dock_min=tdk, duty=d, net_as_printed=net_eq20(x, r, d)[0])
            for rec in (0., 1.):
                row[f"net_held_rec{int(rec*100)}"] = net_eq20(x, r, d, dP, rec)[0]
            # dock service: heat stored on board over the float, removed during the dock
            hot_J = v(x, "shield", r)*1e6*tl*60
            cold_J = v(x, "cm_kW", r)*1e3*tl*60
            row.update(hot_MW=hot_J/(tdk*60)/1e6, cold_kW=cold_J/(tdk*60)/1e3,
                       hot_MW_10pct_rule=x["f_r"]["value"]*v(x, "P_ns_t8", r)*tl/tdk,
                       fridge_at_dock_MWe=cold_J/(tdk*60)/x["eta_cryo"]["value"]/1e6,
                       fridge_cycle_avg_MWe=cold_J/((tl+tdk)*60)/x["eta_cryo"]["value"]/1e6)
            sweep.append(row)
        R["sweep"] = sweep
        R["dock_store"] = dict(hot_GJ=v(x, "shield", r)*tl*60/1e3, cold_MJ=v(x, "cm_kW", r)*tl*60/1e3)
        # inner (good-curvature) deposition sensitivity: Eq. 9 with the GCR share re-split, and the shield load
        sens = []
        share_ns = v(x, "ns_rad", r)/(-v(x, "rad", r))
        for f in (0., .10, .15, .20, .30):
            t, l_ = tau_eq9(x, r, f_gcr=f)
            prad = v(x, "P_brem", r)+f*(v(x, "RBC", r)+v(x, "RGC", r))
            dbb = share_ns*(prad+v(x, "rad", r))
            sens.append(dict(f_gcr=f, tau_eq9=t, loss_MW=l_, P_rad=prad, shield_bb_MW=-v(x, "ns_bb", r)+dbb,
                             tile_T_scale=((-v(x, "ns_bb", r)+dbb)/(-v(x, "ns_bb", r)))**.25))
        alpha = v(x, "RBC", r)+v(x, "RGC", r)
        f_need = 1-(v(x, "U_p", r)/tp-v(x, "aux", r)+v(x, "P_brem", r))/alpha
        R["inner_deposition"] = dict(rows=sens, f_gcr_giving_printed_tau=f_need, shield_share_of_radiation=share_ns)
        out["reactors"][r] = R
    conv = conventions(x)
    out["conventions"] = conv
    out["conventions_A_ok"] = [c for c in conv if c["A_ok"]]
    out["conventions_B_ok"] = [c for c in conv if c["B_ok"]]
    out["conventions_both_ok"] = [c for c in conv if c["A_ok"] and c["B_ok"]]
    named = dict(eq9_table9=lambda r: tau_eq9(x, r)[0],
                 drop_good_curvature_radiation=lambda r: tau_eq9(x, r, drop_gcr_rad=True)[0],
                 heater_wall_power_as_plasma_power=lambda r: tau_eq9(x, r, aux=-v(x, "heat_wall", r))[0],
                 no_auxiliary=lambda r: tau_eq9(x, r, aux=0.)[0],
                 auxiliary_times_eta_aux=lambda r: tau_eq9(x, r, aux=.7*v(x, "aux", r))[0])
    out["named"] = {lab: {r: f(r) for r in "AB"} for lab, f in named.items()}
    return out


# ================================================================ Helion (D-3He)

TABLE1 = {  # Nicolas 2026 table 1 (notes extract lines 469-475): (Kirtley & Milroy, Nicolas), W/m^3
    "brems_10": (1.2e10, 1.2e10), "fusion_10": (8.0e9, 2.2e9), "fusion_50": (1.4e11, 1.6e10)}
BH_PUBLISHED = {  # Bosch & Hale 1992 table (cm^3/s), as held in tests/test_zero_d_advanced_fuels.py
    10.: dict(DHe3=2.126e-19, DDp=5.781e-19, DDn=6.023e-19), 30.: dict(DHe3=1.363e-17, DDp=4.728e-18, DDn=5.271e-18),
    50.: dict(DHe3=5.554e-17, DDp=9.838e-18, DDn=1.133e-17)}
B_T, PB = 20., 20.**2/(2*fuel.MU0)


def slice_(Ti, eta, beta=1., half=True, neutrons=False, eta_pressure=None, sv_scale=1.):
    """Fixed-state slice: n per species, charged power density, bremsstrahlung (two models), exchange."""
    Te = eta*Ti
    ep = eta if eta_pressure is None else eta_pressure
    n = beta*PB/((2*Ti+3*ep*Ti)*fuel.KEV)
    sv = {k: fuel.bosch_hale_sv(k, Ti)*1e-6*sv_scale for k in ("DHe3", "DDp", "DDn")}
    f = .5 if half else 1.
    charged = n*n*(18.3*sv["DHe3"]+f*(4.03*sv["DDp"]+.82*sv["DDn"]))*fuel.MEV
    if neutrons:
        charged += n*n*f*2.45*sv["DDn"]*fuel.MEV
    ne = 3*n
    zeff = 5/3
    return dict(Ti=Ti, Te=Te, n=n, n_e=ne, charged_W_m3=charged, n_ion_term=n*n*f*2.45*sv["DDn"]*fuel.MEV,
                brems_nonrel=fuel.brems_W_m3(ne, zeff, Te, model="nonrel"), brems_rel=fuel.brems_W_m3(ne, zeff, Te))


def exchange_si(n, Ti, Te, lnL=None):
    """T-228 SI form for the D-3He mixture: W/m^3 from ions to electrons, its cgs check and the electron clock."""
    ne = 3*n
    lam = fuel.coulomb_log_e(ne, Te) if lnL is None else lnL
    rate = sum(8*math.sqrt(2*math.pi)*n*Z*Z*(QE**2/(4*math.pi*epsilon_0))**2*lam
               / (3*m_e*mi*(fuel.KEV*(Te/m_e+Ti/mi))**1.5) for Z, mi in ((1, 2*m_p), (2, 3*m_p)))
    si = 1.5*ne*fuel.KEV*(Ti-Te)*rate
    cgs = 4.8e-9*lam*(ne*1e-6)*(n*1e-6)*(1/2+4/3)*(Ti-Te)*1e3/(Te*1e3)**1.5*QE*1e6
    U_e = 1.5*ne*Te*fuel.KEV
    return dict(lnL=lam, P_ie_W_m3=si, cgs_W_m3=cgs, rel_dev=si/cgs-1, U_e_J_m3=U_e, clock_s=U_e/si)


def bank(qs=(.01, .05, .10, .25), bs=(0., .01), etas=(.4, .6, .8), targets=(0., 50e6), D=50e6, nu=10.):
    """r_required = 1 + b + P_target/(nu D) - eta_f q; each cycle closed back to P_target (as a fraction of D)."""
    rows, worst = [], 0.
    for P in targets:
        for b in bs:
            for eta in etas:
                for q in qs:
                    r = 1+b+P/(nu*D)-eta*q
                    # cycle ledger: D leaves the bank, r D comes back, eta q D from fusion, b D lost; net per cycle
                    net = r*D+eta*q*D-D-b*D
                    clos = abs(net-P/nu)/D
                    worst = max(worst, clos)
                    rows.append(dict(P_target_MW=P/1e6, D_MJ=D/1e6, nu_Hz=nu, b=b, eta_f=eta, q=q, r_required=r,
                                     closure_over_D=clos))
    return dict(rows=rows, worst_closure=worst, q_needed_r95_50MW_eta06=(1+50e6/(nu*D)-.95)/.6,
                q_needed_r95_0MW_eta06=(1-.95)/.6)


def helion():
    out = dict(label="fixed-state slices at 20 T, beta 1, n_D = n_He3; not a pulse result", grid=[])
    # gates: published Bosch-Hale points and T-240 depletion
    bh = {f"{T:g}": {k: fuel.bosch_hale_sv(k, T)/val-1 for k, val in d.items()} for T, d in BH_PUBLISHED.items()}
    out["bh_gate"] = dict(dev=bh, max_abs=max(abs(x) for d in bh.values() for x in d.values()))
    import t240_pulse as t240
    n0, ti, tsum, sec = 1e21, 20., 40., 2e-3
    ref = t240.burn(n0, ti, tsum, sec)["fraction_burned"]
    sv = fuel.bosch_hale_sv("DT", ti)*1e-6
    s = solve_ivp(lambda t, y: [-y[0]*y[0]*sv/2], (0, sec), [n0], rtol=1e-12, atol=1.)
    ours = 1-s.y[0, -1]/n0
    out["t240_gate"] = dict(t240=ref, integrated=ours, rel_dev=ours/ref-1)
    for Ti in (10., 30., 50., 70.):
        for eta in (.1, .3, 1.):
            sl = slice_(Ti, eta)
            ex = exchange_si(sl["n"], Ti, sl["Te"]) if eta < 1 else None
            sl.update(ratio_charged_brems=sl["charged_W_m3"]/sl["brems_rel"],
                      exchange=ex, exchange_lnL15=(exchange_si(sl["n"], Ti, sl["Te"], 15.) if eta < 1 else None),
                      tau_n_eq28_s=1.4*(2+3*eta)**2/B_T**2, bh_valid=fuel.bh_valid("DDp", Ti))
            out["grid"].append(sl)
    # table 1 comparison and reading variants (which assumption reproduces which column)
    variants = dict(baseline={}, Te_zero_in_pressure=dict(eta_pressure=0.), DD_without_half=dict(half=False),
                    with_DD_neutron=dict(neutrons=True), beta_0p875=dict(beta=.875))
    tab = {}
    for lab, kw in variants.items():
        f10, f50 = slice_(10., .1, **kw)["charged_W_m3"], slice_(50., .1, **kw)["charged_W_m3"]
        b10 = slice_(10., .1, **kw)
        tab[lab] = dict(fusion_10=f10, fusion_50=f50, brems_10_nonrel=b10["brems_nonrel"], brems_10_rel=b10["brems_rel"])
        for key, val in (("fusion_10", f10), ("fusion_50", f50), ("brems_10", b10["brems_rel"])):
            km, ni = TABLE1[key]
            tab[lab][f"{key}_vs_KM"] = val/km-1
            tab[lab][f"{key}_vs_Nicolas"] = val/ni-1
    out["table1"] = TABLE1
    out["variants"] = tab
    base = tab["baseline"]
    out["entry_match"] = {k: ("Nicolas" if abs(base[f"{k}_vs_Nicolas"]) <= .25 and abs(base[f"{k}_vs_Nicolas"]) <
                              abs(base[f"{k}_vs_KM"]) else "KM" if abs(base[f"{k}_vs_KM"]) <= .25 else "neither")
                          for k in ("fusion_10", "fusion_50", "brems_10")}
    # density-free check: charged fusion over bremsstrahlung at 10 / 1 keV (both scale as n^2), and Nicolas eq. 18
    b10 = slice_(10., .1)
    out["ratio_fusion_brems_10keV"] = dict(ours_rel=base["fusion_10"]/base["brems_10_rel"],
                                           ours_nonrel=base["fusion_10"]/base["brems_10_nonrel"],
                                           nicolas=TABLE1["fusion_10"][1]/TABLE1["brems_10"][1],
                                           kirtley_milroy=TABLE1["fusion_10"][0]/TABLE1["brems_10"][0])
    out["nicolas_eq18_at_our_state"] = dict(W_m3=8.0e-36*b10["n"]**2*math.sqrt(b10["Te"]),
                                            vs_nonrel=8.0e-36*b10["n"]**2*math.sqrt(b10["Te"])/b10["brems_nonrel"]-1,
                                            density_scale_to_table=math.sqrt(TABLE1["brems_10"][1]
                                                                             / (8.0e-36*b10["n"]**2*math.sqrt(b10["Te"]))))
    ex = exchange_si(slice_(50., .1)["n"], 50., 5., 15.)
    out["exchange_50_5"] = dict(lnL15=ex, nrl=exchange_si(slice_(50., .1)["n"], 50., 5.))
    out["bank"] = bank()
    return out


MODES = dict(openstar=openstar, openstar_journal=openstar_journal, helion=helion)


def main():
    from opentrap.runctl import PauseRequest, lower_priority
    ap = argparse.ArgumentParser()
    ap.add_argument("modes", nargs="*", default=list(MODES))
    args = ap.parse_args()
    pause = PauseRequest()
    if pause.requested():
        sys.exit(3)
    lower_priority("idle")
    CACHE.mkdir(parents=True, exist_ok=True)
    for m in args.modes:
        if pause.requested():
            sys.exit(3)
        t0 = time.process_time()
        res = MODES[m]()
        res["cpu_s"] = time.process_time()-t0
        (CACHE/f"{m}.json").write_text(json.dumps(res, default=float, indent=1))
        print("mode", m, f"{res['cpu_s']:.2f} cpu s", flush=True)
    res = {m: json.loads((CACHE/f"{m}.json").read_text()) for m in MODES if (CACHE/f"{m}.json").exists()}
    OUT.write_text(json.dumps(res, default=float, indent=1))
    print("wrote", OUT, flush=True)


if __name__ == "__main__":
    main()
