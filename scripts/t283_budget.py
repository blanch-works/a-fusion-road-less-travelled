"""T-283. One consolidated budget of the repaired 300 m point, with every measured input switchable.

Pure arithmetic on stored results; imports t275_closure for the reference and the electron-barrier shape.

Margin (MW, after the 40 MW support allowance) =
    (A0 - lines) V - 40 + alpha - brems_extra,
where A0 = avail_full - slope is T-275's available power density with no alpha deposition, lines = n T [sum_s d_s
eps_s + eps_pump p + (1 + x_e) j + 2 a (1 - phi) e_loc] with d_s = 1/(2 tau_s), j = d + p + 2 a phi and the
electron barrier x_e re-solved from shape(x_e) j = shape(x0) d0 (T-275 / T-280).

Switches (off = the T-275 assumption, on = the measured input):
  (ii)  direct lifetimes and exit energies: off tau = T-249 tau x chair pair (0.79, 0.76), eps = 1 + 113/30;
        on tau = T-249 tau x (lifetime / Cohen R_t 5 at x 113/30) from T-280 (x 5.25, 6) or T-283 (x 7), eps = the
        flux-weighted exit energy.
  (i)   pump rate: off T-249 nominal; on T-282 (157.5, 180 kV) or T-282 x the T-283 paired ratio (210 kV, levers).
  (iv)  pumped-ion energy: off 1.5 T; on the measured rate-weighted mean W / T of pumped ions.
  (iii) alpha retention and the helium / pair-energy ledger: off T-275's 70% deposition credit, burn debit
        a pair (1 - 0.2 dep) and ash heat 1.5 a T; on form 2 of notes/t276_alpha_spec.md section 5:
        D [3520 f_g - E_pair + share f_g - P_H E_out], D = fusion V / 17600 MW per keV per birth, share =
        0.8 x 1.5 T + 0.2 (pair - 1.5) T, f_g and P_H from the matching T-276 mask, E_out 45 keV or (1 + 2x) T.
  (vi)  extra bremsstrahlung from the fast-alpha electrons at fixed fuel density (T-276 review section 4 item 3):
        the T-249 bremsstrahlung form at n_e (1 + 2 r), Z_eff (1 + 4 r)/(1 + 2 r), r = n_fast / n of the separated
        mask, minus its value at r = 0.
  (v)   the T-275 ash-electron charge route, phi = 0 (all local) and 1 (all at the ends), is shown as two columns.
The waterfall turns the switches on in the order ii, i, iv, iii, vi, starting from T-275's frozen number.
"""
import json
import math

from scipy.optimize import brentq

from c17_batches import ROOT
import t275_closure as tc
import zero_d_advanced_fuels as fuel

T249 = ROOT/"findings/t249_density.json"
T276 = ROOT/"findings/t276_alpha.json"
T280 = ROOT/"findings/t280_reprice.json"
T282 = ROOT/"findings/t282_pump.json"
INPUTS = [T249, T276, T280, T282, ROOT/"findings/t275_closure.json"]
SPECIES = ("D", "T")
ORDER = ("ii", "i", "iv", "iii", "vi")
ALL = frozenset(ORDER)
CHAIR = (.79, .76)
DEP_OLD = .7
E_LOC = 1.5
E_COLD = 3520.
E_H = 45.
KAPPA = .8
X = {"157.5": 5.25, "180": 6., "210": 7.}
MASK = {"157.5": "x5.25", "180": "x6", "210": "x6"}       # 210 kV uses the chi = 12 (180 kV) alpha masks
RPS = (.3, .83)
LEVER_ROWS = ("L4.5", "L3", "dip45", "dip60", "L4.5_dip45")


def constants():
    ref = tc.reference()
    pair = tc.pair_energy_over_t(tc.T_KEV)["total"]
    e_pair = pair*tc.T_KEV
    return dict(ref=ref, pair=pair, e_pair=e_pair, D=ref["fusion"]*ref["V"]/(17600.*1e6),
                share=KAPPA*1.5*tc.T_KEV+(1-KAPPA)*(pair-1.5)*tc.T_KEV,
                a=ref["fusion"]/(17.6*tc.MEV*tc.N))


def brems_extra(ref, r):
    """MW: T-249 bremsstrahlung form with the fast-alpha electrons added at fixed fuel density."""
    n = tc.N
    b0 = fuel.brems_W_m3(n, 1., tc.T_KEV)
    b1 = fuel.brems_W_m3(n*(1+2*r), (1+4*r)/(1+2*r), tc.T_KEV)
    return dict(base_MW=b0*ref["V"]/1e6, extra_MW=(b1-b0)*ref["V"]/1e6, multiplier=b1/b0, n_fast_over_n=r)


def margin(c, row, on, phi, he="45", p=None, e_pump=None):
    """One case. ``row``: tau (s), eps (T), p, e_pump (T), f_g, P_H, x, brems (MW). ``on``: switches."""
    ref = c["ref"]
    tau = row["tau"] if "ii" in on else [t*m for t, m in zip(ref["tau"], CHAIR)]
    eps = row["eps"] if "ii" in on else [1+tc.PLUG]*2
    pp = (row["p"] if p is None else p) if "i" in on else ref["pumps"]["nominal"]
    ep = (row["e_pump"] if e_pump is None else e_pump) if "iv" in on else 1.5
    d_s = [.5/t for t in tau]
    a = c["a"]
    j = sum(d_s)+pp+2*a*phi
    target = tc.shape(ref["x0"])*ref["d0"]
    x_e = brentq(lambda z: tc.shape(z)*j-target, .1, 40., xtol=1e-15, rtol=1e-15, maxiter=500)
    K = ref["nt"]*ref["V"]/1e6
    lines = dict(direct_ions=K*sum(r*e for r, e in zip(d_s, eps)), pumped_ions=K*ep*pp,
                 end_electrons=K*(1+x_e)*j, local_ash_electrons=K*2*a*(1-phi)*E_LOC)
    p_base = (ref["avail_full"]-ref["slope"])*ref["V"]/1e6-sum(lines.values())-40.
    if "iii" in on:
        e_out = E_H if he == "45" else (1+2*row["x"])*tc.T_KEV
        alpha = c["D"]*(E_COLD*row["f_g"]-c["e_pair"]+c["share"]*row["f_g"]-row["P_H"]*e_out)
    else:
        alpha = DEP_OLD*ref["slope"]*ref["V"]/1e6-K*(1.5*a+a*c["pair"]*(1-.2*DEP_OLD))
    brem = row["brems"] if "vi" in on else 0.
    m = p_base+alpha-brem
    return dict(after40=m, before40=m+40., P_base=p_base, alpha=alpha, brems_extra=brem, x_e=x_e, p=pp,
                e_pump=ep, lines=lines)


def waterfall(c, row, phi, he):
    on, prev = set(), margin(c, row, set(), phi, he)["after40"]
    steps = dict(t275_frozen=prev)
    for s in ORDER:
        on.add(s)
        now = margin(c, row, on, phi, he)["after40"]
        steps[s] = now-prev
        prev = now
    steps["consolidated"] = prev
    return steps


def mult_tau(c, lifetimes, cohen):
    return [t*lifetimes[s]/cohen[s] for t, s in zip(c["ref"]["tau"], SPECIES)]


def rows(c, levers, life7):
    """All budget rows: kv x R_p at base length and dip, then the 180 kV, R_p 0.3 lever points."""
    t280, t282 = json.loads(T280.read_bytes()), json.loads(T282.read_bytes())
    masks = json.loads(T276.read_bytes())["masks"]
    r_fast = json.loads(T276.read_bytes())["diagnostics"]["b"]["residence"]["n_fast_over_n"]
    brem = brems_extra(c["ref"], r_fast)
    cohen = t280["cohen_R5_x113"]
    out = {}
    for kv, x in X.items():
        for rp in RPS:
            if kv == "210":
                key = f"x7_Rp{rp:g}"
                life = {s: life7[f"{key}/{s}"]["value"] for s in SPECIES}
                eps = [life7[f"{key}/{s}"]["exit"]["mean_exit_energy"] for s in SPECIES]
                p = levers["kv210"]["p_on_t282_base"]
                e_pump = levers["kv210"]["pumped_energy_over_T"]["value"]
                src = "T-283 x 7 lifetimes and exit energy; pump T-282 180 kV x T-283 paired ratio"
            else:
                key = f"x{x:.4f}_Rp{rp:g}"
                life = {s: t280["lifetimes"][f"{key}/{s}"]["value"] for s in SPECIES}
                eps = [t280["exit_energy"][f"{key}/{s}"]["mean_exit_energy"] for s in SPECIES]
                p = t282["fixed_point"][kv]["p"]
                e_pump = t282["pumped_energy_over_T"][kv]["value"]
                src = "T-280 lifetimes and exit energy; T-282 pump and pumped energy"
            mk = masks[f"{MASK[kv]}_Rp{rp:g}"]["selected"]
            label = f"{kv}/Rp{rp:g}" + ("/mixed" if rp != .3 else "")
            out[label] = dict(kv=kv, x=x, rp=rp, lever="base", tau=mult_tau(c, life, cohen), lifetimes=life,
                              eps=eps, p=p["value"], p_se=p["se"], e_pump=e_pump, f_g=mk["f_g"]["value"],
                              P_H=mk["P_H"]["value"], mask=f"{MASK[kv]}_Rp{rp:g}", brems=brem["extra_MW"],
                              source=src + ("; mixed geometry: pump from the R_p 0.3 run" if rp != .3 else ""))
    for k in LEVER_ROWS:
        r = dict(out["180/Rp0.3"])
        r.update(lever=k, p=levers[k]["p_on_t282_base"]["value"], p_se=levers[k]["p_on_t282_base"]["se"],
                 e_pump=levers[k]["pumped_energy_over_T"]["value"],
                 source="180 kV R_p 0.3 inputs; pump T-282 180 kV x T-283 paired ratio; direct loss independent of "
                        "dip and length")
        out[f"180/Rp0.3/{k}"] = r
    for r in out.values():
        if isinstance(r["p"], dict):
            r["p"], r["p_se"] = r["p"]["value"], r["p"]["se"]
    return out, brem


def table(c, rws):
    out = {}
    for label, row in rws.items():
        cases = {}
        for phi in (0., 1.):
            for he in ("45", "plug"):
                full = margin(c, row, ALL, phi, he)
                lo = margin(c, row, ALL, phi, he, p=row["p"]+2*row["p_se"])["after40"]
                hi = margin(c, row, ALL, phi, he, p=row["p"]-2*row["p_se"])["after40"]
                cases[f"phi{phi:g}/he{he}"] = dict(before40_MW=full["before40"], after40_MW=full["after40"],
                                                   pump_2sigma_after40_MW=[lo, hi], P_base_MW=full["P_base"],
                                                   alpha_MW=full["alpha"], brems_extra_MW=full["brems_extra"],
                                                   x_e=full["x_e"], lines_MW=full["lines"],
                                                   he_exit_keV=E_H if he == "45" else (1+2*row["x"])*tc.T_KEV,
                                                   waterfall_MW=waterfall(c, row, phi, he))
        out[label] = dict(inputs={k: row[k] for k in row if k != "brems"}, cases=cases)
    return out


# ---------------------------------------------------------------- regressions and cross-checks

def check_t275(c):
    """All switches off reproduces T-275's frozen closure (chair pair, nominal pump, 70%) for any row."""
    ref = c["ref"]
    dummy = dict(tau=None, eps=None, p=None, e_pump=None, f_g=None, P_H=None, x=None, brems=None)
    return max(abs(margin(c, dummy, set(), phi)["after40"]
                   - tc.closure(ref, CHAIR, ref["pumps"]["nominal"], DEP_OLD, phi, E_LOC, c["pair"])["margin"]/1e6)
               for phi in (0., 1.))


def check_t282(c, rws):
    """(ii) and (i) on, (iv) as the row says, (iii) and (vi) off: T-282's 70% table, every row and pump value."""
    t282 = json.loads(T282.read_bytes())["budget"]
    worst, n = 0., 0
    for name, b in t282.items():
        kv, variant = name.split("/")
        if kv == "113":
            continue
        row = rws[f"{kv}/Rp0.3"] if variant.startswith("b_") else rws[f"{kv}/Rp0.83/mixed"]
        for r in b["rows"]:
            on = {"ii", "i"} | ({"iv"} if r["eps_pump"] == "measured" else set())
            m = margin(c, row, on, r["phi"], p=r["p"], e_pump=r["eps_pump_value"])["after40"]
            worst = max(worst, abs(m-r["margin_after40_MW"]["0.7"]))
            n += 1
    return worst, n


def check_t276(c):
    """(iii) alone on T-275's inputs with T-276's separated mask reproduces T-276's mono 3520 rows (45 and 256
    keV, nominal drain, phi 0 and 1) and the review's P_base -437.094 MW."""
    doc = json.loads(T276.read_bytes())
    s = doc["masks"]["b"]["selected"]
    # x = 113/30 makes (1 + 2x) T = (1 + chi) T = 256 keV, T-276's plug exit at 113 kV.
    row = dict(tau=None, eps=None, p=None, e_pump=None, f_g=s["f_g"]["value"], P_H=s["P_H"]["value"],
               x=tc.PLUG, brems=None)
    worst, out = 0., {}
    for phi in (0., 1.):
        for he in ("45", "256"):
            m = margin(c, row, {"iii"}, phi, "45" if he == "45" else "plug")
            want = doc["budget"]["rows"][f"nominal_phi{phi:g}_b"][f"mono3520_he{he}"]["margin_MW"]
            worst = max(worst, abs(m["after40"]-want))
            out[f"phi{phi:g}/he{he}"] = dict(mine=m["after40"], t276=want, P_base=m["P_base"])
    return worst, out


def build(levers, life7):
    c = constants()
    rws, brem = rows(c, levers, life7)
    tab = table(c, rws)
    t275 = check_t275(c)
    t282, n282 = check_t282(c, rws)
    t276, x276 = check_t276(c)
    t249_row, = [r for r in json.loads(T249.read_bytes())["rows"] if r["case"]["n_central_m3"] == tc.N]
    checks = dict(all_off_vs_t275_MW=t275, t282_table_vs_t282_MW=t282, t282_rows_compared=n282,
                  t276_mono3520_vs_t276_MW=t276, t276_cross=x276,
                  P_base_phi1_vs_review=x276["phi1/he45"]["P_base"]-(-437.094),
                  D_vs_3000_over_17600=c["D"]/(3000/17600)-1, share_keV=c["share"],
                  brems_base_vs_t249=brem["base_MW"]/(find(t249_row, "brem_W_m3")*c["ref"]["V"]/1e6)-1)
    checks["passed"] = bool(t275 <= 1e-6 and t282 <= .1 and t276 <= 1e-6
                            and abs(checks["P_base_phi1_vs_review"]) <= 5e-3
                            and abs(checks["brems_base_vs_t249"]) <= 1e-9)
    return dict(switch_order=list(ORDER), brems=brem, rows=tab, checks=checks,
                notes=["Margins in MW after the 40 MW support allowance unless labelled before40.",
                       "he45: thermal helium leaves at 45 keV; heplug: at (1 + 2x) T over the plug.",
                       "210 kV rows use the chi = 12 alpha masks (T-276 has none at chi = 14).",
                       "R_p 0.83 rows are mixed geometry: the pump rate comes from the R_p 0.3 part E run.",
                       "Lever rows change only the pump rate and pumped-ion energy; direct loss, alpha masks and "
                       "exit energies are those of 180 kV, R_p 0.3."])


def find(doc, key):
    """First value stored under ``key`` anywhere in a nested JSON document."""
    if isinstance(doc, dict):
        if key in doc:
            return doc[key]
        items = doc.values()
    elif isinstance(doc, list):
        items = doc
    else:
        return None
    for v in items:
        r = find(v, key)
        if r is not None:
            return r
    return None
