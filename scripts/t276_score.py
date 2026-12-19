"""T-276 scorer. Reads the unit records of scripts/t276_alpha.py and writes findings/t276_alpha.json.

Every statistic is formed from pooled numerator and denominator sums; errors are delete-one-group jackknife over
the 32 matched groups of 8,192 births (the same births across rates, masks and sources form one group), so paired
differences, extrapolations, transfers and margins carry their correlations. Extrapolations and the decision rule
are those of notes/t276_alpha_spec.md section 7. Budget forms are those of section 5, on the imported T-275 closure.

Modes (Rule W launcher): score | partial (print only, whatever units exist).
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from c17_batches import ROOT, MIRROR, digest, encode
import t276_alpha as ta

HERE = Path(__file__).resolve()
OUT = ROOT/"findings/t276_alpha.json"
BACKUP = MIRROR/"t276"
T275 = ROOT/"findings/t275_closure.json"
Z = 2.04
SQ = math.sqrt(2)-1
TOL = .005
E_H = ta.Y_H*ta.T_KEV
PRIMARY = ("b", "a")
REPAIR = tuple(r[0] for r in ta.REPAIR)
FORECAST = dict(fable=dict(a=(.83, .04), b=(.81, .04), P_H_b=(.74, .06)),
                astra=dict(a=(.82, .03), b=(.80, .03)))


# ---------------------------------------------------------------- pooling and jackknife

class Pool:
    def __init__(self, units):
        self.data, batches = {}, set()
        for u in units.values():
            v = u["values"]
            batches.add(v["batch"])
            for m, r in v["masks"].items():
                key = (v["source"], v["rate"], m)
                for f, arr in r["sums"].items():
                    self.data.setdefault(key, {}).setdefault(f, {})[v["batch"]] = np.asarray(arr, float)
        self.batches = sorted(batches)
        self.G = ta.GROUPS*len(self.batches)
        self.arr = {k: {f: np.concatenate([d[b] for b in self.batches]) for f, d in fs.items()}
                    for k, fs in self.data.items()}
        for k, fs in self.arr.items():
            if any(len(a) != self.G for a in fs.values()):
                raise ValueError(f"unmatched groups in {k}")
        self.tot = {k: {f: a.sum() for f, a in fs.items()} for k, fs in self.arr.items()}

    def getter(self, drop=None):
        def s(src, rate, mask, field):
            k = (src, rate, mask)
            return self.tot[k][field] if drop is None else self.tot[k][field]-self.arr[k][field][drop]
        return s

    def has(self, src, rate, mask="b"):
        return (src, rate, mask) in self.arr

    def jk(self, fn):
        full = np.asarray(fn(self.getter()), float)
        reps = np.array([np.asarray(fn(self.getter(g)), float) for g in range(self.G)])
        se = np.sqrt((self.G-1)/self.G*np.sum((reps-reps.mean(0))**2, axis=0))
        return full, se


# ---------------------------------------------------------------- statistics

def q_fg(s, src, r, m):
    return 1-s(src, r, m, "Ex")/s(src, r, m, "E0")


def q_fheat(s, src, r, m):
    return (s(src, r, m, "E0")-s(src, r, m, "Ex")-E_H*s(src, r, m, "n_H"))/s(src, r, m, "E0")


def q_ph(s, src, r, m):
    return s(src, r, m, "n_H")/s(src, r, m, "n")


def q_rg(s, src, r, m):
    """Gross retained energy, keV per birth."""
    return (s(src, r, m, "E0")-s(src, r, m, "Ex"))/s(src, r, m, "n")


def q_heat_sum(s, src, r, m):
    """Endpoint-estimator net heat, keV per birth."""
    return (s(src, r, m, "Qe")+s(src, r, m, "QD")+s(src, r, m, "QT"))/s(src, r, m, "n")


QUANT = dict(f_g=q_fg, f_heat=q_fheat, P_H=q_ph)


def ladder(pool, q, mask, src="mono3520", ref=None, controls_ok=True):
    """Three-level extrapolations and the predeclared decision rule. ref: paired difference mask - ref."""
    def vec(s):
        f = [q(s, src, r, mask)-(q(s, src, r, ref) if ref else 0.) for r in ta.RATES]
        f1, f2, f3 = f
        r12, r23 = f2+(f2-f1)/SQ, f3+(f3-f2)/SQ
        return [f1, f2, f3, r12, r23, (f1-f2)-math.sqrt(2)*(f2-f3), f3-f2, f2-f1, r23-r12]
    v, se = pool.jk(vec)
    names = ["f1", "f2", "f3", "R12", "R23", "D123", "f3_minus_f2", "f2_minus_f1", "R23_minus_R12"]
    val, err = dict(zip(names, v.tolist())), dict(zip(names, se.tolist()))
    d12, d23 = val["f2_minus_f1"], val["f3_minus_f2"]
    s12, s23 = err["f2_minus_f1"], err["f3_minus_f2"]
    reversal = (np.sign(d12) != np.sign(d23)) and abs(d12) > Z*s12 and abs(d23) > Z*s23
    compat = bool(abs(d23) <= abs(d12)+Z*(s23+s12) and not reversal)
    a_fine = Z*err["f3"]+(abs(d23)+Z*s23)/SQ
    a_r23 = Z*err["R23"]+abs(val["R23_minus_R12"])+Z*err["R23_minus_R12"]
    if a_fine <= TOL and compat:
        pick, value, allow = "finest", val["f3"], a_fine
    elif a_r23 <= TOL and compat and controls_ok:
        pick, value, allow = "R23", val["R23"], a_r23
    else:
        lo = min(val["f3"]-a_fine, val["R23"]-a_r23)
        hi = max(val["f3"]+a_fine, val["R23"]+a_r23)
        pick, value, allow = "unresolved", .5*(lo+hi), .5*(hi-lo)
    return dict(levels=dict(zip(ta.RATES, v[:3].tolist())), values=val, se=err, compatible=compat,
                allowance_finest=a_fine, allowance_R23=a_r23, pick=pick, value=value, allowance=allow,
                interval=[value-allow, value+allow])


def single(pool, fn):
    v, se = pool.jk(fn)
    return dict(value=float(v), se=float(se))


# ---------------------------------------------------------------- checks

def unit_checks(units):
    out = dict(counts_close=True, unresolved=0, nesting_violations=0, min_plug_residual=math.inf,
               heat_closure_worst=0., max_u=0., max_overshoot_y=0., kinetic_identity_max_keV=0.)
    for u in units.values():
        v = u["values"]
        out["unresolved"] += v["unresolved"]
        out["nesting_violations"] += v["nesting_violations"]
        out["max_u"] = max(out["max_u"], v["max_u"])
        out["kinetic_identity_max_keV"] = max(out["kinetic_identity_max_keV"], v.get("kinetic_identity_max_keV", 0.))
        for m, r in v["masks"].items():
            s = {k: np.asarray(a) for k, a in r["sums"].items()}
            if not np.array_equal(s["n_prompt"]+s["n_late"]+s["n_H"]+s["n_unres"], s["n"]):
                out["counts_close"] = False
            if r["min_plug_residual"] is not None:
                out["min_plug_residual"] = min(out["min_plug_residual"], r["min_plug_residual"])
            if r["max_overshoot"] is not None:
                out["max_overshoot_y"] = max(out["max_overshoot_y"], r["max_overshoot"])
            heat = (s["Qe"]+s["QD"]+s["QT"]).sum()
            net = (s["E0"]-s["Ex"]-E_H*s["n_H"]).sum()
            out["heat_closure_worst"] = max(out["heat_closure_worst"], abs(heat-net)/s["E0"].sum())
    out["passed"] = bool(out["counts_close"] and out["unresolved"] == 0 and out["nesting_violations"] == 0
                         and out["min_plug_residual"] >= -1e-4 and out["heat_closure_worst"] <= 1e-7
                         and out["kinetic_identity_max_keV"] <= 1e-8)
    return out


def prompt_checks(pool, gates):
    """Prompt fractions per mask and the (b) - (a) difference against the analytic values (section 6.2)."""
    out, ok = {}, True
    for src, e in (("mono3520", ta.E_MONO), ("mono3500", ta.E_CTRL)):
        if not pool.has(src, 1024):
            continue
        s = pool.getter()
        N = s(src, 1024, "b", "n")
        rows = {}
        for mk in ta.MASKS:
            p = float(ta.prompt_probability(e/ta.T_KEV, mk["chi"], mk["rt"], mk["rp"]))
            got = s(src, 1024, mk["name"], "n_prompt")/N
            tol = 4*math.sqrt(p*(1-p)/N)+1/N
            rows[mk["name"]] = dict(sampled=got, analytic=p, tolerance=tol, passed=bool(abs(got-p) <= tol))
        pd = rows["b"]["analytic"]-rows["a"]["analytic"]
        gd = rows["b"]["sampled"]-rows["a"]["sampled"]
        tol = 4*math.sqrt(pd*(1-pd)/N)+1/N
        rows["difference_b_minus_a"] = dict(sampled=gd, analytic=pd, tolerance=tol, passed=bool(abs(gd-pd) <= tol))
        ok &= all(r["passed"] for r in rows.values())
        out[src] = rows
    return out, bool(ok)


def thermal_checks(pool, gates):
    if not pool.has("thermal", 1024):
        return None, True
    th = gates["results"]["host"]["thermal_source"]
    er_m, er_v = th["relative_mean_quadrature_keV"], th["relative_var_quadrature_keV2"]
    k = ta.KAPPA
    T = ta.T_KEV
    eps = (1-k)*(ta.Q_KEV+er_m)
    want = dict(K=1.5*T, Er=er_m, E0=eps+k*1.5*T, var_E0=2*k*T*eps+k*k*1.5*T*T+(1-k)**2*er_v, mu=0., mu2=1/3)

    def stats(s):
        n = s("thermal", 1024, "b", "n")
        m = lambda f: s("thermal", 1024, "b", f)/n
        e0 = m("E0")
        return [m("K"), m("Er"), e0, m("E0sq_src")-e0*e0, m("mu"), m("mu2"), m("Epair")]
    v, se = pool.jk(stats)
    rows = {}
    for i, name in enumerate(("K", "Er", "E0", "var_E0", "mu", "mu2")):
        rows[name] = dict(sampled=float(v[i]), expected=want[name], se=float(se[i]),
                          passed=bool(abs(v[i]-want[name]) <= 4*se[i]))
    rows["E_pair_sample_keV"] = dict(value=float(v[6]), se=float(se[6]))
    for mask in PRIMARY:
        r = single(pool, lambda s, m=mask: s("thermal", 1024, m, "res_ind")/s("thermal", 1024, m, "n"))
        e = single(pool, lambda s, m=mask: s("thermal", 1024, m, "res_E")/s("thermal", 1024, m, "n"))
        rows[f"prompt_residual_{mask}"] = dict(count=r, energy=e, passed=bool(abs(r["value"]) <= 4*r["se"]
                                                                          and abs(e["value"]) <= 4*e["se"]))
    ok = all(r.get("passed", True) for r in rows.values())
    return rows, bool(ok)


# ---------------------------------------------------------------- budget (section 5)

def budget(sel, gates):
    import t275_closure as tc
    ref = tc.reference()
    pair = tc.pair_energy_over_t(tc.T_KEV)["total"]
    e_pair = pair*tc.T_KEV
    share = ta.KAPPA*1.5*tc.T_KEV+(1-ta.KAPPA)*(pair-1.5)*tc.T_KEV
    D = ref["fusion"]*ref["V"]/(17600.*1e6)                     # MW per keV per birth
    mult = (.79, .76)
    e_out = dict(he45=E_H, he256=(1+ta.CHI)*tc.T_KEV)
    stored = json.loads(T275.read_bytes())["cases"]
    checks = dict(D_MW_per_keV=D, D_expected=3e9/17600/1e6, alpha_share_keV=share, E_pair_keV=e_pair,
                  t275_rows=[], p_base=[], charge_residual_worst=0.)
    rows = {}
    for drain, pump in ref["pumps"].items():
        for phi in (0., 1.):
            c = tc.closure(ref, mult, pump, .7, phi, 1.5, pair)
            row, = [r for r in stored if r["pair"] == "chair_0.79_0.76" and r["drain"] == drain
                    and r["deposition"] == "partial70" and r["phi"] == phi and r["e_loc"] == 1.5]
            checks["t275_rows"].append(abs(c["margin"]/1e6-row["margin_after40_MW"]))
            L = c["lines"]
            p_base = (c["margin"]-.7*ref["slope"]*ref["V"]+L["burn_debit"]+L["ash_heat"])/1e6
            direct = ((ref["avail_full"]-ref["slope"])*ref["V"]-L["direct_ions"]-L["pumped_ions"]
                      -L["end_electrons"]-L["local_ash_electrons"]-40e6)/1e6
            checks["p_base"].append(abs(p_base-direct))
            checks["charge_residual_worst"] = max(checks["charge_residual_worst"], abs(c["charge_residual"]))
            for mask in PRIMARY:
                s = sel[mask]
                key = f"{drain}_phi{phi:g}_{mask}"
                f35, f35a = s["f_g_3500"]["value"], s["f_g_3500"]["allowance"]
                f52, f52a = s["f_g"]["value"], s["f_g"]["allowance"]
                rep = tc.closure(ref, mult, pump, f35, phi, 1.5, pair)
                rep_check = p_base+D*(3500*f35-e_pair*(1-.2*f35)-E_H)
                checks["p_base"].append(abs(rep["margin"]/1e6-rep_check))
                r = dict(P_base_MW=p_base,
                         reproduction=dict(f_g=f35, margin_MW=rep["margin"]/1e6,
                                           allowance_MW=D*(3500+.2*e_pair)*f35a,
                                           f_g_3520_on_frozen_scale=f52,
                                           margin_3520_frozen_MW=tc.closure(ref, mult, pump, f52, phi, 1.5,
                                                                            pair)["margin"]/1e6))
                for cold, f, fa, ph, pha in ((3500, f35, f35a, s["P_H_3500"]["value"], s["P_H_3500"]["allowance"]),
                                             (3520, f52, f52a, s["P_H"]["value"], s["P_H"]["allowance"])):
                    for lab, eo in e_out.items():
                        m = p_base+D*(cold*f-e_pair+share*f-ph*eo)
                        r[f"mono{cold}_{lab}"] = dict(margin_MW=m, allowance_MW=D*((cold+share)*fa+eo*pha))
                    r[f"mono{cold}_break_even_P_H_he256"] = (p_base+D*(cold*f-e_pair+share*f))/(D*e_out["he256"])
                if "thermal" in s:
                    t = s["thermal"]
                    for lab, eo in e_out.items():
                        m1 = p_base+D*(t["R_g_keV"]["value"]-e_pair-t["P_H"]["value"]*eo)
                        m2 = p_base+D*(t["heat_keV"]["value"]-e_pair+t["P_H"]["value"]*(E_H-eo))
                        checks.setdefault("resolved_forms_worst_MW", 0.)
                        checks["resolved_forms_worst_MW"] = max(checks["resolved_forms_worst_MW"], abs(m1-m2))
                        r[f"thermal_{lab}"] = dict(margin_MW=m1, margin_heat_form_MW=m2,
                                                   allowance_MW=D*(t["R_g_keV"]["allowance"]+eo*t["P_H"]["allowance"]))
                rows[key] = r
    checks["passed"] = bool(max(checks["t275_rows"]) <= 1e-3 and max(checks["p_base"]) <= 1e-3
                            and checks["charge_residual_worst"] <= 1e-10
                            and checks.get("resolved_forms_worst_MW", 0.) <= 1e-3
                            and abs(D/checks["D_expected"]-1) <= 1e-12)
    return dict(lifetimes="T-274 chair pair 0.79 (D), 0.76 (T) of Cohen; T-277 rows skipped (113 kV point rejected)",
                local_electrons="1.5T", rows=rows, checks=checks)


# ---------------------------------------------------------------- main scoring

def load_units(partial):
    gates = json.loads(ta.GATES.read_bytes())
    if not gates["passed"] or gates["compute"] != ta.compute_identity():
        raise ValueError("gates not passed for this code")
    units = {}
    for key in ta.unit_keys():
        u = ta.load(key)
        if u is None:
            if partial:
                continue
            raise ValueError(f"missing unit {key}")
        units[key] = u
    return units, gates


def score(partial=False):
    units, gates = load_units(partial)
    pool = Pool(units)
    uc = unit_checks(units)
    pc, prompt_ok = prompt_checks(pool, gates)
    tc_rows, thermal_ok = thermal_checks(pool, gates)
    controls_ok = bool(gates["passed"])
    masks = [mk["name"] for mk in ta.MASKS]
    result, sel = {}, {}
    for mask in masks:
        lad = {name: ladder(pool, q, mask, controls_ok=controls_ok) for name, q in QUANT.items()}
        r = dict(ladder=lad)
        if mask != "b":
            r["minus_b"] = {name: ladder(pool, q, mask, ref="b", controls_ok=controls_ok)
                            for name, q in (("f_g", q_fg), ("f_heat", q_fheat), ("P_H", q_ph))}
        s = {}
        for name in ("f_g", "f_heat", "P_H"):
            s[name] = dict(value=lad[name]["value"], allowance=lad[name]["allowance"], pick=lad[name]["pick"])
        # Mono births all carry E_0 = 3520 keV, so R_g follows the f_g pick exactly.
        s["R_g_keV"] = dict(value=ta.E_MONO*s["f_g"]["value"], allowance=ta.E_MONO*s["f_g"]["allowance"],
                            pick=s["f_g"]["pick"])
        if pool.has("mono3500", 1024):
            for name, q in (("f_g", q_fg), ("P_H", q_ph), ("f_heat", q_fheat)):
                d = single(pool, lambda g, q=q, m=mask: q(g, "mono3500", 1024, m)-q(g, "mono3520", 1024, m))
                s[f"{name}_3500"] = dict(value=s[name]["value"]+d["value"],
                                         allowance=s[name]["allowance"]+Z*d["se"], paired_difference_1024=d)
            r["mono3500_single_rate_1024"] = {n: single(pool, lambda g, q=q, m=mask: q(g, "mono3500", 1024, m))
                                              for n, q in dict(QUANT, R_g_keV=q_rg).items()}
        if pool.has("thermal", 512) and pool.has("thermal", 1024):
            th = {}
            for name, q in (("f_g", q_fg), ("P_H", q_ph), ("R_g_keV", q_rg), ("heat_keV", q_heat_sum)):
                diffs = {rate: single(pool, lambda g, q=q, m=mask, rr=rate: q(g, "thermal", rr, m)
                                      - q(g, "mono3520", rr, m)) for rate in (512, 1024)}
                if name == "heat_keV":
                    base = s["R_g_keV"]["value"]-E_H*s["P_H"]["value"]
                    ballow = s["R_g_keV"]["allowance"]+E_H*s["P_H"]["allowance"]
                else:
                    base, ballow = s[name]["value"], s[name]["allowance"]
                res = abs(diffs[1024]["value"]-diffs[512]["value"])
                th[name] = dict(value=base+diffs[1024]["value"], allowance=ballow+Z*diffs[1024]["se"]+res,
                                difference_by_rate={str(k): v for k, v in diffs.items()},
                                rate_change_of_difference=res)
            fmono = s["f_g"]["value"]
            df = th["f_g"]["difference_by_rate"]["1024"]
            bound = abs(df["value"])+Z*df["se"]+th["f_g"]["rate_change_of_difference"]
            th["broadening_effect"] = dict(delta_f_g=df["value"], delta_points=100*df["value"],
                                           bound_95=bound, below_1pct_of_f_mono=bool(bound < .01*fmono),
                                           delta_keV_per_birth=th["R_g_keV"]["difference_by_rate"]["1024"])
            s["thermal"] = th
            r["thermal"] = th
        r["selected"] = s
        result[mask] = r
        sel[mask] = s
    # Heat split and the finite-h check of the endpoint estimator against the rate integrals.
    split = {}
    for mask in PRIMARY:
        def heat(s, m=mask):
            out = []
            for r in ta.RATES:
                e0 = s("mono3520", r, m, "E0")
                q = [s("mono3520", r, m, f) for f in ("Qe", "QD", "QT")]
                rr = [s("mono3520", r, m, f) for f in ("Re", "RD", "RT")]
                out += [x/e0 for x in q]+[x/sum(q) for x in q]+[(b-a)/e0 for a, b in zip(q, rr)]
            return out
        v, se = pool.jk(heat)
        lab = [f"{r}_{k}_{j}" for r in ta.RATES for k in ("of_birth", "share_of_Q", "rate_minus_endpoint")
               for j in ("e", "D", "T")]
        split[mask] = {k: dict(value=float(a), se=float(b)) for k, a, b in zip(lab, v, se)}
    # Diagnostics: edge exclusion, residence time and fast inventory, stop-time quantiles, exit energies.
    import t275_closure as tc
    ref = tc.reference()
    a_rate = ref["fusion"]/(17.6*tc.MEV*tc.N)
    tau = ta.tau_star()
    D = ref["fusion"]*ref["V"]/(17600.*1e6)
    diag = {}
    for mask in PRIMARY:
        d = {}
        for B in ta.FIELDS_T:
            d[f"edge_{B:g}T"] = dict(
                f_g_weighted=single(pool, lambda s, m=mask, B=B: s("mono3520", 1024, m, f"W{B:g}")
                                    / s("mono3520", 1024, m, "E0")),
                excluded_weight=single(pool, lambda s, m=mask, B=B: s("mono3520", 1024, m, f"Wx{B:g}")
                                       / s("mono3520", 1024, m, "n")),
                excluded_birth_energy_MW=single(pool, lambda s, m=mask, B=B: D*s("mono3520", 1024, m, f"WxE{B:g}")
                                                / s("mono3520", 1024, m, "n")))
            d[f"edge_{B:g}T"]["retained_points_lost"] = 100*(sel[mask]["f_g"]["value"]
                                                            - d[f"edge_{B:g}T"]["f_g_weighted"]["value"])
        t = single(pool, lambda s, m=mask: tau*s("mono3520", 1024, m, "t")/s("mono3520", 1024, m, "n"))
        ie = single(pool, lambda s, m=mask: tau*s("mono3520", 1024, m, "IE")/s("mono3520", 1024, m, "n"))
        d["residence"] = dict(mean_stop_time_s=t, mean_integral_E_dt_keV_s=ie, a_per_s=a_rate,
                              n_fast_over_n=a_rate*t["value"], p_fast_over_p_thermal=a_rate*ie["value"]/(3*ta.T_KEV),
                              mean_E_while_resident_keV=ie["value"]/t["value"])
        hist = np.zeros(ta.HIST_BINS)
        for u in units.values():
            v = u["values"]
            if v["source"] == "mono3520" and v["rate"] == 1024:
                hist += np.asarray(v["masks"][mask]["hist"])
        c = np.cumsum(hist)/hist.sum()
        d["stop_time_quantiles_s"] = {str(q): float(tau*ta.HIST_WIDTH*(np.searchsorted(c, q)+1))
                                      for q in (.05, .25, .5, .75, .95)}
        d["late_exit_mean_keV"] = single(pool, lambda s, m=mask: s("mono3520", 1024, m, "Ex_late")
                                         / s("mono3520", 1024, m, "n_late"))
        d["late_exit_fraction"] = single(pool, lambda s, m=mask: s("mono3520", 1024, m, "n_late")
                                         / s("mono3520", 1024, m, "n"))
        d["prompt_energy_fraction"] = single(pool, lambda s, m=mask: s("mono3520", 1024, m, "Ex_prompt")
                                             / s("mono3520", 1024, m, "E0"))
        d["late_energy_fraction"] = single(pool, lambda s, m=mask: s("mono3520", 1024, m, "Ex_late")
                                           / s("mono3520", 1024, m, "E0"))
        d["mean_overshoot_y"] = single(pool, lambda s, m=mask: s("mono3520", 1024, m, "over")
                                       / s("mono3520", 1024, m, "n_H"))
        diag[mask] = d
    bud = None if partial else budget(sel, gates)
    fc = forecast_items(sel, result)
    doc = dict(test="T-276", spec="notes/t276_alpha_spec.md",
               model=dict(T_keV=ta.T_KEV, n0=ta.N0, lnLambda=ta.LNL, tau_star_s=tau, chi=ta.CHI, y_handoff=ta.Y_H,
                          masks=ta.MASKS, rates_per_tau_star=list(ta.RATES), births=pool.G*ta.BATCH//ta.GROUPS,
                          groups=pool.G, horizon_tau_star=ta.HORIZON),
               gates=dict(passed=gates["passed"], checks=gates["checks"], results=gates["results"]),
               unit_checks=uc, prompt_checks=pc, prompt_passed=prompt_ok, thermal_source_checks=tc_rows,
               thermal_passed=thermal_ok, masks=result, heat_split=split, diagnostics=diag, budget=bud,
               forecast=fc, wall_seconds={k: u["seconds"] for k, u in units.items()},
               notes=["f_g = 1 - <E_x>/<E_0> over all births (prompt exits at the birth energy, thermal handoff "
                      "E_x = 0); f_heat = (<E_0> - <E_x> - 45 keV P_H)/<E_0>; P_H thermal handoff fraction.",
                      "Levels 256/512/1024 per tau* on one paired 1024 fine grid. R12 = f2 + (f2 - f1)/(sqrt2 - 1), "
                      "R23 likewise; pick by the section 7 rule with tolerance 0.005 (absolute) and 2.04 SE.",
                      "Errors: delete-one-group jackknife over 32 groups of 8,192 matched births.",
                      "3500 keV and thermal-source values are transferred: selected 3520 value plus the paired "
                      "difference at 1024 (thermal: allowance adds the change of that difference between 512 and 1024).",
                      "Heat channels by the endpoint estimator T<F_j(y0) - F_j(y_stop)>, y_stop = 1.5 at handoff; "
                      "rate_minus_endpoint is the device pre-step rate integral minus that estimator."],
               sources={p.relative_to(ROOT).as_posix(): digest(p.read_bytes())
                        for p in ta.CODE+[HERE, T275, ta.GATES, ROOT/"scripts/t275_closure.py"]})
    if partial:
        print(json.dumps(dict(selected=sel, unit_checks=uc, prompt=prompt_ok), indent=1, default=lambda o: o.item()))
        return 0
    print(write_result(doc), flush=True)
    return 0


def release_failures(doc):
    """Final checks that must all pass before any price or forecast verdict is written."""
    g = doc["gates"]
    bud = doc["budget"]
    fails = []
    if not (g["passed"] and all(bool(v) for v in g["checks"].values())):
        fails.append("preflight gates")
    if not doc["unit_checks"]["passed"]:
        fails.append("unit checks")
    if not doc["prompt_passed"]:
        fails.append("prompt checks")
    if not doc["thermal_passed"]:
        fails.append("thermal source checks")
    if bud is None or not bud["checks"]["passed"]:
        fails.append("budget checks")
    return fails


def unresolved_picks(result):
    """An unresolved ladder is a valid outcome of the rule, not a failed check: listed, not refused."""
    out = []
    for mask, r in result.items():
        for part in ("ladder", "minus_b"):
            for name, lad in r.get(part, {}).items():
                if lad["pick"] == "unresolved":
                    out.append(f"{mask}/{part}/{name}")
    return out


def write_result(doc, paths=None):
    """Refuse (and leave any earlier result untouched) unless every final check passed."""
    fails = release_failures(doc)
    if fails:
        raise ValueError("T-276 result not written, failed final checks: "+", ".join(fails))
    doc = dict(doc, release=dict(passed=True, unresolved_picks=unresolved_picks(doc["masks"])))
    data = encode(json.loads(json.dumps(doc, default=lambda o: o.item())))
    for path in (paths if paths is not None else (OUT, BACKUP/OUT.name)):
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        if digest(path.read_bytes()) != digest(data):
            raise ValueError(f"readback {path}")
    return digest(data)


def forecast_items(sel, result):
    out = {}
    for who, items in FORECAST.items():
        for mask in ("a", "b"):
            c, w = items[mask]
            v = sel[mask]["f_g"]["value"]
            out[f"{who}_f_g_{mask}"] = dict(forecast=[c-w, c+w], value=v, hit=bool(c-w <= v <= c+w))
    lo, hi = .01, .03
    drop = result["a"]["minus_b"]["f_g"]["value"]              # f_g(a) - f_g(b): how much lower (b) is
    out["fable_separated_lower_by_1_to_3_points"] = dict(forecast=[lo, hi], value=drop, hit=bool(lo <= drop <= hi))
    c, w = FORECAST["fable"]["P_H_b"]
    v = sel["b"]["P_H"]["value"]
    out["fable_P_H_b"] = dict(forecast=[c-w, c+w], value=v, hit=bool(c-w <= v <= c+w))
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("score", "partial"))
    return score(partial=parser.parse_args().mode == "partial")


if __name__ == "__main__":
    raise SystemExit(main())
