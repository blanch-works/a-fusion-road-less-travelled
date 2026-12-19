"""T-297 scorer. Reads logs/t297/units and gates.json (scripts/t297_alpha_te.py) and writes
findings/t297_alpha_te.json: one record per (field, T_e) for the budget code, plus checks and forecast scoring.

Estimators are T-276's (t276_score.Pool, ladder and the section 7 decision rule over 32 matched groups of 8,192
births), with the heat to each bath from the FP64 pre-step rate integrals (Q64e, Q64D, Q64T), never the
endpoint estimator. Births and kicks are shared by the four temperatures, so differences from T_e = 30 keV are
paired (same groups). Run through the launcher: t297_alpha_te.py score.
"""
import json
import math

import numpy as np

from c17_batches import ROOT, digest, encode
import t276_alpha as ta
import t276_score as sc
import t297_alpha_te as tq

TI = tq.TI
MAIN3T = "rt8.33_rp1.38"
# Fable before launch (row T-297). 3 T mask; T_e: (centre, half width) or (lo, hi) for the stop time.
FORECAST = dict(f_g={25.: (.870, .010), 20.: (.890, .012), 15.: (.910, .015)},
                heat_e={25.: (.58, .03), 20.: (.64, .03), 15.: (.70, .03)},
                stop_s={25.: (1.4, 1.6), 20.: (1.0, 1.3), 15.: (.7, 1.0)},
                pressure_over_stop=(.9, 1.1), same_shift_points=.01)
RULES = ["f_g and heat_e: the decision-rule (ladder) value; stop time: mean over births at 1024 steps per tau*.",
         "Pressure 'roughly in proportion to the stop time': [p(T_e)/p(30)] / [t(T_e)/t(30)] within 0.9-1.1 at the 3 T "
         "mask for every T_e.",
         "'The 5 T and 4 T masks shift by the same amounts within a point': for T_e = 25, 20, 15 the change from "
         "30 keV of f_g and of the electron share at each of those masks is within 0.01 of the 3 T mask's change."]


def q_share(field):
    def q(s, src, r, m):
        return s(src, r, m, field)/s(src, r, m, "E0")
    return q


QUANT = dict(sc.QUANT, heat_e=q_share("Q64e"), heat_D=q_share("Q64D"), heat_T=q_share("Q64T"))


def load_units():
    units, seconds = {"gate": {}, "prod": {}}, {"gate": 0., "prod": 0.}
    fields = 0
    for key in tq.keys():
        u = tq.load(key)
        if u is None:
            raise ValueError(f"missing unit {key}")
        fields = max(fields, tq.regression(key, u["values"]) or 0)
        kind = key.split("/")[0]
        units[kind][key] = u
        seconds[kind] += u["seconds"]
    return units, seconds, fields


def ledger(pool, src, m):
    """Energy ledger per rate: pooled closure, its z and the largest group z (live paths only)."""
    out = {}
    for r in ta.RATES:
        a = pool.arr[(src, r, m)]
        n = a["n"]-a["n_prompt"]-a["n_unres"]
        L, L2 = a["L"], a["L2"]
        var = np.maximum(L2-L*L/np.maximum(n, 1), 1e-300)
        z = L/np.sqrt(var)
        out[str(r)] = dict(closure_of_birth=float(L.sum()/a["E0"].sum()),
                           closure_se=float(math.sqrt(var.sum())/a["E0"].sum()),
                           z_pooled=float(L.sum()/math.sqrt(var.sum())), max_group_z=float(np.max(np.abs(z))),
                           bias_of_birth=float(a["bias"].sum()/a["E0"].sum()),
                           legacy_minus_fp64_e_points=float(100*(a["Q32e"].sum()-a["Q64e"].sum())/a["E0"].sum()))
    out["passed"] = bool(all(abs(v["z_pooled"]) <= 4 and v["max_group_z"] <= 4.5 for v in out.values()
                             if isinstance(v, dict)))
    return out


def analyse(pool, units):
    import t275_closure as tc
    ref = tc.reference()
    a_rate = ref["fusion"]/(17.6*tc.MEV*tc.N)
    tau = ta.tau_star()
    D = ref["fusion"]*ref["V"]/(17600.*1e6)
    res = {}
    for te in tq.TE_KEV:
        src = tq.src_name(te)
        res[src] = {}
        for m in tq.NAMES:
            lad = {n: sc.ladder(pool, q, m, src=src) for n, q in QUANT.items()}
            r = dict(T_e_keV=te, T_i_keV=TI, B0_T=tq.FIELD[m], ladder=lad,
                     selected={n: dict(value=l["value"], allowance=l["allowance"], pick=l["pick"])
                               for n, l in lad.items()})

            def split(s, m=m, src=src):
                e0 = s(src, 1024, m, "E0")
                q = [s(src, 1024, m, f) for f in ("Q64e", "Q64D", "Q64T")]
                return [x/e0 for x in q]+[x/sum(q) for x in q]+[(s(src, 1024, m, "Q32e")-q[0])/e0]
            v, se = pool.jk(split)
            lab = [f"{k}_{j}" for k in ("of_birth", "share_of_heat") for j in ("e", "D", "T")]+["legacy_minus_fp64_e"]
            r["heat_split_1024"] = {k: dict(value=float(a), se=float(b)) for k, a, b in zip(lab, v, se)}
            t = sc.single(pool, lambda s, m=m, src=src: tau*s(src, 1024, m, "t")/s(src, 1024, m, "n"))
            ie = sc.single(pool, lambda s, m=m, src=src: tau*s(src, 1024, m, "IE64")/s(src, 1024, m, "n"))
            ratio = 2/3*a_rate/(te+TI)
            r["residence"] = dict(mean_stop_time_s=t, mean_integral_E_dt_keV_s=ie, a_per_s=a_rate,
                                  n_fast_over_n=a_rate*t["value"],
                                  p_fast_over_p_thermal=ratio*ie["value"], p_fast_over_p_thermal_se=ratio*ie["se"],
                                  thermal_pressure="n (T_e + T_i)", mean_E_while_resident_keV=ie["value"]/t["value"])
            hist = np.zeros(ta.HIST_BINS)
            for u in units.values():
                vv = u["values"]
                if vv["rate"] == 1024 and vv["source"] == src:
                    hist += np.asarray(vv["masks"][m]["hist"])
            c = np.cumsum(hist)/hist.sum()
            r["stop_time_quantiles_s"] = {str(q): float(tau*ta.HIST_WIDTH*(np.searchsorted(c, q)+1))
                                          for q in (.25, .5, .75, .95)}
            for name, num, den in (("late_exit_fraction", "n_late", "n"), ("late_exit_mean_keV", "Ex_late", "n_late"),
                                   ("prompt_energy_fraction", "Ex_prompt", "E0"),
                                   ("late_energy_fraction", "Ex_late", "E0")):
                r[name] = sc.single(pool, lambda s, m=m, a=num, b=den, src=src: s(src, 1024, m, a)/s(src, 1024, m, b))
            B = tq.FIELD[m]
            r["edge_at_matching_field"] = dict(
                field_T=B,
                f_g_weighted=sc.single(pool, lambda s, m=m, B=B, src=src: s(src, 1024, m, f"W{B:g}")
                                       / s(src, 1024, m, "E0")),
                points_lost=sc.single(pool, lambda s, m=m, B=B, src=src: 100*(s(src, 1024, m, "E0")
                                                                               - s(src, 1024, m, "Ex")
                                                                               - s(src, 1024, m, f"W{B:g}"))
                                      / s(src, 1024, m, "E0")),
                excluded_birth_energy_MW=sc.single(pool, lambda s, m=m, B=B, src=src: D*s(src, 1024, m, f"WxE{B:g}")
                                                   / s(src, 1024, m, "n")))
            r["ledger"] = ledger(pool, src, m)
            if te != tq.TE_KEV[0]:
                r0 = tq.src_name(tq.TE_KEV[0])
                r["minus_te30_1024"] = {
                    n: sc.single(pool, lambda s, m=m, src=src, q=q: q(s, src, 1024, m)-q(s, r0, 1024, m))
                    for n, q in QUANT.items()}
            res[src][m] = r
    return res


def prompt_rows(pool):
    s = pool.getter()
    src = tq.src_name(tq.TE_KEV[0])
    y = ta.E_MONO/TI
    rows = {}
    for mk in tq.MASKS:
        N = s(src, 1024, mk["name"], "n")
        p = float(ta.prompt_probability(y, mk["chi"], mk["rt"], mk["rp"]))
        got = s(src, 1024, mk["name"], "n_prompt")/N
        tol = 4*math.sqrt(p*(1-p)/N)+1/N
        rows[mk["name"]] = dict(sampled=got, analytic=p, throat_cone=1-math.sqrt(1-1/mk["rt"]), tolerance=tol,
                                sigmas=(got-p)/math.sqrt(p*(1-p)/N), passed=bool(abs(got-p) <= tol))
    return rows


def forecast(res):
    out = {}
    sel = {te: res[tq.src_name(te)] for te in tq.TE_KEV}
    for te, (c, w) in FORECAST["f_g"].items():
        v = sel[te][MAIN3T]["selected"]["f_g"]["value"]
        out[f"f_g_3T_{te:g}"] = dict(forecast=[c-w, c+w], value=v, hit=bool(c-w <= v <= c+w))
    for te, (c, w) in FORECAST["heat_e"].items():
        v = sel[te][MAIN3T]["selected"]["heat_e"]["value"]
        out[f"heat_e_3T_{te:g}"] = dict(forecast=[c-w, c+w], value=v, hit=bool(c-w <= v <= c+w))
    for te, (lo, hi) in FORECAST["stop_s"].items():
        v = sel[te][MAIN3T]["residence"]["mean_stop_time_s"]["value"]
        out[f"stop_s_3T_{te:g}"] = dict(forecast=[lo, hi], value=v, hit=bool(lo <= v <= hi))
    lo, hi = FORECAST["pressure_over_stop"]
    base = sel[30.][MAIN3T]["residence"]
    vals = {}
    for te in tq.TE_KEV[1:]:
        r = sel[te][MAIN3T]["residence"]
        vals[f"{te:g}"] = (r["p_fast_over_p_thermal"]/base["p_fast_over_p_thermal"]) / \
            (r["mean_stop_time_s"]["value"]/base["mean_stop_time_s"]["value"])
    out["pressure_in_proportion_to_stop_3T"] = dict(forecast=[lo, hi], value=vals,
                                                    hit=all(lo <= v <= hi for v in vals.values()))
    tol = FORECAST["same_shift_points"]
    shifts, ok = {}, True
    for te in tq.TE_KEV[1:]:
        for n in ("f_g", "heat_e"):
            d3 = sel[te][MAIN3T]["selected"][n]["value"]-sel[30.][MAIN3T]["selected"][n]["value"]
            for m in tq.NAMES[:2]:
                d = sel[te][m]["selected"][n]["value"]-sel[30.][m]["selected"][n]["value"]
                shifts[f"{n}/{m}/{te:g}"] = dict(shift=d, shift_3T=d3, difference=d-d3)
                ok &= abs(d-d3) <= tol
    out["other_masks_same_shift"] = dict(tolerance=tol, values=shifts, hit=bool(ok))
    return out


def table(res):
    rows = []
    for te in tq.TE_KEV:
        for m in tq.NAMES:
            r = res[tq.src_name(te)][m]
            s = r["selected"]
            h = r["heat_split_1024"]
            rows.append(dict(
                B0_T=tq.FIELD[m], mask=m, R_T=next(mk["rt"] for mk in tq.MASKS if mk["name"] == m),
                R_p=next(mk["rp"] for mk in tq.MASKS if mk["name"] == m), chi=12., T_e_keV=te, T_i_keV=TI,
                f_g=s["f_g"]["value"], f_g_allowance=s["f_g"]["allowance"], f_heat=s["f_heat"]["value"],
                P_H=s["P_H"]["value"], P_H_allowance=s["P_H"]["allowance"],
                heat_of_birth={j: s[f"heat_{j}"]["value"] for j in ("e", "D", "T")},
                heat_of_birth_allowance={j: s[f"heat_{j}"]["allowance"] for j in ("e", "D", "T")},
                heat_share_of_heat_1024={j: h[f"share_of_heat_{j}"]["value"] for j in ("e", "D", "T")},
                late_exit_fraction=r["late_exit_fraction"]["value"], late_exit_mean_keV=r["late_exit_mean_keV"]["value"],
                mean_stop_time_s=r["residence"]["mean_stop_time_s"]["value"],
                p_fast_over_p_thermal=r["residence"]["p_fast_over_p_thermal"],
                n_fast_over_n=r["residence"]["n_fast_over_n"],
                edge_points_lost_matching_field=r["edge_at_matching_field"]["points_lost"]["value"],
                edge_f_g_weighted_matching_field=r["edge_at_matching_field"]["f_g_weighted"]["value"]))
    return rows


def score():
    gates = json.loads(tq.GATES.read_bytes())
    if not gates["passed"] or gates["compute"] != tq.compute_identity():
        raise ValueError("gates not passed for this code")
    tq.sealed()
    units, seconds, reg_fields = load_units()
    pool = sc.Pool(units["prod"])
    gpool = sc.Pool(units["gate"])
    uc = sc.unit_checks(units["prod"])
    ucg = sc.unit_checks(units["gate"])
    res = analyse(pool, units["prod"])
    pr = prompt_rows(pool)
    t291 = json.loads(tq.T291.read_bytes())["production"]
    reg_prod = {}
    for m in tq.NAMES:
        mine = res[tq.src_name(30.)][m]
        old = t291[m]["selected"]
        reg_prod[m] = {n: dict(t297=mine["selected"][n]["value"], t291=old[n]["value"],
                               difference=mine["selected"][n]["value"]-old[n]["value"],
                               se_independent=math.sqrt(2)*mine["ladder"][n]["se"]["f3"],
                               within_2_se=bool(abs(mine["selected"][n]["value"]-old[n]["value"])
                                                <= 2*math.sqrt(2)*mine["ladder"][n]["se"]["f3"]))
                       for n in ("f_g", "f_heat", "P_H")}
        reg_prod[m]["heat_e_rate_fp64_vs_t291_endpoint_1024"] = dict(
            t297=mine["heat_split_1024"]["of_birth_e"]["value"], t291=t291[m]["heat_split_1024"]["of_birth_e"]["value"])
    gate_e = {m: dict(rate_fp64=sc.single(gpool, lambda s, m=m: s("gate", 1024, m, "Q64e")/s("gate", 1024, m, "E0")),
                      endpoint=sc.single(gpool, lambda s, m=m: s("gate", 1024, m, "Qe")/s("gate", 1024, m, "E0")),
                      rate_minus_endpoint_points=sc.single(gpool, lambda s, m=m: 100*(s("gate", 1024, m, "Q64e")
                                                                                     - s("gate", 1024, m, "Qe"))
                                                           / s("gate", 1024, m, "E0")))
              for m in tq.NAMES}
    ledgers = {f"{src}/{m}": r["ledger"]["passed"] for src, rr in res.items() for m, r in rr.items()}
    checks = dict(gates_passed=bool(gates["passed"]), regression_bit_for_bit=True,
                  regression_fields_per_unit=reg_fields, unit_checks_prod=bool(uc["passed"]),
                  unit_checks_gate=bool(ucg["passed"]), prompt_passed=all(r["passed"] for r in pr.values()),
                  ledger_passed=all(ledgers.values()),
                  production_te30_vs_t291_within_2se=all(v["within_2_se"] for r in reg_prod.values()
                                                         for k, v in r.items() if "within_2_se" in v),
                  unresolved_picks=[f"{src}/{m}/{n}" for src, rr in res.items() for m, r in rr.items()
                                    for n, l in r["ladder"].items() if l["pick"] == "unresolved"])
    release = bool(checks["gates_passed"] and checks["unit_checks_prod"] and checks["unit_checks_gate"]
                   and checks["prompt_passed"] and checks["ledger_passed"])
    doc = dict(test="T-297",
               model=dict(T_i_keV=TI, T_e_keV=list(tq.TE_KEV), masks=tq.MASKS, fields_T=tq.FIELD, chi=12.,
                          units="U = v / sqrt(2 T_i / m_alpha), y = E / T_i, time tau* at T_i (t276_alpha.tau_star)",
                          tau_star_s=ta.tau_star(), lnLambda=ta.LNL, handoff_keV=ta.Y_H*TI,
                          births="mono 3520 keV isotropic, shared by all T_e", rates_per_tau_star=list(ta.RATES),
                          births_per_sample=ta.BATCHES*ta.BATCH, groups=pool.G,
                          T_e_enters="collision table only: electron bath theta = T_e/T_i in x_e = q_e^2 u^2/theta "
                                     "and the drag factor a_e = (1 + q_e^2) c_e / theta"),
               streams=dict(gate="T-291 production streams 2,910,000 + batch (bit-for-bit regression at T_e = 30)",
                            production=f"{tq.STREAM0} + batch, batches 0-3, shared by all four T_e",
                            controls=f"{tq.STREAM0} + 1000 family + index (closed 1, slowing 2, kick 3)"),
               checks=checks, release=release, table=table(res), results=res, prompt=pr,
               regression=dict(bit_for_bit=dict(units=len(units["gate"]), fields_per_unit=reg_fields, passed=True),
                               production_te30_vs_t291=reg_prod, gate_rate_vs_endpoint_at_te30=gate_e),
               unit_checks=dict(prod=uc, gate=ucg), gates=dict(passed=gates["passed"], checks=gates["checks"],
                                                              results=gates["results"], seconds=gates["seconds"]),
               forecast=forecast(res), forecast_rules=RULES, wall_seconds=seconds,
               gpu_seconds_units=sum(seconds.values()), gpu_seconds_gates=sum(gates["seconds"].values()),
               sources={p.relative_to(ROOT).as_posix(): digest(p.read_bytes())
                        for p in tq.CODE+[ROOT/"scripts/t297_score.py", tq.T291, ta.GATES]})
    if not release:
        raise ValueError(f"T-297 not written: failed checks {checks}")
    data = encode(json.loads(json.dumps(doc, default=lambda o: o.item() if hasattr(o, "item") else o)))
    for path in (tq.OUT, tq.BACKUP/tq.OUT.name):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        if digest(path.read_bytes()) != digest(data):
            raise ValueError(f"readback {path}")
    print(digest(data), json.dumps({k: v for k, v in checks.items()}), flush=True)
    for row in doc["table"]:
        print(row["mask"], row["T_e_keV"], "f_g", round(row["f_g"], 4), "P_H", round(row["P_H"], 4),
              "e/D/T", *(round(row["heat_of_birth"][j], 4) for j in "eDT"), "stop", round(row["mean_stop_time_s"], 3),
              "p", round(row["p_fast_over_p_thermal"], 4), flush=True)
    return 0
