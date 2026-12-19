"""T-304 scorer: assembles findings/t304_sloshing.json from the units under logs/t304/units (read only).
Paired comparisons use the per-path arrays saved with every case (same births: groups 0-3 for the refinement
ladder, groups 100-103 for the controls against C_base)."""
from __future__ import annotations

import json
import math
import sys

import numpy as np

from c17_batches import digest, encode
import t304_sloshing as S

TEMPS = ("24", "30")
SC = ("inf", "30", "1")


def unit(name):
    return S.load(f"{name}.json")


def group_mean_se(x, gid):
    x, gid = np.asarray(x, float), np.asarray(gid)
    gm = np.array([x[gid == g].mean() for g in np.unique(gid)])
    return float(gm.mean()), float(gm.std(ddof=1)/math.sqrt(len(gm))) if len(gm) > 1 else float("nan")


def paired(a, b, key, groups=None):
    """Ratio of means b/a of a per-path array on common births, with a paired group SE (delta method)."""
    pa, pb = a["paths"], b["paths"]
    ga, gb = np.asarray(pa["gid"]), np.asarray(pb["gid"])
    groups = sorted(set(gb.tolist()) & set(ga.tolist())) if groups is None else groups
    xa = np.concatenate([np.asarray(pa[key])[ga == g] for g in groups])
    xb = np.concatenate([np.asarray(pb[key])[gb == g] for g in groups])
    gg = np.concatenate([np.full((gb == g).sum(), g) for g in groups])
    if len(xa) != len(xb):
        raise ValueError("births do not pair")
    ma, mb = xa.mean(), xb.mean()
    if ma == 0:
        return dict(ratio=None)
    r = mb/ma
    lin = (xb-r*xa)/ma
    _, se = group_mean_se(lin, gg)
    return dict(ratio=float(r), se=se, a=float(ma), b=float(mb), groups=list(map(int, groups)))


def row_of(u, s):
    sc = u["scenarios"][s]
    p, b = sc["p05"], sc["b05"]
    return dict(tau_p=p["tau"], tau_p_se=p["tau_se"], P_MW=p["P_MW"], tau_b=b["tau"], tau_b_se=b["tau_se"],
                tau_p_10=sc["p10"]["tau"], tau_p_025=sc["p025"]["tau"],
                slice_shift_025=sc["p025"]["tau"]/p["tau"]-1 if p["tau"] else None,
                I_req_b_A=sc["I_req_b_A"], I_req_p_A=sc["I_req_p_A"], P_req_b_MW=sc["P_req_b_MW"],
                P_req_p_MW=sc["P_req_p_MW"], Ib_over_Ip=sc["Ib_over_Ip"], intersect_10pct=sc["intersect_10pct"],
                ess_p=p["R"]["ess"], top10_p=p["R"]["top10"], largest_group_p=p["R"]["largest_group"],
                ess_b=b["R"]["ess"], top10_b=b["R"]["top10"], R_total_s=sc["R_total_s"]["mean"])


def thresholds(u):
    """Least s for 300 / 261 / 163.72 MW by reweighting the p05 age histogram (geometric bin centres; checked
    against the exact s = 30 and 1 accumulations) and the share of tau_p(inf) from ages above 1 and 3.16 s."""
    lo = np.array(u["age_p05"]["edges_lo_s"])
    R = np.array(u["age_p05"]["R"])
    hi = np.append(lo[1:], 100.)
    tc = np.where(lo > 0, np.sqrt(lo*hi), hi/2)
    f0 = u["scenarios"]["inf"]["p05"]["f0"]
    tau = lambda s: float(np.sum(R*np.exp(-100*tc/s)))/f0

    def s_for(mw):
        need = 35.9/mw
        if tau(1e30) < need:
            return None
        a, b = 0., 12.
        for _ in range(80):
            m = .5*(a+b)
            a, b = (a, m) if tau(10**m) >= need else (m, b)
        return 10**b
    t_inf = tau(1e30)
    return dict(least_s={f"{mw:g}MW": s_for(mw) for mw in (300., 261., S.P_TARGET)},
                check={s: dict(centres=tau(float(s)), exact=u["scenarios"][s]["p05"]["tau"]) for s in ("30", "1")},
                share_above_1s=float(R[hi > 1.0001].sum())/f0/t_inf,
                share_above_3p16s=float(R[lo >= 10**(-4+53/12)].sum())/f0/t_inf)


def main():
    units = sorted(p.name[:-5] for p in S.UNITS.glob("*.json"))
    doc = dict(test="T-304", label="PRELIMINARY", units=units)
    host = unit("host_gates")
    doc["gates"] = {"G0_G1_host": dict(ok=host["ok"], all_ok=host["all_ok"])}
    gpu_s = 0.
    for g in ("g1", "g2", "g3", "g4", "g5", "g5b"):
        u = unit(g)
        if u:
            doc["gates"][g] = dict(ok=u["ok"], all_ok=u["all_ok"], report=u["report"], wall_s=u["wall_s"])
            gpu_s += u["wall_s"]
    main_rows, cases = {}, {}
    for name in units:
        u = unit(name)
        if name.startswith(("B_", "C_", "A_")) and not u.get("skipped"):
            gpu_s += u["wall_s"]
            cases[name] = u
    doc["gpu_minutes"] = gpu_s/60
    # primary table
    for te in TEMPS:
        u = cases.get(f"B_{te}_100")
        if not u:
            continue
        main_rows[te] = {s: row_of(u, s) for s in SC}
        main_rows[te]["least_s_164MW"] = u["least_s"]
        main_rows[te]["thresholds"] = thresholds(u)
        main_rows[te]["reweight_check"] = u["reweight_check"]
        main_rows[te]["fates"] = u["fates"]
        main_rows[te]["heat_pct"] = u["heat_pct"]
        # survival at the 10 s horizon is the live fraction (live histories stop exactly at the horizon)
        main_rows[te]["survival_inf"] = dict(u["survival_inf"], **({"10": u["S_live"]["inf"]} if "10" in u["survival_inf"] else {}))
        main_rows[te]["physical_mean_restricted_s"] = u["physical_mean_restricted_s"]
        main_rows[te]["S_live"] = u["S_live"]
        main_rows[te]["censor_tau_p_add_max_s"] = u["censor_tau_p_add_max_s"]
        main_rows[te]["tau_restricted"] = u["tau_restricted"]
        main_rows[te]["cut"] = u["cut"]
        main_rows[te]["diag"] = u["diag"]
        main_rows[te]["final_state"] = u["final_state"]
        main_rows[te]["ledger"] = u["ledger"]
        main_rows[te]["finite_step"] = u["finite_step"]
        main_rows[te]["pump_K_keV"] = u["pump_K_keV"]
        main_rows[te]["stations"] = u["stations"]
        main_rows[te]["kick_rate_per_s"] = u["kick_rate_per_s"]
        main_rows[te]["kicks"] = u["kicks"]
        main_rows[te]["wall_s"] = u["wall_s"]
    doc["primary"] = main_rows
    # G6 refinement ladder on groups 0-3, paired
    g6 = {}
    for te in TEMPS:
        base = cases.get(f"B_{te}_100")
        if not base:
            continue
        row = {}
        for tag in ("50", "25", "50_faces2"):
            u = cases.get(f"B_{te}_{tag}")
            if not u:
                continue
            row[tag] = {f"{w}_{s}": paired(base, u, f"R_{w}_{s}", [0, 1, 2, 3]) for w in ("p05", "b05") for s in SC}
            row[tag]["cut"] = u["cut"]
        # sqrt(dt) extrapolation of the peak residence from 50 and 25 us (paired ratios to 100 us)
        if "50" in row and "25" in row:
            ex = {}
            for s in SC:
                r50, r25 = row["50"][f"p05_{s}"]["ratio"], row["25"][f"p05_{s}"]["ratio"]
                if r50 and r25:
                    ex[s] = (math.sqrt(2)*r25-r50)/(math.sqrt(2)-1)
            row["sqrt_dt_extrapolated_ratio"] = ex
        g6[te] = row
    doc["G6"] = g6
    # controls, paired against C_base on groups 100-103
    cb = cases.get("C_base")
    ctl = {}
    if cb:
        for name, u in cases.items():
            if not name.startswith("C_") or name == "C_base":
                continue
            ctl[name] = dict(case=u["case"], **{f"{w}_{s}": paired(cb, u, f"R_{w}_{s}") for w in ("p05", "b05")
                                                 for s in SC},
                             rows={s: row_of(u, s) for s in SC}, fates=u["fates"], heat_pct=u["heat_pct"],
                             least_s=u["least_s"], cut=u["cut"], thresholds=thresholds(u))
        ctl["C_base"] = dict(rows={s: row_of(cb, s) for s in SC}, fates=cb["fates"], least_s=cb["least_s"],
                             cut=cb["cut"])
    doc["controls"] = ctl
    pil = cases.get("A_pilot")
    if pil:
        doc["pilot"] = dict(kick_rate_per_s=pil["kick_rate_per_s"], wall_s=pil["wall_s"],
                            tau_restricted=pil["tau_restricted"], fates=pil["fates"]["inf"])
    # forecast scoring (s = inf and 30, peak slice, 0.05 m)
    fc = []
    if "24" in main_rows:
        r = main_rows["24"]["inf"]
        fc.append(dict(who="chair", what="tau_p s=inf 24 keV", forecast=.14, range=[.09, .20], value=r["tau_p"],
                       hit=.09 <= r["tau_p"] <= .20))
        fc.append(dict(who="chair", what="P s=inf 24 keV MW", forecast=255, range=[180, 400], value=r["P_MW"],
                       hit=180 <= r["P_MW"] <= 400))
        for s, f in (("inf", .17), ("30", .083)):
            v = main_rows["24"][s]["tau_p"]
            fc.append(dict(who="desk", what=f"tau_p s={s} 24 keV", forecast=f, range=[f*.55, f*1.8], value=v,
                           hit=f*.55 <= v <= f*1.8))
    if "30" in main_rows:
        for s, f in (("inf", .18), ("30", .085)):
            v = main_rows["30"][s]["tau_p"]
            fc.append(dict(who="desk", what=f"tau_p s={s} 30 keV", forecast=f, range=[f*.55, f*1.8], value=v,
                           hit=f*.55 <= v <= f*1.8))
    if "C_outer0" in ctl and ctl["C_outer0"]["p05_inf"].get("ratio"):
        v = ctl["C_outer0"]["p05_inf"]["ratio"]
        fc.append(dict(who="chair", what="outer 0 kV tau_p ratio", forecast="2.5 to 5", range=[2.5, 5], value=v,
                       hit=2.5 <= v <= 5))
    doc["forecasts"] = fc
    doc["identity"] = S.code_identity()
    data = encode(S.clean(doc))
    S.OUT.write_bytes(data)
    (S.BACKUP/"t304_sloshing.json").write_bytes(data)
    print(S.OUT, digest(data)[:16])
    print(json.dumps(S.clean(dict(primary={t: {s: main_rows[t][s] for s in SC} for t in main_rows},
                                  least_s={t: main_rows[t]["least_s_164MW"] for t in main_rows},
                                  forecasts=fc, gpu_minutes=doc["gpu_minutes"])), indent=1)[:12000])
    return 0


if __name__ == "__main__":
    sys.exit(main())
