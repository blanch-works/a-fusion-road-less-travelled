"""T-298 scorer: logs/t298/{gates,pilot,bridge,production,gate6}.json -> findings/t298_pump_profile.json (+ D mirror).
Host only (CPU slot). Forecasts are scored here exactly as written in the T-298 lab row."""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

from c17_batches import ROOT, MIRROR, digest, encode
import t298_geometry as G

CACHE = ROOT/"logs/t298"
OUT = ROOT/"findings/t298_pump_profile.json"
MW_PER_RATE = 5000.            # 5 MW per 0.001 s^-1 (T-283 ruler)

FABLE = dict(M=(.092, .070, .115), S=(.063, .048, .080), Lg=(.168, .125, .21))
ASTRA = dict(S=(.071, .045, .11), M=(.104, .066, .16), Lg=(.190, .12, .29))
ASTRA_LADDER = dict(thermal=.85, i=.70, ii=1.50, iv=1.42, iii=1.07)


def load(name):
    p = CACHE/name
    return json.loads(p.read_bytes()) if p.exists() else None


def case_record(name, entry):
    r = entry["result"]
    sm = entry.get("summary")
    if sm:
        # closed cases: p is the mean over post-burn-in iterations (closure estimator); the SE combines the
        # frozen-density group jackknife (mean over the averaged iterations) with the closure scatter (SD of
        # the iterates, not divided by their number, since successive iterates share the sampling noise).
        p_est = sm["p_mean"]
        se_est = math.sqrt(sm["se_frozen_mean"]**2+(sm["p_sd"] or 0.)**2)
    else:
        p_est, se_est = r["p"], r["se"]
    rec = dict(p=p_est, se=se_est, rel_se=se_est/p_est, p_last_iteration=r["p"], se_last_iteration=r["se"],
               closure=sm, p_5tau=r["p5"], groups=r["groups"],
               jackknife="delete-one-group at frozen converged density" if entry.get("converged") is not None
               else "delete-one-group at the fixed uniform density",
               converged=entry.get("converged"), iterations=len(entry.get("history", [])) or None,
               start_from=entry.get("start_from"),
               per_species={}, f_tr=r["f_tr"], f_open=r["f_open"], occupancy_identity=r["occupancy_identity"],
               fpass_bins=entry.get("fpass_bins"), Vp=entry.get("Vp"), field_ftr=entry.get("field_ftr"),
               active_ticks=r["active_ticks"], thread_ticks=r["thread_ticks"], gpu_seconds=r["seconds"],
               fatal=r["fatal"], cons_max=r["cons_max"], energy_max=r["energy_max"], energy_mean=r["energy_mean"],
               holds=r["holds"], history=entry.get("history"), cfg=entry.get("cfg"))
    for s, v in r["per_species"].items():
        P = v["P_pump"]
        tot = v["P_pump"]+v["P_ret"]+v["P_esc"]+v["P_res"]
        rec["per_species"][s] = dict(
            P=P, fates=dict(returned=v["P_ret"], escaped=v["P_esc"], pumped=P, residual=v["P_res"], sum=tot),
            ever_closed=v["P_ever"], returned_after_closure=v["P_ret_ever"], escaped_after_closure=v["P_esc_ever"],
            W_in_pumped=v["W_in_pumped"], W_rem=v["W_rem"], K_rem=v["K_rem"], t_removal_s=v["t_rem_s"],
            ess=v["ess"], top10_share=v["top10_share"], band_pump=v["band_pump"],
            residual_mass=v["P_res"], residual_over_P=v["P_res"]/P if P else None)
    rec["p_4T"] = p_est*4/5
    rec["p_3T"] = p_est*3/5
    return rec


def group_rates(name, field_key, nchunk, key="P_pump"):
    """Per-group p_g = sum_j .5 nu_j P_jg from the unit files of one configuration at one field."""
    out = []
    for c in range(nchunk):
        u = json.loads((CACHE/"units"/f"{name}__{field_key}__u{c:02d}.json").read_bytes())
        for row in u["rows"]:
            out.append(sum(.5*G.nu_entry(s)*row[s][key] for s in G.SPECIES))
    return np.array(out)


def paired(a, b):
    """Ratio of means b/a over matched groups with a delete-one-group jackknife SE."""
    n = len(a)
    r = b.mean()/a.mean()
    jk = np.array([(b.sum()-b[i])/(a.sum()-a[i]) for i in range(n)])
    se = math.sqrt((n-1)/n*np.sum((jk-jk.mean())**2))
    return dict(ratio=float(r), se=float(se), upper95=float(abs(r-1)+1.96*se), groups=n)


def gate6_analysis(prod, g6):
    if not (prod and g6 and "M_iii" in prod):
        return None
    base_key = prod["M_iii"]["result"]["field_key"]
    n = None
    out = {}
    for name, e in g6.items():
        res = e["result"]
        n = res["groups"]//4
        alt = group_rates(name, res["field_key"], n)
        base = group_rates("M_iii", base_key, n)
        row = paired(base, alt)
        if name == "M_iii_h8":
            p5 = group_rates(name, res["field_key"], n, "P_pump5")
            row["eight_over_five_same_runs"] = paired(p5, alt)
            row["pass"] = row["eight_over_five_same_runs"]["upper95"] < .005
        else:
            row["pass"] = row["upper95"] < .02
        row["p_alt"] = res["p"]
        bsp = prod["M_iii"]["result"]["per_species"]
        row["removal_energy_shift_T"] = {s: v["W_rem"]-bsp[s]["W_rem"] for s, v in res["per_species"].items()}
        row["removal_energy_stable"] = all(abs(x) <= .03 for x in row["removal_energy_shift_T"].values())
        row["residual_over_P"] = {s: v["P_res"]/v["P_pump"] for s, v in res["per_species"].items()}
        row["residual_ok"] = all(x < .005 for x in row["residual_over_P"].values())
        if e.get("summary"):
            row["closure_mean_ratio"] = e["summary"]["p_mean"]/prod["M_iii"]["summary"]["p_mean"]
            row["closure"] = e["summary"]
        row["converged"] = e.get("converged")
        out[name] = row
    return out


def main():
    doc = dict(test="T-298", status="PRELIMINARY (kernel not yet reviewed by the Astra desk)")
    gates, pilot, bridge, prod, g6 = (load(n) for n in ("gates.json", "pilot.json", "bridge.json",
                                                        "production.json", "gate6.json"))
    doc["gates"] = gates
    doc["pilot"] = {k: v for k, v in (pilot or {}).items() if k != "rows"}
    doc["bridge"] = bridge
    cases = {n: case_record(n, e) for n, e in (prod or {}).items()}
    doc["cases"] = cases
    units = [json.loads(p.read_bytes()) for p in sorted((CACHE/"units").glob("*.json"))]
    unit_s = sum(u["seconds"] for u in units)
    unit_ticks = sum(u["active_ticks"] for u in units)
    gpu = (gates or {}).get("wall_seconds", 0)+(pilot or {}).get("seconds", 0)+unit_s
    doc["gpu_accounting"] = dict(units=len(units), unit_seconds=unit_s, active_ticks=unit_ticks,
                                 active_ticks_per_second=unit_ticks/unit_s if unit_s else None,
                                 gates_wall_seconds_last_run=(gates or {}).get("wall_seconds"),
                                 note="gate runs before the last (two failed starts, one superseded) not included")
    ladder = {}
    if all(k in cases for k in ("M_cold", "M_i", "M_ii", "M_iv", "M_iii")):
        p = {k: cases[k]["p"] for k in ("M_cold", "M_i", "M_ii", "M_iv", "M_iii")}
        ladder = dict(values=p, warm_over_cold=p["M_ii"]/p["M_cold"], ii_over_i=p["M_ii"]/p["M_i"],
                      iv_over_ii=p["M_iv"]/p["M_ii"], iii_over_iv=p["M_iii"]/p["M_iv"],
                      i_over_flat=p["M_i"]/G.P_T282)
    doc["ladder"] = ladder
    slope = None
    if all(k in cases for k in ("S_iii", "M_iii", "Lg_iii")):
        L = np.array([G.case_length(c) for c in ("S", "M", "Lg")])
        pp = np.array([cases[f"{c}_iii"]["p"] for c in ("S", "M", "Lg")])
        se = np.array([cases[f"{c}_iii"]["se"] for c in ("S", "M", "Lg")])
        A = np.column_stack([np.ones(3), L])
        W = np.diag(1/se**2)
        cov = np.linalg.inv(A.T@W@A)
        coef = cov@A.T@W@pp
        prop = pp/L
        slope = dict(L=L.tolist(), p=pp.tolist(), intercept=coef[0], slope=coef[1], slope_se=math.sqrt(cov[1, 1]),
                     mw_per_m=coef[1]*MW_PER_RATE, mw_per_m_se=math.sqrt(cov[1, 1])*MW_PER_RATE,
                     p_over_L=prop.tolist(), p_over_L_spread=float(prop.max()/prop.min()-1),
                     proportional_within_8pct=bool(prop.max()/prop.min()-1 <= .08),
                     mw_per_m_proportional_M=pp[1]/L[1]*MW_PER_RATE,
                     tp_span=[G.profile(c).z_p for c in ("S", "M", "Lg")])
    doc["length"] = slope
    score = {}
    for c in ("S", "M", "Lg"):
        k = f"{c}_iii"
        if k in cases:
            v = cases[k]["p"]
            score[c] = dict(p=v, fable=FABLE[c], fable_hit=FABLE[c][1] <= v <= FABLE[c][2],
                            astra=ASTRA[c], astra_hit=ASTRA[c][1] <= v <= ASTRA[c][2])
    if bridge:
        score["bridge_within_10pct"] = bridge["passed"]
    if ladder:
        score["warm_over_cold"] = dict(value=ladder["warm_over_cold"], fable=(.78, .92),
                                       hit=.78 <= ladder["warm_over_cold"] <= .92)
        score["speed_diffusion_and_drag"] = dict(value=ladder["iii_over_iv"]-1, fable=(-.03, .10),
                                                 hit=-.03 <= ladder["iii_over_iv"]-1 <= .10)
    if slope:
        score["proportional_to_L"] = dict(spread=slope["p_over_L_spread"], hit=slope["proportional_within_8pct"])
        score["per_metre"] = dict(slope=slope["slope"], fable=.0153)
    doc["forecast_scoring"] = score
    doc["gate6"] = dict(runs=g6, paired=gate6_analysis(prod, g6))
    doc["gpu_seconds_total"] = gpu
    doc["sources"] = {p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in
                      [ROOT/"scripts"/f for f in ("t298_pump_profile.py", "t298_kernel.py", "t298_geometry.py",
                                                    "t298_gates.py", "t298_score.py")]}
    data = encode(doc)
    for p in (OUT, MIRROR/"t298"/OUT.name):
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(data)
        if digest(p.read_bytes()) != digest(data):
            raise ValueError(f"readback {p}")
    print(digest(data), flush=True)
    print(json.dumps(dict(ladder=ladder, length=slope, score=score, gpu_seconds=gpu), default=float, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
