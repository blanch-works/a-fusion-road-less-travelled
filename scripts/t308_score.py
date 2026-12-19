"""Score T-308 from logs/t308/units: findings/t308_selective.json (and the D mirror)."""
from __future__ import annotations

import json
import math

import numpy as np

from c17_batches import encode, digest
import t308_selective as T
import t304_host as H

KEYS = ("inf", "u30")+tuple(n for n, _, _ in T.SCEN[2:])
DT_KEYS = ("inf", "u30", "e0_l30", "e0_l100", "e0_l300", "e0_l1000", "ep5_l100", "em5_l100")
FORECAST = dict(base=dict(lam=(30., 300.), tau_p=(.10, .13, .16), P=(225., 275., 360.)),
                outer0=dict(tau_p=(.25, .33, .42), P=(85., 110., 145.)), pumped_share=(.15, .40))


def table_row(sc):
    w = sc.get("worst_residual") or {}
    return dict(eps_c=sc["eps_c"], lam_low=sc["lam_low"], tau_p=sc["tau_p"], tau_b=sc["tau_b"], P_MW=sc["P_MW"],
                P_se_MW=sc["P_se_MW"], I_b_A=sc["I_req_b_A"], I_p_A=sc["I_req_p_A"], Ib_over_Ip=sc["Ib_over_Ip"],
                Ib_over_Ip_se=sc["Ib_over_Ip_se"], within_10pct=sc["within_10pct"],
                overlap_10pct=sc["intervals_overlap_10pct"], worst_residual_n0=w.get("resid_n0"),
                worst_bin=w.get("bin"), dip_residual_n0=sc["dip_residual_at_Ip_n0"],
                pumped_I_A=sc["pumped"]["I_A"], pumped_P_MW=sc["pumped"]["P_kin_MW"],
                pumped_share=sc["pumped"]["P_kin_MW"]/sc["P_MW"] if sc["P_MW"] else None,
                pumped_K_keV=sc["pumped"]["K_keV"], pumped_per_ion=sc["pumped"]["per_ion"],
                S_live=sc["censor"]["S_live"], S_live_reaching=sc["censor"]["S_live_reaching"],
                heat_pct={k: v["pct"] for k, v in sc["heat"].items()},
                heat_MW={k: v["MW"] for k, v in sc["heat"].items()},
                fates={k: v["P"] for k, v in sc["fates"].items() if isinstance(v, dict)},
                ledger_worst_keV=sc["ledger"]["worst_abs_keV"])


def smallest_lambda(rows):
    """On the eps_c = 0 grid: the smallest grid lambda with |I_b/I_p - 1| <= 10%, and the interpolated (log lambda,
    linear ratio) lambda where the ratio first enters the band and where it crosses 1."""
    lam = [0.]+list(T.LAM_E0)
    rat = [rows["inf"]["Ib_over_Ip"]]+[rows[f"e0_l{x:g}"]["Ib_over_Ip"] for x in T.LAM_E0]
    grid = next((l for l, r in zip(lam, rat) if abs(r-1) <= T.TOL), None)

    def cross(level):
        for i in range(1, len(lam)-1):
            a, b = rat[i], rat[i+1]
            if (a-level)*(b-level) <= 0 and a != b:
                f = (level-a)/(b-a)
                return float(10**(math.log10(lam[i])+f*(math.log10(lam[i+1])-math.log10(lam[i]))))
        if (rat[0]-level)*(rat[1]-level) <= 0:
            return float(lam[1])
        return None
    enter = None
    for lv in (1-T.TOL, 1+T.TOL):
        x = cross(lv)
        if x is not None and (enter is None or x < enter):
            enter = x
    return dict(grid=grid, interpolated_entry=enter, ratio_1=cross(1.), lam=lam, ratio=rat)


def common(a, b):
    return sorted(set(np.unique(a["gid"]).tolist()) & set(np.unique(b["gid"]).tolist()))


def paired(a, b, ka, kb, gids):
    """Ratio sum(b)/sum(a) over the paths of the common groups, paired path by path (same births, same order);
    SE from the independent per-path residuals d = b - r a: SE = sqrt(sum d^2)/sum a."""
    ma, mb = np.isin(a["gid"], gids), np.isin(b["gid"], gids)
    if not np.array_equal(a["gid"][ma], b["gid"][mb]) or not np.array_equal(a["eps0"][ma], b["eps0"][mb]):
        raise ValueError("births differ: the comparison is not paired")
    xa, xb = a[ka][ma], b[kb][mb]
    r = float(xb.sum()/xa.sum())
    return r, float(math.sqrt(np.sum((xb-r*xa)**2))/xa.sum())


def main():
    U = {n: T.load(f"{n}.json") for n, *_ in T.plan()}
    reg = T.load("regression.json")
    out = dict(test="T-308", question="Can a pump that removes only the sloshing ions that no longer reach the peak "
               "hold both the dip and the peak charge with one beam current, and at what beam power?",
               status="PRELIMINARY", units_dir=str(T.UNITS))
    out["regression"] = dict(passed=reg["passed"], bitwise=reg["bitwise"], wall_s=reg["wall_s"],
                             tau_p=reg["tau_p"]) if reg else None
    prof = {}
    for p, key in (("base", "base_100"), ("outer0", "outer0_100")):
        u = U.get(key)
        if not u or u.get("skipped"):
            prof[p] = None
            continue
        rows = {k: table_row(u["scenarios"][k]) for k in KEYS}
        prof[p] = dict(N=u["N"], wall_s=u["wall_s"], cut=u["cut"], kick_rate=u["kick_rate_per_s"],
                       diag=u["diag"], finite_step=u["finite_step"], rows=rows,
                       smallest_lambda=smallest_lambda(rows), bins=u["bins"])
        ok = [k for k, r in rows.items() if k not in ("inf", "u30") and r["within_10pct"]]
        best = min(ok, key=lambda k: rows[k]["P_MW"]) if ok else \
            min((k for k in rows if k not in ("inf", "u30")), key=lambda k: abs(rows[k]["Ib_over_Ip"]-1))
        prof[p]["best_selective"] = dict(key=best, within=bool(ok), P_MW=rows[best]["P_MW"],
                                         pumped_P_MW=rows[best]["pumped_P_MW"], ratio=rows[best]["Ib_over_Ip"])
        prof[p]["compatible_rows"] = {k: dict(P_MW=rows[k]["P_MW"], ratio=rows[k]["Ib_over_Ip"],
                                              under_room=rows[k]["P_MW"] <= T.P_TARGET) for k in ok}
    out["profiles"] = prof
    # no-self-bath control on every row (groups 0-3, paired births with the main run)
    ctl = {}
    for p, main_k, ns_k in (("base", "base_100", "base_noself"), ("outer0", "outer0_100", "outer0_noself")):
        a, b, u = T.load_paths(main_k), T.load_paths(ns_k), U.get(ns_k)
        if a is None or b is None or not u or u.get("skipped"):
            continue
        rows = {}
        for k in KEYS:
            r, se = paired(a, b, f"Rp_{k}", f"Rp_{k}", common(a, b))
            sc = u["scenarios"][k]
            rows[k] = dict(tau_p_ratio_noself=r, se=se, tau_p=sc["tau_p"], P_MW=sc["P_MW"],
                           Ib_over_Ip=sc["Ib_over_Ip"], within_10pct=sc["within_10pct"])
        best = prof[p]["best_selective"]["key"] if prof.get(p) else None
        ctl[p] = dict(rows=rows, best_row=best, at_best=rows.get(best), cut=u["cut"], wall_s=u["wall_s"])
    out["noself_control"] = ctl
    # step check on tau_b and tau_p (base, groups 0-3, same births)
    step = {}
    a = T.load_paths("base_100")
    for dk in ("base_50", "base_25"):
        b, u = T.load_paths(dk), U.get(dk)
        if a is None or b is None or not u or u.get("skipped"):
            continue
        rr = {}
        for k in DT_KEYS:
            rb, sb = paired(a, b, f"Rb_{k}", f"Rb_{k}", common(a, b))
            rp, sp = paired(a, b, f"Rp_{k}", f"Rp_{k}", common(a, b))
            rr[k] = dict(tau_b_ratio=rb, tau_b_se=sb, tau_p_ratio=rp, tau_p_se=sp,
                         tau_b=u["scenarios"][k]["tau_b"], tau_p=u["scenarios"][k]["tau_p"])
        step[dk] = dict(vs="base_100 on the same groups", rows=rr, cut=u["cut"], wall_s=u["wall_s"])
    out["step_check"] = step
    # threshold: a row with the stations within +-10% and the beam power at or under the room
    hits = []
    for p, d in prof.items():
        if d:
            hits += [dict(profile=p, key=k, **v) for k, v in d["compatible_rows"].items() if v["under_room"]]
    out["threshold"] = dict(room_MW=T.P_TARGET, rows_meeting=hits, verdict=("keeps the sloshing-ion plug for a "
                            "coupled closure" if hits else "parks the sloshing-ion plug on this profile family"),
                            note="beam power is the replacement of every injected ion (pumped ones included); "
                                 "the pumped-ion power is the part of it that leaves at the pump scraper")
    out["forecast"] = FORECAST
    gpu = (reg["wall_s"] if reg else 0.)+sum(u.get("wall_s", 0.) for u in U.values() if u)
    out["gpu_minutes"] = gpu/60
    out["identity"] = T.code_identity()
    doc = T.S.clean(out)
    data = encode(doc)
    for p in (T.OUT, T.BACKUP/T.OUT.name):
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(data)
    print("sha", digest(data)[:16])
    # compact console table
    for p, d in prof.items():
        if not d:
            continue
        print(f"== {p}  N={d['N']} cut={d['cut']} best={d['best_selective']}")
        for k, r in d["rows"].items():
            print(f"{k:10s} tau_p {r['tau_p']:.4f} P {r['P_MW']:7.1f} ratio {r['Ib_over_Ip']:.3f}"
                  f"+-{(r['Ib_over_Ip_se'] or 0):.3f} resid {r['worst_residual_n0'] if r['worst_residual_n0'] is None else round(r['worst_residual_n0'], 4)}"
                  f" pumpP {r['pumped_P_MW']:6.1f} ({(r['pumped_share'] or 0)*100:.0f}%) Ipump {r['pumped_I_A']:6.1f}"
                  f" live {r['S_live']:.3f}")
        print("smallest lambda", d["smallest_lambda"])
    print(json.dumps(dict(noself={p: v["at_best"] for p, v in ctl.items()}, step=step, threshold=out["threshold"]),
                     indent=1, default=str)[:6000])
    return 0
