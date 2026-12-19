"""T-322 scorer: findings/t322_charge.json and .md from logs/t322/units (section 8 items 1-3 of
notes/t319_beam_selfbath_spec.md, the chair's three decision rules in the T-322 lab-record row)."""
from __future__ import annotations

import json
import math
import shutil

import numpy as np

import t322_charge as C
from t304_sloshing import clean

MD = C.ROOT/"findings/t322_charge.md"
Z1 = 1.645                                  # one-sided 95% on a jackknife SE (16 groups)


def walked(M, x, arr, groups=None):
    pa = C.pa_of(arr)
    if groups is not None:
        sel = np.isin(pa["gid"], groups)
        pa = {k: (v[..., sel] if k != "gid" else v[sel]) for k, v in pa.items()}
    return pa


def scalars(M, ev):
    return np.array([ev["Ib_over_Ip"], ev["Ip"], ev["Ib"], ev["rho"][9], ev["rho"][22], ev["rho"][25],
                     ev["bound_worst"], ev["Q"]]+list(ev["rho"][C.SCORE_SET]))


SC_NAMES = ["Ib_over_Ip", "Ip", "Ib", "rho9", "rho22", "rho25", "bound_worst", "Q"]


def validated(ci, M):
    v = C.load(f"v{ci}.json")
    if v is None:
        return None
    arr = C.load_arrays(f"v{ci}")
    x = np.asarray(v["x"], float)
    pa = walked(M, x, arr)
    full, se = C.jackknife(M, x, pa, lambda ev: scalars(M, ev))
    f0 = C.base_template_p05()
    Rp = pa["R"][C.RI("p05")]
    P308 = 35.9*f0/Rp.mean()
    gid = pa["gid"]
    # P308 jackknife directly on R_p
    gs = np.unique(gid)
    sums = np.array([Rp[gid == g].sum() for g in gs])
    cnt = np.array([(gid == g).sum() for g in gs])
    pj = 35.9*f0/((sums.sum()-sums)/(cnt.sum()-cnt))
    P308_se = float(math.sqrt((len(gs)-1)/len(gs)*np.sum((pj-pj.mean())**2)))
    d = dict(zip(SC_NAMES, full[:8]))
    s = dict(zip(SC_NAMES, se[:8]))
    rho = full[8:]
    rse = se[8:]
    ev = C.evaluate(M, C.phi_of(M, x), pa["R"].mean(1))
    dl = ev["delta"][C.SCORE_SET]
    Q_hi = float(np.max((np.abs(rho)+Z1*rse)/dl))
    ratio = d["Ib_over_Ip"]
    res = dict(walk=v["name"], from_walk=None, N=v["N"], Ib_over_Ip=ratio, Ib_over_Ip_se=s["Ib_over_Ip"],
               Ip=d["Ip"], Ip_se=s["Ip"], Ib=d["Ib"], P308=P308, P308_se=P308_se, P_in=.475*d["Ip"],
               P_in_se=.475*s["Ip"], rho9=d["rho9"], rho9_se=s["rho9"], rho22=d["rho22"], rho22_se=s["rho22"],
               rho25=d["rho25"], rho25_se=s["rho25"], Q=d["Q"], Q_adverse=Q_hi, worst=M.names[ev["worst"]],
               worst_rho=float(ev["rho"][ev["worst"]]), bound_worst=d["bound_worst"], bound_se=s["bound_worst"],
               bound_bin=ev["bound_worst_bin"], Ilim0=ev["Ilim0"], Ilim=ev["Ilim"], missing_n0m3=ev["missing_n0m3"],
               ledgers=v["ledgers"], precision=v["precision"], gpu_s=v["gpu_s"])
    res["pass"] = dict(station=bool(abs(ratio-1) <= .1 and abs(1/ratio-1) <= .1), Q=bool(d["Q"] <= 1),
                       bin22=bool(abs(d["rho22"]) <= .005), bound=bool(d["bound_worst"] <= 0))
    res["passes"] = bool(all(res["pass"].values()))
    # P upper / lower one-sided limits (statistical)
    res["P308_limits"] = [P308-Z1*P308_se, P308+Z1*P308_se]
    res["P_in_limits"] = [res["P_in"]-Z1*res["P_in_se"], res["P_in"]+Z1*res["P_in_se"]]
    return res, x, pa, ev


def toggles(M, x, R, ev0):
    out = {}
    for name, kw in (("ftr_x0", dict(ftr_scale=0.)), ("ftr_x2", dict(ftr_scale=2.)),
                     ("cold_transmitted_removed", dict(drop_transmitted=True))):
        e = C.evaluate(M, C.phi_of(M, x), R, **kw)
        out[name] = dict(d_rho9=float(e["rho"][9]-ev0["rho"][9]), d_rho22=float(e["rho"][22]-ev0["rho"][22]),
                         d_rho25=float(e["rho"][25]-ev0["rho"][25]), Q=e["Q"], d_Ip_A=e["Ip"]-ev0["Ip"],
                         d_P_in_MW=.475*(e["Ip"]-ev0["Ip"]), bound_worst=e["bound_worst"],
                         Ib_over_Ip=e["Ib_over_Ip"])
    return out


def best_residual(M, x, ev, R):
    """The worst charge region at I_p with its z, B, Phi and charge components."""
    m = int(ev["worst"])
    if m >= 96:
        m = 9
    reg = m
    g = M.g
    f = np.nonzero((g.z >= M.zlo[reg]-1e-12) & (g.z <= M.zhi[reg]+1e-12))[0]
    pop = ev["pop"]
    comp = {k: float((M.Wf[reg]@pop[k])/M.V[reg]) for k in ("ne", "nw", "nh", "fp")}
    comp["ftr_half"] = float((M.Vc[reg]@M.ftr_half)/M.V[reg])
    phi = C.phi_of(M, x)
    return dict(region=M.names[reg], z=[float(M.zlo[reg]), float(M.zhi[reg])], B_T=[float(M.Bmin[reg]),
                float(M.Bmax[reg])], Phi_kV=[float(phi[f].min()), float(phi[f].max())], beam=float(ev["beam"][reg]),
                q=float(ev["q"][reg]), rho=float(ev["rho"][reg]), components=comp, Ip=ev["Ip"],
                missing_carrier_n0=float(max(ev["rho"][reg], 0.)),
                ceiling_n0=float(M.ceil[reg]/M.V[reg]) if ev["free"][reg] else None)


def refine_rows(ci, M, vdoc, v_arr):
    """G10: paired 50 / 25 us and mesh x2 on the validation's first four groups; seed / N against the candidate's
    own chain walk; .025 m stations and split bins from the validation."""
    rows = {}
    x = np.asarray(vdoc["x"], float)
    g4 = C.groups_valid(ci)[:4]
    pa4 = walked(M, x, v_arr, g4)
    _, b = C.summary_of(M, x, pa4)
    for kind in ("dt50", "mesh2", "dt25"):
        d = C.load(f"r{ci}_{kind}.json")
        if d is None:
            continue
        Mr = C.mesh(2 if kind == "mesh2" else 1)
        _, s = C.summary_of(Mr, x, C.pa_of(C.load_arrays(f"r{ci}_{kind}")))
        rows[kind] = shift(b, s)
    st = C.load(f"chain{ci}.json")
    cand = min(st["walks"], key=lambda r: r["Q"])
    own = C.load(f"{cand['name']}.json")
    _, s_own = C.summary_of(M, x, C.pa_of(C.load_arrays(cand["name"])))
    _, s_v = C.summary_of(M, x, walked(M, x, v_arr))
    rows["seed_and_N"] = shift(s_own, s_v)
    # stations .05 -> .025 on the validation
    R = walked(M, x, v_arr)["R"].mean(1)
    ev = C.evaluate(M, C.phi_of(M, x), R)
    ip2, ib2 = C.RI("p025"), C.RI("b025")
    Ip2 = C.E_N0*ev["Qc"][ip2]/R[ip2]
    Ib2 = C.E_N0*ev["Qc"][ib2]/R[ib2]
    rows["stations_025"] = dict(dIp_rel=Ip2/ev["Ip"]-1, dIb_rel=Ib2/ev["Ib"]-1, d_ratio=Ib2/Ip2-ev["Ib_over_Ip"],
                                ok=bool(abs(Ip2/ev["Ip"]-1) < .05 and abs(Ib2/ev["Ib"]-1) < .05
                                        and abs(Ib2/Ip2-ev["Ib_over_Ip"]) < .02))
    halves = ev["rho"][32:96]
    rows["split_bins"] = dict(max_abs_rho_half=float(np.max(np.abs(halves))), Q=ev["Q"],
                              worst=M.names[ev["worst"]])
    return rows


def shift(a, b):
    out = dict(dP_rel=b["P308"]/a["P308"]-1, dIp_rel=b["Ip"]/a["Ip"]-1, dIb_rel=b["Ib"]/a["Ib"]-1,
               d_ratio=b["Ib_over_Ip"]-a["Ib_over_Ip"],
               d_rho_max=float(np.max(np.abs(np.asarray(b["rho"])[:32]-np.asarray(a["rho"])[:32]))),
               d_bound=b["bound_worst"]-a["bound_worst"], Q=[a["Q"], b["Q"]])
    out["ok"] = bool(abs(out["dP_rel"]) < .05 and abs(out["dIp_rel"]) < .05 and abs(out["dIb_rel"]) < .05
                     and abs(out["d_ratio"]) < .02 and out["d_rho_max"] < .003)
    return out


def verdict(val, chains):
    by = {}
    for ci, v in val.items():
        by.setdefault(C.CHAINS[ci]["smode"], []).append((ci, v))
    exists = all(any(v["passes"] for _, v in by.get(br, [])) for br in (1, 0))
    allv = [v for v in val.values()]
    walks_all = [w for st in chains.values() for w in st["walks"]]
    min_bound_any_walk = min((w["sm"]["bound_worst"] for w in walks_all), default=math.nan)
    no_root = (len(allv) == 4 and all(v["bound_worst"] > .03 for v in allv) and not any(v["passes"] for v in allv))
    conv = {ci: st.get("status") for ci, st in chains.items()}
    if exists:
        v = "EXISTS"
    elif no_root:
        v = "NO ROOT IN THIS CLASS"
    else:
        v = "UNRESOLVED"
    return dict(verdict=v, chain_status=conv, min_bound_any_walk=min_bound_any_walk,
                all_converged=bool(all(s == "converged" for s in conv.values())))


def main():
    M = C.mesh(1)
    out = dict(stage0=C.load("stage0.json"), host=C.load("host.json"))
    out["gates"] = {k: C.load(f"{k}.json") for k in C.plan_keys()["Gates"]}
    out["projection"] = C.load("projection.json")
    out["clock"] = C.load("clock.json")
    chains, val, extra = {}, {}, {}
    for ci in range(4):
        st = C.load(f"chain{ci}.json")
        if st is None:
            continue
        chains[ci] = st
        r = validated(ci, M)
        if r is None:
            continue
        res, x, pa, ev = r
        R = pa["R"].mean(1)
        w0 = st["walks"][0]
        cand = min(st["walks"], key=lambda q: q["Q"])
        res["from_walk"] = cand["name"]
        phi = C.phi_of(M, x)
        dphi = phi-M.phi0
        res["dPhi_max_kV"] = float(np.max(np.abs(dphi)))
        res["dPhi_at_z"] = float(M.g.z[int(np.argmax(np.abs(dphi)))])
        res["dPhi_knots_kV"] = x
        # signed rho before fitting (walk 0 on its Phi), at fixed R after fitting (walk 0's R on the candidate
        # Phi), after rewalking (the validation)
        ev_b = C.evaluate(M, C.phi_of(M, np.asarray(w0["x"], float)), np.asarray(w0["R"], float))
        ev_f = C.evaluate(M, phi, np.asarray(w0["R"], float))
        res["rho_stages"] = {k: dict(rho9=float(e["rho"][9]), rho22=float(e["rho"][22]), rho25=float(e["rho"][25]),
                                     Q=e["Q"], bound=e["bound_worst"], Ip=e["Ip"])
                             for k, e in (("before_fit", ev_b), ("fixed_R_after_fit", ev_f), ("rewalked", ev))}
        res["toggles"] = toggles(M, x, R, ev)
        res["best_residual"] = best_residual(M, x, ev, R)
        res["rho_bins"] = ev["rho"][:32]
        res["refine"] = refine_rows(ci, M, C.load(f"v{ci}.json"), C.load_arrays(f"v{ci}"))
        val[ci] = res
    out["chains"] = {C.CHAINS[ci]["name"]: dict(status=st["status"], walks=[dict(name=w["name"], **w["sm"])
                                                                            for w in st["walks"]],
                                                steps=[{k: v for k, v in s.items() if k != "host"} |
                                                       dict(lp=s.get("host", {}).get("lp"),
                                                            tried=s.get("host", {}).get("tried"))
                                                       for s in st["steps"]], G8=st.get("G8"),
                                                trust=st["trust"], secant=st["secant"])
                     for ci, st in chains.items()}
    out["validation"] = {C.CHAINS[ci]["name"]: v for ci, v in val.items()}
    out["decision"] = verdict(val, chains)
    out["identity"] = C.code_identity()
    data = C.encode(clean(out))
    C.OUT.write_bytes(data)
    (C.BACKUP).mkdir(parents=True, exist_ok=True)
    (C.BACKUP/C.OUT.name).write_bytes(data)
    print(json.dumps(clean(dict(decision=out["decision"], validation={k: {q: v[q] for q in (
        "Ib_over_Ip", "Ip", "P308", "P_in", "rho9", "rho22", "rho25", "Q", "bound_worst", "passes")}
        for k, v in out["validation"].items()})), indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
