"""T-280. Reprice the 300 m D-T point at a raised plug potential with a fresh part E drain.

1. Part E drain (check_stage3a_door.iterate_E with the T-249 settings, seeds and case) at 113 kV (regression anchor:
   must reproduce findings/t249_density.json), 157.5 kV and 180 kV. The mean entry energy of pumped and plug-lost
   ions comes from a same-seed replica of the converged population (sim_pop_E's own calls; RF off, so an ion's
   energy is its entry energy), which must reproduce the converged P_pumped exactly.
2. Direct lifetimes (t278_map machinery): R_p = 0.3 three-mesh at x = 5.25 (T-278) and x = 6 (third mesh added
   here); R_p = 0.83 two-mesh at both. Mean energy of directly escaping ions from the finest-mesh lowest
   eigenvector of the T-277 operator: flux over live-to-dead faces, energy u_face^2; checked on the pure sphere.
3. Budget (Astra desk recipe, notes/t277_check.md section 7) with the T-275 terms; see `budget`.
Modes (Rule W launcher, CPU slot): run (units, then score) | score. Sealed files are imported, never edited.
"""
import argparse
import json
import math
import sys
from pathlib import Path
from time import monotonic

import numpy as np
from scipy.optimize import brentq
from scipy.sparse.linalg import eigsh

from c17_batches import ROOT, MIRROR, commit, digest, encode
import t271_mirror as tm
import t274_ladder as tl
import t277_split as ts
import t278_map as t8
import t275_closure as tc
import t249_density as td

door = td.door
HERE = Path(__file__).resolve()
N = 5e19
X0 = 113/30
VOLTS = ("113", "157.5", "180")
XV = {"113": X0, "157.5": 5.25, "180": 6.}
DEPS = (.7, .8, .8944, 1.)
RP_MARS = .83
CACHE = ROOT/"logs/t280"
BACKUP = MIRROR/"t280"
OUT = ROOT/"findings/t280_reprice.json"
T249, T277, T278 = (ROOT/f"findings/{n}.json" for n in ("t249_density", "t277_split", "t278_map"))
CODE = [HERE] + [ROOT/f"scripts/{n}.py" for n in ("t249_density", "check_stage3a_door", "t243_budget",
                                                  "t271_mirror", "t274_ladder", "t277_split", "t278_map",
                                                  "t275_closure", "c17_batches")]
INPUTS = [T249, T277, T278, ROOT/"findings/t275_closure.json"]


# ---------------------------------------------------------------- part E drain

def case_for(kv):
    c = td.b.case(30)._replace(n_central=N)        # exactly the T-249 case at 113 kV
    return c if kv == "113" else c._replace(phi_p=float(kv)*1e3)


def replica(sp, isp, case, f_scat, L_b, tau):
    """sim_pop_E's calls at iterate_E's seed for (iL, j) = (0, 0), keeping the per-ion arrays."""
    S = td.SETTINGS
    l = L_b-door.LB_EXTRA
    rng = np.random.default_rng(door.E_SEED+100*isp)
    pd = door.fuel_population(sp, door.E_BB, l, 0.0, "sin2", S["nA"], S["nB"], rng,
                              wid_fn=door.strip_fn_D(sp, door.E_BB, l, 0.0, "sin2", f_scat, 1.0, case=case),
                              case=case)
    ions = door._ions_D(sp, pd, door.E_BB, l, "sin2", 0.0, 0.5*door.scat_coef(sp, f_scat, 1.0, case=case),
                        True, case=case)
    o = door.simulate_coll(ions, rng, taus=(tau,), t_max=door.E_HORIZON*tau, case=case)
    _, rows = door.fuel_reduce_D(sp, o, np.ones(pd["W"].size, bool), pd, taus=(tau,), case=case)
    W = pd["W"]/case.T
    arg = (pd["w"], pd["stratum"], pd["sA"], pd["sB"])
    out = dict(P_pumped=rows[0]["P_pumped"], max_rel_dW_rf_off=o["diag"]["max_rel_dW_rf_off"])
    for name, key in (("pumped", "P"), ("plug_lost", "lost")):
        P = o[key][:, 0]
        mean_p = door.stratified(P, *arg)[0]
        mean_w = door.stratified(P*W, *arg)[0]/mean_p
        out[f"mean_W_over_T_{name}"] = mean_w
        out[f"mean_W_over_T_{name}_err"] = door.stratified(P*(W-mean_w), *arg)[1]/mean_p
    return out


def part_e(kv, check):
    case = case_for(kv)
    S = td.SETTINGS
    check()
    st, tp, fp = door.iterate_E(case=case, units=None, L_bs=S["L_bs"], taus=S["taus"], nA=S["nA"], nB=S["nB"],
                                workers=1, log=lambda m: print(kv, m, flush=True))
    row, = door.case_rows_E(st, tp, fp, L_cs=(300.,), case=case)
    row = json.loads(json.dumps(door.clean(row)))
    (Lb, tau), = st
    energy = {}
    for isp, sp in enumerate(case.order):
        check()
        energy[sp] = replica(sp, isp, case, st[(Lb, tau)]["res"]["f_scat_used"], Lb, tau)
    return dict(case=case.meta(), raw=row, energy=json.loads(json.dumps(door.clean(energy))))


def pump_rates(raw):
    """p = sum over species of nu_entry/2 times P_pumped (nominal) or P_pumped_upper95 (upper), as T-249."""
    return {kind: sum(.5*raw["drain"][sp]["nu_entry_per_s"]*raw["pops"][sp][key] for sp in ("D", "T"))
            for kind, key in (("nominal", "P_pumped"), ("upper", "P_pumped_upper95"))}


def compare(a, b, skip=("run_s",), path=""):
    """Largest relative difference between two JSON trees, ignoring timing keys."""
    if isinstance(a, dict):
        if set(a) - set(skip) != set(b) - set(skip):
            return math.inf, path+"/keys"
        worst = (0., "")
        for k in a:
            if k not in skip:
                worst = max(worst, compare(a[k], b[k], skip, f"{path}/{k}"))
        return worst
    if isinstance(a, list):
        if len(a) != len(b):
            return math.inf, path+"/len"
        return max([compare(x, y, skip, f"{path}[{i}]") for i, (x, y) in enumerate(zip(a, b))] or [(0., "")])
    if isinstance(a, bool) or a is None or isinstance(a, str):
        return (0., "") if a == b else (math.inf, path)
    return abs(a-b)/max(abs(b), 1e-300), path


# ---------------------------------------------------------------- direct lifetimes and exit energy

def exit_energy(species, rt, rp, x, mesh):
    """Lowest eigenpair of the T-277 operator and the flux-weighted energy u_face^2 (units of T) over the
    live-to-dead faces. Outflow must equal lambda times the population (sum of mass f/f_M)."""
    K, vn, _ = ts.operator((species, rt, x), mesh, rp)
    nu, nm, limit, _ = mesh
    du, dm = limit/nu, 1/nm
    u, mu = (np.arange(nu)+.5)*du, (np.arange(nm)+.5)*dm
    alive = ~ts.lost_mask(u, mu, rt, rp, x)
    mass = np.broadcast_to((u*u*np.exp(-u*u))[:, None], alive.shape)
    v = np.sqrt(mass[alive])
    lam, vec = eigsh(K, k=1, sigma=0, which="LM", v0=vn)
    psi = vec[:, 0]*np.sign(vec[:, 0].sum())
    ids = np.full(alive.shape, -1, dtype=int)
    ids[alive] = np.arange(v.size)
    uf, mf = u[:-1]+du/2, mu[:-1]+dm/2
    g = uf**2*np.exp(-uf**2)*tm.diffusion(uf, species)[0]/(2*du**2)
    h = np.exp(-u*u)*tm.diffusion(u, species)[1]/(2*dm**2)
    a = np.r_[ids[:-1].ravel(), ids[:, :-1].ravel()]
    b = np.r_[ids[1:].ravel(), ids[:, 1:].ravel()]
    f = np.r_[np.repeat(g, nm), np.outer(h, 1-mf**2).ravel()]
    energy = np.r_[np.repeat(uf**2, nm), np.repeat(u**2, nm-1)]
    radial = np.r_[np.ones((nu-1)*nm, bool), np.zeros(nu*(nm-1), bool)]
    bnd = (a >= 0) ^ (b >= 0)
    live = np.where(a >= 0, a, b)[bnd]
    flux = f[bnd]*psi[live]/v[live]
    total = flux.sum()
    population = float(v @ psi)
    return dict(mesh=list(mesh), eigen_lifetime=1/float(lam[0]), mean_exit_energy=float(flux @ energy[bnd]/total),
                radial_flux_share=float(flux[radial[bnd]].sum()/total),
                outflow_over_lambda_population=float(total/(lam[0]*population)),
                min_flux=float(flux.min()), n_faces=int(bnd.sum()))


def point(x, rp, rt=5.):
    return dict(x=x, rp=rp, rt=rt)


EIGEN = {"x3.7667_Rp0.3": (point(X0, .3), 2), "x5.2500_Rp0.3": (point(5.25, .3), 2),
         "x6.0000_Rp0.3": (point(6., .3), 2), "x5.2500_Rp0.83": (point(5.25, RP_MARS), 1),
         "x6.0000_Rp0.83": (point(6., RP_MARS), 1),
         "sphere_x3.7667_m1": (point(X0, 0., 1.), 1), "sphere_x3.7667_m2": (point(X0, 0., 1.), 2),
         "sphere_x5.2500_m1": (point(5.25, 0., 1.), 1), "sphere_x5.2500_m2": (point(5.25, 0., 1.), 2)}


# ---------------------------------------------------------------- budget (pure given ref)

def budget(ref, pair, tau_s, eps_dir, p, dep, phi, e_loc=1.5, eps_pump=1.5):
    """Astra section 7 / T-275 closure with x in both the lifetime (tau_s, seconds) and the ion loss energy
    eps_dir (units of T, per species). Electron barrier re-solved. Margin after 40 MW and the power available
    for auxiliary loads before the 40 MW, both in MW."""
    d_s = [.5/t for t in tau_s]
    d = sum(d_s)
    a = ref["fusion"]/(17.6*tc.MEV*tc.N)
    j = d+p+2*a*phi
    target = tc.shape(ref["x0"])*ref["d0"]
    x_e = brentq(lambda z: tc.shape(z)*j-target, .1, 40., xtol=1e-15, rtol=1e-15, maxiter=500)
    loss = ref["nt"]*(sum(r*e for r, e in zip(d_s, eps_dir))+eps_pump*p+(1+x_e)*j+2*a*(1-phi)*e_loc+1.5*a
                      + a*pair*(1-.2*dep))
    aux = (tc.available(ref, dep)-loss)*ref["V"]/1e6
    return dict(d=d, p=p, j=j, x_e=x_e, available_aux_MW=aux, margin_MW=aux-40.)


def zero_deposition(ref, pair, tau_s, eps_dir, p, phi):
    m0, m1 = (budget(ref, pair, tau_s, eps_dir, p, dep, phi)["margin_MW"] for dep in (0., 1.))
    return -m0/(m1-m0)


def dm_dp(ref, pair, tau_s, eps_dir, p, dep, phi, h=1e-5):
    hi, lo = (budget(ref, pair, tau_s, eps_dir, p+s, dep, phi)["margin_MW"] for s in (h, -h))
    return (hi-lo)/(2*h)*1e-3


# ---------------------------------------------------------------- units and running

def code_hashes():
    return {p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in CODE}


def unit_file(key):
    return key.replace("/", "__")+".json"


def load(key):
    p = CACHE/unit_file(key)
    if not p.exists():
        return None
    r = json.loads(p.read_bytes())
    now = code_hashes()
    if r["key"] != key or any(r["code"][k] != now[k] for k in now if k != HERE.relative_to(ROOT).as_posix()):
        raise ValueError(f"stale unit {key}")
    return r


def keys():
    return ([f"parte/{kv}" for kv in VOLTS] +
            [f"fv3/x6.0000_Rp0.3/{a}" for a in tm.CASES] +
            [f"fv/x{x:.4f}_Rp0.83/{a}" for x in (5.25, 6.) for a in tm.CASES] +
            [f"eig/{k}/{a}" for k in EIGEN for a in tm.CASES])


def t278_point(x, rp, rt=5.):
    return json.loads(T278.read_bytes())["points"][t8.pid(x, rp, rt)]


def solve_key(key, check):
    parts = key.split("/")
    if parts[0] == "parte":
        return part_e(parts[1], check)
    label = parts[-1]
    if parts[0] == "fv3":
        horizon = t278_point(6., .3)[tm.CASES[label][0]]["horizon"]
        return t8.solve(point(6., .3), label, t8.MESHES[2], t8.EXT if horizon == 64 else t8.BASE, check)
    if parts[0] == "fv":
        x = float(parts[1][1:7])
        return t8.unit_point(point(x, RP_MARS), label, check)
    p, m = EIGEN[parts[1]]
    check()
    return exit_energy(tm.CASES[label][0], p["rt"], p["rp"], p["x"], t8.MESHES[m])


def run():
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    if not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("D unavailable")
    todo = keys()
    rep = RunReporter(title="t280_reprice", kind="generic", uses_gpu=False,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"t280_reprice:{CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=todo, weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    try:
        for key in todo:
            check()
            if load(key) is None:
                rep.unit_started("Units", key)
                rep.set_activity(key)
                t0 = monotonic()
                values = solve_key(key, check)
                data = encode(dict(key=key, values=values, seconds=monotonic()-t0, code=code_hashes()))
                commit(CACHE/unit_file(key), data)
                commit(BACKUP/"units"/unit_file(key), data)
                print(key, round(monotonic()-t0, 3), flush=True)
                rep.unit_done("Units", key)
            else:
                rep.unit_done("Units", key, already=True)
            if key == "parte/113":
                worst, where = anchor()
                if worst > 1e-12:
                    raise ValueError(f"T-249 regression: {worst} at {where}")
    except InterruptedError:
        rep.close(state="paused", message="Resume at first unfinished unit")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message=f"{len(todo)} units")
    return score()


def anchor():
    old, = [r for r in json.loads(T249.read_bytes())["rows"] if r["case"]["n_central_m3"] == N]
    new = load("parte/113")["values"]
    return max(compare(new["raw"], old["raw"]), compare(new["case"], old["case"]))


def lifetimes():
    """Direct lifetimes (tau0) per point and species, with how each was obtained."""
    out = {}
    t277 = json.loads(T277.read_bytes())["species"]
    for s in ("D", "T"):
        out[f"x3.7667_Rp0.3/{s}"] = dict(value=t277[s]["headline"], how="T-277 three-mesh first order")
        a = t278_point(5.25, .3)[s]
        out[f"x5.2500_Rp0.3/{s}"] = dict(value=a["three_mesh_lifetime"], meshes=a["mesh_lifetimes"],
                                         how="T-278 three-mesh first order")
    for label, case in tm.CASES.items():
        s = case[0]
        b = t278_point(6., .3)[s]
        third = t8.level(load(f"fv3/x6.0000_Rp0.3/{label}")["values"])["lifetime"]
        taus = b["mesh_lifetimes"]+[third]
        ext = tl.cpu_extrapolation(taus)
        out[f"x6.0000_Rp0.3/{s}"] = dict(value=ext["headline"], meshes=taus, two_mesh=b["lifetime"],
                                         observed_order=ext["observed_order"], richardson=ext["richardson_check"],
                                         how="three-mesh first order (third mesh here)")
        for x in (5.25, 6.):
            u = load(f"fv/x{x:.4f}_Rp0.83/{label}")["values"]
            lv = [t8.level(m) for m in u["meshes"]]
            out[f"x{x:.4f}_Rp0.83/{s}"] = dict(value=t8.extrapolate([v["lifetime"] for v in lv]),
                                               meshes=[v["lifetime"] for v in lv], horizon=u["horizon"],
                                               late=[v["late_ratio"] for v in lv],
                                               how="two-mesh first order")
    return out


def score():
    ref = tc.reference()
    pair = tc.pair_energy_over_t(tc.T_KEV)["total"]
    worst, where = anchor()
    pumps, drain = {}, {}
    for kv in VOLTS:
        v = load(f"parte/{kv}")["values"]
        raw = v["raw"]
        pumps[kv] = pump_rates(raw)
        drain[kv] = dict(x=v["case"]["e_phi_p_over_T"], converged=raw["converged"], iterations=raw["iterations"],
                         f_b=raw["f_b"], f_pass=raw["f_pass"], f_trapped=raw["f_trapped"],
                         trapped_over_passing=raw["trapped_over_passing"],
                         eligible=bool(raw["converged"] and raw["trapped_over_passing"] <= 1),
                         pump_rate_per_s=pumps[kv],
                         species={sp: dict(nu_entry_per_s=raw["drain"][sp]["nu_entry_per_s"],
                                           **{k: raw["pops"][sp][k] for k in
                                              ("P_pumped", "P_pumped_err", "P_pumped_upper95", "P_lost_plug",
                                               "P_returned", "P_trapped", "P_trapped_err",
                                               "P_still_trapped_at_horizon", "closure_dev",
                                               "max_rel_dW_rf_off")},
                                           f_pass=raw["f_pass_by_species"][sp],
                                           f_trapped=raw["f_trapped_by_species"][sp],
                                           replica_P_pumped_equal=v["energy"][sp]["P_pumped"] ==
                                           raw["pops"][sp]["P_pumped"],
                                           **{k: v["energy"][sp][k] for k in v["energy"][sp] if k.startswith("mean")})
                                  for sp in ("D", "T")})
    for kv in VOLTS[1:]:
        drain[kv]["pump_rise_over_113"] = {k: pumps[kv][k]/pumps["113"][k]-1 for k in pumps[kv]}
    life = lifetimes()
    exits = {}
    for k in EIGEN:
        for label, case in tm.CASES.items():
            u = load(f"eig/{k}/{label}")["values"]
            p = EIGEN[k][0]
            exits[f"{k}/{case[0]}"] = dict(u, x=p["x"], minus_x=u["mean_exit_energy"]-p["x"])
    cohen = {s: tm.cohen(s, 5., X0) for s in ("D", "T")}
    old_s = dict(zip(("D", "T"), ref["tau"]))

    def tau_sec(key):
        return [old_s[s]*life[f"{key}/{s}"]["value"]/cohen[s] for s in ("D", "T")]

    def eps(key, x, measured):
        return [exits[f"{key}/{s}"]["mean_exit_energy"] if measured else 1+x for s in ("D", "T")]
    variants = {}
    for kv in VOLTS:
        x = XV[kv]
        sets = ({"b_fresh_pump_Rp0.3": (pumps[kv], f"x{x:.4f}_Rp0.3")} if kv == "113" else
                {"a_old_pump_Rp0.3": (ref["pumps"], f"x{x:.4f}_Rp0.3"),
                 "b_fresh_pump_Rp0.3": (pumps[kv], f"x{x:.4f}_Rp0.3"),
                 "c_fresh_pump_Rp0.83_mixed": (pumps[kv], f"x{x:.4f}_Rp0.83")})
        for vname, (pp, key) in sets.items():
            rows = []
            for kind in ("nominal", "upper"):
                for phi in (0., 1.):
                    for col in ("1+x", "measured"):
                        e = eps(key, x, col == "measured")
                        t = tau_sec(key)
                        r = [budget(ref, pair, t, e, pp[kind], dep, phi) for dep in DEPS]
                        rows.append(dict(drain=kind, phi=phi, eps_dir=col, eps_values=e, p=pp[kind],
                                         d=r[0]["d"], x_e=r[0]["x_e"],
                                         margin_after40_MW={f"{dep:g}": q["margin_MW"] for dep, q in zip(DEPS, r)},
                                         available_aux_MW={f"{dep:g}": q["available_aux_MW"] for dep, q in zip(DEPS, r)},
                                         zero_margin_deposition=zero_deposition(ref, pair, t, e, pp[kind], phi),
                                         dM_per_0p001_pump_MW=dm_dp(ref, pair, t, e, pp[kind], .7, phi)))
            variants[f"{kv}/{vname}"] = dict(voltage_kV=float(kv), x=x, lifetimes_key=key,
                                             multipliers={s: life[f"{key}/{s}"]["value"]/cohen[s]
                                                          for s in ("D", "T")}, rows=rows)
    # Regression of the budget function against the T-275 closure at 113 kV, old pump, T-277 multipliers.
    t277 = json.loads(T277.read_bytes())["reprice_headline"]
    mult = (t277["multipliers"]["D"], t277["multipliers"]["T"])
    reg = 0.
    for kind, pp in ref["pumps"].items():
        for dep in (.7, 1.):
            for phi in (0., 1.):
                mine = budget(ref, pair, [old_s["D"]*mult[0], old_s["T"]*mult[1]], [1+X0]*2, pp, dep, phi)
                theirs = tc.closure(ref, mult, pp, dep, phi, 1.5, pair)["margin"]/1e6
                reg = max(reg, abs(mine["margin_MW"]-theirs))
    sphere = [abs(e["minus_x"]) for k, e in exits.items() if k.startswith("sphere")]
    checks = dict(t249_regression_max_rel=worst, t249_regression_where=where,
                  budget_vs_t275_closure_MW=reg,
                  replica_reproduces_P_pumped=all(s["replica_P_pumped_equal"] for d in drain.values()
                                                  for s in d["species"].values()),
                  part_e_converged=all(d["converged"] for d in drain.values()),
                  part_e_eligible=all(d["eligible"] for d in drain.values()),
                  closure_dev_max=max(s["closure_dev"] for d in drain.values() for s in d["species"].values()),
                  rf_off_energy_drift_max=max(s["max_rel_dW_rf_off"] for d in drain.values()
                                              for s in d["species"].values()),
                  exit_flux_balance_worst=max(abs(e["outflow_over_lambda_population"]-1) for e in exits.values()),
                  exit_flux_all_positive=all(e["min_flux"] > 0 for e in exits.values()),
                  sphere_exit_energy_minus_x_worst=max(sphere))
    doc = dict(test="T-280", drain=drain, lifetimes=life, exit_energy=exits, cohen_R5_x113=cohen,
               budget=variants, checks=checks, depositions=list(DEPS),
               notes=["Margins in MW after the 40 MW allowance; available_aux_MW is the same before subtracting it.",
                      "Budget: T-275 closure terms (ash charge, ash heat 1.5T, burn debit 3.79T(1-0.2f), local "
                      "electrons 1.5T) with x in both the direct lifetime and the ion loss energy; x_e re-solved "
                      "from shape(x_e) j = shape(x_e0) d0.",
                      "eps_dir '1+x' is the convention; 'measured' is the flux-weighted u_face^2 of the finest-mesh "
                      "eigenvector (R_p = 0.3: 448x640; R_p = 0.83: 224x320); pump ions 1.5T in both.",
                      "Variant c mixes the R_p = 0.3 pump with R_p = 0.83 direct lifetimes: a sensitivity only.",
                      "Multipliers: direct lifetime over Cohen at R = 5, x = 113/30 (the T-249 assumption).",
                      "Mean W/T of pumped ions: central-cell entry energy (RF off, energy conserved in the barrier)."],
               sources={p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in CODE+INPUTS})
    data = encode(doc)
    for path in (OUT, BACKUP/OUT.name):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        if digest(path.read_bytes()) != digest(data):
            raise ValueError(f"readback {path}")
    print(digest(data), json.dumps({k: v for k, v in checks.items()}), flush=True)
    return 0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("run", "score"))
    return run() if parser.parse_args().mode == "run" else score()


if __name__ == "__main__":
    raise SystemExit(main())
