"""T-283. Pump levers (barrier length, dip depth, 210 kV plug) and the x = 7 direct lifetimes.

Levers. The T-282 sampler and estimator, with the barrier length L_b and the dip phi_b as parameters. Neither is
hard-wired in the sampler: the dip enters only through case.phi_b (strip widths, nu_perp, pitch_angle,
theta_edge, the plug and barrier tests and entry kinetic energy W - q phi_b in simulate_coll_x, t_pass_mean,
f_pass_E), the length only through l = L_b - LB_EXTRA (ions["L"], strip_fn_D) and the L_b argument of t_pass_mean
and f_pass_E. The wrappers here pass both; nothing in the sampler, door or T-282 code is changed. The base point
(180 kV, 6 m, -30 kV) is regressed bit for bit against T-282's cached chunk 0 before anything else runs.

Pairing. Each lever runs G = 48 groups (two chunks: the same group seeds and kick-stream seeds as T-282's groups
0-47) at T-282's two 180 kV densities (f180 main, f113 control). The base is T-282's own units for those groups.
The fixed point is pooled as in T-282 (power law per species through the two densities); ratios to the base are
delete-one-group jackknifed over the paired groups, and the batch estimator gives frozen-density ratios. Stage 2
(declared): if a lever's fixed point lies outside [0.9 f113, 1.1 f180], two more chunks run at that fixed point
(rounded to 6 significant figures) and the law is refitted through it and the nearer base density.

Lifetimes. Direct (no pump) lifetimes at x = 7, R_t = 5: R_p = 0.3 on the T-278 map meshes plus the third mesh
(three-mesh first order), R_p = 0.83 on the two map meshes (two-mesh first order); flux-weighted exit energy from
the lowest eigenpair at the finest mesh used. The direct loss does not depend on dip or barrier length in this
model (the T-277 operator has neither).

Modes (Rule W launcher, CPU slot): pilot (timing, nothing saved) | run (units, then score) | score.
"""
import argparse
import json
import math
import sys
from pathlib import Path
from time import monotonic

import numpy as np

from c17_batches import ROOT, MIRROR, commit, digest, encode
import t249_density as td
import t280_reprice as t80
import t282_pump as t82
import t282_sampler as smp
import t283_budget as tb

door = td.door
t8, tm, tl = t80.t8, t80.tm, t80.tl
HERE = Path(__file__).resolve()
SPECIES = t82.SPECIES
CHUNK = t82.CHUNK
G = 48
TAU0 = t82.TAU0
LEVERS = {"base": ("180", 6., None), "L4.5": ("180", 4.5, None), "L3": ("180", 3., None),
          "dip45": ("180", 6., -45e3), "dip60": ("180", 6., -60e3), "L4.5_dip45": ("180", 4.5, -45e3),
          "kv210": ("210", 6., None)}          # dip None: the T-249 case value, -30 kV
X7 = 7.
RP = (.3, t80.RP_MARS)
STAGE2_BAND = (.9, 1.1)
CACHE = ROOT/"logs/t283"
BACKUP = MIRROR/"t283"
OUT = ROOT/"findings/t283_budget.json"
CODE = [HERE, ROOT/"scripts/t283_budget.py", ROOT/"scripts/t282_pump.py", ROOT/"scripts/t282_sampler.py",
        ROOT/"scripts/t280_reprice.py"] + [ROOT/f"scripts/{n}.py" for n in (
            "t249_density", "check_stage3a_door", "t243_budget", "t275_closure", "t278_map", "t277_split",
            "t271_mirror", "t274_ladder", "c17_batches")]
SEALED = t82.SEALED + ("scripts/t282_pump.py", "scripts/t277_split.py", "scripts/t278_map.py",
                       "scripts/t271_mirror.py")


def case_of(lever):
    kv, _, dip = LEVERS[lever]
    c = t82.case_for(kv)
    return c if dip is None else c._replace(phi_b=dip)


def densities():
    f = t82.densities()
    return {"f180": f["180"], "f113": f["113"]}


# ---------------------------------------------------------------- sampling (T-282's unit with L_b and case)

def draw_group(sp, isp, case, f, g, L_b):
    l = L_b-door.LB_EXTRA
    rng = np.random.default_rng(door.E_SEED+100*isp+t82.GSTEP*g)
    return door.fuel_population(sp, door.E_BB, l, 0.0, "sin2", t82.NA, t82.NB, rng,
                                wid_fn=door.strip_fn_D(sp, door.E_BB, l, 0.0, "sin2", f, 1.0, case=case), case=case)


def unit(lever, f, c, check):
    """t282_pump.unit with the lever's case and barrier length: groups CHUNK c .. CHUNK (c+1) - 1."""
    case = case_of(lever)
    L_b = LEVERS[lever][1]
    l = L_b-door.LB_EXTRA
    res = {}
    for isp, sp in enumerate(SPECIES):
        check()
        pds = [draw_group(sp, isp, case, f, g, L_b) for g in range(CHUNK*c, CHUNK*(c+1))]
        if len({q["sA"] for q in pds}) != 1:
            raise ValueError("strip mass differs between groups")
        cat = {k: np.concatenate([q[k] for q in pds]) for k in ("W", "mu", "w", "stratum")}
        cat.update(sA=pds[0]["sA"], sB=pds[0]["sB"])
        ions = door._ions_D(sp, cat, door.E_BB, l, "sin2", 0.0, 0.5*door.scat_coef(sp, f, 1.0, case=case),
                            True, case=case)
        rng = np.random.default_rng(t82.SIM_SEED+100*isp+t82.GSTEP*c)
        o = smp.simulate_coll_x(ions, rng, taus=(TAU0,), t_max=door.E_HORIZON*TAU0, case=case)
        v = t82.per_ion(o, cat, case)
        groups, start = [], 0
        for q in pds:
            sl = slice(start, start+q["W"].size)
            start += q["W"].size
            groups.append(t82.sums({k: x[sl] for k, x in v.items()}, q))
        res[sp] = dict(groups=groups, iterations=o["iterations"], splits=o["diag"]["splits"],
                       macro_steps=o["diag"]["macro_steps"], max_active=o["diag"]["max_active"],
                       max_rel_dW_rf_off=o["diag"]["max_rel_dW_rf_off"])
    return res


class Lever(t82.Voltage):
    """T-282's fixed point with the lever's case and barrier length in f_pass, t_pass and nu_entry."""

    def __init__(self, lever, pts):
        self.kv, self.tau = LEVERS[lever][0], TAU0
        self.case = case_of(lever)
        L_b = LEVERS[lever][1]
        self.pts = pts
        self.fp = {s: door.f_pass_E(s, door.E_BB, L_b, case=self.case) for s in SPECIES}
        self.tp = {s: door.t_pass_mean(s, door.E_BB, L_b, case=self.case) for s in SPECIES}
        self.nu = {s: door.nu_entry(s, L_c=t82.L_C, case=self.case) for s in SPECIES}


# ---------------------------------------------------------------- lifetimes at x = 7

def lifetime_unit(kind, rp, label, check):
    p = t80.point(X7, rp)
    if kind == "map":
        return t8.unit_point(p, label, check)
    if kind == "third":
        horizon = load(f"life/map/{rp:g}/{label}")["values"]["horizon"]
        return t8.solve(p, label, t8.MESHES[2], t8.EXT if horizon == 64 else t8.BASE, check)
    check()
    return t80.exit_energy(tm.CASES[label][0], p["rt"], rp, X7, t8.MESHES[2 if rp == .3 else 1])


def lifetimes():
    out = {}
    for label, case in tm.CASES.items():
        s = case[0]
        u = load(f"life/map/0.3/{label}")["values"]
        third = t8.level(load(f"life/third/0.3/{label}")["values"])
        lv = [t8.level(m) for m in u["meshes"]]
        taus = [v["lifetime"] for v in lv]+[third["lifetime"]]
        ext = tl.cpu_extrapolation(taus)
        out[f"x7_Rp0.3/{s}"] = dict(value=ext["headline"], meshes=taus, two_mesh=t8.extrapolate(taus[:2]),
                                    observed_order=ext["observed_order"], richardson=ext["richardson_check"],
                                    horizon=u["horizon"], late=[v["late_ratio"] for v in lv]+[third["late_ratio"]],
                                    how="three-mesh first order")
        u = load(f"life/map/{t80.RP_MARS:g}/{label}")["values"]
        lv = [t8.level(m) for m in u["meshes"]]
        out[f"x7_Rp0.83/{s}"] = dict(value=t8.extrapolate([v["lifetime"] for v in lv]),
                                     meshes=[v["lifetime"] for v in lv], horizon=u["horizon"],
                                     late=[v["late_ratio"] for v in lv], how="two-mesh first order")
        for rp in RP:
            out[f"x7_Rp{rp:g}/{s}"]["exit"] = load(f"life/eig/{rp:g}/{label}")["values"]
    return out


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
    if r["key"] != key or any(r["code"][k] != now[k] for k in SEALED):
        raise ValueError(f"stale unit {key}")
    return r


STAGE2 = CACHE/"stage2.json"


def stage1_keys():
    lev = [f"lev/{k}/{fl}/c{c}" for k in LEVERS if k != "base" for fl in ("f180", "f113") for c in range(G//CHUNK)]
    life = [f"life/{kind}/{rp:g}/{lab}" for rp in RP for kind in (("map", "third", "eig") if rp == .3
                                                                    else ("map", "eig")) for lab in tm.CASES]
    return ["reg"]+life+lev


def stage2_plan():
    """Declared rule: refit through the fixed point when stage 1's lies outside [0.9 f113, 1.1 f180]."""
    f = densities()
    plan = {}
    for k in LEVERS:
        if k == "base":
            continue
        fs = Lever(k, [(f["f180"], groups(k, "f180")), (f["f113"], groups(k, "f113"))]).solve()["f"]
        if not STAGE2_BAND[0]*f["f113"] <= fs <= STAGE2_BAND[1]*f["f180"]:
            plan[k] = float(f"{fs:.6g}")
    return plan


def stage2_keys(plan):
    return [f"lev/{k}/fstar/c{c}" for k in plan for c in range(G//CHUNK)]


def density_of(key_lever, fl):
    if fl == "fstar":
        return json.loads(STAGE2.read_bytes())[key_lever]
    return densities()[fl]


def solve_key(key, check):
    parts = key.split("/")
    if key == "reg":
        mine = unit("base", densities()["f180"], 0, check)
        theirs = t82.load("180/f180/10/c0")["values"]
        same = json.loads(encode(mine)) == theirs
        return dict(bit_for_bit_vs_t282_180_f180_c0=bool(same))
    if parts[0] == "life":
        return lifetime_unit(parts[1], float(parts[2]), parts[3], check)
    _, lever, fl, c = parts
    return unit(lever, density_of(lever, fl), int(c[1:]), check)


def groups(lever, fl):
    """Per-group {species: sums} for groups 0 .. G - 1; the base comes from T-282's units."""
    if lever == "base":
        chunks = [t82.load(f"180/{fl}/10/c{c}")["values"] for c in range(G//CHUNK)]
    else:
        chunks = [load(f"lev/{lever}/{fl}/c{c}")["values"] for c in range(G//CHUNK)]
    return [{s: ch[s]["groups"][j] for s in SPECIES} for ch in chunks for j in range(CHUNK)]


def run():
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    if not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("D unavailable")
    todo = stage1_keys()
    rep = RunReporter(title="t283_levers", kind="generic", uses_gpu=False,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"t283_levers:{CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Stage 1", keys=todo, weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError

    def do(phase, key):
        check()
        if load(key) is None:
            rep.unit_started(phase, key)
            rep.set_activity(key)
            t0 = monotonic()
            values = solve_key(key, check)
            data = encode(dict(key=key, values=values, seconds=monotonic()-t0, code=code_hashes()))
            commit(CACHE/unit_file(key), data)
            commit(BACKUP/"units"/unit_file(key), data)
            print(key, round(monotonic()-t0, 3), flush=True)
            rep.unit_done(phase, key)
        else:
            rep.unit_done(phase, key, already=True)
        if key == "reg" and not load("reg")["values"]["bit_for_bit_vs_t282_180_f180_c0"]:
            raise ValueError("base point does not regress bit for bit against T-282")
    try:
        for key in todo:
            do("Stage 1", key)
        if not STAGE2.exists():
            data = encode(stage2_plan())
            commit(STAGE2, data)
            commit(BACKUP/"units"/STAGE2.name, data)
        plan = json.loads(STAGE2.read_bytes())
        print("stage2", json.dumps(plan), flush=True)
        more = stage2_keys(plan)
        if more:
            rep.plan([Phase("Stage 1", keys=todo, weights_quality="prior"),
                      Phase("Stage 2", keys=more, weights_quality="prior")])
            for key in todo:
                rep.unit_done("Stage 1", key, already=True)
            for key in more:
                do("Stage 2", key)
    except InterruptedError:
        rep.close(state="paused", message="Resume at first unfinished unit")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message=f"{len(todo)+len(more)} units")
    return score()


def pilot():
    """Timing only: one lever chunk at the shortest and the longest barrier, and the x = 7 third mesh is not run."""
    f = densities()
    for k in ("L3", "dip60", "kv210"):
        t0 = monotonic()
        unit(k, f["f180"], 0, lambda: None)
        print(k, round(monotonic()-t0, 3), flush=True)
    for k in LEVERS:
        lv = Lever(k, [])
        print(k, "f_pass", {s: round(lv.fp[s], 6) for s in SPECIES},
              "f_pass_dens", round(door.f_dens_of(lv.fp, case=lv.case), 6),
              "t_pass_ms", {s: round(1e3*lv.tp[s], 4) for s in SPECIES}, flush=True)
    return 0


# ---------------------------------------------------------------- scoring

def lever_points():
    """Lever -> Lever object with its two (f, groups) pairs as used for the fixed point."""
    f = densities()
    plan = json.loads(STAGE2.read_bytes()) if STAGE2.exists() else {}
    out = {}
    for k in LEVERS:
        pts = [(f["f180"], groups(k, "f180")), (f["f113"], groups(k, "f113"))]
        if k in plan:
            fs = plan[k]
            near = min(pts, key=lambda q: abs(math.log(q[0]/fs)))
            pts = [(fs, groups(k, "fstar")), near]
        out[k] = Lever(k, pts)
    return out


def energy_fn(v, gs):
    def fn(drop):
        num = sum(.5*v.nu[s]*t82.estimate([u[s] for u in gs], "PW", drop) for s in SPECIES)
        den = sum(.5*v.nu[s]*t82.estimate([u[s] for u in gs], "P", drop) for s in SPECIES)
        return num/den
    return fn


def score():
    f = densities()
    lv = lever_points()
    base = lv["base"]
    b144 = json.loads(t82.OUT.read_bytes())
    p144 = b144["fixed_point"]["180"]["p"]
    table = {}
    for k, v in lv.items():
        fixed = t82.jk_dict(lambda d, v=v: v.solve(d), G)
        ratio = dict(zip(("value", "se"), t82.jackknife(lambda d, v=v: v.solve(d)["p"]/base.solve(d)["p"], G)))
        fstar = fixed["f"]["value"]
        near = min(v.pts, key=lambda q: abs(math.log(q[0]/fstar)))
        energy = dict(zip(("value", "se"), t82.jackknife(energy_fn(v, near[1]), G)))
        frozen = {}
        for fl in ("f180", "f113"):
            x1 = t82.batch_values(base, groups("base", fl))
            x2 = t82.batch_values(v, groups(k, fl))
            frozen[fl] = t82.batch_ratio(x1, x2)
        r, rse = ratio["value"], ratio["se"]
        scaled = dict(value=p144["value"]*r, se=p144["value"]*r*math.hypot(rse/r, p144["se"]/p144["value"]))
        kv, L_b, _ = LEVERS[k]
        table[k] = dict(kv=kv, L_b_m=L_b, dip_kV=v.case.phi_b/1e3, fixed_point=fixed,
                        rel_se_p=fixed["p"]["se"]/fixed["p"]["value"], ratio_to_base=ratio, p_on_t282_base=scaled, frozen_batch_ratio=frozen,
                        f_pass=dict(species=v.fp, density=door.f_dens_of(v.fp, case=v.case)),
                        t_pass_ms={s: 1e3*v.tp[s] for s in SPECIES}, nu_entry=v.nu,
                        pumped_energy_over_T=energy, energy_density=near[0],
                        densities=[q[0] for q in v.pts], f_star_over_nearest=fstar/near[0])
    life = lifetimes()
    chunks = [load(k)["values"] for k in stage1_keys()+stage2_keys(json.loads(STAGE2.read_bytes()))
              if k.startswith("lev/")]
    checks = dict(
        base_bit_for_bit_vs_t282=load("reg")["values"]["bit_for_bit_vs_t282_180_f180_c0"],
        base_48_vs_t282_144_p=table["base"]["fixed_point"]["p"]["value"]/p144["value"],
        rf_off_energy_drift=max(ch[s]["max_rel_dW_rf_off"] for ch in chunks for s in SPECIES),
        rel_se_ratio_max=max(t["ratio_to_base"]["se"]/t["ratio_to_base"]["value"] for k, t in table.items()
                             if k != "base"),
        ratio_target_4pct_met=bool(max(t["ratio_to_base"]["se"]/t["ratio_to_base"]["value"]
                                       for k, t in table.items() if k != "base") <= .04),
        f_star_within_10pct_of_a_run=all(abs(math.log(t["f_star_over_nearest"])) <= .1 for t in table.values()),
        exit_outflow_balance=max(abs(e["exit"]["outflow_over_lambda_population"]-1) for e in life.values()),
        exit_min_flux_positive=all(e["exit"]["min_flux"] > 0 for e in life.values()))
    budget = tb.build(levers=table, life7=life)
    checks["budget"] = budget["checks"]
    doc = dict(test="T-283", settings=dict(G=G, chunk=CHUNK, tau_s=TAU0, densities=f, levers=LEVERS,
                                           stage2_band=STAGE2_BAND, base_from="T-282 units 180/f180 and 180/f113, "
                                           "chunks 0-1 (groups 0-47)"),
               stage2=json.loads(STAGE2.read_bytes()), levers=table, lifetimes_x7=life, budget=budget,
               checks=checks, cpu_seconds=sum(load(k)["seconds"] for k in stage1_keys()
                                              + stage2_keys(json.loads(STAGE2.read_bytes()))),
               notes=["p: pump rate per central-cell fuel ion at the pooled fixed point (T-282 method), 48 groups; "
                      "ratio_to_base: delete-one-group jackknife of p_lever/p_base over the paired groups 0-47; "
                      "p_on_t282_base: that ratio times T-282's 144-group 180 kV p (used by the budget).",
                      "frozen_batch_ratio: Astra desk batch estimator at fixed scatterer density.",
                      "Direct loss does not depend on dip or barrier length in this model; the x = 7 lifetimes "
                      "serve the 210 kV rows."],
               sources={p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in CODE+tb.INPUTS})
    data_b = encode(door.clean(doc))
    for path in (OUT, BACKUP/OUT.name):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data_b)
        if digest(path.read_bytes()) != digest(data_b):
            raise ValueError(f"readback {path}")
    print(digest(data_b), json.dumps(checks), flush=True)
    return 0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("pilot", "run", "score"))
    mode = parser.parse_args().mode
    return dict(pilot=pilot, run=run, score=score)[mode]()


if __name__ == "__main__":
    raise SystemExit(main())
