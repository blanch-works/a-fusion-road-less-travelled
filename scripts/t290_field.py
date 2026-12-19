"""T-290. Central-field lever at fixed physical fields (choke 25 T, barrier minimum 1.5 T, potential peak 4.15 T;
plug 180 kV, dip -30 kV, 6 m, 10 ms) and the budget with central synchrotron and the electron-correction hook.

Where the central field B0 (R_T = 25 T / B0) enters part E. The door's fields are B_T = 50 (choke), E_BB = 3
(barrier) and B0 = 10 in its units; the physical point halves them. Holding the choke and barrier fixed:
  1. door.nu_entry: the literal 1/5 is 1/R_T (loss-cone flux per unit central area). Scaled here by 5/R_T.
  2. door.f_pass_E: gam (from nu_entry, 1/R_T) times B_b/B0. The product is B_b/B_T: the passing density in the
     barrier does not depend on B0. Generalised here with both factors.
  3. door.B_T (choke): the entry pitch y = mu B_T / W (uniform on [0, 1] at the throat for any B0), the throat
     return test W - mu B_T > 0, the strip widths, t_pass_mean (B_b / B_T), pitch_angle and theta_edge. All use the
     choke field, held fixed, so they are unchanged.
  4. Nothing in the sampler (t282_sampler.simulate_coll_x, door.fuel_population, _ions_D, strip_fn_D) reads B0.
     Checked bit for bit: one chunk with door.B0 patched to each new central field equals T-282's cached chunk.
  5. t243_budget's axial.plug_state(R = B_T/B0) is not on the part-E path.
  6. The plug test stays at the barrier field (W - mu B_b > e phi_p), as in part E: the pump rate is that of the
     flat-cell model at every field, while the lifetimes and alpha masks use the potential peak at 4.15 T.
Hence the pumped probability per entry, the fixed point and the trapped-to-passing ratio are those of T-282 at
every B0, and p(B0) = p_T282 x 5 / R_T exactly (same relative error).

Lifetimes: finite-volume direct lifetimes at (x = 6, R_T, R_p) on the three T-278 meshes (first-order three-mesh
headline), flux-weighted exit energy at the finest mesh.

Modes (Rule W launcher, CPU slot): run (units, then score) | score.
"""
import argparse
import json
import math
import sys
from pathlib import Path
from time import monotonic

from c17_batches import ROOT, MIRROR, commit, digest, encode
import t280_reprice as t80
import t282_pump as t82
import t283_levers as t3
import t290_budget as tb2

door = t82.door
t8, tm, tl = t80.t8, t80.tm, t80.tl
HERE = Path(__file__).resolve()
SPECIES = t82.SPECIES
CACHE = ROOT/"logs/t290"
BACKUP = MIRROR/"t290"
OUT = ROOT/"findings/t290_budget.json"
CODE = [HERE, ROOT/"scripts/t290_budget.py", ROOT/"scripts/t283_budget.py", ROOT/"scripts/t283_levers.py",
        ROOT/"scripts/t282_pump.py", ROOT/"scripts/t282_sampler.py", ROOT/"scripts/t280_reprice.py"] + [
            ROOT/f"scripts/{n}.py" for n in ("t249_density", "check_stage3a_door", "t243_budget", "t275_closure",
                                             "t278_map", "t277_split", "t271_mirror", "t274_ladder", "c17_batches",
                                             "zero_d_advanced_fuels", "estimate_stage3a_axial_potential")]
SEALED = t3.SEALED


def ratios(B0):
    """Field ratios, R_p rounded to 10 significant figures so that 5 T gives the T-280 value 0.83 exactly."""
    fp = tb2.field_point(B0)
    return dict(fp, R_p=float(f"{fp['R_p']:.10g}"), R_T=fp["R_T"])


class FieldVoltage(t82.Voltage):
    """T-282's 180 kV fixed point with the entry rate and the passing density generalised in R_T."""

    def __init__(self, B0, pts):
        super().__init__("180", t82.TAU0, pts)
        rt = tb2.B_CHOKE/B0
        b0_door = door.B_T/rt
        self.rt = rt
        self.nu = {s: door.nu_entry(s, L_c=t82.L_C, case=self.case)*5./rt for s in SPECIES}
        self.fp = {s: .5*door.nu_entry(s, L_c=1., case=self.case)*5./rt*(door.E_BB/b0_door)*self.tp[s]/t82.L_B
                   for s in SPECIES}


# ---------------------------------------------------------------- units

def pump_unit(B0, check):
    """T-282's chunk 180/f180/c0 with door.B0 set to this central field (door units): must match bit for bit."""
    saved = door.B0
    door.B0 = door.B_T/(tb2.B_CHOKE/B0)
    try:
        mine = t3.unit("base", t3.densities()["f180"], 0, check)
    finally:
        door.B0 = saved
    theirs = t82.load("180/f180/10/c0")["values"]
    return dict(B0=B0, door_B0=door.B_T/(tb2.B_CHOKE/B0), bit_for_bit_vs_t282=bool(json.loads(encode(mine)) == theirs))


def life_unit(kind, B0, label, check):
    r = ratios(B0)
    p = t80.point(tb2.X_PLUG, r["R_p"], r["R_T"])
    if kind == "map":
        return t8.unit_point(p, label, check)
    if kind == "third":
        horizon = load(f"life/map/B{B0:g}/{label}")["values"]["horizon"]
        return t8.solve(p, label, t8.MESHES[2], t8.EXT if horizon == 64 else t8.BASE, check)
    check()
    return t80.exit_energy(tm.CASES[label][0], p["rt"], p["rp"], p["x"], t8.MESHES[2])


def keys():
    pump = [f"pump/B{B0:g}" for B0 in tb2.FIELDS if B0 != 5.]
    life = [f"life/{kind}/B{B0:g}/{lab}" for B0 in tb2.FIELDS for kind in ("map", "third", "eig") for lab in tm.CASES]
    return pump+life


def solve_key(key, check):
    parts = key.split("/")
    if parts[0] == "pump":
        return pump_unit(float(parts[1][1:]), check)
    return life_unit(parts[1], float(parts[2][1:]), parts[3], check)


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


def run():
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    if not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("D unavailable")
    todo = keys()
    rep = RunReporter(title="t290_field", kind="generic", uses_gpu=False,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"t290_field:{CACHE}", workers=1, workers_max=1)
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
            if key.startswith("pump/") and not load(key)["values"]["bit_for_bit_vs_t282"]:
                raise ValueError(f"{key}: the sampler reads the central field")
    except InterruptedError:
        rep.close(state="paused", message="Resume at first unfinished unit")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message=f"{len(todo)} units")
    return score()


# ---------------------------------------------------------------- scoring

def pumps():
    """p(B0) from T-282's 144 groups with the generalised entry rate; jackknifed like T-282."""
    pts = t82.points()
    data = {k: t82.groups_of(k) for k in ("180/f180/10", "180/f113/10")}
    out = {}
    e = json.loads(t82.OUT.read_bytes())["pumped_energy_over_T"]["180"]["value"]
    for B0 in tb2.FIELDS:
        v = FieldVoltage(B0, [(pts["180/f180/10"]["f"], data["180/f180/10"]),
                              (pts["180/f113/10"]["f"], data["180/f113/10"])])
        fixed = t82.jk_dict(lambda d, v=v: v.solve(d), t82.G_MAIN)
        out[B0] = dict(value=fixed["p"]["value"], se=fixed["p"]["se"], e_pump=e, fixed_point=fixed, R_T=v.rt,
                       f_pass={s: v.fp[s] for s in SPECIES}, nu_entry=v.nu)
    return out


def lifetimes():
    out = {}
    for B0 in tb2.FIELDS:
        for label, case in tm.CASES.items():
            s = case[0]
            u = load(f"life/map/B{B0:g}/{label}")["values"]
            third = t8.level(load(f"life/third/B{B0:g}/{label}")["values"])
            lv = [t8.level(m) for m in u["meshes"]]
            taus = [v["lifetime"] for v in lv]+[third["lifetime"]]
            ext = tl.cpu_extrapolation(taus)
            out[f"B{B0:g}/{s}"] = dict(value=ext["headline"], meshes=taus, two_mesh=t8.extrapolate(taus[:2]),
                                       observed_order=ext["observed_order"], richardson=ext["richardson_check"],
                                       horizon=u["horizon"], late=[v["late_ratio"] for v in lv]+[third["late_ratio"]],
                                       point=ratios(B0), exit=load(f"life/eig/B{B0:g}/{label}")["values"])
    return out


def score():
    c = tb2.tb.constants()
    pm = pumps()
    life = lifetimes()
    t280 = json.loads(t80.OUT.read_bytes())
    ec = tb2.electron_corrections()
    rws = tb2.rows(c, life, pm)
    tab = tb2.table(c, rws, ec)
    reg = tb2.check_t283(c)
    hook = tb2.check_hook(c)
    base = pm[5.]["value"]
    t282p = json.loads(t82.OUT.read_bytes())["fixed_point"]["180"]["p"]
    mesh5 = {s: (life[f"B5/{s}"]["two_mesh"], t280["lifetimes"][f"x6.0000_Rp0.83/{s}"]["value"]) for s in SPECIES}
    sync = {f"{B0:g}T": {f"R_w{rw:g}": tb2.sync_MW(c, B0, rw) for rw in (tb2.R_W,)+tb2.R_W_SENS} for B0 in tb2.FIELDS}
    sync["10T"] = {"R_w0.8": tb2.sync_MW(c, 10.)}
    sync["hand_5T_0.8_no_fast_electrons"] = tb2.sync_hand_MW(5.)
    sync["lab_5T_0.8_no_fast_electrons"] = tb2.sync_MW(c, 5., r=0.)
    checks = dict(
        pump_bit_for_bit=all(load(f"pump/B{B0:g}")["values"]["bit_for_bit_vs_t282"] for B0 in tb2.FIELDS if B0 != 5.),
        pump_5T_vs_t282=abs(base/t282p["value"]-1),
        pump_ratio_exact=max(abs(pm[B0]["value"]/base-B0/5.) for B0 in tb2.FIELDS),
        f_pass_independent_of_B0=max(abs(pm[B0]["f_pass"][s]/pm[5.]["f_pass"][s]-1) for B0 in tb2.FIELDS
                                     for s in SPECIES),
        f_star_independent_of_B0=max(abs(pm[B0]["fixed_point"]["f"]["value"]/pm[5.]["fixed_point"]["f"]["value"]-1)
                                     for B0 in tb2.FIELDS),
        life_5T_two_mesh_vs_t280=max(abs(a-b) for a, b in mesh5.values()),
        t283_regression=reg, hook=hook,
        sync_5T_0p8_MW=sync["5T"]["R_w0.8"], sync_within_82pm2=bool(abs(sync["5T"]["R_w0.8"]-82.) <= 2.),
        exit_outflow_balance=max(abs(v["exit"]["outflow_over_lambda_population"]-1) for v in life.values()),
        exit_min_flux_positive=all(v["exit"]["min_flux"] > 0 for v in life.values()))
    checks["passed"] = bool(checks["pump_bit_for_bit"] and checks["pump_5T_vs_t282"] < 1e-12
                            and checks["pump_ratio_exact"] < 1e-12 and checks["f_pass_independent_of_B0"] < 1e-12
                            and checks["life_5T_two_mesh_vs_t280"] == 0.
                            and reg["vs_t283_function_MW"] <= 1e-9 and reg["vs_t283_stored_MW"] <= 1e-9
                            and hook["abs_error"] < 1e-9 and checks["sync_within_82pm2"])
    t286 = ROOT/"findings/t286_paths.json"
    doc = dict(test="T-290", fields={f"{B0:g}T": ratios(B0) for B0 in tb2.FIELDS},
               pumps={f"{B0:g}T": v for B0, v in pm.items()}, lifetimes=life, synchrotron=sync,
               electron_corrections={k: {q: v for q, v in e.items() if not callable(v)} for k, e in ec.items()},
               rows=tab, checks=checks,
               t287_present=tb2.T287.exists(), t291_present=tb2.T291.exists(), t286_present=t286.exists(),
               cpu_seconds=sum(load(k)["seconds"] for k in keys()),
               notes=["Margins in MW at phi = 1 unless the case key says phi0; after40 is after the 40 MW, before40 "
                      "the total room before any support cost.",
                      "Pump: flat-cell part E (plug test at the barrier field) at every B0; lifetimes and alpha "
                      "masks at the 4.15 T peak (R_p = 4.15 / B0): mixed geometry.",
                      "Alpha retention at every field is the T-276 chi = 12, R_p 0.83 placeholder until T-291.",
                      "Lever rows at 3 and 4 T apply T-283's 5 T ratios multiplicatively (flagged).",
                      "Radial: chi that would consume the after-40 margin, T-248's chi = P/(2 pi L n kT) at "
                      "n = 5e19; chi_scaled_by_room_only is T-248's 0.483 m2/s times margin over its 875 MW room, "
                      "a factor 4 lower because T-248 used 2e20."],
               sources={p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in CODE+tb2.INPUTS if p.exists()})
    data_b = encode(door.clean(doc))
    for path in (OUT, BACKUP/OUT.name):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data_b)
        if digest(path.read_bytes()) != digest(data_b):
            raise ValueError(f"readback {path}")
    print(digest(data_b), json.dumps({k: v for k, v in checks.items() if k not in ("t283_regression", "hook")}),
          json.dumps(reg), json.dumps(hook), flush=True)
    return 0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("run", "score"))
    mode = parser.parse_args().mode
    return dict(run=run, score=score)[mode]()


if __name__ == "__main__":
    raise SystemExit(main())
