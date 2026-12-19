"""T-286. GPU path Monte Carlo cross-check of the direct fuel-ion lifetimes at the raised barriers (x = 5.25 to 7).

The T-279 kernel, sampler, tally, closed control and gate 1 (scripts/t279_paths.py, imported unchanged) with the
T-274 estimators (t274_ladder, imported). Loss set as T-279: lost when u^2 >= R_T k and u^2 >= x + R_p k, with
k = u_x^2 + u_y^2 (equality lost; at birth and after every step). Units: velocity in sqrt(2T/m), time in tau0.

Cases, R_T = 5, D and T: x = 5.25, 6, 7 at R_p = 0.3; x = 6, 7 at R_p = 0.83. Five levels 256 to 4096 steps per
tau0, window 16-32 tau0, headline tau = a + b sqrt(dt) (weighted, jackknife over batches). Batches of 65,536
paths; the batch count per case is sized for a relative SE per level near 0.5% (N lost in the window ~ 40,000).

Streams (new, collide with nothing in T-271/T-274 (< 300), T-276 (2,760,000 + 1000 family + batch, families 0-3)
or T-279 (2,790,000 to 2,803,001)): stream = 2,860,000 + 1000 family + 2 batch + species, seed = stream;
closed controls 2,860,000 + 1000 (10 + family) + species. Families 0-4 below; 2 batch + species < 1000.

Gates before production: gate 1 is T-279's (R_T = R_p = 5 on the T-271 streams at 256 and 512, all 128 units
equal T-274 bit for bit), run through t279_paths.solve and t279_paths.gate1. Gate 2 is the t = 0 removed fraction
of every new case (host FP64 birth test on the production seeds, the same at every level) against the T-277
quadrature, within 3 sigma, computed before any production unit runs.

Modes (Rule W launcher, GPU slot): run (gates, production, then score) | score.
"""
import argparse
import json
import math
import sys
from functools import lru_cache
from pathlib import Path
from time import monotonic

import numpy as np

from c17_batches import ROOT, MIRROR, commit, digest, encode
import t271_mirror as tm
import t274_ladder as tl
import t279_paths as t9

HERE = Path(__file__).resolve()
SCRIPTS = HERE.parent
CODE = [HERE, SCRIPTS/"t279_paths.py", SCRIPTS/"t271_paths.py", SCRIPTS/"t271_mirror.py",
        SCRIPTS/"t274_ladder.py", SCRIPTS/"t277_split.py", SCRIPTS/"c17_batches.py"]
T279 = ROOT/"findings/t279_paths.json"
T280 = ROOT/"findings/t280_reprice.json"
T283 = ROOT/"findings/t283_budget.json"
CACHE = ROOT/"logs/t286"
BACKUP = MIRROR/"t286"
OUT = ROOT/"findings/t286_paths.json"
STREAM0 = 2_860_000
SPECIES = tuple(tm.MASS)
RATES = tl.RATES
R_T = 5.
# name: (species, R_p, x, family, batches). Batches: N lost in 16-32 tau0 about 40,000 at the upper expected
# lifetime, plus about 10%: f = 16/tau, N16 = 40,000/f.
CASES = {"x5.25_rp0.3_D": ("D", .3, 5.25, 0, 32), "x5.25_rp0.3_T": ("T", .3, 5.25, 0, 32),
         "x6_rp0.3_D": ("D", .3, 6., 1, 48), "x6_rp0.3_T": ("T", .3, 6., 1, 40),
         "x7_rp0.3_D": ("D", .3, 7., 2, 160), "x7_rp0.3_T": ("T", .3, 7., 2, 120),
         "x6_rp0.83_D": ("D", .83, 6., 3, 72), "x6_rp0.83_T": ("T", .83, 6., 3, 56),
         "x7_rp0.83_D": ("D", .83, 7., 4, 224), "x7_rp0.83_T": ("T", .83, 7., 4, 176)}
# CPU comparison: tolerance and the t280_reprice.json lifetimes key. x = 7 comes from T-283 if it exists.
TOL = {(.3, 5.25): .03, (.3, 6.): .03, (.83, 6.): .05}
PREDICTION_X7 = {"D": (3100., 3800.), "T": (2400., 2900.)}


# ---------------------------------------------------------------- streams and units

def streams(case, batch):
    s, _, _, family, n = CASES[case]
    if not 0 <= batch < n:
        raise ValueError(batch)
    sp = SPECIES.index(s)
    return STREAM0+1000*family+2*batch+sp, STREAM0+1000*(10+family)+sp


def solve(key, check):
    if key.startswith("gate/"):
        return t9.solve(key, check)
    case, rate, batch = key.split("/")
    rate, batch = int(rate), int(batch)
    s, rp, x, _, _ = CASES[case]
    stream, cstream = streams(case, batch)
    closed = None
    if batch == 0:
        t9.tp.verify_rng("cuda:0")
        closed = t9.closed_control(s, R_T, rp, False, rate, cstream, cstream, check)
    hit, _ = t9.sample(s, R_T, rp, x, False, rate, stream, stream, check)
    return dict(t9.tally(hit, rate), closed=closed)


def case_keys(case):
    return [f"{case}/{rate}/{b}" for rate in RATES for b in range(CASES[case][4])]


def keys():
    out = t9.gate_keys()
    for rate in RATES:
        for c, spec in CASES.items():
            out += [f"{c}/{rate}/{b}" for b in range(spec[4])]
    return out


def code_hashes():
    return {p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in CODE}


def sealed():
    """T-271 code as T-271 scored it, and the T-279 kernel file as T-279 scored it."""
    tl.sealed()
    now = code_hashes()
    if json.loads(T279.read_bytes())["sources"]["scripts/t279_paths.py"] != now["scripts/t279_paths.py"]:
        raise ValueError("t279_paths.py changed since T-279 was scored")
    return now


@lru_cache(maxsize=None)
def compute_identity():
    """Hash of everything that decides a unit's numbers; analysis code here may change freely."""
    import inspect
    parts = [inspect.getsource(f) for f in (streams, solve)] + [repr(CASES), repr(STREAM0), repr(R_T)]
    h = code_hashes()
    parts += [h[k] for k in sorted(h) if not k.endswith("t286_paths.py")]
    return digest("\n".join(parts).encode())


def unit_file(key):
    return key.replace("/", "_")+".json"


def load(key):
    p = CACHE/unit_file(key)
    if not p.exists():
        return None
    r = json.loads(p.read_bytes())
    if r["key"] != key or r["compute"] != compute_identity():
        raise ValueError(f"stale unit {key}")
    return r


# ---------------------------------------------------------------- gate 2 (host, before production)

def birth_removed(case):
    """Initial removed count over all batches: the host FP64 birth test of t279_paths.sample on the same seeds."""
    s, rp, x, _, n = CASES[case]
    lost = 0
    for b in range(n):
        seed = streams(case, b)[0]
        v = np.random.default_rng(seed).standard_normal((tm.BATCH, 3))/np.sqrt(2.)
        lost += int(t9.lost_np(v, R_T, rp, x, False).sum())
    total = n*tm.BATCH
    ref = t9.removed_reference(R_T, rp, x, False)
    sigma = math.sqrt(ref*(1-ref)/total)
    p = lost/total
    return dict(removed_count=lost, paths=total, sampled=p, reference=ref, sigma=sigma,
                sigmas=abs(p-ref)/sigma, within_3sigma=bool(abs(p-ref) <= 3*sigma))


def gate2():
    return {c: birth_removed(c) for c in CASES}


# ---------------------------------------------------------------- running

def run():
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    if not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("D unavailable")
    sealed()
    todo = keys()
    rep = RunReporter(title="t286_paths", kind="generic", uses_gpu=True,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"t286_paths:{CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=todo, weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    try:
        g2 = None
        for key in todo:
            check()
            if g2 is None and not key.startswith("gate/"):
                # Gate 1 has passed for every gate unit (checked as each lands); now gate 2.
                rep.set_activity("gate 2: removed fraction at t = 0")
                g2 = gate2()
                bad = [c for c, r in g2.items() if not r["within_3sigma"]]
                data = encode(g2)
                commit(CACHE/"gate2.json", data)
                commit(BACKUP/"units"/"gate2.json", data)
                print("gate2", json.dumps({c: round(r["sigmas"], 3) for c, r in g2.items()}), flush=True)
                if bad:
                    raise ValueError(f"gate 2 failed: {bad}")
            r = load(key)
            if r is None:
                rep.unit_started("Units", key)
                rep.set_activity(key)
                t0 = monotonic()
                values = solve(key, check)
                r = dict(key=key, values=values, seconds=monotonic()-t0, code=code_hashes(),
                         compute=compute_identity())
                data = encode(r)
                commit(CACHE/unit_file(key), data)
                commit(BACKUP/"units"/unit_file(key), data)
                print(key, round(r["seconds"], 3), flush=True)
                rep.unit_done("Units", key)
            else:
                rep.unit_done("Units", key, already=True)
            t9.gate1(key, r["values"])
    except InterruptedError:
        rep.close(state="paused", message="Resume at first unfinished unit")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message=f"{len(todo)} units")
    return score()


# ---------------------------------------------------------------- analysis

def analyse_case(case, units):
    """units[rate] = list of per-batch values in batch order (t279_paths.analyse_case with a variable count)."""
    s, rp, x, _, n = CASES[case]
    rates = list(RATES)
    batches = [np.array([u["counts"] for u in units[r]]) for r in rates]
    rows, fits = tl.gpu_fits(rates, [b.sum(0) for b in batches])
    for name, se in tl.jackknife(rates, batches).items():
        fits[name]["se_jackknife"] = se
    levels = [dict(steps_per_tau0=r, h=1/r, lost_in_window=int(b.sum(0)[2]-b.sum(0)[4]), **row)
              for r, row, b in zip(rates, rows, batches)]
    free = tl.free_power([lv["h"] for lv in levels], [lv["lifetime"] for lv in levels],
                         [lv["se"] for lv in levels])
    total = n*tm.BATCH
    ref = t9.removed_reference(R_T, rp, x, False)
    sigma = math.sqrt(ref*(1-ref)/total)
    born = [int(b[:, 0].sum()) for b in batches]
    cone = [abs(1-c/total-ref)/sigma for c in born]
    conserve = all(np.array_equal(tm.BATCH-np.cumsum(u["exits"]), u["counts"]) for r in rates for u in units[r])
    closed = {str(r): units[r][0]["closed"] for r in rates}
    closed_ok = all(abs(c["second"]-1.5) <= .03 and abs(c["fourth"]-3.75) <= .17 for c in closed.values())
    head = fits[tl.HEADLINE]
    return dict(species=s, R_T=R_T, R_p=rp, x=x, batches=n, paths_per_level=total, levels=levels, fits=fits,
                free_power=free,
                headline=dict(fit=tl.HEADLINE, value=head["intercept"], se_jackknife=head["se_jackknife"],
                              se_formal=head["se"], chi2_per_dof=head["chi2_per_dof"]),
                removed=dict(sampled=1-born[0]/total, reference=ref, sigma=sigma,
                             same_at_every_level=bool(len(set(born)) == 1),
                             worst_sigmas_over_rates=float(max(cone)), within_3sigma=bool(max(cone) <= 3)),
                exit_conservation=bool(conserve), closed=closed, closed_passed=bool(closed_ok),
                max_relative_se=max(lv["relative_se"] for lv in levels),
                late_ratios=[lv["late_ratio"] for lv in levels],
                max_late_deviation=max(abs(lv["late_ratio"]-1) for lv in levels),
                monotone_in_dt=tl.monotone([lv["lifetime"] for lv in levels]))


def cpu_x7():
    """CPU lifetimes at x = 7 from T-283, if that file exists when scoring: {(R_p, species): value}."""
    if not T283.exists():
        return None, None
    doc = json.loads(T283.read_bytes())
    found = {}

    def walk(node, path):
        if isinstance(node, dict):
            for k, v in node.items():
                walk(v, path+(str(k),))
        elif isinstance(node, (int, float)) and path and path[-1] in ("value", "lifetime", "tau", "lifetime_tau0"):
            found["/".join(path)] = float(node)
    walk(doc, ())
    out = {}
    for p, v in found.items():
        for rp in (.3, .83):
            for s in SPECIES:
                if (("x7" in p or "x7.0000" in p) and f"Rp{rp}" in p.replace("_rp", "_Rp") and
                        (p.endswith(f"{s}/value") or f"/{s}/" in p)):
                    out.setdefault((rp, s), (p, v))
    src = {T283.relative_to(ROOT).as_posix(): digest(T283.read_bytes())}
    return ({f"{rp}/{s}": dict(key=k, value=v) for (rp, s), (k, v) in out.items()} or None), src


def compare(cases):
    lt = json.loads(T280.read_bytes())["lifetimes"]
    x7, x7src = cpu_x7()
    out = {}
    for c, r in cases.items():
        s, rp, x = r["species"], r["R_p"], r["x"]
        g, se = r["headline"]["value"], r["headline"]["se_jackknife"]
        row = dict(gpu=g, gpu_se=se)
        k = f"x{x:.4f}_Rp{rp}/{s}"
        if (rp, x) in TOL and k in lt:
            cpu = lt[k]
            row.update(cpu=cpu["value"], cpu_how=cpu["how"], cpu_meshes=cpu.get("meshes"),
                       tolerance=TOL[(rp, x)], gpu_over_cpu=g/cpu["value"]-1,
                       sigmas=(g-cpu["value"])/se, agree=bool(abs(g/cpu["value"]-1) <= TOL[(rp, x)]))
            if cpu.get("meshes"):
                fine = cpu["meshes"][-1]
                row.update(cpu_finest_mesh=fine, gpu_over_cpu_finest=g/fine-1)
            if cpu.get("two_mesh"):
                row.update(cpu_two_mesh=cpu["two_mesh"], gpu_over_cpu_two_mesh=g/cpu["two_mesh"]-1)
        elif x == 7.:
            if x7 and f"{rp}/{s}" in x7:
                v = x7[f"{rp}/{s}"]["value"]
                row.update(cpu=v, cpu_how=f"T-283 {x7[f'{rp}/{s}']['key']}", gpu_over_cpu=g/v-1,
                           sigmas=(g-v)/se)
            else:
                row.update(cpu=None, cpu_how="no CPU value at scoring")
            if rp == .3:
                lo, hi = PREDICTION_X7[s]
                row.update(prediction=[lo, hi], in_band=bool(lo <= g <= hi))
        out[c] = row
    return out, x7src


def score():
    hashes = code_hashes()
    units, seconds = {}, {}
    for key in keys():
        u = load(key)
        if u is None:
            raise ValueError(f"missing unit {key}")
        t9.gate1(key, u["values"])
        units[key] = u["values"]
        head = key.split("/")[0] if not key.startswith("gate/") else "gate"
        seconds[head] = seconds.get(head, 0.)+u["seconds"]
    g2 = json.loads((CACHE/"gate2.json").read_bytes())
    cases = {}
    for c, spec in CASES.items():
        per = {r: [units[f"{c}/{r}/{b}"] for b in range(spec[4])] for r in RATES}
        cases[c] = analyse_case(c, per)
        if g2[c]["removed_count"] != spec[4]*tm.BATCH-sum(u["counts"][0] for u in per[RATES[0]]):
            raise ValueError(f"gate 2 count differs from the device run: {c}")
    cmp, x7src = compare(cases)
    gate = dict(units=len(t9.gate_keys()), rates=list(t9.GATE_RATES),
                fields="counts, exits, updates and the closed control equal logs/t274/gpu per batch "
                       "(t279_paths.solve and t279_paths.gate1, imported)", passed=True)
    checks = dict(gate1=gate, gate2_removed_fraction=g2,
                  gate2_passed=all(r["within_3sigma"] for r in g2.values()),
                  removed_every_level=all(r["removed"]["within_3sigma"] and r["removed"]["same_at_every_level"]
                                          for r in cases.values()),
                  exit_conservation=all(r["exit_conservation"] for r in cases.values()),
                  closed_moments=all(r["closed_passed"] for r in cases.values()),
                  max_relative_se=max(r["max_relative_se"] for r in cases.values()),
                  max_late_deviation=max(r["max_late_deviation"] for r in cases.values()))
    src = dict(hashes, **{p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in (T279, T280)})
    if x7src:
        src.update(x7src)
    import warp as wp
    doc = dict(test="T-286",
               loss_set="u^2 >= R_T k and u^2 >= x + R_p k (k = u_x^2 + u_y^2), R_T = 5; equality lost; "
                        "tested at birth and after every step",
               streams=dict(new=f"{STREAM0} + 1000 family + 2 batch + species, seed = stream",
                            closed=f"{STREAM0} + 1000 (10 + family) + species",
                            families={c: v[3] for c, v in CASES.items()},
                            gate="T-271 streams 2 batch + species, seed 271000 + stream"),
               paths=dict(per_batch=tm.BATCH, batches={c: v[4] for c, v in CASES.items()},
                          window="16-32 tau0", times=list(tm.TIMES), rates=list(RATES)),
               checks=checks, comparison=cmp, cases=cases, wall_seconds=seconds,
               gpu_seconds_total=sum(seconds.values()),
               device=wp.get_device("cuda:0").name, warp=wp.__version__,
               notes=["Lifetime 16/ln[N(16)/N(32)] in tau0; relative_se (tau/16) sqrt(1/N32 - 1/N16); headline "
                      "tau = a + b sqrt(h), h = 1/steps per tau0, weighted fit over the five levels, error by "
                      "jackknife over the batches of the case (t274_ladder, imported).",
                      "late_ratio is the 24-32 tau0 lifetime over the 16-32 tau0 lifetime at the same level.",
                      "CPU values: findings/t280_reprice.json lifetimes (T-278 three meshes at x = 5.25; three "
                      "meshes with 448 x 640 at x = 6, R_p = 0.3; two meshes at R_p = 0.83); x = 7 from "
                      "findings/t283_budget.json only if it existed at scoring.",
                      "Removed fraction at t = 0 is the same at every level (seeds do not depend on the level)."],
               sources=src)
    data = encode(doc)
    for path in (OUT, BACKUP/OUT.name):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        if digest(path.read_bytes()) != digest(data):
            raise ValueError(f"readback {path}")
    print(digest(data), json.dumps({k: v for k, v in checks.items() if isinstance(v, bool)}), flush=True)
    for c, r in cmp.items():
        print(c, round(r["gpu"], 2), "+-", round(r["gpu_se"], 2), "CPU", r.get("cpu"),
              f"{100*r['gpu_over_cpu']:+.2f}%" if r.get("gpu_over_cpu") is not None else "", flush=True)
    return 0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("run", "score"))
    return run() if parser.parse_args().mode == "run" else score()


if __name__ == "__main__":
    raise SystemExit(main())
