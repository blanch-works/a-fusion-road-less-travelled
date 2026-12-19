"""T-274. Resolution ladder for the T-271 mirror ion escape (R = 5, x = 113/30).

Reuses the sealed T-271 code: GPU units are t271_paths.solve at more step rates, CPU units are
t271_mirror.solve_cpu with this ladder set as t271_mirror.MESH at run time. Nothing is copied.

Modes (each through the Rule W launcher, one at a time per slot):
  gpu            5 step rates, 256 and 512 first and gated on the T-271 per-batch counts
  cpu L [L ...]  finite-volume levels by index into LADDER; 0 and 1 gated on T-271 survival
  score          fits, extrapolations and repricing -> findings/t274_ladder.json and D mirror
"""
import argparse
import json
import math
import sys
from pathlib import Path
from time import monotonic

import numpy as np

from c17_batches import ROOT, MIRROR, commit, digest, encode
import t271_mirror as tm

HERE = Path(__file__).resolve()
SCRIPTS = HERE.parent
CODE = [HERE, SCRIPTS/"t271_mirror.py", SCRIPTS/"t271_paths.py", SCRIPTS/"c17_batches.py"]
INPUTS = [ROOT/"findings/t249_density.json", ROOT/"findings/t271_cpu.json", ROOT/"findings/t271_gpu.json"]
RATES = (256, 512, 1024, 2048, 4096)
LADDER = ((112, 160, 5, 8), (224, 320, 5, 16), (448, 640, 5, 32), (896, 1280, 5, 64))
GATED = {"gpu": (256, 512), "cpu": (0, 1)}
CACHE = ROOT/"logs/t274"
BACKUP = MIRROR/"t274"
OUT = ROOT/"findings/t274_ladder.json"
SPECIES = tuple(tm.MASS)


# ---------------------------------------------------------------- analysis (pure)

GATE = dict(cone=.0003, relative_se=.01, late=.05, methods=.05)
# name: (powers of h = 1/steps per tau0, fit the rate 1/tau instead of tau, drop the 256 level)
GPU_FITS = {"sqrt_h": ((0, .5), False, False),
            "sqrt_h_without_256": ((0, .5), False, True),
            "sqrt_h_plus_h": ((0, .5, 1), False, False),
            "h": ((0, 1), False, False),
            "sqrt_h_on_rate": ((0, .5), True, False)}
HEADLINE = "sqrt_h"


def gpu_level(counts):
    """counts = alive at 0, 8, 16, 24, 32 tau0 (T-271 layout).
    (tau/16) sqrt(1/N32 - 1/N16) is the RELATIVE standard error of tau; sigma_tau = tau times it."""
    c = np.asarray(counts, dtype=float)
    y = c[1:]/c[0]
    tau = tm.lifetime(y)
    root = math.sqrt(1/c[4]-1/c[2])
    return dict(survival=y.tolist(), lifetime=tau, relative_se=tau/16*root, se=tau*tau/16*root,
                rate=math.log(c[2]/c[4])/16, rate_se=root/16,
                late_ratio=8/math.log(y[2]/y[3])/tau)


def cpu_level(survival):
    y = list(survival)
    tau = tm.lifetime(y)
    return dict(survival=y, lifetime=tau, late_ratio=8/math.log(y[2]/y[3])/tau)


def wls(h, y, sigma, powers):
    """Weighted least squares y = sum_k beta_k h^p_k; beta_0 (p = 0) is the h -> 0 intercept."""
    h, y, w = np.asarray(h, float), np.asarray(y, float), 1/np.asarray(sigma, float)**2
    A = np.column_stack([h**p for p in powers])
    cov = np.linalg.inv(A.T @ (A*w[:, None]))
    beta = cov @ (A.T @ (w*y))
    chi2 = float(np.sum(w*(y-A @ beta)**2))
    dof = len(y)-len(powers)
    return dict(powers=list(powers), coefficients=beta.tolist(), intercept=float(beta[0]),
                se=float(math.sqrt(cov[0, 0])), chi2=chi2, dof=dof,
                chi2_per_dof=chi2/dof if dof > 0 else None)


def gpu_fits(rates, pooled):
    """All GPU estimators from pooled counts per level. Levels treated as independent."""
    rows = [gpu_level(c) for c in pooled]
    h = 1/np.asarray(rates, float)
    out = {}
    for name, (powers, on_rate, drop) in GPU_FITS.items():
        k = slice(1, None) if drop else slice(None)
        if on_rate:
            f = wls(h[k], [r["rate"] for r in rows][k], [r["rate_se"] for r in rows][k], powers)
            lam, se = f["intercept"], f["se"]
            f.update(rate_intercept=lam, rate_intercept_se=se, intercept=1/lam, se=se/lam**2)
        else:
            f = wls(h[k], [r["lifetime"] for r in rows][k], [r["se"] for r in rows][k], powers)
        out[name] = f
    return rows, out


def jackknife(rates, batches):
    """batches[level] has shape (n, 5) with the same batch index order in every level. Delete one
    batch index from all levels, re-pool, refit; variance = (n-1)/n sum (a_j - mean)^2."""
    b = [np.asarray(x, float) for x in batches]
    n = b[0].shape[0]
    total = [x.sum(0) for x in b]
    reps = [gpu_fits(rates, [t-x[j] for t, x in zip(total, b)])[1] for j in range(n)]
    out = {}
    for name in GPU_FITS:
        a = np.array([r[name]["intercept"] for r in reps])
        out[name] = float(math.sqrt((n-1)/n*np.sum((a-a.mean())**2)))
    return out


def free_power(h, y, sigma):
    """y = a + b h^p, all three free. Diagnostic only."""
    from scipy.optimize import least_squares
    h, y, s = (np.asarray(v, float) for v in (h, y, sigma))
    start = wls(h, y, s, (0, .5))
    fit = least_squares(lambda q: (y-q[0]-q[1]*h**q[2])/s,
                        [start["intercept"], start["coefficients"][1], .5], method="lm")
    JTJ = fit.jac.T @ fit.jac
    try:
        se = np.sqrt(np.diag(np.linalg.inv(JTJ)))
    except np.linalg.LinAlgError:
        se = np.full(3, np.inf)
    a, b, p = (float(v) for v in fit.x)
    dof = len(y)-3
    chi2 = float(np.sum(fit.fun**2))
    ok = bool(fit.success and dof > 0 and np.all(np.isfinite(se)) and .05 < p < 3 and se[2] < .5*p)
    return dict(intercept=a, slope=b, power=p, se=float(se[0]), se_power=float(se[2]), chi2=chi2,
                dof=dof, chi2_per_dof=chi2/dof if dof > 0 else None,
                condition=float(np.linalg.cond(JTJ)), well_conditioned=ok)


def cpu_extrapolation(f, ratio=2.):
    """Headline: first order from the finest adjacent pair. Free-order Richardson only as a check,
    and only when the differences shrink and the observed order lies in (0.5, 2.5)."""
    c, m, fine = (float(v) for v in f[-3:])
    d1, d2 = c-m, m-fine
    order = math.log(d1/d2)/math.log(ratio) if d1*d2 > 0 else None
    valid = bool(order is not None and abs(d2) < abs(d1) and .5 < order < 2.5)
    return dict(headline=fine+(fine-m)/(ratio-1), previous_pair=m+(m-c)/(ratio-1),
                observed_order=order, richardson_valid=valid,
                richardson_check=fine+(fine-m)/(ratio**order-1) if valid else None)


def monotone(v):
    return bool(all(a > b for a, b in zip(v, v[1:])))


def analyse(gpu, cpu, cohen):
    """gpu[s] = [(rate, per-batch counts n x 5)], cpu[s] = [(mesh, survival)], cohen[s] in tau0."""
    out = {}
    for s in cohen:
        rates = [r for r, _ in gpu[s]]
        batches = [np.asarray(b) for _, b in gpu[s]]
        rows, fits = gpu_fits(rates, [b.sum(0) for b in batches])
        for name, se in jackknife(rates, batches).items():
            fits[name]["se_jackknife"] = se
        g = [dict(steps_per_tau0=r, h=1/r, **row) for r, row in zip(rates, rows)]
        f = [dict(mesh=list(m), **cpu_level(y)) for m, y in cpu[s]]
        free = free_power([row["h"] for row in g], [row["lifetime"] for row in g],
                          [row["se"] for row in g])
        ext = cpu_extrapolation([row["lifetime"] for row in f]) if len(f) >= 3 else None
        head = fits[HEADLINE]
        cpu_head = None if ext is None else ext["headline"]
        over = {f"gpu_{k}": v["intercept"]/cohen[s] for k, v in fits.items()}
        over["gpu_free_power"] = free["intercept"]/cohen[s]
        if ext:
            over.update({f"cpu_{k}": ext[k]/cohen[s] for k in ("headline", "previous_pair",
                                                                "richardson_check")
                         if ext[k] is not None})
        out[s] = dict(gpu=g, cpu=f, cohen=cohen[s], gpu_fits=fits, gpu_free_power=free,
                      gpu_headline=dict(fit=HEADLINE, value=head["intercept"],
                                        se_jackknife=head["se_jackknife"], se_formal=head["se"]),
                      cpu_extrapolation=ext, cpu_headline=cpu_head, over_cohen=over,
                      gpu_minus_cpu=None if cpu_head is None else head["intercept"]/cpu_head-1,
                      monotone_in_resolution=dict(gpu=monotone([r["lifetime"] for r in g]),
                                                  cpu=monotone([r["lifetime"] for r in f])))
    return out


# ---------------------------------------------------------------- units and running

def code_hashes():
    return {p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in CODE}


def sealed():
    """The imported T-271 compute code must be the code that produced the T-271 outputs."""
    doc = json.loads((ROOT/"findings/t271_score.json").read_bytes())["sources"]
    now = code_hashes()
    for k in ("scripts/t271_mirror.py", "scripts/t271_paths.py", "scripts/c17_batches.py"):
        if doc[k] != now[k]:
            raise ValueError(f"T-271 code changed: {k}")
    return now


def unit_key(label, level, batch=None):
    return f"{label}_{level}" if batch is None else f"{label}_{level}_{batch}"


def store(kind, key, values, seconds):
    data = encode(dict(key=key, values=values, seconds=seconds, code=code_hashes()))
    for base in (CACHE/kind, BACKUP/"units"/kind):
        commit(base/(key+".json"), data)


def load(kind, key):
    p = CACHE/kind/(key+".json")
    if not p.exists():
        return None
    r = json.loads(p.read_bytes())
    if r["key"] != key:
        raise ValueError(key)
    for name in ("scripts/t271_mirror.py", "scripts/t271_paths.py", "scripts/c17_batches.py"):
        if r["code"][name] != code_hashes()[name]:
            raise ValueError(f"stale unit {key}")
    return r


def run(kind, keys, solve, gate):
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    if not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("D unavailable")
    rep = RunReporter(title=f"t274_{kind}", kind="generic", uses_gpu=kind == "gpu",
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"t274_{kind}:{' '.join(sys.argv[1:])}", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=keys, weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    try:
        for key in keys:
            check()
            r = load(kind, key)
            if r is None:
                rep.unit_started("Units", key)
                rep.set_activity(key)
                t0 = monotonic()
                values = solve(key, check)
                seconds = monotonic()-t0
                store(kind, key, values, seconds)
                print(key, round(seconds, 3), flush=True)
                rep.unit_done("Units", key)
            else:
                values = r["values"]
                rep.unit_done("Units", key, already=True)
            gate(key, values)
    except InterruptedError:
        rep.close(state="paused", message="Resume at first unfinished unit")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message=f"{len(keys)} units")
    return 0


def run_gpu():
    import warp as wp
    import t271_paths as tp
    ref = json.loads((ROOT/"findings/t271_gpu.json").read_bytes())["rows"]
    keys = [unit_key(a, rate, b) for rate in RATES for b in range(tm.COUNT) for a in tm.CASES]
    mismatch = {}

    def gate(key, values):
        rate = int(key.rsplit("_", 2)[1])
        if rate not in GATED["gpu"]:
            return
        old = ref[key]
        if values["counts"] != old["counts"]:
            raise ValueError(f"regression gate: {key} counts {values['counts']} != {old['counts']}")
        for f in ("exits", "updates", "closed"):
            if values[f] != old[f]:
                mismatch.setdefault(key, []).append(f)
    code = run("gpu", keys, tp.solve, gate)
    if code == 0:
        meta = dict(device=wp.get_device("cuda:0").name, warp=wp.__version__,
                    extra_field_mismatches=mismatch, gate="per-batch counts at 256 and 512 equal T-271")
        data = encode(meta)
        p = CACHE/"gpu_meta.json"
        p.write_bytes(data)
        (BACKUP/"units").mkdir(parents=True, exist_ok=True)
        (BACKUP/"units"/"gpu_meta.json").write_bytes(data)
    return code


def run_cpu(levels):
    if any(not 0 <= i < len(LADDER) for i in levels):
        raise ValueError("level")
    if 3 in levels:
        third = [load("cpu", unit_key(a, 2)) for a in tm.CASES]
        if any(r is None for r in third) or max(r["seconds"] for r in third) >= 150:
            raise ValueError("level 3 needs level 2 under 150 s per solve")
    tm.MESH = LADDER
    ref = json.loads((ROOT/"findings/t271_cpu.json").read_bytes())["rows"]
    keys = [unit_key(a, i) for i in levels for a in tm.CASES]

    def gate(key, values):
        if int(key.rsplit("_", 1)[1]) not in GATED["cpu"]:
            return
        old = ref[key]
        d = max(abs(a-b) for a, b in zip(values["survival"]+[values["initial_loss"]],
                                         old["survival"]+[old["initial_loss"]]))
        if d > 1e-12:
            raise ValueError(f"regression gate: {key} differs from T-271 by {d}")
    return run("cpu", keys, tm.solve_cpu, gate)


def zero_crossings(lo=.2, hi=3.):
    """Common multiplier on both direct ion lifetimes at which each T-249 margin crosses zero."""
    from scipy.optimize import brentq
    def at(f):
        return tm.reprice(dict.fromkeys(SPECIES, f))
    out = {}
    for k in at(1.):
        g = lambda f: at(f)[k]
        out[k] = brentq(g, lo, hi, xtol=1e-6) if g(lo)*g(hi) < 0 else None
    return out


def score():
    hashes = sealed()
    gpu, cpu, closed, wall, gates = {}, {}, {}, dict(gpu={}, cpu={}), {}
    for label, case in tm.CASES.items():
        s = case[0]
        loss = tm.initial_loss(*case[1:])
        gpu[s], cpu[s] = [], []
        gate = gates[s] = dict(exit_conservation=True, cone_gpu=[], cone_cpu=[], closed_moments={})
        for rate in RATES:
            units = [load("gpu", unit_key(label, rate, b)) for b in range(tm.COUNT)]
            if any(u is None for u in units):
                raise ValueError(f"missing GPU units at {rate}")
            per = np.array([u["values"]["counts"] for u in units])
            gate["exit_conservation"] &= all(
                np.array_equal(tm.BATCH-np.cumsum(u["values"]["exits"]), u["values"]["counts"])
                for u in units)
            gate["cone_gpu"].append(abs(1-per[:, 0].sum()/(tm.COUNT*tm.BATCH)-loss))
            c = units[0]["values"]["closed"]
            gate["closed_moments"][str(rate)] = dict(c, passed=bool(
                abs(c["second"]-1.5) <= .03 and abs(c["fourth"]-3.75) <= .17))
            gpu[s].append((rate, per.tolist()))
            wall["gpu"].setdefault(str(rate), {})[s] = sum(u["seconds"] for u in units)
        for i, mesh in enumerate(LADDER):
            u = load("cpu", unit_key(label, i))
            if u is None:
                continue
            gate["cone_cpu"].append(abs(u["values"]["initial_loss"]-loss))
            cpu[s].append((mesh, u["values"]["survival"]))
            wall["cpu"].setdefault(f"{mesh[0]}x{mesh[1]}/{mesh[3]}", {})[s] = u["seconds"]
    cohen = {case[0]: tm.cohen(*case) for case in tm.CASES.values()}
    checks = analyse(gpu, cpu, cohen)
    for s, gate in gates.items():
        r = checks[s]
        late = [abs(x["late_ratio"]-1) for x in r["gpu"]+r["cpu"]]
        gate.update(cone_passed=bool(max(gate["cone_gpu"]+gate["cone_cpu"]) <= GATE["cone"]),
                    closed_passed=all(c["passed"] for c in gate["closed_moments"].values()),
                    monotone_survival=True,  # t271_mirror.lifetime refuses non-monotone survival
                    max_relative_se=max(x["relative_se"] for x in r["gpu"]),
                    max_late_deviation=max(late), late_passed=bool(max(late) <= GATE["late"]),
                    headline_gpu_minus_cpu=r["gpu_minus_cpu"],
                    methods_passed=bool(r["gpu_minus_cpu"] is not None
                    and abs(r["gpu_minus_cpu"]) <= GATE["methods"]))
        gate["relative_se_passed"] = bool(gate["max_relative_se"] <= GATE["relative_se"])
        gate["exit_conservation"] = bool(gate["exit_conservation"])
    prices = {}
    for name, pick in dict(gpu_headline=lambda r: r["gpu_headline"]["value"],
                           cpu_headline=lambda r: r["cpu_headline"]).items():
        if all(pick(r) is not None for r in checks.values()):
            mult = {s: pick(r)/r["cohen"] for s, r in checks.items()}
            prices[name] = dict(multipliers=mult, after40_MW=tm.reprice(mult))
    meta = json.loads((CACHE/"gpu_meta.json").read_bytes())
    doc = dict(name="t274_ladder", case=dict(R=5., x=113/30, times_tau0=list(tm.TIMES),
                                            batches=tm.COUNT, paths_per_batch=tm.BATCH),
               checks=checks, gates=gates, gate_limits=GATE, reprice=prices,
               zero_crossing_common_multiplier=zero_crossings(), wall_seconds=wall,
               device=meta["device"], warp=meta["warp"], gpu_regression=meta,
               notes=["GPU levels share Maxwellian start samples but draw different kicks "
                      "(rate is a Philox counter word); the fits treat levels as independent, the "
                      "jackknife over the 32 paired batch indices carries the shared-start correlation.",
                      "GPU headline: tau = a + b sqrt(h), h = 1/steps per tau0, all five levels; "
                      "other fits are diagnostics. CPU headline: 2 tau_fine - tau_mid.",
                      "relative_se = (tau/16) sqrt(1/N32 - 1/N16); se = tau times relative_se.",
                      "Lifetime estimator 16/ln[N(16)/N(32)] in tau0; late_ratio = 8/ln[N(24)/N(32)] over it.",
                      "reprice after40_MW: T-249 margins in MW after the 40 MW allowance."],
               sources=dict(hashes, **{p.relative_to(ROOT).as_posix(): digest(p.read_bytes())
                                       for p in INPUTS}))
    data = encode(doc)
    for path in (OUT, BACKUP/OUT.name):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        if digest(path.read_bytes()) != digest(data):
            raise ValueError(f"readback {path}")
    print(digest(data))
    return 0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("gpu", "cpu", "score"))
    parser.add_argument("levels", nargs="*", type=int)
    args = parser.parse_args()
    sealed()
    if args.mode == "gpu":
        return run_gpu()
    if args.mode == "cpu":
        return run_cpu(args.levels)
    return score()


if __name__ == "__main__":
    raise SystemExit(main())
