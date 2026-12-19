"""T-390. One cumulative, Erlang-distributed dwell threshold per alpha.

Rule W launcher, --self-reporting. Fit and predict on CPU before any blind trace.
Clocks use seconds, energies keV, CDFs fractions, reported energy costs points.
"""
import argparse
from io import BytesIO
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import time

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import gammainccinv

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
from c17_batches import ROOT, MIRROR, commit, digest, encode, sources, checked  # noqa: E402
import t385_straight_throat_rate as rate  # noqa: E402
from t385_straight_throat_rate import audit, throat, read, require  # noqa: E402
import t307_calibrate as cal  # noqa: E402

OUT = ROOT/"findings/t390_straight_throat_dwell.json"
CACHE, BACKUP = ROOT/"logs/t390", MIRROR/"t390"
PLAN = "45f9b8d30dac229b7900cd57ac62687088ebf205"
SHAPES = (2, 3, 4)
MESH = .005
BLIND_E, BLIND_H, STREAM = 2000, .00175, 3_900_000
BLIND_TIMES = rate.FRACTIONS*BLIND_H
BIRTHS = throat.CACHE/"births/bc15_b0_n65536.npz"


def thresholds(shape, theta):
    """T-311 survival uniform, inverted once for each particle."""
    x = gammainccinv(shape, np.exp(-np.asarray(theta)))
    require(np.all(np.isfinite(x) & (x > 0)), "invalid threshold")
    return x


class Dwell:
    """Loss CDF by T-385's inverse Laplace contour, extended to m stages.

    For z on the contour, q = nu*t and D = kappa*t*Iband, solve
      (z I - q L + D) f_j = D f_(j-1),   f_0 = 1/z.
    f_j is the transform of loss with j Erlang phases remaining. All phases
    stop off-band. There the RHS vanishes, so eliminating the exterior once
    also gives the factors to recover f_j for ordinary starts. No pitch cut.
    """

    def __init__(self, up, down, inside, cells, nu, times, check=lambda: None, refine=1):
        n, m = up.shape
        idx = np.flatnonzero(inside)
        require(len(idx) > 0 and np.all(np.diff(idx) == 1), "one contiguous band required")
        require(np.all((cells >= 0) & (cells < m)) and np.all(nu >= 0) and np.all(times >= 0)
                and not np.any(down[:, 0]) and not np.any(up[:, -1]), "invalid chain")
        lo, hi = idx[0], idx[-1]
        du = .125/refine
        w = 1+1j*(np.arange(22*refine)+.5)*du
        z = 6*w*w
        self.weights = (12*du/np.pi)*w*np.exp(z)/z
        self.times = times[None, :, None]
        q = nu[:, None, None]*self.times
        self.pick = (np.clip(cells, lo, hi)-lo, np.arange(n))
        self.check = check
        # Each exterior row gives f_i = ratio_i f_(next towards band).
        # Keep the product only from the requested starting cell inwards.
        self.factor = np.ones((n, len(times), len(z)), complex)

        def eliminate(indices, forward, back, left):
            ratio = 0.
            for i in indices:
                if i % 64 == 0:
                    check()
                a = q*forward[:, i, None, None]
                b = q*back[:, i, None, None]
                ratio = a/(z+a+b*(1-ratio))
                take = cells <= i if left else cells >= i
                if take.any():
                    self.factor[take] *= ratio[take]
            return ratio

        left = eliminate(range(lo), up, down, True)
        right = eliminate(range(m-1, hi, -1), down, up, False)
        self.a = q*up[:, idx].T[:, :, None, None]
        self.b = q*down[:, idx].T[:, :, None, None]
        self.diag = z+self.a+self.b
        self.diag[0] -= self.b[0]*left
        self.diag[-1] -= self.a[-1]*right

    def loss(self, shape, kappa):
        """Batched Thomas solves. Factor the band once for all phases."""
        self.check()
        require(shape >= 1 and kappa >= 0., "invalid dwell law")
        D = kappa*self.times
        inv = self.diag+D
        inv[0] = 1/inv[0]
        for j in range(1, len(inv)):
            inv[j] = 1/(inv[j]-self.b[j]*self.a[j-1]*inv[j-1])
        x = np.ones_like(inv)  # 1/z already in weights
        for _ in range(shape):
            x[0] *= D*inv[0]
            for j in range(1, len(inv)):
                x[j] = (D*x[j]+self.b[j]*x[j-1])*inv[j]
            for j in range(len(inv)-2, -1, -1):
                x[j] += inv[j]*self.a[j]*x[j+1]
        p = (x[self.pick]*self.factor*self.weights).real.sum(axis=-1)
        require(np.all((p >= -1e-8) & (p <= 1+1e-8)) and np.all(np.diff(p, axis=1) >= -1e-8),
                "invalid cumulative loss")
        return np.maximum.accumulate(np.clip(p, 0., 1.), axis=1)


def calibrate(grid, data, check):
    starts, names, wall, times, peak = data
    fit, _ = rate.split_pairs(names)
    solver = Dwell(*rate.model(grid, starts[fit], peak), times, check)
    candidates = {}
    for shape in SHAPES:
        def objective(log_rate):
            return rate.nll(1-solver.loss(shape, math.exp(log_rate)), wall[fit], times)

        res = minimize_scalar(objective, method="bounded", bounds=(0., math.log(1e5)),
                              options=dict(xatol=1e-5, maxiter=32))
        require(res.success and .001 < res.x < math.log(1e5)-.001, "scale at search boundary")
        kappa = math.exp(res.x)
        candidates[str(shape)] = dict(kappa_s=kappa, mean_dwell_ms=1000*shape/kappa,
                                      nll=float(res.fun), evaluations=int(res.nfev))
    return dict(candidates=candidates, pairs=len(fit), losses=int(np.sum(wall[fit] <= times[-1])),
                horizon_ms=1000*float(times[-1]), nu_pk=peak)


def choose(fit):
    scores = {str(m): sum(fit[str(e)]["candidates"][str(m)]["nll"] for e in rate.ENERGIES)
              for m in SHAPES}
    m = min(SHAPES, key=lambda k: scores[str(k)])
    scales = {e: r["candidates"][str(m)]["kappa_s"] for e, r in fit.items()}
    k0, gamma = throat.hazard_fit(*(scales[str(e)] for e in rate.ENERGIES))
    return dict(shape=m, pooled_nll=scores, kappa_s=scales, gamma=gamma,
                kappa_blind_s=k0*(BLIND_E/throat.E_REF)**gamma)


def predictions(tables, starts, peak, times, shape, kappa, check):
    return [Dwell(*rate.model(tables[level], starts, peak), times, check).loss(shape, kappa)
            for level in (2, 4)]


def compare(p2, p4, wall, times, near, blind=False):
    rows = rate.comparison(p2, p4, wall, times, near)
    for j, row in enumerate(rows):
        row["limit_se"] = 2.5 if blind and j == len(rows)-1 else rate.LIMIT
        row["passed"] = abs(row["diff"]) <= row["limit_se"]*row["gate_se"]
        row["mesh_passed"] = abs(row["mesh_shift"]) <= MESH
    return rows


def validate(tables, data, law, e, check):
    starts, names, wall, times, peak = data
    _, groups = rate.split_pairs(names)
    result = {}
    for name, idx in groups.items():
        pred = predictions(tables, starts[idx], peak, times, law["shape"], law["kappa_s"][e], check)
        result[name] = compare(*pred, wall[idx], times, name in rate.NEAR)
    return result


def score(validation):
    gates = rate.score(validation)
    rows = [row for values in validation.values() for group in values.values() for row in group]
    require(len(rows) == 40, "missing stage 1 comparison")
    return dict(gates=gates, passed=all(gates.values()),
                max_mesh_points=100*max(abs(row["mesh_shift"]) for row in rows))


def forecast(tables, law, check):
    with np.load(audit.STARTS) as z:
        starts, labels = z["S"], z["labels"]
    peak = cal.nu_pk(BLIND_E)
    sides = {}
    for name in rate.NEAR:
        subset = starts[labels == name]
        require(len(subset) == 256, "blind roster")
        p2, p4 = predictions(tables, subset, peak, BLIND_TIMES, law["shape"], law["kappa_blind_s"], check)
        cdf = p4.mean(axis=0)
        sides[name] = dict(pairs=len(subset), cdf_4=cdf.tolist(), cdf_2=p2.mean(axis=0).tolist(),
                           first_bins_and_survival=np.diff(np.r_[0., cdf, 1.]).tolist(),
                           per_start_4=p4.tolist(), per_start_2=p2.tolist())
    return dict(energy_keV=BLIND_E, times_ms=(BLIND_TIMES*1000).tolist(), stream=STREAM, nu_pk=peak,
                sides=sides, starts_sha256=digest(audit.STARTS.read_bytes()))


def stage_one(tables, unit, check, prior, ident):
    data = {str(e): rate.archived_data(e) for e in rate.ENERGIES}
    fit = {e: unit("fit_"+e, lambda: calibrate(tables[4], deck, check)) for e, deck in data.items()}
    law = choose(fit)
    print("Selected on evens", law, flush=True)
    validation = {e: unit("check_"+e, lambda: validate(tables, deck, law, e, check))
                  for e, deck in data.items()}
    summary = score(validation)
    print(summary, flush=True)
    pred = unit("prediction", lambda: forecast(tables, law, check)) if summary["passed"] else None
    return dict(calibration=fit, law=law, validation=validation, **summary, prediction=pred,
                verdict="ready for blind check" if pred else "unresolved, stop at stage 1")


def predecessor(stage, after):
    """Use only the preceding result already on the local backup branch."""
    if stage == "fit":
        require(after is None, "fit takes no predecessor")
        return {}
    require(re.fullmatch("[0-9a-f]{40}", after or ""), "provide the full preceding commit")

    def git(*args):
        return subprocess.check_output(["git", *args], cwd=ROOT,
                                       creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))

    git("merge-base", "--is-ancestor", after, "origin/main")
    raw = git("show", after+":"+OUT.relative_to(ROOT).as_posix())
    doc = json.loads(raw)
    prev = "fit" if stage == "blind" else "blind"
    require(doc["stage"] == prev and doc[prev]["passed"] and doc["plan_commit"] == PLAN,
            "preceding stage has not passed")
    require(doc["fit"]["passed"] and doc["fit"]["prediction"], "missing blind forecast")
    require(doc[prev]["sources"] == inputs(), "code or deck changed after prediction")
    require(OUT.read_bytes() == raw, "working result differs from committed predecessor")
    return doc


def replace_checked(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".part")
    tmp.write_bytes(data)
    tmp.replace(path)
    require(path.read_bytes() == data, "readback failed: "+str(path))


def snapshot(rel, ident, done, seconds, state):
    buf = BytesIO()
    np.savez(buf, identity=ident, done=done, seconds=seconds,
             **{key: value.numpy() for key, value in state.items()})
    for root in (CACHE, BACKUP):
        replace_checked(root/rel, buf.getvalue())


def resume(rel, ident, state):
    import warp as wp
    if not (CACHE/rel).exists():
        return 0, 0.
    with np.load(CACHE/rel) as z:
        require(str(z["identity"]) == ident, "stale GPU state")
        for key, value in state.items():
            state[key] = wp.array(np.ascontiguousarray(z[key]), dtype=value.dtype, device=throat.DEVICE)
        return int(z["done"]), float(z["seconds"])


def init_gpu():
    import warp as wp
    wp.init()
    throat.verify_rng(throat.DEVICE)


def trace(pred, ident, check):
    """Unchanged T-347 run_tracers deck, one energy via T-293 Tracer.advance."""
    t0 = time.monotonic()
    require(pred["starts_sha256"] == digest(audit.STARTS.read_bytes())
            and pred["stream"] == STREAM and pred["nu_pk"] == cal.nu_pk(BLIND_E)
            and np.array_equal(pred["times_ms"], 1000*BLIND_TIMES), "blind deck changed")
    init_gpu()
    p = throat.profile(15.)
    table = throat.throat_table(p)
    with np.load(audit.STARTS) as z:
        S, labels = z["S"], z["labels"]
    sp = cal.species_at(BLIND_E)
    starts = throat.t93.paired_states(table, sp, S)
    tr = throat.t93.Tracer(table, sp, starts, a=throat.A, Ea=0., dt_m=throat.TR_DT_M,
                           nu_on=True, nu_mode=0, nu_pk=sp["nu_pk"], stream=STREAM)
    total = math.ceil(BLIND_H/tr.dt)
    state = {k: getattr(tr, k) for k in
             ("st", "tt", "status", "ev", "cnt", "kick", "conn", "snap", "snapk", "lim")}
    rel = Path("blind")/ident/"trace.npz"
    tr.steps, spent = resume(rel, ident, state)
    for key, value in state.items():
        setattr(tr, key, value)

    def guard():
        if spent+time.monotonic()-t0 >= 1795.:
            raise TimeoutError("blind GPU cap")
        check()

    try:
        while tr.steps < total:
            guard()
            tr.advance(min(total-tr.steps, 32768), check=guard)
            snapshot(rel, ident, tr.steps, spent+time.monotonic()-t0, state)
    except (InterruptedError, TimeoutError):
        snapshot(rel, ident, tr.steps, spent+time.monotonic()-t0, state)
        raise
    result = tr.read()
    require(not np.any(result["status"] == 2) and np.isfinite(result["ev"]).all()
            and np.all((result["t"] >= BLIND_H) | (result["status"] == 1)), "incomplete blind paths")
    buf = BytesIO()
    np.savez_compressed(buf, **{k: result[k] for k in ("ev", "cnt", "kick", "state", "status", "start")})
    raw = buf.getvalue()
    for root in (CACHE, BACKUP):
        commit(root/rel.parent/"bc15_E2000.npz", raw)
    return dict(sha256=digest(raw), paths=tr.n, dt_s=tr.dt, steps=tr.steps, seconds=spent+time.monotonic()-t0,
                classes=throat.tracer_summary(result, labels, table, p, BLIND_H, sp["v"]))


def blind_score(pred, labels, wall):
    comparisons, bins = {}, {}
    for name in rate.NEAR:
        side = pred["sides"][name]
        p2, p4 = (np.asarray(side[k]) for k in ("per_start_2", "per_start_4"))
        require(p2.shape == p4.shape == (256, 5) and np.sum(labels == name) == 256
                and np.allclose(p4.mean(axis=0), side["cdf_4"], rtol=0, atol=1e-14),
                "invalid blind predictions")
        comparisons[name] = compare(p2, p4, wall[labels == name], BLIND_TIMES, True, True)
        bins[name] = np.searchsorted(BLIND_TIMES, wall[labels == name], side="left").tolist()
    gates = dict(horizon=all(rows[-1]["passed"] for rows in comparisons.values()),
                 timing=all(x["passed"] for rows in comparisons.values() for x in rows[:-1]))
    passed = all(gates.values())
    return dict(comparisons=comparisons, first_bins_zero_based_survivor_5=bins, gates=gates, passed=passed,
                verdict="ready for production" if passed else "unresolved, stop at stage 2")


def stage_two(tables, unit, check, prior, ident):
    pred = prior["fit"]["prediction"]
    meta = unit("trace", lambda: trace(pred, ident, check))
    path = CACHE/"blind"/ident/"bc15_E2000.npz"
    require(digest(path.read_bytes()) == meta["sha256"] == digest((BACKUP/path.relative_to(CACHE)).read_bytes()),
            "trace hash mismatch")
    with np.load(path) as z, np.load(audit.STARTS) as a:
        S, labels = a["S"], a["labels"]
        start = z["start"]
        require(np.array_equal(start[:, :3], np.repeat(S[:, :3], 2, axis=0)) and
                np.allclose(start[::2, 3], -start[1::2, 3]), "trace pair alignment")
        wall = z["ev"][:, 1].reshape(-1, 2)
    result = blind_score(pred, labels, np.where(wall < 0, np.inf, wall))
    for name, rows in result["comparisons"].items():
        require(rows[-1]["lost"] == meta["classes"][name]["lost"], "blind loss mismatch")
    return dict(trace=meta, **result)


MASK = throat.mk("dwell", kind=2, scale=1.)
ROWS = {"step_2x": (2, 512), "mesh_2x": (2, 1024), "mesh_4x": (4, 1024)}


def paths(B, grid, law, speed_rate, check, ident, key, probe=False):
    """T-307 run_paths host loop specialised to one mask, with resumable device state.

    Its unmodified band_step already integrates the whole clock in FP64, segment
    by segment, including all returns. Supply an Erlang threshold instead of Exp(1).
    """
    import warp as wp
    band, device = throat.band, throat.DEVICE
    edges, up, dn, lf = grid
    regions = (("face", lf-rate.WIDTH, lf+rate.WIDTH),)
    lo, hi = band.region_cells(edges, *regions[0][1:])
    st, side0 = band.prompt_status(B, edges, [MASK], regions)
    thr = B["threshold"]
    k0, gamma = law["kappa_s"]["3500"], law["gamma"]
    shell, cell = B["shell"], B["cell"]
    wait = -np.log(B["wait_u"])/(up[shell, cell]+dn[shell, cell])
    n = len(cell)
    v = np.asarray(B["U0"], np.float32)
    y0 = np.sum(v.astype(float)**2, axis=1).astype(np.float32)

    def ia(x):
        return wp.array(np.asarray(x, np.int32), dtype=int, device=device)

    def fa(x):
        return wp.array(np.asarray(x, np.float64), dtype=wp.float64, device=device)

    def zeros(width):
        return wp.zeros((n, width), dtype=wp.float64, device=device)

    state = dict(v=wp.array(v, dtype=wp.vec3, device=device), status=ia(st), step=ia(np.zeros_like(st)),
                 ystop=wp.array(np.where(st == 3, y0[:, None], 0.).astype(np.float32), dtype=float, device=device),
                 side=ia(side0), base64=zeros(5), snap64=zeros(5), fatal=ia(np.zeros(n)), cell=ia(cell),
                 wait=fa(wait), jumps=ia(np.zeros(n)), haz=zeros(1),
                 entry=ia(np.where((cell >= lo) & (cell < hi), 0, -1)[:, None]))
    rel = Path("production")/ident/(key+".npz")
    done, spent = (0, 0.) if probe else resume(rel, ident, state)
    t0 = last = time.monotonic()
    agg, per = throat.t97.tables_te(30.)
    tables = [wp.array(a, dtype=wp.vec3, device=device) for a in (agg, *per)]
    speed, jump = band.stream("speed", 0), band.stream("jump", 0)
    m = band.FINE//speed_rate
    total = 4096 if probe else throat.ta.HORIZON*speed_rate
    args = [state[k] for k in ("v", "status", "step", "ystop", "side", "base64", "snap64",
                               "fatal", "cell", "wait", "jumps", "haz")]
    args.extend([fa(thr), state["entry"], ia(shell), fa(B["tstar"]), fa(up), fa(dn),
                 ia([lo]), ia([hi]), 1, ia([0]), fa([gamma]), fa([k0]), 1, ia([2]), ia([0]),
                 ia([0]), fa([1.]), 1, *tables, speed, jump])
    try:
        while done < total:
            check()
            if state["fatal"].numpy().any():
                raise ValueError("fatal speed update")
            if not np.any(state["status"].numpy() == 0):
                break
            for _ in range(8):
                block = min(throat.ta.BLOCK, total-done)
                wp.launch(band.band_step, dim=n, device=device, inputs=[
                    *args, done, block, m, 1./speed_rate, 1./math.sqrt(m), 1., 1,
                    float(throat.ta.Y_H), float(throat.ta.ULIM**2), 0, wp.float64(0.)])
                done += block
                if done == total:
                    break
            wp.synchronize_device(device)
            if not probe and time.monotonic()-last > 25:
                last = time.monotonic()
                snapshot(rel, ident, done, spent+last-t0, state)
                print(key, done, "steps", flush=True)
    except InterruptedError:
        if not probe:
            snapshot(rel, ident, done, spent+time.monotonic()-t0, state)
        raise
    require(not state["fatal"].numpy().any(), "fatal speed update")
    out = {k: a.numpy().copy() for k, a in state.items()}
    if probe:
        ref = band.run_paths(B["U0"], st, side0, cell, shell, B["tstar"], thr, B["wait_u"],
                             up, dn, edges, 30., speed, jump, speed_rate, check, masks=[MASK],
                             regions=regions, haz=(("face", 0, gamma),), kappa0=k0, steps=total)
        for field in out.keys() & ref.keys():
            np.testing.assert_array_equal(out[field], ref[field], err_msg=field)
        hits = int(np.sum((out["status"] == 3) & (out["step"] > 0)))
        require(hits > 0, "kernel control failed to exercise the clock")
        return dict(paths=n, steps=done, nonprompt_losses=hits, matches_band_run_paths=True)
    out.update(steps_run=done, seconds=spent+time.monotonic()-t0)
    return out


def energy_row(B, out, level, speed_rate):
    lost = out["status"] == 3
    prompt = lost & (out["step"] == 0)
    require(np.all(lost | (out["status"] == 2)) and np.array_equal(prompt[:, 0], B["pocket"]),
            "incomplete paths or prompt channel mismatch")
    require(np.array_equal((out["haz"] >= B["threshold"][:, None]) & ~prompt, lost & ~prompt),
            "dwell threshold mismatch")
    # T-347 side codes for the two wall channels. Summation includes overflow.
    out["side"] = np.where(prompt, 3, np.where(lost, 4, -1))
    v = throat.summ(B, out, speed_rate, [MASK])
    stats = throat.stats(v, "dwell")
    rows = v["masks"]["dwell"]
    E0 = np.asarray(v["E0"])
    hot = 100*np.asarray(rows["Ewall_hi"])/E0
    wall = np.where(lost, throat.TI*out["ystop"].astype(float), 0.)
    require(not rows["bad"] and abs(wall.sum()-sum(rows["Ewall"])) < 1e-5 and
            abs(wall[wall >= 1000].sum()-sum(rows["Ewall_hi"])) < 1e-5, "energy sums")
    return dict(level=level, speed_rate=speed_rate, stats=stats, groups=v, seconds=out["seconds"],
                hot_se_points=float(hot.std(ddof=1)/math.sqrt(len(hot))),
                overflow_points=float(100*wall[wall > 3600].sum()/E0.sum()),
                ledger_passed=abs(stats["ledger_z"]) < 3.)


def shifts(coarse, fine):
    a, b = coarse["groups"], fine["groups"]
    require(a["E0"] == b["E0"] and a["pocket"] == b["pocket"], "unpaired grids")
    E0 = np.asarray(a["E0"])
    result = {}
    for name, field, sign in (("retained", "Ewall", -1), ("hi_points", "Ewall_hi", 1)):
        d = sign*100*(np.asarray(b["masks"]["dwell"][field])-a["masks"]["dwell"][field])/E0
        result[name] = dict(points=fine["stats"][name]-coarse["stats"][name],
                            paired_se_points=float(d.std(ddof=1)/math.sqrt(len(d))))
    return result


def production_score(rows):
    mesh = shifts(rows["mesh_2x"], rows["mesh_4x"])
    speed = shifts(rows["step_2x"], rows["mesh_2x"])
    stats = rows["mesh_4x"]["stats"]
    gates = dict(mesh=all(abs(q["points"]) <= 100*MESH for q in mesh.values()),
                 ledger=all(r["ledger_passed"] for r in rows.values()),
                 retention=stats["retained"] >= 85., hot=stats["hi_points"] <= 10.)
    verdict = "unresolved"
    if gates["mesh"] and gates["ledger"]:
        verdict = "resolved at or above 85%" if gates["retention"] else "resolved below 85%"
    return dict(mesh=mesh, speed=speed, gates=gates, passed=all(gates.values()), verdict=verdict)


def stage_three(tables, unit, check, prior, ident):
    law = prior["fit"]["law"]
    init_gpu()

    def compute(key, level, speed_rate, probe=False):
        grid = tables[level]
        B = throat.births_p(throat.profile(15.), 0, grid[0])
        require(len(B["cell"]) == 65536, "birth roster")
        if probe:
            B = {k: v[:4096] if isinstance(v, np.ndarray) else v for k, v in B.items()}
        B["threshold"] = thresholds(law["shape"], B["thr"])
        out = paths(B, grid, law, speed_rate, check, ident, key, probe)
        if probe:
            return out
        return energy_row(B, out, level, speed_rate)

    control = unit("control", lambda: compute("control", 2, 1024, True))
    rows = {}
    for key, (level, speed_rate) in ROWS.items():
        rows[key] = unit(key, lambda: compute(key, level, speed_rate))
        if not rows[key]["ledger_passed"]:
            return dict(control=control, rows=rows, passed=False, verdict="unresolved, ledger failed")
    return dict(control=control, rows=rows, **production_score(rows))


def inputs():
    shells = rate.shell_files()
    src = sources([HERE, rate.HERE, audit.HERE, throat.HERE, cal.HERE, audit.OUT, throat.OUT, rate.OUT,
                   audit.TABLE, audit.STARTS, *audit.TRACES.values(), *shells, BIRTHS,
                   ROOT/"notes/t390_t392_reopening_tests.md",
                   *(Path(module.__file__) for module in
                     (throat.t93, throat.g2, throat.band, throat.t97, throat.ta)),
                   HERE.with_name("t271_paths.py")])
    old = read(rate.OUT)["sources"]
    for path in shells:
        name = path.relative_to(ROOT).as_posix()
        require(src[name] == old[name], "T-385 pitch table changed")
    return src


STAGES = {"fit": (stage_one, ["fit_3500", "fit_1000", "check_3500", "check_1000", "prediction"]),
          "blind": (stage_two, ["trace"]),
          "production": (stage_three, ["control", *ROWS])}


def run(stage, after):
    from opentrap.runctl import RunReporter, Phase, PauseRequest, lower_priority
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    require(Path(MIRROR.anchor).is_dir(), "D mirror required")
    solve, keys = STAGES[stage]
    gpu = stage != "fit"
    t0 = time.monotonic()
    prior = predecessor(stage, after)
    if stage == "fit" and OUT.exists():
        require(read(OUT)["stage"] == stage, "preserve later result")
    manifest = dict(test="T-390", stage=stage, plan_commit=PLAN, sources=inputs(), after=after)
    ident = digest(encode(manifest))
    cached_result = CACHE/stage/ident/"result.json"
    if cached_result.exists():
        raw = cached_result.read_bytes()
        require(json.loads(raw)[stage]["identity"] == ident, "result identity")
        commit(BACKUP/cached_result.relative_to(CACHE), raw)
        replace_checked(OUT, raw)
        return 0
    rep = RunReporter(title="T-390 straight throat "+stage, workers=1, workers_max=1, uses_gpu=gpu,
                      run_key="t390-"+stage+"-"+ident[:12], artifacts={"result": OUT},
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]])
    rep.plan([Phase(stage, keys=keys, weights_quality="prior")])
    costs = {}

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError

    def unit(key, fn):
        check()
        rel = Path(stage)/ident/(key+".json")
        path = CACHE/rel
        cached = path.exists()
        if cached:
            obj = read(path)
            require(obj["manifest"] == ident and obj["key"] == key, "checkpoint identity")
        else:
            rep.unit_started(stage, key)
            rep.set_activity(key)
            start, cpu = time.monotonic(), time.process_time()
            obj = dict(manifest=ident, key=key, result=fn(), seconds=time.monotonic()-start,
                       cpu_seconds=time.process_time()-cpu)
            commit(path, encode(obj))
        commit(BACKUP/rel, encode(obj))
        rep.unit_done(stage, key, already=cached)
        costs[key] = {k: obj[k] for k in ("seconds", "cpu_seconds")}
        print(key, costs[key], flush=True)
        return obj["result"]

    try:
        check()
        for root in (CACHE, BACKUP):
            commit(root/stage/ident/"plan.json", encode(manifest))
        result = solve(rate.grids(), unit, check, prior, ident)
        check()
        doc = dict(prior, test="T-390", plan_commit=PLAN, stage=stage, verdict=result["verdict"])
        doc[stage] = dict(sources=checked(manifest)["sources"], after=after, identity=ident, costs=costs, **result,
                          cpu_seconds=time.process_time(), elapsed_seconds=time.monotonic()-t0)
        raw = encode(doc)
        for root in (CACHE, BACKUP):
            commit(root/stage/ident/"result.json", raw)
        replace_checked(OUT, raw)
        print(doc["verdict"], doc[stage]["elapsed_seconds"], flush=True)
    except InterruptedError:
        rep.close("paused", "Resume from last completed unit")
        return 3
    except Exception as exc:
        rep.close("failed", str(exc))
        raise
    rep.close("finished", doc["verdict"])
    return 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=STAGES)
    parser.add_argument("--after", help="full commit containing preceding stage on origin/main")
    args = parser.parse_args()
    raise SystemExit(run(args.stage, args.after))
