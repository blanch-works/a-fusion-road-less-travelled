"""T-385. Conditional test of a finite residence hazard at the 15 T throat.

Stage fit runs in the CPU slot under the self-reporting Rule W launcher.
The hazard acts in a fixed physical interval on both sides of the pitch face.
There is no per-jump kill. All times are seconds and energies keV.
"""
import argparse
from pathlib import Path
import sys
import time

import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import minimize_scalar

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
from c17_batches import ROOT, MIRROR, commit, digest, encode, sources, checked  # noqa: E402
import t383_bend_alpha_checks as audit  # noqa: E402
import t347_straight_throat as throat  # noqa: E402
from t383_bend_alpha_checks import read, require  # noqa: E402

OUT = ROOT/"findings/t385_straight_throat_rate.json"
CACHE, BACKUP = ROOT/"logs/t385", MIRROR/"t385"
ENERGIES = (3500, 1000)
NEAR = ("face_pass", "face_trap")
OTHER = ("passing", "leg_trap")
FRACTIONS = np.array([.05, .1, .2, .5, 1.])
WIDTH = .005
LIMIT = 3.
MESH = .01
PLAN = dict(half_width=WIDTH, split=False, fractions=FRACTIONS.tolist(), calibration_refine=4,
            calibration="even start pairs within each near-face class, grouped first-loss likelihood",
            validation="odd near-face pairs and all ordinary passing and leg-trapped pairs",
            horizon="near-face model minus data within 3 paired residual SE per class",
            timing="interior CDFs and ordinary controls within 3 SE, floor at perfectly correlated signs",
            conditional_mesh="max absolute 2x to 4x CDF shift < 1 point, fixed rate",
            blind="2 MeV, 1.75 ms, 256 paired starts per side, same gates",
            production="gross and hot absolute mesh shifts plus 2 paired SE <= 0.5 point, "
                       "width change <= 1 point, absolute ledger z < 3, bracket sub-MeV capture")


def shell_files():
    ident = read(audit.OUT)["checkpoint_id"]
    return [audit.CACHE/"checks"/ident/f"shell{i}.json" for i in range(4)]


def grids():
    """Verify the archived nested grids and make conservative rates only."""
    prior = read(audit.OUT)
    for path in (audit.STARTS, audit.TABLE, *audit.TRACES.values()):
        require(digest(path.read_bytes()) == prior["sources"][path.relative_to(ROOT).as_posix()],
                f"T-383 input changed: {path}")
    records = [read(path) for path in shell_files()]
    require(all(r["manifest"] == prior["checkpoint_id"] and r["key"] == f"shell{i}"
                for i, r in enumerate(records)), "T-383 shell identity")
    lf = prior["A"]["lam_f"]
    result = {}
    for level in (2, 4):
        shells = [r["result"][str(level)] for r in records]
        edges = np.asarray(shells[0]["edges"])
        require(all(np.array_equal(s["edges"], edges) and edges[s["face"]] == lf for s in shells),
                "face mismatch")
        e, up, down = throat.shell_rates(dict(edges=edges, shells=shells))
        require(np.all((up >= 0) & (down >= 0)) and not up[:, -1].any() and not down[:, 0].any(),
                "invalid reflecting boundaries")
        result[level] = (e, up, down, lf)
    require(np.allclose(result[4][0][::2], result[2][0], rtol=0, atol=1e-14), "mesh nesting")
    return result


def split_pairs(labels):
    train = np.zeros(len(labels), bool)
    held = {}
    for name in NEAR+OTHER:
        idx = np.flatnonzero(labels == name)
        if name in NEAR:
            train[idx[::2]] = True
            idx = idx[1::2]
        held[name] = idx
    return np.flatnonzero(train), held


def archived_data(energy):
    meta = read(throat.OUT)["units"]["tracers_bc15"][str(energy)]
    with np.load(audit.STARTS) as a, np.load(audit.TRACES[energy]) as z:
        S, labels = a["S"], a["labels"]
        start, flags = z["start"], z["status"]
        wall = z["ev"][:, 1].reshape(-1, 2)
        require(np.array_equal(start[:, :3], np.repeat(S[:, :3], 2, axis=0)) and
                np.allclose(start[::2, 3], -start[1::2, 3]), "trace pair alignment")
        require(not (flags == 2).any() and np.isfinite(wall).all(), "bad trace")
    require(all(np.sum(labels == name) == n for name, n in throat.TR_CLASSES), "class roster")
    horizon = meta["horizon_s"]
    for name in NEAR+OTHER:
        hit = (wall[labels == name] >= 0) & (wall[labels == name] <= horizon)
        require(hit.sum() == meta["classes"][name]["lost"], "parent loss count")
    return S, labels, np.where(wall < 0, np.inf, wall), FRACTIONS*horizon, meta["nu_pk"]


def survival(up, down, inside, cells, nu, times, kappa, check=lambda: None):
    """exp(t A) 1, A = nu L - diag(kappa inside), independent nu for every start.

    Invert the Laplace transform on z=6(1+iu)^2. Conjugate pairs give real
    weights 12/pi * du times Re[(1+iu)exp(z) (zI-tA)^(-1) 1]. Midpoints
    avoid u=0. Stack the independent tridiagonal systems with zero couplings
    at the block boundaries. Storage is bounded by the block of 32 starts.
    """
    du = .125
    w = 1+1j*(np.arange(22)+.5)*du
    z = 6*w*w
    coeff = (12*du/np.pi)*w*np.exp(z)
    n, m = up.shape
    require(np.all((cells >= 0) & (cells < m)) and np.all(nu >= 0) and kappa >= 0,
            "invalid start or rate")
    require(not np.any(up[:, -1]) and not np.any(down[:, 0]), "coupled blocks")
    answer = np.empty((n, len(times)))
    for i in range(0, n, 32):
        check()
        sl = slice(i, i+32)
        q = nu[sl, None, None]*times[None, :, None]
        top, bottom = (-(q*rate[sl, None, :]).ravel() for rate in (up, down))
        diag = (q*(up[sl]+down[sl])[:, None, :]+times[None, :, None]*kappa*inside).ravel()
        ab = np.zeros((3, len(diag)), complex)
        ab[0, 1:] = top[:-1]
        ab[2, :-1] = bottom[1:]
        rows = np.arange(len(cells[sl]))
        rhs = np.ones(len(diag), complex)
        part = np.zeros_like(answer[sl])
        for shift, weight in zip(z, coeff):
            ab[1] = diag+shift
            x = solve_banded((1, 1), ab, rhs, check_finite=False)
            part += (weight*x.reshape(len(rows), len(times), m)[rows, :, cells[sl]]).real
        answer[sl] = part
    require(np.all((answer >= -1e-8) & (answer <= 1+1e-8)) and np.all(np.diff(answer, axis=1) <= 1e-8),
            "invalid survival curve")
    return np.minimum.accumulate(np.clip(answer, 0., 1.), axis=1)


def model(grid, starts, nu_pk, width=WIDTH):
    e, up, down, lf = grid
    r2 = np.sum(starts[:, 1:3]**2, axis=1)/throat.A**2
    sh = np.searchsorted(throat.band.shell_x(4), r2, side="right")-1
    require(np.all((sh >= 0) & (sh < 4)), "launch radius")
    cells = np.searchsorted(e, starts[:, 4], side="right")-1
    lo, hi = throat.band.region_cells(e, lf-width, lf+width)
    inside = np.zeros(len(e)-1)
    inside[lo:hi] = 1.
    return up[sh], down[sh], inside, cells, nu_pk*(1-r2*r2)


def nll(S, wall, times):
    """First crossing by the right edge of each bin. Survivors are right censored."""
    b = np.searchsorted(times, wall, side="left")
    p = -np.diff(S, axis=1, prepend=1., append=0.)
    chosen = p[np.arange(len(wall))[:, None], b]
    return float(-np.log(np.maximum(chosen, 1e-300)).sum())


def calibrate(grid, data, check, width=WIDTH):
    starts, names, wall, times, peak = data
    fit, _ = split_pairs(names)
    args = model(grid, starts[fit], peak, width)
    def objective(log_rate):
        S = survival(*args, times, np.exp(log_rate), check)
        return nll(S, wall[fit], times)
    res = minimize_scalar(objective, method="bounded", bounds=(0., np.log(1.e5)),
                          options=dict(xatol=1e-5, maxiter=32))
    require(res.success and 0.001 < res.x < np.log(1.e5)-.001, "rate at search boundary")
    return dict(kappa_s=float(np.exp(res.x)), nll=float(res.fun), evaluations=int(res.nfev),
                pairs=len(fit), losses=int(np.sum(wall[fit] <= times[-1])))


def comparison(p2, p4, wall, times, near):
    """Paired residual SE. Sparse timing and far classes also allow perfect sign correlation."""
    rows = []
    n = len(wall)
    for j, t in enumerate(times):
        y = (wall <= t).mean(1)
        d = p4[:, j]-y
        se = float(d.std(ddof=1)/np.sqrt(n))
        upper = float(np.sqrt(np.sum(p4[:, j]*(1-p4[:, j])))/n)
        denom = se if near and j == len(times)-1 else max(se, upper)
        shift = float(np.mean(p4[:, j]-p2[:, j]))
        delta = float(d.mean())
        rows.append(dict(time_ms=float(1000*t), pairs=n, lost=int(y.sum()*2), direct=float(y.mean()),
                         model_2=float(p2[:, j].mean()), model_4=float(p4[:, j].mean()),
                         mesh_shift=shift, residual_se=se, perfect_pair_se=upper, gate_se=denom,
                         z=delta/denom if denom else None, diff=delta, passed=abs(delta) <= LIMIT*denom,
                         mesh_passed=abs(shift) < MESH))
    return rows


def validate(tables, data, rate, check, width=WIDTH):
    starts, names, wall, times, peak = data
    _, groups = split_pairs(names)
    results = {}
    for name, idx in groups.items():
        pred = [1-survival(*model(tables[level], starts[idx], peak, width), times, rate, check)
                for level in (2, 4)]
        results[name] = comparison(*pred, wall[idx], times, name in NEAR)
    return results


def score(results):
    near = [s[name] for s in results.values() for name in NEAR]
    other = [s[name] for s in results.values() for name in OTHER]
    gates = dict(horizon=all(r[-1]["passed"] for r in near),
                 timing=all(x["passed"] for r in near for x in r[:-1]),
                 ordinary_horizon=all(r[-1]["passed"] for r in other),
                 ordinary_timing=all(x["passed"] for r in other for x in r[:-1]),
                 mesh=all(x["mesh_passed"] for r in near+other for x in r))
    return gates


def run_fit():
    from opentrap.runctl import RunReporter, Phase, PauseRequest, lower_priority
    lower_priority()
    start = time.monotonic()
    pause = PauseRequest()
    if pause.requested():
        return 3
    spec = dict(plan=PLAN, sources=sources([HERE, audit.HERE, throat.HERE, Path(throat.band.__file__),
                    audit.OUT, throat.OUT, audit.TABLE, audit.STARTS, *audit.TRACES.values(), *shell_files()]))
    ident = digest(encode(spec))
    keys = [f"{task}_{e}" for task in ("fit", "score") for e in ENERGIES]
    rep = RunReporter(title="T-385 straight throat residence rate", uses_gpu=False, workers=1, workers_max=1,
                      artifacts={"score": OUT}, run_key="t385-fit-"+ident[:12],
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), "--stage", "fit"])
    rep.plan([Phase("Fit", keys=keys, weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
        if time.process_time() > 290:
            raise TimeoutError("fit CPU allowance")

    def unit(key, solve):
        check()
        path = Path("fit")/ident/(key+".json")
        if (CACHE/path).exists():
            obj = read(CACHE/path)
            require(obj["identity"] == ident and obj["key"] == key, "wrong fit checkpoint")
            commit(BACKUP/path, encode(obj))
            rep.unit_done("Fit", key, already=True)
        else:
            rep.unit_started("Fit", key)
            rep.set_activity(key)
            obj = dict(key=key, identity=ident, result=solve())
            for root in (CACHE, BACKUP):
                commit(root/path, encode(obj))
            rep.unit_done("Fit", key)
        print(key, "CPU seconds", time.process_time(), flush=True)
        return obj["result"]

    try:
        check()
        for base in (CACHE, BACKUP):
            commit(base/"fit"/ident/"plan.json", encode(spec))
        tables = grids()
        data = {e: archived_data(e) for e in ENERGIES}
        fit = {e: unit(f"fit_{e}", lambda: calibrate(tables[4], data[e], check)) for e in ENERGIES}
        k0, gamma = throat.hazard_fit(*(fit[e]["kappa_s"] for e in ENERGIES))
        validation = {e: unit(f"score_{e}", lambda: validate(tables, data[e], fit[e]["kappa_s"], check))
                      for e in ENERGIES}
        gates = score(validation)
        passed = all(gates.values())
        check()
        doc = dict(test="T-385", stage="fit", identity=ident, **checked(spec), fit=fit,
                   kappa_3500_s=k0, gamma=gamma, validation=validation, gates=gates,
                   passed=passed, blind=None, half_width_sensitivity=None, production=None,
                   verdict="eligible for blind test" if passed else "stop after CPU validation, retention unresolved",
                   cpu_seconds=time.process_time(), wall_seconds=time.monotonic()-start, gpu_seconds=0.)
        raw = encode(doc)
        for path in (BACKUP/OUT.name, OUT):
            commit(path, raw)
        print("Rates", fit, "gamma", gamma, "gates", gates, flush=True)
    except InterruptedError:
        rep.close("paused", "Resume from the last completed energy")
        return 3
    except Exception as exc:
        rep.close("failed", str(exc))
        raise
    finally:
        print("CPU seconds", time.process_time(), flush=True)
    rep.close("finished", doc["verdict"])
    return 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", required=True, choices=("fit",))
    parser.parse_args()
    raise SystemExit(run_fit())
