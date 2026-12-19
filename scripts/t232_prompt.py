"""T-232. First outward crossing in the T-231 Hill interior. SI, FP64, local GPU."""
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
import warp as wp

from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
import t231_equilibrium as eq
import t231_budget as budget

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/"findings/t232_prompt.json"
CACHE = ROOT/"logs/t232"
HORIZON = 5.e-6
BATCH = 16384
CHUNK = 512
FIELDS = (3., 4.)
STEPS = (25000, 50000)
LIMIT = .01


@wp.kernel(enable_backward=False)
def push(x: wp.array(dtype=wp.vec3d), v: wp.array(dtype=wp.vec3d),
         count: wp.array(dtype=int), hit: wp.array(dtype=int),
         dt: wp.float64, qb: wp.float64, steps: int):
    i = wp.tid()
    if hit[i] != 0:
        return
    r = x[i]
    u = v[i]
    half = dt / wp.float64(2.0)
    one = wp.float64(1.0)
    inv = one/wp.float64(25.0)
    elapsed = int(0)
    for j in range(steps):
        # Drift to midpoint, Boris magnetic rotation, drift to endpoint.
        mid = r + u*half
        zc = mid[2]*inv
        bz = wp.float64(2.0)*(mid[0]*mid[0]+mid[1]*mid[1]) + mid[2]*zc - one
        h = wp.vec3d(-mid[0]*zc, -mid[1]*zc, bz)*(qb*half)
        w = u + wp.cross(u, h)
        u = u + wp.cross(w, h)*(wp.float64(2.0)/(one+wp.dot(h, h)))
        r = mid + u*half
        elapsed += 1
        if r[0]*r[0]+r[1]*r[1]+r[2]*r[2]*inv >= one:
            hit[i] = 1
            break
    x[i] = r
    v[i] = u
    count[i] += elapsed


def track(x, v, field, dt, n, device, check=lambda: None):
    if (x.shape != v.shape or x.ndim != 2 or x.shape[1] != 3 or not len(x)
            or not np.isfinite(x).all() or not np.isfinite(v).all()
            or np.any(eq.shape_s(x) >= 1) or dt <= 0 or n < 1):
        raise ValueError("invalid launch")
    a, b = [wp.array(z, dtype=wp.vec3d, device=device, copy=True) for z in (x,v)]
    counts, exits = [wp.zeros(len(x), dtype=wp.int32, device=device) for _ in range(2)]
    scale = wp.float64(field*eq.Q_ALPHA/eq.M_ALPHA)
    elapsed = 0.
    for start in range(0, n, CHUNK):
        check()
        t0 = time.perf_counter()
        wp.launch(push, len(x), inputs=[a,b,counts,exits,wp.float64(dt),scale,min(CHUNK,n-start)],
                  device=device)
        wp.synchronize_device(device)
        elapsed += time.perf_counter()-t0
    xf, vf = a.numpy(), b.numpy()
    hit, steps = exits.numpy().astype(bool), counts.numpy()
    if (not np.isfinite(xf).all() or not np.isfinite(vf).all()
            or not np.array_equal(eq.shape_s(xf) >= 1, hit) or np.any(steps[~hit] != n)
            or np.any(steps < 1) or np.any(steps > n)):
        raise ArithmeticError("orbit or crossing failure")
    e = np.sum(vf*vf, axis=1)/np.sum(v*v, axis=1)-1.
    initial = eq.angular_momentum(x,v,B0=field)
    p = (eq.angular_momentum(xf,vf,B0=field)-initial)/(eq.M_ALPHA*eq.SPEED)
    if not (np.max(abs(e)) < 1e-9 and np.max(abs(p)) < 1e-3):
        raise ArithmeticError(f"invariants {np.max(abs(e))} {np.max(abs(p))}")
    # Any crossing at r <= 1 with psi = 0 needs |P_phi| <= m v a.
    if np.any(np.abs(initial[hit]) > 1.001*eq.M_ALPHA*eq.SPEED):
        raise ArithmeticError("crossing barred by angular momentum")
    return dict(x=xf, v=vf, hit=hit, steps=steps, energy=e, angular=p, seconds=elapsed)


def reference(device, field):
    x,v = eq.launch(16)
    # Short paths permit trajectory checks before chaotic divergence.
    dt, n = HORIZON/STEPS[-1], 400
    got = track(x,v,field,dt,n,device)
    error = []
    for i in range(len(x)):
        ref = eq.trace(x[i],v[i],dt*n,B0=field)
        if ref["exited"] != got["hit"][i]:
            raise ArithmeticError("short trajectory classification")
        if ref["exited"]:
            if abs(ref["t_exit"]-dt*got["steps"][i]) > 2*dt:
                raise ArithmeticError("short crossing time")
        else:
            error.append(float(np.linalg.norm(ref["y"][:3,-1]-got["x"][i])))
    if not error or max(error) >= 1e-4:
        raise ArithmeticError(f"short orbit position {error}")
    return max(error)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, obj):
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(obj, indent=2, allow_nan=False)+"\n", encoding="utf8")
    tmp.replace(path)


def controls():
    report = ROOT/"findings/t231_equilibrium.json"
    saved = json.loads(report.read_text())
    if not saved["all_pass"] or saved["parameters"]["quick"]:
        raise ValueError("T-231 reference missing")
    if json.loads(budget.OUT.read_text()) != budget.calculate():
        raise ValueError("T-231 threshold mismatch")
    paths = [Path(__file__).resolve(),Path(eq.__file__),Path(budget.__file__),report,budget.OUT]
    return {p.relative_to(ROOT).as_posix():sha(p) for p in paths}


def assess(field, chunks, required):
    rows = []
    for n in STEPS:
        selected = [chunks[n,j] for j in range(4)]
        hits = [c["hits"] for c in selected]
        pushes = sum(c["pushes"] for c in selected)
        sec = sum(c["kernel_s"] for c in selected)
        rows.append(dict(n_steps=n, dt_s=HORIZON/n, count=4*BATCH, hits=hits,
                         F_small=hits[0]/BATCH, F=sum(hits)/(4*BATCH),
                         pushes=pushes, kernel_s=sec, pushes_per_s=pushes/sec,
                         max_energy=max(c["energy"] for c in selected),
                         max_angular=max(c["angular"] for c in selected)))
    f = rows[-1]["F"]
    err = max(abs(f-rows[0]["F"]), *(abs(r["F"]-r["F_small"]) for r in rows))
    if err >= LIMIT:
        raise ArithmeticError(f"refinement {err} at {field} T")
    gap = 1-required-f
    verdict = "unresolved" if abs(gap) <= LIMIT else ("fails" if gap < 0 else "survives prompt screen")
    return dict(B_T=field, F=f, refinements=rows, max_shift=err, required_fraction=required,
                immediate_loss_margin=gap, immediate_loss_model=verdict)


def main():
    device = "cuda:0"
    if PauseRequest().requested():
        return 3
    if not wp.is_cuda_available() or "4060 Ti" not in wp.get_device(device).name:
        raise ValueError("local 4060 Ti required")
    return campaign(device)


def campaign(device):
    pause = PauseRequest()
    if pause.requested():
        return 3
    lower_priority("idle")
    sources = controls()
    CACHE.mkdir(parents=True, exist_ok=True)
    keys = [f"{int(f)}T_{n}_{j}" for f in FIELDS for n in STEPS for j in range(4)]
    rep = RunReporter(title="T-232 prompt alpha crossings", kind="generic", uses_gpu=True,
                      artifacts={"score":OUT}, resume_argv=[sys.executable,"-X","utf8",str(Path(__file__).resolve())],
                      run_key=f"t232:{CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Orbits", keys=keys, weights_quality="prior")])
    started = time.monotonic()

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
        if time.monotonic()-started > 3600:
            raise TimeoutError("pilot cap reached")

    try:
        x,v = eq.launch(4*BATCH)
        rows = []
        for f, req in zip(FIELDS, budget.calculate()["rows"]):
            check()
            err = reference(device,f)
            chunks = {}
            for n in STEPS:
                for j in range(4):
                    check()
                    key = f"{int(f)}T_{n}_{j}"
                    path = CACHE/(key+".json")
                    raw = CACHE/(key+".npz")
                    if path.exists():
                        rec = json.loads(path.read_text())
                        if rec["sources"] != sources or rec["key"] != key or rec["sha256"] != sha(raw):
                            raise ValueError("checkpoint mismatch")
                        with np.load(raw, allow_pickle=False) as z:
                            if (z["hit"].shape != (BATCH,) or rec["hits"] != z["hit"].sum()
                                    or rec["pushes"] != z["steps"].sum() or rec["kernel_s"] != z["seconds"]
                                    or rec["energy"] != max(abs(z["energy"]))
                                    or rec["angular"] != max(abs(z["angular"]))):
                                raise ValueError("checkpoint summary")
                        rep.unit_done("Orbits",key,already=True)
                    else:
                        rep.unit_started("Orbits",key)
                        rep.set_activity(key)
                        sl = slice(j*BATCH,(j+1)*BATCH)
                        r = track(x[sl],v[sl],f,HORIZON/n,n,device,check)
                        tmp = raw.with_suffix(".tmp.npz")
                        np.savez(tmp,**r)
                        tmp.replace(raw)
                        rec = dict(key=key, sources=sources, sha256=sha(raw), hits=int(r["hit"].sum()),
                                   pushes=int(r["steps"].sum()), kernel_s=r["seconds"],
                                   energy=float(max(abs(r["energy"]))), angular=float(max(abs(r["angular"]))))
                        write(path,rec)
                        rep.unit_done("Orbits",key)
                    chunks[n,j] = rec
            row = assess(f,chunks,req["required_fraction"])
            row["max_reference_error_m"] = err
            rows.append(row)
            print(row,flush=True)
        write(OUT,dict(test="T-232", status="PRELIMINARY", sources=sources, rows=rows,
                       horizon_s=HORIZON, gpu=wp.get_device(device).name, warp=wp.__version__,
                       forecasts=dict(over_five_pct=rows[0]["F"]>.05, lower_at_4T=rows[1]["F"]<rows[0]["F"]),
                       scope="First outward crossing by 5 microseconds. No exterior, collisions or deposition."))
    except InterruptedError:
        rep.close(state="paused",message="Resume from saved orbit batches")
        return 3
    except Exception as exc:
        rep.close(state="failed",message=str(exc))
        raise
    rep.close(state="finished",message="Prompt crossing screen saved")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
