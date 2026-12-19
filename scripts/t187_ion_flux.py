"""T-187. CPU particle/anchor kinetic-energy transport identity at flat temperature.

Run via scripts/launch.py --slot cpu --self-reporting. No production solver edits.
"""
from dataclasses import replace
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import trapezoid

import t171_work_cadence as cadence
import t173_branch_work as replay

ROOT = Path(__file__).resolve().parents[1]
FIELDS = ("particle", "anchor", "storage", "work", "source")


def moments(u, ex, ey, d):
    u, ex, ey = (np.asarray(a, dtype=float) for a in (u, ex, ey))
    if (u.ndim != 2 or u.shape[0] != 6 or u.shape[1] == 0 or ex.shape != u[0].shape
            or ey.shape != ex.shape or not all(np.isfinite(a).all() for a in (u, ex, ey, d))
            or np.any(u[4] >= 1)):
        raise ValueError("invalid state")
    vx, vy, w, xi = u[2:]
    k = .5*(vx*vx + vy*vy)
    power = vx*ex + vy*ey
    dw = (1-w)*(d*ey + power)
    wk = w*k
    return dict(particle=float(np.mean(wk*vx)), anchor=float(np.mean(wk*ey)),
                storage=float(np.mean(wk*xi)), work=float(np.mean(xi*w*power)),
                source=float(np.mean(xi*k*dw)))


def balance(rows, dt):
    if len(rows) < 2 or not np.isfinite(dt) or dt <= 0:
        raise ValueError("invalid clock")
    try:
        a = np.array([[r[k] for k in FIELDS] for r in rows], dtype=float)
    except (KeyError, TypeError) as exc:
        raise ValueError("incomplete samples") from exc
    if a.ndim != 2 or not np.isfinite(a).all():
        raise ValueError("invalid samples")
    p, g, h, w, s = a.T
    scale = float(trapezoid(abs(p)+abs(g)+abs(w)+abs(s), dx=dt))
    if scale <= 0:
        raise ValueError("zero scale")
    delta = float(h[-1]-h[0])
    residual = delta - float(trapezoid(p-g+w+s, dx=dt))
    return dict(delta=delta, residual=residual, scale=scale, error=abs(residual)/scale,
                means={k:float(trapezoid(v)/(len(rows)-1)) for k,v in zip(FIELDS,a.T)})


def sample(box):
    c = box.cfg
    if c.linear or c.eta_i or c.eta_e or not (c.ion_grad_b and c.em and box.stage2):
        raise ValueError("requires the flat-temperature nonlinear EM orbit")
    raw = box.diagnose()[0]
    u = box.ions0.numpy()
    ex, ey = [cadence.gather(f.numpy(), u[0], u[1], c.lx, c.ly) for f in (box.ex, box.ey)]
    r = moments(u, ex, ey, c.d)
    r["anchor_solver"] = float(raw[3]/c.n_ion)
    if abs(r["anchor"]-r["anchor_solver"]) > 1e-12:
        raise ValueError("independent ion anchor differs from solver")
    return r


def trajectory(B, cfg, markers, steps, stop):
    box = B._Device(cfg, "cpu", markers)
    if str(box.dev) != "cpu" or not box.f32:
        raise ValueError("wrong CPU path")
    replay.restore_arrays(box, markers, markers["ions"], markers["ele"])
    rows = [sample(box)]
    for i in range(steps):
        if stop():
            raise replay.Paused()
        box.step()
        rows.append(sample(box))
    return dict(dt=cfg.dt, rows=rows, balance=balance(rows, cfg.dt))


def manufactured(B, odd, r, stop):
    cfg = B.BoxConfig(d=.2, lx=.5, ly=.5, nx=16, ny=16, n_ion=512, n_ele=512,
                      tau=1., beta=.3, sigma=.645, t_end=.1, em=True, ion_grad_b=True,
                      grid_fp32=True, dt_lh=.2/r, modes=((0,2),))
    m = B.load_markers(cfg)
    u = m["ions"]
    j, i = np.indices((16,16))
    u[0] = np.repeat(i.ravel(),2)*cfg.lx/16
    u[1] = np.repeat(j.ravel(),2)*cfg.ly/16
    u[2] = np.tile([1.,-1.],256)
    u[3] = u[5] = 0.
    u[4] = .002*np.cos(4*np.pi*u[1]/cfg.ly) + odd*u[2]
    out = trajectory(B, cfg, m, 16*r, stop)
    row = out["rows"][0]
    out["expected"] = odd/2
    out["analytic_pass"] = abs(row["particle"]-odd/2)<1e-12 and abs(row["anchor"])<1e-9
    return out


def main():
    from opentrap.runctl import Phase, RunReporter
    deps = replay.real_deps(ROOT)
    if deps["pause"].requested():
        return 3
    deps["lower_priority"]("idle")
    dst = ROOT/"findings/t187_ion_flux.json"
    checkpoint = ROOT/"logs/t187_ion_checkpoint.json"
    B, cfg = deps["B"], deps["cfg"]
    keys = ("positive1","positive2","negative1","negative2","branch1","branch2")
    rep = RunReporter(title="T-187 ion energy balance", kind="generic", uses_gpu=False,
                      run_key=f"t187:{ROOT}", artifacts={"output":dst, "state":checkpoint},
                      resume_argv=[sys.executable,"-X","utf8",str(Path(__file__).resolve())],
                      workers=1, workers_max=1)
    rep.plan([Phase("Cases",keys=keys,weights_quality="prior")])

    def stop():
        return deps["pause"].requested() or rep.control().pause
    try:
        meta, ions, ele, _ = replay.read_t172(ROOT,deps,cfg)
        if meta["split_step"] != 39498:
            raise ValueError("unexpected branch")
        sha = replay.driver.sha
        header = dict(branch=meta["branch_sha256"], step=39498, fp=deps["expected_fp"],
                      sources={**deps["sources"], **{Path(f).name:sha(f) for f in
                               (__file__, cadence.__file__, replay.__file__)}})
        state = dict(header=header, runs={})
        if checkpoint.exists():
            state = json.loads(checkpoint.read_bytes())
            if state["header"] != header or not set(state["runs"]) <= set(keys):
                raise ValueError("foreign checkpoint")
        runs = state["runs"]
        B._ensure_warp_init()
        markers = None
        for key in keys:
            if key in runs:
                rep.unit_done("Cases", key, already=True)
                continue
            if stop():
                raise replay.Paused()
            rep.unit_started("Cases",key)
            rep.set_activity(key)
            r = int(key[-1])
            if key.startswith("branch"):
                if markers is None:
                    markers = B.load_markers(cfg)
                    if deps["fingerprint"](markers) != deps["expected_fp"]:
                        raise ValueError("wrong T-168 marker fingerprint")
                    markers.update(ions=ions, ele=ele)
                c = replace(cfg,dt_lh=.2/r)
                runs[key] = trajectory(B,c,{k:v.copy() for k,v in markers.items()},r,stop)
            else:
                runs[key] = manufactured(B,.005 if key.startswith("positive") else -.005,r,stop)
            replay.driver.write_json(checkpoint,state)
            rep.unit_done("Cases",key)
            print(key,runs[key]["rows"][0],runs[key]["balance"],flush=True)
        if runs["branch1"]["rows"][0] != runs["branch2"]["rows"][0]:
            raise ValueError("branch starts differ")
        flags = dict(signed=all(runs[k]["analytic_pass"] for k in keys[:4]),
                     manufactured=all(runs[k]["balance"]["error"] < .01 for k in keys[:4]),
                     evolved=all(runs[k]["balance"]["error"] < .01 for k in keys[4:]))
        verdicts = {k:"HIT" if v else "MISS" for k,v in flags.items()}
        replay.driver.write_json(dst,dict(test="T-187",**state,verdicts=verdicts))
        print(verdicts,flush=True)
    except replay.Paused:
        rep.close(state="paused",message="Saved complete cases")
        return 3
    except Exception as exc:
        rep.close(state="failed",message=str(exc))
        raise
    rep.close(state="finished",message="Saved ion energy balances")
    return 0


if __name__ == "__main__":
    sys.exit(main())
