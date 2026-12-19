"""T-171. Direct entropy/work balances on the CPU, with fixed-clock decimation.

Use scripts/launch.py --slot cpu --name T-171 --expect-seconds 60 -- scripts/t171_work_cadence.py
"""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import trapezoid


def entropy(w):
    w = np.asarray(w, dtype=float)
    if not w.size or not np.isfinite(w).all() or np.any(w >= 1):
        raise ValueError("invalid marker weight for entropy")
    return float(np.mean(-np.log1p(-w) - w))


def gather(field, x, y, lx, ly):
    """Independent periodic grid gather. Grid nodes are at integer cell positions."""
    ny, nx = field.shape
    u, v = x * (nx / lx), y * (ny / ly)
    ix, iy = np.floor(u).astype(int), np.floor(v).astype(int)
    a, b = u - ix, v - iy
    return sum(wx * wy * field[(iy + j) % ny, (ix + i) % nx]
               for i, wx in enumerate((1 - a, a)) for j, wy in enumerate((1 - b, b)))


def budget(h, rate, dt, stride):
    h, rate = np.asarray(h, dtype=float), np.asarray(rate, dtype=float)
    if (h.ndim != 1 or h.size < 2 or rate.shape != h.shape or not np.isfinite(h).all()
            or not np.isfinite(rate).all() or not np.isfinite(dt) or dt <= 0
            or not isinstance(stride, (int, np.integer)) or stride < 1 or (len(h) - 1) % stride):
        raise ValueError("invalid trajectory, timestep or stride")
    delta = float(h[-1] - h[0])
    integral = float(trapezoid(rate[::stride], dx=dt * stride))
    scale = float(trapezoid(abs(rate), dx=dt))
    if scale <= 0:
        raise ValueError("zero absolute rate integral")
    residual = delta - integral
    return dict(delta=delta, integral=integral, scale=scale, residual=residual, error=abs(residual)/scale)


def sample(box):
    cfg = box.cfg
    sums, _, _ = box.diagnose()
    u, e = box.ions0.numpy(), box.ele0.numpy()
    # diagnose reconstructs double grid fields from the spectra even on the FP32 path.
    ex, ey = (gather(f.numpy(), u[0], u[1], cfg.lx, cfg.ly) for f in (box.ex, box.ey))
    gi = np.mean(u[4] * ey)
    work = np.mean(u[4] * (ex*u[2] + ey*u[3]))
    ge, qe = sums[8:10] / cfg.n_ele  # tau = 1
    return (entropy(u[4]), entropy(e[2]), cfg.d*gi + work, cfg.d*(ge + cfg.kappa_b*qe),
            work, gi, ge, qe, gi - sums[2]/cfg.n_ion, u[4].min(), u[4].max(), e[2].min(), e[2].max())


def trajectory(single, refinement, pause):
    from opentrap import lhd_box2d as B
    steps = 348 * refinement
    cfg = B.BoxConfig(d=.2, lx=.5, ly=.5, nx=16, ny=16, n_ion=512, n_ele=512,
                      tau=1., beta=.3, sigma=.645, t_end=348*.2/np.sqrt(B.MASS_RATIO_D),
                      em=True, ion_grad_b=True, grid_fp32=single, dt_lh=.2/refinement,
                      modes=((0, 2),), seed_mode=(0, 2), seed_amp=.002, rng_seed=1)
    box = B._Device(cfg, "cpu", B.load_markers(cfg))
    data = [sample(box)]
    for i in range(steps):
        if i % 16 == 0 and pause.requested():
            raise InterruptedError
        box.step()
        data.append(sample(box))
    hi, he, ri, re, work, gi, ge, qe, mismatch, wimin, wimax, wemin, wemax = np.array(data).T
    max_mismatch = float(np.max(abs(mismatch)))
    if max_mismatch > 1e-12:
        raise ValueError(f"independent ion flux disagrees with diagnostic by {max_mismatch}")
    strides = sorted({1, *(n * refinement for n in (1, 3, 29, 87))})
    balances = {str(s): dict(ion=budget(hi, ri, cfg.dt, s), electron=budget(he, re, cfg.dt, s),
                             work=float(trapezoid(work[::s], dx=cfg.dt*s)),
                             drive_i=float(cfg.d*trapezoid(gi[::s], dx=cfg.dt*s)),
                             drive_e=float(cfg.d*trapezoid(ge[::s], dx=cfg.dt*s)),
                             grad_b_e=float(cfg.d*cfg.kappa_b*trapezoid(qe[::s], dx=cfg.dt*s)))
                for s in strides}
    return dict(grid_fp32=single, dt_lh=cfg.dt_lh, steps=steps, dt=cfg.dt,
                production_stride=87*refinement, balances=balances, max_abs_gi_difference=max_mismatch,
                weight_ranges=dict(ion=[wimin.min(), wimax.max()], electron=[wemin.min(), wemax.max()]))


def main():
    from opentrap import lhd_box2d as B
    from opentrap.runctl import PauseRequest
    pause = PauseRequest()
    if pause.requested():
        return 3
    B._ensure_warp_init()
    runs = []
    for single in (False, True):
        for refinement in (1, 2):
            try:
                run = trajectory(single, refinement, pause)
            except InterruptedError:
                return 3
            runs.append(run)
            print(single, run["dt_lh"], [(s, b["ion"]["error"], b["electron"]["error"])
                                        for s, b in run["balances"].items()], flush=True)
    fine = [r["balances"] for r in runs if r["dt_lh"] == .1]
    flags = dict(dense_below_one_percent=all(b["1"][k]["error"] < .01 for b in fine
                                             for k in ("ion", "electron")),
                 sparse_ion_above_five_percent=all(b["174"]["ion"]["error"] > .05 for b in fine))
    result = dict(test="T-171", runs=runs, forecasts=flags, verdict="HIT" if all(flags.values()) else "MISS")
    dst = Path(__file__).resolve().parents[1] / "findings" / "t171_work_cadence.json"
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(result, indent=1, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(dst)
    print(flags, result["verdict"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
