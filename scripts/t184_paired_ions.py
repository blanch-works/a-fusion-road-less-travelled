"""T-184. Cancellation of co-located ion pairs through the nonlinear stepper.

Launcher: --slot cpu --expect-seconds 90 -- scripts/t184_paired_ions.py
"""
from dataclasses import replace
from pathlib import Path
import json
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from opentrap import lhd_box2d as B
from opentrap.runctl import PauseRequest
import t171_work_cadence as work
import t172_dense_run as io
import t183_ion_projection as projection

ARMS = ("base", "twins", "plus", "minus")
KEYS = ("E", "db", "gi", "qi", "ge", "qe")
STEPS = 87


def arms(ions, u):
    if ions.ndim != 2 or ions.shape[0] != 6 or u.shape != (ions.shape[1],):
        raise ValueError("unexpected state or perturbation shape")
    if not np.isfinite(ions).all() or not np.isfinite(u).all() or np.any(ions[4]+abs(u) >= 1):
        raise ValueError("invalid pair")
    plus, minus = ions.copy(), ions.copy()
    plus[4] += u
    minus[4] -= u
    return dict(base=ions, twins=np.concatenate((plus, minus), axis=1), plus=plus, minus=minus)


def trajectory(c, m, check):
    c = replace(c, n_ion=m["ions"].shape[1])
    box = B._Device(c, "cpu", m)
    if str(box.dev) != "cpu" or not (box.em and box.stage2) or box.f32 != c.grid_fp32:
        raise ValueError("unexpected box path")
    if not np.array_equal(box.ions0.numpy(), m["ions"]):
        raise ValueError("initial state mismatch")
    rows = {key: [] for key in KEYS}
    for step in range(STEPS+1):
        check()
        if step:
            box.step()
        sums = box.diagnose()[0]
        x, y, db = box.fields_numpy()
        rows["E"].append(np.stack((x, y)))
        rows["db"].append(db.copy())
        for key, i, n in (("gi", 2, c.n_ion), ("qi", 3, c.n_ion), ("ge", 8, c.n_ele), ("qe", 9, c.n_ele)):
            rows[key].append(sums[i]/n)
    return {k: np.asarray(v, dtype=float) for k, v in rows.items()}


def score(states, series, tol):
    w = {k: states[k][4] for k in ARMS}
    h = {k: work.entropy(w[k]) for k in ARMS}
    pooled = (h["plus"] + h["minus"])/2
    variance = float(np.mean(w["twins"]**2)/np.mean(w["base"]**2))
    orig, twins, p, m = (series[k] for k in ARMS)
    for key in KEYS:
        for row in (orig, twins, p, m):
            a = row[key]
            if a.shape != orig[key].shape or len(a) != STEPS + 1 or not np.isfinite(a).all():
                raise ValueError("invalid history " + key)
    rel = projection.relative
    delta = {k: rel(twins[k], orig[k]) for k in KEYS}
    initial = {k: rel(series[k]["E"][0], orig["E"][0]) for k in ("plus", "minus")}
    split = float(np.linalg.norm(p["E"]-m["E"])/np.linalg.norm(orig["E"]))
    even = (p["qe"]+m["qe"])/2
    passed = dict(pooled=abs(h["twins"]/pooled-1)<1e-12 and abs(variance-1.25)<1e-10,
                  cancellation=max(delta.values())<tol,
                  separation=max(initial.values())<tol and split>.01)
    return dict(tolerance=tol, entropy=h, mean_square_ratio=variance, twin_relative=delta,
                initial_relative=initial, separate_E_difference=split,
                even_qe_relative=rel(even, orig["qe"]), even_qe_mean_change=float(np.mean(even-orig["qe"])),
                verdicts={k:"HIT" if x else "MISS" for k,x in passed.items()})


def main():
    pause = PauseRequest()
    def check():
        if pause.requested():
            raise projection.replay.Paused()
    check()
    base = io.real_deps(ROOT / "findings/t145_lhd_box.json")["cfg"]
    c = replace(base, nx=8, ny=8, lx=base.lx*8/base.nx, ly=base.ly*8/base.ny,
                n_ion=8192, n_ele=8192, seed_mode=(1, 2), seed_amp=.002, seed_noise=.001,
                track_modes=((1, 2),), t_end=STEPS*base.dt, diag_every=1)
    if c.n_steps != STEPS or c.linear or c.tau != 1 or c.dt_lh != .2 or not c.ion_grad_b:
        raise ValueError("invalid wave configuration")
    B._ensure_warp_init()
    markers = B.load_markers(c)
    phase = 2*np.pi*(markers["ele"][0]/c.lx+2*markers["ele"][1]/c.ly)
    markers["ele"][2] = .001*np.sin(phase)
    states = arms(markers["ions"], projection.project(c, markers["ions"], check))
    out = ROOT / "logs/t184"
    out.mkdir(parents=True, exist_ok=True)
    sources = {Path(x).name: io.sha(x) for x in (__file__, B.__file__, projection.__file__, work.__file__, io.__file__)}
    record = dict(test="T-184", sources=sources, electron_seed="0.001 sin(2π(x/Lx + 2y/Ly))", results={})
    for single in (False, True):
        cfg = replace(c, grid_fp32=single)
        grid = "single" if single else "double"
        histories, hashes = {}, {}
        for key in ARMS:
            check()
            path = out / f"{grid}_{key}.npz"
            token = json.dumps([sources, cfg.to_dict(), key, projection.replay.array_sha(states[key]),
                                projection.replay.array_sha(markers["ele"])], sort_keys=True)
            if path.exists():
                if io.sha(path) != path.with_suffix(".sha").read_text():
                    raise ValueError(f"damaged checkpoint {path}")
                with np.load(path, allow_pickle=False) as f:
                    if str(f["token"]) != token:
                        raise ValueError(f"checkpoint differs {path}")
                    data = {k: f[k] for k in KEYS}
            else:
                data = trajectory(cfg, dict(markers, ions=states[key]), check)
                tmp = path.with_suffix(".tmp.npz")
                np.savez(tmp, token=token, initial_weights=states[key][4], **data)
                path.with_suffix(".sha").write_text(io.sha(tmp))
                tmp.replace(path)
            hashes[key] = io.sha(path)
            histories[key] = data
            print(grid, key, hashes[key][:12], flush=True)
        result = score(states, histories, 1e-5 if single else 1e-10)
        record["results"][grid] = dict(config=cfg.to_dict(), archives=hashes, **result)
        print(grid, result["verdicts"], flush=True)
    io.write_json(ROOT / "findings/t184_paired_ions.json", record)
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except projection.replay.Paused:
        raise SystemExit(3)
