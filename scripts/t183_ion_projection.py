"""T-183. A paired change in ion weights at fixed deposited moments, no time advance.

Run through scripts/launch.py --slot cpu --expect-seconds 90 -- scripts/t183_ion_projection.py
The short launcher-managed job saves the direction and grids for an independent check.
"""
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
import t167_start_audit as deposit
import t173_branch_work as replay
import t177_signed_flux as signed
import t178_mesh_translation as mesh

MOMENTS = ("density", "vx", "vy", "K", "Kvx", "Kvy")


def project(c, ions, check=lambda: None):
    """Return one global perturbation. Use SVD for rank deficient cells."""
    if (ions.shape != (6, c.n_ion) or not np.isfinite(ions).all()
            or not np.any(ions[4]) or np.any(ions[4] >= 1)):
        raise ValueError("invalid ion state")
    x, y, vx, vy, w, _ = ions
    px, py = x * (c.nx / c.lx), y * (c.ny / c.ly)
    ix, iy = np.floor(px).astype(int), np.floor(py).astype(int)
    fx, fy = px - ix, py - iy
    cell = ix % c.nx + c.nx * (iy % c.ny)
    order = np.argsort(cell, kind="stable")
    stops = np.cumsum(np.bincount(cell, minlength=c.nx*c.ny))
    signs = np.random.Generator(np.random.PCG64(183)).choice([-1., 1.], size=c.n_ion)
    u = np.zeros(c.n_ion)
    start = 0
    for j, stop in enumerate(stops):
        if j % 256 == 0:
            check()
        g = order[start:stop]
        start = stop
        if not g.size:
            continue
        a, b = fx[g], fy[g]
        shape = np.column_stack(((1-a)*(1-b), a*(1-b), (1-a)*b, a*b))
        v, r = vx[g], vy[g]
        k = .5*(v*v+r*r)
        moments = np.column_stack((np.ones(len(g)), v, r, k, k*v, k*r))
        mat = (shape[:, :, None]*moments[:, None, :]).reshape(len(g), 24)
        mat = np.column_stack((mat, w[g]))
        left, singular, _ = np.linalg.svd(mat, full_matrices=False)
        basis = left[:, singular > np.finfo(float).eps * max(mat.shape) * singular[0]]
        if basis.shape[1] < len(g):
            # Reproject once to remove roundoff along the strongest constraints.
            z = signs[g]
            z -= basis @ (basis.T @ z)
            u[g] = z - basis @ (basis.T @ z)
    norm = np.linalg.norm(u)
    if not np.isfinite(norm) or norm <= 1e-12:
        raise ValueError("no usable projection")
    u *= .5*np.linalg.norm(w)/norm
    if not np.isfinite(u).all() or np.any(w + np.abs(u) >= 1):
        raise ValueError("invalid perturbed weights")
    return u


def node_moments(c, ions):
    x, y, vx, vy, w, _ = ions
    k = (vx**2 + vy**2)/2
    return {name: deposit.cic_deposit(x, y, w * factor, c.lx, c.ly, c.nx, c.ny)/c.n_ion
            for name, factor in zip(MOMENTS, (1., vx, vy, k, k*vx, k*vy))}


def relative(now, ref):
    delta = np.asarray(now, dtype=float) - ref
    norm = np.linalg.norm(ref)
    if not norm > 0 or not np.isfinite(norm) or not np.isfinite(delta).all():
        raise ValueError("undefined relative error")
    return float(np.linalg.norm(delta)/norm)


def verdicts(rows):
    r = [rows[k] for k in ("plus", "minus")]
    passed = {"variance": all(abs(x["ratio"] - 1.25) < 1e-10 for x in r)}
    for kind, keys, limit in (("moments", MOMENTS, 1e-10), ("fields", ("E", "db"), 1e-5),
                              ("flux", mesh.CHANNELS, 1e-5)):
        passed[kind] = all(0 <= x[kind][k] < limit for x in r for k in keys)
    return {k: "HIT" if v else "MISS" for k, v in passed.items()}


def analyse(root):
    deps = replay.real_deps(root)
    c, B = deps["cfg"], deps["B"]
    def check():
        if deps["pause"].requested():
            raise replay.Paused()
    check()
    meta, ions, ele, _ = replay.read_t172(root, deps, c)
    previous = root / "findings/t177_signed_flux.json"
    orig = json.loads(previous.read_bytes())
    if (meta["split_step"] != mesh.SPLIT or orig["step"] != mesh.SPLIT
            or orig["branch_sha256"] != meta["branch_sha256"]):
        raise ValueError("T-177 branch mismatch")
    marker = B.load_markers(c)
    if deps["fingerprint"](marker) != deps["expected_fp"]:
        raise ValueError("inconsistent ring data")
    B._ensure_warp_init()
    box = B._Device(c, "cpu", marker)
    if not (box.em and box.stage2 and box.f32 and str(box.dev) == "cpu"):
        raise ValueError("unexpected diagnostic path")
    directory = root / "logs/t183"
    directory.mkdir(parents=True, exist_ok=True)
    hashes = {}

    def save(key, **arrays):
        path = directory / (key + ".npz")
        tmp = path.with_suffix(".tmp.npz")
        np.savez(tmp, **arrays)
        tmp.replace(path)
        hashes[key] = replay.driver.sha(path)

    def measure(key, state):
        check()
        replay.check_state(c, state, ele)
        replay.restore_arrays(box, marker, state, ele)
        raw = np.asarray(box.diagnose()[0], dtype=float)
        ex, ey, db = box.fields_numpy()
        fields = dict(E=np.stack((ex, ey)).astype(float), db=np.array(db, dtype=float))
        moments = node_moments(c, state)
        if not np.isfinite(raw).all():
            raise ValueError("invalid diagnostic")
        save(key, **fields, **moments, raw=raw)
        return dict(fields=fields, moments=moments, flux=signed.sums_from_box(c, raw))

    first = measure("base", ions)
    prereq = mesh.prerequisite(first["flux"], orig["cpu_direct"])
    u = project(c, ions, check)
    save("direction", u=u)
    w2 = np.mean(ions[4]**2)
    rows = {}
    for key, sign in (("plus", 1), ("minus", -1)):
        state = ions.copy()
        state[4] += sign*u
        changed = measure(key, state)
        row = {kind: {k: relative(changed[kind][k], v) for k, v in d.items()}
               for kind, d in first.items()}
        row.update(ratio=float(np.mean(state[4]**2)/w2), min_w=float(state[4].min()),
                   max_w=float(state[4].max()), direct=changed["flux"])
        rows[key] = row
    sources = {**deps["sources"], **{Path(p).name: replay.driver.sha(p) for p in
               (__file__, mesh.__file__, signed.__file__, replay.__file__, previous)}}
    return dict(test="T-183", step=mesh.SPLIT, branch_sha256=meta["branch_sha256"],
                seed=183, w2=float(w2), u_rms=float(np.sqrt(np.mean(u**2))),
                original=first["flux"], prerequisite=prereq, rows=rows,
                verdicts=verdicts(rows), archive_sha256=hashes, sources=sources,
                scope="Frozen state only. Higher moments and entropy may change.")


def main():
    try:
        result = analyse(ROOT)
        replay.driver.write_json(ROOT / "findings/t183_ion_projection.json", result)
        print(json.dumps(result["verdicts"]))
        return 0
    except replay.Paused:
        return 3
    except (ValueError, OSError, KeyError, replay.Invalid, replay.Failed, replay.t172.Invalid,
            replay.driver.Invalid) as exc:
        print(f"T-183 failed: {exc}")
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
