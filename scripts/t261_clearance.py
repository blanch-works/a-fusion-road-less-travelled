"""SLAM-A centreline clearance and vacuum-axis field check, no orbit integration."""
from hashlib import sha256
import io
import json
from math import pi
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from t260_slam import ROOT, LOG, check, h5py, read_entries, resample, surface


def contour(b, n):
    t = np.arange(n)*2*pi/n
    np.testing.assert_allclose(b["_shift"][()], 0.)
    np.testing.assert_allclose(b["_rotmat"][()].reshape(3,3), np.eye(3))
    if b["__class__"][()] == b"desc.coils.FourierXYZCoil":
        xyz = []
        for key in ("_X", "_Y", "_Z"):
            m = b[key+"_basis/_modes"][()][:, 2]
            arg = t[:, None]*abs(m)
            xyz.append(np.where(m < 0, np.sin(arg), np.cos(arg)) @ b[key+"_n"][()])
        return np.stack(xyz, axis=1)
    if b["__class__"][()] != b"desc.coils.FourierPlanarCoil":
        raise ValueError("unsupported winding")
    radius, = b["_r_n"][()]
    normal = b["_normal"][()]
    check(np.linalg.norm(normal), 1.)
    x = np.cross(normal, [0.,1.,0.])
    x /= np.linalg.norm(x)
    y = np.cross(normal, x)
    return b["_center"][()] + radius*(np.cos(t[:,None])*x + np.sin(t[:,None])*y)


def windings(path, n):
    with h5py.File(path, "r") as f:
        for idx, nfp in enumerate((2,2,2,1)):
            group = f[f"_coils/{idx}"]
            if int(group["_NFP"][()]) != nfp or not group["_sym"][()]:
                raise ValueError("symmetry")
            for b in group["_coils"].values():
                if not isinstance(b, h5py.Group):
                    continue
                curve = contour(b, n)
                for rotation in ([1,1,1], [-1,-1,1])[:nfp]:
                    for mirror in (1,-1):
                        yield b.name, curve*rotation*[1,mirror,mirror], mirror*b["_current"][()]


def field(points, coils):
    # Periodic Biot-Savart quadrature with spectral tangent.
    paths = np.array([c for _, c, _ in coils])
    n = paths.shape[1]
    mode = np.fft.fftfreq(n, 1/n)
    tangent = np.fft.ifft(1j*mode[None,:,None]*np.fft.fft(paths, axis=1), axis=1).real
    source = tangent*np.array([a for _,_,a in coils])[:,None,None]*(2*pi*1e-7/n)
    out = []
    for point in points:
        d = point-paths
        inv = np.einsum("ijk,ijk->ij",d,d)**(-1.5)
        out.append(np.einsum("ij,ijk->k",inv,np.cross(source,d)))
    return np.array(out)


def main():
    path = LOG/"t259_SLAM-field-09-09-26_2.h5"
    if sha256(path.read_bytes()).hexdigest() != "22e1777fa06adbd7436e3c0a7d34fbef90ad6578d32ad62d5960cc3eb213e2b8":
        raise ValueError("coil archive")
    parent = ROOT/"findings/t260_slam.json"
    score = json.loads(parent.read_bytes())
    entries = {k.split("/")[-1]: v for k,v in read_entries()}
    nc, = [k for k in score["sources"] if k.endswith(".nc")]
    for k in (nc,"axis_B_data.npz"):
        if sha256(entries[k]).hexdigest() != score["sources"][k]:
            raise ValueError(k)
    with h5py.File(io.BytesIO(entries[nc]), "r") as h:
        p = h["pos"][()]
    with np.load(io.BytesIO(entries["axis_B_data.npz"]), allow_pickle=False) as f:
        angle, r, z, reference = [f["slam_"+k+"_axis"] for k in ("phi","r","z","B")]
    axis = np.stack([r*np.cos(angle), r*np.sin(angle), z], axis=1)
    t = np.arange(64)*2*pi/64
    ring = np.stack([np.cos(t),np.sin(t),np.zeros_like(t)],axis=1)
    np.testing.assert_allclose(field([[0,0,1]], [("ring",ring,1e6)])[0],
                               [0,0,.2*pi/2**1.5], atol=1e-14)
    scale = score["scale"]
    results = []
    for k in (1,2,4,8):
        coils = list(windings(path,64*k))
        if len(coils) != 66:
            raise ValueError(len(coils))
        stride = 1 if k == 4 else 16
        b = field(axis[::stride], coils)
        err = abs(np.linalg.norm(b,axis=1)/reference[::stride]-1).max()
        print(k, "axis samples",len(b),"worst relative error",err)
        if err > .01:
            raise ValueError("axis mismatch")
        points = resample(resample(p,128*k,axis=0),48*k,axis=1)
        tree = cKDTree(points.reshape(-1,3))
        gaps = {}
        for label, curve, _ in coils:
            gaps[label] = min(gaps.get(label,np.inf),tree.query(curve)[0].min()*scale)
        closest = min(gaps, key=gaps.get)
        geo = surface(points)
        results.append(dict(factor=k, samples=len(b), max_axis_relative_error=err,
                            min_sampled_m=gaps[closest], closest=closest,
                            min_by_family_m=[min(v for key,v in gaps.items()
                                            if key.startswith(f"/_coils/{i}/")) for i in range(4)],
                            focus_m=scale*geo["focal"]))
    last, prev = results[-1], results[-2]
    if abs(last["min_sampled_m"]-prev["min_sampled_m"]) > .01:
        raise ArithmeticError("refine distances")
    gap = last["min_sampled_m"]
    rows = [dict(limit_W_m2=w["limit_W_m2"], formal_offset_m=w["formal_offset_m"],
                 remaining_to_filament_m=gap-w["formal_offset_m"],
                 before_sampled_focus=bool(w["formal_offset_m"] < last["focus_m"]))
            for w in score["walls"]]
    print(last, rows)
    doc = dict(test="T-261", sources={q.name: sha256(q.read_bytes()).hexdigest()
               for q in (parent,path,Path(__file__),Path(__file__).with_name("t260_slam.py"),
                         Path(__file__).with_name("t260_archive.py"))},
               levels=results, walls=rows, scope="Sampled upper bounds on uniform build, no winding pack.")
    dest = parent.with_name("t261_clearance.json")
    if dest.exists():
        raise FileExistsError(dest)
    tmp = dest.with_suffix(".tmp")
    tmp.write_text(json.dumps(doc,indent=2,allow_nan=False)+"\n",encoding="utf8")
    tmp.replace(dest)


if __name__ == "__main__":
    main()
