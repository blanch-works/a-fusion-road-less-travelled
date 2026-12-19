"""SLAM-A vacuum geometry at T-254's illustrative volume. No field or orbit solve.

Run with the archived byte ranges in t260_archive.py and h5py 3.16.
The local h5py target is isolated from the solver environment.
"""
from hashlib import sha256
import io
import json
import sys
from math import pi, isclose
from pathlib import Path

import numpy as np
from scipy.constants import mu_0
from scipy.signal import resample

from t260_archive import LOG, ROOT, URL, read_entries

sys.path.append(str(LOG/"t260_lib"))
import h5py


def check(a, b, rel=1e-10):
    if not isclose(a, b, rel_tol=rel, abs_tol=1e-12):
        raise ValueError((a, b))


def diff(p, axis):
    n = p.shape[axis]
    k = np.fft.fftfreq(n, 1/n)
    k[n//2] = 0
    shape = [1, 1, 1]
    shape[axis] = n
    return np.fft.ifft(np.fft.fft(p, axis=axis)*(1j*k.reshape(shape)), axis=axis).real


def dot(a, b):
    return np.einsum("...i,...i->...", a, b)


def surface(p):
    """One periodic grid over the full torus. Orient normals by positive volume."""
    u, v = diff(p, 0), diff(p, 1)
    jac = np.cross(u, v)
    volume = (2*pi)**2*dot(p, jac).mean()/3
    da = np.linalg.norm(jac, axis=-1)
    if da.min() <= 0 or not np.isfinite(da).all() or not volume:
        raise ValueError("degenerate surface")
    n = jac*np.sign(volume)/da[..., None]
    # For regular parallel surfaces the area scales by (1+k1*t)(1+k2*t).
    e, f, g = -dot(n, diff(u, 0)), -dot(n, diff(u, 1)), -dot(n, diff(v, 1))
    two_h = (e*dot(v, v) + g*dot(u, u) - 2*f*dot(u, v))/da**2
    gauss = (e*g-f**2)/da**2
    kmin = np.min(two_h/2 - np.sqrt(np.maximum(0., (two_h/2)**2-gauss)))
    if kmin >= 0:
        raise ValueError("missing inner curvature")
    return dict(volume=abs(volume), area=(2*pi)**2*da.mean(),
                area_slope=(2*pi)**2*(two_h*da).mean(),
                gauss_integral=(2*pi)**2*(gauss*da).mean(), focal=-1/kmin)


def mesh(p):
    """Independent triangle area and tetrahedron volume, with periodic closure."""
    b, c = np.roll(p, -1, 0), np.roll(p, -1, 1)
    d = np.roll(b, -1, 1)
    normals = [np.cross(b-p, d-p), np.cross(d-p, c-p)]
    return dict(area=sum(np.linalg.norm(n, axis=-1).sum() for n in normals)/2,
                volume=abs(sum(dot(p, n).sum() for n in normals))/6)


def analytic():
    u, v = np.meshgrid(np.arange(64)*2*pi/64, np.arange(32)*2*pi/32, indexing="ij")
    r = 3 + np.cos(v)
    p = np.stack([r*np.cos(u), r*np.sin(u), np.sin(v)], axis=-1)
    for points in (p, p[::-1]):
        s = surface(points)
        for key, expected in dict(area=12*pi*pi, volume=6*pi*pi, area_slope=12*pi*pi,
                                  focal=2., gauss_integral=0.).items():
            check(s[key], expected)


def main():
    analytic()
    ref = ROOT/"findings/t254_linked_pressure.json"
    old = json.loads(ref.read_bytes())
    broad, = [c for c in old["rows"] if c["m"] == 1]
    check(old["reference_W"], 3e9)
    records = {Path(path).name: data for path, data in read_entries()}
    sources = {p.name: sha256(p.read_bytes()).hexdigest() for p in
               (ref, Path(__file__), Path(__file__).with_name("t260_archive.py"))}

    def read(name):
        data = records[name]
        sources[name] = sha256(data).hexdigest()
        return data

    def arrays(name, keys):
        with np.load(io.BytesIO(read(name+".npz")), allow_pickle=False) as d:
            return [d[k] for k in keys.split()]

    nc, = [k for k in records if k.endswith(".nc") and "SLAM_1p0_128_0p65" in k]
    with h5py.File(io.BytesIO(read(nc)), "r") as h:
        p = h["pos"][()]
        if p.shape != (128,48,3) or int(h["nfp"][()]) != 2:
            raise ValueError("wrong boundary")
        for key, n in (("zeta", 128), ("theta", 48)):
            np.testing.assert_allclose(h[key][()], np.arange(n)*2*pi/n, atol=1e-12)
    np.testing.assert_allclose(p[64:], p[:64]*[-1,-1,1], atol=1e-7)
    levels = []
    for k in (1, 2, 4):
        points = resample(resample(p, 128*k, axis=0), 48*k, axis=1)
        levels.append(dict(factor=k, fourier=surface(points), triangles=mesh(points)))
    s = levels[-1]["fourier"]
    for key in ("volume", "area", "area_slope"):
        check(s[key], levels[-2]["fourier"][key], 1e-3)
    for key in ("volume", "area"):
        check(s[key], levels[-1]["triangles"][key], .002)
    if abs(s["gauss_integral"]) > .01:
        raise ValueError("torus curvature closure")
    meta, vol, well, dv, b2, db2 = arrays("magnetic_well_gvec_best",
        "metadata V desc_style_well V_r B2_avg B2_avg_r")
    j = json.loads(str(meta))["labels"].index("SLAM_BEST")
    check(vol[j,-1], s["volume"], .02)
    check(well[j,-1], vol[j,-1]*db2[j,-1]/(dv[j,-1]*b2[j,-1]), .001)
    orig, = arrays("magnetic_well_desc_original","magnetic_well_desc_original")
    rho, ripple = arrays("effective_ripple_gvec_SLAM_BEST_rho0p8_mnf3", "rho ripple")
    rr, ro = arrays("effective_ripple_desc_original", "rho ripple_desc_original")
    check(rho.item(), .8)
    op, = ro[np.isclose(rr, .8)]
    axis, = arrays("axis_B_data", "slam_B_axis")
    field = json.loads(read("axis_B_metrics.json"))["SLAM"]
    check(axis.max(), field["B_axis_max"])
    check(axis.min(), field["B_axis_min"])
    ratio = axis.max()/axis.min()
    scale = (old["reference_m3"]/s["volume"])**(1/3)
    area = s["area"]*scale**2
    neutron = old["reference_W"]*14.1/17.6
    walls = []
    for limit in (3e6, 2e6):
        distance = max(0., (neutron/limit-area)/(scale*s["area_slope"]))
        walls.append(dict(limit_W_m2=limit, required_area_m2=neutron/limit,
                          formal_offset_m=distance, past_sampled_focus=bool(distance>s["focal"]*scale)))
    doc = dict(test="T-260", archive=URL, sources=sources, geometry=levels,
               archived_volume_m3=vol[j,-1], scale=scale, plasma_area_m2=area,
               scaled_sampled_spans_m=(scale*np.ptp(p, axis=(0,1))).tolist(), plasma_proxy_W_m2=neutron/area,
               focus_m=s["focal"]*scale, walls=walls,
               min_axis_T=axis.min(), max_axis_T=axis.max(), mirror_ratio=ratio,
               pressure_Pa=broad["peak_Pa"], beta_at_25T=2*mu_0*broad["peak_Pa"]/(25/ratio)**2,
               well_edge=well[j,-1], precursor_well_edge=orig[-1],
               ripple_08=ripple.item(), precursor_ripple_08=op, ripple_ratio=ripple.item()/op,
               scope="Vacuum geometry. Offset assumes a smooth parallel torus before any fold or contact.")
    print(doc)
    dest = ref.with_name("t260_slam.json")
    if dest.exists():
        raise FileExistsError(dest)
    tmp = dest.with_suffix(".tmp")
    tmp.write_text(json.dumps(doc, indent=2, allow_nan=False)+"\n", encoding="utf8")
    tmp.replace(dest)


if __name__ == "__main__":
    main()
