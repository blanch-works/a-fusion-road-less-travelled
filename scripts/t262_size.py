"""One metre from a parallel first wall to the nearest SLAM-A filament, fixed fusion power."""
from hashlib import sha256
import io
import json
from math import isclose, sqrt
from pathlib import Path

import numpy as np
from scipy.constants import e, mu_0
from scipy.optimize import brentq

from t260_archive import ROOT, read_entries


def check(a, b):
    if not isclose(a, b, rel_tol=1e-9):
        raise ArithmeticError((a,b))


def moments(s, v):
    """Piecewise linear V(s), broad shape 1-s², s = rho²."""
    if np.any(np.diff(v) <= 0) or np.any(np.diff(s) <= 0):
        raise ValueError("non-monotonic volume")
    def integrate(F):
        return np.sum(np.diff(F) * np.diff(v) / np.diff(s))
    return integrate(s-s**3/3), integrate(s-2*s**3/3+s**5/5)


def main():
    data = ROOT/"findings"
    paths = [data/name for name in ("t254_linked_pressure.json", "t257_linked_budget.json",
             "t259_drift.json", "t260_slam.json", "t261_clearance.json")]
    ref, budget, pump, shape, coil = [json.loads(p.read_bytes()) for p in paths]
    sources = {p.name:sha256(p.read_bytes()).hexdigest() for p in paths+[Path(__file__)]}
    for rec, key in ((shape,paths[0]), (coil,paths[3]), (pump,paths[1])):
        if sources[key.name] != rec["sources"][key.name]:
            raise ValueError(key.name)
    key = "magnetic_well_gvec_best.npz"
    raw, = [b for k,b in read_entries() if k.endswith("/"+key)]
    if sha256(raw).hexdigest() != shape["sources"][key]:
        raise ValueError(key)
    with np.load(io.BytesIO(raw),allow_pickle=False) as f:
        j = json.loads(str(f["metadata"]))["labels"].index("SLAM_BEST")
        s, vol = np.r_[0., f["rho"]**2], np.r_[0., f["V"][j]]
    check(s[-1], 1.)
    check(vol[-1], shape["archived_volume_m3"])
    a, b = moments(s, s)
    check(a, 2/3)
    check(b, 8/15)
    m1, m2 = moments(s, vol/vol[-1])
    keep = np.r_[np.arange(0, len(s)-1, 2), len(s)-1]
    coarse = moments(s[keep], vol[keep]/vol[-1])
    if max(abs(x/y-1) for x,y in zip(coarse,(m1,m2))) > .001:
        raise ValueError("volume resolution")
    p_ref = 2*2e20*30000*e
    v_ref = ref["reference_m3"]
    check(1.5*p_ref*v_ref*a/sqrt(b), budget["stored_thermal_J"])
    target = pump["rows"]["nominal"]["ceiling_free_W"]
    q10, = [r["cap_W"] for r in budget["cases"]["Q10"] if r["unreturned_W"]==40e6]
    cap = q10-target
    check(budget["stored_thermal_J"]/cap, pump["rows"]["nominal"]["linked_parity_s"])
    area = shape["plasma_area_m2"]
    slope = shape["geometry"][-1]["fourier"]["area_slope"]*shape["scale"]
    gap = coil["levels"][-1]["min_sampled_m"]
    build = 1.
    rows = []
    for wall in shape["walls"]:
        demand = wall["required_area_m2"]
        # A*k² + slope*k*(gap*k - build) = demand.
        x, y = area+slope*gap, slope*build
        k = (y+sqrt(y*y+4*x*demand))/(2*x)
        check(k, brentq(lambda r: (demand-area*r*r)/(slope*r)+build-gap*r, 1., 2.))
        offset = gap*k-build
        if not 0 < offset < k*coil["levels"][-1]["focus_m"]:
            raise ValueError("offset outside local range")
        v = v_ref*k**3
        peak = p_ref/sqrt(m2*k**3)
        stored = 1.5*peak*m1*v
        check(peak**2*m2*v, p_ref**2*v_ref)
        check(stored/(stored/cap)+target, q10)
        row = dict(limit_W_m2=wall["limit_W_m2"], length_scale=k, wall_offset_m=offset,
                   scaled_plasma_spans_m=[d*k for d in shape["scaled_sampled_spans_m"]],
                   volume_m3=v, peak_Pa=peak, beta_at_25T=2*mu_0*peak*(shape["mirror_ratio"]/25)**2,
                   stored_J=stored, q10_s=stored/q10, parity_s=stored/cap,
                   surplus_to_open_1s_W=cap-stored/1.)
        print(row)
        rows.append(row)
    doc = dict(test="T-262", sources=sources, moments=[m1,m2], coarse=coarse,
               build_m=build, match_cap_W=cap, rows=rows,
               scope="Optimistic sizes only. Fixed profile on scaled vacuum geometry.")
    dest = data/"t262_size.json"
    if dest.exists():
        raise FileExistsError(dest)
    tmp = dest.with_suffix(".tmp")
    tmp.write_text(json.dumps(doc, indent=2, allow_nan=False)+"\n", encoding="utf8")
    tmp.replace(dest)


if __name__ == "__main__":
    main()
