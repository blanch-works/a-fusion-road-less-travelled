"""T-224. Prompt radial access in an infinite, straight axial field. GPU via launch.py."""
import json
import math
from pathlib import Path

import numpy as np
from scipy.constants import elementary_charge, physical_constants
import warp as wp
import t223_layer as layer

OUT = Path(__file__).resolve().parents[1] / "findings/t224_orbits.json"
Q_OVER_P = 2*elementary_charge/math.sqrt(2*physical_constants["alpha particle mass"][0]
                                        * layer.fuel.E_DT_A*layer.fuel.MEV)


@wp.kernel
def _access(radius: wp.array(dtype=wp.float64), barrier: wp.array(dtype=wp.float64),
            perp: wp.array(dtype=wp.float64), cosine: wp.array(dtype=wp.float64),
            edge: wp.float64, count: wp.array2d(dtype=wp.int32)):
    i, j = wp.tid()
    n = int(0)
    for k in range(cosine.shape[0]):
        if perp[j]*(edge+radius[i]*cosine[k]) >= barrier[i]:
            n += 1
    count[i, j] = n


def gpu_fraction(r, barrier, edge, n):
    # Isotropic directions: absolute cosine to B uniform on [0,1].
    mu = (np.arange(n)+.5)/n
    arrays = [wp.array(x, dtype=wp.float64, device="cuda:0") for x in
              (r, barrier, np.sqrt(1-mu**2), np.cos(np.pi*mu))]
    count = wp.empty((len(r), n), dtype=wp.int32, device="cuda:0")
    wp.launch(_access, (len(r), n), inputs=[*arrays, wp.float64(edge), count], device="cuda:0")
    return count.numpy().sum(axis=1)/(n*n)


def angular(r, barrier, edge, n=4096):
    # Independent angular quadrature: integrate over pitch exactly for each azimuth.
    if np.any(r < 0) or np.any(r >= edge) or np.any(barrier < 0):
        raise ValueError("unphysical radius or flux")
    c = np.cos((np.arange(n)+.5)*math.pi/n)
    z = barrier[:, None]/(edge+r[:, None]*c)
    return np.sqrt(np.maximum(0, 1-z*z)).mean(axis=1)


def field(state, field_T, r):
    n, ti, te = state(r)
    return math.sqrt(field_T**2-2*layer.fuel.MU0*n*(ti+te)*layer.fuel.KEV)


def sample(B, a, name, region, nr, order):
    b, state = layer.profile(B, a, name)
    lo, hi, edge = {"core_to_b": (0., b, b), "core_to_a": (0., b, a),
                    "layer_to_a": (b, a, a)}[region]
    r = lo+(hi-lo)*(np.arange(nr)+.5)/nr
    weights = r*np.array([layer.powers(state, x)[0] for x in r])*(hi-lo)/nr
    nodes, w = np.polynomial.legendre.leggauss(order)

    def flux(x, y):
        z = x+(y-x)*(nodes+1)/2
        return (y-x)*.5*np.dot(w, z*[field(state, B, t) for t in z])

    # Split at the core edge where the pressure slope changes.
    outer = flux(hi, edge) if hi < edge else 0.
    barrier = Q_OVER_P*np.array([flux(x, hi)+outer for x in r])
    return r, barrier, edge, weights


def solve(B, a, name, region, nr, order, n):
    r, barrier, edge, weights = sample(B, a, name, region, nr, order)
    cpu = angular(r, barrier, edge)
    gpu = gpu_fraction(r, barrier, edge, n)
    return dict(fraction=float(np.average(gpu, weights=weights)),
                angular=float(np.average(cpu, weights=weights)),
                max_bin_error=float(max(abs(cpu-gpu))), weight=float(weights.sum()))


def calculate():
    pause = layer.PauseRequest()
    wp.init()
    device = wp.get_device("cuda:0")
    rows = []
    for B, a, _ in layer.base.CYLINDERS[1:]:
        for name in layer.GRADIENTS:
            regions = {}
            for key in ("core_to_b", "core_to_a", "layer_to_a"):
                if pause.requested():
                    raise SystemExit(3)
                coarse = solve(B, a, name, key, 128, 16, 256)
                fine = solve(B, a, name, key, 256, 32, 512)
                fine["grid_shift"] = abs(fine["fraction"]-coarse["fraction"])
                if max(fine["grid_shift"], abs(fine["fraction"]-fine["angular"])) > .002:
                    raise ArithmeticError("integrated fraction differs by >0.002")
                regions[key] = fine
            core, shell = regions["core_to_a"], regions["layer_to_a"]
            total = sum(x["fraction"]*x["weight"] for x in (core, shell))/(core["weight"]+shell["weight"])
            if core["fraction"] > regions["core_to_b"]["fraction"]:
                raise ArithmeticError("access nesting")
            rows.append(dict(B_T=B, name=name, regions=regions, all_to_a=total))
    high = [x["regions"] for x in rows if x["B_T"] == 3.]
    return dict(test="T-224", status="PRELIMINARY", GPU=device.name, rows=rows,
                model="Straight Bz, p+Bz²/(2μ0) constant. No ends, reversal, electric field, "
                "scattering or slowing. a absorbs, b only counts crossings. No closed-field deposition forecast.",
                forecasts=dict(core_to_b_gt_10pct=all(x["core_to_b"]["fraction"] > .1 for x in high),
                               core_to_a_lt_526permille=all(x["core_to_a"]["fraction"] < .526 for x in high)))


if __name__ == "__main__":
    result = calculate()
    tmp = OUT.with_suffix(".tmp")
    tmp.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf8")
    tmp.replace(OUT)
    print(result["GPU"], result["forecasts"])
    for row in result["rows"]:
        print(row["B_T"], row["name"], *(round(x["fraction"], 6) for x in row["regions"].values()),
              round(row["all_to_a"], 6))
