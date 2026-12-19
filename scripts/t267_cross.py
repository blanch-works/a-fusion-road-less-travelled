"""Check saved T-267 without importing the generator. CPU seconds via launch.py."""
import json
from itertools import product
from math import isclose, pi, sqrt
from pathlib import Path

import numpy as np


def volume(a, major, d, inner, count):
    # Midpoint cubature of a torus sector with angular width pi.
    t = (np.arange(count) + .5) / count
    r = (a + d * t)[:, None]
    angle = (t - .5 + inner) * pi
    return 2 * pi**2 * d * np.mean(r * (major + r * np.cos(angle)))


def main():
    root = Path(__file__).resolve().parents[1] / "findings"
    rows = json.loads((root / "t267_skin.json").read_bytes())["rows"]
    parents = json.loads((root / "t217_allowance.json").read_bytes())["rows"]
    # Reconstruct heating from full-deposition ignition rows.
    base = {r["B_T"]: r for r in parents if r["case"] == "ignition"
            and r["profile"] == "uniform" and r["reserve"] == 0 and r["deposit"] == 1}
    grid = set(product((2, 2.5, 3), ((1, 1), (.5, 1), (.5, .5)), (1, 1.5), (1, .5, .25)))
    errors = []
    for r in rows:
        b, fields = r["B_T"], tuple(r["Bp_over_B"])
        width, f = r["width_in_rho"], r["p_over_core"]
        grid.remove((b, fields, width, f))
        p = base[b]
        a, major = p["a_m"], p["L_m"] / (2 * pi)
        budget = .8 * ((.1 + .7 * 3.5 / 17.6) * p["fusion_W"] - p["brems_W"])
        assert isclose(budget, r["allowance_W"], rel_tol=1e-12)
        n = p["mean_n_m3"] * f
        speed = sqrt(2 * 12000 * 1.602176634e-19 / (2.514527 * 1.66053906660e-27))
        assert isclose(r["transit_s"], a / speed)
        # NRL Plasma Formulary (2018), ion rate in eV, cm^-3 and proton masses.
        mu = 2.514527 / 1.00727647
        ti = sqrt(mu) * 12000**1.5 / (4.80e-8 * 20 * n * 1e-6)
        assert isclose(ti, r["collision_s"], rel_tol=.005)
        total = 0
        for i, name in enumerate(("inner", "outer")):
            d = width * 2 * 12000 / (b * fields[i] * speed)
            zone = r["zones"][name]
            assert isclose(zone["thickness_m"], d)
            v = np.array([volume(a, major, d, 1-i, k) for k in (32, 128, 512)])
            err = abs(v / zone["volume_m3"] - 1)
            assert np.all(err[1:] < err[:-1] / 15) and err[-1] < 2e-6
            errors.append(err)
            total += v[-1] * 3 * n * 12000 * 1.602176634e-19
        tau = total / budget
        assert isclose(tau, r["required_skin_s"], rel_tol=2e-6)
        assert (tau <= ti) == (r["critical_pressure_fraction_if_collision_clock"] >= f)
        assert tau > 1500 * a / speed
    assert not grid
    print(len(rows), "cases checked. Max relative volume errors", np.max(errors, axis=0))


if __name__ == "__main__":
    main()
