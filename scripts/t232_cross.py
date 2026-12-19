"""Read-only CPU check of T-232 raw orbits. Reuse only T-231 initial conditions."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from scipy.special import roots_jacobi

from t231_equilibrium import launch

if not __debug__:
    raise RuntimeError("Requires assertions")


def read(path):
    return json.loads(Path(path).read_bytes())


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def same(x, y, atol=1e-13):
    np.testing.assert_allclose(x, y, atol=atol, rtol=1e-12, equal_nan=False)


def position(x):
    rr = np.sum(x[:, :2]**2, axis=1)
    return rr, rr + (x[:, 2] / 5)**2


def canonical(x, v, field):
    rr, s = position(x)
    return (np.cross(x, v)[:, 2] + 1.602176634e-19 / 6.644657345e-27 * field * rr * (s - 1)) / speed


def accessible(field, order):
    # For p^2 births, u=s and mu=z/(c sqrt(s)) have independent beta weights.
    # v_phi/v is uniform on [-1,1]. Integrate the allowed angular interval exactly.
    t, a = roots_jacobi(order, 2, 2.5)
    mu, b = roots_jacobi(order, 2, 2)
    u = (1 + t[:, None]) / 2
    radius = np.sqrt(u * (1 - mu**2))
    gyroradius = 6.644657345e-27 * speed / (2 * 1.602176634e-19 * field)
    drift = radius**2 * (1 - u) / (2 * gyroradius)
    prob = np.clip((1 + (1 - drift) / radius) / 2, 0, 1)
    return float((a / a.sum()) @ prob @ (b / b.sum()))


N = 16384
speed = np.sqrt(7e6 * 1.602176634e-19 / 6.644657345e-27)


def main():
    initial, velocity = launch(4*N)
    assert np.all(position(initial)[1] < 1)
    same(np.linalg.norm(velocity, axis=1) / speed, 1.)
    pre = sys.argv[1:] == ["--preflight"]
    assert pre or len(sys.argv) == 1
    budget = read("findings/t231_budget.json")["rows"]
    sources = {path: sha(path) for path in (
        "scripts/t232_prompt.py", "scripts/t231_equilibrium.py", "scripts/t231_budget.py",
        "findings/t231_equilibrium.json", "findings/t231_budget.json")}
    if not pre:
        result = read("findings/t232_prompt.json")
        assert result["test"] == "T-232" and result["sources"] == sources
        assert result["horizon_s"] == 5e-6 and "4060 Ti" in result["gpu"]
        assert len(result["rows"]) == 2

    fractions = []
    for i, field in enumerate((3, 4)):
        b = budget[i]
        assert b["B_T"] == field and b["assumed_seconds"] == .578
        required = ((b["thermal_J"] / (.578 * .8) + b["brems_W"]) / b["fusion_W"] - .1) * 17.6 / 3.5
        same(required, b["required_fraction"])
        p0 = canonical(initial, velocity, field)
        bounds = [accessible(field, order) for order in (256, 512)]
        sample = np.mean(abs(p0) <= 1)
        padded = np.mean(abs(p0) <= 1.001)
        print(field, "T crossing limit", 1-required, "accessible at most", bounds,
              "sample", sample, "sample including 0.001 drift allowance", padded)
        assert abs(bounds[0] - bounds[1]) < .0001 and abs(sample - bounds[1]) < .005
        if pre:
            continue
        row = result["rows"][i]
        assert row["B_T"] == field and 0 <= row["max_reference_error_m"] < 1e-4
        assert len(row["refinements"]) == 2
        fs, shifts = [], []
        for rec, n in zip(row["refinements"], (25000, 50000)):
            assert rec["n_steps"] == n and rec["count"] == 4*N
            same(rec["dt_s"], 5e-6/n, 0.)
            hits, pushes, sec, emax, pmax = [], 0, 0., 0., 0.
            for j in range(4):
                key = f"{field}T_{n}_{j}"
                path = Path("logs/t232") / key
                meta = read(path.with_suffix(".json"))
                raw = path.with_suffix(".npz")
                assert meta["sha256"] == sha(raw) and meta["sources"] == sources and meta["key"] == key
                with np.load(raw, allow_pickle=False) as z:
                    x, v, k = z["x"], z["v"], z["steps"]
                    assert x.shape == v.shape == (N, 3) and k.shape == (N,)
                    assert np.isfinite(x).all() and np.isfinite(v).all()
                    hit = position(x)[1] >= 1
                    assert np.array_equal(hit, z["hit"]) and meta["hits"] == hit.sum()
                    assert k.dtype.kind in "iu" and np.all((1 <= k) & (k <= n)) and np.all(k[~hit] == n)
                    assert meta["pushes"] == k.sum() and 0 < float(z["seconds"]) == meta["kernel_s"]
                    start = p0[j*N:(j+1)*N]
                    assert np.all(abs(start[hit]) <= 1.001)
                    e = (np.linalg.norm(v, axis=1)/speed)**2 - 1
                    p = canonical(x, v, field) - start
                    same(e, z["energy"])
                    same(p, z["angular"])
                    same(abs(e).max(), meta["energy"])
                    same(abs(p).max(), meta["angular"])
                    emax, pmax = max(emax, abs(e).max()), max(pmax, abs(p).max())
                    pushes += int(k.sum())
                    sec += float(z["seconds"])
                    hits.append(int(hit.sum()))
            assert emax < 1e-9 and pmax < .001
            assert rec["hits"] == hits and rec["pushes"] == pushes
            same([emax, pmax, sec, pushes/sec], [rec["max_energy"], rec["max_angular"], rec["kernel_s"], rec["pushes_per_s"]])
            f = sum(hits)/(4*N)
            same([f, hits[0]/N], [rec["F"], rec["F_small"]])
            shifts.append(abs(f-hits[0]/N))
            fs.append(f)
            print(field, n, hits, "F", f, "pushes/s", pushes/sec, "drifts", emax, pmax)
        shift = max(*shifts, abs(fs[1]-fs[0]))
        assert shift < .01 and max(fs) <= padded
        margin = 1-required-f
        same([shift, f, required, margin], [row["max_shift"], row["F"], row["required_fraction"], row["immediate_loss_margin"]])
        assert row["immediate_loss_model"] == ("unresolved" if abs(margin) <= .01 else
                                              "fails" if margin < 0 else "survives prompt screen")
        print("max shift", shift, "margin", margin, row["immediate_loss_model"])
        fractions.append(f)
    if not pre:
        assert result["forecasts"] == {"over_five_pct": fractions[0] > .05, "lower_at_4T": fractions[1] < fractions[0]}
    print("PREFLIGHT PASS" if pre else "PASS")


if __name__ == "__main__":
    main()
