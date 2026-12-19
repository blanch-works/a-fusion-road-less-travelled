"""Bounded transverse mode check beyond T-216's first harmonic. CPU launcher."""
import json
import math
from pathlib import Path

from scipy.optimize import root
from opentrap.disp_lhd import LayerParams, dispersion
from opentrap.runctl import PauseRequest
import t216_lattice as lattice

MODES = {"small": range(2, 7), "strip": [*range(26, 33), 40, 48]}
CASES = {"J": (0., .5), "W": (.5, 0.), "split": (.25, .25)}


def check(ee, ei, k, mode):
    p = LayerParams(drift=.2, tau=1., beta_i=.15, sigma=.645, ions="magnetised",
                    eta_e=ee, eta_i=ei, mass_ratio=3670.48, ion_panels=2.)
    start = [mode["frame"], mode["gamma"]]
    def system(x):
        z = dispersion(p, k*math.sqrt(2/3670.48), complex(x[0]+.2*k,x[1])/math.sqrt(3670.48))
        return z.real, z.imag
    fit = root(system, start, tol=1e-11)
    shift = float(max(abs(fit.x-start)))
    residual = float(max(map(abs, system(fit.x))))
    if not (shift < 1e-5 and residual < 1e-6):
        raise ArithmeticError((k, start, shift, residual))
    return dict(shift=shift, residual=residual)


def calculate():
    results = {}
    stop = PauseRequest()
    for case, (ee, ei) in CASES.items():
        results[case] = {}
        for label, indices in MODES.items():
            rows = []
            for m in indices:
                if stop.requested():
                    raise SystemExit(3)
                rows.append(lattice.sample(.2, ee, ei, lattice.LENGTHS[label], m))
            peak = max((dict(m=r["m"], k=r["k"], **z) for r in rows for z in r["roots"]),
                       key=lambda z:z["gamma"])
            early = max((z["gamma"] for r in rows if r["m"] <= 32 for z in r["roots"]), default=0)
            results[case][label] = dict(rows=rows, peak=peak, max_through_32=early,
                                        check=check(ee, ei, peak["k"], peak))
            print(case,label,peak,early,flush=True)
    small = {k:v["small"]["peak"]["gamma"] for k,v in results.items()}
    return dict(test="T-227", results=results, scope="Sampled modes only, original T-216 search contours.",
                forecasts=dict(strip=results["J"]["strip"]["max_through_32"] >= .015,
                               small=small["J"] > .015, split=small["J"] < small["split"] < small["W"]))


if __name__ == "__main__":
    data = calculate()
    path = Path(__file__).resolve().parents[1]/"findings/t227_branches.json"
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(data, allow_nan=False, indent=2)+"\n", encoding="utf8")
    temp.replace(path)
    print(data["forecasts"])
