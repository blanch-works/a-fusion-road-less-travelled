"""T-223. Finite D-T annulus, prescribed profiles, Q10. CPU via launch.py."""
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from opentrap.runctl import PauseRequest
import t217_allowance as base
import t221_deposition as prior

fuel = base.fuel
GRADIENTS = {"flat": (0., 0.), "electron": (0., .5), "ion": (.5, 0.), "both": (.5, .5)}
OUT = Path(__file__).resolve().parents[1] / "findings/t223_layer.json"


def profile(B, a, name):
    ei, ee = GRADIENTS[name]
    b = a - prior.MEMO[B][1]
    if not 0 < b < a:
        raise ValueError("invalid annulus")
    p0 = .75 * B**2 / (2*fuel.MU0)
    nb = .75*p0/(2*7.8*fuel.KEV)
    k = brentq(lambda t: .5*(math.exp(-t*(1+ei))+math.exp(-t*(1+ee)))-.1, 0., 3.)

    def state(r):
        if not 0 <= r <= a:
            raise ValueError("radius outside plasma")
        if r <= b:
            u = (r/b)**2
            t = 12*(1-.35*u)
            return p0*(1.25-.5*u)/(2*t*fuel.KEV), t, t
        z = k*(r-b)/(a-b)
        return nb*math.exp(-z), 7.8*math.exp(-ei*z), 7.8*math.exp(-ee*z)

    return b, state


def powers(state, r):
    n, ti, te = state(r)
    if not fuel.bh_valid("DT", ti):
        raise ValueError("temperature outside reactivity fit")
    rate = .25*n*n*fuel.bosch_hale_sv("DT", ti)*1e-6
    return np.array([rate*(fuel.E_DT_A+fuel.E_DT_N)*fuel.MEV,
                     fuel.brems_W_m3(n, 1., te, model="putvinski"),
                     1.5*n*fuel.KEV*(ti+te)])


def integral(state, length, lo, hi, order):
    nodes, weights = np.polynomial.legendre.leggauss(order)
    r = lo+(nodes+1)*(hi-lo)/2
    return math.pi*length*(hi-lo)*sum(w*x*powers(state, x) for x, w in zip(r, weights))


def account(src, r, length, fraction, target_W):
    fus, rad, heat = src
    alpha = base.ALPHA*fus
    aux = fus/10
    available = aux+fraction*alpha-rad
    side = .8*available
    if abs(side+.2*available+rad-aux-fraction*alpha) > 1e-12*fus:
        raise ArithmeticError("energy balance")
    return dict(radius_m=r, fusion_W=fus, radiation_W=rad, thermal_J=heat,
                side_W=side, side_W_m2=side/(2*math.pi*r*length),
                margin_W=side-target_W, required_deposition=(target_W/.8+rad-aux)/alpha)


def case(cylinder, name):
    B, a, length = cylinder
    b, state = profile(B, a, name)
    ref = base.source(B, a, length, "cool")
    q = ref["thermal_J"]/prior.MEMO[B][0]/ref["side_m2"]
    demand = q*2*math.pi*b*length
    core, layer = [integral(state, length, lo, hi, 64) for lo, hi in ((0, b), (b, a))]
    coarse = integral(state, length, b, a, 32)
    ref_core = np.array([ref[k] for k in ("fusion_W", "brems_W", "thermal_J")])*(b/a)**2
    error = max(max(abs(core/ref_core-1)), max(abs(layer/coarse-1)))
    if error > 1e-10:
        raise ArithmeticError("radial quadrature")
    budgets = {str(f): dict(core=account(core, b, length, f, demand),
                            outer=account(core+layer, a, length, f, demand)) for f in (.7, 1.)}
    return dict(B_T=B, name=name, target_at_b_W_m2=q, target_W=demand,
                layer_over_core_fusion=layer[0]/core[0], edge_n_Ti_Te=state(a),
                budgets=budgets, error=error)


def calculate():
    rows = []
    pause = PauseRequest()
    for cyl in base.CYLINDERS:
        for name in GRADIENTS:
            if pause.requested():
                raise SystemExit(3)
            rows.append(case(cyl, name))
    high = [row for row in rows if row["B_T"] == 3]
    return dict(test="T-223", status="PRELIMINARY", rows=rows,
                assumptions="Local alpha and auxiliary deposition proportional to fusion, 20% reserve. "
                "Compare equal total demand at b and a. Outer sources cannot repair a deficit at b.",
                forecasts=dict(layer_lt_quarter=all(r["layer_over_core_fusion"] < .25 for r in high),
                               core3_surplus=all(r["budgets"]["0.7"]["core"]["margin_W"] > 0 for r in high),
                               core25_deficit=all(r["budgets"]["1.0"]["core"]["margin_W"] < 0
                                                  for r in rows if r["B_T"] == 2.5)))


if __name__ == "__main__":
    result = calculate()
    tmp = OUT.with_suffix(".tmp")
    tmp.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf8")
    tmp.replace(OUT)
    print(result["forecasts"])
    for r in result["rows"]:
        a = r["budgets"]["0.7"]
        print(r["B_T"], r["name"], *(round(x, 5) for x in (r["layer_over_core_fusion"],
              a["core"]["required_deposition"], a["outer"]["required_deposition"],
              a["core"]["side_W_m2"]/1e6, a["outer"]["side_W_m2"]/1e6)))
