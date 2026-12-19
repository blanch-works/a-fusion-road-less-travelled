"""Axis-to-edge D-T power required to maintain prescribed cylindrical profiles."""
import json
import math
from pathlib import Path

import numpy as np
from opentrap.runctl import PauseRequest
import t223_layer as edge
from t228_exchange import exchange

ROOT = Path(__file__).resolve().parents[1]
L = 10.


def profile(name):
    if name != "split":
        return edge.profile(3., 1., name)
    b, base = edge.profile(3., 1., "flat")
    nb, t, _ = base(b)

    def state(r):
        if r <= b or r > 1:
            return base(r)
        z = math.log(10.)*(r-b)/(1-b)/1.25
        return nb*math.exp(-z), t*math.exp(-z/4), t*math.exp(-z/4)

    return b, state


def balance(name, shells, order):
    b, state = profile(name)
    radii = np.r_[np.linspace(0, b, shells+1), np.linspace(b, 1, shells+1)[1:]]
    nodes, weights = np.polynomial.legendre.leggauss(order)
    data = np.zeros((len(radii), 4))
    for j, (lo, hi) in enumerate(zip(radii, radii[1:]), 1):
        for x, w in zip(nodes, weights):
            r = lo+(hi-lo)*(1+x)/2
            data[j] += math.pi*L*(hi-lo)*w*r*np.array(
                [*edge.powers(state, r), exchange(*state(r))[0]])
    fus, rad, heat, transfer = data.cumsum(axis=0).T
    alpha = .7*edge.base.ALPHA*fus
    aux = .1*fus
    side = .8*(alpha+aux-rad)
    area = 2*math.pi*L*radii
    area[0] = 1.  # zero enclosed power and zero regular limit
    columns = dict(r_m=radii, fusion_W=fus, radiation_W=rad, thermal_J=heat,
                   exchange_into_ions_W=transfer, total_W_m2=side/area)
    for share in (.70, .85):
        ion = .8*((1-share)*alpha+aux/2)+transfer
        electron = .8*(share*alpha+aux/2-rad)-transfer
        if not np.allclose(ion+electron, side, rtol=1e-12, atol=1e-9):
            raise ArithmeticError("species closure")
        columns[f"electron_{share:.2f}_W_m2"] = electron/area
        columns[f"ion_{share:.2f}_W_m2"] = ion/area
    return columns


def calculate():
    pause = PauseRequest()
    saved = lambda name: json.loads((ROOT/"findings"/name).read_text())["rows"]
    core = {r["name"]:r for r in saved("t223_layer.json") if r["B_T"] == 3}
    exch = saved("t228_exchange.json")
    rows = {}
    for name in (*edge.GRADIENTS, "split"):
        if pause.requested():
            raise SystemExit(3)
        fine, coarse = balance(name, 128, 8), balance(name, 64, 4)
        for k, v in fine.items():
            np.testing.assert_allclose(v[::2], coarse[k], rtol=1e-9, atol=1e-7)
        ref = core.get(name, core["flat"])
        q = fine["total_W_m2"]
        prior = ref["budgets"]["0.7"]
        np.testing.assert_allclose(q[128], prior["core"]["side_W_m2"], rtol=1e-10)
        if name in core:
            np.testing.assert_allclose(q[-1], prior["outer"]["side_W_m2"], rtol=1e-10)
        np.testing.assert_allclose(fine["exchange_into_ions_W"][-1],
                                   exch.get(name, {"into_ions_W":0})["into_ions_W"], rtol=1e-9)
        rows[name] = dict(at_b_W_m2=q[128], demand_W_m2=ref["target_at_b_W_m2"],
                          peak_r_m=fine["r_m"][q.argmax()], peak_W_m2=max(q),
                          edge={k:v[-1] for k,v in fine.items()},
                          profiles={k:v.tolist() for k,v in fine.items()})
    return dict(test="T-230", status="PRELIMINARY", rows=rows,
                assumptions="T-223 3 T Q10, local 70% alpha deposition, share suffix is electron "
                "fraction, auxiliary heating split equally, reserve 20% of net heating "
                "before signed exchange. Positive radial flux is outward. Prescribed profiles.",
                forecasts=dict(peak_inside_b=all(r["peak_r_m"] < .882 for r in rows.values()),
                               electron_outward=bool(rows["ion"]["edge"]["electron_0.70_W_m2"] > 0)))


if __name__ == "__main__":
    data = calculate()
    path = ROOT/"findings/t230_balance.json"
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n", encoding="utf8")
    tmp.replace(path)
    print(data["forecasts"])
    for name, r in data["rows"].items():
        print(name, r["peak_r_m"], r["peak_W_m2"], r["at_b_W_m2"], r["demand_W_m2"], r["edge"])
