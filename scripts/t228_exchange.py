"""T-228. Two Maxwellian species energy transfer, no radial transport model."""
import math
import json
from pathlib import Path

import numpy as np
from scipy.constants import elementary_charge as e, epsilon_0, m_e, m_p
from opentrap.runctl import PauseRequest
import t223_layer as edge

KEV = edge.fuel.KEV


def exchange(n, ti, te):
    """Return signed W/m³ into ions, separate cgs approximation, electron relaxation time."""
    if not all(math.isfinite(q) and q > 0 for q in (n,ti,te)):
        raise ValueError("nonpositive or nonfinite moments")
    log = edge.fuel.coulomb_log_e(n, te)
    if log <= 0 or te <= .01:
        raise ValueError("outside electron-ion Coulomb logarithm regime")
    # NRL thermal equilibration for equal number D and T, masses 2 and 3 proton masses.
    rate = sum(8*math.sqrt(2*math.pi)*(n/2)*(e**2/(4*math.pi*epsilon_0))**2*log
               /(3*m_e*mi*(KEV*(te/m_e+ti/mi))**1.5) for mi in (2*m_p,3*m_p))
    si = 1.5*n*KEV*(te-ti)*rate
    approx = 4.8e-9*log*(n*1e-6)**2*(1/2+1/3)/2*(te-ti)*1e3/(te*1e3)**1.5*e*1e6
    return si, approx, 1/rate


def integrate(name, order):
    b, state = edge.profile(3., 1., name)
    x, w = np.polynomial.legendre.leggauss(order)
    radii = b+(x+1)*(1-b)/2
    q = np.array([exchange(*state(r))[:2] for r in radii])
    # Volume power per unit area of the inner cylinder.
    return (w*radii)@q*(1-b)/(2*b)


def calculate():
    rows = {}
    pause = PauseRequest()
    for name in edge.GRADIENTS:
        if pause.requested():
            raise SystemExit(3)
        b, state = edge.profile(3., 1., name)
        si, cgs = map(float, integrate(name, 64))
        coarse, _ = integrate(name, 32)
        ref = edge.case((3.,1.,10.), name)
        if not (math.isclose(si, coarse, rel_tol=1e-9) and math.isclose(si,cgs,rel_tol=.02)):
            raise ArithmeticError("quadrature or cgs mismatch")
        n, ti, te = state(b)
        rows[name] = dict(into_ions_W_m2=si, cgs_W_m2=cgs, into_ions_W=si*2*math.pi*b*10,
                          fraction_of_side_demand=si/ref["target_at_b_W_m2"],
                          edge_Ti_over_Te=state(1.)[1]/state(1.)[2],
                          n_at_b=n, relaxation_at_b_s=exchange(n,ti,te)[2])
    return dict(test="T-228", status="PRELIMINARY", rows=rows,
                forecasts=dict(below_tenth=abs(rows["ion"]["fraction_of_side_demand"]) < .1,
                               symmetric_zero=all(rows[k]["into_ions_W"] == 0 for k in ("both","flat"))),
                scope="Local Maxwellian relaxation at fixed profiles. Equal and opposite internal power. "
                      "Electron time at fixed ion temperature. No profile or confinement prediction.")


if __name__ == "__main__":
    data = calculate()
    path = Path(__file__).resolve().parents[1]/"findings/t228_exchange.json"
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n", encoding="utf8")
    tmp.replace(path)
    for k, v in data["rows"].items():
        print(k, v)
