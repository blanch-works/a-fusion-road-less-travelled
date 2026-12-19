"""Hill interior alpha deposition requirements at prescribed confinement time."""
import json
import math
from pathlib import Path

import numpy as np
import t221_deposition as prior
import t223_layer as edge
import t231_equilibrium as hill

OUT = Path(__file__).resolve().parents[1]/"findings/t231_budget.json"


def source(B, a=1., c=5., temp=12., order=12):
    if not all(np.isfinite(x) and x > 0 for x in (B, a, c, temp)):
        raise ValueError("nonpositive geometry, field or temperature")
    volume = 4*math.pi*a*a*c/3
    # Uniform ellipsoid. p = scale * u(1-u)(1-mu²), u = squared scaled radius.
    scale = B*B*(4+(a/c)**2)/(2*hill.MU0)
    mean = scale*4/35
    second = scale**2*(3/7-6/9+3/11)*8/15
    n_rms = math.sqrt(second)/(2*temp*edge.fuel.KEV)
    power = edge.powers(lambda r:(n_rms,temp,temp), 0.)
    analytic = volume*np.array([power[0],power[1],1.5*mean])
    # Integrate directly over z and squared cylindrical radius in each disk.
    x,w = np.polynomial.legendre.leggauss(order)
    num = np.zeros(3)
    for zeta, wz in zip(x,w):
        disk = a*a*(1-zeta*zeta)
        for y, wy in zip(x,w):
            r = math.sqrt(disk*(1+y)/2)
            p = hill.pressure(np.array([r,0.,c*zeta]),a,c,B)
            n = p/(2*temp*edge.fuel.KEV)
            num += wz*wy*math.pi*c*disk/2*edge.powers(lambda _:(n,temp,temp), r)
    np.testing.assert_allclose(num, analytic, rtol=1e-11, atol=0.)
    return dict(B_T=B, a_m=a, c_m=c, T_keV=temp, volume_m3=volume, mean_p_Pa=mean,
                fusion_W=analytic[0], brems_W=analytic[1], thermal_J=analytic[2],
                quadrature_error=max(abs(num/analytic-1)))


def requirement(B, seconds=.578):
    src = source(B)
    ratio = prior.invert(src, "Q10", seconds, .2)["required_fraction"]
    times = {}
    for f in (0., .4737, .7, 1.):
        avail = .8*((.1+f*edge.base.ALPHA)*src["fusion_W"]-src["brems_W"])
        times[str(f)] = src["thermal_J"]/avail if avail > 0 else None
    return dict(**src, required_fraction=ratio, max_immediate_loss_fraction=1-ratio,
                breakeven_s_by_deposition=times, assumed_seconds=seconds)


def calculate():
    rows = [requirement(b) for b in (3.,4.)]
    low, high = [r["required_fraction"] for r in rows]
    return dict(test="T-231", status="PRELIMINARY", rows=rows,
                scope="Full Hill interior. Assumed 0.578 s at both fields, Q10, 20% reserve. "
                      "Unclipped thresholds. No transport or alpha deposition prediction.",
                forecasts=dict(below_unity=bool(low < 1), lower_at_4T=bool(high < low)))


if __name__ == "__main__":
    result = calculate()
    tmp = OUT.with_suffix(".tmp")
    tmp.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf8")
    tmp.replace(OUT)
    print(result)
