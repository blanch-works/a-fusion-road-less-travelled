"""T-217. Non-radiative loss allowance of unpolarised D-T cylinders.
Use scripts/launch.py, CPU slot. No transport model enters the balance.
"""
from itertools import product
import json
import math
from pathlib import Path

import numpy as np
from opentrap.runctl import PauseRequest
import zero_d_advanced_fuels as fuel

CYLINDERS = ((2., 1., 15.), (2.5, .8, 12.), (3., 1., 10.))
MEMO_SECONDS = (.530, .339, .235)
PROFILES = ("uniform", "peaked", "cool")
OUT = Path(__file__).resolve().parents[1] / "findings/t217_allowance.json"
ALPHA = fuel.E_DT_A / (fuel.E_DT_A + fuel.E_DT_N)


def source(B, a, length, profile, order=32):
    if profile not in PROFILES or not all(math.isfinite(x) and x > 0 for x in (B, a, length)):
        raise ValueError("invalid cylinder or profile")
    p0 = .75 * B**2 / (2 * fuel.MU0)
    volume = math.pi*a*a*length
    # In a cylinder, du = 2 r dr / a^2 is the normalised volume element.
    nodes, weights = np.polynomial.legendre.leggauss(order)
    fusion, brems, heat, mean_n = [], [], [], []
    for x, w in zip(nodes, weights):
        u = (1+x)/2
        p = p0 if profile == "uniform" else p0*(1.25-.5*u)
        T = 12.*(1-.35*u) if profile == "cool" else 12.
        if not fuel.bh_valid("DT", T):
            raise ValueError("temperature outside Bosch-Hale fit")
        n = p/(2*T*fuel.KEV)
        rate = (.5*n)**2 * fuel.bosch_hale_sv("DT", T) * 1e-6
        dv = w*volume/2
        mean_n.append(n*w/2)
        heat.append(1.5*p*dv)
        fusion.append(rate*(fuel.E_DT_A+fuel.E_DT_N)*fuel.MEV*dv)
        brems.append(fuel.brems_W_m3(n, 1., T, model="putvinski")*dv)
    if not math.isclose(math.fsum(heat), 1.5*p0*volume, rel_tol=1e-12):
        raise ValueError("pressure integral")
    return dict(B_T=B, a_m=a, L_m=length, profile=profile, mean_pressure_Pa=p0,
                mean_n_m3=math.fsum(mean_n), side_m2=2*math.pi*a*length,
                fusion_W=math.fsum(fusion), brems_W=math.fsum(brems), thermal_J=math.fsum(heat))


def balance(src, case, deposit, reserve):
    if case not in ("Q10", "ignition") or not 0 <= deposit <= 1 or not 0 <= reserve < 1:
        raise ValueError("invalid balance assumptions")
    fusion = src["fusion_W"]
    aux = fusion/10 if case == "Q10" else 0.
    deposited = fusion*ALPHA*deposit
    neutron = fusion*(1-ALPHA)
    available = deposited + aux - src["brems_W"]
    if available <= 0:
        raise ValueError("no positive non-radiative loss allowance")
    side = (1-reserve)*available
    if not math.isclose(side + reserve*available + src["brems_W"], aux+deposited, rel_tol=1e-12):
        raise ValueError("power balance")
    # Illustrative conversion cases only. The margin is before other site and sustainment loads.
    recovered = .90*neutron + deposited + aux
    margins = {name: efficiency*recovered - aux/heater
               for name, efficiency, heater in (("40_50", .40, .50), ("35_30", .35, .30))}
    return dict(src, case=case, deposit=deposit, reserve=reserve, aux_W=aux,
                deposited_alpha_W=deposited, transport_W=available, other_W=reserve*available,
                side_W_m2=side/src["side_m2"], tau_s=src["thermal_J"]/available,
                neutron_W_m2=neutron/src["side_m2"], before_services_W=margins)


def benchmark():
    # Wurzel & Hsu Table III. Non-relativistic bremsstrahlung, full alpha deposition.
    T, n = 14., 1e20
    power = (.5*n)**2*fuel.bosch_hale_sv("DT", T)*1e-6*fuel.E_DT_A*fuel.MEV
    loss = fuel.brems_W_m3(n, 1., T, model="nonrel")
    triple = n*T * (3*n*T*fuel.KEV)/(power-loss)
    if abs(triple/2.9e21 - 1) >= .03:
        raise ValueError("uniform ignition benchmark outside 3%")
    return triple


def calculate(paused):
    check = benchmark()
    rows, differences = [], []
    for cylinder, profile in product(CYLINDERS, PROFILES):
        if paused():
            raise SystemExit(3)
        src = source(*cylinder, profile)
        coarse = source(*cylinder, profile, order=16)
        for key in ("fusion_W", "mean_n_m3", "thermal_J", "brems_W"):
            differences.append(abs(coarse[key]/src[key]-1))
        for case, deposit, reserve in product(("Q10", "ignition"), (1., .7), (0., .2)):
            rows.append(balance(src, case, deposit, reserve))
    if max(differences) > 1e-10:
        raise ValueError("profile integration failed to converge")
    reference = [r for r in rows if r["case"]=="Q10" and r["profile"]=="uniform"
                 and r["deposit"]==1 and r["reserve"]==0]
    cool, = [r for r in rows if r["B_T"]==2.5 and r["case"]=="Q10" and r["profile"]=="cool"
             and r["deposit"]==.7 and r["reserve"]==.2]
    err = [r["tau_s"]/t-1 for r,t in zip(reference, MEMO_SECONDS, strict=True)]
    ratio = cool["side_W_m2"]/reference[1]["side_W_m2"]
    return dict(test="T-217", status="PRELIMINARY", rows=rows, relative_time_errors=err,
                cool_to_reference_side=ratio, max_quadrature_change=max(differences),
                reference_nTtau_keV_s_m3=check,
                verdicts=dict(memo_times="HIT" if max(map(abs, err)) < .05 else "MISS",
                              side_loss="HIT" if ratio < .75 else "MISS"))


if __name__ == "__main__":
    result = calculate(PauseRequest().requested)
    tmp = OUT.with_suffix(".tmp")
    tmp.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf8")
    tmp.replace(OUT)
    print({k:v for k,v in result.items() if k != "rows"})
