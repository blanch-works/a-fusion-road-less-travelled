"""T-267. Invert the side budget for an open sheath on a circular torus.

CPU seconds through scripts/launch.py. Static arithmetic, no orbit integration.
"""
from hashlib import sha256
import json
from math import isclose, pi, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = "868e3edfea4e2165408908347d154ac4e2a5ece672b41581029b2365c14e1492"
E, EPS = 1.602176634e-19, 8.8541878128e-12
MI = (2.013553 + 3.015501) * .5 * 1.66053906660e-27
KT, LOG = 12000 * E, 20
V = sqrt(2 * KT / MI)


def skin(parent, fields, width, fraction):
    a, b = parent["a_m"], parent["B_T"]
    major = parent["L_m"] / (2 * pi)
    p = parent["mean_pressure_Pa"] * fraction
    n = p / (2 * KT)
    zones = {}
    # Split the full toroidal boundary by the sign of cos(poloidal angle).
    # Integrate 2 pi r (R + r cos theta) dr dtheta between a and a + delta.
    for key, s, rel in zip(("inner", "outer"), (-1, 1), fields, strict=True):
        bp = b * rel
        d = width * MI * V / (E * bp)
        if a + d >= major:
            raise ValueError("self-intersecting torus")
        area = 2 * pi * a * (pi * major + s * 2 * a)
        volume = 2 * pi * (pi * major * d * (a + d / 2)
                           + s * 2 * d * (a*a + a*d + d*d / 3))
        zones[key] = dict(Bp_T=bp, thickness_m=d, area_m2=area,
                          volume_m3=volume, energy_J=1.5 * p * volume)
    area = sum(z["area_m2"] for z in zones.values())
    u = sum(z["energy_J"] for z in zones.values())
    power = area * parent["side_W_m2"]
    tau = u / power
    transit = a / V
    ti = 12 * pi**1.5 * EPS**2 * sqrt(MI) * KT**1.5 / (n * E**4 * LOG)
    if not (isclose(area, parent["side_m2"]) and
            isclose(power, parent["transport_W"] - parent["other_W"]) and
            isclose(n, fraction * parent["mean_n_m3"]) and
            isclose(1.5 * p * 2 * pi**2 * major * a**2, fraction * parent["thermal_J"])):
        raise ValueError("T-217 area, inventory or power mismatch")
    return dict(B_T=b, a_m=a, major_m=major, Bp_over_B=fields, width_in_rho=width,
                p_over_core=fraction, n_m3=n, zones=zones, skin_J=u,
                allowance_W=power, allowance_W_m2=power / area,
                core_J_over_allowance_s=parent["thermal_J"] / power,
                required_skin_s=tau, transit_s=transit, collision_s=ti,
                transit_power_over_budget=tau / transit,
                collision_power_over_budget=tau / ti,
                critical_pressure_fraction_if_collision_clock=fraction * sqrt(ti / tau),
                max_prompt_inventory_fraction_if_rest_lossless=transit / tau)


def main():
    data = (ROOT / "findings/t217_allowance.json").read_bytes()
    if sha256(data).hexdigest() != SOURCE:
        raise ValueError("unrecognised budget")
    inputs = [r for r in json.loads(data)["rows"]
              if (r["profile"], r["case"], r["deposit"], r["reserve"])
              == ("uniform", "Q10", .7, .2)]
    if sorted(r["B_T"] for r in inputs) != [2, 2.5, 3]:
        raise ValueError("missing reference")
    rows = [skin(r, fields, width, f) for r in inputs
            for fields in ((1, 1), (.5, 1), (.5, .5))
            for width in (1, 1.5) for f in (1, .5, .25)]
    report = dict(test="T-267", status="PRELIMINARY", t217_sha256=SOURCE,
                  case="uniform Q10, 70% alpha deposition, 20% reserve",
                  interpretation="Area proxy. Collision time is a conditional yardstick only.",
                  temperature_eV=12000, ion_mass_kg=MI, lnLambda=LOG, rows=rows)
    out = ROOT / "findings/t267_skin.json"
    tmp = out.with_suffix(".tmp")
    tmp.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(out)
    print(len(rows), "rows, min transit power ratio", min(r["transit_power_over_budget"] for r in rows))
    for r in rows:
        if r["p_over_core"] == 1 and (r["B_T"] == 3 or
                (r["width_in_rho"] == 1 and r["Bp_over_B"] == (1, 1))):
            print(r["B_T"], r["Bp_over_B"], r["width_in_rho"],
                  *(round(r[k], 8) for k in ("required_skin_s", "collision_s",
                    "collision_power_over_budget", "critical_pressure_fraction_if_collision_clock")))


if __name__ == "__main__":
    main()
