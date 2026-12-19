"""T-245. Fixed density. Uniform central cylinder. Only arithmetic on T-243/244 outputs."""
import hashlib
import json
from math import isclose, pi, sqrt
from pathlib import Path

DATA = Path(__file__).resolve().parents[1]/"findings"
NEUTRON = 14.1/17.6


def cylinder(power, length, density_W_m3, residual_W_m3):
    if min(power,length,density_W_m3) <= 0:
        raise ValueError("positive geometry required")
    a = sqrt(power/(pi*length*density_W_m3))
    area = 2*pi*a*length
    return dict(radius_m=a, area_m2=area, neutron_W_m2=power*NEUTRON/area,
                residual_W_m2=residual_W_m3*a/2, residual_W=residual_W_m3*power/density_W_m3,
                max_fusion_W={str(limit):4*pi*length*(limit*1e6/NEUTRON)**2/density_W_m3
                              for limit in (2,3)})


def main():
    inputs = [DATA/"t243_budget.json",DATA/"t244_charge.json"]
    hashes = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs+[Path(__file__)]}
    budget, charge = [json.loads(p.read_bytes()) for p in inputs]
    if hashes["t243_budget.json"] != charge["sources"]["t243_budget.json"]:
        raise ValueError("changed budget")
    rows = []
    for t in (20,30):
        density = budget[str(t)]["full"]["fusion_W_m3"]
        for length in (100,300):
            cases = [r for r in charge["rows"] if r["keV"]==t and r["length_m"]==length
                     and r["rate"]=="upper_rate_n_tau"]
            if len(cases)!=2 or {r["route"] for r in cases}!={"paired","end"}:
                raise ValueError("routes")
            worst = min(r["partial70"]["remaining_W_m3"] for r in cases)
            for gw in (1,3):
                shape = cylinder(gw*1e9,length,density,worst)
                if not isclose(shape["neutron_W_m2"], NEUTRON*density*shape["radius_m"]/2):
                    raise ArithmeticError("area")
                row = dict(keV=t,length_m=length,fusion_GW=gw,both_routes_positive=worst>0, **shape)
                rows.append(row)
                print(t,length,gw,worst>0,shape["radius_m"],shape["neutron_W_m2"],shape["residual_W_m2"])
    out = DATA/"t245_size.json"
    tmp = out.with_suffix(".tmp")
    tmp.write_text(json.dumps(dict(test="T-245",sources=hashes,rows=rows),indent=1,allow_nan=False)+"\n",encoding="utf8")
    tmp.replace(out)


if __name__ == "__main__":
    main()
