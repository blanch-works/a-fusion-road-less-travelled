"""Optimistic side-transport ceiling with no axial losses. No extrapolated particle samples."""
from pathlib import Path
import json
import math
import hashlib

DATA = Path(__file__).resolve().parents[1]/"findings"


def main():
    p = DATA/"t243_budget.json"
    b = json.loads(p.read_bytes())["30"]
    nkT = 2e20*30000*1.602176634e-19
    rows = []
    for gw in (1,3):
        for L in (300,600,1000):
            for label in ("full","partial70"):
                d = b[label]
                power = gw*1.e9*d["available_W_m3"]/d["fusion_W_m3"]
                chi = power/(2*math.pi*L*nkT)
                a = math.sqrt(gw*1.e9/(math.pi*L*d["fusion_W_m3"]))
                if not math.isclose(chi,d["available_W_m3"]*a*a/(2*nkT)):
                    raise ArithmeticError("surface and volume mismatch")
                rows.append(dict(fusion_GW=gw, length_m=L, deposition=label,
                                 radius_m=a, chi_max_a=chi, chi_max_tenth=chi/10))
                print(gw,L,label,chi)
    out=DATA/"t248_bound.json"
    tmp=out.with_suffix(".tmp")
    tmp.write_text(json.dumps(dict(test="T-248",budget_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),
                                   rows=rows),indent=1,allow_nan=False)+"\n",encoding="utf8")
    tmp.replace(out)


if __name__=="__main__":
    main()
