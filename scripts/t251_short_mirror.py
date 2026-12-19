"""T-251. Reprice saved RF-off particle probabilities for shorter barriers and cells."""
from hashlib import sha256
import json
from math import pi, sqrt
from pathlib import Path
from scipy.optimize import brentq
from t244_charge import paths
from t246_field import transport, KT, N

DATA = Path(__file__).resolve().parents[1]/"findings"
POWER = 3e9
DRIVE = 40e6


def source_rows(raw, low):
    base, = [r for r in raw["temperatures"]["30"]["rows"] if
             r["L_C"] == 300 and r["tau_pump_s"] == .01]
    yield N, base
    for row in low["rows"]:
        if row["case"]["T_fuel_keV"] != 30 or row["case"]["e_phi_b_over_T"] != -1:
            raise ValueError("different thermal case")
        yield row["case"]["n_central_m3"], row["raw"]


def scaled(n_old, row):
    if not (row["converged"] and row["trapped_over_passing"] <= 1 and
            row["L_b"] == 6 and row["tau_pump_s"] == .01 and row["B_b"] == 3):
        raise ValueError("ineligible parent")
    k = n_old/N
    return dict(L_b_m=6*k, pump_time_s=.01*k, trapped_ratio=row["trapped_over_passing"],
                parent_density=n_old)


def rates(row, length):
    # Mean number of particles lost per ion per second, two ends, equal D and T.
    return {name: sum(sqrt(KT/(2*pi*m*1.66053906660e-27))*row["pops"][sp][key]
                      for sp,m in (("D",2.013553),("T",3.015501)))/(5*length)
            for name,key in (("nominal","P_pumped"),("upper","P_pumped_upper95"))}


def screen(b, sources, length):
    v = POWER/b["full"]["fusion_W_m3"]
    a = sqrt(v/(pi*length))
    area = 2*pi*a*length
    classical = transport(a,5.,0.)["classical_W_m2"]*10*area
    heating = v*b["partial70"]["available_W_m3"]
    def balance(rate, route):
        sol, = [s for s in paths(b,30,N,N/rate if rate else float("inf")) if s["route"] == route]
        return v*sol["partial70"]["remaining_W_m3"]-classical-DRIVE
    limits = {route:brentq(lambda rate:balance(rate,route),0,10.) for route in ("paired","end")}
    rows = []
    for n,row in sources:
        meta = scaled(n,row)
        for uncertainty,r in rates(row,length).items():
            out = dict(meta, rate=uncertainty, pump_s_inv=r)
            for route,limit in limits.items():
                margin = balance(r,route)
                if (r < limit) != (margin > 0):
                    raise ArithmeticError("inverse inconsistent")
                out[route] = dict(residual_W=margin, pass_screen=margin>0,
                                  required_fraction_reduction=max(0,1-limit/r))
            rows.append(out)
    return dict(length_m=length, radius_m=a, barrier_radius_m=a/sqrt(.3),
                throat_radius_m=a/sqrt(5), neutron_W_m2=POWER*14.1/17.6/area,
                wall_radius_3MW_m=POWER*14.1/17.6/(2*pi*length*3e6),
                heat_W=heating, classical_W=classical, max_rate_s_inv=limits, rows=rows)


def main():
    files = [DATA/name for name in ("t243_budget.json","t243_pump.json","t249_density.json")]
    hashes = {p.name:sha256(p.read_bytes()).hexdigest() for p in files}
    budget,raw,low = (json.loads(p.read_bytes()) for p in files)
    for record in (raw,low):
        if record["sources"]["t243_budget.json"] != hashes["t243_budget.json"]:
            raise ValueError("budget mismatch")
    sources = list(source_rows(raw,low))
    if sorted(n for n,_ in sources) != [5e19,1e20,2e20]:
        raise ValueError("missing source")
    cases = [screen(budget["30"],sources,L) for L in (30,50)]
    for s in cases:
        print(s["length_m"],s["radius_m"],s["barrier_radius_m"],s["neutron_W_m2"],s["wall_radius_3MW_m"],s["max_rate_s_inv"])
        for r in s["rows"]:
            print(r["L_b_m"],r["rate"],r["pump_s_inv"],r["paired"]["residual_W"]/1e6,
                  r["end"]["residual_W"]/1e6,r["end"]["required_fraction_reduction"])
    out = DATA/"t251_short_mirror.json"
    tmp = out.with_suffix(".tmp")
    tmp.write_text(json.dumps(dict(test="T-251",inputs=hashes,cases=cases),indent=1,allow_nan=False)+"\n",encoding="utf8")
    tmp.replace(out)


if __name__=="__main__":
    main()
