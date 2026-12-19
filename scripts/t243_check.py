"""Reconstruct T-243 from archived entry fractions and power densities. No solver imports."""
from hashlib import sha256
from itertools import product
import json
from math import isclose, pi, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
N = 2e20
KEV = 1.602176634e-16
AMU = 1.66053906660e-27
MASSES = {"D": 2.013553, "T": 3.015501}


def check(flag, where):
    if not flag:
        raise ValueError(where)


def same(a, b):
    check(isclose(a, b, rel_tol=1e-11, abs_tol=1e-15), (a, b))


def audit():
    findings = ROOT / "findings"
    data = json.loads((findings / "t243_pump.json").read_bytes())
    budget = json.loads((findings / "t243_budget.json").read_bytes())
    expected = {"t243_pump.py", "t243_budget.py", "check_stage3a_door.py", "t243_budget.json"}
    check(set(data["sources"]) == expected, "inputs")
    for name, digest in data["sources"].items():
        file = (findings if name.endswith(".json") else ROOT / "scripts") / name
        check(sha256(file.read_bytes()).hexdigest() == digest, name)
    check(set(data["temperatures"]) == set(budget) == {"15", "20", "30"}, "temperatures")
    max_err = max_residual = 0
    for key, block in data["temperatures"].items():
        kT = int(key)*KEV
        b = budget[key]
        full = b["full"]
        direct = b["direct_only"]
        heat = {}
        for dep, tag in [(1., "full"), (.7, "partial70")]:
            heat[tag] = full["fusion_W_m3"]*(.1+dep*3.5/17.6)-full["brem_W_m3"]
            same(heat[tag], b[tag]["available_W_m3"])
            same(3*N**2*kT/heat[tag], b[tag]["required_n_tau"])
        end_rate = N/2*(1/direct["tau_D_s"]+1/direct["tau_T_s"])
        same(end_rate*kT*(2+113/30+direct["electron_x"])/heat["full"], direct["loss_over_budget"])
        remaining = set(product((30, 100, 300), (.01, .03, .1, .3)))
        for row in block["rows"]:
            length, pump = row["L_C"], row["tau_pump_s"]
            remaining.remove((length, pump))
            check(row["L_b"] == 6 and row["B_b"] == 3 and set(row["pops"]) == set(MASSES), "grid")
            s = row["screen"]
            ratio = sum(row["f_trapped_by_species"].values())/sum(row["f_pass_by_species"].values())
            same(ratio, row["trapped_over_passing"])
            check(s["eligible"] == (row["converged"] and ratio <= 1), "gate")
            flux = upper = 0.
            for sp, mass in MASSES.items():
                p = row["pops"][sp]
                total = sum(p[f"P_{term}"] for term in ("lost_plug", "returned", "pumped", "still_trapped_at_horizon"))
                max_err = max(max_err, abs(total-1), p["closure_dev"], p["max_rel_dW_rf_off"])
                max_residual = max(max_residual, p["P_still_trapped_at_horizon"])
                entrance = sqrt(kT/(2*pi*mass*AMU)) * N/(5*length)
                flux += entrance*p["P_pumped"]
                upper += entrance*p["P_pumped_upper95"]
            same(N*N/flux, s["n_tau"])
            same(N*N/upper, s["upper_rate_n_tau"])
            same(3*kT*flux/heat["full"], s["full_cost_fraction"])
            same(3*kT*upper/heat["full"], s["upper_rate_cost_fraction"])
            same(3*kT*flux/heat["partial70"], s["partial70_cost_fraction"])
            if length == 30 or s["eligible"]:
                print(key, length, pump, row["converged"], round(ratio,4), s["eligible"],
                      *[round(s[k],5) for k in ("full_cost_fraction", "upper_rate_cost_fraction", "partial70_cost_fraction")])
        check(not remaining, "missing rows")
    print("maximum closure / RF-off energy error", max_err, "maximum circulating fraction", max_residual)
    check(max_err < 1e-8, "closure")
    print("Verified 36 T-243 rows")


if __name__ == "__main__":
    audit()
