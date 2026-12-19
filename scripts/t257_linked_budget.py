"""Thermal loss limits for the T-254 broad profile against the 50 m T-252 cell."""
from hashlib import sha256
import json
from math import isclose, sqrt
from pathlib import Path

from scipy.constants import electron_volt
from scipy.integrate import quad


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "findings"


def check(a, b):
    if not isclose(a, b, rel_tol=1e-10, abs_tol=1e-5):
        raise ArithmeticError((a, b))


def compare(energy, fusion, radiation, target, unreturned):
    """Equal residual thermal margin, with all linked thermal losses in U/tau."""
    alpha = fusion * 3.5 / 17.6
    net_aux = fusion / 10 - unreturned
    at_one_second = energy / 1.0
    heat = net_aux + .70 * alpha - radiation
    cap = heat - target
    if cap <= 0:
        raise ValueError("no positive loss allowance")
    tau = energy / cap
    dep = (at_one_second + radiation + target - net_aux) / alpha
    check(net_aux + dep * alpha - radiation - at_one_second, target)
    check(heat - energy / tau, target)
    return dict(unreturned_W=unreturned, target_margin_W=target, cap_W=cap,
                tau_s=tau, deposition_for_1s=dep,
                margin_at_1s_W=heat-at_one_second, surplus_at_1s_W=cap-at_one_second)


def main():
    paths = [DATA / f for f in ("t243_budget.json", "t251_short_mirror.json",
                                "t252_barrier.json", "t254_linked_pressure.json")]
    fuel, short, pump, linked = [json.loads(p.read_bytes()) for p in paths]
    hashes = {p.name: sha256(p.read_bytes()).hexdigest() for p in paths + [Path(__file__)]}
    for name in ("t243_budget.json", "t251_short_mirror.json"):
        if hashes[name] != pump["sources"][name] or hashes[name] != linked["sources"][name]:
            raise ValueError(name)
    if not pump["score"]["eligible"]:
        raise ValueError("pump case")
    cell, = [r for r in short["cases"] if r["length_m"] == 50]
    broad, = [r for r in linked["rows"] if r["m"] == 1]
    volume = linked["reference_m3"]
    full = fuel["30"]["full"]
    fusion = full["fusion_W_m3"] * volume
    radiation = full["brem_W_m3"] * volume
    check(fusion, 3e9)
    check(cell["heat_W"], fusion*(.1 + .70*3.5/17.6) - radiation)
    # At fixed T both fusion and bremsstrahlung integrate as density squared.
    # Stored energy integrates as density. Check independently via the SI pressure.
    p0 = broad["peak_Pa"]
    p_uniform = 2 * 2e20 * 30e3 * electron_volt
    check(quad(lambda s: (p0*(1-s*s)/p_uniform)**2, 0, 1)[0], 1.)
    energy = 1.5 * volume * quad(lambda s: p0*(1-s*s), 0, 1)[0]
    check(energy, 1.5 * p_uniform * volume * sqrt(5/6))
    targets = {"Q10": 0.}
    for rate in ("nominal", "upper"):
        case = pump["score"]["scenarios"][rate]
        for route in ("paired", "end"):
            row = case["balances"][route]
            loss = (row["ion_W_m3"] + row["electron_W_m3"]) * volume
            margin = case["residual_W"][route]
            check(cell["heat_W"] - loss - cell["classical_W"] - 40e6, margin)
            targets[rate + "_" + route] = margin
    cases = {key: [compare(energy, fusion, radiation, target, q) for q in (40e6, 0.)]
             for key, target in targets.items()}
    doc = dict(test="T-257", sources=hashes, stored_thermal_J=energy, fusion_W=fusion,
               bremsstrahlung_W=radiation, deposition=.70, cases=cases,
               definition="All nonradiative thermal losses including exhaust, radial and bends. "
                          "No double charge of lost alpha energy or unreturned auxiliary power.")
    for name, rows in cases.items():
        print(name, [(round(r["cap_W"]/1e6, 4), round(r["tau_s"], 6),
                      round(r["deposition_for_1s"], 6), round(r["surplus_at_1s_W"]/1e6, 4))
                     for r in rows])
    out = DATA / "t257_linked_budget.json"
    temp = out.with_suffix(".tmp")
    temp.write_text(json.dumps(doc, indent=2, allow_nan=False)+"\n", encoding="utf8")
    temp.replace(out)


if __name__ == "__main__":
    main()
