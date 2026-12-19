"""Ideal single-exchange pump at T-252's barrier bottom. No particle sampling."""
from hashlib import sha256
import json
from math import erfc, exp, isclose, pi, sqrt
from pathlib import Path

from scipy.optimize import brentq


DATA = Path(__file__).resolve().parents[1] / "findings"


def check(a, b):
    if not isclose(a, b, rel_tol=2e-10, abs_tol=1e-5):
        raise ArithmeticError((a, b))


def current(x):
    return (exp(-x) + .5 * sqrt(pi/x) * erfc(sqrt(x))) / x


def main():
    files = [DATA / name for name in ("t243_budget.json", "t251_short_mirror.json",
             "t252_barrier.json", "t253_requirements.json", "t257_linked_budget.json")]
    budget, short, well, requirements, linked = [json.loads(p.read_bytes()) for p in files]
    hashes = {p.name: sha256(p.read_bytes()).hexdigest() for p in files + [Path(__file__)]}
    for record, count in ((well, 2), (requirements, 3), (linked, 3)):
        for p in files[:count]:
            if record["sources"][p.name] != hashes[p.name]:
                raise ValueError(p.name)
    if not well["score"]["eligible"]:
        raise ValueError("T-252 ineligible")
    cell, = [c for c in short["cases"] if c["length_m"] == 50]
    c = well["case"]
    d = budget["30"]["direct_only"]
    v = 3e9 / budget["30"]["full"]["fusion_W_m3"]
    charge = v * c["n_central_m3"] * 1.602176634e-19
    temp = c["T_fuel_keV"] * 1000
    dip, crest = -c["phi_b_V"], c["phi_p_V"]
    check(crest, 1000*d["phi_ion_kV"])
    check(temp, 30000)
    check(dip, 30000)
    direct = charge * (.5/d["tau_D_s"] + .5/d["tau_T_s"])
    x0 = d["electron_x"]
    check(direct * temp * (1+x0), v*d["electron_W_m3"])
    check(direct * (temp+crest), v*d["ion_W_m3"])
    linked_1s, = [s for s in linked["cases"]["Q10"] if s["unreturned_W"] == 40e6]
    target = linked_1s["margin_at_1s_W"]
    check(cell["heat_W"] - 40e6 - linked["stored_thermal_J"]/1., target)
    rows = {}
    for name in ("nominal", "upper"):
        case = well["score"]["scenarios"][name]
        pump = case["rate_s_inv"] * charge
        check(pump, requirements["rows"][name]["total_pumped_A"])
        # T-252 charges the departing original ion 1.5 kT at the centre.
        base = (cell["heat_W"] - cell["classical_W"] - direct*(temp+crest)
                - 1.5*temp*pump)

        def state(retained):
            # Best possible two streams, parallel injection, no missed neutrals.
            # A retained ion can return at most K_beam - e*dip as heat.
            outward = (1-retained)*pump
            electrons = direct + outward
            x = brentq(lambda u: current(u)/current(x0) - electrons/direct, .5, x0)
            check(direct*current(x)/current(x0), electrons)
            debit = pump*dip + outward*crest
            margin = base - debit - electrons*temp*(1+x)
            return dict(retained=retained, escaping_replacement_A=outward,
                        electron_end_A=electrons, electron_x=x,
                        min_beam_W=debit, margin_W=margin)

        zero, all_in = state(0.), state(1.)
        check(zero["margin_W"], case["residual_W"]["end"] + 40e6 - pump*(dip+crest))
        check(all_in["margin_W"], case["residual_W"]["paired"] + 40e6
              + pump*(1.5*temp-dip))
        # Electron energy loss rises with escaping current here: the log slope
        # of current(x) is below -1. The crest term increases loss too.
        limits = []
        for overhead in (0., 40e6):
            for goal in (0., target):
                need = goal + overhead
                if zero["margin_W"] >= need:
                    root = 0.
                elif all_in["margin_W"] < need:
                    limits.append(dict(other_unreturned_W=overhead, goal_W=goal, limit=None))
                    continue
                else:
                    root = brentq(lambda r: state(r)["margin_W"]-need, 0., 1., xtol=1e-14)
                    check(state(root)["margin_W"], need)
                limit = state(root)
                limit["margin_W"] -= overhead
                limit["fits_gross_aux_floor"] = limit["min_beam_W"] + overhead <= 300e6
                limits.append(dict(other_unreturned_W=overhead, goal_W=goal, limit=limit))
        rows[name] = dict(pump_A=pump, outward=zero, retained=all_in, thresholds=limits)
        print(name, zero["margin_W"]/1e6, all_in["margin_W"]/1e6,
              [r["limit"]["retained"] if r["limit"] else None for r in limits])

    dest = DATA / "t258_exchange.json"
    if dest.exists():
        raise FileExistsError(dest)
    tmp = dest.with_suffix(".tmp")
    tmp.write_text(json.dumps(dict(test="T-258", sources=hashes, rows=rows,
                   direct_A=direct, dip_V=dip, crest_V=crest,
                   scope="Ideal exchange, no exhaust recovery. Endpoints use zero other overhead."),
                   indent=2, allow_nan=False)+"\n", encoding="utf8")
    tmp.replace(dest)


if __name__ == "__main__":
    main()
