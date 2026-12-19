"""T-259. Fixed-drain thermal ceiling for selective radial ion pumping."""
from hashlib import sha256
import json
from math import erfc, exp, isclose, pi, sqrt
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import gammainc, gammaincinv


DATA = Path(__file__).resolve().parents[1] / "findings"
E = 1.602176634e-19
U = 1.66053906660e-27


def check(a, b):
    if not isclose(a, b, rel_tol=1e-10, abs_tol=1e-7):
        raise ArithmeticError((a, b))


def coldest(p):
    """Minimum mean entry energy in units of T, at a fixed selected fraction."""
    if not 0 < p < 1:
        raise ValueError("invalid removal probability")
    cut = gammaincinv(2, p)
    mean = 2 * gammainc(3, cut) / p
    check(quad(lambda x: x * exp(-x), 0, cut)[0], p)
    check(quad(lambda x: x*x * exp(-x), 0, cut)[0] / p, mean)
    if not (2/3 * sqrt(2*p) < mean < cut):
        raise ArithmeticError("quantile bound")
    return mean


def main():
    names = ("t243_budget.json", "t251_short_mirror.json", "t252_barrier.json",
             "t253_requirements.json", "t257_linked_budget.json")
    files = [DATA / n for n in names]
    fuel, short, pump, amps, linked = [json.loads(p.read_bytes()) for p in files]
    door = Path(__file__).with_name("check_stage3a_door.py")
    hashes = {p.name: sha256(p.read_bytes()).hexdigest() for p in files + [door, Path(__file__)]}
    for source, keys in ((pump, (*names[:2], door.name)), (amps, names[:3]), (linked, names[:3])):
        for key in keys:
            if source["sources"][key] != hashes[key]:
                raise ValueError(key)
    if not pump["score"]["eligible"]:
        raise ValueError("ineligible pump")
    # UCRL-53563 table 9, total net conventional currents in A.
    circuit = dict(halo=2010-120, outer=30-320, inner=150-1750)
    check(sum(circuit.values()), 0)
    cell, = [c for c in short["cases"] if c["length_m"] == 50]
    ref, = [r for r in linked["cases"]["Q10"] if r["unreturned_W"] == 40e6]
    check(linked["deposition"], .7)
    check(cell["heat_W"], ref["cap_W"]+40e6)
    v = 3e9 / fuel["30"]["full"]["fusion_W_m3"]
    c = pump["case"]
    t = c["T_fuel_keV"]*1000
    check(t, 30000)
    q = v*c["n_central_m3"]*E
    d = fuel["30"]["direct_only"]
    direct = q*(.5/d["tau_D_s"]+.5/d["tau_T_s"])
    check(direct*(t+c["phi_p_V"]), d["ion_W_m3"]*v)

    def escape(x):
        return (exp(-x) + .5*sqrt(pi/x)*erfc(sqrt(x))) / x

    out = {}
    for key, prob in (("nominal", "P_pumped"), ("upper", "P_pumped_upper95")):
        case = pump["score"]["scenarios"][key]
        species = {}
        for sp in ("D", "T"):
            pop = pump["raw"]["pops"][sp]
            check(pop["max_rel_dW_rf_off"], 0.)
            speed = sqrt(8*t*E/(pi*c["species"][sp]["A_u"]*U))
            entry = q*c["central_mix_by_number"][sp]*speed/(2*5*cell["length_m"])
            species[sp] = dict(pump_A=entry*pop[prob], min_mean_eV=t*coldest(pop[prob]))
        i = sum(s["pump_A"] for s in species.values())
        check(i, amps["rows"][key]["total_pumped_A"])
        minimum = sum(s["pump_A"]*s["min_mean_eV"] for s in species.values())
        x = brentq(lambda y: escape(y)/escape(d["electron_x"])-1-i/direct, .5, d["electron_x"])
        loss = (direct+i)*t*(1+x)
        check(loss, v*case["balances"]["end"]["electron_W_m3"])
        free = cell["heat_W"] - cell["classical_W"] - d["ion_W_m3"]*v - loss
        check(free - 1.5*t*i - 40e6, case["residual_W"]["end"])
        best = free - minimum
        tau = linked["stored_thermal_J"]/(ref["cap_W"]-best)
        check(ref["cap_W"] - linked["stored_thermal_J"]/tau, best)
        out[key] = dict(species=species, electron_A=direct+i, electron_cost_eV=t*(1+x),
                        electron_loss_W=loss, pump_A=i, min_pumped_ion_W=minimum,
                        min_mean_eV=minimum/i, max_mean_at_40MW_eV=(free-40e6)/i,
                        ceiling_free_W=best, ceiling_40MW_W=best-40e6,
                        linked_1s_advantage_W=ref["margin_at_1s_W"]-best,
                        linked_parity_s=tau)
        print(key, out[key])
    dest = DATA / "t259_drift.json"
    if dest.exists():
        raise FileExistsError(dest)
    tmp = dest.with_suffix(".tmp")
    tmp.write_text(json.dumps(dict(test="T-259", sources=hashes, MARS_net_A=circuit,
                   rows=out), indent=2, allow_nan=False)+"\n", encoding="utf8")
    tmp.replace(dest)


if __name__ == "__main__":
    main()
