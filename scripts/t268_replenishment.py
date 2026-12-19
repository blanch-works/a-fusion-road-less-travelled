"""T-268. Hammer sheath-frame inflow and the T-267 power ceiling.

One conditional calculation per published branch. No fitted heat flux.
Run through scripts/launch.py on the CPU slot. See notes/c17_ready.md.
"""
import argparse
import json
from math import isclose, pi, sqrt

from c17_io import ROOT, positive, save, verified

PAPER = "papers/Hammer_1979_Tormac_Annihilation.pdf"
PDF = "615e8c4d06f3257b4ee8cdf6a30348123d15f35adbd06f9471ef600cf4ab9ca3"
PARENT = "7fb10cae85dec6627cfe7cea993357da0f35e779ad990a9928387dcbbcdfaf6b"
EV = 1.602176634e-19
BRANCHES = (
    ("slow", 1, "Cool electrons, typically Te/Ti about 0.1. Equal-T transfer unsupported."),
    ("fast", 30, "Reversal, singular ion loss and rescaled resistivity required. "
                 "Warm electrons alone do not select this branch."),
)


def budget(parent):
    if parent["test"] != "T-267" or parent["temperature_eV"] != 12000:
        raise ValueError("wrong reference plasma")
    row, = [r for r in parent["rows"] if r["B_T"] == 3 and r["p_over_core"] == 1
            and r["width_in_rho"] == 1 and r["Bp_over_B"] == [1, 1]]
    area = sum(z["area_m2"] for z in row["zones"].values())
    temp = parent["temperature_eV"] * EV
    rho = sqrt(2 * parent["ion_mass_kg"] * temp) / (EV * row["B_T"])
    if not (isclose(area, 4*pi*pi*row["major_m"]*row["a_m"], rel_tol=1e-12)
            and isclose(area*row["allowance_W_m2"], row["allowance_W"], rel_tol=1e-12)
            and all(isclose(z["thickness_m"], rho, rel_tol=1e-12)
                    for z in row["zones"].values())):
        raise ValueError("area, power or radius mismatch")
    return dict(area_m2=area, power_W=row["allowance_W"], n_upstream_m3=row["n_m3"],
                rho_m=rho, tau_ii_s=row["collision_s"], T_J=temp)


def price(b, coefficient, *, conversion=1., returned=0., heat_only_W=0.):
    """conversion maps Hammer's rho*nu to the lab convention.

    returned is the fraction of the incident pair flux recovered with all
    its energy. Lost energy on returning trajectories belongs in heat_only_W.
    """
    for key, value in b.items():
        positive(value, key)
    positive(coefficient, "erosion coefficient")
    positive(conversion, "speed conversion")
    if not 0 <= returned < 1 or not 0 <= heat_only_W <= b["power_W"]:
        raise ValueError("invalid recovery fraction or independent heat")
    speed = coefficient * conversion * b["rho_m"] / b["tau_ii_s"]
    incident = speed * b["n_upstream_m3"]
    net = incident * (1-returned)
    pairs = net * b["area_m2"]
    cap = (b["power_W"] - heat_only_W) / pairs
    thermal = 3*b["T_J"]  # 3/2 kT per species, equal-temperature upstream
    load = thermal*pairs + heat_only_W
    if not isclose(pairs*cap + heat_only_W, b["power_W"], rel_tol=1e-12):
        raise ValueError("energy closure failed")
    return dict(speed_m_s=speed, incident_pairs_m2_s=incident,
                recovered_fraction=returned, conversion=conversion,
                net_pairs_m2_s=net, heat_only_W=heat_only_W,
                max_energy_keV_per_net_pair=cap/(1000*EV),
                max_energy_over_T=cap/b["T_J"], thermal_proxy_W=load,
                proxy_over_allowance=load/b["power_W"],
                proxy_fits=load <= b["power_W"],
                max_conversion_at_thermal_proxy=conversion * cap / thermal)


def report(root=ROOT):
    verified(root/PAPER, PDF)
    b = budget(json.loads(verified(root/"findings/t267_skin.json", PARENT)))
    rows = [dict(branch=name, coefficient=c, applicability=scope,
                 **price(b, c)) for name, c, scope in BRANCHES]
    return dict(test="T-268", status="PRELIMINARY", t267_sha256=PARENT,
                paper=PAPER, paper_sha256=PDF, budget=b, branches=rows,
                normalization="Hammer pp. 38–39, 106–108, IV.7. Interior density times "
                              "sheath-frame speed. Nominal rho and collision clock from T-267. "
                              "3 kT at 12 keV is an upstream inventory proxy, no enthalpy bound.",
                verdict="Conditional energy ceilings only. Physical transfer unscored "
                        "without matching branch, speed convention and net energy path.")


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    save(ROOT/"findings/t268_replenishment.json", report(), __file__)
