# Requires Pincosy1983 report PDF (not distributed).
"""T-270. Can the LBL-10453 Rev. cold Tormac data constrain heat loss?
Fixed published estimates. Diagnostics have different operating conditions.
CPU seconds via the launcher. No fit to the 5 microsecond derived value.
"""
import argparse
from math import exp, isclose, log

from c17_io import ROOT, positive, save, verified

PAPER = "papers/Pincosy_1983_Tormac_Gun_Plasma_LBL10453.pdf"
PDF = "0c65918fac1f2475d7d8603dd8d23bc3276edc7e06c6d5cf2c8f73f244c505f6"
# Fig. 9 and the accompanying discussion. Local chord at R = 27.7 cm.
# Temperature pair on PDF p. 26 at 8 psia. Width from Fig. 11 and text.
# Section IV estimates 25 us for two radii, with no fit to the 15 us.
INPUT = dict(density_us=15., t0_us=7., t1_us=12., start_eV=16., end_eV=8.,
             quoted_energy_us=5., reference_us=25., reference_width_rho=2.,
             measured_combined_rho=[2., 3.], inventory_pairs=4e18,
             inventory_T_eV=15., quoted_inventory_J=20.)


def clocks(density_us, dt_us, start_eV, end_eV):
    for name, v in (("density time", density_us), ("interval", dt_us),
                    ("initial temperature", start_eV), ("final temperature", end_eV)):
        positive(v, name)
    if end_eV >= start_eV:
        raise ValueError("requires decay")
    temp = dt_us / log(start_eV/end_eV)
    energy = 1 / (1/density_us + 1/temp)
    # Direct endpoint identity independent of reciprocal time arithmetic.
    fraction = exp(-dt_us/density_us)*end_eV/start_eV
    if not isclose(exp(-dt_us/energy), fraction, rel_tol=1e-12):
        raise ValueError("density x temperature closure failed")
    return dict(temperature_us=temp, inferred_energy_us=energy,
                energy_remaining=fraction, density_over_energy_time=density_us/energy)


def width_test(reference_us, reference_width, density_us, combined, per_boundary):
    """Assume fixed escape throughput per unit width. No temperature rescaling."""
    lo, hi = combined
    for value in (reference_us, reference_width, density_us, lo, hi):
        positive(value, "clock or width")
    if lo > hi:
        raise ValueError("reversed width bounds")
    divisor = 2 if per_boundary else 1
    target = reference_us*reference_width/density_us
    shortest = reference_us*reference_width/(hi/divisor)
    longest = reference_us*reference_width/(lo/divisor)
    return dict(convention="per boundary" if per_boundary else "combined",
                required_width_rho=target, required_combined_rho=divisor*target,
                density_time_range_us=[shortest, longest],
                within_quoted_width=lo <= divisor*target <= hi,
                throughput_factor_at_widest=shortest/density_us)


def report(root=ROOT):
    verified(root/PAPER, PDF)
    p = INPUT
    decay = clocks(p["density_us"], p["t1_us"]-p["t0_us"], p["start_eV"], p["end_eV"])
    widths = [width_test(p["reference_us"], p["reference_width_rho"], p["density_us"],
                         p["measured_combined_rho"], per) for per in (False, True)]
    energy = 3*p["inventory_pairs"]*p["inventory_T_eV"]*1.602176634e-19
    return dict(test="T-270", status="PRELIMINARY", paper=PAPER, paper_sha256=PDF,
                inputs=p, clocks=decay, widths=widths,
                rounded_energy_clock_matches=round(decay["inferred_energy_us"]) == p["quoted_energy_us"],
                illustrative_inventory_J=energy,
                inventory_over_quoted=energy/p["quoted_inventory_J"],
                assumptions="Fixed volume, chord tracks density, fixed Ti/Te. Width "
                            "normalised at assumed Ti=10 eV. Saturation may broaden it.",
                verdict="Derived energy clock. Mixed 7/8 psia conditions, different "
                        "chords and unknown return preclude an independent hot loss score.")


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    save(ROOT/"findings/t270_cold_decay.json", report(), __file__)
