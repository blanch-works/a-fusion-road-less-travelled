"""T-237 static Hill size, initial resistive decay and energy inventory screens (SI)."""
import hashlib
import json
import math
from pathlib import Path

from scipy.optimize import brentq

import t231_equilibrium as hill
import t236_composition as composition

ROOT = Path(__file__).resolve().parents[1]
A, C = 1., 5.
TEMP_EV = 12000.
LOG_LAMBDA = 17.
E = hill.E_CHARGE
MU = hill.MU0


def evaluate(row):
    b, ne, z = row["B_T"], row["peak_ne_m3"], row["Zeff"]
    ions = composition.mix(z, row["helium_per_electron"])
    mass = (ions[0][0]+ions[1][0])/2
    temp = E*TEMP_EV
    p0 = hill.p_max(A, C, b)
    if not math.isclose(p0, ne*temp*(1+sum(f for _, _, f in ions)), rel_tol=1e-10):
        raise ValueError("pressure or composition mismatch")
    rho = math.sqrt(mass*temp)/(E*b)
    sbar = A/(8*rho)
    # Single effective D-T mass for the reference. Also give the species sum.
    skin = 1/math.sqrt(MU*ne*E**2*sum(zj**2*f/m for m, zj, f in ions))
    pure = A*math.sqrt(MU*E**2*p0/(2*temp*mass))
    volume = 4*math.pi*A*A*C/3
    thermal = 1.5*p0*16/35*volume
    aux = row["fusion_W"]/10
    alpha = row["fusion_W"]*3.5/17.6

    # Perpendicular Spitzer value (NRL Plasma Formulary, T in eV, ohm cm to ohm m).
    eta = 1.03e-4*z*LOG_LAMBDA/TEMP_EV**1.5
    j_edge = b*(4/A**2+1/C**2)*A/MU
    power = eta*j_edge**2*.4*volume
    # Rate at the interior null, with fixed separatrix flux and zero motional emf.
    emf = math.pi*A*eta*j_edge
    flux = 2*math.pi*b*A*A/8
    # Midplane charge-flow difference J/en_e. Solve on the outside of the null.
    speed = math.sqrt(temp/composition.ME)
    x = brentq(lambda x: 4*x*(1-x*x)-j_edge/(ne*E*speed), 1/math.sqrt(2), 1.)
    return dict(B_T=b, rho_i_m=rho, rho_alpha_m=hill.M_ALPHA*hill.SPEED/(hill.Q_ALPHA*b),
                sbar=sbar, sbar_sqrt2=sbar/math.sqrt(2), sbar_over_E=sbar*A/C,
                Sstar_pure_single_mass=pure, Sstar_over_E_pure=pure*A/C,
                Sstar_mix=A/skin, Sstar_over_E_mix=A*A/(skin*C),
                Sstar_over_E_mix_mean=A*A*math.sqrt(16/35)/(skin*C),
                J_edge_A_m2=j_edge, I_phi_A=2*A*C*j_edge/3,
                electron_thermal_drift_edge_distance_m=A*(1-x),
                eta_ohm_m=eta, emf_V=emf, flux_Wb=flux, initial_decay_s=flux/emf,
                ohmic_W=power, Q10_aux_W=aux, ideal_fraction_aux=power/aux,
                resistivity_multiplier_at_full_aux=aux/power,
                thermal_J=thermal, alpha_birth_W=alpha,
                alpha_over_thermal_if_30ms=alpha*.030/thermal,
                seconds_for_40pct_total_energy=thermal*(.4/.6)/alpha,
                beam_seconds_for_40pct_total_at_Q10=thermal*(.4/.6)/aux,
                deposition_floor=row["floor"], required=row["required"])


def screen():
    data = (ROOT/"findings/t236_composition.json").read_bytes()
    selected = [r for r in json.loads(data)["rows"]
                if r["Zeff"] == 1.2 and r["helium_per_electron"] == .05]
    if [r["B_T"] for r in selected] != [3., 3.5, 4.]:
        raise ValueError("field grid")
    return dict(test="T-237", status="PRELIMINARY",
                source_sha256=hashlib.sha256(data).hexdigest(), a_m=A, half_length_m=C,
                T_eV=TEMP_EV, ln_Lambda=LOG_LAMBDA, Zeff=1.2, helium_per_electron=.05,
                assumptions="Static Hill. Reference ion mass is mean D-T. Skin depths use peak "
                "density except explicit mean. Energy residence 30 ms and 40% share are "
                "sensitivities. Initial Spitzer decay assumes fixed edge flux. No stability solver.",
                rows=[evaluate(r) for r in selected])


if __name__ == "__main__":
    result = screen()
    output = ROOT/"findings/t237_hill.json"
    tmp = output.with_suffix(".tmp")
    tmp.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf8")
    tmp.replace(output)
    print(result["rows"][1])
