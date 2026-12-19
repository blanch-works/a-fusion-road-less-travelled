"""T-236. Alpha deposition screen under dilution at fixed Hill pressure."""
import json
import numpy as np
from scipy.special import gammainc

import t231_equilibrium as hill
import t231_budget as budget
import t235_escape as esc
import zero_d_advanced_fuels as fuel

ME = 9.1093837e-31
EPS0 = 8.8541878128e-12
HBAR = 1.054571817e-34
MA = hill.M_ALPHA
T = esc.TEMP


def mix(zeff, ash):
    """Number densities per free electron. Ash and carbon are fully stripped."""
    carbon = (zeff - 1 - 2*ash)/30
    if carbon < -1e-14 or ash < 0:
        raise ValueError("impossible charge balance")
    carbon = max(0., carbon)
    dt = 1-2*ash-6*carbon
    if dt <= 0:
        raise ValueError("no DT")
    ions = [(3.3435838e-27, 1, dt/2), (5.007357e-27, 1, dt/2),
            (MA, 2, ash), (12*1.6605390666e-27-6*ME, 6, carbon)]
    for power, target in ((1, 1.), (2, zeff)):
        np.testing.assert_allclose(sum(z**power*f for _, z, f in ions), target, rtol=1e-13)
    return ions


def coulomb_log(v2, m, z, ne):
    """SI impact parameters, electron screening and rms relative speed."""
    mu = MA*m/(MA+m)
    u2 = v2 + 3*T*fuel.KEV/m
    debye = np.sqrt(EPS0*T*fuel.KEV/(ne*hill.E_CHARGE**2))
    classical = 2*z*hill.E_CHARGE**2/(4*np.pi*EPS0*mu*u2)
    quantum = HBAR/(2*mu*np.sqrt(u2))
    return np.log(debye/np.maximum(classical, quantum))


def rates(energy, ions, ne_peak):
    """Bound D/A at each energy using the two density endpoints.

    NRL Formulary pp. 32 and 35. Use the impact-parameter definition
    with one characteristic relative speed for each Maxwellian species.
    """
    v2 = hill.SPEED**2*energy/esc.BIRTH
    if not (v2.max() < T*fuel.KEV/ME and v2.min() > T*fuel.KEV/min(i[0] for i in ions)):
        raise ValueError("outside velocity ordering")
    total = np.zeros((2, 2, energy.size))
    for m, z, fraction in [(ME, 1, 1.)] + ions:
        if not fraction:
            continue
        log = coulomb_log(v2, m, z, ne_peak)
        if np.min(log) <= 1:
            raise ValueError("Coulomb logarithm too small")
        x = energy/T*m/MA
        g = gammainc(1.5, x)
        gp = 2*np.sqrt(x/np.pi)*np.exp(-x)
        terms = fraction*z**2*np.array([(1-.5/x)*g+gp, MA/m*g-gp])
        total[0] += terms*log
        total[1] += terms
    # At lower n_e each log increases by the same amount. The ratio of
    # affine functions with positive denominator lies between its endpoints.
    if not np.all(total > 0):
        raise ValueError("nonpositive angular or energy loss rate")
    return np.max(total[:, 0]/total[:, 1], axis=0)


def case(ref, zeff, ash):
    field = ref["B_T"]
    ions = mix(zeff, ash)
    dt = ions[0][2] + ions[1][2]
    scale = 2/(1+sum(f for _, _, f in ions))
    peak = hill.p_max(B0=field)*scale/(2*T*fuel.KEV)
    fusion = ref["fusion_W"]*(dt*scale)**2
    brem = ref["brems_W"]*scale**2*fuel.brems_W_m3(1e20, zeff, T)/fuel.brems_W_m3(1e20, 1., T)
    required = (ref["thermal_J"]/(.8*ref["assumed_seconds"])+brem-fusion/10)/(fusion*3.5/17.6)
    if zeff == 1:
        np.testing.assert_allclose(required, ref["required_fraction"], atol=1e-13)

    def envelope(energy):
        return rates(energy, ions, peak)

    coarse, fine = [esc.solve(field, order, n, envelope) for order, n in ((64, 256), (96, 512))]
    floor = fine["deposition_floor"]
    shift = abs(floor-coarse["deposition_floor"])
    if max(shift, fine["integration_bracket"]) > .001:
        raise ValueError("unresolved integration")
    logs = {name: coulomb_log(hill.SPEED**2*np.array([1., esc.CUT/esc.BIRTH]), m, z, peak).tolist()
            for name, (m, z, f) in zip(("e","D","T","He","C"), [(ME,1,1.)]+ions) if f}
    return dict(B_T=field, Zeff=zeff, helium_per_electron=ash, carbon_per_electron=ions[3][2],
                peak_logs_birth_cutoff=logs,
                fuel_per_electron=dt, peak_ne_m3=peak, fusion_W=fusion, brems_W=brem,
                required=required, floor=floor, margin=floor-required, refinement_shift=shift,
                integration_bracket=fine["integration_bracket"], clears=bool(floor-required > .001))


def main():
    results, excluded = [], []
    for z in (1., 1.2, 1.5):
        for ash in (0., .05, .1):
            if z < 1+2*ash:
                excluded.append(dict(Zeff=z, helium_per_electron=ash))
    for field in (3., 3.5, 4.):
        ref = budget.requirement(field)
        for z in (1., 1.2, 1.5):
            for ash in (0., .05, .1):
                if z >= 1+2*ash:
                    r = case(ref, z, ash)
                    results.append(r)
                    print(field, z, ash, *[round(r[k], 6) for k in ("required","floor","margin")], flush=True)
    out = esc.ROOT/"findings/t236_composition.json"
    tmp = out.with_suffix(".tmp")
    tmp.write_text(json.dumps(dict(test="T-236", status="PRELIMINARY", rows=results,
                                   excluded_negative_carbon=excluded,
                                   scope="Fixed Hill pressure, 12 keV, 0.578 s. T-235 with species logs, "
                                         "uniform He and carbon fractions. Bremsstrahlung only."),
                              indent=2, allow_nan=False)+"\n", encoding="utf8")
    tmp.replace(out)


if __name__ == "__main__":
    main()
