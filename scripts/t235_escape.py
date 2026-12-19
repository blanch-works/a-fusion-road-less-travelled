"""T-235. First-passage upper estimate for energy escaping a static Hill surface.

Use a deterministic energy history and pitch diffusion only. The proof and
limitations are in findings/t230_power_and_orbits.md. No orbits are advanced.
"""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.special import erfc, gammainc, roots_jacobi

from opentrap import minority_ql as rates
from t231_equilibrium import M_ALPHA, Q_ALPHA, SPEED
from t232_cross import accessible

ROOT = Path(__file__).resolve().parents[1]
BIRTH = 3500.  # keV
CUT = 100.
TEMP = 12.


def ratio(energy):
    """D / A = transverse diffusion / energy loss in NRL Formulary notation.

    D is direction decorrelation, A is the fractional decrease in speed.
    A common density, Coulomb logarithm and v^-3 cancel in the ratio.
    """
    perp, loss = 0., 0.
    direct = {name: 0. for name in ("nu_s", "nu_perp", "nu_par")}
    for name, mass, weight in (("D", 3.3435838e-27, .5), ("T", 5.007357e-27, .5),
                               ("e", rates.M_E, 1.)):
        x = mass / M_ALPHA * energy / TEMP
        psi = gammainc(1.5, x)
        deriv = 2*np.sqrt(x/np.pi)*np.exp(-x)
        perp += weight*((1-.5/x)*psi + deriv)
        loss += weight*(M_ALPHA/mass*psi - deriv)
        bg = rates.Background(name, mass, 1., weight*1e20, TEMP*1e3*rates.QE)
        other = rates.test_particle_rates(M_ALPHA, 2., SPEED*np.sqrt(energy/BIRTH), bg)
        for k in direct:
            direct[k] += other[k]
    if np.any(loss <= 0) or np.any(perp <= 0):
        raise ValueError("monotone loss or angular diffusion failed")
    check = direct["nu_perp"]/(2*direct["nu_s"] - direct["nu_perp"] - direct["nu_par"])
    np.testing.assert_allclose(perp/loss, check, rtol=1e-6, atol=0)
    return perp/loss


def clocks(n, rate_ratio=None):
    # y = log(v_birth/v) advances at A. Use a fine integral inside each energy bin.
    y = np.linspace(0., .5*np.log(BIRTH/CUT), 8*n+1)
    w = np.exp(-y)
    r = (ratio if rate_ratio is None else rate_ratio)(BIRTH*w*w)
    b, q = [cumulative_trapezoid(r*w**p, y, initial=0)[::8] for p in (1, 2)]
    return w[::8]**2, b, q


def primitive(z, q):
    """Integral from 0 to z of erfc(max(t, 0)/sqrt(2q))."""
    if q == 0:
        return np.minimum(0., z)
    positive = np.maximum(z, 0.)
    return (z*erfc(positive/np.sqrt(2*q))
            - np.sqrt(2*q/np.pi)*np.expm1(-positive**2/(2*q)))


def solve(field, order, bins, rate_ratio=None):
    # Pressure-squared spatial weights. Average v_phi/v analytically.
    t, a = roots_jacobi(order, 2, 2.5)
    mu, b = roots_jacobi(order, 2, 2)
    s = (1+t[:, None])/2
    radius = np.sqrt(s*(1-mu**2))
    centre = Q_ALPHA*field/(2*M_ALPHA*SPEED)*radius**2*(1-s) - 1
    weights = np.outer(a/a.sum(), b/b.sum()) / (2*radius)

    def cdf(drift, variance):
        z = centre-drift
        result = primitive(z+radius, variance)-primitive(z-radius, variance)
        return float(np.sum(weights*result))

    energy, drift, variance = clocks(bins, rate_ratio)
    prob = np.array([cdf(d, v) for d, v in zip(drift, variance)])
    np.testing.assert_allclose(prob[0], accessible(field, order), atol=1e-12, rtol=0)
    if np.any(np.diff(prob) < -1e-12) or not 0 <= prob[0] <= prob[-1] <= 1+1e-12:
        raise ValueError("invalid first-passage envelope")
    # Charge every possible exit at the higher energy of its interval.
    widths = -np.diff(energy)
    upper = float(energy[-1] + widths @ prob[1:])
    lower_sum = float(energy[-1] + widths @ prob[:-1])
    return dict(order=order, bins=bins, accessible=float(prob[0]), loss_ceiling=upper,
                integration_bracket=upper-lower_sum, deposition_floor=1-upper,
                additional_loss_allowance_used=upper-float(prob[0]))


def main():
    budget = json.loads((ROOT/"findings/t231_budget.json").read_bytes())
    rows = []
    for field, row in zip((3, 4), budget["rows"], strict=True):
        if (row["B_T"], row["a_m"], row["c_m"], row["T_keV"], row["assumed_seconds"]) != (
                field, 1, 5, TEMP, .578):
            raise ValueError("T-231 case changed")
        levels = [solve(field, o, n) for o, n in ((64, 256), (128, 512), (128, 1024))]
        floor = levels[-1]["deposition_floor"]
        if (max(abs(r["deposition_floor"]-floor) for r in levels[:-1]) > .001
                or levels[-1]["integration_bracket"] > .001):
            raise ValueError(f"refine {field} T {levels}")
        margin = floor-row["required_fraction"]
        rows.append(dict(B_T=field, levels=levels, required=row["required_fraction"],
                         margin=margin, clears_conditional_screen=margin > .001))
        print(rows[-1], flush=True)
    out = ROOT/"findings/t235_escape.json"
    data = dict(test="T-235", status="PRELIMINARY", rows=rows, cutoff_keV=CUT,
                scope="Static Hill, common Coulomb log, deterministic mean energy loss, "
                      "angular diffusion, instantaneous loss at first access. No deadline or energy diffusion.")
    tmp = out.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n", encoding="utf8")
    tmp.replace(out)


if __name__ == "__main__":
    main()
