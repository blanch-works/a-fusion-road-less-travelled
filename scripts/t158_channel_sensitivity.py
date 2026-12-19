"""T-158. Follow the 5 mTorr INTEREX pole near the laser and at the T-156 peak.

Run through scripts/launch.py on the CPU. Only the ion density term is varied.
This tests one continued pole, without collisions or an instrument convolution.
"""
import json
import math
from pathlib import Path

from scipy.constants import e, m_e
from scipy.optimize import brentq, newton
from scipy.special import wofz

from opentrap.disp_lhd import LayerParams, dispersion, electron_phis


FINDINGS = Path(__file__).resolve().parents[1] / "findings"
RHO_E = math.sqrt(74 * e * m_e) / (e * 0.77)
OPTICAL_K = 4 * math.pi * math.sin(0.010 / 2) / 10.6e-6


def determinant(p, x, z, fraction):
    """x = k rho_e, z = omega / Omega_i. See disp_lhd.py lines 32-50, 400-427."""
    b, w = math.sqrt(2) * x, z * p.omega_ci
    base = dispersion(p, b, w)
    if fraction == 0:
        return base
    xi = w * math.sqrt(p.tau) / b
    delta = 1j * math.sqrt(math.pi) * xi * (wofz(xi - p.u) - wofz(xi))
    phi1 = electron_phis(p, b, w)[0]
    return base + fraction * p.tau * delta * (1 + 2 * p.beta_e * phi1 / b**2)


def follow(p, ref, x, fraction, steps):
    """Continue from a stored T-156 root, first in k then in density convention."""
    z = complex(ref["wr_kernel_over_Om"], ref["gamma_over_Om"])
    x0 = ref["k_rho_e"]
    for j in range(1, 2 * steps + 1):
        xr = x0 + (x - x0) * min(j / steps, 1)
        a = fraction * max(0, j - steps) / steps
        z = complex(newton(lambda v: determinant(p, xr, v, a), z, tol=2e-12, maxiter=40))
        residual = abs(determinant(p, xr, z, a))
        cut = p.k_ve(math.sqrt(2) * xr) / p.omega_ci
        if not math.isfinite(residual) or residual >= 1e-10 or z.real >= cut:
            raise ArithmeticError((xr, a, z, residual))
    return z


def main():
    cases = json.loads((FINDINGS / "t156_council14_kernel_checks.json").read_text())["part_a"]["cases"]
    case, = [c for c in cases if c["part"] == "A1" and c["fill"] == "5 mTorr" and c["eta_i"] == 0.32]
    p = LayerParams(**{k: case[k] for k in ("drift", "tau", "beta_i", "sigma", "eta_e", "eta_i")})
    channel, peak = case["at_measured_unmagnetised"], case["fastest_unmagnetised"]
    rows = {}
    for label, x in [("T156", 0.160), ("optical", OPTICAL_K * RHO_E), ("peak", peak["k_rho_e"]),
                     *[(str(k), k * RHO_E) for k in (4430, 5180, 5930, 6000, 6680, 7430)]]:
        ref = peak if label == "peak" else channel
        row = rows[label] = {"k_rho_e": x, "k_m_inv": x / RHO_E}
        for name, f in (("straight", 0), ("shifted_density", 1)):
            z = follow(p, ref, x, f, 16)
            error = abs(z - follow(p, ref, x, f, 8))
            if error >= 1e-7:
                raise ArithmeticError((label, name, error))
            if not f and label in ("T156", "peak"):
                if abs(z - complex(ref["wr_kernel_over_Om"], ref["gamma_over_Om"])) >= 1e-8:
                    raise ArithmeticError("T-156 reference mismatch")
            row[name] = dict(wr=z.real, gamma=z.imag, abs_D=float(abs(determinant(p, x, z, f))),
                             step_difference=error)
    crossings = {}
    for name, f in (("straight", 0), ("shifted_density", 1)):
        if rows["4430"][name]["gamma"] * rows["7430"][name]["gamma"] < 0:
            crossings[name] = brentq(lambda k: follow(p, channel, k * RHO_E, f, 16).imag, 4430, 7430)
    result = dict(test="T-158", units="wr and gamma in Omega_i, crossings in inverse metres",
                  rho_e_m=RHO_E, rows=rows, crossings=crossings)
    payload = json.dumps(result, indent=2, allow_nan=False)
    (FINDINGS / "t158_channel_sensitivity.json").write_text(payload + "\n", encoding="utf-8")
    print(payload)


if __name__ == "__main__":
    main()
