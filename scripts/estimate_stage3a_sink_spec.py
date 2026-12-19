"""What the cold end of the alpha channel has to do: a specification for the sink (retrospective of 2026-12-08; Fable).

Behind a plug the alphas cannot leave along the field once the waves have taken their perpendicular energy
(blocker B7).  Waves diffuse particles; they gain energy from the alphas only if something removes alphas at the
low-energy end of the range they act on.  In an open mirror that was the loss cone.  This script asks how fast and
how selective a replacement has to be.

Model (isotropic in pitch, one dimension in speed; per alpha born):

* collisions with protons, boron and electrons: the Rosenbluth-Landau operator of the project (Mesa Dame Eq. 7,
  Chang-Cooper), zero flux at both ends, so that helium left alone ends as a Maxwellian at the ion temperature;
* waves: a diffusion in speed, ``(1/x^2) d/dx (x^2 D_w df/dx)``, with ``D_w`` constant between two energies and zero
  outside (the upper edge stands for a zero of the Bessel function above the birth spectrum, check 8 of Council 7);
* a sink: helium below an energy ``K_p`` removed at a rate ``1 / tau_p`` (or helium of every energy: a blind pump);
* the birth spectrum of the project (``flat_secondary``).

Outputs per case: the share of the birth energy that the waves receive (negative: the waves pay), the share that
collisions give to electrons, protons and boron, the energy that leaves with the helium, and the helium held.
The ledger closes: birth = waves + collisions + exit.

The model spreads the alphas in speed, as if pitch-angle scattering were fast.  It is not: in the project's operator an
anisotropy decays in 0.9-2.6 s at 3 MeV and 0.2-0.5 s at 1 MeV, as slowly as the drag.  Waves that take perpendicular
energy only reach the parallel part of the birth energy only that fast, so the shares printed here are upper bounds.

Usage:  python scripts/estimate_stage3a_sink_spec.py
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import solve_banded

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

from opentrap import falpha_semi as fs  # noqa: E402
from opentrap.dist import pb11_birth_spectrum  # noqa: E402
from opentrap.species import make_species  # noqa: E402

N_P, N_B = 8.5e19, 1.5e19
T_REF_EV = 2.9e6
S_ALPHA = 3.0 * 0.86e6 / (8.68e6 * 1.602176634e-19)          # alphas born per m^3 and second
E_F_MEV = 8.68


def partners():
    n_a = 0.02 * (N_P + N_B)
    sp_a = make_species("alpha", n_a, T_eV=0.0, mass_mode="real", role="energetic")
    bgs = {"p": fs.BackgroundCollisionalSpecies(make_species("p", N_P, T_eV=300e3, mass_mode="real"), 25.15),
           "B11": fs.BackgroundCollisionalSpecies(make_species("B11", N_B, T_eV=300e3, mass_mode="real"), 24.53),
           "e": fs.BackgroundCollisionalSpecies(make_species("e", N_P + 5 * N_B + 2 * n_a, T_eV=150e3, mass_mode="real"), 23.45)}
    return sp_a, bgs


def _tri(sub, diag, sup, g):
    out = diag * g
    out[1:] += sub * g[:-1]
    out[:-1] += sup * g[1:]
    return out


def solve(*, band_MeV: tuple[float, float] | None, tau_wave_s: float = 0.01, tau_pump_s: float | None = 0.01,
          pump_below_MeV: float | None = 0.5, n_x: int = 1200, x_max: float = 1.75) -> dict:
    """Steady state per alpha born per second.

    ``band_MeV``: the energies between which the waves diffuse (None: no waves).  ``tau_wave_s``: the time the waves
    take to spread a particle across the band, ``(x_b - x_a)^2 / (2 D_w)``.  ``tau_pump_s``: removal time of the
    sink (None: no sink; then the helium has no steady state unless ``pump_below_MeV`` is also None and ... it is an
    error).  ``pump_below_MeV``: the sink acts below this energy only (None: on every energy).
    """
    if tau_pump_s is None:
        raise ValueError("without a sink the helium has no steady state")
    sp_a, bgs = partners()
    xf = np.linspace(0.02, x_max, n_x + 1)
    xc, V, sub, diag, sup = fs.build_chang_cooper_radial_matrix(xf, sp_a, T_REF_EV, list(bgs.values()), zero_flux_inner=True, zero_flux_outer=True)
    E = T_REF_EV * 1e-6 * xc * xc                                               # MeV
    S_raw = pb11_birth_spectrum(E, kind="flat_secondary") / xc
    S = S_raw / float(np.sum(V * S_raw))                                         # one alpha per second

    # waves: flux through face j + 1/2 is x_f^2 D_w (g_(j+1) - g_j) / dx
    w_sub, w_diag, w_sup = np.zeros(n_x - 1), np.zeros(n_x), np.zeros(n_x - 1)
    if band_MeV is not None:
        xa, xb = (np.sqrt(np.array(band_MeV) / (T_REF_EV * 1e-6)))
        D0 = (xb - xa) ** 2 / (2.0 * tau_wave_s)
        x_int, dx = xf[1:-1], xc[1:] - xc[:-1]
        c = np.where((x_int >= xa) & (x_int <= xb), D0, 0.0) * x_int ** 2 / dx   # per face
        w_sup, w_sub = c / V[:-1], c / V[1:]
        w_diag[:-1] -= c / V[:-1]
        w_diag[1:] -= c / V[1:]
    nu_p = np.where(E < pump_below_MeV, 1.0, 0.0) / tau_pump_s if pump_below_MeV is not None else np.full(n_x, 1.0 / tau_pump_s)

    ab = np.zeros((3, n_x))
    ab[0, 1:] = -(sup + w_sup)
    ab[1, :] = -(diag + w_diag - nu_p)
    ab[2, :-1] = -(sub + w_sub)
    f = solve_banded((1, 1), ab, S)

    birth = float(np.sum(V * S * E))
    to_waves = -float(np.sum(V * E * _tri(w_sub, w_diag, w_sup, f)))
    to_plasma = -float(np.sum(V * E * _tri(sub, diag, sup, f)))
    out_energy = float(np.sum(V * E * nu_p * f))
    out_number = float(np.sum(V * nu_p * f))
    parts = {}
    for name, bg in bgs.items():
        _, _, s1, d1, u1 = fs.build_chang_cooper_radial_matrix(xf, sp_a, T_REF_EV, [bg], zero_flux_inner=True, zero_flux_outer=True)
        parts[name] = -float(np.sum(V * E * _tri(s1, d1, u1, f)))
    held = float(np.sum(V * f))
    return {"band_MeV": band_MeV, "tau_wave_s": tau_wave_s if band_MeV is not None else None, "tau_pump_s": tau_pump_s, "pump_below_MeV": pump_below_MeV,
            "birth_energy_MeV": birth, "to_waves_MeV": to_waves, "to_plasma_by_collisions_MeV": to_plasma, "leaves_with_the_helium_MeV": out_energy,
            "ledger_residual_MeV": birth - to_waves - to_plasma - out_energy, "alphas_out_per_alpha_born": out_number,
            "collisions_by_partner_MeV": parts, "sum_of_partners_over_total": sum(parts.values()) / to_plasma if to_plasma else None,
            "share_to_waves": to_waves / birth, "share_to_electrons": parts["e"] / birth, "share_to_protons": parts["p"] / birth,
            "share_to_boron": parts["B11"] / birth, "share_leaving": out_energy / birth, "exit_energy_MeV": out_energy / out_number,
            "exit_share_of_fusion_power": 3.0 * out_energy / E_F_MEV,
            "helium_held_s": held, "helium_per_cent_of_fuel_ions": 100.0 * S_ALPHA * held / (N_P + N_B),
            "mean_energy_held_MeV": float(np.sum(V * f * E)) / held}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", type=Path, default=REPO / "findings" / "stage3a_sink_spec.json")
    args = ap.parse_args()
    rows = []

    def show(label, **kw):
        r = solve(**kw)
        r["label"] = label
        rows.append(r)
        print(f"{label:62s} waves {100 * r['share_to_waves']:+6.1f}%  e {100 * r['share_to_electrons']:5.1f}%  p {100 * r['share_to_protons']:5.1f}%  B {100 * r['share_to_boron']:5.1f}%"
              f"  leaves {100 * r['share_leaving']:5.1f}% ({r['exit_energy_MeV']:.2f} MeV each)  helium {r['helium_per_cent_of_fuel_ions']:5.2f}%  ledger {r['ledger_residual_MeV']:+.1e}")
        return r

    print("Share of the alpha birth energy (mean %.2f MeV) by destination:" % solve(band_MeV=None)["birth_energy_MeV"])
    print("\n-- no waves: collisions only, thermal helium removed below 0.5 MeV")
    for tp in (0.01, 0.1, 1.0):
        show(f"no waves; sink below 0.5 MeV in {tp:g} s", band_MeV=None, tau_pump_s=tp)
    print("\n-- waves that stop at 1.5 MeV (they do not reach the helium the sink removes): wall at 5 MeV")
    for tw in (0.3, 0.03, 0.003):
        show(f"waves 1.5-5 MeV in {tw:g} s; sink below 0.5 MeV in 0.01 s", band_MeV=(1.5, 5.0), tau_wave_s=tw, tau_pump_s=0.01)
    print("\n-- waves that reach down to the sink (0.3-5 MeV), spreading a particle in 10 ms: the sink's speed")
    for tp in (0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1.0):
        show(f"waves 0.3-5 MeV in 0.01 s; sink below 0.5 MeV in {tp:g} s", band_MeV=(0.3, 5.0), tau_wave_s=0.01, tau_pump_s=tp)
    print("\n-- the same with slower waves (sink in 3 ms)")
    for tw in (0.001, 0.01, 0.03, 0.1, 0.3, 1.0):
        show(f"waves 0.3-5 MeV in {tw:g} s; sink below 0.5 MeV in 0.003 s", band_MeV=(0.3, 5.0), tau_wave_s=tw, tau_pump_s=0.003)
    print("\n-- where the sink acts (waves 0.3-5 MeV in 10 ms, sink in 3 ms)")
    for kp in (0.35, 0.5, 0.75, 1.0, 1.5):
        show(f"sink below {kp:g} MeV", band_MeV=(0.3, 5.0), tau_wave_s=0.01, tau_pump_s=0.003, pump_below_MeV=kp)
    print("\n-- a blind sink (helium of every energy), waves 0.3-5 MeV in 10 ms")
    for tp in (0.01, 0.054, 0.27, 1.0):
        show(f"blind sink in {tp:g} s", band_MeV=(0.3, 5.0), tau_wave_s=0.01, tau_pump_s=tp, pump_below_MeV=None)
    print("\n-- no wall: the waves reach 7 MeV")
    show("waves 0.3-7 MeV in 0.01 s; sink below 0.5 MeV in 0.003 s", band_MeV=(0.3, 7.0), tau_wave_s=0.01, tau_pump_s=0.003)

    out = {"metadata": {"script": "scripts/estimate_stage3a_sink_spec.py",
                        "status": "PRELIMINARY: isotropic one-dimensional model, constant diffusion in a band, fast pitch-angle scattering assumed",
                        "alphas_born_m3_s": S_ALPHA}, "rows": rows}
    args.out.write_text(json.dumps(out, indent=1), encoding="utf-8", newline="\n")
    print(f"Saved {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
