"""The side wall as the cold end: the most the waves can take on a path that ends at the wall (Council 9; Fable).

A wave with azimuthal mode number ``m`` and frequency ``omega`` moves an alpha in energy and in radius together:
``dP_theta = (m / omega) dK``, and with ``P_theta = q B r^2 / 2`` for the guiding centre,

    d(r^2 / a^2) = - dK / c,        c = q B a^2 omega / (2 m)        (outward as the alpha cools),

so ``c`` is the energy an alpha gives up between the axis and the wall of a column of radius ``a``.  The path is a line
in ``(K, r^2)``.  It ends at the wall (the alpha strikes it with what is left), or where the energy the wave can reach
is used up (the alpha stays inside as helium), or, in a plugged cell, where the alpha escapes over the plug.

This script takes the limit of ideal one-way cooling along that path (no collisions, no upward steps): the
geometric ceiling proposed as the first calculation by Astra in Council 9.  It is exact for diffusion along a path
whose cold end is the wall and whose hot end reflects, and an overestimate for paths that end inside.

Two places for the resonance:

* ``midplane``: the wave takes perpendicular energy at the midplane field, ``d mu = dK / B0``.  The parallel energy
  at the midplane is out of reach.  An alpha whose magnetic moment has fallen far enough passes the mirror and leaves
  over the plug if its parallel energy at the throat exceeds ``2 e phi``.
* ``turning``: the wave acts where the alpha turns, ``d mu = dK / B_turn``.  There all the energy is perpendicular,
  and the turning field is preserved, ``(K - dK) / (mu - dK / B_turn) = B_turn``, so all of it is within reach.
  Alphas born in the loss cone turn at the plug; for them the wave is taken to act at the throat.
  With ``same_m=True`` one mode number serves every zone, and ``c`` rises as ``B_turn / B0``.

Births: the project's spectrum, isotropic, at the midplane, with a radial profile ``(1 - r^2/a^2)^2`` (a parabolic
density) or flat.  Finite gyroradius (25 mm at 3 MeV against ``a = 0.6 m``) is neglected.

Usage:  python scripts/estimate_stage3a_radial_ceiling.py
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

from opentrap.dist import pb11_birth_spectrum  # noqa: E402

MIRROR_RATIO = 5.0
PLUG_MV = 1.13
A_M, B0_T = 0.6, 10.0
Q_ALPHA, M_ALPHA, MEV = 2 * 1.602176634e-19, 6.6446573357e-27, 1.602176634e-13
OMEGA_ALPHA = Q_ALPHA * B0_T / M_ALPHA
RHO_P_M = 7.91e-3
C_SCAN_MEV = (1.0, 1.5, 2.0, 2.5, 2.9, 3.5, 4.0, 5.0, 6.0, 8.0)


def mode_number(c_MeV: float, harmonic: int, a_m: float = A_M) -> float:
    """Azimuthal mode number that gives the path constant ``c`` at the alpha harmonic ``harmonic``."""
    return Q_ALPHA * B0_T * a_m ** 2 * harmonic * OMEGA_ALPHA / (2.0 * c_MeV * MEV)


def births(n_E: int, n_xi: int, n_u: int, profile: str, spectrum: str | float):
    """Midpoint grids and weights (each normalised to one alpha)."""
    if isinstance(spectrum, str):
        edges = np.linspace(0.02, 8.0, n_E + 1)
        E = 0.5 * (edges[1:] + edges[:-1])
        wE = np.asarray(pb11_birth_spectrum(E, kind=spectrum), dtype=float)
    else:                                                       # a single energy (benchmarks)
        E, wE = np.array([float(spectrum)]), np.array([1.0])
    xi = (np.arange(n_xi) + 0.5) / n_xi                         # |v_par| / v at the midplane
    u = (np.arange(n_u) + 0.5) / n_u                            # r^2 / a^2
    wu = (1.0 - u) ** 2 if profile == "parabolic" else np.ones(n_u)
    if profile not in ("parabolic", "flat"):
        raise ValueError(profile)
    return E, wE / wE.sum(), xi, np.full(n_xi, 1.0 / n_xi), u, wu / wu.sum()


def ceiling(c_MeV: float, *, mode: str = "midplane", profile: str = "parabolic", e_phi_MV: float = PLUG_MV,
            mirror_ratio: float = MIRROR_RATIO, same_m: bool = False, spectrum: str | float = "flat_secondary",
            n_E: int = 200, n_xi: int = 200, n_u: int = 200) -> dict:
    """Where the birth energy ends under ideal one-way cooling along the path (shares of the birth energy)."""
    E, wE, xi, wxi, u, wu = births(n_E, n_xi, n_u, profile, spectrum)
    K = E[:, None, None]
    s2 = (1.0 - xi ** 2)[None, :, None]                         # perpendicular share at the midplane
    d = (1.0 - u)[None, None, :]
    w = wE[:, None, None] * wxi[None, :, None] * wu[None, None, :]
    R, barrier = mirror_ratio, 2.0 * e_phi_MV
    K, s2, d = np.broadcast_arrays(K, s2, d)
    Kperp = K * s2
    trapped = s2 > 1.0 / R                                      # turns magnetically before the throat
    prompt = (~trapped) & (K - R * Kperp > barrier)             # born passing the mirror and the plug

    if mode == "midplane":
        avail, need = Kperp, c_MeV * d
        # cooling by x at the midplane: parallel energy at the throat is K - x - R (Kperp - x); the alpha leaves when it exceeds 2 e phi
        x_exit = np.where(prompt, 0.0, (barrier - K + R * Kperp) / (R - 1.0))
    elif mode == "turning":
        avail = np.where(trapped, K, R * Kperp)
        need = c_MeV * d * (np.where(trapped, 1.0 / s2, R) if same_m else 1.0)
        x_exit = np.where(prompt, 0.0, np.inf)                  # cooling at the turning point never opens the plug
    else:
        raise ValueError(mode)

    x = np.minimum(np.minimum(avail, need), x_exit)             # energy given to the wave
    over = x_exit <= np.minimum(avail, need)
    wall = (~over) & (need <= avail)
    held = ~(over | wall)
    left = K - x
    birth = float(np.sum(w * K))

    def share(mask, q):
        return float(np.sum(w[mask] * q[mask])) / birth

    def number(mask):
        return float(np.sum(w[mask]))

    def mean(mask):
        n = number(mask)
        return float(np.sum(w[mask] * left[mask])) / n if n > 0 else None

    above = wall & (left > 1.0)
    out = {"c_MeV": c_MeV, "mode": mode, "profile": profile, "e_phi_MV": e_phi_MV, "same_m": same_m,
           "birth_energy_MeV": birth,
           "share_to_waves": float(np.sum(w * x)) / birth,
           "share_to_waves_from_alphas_that_reach_the_wall": share(wall, x),
           "share_to_waves_from_alphas_that_stay": share(held, x),
           "share_striking_the_wall": share(wall, left), "share_left_in_helium_that_stays": share(held, left),
           "share_leaving_over_the_plug": share(over, left),
           "helium_to_the_wall": number(wall), "helium_that_stays": number(held), "helium_over_the_plug": number(over),
           "wall_strike_energy_mean_MeV": mean(wall), "stay_energy_mean_MeV": mean(held), "over_the_plug_energy_mean_MeV": mean(over),
           "wall_strikes_above_1MeV_of_all_helium": number(above),
           "wall_strike_energy_above_1MeV_share": share(above, left),
           "mode_number_at_2nd_harmonic": mode_number(c_MeV, 2)}
    out["ledger_residual"] = 1.0 - (out["share_to_waves"] + out["share_striking_the_wall"]
                                    + out["share_left_in_helium_that_stays"] + out["share_leaving_over_the_plug"])
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", type=Path, default=REPO / "findings" / "stage3a_radial_ceiling.json")
    args = ap.parse_args()
    rows = []
    cases = (("midplane resonance, plug 1.13 MV", dict(mode="midplane")),
             ("midplane resonance, open mirror (no plug)", dict(mode="midplane", e_phi_MV=0.0)),
             ("turning-point resonance, every zone tuned", dict(mode="turning")),
             ("turning-point resonance, one mode number", dict(mode="turning", same_m=True)),
             ("turning-point resonance, every zone tuned, flat births", dict(mode="turning", profile="flat")),
             ("midplane resonance, plug 1.13 MV, flat births", dict(mode="midplane", profile="flat")))
    for label, kw in cases:
        print(f"\n-- {label}")
        print("   c MeV   m(2nd)  k_th rho_p at a/2 | waves  (wall-goers, stayers) | wall heat  stays  over plug | helium: wall  stays  over | strike MeV  >1 MeV")
        for c in C_SCAN_MEV:
            r = ceiling(c, **kw)
            r["label"] = label
            rows.append(r)
            m = r["mode_number_at_2nd_harmonic"]
            strike = r["wall_strike_energy_mean_MeV"]
            print(f"   {c:5.1f}  {m:7.0f}  {m / (0.5 * A_M) * RHO_P_M:8.1f}         | {100 * r['share_to_waves']:5.1f}% ({100 * r['share_to_waves_from_alphas_that_reach_the_wall']:5.1f}%, {100 * r['share_to_waves_from_alphas_that_stay']:5.1f}%)"
                  f"      | {100 * r['share_striking_the_wall']:5.1f}%  {100 * r['share_left_in_helium_that_stays']:5.1f}%  {100 * r['share_leaving_over_the_plug']:5.1f}%"
                  f"    | {100 * r['helium_to_the_wall']:5.1f}%  {100 * r['helium_that_stays']:5.1f}%  {100 * r['helium_over_the_plug']:5.1f}%"
                  f" | {strike if strike is not None else float('nan'):6.2f}    {100 * r['wall_strikes_above_1MeV_of_all_helium']:5.1f}%")
    out = {"metadata": {"script": "scripts/estimate_stage3a_radial_ceiling.py", "column_radius_m": A_M, "mirror_ratio": MIRROR_RATIO,
                        "status": "PRELIMINARY: ideal one-way cooling along the path (a ceiling); births at the midplane; no collisions; no gyroradius"},
           "rows": rows}
    args.out.write_text(json.dumps(out, indent=1), encoding="utf-8", newline="\n")
    print(f"\nSaved {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
