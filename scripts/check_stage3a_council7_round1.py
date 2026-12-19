"""Checks run on the Council 7 Round 1 objections to the three-wave model of S6a (Fable).

Four questions, each answered from the pieces the model is built on (``opentrap.alpha_channel``):

``modes``   Does a many-mode ``n = 13`` wave starve ``n = 3``?  (Neon: the single-mode model leaves cells in
            which only ``n = 3`` moves an alpha.)  The share of ``n = 3`` at fixed ``n = 5`` and ``n = 13``
            amplitudes, with the ``n = 13`` power spread over its three unstable axial modes and over a +-3%
            band of perpendicular wavenumbers, for three values of the electron damping of ``n = 3``.
``drag``    How much of the alpha power goes to electrons by collisional drag in the steady state?  (Neon: the
            waves push alphas above their birth energy, where they slow down on electrons.)  A source-fed
            steady state of the diffusion model for each birth path, with drag on electrons and ions, open
            to 30 MeV:  ``0 = d/dK [ D d(nu_b n)/dK + a n ] + source``,  ``a = (2 K / tau_se)(1 + (K_c/K_tot)^1.5)``,
            absorbing at the loss cone.  Also a test of the split rule in a source-fed steady state.
``column``  The channelled fraction for births spread along the column instead of at the midplane.
``tail``    Share of a fast boron ion's collisional power that goes to electrons.
``remedies`` (not run by default) First checks of two Round 2 proposals against the drag: an ideal scraper at a
            total energy, and hotter electrons.
``spectrum`` (not run by default) The drag with ``n = 3`` absent and further waves present, or narrower waves,
            or a perfect reflecting wall above the birth energy, or a shelf in the field outside the waves.
``flattening`` (not run by default) How fast the waves flatten a trace oxygen-16 population.

Usage:  python scripts/check_stage3a_council7_round1.py [modes] [drag] [column] [tail]     (all four by default)
"""
from __future__ import annotations

import dataclasses
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

from opentrap import alpha_channel as ac  # noqa: E402
from opentrap.dist import pb11_birth_spectrum  # noqa: E402
from opentrap.runctl import lower_priority  # noqa: E402

MEV = 1.602176634e-13
P_ALPHA = 1.72e7
R = ac.MIRROR_RATIO_R5
OUT = REPO / "findings" / "stage3a_council7_checks.json"
TAU_SE, K_C = 11.4, 7.3 * MEV          # electron slowing-down time of the alpha momentum [s]; critical energy
T_E_KEV, N_P, N_B = 150.0, 8.5e19, 1.5e19


def modes(grid: np.ndarray, g: np.ndarray) -> dict:
    c3, c5, c13 = ac.branch_case("n3"), ac.branch_case("n5"), ac.branch_case("n13")
    mass = ac.alpha_frequencies(c5, 5)["mass"]

    def n13(w: float, sig: float, kfac: float = 1.0):
        return ac.alpha_case("n13x", w, c13.k_perp * kfac, c13.L, sig, 13)

    waves = [(c3, 3), (c5, 5), (c13, 13), (n13(6.55907, 0.308), 13), (n13(6.55474, 0.241), 13),
             (n13(6.55021, 0.168, 0.97), 13), (n13(6.55021, 0.168, 1.03), 13)]
    Kb = np.linspace(0.15, 5.3, 24)
    paths = ac.birth_paths(waves, Kb * MEV, np.interp(Kb, grid, g), R, n_xi=24, n_path=120, relativistic=True)
    nu_b = np.sqrt(2.0 * np.maximum(paths["path"], 1e-30) / mass) / (math.pi * c5.L)
    paths["var"] = np.concatenate([paths["var"], (2.0 * (paths["path"] + paths["K_par"][:, None]) ** 2 / (nu_b * 0.5))[None]], axis=0)
    E5, E13 = 1.2e5, 2.08e6
    spreads = {"single mode": [1, 0, 0, 0, 0], "three axial modes 0.5/0.25/0.25": [0.5, 0.25, 0.25, 0, 0],
               "three axial modes 0.8/0.1/0.1": [0.8, 0.1, 0.1, 0, 0],
               "k_perp band 0.5/0.25/0.25 (+-3%)": [0.5, 0, 0, 0.25, 0.25],
               "axial modes and k_perp band": [0.4, 0.15, 0.15, 0.15, 0.15]}
    E3s = np.logspace(3.5, 6.3, 29)
    out: dict = {"E5_V_per_m": E5, "E13_V_per_m": E13, "rows": []}
    for ce3, tag in ((3.416e-6, "damping as first modelled"), (7.24e-6, "with the magnetic energy"),
                     (1.12e-5, "magnetic energy weighted with the electron rate")):
        print(f"\n-- electron damping of n3 {tag}: {ce3:.3g} W/m2 per (V/m)^2")
        for name, f in spreads.items():
            def amp(e3: float) -> np.ndarray:
                return np.array([e3, E5] + [E13 * math.sqrt(x) for x in f] + [1.0])
            ratio = np.array([ac.split_shares(paths, amp(e3))[0] for e3 in E3s]) * P_ALPHA / (ce3 * E3s ** 2)
            i = int(np.nonzero(ratio >= 1.0)[0][-1])
            e3 = math.exp(np.interp(0.0, [-math.log(ratio[i]), -math.log(ratio[i + 1])], [math.log(E3s[i]), math.log(E3s[i + 1])]))
            S = ac.split_shares(paths, amp(e3))
            row = {"damping": tag, "c_e3": ce3, "spread_of_n13": name, "supply_over_sink_of_n3_at_3e3_V_per_m": float(ratio[0]),
                   "E3_V_per_m": e3, "n3_share_of_channelled": float(S[0] / S[:-1].sum())}
            out["rows"].append(row)
            print(f"  {name:<34s} n3 supply over sink at 3e3 V/m {ratio[0]:6.1f};  E3 = {e3:.3g} V/m, share of channelled {row['n3_share_of_channelled']:.3f}")
    return out


def drag_state(E: tuple, grid: np.ndarray, g: np.ndarray, K_cut: float | None = None, tau_se: float = TAU_SE,
               K_c: float = K_C, extra: tuple = (), sigma_scale: float = 1.0, reflect: bool = False,
               shelf: float | None = None, shelf_rule: str = "transit") -> dict:
    """Source-fed steady state of the diffusion model with drag at the wave amplitudes ``E`` (n3, n5, n13) [V/m].

    ``K_cut`` [J]: alphas reaching this total energy are removed (an ideal energy-selective scraper) and what
    they carry is booked as lost; without it the grid is closed at 30 MeV.  ``extra``: further waves as
    ``(case, harmonic, amplitude)``.  ``sigma_scale`` multiplies the axial width of every wave.  ``reflect``: the
    boundary at ``K_cut`` returns the alphas (a perfect wall) and removes nothing.  ``shelf``: the field stops
    rising at ``1 + shelf`` times its midplane value outside the waves.  ``shelf_rule = "transit"`` (the
    calculation): the kick of each pass is the transit integral in that field.  ``"zero_above_resonance"``
    (kept only to reproduce the withdrawn first check): wave ``n`` is taken to do nothing to an alpha whose
    resonance ``(1 + delta_n)(1 + K / m c^2)`` lies above the shelf.  That rule holds only for an alpha slow
    enough along the field to resolve the resonance during one pass (parallel energy below about 30 keV); for
    the rest the pass is too short for an offset of 0.1% in frequency to matter.
    """
    absorb = K_cut is not None and not reflect
    cases, harm = [ac.branch_case(b) for b in ("n3", "n5", "n13")], [3, 5, 13]
    cases, harm, E = cases + [x[0] for x in extra], harm + [x[1] for x in extra], tuple(E) + tuple(x[2] for x in extra)
    if sigma_scale != 1.0:
        cases = [dataclasses.replace(c, sigma_z=c.sigma_z * sigma_scale) for c in cases]
    mass, L = ac.alpha_frequencies(cases[1], 5)["mass"], cases[1].L
    h = 0.04 * MEV
    Kb = np.linspace(0.3, 5.3, 14)
    wK = np.interp(Kb, grid, g)
    wK /= wK.sum()
    n_xi = 16
    xi = (np.arange(n_xi) + 0.5) / n_xi
    tot = {k: 0.0 for k in ("w3", "w5", "w13", "w_extra", "ion_below", "ion_above", "e_below", "e_above", "out", "top", "top_n", "birth",
                            "budget", "n_inv", "resid")}
    for kb, wk in zip(Kb * MEV, wK):
        for x in xi:
            K_par, K_perp0 = kb * x * x, kb * (1.0 - x * x)
            K_lc, w = K_par / (R - 1.0), wk / n_xi
            tot["birth"] += w * kb
            if K_perp0 <= K_lc:
                continue
            K_top = 30.0 * MEV if K_cut is None else K_cut - K_par
            N = int(round((K_top - K_lc) / h))
            edges = K_lc + h * np.arange(N + 1)
            cen = 0.5 * (edges[:-1] + edges[1:])
            in_field = shelf if shelf_rule == "transit" else None
            Dp = np.array([0.5 * e * e * ac.unit_kick_variance(c, n, edges, K_par, relativistic=True,
                                                               n_quad=801 if in_field is None else 2401, shelf=in_field)
                           for e, c, n in zip(E, cases, harm)])
            if shelf is not None and shelf_rule == "zero_above_resonance":
                for j, (c, n) in enumerate(zip(cases, harm)):
                    K_wall = ((1.0 + shelf) / (1.0 + ac.alpha_frequencies(c, n)["delta"]) - 1.0) * mass * ac.C_LIGHT ** 2
                    Dp[j, edges + K_par > K_wall] = 0.0
            D = Dp.sum(axis=0)
            nu = np.sqrt(2.0 * cen / mass) / (math.pi * L)
            rate_e, rate_i = 2.0 / tau_se * np.ones(N), 2.0 / tau_se * (K_c / (cen + K_par)) ** 1.5
            a = (rate_e + rate_i) * cen                       # downward drift of K_perp [J/s]
            # n_i: alphas in cell i per unit source rate.  Downward flux through edge i:
            #   F_i = D_i (nu_i n_i - nu_{i-1} n_{i-1}) / h^2 + a_i n_i / h ;  F_0 = 2 D_0 nu_0 n_0 / h^2 + a_0 n_0 / h ;
            #   F_N = 0, or with the scraper F_N = -2 D_N nu_{N-1} n_{N-1} / h^2
            lo, di, up = np.zeros(N), np.zeros(N), np.zeros(N)
            up[:-1] += D[1:N] * nu[1:] / h ** 2 + a[1:] / h
            di[:-1] -= D[1:N] * nu[:-1] / h ** 2
            di[1:] -= D[1:N] * nu[1:] / h ** 2 + a[1:] / h
            lo[1:] += D[1:N] * nu[:-1] / h ** 2
            di[0] -= 2.0 * D[0] * nu[0] / h ** 2 + a[0] / h
            if absorb:
                di[-1] -= 2.0 * D[N] * nu[-1] / h ** 2
            c0 = int(np.clip(np.searchsorted(edges, K_perp0) - 1, 0, N - 1))
            rhs = np.zeros(N)
            rhs[c0] = -1.0
            n = spsolve(diags([lo[1:], di, up[:-1]], [-1, 0, 1], format="csc"), rhs)
            u = nu * n
            work = (Dp[:, :-1] * np.concatenate(([u[0]], np.diff(u)))[None, :]).sum(axis=1) / h      # J per alpha, per wave
            F_top = 0.0
            if absorb:
                work -= Dp[:, N] * u[-1] / h                  # the last half cell on the way out of the top
                F_top = 2.0 * D[N] * u[-1] / h ** 2
            pe, pi = rate_e * cen * n, rate_i * cen * n
            above = cen > cen[c0]
            F0 = 2.0 * D[0] * nu[0] * n[0] / h ** 2 + a[0] * n[0] / h
            carried = F_top * (edges[N] - K_lc)               # energy above the loss-cone edge that leaves through the top
            for k, v in (("w3", work[0]), ("w5", work[1]), ("w13", work[2]), ("w_extra", work[3:].sum()),
                         ("ion_below", pi[~above].sum()),
                         ("ion_above", pi[above].sum()), ("e_below", pe[~above].sum()), ("e_above", pe[above].sum()),
                         ("out", F0), ("top", carried), ("top_n", F_top), ("budget", K_perp0 - K_lc), ("n_inv", n.sum()),
                         ("resid", abs((cen[c0] - K_lc) - work.sum() - pe.sum() - pi.sum() - carried))):
                tot[k] += w * v
    b, ws = tot["birth"], tot["w3"] + tot["w5"] + tot["w13"] + tot["w_extra"]
    return {"E_V_per_m": list(E), "to_waves_of_birth_power": ws / b,
            "shares_of_what_the_waves_get": [tot["w3"] / ws, tot["w5"] / ws, tot["w13"] / ws],
            "share_of_the_further_waves": tot["w_extra"] / ws,
            "electrons_by_drag_over_waves": (tot["e_below"] + tot["e_above"]) / ws,
            "of_which_above_the_birth_energy": tot["e_above"] / ws,
            "ions_by_drag_over_waves": (tot["ion_below"] + tot["ion_above"]) / ws,
            "carried_out_through_the_top_of_birth_power": tot["top"] / b, "alphas_leaving_through_the_top": tot["top_n"],
            "mean_time_in_the_trap_ms": tot["n_inv"] / max(tot["out"] + tot["top_n"], 1e-30) * 1e3,
            "energy_residual_of_birth_power": tot["resid"] / b}


STATES = (("as first modelled (n3 8.2e5, n5 9.6e4, n13 2.06e6 V/m)", (8.24e5, 9.62e4, 2.06e6)),
          ("end state with the beat (n3 1.06e6, n5 1.61e5)", (1.06e6, 1.61e5, 0.0)),
          ("all three, n3 with an ion sink 10 x its electron damping", (1.73e5, 1.96e5, 3.87e5)),
          ("n3 absent (n5 1.5e5, n13 2.1e6)", (0.0, 1.5e5, 2.10e6)))


def _show(label: str, row: dict, t0: float) -> None:
    s3, s5, s13 = row["shares_of_what_the_waves_get"]
    print(f"\n{label}   [{time.time() - t0:.0f} s]")
    print(f"  to the waves {row['to_waves_of_birth_power']:.3f} of the birth power (shares n3 {s3:.3f}, n5 {s5:.3f}, n13 {s13:.3f});  "
          f"mean time in the trap {row['mean_time_in_the_trap_ms']:.1f} ms;  out of the top {row['carried_out_through_the_top_of_birth_power']:.4f} "
          f"of the birth power;  residual {row['energy_residual_of_birth_power']:.1e}")
    print(f"  by drag, in units of what the waves get: electrons {row['electrons_by_drag_over_waves']:.4f} "
          f"({row['of_which_above_the_birth_energy']:.4f} above the birth energy), ions {row['ions_by_drag_over_waves']:.4f}")


def drag(grid: np.ndarray, g: np.ndarray) -> dict:
    out: dict = {"tau_se_s": TAU_SE, "K_c_MeV": K_C / MEV, "states": {}}
    for label, E in STATES:
        t0 = time.time()
        out["states"][label] = drag_state(E, grid, g)
        _show(label, out["states"][label], t0)
    return out


def remedies(grid: np.ndarray, g: np.ndarray) -> dict:
    """Council 7 Round 2 first checks on the drag blocker, for the two states that pass on wave power alone:
    an ideal scraper that removes alphas at a total energy (Astra, B2b), and a hotter electron population
    (slowing-down time as ``T_e^1.5``, critical energy as ``T_e``)."""
    out: dict = {}
    for label, E in STATES[2:]:
        out[label] = {}
        for name, kw in (("scraper at 5.5 MeV", {"K_cut": 5.5 * MEV}), ("scraper at 6 MeV", {"K_cut": 6.0 * MEV}),
                         ("scraper at 7.3 MeV", {"K_cut": 7.3 * MEV}),
                         ("electrons at 250 keV", {"tau_se": TAU_SE * (250.0 / 150.0) ** 1.5, "K_c": K_C * 250.0 / 150.0})):
            t0 = time.time()
            out[label][name] = drag_state(E, grid, g, **kw)
            _show(f"{label}: {name}", out[label][name], t0)
    return out


def spectrum(grid: np.ndarray, g: np.ndarray) -> dict:
    """Council 7 Round 2 first checks on the drag blocker with ``n = 3`` absent: a second strong wave whose Bessel
    zeros lie elsewhere (the second unstable ``n = 13`` branch at ``k_perp rho_p = 14.07`` of the root inventory,
    taken with the axial width of the first; the ``n = 11`` branch at 5.28), and narrower waves."""
    hi = ac.alpha_case("A-n13-high-k", 6.54564, 14.074 * ac.K_PERP_PER_KRHO_P, 10.0, 0.168, 13)
    n11 = ac.alpha_case("A-n11", 5.53433, 5.2825 * ac.K_PERP_PER_KRHO_P, 10.0, 0.19, 11)
    out: dict = {}
    for name, E, kw in (("n5 1.5e5, n13 2.1e6 (as in drag)", (0.0, 1.5e5, 2.1e6), {}),
                        ("the same with every wave 0.71 times as wide", (0.0, 1.5e5, 2.1e6), {"sigma_scale": 0.71}),
                        ("n5 1.5e5, n13 1.5e6, second n13 1.5e6", (0.0, 1.5e5, 1.5e6), {"extra": ((hi, 13, 1.5e6),)}),
                        ("n5 1.5e5, n13 2.1e6, second n13 5e5", (0.0, 1.5e5, 2.1e6), {"extra": ((hi, 13, 5.0e5),)}),
                        ("n5 1.5e5, n13 2.1e6, n11 5e5", (0.0, 1.5e5, 2.1e6), {"extra": ((n11, 11, 5.0e5),)}),
                        ("n5 1.5e5, n13 1.5e6, second n13 1.5e6, n11 5e5", (0.0, 1.5e5, 1.5e6),
                         {"extra": ((hi, 13, 1.5e6), (n11, 11, 5.0e5))}),
                        ("n5 5e5, n13 2.1e6", (0.0, 5.0e5, 2.1e6), {}),
                        ("n5 1.5e5, n13 2.1e6, perfect wall at 5.5 MeV", (0.0, 1.5e5, 2.1e6), {"K_cut": 5.5 * MEV, "reflect": True}),
                        ("n5 1.5e5, n13 2.1e6, perfect wall at 6 MeV", (0.0, 1.5e5, 2.1e6), {"K_cut": 6.0 * MEV, "reflect": True}),
                        ("n5 1.5e5, n13 2.1e6, perfect wall at 7.3 MeV", (0.0, 1.5e5, 2.1e6), {"K_cut": 7.3 * MEV, "reflect": True}),
                        ("n3 1.73e5 with an ion sink, n5 1.96e5, n13 3.87e5, perfect wall at 6 MeV", (1.73e5, 1.96e5, 3.87e5),
                         {"K_cut": 6.0 * MEV, "reflect": True}),
                        ("n5 1.5e5, n13 2.1e6, field shelf at 0.10%, transit integral in that field", (0.0, 1.5e5, 2.1e6),
                         {"shelf": 0.0010}),
                        ("n5 1.5e5, n13 2.1e6, field shelf at 0.25%, transit integral in that field", (0.0, 1.5e5, 2.1e6),
                         {"shelf": 0.0025}),
                        ("n5 1.5e5, n13 2.1e6, field shelf at 0.55%, transit integral in that field", (0.0, 1.5e5, 2.1e6),
                         {"shelf": 0.0055}),
                        ("n5 1.5e5, n13 2.1e6, field shelf at 0.23%, rule: no kick above the resonance (withdrawn)", (0.0, 1.5e5, 2.1e6),
                         {"shelf": 0.0023, "shelf_rule": "zero_above_resonance"}),
                        ("n5 1.5e5, n13 2.1e6, field shelf at 0.25%, rule: no kick above the resonance (withdrawn)", (0.0, 1.5e5, 2.1e6),
                         {"shelf": 0.0025, "shelf_rule": "zero_above_resonance"}),
                        ("n5 1.5e5, n13 2.1e6, field shelf at 0.27%, rule: no kick above the resonance (withdrawn)", (0.0, 1.5e5, 2.1e6),
                         {"shelf": 0.0027, "shelf_rule": "zero_above_resonance"}),
                        ("n5 1.5e5, n13 2.1e6, field shelf at 0.30%, rule: no kick above the resonance (withdrawn)", (0.0, 1.5e5, 2.1e6),
                         {"shelf": 0.0030, "shelf_rule": "zero_above_resonance"})):
        t0 = time.time()
        out[name] = drag_state(E, grid, g, **kw)
        _show(name, out[name], t0)
    return out


def flattening() -> dict:
    """How fast the waves flatten the distribution of a trace ion with the alphas' charge-to-mass ratio, against
    how fast collisions restore it.  Rate = kick variance per pass x passes per second / K_perp^2, with the
    kick variance of an alpha of the same speed (the resonance offsets of the species itself differ by up to
    0.1% of the field).  Oxygen-16: an ion of perpendicular energy K has the speed of an alpha of K/4."""
    cases, harm = [ac.branch_case(b) for b in ("n3", "n5", "n13")], [3, 5, 13]
    E = (1.0e4, 1.5e5, 2.1e6)
    mass, L = ac.alpha_frequencies(cases[1], 5)["mass"], cases[1].L
    out = {"species": "O16", "E_V_per_m": list(E), "rows": [],
           "collisions_per_s_estimate": 30.0,
           "note": "collisions: slowing of a 300 keV oxygen-16 ion on boron (27 1/s) and protons (2.5 1/s), Spitzer estimate"}
    print()
    print("flattening of trace oxygen-16 by the waves at " + ", ".join(f"{e:.2g}" for e in E) + " V/m (n3, n5, n13) [1/s]; collisions about 30 1/s")
    for K_keV in (50.0, 100.0, 200.0, 300.0, 600.0, 1200.0, 2400.0):
        Ka = K_keV / 4.0 * 1e-3 * MEV
        K_par = 0.25 * Ka
        nu = math.sqrt(2.0 * (Ka + K_par) / mass) / (math.pi * L)
        rates = [0.5 * e * e * ac.unit_kick_variance(c, n, np.array([0.999 * Ka, Ka, 1.001 * Ka]), K_par, relativistic=True, n_quad=801)[1]
                 * nu / Ka ** 2 for e, c, n in zip(E, cases, harm)]
        out["rows"].append({"K_perp_keV": K_keV, "rate_per_s": dict(zip(("n3", "n5", "n13"), map(float, rates)))})
        print(f"  K_perp {K_keV:6.0f} keV: " + "  ".join(f"{r:9.2e}" for r in rates))
    return out


def column() -> dict:
    """Births at field ``b B0`` (isotropic there): confined if ``1 - mu^2 > b/R``; given to the waves on the way to
    the loss cone ``K (R (1 - mu^2)/b - 1)/(R - 1)``.  Averaged over ``mu``: ``(2/3) sqrt(1 - b/R) (R - b) / (b (R - 1))``."""
    s = (np.arange(4000) + 0.5) / 4000.0
    b = 1.0 + s * s                                        # uniform births over |z| < L, B = B0 (1 + z^2/L^2)
    F = (2.0 / 3.0) * np.sqrt(1.0 - b / R) * (R - b) / (b * (R - 1.0))
    out = {"midplane": float((2.0 / 3.0) * math.sqrt(1.0 - 1.0 / R)), "uniform_over_abs_z_below_L": float(F.mean())}
    print(f"\nchannelled fraction: births at the midplane {out['midplane']:.3f}; uniform over |z| < L {out['uniform_over_abs_z_below_L']:.3f}")
    # a flatter field minimum (Round 2): B = B0 (1 + (z/L)^p); and births weighted towards the midplane as (1 - s^2)^2
    out["flatter_minimum_uniform_births"] = {}
    for power in (2, 4, 6, 8):
        bp = 1.0 + s ** power
        Fp = (2.0 / 3.0) * np.sqrt(1.0 - bp / R) * (R - bp) / (bp * (R - 1.0))
        out["flatter_minimum_uniform_births"][f"power_{power}"] = float(Fp.mean())
    w = (1.0 - s * s) ** 2
    out["parabola_births_weighted_to_the_midplane"] = float((F * w).sum() / w.sum())
    print("  field as 1 + (z/L)^p, uniform births: " + ", ".join(f"p = {k[6:]}: {v:.3f}" for k, v in out["flatter_minimum_uniform_births"].items())
          + f";  parabola with births as (1 - z^2/L^2)^2: {out['parabola_births_weighted_to_the_midplane']:.3f}")
    return out


def _second_order_transit(sigma_z: float, m: int, delta2: float, v_perp: float, v_par: float, L: float, Om0: float,
                          shelf: float | None = None, n_quad: int = 40001) -> float:
    """Transit integral [s] of a second-order resonance ``2 omega = m Omega(z)`` of a fuel ion on one pass.

    Envelope ``psi^2 = exp(-z^2 / (2 sigma_z^2))``, phase rate ``m Omega_0 (b(z) - 1 - delta2 - K / m c^2)``, the
    orbit and the shelf as in ``alpha_channel.transit_integral``.  Every second-order term of the kick carries
    this phase and this envelope, so the ratio of two such integrals is the ratio of the kicks.
    """
    sig = sigma_z / math.sqrt(2.0)
    z_cut = 7.0 * sigma_z
    z_in = z_cut if shelf is None else min(z_cut, L * math.sqrt(shelf))
    w_b = v_perp / L
    z_t = v_par / w_b
    th_c = math.asin(min(1.0, z_in / z_t))
    th = th_c * np.linspace(-1.0, 1.0, n_quad)
    d = delta2 + 0.5 * (v_perp ** 2 + v_par ** 2) / ac.C_LIGHT ** 2

    def ph(x):
        return m * Om0 / w_b * ((z_t / L) ** 2 * (0.5 * x - 0.25 * np.sin(2.0 * x)) - d * x)

    val = float(np.trapezoid(np.exp(-(z_t * np.sin(th) / (2.0 * sig)) ** 2) * np.cos(ph(th)), th)) / w_b
    if shelf is not None and z_in < z_cut and v_par ** 2 > shelf * v_perp ** 2:
        v_s = math.sqrt(v_par ** 2 - shelf * v_perp ** 2)
        zz = np.linspace(z_in, z_cut, n_quad)
        val += 2.0 * float(np.trapezoid(np.exp(-(zz / (2.0 * sig)) ** 2)
                                        * np.cos(ph(th_c) + m * Om0 * (shelf - d) * (zz - z_in) / v_s), zz)) / v_s
    return val


def shelf() -> dict:
    """Council 7 Round 2, the shelf in the field (Neon B3-K1; chair F15): what it does to one pass.

    The first check of the shelf took a wave to do nothing to a particle whose resonance lies above the shelf.
    That holds only if the particle resolves the resonance during the pass.  A pass through a wave of width
    ``sigma_z`` at parallel speed ``v`` resolves relative frequency offsets down to about ``v / (sigma_z omega)``:
    0.5% to 1.3% for an alpha at ``5e6 m/s`` in the three waves, against offsets of 0.1% to 0.3%.  Here the
    transit integral is evaluated in the field with the shelf.
    """
    out: dict = {"alphas_kick_variance_shelf_over_parabola": {}, "protons_second_order": {}, "protons_against_length": {}}
    K_tot = np.array([2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 10.0])
    print("\nalphas: kick variance of one pass, shelf at 0.25% over parabola, against total energy "
          + " ".join(f"{k:5.0f}" for k in K_tot) + " MeV")
    for name, n in (("n3", 3), ("n5", 5), ("n13", 13)):
        c = ac.branch_case(name)
        fr = ac.alpha_frequencies(c, n)
        rows = {}
        for K_par in (0.003, 0.01, 0.03, 0.1, 0.3, 1.0):
            K_perp = (K_tot - K_par) * MEV
            v0 = ac.unit_kick_variance(c, n, K_perp, K_par * MEV, relativistic=True, n_quad=6001)
            v1 = ac.unit_kick_variance(c, n, K_perp, K_par * MEV, relativistic=True, n_quad=6001, shelf=0.0025)
            rows[f"K_par_{K_par}_MeV"] = [float(x) for x in v1 / np.maximum(v0, 1e-300)]
            print(f"  {name:>3s}  K_par {K_par:5.3f} MeV: " + " ".join(f"{x:5.2f}" for x in rows[f"K_par_{K_par}_MeV"]))
        out["alphas_kick_variance_shelf_over_parabola"][name] = {
            "K_total_MeV": K_tot.tolist(), "rows": rows,
            "resolution_of_one_pass_at_5e6_m_per_s": 5.0e6 / (c.sigma_z * fr["omega"]), "offset_delta": fr["delta"]}
    proton = ac.make_species("p", 1.0e18, T_eV=3.0e5, mass_mode="real")
    Om_p = proton.omega_c(ac.B0_REF)
    print("\nprotons, second-order resonance: transit integral, shelf over parabola; and parabola over exact resonance in a uniform field")
    for name, n in (("n13", 13), ("n5", 5), ("n3", 3)):
        b = ac.BRANCHES_R5_L10[name]
        delta2 = 2.0 * b["omega_over_Omp"] / n - 1.0
        rows = []
        for K in (0.3, 0.6, 1.0, 1.5):
            for pitch in (1.0, 1.5, 1.9):
                v = math.sqrt(2.0 * K * MEV / proton.mass)
                v_perp = v / math.sqrt(1.0 + pitch ** 2)
                v_par = pitch * v_perp
                a = _second_order_transit(b["sigma_z"], n, delta2, v_perp, v_par, 10.0, Om_p)
                free = b["sigma_z"] * math.sqrt(2.0 * math.pi) / v_par
                rows.append({"K_MeV": K, "pitch": pitch,
                             "shelf_0.55_per_cent_over_parabola": _second_order_transit(b["sigma_z"], n, delta2, v_perp, v_par, 10.0, Om_p, shelf=0.0055) / a,
                             "shelf_0.25_per_cent_over_parabola": _second_order_transit(b["sigma_z"], n, delta2, v_perp, v_par, 10.0, Om_p, shelf=0.0025) / a,
                             "over_exact_resonance_in_a_uniform_field": a / free})
        out["protons_second_order"][name] = {"offset_delta2": delta2, "rows": rows}
        r55 = [r["shelf_0.55_per_cent_over_parabola"] for r in rows]
        r25 = [r["shelf_0.25_per_cent_over_parabola"] for r in rows]
        res = [r["over_exact_resonance_in_a_uniform_field"] for r in rows]
        print(f"  {name:>3s}: shelf 0.55% {min(r55):.3f}..{max(r55):.3f};  shelf 0.25% {min(r25):.3f}..{max(r25):.3f};  "
              f"over exact resonance {min(res):.3g}..{max(res):.3g}")
    # The lever this points to: how well a pass resolves the 0.8% offset, against the length of the machine
    # (width of the wave taken to grow as sqrt(L), as for a mode in a parabolic well; offset unchanged).
    print("\nprotons: (transit integral over its value at exact resonance)^2, against length, for 0.6 MeV at pitch 1.5 and 1.9")
    for name, n in (("n13", 13), ("n5", 5), ("n3", 3)):
        b = ac.BRANCHES_R5_L10[name]
        delta2 = 2.0 * b["omega_over_Omp"] / n - 1.0
        row = {}
        for Lm in (10.0, 20.0, 30.0, 50.0):
            sig = b["sigma_z"] * math.sqrt(Lm / 10.0)
            vals = []
            for pitch in (1.5, 1.9):
                v = math.sqrt(2.0 * 0.6 * MEV / proton.mass)
                v_perp = v / math.sqrt(1.0 + pitch ** 2)
                v_par = pitch * v_perp
                a = _second_order_transit(sig, n, delta2, v_perp, v_par, Lm, Om_p)
                vals.append((a / (sig * math.sqrt(2.0 * math.pi) / v_par)) ** 2)
            row[f"L_{Lm:g}_m"] = vals
        out["protons_against_length"][name] = row
        print(f"  {name:>3s}: " + ";  ".join(f"{k[2:-2]} m: {v[0]:.2e}, {v[1]:.2e}" for k, v in row.items()))
    return out


def tail() -> dict:
    n_e = N_P + 5.0 * N_B
    K_c = 14.8 * T_E_KEV * 11.0 * ((N_P * 1.0 / 1.0 + N_B * 25.0 / 11.0) / n_e) ** (2.0 / 3.0) / 1000.0      # MeV, boron test ion
    out = {"critical_energy_boron_MeV": K_c, "electron_share_of_drag_power": {}}
    for K in (1.8, 5.0, 6.0, 7.0):
        x = (K / K_c) ** 1.5
        out["electron_share_of_drag_power"][f"{K} MeV"] = x / (1.0 + x)
    print(f"\nfast boron: critical energy {K_c:.1f} MeV; electron share of the drag power "
          + ", ".join(f"{k}: {v:.3f}" for k, v in out["electron_share_of_drag_power"].items()))
    return out


def main() -> int:
    lower_priority("idle")
    which = sys.argv[1:] or ["modes", "drag", "column", "tail"]
    grid = np.linspace(0.02, 6.0, 4001)
    g = pb11_birth_spectrum(grid, "flat_secondary")
    out = json.loads(OUT.read_text(encoding="utf-8")) if OUT.exists() else {
        "metadata": {"description": "Checks on the Council 7 Round 1 objections to the three-wave model of S6a",
                     "limits": ["diffusion model with first-order kicks; one birth spectrum (flat_secondary)",
                                "drag: alphas born at the midplane; drag acts on the perpendicular energy at fixed parallel energy"]}}
    for name in which:
        out[name] = {"modes": lambda: modes(grid, g), "drag": lambda: drag(grid, g), "column": column, "tail": tail,
                     "remedies": lambda: remedies(grid, g), "spectrum": lambda: spectrum(grid, g), "flattening": flattening, "shelf": shelf}[name]()
    OUT.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(f"\nSaved {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
