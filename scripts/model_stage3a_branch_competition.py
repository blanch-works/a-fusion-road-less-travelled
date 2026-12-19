"""Which wave receives the alpha power when the three unstable branches share the same alphas?  (S6a, Fable)

Mirror ratio 5, L = 10 m: the branches n = 3, 5, 13 (alpha harmonics) are all unstable on their own.  A model of
their steady state, built from pieces that are each measured or computed elsewhere:

1. Split of the alpha power.  A confined alpha is driven down in perpendicular energy at fixed midplane
   parallel energy until the loss cone takes it.  Along that path each energy step goes to the waves in
   proportion to their kick variances ``E_j^2 var_j`` (``opentrap.alpha_channel``: analytic first-order kick,
   checked against the particle kernel in Part A; split rule checked in Parts E and F, and on all alphas in
   ``check_stage3a_split_all_births.py``).  Collisional slowing down is a further channel with the variance
   ``2 K^2 / (nu_b tau_s)`` per pass, so a wave too weak to move an alpha before it slows down receives
   nothing.  Births: isotropic at the midplane, p-B11 spectrum.
2. Sinks of each wave, per unit cross-section of the column [W/m^2]:
   * electrons, linear: ``c_e E^2``, ``c_e = 2 rate_e Omega_p (1 + W_B/W_E) (eps0 / 4) sigma_z sqrt(2 pi)``.
     ``rate_e`` is the resonant electron rate of the axial eigenmode (``findings/stage3a_axial_modes.json``).
     The eigenmode solver gives it per unit of electric plus magnetic wave energy
     (``opentrap.axial_eigen``: ``rates = P_s / (2 (W_E + W_B))``) and ``E`` here is the electric amplitude,
     so the magnetic energy has to be put back: ``W_B / W_E`` is 1.1 (n = 3), 1.3 (n = 5), 0.4 (n = 13),
     averaged over the mode's parallel spectrum (Gaussian of the stored ``k_rms``).  Weighted with the
     electron rate as well, which lives at high ``k_par``, the factor for n = 3 is 3.3 in place of 2.1: a
     scenario.  For n = 5 the gate value of ``findings/stage3a_testparticle_reading.json`` is kept; it holds
     the magnetic energy already and agrees with the corrected eigenmode value within 3%.  (Council 7, Neon:
     the first version of this model left the factor out);
   * boron, n = 5 wave: ``c_ion E^4`` of the gate arithmetic (second order, ``2 omega = 11 Omega_B``);
   * boron, n = 3 wave alone: heating off resonance that sets in above 1 MV/m, from the one-pass runs (the
     nearest resonance, ``3 omega = 10 Omega_B``, is 0.78% away on the side the mirror field never reaches);
   * boron, n = 13 wave alone: third order (``3 omega = 43 Omega_B``, missed by 0.13% by the fastest axial
     mode): the one-pass bulk heating at the measured amplitudes, interpolated in log-log
     (``findings/stage3a_fuel_net_share.json``, ``findings/stage3a_fuel_sink_reading.json``), times its net
     share for confined ions and the share that persists over many passes;
   * boron at the beat of n = 13 and n = 3 (``omega_13 - omega_3 = 10 Omega_alpha = 11.002 Omega_B``, a
     second-order resonance inside the wave layer): ``c_x E_3^2 E_13^2``, measured
     (``findings/stage3a_cross_beat.json``).  The n = 13 wave gives up ``c_x E_3^2 E_13^2 / (1 - r)`` with
     ``r = omega_3 / omega_13 = 0.231``; boron receives ``1 - r`` of that and the n = 3 wave ``r``
     (Manley-Rowe; measured 0.22 to 0.23).  This is induced scattering of the upper wave into the lower one
     on boron.  It exceeds every single-wave sink of n = 13 far below 1 MV/m.
   Protons are left out of the balance: next to an empty loss cone every one of the three waves takes energy
   from them (net share below zero in ``stage3a_fuel_net_share.json``), which adds drive and no sink.
3. Steady state: each wave's sinks equal its share of the alpha power plus what it receives at the beat.
   With the beat in the balance a state with all three waves need not exist, so three things are worked out
   for every scenario: the state with all three, where there is one; the two states with n13 or n3 missing
   and whether the missing wave would grow there from a small amplitude; and the state reached from noise
   when ``m_j dx_j/dt = supply_j - demand_j`` (``x = E^2``) is followed in time for several sets of mode
   energies ``m_j``, with a small noise source in each wave.  The last is what the tables report.

Reported: amplitudes, shares, the power reaching electrons and ions, the ion : electron ratio of the whole
and the merit ``(0.54 P_ions - 4.8 P_e) / P_channelled`` (Council 6 weights, every ion sink counted as
boron).  Scenarios vary what is least certain.  Also reported: whether the steady state is stable and the
only one found, and how much of the channel budget belongs to alphas the particle kernel has not followed.

Not in the model (see the record): drag on alphas above their birth energy, births away from the midplane
(the channel budget of a uniform column is 0.42 of the alpha power, not 0.60), a spread of perpendicular
wavenumbers, the protons, the plasma's own response at the beat frequency.

Usage:  python scripts/model_stage3a_branch_competition.py
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

from opentrap import alpha_channel as ac  # noqa: E402
from opentrap.dist import pb11_birth_spectrum  # noqa: E402
from opentrap.runctl import lower_priority  # noqa: E402

MEV = 1.602176634e-13
EPS0 = 8.8541878128e-12
OMEGA_P = 1.602176634e-19 * 10.0 / 1.67262192369e-27          # proton cyclotron frequency at 10 T [rad/s]
ORDER = ("n3", "n5", "n13")
W_BORON, COST_E = 0.54, 4.8                                    # merit weights ratified at Council 6
TAU_SLOW_S = 0.5                                               # alpha slowing-down time used for the collisional channel
KERNEL_PITCH_MIN = 0.2                                         # v_par / v_perp below which the kernel cannot launch an alpha
NOISE_W_M2 = 1.0e-4                                            # noise source of each wave in the time evolution
PRESENT_V_M = 100.0                                            # a wave below this is counted as absent
STARTS = ((1e5, 1e5, 1e6), (5e5, 1e5, 2e5), (3e6, 1e4, 1e4), (1e3, 1e3, 3e6), (1e4, 1e5, 1e5), (2e6, 2e5, 2e6))


def electron_coefficients(modes_file: Path) -> dict:
    """``c_e`` [W/m^2 per (V/m)^2 of electric amplitude] of the fastest mode of each branch (flat k_perp).

    Per branch: one value per electron model; the magnetic-energy factor ``1 + <W_B/W_E>`` that is in them
    (weights: the mode's parallel spectrum); the same factor weighted with the electron rate as well.
    """
    data = json.loads(modes_file.read_text(encoding="utf-8"))
    out: dict = {}
    for e in data["part_b_axial_modes"]:
        if e["case"] != "mirror_R5_flat" or e["kperp_exponent"] != 0.0:
            continue
        ms = [m for m in e["modes_by_L"].get("10.0", []) if m["gamma_over_Omp"] > 0.0]
        if not ms:
            continue
        m = max(ms, key=lambda x: x["gamma_over_Omp"])
        k, wb = np.array(e["branch"]["k_par"]), np.array(e["branch"]["WB_over_WE"])
        rate = np.array(e["branch"]["rate_res_e_over_Omp"])
        p = np.exp(-k ** 2 / (2.0 * m["k_rms"] ** 2))
        factor = float(np.sum(p * (1.0 + wb)) / np.sum(p))
        c = 2.0 * m["rates_res_over_Omp"]["e"] * OMEGA_P * factor * (EPS0 / 4.0) * m["sigma_z_m"] * math.sqrt(2.0 * math.pi)
        d = out.setdefault(f"n{e['harmonic_n']}", {})
        d[e["electron_model"]] = c
        if e["electron_model"] == "cutoff_c":
            d["magnetic_factor"] = factor
            if np.sum(p * rate) > 0.0:
                d["magnetic_factor_weighted_with_the_electron_rate"] = float(np.sum(p * rate * (1.0 + wb)) / np.sum(p * rate))
    return out


def build_paths(kind: str, relativistic: bool, n_K: int, n_xi: int, n_path: int) -> dict:
    grid = np.linspace(0.02, 6.0, 4001)
    g = pb11_birth_spectrum(grid, kind)
    Kb = np.linspace(0.15, 5.3, n_K)
    paths = ac.birth_paths([(ac.branch_case(b), ac.BRANCHES_R5_L10[b]["harmonic_n"]) for b in ORDER], Kb * MEV,
                           np.interp(Kb, grid, g), ac.MIRROR_RATIO_R5, n_xi=n_xi, n_path=n_path,
                           relativistic=relativistic)
    # collisional channel: an energy step is lost to slowing down where no wave moves the alpha faster
    mass = ac.alpha_frequencies(ac.branch_case("n5"), 5)["mass"]
    nu_b = np.sqrt(2.0 * np.maximum(paths["path"], 1e-30) / mass) / (math.pi * ac.branch_case("n5").L)
    coll = 2.0 * (paths["path"] + paths["K_par"][:, None]) ** 2 / (nu_b * TAU_SLOW_S)
    paths["var"] = np.concatenate([paths["var"], coll[None, :, :]], axis=0)
    return paths


def power_table(E: float, table: list[tuple[float, float]]) -> float:
    """Log-log interpolation of ``[(E, P), ...]`` (sorted in ``E``), continued with the end slopes."""
    xs = [math.log(e) for e, _ in table]
    ys = [math.log(p_) for _, p_ in table]
    x = math.log(E)
    i = min(max(int(np.searchsorted(xs, x)) - 1, 0), len(xs) - 2)
    return math.exp(ys[i] + (ys[i + 1] - ys[i]) * (x - xs[i]) / (xs[i + 1] - xs[i]))


def linear_sinks(ion3, E3: float = 0.0) -> np.ndarray:
    """Ion sinks of the three waves [W/m^2 per (V/m)^2] from ``ion3``: one number (the n = 3 wave only), three, or
    a function of the amplitude of the n = 3 wave [V/m] (a sink of that wave alone that weakens as the wave grows)."""
    if callable(ion3):
        return np.array([float(ion3(E3)), 0.0, 0.0])
    a = np.atleast_1d(np.asarray(ion3, dtype=float))
    return np.array([a[0], 0.0, 0.0]) if a.size == 1 else a


def balance(paths: dict, P_alpha: float, c_e: dict, c_i5: float, boron13: list, boron3: list | None,
            E: np.ndarray, cross: tuple[float, float] | None = None, ion3=0.0) -> dict:
    """Supply and demand of each wave at the amplitudes ``E`` [V/m], and where the power ends [W/m^2].

    ``cross = (c_x, r)``: boron receives ``c_x E_3^2 E_13^2`` at the beat, the n = 3 wave ``r / (1 - r)`` times
    that, and the n = 13 wave pays for both.  ``ion3``: a linear ion sink given to the n = 3 wave (as ``c_e``),
    or three of them for n = 3, 5, 13 (an added ion species that damps all three).
    """
    E = np.asarray(E, dtype=float)
    x = E * E
    S_all = ac.split_shares(paths, np.append(E, 1.0))
    S = S_all[:3]
    b3 = power_table(E[0], boron3) if boron3 and E[0] > 0.0 else 0.0
    b13 = power_table(E[2], boron13) if E[2] > 0.0 else 0.0
    c_x, r = cross if cross else (0.0, 0.0)
    beat = c_x * x[0] * x[2]                                    # boron heating at the beat
    to_n3 = beat * r / (1.0 - r)
    electrons = np.array([c_e["n3"] * x[0], c_e["n5"] * x[1], c_e["n13"] * x[2]])
    lin = linear_sinks(ion3, float(E[0])) * x
    ions = {"boron_n3_alone": b3, "ion_sink_given_to_n3": lin[0], "ion_sink_given_to_n5": lin[1],
            "ion_sink_given_to_n13": lin[2], "boron_n5": c_i5 * x[1] ** 2, "boron_n13_alone": b13, "boron_at_the_beat": beat}
    supply = np.array([S[0] * P_alpha + to_n3, S[1] * P_alpha, S[2] * P_alpha])
    demand = electrons + lin + np.array([b3, c_i5 * x[1] ** 2, b13 + beat + to_n3])
    return {"S_all": S_all, "supply": supply, "demand": demand, "electrons": electrons, "ions": ions, "beat_to_n3": to_n3}


def report(paths: dict, P_alpha: float, c_e: dict, c_i5: float, boron13: list, boron3: list | None, E: np.ndarray,
           cross: tuple[float, float] | None, ion3: float, converged: bool, extra: dict | None = None) -> dict:
    b = balance(paths, P_alpha, c_e, c_i5, boron13, boron3, E, cross, ion3)
    S = b["S_all"][:3]
    P = float(S.sum() * P_alpha)
    Pe, Pi = float(b["electrons"].sum()), float(sum(b["ions"].values()))
    given = float(sum(b["ions"][f"ion_sink_given_to_{k}"] for k in ORDER))
    out = {"converged": bool(converged), "E_V_per_m": dict(zip(ORDER, np.asarray(E, dtype=float).tolist())),
           "share_of_alpha_power": dict(zip(ORDER, S.tolist())), "share_lost_to_slowing_down": float(b["S_all"][3]),
           "channelled_fraction": float(S.sum()), "share_of_channelled": dict(zip(ORDER, (S / S.sum()).tolist())),
           "balance_residual": float(np.max(np.abs(b["supply"] - b["demand"])) / P_alpha),
           "P_electrons_W_m2": Pe, "P_ions_W_m2": Pi, "P_boron_W_m2": Pi - given,
           "ions_W_m2": {k: float(v) for k, v in b["ions"].items()},
           "electrons_by_wave_W_m2": dict(zip(ORDER, b["electrons"].tolist())),
           "n13_to_n3_at_the_beat_W_m2": float(b["beat_to_n3"]),
           "n13_to_n3_share_of_channelled": float(b["beat_to_n3"]) / P,
           "electron_share_of_channelled": Pe / P, "ion_to_electron": Pi / Pe if Pe > 0.0 else None,
           "merit": (W_BORON * Pi - COST_E * Pe) / P,
           "merit_if_the_ion_sink_given_to_n3_is_worth_nothing": (W_BORON * (Pi - given) - COST_E * Pe) / P,
           "n5_ion_to_electron": float(b["ions"]["boron_n5"] / b["electrons"][1]) if b["electrons"][1] > 0.0 else None}
    out.update(extra or {})
    return out


def solve(paths: dict, P_alpha: float, c_e: dict, c_i5: float, boron13: list[tuple[float, float]],
          on: tuple[bool, bool, bool] = (True, True, True), iters: int = 600,
          boron3: list[tuple[float, float]] | None = None, start: tuple[float, float, float] | None = None,
          ion3: float = 0.0) -> dict:
    """Steady amplitudes [V/m] of n3, n5, n13 with every wave on its own sinks (no beat).  ``boron13``, ``boron3``:
    boron sinks of the n13 and n3 waves, ``[(E [V/m], P [W/m^2])]`` (``boron3`` may be missing: electrons only).
    ``ion3``: a linear ion sink given to the n3 wave (as ``c_e``)."""

    lin = linear_sinks(ion3)

    def sink3(E3: float) -> float:
        return (power_table(E3, boron3) if boron3 and E3 > 0.0 else 0.0) + linear_sinks(ion3, E3)[0] * E3 * E3
    E = np.array([1e5 if on[0] else 0.0, 1e5 if on[1] else 0.0, 1e6 if on[2] else 0.0])
    if start is not None:
        E = np.where(E > 0.0, np.asarray(start, dtype=float), 0.0)

    def targets(E: np.ndarray) -> np.ndarray:
        S = ac.split_shares(paths, np.append(E, 1.0))[:3]
        new = np.zeros(3)
        if on[0]:
            lo, hi = 1.0, 1.0e9
            for _ in range(200):
                mid = math.sqrt(lo * hi)
                if c_e["n3"] * mid * mid + sink3(mid) > S[0] * P_alpha:
                    hi = mid
                else:
                    lo = mid
            new[0] = math.sqrt(lo * hi)
        if on[1]:
            c5 = c_e["n5"] + lin[1]
            new[1] = math.sqrt(2.0 * S[1] * P_alpha / (c5 + math.sqrt(c5 ** 2 + 4.0 * c_i5 * S[1] * P_alpha)))
        if on[2]:
            lo, hi = 1.0, 1.0e9
            for _ in range(200):
                mid = math.sqrt(lo * hi)
                if (c_e["n13"] + lin[2]) * mid * mid + power_table(mid, boron13) > S[2] * P_alpha:
                    hi = mid
                else:
                    lo = mid
            new[2] = math.sqrt(lo * hi)
        return new

    done = False
    for it in range(iters):
        new = targets(E)
        done = np.max(np.abs(new - E) / np.maximum(new, 1.0)) < 1e-8
        E = np.where(new > 0.0, np.exp(0.5 * np.log(np.maximum(E, 1e-6)) + 0.5 * np.log(np.maximum(new, 1e-6))), 0.0)
        if done:
            break
    return report(paths, P_alpha, c_e, c_i5, boron13, boron3, E, None, ion3, done,
                  {"iterations": it + 1, "state": "+".join(k for k, o in zip(ORDER, on) if o)})


def solve_coupled(paths: dict, P_alpha: float, c_e: dict, c_i5: float, boron13: list, boron3: list | None,
                  cross: tuple[float, float], ion3: float = 0.0, starts: tuple = STARTS) -> dict:
    """Steady amplitudes with the beat of n13 and n3 in the balance: roots of ``ln(supply / demand)`` in ``ln E``.

    All three waves on.  Every start that converges is kept; distinct roots are counted and listed, and the
    one reported in full is the first found.
    """
    def res(z: np.ndarray) -> np.ndarray:
        b = balance(paths, P_alpha, c_e, c_i5, boron13, boron3, np.exp(z), cross, ion3)
        return np.log(b["supply"] / b["demand"])

    roots: list[np.ndarray] = []
    for s0 in starts:
        sol = least_squares(res, np.log(np.asarray(s0, dtype=float)), bounds=(0.0, math.log(1e9)), xtol=1e-13,
                            ftol=1e-13, gtol=1e-13, max_nfev=600)
        if np.max(np.abs(sol.fun)) < 1e-6 and not any(np.max(np.abs(sol.x - q)) < 1e-3 for q in roots):
            roots.append(sol.x)
    if not roots:
        return {"converged": False}
    return report(paths, P_alpha, c_e, c_i5, boron13, boron3, np.exp(roots[0]), cross, ion3, True,
                  {"distinct_roots": len(roots), "other_roots_E_V_per_m": [np.exp(q).tolist() for q in roots[1:]]})


def evolve(paths: dict, P_alpha: float, c_e: dict, c_i5: float, boron13: list, boron3: list | None,
           cross: tuple[float, float], ion3: float = 0.0, n_runs: int = 4, seed: int = 5) -> list[dict]:
    """From noise: ``m_j dx_j/dt = supply_j - demand_j + noise`` followed until it settles, for ``n_runs`` random
    sets of mode energies ``m_j`` (two decades) and starting amplitudes (100 to 1000 V/m).  The noise source
    ``NOISE_W_M2`` keeps a damped wave at a volt per metre or so, from where it can return.  Per run: the
    amplitudes reached, whether they settled, and the waves present (above ``PRESENT_V_M``).
    """
    rng, ends = np.random.default_rng(seed), []
    for _ in range(n_runs):
        m = np.exp(rng.uniform(-2.3, 2.3, 3))
        z = np.log(rng.uniform(1e2, 1e3, 3) ** 2)

        def rhs(t: float, y: np.ndarray) -> np.ndarray:
            b = balance(paths, P_alpha, c_e, c_i5, boron13, boron3, np.exp(0.5 * y), cross, ion3)
            return 1e6 * (b["supply"] - b["demand"] + NOISE_W_M2) / (m * np.exp(y))

        settled, t0 = False, 0.0
        for t1 in (1e1, 1e2, 1e3, 1e4, 1e5, 1e6):
            z = solve_ivp(rhs, (t0, t1), z, method="LSODA", rtol=1e-6, atol=1e-8).y[:, -1]
            t0 = t1
            b = balance(paths, P_alpha, c_e, c_i5, boron13, boron3, np.exp(0.5 * z), cross, ion3)
            settled = bool(np.max(np.abs(b["supply"] - b["demand"] + NOISE_W_M2) / b["demand"]) < 1e-6)
            if settled:
                break
        E = np.exp(0.5 * z)
        ends.append({"E_V_per_m": E.tolist(), "settled": settled, "mode_energies": m.tolist(),
                     "state": "+".join(k for k, e in zip(ORDER, E) if e > PRESENT_V_M)})
    return ends


def outcome(paths: dict, P_alpha: float, c_e: dict, c_i5: float, boron13: list, boron3: list | None,
            cross: tuple[float, float], ion3: float = 0.0) -> dict:
    """All three waves allowed, the beat in the balance: the state reached from noise, with the state of all
    three (if it exists) and the two states with n13 or n3 missing next to it."""
    args = (paths, P_alpha, c_e, c_i5, boron13, boron3)
    side = {"all_three": solve_coupled(*args, cross, ion3)}
    if side["all_three"]["converged"]:
        E3 = np.array([side["all_three"]["E_V_per_m"][k] for k in ORDER])
        side["all_three"]["stability"] = stability(*args, E3, cross, ion3)
    for j, name in ((2, "n13"), (0, "n3")):
        e = solve(paths, P_alpha, c_e, c_i5, boron13, on=tuple(k != j for k in range(3)), boron3=boron3, ion3=ion3)
        Eb = np.array([e["E_V_per_m"][k] for k in ORDER])
        Eb[j] = 10.0
        b = balance(*args, Eb, cross, ion3)
        e[f"{name}_supply_over_demand_at_small_amplitude"] = float(b["supply"][j] / b["demand"][j])
        side[f"without_{name}"] = e
    ends = evolve(*args, cross, ion3)
    states = sorted({e["state"] for e in ends})
    first = ends[0]
    r = report(*args, np.where(np.array(first["E_V_per_m"]) > PRESENT_V_M, first["E_V_per_m"], 0.0), cross, ion3,
               all(e["settled"] for e in ends))
    spread = max(float(np.max(np.abs(np.log(np.maximum(e["E_V_per_m"], PRESENT_V_M))
                                     - np.log(np.maximum(first["E_V_per_m"], PRESENT_V_M))))) for e in ends)
    r.update({"state": first["state"], "states_reached_from_noise": states, "runs_from_noise": ends,
              "largest_log_distance_between_runs": spread, **side})
    return r


def stability(paths: dict, P_alpha: float, c_e: dict, c_i5: float, boron13: list, boron3: list | None,
              E: np.ndarray, cross: tuple[float, float] | None = None, ion3: float = 0.0, n_weights: int = 400) -> dict:
    """Is the steady state ``E`` stable?  With the wave energy of mode ``j`` equal to ``m_j x_j``, ``x = E^2``:

        m_j dx_j/dt = supply_j(x) - demand_j(x) .

    Returned: the eigenvalues of the linearised system for equal ``m_j`` (largest magnitude scaled to 1) and
    the largest real part met over ``n_weights`` random sets of ``m_j`` spanning four decades (the mode
    energies per unit field energy are not needed for the sign).  An imaginary part means the state is
    approached, or left, through oscillations of the amplitudes.
    """
    def net(lx: np.ndarray) -> np.ndarray:
        b = balance(paths, P_alpha, c_e, c_i5, boron13, boron3, np.exp(0.5 * lx), cross, ion3)
        return b["supply"] - b["demand"]

    lx, h = np.log(np.asarray(E, dtype=float) ** 2), 1e-3
    J = np.zeros((3, 3))
    for k in range(3):
        d = np.zeros(3)
        d[k] = h
        J[:, k] = (net(lx + d) - net(lx - d)) / (2.0 * h)
    x = np.exp(lx)
    ev = np.linalg.eigvals(J / x[:, None])
    rng, worst, osc = np.random.default_rng(3), -np.inf, 0
    for _ in range(n_weights):
        e2 = np.linalg.eigvals(J / (np.exp(rng.uniform(-4.6, 4.6, 3)) * x)[:, None])
        worst = max(worst, float(np.max(e2.real) / np.max(np.abs(e2))))
        osc += int(np.max(np.abs(e2.imag)) > 1e-9 * np.max(np.abs(e2)))
    scale = np.max(np.abs(ev))
    return {"eigenvalues_equal_mode_energies": [[float(v.real / scale), float(v.imag / scale)] for v in ev],
            "largest_real_part_over_random_mode_energies": worst, "stable": bool(worst < 0.0),
            "share_of_random_mode_energies_with_oscillation": osc / n_weights}


N3_SINK_LEVELS = (10.0, 100.0, 1000.0)


def minority_scan(args, pth: dict, P_alpha: float, c_e: dict, ce_modes: dict, c_i5: float, boron13: list,
                  boron3: list | None, cross: tuple[float, float]) -> int:
    """An added ion species as a linear sink of all three waves, with the damping the dispersion scan found.

    Per species the resonant rates of the lowest concentration of its ramp are used (there the modes are still
    those of the plasma without it) and scaled in proportion to the concentration.  The concentrations are
    chosen so that the sink of the n = 3 wave is ``N3_SINK_LEVELS`` times that wave's electron damping.
    """
    scan = json.loads(args.minority.read_text(encoding="utf-8"))
    ref = next(v for v in scan["variants"] if v["species"] == "none")
    e_rate = {k: ref["branches"][k]["axial_modes"][0]["rates_res_over_Omp"]["e"] for k in ORDER}
    a_rate = {k: -ref["branches"][k]["axial_modes"][0]["rates_res_over_Omp"]["alpha"] for k in ORDER}
    out: dict = {"metadata": {
        "description": "The three-wave balance with an added ion species damping all three waves in proportion to its "
                       "concentration (linear cyclotron damping on a Maxwellian, from stage3a_minority_absorber.json)",
        "n3_sink_levels_in_units_of_its_electron_damping": list(N3_SINK_LEVELS),
        "limits": ["the added species stays Maxwellian: what the absorbed power does to it is not followed; the power per "
                   "ion in the rows (fuel-ion density 1e20 1/m^3, ions within 1 m of the midplane) says where that fails",
                   "damping taken in proportion to concentration from the lowest concentration of each ramp",
                   "power absorbed by the added species is counted as ion heating with the weight of boron heating",
                   "no drag on the alphas; everything else as in stage3a_branch_competition.json"]}, "species": {}}
    seen = set()
    print(f"\n{'species':<14s} {'per cent':>9s} {'sink of n3, n5, n13 / alpha drive':>34s}  {'reached':<10s} {'E3':>8s} {'E5':>8s} {'E13':>8s}  "
          f"{'e share':>7s} {'to species':>10s} {'merit':>6s} {'worthless':>9s}")
    for v in scan["variants"]:
        key = f"{v['species']} at {v['T_eV'] / 1e3:.0f} keV"
        if v["species"] == "none" or key in seen or not all(v["branches"][k].get("axial_modes") for k in ORDER):
            continue
        seen.add(key)
        pct0 = v["per_cent_of_fuel_ions"]
        mino = {k: sum(x for nm, x in v["branches"][k]["axial_modes"][0]["rates_res_over_Omp"].items() if nm.endswith("_minority"))
                for k in ORDER}
        per_pct = {k: mino[k] / e_rate[k] * ce_modes[k]["cutoff_c"] / pct0 for k in ORDER}      # W/m^2 per (V/m)^2 per per cent
        drive = {k: mino[k] / a_rate[k] / pct0 for k in ORDER}                                  # of the alpha drive, per per cent
        rows = []
        if 10.0 * c_e["n3"] / per_pct["n3"] > 1.0:
            print(f"{key:<14s} left out: it does not damp the n = 3 wave (10 x its electron damping would need "
                  f"{10.0 * c_e['n3'] / per_pct['n3']:.2g} per cent)")
            continue
        for level in N3_SINK_LEVELS:
            pct = level * c_e["n3"] / per_pct["n3"]
            ion = np.array([per_pct[k] * pct for k in ORDER])
            r = outcome(pth, P_alpha, c_e, c_i5, boron13, boron3, cross, ion)
            P = r["channelled_fraction"] * P_alpha
            to_sp = sum(r["ions_W_m2"][f"ion_sink_given_to_{k}"] for k in ORDER) / P
            r.update({"per_cent_of_fuel_ions": pct, "n3_sink_over_its_electron_damping": level,
                      "sink_over_alpha_drive": {k: drive[k] * pct for k in ORDER}, "share_of_channelled_to_the_species": to_sp,
                      "MeV_per_s_per_ion_of_the_species_if_within_1_m": to_sp * P / (0.01 * pct * 1.0e20) / 1.602176634e-13})
            for big in ("runs_from_noise", "all_three", "without_n13", "without_n3"):
                r.pop(big, None)
            rows.append(r)
            E = r["E_V_per_m"]
            print(f"{key:<14s} {pct:9.4f} {'  '.join(f'{drive[k] * pct:7.3f}' for k in ORDER):>34s}  {r['state']:<10s} "
                  f"{E['n3']:8.2e} {E['n5']:8.2e} {E['n13']:8.2e}  {r['electron_share_of_channelled']:7.4f} {to_sp:10.3f} "
                  f"{r['merit']:+6.3f} {r['merit_if_the_ion_sink_given_to_n3_is_worth_nothing']:+9.3f}", flush=True)
        out["species"][key] = {"sink_per_per_cent_W_m2_per_V2m2": per_pct, "sink_over_alpha_drive_per_per_cent": drive,
                               "from_concentration_per_cent": pct0, "rows": rows}
        args.minority_out.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(f"\nSaved {args.minority_out}")
    return 0


SELECTIVE_PER_CENT = (1.0e-5, 1.0e-4, 3.0e-4, 4.0e-4, 5.0e-4, 6.0e-4, 8.0e-4, 1.0e-3, 3.0e-3, 1.0e-2)


_SEL: dict = {}


def _selective_init(pth: dict, P_alpha: float, c_e: dict, c_i5: float, boron13: list, boron3: list | None,
                    cross: tuple[float, float], src: dict) -> None:
    lower_priority("idle")
    _SEL.update(args=(pth, P_alpha, c_e, c_i5, boron13, boron3, cross), src=src)


def selective_row(arg: tuple[str, float]) -> dict:
    """One concentration of one ion on the n = 3 wave alone: the state the three waves reach from noise."""
    name, pct = arg
    pth, P_alpha, c_e, c_i5, boron13, boron3, cross = _SEL["args"]
    tabl = _SEL["src"][name]["against_the_amplitude_of_n3"]
    lgE = np.log([r["E3_V_per_m"] for r in tabl])
    col = {k: np.array([r[k] for r in tabl]) for k in ("sink_per_per_cent_W_m2_per_V2m2", "electron_share_of_what_it_passes_on",
                                                       "MeV_per_s_per_ion", "damping_left")}

    def at(key: str, E3: float) -> float:
        return float(np.interp(math.log(max(E3, 1e-30)), lgE, col[key]))

    def c3(E3: float) -> float:
        return pct * at("sink_per_per_cent_W_m2_per_V2m2", E3)

    r = outcome(pth, P_alpha, c_e, c_i5, boron13, boron3, cross, c3)
    for big in ("runs_from_noise", "all_three", "without_n13", "without_n3"):
        r.pop(big, None)
    E3 = r["E_V_per_m"]["n3"]
    to_ion = r["ions_W_m2"]["ion_sink_given_to_n3"] / (r["channelled_fraction"] * P_alpha)
    eps = at("electron_share_of_what_it_passes_on", E3)
    r.update({"ion": name, "per_cent_of_fuel_ions_in_the_charge_state": pct,
              "n3_sink_over_its_electron_damping": c3(E3) / c_e["n3"],
              "n3_sink_over_its_electron_damping_at_small_amplitude": c3(0.0) / c_e["n3"],
              "damping_left": at("damping_left", E3), "share_of_channelled_to_the_ion": to_ion,
              "MeV_per_s_per_ion": at("MeV_per_s_per_ion", E3), "electron_share_of_what_the_ion_passes_on": eps,
              "electron_share_of_channelled_with_the_ion": r["electron_share_of_channelled"] + eps * to_ion,
              "merit_with_the_ion_s_electron_share": r["merit"] - (W_BORON + COST_E) * eps * to_ion})
    return r


def selective_scan(args, pth: dict, P_alpha: float, c_e: dict, c_i5: float, boron13: list, boron3: list | None,
                   cross: tuple[float, float]) -> int:
    """An ion that damps the n = 3 wave and no other (a heavy ion with a few electrons left, on its fourth
    harmonic).  Its sink of the n = 3 wave, per per cent of the fuel ions and against that wave's amplitude, comes
    from ``model_stage3a_minority_saturation.py`` (the damping left once the wave has reshaped the species); here
    it goes into the three-wave balance in place of the linear sink of ``minority_scan``.  The share of its power
    that ends in electrons is charged to the merit afterwards."""
    src = json.loads(args.selective.read_text(encoding="utf-8"))["ions_on_n3_alone"]
    src = {k: src[k] for k in args.selective_ions}
    out: dict = {"metadata": {
        "description": "The three-wave balance with an ion that damps the n = 3 wave alone; its sink falls with that wave's "
                       "amplitude as computed with collisions (stage3a_minority_saturation.json)",
        "per_cent_of_fuel_ions_in_the_charge_state": list(args.selective_per_cent),
        "limits": ["the concentration is that of the one charge state that is in resonance, not of the element",
                   "radiation of the added element is not in the balance",
                   "four runs from noise per row: a row with one state reached is not proof that no other can be reached",
                   "no drag on the alphas; everything else as in stage3a_branch_competition.json"]},
        "ions": {k: {"linear_sink_per_per_cent_W_m2_per_V2m2": v["linear_sink_per_per_cent_W_m2_per_V2m2"]["n3"], "rows": []}
                 for k, v in src.items()}}
    print(f"\n{'ion':<12s} {'per cent':>9s}  {'reached':<10s} {'E3':>8s} {'E5':>8s} {'E13':>8s}  {'sink3/e':>8s} {'left':>6s} "
          f"{'to ion':>7s} {'MeV/s':>7s} {'e share':>7s} {'merit':>6s}")
    jobs = [(name, pct) for name in args.selective_ions for pct in args.selective_per_cent]
    with Pool(args.workers, initializer=_selective_init, initargs=(pth, P_alpha, c_e, c_i5, boron13, boron3, cross, src)) as pool:
        for r in pool.imap(selective_row, jobs):
            E = r["E_V_per_m"]
            out["ions"][r["ion"]]["rows"].append(r)
            print(f"{r['ion']:<12s} {r['per_cent_of_fuel_ions_in_the_charge_state']:9.5f}  {r['state']:<10s} {E['n3']:8.2e} {E['n5']:8.2e} "
                  f"{E['n13']:8.2e}  {r['n3_sink_over_its_electron_damping']:8.1f} {r['damping_left']:6.2f} "
                  f"{r['share_of_channelled_to_the_ion']:7.3f} {r['MeV_per_s_per_ion']:7.1f} "
                  f"{r['electron_share_of_channelled_with_the_ion']:7.4f} {r['merit_with_the_ion_s_electron_share']:+6.3f}"
                  + ("" if len(r["states_reached_from_noise"]) == 1 else "   from noise also: " + ", ".join(r["states_reached_from_noise"])),
                  flush=True)
            args.selective_out.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(f"\nSaved {args.selective_out}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--modes", type=Path, default=REPO / "findings" / "stage3a_axial_modes.json")
    ap.add_argument("--s3", type=Path, default=REPO / "findings" / "stage3a_testparticle_reading.json")
    ap.add_argument("--net", type=Path, default=REPO / "findings" / "stage3a_fuel_net_share.json")
    ap.add_argument("--sink", type=Path, default=REPO / "findings" / "stage3a_fuel_sink_reading.json")
    ap.add_argument("--beat", type=Path, default=REPO / "findings" / "stage3a_cross_beat.json")
    ap.add_argument("--out", type=Path, default=REPO / "findings" / "stage3a_branch_competition.json")
    ap.add_argument("--n-K", type=int, default=30)
    ap.add_argument("--n-xi", type=int, default=32)
    ap.add_argument("--n-path", type=int, default=120)
    ap.add_argument("--minority", type=Path, default=None,
                    help="result of scan_stage3a_minority_absorber.py: run only the scenarios with an added ion species")
    ap.add_argument("--minority-out", type=Path, default=REPO / "findings" / "stage3a_minority_balance.json")
    ap.add_argument("--selective", type=Path, default=None,
                    help="result of model_stage3a_minority_saturation.py: run only the scenarios with an ion on the n = 3 wave alone")
    ap.add_argument("--selective-ions", nargs="+", default=["Xe136 51+", "W184 69+", "Pb208 78+"])
    ap.add_argument("--workers", type=int, default=4, help="processes of the --selective scan (lowest priority)")
    ap.add_argument("--selective-per-cent", nargs="+", type=float, default=list(SELECTIVE_PER_CENT),
                    help="per cent of the fuel ions in the charge state that is in resonance")
    ap.add_argument("--selective-out", type=Path, default=REPO / "findings" / "stage3a_selective_absorber_balance.json")
    args = ap.parse_args()
    lower_priority("idle")

    s3 = json.loads(args.s3.read_text(encoding="utf-8"))
    b5 = s3["cases"]["B5-L10"]
    P_alpha = s3["metadata"]["fusion_power_density_W_m3"] * 2.0 * b5["L_m"]
    c_e5_gate = b5["c_e_W_m2"] / b5["E0_sat_V_m"] ** 2
    c_i5 = b5["c_ion_W_m2"] / b5["E0_sat_V_m"] ** 4
    ce_modes = electron_coefficients(args.modes)
    f3 = ce_modes["n3"]["magnetic_factor"]
    f3e = ce_modes["n3"]["magnetic_factor_weighted_with_the_electron_rate"]

    net = json.loads(args.net.read_text(encoding="utf-8"))
    b13 = sorted([r for r in net["rows"] if r["branch"] == "n13" and r["species"] == "B11"], key=lambda r: r["a"])
    net_share = min(1.0, float(np.mean([r["net_over_bulk_direct"] for r in b13])))
    table = {r["E0_V_per_m"]: r["P_bulk_W_m2"] for r in b13}            # one pass, 16 phases x many velocity samples
    source = [args.net.name]
    persist = None
    if args.sink.exists():
        # many passes: bulk heating at more amplitudes and the share of it that persists
        rows_f = json.loads(args.sink.read_text(encoding="utf-8"))["units"].get("n13:B11", {}).get("rows", [])
        for r in rows_f:
            table.setdefault(r["E0_V_per_m"], r["P_bulk_W_m2"])
        ds = [r["D_late_capped"] for r in rows_f if r.get("D_late_capped") is not None and r["a"] >= 15.0]
        if ds:
            persist = float(np.mean(ds))
            source.append(args.sink.name)
    factor = net_share * (persist if persist is not None else 1.0)
    boron13 = [(e, factor * table[e]) for e in sorted(table)]

    # boron in the n3 wave alone (off resonance; it sets in above 1 MV/m): bulk heating times its net share,
    # where measured.  Below 1 MV/m the net share is zero within its error and is set to a thousandth.
    b3 = sorted([r for r in net["rows"] if r["branch"] == "n3" and r["species"] == "B11"], key=lambda r: r["a"])
    boron3 = [(r["E0_V_per_m"], max(min(r["strips"]["0.1"]["net_over_bulk"], 1.0), 1e-3) * r["P_bulk_W_m2"]) for r in b3]
    boron3 = boron3 if len(boron3) >= 2 else None

    # the beat of n13 and n3 on boron
    cross, thr = None, None
    if args.beat.exists():
        rows_x = [r for r in json.loads(args.beat.read_text(encoding="utf-8"))["rows"]
                  if (r["first"], r["second"], r["species"], r["steps_per_Tp"]) == ("n3", "n13", "B11", 560)]
        if rows_x:
            cross = (float(np.mean([r["cross_coefficient_W_m2_per_V4m4"] for r in rows_x])),
                     float(rows_x[0]["frequency_ratio_first_over_second"]))
            thr = math.sqrt(ce_modes["n3"]["cutoff_c"] * (1.0 - cross[1]) / (cross[1] * cross[0]))
    print(f"alpha power {P_alpha:.3g} W/m2;  electron damping with the magnetic energy in it: n3 {ce_modes['n3']['cutoff_c']:.3g} "
          f"(factor {f3:.2f}; {f3e:.2f} if weighted with the electron rate; relativistic electrons {ce_modes['n3']['juttner_1d']:.3g}), "
          f"n5 {c_e5_gate:.3g} (gate; eigenmode {ce_modes['n5']['cutoff_c']:.3g}), n13 {ce_modes['n13']['cutoff_c']:.3g};  c_ion(n5) = {c_i5:.3g}")
    print("boron sink of the n13 wave alone [V/m: W/m2]: " + ", ".join(f"{e:.2g}: {p_:.3g}" for e, p_ in boron13)
          + f"   (net share {net_share:.2f}, persisting share {'not measured' if persist is None else f'{persist:.2f}'})")
    if boron3:
        print("boron sink of the n3 wave alone  [V/m: W/m2]: " + ", ".join(f"{e:.2g}: {p_:.3g}" for e, p_ in boron3))
    if cross:
        print(f"beat of n13 and n3 on boron: {cross[0]:.3g} W/m2 per (V/m)^4; n3 receives {cross[1]:.3f} of what n13 gives up;  "
              f"n13 amplitude above which the beat feeds n3 faster than electrons damp it: {thr:.3g} V/m")
    else:
        print("no beat measurement found: the beat of n13 and n3 is left out")

    base_ce = {"n3": ce_modes["n3"]["cutoff_c"], "n5": c_e5_gate, "n13": ce_modes["n13"]["cutoff_c"]}
    first_ce = {"n3": ce_modes["n3"]["cutoff_c"] / f3, "n5": c_e5_gate,
                "n13": ce_modes["n13"]["cutoff_c"] / ce_modes["n13"]["magnetic_factor"]}
    paths = {(k, rel): None for k in ("flat_secondary", "end_peaked") for rel in (True, False)}

    def get_paths(kind: str, rel: bool) -> dict:
        if paths[(kind, rel)] is None:
            paths[(kind, rel)] = build_paths(kind, rel, args.n_K, args.n_xi, args.n_path)
        return paths[(kind, rel)]

    if args.selective is not None:
        return selective_scan(args, get_paths("flat_secondary", True), P_alpha, base_ce, c_i5, boron13, boron3, cross)
    if args.minority is not None:
        return minority_scan(args, get_paths("flat_secondary", True), P_alpha, base_ce, ce_modes, c_i5, boron13, boron3, cross)

    # kw: ce (replacements), ce3 (multiplier of the n3 electron damping), x (multiplier of the beat; 0 = none),
    # ion3 (linear ion sink given to n3, in units of its electron damping), on, b13 (multiplier of the boron
    # sink of n13 alone), ci5, rel, kind, first (damping as first published)
    no_beat = "without the beat (each wave on its own sinks)"
    scen = [
        ("nominal", {}),
        (no_beat, {"x": 0.0}),
        ("as first modelled (no beat, no magnetic energy in the damping)", {"x": 0.0, "first": True}),
        ("n3 damping weighted with the electron rate", {"ce3": f3e / f3}),
        ("n3 damped as with relativistic electrons (weaker)", {"ce": {"n3": ce_modes["n3"]["juttner_1d"]}}),
        ("n3 damping x 0.1", {"ce3": 0.1}),
        ("n3 damping x 10", {"ce3": 10.0}),
        ("n3 damping x 100", {"ce3": 100.0}),
        ("n3 damping x 1000", {"ce3": 1000.0}),
        ("n3 given an ion sink 10 x its electron damping", {"ion3": 10.0}),
        ("n3 given an ion sink 100 x its electron damping", {"ion3": 100.0}),
        ("n3 given an ion sink 1000 x its electron damping", {"ion3": 1000.0}),
        ("beat x 0.3", {"x": 0.3}),
        ("beat x 3", {"x": 3.0}),
        ("boron sink of n13 alone / 73 (offset scan)", {"b13": 1.0 / 73.4}),
        ("boron sink of n13 alone x 12 (exact resonance)", {"b13": 12.0}),
        ("n3 absent", {"on": (False, True, True)}),
        ("n3 and n13 absent (the single-branch picture of G6b)", {"on": (False, True, False)}),
        ("n13 absent", {"on": (True, True, False)}),
        ("n5 boron sink x 94/141 (plasma response at its beat, estimate)", {"ci5": 94.0 / 141.0}),
        ("alphas non-relativistic (as the particle kernel)", {"rel": False}),
        ("end-peaked birth spectrum", {"kind": "end_peaked"}),
    ]
    stability_for = ("nominal", no_beat, "n3 damping x 100", "n3 given an ion sink 100 x its electron damping", "beat x 0.3")
    out = {"metadata": {
        "description": "Steady state of the three alpha-driven branches at mirror ratio 5, L = 10 m: model",
        "P_alpha_W_m2": P_alpha, "merit_weights": {"ions": W_BORON, "electron_cost": COST_E},
        "c_e_W_m2_per_V2m2": {"n3": ce_modes["n3"], "n5": {**ce_modes["n5"], "gate": c_e5_gate}, "n13": ce_modes["n13"]},
        "c_ion_n5_W_m2_per_V4m4": c_i5,
        "beat_n13_n3_on_boron": None if cross is None else {
            "W_m2_per_V4m4": cross[0], "n3_receives_of_what_n13_gives": cross[1], "n13_threshold_V_per_m": thr,
            "source": args.beat.name},
        "boron_sink_n13": {"table_V_per_m_W_m2": boron13, "net_share": net_share, "persisting_share": persist,
                           "sources": source},
        "boron_sink_n3": {"table_V_per_m_W_m2": boron3, "note": "one-pass bulk heating times the strip estimate of its net share"},
        "tau_slowing_down_s": TAU_SLOW_S, "paths": {"n_K": args.n_K, "n_xi": args.n_xi, "n_path": args.n_path},
        "limits": ["test particles in prescribed waves; of the couplings between waves only the beat of n13 and n3 on boron",
                   "the two beating waves taken collinear across the field; no plasma response at the beat frequency",
                   "protons left out of the balance (net source next to an empty loss cone for all three waves)",
                   "one axial mode per branch; one perpendicular wavenumber per branch",
                   "alphas born at the midplane only; no drag above the birth energy",
                   "births with pitch below 0.2 enter through the analytic kick, which the particle kernel has not "
                   "checked for them (see not_followed_by_the_kernel)"]}, "scenarios": {}, "stability": {}}
    print(f"\n{'scenario':<64s} {'reached':<10s} {'E3':>8s} {'E5':>8s} {'E13':>8s}  {'n3':>5s} {'n5':>5s} {'n13':>5s}  {'e share':>7s} {'ion:e':>6s} {'merit':>6s} {'13->3':>6s}")
    for label, kw in scen:
        ce = {**(first_ce if kw.get("first") else base_ce), **kw.get("ce", {})}
        ce["n3"] *= kw.get("ce3", 1.0)
        b = [(e, p_ * kw.get("b13", 1.0)) for e, p_ in boron13]
        pth, ci = get_paths(kw.get("kind", "flat_secondary"), kw.get("rel", True)), c_i5 * kw.get("ci5", 1.0)
        on = kw.get("on", (True, True, True))
        ion3 = kw.get("ion3", 0.0) * ce["n3"]
        xs = None if (cross is None or kw.get("x", 1.0) == 0.0 or not (on[0] and on[2])) else (cross[0] * kw.get("x", 1.0), cross[1])
        if xs is None and ion3 > 0.0:
            xs = (0.0, 0.0)
        r = solve(pth, P_alpha, ce, ci, b, on=on, boron3=boron3) if xs is None else outcome(pth, P_alpha, ce, ci, b, boron3, xs, ion3)
        out["scenarios"][label] = r
        E, sc = r["E_V_per_m"], r["share_of_channelled"]
        note = ""
        if "all_three" in r:
            a3 = r["all_three"]
            note = ("  | all three: " + ("none" if not a3["converged"] else
                                         f"{'stable' if a3['stability']['stable'] else 'unstable'}, merit {a3['merit']:+.2f}")
                    + f"; n13 grows without it: {r['without_n13']['n13_supply_over_demand_at_small_amplitude']:.2g}"
                    + f"; n3 grows without it: {r['without_n3']['n3_supply_over_demand_at_small_amplitude']:.2g}"
                    + ("" if len(r["states_reached_from_noise"]) == 1 else f"; reached: {r['states_reached_from_noise']}")
                    + ("" if r["converged"] else "; not settled"))
        print(f"{label:<64s} {r['state']:<10s} {E['n3']:8.2e} {E['n5']:8.2e} {E['n13']:8.2e}  {sc['n3']:5.3f} {sc['n5']:5.3f} {sc['n13']:5.3f}  "
              f"{r['electron_share_of_channelled']:7.4f} {r['ion_to_electron']:6.1f} {r['merit']:+6.3f} "
              f"{r['n13_to_n3_share_of_channelled']:6.3f}" + note)
        if xs is None and all(on) and label in stability_for:
            out["stability"][label] = stability(pth, P_alpha, ce, ci, b, boron3, np.array([E[k] for k in ORDER]), xs, ion3)
    print("\nstability of a state with all three waves (largest real part over random mode energies; share of them with oscillation):")
    for label, st in list(out["stability"].items()) + [(k, v["all_three"]["stability"]) for k, v in out["scenarios"].items()
                                                       if v.get("all_three", {}).get("converged")]:
        print(f"  {label:<50s} {st['largest_real_part_over_random_mode_energies']:+.2e}  stable: {st['stable']}  "
              f"oscillatory for {st['share_of_random_mode_energies_with_oscillation']:.2f} of the mode-energy sets")

    # births the particle kernel has not followed (they turn inside the wave layer): budget and model split
    pth = get_paths("flat_secondary", True)
    xi = np.sqrt(pth["K_par"] / (pth["K_par"] + pth["K_perp0"]))
    low = xi < KERNEL_PITCH_MIN / math.sqrt(1.0 + KERNEL_PITCH_MIN ** 2)
    budget = pth["weight"] * (pth["K_perp0"] - pth["K_lc"]) / pth["mean_K_birth"]
    nf = {"pitch_below": KERNEL_PITCH_MIN, "number_share_of_births": float(pth["weight"][low].sum()),
          "share_of_channel_budget": float(budget[low].sum() / budget.sum()), "split": {}}
    print(f"\nbirths with pitch below {KERNEL_PITCH_MIN}: {nf['number_share_of_births']:.3f} of the births, "
          f"{nf['share_of_channel_budget']:.3f} of the channel budget")
    for label in ("nominal", no_beat):
        E_root = np.array([out["scenarios"][label]["E_V_per_m"][k] for k in ORDER])
        nf["split"][label] = {}
        for name, mask in (("pitch_below", low), ("followed_range", ~low)):
            sub = {**pth, **{k: pth[k][mask] for k in ("K_perp0", "K_par", "K_lc", "weight", "path")},
                   "var": pth["var"][:, mask, :]}
            S = ac.split_shares(sub, np.append(E_root, 1.0))
            nf["split"][label][name] = dict(zip(ORDER, (S[:3] / S[:3].sum()).tolist()))
            print(f"  {label:<48s} {name:<15s} n3 {S[0] / S[:3].sum():.3f}  n5 {S[1] / S[:3].sum():.3f}  n13 {S[2] / S[:3].sum():.3f}")
    out["not_followed_by_the_kernel"] = nf
    args.out.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(f"\nSaved {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
