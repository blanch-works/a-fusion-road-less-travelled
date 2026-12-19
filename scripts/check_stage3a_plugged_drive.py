"""Do the alphas still drive the waves behind a plug?  (Stage 3A', Council 8 decision D3; Fable)

The published growth rates of the waves near harmonics n = 3, 5, 13 of the alpha cyclotron frequency were
computed for alphas with an empty vacuum loss cone and an absorbing sink at 0.18 MeV
(``opentrap.falpha_semi.solve_mirror_falpha``).  A potential ``phi_c`` that holds the fuel changes the loss
boundary of an alpha (charge 2) to

    K_par > 2 e phi_c + (R - 1) K_perp      <=>      |mu| > mu_b(K) = sqrt(1 - (1 - u) / R),   u = 2 e phi_c / K,

and removes it altogether below ``K = 2 e phi_c``: there the alphas are held, become isotropic and slow down to
thermal helium.  This script solves the same collision operator (Mesa Dame Eq. 7: drag, energy diffusion and
pitch scattering on protons, boron and electrons; Chang-Cooper in speed) on a grid in ``(x = v / v_ref, mu)``
with that boundary, and puts the result into the full electromagnetic dispersion relation.

Two models of the low-energy end:
  ``absorbing``  alphas leave the population at 0.18 MeV (the published model; here only to check the kernel);
  ``closed``     nothing leaves in energy; helium is removed at a rate ``1 / tau_ash`` whatever its energy and
                 pitch (a stand-in for any pump).  The population then contains the thermal helium, and its
                 density is the source times its residence time.

Checks built in: at ``phi_c = 0`` with the absorbing sink the kernel has to reproduce the residence time, the loss
fractions and the mean energy of the Legendre-mode solution, and the published roots; every solution has to
account for every alpha born (prompt + loss cone + thermalised + pumped = 1).

Predictions written down before the first run (chair, 2026-12-08):
  P1  kernel check: the three published growth rates at 1.22% alphas are reproduced within 5%.
  P2  closed model without a plug and without a pump: the thermal helium on its way out lowers all three
      growth rates, n = 3 most.
  P3  at e phi_c >= 1.13 MV no root above 5e-4 Om_p for any pump time of 0.27 s or longer.
  P4  at 0.455 MV unstable roots survive only for a pump time of 0.054 s.

Usage:  python scripts/check_stage3a_plugged_drive.py [--out findings/stage3a_plugged_drive.json]
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

from opentrap import falpha_semi as fs  # noqa: E402
from opentrap.disp_em import ElectromagneticDispersion  # noqa: E402
from opentrap.disp_es import DispersionSpecies  # noqa: E402
from opentrap.dist import GyrotropicGrid, pb11_birth_spectrum  # noqa: E402
from opentrap.runctl import lower_priority  # noqa: E402
from opentrap.scan import build_pb11_reactor_entries  # noqa: E402
from opentrap.species import make_species  # noqa: E402

B0, K_PAR, R_MIRROR = 10.0, 0.3, 5.0
N_P, N_B = 8.5e19, 1.5e19
T_REF_EV = 2.9e6
S_ALPHA = 3.0 * 0.86e6 / (8.68e6 * 1.602176634e-19)          # alphas born per m^3 and second
# (harmonic, k_perp rho_p, omega / Om_p) at 1.22% alphas: findings/stage3a_g6a_checks.json, S1b
PUBLISHED = {13: (7.722, 6.5445 + 0.008032j), 5: (4.51, 2.5182 + 0.007973j), 3: (4.91, 1.5111 + 0.003285j)}
GAMMA_FLOOR = 5e-4                                           # of Om_p: the floor of the root inventory
PHI_LADDER_MV = (0.0, 0.1, 0.2, 0.3, 0.455, 0.6, 0.822, 1.13, 1.317)
PUMP_TIMES_S = (0.054, 0.27, 2.4)


def collision_partners():
    n_a = 0.02 * (N_P + N_B)
    sp_a = make_species("alpha", n_a, T_eV=0.0, mass_mode="real", role="energetic")
    bgs = [fs.BackgroundCollisionalSpecies(make_species("p", N_P, T_eV=300e3, mass_mode="real"), 25.15),
           fs.BackgroundCollisionalSpecies(make_species("B11", N_B, T_eV=300e3, mass_mode="real"), 24.53),
           fs.BackgroundCollisionalSpecies(make_species("e", N_P + 5 * N_B + 2 * n_a, T_eV=150e3, mass_mode="real"), 23.45)]
    return sp_a, bgs


def loss_boundary(E_MeV: np.ndarray, e_phi_MV: float, R: float = R_MIRROR) -> np.ndarray:
    """``mu_b(K)``: an alpha of energy ``K`` leaves if ``|mu| > mu_b``; 1 where nothing leaves."""
    u = np.minimum(2.0 * e_phi_MV / np.asarray(E_MeV, dtype=float), 1.0)
    return np.sqrt(1.0 - (1.0 - u) / R)


def plugged_falpha(e_phi_MV: float, *, R: float = R_MIRROR, tau_ash_s: float | None = None, inner: str = "closed",
                   n_x: int = 300, n_mu: int = 160, x_min: float | None = None, x_max: float = 1.45) -> dict:
    """Steady alpha distribution per alpha born per second, on ``x`` cells and ``mu`` cells in ``[0, 1]`` (even in mu)."""
    if inner not in ("closed", "absorbing"):
        raise ValueError(inner)
    if inner == "closed" and tau_ash_s is None and e_phi_MV > 0.0:
        raise ValueError("a closed plugged cell without a pump has no steady state")
    x_min = (0.02 if inner == "closed" else 0.25) if x_min is None else x_min
    sp_a, bgs = collision_partners()
    xf = np.linspace(x_min, x_max, n_x + 1)
    xc, V, sub, diag, sup = fs.build_chang_cooper_radial_matrix(xf, sp_a, T_REF_EV, bgs, zero_flux_inner=(inner == "closed"),
                                                                zero_flux_outer=True)
    _, _, nu = fs.rosenbluth_eq7_coeffs(xc, sp_a, T_REF_EV, bgs)
    E = T_REF_EV * 1e-6 * xc * xc
    S_raw = pb11_birth_spectrum(E, kind="flat_secondary") / xc
    S0 = S_raw / (2.0 * float(np.sum(V * S_raw)))             # one alpha per second over all pitch angles

    muf = np.linspace(0.0, 1.0, n_mu + 1)
    muc, dmu = 0.5 * (muf[1:] + muf[:-1]), 1.0 / n_mu
    mu_b = loss_boundary(E, e_phi_MV, R)
    active = muc[None, :] < mu_b[:, None]                     # (n_x, n_mu)
    w_up = (1.0 - muf[1:] ** 2) / dmu ** 2                    # to cell j + 1 (zero at mu = 1)
    w_dn = (1.0 - muf[:-1] ** 2) / dmu ** 2                   # to cell j - 1
    w_dn[0] = 0.0                                             # symmetry at mu = 0

    idx = np.arange(n_x * n_mu).reshape(n_x, n_mu)
    rows, cols, vals = [], [], []

    def add(r, c, v):
        rows.append(np.ravel(r)), cols.append(np.ravel(c)), vals.append(np.ravel(v))

    D = np.broadcast_to(diag[:, None], (n_x, n_mu)) - nu[:, None] * (w_up + w_dn)[None, :]
    if tau_ash_s is not None:
        D = D - 1.0 / tau_ash_s
    # the top active cell of a row with a loss cone: the boundary sits at mu_b, not at the next cell centre
    j_top = active.sum(axis=1) - 1
    has_cone = (j_top < n_mu - 1) & (j_top >= 0)
    d_b = np.clip(mu_b - muc[np.clip(j_top, 0, n_mu - 1)], 0.25 * dmu, 1.5 * dmu)
    edge_rate = np.where(has_cone, nu * (1.0 - muf[np.clip(j_top + 1, 0, n_mu)] ** 2) / (dmu * d_b), 0.0)   # 1/s, out of the top cell
    D = D.copy()
    ii = np.where(has_cone)[0]
    D[ii, j_top[ii]] += nu[ii] * w_up[j_top[ii]] - edge_rate[ii]
    add(idx, idx, D)
    add(idx[:-1, :], idx[1:, :], np.broadcast_to(sup[:, None], (n_x - 1, n_mu)))
    add(idx[1:, :], idx[:-1, :], np.broadcast_to(sub[:, None], (n_x - 1, n_mu)))
    add(idx[:, :-1], idx[:, 1:], nu[:, None] * w_up[None, :-1])
    add(idx[:, 1:], idx[:, :-1], nu[:, None] * w_dn[None, 1:])
    M = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n_x * n_mu,) * 2).tocsr()
    act = active.ravel()
    S = np.broadcast_to(S0[:, None], (n_x, n_mu)).ravel()
    f = np.zeros(n_x * n_mu)
    f[act] = spsolve((-M[act][:, act]).tocsc(), S[act])
    f = f.reshape(n_x, n_mu)

    w = np.broadcast_to(2.0 * V[:, None] * dmu, f.shape)       # weight of a cell (both signs of mu)
    out = {"prompt": float(np.sum((w * S0[:, None])[~active])),
           "pumped": float(np.sum(w * f)) / tau_ash_s if tau_ash_s is not None else 0.0,
           "loss_cone": float(np.sum(2.0 * V[ii] * dmu * edge_rate[ii] * f[ii, j_top[ii]]))}
    alpha_f = -sub * V[1:]                                     # flux through face i + 1/2 is alpha_f g_i + beta_f g_(i+1)
    up_lost = active[:-1, :] & ~active[1:, :]
    out["loss_cone"] += float(np.sum((2.0 * dmu * (-alpha_f)[:, None] * f[:-1, :])[up_lost]))
    if inner == "absorbing":
        A0, D0, _ = fs.rosenbluth_eq7_coeffs(np.array([xf[0]]), sp_a, T_REF_EV, bgs)
        out["thermalised"] = float(2.0 * dmu * (float(A0[0]) + float(D0[0]) / (xc[0] - xf[0])) * np.sum(f[0, :]))
    else:
        out["thermalised"] = 0.0
    tau = float(np.sum(w * f))
    held = np.broadcast_to((E <= 2.0 * e_phi_MV)[:, None], f.shape)
    return {"x": xc, "mu": muc, "f": f, "E_MeV": E, "V": V, "dmu": dmu, "mu_b": mu_b, "inner": inner, "v_ref": math.sqrt(2.0 * T_REF_EV * fs.E_CHARGE / sp_a.mass),
            "accounting": out, "accounted": float(sum(out.values())), "tau_res_s": tau,
            "mean_energy_MeV": float(np.sum(w * f * E[:, None])) / tau,
            "share_above_1MeV": float(np.sum((w * f)[E >= 1.0])) / tau,
            "share_below_the_barrier": float(np.sum((w * f)[held])) / tau}


def to_grid(sol: dict, n_perp: int = 200, n_par: int = 241) -> GyrotropicGrid:
    """The solution on the full sphere as the gyrotropic grid of the dispersion solvers."""
    mu = np.concatenate(([-1.0], -sol["mu"][::-1], sol["mu"], [1.0]))
    f = np.concatenate((sol["f"][:, -1:], sol["f"][:, ::-1], sol["f"], sol["f"][:, -1:]), axis=1)
    x = sol["x"]
    if sol["inner"] == "closed":                               # no hole at the origin
        x, f = np.concatenate(([0.0], x)), np.concatenate((f[:1, :], f), axis=0)
    return GyrotropicGrid.from_spherical_xm(x, mu, f, sol["v_ref"], n_perp=n_perp, n_par=n_par, label="plugged_cell")


def dispersion(grid: GyrotropicGrid, alpha_fraction: float):
    e = build_pb11_reactor_entries(nB_over_np=N_B / N_P, B0=B0, alpha_model="gaussian_ring", n_alpha_over_ni=alpha_fraction)
    entries = e[:-1] + [DispersionSpecies(e[-1].species, dist=grid)]
    em = ElectromagneticDispersion(entries, B0, electron_landau_mode="cutoff_c")
    return em, entries[0].species.omega_c(B0), entries[0].species.rho_t(B0)


def track(em, Om_p: float, rho_p: float, k0: float, w0: complex) -> dict:
    """The fastest root near ``(k0, w0)``, with ``k_perp`` re-optimised within 10%, as in check S1b."""
    found: dict = {}
    for kk in k0 * (1 + np.array([0.0, -0.02, 0.02, -0.04, 0.04, -0.07, 0.07, -0.10, 0.10])):
        seed = found[min(found, key=lambda q: abs(q - kk))] if found else w0
        try:
            r = em.solve_root(complex(seed.real, max(seed.imag, 1e-4)) * Om_p, kk / rho_p, K_PAR)
        except Exception:                                       # noqa: BLE001  (a failed Muller step is "not found")
            continue
        w = complex(r.omega) / Om_p
        if r.converged and abs(w - seed) < 0.03:
            found[float(kk)] = w
    kb = max(found, key=lambda q: found[q].imag) if found else None
    if kb is None or found[kb].imag < 1e-6:
        return {"unstable": False}
    return {"unstable": True, "k_perp_rho_p": kb, "omega_re_over_Omp": found[kb].real, "gamma_over_Omp": found[kb].imag}


def alpha_power(em, Om_p: float, rho_p: float, k: float, w_re: float) -> dict:
    """Signs of the work: ``P_s / 2 W_E`` in units of ``Om_p`` just above the real axis (negative: the species drives)."""
    pp = em.polarization_and_power(complex(w_re, 1e-4) * Om_p, k / rho_p, K_PAR)
    return {s: float(v) / Om_p for s, v in pp["P_over_2WE"].items()}


def run_ladder(label: str, inner: str, tau_ash_s: float | None, phis, grid_n=(200, 241), **kw) -> list[dict]:
    rows, seeds = [], {n: PUBLISHED[n] for n in PUBLISHED}
    last = dict(seeds)
    for phi in phis:
        sol = plugged_falpha(phi, tau_ash_s=tau_ash_s, inner=inner, **kw)
        frac = S_ALPHA * sol["tau_res_s"] / (N_P + N_B)
        row = {"model": label, "e_phi_c_MV": phi, "pump_time_s": tau_ash_s, "alpha_fraction_of_fuel_ions": frac,
               "residence_time_s": sol["tau_res_s"], "mean_energy_MeV": sol["mean_energy_MeV"],
               "share_above_1MeV": sol["share_above_1MeV"], "share_below_the_barrier": sol["share_below_the_barrier"],
               "accounting": sol["accounting"], "accounted": sol["accounted"], "modes": {}}
        if frac >= 0.2:
            row["note"] = "helium above 20% of the fuel ions: outside the dispersion model, not solved"
            rows.append(row)
            print(f"{label:22s} phi {phi:5.3f} MV: helium {100 * frac:.1f}% of the fuel ions, not solved")
            continue
        em, Om_p, rho_p = dispersion(to_grid(sol, *grid_n), frac)
        for n, (k0, w0) in seeds.items():
            m = track(em, Om_p, rho_p, k0, w0)
            if m["unstable"]:
                seeds[n] = last[n] = (m["k_perp_rho_p"], complex(m["omega_re_over_Omp"], m["gamma_over_Omp"]))
            m["work_at_the_last_root"] = alpha_power(em, Om_p, rho_p, last[n][0], last[n][1].real)
            row["modes"][str(n)] = m
        rows.append(row)
        g = "  ".join(f"n={n}: " + (f"{m['gamma_over_Omp']:.2e}" if m["unstable"] else f"stable (alpha work {m['work_at_the_last_root'].get('alpha', float('nan')):+.1e})")
                      for n, m in row["modes"].items())
        print(f"{label:22s} phi {phi:5.3f} MV: helium {100 * frac:5.2f}% of fuel ions, {100 * sol['share_above_1MeV']:3.0f}% above 1 MeV,"
              f" accounted {sol['accounted']:.6f};  {g}", flush=True)
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", type=Path, default=REPO / "findings" / "stage3a_plugged_drive.json")
    args = ap.parse_args()
    lower_priority("idle")
    t0 = time.perf_counter()

    sp_a, bgs = collision_partners()
    lib = fs.solve_mirror_falpha(R_MIRROR, sp_a, T_REF_EV, bgs, birth_kind="flat_secondary", n_modes=10, n_x=360)
    k0 = plugged_falpha(0.0, inner="absorbing", n_x=360, n_mu=240)
    kernel = {"library": {"prompt": lib.prompt_loss_fraction, "loss_cone": lib.gradual_loss_fraction + lib.unresolved_source_fraction,
                          "thermalised": lib.thermalized_fraction, "mean_energy_MeV": lib.mean_energy_MeV, "tau_res_s": 0.659},
              "grid": {**k0["accounting"], "mean_energy_MeV": k0["mean_energy_MeV"], "tau_res_s": k0["tau_res_s"], "accounted": k0["accounted"]}}
    print("Kernel at phi_c = 0, absorbing sink (Legendre modes | grid): "
          + ", ".join(f"{k} {kernel['library'][k]:.4f} | {kernel['grid'][k]:.4f}" for k in ("prompt", "loss_cone", "thermalised", "mean_energy_MeV", "tau_res_s")))

    out = {"metadata": {"script": "scripts/check_stage3a_plugged_drive.py", "B0_T": B0, "k_par_m": K_PAR, "mirror_ratio": R_MIRROR,
                        "alphas_born_m3_s": S_ALPHA, "published_roots_at_1p22_per_cent": {str(n): [k, w.real, w.imag] for n, (k, w) in PUBLISHED.items()},
                        "gamma_floor_over_Omp": GAMMA_FLOOR, "status": "PRELIMINARY: local, uniform plasma; prescribed potential; pump without energy or pitch selection"},
           "kernel_check": kernel, "ladders": {}}
    out["ladders"]["published model (absorbing at 0.18 MeV)"] = run_ladder("absorbing", "absorbing", None, PHI_LADDER_MV)
    out["ladders"]["closed, no pump, no plug"] = run_ladder("closed, no pump", "closed", None, (0.0,))
    for t in PUMP_TIMES_S:
        out["ladders"][f"closed, pump {t:g} s"] = run_ladder(f"closed, pump {t:g} s", "closed", t, PHI_LADDER_MV)
    conv = run_ladder("closed, pump 0.27 s *", "closed", 0.27, (0.0, 0.455), grid_n=(140, 181), n_x=200, n_mu=100)
    out["coarser_grid_check"] = conv
    out["metadata"]["elapsed_s"] = round(time.perf_counter() - t0, 1)
    tmp = args.out.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(out, indent=1), encoding="utf-8", newline="\n")
    tmp.replace(args.out)
    print(f"Saved {args.out} ({out['metadata']['elapsed_s']} s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
