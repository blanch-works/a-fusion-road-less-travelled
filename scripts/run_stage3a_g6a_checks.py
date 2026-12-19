"""Stage 3A' gate G6a, cheap linear checks S1 and S2 (Council 5, 2026-12-06).

S1   Alpha inventory implied by the fusion source.  The mirror slowing-down solution of
     ``opentrap.falpha_semi`` is linear in the birth rate, so the steady-state number of confined
     energetic alphas per (alpha born per second) is a residence time ``tau_res``; the
     source-consistent density is ``n_alpha = S_alpha * tau_res`` with ``S_alpha = 3 n_p n_B <sigma v>``.
S1b  Full-EM growth rate of the main modes against the alpha fraction (2 % assumed so far), with a
     local re-optimisation of ``k_perp`` at every step.
S2   Alpha grad-B drift (digest check N-2) for the mirror slowing-down distributions:
     ``omega - n Om_alpha -> omega - n Om_alpha - k_perp w^2 / (2 Om_alpha L_B)``, both signs of
     ``L_B`` (both azimuthal directions), ES + N3 solver (the EM kernel has no ``L_B_grad``).

Everything here is one process and takes about half a minute; it lowers its own priority.
Output: ``findings/stage3a_g6a_checks.json``.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from opentrap import falpha_semi as fs  # noqa: E402
from opentrap.disp_em import ElectromagneticDispersion  # noqa: E402
from opentrap.disp_es import ElectrostaticDispersion  # noqa: E402
from opentrap.dist import pb11_birth_spectrum  # noqa: E402
from opentrap.runctl import lower_priority  # noqa: E402
from opentrap.scan import build_pb11_reactor_entries  # noqa: E402
from opentrap.species import make_species  # noqa: E402

B0, K_PAR = 10.0, 0.3
N_P, N_B = 8.5e19, 1.5e19                       # reference plasma, fuel ions 1.0e20 m^-3
E_FUSION_EV = 8.68e6
P_F_OCHS_W_M3 = 0.86e6                          # Ochs (2022) Fig. 3: 300 keV, 15 % boron, n_i = 1e20 m^-3
E_CHARGE = 1.602176634e-19


def residence_time(R: float, *, n_x: int = 180, n_modes: int = 6, x_min: float = 0.25, x_max: float = 1.45) -> dict:
    """Confined energetic alphas per unit birth rate [s], from the same operator as ``solve_mirror_falpha``."""
    T_a_eV = 2.9e6
    n_a = 0.02 * (N_P + N_B)
    sp_a = make_species("alpha", n_a, T_eV=0.0, mass_mode="real", role="energetic")
    bgs = [
        fs.BackgroundCollisionalSpecies(make_species("p", N_P, T_eV=300e3, mass_mode="real"), 25.15),
        fs.BackgroundCollisionalSpecies(make_species("B11", N_B, T_eV=300e3, mass_mode="real"), 24.53),
        fs.BackgroundCollisionalSpecies(make_species("e", N_P + 5 * N_B + 2 * n_a, T_eV=150e3, mass_mode="real"), 23.45),
    ]
    eig = fs.solve_dirichlet_legendre(R, n_modes=n_modes, n_basis=max(48, 4 * n_modes))
    x_faces = np.linspace(x_min, x_max, n_x + 1)
    xc, V, sub, diag, sup = fs.build_chang_cooper_radial_matrix(
        x_faces, sp_a, T_a_eV, bgs, zero_flux_inner=False, zero_flux_outer=True
    )
    _, _, nu_mu = fs.rosenbluth_eq7_coeffs(xc, sp_a, T_a_eV, bgs)
    E_MeV = T_a_eV * 1e-6 * xc * xc
    S_raw = pb11_birth_spectrum(E_MeV, kind="flat_secondary") / xc
    S_0 = S_raw / (2.0 * float(np.sum(V * S_raw)))            # one alpha per second over all pitch angles
    n_x_density = np.zeros_like(xc)
    gradual = 0.0
    for k in range(n_modes):
        sink = eig.eigenvalues[k] * nu_mu
        g = fs.solve_tridiag_steady(sub, diag, sup, sink, S_0 * eig.mode_integrals[k])
        n_x_density += eig.mode_integrals[k] * g                # integrated over pitch
        gradual += eig.mode_integrals[k] * float(np.sum(V * sink * g))
    tau = float(np.sum(V * n_x_density))
    # cross-check against the library solution that the dispersion work uses
    lib = fs.solve_mirror_falpha(R, sp_a, T_a_eV, bgs, birth_kind="flat_secondary", n_modes=n_modes, n_x=n_x, x_min=x_min, x_max=x_max)
    assert abs(lib.gradual_loss_fraction - gradual) < 1e-12 and abs(lib.prompt_loss_fraction - (1 - eig.mu_b)) < 1e-12
    mean_E = float(np.sum(V * n_x_density * E_MeV)) / tau
    assert abs(mean_E - lib.mean_energy_MeV) < 2e-3 * mean_E
    above = lambda e: float(np.sum((V * n_x_density)[E_MeV >= e]))  # noqa: E731
    return {
        "mirror_R": R, "n_x": n_x, "n_modes": n_modes, "E_min_MeV": T_a_eV * 1e-6 * x_min**2,
        "prompt_loss_fraction": 1 - eig.mu_b, "gradual_loss_fraction": gradual,
        "thermalised_fraction": lib.thermalized_fraction, "unresolved_source_fraction": lib.unresolved_source_fraction,
        "tau_res_s": tau, "tau_res_above_1MeV_s": above(1.0), "tau_res_above_2MeV_s": above(2.0), "mean_energy_MeV": mean_E,
    }


def part_s1() -> dict:
    sigma_v = P_F_OCHS_W_M3 / (E_FUSION_EV * E_CHARGE) / (N_P * N_B)
    S_alpha = 3.0 * N_P * N_B * sigma_v
    out = {"sigma_v_m3_s": sigma_v, "S_alpha_m3_s": S_alpha, "fuel_ion_density_m3": N_P + N_B, "rows": []}
    print(f"S1  <sigma v> = {sigma_v:.3e} m^3/s, S_alpha = {S_alpha:.3e} m^-3 s^-1")
    for R in (2.0, 5.0):
        for n_x, n_modes, x_min in ((180, 6, 0.25), (360, 10, 0.25), (180, 6, 0.40)):
            r = residence_time(R, n_x=n_x, n_modes=n_modes, x_min=x_min)
            r["n_alpha_m3"] = S_alpha * r["tau_res_s"]
            r["alpha_fraction_of_fuel_ions"] = r["n_alpha_m3"] / (N_P + N_B)
            out["rows"].append(r)
            print(f"    R={R:.0f} n_x={n_x} modes={n_modes} E_min={r['E_min_MeV']:.2f} MeV: prompt {r['prompt_loss_fraction']:.3f}, "
                  f"gradual {r['gradual_loss_fraction']:.3f}, thermalised {r['thermalised_fraction']:.3f}; tau_res {r['tau_res_s']:.3f} s; "
                  f"n_alpha {r['n_alpha_m3']:.2e} = {100 * r['alpha_fraction_of_fuel_ions']:.2f} % of fuel ions")
    return out


EM_MODES = {  # mirror ratio: [(harmonic, k_perp rho_p, seed omega / Om_p)], from findings/stage3a_root_inventory.json and stage2a
    2.0: [(7, 3.485, 3.5160 + 0.01402j), (13, 7.677, 6.5434 + 0.01295j), (11, 5.243, 5.5376 + 0.01084j),
          (5, 2.439, 2.5302 + 0.00979j), (5, 4.491, 2.5185 + 0.00814j), (3, 4.940, 1.5106 + 0.00295j)],
    5.0: [(13, 7.88, 6.5500 + 0.0106j), (5, 4.51, 2.5190 + 0.0103j), (3, 4.91, 1.5110 + 0.0043j),
          (8, 9.504, 4.0290 + 0.0020j), (6, 11.172, 3.0220 + 0.0014j)],
}


def part_s1b(fractions: list[float]) -> dict:
    out: dict = {}
    for R, modes in EM_MODES.items():
        track: dict = {i: (m[1], m[2]) for i, m in enumerate(modes)}
        for frac in fractions:
            ent = build_pb11_reactor_entries(nB_over_np=0.176, B0=B0, alpha_model="mirror_falpha", birth_kind="flat_secondary",
                                             mirror_R=R, n_alpha_over_ni=frac)
            em = ElectromagneticDispersion(ent, B0, electron_landau_mode="cutoff_c")
            Om_p, rho_p = ent[0].species.omega_c(B0), ent[0].species.rho_t(B0)
            for i, (n, k0, _) in enumerate(modes):
                key = f"R{R:.0f}_n{n}_k{k0:.2f}"
                if track[i] is None:
                    out[key].append({"alpha_fraction": frac, "unstable": False})
                    continue
                k_c, w_c = track[i]
                found: dict = {}
                for kk in k_c * (1 + np.array([0.0, -0.02, 0.02, -0.04, 0.04, -0.07, 0.07, -0.10, 0.10])):
                    seed = found[min(found, key=lambda q: abs(q - kk))] if found else w_c
                    r = em.solve_root(complex(seed.real, max(seed.imag, 1e-4)) * Om_p, kk / rho_p, K_PAR)
                    w = complex(r.omega) / Om_p
                    if r.converged and abs(w - seed) < 0.03:
                        found[float(kk)] = w
                kb = max(found, key=lambda q: found[q].imag) if found else None
                if kb is None or found[kb].imag < 1e-6:
                    track[i] = None
                    out.setdefault(key, []).append({"alpha_fraction": frac, "unstable": False})
                    print(f"S1b {key:15s} alpha {100 * frac:5.2f} %: stable")
                    continue
                track[i] = (kb, found[kb])
                out.setdefault(key, []).append({"alpha_fraction": frac, "unstable": True, "k_perp_rho_p": kb,
                                                "omega_re_over_Omp": found[kb].real, "gamma_over_Omp": found[kb].imag})
                print(f"S1b {key:15s} alpha {100 * frac:5.2f} %: k {kb:6.3f}  omega {found[kb].real:.4f}  gamma {found[kb].imag:.3e}")
    return out


ES_MODES = [  # (label, mirror ratio, harmonic, k_perp rho_p of the ES + N3 optimum, seed)
    ("R2_n7", 2.0, 7, 2.92, 3.517 + 0.0115j), ("R5_n5", 5.0, 5, 4.44, 2.518 + 0.0104j), ("R5_n3", 5.0, 3, 4.91, 1.511 + 0.0043j),
    ("R5_n13", 5.0, 13, 7.94, 6.550 + 0.0106j), ("R2_n5", 2.0, 5, 2.45, 2.530 + 0.0098j), ("R2_n11", 2.0, 11, 5.24, 5.538 + 0.0108j),
]
INV_L_B = [0.0, 0.025, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.4]     # 1/m: L_B = inf, 40, 20, 13.3, 10, 6.7, 5, 3.3, 2.5 m


def part_s2() -> dict:
    out: dict = {}
    for label, R, n, kr, seed in ES_MODES:
        rows = []
        for sign in (+1, -1):
            w = seed
            for inv in INV_L_B:
                if inv == 0.0 and sign < 0:
                    continue
                L = None if inv == 0.0 else sign / inv
                ent = build_pb11_reactor_entries(nB_over_np=0.176, B0=B0, alpha_model="mirror_falpha", birth_kind="flat_secondary",
                                                 mirror_R=R, L_B_grad=L)
                es = ElectrostaticDispersion(ent, B0, electron_landau_mode="cutoff_c", include_finite_beta_e=True)
                Om_p, rho_p = ent[0].species.omega_c(B0), ent[0].species.rho_t(B0)
                r = es.solve_root(w * Om_p, kr / rho_p, K_PAR, rel_tol=1e-11, max_iter=80)
                wr = complex(r.omega) / Om_p
                ok = bool(r.converged) and abs(wr - w) < 0.05
                rows.append({"L_B_m": L, "converged": ok, "omega_re_over_Omp": wr.real if ok else None, "gamma_over_Omp": wr.imag if ok else None})
                if ok:
                    w = complex(wr.real, max(wr.imag, 2e-4))
        g0 = rows[0]["gamma_over_Omp"]
        gs = [r["gamma_over_Omp"] for r in rows if r["converged"]]
        out[label] = {"mirror_R": R, "harmonic_n": n, "k_perp_rho_p": kr, "gamma_uniform": g0,
                      "gamma_min_over_uniform": min(gs) / g0, "gamma_max_over_uniform": max(gs) / g0,
                      "all_converged": all(r["converged"] for r in rows), "rows": rows}
        print(f"S2  {label:7s} k {kr:5.2f}: gamma {g0:.3e} uniform; with |L_B| from 40 to 2.5 m, both signs: "
              f"{min(gs) / g0:.2f} to {max(gs) / g0:.2f} of that; all converged: {out[label]['all_converged']}")
    return out


def main() -> int:
    lower_priority("idle")
    t0 = time.perf_counter()
    s1 = part_s1()
    f2 = next(r for r in s1["rows"] if r["mirror_R"] == 2.0)["alpha_fraction_of_fuel_ions"]
    f5 = next(r for r in s1["rows"] if r["mirror_R"] == 5.0)["alpha_fraction_of_fuel_ions"]
    fractions = sorted({0.02, 0.015, 0.01, 0.005, round(f2, 4), round(f5, 4)}, reverse=True)
    out = {
        "metadata": {"description": "Gate G6a cheap linear checks S1 (alpha inventory from the source), S1b (growth against alpha fraction), S2 (alpha grad-B drift)",
                     "B0_T": B0, "k_par_m": K_PAR, "n_p_m3": N_P, "n_B_m3": N_B},
        "S1_inventory": s1,
        "S1b_growth_vs_alpha_fraction": {"fractions": fractions, "source_consistent_fraction": {"R2": f2, "R5": f5}, "modes": part_s1b(fractions)},
        "S2_gradB_drift": part_s2(),
    }
    out["metadata"]["elapsed_s"] = round(time.perf_counter() - t0, 1)
    path = ROOT / "findings" / "stage3a_g6a_checks.json"
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(out, indent=1), encoding="utf-8", newline="\n")
    tmp.replace(path)
    print(f"saved {path} in {out['metadata']['elapsed_s']} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
