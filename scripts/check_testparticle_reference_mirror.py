"""Independent check of the S3 Part B (mirror, single crossing) test-particle integrator (Fable).

Same physics, different numerics: adaptive 8th-order Runge-Kutta (DOP853) on the full Lorentz force
in the paraxial mirror field, for the same particles.  Launch conditions are built here from first
principles.  A particle is frozen once it leaves |z| <= z_s, which is how "single crossing" is
defined in the code under test.

Field:  B = B0 * (-x z / L^2, -y z / L^2, 1 + z^2 / L^2)
Wave:   phi = (E0 / k_perp) psi(z) cos(k_perp x + theta0 - omega t),  psi = exp(-z^2 / (4 sigma_z^2))
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time

import numpy as np
from scipy.integrate import solve_ivp

import opentrap
import opentrap.testparticle as tp
from opentrap.runctl import lower_priority
from opentrap.species import ev_to_joule, make_species


def launch(v_perp, v_par, sp, B0, L, z0, n_phi, n_x):
    n_v = len(v_perp)
    phi = 2.0 * math.pi * np.arange(n_phi) / n_phi
    th = 2.0 * math.pi * np.arange(n_x) / n_x
    VP = np.repeat(v_perp, n_phi * n_x)
    VZ = np.repeat(v_par, n_phi * n_x)
    PH = np.tile(np.repeat(phi, n_x), n_v)
    TH = np.tile(th, n_v * n_phi)
    Om = sp.charge * B0 * (1.0 + (z0 / L) ** 2) / sp.mass
    rho = VP / Om
    # guiding centre on the axis; dv/dt = Om v x b  =>  r - r_gc = (-vy, vx) / Om
    x = -rho * np.sin(PH)
    y = rho * np.cos(PH)
    z = np.full_like(x, z0)
    Bx, By, Bz = -B0 * x * z / L ** 2, -B0 * y * z / L ** 2, B0 * (1.0 + z ** 2 / L ** 2)
    Bm = np.sqrt(Bx ** 2 + By ** 2 + Bz ** 2)
    vx = VP * np.cos(PH) + VZ * Bx / Bm
    vy = VP * np.sin(PH) + VZ * By / Bm
    vz = VZ * Bz / Bm
    return x, y, z, vx, vy, vz, TH


def reference_run(sp, B0, L, sigma, omega, k_perp, E0, z_s, t_cap, state0, theta0, T_p, rtol):
    q_m = sp.charge / sp.mass
    n = len(theta0)
    inv_L2 = 1.0 / L ** 2
    n_eval = [0]

    def rhs(t, s):
        n_eval[0] += 1
        x, y, z = s[:n], s[n:2 * n], s[2 * n:3 * n]
        vx, vy, vz = s[3 * n:4 * n], s[4 * n:5 * n], s[5 * n:]
        inside = np.abs(z) <= z_s
        psi = np.exp(-z * z / (4.0 * sigma * sigma))
        ph = k_perp * x + theta0 - omega * t
        Ex = E0 * psi * np.sin(ph)                                   # -d(phi)/dx
        Ez = (E0 / k_perp) * (z / (2.0 * sigma * sigma)) * psi * np.cos(ph)   # -d(phi)/dz
        Bx = -B0 * x * z * inv_L2
        By = -B0 * y * z * inv_L2
        Bz = B0 * (1.0 + z * z * inv_L2)
        out = np.empty_like(s)
        out[:n] = vx
        out[n:2 * n] = vy
        out[2 * n:3 * n] = vz
        out[3 * n:4 * n] = q_m * (Ex + vy * Bz - vz * By)
        out[4 * n:5 * n] = q_m * (vz * Bx - vx * Bz)
        out[5 * n:] = q_m * (Ez + vx * By - vy * Bx)
        out.reshape(6, n)[:, ~inside] = 0.0                           # frozen after leaving the wave region
        return out

    atol = np.concatenate([np.full(3 * n, 1e-12), np.full(3 * n, 1e-6)])
    state = state0.copy()
    t = 0.0
    seg = 25.0 * T_p
    while t < t_cap:
        t_next = min(t + seg, t_cap)
        sol = solve_ivp(rhs, (t, t_next), state, method="DOP853", rtol=rtol, atol=atol)
        if not sol.success:
            raise RuntimeError(sol.message)
        state = sol.y[:, -1]
        t = t_next
        if np.all(np.abs(state[2 * n:3 * n]) > z_s):
            break
    return state, n_eval[0], t


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", default="B5-L5")
    ap.add_argument("--a", type=float, default=1.0)
    ap.add_argument("--n-v", type=int, default=16)
    ap.add_argument("--steps", type=int, nargs="+", default=[140, 280])
    ap.add_argument("--zs", type=float, default=5.0, help="z_s in units of sigma_z")
    ap.add_argument("--rtol", type=float, default=1e-10)
    ap.add_argument("--json", default=None)
    args = ap.parse_args()
    lower_priority()
    print("opentrap from", opentrap.__file__, flush=True)

    case = tp.PART_B_CASES[args.case]
    sp = case.make_species()
    sp_p = make_species("p", 8.5e19, T_eV=case.T_eV, mass_mode="real")
    Om_p = sp_p.omega_c(case.B0)
    T_p = 2.0 * math.pi / Om_p
    omega = case.omega_over_Omp * Om_p
    E0 = args.a * case.E0_sat
    T_J = ev_to_joule(case.T_eV)
    z_s = args.zs * case.sigma_z
    t_cap = 20.0 * z_s / sp.v_t
    n_phi = n_x = 8
    v_perp, v_par = tp.sample_velocities_maxwellian(args.n_v, sp.v_t, seed=12345, flux_weighted=True)
    x, y, z, vx, vy, vz, th0 = launch(v_perp, v_par, sp, case.B0, case.L, -z_s, n_phi, n_x)
    n = len(x)
    K0 = 0.5 * sp.mass * (vx ** 2 + vy ** 2 + vz ** 2)
    print(f"case {case.name}: {case.species_name}, L={case.L} m, sigma_z={case.sigma_z} m, z_s={z_s:.3f} m, E0={E0:.2e} V/m, "
          f"particles={n}, time cap {t_cap / T_p:.0f} T_p", flush=True)

    t0 = time.perf_counter()
    s_ref, n_eval, t_reached = reference_run(sp, case.B0, case.L, case.sigma_z, omega, case.k_perp, E0, z_s, t_cap,
                                             np.concatenate([x, y, z, vx, vy, vz]), th0, T_p, args.rtol)
    zr = s_ref[2 * n:3 * n]
    K_ref = 0.5 * sp.mass * (s_ref[3 * n:4 * n] ** 2 + s_ref[4 * n:5 * n] ** 2 + s_ref[5 * n:] ** 2)
    out_ref = np.abs(zr) > z_s
    st_ref = np.where(zr > z_s, 1, np.where(zr < -z_s, 2, 0))
    dK_ref = (K_ref - K0) / T_J
    print(f"reference (DOP853 rtol={args.rtol:g}): {n_eval} RHS evaluations, {time.perf_counter() - t0:.0f} s, integrated to "
          f"{t_reached / T_p:.0f} T_p; transmitted {np.mean(st_ref == 1):.4f}, reflected {np.mean(st_ref == 2):.4f}, "
          f"still inside {np.mean(st_ref == 0):.4f}; mean dK/T over exited = {np.mean(dK_ref[out_ref]):+.6e}", flush=True)

    out = {"case": case.name, "a": args.a, "n_v": args.n_v, "zs_over_sigma": args.zs,
           "ref_mean_dK_over_T": float(np.mean(dK_ref[out_ref])), "ref_frac": [float(np.mean(st_ref == k)) for k in (0, 1, 2)],
           "rms_dK_ref_over_T": float(np.sqrt(np.mean(dK_ref[out_ref] ** 2))), "boris": {}}
    for steps in args.steps:
        t0 = time.perf_counter()
        res = tp.run_part_b(sp, B0=case.B0, L=case.L, sigma_z=case.sigma_z, omega=omega, k_perp=case.k_perp, E0=E0,
                            z_s_over_sigma=args.zs, steps_per_Tp=steps, n_phi=n_phi, n_x=n_x,
                            v_perp_custom=v_perp, v_par_custom=v_par, track_max_z=True)
        dK_b = (res["K_end"] - res["K0"]) / T_J
        both = out_ref & (res["status"] != 0)
        same_fate = float(np.mean(res["status"][both] == st_ref[both]))
        d = dK_b[both] - dK_ref[both]
        k0_diff = float(np.max(np.abs(res["K0"] - K0) / K0))
        m_ref = float(np.mean(dK_ref[both]))
        m_b = float(np.mean(dK_b[both]))
        rec = {"mean_dK_over_T_code": res["mean_dK_over_T"], "mean_on_common": m_b, "ref_mean_on_common": m_ref,
               "rel_err_mean": (m_b - m_ref) / abs(m_ref) if m_ref != 0 else float("nan"),
               "max_particle_diff": float(np.max(np.abs(d))), "rms_particle_diff": float(np.sqrt(np.mean(d ** 2))),
               "same_fate_fraction": same_fate, "n_common": int(np.sum(both)), "launch_K0_max_rel_diff": k0_diff,
               "frac": [res["frac_capped"], res["frac_transmitted"], res["frac_reflected"]],
               "seconds": time.perf_counter() - t0}
        out["boris"][str(steps)] = rec
        print(f"Neon Boris, {steps:4d} steps per T_p: mean dK/T = {m_b:+.6e} vs reference {m_ref:+.6e} on the {rec['n_common']} common particles "
              f"(rel. error {rec['rel_err_mean']:+.3%}); per-particle difference: max {rec['max_particle_diff']:.2e}, rms {rec['rms_particle_diff']:.2e} (units of T); "
              f"same exit side: {same_fate:.4f}; launch energies agree to {k0_diff:.1e}", flush=True)
    ks = sorted(out["boris"], key=int)
    if len(ks) >= 2:
        r = out["boris"][ks[0]]["rms_particle_diff"] / max(out["boris"][ks[-1]]["rms_particle_diff"], 1e-300)
        print(f"rms per-particle error ratio {ks[0]} -> {ks[-1]} steps: {r:.2f} (second-order scheme: {(int(ks[-1]) / int(ks[0])) ** 2:.0f})")
    print(f"spread of single-particle energy changes (rms): {out['rms_dK_ref_over_T']:.3e} T")
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump(out, fh, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
