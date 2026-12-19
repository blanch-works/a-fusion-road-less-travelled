"""Independent check of the S3 Part A (uniform field) test-particle integrator (Fable).

Same physical set-up, different numerics: the Lorentz-force equations are integrated with an
adaptive 8th-order Runge-Kutta method (DOP853) at tight tolerance, for exactly the same particles
(the velocity samples are passed to Neon's run so both codes start from the same ensemble; the
initial positions and gyrophases are built here from first principles, not taken from Neon's
helper).  If the Boris code, the wave field, the pulse envelope and the energy bookkeeping are
right, the energy change of every single particle agrees with the reference up to the Boris
time-step error.

Wave: phi = (E0/k_perp) A(t) cos(k_perp x + k_par z - omega t),  B = b B0 z_hat.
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


def envelope(t: float, t1: float, t2: float, t3: float) -> float:
    if t <= 0.0 or t >= t3:
        return 0.0
    if t < t1:
        return math.sin(0.5 * math.pi * t / t1) ** 2
    if t <= t2:
        return 1.0
    return math.sin(0.5 * math.pi * (t3 - t) / (t3 - t2)) ** 2


def reference_run(sp, B, omega, k_perp, k_par, E0, v_perp, v_par, n_phi, n_x, T_p,
                  rise=20.0, hold=100.0, fall=20.0, tail=5.0, rtol=1e-10):
    q_m = sp.charge / sp.mass
    Om = q_m * B
    n_v = len(v_perp)
    phi = 2.0 * math.pi * np.arange(n_phi) / n_phi
    xg = 2.0 * math.pi * np.arange(n_x) / (n_x * k_perp)
    # particle order (i_v, i_phi, i_x), C order: the same lattice as the code under test
    VP = np.repeat(v_perp, n_phi * n_x)
    VZ = np.repeat(v_par, n_phi * n_x)
    PH = np.tile(np.repeat(phi, n_x), n_v)
    XG = np.tile(xg, n_v * n_phi)
    vx0 = VP * np.cos(PH)
    vy0 = VP * np.sin(PH)
    # dv/dt = Om v x z_hat  =>  d(vy)/dt = -Om vx  =>  guiding centre  x_gc = x + vy/Om
    x0 = XG - vy0 / Om
    n = len(x0)
    y0 = np.concatenate([x0, np.zeros(n), vx0, vy0, VZ])
    t1, t2, t3 = rise * T_p, (rise + hold) * T_p, (rise + hold + fall) * T_p
    t_end = (rise + hold + fall + tail) * T_p
    kz_over_kx = k_par / k_perp
    n_eval = [0]

    def rhs(t, s):
        n_eval[0] += 1
        x, z, vx, vy, vz = s[:n], s[n:2 * n], s[2 * n:3 * n], s[3 * n:4 * n], s[4 * n:]
        A = envelope(t, t1, t2, t3)
        if A != 0.0:
            Ex = (E0 * A) * np.sin(k_perp * x + k_par * z - omega * t)     # E = -grad(phi)
        else:
            Ex = 0.0
        out = np.empty_like(s)
        out[:n] = vx
        out[n:2 * n] = vz
        out[2 * n:3 * n] = q_m * Ex + Om * vy
        out[3 * n:4 * n] = -Om * vx
        out[4 * n:] = q_m * Ex * kz_over_kx
        return out

    atol = np.concatenate([np.full(2 * n, 1e-13), np.full(3 * n, 1e-7)])
    # integrate piecewise so the solver never steps across a kink of the envelope
    state = y0
    t_prev = 0.0
    for t_stop in (t1, t2, t3, t_end):
        sol = solve_ivp(rhs, (t_prev, t_stop), state, method="DOP853", rtol=rtol, atol=atol)
        if not sol.success:
            raise RuntimeError(sol.message)
        state = sol.y[:, -1]
        t_prev = t_stop
    vxe, vye, vze = state[2 * n:3 * n], state[3 * n:4 * n], state[4 * n:]
    dK = 0.5 * sp.mass * ((vxe ** 2 + vye ** 2 + vze ** 2) - (vx0 ** 2 + vy0 ** 2 + VZ ** 2))
    return dK, n_eval[0]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", default="B5")
    ap.add_argument("--a", type=float, default=1.0, help="amplitude as a fraction of E0_sat")
    ap.add_argument("--b", default="res", help="'res' = exact second-order resonance, or a number")
    ap.add_argument("--n-v", type=int, default=32)
    ap.add_argument("--steps", type=int, nargs="+", default=[140, 280])
    ap.add_argument("--rtol", type=float, default=1e-10)
    ap.add_argument("--json", default=None)
    args = ap.parse_args()
    lower_priority()
    print("opentrap from", opentrap.__file__, flush=True)

    case = tp.PART_A_CASES[args.case]
    sp = case.make_species()
    sp_p = make_species("p", 8.5e19, T_eV=case.T_eV, mass_mode="real")
    Om_p = sp_p.omega_c(case.B0)
    T_p = 2.0 * math.pi / Om_p
    b = case.b_res() if args.b == "res" else float(args.b)
    omega = case.omega_over_Omp * Om_p
    E0 = args.a * case.E0_sat
    T_J = ev_to_joule(case.T_eV)
    n_phi = n_x = 8
    v_perp, v_par = tp.sample_velocities_maxwellian(args.n_v, sp.v_t, seed=12345)
    print(f"case {case.name}: species {case.species_name}, omega/Om_p={case.omega_over_Omp}, b={b:.6f}, "
          f"2*omega/(j*Om_s)={2 * omega / (case.j_res * sp.omega_c(b * case.B0)):.6f}, E0={E0:.3e} V/m, "
          f"k_perp*rho_t={case.k_perp * sp.v_t / sp.omega_c(b * case.B0):.3f}, particles={args.n_v * 64}", flush=True)

    t0 = time.perf_counter()
    dK_ref, n_eval = reference_run(sp, b * case.B0, omega, case.k_perp, case.k_par, E0, v_perp, v_par,
                                   n_phi, n_x, T_p, rtol=args.rtol)
    t_ref = time.perf_counter() - t0
    R_ref = float(np.mean(dK_ref) / (1.5 * T_J))
    # self-check of the reference: a looser tolerance must give the same answer
    dK_loose, _ = reference_run(sp, b * case.B0, omega, case.k_perp, case.k_par, E0, v_perp, v_par,
                                n_phi, n_x, T_p, rtol=args.rtol * 100.0)
    ref_self = float(np.max(np.abs(dK_ref - dK_loose)) / (1.5 * T_J))
    print(f"reference (DOP853 rtol={args.rtol:g}): R_end={R_ref:+.6e}  [{n_eval} RHS evaluations, {t_ref:.0f} s]; "
          f"max per-particle change when the tolerance is loosened 100x: {ref_self:.2e} (units of 1.5 T)", flush=True)

    out = {"case": case.name, "a": args.a, "b": b, "n_v": args.n_v, "R_ref": R_ref, "ref_self_check": ref_self,
           "rms_dK_ref_over_1p5T": float(np.sqrt(np.mean(dK_ref ** 2)) / (1.5 * T_J)), "boris": {}}
    print(f"spread of single-particle energy changes (rms): {out['rms_dK_ref_over_1p5T']:.3e} (units of 1.5 T)")
    for steps in args.steps:
        t0 = time.perf_counter()
        res = tp.run_part_a(sp, B0=case.B0, b_factor=b, omega=omega, k_perp=case.k_perp, k_par=case.k_par, E0=E0,
                            steps_per_Tp=steps, n_phi=n_phi, n_x=n_x, v_perp_custom=v_perp, v_par_custom=v_par,
                            return_particles=True)
        dK_b = 0.5 * sp.mass * ((res["vx_end"] ** 2 + res["vy_end"] ** 2 + res["vz_end"] ** 2)
                                - (res["vx0"] ** 2 + res["vy0"] ** 2 + res["vz0"] ** 2))
        d = (dK_b - dK_ref) / (1.5 * T_J)
        rec = {"R_end": res["R_end"], "R_end_minus_ref": res["R_end"] - R_ref,
               "rel_err_R_end": (res["R_end"] - R_ref) / abs(R_ref) if R_ref != 0 else float("nan"),
               "max_particle_diff": float(np.max(np.abs(d))), "rms_particle_diff": float(np.sqrt(np.mean(d ** 2))),
               "seconds": time.perf_counter() - t0}
        out["boris"][str(steps)] = rec
        print(f"Neon Boris, {steps:4d} steps per T_p: R_end={res['R_end']:+.6e}  rel. error of the mean {rec['rel_err_R_end']:+.3%}  "
              f"per-particle difference: max {rec['max_particle_diff']:.2e}, rms {rec['rms_particle_diff']:.2e} (units of 1.5 T)", flush=True)
    ks = sorted(out["boris"], key=int)
    if len(ks) >= 2:
        r = out["boris"][ks[0]]["rms_particle_diff"] / max(out["boris"][ks[-1]]["rms_particle_diff"], 1e-300)
        print(f"rms per-particle error ratio {ks[0]} -> {ks[-1]} steps: {r:.2f} (second-order scheme: {(int(ks[-1]) / int(ks[0])) ** 2:.0f})")
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump(out, fh, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
