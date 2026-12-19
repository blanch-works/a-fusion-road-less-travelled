"""Independent check of the many-pass test-particle kernel ``opentrap.multibounce`` (Fable).

Same physics, different numerics: adaptive 8th-order Runge-Kutta (DOP853) on the full Lorentz force in
the paraxial mirror, for the same ions, through several passes of the wave layer including the turning
points.  The energy after each pass is compared ion by ion with the Boris kernel at several time steps,
with and without the exact-rotation-angle correction.

Use a small amplitude: above the stochasticity threshold neighbouring orbits separate by a large factor
per pass and no two integrators agree ion by ion (only statistically).

    python scripts/check_multibounce_reference.py --case B5-L5 --a 0.015625 --passes 4 --steps 140 280 560
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time

import numpy as np
from scipy.integrate import solve_ivp

import opentrap.multibounce as mb
import opentrap.testparticle as tp
from opentrap.runctl import lower_priority


def reference_passes(case, E0, ens, z_cut, z_rec, n_pass, rtol, seg_Tp=25.0):
    """Kinetic energy [J] of every ion after each of ``n_pass`` passes, by DOP853."""
    sp = case.make_species()
    fr = mb.case_frequencies(case)
    q_m = sp.charge / sp.mass
    omega, T_p = fr["omega"], fr["T_p"]
    L, sigma, B0, k_perp = case.L, case.sigma_z, case.B0, case.k_perp
    th0 = ens["theta0"]
    n = len(th0)
    inv_L2 = 1.0 / L ** 2
    n_eval = [0]

    def rhs(t, s):
        n_eval[0] += 1
        x, y, z = s[:n], s[n:2 * n], s[2 * n:3 * n]
        vx, vy, vz = s[3 * n:4 * n], s[4 * n:5 * n], s[5 * n:]
        inside = np.abs(z) < z_cut
        psi = np.where(inside, np.exp(-z * z / (4.0 * sigma * sigma)), 0.0)
        ph = k_perp * x + th0 - omega * t
        Ex = E0 * psi * np.sin(ph)
        Ez = (E0 / k_perp) * (z / (2.0 * sigma * sigma)) * psi * np.cos(ph)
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
        return out

    state = np.concatenate([ens[k] for k in ("x", "y", "z", "vx", "vy", "vz")])
    atol = np.concatenate([np.full(3 * n, 1e-13), np.full(3 * n, 1e-7)])
    k_hist = np.full((n, n_pass + 1), np.nan)
    k_hist[:, 0] = 0.5 * sp.mass * (ens["vx"] ** 2 + ens["vy"] ** 2 + ens["vz"] ** 2)
    side = np.full(n, -1)
    count = np.zeros(n, dtype=int)
    t = 0.0
    seg = seg_Tp * T_p
    t_max = 1.5 * n_pass * math.pi * L / float(np.min(ens["v_perp0"]))
    while t < t_max and np.any(count < n_pass):
        sol = solve_ivp(rhs, (t, t + seg), state, method="DOP853", rtol=rtol, atol=atol)
        if not sol.success:
            raise RuntimeError(sol.message)
        state = sol.y[:, -1]
        t += seg
        z = state[2 * n:3 * n]
        K = 0.5 * sp.mass * (state[3 * n:4 * n] ** 2 + state[4 * n:5 * n] ** 2 + state[5 * n:] ** 2)
        now = np.where(z > z_rec, 1, np.where(z < -z_rec, -1, 0))
        hit = (now != 0) & (now != side) & (count < n_pass)      # outside the wave the energy is constant
        count[hit] += 1
        k_hist[hit, count[hit]] = K[hit]
        side[hit] = now[hit]
    return k_hist, count, n_eval[0], t / T_p


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", default="B5-L5")
    ap.add_argument("--a", type=float, default=1.0 / 64.0)
    ap.add_argument("--passes", type=int, default=4)
    ap.add_argument("--n-v", type=int, default=16)
    ap.add_argument("--n-ph", type=int, default=4)
    ap.add_argument("--steps", type=int, nargs="+", default=[140, 280, 560])
    ap.add_argument("--rtol", type=float, default=1e-11)
    ap.add_argument("--device", default="cpu")
    ap.add_argument("--json", default=None)
    args = ap.parse_args()
    lower_priority()

    case = tp.PART_B_CASES[args.case]
    z_cut = 7.0 * case.sigma_z
    z_rec = z_cut + 0.05 * case.sigma_z
    T_J = 1.602176634e-19 * case.T_eV
    ens = mb.build_bounce_ensemble(case, n_v=args.n_v, n_ph=args.n_ph, z_launch=z_rec, seed=4242)
    n = len(ens["x"])
    E0 = args.a * case.E0_sat
    print(f"case {case.name}, a = {args.a:g} (E0 = {E0:.3e} V/m), {n} ions, {args.passes} passes, DOP853 rtol {args.rtol:g}", flush=True)
    t0 = time.perf_counter()
    k_ref, count, n_eval, t_Tp = reference_passes(case, E0, ens, z_cut, z_rec, args.passes, args.rtol)
    print(f"reference: {n_eval} right-hand sides, {time.perf_counter() - t0:.0f} s, integrated {t_Tp:.0f} T_p; "
          f"all ions completed: {bool(np.all(count == args.passes))}", flush=True)
    d_ref = (k_ref[:, 1:] - k_ref[:, :1]) / T_J
    kick_rms = float(np.sqrt(np.nanmean(d_ref[:, 0] ** 2)))
    print(f"rms energy change after pass 1: {kick_rms:.3e} T; after pass {args.passes}: {float(np.sqrt(np.nanmean(d_ref[:, -1] ** 2))):.3e} T")
    out = {"case": case.name, "a": args.a, "n_ions": n, "passes": args.passes, "rtol": args.rtol,
           "rms_dK_ref_by_pass_over_T": np.sqrt(np.nanmean(d_ref ** 2, axis=0)).tolist(), "boris": []}
    print("exact angle  steps/T_p   rms difference to the reference after pass 1..M, as a fraction of the rms change after pass 1")
    for corr in (True, False):
        for steps in args.steps:
            r = mb.run_bounce(case, args.a, m_cross=args.passes, ensemble=ens, steps_per_Tp=steps, freq_corr=corr,
                              device=args.device)
            d = (r["k_hist"][:, 1:] - r["k_hist"][:, :1]) / T_J
            ok = (r["n_cross"] == args.passes) & (count == args.passes)
            err = np.sqrt(np.mean((d[ok] - d_ref[ok]) ** 2, axis=0)) / kick_rms
            out["boris"].append({"freq_corr": corr, "steps_per_Tp": steps, "n_common": int(ok.sum()),
                                 "rms_diff_by_pass_over_rms_kick1": err.tolist()})
            print(f"   {str(corr):<5s}      {steps:5d}      " + "  ".join(f"{e:9.2e}" for e in err), flush=True)
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump(out, fh, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
