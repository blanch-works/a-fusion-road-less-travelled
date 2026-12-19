"""Stage 3A' Task S3b, collision control: does weak scattering between passes erase the phase memory?

Below the stochasticity threshold a collisionless ion hands the single-pass energy back, because the
resonant phase at its next pass is a smooth function of its energy and pitch.  That phase advances by
thousands of radians per half bounce, so a turn of the velocity by ``~1e-4`` rad changes it by a radian.
This control repeats the many-pass run at the lowest amplitudes with the velocity turned by a random
angle of standard deviation ``sigma`` after every pass (``opentrap.multibounce``, member key ``scatter``).

Coulomb scattering during one half bounce gives ``sigma^2 = nu_perp tau`` with ``tau = pi L / v_perp``
and the NRL Plasma Formulary transverse diffusion rate of a test ion at ``v = sqrt(3 T / m)``,

    nu_perp = sum_b 2 [(1 - 1/(2 x)) psi(x) + psi'(x)] nu_0,   nu_0 = n_b q_a^2 q_b^2 lnLambda / (4 pi eps0^2 m_a^2 v^3),
    x = m_b v^2 / (2 T),  psi(x) = erf(sqrt x) - (2 / sqrt pi) sqrt(x) exp(-x),  psi' = (2 / sqrt pi) sqrt(x) exp(-x),

summed over protons and boron (electrons contribute under 1%); ``lnLambda = 20``.  The values are
printed and stored for comparison with the ``sigma`` scanned.

Usage:  python scripts/run_stage3a_multibounce_collisions.py [--device auto|cpu|cuda:0] [--quick]
"""
from __future__ import annotations

import argparse
import math
import os
import sys
import time
from pathlib import Path

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_var] = "1"

import numpy as np  # noqa: E402

import opentrap.multibounce as mb  # noqa: E402
from opentrap.runctl import PauseRequest, Phase, RunReporter, atomic_write_json, lower_priority  # noqa: E402
from opentrap.species import E_CHARGE, EPS0, ev_to_joule, make_species  # noqa: E402
from opentrap.testparticle import PART_B_CASES  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
CASE_ORDER = ("P7-L5", "B5-L5", "P7-L10", "B5-L10")
AMPS = (("1/128", 1 / 128), ("1/32", 1 / 32), ("1/16", 1 / 16))
SIGMAS = (0.0, 1e-5, 1e-4, 1e-3)
M_CROSS = 80
N_V = 64
N_PH = 16
SEED = 20261207
LN_LAMBDA = 20.0


def coulomb_turn_per_pass(case) -> dict[str, float]:
    """Standard deviation of the Coulomb deflection angle accumulated over one half bounce."""
    sp = case.make_species()
    T_J = ev_to_joule(case.T_eV)
    v = math.sqrt(3.0 * T_J / sp.mass)
    nu = 0.0
    for name, dens in (("p", 8.5e19), ("B11", 1.5e19)):
        fb = make_species(name, dens, T_eV=case.T_eV, mass_mode="real")
        x = fb.mass * v * v / (2.0 * T_J)
        dpsi = 2.0 / math.sqrt(math.pi) * math.sqrt(x) * math.exp(-x)
        psi = math.erf(math.sqrt(x)) - dpsi
        nu0 = dens * sp.charge ** 2 * fb.charge ** 2 * LN_LAMBDA / (4.0 * math.pi * EPS0 ** 2 * sp.mass ** 2 * v ** 3)
        nu += 2.0 * ((1.0 - 0.5 / x) * psi + dpsi) * nu0
    tau = math.pi * case.L / math.sqrt(2.0 * T_J / sp.mass)
    return {"nu_perp_per_s": nu, "half_bounce_s": tau, "sigma_rad": math.sqrt(nu * tau)}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=ROOT / "findings" / "stage3a_multibounce_collisions.json")
    ap.add_argument("--device", default="auto")
    ap.add_argument("--cases", nargs="+", choices=list(CASE_ORDER), default=list(CASE_ORDER))
    ap.add_argument("--quick", action="store_true", help="tiny smoke configuration")
    args = ap.parse_args()
    pause = PauseRequest(args.out.with_suffix(".pause"))
    if pause.requested():
        print(f"not starting: pause flag present ({pause.which()})", flush=True)
        return 3
    lower_priority()
    device = args.device if args.device != "auto" else ("cuda:0" if mb.cuda_available() else "cpu")
    m_cross, n_v = (4, 4) if args.quick else (M_CROSS, N_V)
    cases = [c for c in CASE_ORDER if c in args.cases]
    reporter = RunReporter(title="Stage 3A' S3b: do weak collisions erase the phase memory?", kind="generic",
                           resume_argv=[sys.executable, str(Path(__file__).resolve()), *sys.argv[1:]],
                           artifacts={"output": args.out}, uses_gpu=device.startswith("cuda"),
                           run_key=f"multibounce-collisions:{args.out.resolve()}", workers=1, workers_max=1)
    weights = [PART_B_CASES[c].L * mb.STEPS_PER_TP[PART_B_CASES[c].species_name] / PART_B_CASES[c].make_species().v_t for c in cases]
    reporter.plan([Phase("Collision control", keys=list(cases), weights=weights, weights_quality="prior")])
    out = {"task": "S3b collision control",
           "config": {"amps": [list(a) for a in AMPS], "sigmas_rad": list(SIGMAS), "m_cross": m_cross, "n_v": n_v,
                      "n_ph": N_PH, "seed": SEED, "device": device, "ln_lambda": LN_LAMBDA, "quick": bool(args.quick)},
           "cases": {}}
    try:
        for c in cases:
            case = PART_B_CASES[c]
            members = [{"a": a, "scatter": s, "n_v": n_v, "n_ph": N_PH, "seed": SEED, "label": f"a={frac} sigma={s:g}"}
                       for frac, a in AMPS for s in SIGMAS]
            reporter.unit_started("Collision control", c)
            t_last = [0.0]

            def progress(info, c=c):
                if pause.requested() or reporter.control().pause:
                    return False
                if time.monotonic() - t_last[0] > 2.0:
                    t_last[0] = time.monotonic()
                    reporter.set_activity(f"{c}: {info['frac']:.0%} of passes")
                return True

            t0 = time.perf_counter()
            res = mb.run_bounce_batch(case, members, m_cross=m_cross, device=device, progress=progress)
            wall = time.perf_counter() - t0
            if any(r["aborted"] for r in res):
                reporter.close(state="paused", message=f"Paused during {c}")
                print("PAUSED; re-run to start over (this control is short and keeps no checkpoint).", flush=True)
                return 3
            coul = coulomb_turn_per_pass(case)
            rows = []
            print(f"\n{c}: {wall:.0f} s; Coulomb turn per pass {coul['sigma_rad']:.2e} rad (nu_perp {coul['nu_perp_per_s']:.1f} /s)", flush=True)
            print("   a        sigma [rad]   rms kick/T    D(M)   +-     D_late  +-    turning point change (rms)", flush=True)
            for (frac, a), r in zip([(f, a) for f, a in AMPS for _ in SIGMAS], res):
                p = mb.persistence_statistics(r)
                done = r["n_cross"] >= m_cross
                drift = float(np.sqrt(np.mean((r["z_max"][done] / (r["pitch0"][done] * case.L) - 1.0) ** 2))) if done.any() else float("nan")
                rows.append({"label": r["label"], "a": a, "sigma_rad": r["scatter"], "frac_complete": float(np.mean(done)),
                             "z_turn_rel_change_rms": drift, **p})
                print(f"  {frac:<7s}  {r['scatter']:9.0e}    {p.get('rms_kick1_over_T', float('nan')):.3e}   {p.get('D_last', float('nan')):5.2f}  "
                      f"{p.get('D_last_se', float('nan')):4.2f}   {p.get('D_late', float('nan')):5.2f}  {p.get('D_late_se', float('nan')):4.2f}   {drift:.1e}", flush=True)
            out["cases"][c] = {"coulomb": coul, "wall_s": wall, "rows": rows}
            atomic_write_json(args.out, out)
            reporter.unit_done("Collision control", c, seconds=wall)
    except Exception as exc:
        reporter.close(state="failed", message=f"{type(exc).__name__}: {exc}")
        raise
    reporter.close(state="finished", message=f"Saved {args.out.name}")
    print(f"\nSaved {args.out}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
