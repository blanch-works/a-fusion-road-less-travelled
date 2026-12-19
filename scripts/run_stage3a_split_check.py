"""Direct check of the power split between two strong waves (S6a, Part F; Fable).

The branch-competition model (``model_stage3a_branch_competition.py``) says that at the amplitudes of the
steady state the n = 13 wave takes most of the alpha power and the n = 3 wave the rest.  Those shares come
from first-order kicks and the diffusion picture.  Here alphas are followed in both waves at once at such
amplitudes and the work done on each wave is read off directly:

    work on the second wave  = -W2          (accumulated by the kernel),
    work on the first wave   = -(dK - W2).

Two kernel launches, the second wave always n = 13, each wave on its own axial profile (``sigma_rel`` of the
kernel's second wave):

* ``F:n3``: first wave n = 3 at the amplitude of the model's nominal steady state, the same with a half-size
  time step (control), and a weaker n = 3 wave;
* ``F:n5``: first wave n = 5 (the boron branch) at the model's amplitude and at the amplitude of Part E.

The quasilinear prediction for the same members is made by ``predict_stage3a_alpha_channel.py``.

Raw files go next to the Part E files as ``F_<unit>__<label>.npz`` in the same format.  A unit whose files
exist is skipped, so a stopped run continues where it was.

Usage:  python scripts/run_stage3a_split_check.py [--device cuda:0] [--t-max-ms 2] [--a3 9 4.4] [--a5 1.5 6]
            [--a13 19]
"""
from __future__ import annotations

import argparse
import importlib.util
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

STEPS_PER_TP = 140
P_LOSS = 2.0
MEMBER = {"n_v": 512, "n_ph": 4, "p_max": 2.0, "p_loss": P_LOSS}
P_MIN = {"n3": 0.21}                       # the n = 3 layer is wider: see A_P_MIN in the alpha-channel driver


def _driver():
    spec = importlib.util.spec_from_file_location("drv_s6a", REPO / "scripts" / "run_stage3a_alpha_channel.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--device", default="cuda:0")
    ap.add_argument("--t-max-ms", type=float, default=2.0)
    ap.add_argument("--a3", type=float, nargs="+", default=[9.0, 4.4],
                    help="n = 3 amplitudes in units of 1e5 V/m (the first one also gets the half-step control)")
    ap.add_argument("--a5", type=float, nargs="+", default=[1.5, 6.0], help="n = 5 amplitudes in units of 1e5 V/m")
    ap.add_argument("--a13", type=float, default=19.0, help="n = 13 amplitude in units of 1e5 V/m")
    ap.add_argument("--raw-dir", type=Path, default=REPO / "findings_raw" / "stage3a_alpha_channel_raw")
    ap.add_argument("--n-v", type=int, default=MEMBER["n_v"])
    ap.add_argument("--seed", type=int, default=20261207)
    args = ap.parse_args()

    drv = _driver()
    mb, B = drv.mb, drv.BRANCHES_R5_L10
    drv.lower_priority("idle")
    args.raw_dir.mkdir(parents=True, exist_ok=True)
    second = "n13"
    for first, amps, with_control in (("n3", args.a3, True), ("n5", args.a5, False)):
        key = f"F:{first}"
        case = drv.branch_case(first, "alpha", E0_ref=drv.E0_REF)
        sw = {"domega_rel": B[second]["omega_over_Omp"] / B[first]["omega_over_Omp"] - 1.0,
              "k_rel": B[second]["k_perp_rho_p"] / B[first]["k_perp_rho_p"],
              "sigma_rel": B[second]["sigma_z"] / B[first]["sigma_z"], "phase": "random"}
        base = {**MEMBER, "n_v": args.n_v, "p_min": P_MIN.get(first, 0.2), "seed": args.seed, "a2": args.a13}
        members = []
        for j, a1 in enumerate(amps):
            tag = f"{first}a{a1:g}_{second}a{args.a13:g}"
            members.append({**base, "a": a1, "label": tag})
            if with_control and j == 0:
                members.append({**base, "a": a1, "label": tag + "_half", "steps_mult": 2, "n_v": max(args.n_v // 2, 1)})
        dt = mb.case_frequencies(case)["T_p"] / STEPS_PER_TP
        u = {"key": key, "part": "F", "branch": first, "species": "alpha", "members": members,
             "t_max": 1e-3 * args.t_max_ms,
             "batch": {"m_cross": 8192, "steps_per_Tp": STEPS_PER_TP, "z_cut_over_sigma": 7.0, "cap_factor": 50.0,
                       "second_wave": sw, "max_steps": int(round(1e-3 * args.t_max_ms / dt))}}
        files = [args.raw_dir / f for f in drv.unit_files(u)]
        if all(f.exists() for f in files):
            print(f"[{key}] already there, skipped", flush=True)
            continue
        t0, t_rep = time.perf_counter(), [time.monotonic()]

        def progress(info: dict, key: str = key) -> bool:
            if time.monotonic() - t_rep[0] >= 30.0:
                t_rep[0] = time.monotonic()
                print(f"  [{info['elapsed_s']:.0f} s] {key}: {info['n_active']} ions active, "
                      f"{info['steps_done'] / max(info['elapsed_s'], 1e-9):.3g} ion-steps/s", flush=True)
            return True

        results = mb.run_bounce_batch(case, members, device=args.device, progress=progress, **u["batch"])
        for r, f in zip(results, files):
            red = drv.reduce_result(r, u)
            red["second_branch"] = second
            drv.save_result(f, red)
            lost = int((r["lost"] >= 0).sum())
            capped = int(((r["lost"] < 0) & (r["n_cross"] >= u["batch"]["m_cross"])).sum())
            print(f"[{key}] {r['label']}: {r['n_particles']} ions, {lost} lost, {capped} out of passes", flush=True)
        print(f"[{key}] {time.perf_counter() - t0:.0f} s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
