"""Stage 3A' Task S3b, two-mode control: do waves that share the power heat the ions less than one wave?

The ion heating is second order in the wave amplitude (resonance ``2 omega = j Omega_s``), so a single
wave of amplitude ``a`` gives a kick variance ``~ a^4``.  If the same power ``a^2`` is shared by two waves
of amplitude ``a / sqrt 2`` and each acted alone, the variance would drop to ``2 (a^4 / 4) = a^4 / 2``:
the ``1 / N`` multi-mode penalty assumed so far.  But the two waves also beat at ``omega_1 + omega_2``,
which is resonant at nearly the same place, with drive amplitude ``2 a_1 a_2 = a^2``.  For independent
phases the three contributions add in variance:

    Var(two) = Var(omega_1; a) / 4 + Var(omega_2; a) / 4 + Var((omega_1 + omega_2) / 2; a),

that is ``1.5 a^4`` when the three resonances are equally strong, and for ``N`` equal waves
``(2 - 1/N) a^4``.  This script measures ``Var(two)`` and the three single-wave terms with the same ions
(``opentrap.multibounce``, member key ``a2``) for several frequency separations and two wavenumber ratios.

``--part many`` repeats the many-pass test at low amplitude with one wave and with two (does the second
wave remove the phase memory that hands the energy back below the stochasticity threshold?) and adds
the result to the output file of the single-pass part.  Its one-wave members, at five amplitudes, are
also the control of the main campaign after the code-review fixes (FP64 series coefficients, phase
lattice shifted over the whole period): same velocity samples, new phases.

Usage:  python scripts/run_stage3a_twomode.py [--part single|many|both] [--device auto|cpu|cuda:0] [--quick]
"""
from __future__ import annotations

import argparse
import json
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
from opentrap.testparticle import PART_B_CASES  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
CASE_ORDER = ("P7-L5", "B5-L5", "P7-L10", "B5-L10")
A_SINGLE = 1 / 8                      # single-pass amplitude (the kick scales as a^2)
SEPARATIONS = (1e-4, 3e-4, 1e-3, 3e-3, -1e-3, -3e-3)   # (omega_2 - omega_1) / omega_1
K_RELS = (0.9, 1.1)                   # k_perp of the second wave / k_perp, at separation K_REL_SEP
K_REL_SEP = 3e-4
MANY_AMPS = (("1/128", 1 / 128), ("1/32", 1 / 32), ("1/16", 1 / 16), ("1/8", 1 / 8), ("1/4", 1 / 4))   # one wave
MANY_AMPS_TWO = ("1/128", "1/32", "1/16")            # amplitudes also run with two waves
MANY_SEP = 3e-4
M_CROSS = 80
N_V = 256
N_V_MANY = 64
N_PH = 16
SEED = 20261207
N_BOOT = 400


def kick(r: dict) -> np.ndarray:
    return (r["k_hist"][:, 1] - r["k_hist"][:, 0]) / r["T_J"]


def ratio_with_error(num: list[tuple[float, np.ndarray]], den: np.ndarray, i_v: np.ndarray, rng) -> tuple[float, float]:
    """``sum_k w_k <x_k^2> / <den^2>`` and its standard error (bootstrap over velocity samples)."""
    ids = np.unique(i_v)
    inv = np.searchsorted(ids, i_v)
    top = np.zeros(len(ids))
    for w, x in num:
        top += w * np.bincount(inv, weights=x * x, minlength=len(ids))
    bot = np.bincount(inv, weights=den * den, minlength=len(ids))
    pick = rng.integers(0, len(ids), size=(N_BOOT, len(ids)))
    boots = top[pick].sum(axis=1) / bot[pick].sum(axis=1)
    return float(top.sum() / bot.sum()), float(np.std(boots, ddof=1))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=ROOT / "findings" / "stage3a_multibounce_twomode.json")
    ap.add_argument("--device", default="auto")
    ap.add_argument("--cases", nargs="+", choices=list(CASE_ORDER), default=list(CASE_ORDER))
    ap.add_argument("--part", choices=("single", "many", "both"), default="single",
                    help="single-pass variances (cheap), the many-pass comparison (use the GPU), or both")
    ap.add_argument("--quick", action="store_true", help="tiny smoke configuration")
    args = ap.parse_args()
    pause = PauseRequest(args.out.with_suffix(".pause"))
    if pause.requested():
        print(f"not starting: pause flag present ({pause.which()})", flush=True)
        return 3
    lower_priority()
    device = args.device if args.device != "auto" else ("cuda:0" if mb.cuda_available() else "cpu")
    n_v, n_v_many, m_cross = (8, 4, 4) if args.quick else (N_V, N_V_MANY, M_CROSS)
    seps = SEPARATIONS[:2] if args.quick else SEPARATIONS
    cases = [c for c in CASE_ORDER if c in args.cases]
    reporter = RunReporter(title="Stage 3A' S3b: two waves sharing the power", kind="generic",
                           resume_argv=[sys.executable, str(Path(__file__).resolve()), *sys.argv[1:]],
                           artifacts={"output": args.out}, uses_gpu=device.startswith("cuda"),
                           run_key=f"multibounce-twomode:{args.out.resolve()}", workers=1, workers_max=1)
    do_single, do_many = args.part in ("single", "both"), args.part in ("many", "both")
    phases = [Phase(name, keys=list(cases)) for name, on in (("Single pass, two waves", do_single),
                                                              ("Many passes, two waves", do_many)) if on]
    reporter.plan(phases)
    out = {"task": "S3b two-mode control",
           "config": {"a_single": A_SINGLE, "separations": list(seps), "k_rels": list(K_RELS), "k_rel_sep": K_REL_SEP,
                      "many_amps": [list(a) for a in MANY_AMPS], "many_amps_two_waves": list(MANY_AMPS_TWO), "many_sep": MANY_SEP, "m_cross": m_cross, "n_v": n_v,
                      "n_v_many": n_v_many, "n_ph": N_PH, "seed": SEED, "device": device, "quick": bool(args.quick)},
           "cases": {c: {} for c in cases}}
    if not do_single and args.out.exists():          # keep the single-pass part already on file
        old = json.loads(args.out.read_text(encoding="utf-8"))
        for c, block in old.get("cases", {}).items():
            out["cases"].setdefault(c, {}).update(block)
        out["config"]["single_pass_device"] = old.get("config", {}).get("device")
    rng = np.random.default_rng(SEED)
    kw = {"n_v": n_v, "n_ph": N_PH, "seed": SEED}
    h = A_SINGLE / math.sqrt(2.0)
    t_last = [0.0]

    def make_progress(c: str, what: str):
        def progress(info):
            if pause.requested() or reporter.control().pause:
                return False
            if time.monotonic() - t_last[0] > 2.0:
                t_last[0] = time.monotonic()
                reporter.set_activity(f"{c} {what}: {info['frac']:.0%}")
            return True
        return progress

    def paused(c: str) -> int:
        reporter.close(state="paused", message=f"Paused during {c}")
        print("PAUSED; re-run to start over (this control is short and keeps no checkpoint).", flush=True)
        return 3

    try:
        for c in cases if do_single else []:
            case = PART_B_CASES[c]
            reporter.unit_started("Single pass, two waves", c)
            t0 = time.perf_counter()
            rows = []
            ref = None
            print(f"\n{c}: single pass, a = {A_SINGLE:g}; variances relative to one wave of the same power", flush=True)
            print("  separation  k2/k   wave 2 alone   at mean freq.   two waves  +-     predicted  +-     no-beat value", flush=True)
            for sep, k_rel in [(s, 1.0) for s in seps] + [(K_REL_SEP, k) for k in K_RELS]:
                members = [{"a": 0.0, "a2": A_SINGLE, "label": "wave 2 alone", **kw}, {"a": h, "a2": h, "label": "two waves", **kw}]
                if ref is None:
                    members.append({"a": A_SINGLE, "label": "one wave", **kw})
                res = mb.run_bounce_batch(case, members, m_cross=1, device=device, progress=make_progress(c, f"sep {sep:g}"),
                                          second_wave={"domega_rel": sep, "k_rel": k_rel})
                mean = mb.run_bounce_batch(case, [{"a": 0.0, "a2": A_SINGLE, "label": "mean frequency", **kw}], m_cross=1,
                                           device=device, progress=make_progress(c, f"sep {sep:g} (mean)"),
                                           second_wave={"domega_rel": 0.5 * sep, "k_rel": k_rel})[0]
                if any(r["aborted"] for r in res) or mean["aborted"]:
                    return paused(c)
                if ref is None:
                    ref = res[2]
                i_v = ref["i_v"]
                x1, x2, xt, xm = kick(ref), kick(res[0]), kick(res[1]), kick(mean)
                r2, r2e = ratio_with_error([(1.0, x2)], x1, i_v, rng)
                rm, rme = ratio_with_error([(1.0, xm)], x1, i_v, rng)
                rt, rte = ratio_with_error([(1.0, xt)], x1, i_v, rng)
                rp, rpe = ratio_with_error([(0.25, x1), (0.25, x2), (1.0, xm)], x1, i_v, rng)
                nb = 0.25 * (1.0 + r2)
                rows.append({"separation": sep, "k_rel": k_rel, "var_wave2_alone": r2, "var_wave2_alone_se": r2e,
                             "var_mean_frequency": rm, "var_mean_frequency_se": rme, "var_two_waves": rt,
                             "var_two_waves_se": rte, "predicted": rp if k_rel == 1.0 else None,
                             "predicted_se": rpe if k_rel == 1.0 else None, "no_beat": nb})
                pred = f"{rp:6.3f}  {rpe:5.3f}" if k_rel == 1.0 else "   n/a       "
                print(f"  {sep:+9.1e}  {k_rel:4.2f}   {r2:9.3f}     {rm:9.3f}      {rt:7.3f}  {rte:5.3f}   {pred}   {nb:6.3f}", flush=True)
            out["cases"][c]["single_pass"] = {"rms_kick_one_wave_over_T": float(np.sqrt(np.mean(kick(ref) ** 2))),
                                              "wall_s": time.perf_counter() - t0, "rows": rows}
            atomic_write_json(args.out, out)
            reporter.unit_done("Single pass, two waves", c, seconds=time.perf_counter() - t0)
        if do_many:
            kwm = {"n_v": n_v_many, "n_ph": N_PH, "seed": SEED}
            for c in cases:
                case = PART_B_CASES[c]
                reporter.unit_started("Many passes, two waves", c)
                t0 = time.perf_counter()
                members = []
                for frac, a in MANY_AMPS:
                    members.append({"a": a, "label": f"one wave a={frac}", **kwm})
                    if frac in MANY_AMPS_TWO:
                        members.append({"a": a / math.sqrt(2.0), "a2": a / math.sqrt(2.0), "label": f"two waves a={frac}", **kwm})
                res = mb.run_bounce_batch(case, members, m_cross=m_cross, device=device, progress=make_progress(c, "many passes"),
                                          second_wave={"domega_rel": MANY_SEP, "k_rel": 1.0})
                if any(r["aborted"] for r in res):
                    return paused(c)
                rows = []
                print(f"\n{c}: {m_cross} passes, separation {MANY_SEP:g} ({time.perf_counter() - t0:.0f} s)", flush=True)
                print("  member                 rms kick/T    D(M)   +-     D_late  +-", flush=True)
                for r in res:
                    p = mb.persistence_statistics(r)
                    rows.append({"label": r["label"], "a": r["a"], "a2": r["a2"], "phase_shift": r.get("phase_shift"),
                                 "rms_kick1_by_velocity_sample": np.sqrt(np.bincount(r["i_v"], weights=kick(r) ** 2)
                                                                         / np.bincount(r["i_v"])).tolist(), **p})
                    print(f"  {r['label']:<20s}  {p.get('rms_kick1_over_T', float('nan')):.3e}   {p.get('D_last', float('nan')):5.2f}  "
                          f"{p.get('D_last_se', float('nan')):4.2f}   {p.get('D_late', float('nan')):5.2f}  {p.get('D_late_se', float('nan')):4.2f}", flush=True)
                out["cases"][c]["many_pass"] = {"separation": MANY_SEP, "wall_s": time.perf_counter() - t0, "rows": rows}
                atomic_write_json(args.out, out)
                reporter.unit_done("Many passes, two waves", c, seconds=time.perf_counter() - t0)
    except Exception as exc:
        reporter.close(state="failed", message=f"{type(exc).__name__}: {exc}")
        raise
    reporter.close(state="finished", message=f"Saved {args.out.name}")
    print(f"\nSaved {args.out}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
