"""T-139 check: the magnetised-ion kernel against Farengo, Guzdar & Lee, Phys. Fluids 31, 3299 (1988).

Their numerical section: hydrogen, T_e = T_i = 1000 eV (so sigma = beta * 511e3 / 4000), L/rho_i = 1 in a
Harris sheet (ion drift u_i = v_i, i.e. kernel drift = sqrt(2)), k in 1/rho_e, growth in Omega_i.
  Fig. 1  maximum growth against beta for three ion models: unmagnetised (solid), magnetised without the
          grad-B drift (dashed), magnetised with grad-B orbits to first order (dotted, lies on the solid).
  Fig. 2  growth against k rho_e for the three models.  Its caption says beta = 1.90, but the three curves
          agree with the paper's own Fig. 1 at beta = 1.80, not 1.90 (unmagnetised peak 0.30 at k rho_e 0.9;
          at 1.90 Fig. 1 gives 0.05 to 0.06).  The kernel's unmagnetised model gives 0.303 at 0.92 for 1.80
          and 0.051 at 0.62 for 1.90, so the caption is taken as a misprint.

Their model (ii) is the same ion response as the kernel's ions="magnetised", ion_grad_b=False.  Their model
(iii) is a different first-order treatment of the grad-B drift (expanded orbits, their Eq. 21) from the
kernel's (a drift term in the resonance), so that comparison is between two approximations.

Reports to the Run Console, honours PAUSE, workers in opentrap.govpool.GovernedPool at lowest priority.
Run:  .venv/Scripts/pythonw.exe scripts/t139_farengo_benchmark.py [--workers 3] [--fresh] > logs/... 2>&1
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

MASS_H = 1836.15
SIGMA_PER_BETA = 511.0e3 / (2.0 * 2000.0)          # omega_pe^2/omega_ce^2 = beta m_e c^2 / (2 (T_e + T_i))
DRIFT = math.sqrt(2.0)                              # u_i / v_i = 1 with v_i = sqrt(2 T_i / m_i)
GRACE_S = 5.0


def _points():
    pts = []
    b18 = [round(0.4 + 0.1 * i, 2) for i in range(18)] + [1.05, 1.15]          # 0.4 ... 2.1 and the spike
    for gb in (False, True):
        for b in sorted(b18):
            pts.append(("fig2", 1.80, gb, b))
    for b in (1.0, 1.1, 1.2, 1.3, 1.9):                                        # Fig. 1 dashed stays near 0.3
        pts.append(("fig1_no_gradB", 2.00, False, b))
    for b in (0.9, 1.05, 1.17, 1.3):                                           # Fig. 1 dotted = solid = 1.0
        pts.append(("fig1_gradB", 1.67, True, b))
    for b in (0.5, 0.6, 0.7, 0.8):                                             # Fig. 1 at 1.90: 0.05 to 0.06
        pts.append(("fig1_gradB", 1.90, True, b))
    return pts


def key_of(pt):
    stage, beta, gb, b = pt
    return f"{stage}|beta={beta:.2f}|gradB={int(gb)}|b={b:.2f}"


def run_point(pt):
    from opentrap import disp_lhd as L
    stage, beta, gb, b = pt
    p = L.LayerParams(drift=DRIFT, tau=1.0, beta_i=beta / 2.0, sigma=SIGMA_PER_BETA * beta, mass_ratio=MASS_H,
                      ions="magnetised", ion_grad_b=gb)
    om = p.omega_ci
    t0 = time.perf_counter()
    floors = (0.15, 0.03) if beta < 1.85 or not gb else (0.15, 0.03, 0.01)
    r = L.magnetised_roots(p, b, stage_floors=floors, deep=False)
    pa = L.LayerParams(drift=DRIFT, tau=1.0, beta_i=beta / 2.0, sigma=SIGMA_PER_BETA * beta, mass_ratio=MASS_H)
    wa, _, _ = L.fastest_root(pa, b)
    return {"stage": stage, "beta": beta, "ion_grad_b": gb, "b": b, "kVE_over_Om": p.k_ve(b) / om,
            "wr_over_Om": None if r.omega is None else r.omega.real / om,
            "gamma_over_Om": None if r.omega is None else r.omega.imag / om,
            "n_roots": len(r.roots), "complete": bool(r.complete), "floor_over_Om": r.floor,
            "roots_over_Om": [[w.real / om, w.imag / om] for w in r.roots],
            "unmagnetised_gamma_over_Om": None if wa is None else wa.imag / om,
            "seconds": time.perf_counter() - t0}


def compile_out(ckpt_path: Path, out_path: Path):
    recs = {}
    if ckpt_path.exists():
        for line in ckpt_path.read_text(encoding="utf-8").splitlines():
            try:
                d = json.loads(line)
            except ValueError:
                continue
            if "key" in d and "value" in d:
                recs[d["key"]] = d["value"]
    out = {"what": "Kernel disp_lhd, magnetised ions, at the parameters of Farengo, Guzdar & Lee 1988 Figs 1-2",
           "parameters": {"mass_ratio": MASS_H, "tau": 1.0, "drift": DRIFT, "sigma_per_beta": SIGMA_PER_BETA},
           "published": {"fig2_unmagnetised_and_gradB_peak": "0.30-0.32 at k rho_e 0.9, cut off near 1.2",
                         "fig2_no_gradB": "two maxima: 0.5 at 1.1 (onset 1.0), 0.42 at 1.9; minimum 0.31 at 1.4",
                         "fig1_no_gradB_at_beta_2": "about 0.3", "fig1_all_at_beta_1.67": "1.0",
                         "fig1_solid_dotted_at_beta_1.90": "0.05-0.07"},
           "points": [recs[k] for k in sorted(recs)]}
    out_path.write_text(json.dumps(out, indent=1), encoding="utf-8")


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--fresh", action="store_true")
    args = ap.parse_args(argv)
    from opentrap.govpool import GovernedPool
    from opentrap.runctl import JsonlCheckpoint, PauseRequest, Phase, RunReporter, lower_priority, strip_fresh_flag
    lower_priority("idle")
    out_path = ROOT / "findings" / "t139_farengo_benchmark.json"
    ckpt_path = out_path.with_suffix(".checkpoint.jsonl")
    ckpt = JsonlCheckpoint(ckpt_path, {"script": "t139_farengo_benchmark", "version": 1}, fresh=args.fresh)
    pts = _points()
    by_key = {key_of(p): p for p in pts}
    pause = PauseRequest(out_path.with_suffix(".pause"))
    n_workers = max(1, min(8, args.workers))
    reporter = RunReporter(
        title="T-139 check against Farengo 1988", kind="generic",
        resume_argv=[sys.executable, str(Path(__file__).resolve()), *strip_fresh_flag(argv)],
        artifacts={"checkpoint": ckpt_path, "output": out_path},
        run_key=f"t139_farengo_benchmark:{out_path}", workers=n_workers, workers_max=n_workers, fresh=args.fresh)
    stages = list(dict.fromkeys(p[0] for p in pts))
    reporter.plan([Phase(st, keys=[k for k, p in by_key.items() if p[0] == st],
                         weights=[p[3] ** 2 for p in by_key.values() if p[0] == st], weights_quality="prior")
                   for st in stages])
    for k, p in by_key.items():
        if k in ckpt:
            reporter.unit_done(p[0], k, already=True, flush=False)
    reporter.flush()
    todo = [k for k in by_key if k not in ckpt]
    print(f"{len(pts)} points, {len(todo)} to do, pool of {n_workers}", flush=True)
    started = {}
    stopped = None
    with GovernedPool(n_workers, run_dir=reporter.run_dir, exit_grace_s=GRACE_S) as pool:
        pool.follow(reporter)
        for k in todo:
            pool.submit(k, run_point, by_key[k])
        try:
            while pool.outstanding:
                if pause.requested() or reporter.control().pause:
                    stopped = "paused"
                    rep = pool.shutdown(grace_s=GRACE_S)
                    results = rep.finished
                else:
                    results = pool.poll(timeout=2.0)
                for k in pool.in_flight_keys:
                    if k not in started:
                        started[k] = time.perf_counter()
                        reporter.unit_started(by_key[k][0], k)
                for k, res in results:
                    if isinstance(res, BaseException):
                        print(f"UNIT FAILED {k}: {type(res).__name__}: {res}", flush=True)
                        continue
                    ckpt.append(k, res)
                    g = res["gamma_over_Om"]
                    print(f"{k}  kVE/Om={res['kVE_over_Om']:.1f}  "
                          + ("none" if g is None else f"wr={res['wr_over_Om']:.2f} g={g:.4f}")
                          + f"  n={res['n_roots']} c={int(res['complete'])}  unmag={res['unmagnetised_gamma_over_Om']}"
                          + f"  {res['seconds']:.0f}s", flush=True)
                    reporter.unit_done(by_key[k][0], k, seconds=time.perf_counter() - started.get(k, time.perf_counter()))
                if stopped:
                    break
        except BaseException as exc:
            reporter.close(state="failed", message=f"{type(exc).__name__}: {exc}")
            raise
    compile_out(ckpt_path, out_path)
    left = sum(1 for k in by_key if k not in ckpt)
    if stopped:
        reporter.close(state="paused", message=f"{left} points left; re-run the same command to continue")
        return 3
    if left:
        reporter.close(state="failed", message=f"{left} points missing")
        return 4
    reporter.close(state="finished", message=f"Saved {out_path.name}")
    print("finished", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
