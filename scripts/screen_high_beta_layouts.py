"""High-beta layout screening, requirement side (D26, T-134).

What a high-beta layout must deliver for the D fuels, and whether the diamagnetic bubble's two published confinement
laws reach it.

A. Requirement grid, from the audited 0-D model (scripts/zero_d_advanced_fuels.py, T-133), same settings as its
   headlines section (R_w 0.95, a 1 m, no impurities, T_e self-consistent, T_i optimised, helium and protons both
   kept as ash with tau_ash = k_ash tau_E):
     fuels   D-He3 50:50 (D-D side reactions, tritium burned, k_T 1); catalysed D-D, tritium stored (option b);
             catalysed D-D, tritium burned (option a, k_T 1)
     beta    0.4, 0.7, 1.0 (beta 1 is used as is: the model only takes sqrt(max(0, 1 - beta)) for the internal field)
     B       3, 5, 7, 10 T (vacuum field; density from beta B^2 / 2 mu0)
     k_ash   0, 2, 8/3, 4
     targets ignition; gain 1 and gain 3.33 with the thermal plant set (eta_th 0.4, eta_h 0.7, eta_dc 0, "plant A");
             gain 3.33 with the best plant set (0.6, 0.8, 0.8, "plant C")
     synchrotron at the plasma's own field B sqrt(1 - beta) (zero at beta 1).  Upper bound for beta 1: the same rows
             with the vacuum field (sync "vacuum").
   Stored per point: tau_E, n_e, n_e tau_E, T_i, T_e, P_fus per volume, status; wall load P_fus a / 2 for a cylinder
   of radius 1, 2, 3 m.  Density is fixed by beta and B so P_fus per volume does not depend on a; the tau_E values are
   for a = 1 m (the synchrotron term depends on a; at beta 1 with the internal field it is zero, so there the values
   hold for every a).
B. The bubble's offered confinement at beta 1, for each row (T_i, T_e, n_e, Z_eff and ion mix of that row), at three
   reference geometries (L, a, R_v) = (30 m, 1 m, 2), (100 m, 2 m, 4), (300 m, 3 m, 10):
     kinetic, every ion chaotic (Chernoshtanov 2020 eq. 17): tau_n = (R_v L / v_i)(a / rho_i), deuteron,
             v_i = sqrt(2 T_i / m_D), rho_i = v_i m_D / (e B) at the vacuum field
     MHD, classical resistivity (Beklemishev 2016 eq. 39-40): tau_n = (a / lambda) tau_GDT, tau_GDT = L R_v / (2 v_m),
             v_m = sqrt(2 T_i / M) (M the number-mean ion mass of the mix), lambda = sqrt((eta / mu0) L R_v / (4 v_m)),
             eta = 1.03e-4 Z_eff lnL / T_e[eV]^1.5 Ohm m, lnL = 17
     tau_E = (3/8) tau_n for both; stored with the ratio offered / required.
C. Regression link: D-He3 at beta 0.4, 10 T, k_ash 0, with the headlines' synchrotron setting (vacuum field; the
   headlines did not set sync_internal_field), must equal findings/zero_d_advanced_fuels.json.

Run: .venv/Scripts/pythonw.exe scripts/screen_high_beta_layouts.py > log 2>&1   (add --fresh to start over)
Reports to the Run Console (RunReporter), checkpoints every unit (JsonlCheckpoint), honours PAUSE (exit 3; re-run the
same command to continue).  Units run at idle priority in a pool of gentle_worker_count() processes (the console's
worker setting is followed between units).  The output is rewritten after every phase and on pause, marked complete
or not, so a partial run still leaves a readable file.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
import time
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from dataclasses import replace
from pathlib import Path

_HERE = Path(__file__).resolve().parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

import zero_d_advanced_fuels as z  # noqa: E402

ROOT = _HERE.parent
OUT_JSON = ROOT / "findings" / "screen_high_beta_layouts.json"

E_CH = 1.602176634e-19
M_P = 1.67262192e-27
AMU = 1.66053907e-27
M_D = 2.0136 * AMU
MU0 = 4.0e-7 * math.pi
LN_LAMBDA = 17.0

FUELS = {"DHe3_50_50": z.HEADLINE_FUELS["DHe3_50_50"],
         "catDD_b_stored": z.HEADLINE_FUELS["catDD_b_stored"],
         "catDD_a_burned": z.HEADLINE_FUELS["catDD_a_burned"]}
BETAS = (1.0, 0.7, 0.4)
BS = (3.0, 5.0, 7.0, 10.0)
K_ASH = {"0": 0.0, "2": 2.0, "8/3": 8.0 / 3.0, "4": 4.0}
TARGETS = {"ignition": ("ignition", "A"), "gain1": (("gain", 1.0), "A"), "gain3.33": (("gain", 3.33), "A"),
           "gain3.33_plantC": (("gain", 3.33), "C")}
GEOMETRIES = {"L30_a1_Rv2": (30.0, 1.0, 2.0), "L100_a2_Rv4": (100.0, 2.0, 4.0), "L300_a3_Rv10": (300.0, 3.0, 10.0)}
WALL_RADII = (1.0, 2.0, 3.0)
# beta-1 vacuum-field upper bound: all fuels, fields and ash times, the two gain-3.33 targets (cut to fit the night)
VACUUM_TARGETS = ("gain3.33", "gain3.33_plantC")


# ---------------------------------------------------------------------------------------------------------------
# A. requirement grid
# ---------------------------------------------------------------------------------------------------------------
def grid_params(fuel: str, beta: float, B: float, k_ash: float, target: str, sync: str = "internal") -> z.Params:
    base, _ = FUELS[fuel]
    eth, eh, edc = z.PLANTS[TARGETS[target][1]]
    return replace(base, B=B, beta=beta, R_w=0.95, a=1.0, Te_mode="self", eta_th=eth, eta_h=eh, eta_dc=edc,
                   k_ash=k_ash, f_imp=0.0, sync_internal_field=(sync == "internal"))


def solve_point(fuel: str, beta: float, B: float, k_ash: float, target: str, sync: str = "internal") -> dict:
    """One grid point: the minimum required tau_E over T_i (12-point grid, as the headlines)."""
    p = grid_params(fuel, beta, B, k_ash, target, sync)
    r = z.optimise_Ti(p, TARGETS[target][0], *FUELS[fuel][1], n_grid=12)
    out = {k: r.get(k) for k in ("tau_E", "n_e", "n_e_tau", "T_i", "T_e", "P_fus", "P_S", "P_B", "Zeff",
                                 "status", "search")}
    out["n_ratio"] = r.get("n_ratio")
    if r.get("P_fus") is not None:
        out["wall_load_MW_m2"] = {f"a{a:g}": r["P_fus"] * a / 2.0 / 1e6 for a in WALL_RADII}
    return out


def regression_point(target: str) -> dict:
    """D-He3, beta 0.4, 10 T, k_ash 0, vacuum-field synchrotron: the headlines' clean row (zero_d_advanced_fuels)."""
    return z._row(z.optimise_Ti(grid_params("DHe3_50_50", 0.4, 10.0, 0.0, target, sync="vacuum"),
                                TARGETS[target][0], *FUELS["DHe3_50_50"][1], n_grid=12))


# ---------------------------------------------------------------------------------------------------------------
# B. the bubble's offered confinement
# ---------------------------------------------------------------------------------------------------------------
def tau_n_kinetic_chaotic(T_i_keV: float, B: float, L: float, a: float, R_v: float) -> float:
    """Chernoshtanov 2020 eq. 17, every ion chaotic: tau_n = (R_v L / v_i)(a / rho_i), deuteron at the vacuum B."""
    v_i = math.sqrt(2.0 * T_i_keV * 1e3 * E_CH / M_D)
    rho_i = v_i * M_D / (E_CH * B)
    return (R_v * L / v_i) * (a / rho_i)


def spitzer_eta(T_e_keV: float, Zeff: float, lnL: float = LN_LAMBDA) -> float:
    return 1.03e-4 * Zeff * lnL / (T_e_keV * 1e3) ** 1.5


def mhd_classical(T_i_keV: float, T_e_keV: float, Zeff: float, M: float, L: float, a: float, R_v: float) -> dict:
    """Beklemishev 2016 eq. 39-40: tau_n = (a / lambda) tau_GDT."""
    v_m = math.sqrt(2.0 * T_i_keV * 1e3 * E_CH / M)
    tau_gdt = L * R_v / (2.0 * v_m)
    eta = spitzer_eta(T_e_keV, Zeff)
    lam = math.sqrt((eta / MU0) * L * R_v / (4.0 * v_m))
    return dict(tau_n=(a / lam) * tau_gdt, lambda_m=lam, tau_GDT=tau_gdt, eta=eta, v_m=v_m)


def mean_ion_mass(n_ratio: dict) -> float:
    """Number-mean ion mass [kg] from the row's densities relative to n_e (impurities: A = 2 Z_imp = 16)."""
    num = den = 0.0
    for k, f in (n_ratio or {}).items():
        if k == "imp":
            A = 16.0
        elif k in z.SPECIES:
            A = z.SPECIES[k][1]
        else:
            continue
        num += f * A
        den += f
    return num / den * AMU if den > 0 else 2.5 * M_P


def bubble_offer(row: dict, B: float) -> dict | None:
    if row.get("status") != "found" or row.get("T_i") is None:
        return None
    req = row["tau_E"]
    M = mean_ion_mass(row.get("n_ratio"))
    out = {"M_amu": M / AMU}
    for g, (L, a, R_v) in GEOMETRIES.items():
        tk = 0.375 * tau_n_kinetic_chaotic(row["T_i"], B, L, a, R_v)
        mh = mhd_classical(row["T_i"], row["T_e"], row.get("Zeff") or 1.0, M, L, a, R_v)
        tm = 0.375 * mh["tau_n"]
        out[g] = {"kinetic_chaotic": {"tau_E": tk, "ratio": tk / req},
                  "mhd_classical": {"tau_E": tm, "ratio": tm / req, "lambda_m": mh["lambda_m"]}}
    return out


def beklemishev_benchmark() -> dict:
    """Beklemishev 2016 example: T 9 keV, L 30 m, B 10 T, R_m 2, a 1 m, D-T (M = 2.5 m_p), Z_eff 1."""
    mh = mhd_classical(9.0, 9.0, 1.0, 2.5 * M_P, 30.0, 1.0, 2.0)
    n_i = 10.0 ** 2 / (2.0 * MU0) / (2.0 * 9.0 * 1e3 * E_CH)
    return dict(lambda_m=mh["lambda_m"], tau_E=0.375 * mh["tau_n"], n_i=n_i)


# ---------------------------------------------------------------------------------------------------------------
# Units and assembly
# ---------------------------------------------------------------------------------------------------------------
def _key(fuel, beta, B, kname, target, sync):
    return f"{fuel}|beta{beta:g}|B{B:g}|k{kname}|{target}|{sync}"


def all_units() -> dict:
    """Phase name -> [(key, label, args)] in run order (beta 1 first: it answers P1-P5)."""
    ph = {"Regression (headlines, beta 0.4, vacuum sync)":
          [(f"regression|{t}", f"regression D-He3 {t}", ("reg", t)) for t in ("ignition", "gain1", "gain3.33")]}
    for beta in BETAS:
        units = []
        for fuel in FUELS:
            for B in BS:
                for kname, k in K_ASH.items():
                    for t in TARGETS:
                        units.append((_key(fuel, beta, B, kname, t, "internal"),
                                      f"{fuel} beta {beta:g} B {B:g} k_ash {kname} {t}",
                                      ("grid", fuel, beta, B, k, t, "internal")))
        ph[f"Grid beta {beta:g}"] = units
    units = []
    for fuel in FUELS:
        for B in BS:
            for kname, k in K_ASH.items():
                for t in VACUUM_TARGETS:
                    units.append((_key(fuel, 1.0, B, kname, t, "vacuum"),
                                  f"{fuel} beta 1 vacuum sync B {B:g} k_ash {kname} {t}",
                                  ("grid", fuel, 1.0, B, k, t, "vacuum")))
    ph["Beta 1, vacuum-field synchrotron (upper bound)"] = units
    return ph


PRIOR_S = 20.0   # seconds per unit (headlines, 2026-12-08)


def run_unit(args: tuple) -> dict:
    if args[0] == "reg":
        return regression_point(args[1])
    return solve_point(*args[1:])


def _pool_init():
    z._set_low_priority()


def assemble(values: dict) -> dict:
    """Nested results from the finished units; missing ones are left out (the metadata lists the count)."""
    grid = {}
    for fuel in FUELS:
        for beta in BETAS:
            for B in BS:
                for kname in K_ASH:
                    for t in TARGETS:
                        for sync in ("internal", "vacuum"):
                            v = values.get(_key(fuel, beta, B, kname, t, sync))
                            if v is None:
                                continue
                            (grid.setdefault(fuel, {}).setdefault(f"beta{beta:g}", {}).setdefault(f"B{B:g}", {})
                             .setdefault(f"k_ash {kname}", {}).setdefault(t, {}))[f"sync_{sync}"] = v
    bubble = {}
    for fuel in FUELS:
        for B in BS:
            for kname in K_ASH:
                for t in TARGETS:
                    v = values.get(_key(fuel, 1.0, B, kname, t, "internal"))
                    if v is None:
                        continue
                    (bubble.setdefault(fuel, {}).setdefault(f"B{B:g}", {})
                     .setdefault(f"k_ash {kname}", {}))[t] = bubble_offer(v, B)
    reg = {t: values.get(f"regression|{t}") for t in ("ignition", "gain1", "gain3.33")}
    return {"requirements": grid, "bubble_offer_beta1": bubble, "regression_headlines_DHe3": reg,
            "beklemishev_2016_benchmark": beklemishev_benchmark()}


def _sha1(path: Path) -> str:
    return hashlib.sha1(path.read_bytes()).hexdigest()


def write_out(out_path: Path, values: dict, n_all: int, run_time: float, complete: bool) -> None:
    res = {"metadata": {
        "status": "PRELIMINARY",
        "complete": complete,
        "units_done": len(values), "units_total": n_all,
        "script": "scripts/screen_high_beta_layouts.py",
        "model": "scripts/zero_d_advanced_fuels.py (T-133 audited 0-D model), unchanged",
        "notes": ("Requirement side of D26 (T-134). Settings as the headlines of zero_d_advanced_fuels: R_w 0.95, "
                  "a 1 m, no impurities, T_e self-consistent, T_i optimised (12-point grid + bracketing + Brent), "
                  "helium and protons both kept as ash with tau_ash = k_ash tau_E. Plant A = thermal set (eta_th 0.4, "
                  "eta_h 0.7, eta_dc 0), plant C = best set (0.6, 0.8, 0.8). sync_internal: synchrotron at "
                  "B sqrt(1 - beta) (zero at beta 1, used as beta = 1 exactly: no division by 1 - beta in the "
                  "model); sync_vacuum: at the vacuum B (upper bound, beta 1, gain-3.33 targets only). tau_E values "
                  "are for a = 1 m (synchrotron depends on a; at beta 1 internal it is zero, so they hold for any a). "
                  "Wall load = P_fus a / 2 (cylinder), MW/m^2, P_fus per volume independent of a at fixed beta, B. "
                  "Bubble offer: tau_E = 3/8 tau_n; kinetic chaotic = Chernoshtanov 2020 eq. 17 (deuteron, vacuum B); "
                  "MHD classical = Beklemishev 2016 eq. 39-40 with Spitzer eta = 1.03e-4 Z_eff 17 / T_e[eV]^1.5, "
                  "M = number-mean ion mass of the row's mix. Regression rows use the vacuum-field synchrotron "
                  "(the headlines did not set sync_internal_field). 'none found' = no solution on the stated "
                  "T_i search, not a proof."),
        "run_time_s": round(run_time, 1),
        "grid": {"fuels": list(FUELS), "beta": list(BETAS), "B_T": list(BS), "k_ash": list(K_ASH),
                 "targets": {t: [str(v[0]), "plant " + v[1]] for t, v in TARGETS.items()},
                 "geometries_L_a_Rv": GEOMETRIES, "vacuum_sync_targets": list(VACUUM_TARGETS)},
    }}
    res.update(assemble(values))
    tmp = out_path.with_suffix(".tmp")
    tmp.write_text(json.dumps(z._clean(res), indent=1))
    tmp.replace(out_path)


class _Paused(Exception):
    pass


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=str(OUT_JSON))
    ap.add_argument("--fresh", action="store_true", help="discard the checkpoint and start over")
    ap.add_argument("--max-units", type=int, default=None, help="test hook: stop (as paused) after this many units")
    argv = list(sys.argv[1:] if argv is None else argv)
    args = ap.parse_args(argv)
    z._set_low_priority()
    if str(ROOT / "src") not in sys.path:
        sys.path.insert(0, str(ROOT / "src"))
    from opentrap.runctl import (CheckpointMismatch, JsonlCheckpoint, PauseRequest, Phase, RunReporter,
                                 gentle_worker_count, set_priority, strip_fresh_flag)
    out_path = Path(args.out).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    phases = all_units()
    n_all = sum(len(u) for u in phases.values())
    ckpt_path = out_path.with_suffix(".checkpoint.jsonl")
    header = {"script": "screen_high_beta_layouts",
              "code": {f: _sha1(_HERE / f) for f in ("screen_high_beta_layouts.py", "zero_d_advanced_fuels.py")}}
    try:
        ckpt = JsonlCheckpoint(ckpt_path, header, fresh=args.fresh)
    except CheckpointMismatch as exc:
        print(f"{exc}\nRe-run with --fresh to start over.", flush=True)
        return 2
    pause = PauseRequest(out_path.with_suffix(".pause"))
    workers0 = gentle_worker_count()
    reporter = RunReporter(
        title="High-beta layout screening (T-134)", kind="generic",
        resume_argv=[sys.executable, str(Path(__file__).resolve()), *strip_fresh_flag(argv)],
        artifacts={"checkpoint": ckpt_path, "output": out_path},
        run_key=f"screen_high_beta_layouts:{out_path}", workers=workers0, workers_max=8, fresh=args.fresh)
    reporter.plan([Phase(name, keys=[u[0] for u in us], weights=[PRIOR_S] * len(us), weights_quality="prior")
                   for name, us in phases.items()])
    for name, us in phases.items():
        for key, *_ in us:
            if key in ckpt:
                reporter.unit_done(name, key, seconds=ckpt.get(key)["s"], already=True, flush=False)
    reporter.flush()
    values = {k: ckpt.get(k)["v"] for us in phases.values() for k, *_ in us if k in ckpt}
    print(f"T-134 screening: {n_all} units, {len(values)} from {ckpt_path.name}; pool of {workers0}, idle", flush=True)
    prio = ["idle"]
    nw = [workers0]

    def stop_requested() -> bool:
        ctrl = reporter.control()
        if ctrl.priority and ctrl.priority != prio[0]:
            set_priority(ctrl.priority)
            prio[0] = ctrl.priority
        if ctrl.workers and ctrl.workers != nw[0]:
            nw[0] = max(1, min(8, int(ctrl.workers)))
            reporter.set_workers(nw[0])
        return pause.requested() or ctrl.pause

    def run_time():
        return sum(ckpt.get(k)["s"] for k in values if k in ckpt)

    done_this_session = 0
    pool = ProcessPoolExecutor(max_workers=8, initializer=_pool_init)
    try:
        for name, us in phases.items():
            todo = [u for u in us if u[0] not in ckpt]
            inflight = {}
            paused = None
            while todo or inflight:
                while todo and len(inflight) < nw[0] and paused is None:
                    if stop_requested() or (args.max_units is not None and done_this_session + len(inflight)
                                            >= args.max_units):
                        paused = f"Paused in {name}"
                        break
                    key, label, uargs = todo.pop(0)
                    reporter.unit_started(name, key)
                    inflight[pool.submit(run_unit, uargs)] = (key, label, time.perf_counter())
                if paused is not None:
                    todo = []
                if not inflight:
                    break
                fin, _ = wait(list(inflight), timeout=5.0, return_when=FIRST_COMPLETED)
                for f in fin:
                    key, label, tu = inflight.pop(f)
                    v = z._clean(f.result())
                    dt = time.perf_counter() - tu
                    ckpt.append(key, {"v": v, "s": dt})
                    values[key] = v
                    done_this_session += 1
                    reporter.unit_done(name, key, seconds=dt)
                    reporter.set_activity(f"{name}: {label}")
            write_out(out_path, values, n_all, run_time(), complete=False)
            if paused is not None:
                raise _Paused(paused)
            print(f"{name} done", flush=True)
    except _Paused as stop:
        pool.shutdown(wait=True)
        reporter.close(state="paused", message=str(stop))
        print(f"PAUSED: {stop}. {len(values)}/{n_all} units in {ckpt_path.name}; partial results in "
              f"{out_path.name}; re-run the same command to continue.", flush=True)
        return 3
    except BaseException as exc:
        pool.shutdown(wait=False, cancel_futures=True)
        reporter.close(state="failed", message=f"{type(exc).__name__}: {exc}")
        raise
    pool.shutdown(wait=True)
    write_out(out_path, values, n_all, run_time(), complete=True)
    reporter.close(state="finished", message=f"Saved {out_path.name}")
    print("wrote", out_path, round(run_time(), 1), "s of unit time", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
