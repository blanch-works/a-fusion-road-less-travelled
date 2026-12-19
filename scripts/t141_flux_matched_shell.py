"""T-141: flux-matched shell model (Council 13 Round 2, result point 1; tests ordered, item 1).

Runs the grid  ion model x rule x n_s x omega_s x eta (map at d_n and at d_p) x radius a, writes
findings/t141_flux_matched_shell.json (a header, a column list and compact rows), the smallest radius that fits
(shell no thicker than a/4), and the chair's predictions P1 to P5 and the kill condition scored.

Ion models: a (unmagnetised ions, sigma 2.15 beta); b_E (magnetised, stage E, sigma fixed at 2); b_L (magnetised,
stage L at sigma 2.15 beta where a cell is finished, else stage E, model (a) where not run).  For b models the
"none found" cells run as two variants: gamma 0 (_zero) and the cell's missed-growth bound (_bound).
Reads findings/t139_stability_map.json read-only; re-run this script when stage L finishes.

Run: .venv/Scripts/pythonw.exe -X utf8 scripts/t141_flux_matched_shell.py > logs/t141_flux_matched_shell.log 2>&1
"""
from __future__ import annotations

import datetime as _dt
import json
import math
import subprocess
import sys
import time
from dataclasses import replace
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from opentrap import fluxmatch as fm   # noqa: E402

MAP_A = ROOT / "findings" / "t139_model_a_map_local_sigma.json"
MAP_B = ROOT / "findings" / "t139_stability_map.json"
OUT = ROOT / "findings" / "t141_flux_matched_shell.json"

N_S = [1e-4, 1e-3, 0.007, 0.01, 0.1]
OMEGA_S = [0.0, 0.01, 0.03, 0.1]
ETAS = [(0.0, "n"), (0.5, "n"), (0.5, "p"), (1.0, "n"), (1.0, "p"), (2.0, "n"), (2.0, "p")]
RADII = [1.0, 1.5, 2.0, 3.0]
RULES = {"mix1": fm.Rule("mix", 1.0), "mix2.4": fm.Rule("mix", 2.4), "stiff": fm.Rule("stiff", 1.0),
         "empirical": fm.Rule("empirical")}
SPE = 40.0                                   # integration steps per e-fold of density
# total flux multipliers Gamma / Gamma_0 (at a = 1 m) for one stacked solve per group: the radii themselves (the
# grid rows) plus a coarse table for the shortfall
Q_GRID = np.array(sorted(set(RADII) | {float(q) for q in np.geomspace(0.1, 1e5, 13)}))


def r4(x):
    if x is None:
        return None
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    x = float(x)
    if not math.isfinite(x):
        return str(x)
    return float(f"{x:.4g}")


def carried(case_q1, n_marks, prof):
    """Total flux multiplier Q* (over Gamma_0 at a = 1 m) at which the profile is exactly 31.5 rho_i0 thick.

    Thickness depends on a only through the required flux Gamma_0 a, so the shell at radius a carries Q*/a times
    its requirement.  prof: shell_profile on Q_GRID; log-log interpolation, then secant refinement."""
    y = math.log(fm.SHELL_M)
    out = {}
    for n_s in n_marks:
        xs = np.array([p[n_s]["x_m"] for p in prof])
        if xs[-1] > fm.SHELL_M:
            out[n_s] = float("inf")
            continue
        if xs[0] <= fm.SHELL_M:
            out[n_s] = 0.0
            continue
        i = int(np.argmax(xs <= fm.SHELL_M))
        lq, lx = np.log(Q_GRID), np.log(xs)
        a_, fa, b_, fb = lq[i - 1], lx[i - 1] - y, lq[i], lx[i] - y
        q = a_ - fa * (b_ - a_) / (fb - fa)
        for _ in range(25):
            fq = math.log(fm.shell_profile(case_q1, [n_s], SPE, [math.exp(q)])[0][n_s]["x_m"]) - y
            if abs(fq) < 5e-4:
                break
            if fq > 0:
                a_, fa = q, fq
            else:
                b_, fb = q, fq
            q = b_ - fb * (b_ - a_) / (fb - fa)
        out[n_s] = math.exp(q)
    return out


def _np_default(o):
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return r4(o)
    raise TypeError(f"not JSON serialisable: {type(o).__name__}")


def git_head():
    try:
        return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, capture_output=True, text=True,
                              timeout=20).stdout.strip() or None
    except Exception:
        return None


COLUMNS = [
    ("model", "ion model: a, b_E_zero, b_E_bound, b_L_zero, b_L_bound, or '-' (empirical rule, no map)"),
    ("rule", "mix1 (f 1), mix2.4 (f 2.4), stiff (mix x min(gamma_eff/Omega_i, 1)^2), empirical (600 d^2 T/T_0/u)"),
    ("n_s", "open-line density n_s / n_0 (outer end of the integral)"),
    ("omega_s", "shear rate / Omega_i0 subtracted from the growth (gamma_eff = max(0, gamma u - omega_s))"),
    ("eta", "d ln T / d ln n"),
    ("side", "n: map at d_n (optimistic); p: map at d_p = (1 + eta) d_n (pessimistic); same for eta 0"),
    ("a_m", "radius a, m (required flux Gamma_0 a / 1 m)"),
    ("x_rho0", "thickness from p/p_0 = 0.8 to n_s, rho_i0 (7.1 mm)"),
    ("x_m", "thickness, m"),
    ("x_over_a", "thickness / a"),
    ("fits_a4", "thickness <= a / 4"),
    ("fits_shell", "thickness <= 31.5 rho_i0 (0.224 m, the proton-sized shell)"),
    ("x_above_rho0", "part above beta 0.5 (p/p_0 from 0.8 to 1/3), rho_i0"),
    ("x_below_rho0", "part below beta 0.5, rho_i0"),
    ("d_n_end", "d_n = rho_i |dn/dx| / n at the outer end"),
    ("g_end", "map growth gamma/Omega_i at the outer end (at the side's drift; 0 for empirical)"),
    ("geff_end", "growth after shear, gamma_eff/Omega_i, at the outer end"),
    ("T_end_keV", "temperature at the outer end, keV"),
    ("short_cube", "(x / 31.5 rho_i0)^3 where the 31.5 rho_i0 shell does not fit, else null"),
    ("short_solved", "flux the 31.5 rho_i0 shell carries / required flux (solved), where it does not fit, else null"),
    ("f_extrap", "thickness-weighted fraction with the map extrapolated in d (power law)"),
    ("f_bclamp", "thickness-weighted fraction with beta below/above the map grid (map row held)"),
    ("f_E", "fraction resting on stage E (sigma 2) cells standing in for stage L"),
    ("f_a", "fraction resting on model (a) cells standing in for not-run stage L cells"),
    ("f_none", "fraction resting on none-found cells (gamma 0 or bound per the model variant)"),
    ("n_nonmono", "integration points where the flux residual falls with d below the root taken"),
    ("n_noroot", "integration points with no root up to d = 30 (the heat flux cannot be carried there)"),
    ("n_lowroot", "integration points with the residual already positive at d = 1e-6"),
    ("valid", "n_noroot == 0 and n_lowroot == 0 (rows failing this are left out of all scoring)"),
]


def main() -> int:
    t0 = time.time()
    A = fm.load_model_a(MAP_A)
    maps = {"a": A}
    for v in ("zero", "bound"):
        maps[f"b_E_{v}"] = fm.load_stage_e(MAP_B, v)
        maps[f"b_L_{v}"] = fm.load_stage_l(MAP_B, A, v)
    linfo = maps["b_L_zero"].info
    print(f"maps loaded; stage L rows used {linfo['rows_used']}, left out {linfo['rows_left_out']}, "
          f"finished L cells {len(linfo['cells_from_finished_L'])}, counts {linfo['counts']}", flush=True)

    groups = []
    for mname in maps:
        for rname in ("mix1", "mix2.4", "stiff"):
            for om in OMEGA_S:
                for eta, side in ETAS:
                    groups.append((mname, rname, om, eta, side))
    for eta, side in ETAS:
        groups.append(("-", "empirical", 0.0, eta, side))

    rows = []
    qstar = {}
    for gi, (mname, rname, om, eta, side) in enumerate(groups):
        rule = replace(RULES[rname], omega_s=om)
        case = fm.ShellCase(None if mname == "-" else maps[mname], rule, eta=eta, side=side, a_m=1.0)
        qprof = fm.shell_profile(case, N_S, SPE, Q_GRID)
        qs = carried(case, N_S, qprof)
        qstar[(mname, rname, om, eta, side)] = qs
        for a in RADII:
            ia = int(np.argmin(np.abs(Q_GRID - a)))
            for n_s in N_S:
                r = qprof[ia][n_s]
                x = r["x_m"]
                fit_shell = x <= fm.SHELL_M
                rows.append([
                    mname, rname, n_s, om, eta, side, a, r4(x / fm.RHO_I0), r4(x), r4(x / a), bool(x <= a / 4.0), bool(fit_shell),
                    r4(r["x_above_m"] / fm.RHO_I0), r4(r["x_below_m"] / fm.RHO_I0), r4(r["d_n_end"]),
                    r4(r["gamma_end"]), r4(r["gamma_eff_end"]), r4(r["T_end_keV"]),
                    None if fit_shell else r4((x / fm.SHELL_M) ** 3),
                    None if fit_shell else r4(qs[n_s] / a),
                    r4(r["frac_extrap"]), r4(r["frac_beta_clamped"]), r4(r["frac_src"]["E"]), r4(r["frac_src"]["a"]),
                    r4(r["frac_src"]["none"]), r["n_nonmono"], r["n_noroot"], r["n_lowroot"],
                    bool(r["n_noroot"] == 0 and r["n_lowroot"] == 0)])
        if gi % 50 == 0:
            print(f"group {gi + 1}/{len(groups)} {time.time() - t0:.0f} s", flush=True)
    cols = [c for c, _ in COLUMNS]
    ci = {c: i for i, c in enumerate(cols)}

    def sel(**kw):
        return [r for r in rows if all(r[ci[k]] == v for k, v in kw.items())]

    def one(**kw):
        s = sel(**kw)
        assert len(s) == 1, (kw, len(s))
        return dict(zip(cols, s[0]))

    # ---- smallest radius that fits (a/4), eta 0, by model, rule, n_s; shear 0 (all rules), 0.01 and 0.03 (mix1)
    radius = []
    for mname in list(maps) + ["-"]:
        for rname in (("empirical",) if mname == "-" else ("mix1", "mix2.4", "stiff")):
            for om in ((0.0,) if rname != "mix1" else (0.0, 0.01, 0.03)):
                rule = replace(RULES[rname], omega_s=om)
                case = fm.ShellCase(None if mname == "-" else maps[mname], rule)
                for n_s in N_S:
                    a_min = fm.smallest_radius(case, n_s, steps_per_efold=SPE)
                    radius.append([mname, rname, om, n_s, r4(a_min)])
    print(f"radii done {time.time() - t0:.0f} s", flush=True)

    # ---- P2: tenfold growth, low-beta part (below beta 0.5), mix1, eta 0, a 1
    p2 = []
    for mname in maps:
        for n_s in N_S:
            c = fm.ShellCase(maps[mname], RULES["mix1"])
            b0 = fm.shell_profile(c, [n_s], SPE)[0][n_s]["x_below_m"]
            b1 = fm.shell_profile(replace(c, gamma_scale=10.0), [n_s], SPE)[0][n_s]["x_below_m"]
            p2.append([mname, n_s, r4(b1 / b0)])

    # ---- P4: a 5 keV edge at fixed heat flux: eta = ln(5/60)/ln(n_s); low-beta part against eta 0 (mix1, a 1)
    p4 = []
    for mname in maps:
        for n_s in N_S:
            eta5 = math.log(5.0 / 60.0) / math.log(n_s)
            base = fm.shell_profile(fm.ShellCase(maps[mname], RULES["mix1"]), [n_s], SPE)[0][n_s]
            for side in ("n", "p"):
                r = fm.shell_profile(fm.ShellCase(maps[mname], RULES["mix1"], eta=eta5, side=side), [n_s], SPE)[0][n_s]
                p4.append([mname, n_s, r4(eta5), side, r4(r["x_below_m"] / base["x_below_m"]),
                           r4(r["x_m"] / base["x_m"]), r4(r["x_m"] / fm.RHO_I0), r4(base["x_m"] / fm.RHO_I0)])

    # ---- floor sensitivity (eta 0, a 1, mix1 and stiff, model a)
    floors = []
    for rname in ("mix1", "stiff"):
        for fl in ("flat", "beta", "none"):
            pr = fm.shell_profile(fm.ShellCase(A, RULES[rname], floor=fl), N_S, SPE)[0]
            floors.append([rname, fl] + [r4(pr[n]["x_m"] / fm.RHO_I0) for n in N_S])

    # ---- scoring (valid rows only: no point without a root, none with the residual positive at d = 1e-6)
    V = lambda r: r[ci["valid"]]                                              # noqa: E731
    score = {"note": "scored per ion model; 'held' at the top level needs every model in models_counted; b_*_bound "
                     "variants are scored separately (models_counted excludes them) because stage E's none-found "
                     "bound is 0.03 Omega_i, too coarse to bound a layer that settles near 0.01 Omega_i",
             "models_counted": ["a", "b_E_zero", "b_L_zero"]}
    counted = score["models_counted"]

    def x_of(m, rname, n_s, om=0.0, eta=0.0, side="n", a=1.0):
        return one(model=m, rule=rname, n_s=n_s, omega_s=om, eta=eta, side=side, a_m=a)

    # P1
    p1 = {}
    for m in maps:
        rr = [x_of(m, rn, n) for rn in ("mix1", "mix2.4") for n in N_S]
        p1[m] = {"all_fail": all(not r["fits_shell"] for r in rr if r["valid"]),
                 "x_rho0_range": [min(r["x_rho0"] for r in rr), max(r["x_rho0"] for r in rr)]}
    ratios = {}
    for bm in [m for m in maps if m != "a"]:
        rs = [max(x_of("a", rn, n)["x_rho0"], x_of(bm, rn, n)["x_rho0"]) /
              min(x_of("a", rn, n)["x_rho0"], x_of(bm, rn, n)["x_rho0"]) for rn in ("mix1", "mix2.4") for n in N_S]
        ratios[bm] = [r4(min(rs)), r4(max(rs))]
    score["P1"] = {"claim": "eta 0, mixing length: the 1 m shell fails for every n_s <= 0.1 n_0 with either ion model, "
                            "and the two models differ by less than 1.5 times in thickness",
                   "by_model": p1, "ratio_b_to_a_range": ratios,
                   "held": bool(all(p1[m]["all_fail"] for m in counted)
                                and all(ratios[m][1] < 1.5 for m in counted if m != "a"))}
    # P2
    p2m = {m: [min(v[2] for v in p2 if v[0] == m), max(v[2] for v in p2 if v[0] == m)] for m in maps}
    score["P2"] = {"claim": "tenfold in gamma changes thickness 2.0 to 2.3 times (low-beta part, mix1, eta 0)",
                   "by_model": p2m, "held": bool(all(2.0 <= p2m[m][0] and p2m[m][1] <= 2.3 for m in counted))}
    # P3
    p3 = {}
    for m in maps:
        cut, fits = [], []
        for rname in ("mix1", "mix2.4"):
            for n_s in N_S:
                x0 = x_of(m, rname, n_s)["x_rho0"]
                for om in (0.01, 0.03):
                    rr = x_of(m, rname, n_s, om)
                    cut.append(x0 / rr["x_rho0"])
                    if rr["fits_shell"] and rr["valid"]:
                        fits.append([rname, n_s, om, rr["x_rho0"]])
        p3[m] = {"cut_range": [r4(min(cut)), r4(max(cut))], "fits": fits,
                 "held": bool(min(cut) >= 1.4 and max(cut) <= 2.3 and {f[1] for f in fits} <= {0.1})}
    score["P3"] = {"claim": "shear of 0.01 to 0.03 Omega_i cuts the thickness 1.4 to 2.3 times, a marginal fit at "
                            "n_s 0.1 n_0 only (mix, eta 0, a 1 m)",
                   "by_model": p3, "held": bool(all(p3[m]["held"] for m in counted))}
    # P4
    p4m = {}
    for m in maps:
        vn = [r[4] for r in p4 if r[0] == m and r[3] == "n"]
        vp = [r[4] for r in p4 if r[0] == m and r[3] == "p"]
        p4m[m] = {"side_n": [min(vn), max(vn)], "side_p": [min(vp), max(vp)],
                  "held": bool(min(vn + vp) >= 0.4 and max(vn + vp) <= 0.6)}
    score["P4"] = {"claim": "a 5 keV edge at fixed heat flux cuts the low-beta part to 0.4 to 0.6 of its "
                            "uniform-temperature value (mix1, a 1 m)",
                   "by_model": p4m, "held": bool(all(p4m[m]["held"] for m in counted))}
    # P5
    rad = {(m, rn, om, n): a for m, rn, om, n, a in radius}
    p5 = {}
    for m in maps:
        r01 = [rad[(m, rn, 0.0, 0.1)] for rn in ("mix1", "mix2.4")]
        rb = [rad[(m, rn, 0.0, 1e-4)] for rn in ("mix1", "mix2.4")]
        okr = lambda v, lo, hi: all(x is not None and lo <= x <= hi for x in v)   # noqa: E731
        p5[m] = {"a_min_n_s_0.1 (mix1, mix2.4)": r01, "a_min_bare (mix1, mix2.4)": rb,
                 "held": bool(okr(r01, 1.5, 2.5) and okr(rb, 2.5, 4.0))}
    score["P5"] = {"claim": "smallest radius that fits under mixing length (shell <= a/4) is 1.5 to 2.5 m at n_s 0.1 n_0 "
                            "and 2.5 to 4 m with bare lines (n_s 1e-4)",
                   "by_model": p5, "held": bool(all(p5[m]["held"] for m in counted))}
    # kill: mixing length, a 1 m, shear <= 0.03, n_s <= 0.1, cold edge within the outcome note's 1 to 60 keV
    kr = [r for r in rows if r[ci["rule"]] in ("mix1", "mix2.4") and r[ci["a_m"]] == 1.0 and r[ci["omega_s"]] <= 0.03
          and r[ci["n_s"]] <= 0.1 and V(r)]
    in_range = [r for r in kr if r[ci["T_end_keV"]] >= 1.0]
    kill = {}
    for m in maps:
        km = [r for r in in_range if r[ci["model"]] == m]
        fit = sorted((r for r in km if r[ci["fits_shell"]]), key=lambda r: r[ci["x_rho0"]])
        best = min(km, key=lambda r: r[ci["x_rho0"]])
        kill[m] = {"n_cases": len(km), "n_fit": len(fit),
                   "fits": [[r[ci[c]] for c in ("rule", "n_s", "omega_s", "eta", "side", "x_rho0", "T_end_keV")]
                            for r in fit],
                   "thinnest": [best[ci[c]] for c in ("rule", "n_s", "omega_s", "eta", "side", "x_rho0", "T_end_keV")],
                   "kill_condition_met": len(fit) == 0}
    below = [r for r in kr if r[ci["T_end_keV"]] < 1.0 and r[ci["fits_shell"]] and r[ci["model"]] in counted]
    score["kill"] = {"claim": "no combination of shear <= 0.03 Omega_i, cold edge and n_s <= 0.1 n_0 fits 31.5 rho_i0 "
                              "under mixing length (the 1 m shell)",
                     "cases": "valid rows, mix1 and mix2.4, a 1 m, omega_s <= 0.03, n_s <= 0.1, edge T >= 1 keV",
                     "fields": ["rule", "n_s", "omega_s", "eta", "side", "x_rho0", "T_end_keV"],
                     "by_model": kill,
                     "fits_with_edge_below_1keV_counted_models": len(below),
                     "kill_condition_met": bool(all(kill[m]["kill_condition_met"] for m in counted))}

    nonmono = sum(r[ci["n_nonmono"]] for r in rows)
    noroot = sum(r[ci["n_noroot"]] for r in rows)
    res = {
        "test": "T-141 flux-matched shell model",
        "date": _dt.date.today().isoformat(),
        "script": "scripts/t141_flux_matched_shell.py", "library": "src/opentrap/fluxmatch.py",
        "git_head_at_run": git_head(),
        "inputs": {"model_a": "findings/t139_model_a_map_local_sigma.json",
                   "model_b": "findings/t139_stability_map.json (stage_E_map; stage_L_magnetised_local_sigma)",
                   "stage_L_status": linfo,
                   "map_grids": {k: {"betas": [r4(b) for b in v.betas], "drifts": [r4(d) for d in v.drifts]}
                                 for k, v in maps.items()}},
        "physics": {"rho_i0_m": fm.RHO_I0, "Omega_i0": fm.OMEGA_I0, "n0": fm.N0, "T0_keV": fm.T0_KEV,
                    "Gamma0_at_1m": fm.GAMMA0, "shell_rho0": fm.SHELL_RHO0, "shell_m": r4(fm.SHELL_M),
                    "start": "p/p_0 = 0.8", "floor": "flat 0.005 m^2/s (sensitivity table in floor_sensitivity)",
                    "k": "map's own peak k rho_i", "steps_per_efold": SPE,
                    "map_rules": "bilinear in (log d, log beta) of log gamma; power law in d off grid; beta held at the "
                                 "grid end; no-root cell gamma 1e-30, k 30"},
        "columns": [{"name": c, "meaning": m} for c, m in COLUMNS],
        "rows": rows,
        "smallest_radius": {"columns": ["model", "rule", "omega_s", "n_s", "a_min_m (shell <= a/4, eta 0; null: > 100 m)"],
                            "rows": radius},
        "P2_tenfold_growth": {"columns": ["model", "n_s", "x_below(10 gamma) / x_below(gamma)"], "rows": p2},
        "P4_5keV_edge": {"columns": ["model", "n_s", "eta for T_s 5 keV", "side", "x_below / x_below(eta 0)",
                                     "x / x(eta 0)", "x_rho0", "x_rho0 at eta 0"], "rows": p4},
        "floor_sensitivity": {"columns": ["rule", "floor"] + [f"x_rho0 n_s {n:g}" for n in N_S],
                              "note": "model a, eta 0, a 1 m", "rows": floors},
        "scores": score,
        "flags": {"integration_points_nonmonotonic": nonmono, "integration_points_no_root": noroot,
                  "rows_invalid": sum(1 for r in rows if not r[ci["valid"]]),
                  "note": "f_extrap, f_bclamp, f_E, f_a, f_none per row; beta below 0.1 (the map's lowest row) holds "
                          "the beta 0.1 row"},
        "run_seconds": round(time.time() - t0, 1),
    }
    OUT.write_text(json.dumps(res, separators=(",", ":"), default=_np_default).replace("],[", "],\n["), encoding="utf-8")
    print(f"wrote {OUT} rows {len(rows)} in {time.time() - t0:.0f} s", flush=True)
    print(json.dumps(score, indent=1, default=str)[:6000])
    return 0


if __name__ == "__main__":
    sys.exit(main())
