"""T-305 scorer: F = kinetic / Pastukhov and the exit-energy excess against x per mask (parts A and B), the
three-face / two-face ratios on common paths, consistency against T-287 and the forecast score.
Reads logs/t305/units, logs/t305b/units and findings/t287_electrons.json; writes findings/t305_electrons.json.
Estimator as T-287 (t287_score): headline fit sqrt_h_plus_h on the five-level ladder, batch jackknife.
Usage (Rule W launcher, cpu slot): t305_score.py"""
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from c17_batches import ROOT, MIRROR, digest, encode
import t274_ladder as tl
import t279_paths as t9
import t287_electrons as te
import t287_score as ts
import t305_electrons as ta
import t305_threeface as tb

OUT = ROOT/"findings/t305_electrons.json"
T287 = ROOT/"findings/t287_electrons.json"
HEADLINE = ts.HEADLINE
RATES = list(te.RATES)
MASKS3 = ("two", "d1.0", "d1.25")
PRED = {"rp0.3": ({8: .205, 9: .195, 10: .185}, .015), "coin": ({8: .66, 9: .63, 10: .60}, .05),
        "rp0.05": ({8: .160, 9: .150, 10: .142}, .015)}


def fit_case(units, x, R, removed_ref):
    """units[rate] = list of tally dicts in batch order."""
    batches = [np.array([u["counts"] for u in units[r]]) for r in RATES]
    rows, fits = tl.gpu_fits(RATES, [b.sum(0) for b in batches])
    for k, se in tl.jackknife(RATES, batches).items():
        fits[k]["se_jackknife"] = se
    n = len(units[RATES[0]])*te.BATCH
    sigma = math.sqrt(removed_ref*(1-removed_ref)/n)
    cone = max(abs(1-b[:, 0].sum()/n-removed_ref)/sigma for b in batches)
    conserve = all(np.array_equal(te.BATCH-np.cumsum(u["exits"]), u["counts"]) for r in RATES for u in units[r])
    head = fits[HEADLINE]
    past = te.pastukhov(x, R)
    win = [sum(u["window"]["n"] for u in units[r]) for r in RATES]
    return dict(batches=len(units[RATES[0]]), paths_per_level=n, window_escapes_per_level=win,
                levels=[dict(steps_per_tau0e=r, **row) for r, row in zip(RATES, rows)], fits=fits,
                lifetime=head["intercept"], se=head["se_jackknife"], pastukhov=past, F=head["intercept"]/past,
                F_se=head["se_jackknife"]/past, exit=ts.exit_energy(RATES, units, x),
                removed=dict(sampled=float(1-batches[0][:, 0].sum()/n), reference=removed_ref,
                             worst_sigmas=float(cone), within_3sigma=bool(cone <= 3)),
                exit_conservation=bool(conserve),
                max_relative_se=max(lv["relative_se"] for lv in rows),
                max_late_deviation=max(abs(lv["late_ratio"]-1) for lv in rows),
                monotone_in_dt=tl.monotone([lv["lifetime"] for lv in rows]))


def load_units(mod, name):
    units = {}
    for r in RATES:
        units[r] = []
        for b in range(mod.batches(name)):
            u = mod.load(f"{name}/{r}/{b}")
            if u is None:
                raise FileNotFoundError(f"{name}/{r}/{b}")
            units[r].append(u["values"])
    return units


def paired_ratio(u_num, u_den):
    """Headline lifetime ratio num/den on common paths; delete-one-batch jackknife over the pair."""
    bn = [np.array([u["counts"] for u in u_num[r]], float) for r in RATES]
    bd = [np.array([u["counts"] for u in u_den[r]], float) for r in RATES]
    tn, td = [b.sum(0) for b in bn], [b.sum(0) for b in bd]
    full = tl.gpu_fits(RATES, tn)[1][HEADLINE]["intercept"]/tl.gpu_fits(RATES, td)[1][HEADLINE]["intercept"]
    n = bn[0].shape[0]
    reps = np.array([tl.gpu_fits(RATES, [t-b[j] for t, b in zip(tn, bn)])[1][HEADLINE]["intercept"] /
                     tl.gpu_fits(RATES, [t-b[j] for t, b in zip(td, bd)])[1][HEADLINE]["intercept"] for j in range(n)])
    return full, float(math.sqrt((n-1)/n*np.sum((reps-reps.mean())**2)))


def paired_exit_difference(u_num, u_den, x):
    """Exit excess num - den with the pair jackknife."""
    def ex(un, ud):
        return ts.exit_energy(RATES, un, x)["intercept"]-ts.exit_energy(RATES, ud, x)["intercept"]
    full = ex(u_num, u_den)
    n = len(u_num[RATES[0]])
    reps = []
    for j in range(n):
        drop = lambda u: {r: [v for i, v in enumerate(u[r]) if i != j] for r in RATES}
        reps.append(ex(drop(u_num), drop(u_den)))
    reps = np.array(reps)
    return full, float(math.sqrt((n-1)/n*np.sum((reps-reps.mean())**2)))


def score(preview=False):
    old = json.loads(T287.read_bytes())["cases"]
    res = dict(test="T-305")
    # ---- part A
    A = {}
    for name in (() if preview else ta.ORDER):
        c = ta.CASES[name]
        A[name] = dict(case=c, **fit_case(load_units(ta, name), c["x"], te.R_T,
                                            t9.removed_reference(c["rt"], c["rp"], c["x"], False)))
    res["A"] = A
    res["A_gates"] = json.loads(ta.GATES.read_bytes())
    # ---- part B
    B, ratios = {}, {}
    for name, c in tb.CASES.items():
        units = load_units(tb, name)
        per = {lab: {r: [u[lab] for u in units[r]] for r in RATES} for lab in MASKS3}
        B[name] = {}
        for lab in MASKS3:
            ref = (t9.removed_reference(c["rt"], c["rw"], c["x"], False) if lab == "two" else
                   tb.prompt_fraction(c["rt"], c["ro"], c["rw"], c["x"], float(lab[1:])))
            B[name][lab] = fit_case(per[lab], c["x"], c["rt"], ref)
        ratios[name] = {}
        for lab in MASKS3[1:]:
            q, qse = paired_ratio(per["two"], per[lab])          # tau_two / tau_three = F_three / F_two inverted
            dx, dxse = paired_exit_difference(per[lab], per["two"], c["x"])
            ratios[name][lab] = dict(F_three_over_F_two=1/q, se=qse/q**2, exit_excess_minus_two=dx, exit_se=dxse)
        B[name]["case"] = c
    res["B"] = B
    res["B_ratios"] = ratios
    res["B_gates"] = json.loads(tb.GATES.read_bytes())
    # ---- consistency: B's 5 T two-face mask is T-287's R_p 0.05 (x = 7) and A's R_p 0.05 (x = 8, 9), new streams
    cons = {}
    for x in (7, 8, 9):
        b = B[f"5T_x{x}"]["two"]
        a = old["rp0.05_x7"] if x == 7 else A.get(f"rp0.05_x{x}")
        if a is None:
            continue
        z = (b["F"]-a["F"])/math.hypot(b["F_se"], a["F_se"])
        cons[f"x{x}"] = dict(B_two_face_F=b["F"], other_F=a["F"], other="T-287" if x == 7 else "T-305 A", z=z)
    res["consistency_5T_two_face"] = cons
    # ---- table for T-296's reader: F and exit excess against x per mask (T-287 rows for x <= 7)
    table = []
    for kind in ("coin", "rp0.3", "rp0.05"):
        for x in (5, 6, 7):
            r = old.get(f"{kind}_x{x}")
            if r:
                table.append(dict(mask=kind, R_T=5., x=x, F=r["F"], F_se=r["F_se"], exit_excess=r["exit"]["intercept"],
                                  exit_se=r["exit"]["se_jackknife"], source="T-287"))
        for x in (8, 9, 10):
            r = A.get(f"{kind}_x{x}")
            if r:
                table.append(dict(mask=kind, R_T=5., x=x, F=r["F"], F_se=r["F_se"], exit_excess=r["exit"]["intercept"],
                                  exit_se=r["exit"]["se_jackknife"], source="T-305 A"))
    for name, c in tb.CASES.items():
        for lab in MASKS3:
            r = B[name][lab]
            mask = f"{c['ratios']}_two_face" if lab == "two" else f"{c['ratios']}_three_face_delta{lab[1:]}"
            table.append(dict(mask=mask, R_T=c["rt"], r_O=c["ro"], r_W=c["rw"], x=c["x"], F=r["F"], F_se=r["F_se"],
                              exit_excess=r["exit"]["intercept"], exit_se=r["exit"]["se_jackknife"],
                              source="T-305 B", F_normalised_to="pastukhov(x, R_T of the mask)"))
    res["table"] = table
    smooth = {}
    for kind in ("coin", "rp0.3", "rp0.05"):
        rows = [r for r in table if r["mask"] == kind and r["x"] >= 6]
        xs = np.array([r["x"] for r in rows], float)
        lf = tl.wls(xs-8, [math.log(r["F"]) for r in rows], [r["F_se"]/r["F"] for r in rows], (0, 1))
        ef = tl.wls(xs-8, [r["exit_excess"] for r in rows], [r["exit_se"] for r in rows], (0, 1))
        infl = max(1.0, math.sqrt(lf["chi2_per_dof"] or 1.0))
        a, b = lf["coefficients"]
        smooth[kind] = dict(x_used=xs.tolist(), lnF_fit=lf, exit_fit=ef, se_inflation=infl,
                            F_at={str(x): math.exp(a+b*(x-8)) for x in (7, 8, 9, 10, 11)},
                            F_rel_se_at_8=lf["se"]*infl, slope_per_unit_x=b,
                            exit_at={str(x): ef["coefficients"][0]+ef["coefficients"][1]*(x-8) for x in (8, 9, 10)})
    res["smooth_fit"] = smooth
    # ---- forecast
    fc = {}
    for kind, (pred, tol) in PRED.items():
        for x, p in pred.items():
            r = A.get(f"{kind}_x{x}")
            fc[f"{kind}_x{x}"] = (dict(predicted=p, tol=tol, measured=r["F"], se=r["F_se"],
                                       score="HIT" if abs(r["F"]-p) <= tol else "MISS") if r else
                                  dict(predicted=p, tol=tol, score="NOT RUN (dropped under the cap)"))
    for x in (7, 8, 9):
        q = ratios[f"3T_x{x}"]
        two = B[f"3T_x{x}"]["two"]["exit"]["intercept"]
        rows = {}
        for lab in MASKS3[1:]:
            rr = q[lab]
            rows[lab] = dict(ratio=rr["F_three_over_F_two"], loss_rate_ratio=1/rr["F_three_over_F_two"], in_range=bool(.72 <= rr["F_three_over_F_two"] <= .95),
                             exit_diff=rr["exit_excess_minus_two"], exit_within_005=bool(abs(rr["exit_excess_minus_two"]) <= .05))
        order = q["d1.0"]["F_three_over_F_two"] < q["d1.25"]["F_three_over_F_two"]
        fc[f"three_face_3T_x{x}"] = dict(rows=rows, two_face_exit=two, lower_for_delta_1=bool(order),
                                          score="HIT" if all(v["in_range"] and v["exit_within_005"] for v in rows.values())
                                          and order else "MISS")
    res["forecast"] = fc
    res["gpu_seconds"] = dict(
        A=0. if preview else sum(ta.load(k)["seconds"] for k in ta.keys()), B=sum(tb.load(k)["seconds"] for k in tb.keys()),
        A_gates=res["A_gates"]["seconds"], B_gates=res["B_gates"]["seconds"])
    res["sources"] = {p: digest((ROOT/p).read_bytes())[:16] for p in
                      ("scripts/t305_electrons.py", "scripts/t305_threeface.py", "scripts/t305_score.py",
                       "scripts/t287_electrons.py", "findings/t287_electrons.json")}
    data = encode(json.loads(json.dumps(res, default=float)))
    if preview:
        (tb.CACHE/"preview.json").write_bytes(data)
        print(json.dumps(ratios))
        print(json.dumps({k: v.get("score") for k, v in fc.items()}))
        print(json.dumps(cons))
        for row in table:
            print(row["mask"], row["x"], round(row["F"], 4), round(row["F_se"], 4), round(row["exit_excess"], 3), row["source"])
        return 0
    OUT.write_bytes(data)
    (MIRROR/"t305").mkdir(parents=True, exist_ok=True)
    (MIRROR/"t305"/OUT.name).write_bytes(data)
    if digest((MIRROR/"t305"/OUT.name).read_bytes()) != digest(data):
        raise ValueError("mirror readback")
    for row in table:
        print(f"{row['mask']:24s} x={row['x']:>4} F={row['F']:.4f}±{row['F_se']:.4f} exit={row['exit_excess']:.3f}±{row['exit_se']:.3f} {row['source']}")
    print(json.dumps(ratios))
    print(json.dumps({k: v.get("score") for k, v in fc.items()}))
    print(json.dumps({k: dict(F=v["F_at"], slope=v["slope_per_unit_x"], infl=v["se_inflation"], chi2=v["lnF_fit"]["chi2_per_dof"], exit=v["exit_at"]) for k, v in smooth.items()}))
    print(json.dumps(cons))
    print(f"done: gpu seconds {res['gpu_seconds']}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(score(preview="--preview" in sys.argv))
