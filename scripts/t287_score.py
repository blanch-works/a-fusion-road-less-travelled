"""T-287 scorer: lifetimes, F = kinetic / Pastukhov, exit energies and the electron-barrier budget bracket.
Run through t287_electrons.py (mode score or run); reads logs/t287/units only."""
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from c17_batches import ROOT, digest, encode
import t271_mirror as tm
import t274_ladder as tl
import t279_paths as t9
import t287_electrons as te

T283 = ROOT/"findings/t283_budget.json"
BUDGET_ROWS = ("180/Rp0.83/mixed", "180/Rp0.3")
KINDS = ("coin", "rp1", "rp0.3", "rp0.05", "sphere")
HEADLINE = "sqrt_h_plus_h"                         # declared before production: closed gate shows an O(h) heating
FORECAST_F = {"coin": (.65, .90), "rp0.3": (.20, .40), "rp0.05": (.15, .35), "sphere": (.03, .10)}
ASTRA_F = {"coin": {6: (.69, .90), 7: (.63, .91)}, "rp1": {6: (.36, .78), 7: (.34, .80)},
           "rp0.3": {6: (.24, .48), 7: (.22, .51)}, "rp0.05": {6: (.20, .26), 7: (.18, .27)},
           "sphere": {6: (.052, 0.), 7: (.045, 0.)}}
ASTRA_TOL = {"coin": .10, "rp1": .07, "rp0.3": .045, "rp0.05": .045, "sphere": .002}
ASTRA_BUDGET = {"coin": (-25., -15.), "rp0.3": (-65., -45.), "rp0.05": (-65., -45.), "sphere": (None, None)}


def exit_energy(rates, units, x):
    """Mean u^2 - x over exits in the 16-32 window per level; a + b sqrt(h) with the batch jackknife."""
    h = 1/np.asarray(rates, float)
    W = [np.array([[u["window"]["n"], u["window"]["e"], u["window"]["e2"]] for u in units[r]], float)
         for r in rates]

    def fit(tot):
        y = tot[:, 1]/tot[:, 0]-x
        var = tot[:, 2]/tot[:, 0]-(tot[:, 1]/tot[:, 0])**2
        s = np.sqrt(var/tot[:, 0])
        return tl.wls(h, y, s, (0, .5, 1)), y, s
    tot = np.array([w.sum(0) for w in W])
    f, y, s = fit(tot)
    n = W[0].shape[0]
    reps = np.array([fit(tot-np.array([w[j] for w in W]))[0]["intercept"] for j in range(n)])
    return dict(levels=y.tolist(), se=s.tolist(), intercept=f["intercept"],
                se_jackknife=float(math.sqrt((n-1)/n*np.sum((reps-reps.mean())**2))))


def analyse(name, units):
    c = te.CASES[name]
    rates = list(te.RATES)
    batches = [np.array([u["counts"] for u in units[r]]) for r in rates]
    rows, fits = tl.gpu_fits(rates, [b.sum(0) for b in batches])
    for k, se in tl.jackknife(rates, batches).items():
        fits[k]["se_jackknife"] = se
    levels = [dict(steps_per_tau0e=r, h=1/r, **row) for r, row in zip(rates, rows)]
    n = len(units[rates[0]])*te.BATCH
    ref = t9.removed_reference(c["rt"], c["rp"], c["x"], c["sphere"])
    sigma = math.sqrt(ref*(1-ref)/n)
    cone = max(abs(1-b[:, 0].sum()/n-ref)/sigma for b in batches)
    conserve = all(np.array_equal(te.BATCH-np.cumsum(u["exits"]), u["counts"]) for r in rates for u in units[r])
    head = fits[HEADLINE]
    tau, se = head["intercept"], head["se_jackknife"]
    past = te.pastukhov(c["x"])
    return dict(case=c, batches=len(units[rates[0]]), paths_per_level=n, levels=levels, fits=fits,
                lifetime=tau, se=se, pastukhov=past, F=tau/past, F_se=se/past,
                exit=exit_energy(rates, units, c["x"]),
                removed=dict(sampled=float(1-batches[0][:, 0].sum()/n), reference=ref, worst_sigmas=float(cone),
                             within_3sigma=bool(cone <= 3)),
                exit_conservation=bool(conserve), max_relative_se=max(lv["relative_se"] for lv in levels),
                max_late_deviation=max(abs(lv["late_ratio"]-1) for lv in levels),
                monotone_in_dt=tl.monotone([lv["lifetime"] for lv in levels]))


def interp(xs, ys, x, log=True):
    xs, ys = np.asarray(xs, float), np.asarray(ys, float)
    y = np.log(ys) if log else ys
    i = int(np.clip(np.searchsorted(xs, x)-1, 0, len(xs)-2))
    v = y[i]+(y[i+1]-y[i])*(x-xs[i])/(xs[i+1]-xs[i])
    return float(np.exp(v) if log else v), bool(x < xs[0] or x > xs[-1])


def t283_inputs():
    """The consolidated T-283 constants and its stored 180 kV rows (every switch on), with the extra
    bremsstrahlung restored to each row as T-283's rows() does."""
    import t283_budget as tb
    doc = json.loads(T283.read_bytes())["budget"]
    rows = {k: dict(doc["rows"][k]["inputs"], brems=doc["brems"]["extra_MW"]) for k in BUDGET_ROWS}
    return tb.constants(), rows, {k: doc["rows"][k]["cases"] for k in BUDGET_ROWS}


def margin(c, row, phi, he="45", F=None):
    """T-283's consolidated margin (t283_budget.margin, every switch on) with the electron barrier solved from
        F(z) shape0(z) j = shape0(x0) d0.
    The right side is the Cohen electron loss rate of T-275's reference pair, a fixed normalisation; the kinetic
    loss rate at barrier z is the Cohen rate divided by F(z), so F acts on the left only. F None is F = 1.
    Copy of t283_budget.margin except that line; tests hold it to t283_budget.margin at F = 1."""
    import t275_closure as tc
    import t283_budget as tb
    ref = c["ref"]
    tau, eps, pp, ep = row["tau"], row["eps"], row["p"], row["e_pump"]
    d_s = [.5/t for t in tau]
    a = c["a"]
    j = sum(d_s)+pp+2*a*phi
    target = tc.shape(ref["x0"])*ref["d0"]
    f = (lambda z: 1.) if F is None else F
    x_e = brentq(lambda z: f(z)*tc.shape(z)*j-target, .1, 40., xtol=1e-15, rtol=1e-15, maxiter=500)
    K = ref["nt"]*ref["V"]/1e6
    lines = dict(direct_ions=K*sum(r*e for r, e in zip(d_s, eps)), pumped_ions=K*ep*pp,
                 end_electrons=K*(1+x_e)*j, local_ash_electrons=K*2*a*(1-phi)*tb.E_LOC)
    p_base = (ref["avail_full"]-ref["slope"])*ref["V"]/1e6-sum(lines.values())-40.
    e_out = tb.E_H if he == "45" else (1+2*row["x"])*tc.T_KEV
    alpha = c["D"]*(tb.E_COLD*row["f_g"]-c["e_pair"]+c["share"]*row["f_g"]-row["P_H"]*e_out)
    m = p_base+alpha-row["brems"]
    return dict(after40=m, x_e=x_e, j=j, K=K, lines=lines)


def budget(res):
    """Electron barrier at the 180 kV point on T-283's consolidated rows (R_p 0.83 mixed headline and R_p 0.3),
    the electron loss rate divided by F(x_e) (log-linear in x, extrapolation flagged). Change in x_e and in MW
    against the Cohen solve; second column adds the measured exit energy: the end-electron energy (1 + x_e) T
    becomes (x_e + delta(x_e)) T. The change is independent of the helium exit energy and the deposition."""
    c, rows, stored = t283_inputs()
    out = dict(inputs=dict(source="findings/t283_budget.json rows (every switch on), helium at 45 keV",
                           rows={k: {q: v for q, v in r.items() if q != "source"} for k, r in rows.items()},
                           note="which geometry holds for the electrons is undecided: a bracket, not a value"))
    for kind in KINDS:
        names = sorted((n for n in res if te.CASES[n]["kind"] == kind), key=lambda n: te.CASES[n]["x"])
        xs = [te.CASES[n]["x"] for n in names]
        Fs = [res[n]["F"] for n in names]
        ds = [res[n]["exit"]["intercept"] for n in names]
        F = (lambda z, xs=xs, Fs=Fs: interp(xs, Fs, z)[0])
        tab = {}
        for label, row in rows.items():
            for phi in (1., 0.):
                base, corr = margin(c, row, phi), margin(c, row, phi, F=F)
                F_at, ext = interp(xs, Fs, corr["x_e"])
                d_at, _ = interp(xs, ds, corr["x_e"], log=False)
                d_exit = -corr["K"]*corr["j"]*(d_at-1)
                dm = corr["after40"]-base["after40"]
                tab[f"{label}/phi{phi:g}"] = dict(
                    x_e_cohen=base["x_e"], x_e_kinetic=corr["x_e"], delta_x_e=corr["x_e"]-base["x_e"],
                    F_at_x_e=F_at, extrapolated=ext, delta_MW=dm, exit_minus_x_at_x_e=d_at,
                    delta_MW_exit_energy=d_exit, delta_MW_with_exit=dm+d_exit, j=corr["j"],
                    after40_MW_cohen_he45=base["after40"], after40_MW_kinetic_he45=base["after40"]+dm,
                    after40_MW_kinetic_with_exit_he45=base["after40"]+dm+d_exit,
                    t283_stored_after40_he45=stored[label][f"phi{phi:g}/he45"]["after40_MW"])
        out[kind] = dict(x=xs, F=Fs, exit_minus_x=ds, rows=tab)
    out["regression_vs_t283_MW"] = max(abs(r["after40_MW_cohen_he45"]-r["t283_stored_after40_he45"])
                                        for k in KINDS for r in out[k]["rows"].values())
    return out


def forecasts(res, bud):
    f = {}
    for kind, (lo, hi) in FORECAST_F.items():
        vals = {n: res[n]["F"] for n in res if te.CASES[n]["kind"] == kind and 5 <= te.CASES[n]["x"] <= 7}
        f[f"F_{kind}"] = dict(range=[lo, hi], values=vals, hit=all(lo <= v <= hi for v in vals.values()))
    ex = {n: res[n]["exit"]["intercept"] for n in res
          if te.CASES[n]["kind"] in ("rp1", "rp0.3", "rp0.05") and 5 <= te.CASES[n]["x"] <= 7}
    f["exit_separated"] = dict(range=[.3, .8], values=ex, hit=all(.3 <= v <= .8 for v in ex.values()))
    r = bud["rp0.3"]["rows"]["180/Rp0.3/phi1"]
    f["budget_rp0.3"] = dict(delta_x_e=r["delta_x_e"], delta_MW=r["delta_MW"],
                             hit=bool(.9 <= r["delta_x_e"] <= 1.7 and -100 <= r["delta_MW"] <= -50),
                             rule="electron R_p 0.3, T-283 180 kV R_p 0.3 row, phi = 1, F only (as declared before "
                                  "launch); the R_p 0.83 headline row is in the budget table")
    return f


def astra_forecasts(res, bud):
    """Astra desk blind forecast, notes/t287_electron_geometry.md section 1 (filed after the row was committed,
    before any result file existed), with the note's own tolerances; budget on the R_p 0.83 row (j ~ 0.10,
    x_e 6.67), phi = 1, including the exit energy."""
    f = {}
    for kind, pts in ASTRA_F.items():
        tol = ASTRA_TOL[kind]
        for x, (Fv, dv) in pts.items():
            n = f"{kind}_x{x}"
            mF, md = res[n]["F"], res[n]["exit"]["intercept"]
            f[f"F_{n}"] = dict(forecast=Fv, tolerance=tol, measured=mF, hit=bool(abs(mF-Fv) <= tol))
            dt = .15 if kind != "sphere" else None
            f[f"exit_{n}"] = dict(forecast=dv, tolerance=dt, measured=md,
                                  hit=bool(abs(md-dv) <= .15) if dt else None,
                                  rule="no tolerance stated for the sphere (forecast 0 plus a step overshoot)"
                                  if dt is None else "+-0.15 T")
    for kind, (lo, hi) in ASTRA_BUDGET.items():
        v = bud[kind]["rows"]["180/Rp0.83/mixed/phi1"]["delta_MW_with_exit"]
        f[f"budget_{kind}"] = dict(range=[lo, hi], measured=v,
                                   hit=bool(lo <= v <= hi) if lo is not None else None)
    return f


def score():
    gates = json.loads(te.GATES.read_bytes())
    if not gates["passed"] or gates["compute"] != te.compute_identity():
        raise ValueError("gates not passed for this code")
    res = {}
    for name in te.CASES:
        units = {}
        for rate in te.RATES:
            us = [te.load(f"{name}/{rate}/{b}") for b in range(te.batches(name))]
            if any(u is None for u in us):
                raise ValueError(f"missing units for {name}")
            units[rate] = [u["values"] for u in us]
        res[name] = analyse(name, units)
    anchor = res.pop("anchor_ionsoff_x5")
    on = res["coin_x5"]
    expect = te.pastukhov(5., Z=.5)/te.pastukhov(5.)
    bud = budget(res)
    seconds = sum(json.loads((te.CACHE/"units"/te.unit_file(k)).read_bytes())["seconds"] for k in te.keys())
    doc = dict(test="T-287", units="velocity sqrt(2T/m_e), time tau_0e", gates=gates, cases=res,
               anchor=dict(ions_off=anchor, ratio_off_over_on=anchor["lifetime"]/on["lifetime"],
                           cohen_ratio_off_over_on=expect),
               checks=dict(removed_within_3sigma=all(r["removed"]["within_3sigma"] for r in res.values()),
                           exit_conservation=all(r["exit_conservation"] for r in res.values()),
                           max_relative_se=max(r["max_relative_se"] for r in res.values()),
                           max_late_deviation=max(r["max_late_deviation"] for r in res.values())),
               budget=bud, forecast=forecasts(res, bud), forecast_astra=astra_forecasts(res, bud),
               gpu_seconds_units=seconds,
               sources={p.relative_to(ROOT).as_posix(): digest(p.read_bytes())
                        for p in te.CODE+[Path(__file__).resolve(), T283, ROOT/"scripts/t275_closure.py",
                                          ROOT/"scripts/t283_budget.py"]})
    data = encode(json.loads(json.dumps(doc, default=lambda o: o.item() if hasattr(o, "item") else str(o))))
    for path in (te.OUT, te.BACKUP/te.OUT.name):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        if digest(path.read_bytes()) != digest(data):
            raise ValueError(f"readback {path}")
    print(digest(data), flush=True)
    return 0
