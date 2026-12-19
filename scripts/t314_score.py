"""T-314 scorer (CPU): gates, late rates with 95% intervals, populations, resolution agreement, and the section 6.1
park / advance rules with the memo's power ruler (815 MW per m2/s conductive, 2,040 convective).

Reads logs/t314 (units, groups, plan, projection, run log); writes findings/t314_return_transport.json (mirror D).
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
import t314_return_transport as t14  # noqa: E402

OUT = t14.ROOT/"findings/t314_return_transport.json"
RULER = dict(conductive_MW_per_m2s=815., convective_MW_per_m2s=2040.)
PARK, ADVANCE = .10, .05
DECIDING = ("Ep20", "Em20", "shear")
FORECAST = dict(astra="smaller of +-20 kV/m, larger-species 10-20 ms scale 0.05 (0.01-0.25) m2/s",
                chair=dict(E0="under 0.02", pm20="0.03-0.15", peak="above 0.10", shear="0.02-0.08"))


def load(udir=None):
    udir = udir or t14.CACHE/"units"
    rows = {}
    for p in sorted(udir.glob("*.json")):
        if p.name in ("partial_seconds.json", "shear_sign.json"):
            continue
        rows[p.stem] = json.loads(p.read_text())
    return rows


def window(u):
    """The late window if the unit ran 20 ms, else the 0-5 ms scale."""
    r = u["rates"]
    return ("10-20ms", r["10-20ms"]) if "10-20ms" in r else ("0-5ms", r["0-5ms"])


def x_window(R, r0, snaps, t1, t2):
    i2 = snaps.index(t2)
    d = R[:, i2]-(r0 if t1 == 0. else R[:, snaps.index(t1)])
    return d*d/(2*(t2-t1))


def resolution(units, udir, pools_w):
    """Paired .10 m vs .05 m on identical starts: difference of per-path increments, jackknife SE (as T-306)."""
    import t306_efield as t6
    out = {}
    for k in units:
        if not k.endswith("_fine"):
            continue
        base = k[:-5]
        if base not in units:
            continue
        uf, ub = units[k]["value"], units[base]["value"]
        sp = base.split("_")[-1]
        snaps_f = list(t6.snaps_for(sp, uf["t_end"]))
        snaps_b = list(t6.snaps_for(sp, ub["t_end"]))
        t1, t2 = (1e-2, 2e-2) if uf["t_end"] >= 2e-2-1e-12 else (0., 5e-3)
        Af, Ab = np.load(udir/f"{k}.npz"), np.load(udir/f"{base}.npz")
        xf = x_window(Af["R"], Af["r0"], snaps_f, t1, t2)
        xb = x_window(Ab["R"], Ab["r0"], snaps_b, t1, t2)
        w, grp = pools_w[sp]
        allm = w > 0
        d, se = t6.estimate(xb-xf, w, grp, allm)
        Df, sef = t6.estimate(xf, w, grp, allm)
        Db, seb = t6.estimate(xb, w, grp, allm)
        tol = max(.01, 2*se)
        out[base] = dict(window=f"{t1*1e3:g}-{t2*1e3:g}ms", D_010=Db, se_010=seb, D_005=Df, se_005=sef,
                         diff=d, paired_se=se, tolerance=tol, agree=bool(abs(d) <= tol))
    return out


TRIM_FRACS = (.005, .01, .02, .05)


def robust(units, udir, pools_w):
    """Conservative bounds for heavy tails: the window increments are non-negative, so zeroing the largest weighted
    contributions (top fraction of paths) can only lower the mean; jackknife SE on the trimmed values."""
    import t306_efield as t6
    out = {}
    for k, u in units.items():
        if k.endswith("_fine") or k.startswith("group_"):
            continue
        v = u["value"]
        sp = k.rsplit("_", 1)[1]
        snaps = list(t6.snaps_for(sp, v["t_end"]))
        t1, t2 = (1e-2, 2e-2) if v["t_end"] >= 2e-2-1e-12 else (0., 5e-3)
        Z = np.load(udir/f"{k}.npz")
        x = x_window(Z["R"], Z["r0"], snaps, t1, t2)
        w, grp = pools_w[sp]
        allm = w > 0
        order = np.argsort(-(w*x))
        rows = {}
        for f in TRIM_FRACS:
            xt = x.copy()
            xt[order[:int(math.ceil(f*len(x)))]] = 0.
            D, se = t6.estimate(xt, w, grp, allm)
            rows[f"{f:g}"] = dict(D=D, lo95=D-1.96*se, hi95=D+1.96*se, ess=t6.tail(xt, w, allm)["ess"],
                                  largest_share=t6.tail(xt, w, allm)["largest_share"])
        top = order[:int(math.ceil(.01*len(x)))]
        lab = np.repeat(LABELS, 2)
        eT = np.repeat(ENERGY[sp], 2)
        cnt = Z["cnt"]
        tot = np.sum((w*x)[allm])
        out[k] = dict(window=f"{t1*1e3:g}-{t2*1e3:g}ms", trimmed=rows,
                      top1pct=dict(paths=int(len(top)), share=float(np.sum((w*x)[top])/tot),
                                   strata={nm: int((lab[top] == nm).sum()) for nm in np.unique(lab)},
                                   mean_E_over_T=float(eT[top].mean()), all_mean_E_over_T=float(eT.mean()),
                                   interrupted_visits_mean=float(cnt[top, 4].mean()),
                                   all_interrupted_visits_mean=float(cnt[:, 4].mean()),
                                   transits_mean=float((cnt[top, 2]+cnt[top, 3]).mean()),
                                   all_transits_mean=float((cnt[:, 2]+cnt[:, 3]).mean()),
                                   wall=int((Z["ev"][top, 1] >= 0).sum())))
    return out


def _labels():
    names = [s[0] for s in __import__("t293_orbits").STRATA]
    lab = []
    for nm in names:
        lab += [nm]*t14.ALLOC[nm]
    return np.array(lab+["control"]*t14.ALLOC["control"])


def _energies():
    import t293_orbits as m
    import t309_resonance as t9
    return {sp: t9.energies(sum(t14.ALLOC.values()), m.STREAM0+t14.SEED_OFF+20+j)[1] for j, sp in enumerate(t14.SPECIES)}


LABELS = _labels()
ENERGY = _energies()


def weights_from_log(log):
    """Weights and groups per species rebuilt from the run log's strata (labels are fixed by ALLOC order)."""
    import t306_efield as t6
    labels = []
    names = [s[0] for s in __import__("t293_orbits").STRATA]
    for nm in names:
        labels += [nm]*t14.ALLOC[nm]
    labels += ["control"]*t14.ALLOC["control"]
    labels = np.array(labels)
    out = {}
    for sp in t14.SPECIES:
        _, w, grp = t6.weights(labels, log["strata"][sp]["probs"])
        out[sp] = (w, grp)
    return out


def score(udir=None):
    udir = udir or t14.CACHE/"units"
    rows = load(udir)
    log = json.loads((t14.CACHE/"run_log.json").read_text())
    plan = json.loads(t14.PLAN.read_text())
    units = {k: v for k, v in rows.items() if not k.startswith("group_")}
    groups = {k[6:]: v for k, v in rows.items() if k.startswith("group_")}
    reg, kin = groups["regression"]["value"], groups["kinematics"]["value"]
    gates = dict(regression=dict(passed=reg["passed"], arrays_identical=reg["arrays_identical"], unit=reg["unit"]),
                 uniform_tube=kin["uniform_tube"], rotation={k: kin["rotation"][k] for k in
                                                            ("linear", "r4", "same_direction", "passed")},
                 arc_kicks={k: v for k, v in kin["arc_kicks"].items() if k != "rows"},
                 time_reversal=kin["time_reversal"],
                 lorentz={k: kin["lorentz"][k]["passed"] for k in ("legendre_decay", "isotropy", "narrow_escape")},
                 monitors={sp: kin[f"monitor_{sp}"] for sp in t14.SPECIES})
    prod = {k: v["value"] for k, v in units.items() if not k.endswith("_fine")}
    gates["production_monitors"] = dict(
        max_energy_drift=max(u["max_energy_drift"] for u in prod.values()),
        bad_g3=sum(u["bad_g3"] for u in prod.values()),
        bpar_steps_outside=sum(u["bpar_steps_outside"] for u in prod.values()),
        max_bpar_dev=max(u["max_bpar_dev"] for u in prod.values()))
    pw = weights_from_log(log)
    res = resolution(units, udir, pw)
    rob = robust(units, udir, pw)
    table = {}
    for k, u in sorted(prod.items()):
        name, sp = k.rsplit("_", 1)
        win, r = window(u)
        tl = r["tail"]
        decision_ok = bool(tl["ess"] >= 100 and tl["largest_share"] < .05 and r["split_half_agree"]
                           and (name not in DECIDING or (k in res and res[k]["agree"])))
        table[k] = dict(case=name, species=sp, field_kVm=u["field"]/1e3, shape=u["shape"], t_end_ms=u["t_end"]*1e3,
                        window=win, D=r["D"], lo95=r["lo95"], hi95=r["hi95"], D_heat=r["D_heat"],
                        se_heat=r["se_heat"], share=r["share"], share_heat=r["share_heat"], ess=tl["ess"],
                        largest_share=tl["largest_share"], split_half_agree=r["split_half_agree"],
                        scale_0_5ms=u["rates"]["0-5ms"]["D"], scale_0_5ms_se=u["rates"]["0-5ms"]["se"],
                        rate_5_10ms=u["rates"].get("5-10ms", {}).get("D"), flags=u["flags"],
                        lost_wall_envelope=u["lost_wall_envelope"], lost_wall_centre=u["lost_wall_centre"],
                        cross_a=u["lost_cross_a"], wall_windows=u["wall_envelope_windows"], kicks=u["kicks"],
                        kinetic_change=u.get("kinetic_change"), resolution=res.get(k),
                        decision_quality=decision_ok,
                        power_MW=dict(conductive=r["D"]*RULER["conductive_MW_per_m2s"],
                                      convective=r["D"]*RULER["convective_MW_per_m2s"],
                                      heat_conductive=r["D_heat"]*RULER["conductive_MW_per_m2s"]))
    def case_rows(name):
        return [table[f"{name}_{sp}"] for sp in t14.SPECIES if f"{name}_{sp}" in table]
    park_each = {}
    for name in DECIDING:
        rr = case_rows(name)
        park_each[name] = bool(rr and any(q["lo95"] > PARK for q in rr))
    park = bool(all(park_each.values()))
    adv_cases = []
    for name in sorted({q["case"] for q in table.values()}):
        rr = case_rows(name)
        if len(rr) == 2 and all(q["window"] == "10-20ms" and q["hi95"] < ADVANCE
                                and not q["flags"].get("growing_wall_flux", False) for q in rr):
            adv_cases.append(name)
    verdict = "park" if park else ("advance" if adv_cases else "intermediate")
    park_trim = {name: {f"{f:g}": bool(any(rob[f"{name}_{sp}"]["trimmed"][f"{f:g}"]["lo95"] > PARK
                                           for sp in t14.SPECIES if f"{name}_{sp}" in rob)) for f in TRIM_FRACS}
                 for name in DECIDING if f"{name}_D" in rob}
    quality = {name: all(table[f"{name}_{sp}"]["decision_quality"] for sp in t14.SPECIES if f"{name}_{sp}" in table)
               for name in DECIDING}
    larger = {name: max(case_rows(name), key=lambda q: q["D"]) for name in {q["case"] for q in table.values()}}
    ruler = {name: dict(species=q["species"], D=q["D"], window=q["window"], conductive_MW=q["power_MW"]["conductive"],
                        convective_MW=q["power_MW"]["convective"]) for name, q in larger.items()}
    pm20 = [larger[n] for n in ("Ep20", "Em20") if n in larger]
    smaller20 = min(pm20, key=lambda q: q["D"]) if pm20 else None
    fc = dict(astra=dict(text=FORECAST["astra"], value=smaller20["D"] if smaller20 else None,
                         case=smaller20["case"] if smaller20 else None,
                         inside=bool(smaller20 and .01 <= smaller20["D"] <= .25),
                         central_ratio=smaller20["D"]/.05 if smaller20 else None),
              chair=dict(E0=dict(value=larger["E0"]["D"], window=larger["E0"]["window"],
                                 hit=bool(larger["E0"]["D"] < .02)),
                         pm20={n: dict(value=larger[n]["D"], hit=bool(.03 <= larger[n]["D"] <= .15)) for n in
                               ("Ep20", "Em20") if n in larger},
                         peak=dict(value=larger["Epk"]["D"], window=larger["Epk"]["window"],
                                   hit=bool(larger["Epk"]["D"] > .10)) if "Epk" in larger else None,
                         shear=dict(value=larger["shear"]["D"], hit=bool(.02 <= larger["shear"]["D"] <= .08))
                         if "shear" in larger else None))
    doc = dict(test="T-314", question="Do locally closed returns still throw thermal ions out under rotation?",
               framing="kinematic screen of the T-312 circuit in a round vacuum tube with no stabiliser and an "
                       "unchecked centring problem (notes/t315_return_stability.md): a fail parks the geometry, a "
                       "pass earns no design credit",
               plan=plan, projection=log["projection"], run_level=log["chosen_level"],
               applied_trims=[t for t in t14.TRIMS[:log["chosen_level"]] if not (log.get("keep_pm10") and "10" in t)],
               keep_pm10=log.get("keep_pm10"), run_status=log.get("status"),
               twin_t_end_ms=log["twin_t_end"]*1e3, shear=log["shear"], strata=log["strata"], nu_u1=log["nu_u1"],
               gates=gates, resolution=res, robust=rob, park_trimmed=park_trim, decision_quality=quality,
               table=table, park_each=park_each, advance_cases=adv_cases,
               verdict=verdict, ruler=ruler, ruler_units=RULER, forecast=fc,
               gpu=dict(active_s=log["active_seconds"], interrupted_s=log["interrupted_seconds"],
                        minutes=log["gpu_minutes"],
                        projected_min=log["projection"]["variants"][log["chosen_level"]]["total_min"]),
               trust="PRELIMINARY: one sweep of 1,024 sign pairs per species and field; a 20 ms survivor is no "
                     "confinement-time measurement")
    return doc


def main():
    doc = score()
    t14.write_json(OUT, doc, t14.BACKUP/"t314_return_transport.json")
    brief = {k: dict(D=v["D"], lo95=v["lo95"], hi95=v["hi95"], window=v["window"], ok=v["decision_quality"])
             for k, v in doc["table"].items()}
    print(json.dumps(dict(verdict=doc["verdict"], park_each=doc["park_each"], advance=doc["advance_cases"],
                          table=brief, resolution=doc["resolution"], gpu=doc["gpu"]), default=float, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
