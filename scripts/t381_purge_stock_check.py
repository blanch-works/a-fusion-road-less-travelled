"""T-381. Reprice archived T-377 ramp cycles, or --rerun-t376 into an isolated output and cache."""
import argparse
import hashlib
import json
import math
from pathlib import Path
from time import process_time

import numpy as np
from scipy.optimize import brentq

import t376_helium_debt_checks as B
import t377_pulsed_purge as P

ROOT = Path(__file__).resolve().parents[1]
RERUN = ROOT/"findings/t381_t376_rerun.json"
OUT = ROOT/"findings/t381_purge_stock_check.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rerun_boundary():
    """Run the original modes, keeping even their intermediate collections off the T-376 paths."""
    archive, cache = B.OUT, B.CACHE
    start = process_time()
    original = sha(archive)
    B.OUT, B.CACHE = RERUN, ROOT/"logs/t381/t376"
    try:
        B.main(["sphere"])
        for i in B.MESHES:
            B.main(["check1", "--mesh", str(i)])
        B.main(["check3"])
    finally:
        B.OUT, B.CACHE = archive, cache
    if sha(archive) != original:
        raise RuntimeError("T-376 archive changed during independent rerun")
    doc = json.loads(RERUN.read_bytes())
    old = json.loads(archive.read_bytes())
    delta = {v: np.subtract(doc["check1"][v]["mean_exit_s"], old["check1"][v]["mean_exit_s"]).tolist()
             for v in B.VARIANTS}
    pts = [p for v in doc["check1"].values() for p in v["points"]]
    spheres = doc["sphere"]["rows"]
    gates = dict(all_meshes=len(pts) == 9 and len(spheres) == 6,
                 flux=max(p["flux_error"] for p in pts+spheres) < 1e-7,
                 sphere=max(abs(p["rel_to_1d"]) for p in spheres if p["variant"] != "staircase_mid") < .01,
                 unchanged=max(abs(x) for v in ("staircase_mid", "cut_mid") for x in delta[v]) < 1e-7,
                 price=abs(doc["check3"]["after"]["min_P_ext"]-old["check3"]["after"]["min_P_ext"]) < .001,
                 comparison=len(doc["verdict_estimates_s"]) >= 2)
    doc.update(test="T-381B", original_sha256=original, driver_sha256=sha(B.HERE),
               delta_mean_exit_s=delta, gates=gates, total_cpu_s=process_time()-start)
    RERUN.write_text(json.dumps(doc, indent=1, allow_nan=False)+"\n", encoding="utf-8")
    print("T-381B", gates, delta, doc["verdict"], "CPU s", doc["total_cpu_s"])
    if not all(gates.values()):
        raise RuntimeError("T-381B control failed")


# A. The original and stock-corrected meters share the same physical control volume.
CASES = (("C3", 0), ("C3", 1), ("C3", 2), ("A2", 0))
STEADY = {"A2": 4.8, "C3": 4.52}  # notes/council20_kill_round.md, section 2, 03
TOLS = dict(legacy_MW=.001, charge=1e-10, telescope_MJ=1e-6, half_bin_MW=.05, initial_MW=.1)


def grid(unit, case, half=False):
    """Resolve every change of recorded rate, operating phase and exposed-cell release."""
    g = P.grid(case, "ramp")
    breaks = [rec[:, 1] for rec in unit["recs"].values()]
    releases = [x for width, delay in P.RELEASE for x in (width, delay, delay+width)]
    g = np.unique(np.round(np.concatenate([g, releases, *breaks]), 13))  # merge coincident float endpoints
    return np.sort(np.r_[g, .5*(g[:-1]+g[1:])]) if half else g


def he_initial(unit):
    """Reconstruct the true pre-opening inventory from the first step, including lump and prompt exits."""
    row = unit["recs"]["He"][0]
    return row[5]+row[2]-row[7]+unit["lumps"]["He"][0]


def stock(rec, col, initial, lump, released, g):
    """Integrate the post-mask stock from the first survivor state, charging the mask jump at release."""
    t = np.r_[0., rec[:, 1]]
    values = np.r_[initial-lump, rec[:, col]]
    return np.diff(np.interp(g, t, values))-released*lump


def opening(unit, case, eN, q):
    """Match the council's constant-rate solution over the open interval, including the initial loss."""
    duration = P.CASES[case]["open"]
    rec = unit["recs"]
    def removed(sp):
        r = rec[sp]
        return unit["lumps"][sp][0]+r[r[:, 1] <= duration+1e-12, 2].sum()
    fuel = .5*(removed("D")+removed("T"))
    start = he_initial(unit)
    he = rec["He"]
    end = he[np.flatnonzero(he[:, 1] <= duration+1e-12)[-1], 5]
    def endpoint(k):
        return start*math.exp(-k*duration)-q*math.expm1(-k*duration)/k
    k = brentq(lambda rate: endpoint(rate)-end, 1e-8, 1e4)
    return dict(open_s=duration, fuel=fuel, mean_fuel_kA=fuel*eN/duration/1000,
                he_start=start, he_end=end, he_out=removed("He"), he_in=q*duration,
                particle_error=abs(start+q*duration-end-removed("He")),
                effective_per_s=k, steady_per_s=STEADY[case], ratio=k/STEADY[case],
                endpoint_at_steady=endpoint(STEADY[case]))


def initial_sensitivity(unit, case, K):
    """Periodic wrap for fuel. Bound bill variation over starts anywhere in the final two-clock tail."""
    out = {}
    T = P.CASES[case]["period"]
    for sp in ("D", "T"):
        r = unit["recs"][sp]
        tail = r[r[:, 1] >= T-2*P.SPECIES[sp]["clock"]-1e-12, 6]
        out[sp] = dict(wrap=tail[-1], low=min(tail), high=max(tail),
                       max_MW=.5*K*np.max(abs(tail-tail[-1]))/T)
    out["bound_MW"] = sum(out[s]["max_MW"] for s in ("D", "T"))
    return out


def meter(f, unit, case, g, release=P.RELEASE[0], discharge=True, *, stocks=True, fuel_allowed=True):
    """Reconstruct the T-377 meter and two separate stock substitutions. All bins carry integrals."""
    c, row, m = P.CASES[case], f["r0"], f["m"]
    nend, T, op = c["ends"], c["period"], c["open"]
    K, t = m["K"], f["T_e"]/P.PL.T_I
    rec, base, lumps = unit["recs"], unit["base"], unit["lumps"]
    dt = np.diff(g)
    mid = .5*(g[:-1]+g[1:])
    win = mid < op+P.T_RAMP
    exposed = P.spread(g, 1., *release, nend == 2)
    def outgoing(s, col):
        return P.cum(rec[s], col, g)+lumps[s][col-2]*exposed
    ion = .5*(outgoing("D", 2)+outgoing("T", 2))
    energy = .5*(outgoing("D", 3)+outgoing("T", 3))
    he = outgoing("He", 2)
    d0 = .5*(base["D"]["loss"]+base["T"]["loss"])
    e0 = .5*(base["D"]["lossE"]+base["T"]["lossE"])
    plug = (nend*f["dU"]*1e3/P.E_PLUG/f["eN"]) if discharge else 0.
    j = f["d"]-d0+ion/dt+2*(m["a"]-f["q"])+2*he/dt+plug/op*(mid < op)
    if not np.all(j > 0):
        raise ValueError("nonpositive electron current")
    y = P.y_vec(j, f["T_e"], m)
    pe = K*t*j*(1+y)
    slope = np.clip((mid-op)/P.T_RAMP, 0., 1.)
    rho = (1-slope)/f["ratio"]+slope
    down = .5*nend*(1-rho**2)
    Fe = row["F_e2"]+pe-row["P_e2"]+down*(row["drag"]-row["plug_rad"])
    old_he = m["D"]*((1+2*f["x"])*P.PL.T_I-45.)*f["P_H_ledger"]
    Fi = row["F_i"]-old_he+K*((P.cum(rec["He"], 4, g)+energy)/dt-e0)
    common = (row["P_beam"]*((1-down) @ dt)+nend*f["dU"])/T+P.ANCHOR
    def paid(bins):
        return np.maximum(bins, 0.).sum()/T
    electron, ions = Fe*dt, Fi*dt
    reference = common+paid(electron)+paid(ions)
    bill = dict(original=reference)
    if not stocks:
        return bill
    hi = he_initial(unit)
    dn = rec["He"][-1, 5]-hi
    dWe = 3*K*t*stock(rec["He"], 5, hi, lumps["He"][0], exposed, g)
    bill["electron_only"] = common+paid(electron+dWe)+paid(ions)
    residual = abs(dWe.sum()-3*K*t*dn)
    fuel_diag = {}
    if fuel_allowed:
        parts = [stock(rec[s], 6, rec[s][-1, 6], lumps[s][1], exposed, g)*(.5*K) for s in ("D", "T")]
        dW = parts[0]+parts[1]
        residual = max(residual, *(abs(a.sum()) for a in parts))
        bill["fuel"] = common+paid(electron)+paid(ions+dW)
        bill["both_diagnostic"] = common+paid(electron+dWe)+paid(ions+dW)
        fuel_diag = dict(fuel_stock_open_refill_MJ=dW[win].sum(),
                         fuel_stock_open_MJ=dW[mid < op].sum(),
                         fuel_open_refill_paid_MW=paid((ions+dW)[win])-paid(ions[win]),
                         fuel_closed_paid_MW=paid((ions+dW)[~win])-paid(ions[~win]))

    # Independent full-cycle charge totals from raw records. Include the observed inventory drift.
    def raw_loss(s):
        return rec[s][:, 2].sum()+lumps[s][0]
    fuel = (f["d"]-d0)*T+.5*(raw_loss("D")+raw_loss("T"))
    fast, thermal = 2*(m["a"]-f["q"])*T, 2*raw_loss("He")
    got = j @ dt
    charge = dict(integral=got, adjusted_fuel=fuel, fast=fast, thermal=thermal, plug=plug,
                  he_drift=dn, raw_error=abs(got-(fuel+fast+thermal+plug)),
                  birth_error=abs(got-(fuel+2*m["a"]*T-2*dn+plug)))
    return dict(MW=bill, charge=charge, min_y=y.min(), max_j=j.max(),
                electron_stock_open_refill_MJ=dWe[win].sum(), **fuel_diag,
                electron_cycle_MJ=dWe.sum(), electron_expected_MJ=3*K*t*dn,
                telescope_MJ=residual)


def legacy(f, unit, case, mesh, archived):
    row = archived["rows"][case+"_ramp"]
    target = (row if mesh == 0 else row[f"mesh{mesh}"])["worst"]
    g = P.grid(case, "ramp")
    first = meter(f, unit, case, g, stocks=False)["original"]+P.STRESS
    by_driver = P.price(f, unit, "ramp", case, P.RELEASE[0], True, P.STRESS)["P_total"]
    error = max(abs(first-target), abs(by_driver-target))
    if error >= TOLS["legacy_MW"]:
        raise RuntimeError(f"Legacy gate failed {case} mesh {mesh}: {first}, {by_driver}, {target}")
    return dict(target=target, reconstructed=first, driver=by_driver, error_MW=error)


def examine(f, unit, case):
    """The scored comparison holds the original release choice fixed. Keep the full timing envelope."""
    op = opening(unit, case, f["eN"], f["q"])
    start = initial_sensitivity(unit, case, f["m"]["K"])
    fuel_allowed = bool(start["bound_MW"] < TOLS["initial_MW"])
    g, fine = (grid(unit, case, half) for half in (False, True))
    checks = dict(charge=op["particle_error"], telescope_MJ=0., half_bin_MW=0., initial_MW=start["bound_MW"])
    trials = []
    for release in P.RELEASE:
        for dd in (False, True):
            row = meter(f, unit, case, g, release, dd, fuel_allowed=fuel_allowed)
            sub = meter(f, unit, case, fine, release, dd, fuel_allowed=fuel_allowed)
            for r in (row, sub):
                ch = r["charge"]
                checks["charge"] = max(checks["charge"], ch["raw_error"], ch["birth_error"])
                checks["telescope_MJ"] = max(checks["telescope_MJ"], r["telescope_MJ"])
            move = max(abs(v-sub["MW"][k]) for k, v in row["MW"].items())
            checks["half_bin_MW"] = max(checks["half_bin_MW"], move)
            # Direct T-377 price for the release control isolates timing from the new grid.
            old = P.price(f, unit, "ramp", case, release, dd, 0.)["P_total"]
            trials.append(dict(width_ms=release[0]*1e3, delay_ms=release[1]*1e3, discharge=dd,
                               legacy_grid_no_stress_MW=old, half_bin_MW=move, **row))

    def prices(trial):
        return {k: v+(P.STRESS if trial["discharge"] else 0.) for k, v in trial["MW"].items()}
    clean, adverse = prices(trials[0]), prices(trials[1])
    worst = {k: max(prices(t)[k] for t in trials) for k in clean}
    return dict(opening=op, start_sensitivity=start, fuel_allowed=fuel_allowed,
                checks=checks, clean_MW=clean, adverse_MW=adverse,
                max_over_timing_MW=worst, trials_no_stress=trials)


def decide(curve, checks_ok):
    if not checks_ok:
        return "unresolved"
    if curve["passes"] and curve["richardson_observed"] is not None:
        return "no"
    if curve["richardson_observed"] is not None and min(curve["values"][-1], *curve["spread"]) > P.H2:
        return "yes"
    return "unresolved"


def run_stock():
    start = process_time()
    archive = json.loads(P.OUT.read_bytes())
    f = P.filed()
    paths = [Path(__file__), P.HERE, P.OUT, P.T350J, P.T362J]
    records, rows = {}, {}
    # Every reproduction must pass before any altered pricing is attempted.
    for case, mesh in CASES:
        key = P.unit_key(case, "ramp", mesh, P.NLEV)
        paths.extend(P.UNITS/(key+ext) for ext in (".npz", ".json"))
        unit = P.load(key)
        if not unit or not unit["converged"]:
            raise ValueError(f"Missing or incomplete {key}")
        records[key] = unit
        rows[key] = dict(legacy=legacy(f, unit, case, mesh, archive))
        print(key, rows[key]["legacy"], flush=True)
    worst = {k: 0. for k in TOLS}
    for key, unit in records.items():
        row = rows[key]
        row.update(examine(f, unit, key.split("_")[0]))
        for k, v in dict(row["checks"], legacy_MW=row["legacy"]["error_MW"]).items():
            worst[k] = max(worst[k], v)
        print(key, row["adverse_MW"], row["checks"], flush=True)
    gates = {k: bool(worst[k] < v) for k, v in TOLS.items()}
    held = [key for key, row in rows.items() if not row["fuel_allowed"]]
    # A2 supplies count and release controls only. Its fuel stock cannot enter a C3 mesh sequence.
    c3_ok = all(v for k, v in gates.items() if k != "initial_MW") and not any(k.startswith("C3") for k in held)
    curves = {}
    for label in ("adverse_MW", "clean_MW", "max_over_timing_MW"):
        curves[label] = {arm: P.three_mesh(*(rows[f"C3_ramp_m{i}"][label][arm] for i in range(3)), P.H2)
                         for arm in rows["C3_ramp_m2"][label]
                         if all(arm in rows[f"C3_ramp_m{i}"][label] for i in range(3))}
    direction = decide(curves["adverse_MW"].get("fuel"), c3_ok)
    doc = dict(test="T-381A", sources={p.relative_to(ROOT).as_posix(): sha(p) for p in paths},
               limit_MW=P.H2, anchor_MW=P.ANCHOR, stress_MW=P.STRESS,
               score="adverse_MW.fuel at 0.25 ms, zero delay. Electron stock is diagnostic only.",
               initial_method="Fuel wraps at final stock, varied over last two clock times. He from first-step balance.",
               rows=rows, curves=curves, tolerances=TOLS, maxima=worst, gates=gates,
               held_fuel_stock=held, c3_miss_direction_survives=direction, cpu_s=process_time()-start)
    OUT.write_text(json.dumps(doc, indent=1, allow_nan=False, default=float)+"\n", encoding="utf-8")
    print("miss direction survives:", direction, "CPU s", doc["cpu_s"], "gates", gates)
    if held:
        print("Stock stop (no kinetic repeat):", held)
    if not c3_ok:
        raise RuntimeError("T-381A C3 unscored, see maxima. No kinetic repeat.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rerun-t376", action="store_true")
    if parser.parse_args().rerun_t376:
        rerun_boundary()
    else:
        run_stock()
