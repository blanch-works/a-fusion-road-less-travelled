"""T-387. Recheck the W2 first-contact selector and RF anchor using saved roots and paths.

CPU only, through scripts/launch.py --self-reporting. No frequency or wavenumber search.
Each grid and RF variant is checkpointed in the output. The report interprets the saved numbers.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import sys
import time

import numpy as np

from c17_batches import ROOT, MIRROR, digest, encode
import t346_rf_anchor as rf
import t356_alpha_waves as waves
import t358_first_contact as contact
import t364_exit_pocket_gate as gate
from opentrap.runctl import Phase, PauseRequest, RunReporter, lower_priority


HERE = Path(__file__).resolve()
OUT = ROOT / "findings/t387_review5_checks.json"
WAVES = MIRROR / "t364/t364_waves_full.json"
GRIDS = (160, 320)
WIDTHS = ("base", "double", "stress")
MARK = 0.88
RESOLUTION = 1e-14
REPLAY = {"old": .79597112, "funded_filtered": .64874310, "funded": .92127222, "all": .97809990}
RF_MODES = ("stored", "alternating", "aligned", "alternating_aligned")
LEADERS = {"closed": 126.079, "open": 314.297}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def passes(electron, fuel):
    """A measured zero fuel fraction is admissible. Missing fractions fail closed."""
    return (electron is not None and fuel is not None and
            gate.E_SHARE <= electron <= 1 and 0 <= fuel < gate.F_SHARE)


def work(Q, e, omega):
    """Reduced real-frequency work. Remove the reactive tensor before projection."""
    loss = (Q - Q.conj().T) / (2j)
    return float(omega * np.vdot(e, loss @ e).real)


def shares(power):
    drive = -power["alpha"]
    require(drive > 0 and all(math.isfinite(p) for p in power.values()), "invalid species work")
    fuel = max(0., power["D"]) + max(0., power["T"])
    electron = max(0., power["e"])
    total = electron + fuel
    if total / drive < RESOLUTION:
        return None, None, total / drive
    return electron / total, fuel / total, total / drive


def line_id(w):
    return f"{w:.8f}"


def rebuild_lines(archive, saved, check):
    """Re-evaluate the tensors at the ten frozen frequencies. Keep validity separate from selection."""
    waves.t360_register(waves.T364_ROWS)
    host = gate.W2_HOST
    hand = archive["hand"][host]
    frac, te = hand["frac_used"], hand["T_e"]
    require(hand == saved["host"]["fraction"] and saved["host"]["mask"] == gate.W2_MASK
            and saved["helium"]["mark"] == MARK, "W2 host or mask changed")
    items, stops, _ = contact.read_rows(archive, [(host, frac)], expect={})
    require(not stops and len(items) == len(saved["lines"]) == 10, f"archive mismatch {stops}")
    by_w = {line["w"]: line for line in saved["lines"]}
    model = waves.build(host, frac, "slowing")
    electron = waves.species(host, frac)["e"]
    om = waves.scales(host)["OmA"]
    raw_time = contact.slow_time(te, .5-frac)
    contact.configure(1.25, 300., 2.30 * raw_time / contact.slow_time(30., .5))
    require(abs(raw_time - saved["slow_time_s"]) < 1e-9 and abs(contact.T_SLOW - saved["t_slow"]) < 1e-9,
            "raw integral or calibrated slowing clock changed")
    lines, diagnostics = {}, {}
    for item in items:
        check()
        r = item["row"]
        key, line = line_id(r["w"]), by_w[r["w"]].copy()
        require(key not in lines and item["ok_archive"] and line["valid"]
                and all(r[k] == line[k] for k in ("n", "g", "kperp", "kpar")), f"line mismatch {key}")
        omega = complex(r["w"], r["g"]) * om
        kp, kz = r["kperp"], r["kpar"]
        info = model.polarization_and_power(omega, kp, kz)
        require(info["min_singular_ratio"] < 1e-9 and info["closure_rel_error"] < 1e-4,
                f"frozen root failed closure {key}")
        e = info["e_hat"]
        _, tensor = model.wave_matrix(complex(omega.real), kp, kz)
        power = {s: work(q, e, omega.real) for s, q in tensor.items()}
        ee, dt, ratio = shares(power)
        old = r["phys"]["diss"]
        require((line["eta_e"], line["eta_DT"]) == (old["eta_e"], old["eta_DT"]),
                f"original shares inconsistent {key}")
        phase = omega.real / (abs(kz) * waves.C_LIGHT)
        # At superluminal phase speed the n=0 pole is outside the Juttner support.
        # For 0 < omega < |Omega_e| the nearest nonzero harmonic bounds every
        # Maxwellian cyclotron residue by the same exp(-zeta_min**2) factor.
        zmin = (electron.omega_c(1.25) - omega.real) / (abs(kz) * electron.v_th)
        if phase >= 1:
            require(zmin > 26 and abs(power["e"] / power["alpha"]) < RESOLUTION and ee is None,
                    f"unexpected superluminal dissipation {key}")
        else:
            require(ee is not None and max(abs(ee-old["eta_e"]), abs(dt-old["eta_DT"])) <= 1e-5,
                    f"resolved share changed {key}")
        # Recover the same normalised polarisation and trapping amplitude as T-358.
        e = e / np.linalg.norm(e)
        e = e * np.exp(-1j * np.angle(e[np.argmax(abs(e))]))
        line["e"] = [[float(x.real), float(x.imag)] for x in e]
        cstar, _ = contact.cstar(line)
        require(abs(cstar / line["cstar"] - 1) < 1e-8, f"trapping scale changed {key}")
        require(line["funded_leak"] == (line["two_gamma"] > line["nu_out"]), "funding mismatch")
        diagnostics[key] = dict(n=r["n"], w=r["w"], kpar=kz, kperp=kp, funded=line["funded_leak"],
                                phase_over_c=phase, min_nonzero_e_zeta=zmin,
                                cyclotron_exponential=math.exp(-zmin**2), old_work=old["P"],
                                old_e=old["eta_e"], old_fuel=old["eta_DT"], work=power,
                                positive_absorption_over_drive=ratio, eta_e=ee, eta_DT=dt,
                                resolved=ee is not None)
        lines[key] = line
    return lines, diagnostics


def line_sets(lines, diag, saved):
    # The archived IDs define the historical control independently of the corrected selector.
    def archived(name):
        return [line_id(w) for _, w in saved["sets"][name]]

    old = [line_id(s["w"]) for s in gate.shares(list(lines.values())) if s["ok"]]
    zero = [k for k, d in diag.items() if passes(d["old_e"], d["old_fuel"])]
    fixed = [k for k, d in diag.items() if passes(d["eta_e"], d["eta_DT"])]
    unresolved = [k for k, d in diag.items() if not d["resolved"]]
    optimistic = [k for k in lines if k in fixed or k in unresolved]
    funded = [k for k, d in diag.items() if d["funded"]]
    filtered = [k for k in funded if k in fixed]
    require(old == archived("all_shares_ok") and list(lines) == archived("all")
            and funded == archived("funded") and filtered == archived("funded_shares_ok"),
            "archived W2 membership mismatch")
    require(len(old) == 6 and len(zero) == 8 and len(fixed) == 6 and optimistic == zero
            and set(zero)-set(old) == {"1.05133666", "4.16462186"}
            and set(unresolved) == {"1.01896935", "3.05667552"}, "unexpected selector delta")
    return dict(old=old, funded_filtered=filtered, funded=funded, all=list(lines),
                zero_only=zero, corrected=fixed, optimistic=optimistic, unresolved=unresolved)


def decision(value, shift):
    if abs(value - MARK) <= max(1e-6, shift):
        return "unresolved"
    return "clears" if value >= MARK else "misses"


def score_pair(pair):
    """T-358 pads the fine score by 0.02 plus the largest shift across all three variants."""
    values = {n: {v: pair[str(n)][v]["exit150_hi"] for v in WIDTHS} for n in GRIDS}
    shifts = {v: abs(values[320][v] - values[160][v]) for v in WIDTHS}
    source = max(shifts, key=shifts.get)
    drift = shifts[source]
    padded = {str(n): max(d["base"], d["double"]) + drift + .02 for n, d in values.items()}
    ref = contact.bounds({n: pair[str(n)] for n in GRIDS}, "exit150_hi", (MARK,))
    require(abs(padded["320"] - ref["bound_no_stress"]) < 1e-12, "padding mismatch")
    verdicts = {n: decision(v, drift) for n, v in padded.items()}
    return dict(scores=pair, shifts=shifts, drift=drift, drift_source=source,
                padded=padded, padded_shift=abs(padded["320"] - padded["160"]),
                verdicts=verdicts, verdict=verdicts["320"] if len(set(verdicts.values())) == 1 else "unresolved")


def transform(vectors, mode):
    """Parallel transport along the saved path without changing any vector's norm."""
    v = np.array(vectors, dtype=complex, copy=True)
    if mode.startswith("alternating"):
        v[1::2] *= -1
    if mode.endswith("aligned"):
        for i in range(1, len(v)):
            z = np.vdot(v[i-1], v[i])
            require(abs(z) > 1e-14, f"zero or unresolved adjacent overlap at node {i}")
            v[i] *= z.conjugate() / abs(z)
    return v


def path_variant(prop, mode, stats):
    path = prop["path"]
    v = transform([[complex(*z) for z in p["e"]] for p in path], mode)
    require(np.max(abs(np.linalg.norm(v, axis=1)-1)) < 1e-12, "non-unit saved polarisation")
    if len(path) > 1:
        overlaps = (v[:-1].conj() * v[1:]).sum(axis=1)
        stats["min_abs_overlap"] = min(stats["min_abs_overlap"], float(min(abs(overlaps))))
        stats["max_imag_overlap"] = max(stats["max_imag_overlap"], float(max(abs(overlaps.imag))))
        stats["nonpositive_real"] += int(np.count_nonzero(overlaps.real <= 0))
    stats["paths"] += 1
    return dict(prop, path=[dict(p, e=[[x.real, x.imag] for x in vec]) for p, vec in zip(path, v)])


def row_id(r):
    return f"{r['host']}|{r['f']}|{r['g']}|{r['q']}"


def motion(result):
    return dict(slip_W=result["slip"]["total"], quiver=result["quiver_max"],
                excursion_m=result["excursion_m"], excursion_cut_m=result["excursion_cut_m"],
                E0=result["E0"], absorption_W=result["P_abs_W"], stored_J=result["U_wave_J"])


def rf_score(doc, mode, check):
    """Apply the T-349 all-species force and original T-346 row reducer to every hot entry."""
    hosts = rf.hosts()
    profs, envs = ({x.label: x for x in choices} for choices in (rf.PROFS, rf.ENVS))
    stats = dict(min_abs_overlap=1., max_imag_overlap=0., nonpositive_real=0, paths=0)
    cache, rows, active, changes, entry_changes, sign_changes = {}, {}, {}, {}, {}, []
    missing, scored = [], 0
    leaders = {}
    for row in doc["rows"]:
        if not row.get("hot"):
            continue
        check()
        name = row_id(row)
        require(name not in rows, "duplicate RF row")
        verdicts = []
        for entry in row["hot"]:
            kp, model = entry["k_par"], entry["bmodel"]
            eid = f"{name}|{kp}|{model}"
            key = f"{row['host']}|{row['f']}|{row['q']}|{kp}|{model}"
            archived = entry["all_species"]
            if key not in cache:
                t = doc["tuples"].get(key, {})
                cache[key] = {k: path_variant(t[k], mode, stats) for k in ("coarse", "fine")
                              if t.get(k, {}).get("path")}
            paths = cache[key]
            if not paths.get("coarse") or len(paths["coarse"]["path"]) < 2:
                require("overlap_all" not in archived, f"missing previously scored vector {key}")
                missing.append(eid)
                verdicts.append(dict(verdict=archived["verdict"]))
                continue
            r4 = {k: rf.b4(hosts[row["host"]], profs[row["f"]], envs[row["g"]], row["q"], p, rf.ALL)
                  for k, p in paths.items()}
            coarse, fine = r4["coarse"], r4.get("fine")
            scored += 1
            for grid, result in r4.items():
                ref = archived["overlap_all_units" if grid == "coarse" else "overlap_all_fine_units"]
                if result is not None and result["restoring"] != (ref > 0):
                    sign_changes.append([eid, grid])
            verdict = "fail: no restoring force with electrons"
            if coarse["restoring"]:
                b5 = rf.b5(row, coarse, paths["coarse"], fine)
                verdict = b5["verdict"]
                power = b5["P_in_W"]["1000000.0"] / 1e6
                active[eid] = dict(coarse=motion(coarse), fine=motion(fine) if fine and fine["restoring"] else None,
                                   input_MW_1e6=power, Q_ext_min=b5["Q_ext_min"],
                                   refinement_change=b5["refinement_change"], verdict=verdict)
                if mode == "stored":
                    ref_power = archived["B5"]["P_in_W"]["1000000.0"] / 1e6
                    require(math.isclose(power, ref_power, rel_tol=1e-8), f"power replay failed {eid}")
                if row["f"] == "sharp" and row["q"] == .95 and row["g"] == "1-x^32" and kp == .05 and model == "uniform":
                    leaders[row["host"]] = dict(id=eid, input_MW_1e6=power, verdict=verdict,
                                                within_0p01_MW=abs(power-LEADERS[row["host"]]) <= .01)
            if verdict != archived["verdict"]:
                entry_changes[eid] = [archived["verdict"], verdict]
            verdicts.append(dict(verdict=verdict))
        rows[name] = rf.final_verdict(dict(hot=verdicts))
        if rows[name] != row["final_all_species"]:
            changes[name] = [row["final_all_species"], rows[name]]
    require(scored == doc["T349_stage0"]["entries_rescored"] and not sign_changes,
            f"RF coverage or sign changed {scored} {sign_changes}")
    require(set(leaders) == set(LEADERS), "missing sharp leader")
    if mode.endswith("aligned"):
        require(stats["nonpositive_real"] == 0 and stats["max_imag_overlap"] < 1e-12, "phase alignment failed")
    passing = sorted(k for k, v in rows.items() if v.startswith("conditional pass"))
    counts = {host: sum(k.startswith(host+"|") for k in passing) for host in LEADERS}
    return dict(pass_ids=passing, counts=counts, leaders=leaders, row_changes=changes,
                entry_changes=entry_changes, sign_changes=sign_changes, path_stats=stats, entries_scored=scored,
                no_vector=missing, rows_with_hot=len(rows), restoring=active)


def compare_motion(a, b):
    """Maximum relative motion changes for every restoring entry on both meshes."""
    left, right = a["restoring"], b["restoring"]
    require(left.keys() == right.keys(), "restoring entries changed")
    worst = {k: 0. for k in ("slip_W", "excursion_m", "quiver")}
    for eid in left:
        for grid in ("coarse", "fine"):
            x, y = left[eid][grid], right[eid][grid]
            if x is None or y is None:
                require(x is y, "missing fine grid in one chain")
                continue
            for k in worst:
                require(math.isfinite(x[k]) and math.isfinite(y[k]), "nonfinite motion")
                worst[k] = max(worst[k], abs(x[k] - y[k]) / max(abs(x[k]), 1e-300))
    return worst


def phase_controls():
    pair = np.array([[1, 1j, 0], [1, 1j, 0]]) / math.sqrt(2.)
    mid = {m: float(np.linalg.norm(transform(pair, m).mean(axis=0))) for m in RF_MODES}
    for m, value in mid.items():
        require(abs(value - (0. if m == "alternating" else 1.)) < 1e-12, "midpoint control")
    return mid


def run_a(out, unit, check):
    saved = json.loads(gate.OUT.read_bytes())["w2"]
    lines, diag = rebuild_lines(json.loads(WAVES.read_bytes()), saved, check)
    sets = line_sets(lines, diag, saved)
    cases = [passes(1., 0.), passes(.8, .2), passes(None, None)]
    require(cases == [True, False, False], "selector controls")
    a = out.setdefault("A", {})
    a.update(lines=diag, sets=sets, mark=MARK, selector_controls=cases, resolution=RESOLUTION,
             mask=gate.W2_MASK, te_keV=45., fuel_each=saved["fuel"], slow_s=contact.T_SLOW,
             raw_slow_time_s=saved["slow_time_s"])
    results = a.setdefault("results", {})
    for name in (*REPLAY, "zero_only", "corrected"):
        chosen = [lines[k] for k in sets[name]]
        pair = {}
        for n in GRIDS:
            def compute():
                scores = contact.screen(chosen, 45., saved["fuel"], n, gate.W2_MASK, stress=True, kind="w2")
                return {v: {k: s[k] for k in ("exit150_hi", "exit150_lo", "contact_cells")} for v, s in scores.items()}

            pair[str(n)] = unit(f"{name}-{n}", compute)
        result = score_pair(pair)
        if name in REPLAY:
            ref = saved[{"old": "all_shares_ok", "funded_filtered": "funded_shares_ok"}.get(name, name)]
            err = max(abs(pair[str(n)][v]["exit150_hi"] - ref["scores"][str(n)][v]["exit150_hi"])
                      for n in GRIDS for v in WIDTHS)
            result.update(archive=REPLAY[name], max_raw_error=err)
            require(max(err, abs(result["padded"]["320"] - REPLAY[name])) <= 1e-6, f"replay failed {name}")
        results[name] = result
        print(name, result["padded"], result["verdict"], flush=True)
    a["optimistic_scores_from"] = "zero_only"  # Exact identity of ordered line IDs checked above.
    a["verdict"] = results["corrected"]["verdict"]


def run_b(out, unit, check):
    doc = json.loads(rf.FULL.read_bytes())
    b = out.setdefault("B", {})
    b["midpoint"] = phase_controls()
    b["archived"] = sorted(row_id(r) for r in doc["rows"]
                           if r.get("final_all_species", "").startswith("conditional pass"))
    modes = {}
    for mode in RF_MODES:
        score = unit(mode, lambda: rf_score(doc, mode, check))
        if mode == "stored":
            require(score["pass_ids"] == b["archived"] and not score["entry_changes"]
                    and not score["row_changes"] and score["counts"] == {"closed": 13, "open": 5}
                    and all(v["within_0p01_MW"] for v in score["leaders"].values()), "RF replay failed")
        modes[mode] = score
        print(mode, score["counts"], score["leaders"], flush=True)
    fixed, alt = modes["aligned"], modes["alternating_aligned"]
    b["aligned_max_relative_error"] = compare_motion(fixed, alt)
    require(max(b["aligned_max_relative_error"].values()) <= 1e-8 and fixed["row_changes"] == alt["row_changes"]
            and fixed["entry_changes"] == alt["entry_changes"], "aligned chains disagree")
    b["stored_to_aligned_max_relative_change"] = compare_motion(modes["stored"], fixed)
    b["stored_to_alternating_max_relative_change"] = compare_motion(modes["stored"], modes["alternating"])
    b["same_pass_ids"] = b["archived"] == fixed["pass_ids"]
    b["leaders_within_tolerance"] = all(v["within_0p01_MW"] for v in fixed["leaders"].values())


def inputs():
    files = [HERE, WAVES, gate.OUT, rf.FULL, gate.HERE, rf.HERE, contact.HERE, waves.HERE,
             *(ROOT / "findings" / f"{stem}.json" for stem in
               ("t300_veto_check", "t312_return_geometry", "t318_return_centring")),
             *(ROOT / "src/opentrap" / f"{stem}.py" for stem in ("disp_em", "specfun", "species", "dist"))]
    return {p.name: digest(p.read_bytes()) for p in files}


def main():
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    ids = inputs()
    data = json.loads(OUT.read_bytes()) if OUT.exists() else {}
    if data.get("status") == "complete":
        data = {}
    if data:
        require(ids == data["sha256"], "T-387 partial run has different inputs")
    data.update(test="T-387", status="running", sha256=ids)
    previous = data.get("cpu_s", 0.)
    completed = data.setdefault("units", {})
    jobs = [f"{name}-{n}" for name in (*REPLAY, "zero_only", "corrected") for n in GRIDS] + list(RF_MODES)
    rep = RunReporter("T-387 W2 and RF saved-path checks", run_key="t387_review5", workers_max=1,
                      resume_argv=[sys.executable, str(HERE)], artifacts={"results": OUT})
    rep.plan([Phase("Checks", keys=jobs)])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError("PAUSE")
        if previous + time.process_time() > 400:  # reserve for a final unit and targeted pytest
            raise TimeoutError("T-387 CPU budget")

    def save():
        data["cpu_s"] = previous + time.process_time()
        tmp = OUT.with_suffix(".json.tmp")
        tmp.write_bytes(encode(waves.clean(data)))
        tmp.replace(OUT)

    def unit(key, calculate):
        check()
        if key in completed:
            rep.unit_done("Checks", key, already=True)
        else:
            rep.unit_started("Checks", key)
            start = time.process_time()
            completed[key] = calculate()
            data.setdefault("unit_cpu_s", {})[key] = time.process_time() - start
            save()
            rep.unit_done("Checks", key)
        return completed[key]

    try:
        run_a(data, unit, check)
        run_b(data, unit, check)
        require(inputs() == ids, "input changed during T-387")
        for mode in RF_MODES:
            data["B"][mode] = completed[mode]
        del data["units"]
        data["status"] = "complete"
        save()
    except InterruptedError:
        data["status"] = "paused"
        save()
        rep.close("paused", "Finished units saved")
        return 3
    except BaseException as exc:
        print("T-387 stopped, CPU s", time.process_time(), flush=True)
        rep.close("failed", str(exc))
        raise
    rep.close()
    print("T-387 complete, CPU s", time.process_time(), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
