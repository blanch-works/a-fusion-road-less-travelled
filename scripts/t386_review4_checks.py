"""T-386. CPU-only verification of five publication corrections from review 4.

Use the Rule W launcher. Read archived inputs only, reproduce each parent
before rescoring and publish a finite JSON document only after all gates pass.
The only stroke replays are the two named sealed references at fixed energy.
"""
import hashlib
import json
import math
from itertools import product
from pathlib import Path
import sys
import time
from unittest.mock import patch

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar

HERE = Path(__file__).resolve()
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE.parent))
import t348_liner_cycle as liner  # noqa: E402  (hides CUDA before importing T-345)
import t355_council18_screens as survey  # noqa: E402

dense = liner.d
OUT = ROOT / "findings/t386_review4_checks.json"
B_ROWS = "logs/t345/rows.jsonl"
C_ROWS = "logs/t348/rows.jsonl"
PISTONS = "logs/t352/p12.json"
PRESSURE = "logs/t352/p01c1.json"
SHARES = "logs/t355/b26.json"
PAPER = "notes/Hoffman_Slough_1993_NF33_FRC_Lifetime_Scaling_LSX.txt"
NOTE = "notes/t330_frc_line_review.md"
FIT = "notes/frc_measured_corner.md"
MIX = "findings/t236_composition.json"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check(value, expected, label, *, rel=1e-10, absolute=0.):
    require(math.isfinite(value) and math.isclose(value, expected, rel_tol=rel, abs_tol=absolute),
            f"{label}: {value!r} vs {expected!r} (relative {rel}, absolute {absolute})")


def records(path):
    with (ROOT / path).open(encoding="utf-8") as stream:
        for line, raw in enumerate(stream, 1):
            yield line, json.loads(raw)


def part_a():
    # T-330 rounded inputs throughout, including the mass-temperature products.
    anchor = dict(B_kG=7.6, radius_cm=14.3, T_sum_eV=1500., Te_eV=500., mass_u=2.,
                  tau_us=63., spread_us=11.)
    target = dict(B_T=3.5, radius_m=1.425, Ti_keV=12., mass_u=2.5, thermal_MJ=205.,
                  aux_MW=300., alpha_MW=597., radiation_MW=73.8, reserve=.2)
    exponent = 1.97
    ti = (anchor["T_sum_eV"]-anchor["Te_eV"])/1000
    rho_ratio = (anchor["B_kG"]/10)/target["B_T"] * math.sqrt(
        target["mass_u"]*target["Ti_keV"]/(anchor["mass_u"]*ti))
    factor = (target["radius_m"]/(anchor["radius_cm"]/100)/math.sqrt(rho_ratio))**exponent
    times = [anchor["tau_us"] + s*anchor["spread_us"] for s in (-1, 1)]
    ms = [factor*v/1000 for v in times]
    require(times == [52, 74], "A anchor")
    check(factor, ((1.425/.143)**2*(3.5/.76)*math.sqrt(2/30))**.985, "A size law")

    def comparison(allocated, fractions=(1., .527, .363)):
        rows = []
        for f in fractions:
            power = target["aux_MW"] + f*target["alpha_MW"]
            if allocated:
                power = (power-target["radiation_MW"])*(1-target["reserve"])
            tau = target["thermal_MJ"]/power
            rows.append(dict(deposition=f, loss_MW=power, required_s=tau,
                             shortfall=[1000*tau/t for t in reversed(ms)]))
        return dict(cases=rows, shortfall=[rows[0]["shortfall"][0], rows[-1]["shortfall"][1]])

    old = comparison(True)
    # The 0.578 s value uses the parent deposition fraction. With only the
    # printed 36.3% the result rounds to 0.579 s. Keep both paths explicit.
    mixture, = [r for r in json.loads((ROOT/MIX).read_bytes())["rows"]
                if (r["B_T"], r["Zeff"], r["helium_per_electron"]) == (3.5, 1.2, .05)]
    original_f = (1., mixture["floor"], mixture["required"])
    parent = comparison(True, original_f)
    for case, f in zip(old["cases"], original_f, strict=True):
        check(case["deposition"], f, "A printed deposition", rel=0, absolute=.0005)
    for values, printed, tol in ((ms, (5.7, 8.1), .05), (old["shortfall"], (38, 101), .5),
                                 (parent["shortfall"], (38, 101), .5),
                                 ([r["required_s"] for r in parent["cases"]], (.311, .474, .578), .0005)):
        for x, y in zip(values, printed, strict=True):
            check(x, y, "A published rounding", rel=0, absolute=tol)
    return dict(question="How far short is the hot-D extrapolation on each loss clock?",
                anchor=anchor, target=target, exponent=exponent, anchor_us=times,
                factor=factor, extrapolated_ms=ms, old_allocated_channel=old,
                corrected_total_loss=comparison(False),
                unrounded_deposition=dict(allocated=parent, total_loss=comparison(False, original_f)),
                sources={"anchor B, radius, T sum, Te": [f"{PAPER}:193-194,224-239", f"{FIT}:36"],
                         "anchor energy lifetime and range": [f"{PAPER}:199-200", f"{FIT}:36"],
                         "D and DT mass conventions, fixed radius ratio": [f"{NOTE}:71,78", f"{FIT}:208-211"],
                         "Fig. 10 exponent": [f"{PAPER}:832-839", f"{FIT}:217-220"],
                         "target B, Ti, mixture and reserve": [f"{NOTE}:71"],
                         "target radius, inventory, powers and deposition cases": [f"{NOTE}:73,78"],
                         "parent deposition fractions": [f"{MIX}:342-347"],
                         "energy clock including radiation": [f"{PAPER}:542-564,908-915"]},
                gate="Anchor range exact. Old ms, parent-fraction times and ratios within 0.05 ms, 0.0005 s and 0.5. "
                     "Both ratios checked also at printed fractions within 0.0005 of the parent.",
                changes="Allocated loss uses 80% of heat after radiation. LSX total loss uses the full absorbed steady input.",
                unchecked="Empirical extrapolation at fixed radius ratio, DT transfer and loss partition. Only the anchor range is propagated.")


def line_score(r, yield_j):
    # Only yield and therefore deposited heat change. Retain the original dwell.
    loss = (r["P_side"]["r"] + dense.brems(r["n"])*r["V"])*r["t"]
    loss += 5*r["n"]*dense.TJ*r["V"]*r["t"]/r["tau_N"]
    heat = max(loss-.2*.7*yield_j, 0.)
    return heat, [yield_j/(r["W"]+(1-eta)*r["WB"]+r["cu"]["thick"]["WR"]+heat)
                  for eta in dense.RECOVERY]


def line_counts(rows, scores, index):
    eligible = [i for i, r in enumerate(rows) if r["t"] <= r["tau_N"]]
    passed = {i for i in eligible if scores[i][index] >= 10}
    depleted = {i for i in eligible if rows[i]["no_refuel"]["ratio"][index] >= 10}
    hard = ("bore100", "stress", "dT_thick", "skin")
    return dict(dwell_ok=len(eligible), passes=len(passed), no_refuel_passes=len(depleted),
                pass_to_fail=len(passed-depleted), fail_to_pass=len(depleted-passed),
                reversals=len(passed ^ depleted), hardware_passes=sum(
                    all(rows[i]["gates"][g] for g in hard) for i in passed),
                nearest_cut_abs=min(abs(scores[i][index]-10) for i in eligible),
                best_gain=max(scores[i][index] for i in eligible))


def part_b():
    rows = [r for _, r in records(B_ROWS)]
    keys = ("n", "a", "beta", "N_half", "Q")
    grid = set(product(dense.NS, dense.AS, dense.BETA_MAG, dense.NHALF, dense.QS))
    require(len(rows) == len(grid) == 648 and {tuple(r[k] for k in keys) for r in rows} == grid,
            "B missing or duplicate grid members")
    before = []
    for i, r in enumerate(rows, 1):
        require(r["dwell_ok"] == (r["t"] <= r["tau_N"]), f"B dwell {i}")
        x = .5*r["n"]*dense.SV*r["t"]
        y = r["n"]*r["V"]*dense.EF/2 * x/(1+x)
        check(y, r["Y"], f"B depleted yield {i}")
        heat, ratios = line_score(r, y)
        check(heat/r["W"], r["reference"]["E_heat"]/r["W"], f"B heat {i}", absolute=1e-12)
        for j, q in enumerate(ratios):
            check(q, r["reference"]["ratio"][j], f"B old gain {i}")
            nr = r["no_refuel"]
            debit = r["W"]+(1-dense.RECOVERY[j])*r["WB"]+r["cu"]["thick"]["WR"]+nr["E_heat"]
            check(nr["Y"]/debit, nr["ratio"][j], f"B no refill {i}")
        before.append(ratios)

    def count(scores):
        return {str(dense.RECOVERY[j]): line_counts(rows, scores, j) for j in (2, 1)}

    old = count(before)
    for eta, expected in (("0.99", (120, 74)), ("0.9", (21, 21))):
        require((old[eta]["passes"], old[eta]["reversals"]) == expected, f"B published {eta}")
    after, cases = [], []
    for i, r in enumerate(rows, 1):
        fixed = (.5*r["n"])**2*dense.SV*dense.EF*r["V"]*r["t"]
        check(fixed, r["Y"]/(1-r["Q"]*6*dense.TJ/dense.EF), f"B refill integral {i}")
        heat, ratios = line_score(r, fixed)
        after.append(ratios)
        require(all(q >= q0 for q, q0 in zip(ratios, before[i-1])), f"B monotonicity {i}")
        if i in (138, 318):
            j = 2 if i == 138 else 1
            require(before[i-1][j] < 10 <= ratios[j] and r["dwell_ok"], f"B witness {i}")
            cases.append(dict(line=i, inputs={k: r[k] for k in keys}, recovery=dense.RECOVERY[j],
                              old=before[i-1][j], corrected=ratios[j], no_refuel=r["no_refuel"]["ratio"][j],
                              old_yield_J=r["Y"], corrected_yield_J=fixed, corrected_heater_J=heat))
    new = count(after)
    for j in (2, 1):
        new[str(dense.RECOVERY[j])]["additional_pass_lines"] = [
            i for i, r in enumerate(rows, 1) if r["dwell_ok"] and before[i-1][j] < 10 <= after[i-1][j]]
    return dict(question="How many refuelled rows clear gain 10, and how many reverse without refill?",
                rows=len(rows), old=old, corrected=new, witnesses=cases,
                gate="Exact grid, dwell, passes and XOR counts. Ratios and yield 1e-10 relative, heater/W also 1e-12 absolute.",
                changes="Fixed density throughout the saved dwell. Update both fusion yield and alpha credit before clipping heater demand.",
                unchecked="Same costs, no-refill model, field, duration and hardware gates. Actual refill and ash handling unpriced.")

def initial_state(row):
    """Restore per-metre initial data at the saved launch energy, without re-shooting."""
    r = dict(row)
    mat = liner.MATERIALS[r["material"]]
    v0 = math.pi*r["R0"]**2
    n0 = r["n_peak"]/r["CR"]**2
    r.update(S=(r["R0"]+r["thick"])**2-r["R0"]**2, rho=mat["rho"], eta=mat["eta"],
             N0=n0*v0, W0=3*n0*r["T0"]*liner.KEV*v0, phi0=r["B0"]*v0,
             EB0=r["B0"]**2/(2*liner.MU0)*v0, nh=r["N_half"],
             Ek0=r["variants"]["ref"]["E0_GJ"]*1e9/r["L"])
    return r


def reference_samples(rows):
    """Observe only complete states, never RK stages or intermediate cooling steps."""
    samples = []
    original = liner.rhs
    calls = 0

    def observe(y, phi, p):
        nonlocal calls
        dy, aux = original(y, phi, p)
        # T-348:181,225-230 evaluates one accepted state then five split-stage states.
        if calls % 6 == 0:
            samples.append(np.stack((y[10], y[0], aux["tj"]/liner.KEV, dy[5])))
        calls += 1
        return dy, aux

    with patch.object(liner, "rhs", observe):
        out = liner.stroke(liner.row_params(rows, "ref"))
    require(not out["unfinished"] and calls == 6*out["steps"], "C incomplete or changed stepper")
    history = np.array(samples)
    result = {}
    for i, r in enumerate(rows):
        name = r["material"]
        saved = r["variants"]["ref"]
        replay = liner.summarise_row(r, out, i, liner.MATERIALS[name])
        for key in ("gain", "T_turn", "t_gain2_s", "Tmax", "Rmin", "Y_GJ", "recovery"):
            check(replay[key], saved[key], f"C {name} {key}", rel=1e-7)
        ts, radius, temp, power = history[:out["row_steps"][i]+1, :, i].T
        power = power*r["L"]
        turn = radius.argmin()
        old_power = 2*saved["E0_GJ"]*1e9/saved["t_gain2_s"]
        check(temp[turn], saved["T_turn"], f"C {name} sampled T", rel=1e-7)
        check(power[turn], old_power, f"C {name} sampled power", rel=1e-7)
        check(temp.max(), saved["Tmax"], f"C {name} max T", rel=1e-7)
        result[name] = dict(old=dict(T_turn_keV=saved["T_turn"], P_turn_W=old_power,
                                     gain2_ms=1e3*saved["t_gain2_s"], gain=saved["gain"]),
                            launch_GJ=saved["E0_GJ"], length_m=r["L"], saved_Tmax_keV=saved["Tmax"],
                            replay=dict(steps=len(ts)-1, T_peak_keV=float(temp.max()),
                                        P_peak_W=float(power.max()), power_peak_s=float(ts[power.argmax()]),
                                        T_peak_s=float(ts[temp.argmax()]), turn_s=saved["t_turn"],
                                        gain2_ms=2*saved["E0_GJ"]*1e12/float(power.max())))
    return result


def peak(t, values, evaluate):
    """Bracket the highest sampled lobe and optimise its dense interpolant."""
    i = int(np.argmax(values))
    require(0 < i < len(t)-1, "C peak at stroke boundary")
    opt = minimize_scalar(lambda x: -evaluate(x), bounds=(t[i-1], t[i+1]),
                          method="bounded", options={"xatol": 1e-12})
    require(opt.success and -opt.fun >= values[i]*(1-1e-10), "C lost peak")
    return float(opt.x), float(-opt.fun)


def continuous_peaks(r, rtol, step):
    """Integrate the same sealed RHS with the two continuous sinks restored.

    Time is in nominal turn times. States are scaled by the launched radius,
    speed scale, fuel count and kinetic energy per metre. The exit is outward.
    """
    p = liner.row_params([r], "ref")
    t0 = r["variants"]["ref"]["t_turn"]
    ek, r0 = r["Ek0"], r["R0"]
    scale = np.array([r0, r0/t0, r["N0"], r["N0"], ek, ek, ek, ek, ek, ek, t0, ek])
    y0 = np.zeros(12)
    y0[:5] = r0, -math.sqrt(2*ek/liner.mass(r0, p)[0][0]), r["N0"], 0., r["W0"]

    def ode(_, u):
        y = (u*scale)[:, None]
        dy, aux = liner.rhs(y, p["phi0"], p)
        loss = y[4]*aux["k"]
        dy[4] -= loss
        dy[7] = loss*aux["fc"]
        dy[6] = loss-dy[7]
        return dy[:, 0]*t0/scale

    def returned(_, u):
        return u[0]-1

    returned.direction = 1
    returned.terminal = True
    sol = solve_ivp(ode, (0., 6.), y0/scale, method="DOP853", dense_output=True,
                    events=returned, max_step=step, rtol=rtol, atol=rtol*1e-3)
    require(sol.status == 1, "C no outward return")
    end = sol.y[:, -1]*scale
    eb = p["phi0"][0]**2/(2*liner.MU0*math.pi*end[0]**2)
    residual = (liner.kinetic(end[0], end[1], p)[0]+eb+end[4]+sum(end[6:9])-end[11]
                -ek-r["EB0"]-r["W0"])/ek
    require(abs(residual) < 1e-7, "C stroke energy balance")

    def diagnostics(t):
        state = sol.sol(np.atleast_1d(t))*scale[:, None]
        theta = state[4]/(1.5*(2*state[2]+3*state[3])*liner.KEV)
        power = (.5*state[2])**2*liner.sv(np.maximum(theta, 1e-3))*liner.EF*r["L"]/(math.pi*state[0]**2)
        return theta, power

    mesh = np.sort(np.r_[sol.t, (sol.t[:-1]+sol.t[1:])/2])
    temps, powers = diagnostics(mesh)
    tt, tm = peak(mesh, temps, lambda t: diagnostics(t)[0][0])
    tp, pm = peak(mesh, powers, lambda t: diagnostics(t)[1][0])
    return dict(T_peak_keV=tm, P_peak_W=pm, T_peak_s=tt*t0, power_peak_s=tp*t0,
                gain2_ms=2*ek*r["L"]/pm*1000, gain=end[5]/ek, closure=float(residual),
                steps=len(sol.t)-1, rtol=rtol, max_step_s=step*t0)


def part_c():
    keys = ("material", "thick", "n_peak", "R_min", "CR", "T0", "N_half")
    wanted = {("Na", 1., 5e23, .03, 10., .5, 32), ("PbLi", 1., 5e23, .1, 12., 1., 32)}
    selected = [(i, initial_state(r)) for i, r in records(C_ROWS) if tuple(r[k] for k in keys) in wanted]
    require(len(selected) == 2 and {r["material"] for _, r in selected} == {"Na", "PbLi"}, "C row identity")
    rows = [r for _, r in selected]
    cases = reference_samples(rows)
    pb = next(r for r in rows if r["material"] == "PbLi")
    leak = pb["variants"]["flux1"]
    check(leak["Y_GJ"]/leak["E0_GJ"], leak["gain"], "C leaked gain")
    check(leak["gain"], .016, "C printed gain", absolute=.0005)
    check(leak["E0_GJ"], cases["PbLi"]["launch_GJ"], "C matched launch")
    check(leak["flux_lost"], .99, "C cap")
    stress = {}
    for variant in ("ref", "flux1"):
        v = pb["variants"][variant]
        depth = math.sqrt(pb["eta"]*v["t_turn"]/liner.MU0)
        ratio = depth/v["Rmin"]
        compression = v["pw_max"]/liner.MATERIALS["PbLi"]["K"]
        check(ratio, v["delta_over_Rmin"], "C depth")
        check(compression, v["pw_over_K"], "C wall")
        stress[variant] = dict(gain=v["gain"], depth_m=depth, radius_m=v["Rmin"], depth_over_radius=ratio,
                               pressure_Pa=v["pw_max"], bulk_Pa=liner.MATERIALS["PbLi"]["K"],
                               pressure_over_bulk=compression, flux_lost=v["flux_lost"])
    for line, r in selected:
        case = cases[r["material"]]
        coarse = continuous_peaks(r, 2e-9, .03)
        fine = continuous_peaks(r, 2e-11, .015)
        shift = {k: abs(coarse[k]/fine[k]-1) for k in ("T_peak_keV", "P_peak_W", "gain")}
        require(max(shift.values()) < 1e-6, "C unconverged continuous maxima")
        case.update(line=line, inputs={k: r[k] for k in keys}, corrected=fine, coarse=coarse,
                    refinement_relative=shift)
    return dict(question="Where do temperature and whole-column fusion power peak in the sealed strokes?",
                cases=cases, PbLi_stress=stress,
                gate="Replay saved turn, gain, recovery, Tmax and yield to 1e-7 relative. Leaked gain to 0.0005 printed. "
                     "Stress ratios to 1e-10 relative. Continuous refinement below 1e-6 relative, energy residual below 1e-7.",
                changes="Replay gives maxima over accepted states. Corrected uses refined continuous loss integration at the same launch energy. "
                        "Use the leaked stroke's own radius and pressure for the capped stress case.",
                unchecked="No new shooting, leakage trajectory or compressible fluid calculation. Constant-peak gain times are diagnostic only.")

def piston_gain(row, field, kinetic):
    """One piston and its half-column, J/m². Negative field steps plus final field telescope."""
    bank = row["p0"]*row["L0"]/2*row["fB"]+row["E_WBpos"]
    debit = row["E0"]+row["KE_in"]-kinetic*row["KE_out"]+(1-field)*bank
    return row["E_Y"]/debit


def part_d():
    pistons = json.loads((ROOT/PISTONS).read_bytes())["runs"]
    pressure = json.loads((ROOT/PRESSURE).read_bytes())
    old = {}
    for name in ("ref", "heavy20"):
        r = pistons[name]
        joint, none = piston_gain(r, .9, .9), piston_gain(r, 0., 0.)
        check(joint, r["Q_driver_eta0.9"], "D joint")
        check(none, r["Q_driver_eta0"], "D unrecovered")
        old[name] = dict(old_joint=joint, no_recovery=none)
    selected = [r for r in pressure["rows"] if r["p_MPa"] == 300 and r["t_ms"] == 5]
    require(len(selected) == 2 and {r["G"] for r in selected} == {1., 1.5}, "D pressure inputs")
    for r in selected:
        x = 300e6*.005*pressure["peak"]["sv_over_T"]*r["G"]/(4*liner.KEV)
        check(x, r["x"], "D burn exponent")
        check(x/(1+x), r["burn_second_order"], "D fixed volume")
    for name, result in old.items():
        result["corrected_field_only"] = piston_gain(pistons[name], .9, 0.)
    ceiling = []
    for r in selected:
        fixed, bound = r["burn_second_order"], r["burn_first_order"]
        check(-math.expm1(-r["x"]), bound, "D pressure-only")
        ceiling.append(dict(G=r["G"], x=r["x"], old_fixed_volume=fixed, corrected_pressure_bound=bound,
                            change_percentage_points=100*(bound-fixed)))
    return dict(question="What do 90% field recovery alone and a pressure-only burn bound give?",
                pistons=old, burn=ceiling, pressure_MPa=300, duration_ms=5,
                gate="Old joint and zero-recovery gains and both burn laws within 1e-10 relative.",
                changes="Remove outgoing piston credit. Bound instantaneous burn hazard at fixed pressure limit with the saved exponential column.",
                unchecked="Ablation, circuit recovery and the feasibility of sustained optimal pressure and temperature.")


def full_share(fraction, birth, cutoff):
    require(0 <= fraction <= 1 and 0 <= cutoff < birth, "E invalid slowing interval")
    lower = fraction*(birth-cutoff)/birth
    return lower, lower+cutoff/birth


def part_e():
    data = json.loads((ROOT/SHARES).read_bytes())
    ne = data["ne30"]
    r = data["shares"][f"{ne:.3g}"]
    check(r["EF_keV"], 30., "E Fermi energy")
    birth, ti = 2900., 300.
    cutoff = 1.5*ti*1.2
    scores = []
    for name, factor in (("rel1", 1.), ("rel085", .85), ("rel070", .70)):
        old = survey.ion_share(ne, Ti=ti, E0=birth, rel_factor=factor)
        check(old, r[name], f"E {name} old")
        scores.append(dict(stopping_factor=factor, old_interval_share=old))
    for s in scores:
        lo, hi = full_share(s["old_interval_share"], birth, cutoff)
        s.update(residual_to_electrons=lo, residual_to_ions=hi)
    return dict(question="How much of the birth energy can reach ions in the displayed cases?",
                ne_m3=ne, Ti_keV=ti, birth_keV=birth, residual_keV=cutoff, cases=scores,
                gate="Re-evaluate all three stored conditional shares within 1e-10 relative.",
                changes="Divide by the full birth energy and bound the unknown residual split by its two endpoints.",
                unchecked="No slowing below cutoff or calibration of the stopping rates. Only the displayed density and temperature.")


def main():
    parts = {}
    for key, run in zip("ABCDE", (part_a, part_b, part_c, part_d, part_e)):
        start = time.process_time()
        parts[key] = run()
        print(f"{key} passed, {time.process_time()-start:.3f} CPU s", flush=True)
    sources = (PAPER, NOTE, FIT, MIX, B_ROWS, C_ROWS, PISTONS, PRESSURE, SHARES,
               "scripts/t240_pulse.py", "scripts/zero_d_advanced_fuels.py", "scripts/t345_dense_line.py",
               "scripts/t348_liner_cycle.py", "scripts/t352_pulse_batch.py", "scripts/t355_council18_screens.py",
               HERE.relative_to(ROOT).as_posix())
    result = dict(test="T-386", status="VERIFIED arithmetic within parent models", **parts,
                  sha256={path: hashlib.sha256((ROOT/path).read_bytes()).hexdigest() for path in sources})
    OUT.write_text(json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False)+"\n", encoding="utf-8")
    print(f"T-386 including imports {time.process_time():.3f} CPU s", flush=True)


if __name__ == "__main__":
    main()
