"""T-275. Scalar power and charge closure of the central cell at the 300 m D-T mirror point.

Reference row: findings/t249_density.json, n = 5e19 m^-3, 30 keV, 113 kV plug. One control volume (the
central-cell plasma); every charge and every joule leaving it gets one destination. Notation as in
t271_mirror.reprice: K = n T V, rates per fuel ion. New terms beyond T-249/T-271:
  ash charge   a = P_fus/(17.6 MeV n V); 2a electrons per fuel ion must leave, a fraction phi over the end
               barrier (j = d + p + 2 a phi), the rest by a local route at e_loc T each;
  ash heat     helium leaving at the fuel temperature, K 1.5 a (reported separately);
  burn debit   kinetic energy of the reacting pairs, a K (E_pair/T)(1 - 0.2 deposition).
Seconds of CPU, no sampling. Writes findings/t275_closure.json and its D mirror; refuses if a check fails.
"""
import json
import math
import sys
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import erfcx

from c17_batches import ROOT, MIRROR, commit, digest, encode, sources
import t271_mirror as tm
from check_council11_round2 import sigma_dt_m2
from zero_d_advanced_fuels import bosch_hale_sv, KEV, MEV

HERE = Path(__file__).resolve()
BUDGET = ROOT/"findings/t249_density.json"
PRIOR = ROOT/"findings/t271_sensitivity.json"
LADDER = ROOT/"findings/t274_ladder.json"
OUT = ROOT/"findings/t275_closure.json"
BACKUP = MIRROR/"t275"/OUT.name

N = 5e19
T_KEV = 30.
PLUG = 113/30
MRC2_KEV = 1124656.0                  # Bosch-Hale D-T reduced mass energy, as in zero_d_advanced_fuels
C = 299792458.
SPECIES = ("D", "T")
PHIS = (0., .25, .5, .75, 1.)
DEPOSITIONS = {"partial70": .7, "full": 1.}
E_LOC = (1.5, 2.5)
PAIRS = {"common_1.0": (1., 1.), "common_0.8": (.8, .8), "chair_0.79_0.76": (.79, .76)}
HAND = dict(a_per_s=.00835, ash_current_A=341.)


def shape(x):
    return x*math.exp(x)/(1+.5*math.sqrt(math.pi/x)*erfcx(math.sqrt(x)))


# ---------------------------------------------------------------- cross-section and reacting-pair energy
def _moment(t, k):
    """Integral of sigma(E) E^k exp(-E/T) dE over the centre-of-mass energy, keV units, sigma in m^2."""
    f = lambda e: float(sigma_dt_m2(e))*e**k*math.exp(-e/t)
    top = 60*t
    cuts = sorted({.05, 1., 10*t, top} | ({550.} if 550. < top else set()))
    return sum(quad(f, lo, hi, limit=400, epsabs=0, epsrel=1e-11)[0] for lo, hi in zip(cuts, cuts[1:]))


def reactivity_from_sigma(t):
    """Maxwellian <sigma v> in m^3/s from the Bosch-Hale cross-section."""
    return C*math.sqrt(8/(math.pi*MRC2_KEV))*t**-1.5*_moment(t, 1)


def pair_energy_over_t(t):
    """Mean kinetic energy of a reacting pair over T: centre of mass 1.5 plus mean relative energy."""
    rel = _moment(t, 2)/_moment(t, 1)
    return dict(relative=rel/t, centre_of_mass=1.5, total=1.5+rel/t)


def cross_section_check():
    rows = {}
    for t in (10., 20., 30.):
        mine, ref = reactivity_from_sigma(t), bosch_hale_sv("DT", t)*1e-6
        rows[str(int(t))] = dict(from_sigma_m3_s=mine, bosch_hale_m3_s=ref, ratio=mine/ref)
    return rows


# ---------------------------------------------------------------- reference point and closure
def reference():
    doc = json.loads(BUDGET.read_bytes())
    row, = [p for p in doc["rows"] if p["case"]["n_central_m3"] == N]
    if (not row["score"]["eligible"] or row["case"]["phi_p_V"] != 113000
            or row["case"]["T_fuel_keV"] != T_KEV):
        raise ValueError("reference point")
    b = row["score"]["budgets"]
    d = b["direct_only"]
    full, part = b["full"], b["partial70"]
    # Available power is linear in deposition: A(dep) = fusion (0.1 + dep 3.5/17.6) - brems.
    slope = full["fusion_W_m3"]*3.5/17.6
    if not math.isclose(full["available_W_m3"]-part["available_W_m3"], .3*slope, rel_tol=1e-12):
        raise ValueError("available power is not linear in deposition")
    nt = N*T_KEV*KEV
    V = 3e9/full["fusion_W_m3"]
    return dict(nt=nt, V=V, K=nt*V, fusion=full["fusion_W_m3"], slope=slope,
                avail_full=full["available_W_m3"], tau=(d["tau_D_s"], d["tau_T_s"]),
                x0=d["electron_x"], d0=.5/d["tau_D_s"]+.5/d["tau_T_s"],
                pumps={q["rate"]: N/q["n_tau"] for q in row["score"]["results"]})


def available(ref, dep):
    return ref["avail_full"]-(1-dep)*ref["slope"]


def closure(ref, mult, pump, dep, phi, e_loc, pair, ash=True):
    """One case. Returns barrier, rates, loss lines (W), margins (W) and closure residuals."""
    tD, tT = ref["tau"]
    d = .5/(tD*mult[0])+.5/(tT*mult[1])
    a = ref["fusion"]/(17.6*MEV*N) if ash else 0.
    j = d+pump+2*a*phi
    target = shape(ref["x0"])*ref["d0"]
    x = brentq(lambda z: shape(z)*j-target, .1, 40., xtol=1e-15, rtol=1e-15, maxiter=500)
    K = ref["K"]
    lines = dict(direct_ions=K*(1+PLUG)*d, pumped_ions=K*1.5*pump, end_electrons=K*(1+x)*j,
                 local_ash_electrons=K*e_loc*2*a*(1-phi), ash_heat=K*1.5*a,
                 burn_debit=K*a*pair*(1-.2*dep))
    # Margin through the per-volume route of t271_mirror.reprice, independent of the line sum.
    nt = ref["nt"]
    loss_m3 = nt*((1+PLUG)*d+1.5*pump+(1+x)*j+2*a*(1-phi)*e_loc+1.5*a+a*pair*(1-.2*dep))
    margin = (available(ref, dep)-loss_m3)*ref["V"]-40e6
    return dict(x_e=x, d=d, p=pump, a=a, j=j, lines=lines, margin=margin,
                margin_no_ash_heat=margin+lines["ash_heat"],
                charge_residual=target/shape(x)-d-pump-2*a*phi,
                line_residual=sum(lines.values())-(available(ref, dep)*ref["V"]-margin-40e6))


def t249_style(ref, mult, pump, dep):
    return closure(ref, mult, pump, dep, 0., 0., 0., ash=False)["margin"]


def zero_phi(ref, mult, pump, e_loc, pair, key):
    f = lambda phi: closure(ref, mult, pump, .7, phi, e_loc, pair)[key]
    lo, hi = f(0.), f(1.)
    if lo*hi > 0:
        return dict(phi=None, note="positive for every phi" if lo > 0 else "negative for every phi")
    return dict(phi=brentq(f, 0., 1., xtol=1e-13), note="root in [0, 1]")


def zero_deposition(ref, mult, pump, phi, e_loc, pair):
    """Margin is linear in deposition at fixed phi (the barrier does not depend on it)."""
    m0, m1 = (closure(ref, mult, pump, dep, phi, e_loc, pair)["margin"] for dep in (0., 1.))
    dep = -m0/(m1-m0)
    return dict(deposition=dep, inside_0_1=bool(0 <= dep <= 1))


def ladder_pairs():
    if not LADDER.exists():
        return {}, "findings/t274_ladder.json missing at run time; T-274 pairs skipped"
    try:
        doc = json.loads(LADDER.read_bytes())
        out = {f"t274_{k}": tuple(float(doc["reprice"][k]["multipliers"][s]) for s in SPECIES)
               for k in ("gpu_headline", "cpu_headline")}
    except (KeyError, TypeError, ValueError) as exc:
        return {}, f"findings/t274_ladder.json structure unclear ({exc!r}); T-274 pairs skipped"
    return out, "T-274 GPU and CPU headline multipliers read from reprice.*.multipliers"


def device_independent():
    end = {str(t): {str(x): 2*(1+x)*t/3500 for x in (5, 6, 7, 8)} for t in (10, 20, 30)}
    local = {str(t): {str(e): 2*e*t/3500 for e in E_LOC} for t in (10, 20, 30)}
    return dict(end_route_fraction_of_alpha_power=end, local_route_fraction_of_alpha_power=local)


def evaluate():
    ref = reference()
    checks = {}
    xs = cross_section_check()
    checks["cross_section_vs_reactivity_1pct"] = all(abs(r["ratio"]-1) <= .01 for r in xs.values())
    pe = pair_energy_over_t(T_KEV)
    pair = pe["total"]

    # Check 1: a = 0, no new terms reproduces all 20 archived T-271 margins to 1e-6 MW.
    prior = json.loads(PRIOR.read_bytes())["after40_MW"]
    worst = 0.
    for f, row in prior.items():
        for name, value in row.items():
            rate, dep = name.split("_", 1)
            mine = t249_style(ref, (float(f), float(f)), ref["pumps"][rate], DEPOSITIONS[dep])/1e6
            worst = max(worst, abs(mine-value))
    checks["reproduces_t271_sensitivity_1e-6_MW"] = bool(worst <= 1e-6 and
                                                        sum(len(r) for r in prior.values()) == 20)
    live = tm.sensitivity()
    checks["archived_equals_live_t271_sensitivity"] = bool(all(
        math.isclose(live[f][k], prior[f][k], abs_tol=1e-9) for f in prior for k in prior[f]))

    a = ref["fusion"]/(17.6*MEV*N)
    current = 2*a*N*ref["V"]*1.602176634e-19
    checks["a_and_ash_current_within_1pct_of_hand"] = bool(
        abs(a/HAND["a_per_s"]-1) <= .01 and abs(current/HAND["ash_current_A"]-1) <= .01)

    extra, ladder_note = ladder_pairs()
    pairs = dict(PAIRS, **extra)
    cases, zeros = [], []
    charge_worst = line_worst = 0.
    monotone = True
    for pname, mult in pairs.items():
        for rate, pump in ref["pumps"].items():
            base = {dep: t249_style(ref, mult, pump, v)/1e6 for dep, v in DEPOSITIONS.items()}
            for e_loc in E_LOC:
                for dep, v in DEPOSITIONS.items():
                    margins = []
                    for phi in PHIS:
                        r = closure(ref, mult, pump, v, phi, e_loc, pair)
                        charge_worst = max(charge_worst, abs(r["charge_residual"]))
                        line_worst = max(line_worst, abs(r["line_residual"]))
                        margins.append(r["margin"])
                        cases.append(dict(pair=pname, f_D=mult[0], f_T=mult[1], drain=rate,
                                          deposition=dep, phi=phi, e_loc=e_loc, x_e=r["x_e"],
                                          j_per_s=r["j"], d_per_s=r["d"], p_per_s=r["p"],
                                          lines_MW={k: w/1e6 for k, w in r["lines"].items()},
                                          margin_after40_MW=r["margin"]/1e6,
                                          margin_after40_no_ash_heat_MW=r["margin_no_ash_heat"]/1e6,
                                          t249_style_after40_MW=base[dep]))
                    monotone &= all(m1 < m0 for m0, m1 in zip(margins, margins[1:]))
                zeros.append(dict(pair=pname, drain=rate, e_loc=e_loc,
                                  phi_zero_70=zero_phi(ref, mult, pump, e_loc, pair, "margin"),
                                  phi_zero_70_no_ash_heat=zero_phi(ref, mult, pump, e_loc, pair,
                                                                   "margin_no_ash_heat"),
                                  deposition_zero_phi1=zero_deposition(ref, mult, pump, 1., e_loc, pair),
                                  deposition_zero_phi0=zero_deposition(ref, mult, pump, 0., e_loc, pair)))
    checks["charge_closure_1e-12"] = bool(charge_worst <= 1e-12)
    checks["line_sum_equals_available_minus_margin_1W"] = bool(line_worst <= 1.)
    checks["margins_fall_with_phi"] = bool(monotone)

    K = ref["K"]
    variants = dict(
        burn_debit_lower_bound_3T_MW={dep: K*a*3*(1-.2*v)/1e6 for dep, v in DEPOSITIONS.items()},
        burn_debit_specified_MW={dep: K*a*pair*(1-.2*v)/1e6 for dep, v in DEPOSITIONS.items()},
        # Products share centre-of-mass motion by mass (alpha 4/5) and relative energy inversely (alpha 1/5).
        burn_debit_mass_partition_MW={dep: K*a*(pair-v*(.2*pe["relative"]+.8*1.5))/1e6
                                      for dep, v in DEPOSITIONS.items()},
        ash_heat_if_helium_leaves_over_plug_MW=K*a*(1+2*PLUG)/1e6,
        ash_heat_specified_MW=K*a*1.5/1e6)
    return dict(test="T-275", checks=checks, passed=all(checks.values()),
                max_abs_deviation_from_t271_MW=worst, max_charge_residual=charge_worst,
                max_line_residual_W=line_worst, cross_section=xs,
                cross_section_source="scripts/check_council11_round2.py sigma_dt_m2 (Bosch-Hale 1992 "
                                     "S-factor fit) against zero_d_advanced_fuels.bosch_hale_sv",
                pair_energy_over_T=pe,
                reference=dict(K_J=K, V_m3=ref["V"], d0_per_s=ref["d0"], x_e0=ref["x0"],
                               pump_per_s=ref["pumps"], a_per_s=a, ash_current_A=current,
                               alpha_power_MW=ref["fusion"]*ref["V"]*3.5/17.6/1e6),
                pairs={k: list(v) for k, v in pairs.items()}, ladder=ladder_note,
                cases=cases, zero_crossings=zeros, variants=variants,
                device_independent=device_independent(),
                notes=["Margins in MW after the 40 MW allowance; margin_after40 includes ash heat.",
                       "t249_style: a = 0, no new terms, T-249/T-271 accounting at the same multipliers.",
                       "deposition_zero: linear root, reported also outside [0, 1]."],
                sources=sources([HERE, BUDGET, PRIOR, Path(tm.__file__).resolve(),
                                 ROOT/"scripts/check_council11_round2.py",
                                 ROOT/"scripts/zero_d_advanced_fuels.py"]
                                + ([LADDER] if extra else [])))


def main():
    if OUT.exists():
        raise FileExistsError(OUT)
    if not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("D unavailable")
    result = evaluate()
    if not result["passed"]:
        print(json.dumps(result["checks"], indent=1), flush=True)
        raise SystemExit("T-275 checks failed; nothing written")
    data = encode(result)
    commit(BACKUP, data)
    commit(OUT, data)
    want = digest(data)
    for p in (BACKUP, OUT):
        got = digest(p.read_bytes())
        print("readback", p, got, "OK" if got == want else "MISMATCH", flush=True)
        if got != want:
            raise ValueError(f"readback {p}")
    print(json.dumps(dict(checks=result["checks"], pair=result["pair_energy_over_T"],
                          reference=result["reference"], ladder=result["ladder"]), indent=1), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
