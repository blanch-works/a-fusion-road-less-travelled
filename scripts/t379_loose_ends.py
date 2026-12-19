"""T-379. Check the boundary beta, centre-post ranges and ring power provenance."""
import argparse
import json
import math
from itertools import product
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import j0, j1, jn_zeros

from t352_pulse_batch import ALPHA, CBR, EF, KEV, MU0, bfm_ratio, sv1

ROOT = Path(__file__).resolve().parents[1]
FIND = ROOT / "findings"
PAPER = 18.1 / 15.4


def ratio(mua):
    return float(1 + (j0(mua)/j1(mua))**2)


def root(target=PAPER):
    # First reversed-field interval, away from the J1 pole.
    return brentq(lambda x: ratio(x)-target, jn_zeros(0, 1)[0], 3.2)


# T-352 lines 694-734 with only the field normalisation extended.
def a6_cycle(tauE, beta, bdef, eta, fdep=1., ash_max=.05, n0=1e21, tk=15., ohm=True, t_max=5., a=.5, mua=3.2):
    """Fixed T; fuel burns into ash (tau_p infinite); heater replaces losses beyond alpha and ohmic.
    Returns the best dump time (ash <= ash_max) and Q_cycle there."""
    p0 = 2*n0*tk*KEV
    W0 = 1.5*p0
    bf = bfm_ratio(mua)
    rb = bf["B2_over_Btheta2"]
    WB = p0/beta*(1 if bdef == "tot" else rb)        # field energy per m^3
    # ohmic: Spitzer at tk, current density B_theta/(mu0 a) for the RFP edge field
    Bth = math.sqrt(2*MU0*p0/beta) if bdef == "theta" else math.sqrt(2*MU0*p0/beta/rb)
    if bdef == "boundary":
        edge2 = j0(mua)**2 + j1(mua)**2
        WB = p0/beta*bf["B2_over_Baxis2"]/edge2
        Bth = math.sqrt(2*MU0*p0/beta)*abs(j1(mua))/math.sqrt(edge2)
    elif bdef not in ("theta", "tot"):
        raise ValueError(bdef)
    eta_sp = 5.2e-5*17/(tk*1e3)**1.5
    pohm = eta_sp*(2*Bth/(MU0*a))**2 if ohm else 0.   # mean J = I/(pi a^2) = 2 B_theta/(mu0 a)

    def rhs(_, y):
        n, na = y[0], y[1]
        ne = n+2*na
        r = (n/2)**2*sv1(tk)
        w = 1.5*(ne+n+na)*tk*KEV
        pbr = CBR*ne*(n+4*na)*math.sqrt(tk)
        ploss = w/tauE+pbr
        dep = fdep*ALPHA*EF*r
        heat = max(ploss-dep, pohm)
        return [-2*r, r, r*EF, heat]
    ts = np.linspace(0, t_max, 2001)
    s = solve_ivp(rhs, (0, t_max), [n0, 0, 0, 0], t_eval=ts, method="DOP853", rtol=1e-10, atol=[1e6, 1e6, 1e-3, 1e-3])
    n, na, Y, H = s.y
    ash = na/(n+2*na)
    Q = Y/(W0+(1-eta)*WB+H)
    ok = ash <= ash_max
    i = int(np.argmax(np.where(ok, Q, -1)))
    return dict(Q=float(Q[i]), t_dump=float(ts[i]), ash=float(ash[i]), burn=float(1-n[i]/n0), WB_over_W=WB/W0,
                Q_inf_bound=float(np.max(np.where(ok, Y/(W0+(1-eta)*WB), -1))), field_T=math.sqrt(2*MU0*WB),
                B_theta_a=Bth, P_ohm=pohm)


def a6_tau_required(beta, bdef, eta, fdep=1., ash_max=.05, mua=3.2):
    hi = a6_cycle(1e6, beta, bdef, eta, fdep, ash_max, mua=mua)
    if hi["Q"] < 10:
        return None, hi
    f = lambda lt: a6_cycle(math.exp(lt), beta, bdef, eta, fdep, ash_max, mua=mua)["Q"]-10  # noqa: E731
    lt = brentq(f, math.log(1e-3), math.log(1e6), xtol=1e-6)
    return math.exp(lt), a6_cycle(math.exp(lt), beta, bdef, eta, fdep, ash_max, mua=mua)


def ash_ceiling(gate, eta):
    """At burn b, t=2b/((1-b)n0<sv>). Charge only mandatory ohmic heat."""
    n0, b = 1e21, .1
    t = 2*b/((1-b)*n0*sv1(15.))
    fixed = 3*n0*15*KEV*(1+(1-eta)*gate["WB_over_W"])
    # dQ/db has sign fixed - P_ohm*t*b/(1-b), smallest at the ash cap.
    assert fixed > gate["P_ohm"]*t*b/(1-b)
    return n0*b*EF/2/(fixed+gate["P_ohm"]*t)


def a6():
    rows = []
    print("paper ratio", PAPER, "root", root(), "rounded 1.175 root", root(1.175))
    print("mua ratio beta eta dep Qbound Q(.25) margin tau_req ash_at_req_or_limit pass")
    for x, beta, eta, dep in product((2.55, 3.2, root(), root(1.175)), (.15, .154), (.9, 0.), (1., .7)):
        tau, at = a6_tau_required(beta, "boundary", eta, dep, mua=x)
        gate = a6_cycle(.25, beta, "boundary", eta, dep, mua=x)
        passed = eta <= .9 and tau is not None and tau <= .25 and at["ash"] <= .05
        rows.append(dict(mua=x, ratio=ratio(x), beta=beta, eta=eta, fdep=dep,
                         tau_required=tau, at=at, gate=gate, Q_margin=gate["Q"]-10,
                         exact_ash_ceiling=ash_ceiling(gate, eta),
                         tau_margin_s=None if tau is None else .25-tau, passes=passed))
        print(f"{x:.8f} {ratio(x):.7f} {beta} {eta} {dep} {at['Q_inf_bound']:.6f} "
              f"{gate['Q']:.6f} {gate['Q']-10:+.6f} {tau} {at['ash']:.7f} {passed}")
    return dict(paper_ratio=PAPER, root=root(), rounded_root=root(1.175), rows=rows)


def extremes(rows):
    return {name: fn(rows, key=lambda r: r["over_pass"]) for name, fn in (("min", min), ("max", max))}


def t341():
    hosts = json.loads((FIND/"t341_centre_post.json").read_text(encoding="utf8"))["hosts"]
    grid, best = [], []
    for host, h in hosts.items():
        for rule, data in h["required"].items():
            for model in ("pressure", "forcefree"):
                group = []
                for g in data["grid"]:
                    over = (g["over_pass"] if model == "pressure"
                            else g["P_total_forcefree"]/h["pass_mark_W"])
                    group.append(dict(host=host, rule=rule, model=model, rc_frac=g["rc_frac"],
                                      radius_m=g["rc_frac"]*h["a"], T_keV=g["T_keV"], V=g["V"],
                                      supported=g["T_keV"] <= .3, over_pass=over))
                grid.extend(group)
                for label, subset in (
                    ("supported", [r for r in group if r["supported"]]),
                    ("77V", [r for r in group if r["supported"] and r["V"] == 77]),
                    ("10keV", [r for r in group if r["T_keV"] == 10 and r["V"] == 20]),
                ):
                    best.append(dict(extremes(subset)["min"], selection=label))

    ranges = {}
    for label, pool in (("grid", grid), ("best", best), ("best77", best), ("best20or77", best)):
        for model in ("pressure", "forcefree", "both"):
            choices = {"grid": (None,), "best": ("supported",), "best77": ("77V",),
                       "best20or77": ("supported", "77V")}[label]
            rows = [r for r in pool if r["supported"] and r["rule"].startswith(("(i)", "(ii)"))
                    and r.get("selection") in choices and model in ("both", r["model"])]
            ranges[label+"_"+model] = extremes(rows)
    def display(label, row):
        print(f"{label:24} {row['host']:9} {row['rule']:30} {row['model']:10} "
              f"{row['rc_frac']:.2f} {row['radius_m']:.5f} {row['T_keV']:6g} "
              f"{row['V']:3g} {str(row['supported']):5} {row['over_pass']:.8f}")

    print("selection host rule model rc/a radius_m T_keV fall_V supported over_pass")
    for key, pair in ranges.items():
        for end, row in pair.items():
            display(key+"."+end, row)
    for r in best:
        display(r["selection"], r)
    trace = {str(k): [f"{key}.{end}" for key, pair in ranges.items()
                      for end, row in pair.items() if round(row["over_pass"]) == k]
             for k in (17, 56, 178, 210, 213)}
    trace["210_two_significant_figures"] = round(ranges["best77_pressure"]["max"]["over_pass"], -1)
    print("rounded endpoints", trace)
    return dict(ranges=ranges, best_by_host_rule=best, trace=trace,
                line3="Under rules (i) and (ii), the best supported columns at 20 V cost 17 to 178 times the allowance across both models.",
                line9="In pressure balance at 3.5 T, the best supported columns cost 56 to 178 times the allowance at 20 V, rising to 213 times at the upper end at 77 V.")


def t355():
    summary = json.loads((FIND/"t355_council18_screens.json").read_text(encoding="utf8"))
    verdict = next(v for v in summary["verdicts"] if v["cluster"].startswith("19 "))
    driver = (ROOT/"scripts/t355_council18_screens.py").read_text(encoding="utf8")
    assert 'desk("ring synchrotron per volume (MW/m^3)", PV, 177.)' in driver
    assert verdict["deciding"].startswith("177 MW")
    # The checkpoint is local. Retain its audited value for clean checkouts.
    ours = 176.3463442762155
    checkpoint = ROOT/"logs/t355/b19.json"
    if checkpoint.exists():
        saved = json.loads(checkpoint.read_text(encoding="utf8"))
        assert saved["desk"][2]["ours"] == saved["P_per_V_MW"] == ours
        assert saved["desk"][2]["claim"] == 177
    result = dict(deciding=verdict["deciding"], claim=177, ours=ours,
                  meaning="The verdict quotes the desk estimate. T-355 lines 65-67 and 542-554 pass PV as ours and 177 as claim.",
                  source="logs/t355/b19.json P_per_V_MW and desk[2], MW/m^3")
    print(result)
    return result


if __name__ == "__main__":
    import time
    modes = dict(a6=a6, t341=t341, t355=t355)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=[*modes, "all"], default="all", nargs="?")
    mode = parser.parse_args().mode
    path = FIND/"t379_loose_ends.json"
    output = json.loads(path.read_text(encoding="utf8")) if mode != "all" and path.exists() else {}
    for name, fn in modes.items():
        if mode in (name, "all"):
            output[name] = fn()
    path.write_text(json.dumps(output, indent=2, allow_nan=False)+"\n", encoding="utf8")
    print("process CPU s", time.process_time())
