"""T-282. Part E pump rate against plug potential, resolved to 2%, and its mechanism.

Sampling. A seed group is one T-249-size population per species (nA = 20000 strip, nB = 1000 rest;
door.fuel_population with seed E_SEED + 100 i + 1e6 g, the same at every plug and density, so the entering W and
pitch uniforms are shared). One unit = CHUNK consecutive groups at one (plug, scatterer density f, pump time): their
populations are concatenated and followed in one call of t282_sampler.simulate_coll_x (the sealed simulate_coll plus
accumulators, bit for bit on the shared outputs) with its own kick stream (seed per chunk and species, the same at
every plug and density). One call per chunk amortises the per-iteration overhead; groups stay independent because
their histories use disjoint draws. Kick streams fall out of step once the plug-lost sets differ, so runs at
different plugs are not path-paired. The T-249 population itself (group 0 seed, own stream) is the regression unit.

Fixed point. All groups of a run share one scatterer density (pooled), declared before launch: at each plug a main
density (T-280's converged f_b there) and a control density (113 kV's, or 180 kV's for the 113 kV plug). P_pumped(f)
is interpolated per species as a power law through the two densities and the fixed point f = F(f) of iterate_E's
map is solved exactly. Per-group iteration is not used: at 1/G of the sample each group's fixed point is noisy and
biased by the nonlinearity of F. The delete-one-group jackknife removes the group from every run and re-solves the
fixed point, so the iteration is inside the error.

Modes (Rule W launcher, CPU slot): pilot (timing, nothing saved) | run (units, then score) | score.
"""
import argparse
import json
import math
import sys
from pathlib import Path
from time import monotonic

import numpy as np
from scipy.optimize import brentq

from c17_batches import ROOT, MIRROR, commit, digest, encode
import t249_density as td
import t280_reprice as t80
import t275_closure as tc
import t282_sampler as smp

door = td.door
HERE = Path(__file__).resolve()
N = 5e19
L_B = 6.
L_C = 300.
SPECIES = ("D", "T")
NA, NB = td.SETTINGS["nA"], td.SETTINGS["nB"]
GSTEP = 1_000_000
CHUNK = 24
G_MAIN = 144
G_TAU = 24
TOPK = 10
SIM_SEED = 777
VOLTS = ("113", "157.5", "180")
TAU0 = .01
EBANDS = ((0., 113/30), (113/30, 5.25), (5.25, 6.), (6., math.inf))
YBANDS = ((0., .9), (.9, .99), (.99, 1.0000001))
CACHE = ROOT/"logs/t282"
BACKUP = MIRROR/"t282"
OUT = ROOT/"findings/t282_pump.json"
T249, T280 = ROOT/"findings/t249_density.json", ROOT/"findings/t280_reprice.json"
CODE = [HERE, ROOT/"scripts/t282_sampler.py"] + [ROOT/f"scripts/{n}.py" for n in (
    "t249_density", "check_stage3a_door", "t243_budget", "t280_reprice", "t275_closure", "c17_batches")]
INPUTS = [T249, T280, ROOT/"findings/t275_closure.json"]


def case_for(kv):
    c = td.b.case(30)._replace(n_central=N)
    return c if kv == "113" else c._replace(phi_p=float(kv)*1e3)


def densities():
    """Declared densities: T-280's converged f_b (f_scat = f_dens for D-T) at each plug."""
    d = json.loads(T280.read_bytes())["drain"]
    return {kv: d[kv]["f_b"] for kv in VOLTS}


def points():
    """(plug, density label, f, pump time, groups). Main and control at 10 ms; the pump-time pairs at 157.5 kV."""
    f = densities()
    pts = {}
    for kv, ctrl in (("113", "180"), ("157.5", "113"), ("180", "113")):
        pts[f"{kv}/f{kv}/10"] = dict(kv=kv, flabel=f"f{kv}", f=f[kv], tau=TAU0, G=G_MAIN, role="main")
        pts[f"{kv}/f{ctrl}/10"] = dict(kv=kv, flabel=f"f{ctrl}", f=f[ctrl], tau=TAU0, G=G_MAIN, role="control")
    for tau, ms, k in ((.003, "3", .95), (.03, "30", 1.08)):
        pts[f"157.5/f157.5/{ms}"] = dict(kv="157.5", flabel="f157.5", f=f["157.5"], tau=tau, G=G_TAU, role="tau")
        pts[f"157.5/f157.5x{k:g}/{ms}"] = dict(kv="157.5", flabel=f"f157.5x{k:g}", f=f["157.5"]*k, tau=tau,
                                               G=G_TAU, role="tau")
    return pts


# ---------------------------------------------------------------- one population

def population(sp, isp, case, f, tau, seed):
    """sim_pop_E's calls with the extended sampler."""
    l = L_B-door.LB_EXTRA
    rng = np.random.default_rng(seed)
    pd = door.fuel_population(sp, door.E_BB, l, 0.0, "sin2", NA, NB, rng,
                              wid_fn=door.strip_fn_D(sp, door.E_BB, l, 0.0, "sin2", f, 1.0, case=case), case=case)
    ions = door._ions_D(sp, pd, door.E_BB, l, "sin2", 0.0, 0.5*door.scat_coef(sp, f, 1.0, case=case), True,
                        case=case)
    o = smp.simulate_coll_x(ions, rng, taus=(tau,), t_max=door.E_HORIZON*tau, case=case)
    return pd, o


def per_ion(o, pd, case):
    """Per-ion values whose stratified means are the reported quantities."""
    v = {k: o[k][:, 0] for k in ("P", "lost", "ret", "circ", "Nb") + smp.EXTRA}
    v["trap"] = o["trapped_ever"].astype(float)
    v["lost_first"] = v["lost"]-v["lost_tr"]
    v["ret_first"] = v["ret"]-v["ret_tr"]
    w = pd["W"]/case.T
    y = pd["mu"]*door.B_T/pd["W"]
    v["PW"], v["lostW"], v["trapW"] = v["P"]*w, v["lost"]*w, v["trap"]*w
    for k, (a, b) in enumerate(EBANDS):
        m = (w >= a) & (w < b)
        v[f"P_E{k}"], v[f"trap_E{k}"], v[f"lost_E{k}"] = v["P"]*m, v["trap"]*m, v["lost"]*m
        v[f"tP_E{k}"] = v["tP"]*m
    for k, (a, b) in enumerate(YBANDS):
        m = (y >= a) & (y < b)
        v[f"P_Y{k}"], v[f"trap_Y{k}"] = v["P"]*m, v["trap"]*m
    return v


def sums(v, pd):
    """Per-stratum sufficient statistics of the self-normalised estimator."""
    out = []
    for s in (0, 1):
        m = pd["stratum"] == s
        w = pd["w"][m]
        out.append(dict(n=int(m.sum()), sw=float(w.sum()), sw2=float((w*w).sum()),
                        S={k: float((w*x[m]).sum()) for k, x in v.items()},
                        sP2=float(((w*v["P"][m])**2).sum()), n_trapped=int(v["trap"][m].sum())))
    for s in (0, 1):
        m = pd["stratum"] == s
        wP = pd["w"][m]*v["P"][m]
        out[s]["top_wP"] = [float(x) for x in np.sort(wP)[::-1][:TOPK]]
    return dict(strata=out, sA=pd["sA"], sB=pd["sB"])


def draw_group(sp, isp, case, f, g):
    """Group g's entering population (its own seed; independent of plug potential at fixed f)."""
    l = L_B-door.LB_EXTRA
    rng = np.random.default_rng(door.E_SEED+100*isp+GSTEP*g)
    return door.fuel_population(sp, door.E_BB, l, 0.0, "sin2", NA, NB, rng,
                                wid_fn=door.strip_fn_D(sp, door.E_BB, l, 0.0, "sin2", f, 1.0, case=case), case=case)


def unit(p, c, check):
    """Chunk c: groups CHUNK c .. CHUNK (c+1) - 1, one sampler call per species."""
    case = case_for(p["kv"])
    l = L_B-door.LB_EXTRA
    res = {}
    for isp, sp in enumerate(SPECIES):
        check()
        gs = range(CHUNK*c, CHUNK*(c+1))
        pds = [draw_group(sp, isp, case, p["f"], g) for g in gs]
        if len({q["sA"] for q in pds}) != 1:
            raise ValueError("strip mass differs between groups")
        cat = {k: np.concatenate([q[k] for q in pds]) for k in ("W", "mu", "w", "stratum")}
        cat.update(sA=pds[0]["sA"], sB=pds[0]["sB"])
        ions = door._ions_D(sp, cat, door.E_BB, l, "sin2", 0.0, 0.5*door.scat_coef(sp, p["f"], 1.0, case=case),
                            True, case=case)
        rng = np.random.default_rng(SIM_SEED+100*isp+GSTEP*c)
        o = smp.simulate_coll_x(ions, rng, taus=(p["tau"],), t_max=door.E_HORIZON*p["tau"], case=case)
        v = per_ion(o, cat, case)
        groups, start = [], 0
        for q in pds:
            sl = slice(start, start+q["W"].size)
            start += q["W"].size
            groups.append(sums({k: x[sl] for k, x in v.items()}, q))
        res[sp] = dict(groups=groups, iterations=o["iterations"], splits=o["diag"]["splits"],
                       macro_steps=o["diag"]["macro_steps"], max_active=o["diag"]["max_active"],
                       max_rel_dW_rf_off=o["diag"]["max_rel_dW_rf_off"])
    return res


def regression_unit(check):
    """Group 0 at 113 kV and T-249's f_scat_used must reproduce T-249's populations exactly. Also the anatomy of
    the estimator's variance (item 0)."""
    raw = t249_row()["raw"]
    case = case_for("113")
    f = raw["f_scat_equiv_used"]
    res = {}
    for isp, sp in enumerate(SPECIES):
        check()
        pd, o = population(sp, isp, case, f, TAU0, door.E_SEED+100*isp)
        c, rows = door.fuel_reduce_D(sp, o, np.ones(pd["W"].size, bool), pd, taus=(TAU0,), case=case)
        mine = dict(c, **rows[0], iterations=o["iterations"], max_active=o["diag"]["max_active"])
        old = raw["pops"][sp]
        keys = ("P_pumped", "P_pumped_err", "P_pumped_upper95", "P_lost_plug", "P_returned",
                "P_still_trapped_at_horizon", "P_trapped", "P_trapped_err", "n_trapped", "n_trapped_outside_strip",
                "mean_bounces_trapped", "iterations", "max_active", "strip_prob_sA")
        same = {k: mine[k] == old[k] for k in keys}
        # Anatomy: contributions w_i P_i to the strip-stratum mean.
        m = pd["stratum"] == 0
        wP = pd["w"][m]*o["P"][m, 0]
        srt = np.sort(wP)[::-1]
        tr = o["trapped_ever"][m]
        res[sp] = dict(same=same, all_same=all(same.values()), n_A=int(m.sum()), n_B=int((~m).sum()),
                       sA=pd["sA"], n_trapped=int(tr.sum()), n_pumped_positive=int((wP > 0).sum()),
                       ess_pumped=float(wP.sum()**2/(wP*wP).sum()),
                       share_top10=float(srt[:10].sum()/srt.sum()), share_top1pct=float(
                           srt[:max(1, int(.01*tr.sum()))].sum()/srt.sum()),
                       weight_cv_strip=float(pd["w"][m].std()/pd["w"][m].mean()),
                       splits=o["diag"]["splits"], macro_steps=o["diag"]["macro_steps"],
                       rel_err_P=rows[0]["P_pumped_err"]/rows[0]["P_pumped"])
    return res


def t249_row():
    row, = [r for r in json.loads(T249.read_bytes())["rows"] if r["case"]["n_central_m3"] == N]
    return row


# ---------------------------------------------------------------- pooled estimates and jackknife (pure)

def estimate(groups, key, drop=None):
    """Pooled self-normalised stratified mean of per-ion value ``key`` over groups (list of sums dicts)."""
    est = 0.
    for s, ps in ((0, "sA"), (1, "sB")):
        sw = sum(gr["strata"][s]["sw"] for i, gr in enumerate(groups) if i != drop)
        if sw > 0:
            est += groups[0][ps]*sum(gr["strata"][s]["S"][key] for i, gr in enumerate(groups) if i != drop)/sw
    return est


def jackknife(fn, G):
    """Delete-one-group jackknife of scalar or dict-of-scalar statistic fn(drop)."""
    full = fn(None)
    reps = [fn(g) for g in range(G)]
    if isinstance(full, dict):
        return {k: (full[k], _jk_se([r[k] for r in reps])) for k in full}
    return full, _jk_se(reps)


def _jk_se(reps):
    r = np.asarray(reps, float)
    G = r.size
    return float(math.sqrt((G-1)/G*((r-r.mean())**2).sum()))


def pass_split(sp, case, nW=4001, ny=1001):
    """door.t_pass_mean split into ions that clear the plug and ions it reflects (RF off, same quadrature):
    flux fraction over the plug and the mean pass time of each class."""
    T = case.T
    Z, Am = case.zm(sp)
    q, m = Z*door.E, Am*door.AMU
    W = np.linspace(0.0, 40.0*T, nW)[1:]
    y = (np.arange(ny)+0.5)/ny
    K = W[:, None]*(1.0-y[None, :]*door.E_BB/door.B_T)-q*case.phi_b
    v = np.sqrt(2.0*K/m)
    over = W[:, None]*(1.0-y[None, :]*door.E_BB/door.B_T) > q*case.phi_p
    pdf = door.flux_maxwell_pdf(W, T)
    norm = np.trapezoid(pdf, W)
    frac = np.trapezoid(pdf*over.mean(axis=1), W)/norm
    t_over = np.trapezoid(pdf*np.where(over, L_B/v, 0.).mean(axis=1), W)/norm
    t_refl = np.trapezoid(pdf*np.where(over, 0., 2*L_B/v).mean(axis=1), W)/norm
    return dict(over_fraction=float(frac), t_over_s=float(t_over/frac), t_reflected_s=float(t_refl/(1-frac)),
                t_pass_s=float(t_over+t_refl))


class Voltage:
    """Fixed point at one plug and pump time from two densities (power law in f per species)."""

    def __init__(self, kv, tau, pts):
        self.kv, self.tau = kv, tau
        self.case = case_for(kv)
        self.pts = pts                      # list of (f, groups) of length 2
        self.fp = {s: door.f_pass_E(s, door.E_BB, L_B, case=self.case) for s in SPECIES}
        self.tp = {s: door.t_pass_mean(s, door.E_BB, L_B, case=self.case) for s in SPECIES}
        self.nu = {s: door.nu_entry(s, L_c=L_C, case=self.case) for s in SPECIES}

    def law(self, drop=None):
        (f1, g1), (f2, g2) = self.pts
        out = {}
        for s in SPECIES:
            a = estimate([u[s] for u in g1], "P", drop)
            b = estimate([u[s] for u in g2], "P", drop)
            out[s] = (f1, a, math.log(b/a)/math.log(f2/f1))
        return out

    @staticmethod
    def at(law, f):
        return {s: a*(f/f1)**beta for s, (f1, a, beta) in law.items()}

    def implied(self, P):
        return door.f_scat_of({s: self.fp[s]*(1+self.tau*P[s]/self.tp[s]) for s in SPECIES}, case=self.case)

    def pump(self, P):
        return sum(.5*self.nu[s]*P[s] for s in SPECIES)

    def solve(self, drop=None):
        law = self.law(drop)
        fs = [f for f, _ in self.pts]
        f = brentq(lambda z: self.implied(self.at(law, z))-z, .3*min(fs), 3*max(fs), xtol=1e-15, rtol=1e-14)
        P = self.at(law, f)
        ftr = {s: self.fp[s]*self.tau*P[s]/self.tp[s] for s in SPECIES}
        return dict(f=f, p=self.pump(P), P_D=P["D"], P_T=P["T"], beta_D=law["D"][2], beta_T=law["T"][2],
                    f_b=door.f_dens_of({s: self.fp[s]+ftr[s] for s in SPECIES}, case=self.case),
                    trapped_over_passing=door.f_dens_of(ftr, case=self.case)/door.f_dens_of(self.fp, case=self.case))

    def p_at(self, f, drop=None):
        return self.pump(self.at(self.law(drop), f))


# ---------------------------------------------------------------- units and running

def code_hashes():
    return {p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in CODE}


SEALED = ("scripts/t282_sampler.py", "scripts/check_stage3a_door.py", "scripts/t249_density.py",
          "scripts/t243_budget.py")


def unit_file(key):
    return key.replace("/", "__")+".json"


def load(key):
    p = CACHE/unit_file(key)
    if not p.exists():
        return None
    r = json.loads(p.read_bytes())
    now = code_hashes()
    if r["key"] != key or any(r["code"][k] != now[k] for k in SEALED):
        raise ValueError(f"stale unit {key}")
    return r


def keys():
    pts = points()
    order = ["113/f113/10", "113/f180/10", "157.5/f157.5/10", "157.5/f113/10", "180/f180/10", "180/f113/10"]
    order += [k for k in pts if pts[k]["role"] == "tau"]
    return ["reg"] + [f"{k}/c{c}" for k in order for c in range(pts[k]["G"]//CHUNK)]


def solve_key(key, check):
    if key == "reg":
        return regression_unit(check)
    k, c = key.rsplit("/c", 1)
    return unit(points()[k], int(c), check)


def run():
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    if not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("D unavailable")
    todo = keys()
    rep = RunReporter(title="t282_pump", kind="generic", uses_gpu=False,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"t282_pump:{CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=todo, weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    try:
        for key in todo:
            check()
            if load(key) is None:
                rep.unit_started("Units", key)
                rep.set_activity(key)
                t0 = monotonic()
                values = solve_key(key, check)
                data = encode(dict(key=key, values=values, seconds=monotonic()-t0, code=code_hashes()))
                commit(CACHE/unit_file(key), data)
                commit(BACKUP/"units"/unit_file(key), data)
                print(key, round(monotonic()-t0, 3), flush=True)
                rep.unit_done("Units", key)
            else:
                rep.unit_done("Units", key, already=True)
            if key == "reg":
                bad = [s for s, r in load("reg")["values"].items() if not r["all_same"]]
                if bad:
                    raise ValueError(f"T-249 regression failed for {bad}")
    except InterruptedError:
        rep.close(state="paused", message="Resume at first unfinished unit")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message=f"{len(todo)} units")
    return score()


def pilot():
    """Timing only: one chunk at the slowest-looking settings; nothing is saved."""
    pts = points()
    out = {}
    for k in ("180/f180/10", "157.5/f157.5x1.08/30"):
        t0 = monotonic()
        unit(pts[k], 0, lambda: None)
        out[k] = monotonic()-t0
        print(k, round(out[k], 3), flush=True)
    n = {k: sum(1 for x in keys() if x.startswith(k+"/c")) for k in pts}
    est = sum(n[k]*out["180/f180/10" if pts[k]["tau"] == TAU0 else "157.5/f157.5x1.08/30"] for k in pts)
    print("units", sum(n.values()), "estimate_s", round(est), flush=True)
    return 0


# ---------------------------------------------------------------- scoring

def chunks_of(k):
    pts = points()
    return [load(f"{k}/c{c}")["values"] for c in range(pts[k]["G"]//CHUNK)]


def groups_of(k):
    """Per-group dicts {species: sums}, in group order."""
    return [{s: ch[s]["groups"][j] for s in SPECIES} for ch in chunks_of(k) for j in range(CHUNK)]


def batch_ratio(x1, x2):
    """Astra desk's ratio of batch means r = mean x2 / mean x1 with SE sd(x2 - r x1) / (sqrt(N) mean x1)."""
    x1, x2 = np.asarray(x1, float), np.asarray(x2, float)
    r = x2.mean()/x1.mean()
    return dict(value=float(r), se=float((x2-r*x1).std(ddof=1)/(math.sqrt(x1.size)*x1.mean())))


def batch_values(v, groups, key="P"):
    """Per-group pump rate (sum over species of nu/2 times the group's own estimate of ``key``)."""
    return [sum(.5*v.nu[s]*estimate([u[s]], key) for s in SPECIES) for u in groups]


def chain(groups, s):
    """Mechanism (b) and band splits (a) for one species at one run (pooled), as a dict of scalars."""
    def e(key, drop):
        return estimate([u[s] for u in groups], key, drop)

    def fn(drop):
        P, trap = e("P", drop), e("trap", drop)
        lt, rt, circ = e("lost_tr", drop), e("ret_tr", drop), e("circ", drop)
        d = dict(P_pumped=P, P_trapped=trap, P_lost_plug=e("lost", drop), P_lost_first_pass=e("lost_first", drop),
                 P_returned_first_pass=e("ret_first", drop),
                 trapped_share_pumped=P/trap, trapped_share_returned=rt/trap, trapped_share_lost_plug=lt/trap,
                 trapped_share_horizon=circ/trap,
                 bounces_to_pump=e("nbP", drop)/P, bounces_to_return=e("nbret_tr", drop)/rt,
                 bounces_to_plug=e("nblost_tr", drop)/lt if lt > 0 else math.nan,
                 ms_to_pump=1e3*e("tP", drop)/P, ms_to_return=1e3*e("tret_tr", drop)/rt,
                 ms_to_plug=1e3*e("tlost_tr", drop)/lt if lt > 0 else math.nan,
                 mean_W_over_T_pumped=e("PW", drop)/P, mean_W_over_T_trapped=e("trapW", drop)/trap,
                 mean_W_over_T_plug_lost=e("lostW", drop)/e("lost", drop))
        for k in range(len(EBANDS)):
            d[f"P_E{k}"], d[f"trap_E{k}"] = e(f"P_E{k}", drop), e(f"trap_E{k}", drop)
            d[f"pumped_per_trapped_E{k}"] = d[f"P_E{k}"]/d[f"trap_E{k}"] if d[f"trap_E{k}"] > 0 else math.nan
            d[f"ms_to_pump_E{k}"] = 1e3*e(f"tP_E{k}", drop)/d[f"P_E{k}"] if d[f"P_E{k}"] > 0 else math.nan
        for k in range(len(YBANDS)):
            d[f"P_Y{k}"], d[f"trap_Y{k}"] = e(f"P_Y{k}", drop), e(f"trap_Y{k}", drop)
        return d
    return fn


def jk_dict(fn, G):
    full = fn(None)
    reps = [fn(g) for g in range(G)]
    return {k: dict(value=full[k], se=_jk_se([r[k] for r in reps]) if np.isfinite(full[k]) else None)
            for k in full}


def score():
    pts = points()
    f = densities()
    reg = load("reg")["values"]
    G = G_MAIN
    data = {k: groups_of(k) for k in pts}
    volts = {kv: Voltage(kv, TAU0, [(pts[f"{kv}/f{kv}/10"]["f"], data[f"{kv}/f{kv}/10"]),
                                    (pts[k2]["f"], data[k2])])
             for kv, k2 in (("113", "113/f180/10"), ("157.5", "157.5/f113/10"), ("180", "180/f113/10"))}
    # 1. precision table and paired ratios
    fixed = {kv: jk_dict(lambda drop, v=v: v.solve(drop), G) for kv, v in volts.items()}
    for kv, v in volts.items():
        fixed[kv]["p_main_point"] = dict(zip(("value", "se"), jackknife(lambda d, v=v: v.p_at(v.pts[0][0], d), G)))
        fixed[kv]["f_star_over_main"] = fixed[kv]["f"]["value"]/v.pts[0][0]
    for kv in fixed:
        fixed[kv]["rel_se_p"] = fixed[kv]["p"]["se"]/fixed[kv]["p"]["value"]
    ratios = {}
    for kv in ("157.5", "180"):
        val, se = jackknife(lambda d, kv=kv: volts[kv].solve(d)["p"]/volts["113"].solve(d)["p"], G)
        ratios[f"p{kv}_over_p113"] = dict(value=val, se=se)
    # correlation of the paired replicates (does pairing help?)
    reps = {kv: np.array([volts[kv].solve(g)["p"] for g in range(G)]) for kv in VOLTS}
    corr = {kv: float(np.corrcoef(reps[kv], reps["113"])[0, 1]) for kv in ("157.5", "180")}
    # 2(a)(b) mechanism at the main runs; (c) pass times; (d) split
    mech = {kv: {s: jk_dict(chain(data[f"{kv}/f{kv}/10"], s), G) for s in SPECIES} for kv in VOLTS}
    ctrl = {kv: {s: jk_dict(chain(data[k], s), G) for s in SPECIES}
            for kv, k in (("113@f180", "113/f180/10"), ("157.5@f113", "157.5/f113/10"),
                          ("180@f113", "180/f113/10"))}

    def bands(kv_run, drop):
        """Pump rate by entry-energy band at a run (rate-weighted over species)."""
        v = volts[kv_run[0]]
        gs = data[kv_run[1]]
        return {f"E{k}": sum(.5*v.nu[s]*estimate([u[s] for u in gs], f"P_E{k}", drop) for s in SPECIES)
                for k in range(len(EBANDS))}
    band_rise = {}
    for kv in ("157.5", "180"):
        for label, run in (("full", (kv, f"{kv}/f{kv}/10")), ("fixed_scatterers", (kv, f"{kv}/f113/10"))):
            def fn(drop, run=run):
                hi, lo = bands(run, drop), bands(("113", "113/f113/10"), drop)
                tot = sum(hi.values())-sum(lo.values())
                return {k: (hi[k]-lo[k])/tot for k in hi} | {"total_rise": tot}
            band_rise[f"{kv}/{label}"] = jk_dict(fn, G)
    passes = {kv: {s: pass_split(s, volts[kv].case) for s in SPECIES} for kv in VOLTS}
    star = {kv: fixed[kv]["f"]["value"] for kv in VOLTS}

    def split(drop):
        v113, v157, v180 = volts["113"], volts["157.5"], volts["180"]
        f113, f180 = v113.solve(drop)["f"], v180.solve(drop)["f"]
        out = {}
        for kv, v in (("157.5", v157), ("180", v180)):
            fstar = v.solve(drop)["f"]
            base = v113.p_at(f113, drop)
            plug = v.p_at(f113, drop)/base
            scat = v.p_at(fstar, drop)/v.p_at(f113, drop)
            out[f"{kv}_plug_at_f113"] = plug
            out[f"{kv}_scatterers_at_plug"] = scat
            out[f"{kv}_total"] = plug*scat
            out[f"{kv}_plug_share_log"] = math.log(plug)/math.log(plug*scat)
        # converse at 180: scatterers first at the 113 kV plug, then plug at the 180 kV density
        s113 = v113.p_at(f180, drop)/v113.p_at(f113, drop)
        p180 = v180.p_at(f180, drop)/v113.p_at(f180, drop)
        out["180_converse_scatterers_at_113_plug"] = s113
        out["180_converse_plug_at_f180"] = p180
        out["180_converse_plug_share_log"] = math.log(p180)/math.log(s113*p180)
        for kv, v in (("113", v113), ("157.5", v157), ("180", v180)):
            (fa, ga), (fb, gb) = v.pts
            out[f"dlnp_dlnf_{kv}"] = math.log(v.p_at(fb, drop)/v.p_at(fa, drop))/math.log(fb/fa)
        return out
    decomposition = jk_dict(split, G)
    # 3. pump time at 157.5 kV (groups 0..G_TAU-1 everywhere, so the slope's jackknife is paired)
    tv = {.003: Voltage("157.5", .003, [(pts["157.5/f157.5/3"]["f"], data["157.5/f157.5/3"]),
                                        (pts["157.5/f157.5x0.95/3"]["f"], data["157.5/f157.5x0.95/3"])]),
          .01: Voltage("157.5", .01, [(volts["157.5"].pts[0][0], volts["157.5"].pts[0][1][:G_TAU]),
                                      (volts["157.5"].pts[1][0], volts["157.5"].pts[1][1][:G_TAU])]),
          .03: Voltage("157.5", .03, [(pts["157.5/f157.5/30"]["f"], data["157.5/f157.5/30"]),
                                      (pts["157.5/f157.5x1.08/30"]["f"], data["157.5/f157.5x1.08/30"])])}

    def taufn(drop):
        r = {t: v.solve(drop) for t, v in tv.items()}
        lt = np.log(list(r))
        lp = np.log([x["p"] for x in r.values()])
        out = {f"{k}_{1e3*t:g}ms": x[k] for t, x in r.items() for k in ("p", "f", "f_b", "trapped_over_passing")}
        out["dlnp_dlntau_fit"] = float(np.polyfit(lt, lp, 1)[0])
        out["dlnp_dlntau_3_10"] = (lp[1]-lp[0])/(lt[1]-lt[0])
        out["dlnp_dlntau_10_30"] = (lp[2]-lp[1])/(lt[2]-lt[1])
        out["dln_ftr_dlntau_fit"] = float(np.polyfit(lt, np.log([x["trapped_over_passing"] for x in r.values()]),
                                                     1)[0])
        return out
    pump_time = jk_dict(taufn, G_TAU)
    pump_time["f_star_over_run_density"] = {
        f"{1e3*t:g}ms": [pump_time[f"f_{1e3*t:g}ms"]["value"]/fx for fx, _ in v.pts] for t, v in tv.items()}
    # Pumped-ion energy, rate weighted over species, at the main runs
    energy = {}
    for kv in VOLTS:
        v, gs = volts[kv], data[f"{kv}/f{kv}/10"]

        def efn(drop, v=v, gs=gs):
            num = sum(.5*v.nu[s]*estimate([u[s] for u in gs], "PW", drop) for s in SPECIES)
            den = sum(.5*v.nu[s]*estimate([u[s] for u in gs], "P", drop) for s in SPECIES)
            return num/den
        energy[kv] = dict(zip(("value", "se"), jackknife(efn, G)))
    # Astra desk's batch estimator: ratios of batch means at fixed density, SE sd(x2 - r x1)/(sqrt N mean x1)
    bv = {k: batch_values(volts[pts[k]["kv"]], data[k]) for k in pts if pts[k]["tau"] == TAU0}
    bv_e0 = {k: batch_values(volts[pts[k]["kv"]], data[k], "P_E0") for k in bv}
    batch = {
        "p_main157.5_over_main113": batch_ratio(bv["113/f113/10"], bv["157.5/f157.5/10"]),
        "p_main180_over_main113": batch_ratio(bv["113/f113/10"], bv["180/f180/10"]),
        "frozen_p157.5_over_p113_at_f113": batch_ratio(bv["113/f113/10"], bv["157.5/f113/10"]),
        "frozen_p180_over_p113_at_f113": batch_ratio(bv["113/f113/10"], bv["180/f113/10"]),
        "frozen_p180_over_p113_at_f180": batch_ratio(bv["113/f180/10"], bv["180/f180/10"]),
        "gate_E0_frozen_157.5_over_113_at_f113": batch_ratio(bv_e0["113/f113/10"], bv_e0["157.5/f113/10"]),
        "gate_E0_frozen_180_over_113_at_f113": batch_ratio(bv_e0["113/f113/10"], bv_e0["180/f113/10"]),
        "gate_E0_frozen_180_over_113_at_f180": batch_ratio(bv_e0["113/f180/10"], bv_e0["180/f180/10"])}
    for k, b in batch.items():
        b["z_from_1"] = (b["value"]-1)/b["se"]
    batch_rel_sd = {k: float(np.std(x, ddof=1)/np.mean(x)) for k, x in bv.items()}
    gate_ok = all(abs(batch[k]["z_from_1"]) <= 3 for k in batch if k.startswith("gate_"))
    # Heavy tail: share of the pooled strip sum of w P carried by the largest parents; effective sample size.
    tails = {}
    for k, gs in data.items():
        for s in SPECIES:
            tops = np.sort(np.concatenate([u[s]["strata"][0]["top_wP"] for u in gs]))[::-1]
            tot = sum(u[s]["strata"][0]["S"]["P"] for u in gs)
            sq = sum(u[s]["strata"][0]["sP2"] for u in gs)
            tails[f"{k}/{s}"] = dict(top1=float(tops[0]/tot), top5=float(tops[:5].sum()/tot),
                                     top10=float(tops[:10].sum()/tot), ess=tot*tot/sq,
                                     n_parents=sum(u[s]["strata"][0]["n"] for u in gs),
                                     n_trapped=sum(u[s]["strata"][0]["n_trapped"] for u in gs))
    band_sum = max(abs(sum(estimate([u[s] for u in gs], f"P_E{j}") for j in range(len(EBANDS)))
                       / estimate([u[s] for u in gs], "P")-1) for gs in data.values() for s in SPECIES)
    # 4. budget
    budget = reprice(fixed, energy)
    # checks
    t280 = json.loads(T280.read_bytes())["drain"]
    chunks = [ch for k in pts for ch in chunks_of(k)]
    checks = dict(
        t249_regression_exact=all(r["all_same"] for r in reg.values()),
        f_pass_matches_t280=max(abs(volts[kv].fp[s]/t280[kv]["species"][s]["f_pass"]-1)
                                for kv in VOLTS for s in SPECIES),
        all_units_rf_off_energy_drift=max(ch[s]["max_rel_dW_rf_off"] for ch in chunks for s in SPECIES),
        sA_equal_across_groups=all(len({u[s]["sA"] for u in gs}) == 1 for gs in data.values() for s in SPECIES),
        frozen_E0_gate_within_3se=bool(gate_ok),
        energy_bands_sum_to_P=band_sum,
        paired_ratio_se_max=max(ratios[k]["se"]/ratios[k]["value"] for k in ratios),
        paired_ratio_se_below_1p5pct=bool(max(ratios[k]["se"]/ratios[k]["value"] for k in ratios) <= .015),
        rel_se_p_max=max(fixed[kv]["rel_se_p"] for kv in VOLTS),
        rel_se_p_target_met=bool(max(fixed[kv]["rel_se_p"] for kv in VOLTS) <= .02),
        f_star_within_5pct_of_main=all(abs(math.log(fixed[kv]["f_star_over_main"])) <= .05 for kv in VOLTS),
        trapped_endings_close=max(abs(
            mech[kv][s]["trapped_share_pumped"]["value"]+mech[kv][s]["trapped_share_returned"]["value"]
            + mech[kv][s]["trapped_share_lost_plug"]["value"]+mech[kv][s]["trapped_share_horizon"]["value"]-1)
            for kv in VOLTS for s in SPECIES))
    t249 = json.loads(T280.read_bytes())["drain"]["113"]["pump_rate_per_s"]
    doc = dict(test="T-282", settings=dict(nA=NA, nB=NB, G_main=G_MAIN, G_tau=G_TAU, group_seed_step=GSTEP,
                                           L_b=L_B, L_C=L_C, tau_s=TAU0, densities=f, energy_bands=EBANDS[:3],
                                           pitch_bands=YBANDS),
               points={k: dict(v) for k, v in pts.items()}, anatomy_t249_population=reg,
               fixed_point=fixed, paired_ratios=ratios, paired_replicate_correlation=corr,
               t249_nominal_upper=t249, mechanism=mech, controls=ctrl, band_share_of_rise=band_rise,
               pass_times=passes, decomposition=decomposition, pump_time_157_5=pump_time,
               pumped_energy_over_T=energy, budget=budget, checks=checks,
               batch_estimator=batch, batch_rel_sd_per_group=batch_rel_sd, heavy_tail=tails,
               cpu_seconds=sum(load(k)["seconds"] for k in keys()),
               notes=["p: pump rate per central-cell fuel ion, sum over species of nu_entry/2 times P_pumped, at the "
                      "pooled fixed point f = F(f) of iterate_E's map with P_pumped(f) a power law through each "
                      "plug's two densities; se: delete-one-group jackknife over the whole pipeline.",
                      "mechanism and band tables are at each plug's main density (T-280's converged f_b), "
                      "f_star_over_main gives the distance to the pooled fixed point.",
                      "E bands (W/T at entry): E0 < 113/30, E1 113/30-5.25, E2 5.25-6, E3 > 6. Y bands: eta = "
                      "mu B_T / W in [0, .9), [.9, .99), [.99, 1].",
                      "decomposition: plug at fixed scatterers = p(V, f*113)/p(113, f*113); scatterers at fixed "
                      "plug = p(V, f*V)/p(V, f*113); plug_share_log = log share of the plug factor."],
               sources={p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in CODE+INPUTS})
    data_b = encode(door.clean(doc))
    for path in (OUT, BACKUP/OUT.name):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data_b)
        if digest(path.read_bytes()) != digest(data_b):
            raise ValueError(f"readback {path}")
    print(digest(data_b), json.dumps(checks), flush=True)
    return 0


def reprice(fixed, energy):
    """T-280 variants (b) and (c) with the resolved p and its 2 sigma interval; pumped ions at 1.5 T and at the
    measured mean; direct ions at the measured exit energy."""
    ref = tc.reference()
    pair = tc.pair_energy_over_t(tc.T_KEV)["total"]
    t280 = json.loads(T280.read_bytes())
    old = dict(zip(SPECIES, ref["tau"]))
    out = {}
    for kv in VOLTS:
        x = t80.XV[kv]
        variants = {"b_Rp0.3": f"x{x:.4f}_Rp0.3"}
        if kv != "113":
            variants["c_Rp0.83_mixed"] = f"x{x:.4f}_Rp0.83"
        p, se = fixed[kv]["p"]["value"], fixed[kv]["p"]["se"]
        for vname, key in variants.items():
            mult = {s: t280["lifetimes"][f"{key}/{s}"]["value"]/t280["cohen_R5_x113"][s] for s in SPECIES}
            tau = [old[s]*mult[s] for s in SPECIES]
            eps = [t280["exit_energy"][f"{key}/{s}"]["mean_exit_energy"] for s in SPECIES]
            rows = []
            for e_name, e_pump in (("1.5T", 1.5), ("measured", energy[kv]["value"])):
                for phi in (0., 1.):
                    for pname, pp in (("p-2se", p-2*se), ("p", p), ("p+2se", p+2*se)):
                        m = {f"{d:g}": t80.budget(ref, pair, tau, eps, pp, d, phi, eps_pump=e_pump)["margin_MW"]
                             for d in t80.DEPS}
                        m0, m1 = (t80.budget(ref, pair, tau, eps, pp, d, phi, eps_pump=e_pump)["margin_MW"]
                                  for d in (0., 1.))
                        rows.append(dict(eps_pump=e_name, eps_pump_value=e_pump, phi=phi, pump=pname, p=pp,
                                         margin_after40_MW=m, zero_margin_deposition=-m0/(m1-m0)))
            out[f"{kv}/{vname}"] = dict(multipliers=mult, eps_dir=eps, rows=rows)
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("pilot", "run", "score"))
    mode = parser.parse_args().mode
    return dict(pilot=pilot, run=run, score=score)[mode]()


if __name__ == "__main__":
    raise SystemExit(main())
