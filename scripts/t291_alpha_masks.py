"""T-291. Alpha energy retention for a lower central field: throat ratios 5, 6.25 and 8.33 at a 180 kV plug.

The T-276 kernel, births, tallies and scorer estimators (scripts/t276_alpha.py and t276_score.py, imported, not
edited) with a new list of loss masks on shared paths. The central field B0 is scanned at a fixed 25 T choke and a
fixed 4.15 T potential peak, so R_T = 25/B0 and R_p = 4.15/B0; chi = 2 x 6 = 12 (180 kV over 30 keV, alpha Z = 2).
Separated surface, lost when U_z^2 - (R_T - 1) k >= 0 and U_z^2 - (R_p - 1) k >= chi (equality lost):

  B0 = 5 T   R_T = 5     R_p = 0.83     (regression: T-276's x6_Rp0.83 mask, bit for bit on T-276's streams)
  B0 = 4 T   R_T = 6.25  R_p = 1.0375   (4.15/4; the brief's rounded 1.04)
  B0 = 3 T   R_T = 25/3  R_p = 4.15/3   (8.33 and 1.38 rounded)
  bracketing, the peak tested at the 1.5 T barrier field: (6.25, 0.375) and (25/3, 0.5).

Mask order (a parent is a superset with a lower index, as the kernel asserts):
  0 rt6.25_rp0.375, 1 rt5_rp0.83, 2 rt6.25_rp1.04 (in 0 and 1), 3 rt8.33_rp0.5 (in 0), 4 rt8.33_rp1.38 (in 2 and 3).

The collision operator, clock and table depend only on n0, T and the logs (homogeneous fixed bath): no field
anywhere in the kernel. Fields enter only through the mask ratios and the hard-edge orbit screen (rho ~ 1/B0).

Streams. Gate units reuse T-276's open streams exactly (t276_alpha.stream_of("open", batch) = 2,760,000 + batch):
same births, same kicks, so the regression mask must equal T-276's x6_Rp0.83 record bit for bit. Production uses
a new family, stream = 2,910,000 + batch (batch < 4), the same Philox layout (particle, fine index, stream, 1024)
and host substreams [stream, 0] for directions. Nothing else uses 2,910,000 to 2,910,999 (T-276 2,760,000-2,763,999;
T-279 2,790,000-2,803,001; T-286 2,860,000-2,874,001; T-287 2,870,000-2,886,999).

Modes (Rule W launcher, GPU slot): run (gates, gate units, production, then score) | score.
"""
import argparse
import json
import math
import sys
from functools import lru_cache
from pathlib import Path
from time import monotonic

import numpy as np

from c17_batches import ROOT, MIRROR, commit, digest, encode
import t276_alpha as ta
import t276_score as sc

HERE = Path(__file__).resolve()
SCRIPTS = HERE.parent
CODE = [HERE, *ta.CODE, SCRIPTS/"t276_score.py", SCRIPTS/"t275_closure.py"]
T276 = ROOT/"findings/t276_alpha.json"
T276_UNITS = ROOT/"logs/t276/units"
CACHE = ROOT/"logs/t291"
BACKUP = MIRROR/"t291"
OUT = ROOT/"findings/t291_alpha_masks.json"
STREAM0 = 2_910_000
CHI = 12.
CHOKE, PEAK, BARRIER = 25., 4.15, 1.5
REG = "rt5_rp0.83"
# name: (B0 in T, R_T, R_p, parent). The regression mask keeps T-276's literal 0.83.
SPEC = (("rt6.25_rp0.375", 4., CHOKE/4, BARRIER/4, -1),
        (REG, 5., 5., .83, -1),
        ("rt6.25_rp1.04", 4., CHOKE/4, PEAK/4, 0),
        ("rt8.33_rp0.5", 3., CHOKE/3, BARRIER/3, 0),
        ("rt8.33_rp1.38", 3., CHOKE/3, PEAK/3, 2))
MASKS = [dict(name=n, chi=CHI, rt=rt, rp=rp, parent=p) for n, _, rt, rp, p in SPEC]
FIELD = {n: b for n, b, *_ in SPEC}
SUPERSETS = {"rt6.25_rp1.04": ("rt6.25_rp0.375", REG), "rt8.33_rp0.5": ("rt6.25_rp0.375",),
             "rt8.33_rp1.38": ("rt6.25_rp1.04", "rt8.33_rp0.5")}
EDGE_FIELDS = (5., 4., 3.)
MAIN = (REG, "rt6.25_rp1.04", "rt8.33_rp1.38")
FORECAST = dict(f_g={REG: (.787, None), "rt6.25_rp1.04": (.810, .010), "rt8.33_rp1.38": (.835, .012)},
                P_H={REG: (.64, None), "rt6.25_rp1.04": (.70, .03), "rt8.33_rp1.38": (.76, .03)},
                edge_points={REG: (4., 5.), "rt8.33_rp1.38": (7., 9.)})


# ---------------------------------------------------------------- units

def stream(kind, batch):
    if not 0 <= batch < ta.BATCHES:
        raise ValueError(batch)
    return ta.stream_of("open", batch) if kind == "gate" else STREAM0+batch


def edge_sums(U0, e0, prompt, out, masks):
    """Hard-edge screen (T-276 section 8.2) at every field in EDGE_FIELDS, grouped as t276_alpha.summarise."""
    n = len(e0)
    grp = np.arange(n)//(n//ta.GROUPS)
    mu0 = U0[:, 2]/np.sqrt(np.sum(U0*U0, axis=1))
    res = {}
    for m, mk in enumerate(masks):
        st, ys, pr = out["status"][:, m], out["ystop"][:, m].astype(float), prompt[:, m]
        late = (st == 1) & ~pr
        ex = np.where(pr, e0, np.where(late, ta.T_KEV*ys, 0.))
        cols = {}
        for f in EDGE_FIELDS:
            w = ta.edge_weight(e0, mu0, f)
            cols[f"W{f:g}"], cols[f"Wx{f:g}"], cols[f"WxE{f:g}"] = w*(e0-ex), 1-w, (1-w)*e0
        res[mk["name"]] = {k: np.bincount(grp, weights=v, minlength=ta.GROUPS).tolist() for k, v in cols.items()}
    return res


def unit(kind, rate, batch, check):
    """t276_alpha.open_unit with an explicit stream and this mask list, plus the edge sums at 5, 4 and 3 T."""
    s = stream(kind, batch)
    U0, y0, extra = ta.SOURCES["mono3520"](s, ta.BATCH)
    e0 = extra.pop("E0", ta.T_KEV*y0)
    prompt = ta.lost_host(U0, MASKS)
    out = ta.run_paths(U0, prompt.astype(np.int32), s, rate, ta.HORIZON, check, masks=MASKS)
    v = ta.summarise(U0, y0, e0, prompt, out, rate, MASKS, extra)
    for name, cols in edge_sums(U0, e0, prompt, out, MASKS).items():
        if cols["W5"] != v["masks"][name]["sums"]["W5"]:
            raise ValueError("edge sums differ from t276_alpha.summarise at 5 T")
        for k, a in cols.items():
            v["masks"][name]["sums"].setdefault(k, a)
    v.update(source="mono3520", rate=rate, batch=batch, stream=s, mask_list=MASKS, kind=kind)
    return v


def keys():
    return [f"{kind}/{r}/{b}" for kind in ("gate", "prod") for b in range(ta.BATCHES) for r in ta.RATES]


def code_hashes():
    return {p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in CODE}


def sealed():
    """T-276 code as T-276 scored it, and its gates passed for the present compute identity."""
    src = json.loads(T276.read_bytes())["sources"]
    now = code_hashes()
    for k in ("scripts/t276_alpha.py", "scripts/t276_score.py", "scripts/t271_paths.py", "scripts/t271_mirror.py",
              "scripts/c17_batches.py"):
        if src[k] != now[k]:
            raise ValueError(f"T-276 code changed: {k}")
    g = json.loads(ta.GATES.read_bytes())
    if not g["passed"] or g["compute"] != ta.compute_identity():
        raise ValueError("T-276 gates not passed for the present kernel")
    return g


@lru_cache(maxsize=None)
def compute_identity():
    import inspect
    parts = [inspect.getsource(f) for f in (stream, edge_sums, unit)]
    parts += [repr(MASKS), repr((STREAM0, CHI, EDGE_FIELDS)), ta.compute_identity()]
    h = code_hashes()
    parts += [h[k] for k in sorted(h) if not k.endswith("t291_alpha_masks.py")]
    return digest("\n".join(parts).encode())


def unit_file(key):
    return key.replace("/", "_")+".json"


def load(key):
    p = CACHE/"units"/unit_file(key)
    if not p.exists():
        return None
    r = json.loads(p.read_bytes())
    if r["key"] != key or r["compute"] != compute_identity():
        raise ValueError(f"stale unit {key}")
    return r


# ---------------------------------------------------------------- gates

def gate_masks():
    """Deterministic predicates (host FP64 = device FP32 = the stated inequality), random fixture, nesting."""
    rows, want = [], []
    # (y, k) at chi = 12 and the expected loss per mask in MASKS order.
    cases = [(12.+1e-3, 0., (1, 1, 1, 1, 1)), (12.-1e-3, 0., (0,)*5),
             (20., 3.3, (0, 1, 0, 0, 0)),             # throat 6.25: 20 < 20.6; throat 5: 20 >= 16.5, plug 20 >= 12.56
             (20., 3., (1, 1, 1, 0, 0)),              # 6.25: 20 >= 18.75, plug 1.0375: 20 >= 15.11; 8.33 throat 25 > 20
             (30., 3.5, (1, 1, 1, 1, 1)),             # 8.33 throat 29.17; plug 1.383: 30 >= 16.84
             (13., 1.5, (1, 0, 0, 1, 0)),             # 0.375 plug 12.56; 0.83 plug 13.25; 1.0375 plug 13.56; 0.5 plug 12.75
             (14., 1.3, (1, 1, 1, 1, 1)),             # 1.383 plug 13.80
             (13.7, 1.3, (1, 1, 1, 1, 0))]            # 1.383 plug 13.798 > 13.7; 1.0375 plug 13.349 ok
    for y, k, w in cases:
        exact = [bool(y >= mk["rt"]*k and y >= mk["chi"]+mk["rp"]*k) for mk in MASKS]
        if exact != [bool(x) for x in w]:
            raise ValueError(f"gate case written wrong at {(y, k)}: {exact}")
        uz = math.sqrt(y-k)
        for sx, sz, axis in ((1, 1, 0), (1, -1, 0), (-1, 1, 1), (1, -1, 1)):
            U = np.zeros(3)
            U[axis] = sx*math.sqrt(k)
            U[2] = sz*uz
            rows.append(U)
            want.append([bool(x) for x in w])
    U, want = np.array(rows), np.array(want)
    host, dev = ta.lost_host(U, MASKS), ta.classify_gpu(U, MASKS)
    ok = bool(np.array_equal(host, want) and np.array_equal(dev, want))
    r = np.random.default_rng(2911)
    V = (r.normal(size=(400000, 3))*5).astype(np.float32).astype(float)
    host, dev = ta.lost_host(V, MASKS), ta.classify_gpu(V, MASKS)
    k = V[:, 0]**2+V[:, 1]**2
    zz = V[:, 2]**2
    scale = 1e-5*(zz+k+1)
    mism, ties, nest = 0, 0, 0
    idx = {mk["name"]: m for m, mk in enumerate(MASKS)}
    for m, mk in enumerate(MASKS):
        tie = (np.abs(zz-(mk["rt"]-1)*k) < scale) | (np.abs(zz-(mk["rp"]-1)*k-mk["chi"]) < scale)
        mism += int((host[:, m] != dev[:, m])[~tie].sum())
        ties += int(tie.sum())
        for sup in SUPERSETS.get(mk["name"], ()):
            p = idx[sup]
            nest += int((host[:, m] & ~host[:, p]).sum()+(dev[:, m] & ~dev[:, p]).sum())
    out = dict(cases=len(rows), deterministic_passed=ok, random_mismatches_off_ties=mism, random_ties=ties,
               nesting_violations=nest, lost_fraction_random=host.mean(0).tolist())
    return out, bool(ok and mism == 0 and nest == 0)


REG_FIELDS = ("hist", "min_plug_residual", "max_overshoot", "max_handoff_y", "min_exit_y")


def regression(key, values):
    """Gate units: the regression mask equals T-276's x6_Rp0.83 record bit for bit (sums, histogram, extrema)."""
    kind, rate, batch = key.split("/")
    if kind != "gate":
        return None
    old = json.loads((T276_UNITS/f"mono3520_{rate}_{batch}.json").read_bytes())["values"]
    if old["stream"] != values["stream"]:
        raise ValueError(f"regression: stream {values['stream']} != T-276 {old['stream']}")
    a, b = values["masks"][REG], old["masks"]["x6_Rp0.83"]
    for f, arr in b["sums"].items():
        if a["sums"][f] != arr:
            raise ValueError(f"regression: {key} sum {f} differs from T-276")
    for f in REG_FIELDS:
        if a[f] != b[f]:
            raise ValueError(f"regression: {key} {f} differs from T-276")
    return len(b["sums"])


# ---------------------------------------------------------------- running

def run():
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    if not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("D unavailable")
    sealed()
    todo = keys()
    rep = RunReporter(title="t291_alpha_masks", kind="generic", uses_gpu=True,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"t291_alpha_masks:{CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=["mask_gate", *todo], weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    try:
        check()
        rep.unit_started("Units", "mask_gate")
        g, ok = gate_masks()
        data = encode(dict(gate_masks=g, passed=ok, compute=compute_identity()))
        commit(CACHE/"gate_masks.json", data)
        commit(BACKUP/"gate_masks.json", data)
        print("mask gate", ok, json.dumps({k: v for k, v in g.items() if k != "lost_fraction_random"}), flush=True)
        if not ok:
            raise ValueError("mask gate failed")
        rep.unit_done("Units", "mask_gate")
        for key in todo:
            check()
            r = load(key)
            if r is None:
                rep.unit_started("Units", key)
                rep.set_activity(key)
                t0 = monotonic()
                kind, rate, batch = key.split("/")
                values = unit(kind, int(rate), int(batch), check)
                r = dict(key=key, values=values, seconds=monotonic()-t0, code=code_hashes(),
                         compute=compute_identity())
                data = encode(json.loads(json.dumps(r, default=lambda o: o.item())))
                commit(CACHE/"units"/unit_file(key), data)
                commit(BACKUP/"units"/unit_file(key), data)
                print(key, round(r["seconds"], 3), "updates", round(values["mean_updates"]), flush=True)
                rep.unit_done("Units", key)
            else:
                rep.unit_done("Units", key, already=True)
            regression(key, r["values"])
    except InterruptedError:
        rep.close(state="paused", message="Resume at first unfinished unit")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message=f"{len(todo)} units")
    return score()


# ---------------------------------------------------------------- scoring

def prompt_rows(pool):
    s = pool.getter()
    N = s("mono3520", 1024, REG, "n")
    y = ta.E_MONO/ta.T_KEV
    rows = {}
    for mk in MASKS:
        p = float(ta.prompt_probability(y, mk["chi"], mk["rt"], mk["rp"]))
        cone = 1-math.sqrt(1-1/mk["rt"])
        got = s("mono3520", 1024, mk["name"], "n_prompt")/N
        tol = 4*math.sqrt(p*(1-p)/N)+1/N
        rows[mk["name"]] = dict(sampled=got, analytic=p, throat_cone=cone, tolerance=tol,
                                sigmas=(got-p)/math.sqrt(p*(1-p)/N), passed=bool(abs(got-p) <= tol))
    return rows


def analyse(pool, units):
    """Every T-276 output per mask on one pool (32 matched groups), plus paired differences from REG."""
    import t275_closure as tc
    ref = tc.reference()
    a_rate = ref["fusion"]/(17.6*tc.MEV*tc.N)
    tau = ta.tau_star()
    D = ref["fusion"]*ref["V"]/(17600.*1e6)
    out = {}
    for mk in MASKS:
        m = mk["name"]
        lad = {n: sc.ladder(pool, q, m) for n, q in sc.QUANT.items()}
        r = dict(R_T=mk["rt"], R_p=mk["rp"], chi=mk["chi"], B0_T=FIELD[m], ladder=lad,
                 selected={n: dict(value=l["value"], allowance=l["allowance"], pick=l["pick"],
                                   levels=l["levels"]) for n, l in lad.items()})
        if m != REG:
            r["minus_reg"] = {n: sc.ladder(pool, q, m, ref=REG) for n, q in sc.QUANT.items()}

        def heat(s, m=m):
            e0 = s("mono3520", 1024, m, "E0")
            q = [s("mono3520", 1024, m, f) for f in ("Qe", "QD", "QT")]
            rr = [s("mono3520", 1024, m, f) for f in ("Re", "RD", "RT")]
            return [x/e0 for x in q]+[x/sum(q) for x in q]+[(b-a)/e0 for a, b in zip(q, rr)]
        v, se = pool.jk(heat)
        lab = [f"{k}_{j}" for k in ("of_birth", "share_of_Q", "rate_minus_endpoint") for j in ("e", "D", "T")]
        r["heat_split_1024"] = {k: dict(value=float(a), se=float(b)) for k, a, b in zip(lab, v, se)}
        t = sc.single(pool, lambda s, m=m: tau*s("mono3520", 1024, m, "t")/s("mono3520", 1024, m, "n"))
        ie = sc.single(pool, lambda s, m=m: tau*s("mono3520", 1024, m, "IE")/s("mono3520", 1024, m, "n"))
        r["residence"] = dict(mean_stop_time_s=t, mean_integral_E_dt_keV_s=ie, a_per_s=a_rate,
                              n_fast_over_n=a_rate*t["value"],
                              p_fast_over_p_thermal=a_rate*ie["value"]/(3*ta.T_KEV),
                              p_fast_over_p_thermal_se=a_rate*ie["se"]/(3*ta.T_KEV),
                              mean_E_while_resident_keV=ie["value"]/t["value"])
        hist = np.zeros(ta.HIST_BINS)
        for u in units.values():
            vv = u["values"]
            if vv["rate"] == 1024:
                hist += np.asarray(vv["masks"][m]["hist"])
        c = np.cumsum(hist)/hist.sum()
        r["stop_time_quantiles_s"] = {str(q): float(tau*ta.HIST_WIDTH*(np.searchsorted(c, q)+1))
                                      for q in (.25, .5, .75, .95)}
        for name, num, den in (("late_exit_fraction", "n_late", "n"), ("late_exit_mean_keV", "Ex_late", "n_late"),
                               ("prompt_energy_fraction", "Ex_prompt", "E0"),
                               ("late_energy_fraction", "Ex_late", "E0")):
            r[name] = sc.single(pool, lambda s, m=m, a=num, b=den: s("mono3520", 1024, m, a)/s("mono3520", 1024, m, b))
        edge = {}
        for B in EDGE_FIELDS:
            fw = sc.single(pool, lambda s, m=m, B=B: s("mono3520", 1024, m, f"W{B:g}")/s("mono3520", 1024, m, "E0"))
            edge[f"{B:g}T"] = dict(
                f_g_weighted=fw,
                f_g_weighted_minus_reg_at_5T=sc.single(
                    pool, lambda s, m=m, B=B: (s("mono3520", 1024, m, f"W{B:g}")-s("mono3520", 1024, REG, "W5"))
                    / s("mono3520", 1024, m, "E0")),
                points_lost=sc.single(pool, lambda s, m=m, B=B: 100*(s("mono3520", 1024, m, "E0")
                                                                       - s("mono3520", 1024, m, "Ex")
                                                                       - s("mono3520", 1024, m, f"W{B:g}"))
                                      / s("mono3520", 1024, m, "E0")),
                excluded_weight=sc.single(pool, lambda s, m=m, B=B: s("mono3520", 1024, m, f"Wx{B:g}")
                                          / s("mono3520", 1024, m, "n")),
                excluded_birth_energy_MW=sc.single(pool, lambda s, m=m, B=B: D*s("mono3520", 1024, m, f"WxE{B:g}")
                                                   / s("mono3520", 1024, m, "n")))
        r["edge"] = edge
        r["edge_at_matching_field"] = dict(field_T=FIELD[m], **edge[f"{FIELD[m]:g}T"])
        out[m] = r
    return out


def score():
    gates = sealed()
    mg = json.loads((CACHE/"gate_masks.json").read_bytes())
    units, seconds = {"gate": {}, "prod": {}}, {}
    reg_fields = 0
    for key in keys():
        u = load(key)
        if u is None:
            raise ValueError(f"missing unit {key}")
        reg_fields = max(reg_fields, regression(key, u["values"]) or 0)
        kind = key.split("/")[0]
        units[kind][key] = u
        seconds[kind] = seconds.get(kind, 0.)+u["seconds"]
    pools = {k: sc.Pool(v) for k, v in units.items()}
    uc = {k: sc.unit_checks(v) for k, v in units.items()}
    pr = {k: prompt_rows(p) for k, p in pools.items()}
    res = {k: analyse(pools[k], units[k]) for k in pools}
    t276 = json.loads(T276.read_bytes())["masks"]["x6_Rp0.83"]["selected"]
    prod_reg = res["prod"][REG]["selected"]
    gate_reg = res["gate"][REG]["selected"]
    regress = dict(
        bit_for_bit=dict(units=len(units["gate"]), fields_per_unit=reg_fields, passed=True,
                         what="regression-mask group sums, stop-time histogram and extrema equal T-276 x6_Rp0.83 "
                              "on T-276's own streams"),
        gate_sample_equals_t276={n: dict(t291=gate_reg[n]["value"], t276=t276[n]["value"],
                                         equal=bool(gate_reg[n]["value"] == t276[n]["value"]))
                                 for n in ("f_g", "f_heat", "P_H")},
        production_vs_t276={n: dict(t291=prod_reg[n]["value"], t276=t276[n]["value"],
                                    difference=prod_reg[n]["value"]-t276[n]["value"],
                                    se_independent=math.sqrt(2)*res["prod"][REG]["ladder"][n]["se"]["f3"],
                                    within_2_se=bool(abs(prod_reg[n]["value"]-t276[n]["value"])
                                                     <= 2*math.sqrt(2)*res["prod"][REG]["ladder"][n]["se"]["f3"]))
                            for n in ("f_g", "f_heat", "P_H")})
    checks = dict(t276_gates_passed=bool(gates["passed"]), mask_gate_passed=bool(mg["passed"]),
                  regression_bit_for_bit=True,
                  unit_checks={k: bool(v["passed"]) for k, v in uc.items()},
                  prompt_passed={k: all(r["passed"] for r in v.values()) for k, v in pr.items()},
                  unresolved_picks=[f"{k}/{m}/{part}/{n}" for k, rr in res.items() for m, r in rr.items()
                                    for part in ("ladder", "minus_reg") for n, l in r.get(part, {}).items()
                                    if l["pick"] == "unresolved"])
    release = bool(checks["t276_gates_passed"] and checks["mask_gate_passed"] and all(checks["unit_checks"].values())
                   and all(checks["prompt_passed"].values()))
    fc = forecast(res["prod"])
    doc = dict(test="T-291", model=dict(chi=CHI, choke_T=CHOKE, peak_T=PEAK, barrier_T=BARRIER, masks=MASKS,
                                        fields=FIELD, radius_m=ta.RADIUS_M, rates_per_tau_star=list(ta.RATES),
                                        births_per_sample=ta.BATCHES*ta.BATCH, groups=pools["prod"].G,
                                        tau_star_s=ta.tau_star(), horizon_tau_star=ta.HORIZON),
               streams=dict(gate="T-276 open streams 2,760,000 + batch (t276_alpha.stream_of('open', b))",
                            production=f"{STREAM0} + batch, batches 0-3; Philox (particle, fine index, stream, 1024); "
                                       "host directions default_rng([stream, 0])"),
               checks=checks, release=release, regression=regress, mask_gate=mg["gate_masks"],
               unit_checks=uc, prompt=pr, production=res["prod"], gate_sample=res["gate"], forecast=fc,
               wall_seconds=seconds, gpu_seconds_total=sum(seconds.values()),
               notes=["Headline values are the production sample (new streams). The gate sample is T-276's own births "
                      "and kicks with the new masks: an independent replicate of every mask.",
                      "f_g, f_heat, P_H, ladders, picks and allowances by t276_score.ladder (section 7 rule, 2.04 SE, "
                      "tolerance 0.005); minus_reg is the paired ladder of mask minus the R_T = 5 regression mask.",
                      "Edge screen: t276_alpha.edge_weight (hard edge at a = 1.6442 m, uniform guiding centres, "
                      "birth orbit) at 5, 4 and 3 T on every mask at 1024; the matching field is 25/R_T.",
                      "p_fast ratio uses T-276's a = fusion births per fuel ion per second of the T-275 reference row.",
                      "The collision operator has no field dependence: only masks and the edge screen change with B0."],
               sources={p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in CODE+[T276, ta.GATES]})
    if not release:
        raise ValueError(f"T-291 not written: failed checks {checks}")
    data = encode(json.loads(json.dumps(doc, default=lambda o: o.item())))
    for path in (OUT, BACKUP/OUT.name):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        if digest(path.read_bytes()) != digest(data):
            raise ValueError(f"readback {path}")
    print(digest(data), json.dumps({k: v for k, v in checks.items()}), flush=True)
    for m, r in res["prod"].items():
        s = r["selected"]
        print(m, *(f"{n} {s[n]['value']:.4f}+-{s[n]['allowance']:.4f}({s[n]['pick']})" for n in ("f_g", "f_heat", "P_H")),
              "edge", round(r["edge_at_matching_field"]["points_lost"]["value"], 2), flush=True)
    return 0


def forecast(prod):
    out = {}
    for m, (c, w) in FORECAST["f_g"].items():
        v, a = prod[m]["selected"]["f_g"]["value"], prod[m]["selected"]["f_g"]["allowance"]
        lo, hi = (c-w, c+w) if w else (c-.0005-a, c+.0005+a)
        out[f"f_g_{m}"] = dict(forecast=[c-w, c+w] if w else c, value=v, hit=bool(lo <= v <= hi))
    for m, (c, w) in FORECAST["P_H"].items():
        v, a = prod[m]["selected"]["P_H"]["value"], prod[m]["selected"]["P_H"]["allowance"]
        lo, hi = (c-w, c+w) if w else (c-.005-a, c+.005+a)
        out[f"P_H_{m}"] = dict(forecast=[c-w, c+w] if w else c, value=v, hit=bool(lo <= v <= hi))
    for m, (lo, hi) in FORECAST["edge_points"].items():
        v = prod[m]["edge_at_matching_field"]["points_lost"]["value"]
        out[f"edge_points_{m}"] = dict(forecast=[lo, hi], value=v, hit=bool(lo <= v <= hi))
    gain = prod["rt8.33_rp1.38"]["minus_reg"]["f_g"]["value"]
    screened = prod["rt8.33_rp1.38"]["edge"]["3T"]["f_g_weighted_minus_reg_at_5T"]["value"]
    out["edge_cancels_most_of_gain_at_3T"] = dict(gain_unscreened=gain, gain_screened=screened,
                                                   hit=bool(gain > 0 and screened < .5*gain))
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("run", "score"))
    return run() if parser.parse_args().mode == "run" else score()


if __name__ == "__main__":
    raise SystemExit(main())
