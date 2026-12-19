"""T-327. Alpha retention with spin-polarised D-T fuel, by importance re-weighting of the sealed alpha runs.

Physics (chair's statement of Kulsrud, Furth, Valeo and Goldhaber 1982; Astra desk 1 checks it in
notes/t329_polarised_fuel.md, so the angular law is the single swappable function `pitch_density`):
  D vector polarisation PV, tensor PT; T polarisation PT3; all along B.
  dsigma/dOmega = (sigma0/4 pi){1 - PV PT3/2 + (1/2)[3 PV PT3 sin^2 th + (1/2) PT (1 - 3 cos^2 th)]},
  reactivity factor 1 + PV PT3/2. With the birth pitch xi = cos th relative to the local field the birth pitch
  density is g(xi) = {1 - PV PT3/2 + (3/2) PV PT3 (1 - xi^2) + (1/4) PT (1 - 3 xi^2)} / (2 (1 + PV PT3/2)).
  A fraction f of both fuels fully polarised parallel: PV = PT = PT3 = f. Anti-parallel control: PV = PT = 1,
  PT3 = -1 (reactivity 0.5, births peaked along B).

Method: the saved unit files hold group sums only, so the sealed units are rerun unedited on their own streams with
per-birth capture (births, Philox kicks and summaries imported from t297_alpha_te, t307_alpha_band and
t311_alpha_dwell). Each rerun's summary must equal the archived unit bit for bit (the f = 0 regression); each birth
then carries the weight w = g(xi0)/(1/2), where xi0 is its starting pitch relative to the local field (T-297: the
mirror axis at the birth point; T-307/T-311: the pool pitch xi of birth_core). Polarisation is assumed to follow the
field adiabatically everywhere; spin survival is not tested.

Commands (Rule W launcher only): run [--only SYS] (GPU: per-birth reruns, capped), score (CPU).
"""
import argparse
import json
import math
import sys
from pathlib import Path
from time import monotonic

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from c17_batches import ROOT, MIRROR  # noqa: E402

HERE = Path(__file__).resolve()
CACHE = ROOT/"logs/t327"
OUT = ROOT/"findings/t327_polarised_alphas.json"
BACKUP = MIRROR/"t327"
CAP_S = 30*60.
RATE = 1024
GROUP = 8192
XI_CONE = math.sqrt(.75)          # leg loss-cone pitch quoted in the forecast (|xi| above 0.866)

# (PV, PT, PT3)
CASES = {"f1": (1., 1., 1.), "f0.8": (.8, .8, .8), "f0.5": (.5, .5, .5), "f0": (0., 0., 0.),
         "anti1": (1., 1., -1.)}

T297_MASKS = ("rt8.33_rp1.38", "rt6.25_rp1.04", "rt5_rp0.83")       # 3 T, 4 T, 5 T central field
T297_FIELD = {"rt8.33_rp1.38": 3., "rt6.25_rp1.04": 4., "rt5_rp0.83": 5.}
T297_TE = (30., 25., 20., 15.)
BAND_MASKS = ("k1",)                                                # T-307 calibrated single rate
DWELL_MASKS = ("cum", "walk", "reset")                              # T-311 dwell laws
EIGHT_TE = (30., 24.)
SIDES = {-1: "unknown", 0: "born_in_band", 1: "passing_side", 2: "trapped_side", 3: "pocket_birth"}


# ---------------------------------------------------------------- angular law (swappable)

def pitch_density(xi, PV, PT, PT3):
    """Birth pitch density on [-1, 1] (normalised) for polarisations along B."""
    xi = np.asarray(xi, float)
    a = PV*PT3
    return (1-a/2+1.5*a*(1-xi*xi)+.25*PT*(1-3*xi*xi))/(2*(1+a/2))


def reactivity_factor(PV, PT, PT3):
    return 1+PV*PT3/2


def weight(xi, case):
    return pitch_density(xi, *CASES[case])/.5


def beyond_cone_fraction(PV, PT, PT3, xc=XI_CONE):
    """Exact fraction of births with |xi| > xc (closed form of the integral of pitch_density)."""
    a = PV*PT3

    def F(x):    # integral of the numerator from 0 to x
        return (1-a/2)*x+1.5*a*(x-x**3/3)+.25*PT*(x-x**3)
    return 2*(F(1.)-F(xc))/(2*(1+a/2))


# ---------------------------------------------------------------- GPU capture

def unit_list(only=None):
    """Trim order: T-311 reset/cum at 30 keV and T-297 25 keV first, then the rest."""
    u = [("dwell", 30., 0), ("dwell", 30., 1)]
    u += [("t297", 25., b) for b in range(4)]
    u += [("t297", te, b) for te in (30., 20., 15.) for b in range(4)]
    u += [("dwell", 24., 0), ("dwell", 24., 1)]
    u += [("band", te, b) for te in EIGHT_TE for b in range(4)]
    return [x for x in u if only is None or x[0] in only]


def ufile(sys_, te, b):
    return CACHE/"units"/f"{sys_}_{te:g}_{b}.npz"


ARCH_SECONDS = {"dwell": 120., "band": 18., "t297": 1.3}


def _same(a, b):
    return json.loads(json.dumps(a)) == json.loads(json.dumps(b))


def capture_t297(te, b, check):
    import t276_alpha as ta
    import t297_alpha_te as tq
    key = f"prod/{te:g}/{RATE}/{b}"
    arch = tq.load(key)
    if arch is None:
        raise ValueError(f"no archived unit {key}")
    s = tq.stream_of("open", b)
    U0, y0, extra = ta.SOURCES["mono3520"](s, ta.BATCH)
    e0 = extra.pop("E0", tq.TI*y0)
    prompt = ta.lost_host(U0, tq.MASKS)
    out = tq.run_paths(U0, prompt.astype(np.int32), s, RATE, ta.HORIZON, check, te, masks=tq.MASKS)
    v = ta.summarise(U0, y0, e0, prompt, out, RATE, tq.MASKS, extra)
    for name, cols in tq.t91.edge_sums(U0, e0, prompt, out, tq.MASKS).items():
        for k, a in cols.items():
            v["masks"][name]["sums"].setdefault(k, a)
    grp = np.arange(len(e0))//(len(e0)//ta.GROUPS)
    led = tq.ledger_cols(U0, out, prompt, tq.MASKS)
    for name, cols in led.items():
        for k, a in cols.items():
            v["masks"][name]["sums"][k] = np.bincount(grp, weights=a, minlength=ta.GROUPS).tolist()
    nfields = 0
    for name in T297_MASKS:
        A, R = v["masks"][name], arch["values"]["masks"][name]
        if not _same(A["sums"], R["sums"]) or not _same(A["hist"], R["hist"]):
            raise ValueError(f"f=0 regression: {key} {name} differs from the archived T-297 unit")
        nfields += len(R["sums"])+1
    mu0 = U0[:, 2]/np.sqrt(np.sum(U0*U0, axis=1))
    cols = dict(xi=mu0, E0=e0)
    for m, mk in enumerate(tq.MASKS):
        name = mk["name"]
        if name not in T297_MASKS:
            continue
        st, ys, pr = out["status"][:, m], out["ystop"][:, m].astype(float), prompt[:, m]
        late = (st == 1) & ~pr
        ex = np.where(pr, e0, np.where(late, tq.TI*ys, 0.))
        if not _same(np.bincount(grp, weights=ex, minlength=ta.GROUPS).tolist(),
                     arch["values"]["masks"][name]["sums"]["Ex"]):
            raise ValueError(f"per-birth Ex regression {key} {name}")
        cols[f"{name}:Ex"] = ex
        cols[f"{name}:prompt"] = pr
        cols[f"{name}:late"] = late
        cols[f"{name}:unres"] = st == 0
        for j in ("e", "D", "T"):
            cols[f"{name}:Q{j}"] = led[name][f"Q64{j}"]
    return cols, nfields


def capture_eight(kind, te, b, check):
    import t307_alpha_band as band
    if kind == "band":
        key = band.unit_key(te, RATE, b)
        arch = band.load(key)
        tab = band.load_tables()["tables"]["1"]
        edges, up, dn = band.shell_rates(tab)
        B = band.births(b, band.BATCH, edges)
        st0, side0 = band.prompt_status(B, edges)
        out = band.run_paths(B["U0"], st0, side0, B["cell"], B["shell"], B["tstar"], B["thr"], B["wait_u"], up, dn,
                             edges, te, band.stream("speed", b), band.stream("jump", b), RATE, check)
        v = band.summarise(B, out, RATE)
        masks, keep = band.MASKS, BAND_MASKS
    else:
        import t311_alpha_dwell as dw
        key = dw.unit_key(te, RATE, b)
        arch = dw.load(key)
        edges, up, dn = band.shell_rates(band.load_tables()["tables"]["1"])
        B = band.births(b, band.BATCH, edges)
        out = dw.run_dwell(B, b, edges, up, dn, te, RATE, check)
        v = dw.summarise(B, out, RATE)
        masks, keep = dw.MASKS, DWELL_MASKS
    if arch is None:
        raise ValueError(f"no archived unit {key}")
    nfields = 0
    for name in keep:
        A, R = v["masks"][name], arch["values"]["masks"][name]
        for f, a in R.items():
            if not _same(A[f], a):
                raise ValueError(f"f=0 regression: {kind} {key} {name} field {f} differs from the archive")
            nfields += 1
    for f in ("n", "E0", "pocket", "strata", "shells"):
        if not _same(v[f], arch["values"][f]):
            raise ValueError(f"f=0 regression: {kind} {key} {f}")
        nfields += 1
    TI = band.TI
    U32 = np.asarray(B["U0"], np.float32).astype(float)
    E0 = TI*np.sum(U32*U32, axis=1)
    cols = dict(xi=np.asarray(B["xi"], float), E0=E0, s=np.asarray(B["s"], float), lam=np.asarray(B["lam"], float),
                pocket=np.asarray(B["pocket"], bool))
    yend = np.sum(out["v"]**2, axis=1)
    for k, mk in enumerate(masks):
        name = mk["name"]
        if name not in keep:
            continue
        st, step, ys = out["status"][:, k], out["step"][:, k], out["ystop"][:, k].astype(float)
        lost, unres = st == 3, st == 0
        prompt = lost & (step == 0)
        Ewall = np.where(lost, TI*ys, 0.)
        s64 = out["snap64"][:, 5*k:5*k+5]
        s64 = np.where(unres[:, None], out["base64"], s64)
        s64 = np.where(prompt[:, None], 0., s64)
        Q = TI*s64[:, 1:4]
        gi = np.arange(len(E0))//GROUP
        if not _same(np.bincount(gi, weights=Ewall, minlength=len(E0)//GROUP).tolist(),
                     arch["values"]["masks"][name]["Ewall"]):
            raise ValueError(f"per-birth Ewall regression {key} {name}")
        cols[f"{name}:Ewall"] = Ewall
        cols[f"{name}:lost"] = lost
        cols[f"{name}:prompt"] = prompt
        cols[f"{name}:unres"] = unres
        cols[f"{name}:Eunres"] = np.where(unres, TI*yend, 0.)
        cols[f"{name}:side"] = out["side"][:, k].astype(np.int8)
        for j, c in zip(("e", "D", "T"), Q.T):
            cols[f"{name}:Q{j}"] = c
    return cols, nfields


def capture(unit, check):
    kind, te, b = unit
    if kind == "t297":
        return capture_t297(te, b, check)
    return capture_eight(kind, te, b, check)


def run(only=None):
    import warp as wp
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    units = unit_list(only)
    keys = [f"{k}/{te:g}/{b}" for k, te, b in units]
    rep = RunReporter(title="t327_polarised_alphas", kind="generic", uses_gpu=True,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"t327:{CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=keys, weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    if pause.requested():
        return 3
    wp.init()
    (CACHE/"units").mkdir(parents=True, exist_ok=True)
    logp = CACHE/"run_log.json"
    log = json.loads(logp.read_bytes()) if logp.exists() else dict(units={})
    spent = sum(u["seconds"] for u in log["units"].values())
    ratio = None
    try:
        for unit, key in zip(units, keys):
            check()
            if ufile(*unit).exists() and key in log["units"]:
                rep.unit_done("Units", key, already=True)
                continue
            est = ARCH_SECONDS[unit[0]]*(ratio or 1.)
            if spent+est > CAP_S:
                print(f"cap: {spent:.0f} s spent, next {key} ~{est:.0f} s would pass {CAP_S:.0f} s; stopping",
                      flush=True)
                rep.close(state="paused", message="cap reached")
                return 4
            rep.unit_started("Units", key)
            rep.set_activity(key)
            t = monotonic()
            cols, nf = capture(unit, check)
            sec = monotonic()-t
            np.savez(ufile(*unit), **cols)
            spent += sec
            log["units"][key] = dict(seconds=sec, regression_fields_equal=nf)
            logp.write_text(json.dumps(log, indent=1), encoding="utf-8")
            rep.unit_done("Units", key)
            if ratio is None:
                ratio = sec/ARCH_SECONDS[unit[0]]
                todo = sum(ARCH_SECONDS[u[0]] for u in units[1:] if not ufile(*u).exists())*ratio
                print(f"timing: first unit {key} {sec:.1f} s (archive {ARCH_SECONDS[unit[0]]:.0f} s); projection "
                      f"for the rest {todo/60:.1f} min, total {(spent+todo)/60:.1f} min against {CAP_S/60:.0f}",
                      flush=True)
            print(f"unit {key}: {sec:.1f} s, f=0 regression {nf} fields bit for bit; spent {spent/60:.2f} min",
                  flush=True)
    except InterruptedError:
        rep.close(state="paused", message="resume at the first unfinished unit")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message=f"{len(units)} units, {spent/60:.1f} GPU min")
    print(f"done: {spent/60:.2f} active GPU minutes", flush=True)
    return 0


# ---------------------------------------------------------------- weighted statistics

def ess(w):
    return float(w.sum()**2/(w*w).sum()) if w.size else 0.


def ratio_se(num, den, groups):
    """Pooled ratio and the group-to-group SE of the per-group ratio (T-307 mask_stats style)."""
    G = groups.max()+1
    n = np.bincount(groups, weights=num, minlength=G)
    d = np.bincount(groups, weights=den, minlength=G)
    r = n/d
    return float(num.sum()/den.sum()), float(r.std(ddof=1)/math.sqrt(G))


def load_units(kind, te):
    fs = sorted((CACHE/"units").glob(f"{kind}_{te:g}_*.npz"))
    if not fs:
        return None
    parts = [dict(np.load(f)) for f in fs]
    out = {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}
    out["_batches"] = len(fs)
    return out


def weight_diag(w, sel):
    ws = w[sel]
    return dict(ess=ess(w), ess_lost=ess(ws), top_share=float(w.max()/w.sum()),
                top_share_lost=float(ws.max()/ws.sum()) if ws.size else None, max_weight=float(w.max()),
                flag=bool(ess(ws) < 1000 or (ws.size and ws.max()/ws.sum() > .01)))


def stats_t297(U, mask, case):
    w = weight(U["xi"], case)
    G = np.arange(len(w))//GROUP
    E0, Ex = U["E0"], U[f"{mask}:Ex"]
    pr, late = U[f"{mask}:prompt"], U[f"{mask}:late"]
    f_lost, se = ratio_se(w*Ex, w*E0, G)
    r = dict(retention=1-f_lost, retention_se=se)
    r["heat_of_birth"] = {j: ratio_se(w*U[f"{mask}:Q{j}"], w*E0, G)[0] for j in ("e", "D", "T")}
    sw = (w*E0).sum()
    r["loss_split_points"] = dict(prompt=100*(w*np.where(pr, Ex, 0.)).sum()/sw,
                                  late=100*(w*np.where(late, Ex, 0.)).sum()/sw)
    r["late_exit_mean_keV"] = float((w*np.where(late, Ex, 0.)).sum()/max((w*late).sum(), 1e-300))
    r["lost_count_fraction"] = float((w*(pr | late)).sum()/w.sum())
    r["unresolved"] = int(U[f"{mask}:unres"].sum())
    r["weights"] = weight_diag(w, pr | late)
    return r


def stats_eight(U, mask, case):
    w = weight(U["xi"], case)
    G = np.arange(len(w))//GROUP
    E0, Ew = U["E0"], U[f"{mask}:Ewall"]
    lost, prompt, side = U[f"{mask}:lost"], U[f"{mask}:prompt"], U[f"{mask}:side"]
    f_lost, se = ratio_se(w*Ew, w*E0, G)
    r = dict(retention=1-f_lost, retention_se=se)
    r["heat_of_birth"] = {j: ratio_se(w*U[f"{mask}:Q{j}"], w*E0, G)[0] for j in ("e", "D", "T")}
    sw = (w*E0).sum()
    r["loss_split_points"] = {nm: float(100*(w*np.where(lost & (side == s), Ew, 0.)).sum()/sw)
                              for s, nm in SIDES.items()}
    later = lost & ~prompt
    r["mean_energy_at_later_loss_keV"] = float((w*np.where(later, Ew, 0.)).sum()/max((w*later).sum(), 1e-300))
    r["lost_energy_above_1MeV_share"] = float((w*np.where(lost & (Ew > 1000.), Ew, 0.)).sum()
                                              / max((w*Ew).sum(), 1e-300))
    r["lost_count_fraction"] = float((w*lost).sum()/w.sum())
    r["unresolved_energy_points"] = float(100*(w*U[f"{mask}:Eunres"]).sum()/sw)
    r["weights"] = weight_diag(w, lost)
    return r


def paired(U, statf, mask, case, key="retention"):
    """Paired difference case - f0 with its group SE (same births and kicks)."""
    G = np.arange(len(U["xi"]))//GROUP
    w = weight(U["xi"], case)
    num = U[f"{mask}:Ex"] if f"{mask}:Ex" in U else U[f"{mask}:Ewall"]
    E0 = U["E0"]
    g = G.max()+1
    a = np.bincount(G, weights=w*num, minlength=g)/np.bincount(G, weights=w*E0, minlength=g)
    b = np.bincount(G, weights=num, minlength=g)/np.bincount(G, weights=E0, minlength=g)
    d = b-a      # retention(case) - retention(f0)
    return float(d.std(ddof=1)/math.sqrt(g))


def segment_shares(s):
    import t292_geometry as g2
    geo = g2.geometry()
    s0 = np.array([sg["s0"] for sg in geo["segs"]])
    kinds = [sg["kind"] for sg in geo["segs"]]
    i = np.clip(np.searchsorted(s0, np.mod(s, geo["total"]), side="right")-1, 0, len(s0)-1)
    out = {}
    for k in sorted(set(kinds)):
        sel = np.isin(i, [j for j, kk in enumerate(kinds) if kk == k])
        out[k] = float(sel.mean())
    return out


def score():
    res = dict(cases={k: dict(PV=v[0], PT=v[1], PT3=v[2], reactivity_factor=reactivity_factor(*v),
                              beyond_cone_fraction=beyond_cone_fraction(*v)) for k, v in CASES.items()},
               log=json.loads((CACHE/"run_log.json").read_bytes()))
    res["gpu_minutes"] = sum(u["seconds"] for u in res["log"]["units"].values())/60
    t297 = {}
    for te in T297_TE:
        U = load_units("t297", te)
        if U is None:
            continue
        t297[f"{te:g}"] = {T297_FIELD[m]: {c: stats_t297(U, m, c) for c in CASES} for m in T297_MASKS}
        for m in T297_MASKS:
            for c in CASES:
                t297[f"{te:g}"][T297_FIELD[m]][c]["paired_se_vs_f0"] = paired(U, stats_t297, m, c)
        t297[f"{te:g}"]["batches"] = U["_batches"]
        t297[f"{te:g}"]["sampled_beyond_cone"] = {c: float((weight(U["xi"], c)*(np.abs(U["xi"]) > XI_CONE)).sum()
                                                         / weight(U["xi"], c).sum()) for c in CASES}
    res["t297"] = t297
    eight = {}
    for kind, masks in (("dwell", DWELL_MASKS), ("band", BAND_MASKS)):
        for te in EIGHT_TE:
            U = load_units(kind, te)
            if U is None:
                continue
            d = {m: {c: stats_eight(U, m, c) for c in CASES} for m in masks}
            for m in masks:
                for c in CASES:
                    d[m][c]["paired_se_vs_f0"] = paired(U, stats_eight, m, c)
            d["batches"] = U["_batches"]
            d["births"] = int(len(U["xi"]))
            d["sampled_beyond_cone"] = {c: float((weight(U["xi"], c)*(np.abs(U["xi"]) > XI_CONE)).sum()
                                                 / weight(U["xi"], c).sum()) for c in CASES}
            d["birth_segments"] = segment_shares(U["s"])
            d["pocket_birth_fraction"] = float(U["pocket"].mean())
            eight[f"{kind}/{te:g}"] = d
    res["eight"] = eight
    res["report"] = report(res)
    (CACHE/"report.txt").write_text("\n".join(json.dumps(r) for r in res["report"]), encoding="utf-8")
    OUT.write_text(json.dumps(res, indent=1), encoding="utf-8")
    try:
        BACKUP.mkdir(parents=True, exist_ok=True)
        (BACKUP/OUT.name).write_bytes(OUT.read_bytes())
    except OSError as exc:
        print(f"mirror failed: {exc}", flush=True)
    print(json.dumps(summary_lines(res), indent=1), flush=True)
    return 0


def report(res):
    """Compact rows for the finding: retention (SE, paired SE), heat split, loss split, energy at loss, weights."""
    rows = []

    def r1(x):
        return round(100*x, 2)
    for te, d in res["t297"].items():
        for B in (3., 4., 5.):
            for c in CASES:
                r = d[B][c]
                rows.append(dict(sys="t297", te=te, mask=f"{B:g}T", case=c, ret=r1(r["retention"]),
                                 se=r1(r["retention_se"]), pse=r1(r["paired_se_vs_f0"]),
                                 heat={k: r1(v) for k, v in r["heat_of_birth"].items()},
                                 split={k: round(v, 2) for k, v in r["loss_split_points"].items()},
                                 late_keV=round(r["late_exit_mean_keV"]), lost=r1(r["lost_count_fraction"]),
                                 ess=round(r["weights"]["ess"]), ess_lost=round(r["weights"]["ess_lost"]),
                                 top_lost=r["weights"]["top_share_lost"], flag=r["weights"]["flag"]))
    for k, d in res["eight"].items():
        for m in DWELL_MASKS+BAND_MASKS:
            if m not in d:
                continue
            for c in CASES:
                r = d[m][c]
                rows.append(dict(sys=k.split("/")[0], te=k.split("/")[1], mask=m, case=c, ret=r1(r["retention"]),
                                 se=r1(r["retention_se"]), pse=r1(r["paired_se_vs_f0"]),
                                 heat={q: r1(v) for q, v in r["heat_of_birth"].items()},
                                 split={q: round(v, 2) for q, v in r["loss_split_points"].items()},
                                 later_keV=round(r["mean_energy_at_later_loss_keV"]),
                                 above1MeV=r1(r["lost_energy_above_1MeV_share"]), lost=r1(r["lost_count_fraction"]),
                                 unres=round(r["unresolved_energy_points"], 3),
                                 ess=round(r["weights"]["ess"]), ess_lost=round(r["weights"]["ess_lost"]),
                                 top_lost=r["weights"]["top_share_lost"], flag=r["weights"]["flag"]))
    return rows


def summary_lines(res):
    lines = {}
    for te, d in res["t297"].items():
        for B in (3., 4., 5.):
            r = d[B]
            lines[f"t297 {B:g}T Te{te}"] = {c: round(100*r[c]["retention"], 2) for c in CASES}
    for k, d in res["eight"].items():
        for m, dd in d.items():
            if m in DWELL_MASKS+BAND_MASKS:
                lines[f"{k} {m}"] = {c: round(100*dd[c]["retention"], 2) for c in CASES}
    return lines


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=("run", "score"))
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args()
    return run(a.only) if a.cmd == "run" else score()


if __name__ == "__main__":
    sys.exit(main())
