"""T-302. Which lever buys the fuel pump back on the resolved end-cell profile (chair's brief, lab row T-302).

All cases are the T-298 M (iii) model: M length (6 m), full warm operator (mode 2), D and T fuel baths with the trapped
density closed by the occupancy fixed point, 180 kV unless stated. Levers: dip depth d_b (-45 kV: 1.5, -60 kV: 2),
pump time tau (3, 30 ms), plug height x (135 kV: 4.5, outer mirror at -x), and the sloshing-ion bath of
notes/t289 section 3 (rank 2) added on the base geometry.

Pairing: the T-298 stream namespace is shared deliberately (streams 2,980,000 + 2000 purpose + 2 group + species,
purposes 0 source and 1 kicks, the T-298 production groups 0-23 for D and T); D gets 24 more groups (24-47, never used
by T-298) because its effective sample size at 24 groups was 435. The base (case 1) is T-298's M (iii): its D and T
units for groups 0-23 at its closure iterations 1 and 2 are read from logs/t298/units, and D groups 24-47 are run at
those two fields here. Each lever closure starts from T-298's averaged M (iii) field and runs 3 iterations (half
mixing from the second update); its estimate is the mean over iterations 1-2, as for the base. Ratios to the base
are ratios of these means with a delete-one-group jackknife that drops the same group in both (D and, if present,
T), at frozen density.

Modes (Rule W GPU launcher, pythonw, self-reporting; units checkpointed under logs/t302/units and the D mirror):
  kat     the T-302 kernel with the sloshing bath off reproduces a cached T-298 M (iii) unit bit for bit
  run     base D extension, then the lever cases in the chair's order under a 40 GPU-minute cap
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from time import monotonic

import numpy as np
import warp as wp

from c17_batches import ROOT, MIRROR, commit, digest, encode
import t298_geometry as G
import t298_pump_profile as P
import t302_geometry as G2
import t302_kernel as K

HERE = Path(__file__).resolve()
SCRIPTS = HERE.parent
CODE = [HERE, SCRIPTS/"t302_geometry.py", SCRIPTS/"t302_kernel.py", SCRIPTS/"t298_geometry.py",
        SCRIPTS/"t298_pump_profile.py", SCRIPTS/"t271_paths.py", SCRIPTS/"c17_batches.py", SCRIPTS/"t276_alpha.py",
        SCRIPTS/"t300_veto_check.py"]
CACHE = ROOT/"logs/t302"
UNITS = CACHE/"units"
BACKUP = MIRROR/"t302"
BASE_UNITS = ROOT/"logs/t298/units"
BASE_PROD = ROOT/"logs/t298/production.json"

CHUNK = P.CHUNK                     # 4 groups per unit
DT_CHUNKS = range(0, 6)             # groups 0-23, D and T
D_CHUNKS = range(6, 12)             # groups 24-47, D only
GPU_CAP_S = 40*60.
MAX_ITER, BURN, MIX_AFTER = 3, 1, 1

CASES = {
    "dip45": dict(db=1.5, x=6., tau=.010, slosh=False),
    "dip60": dict(db=2., x=6., tau=.010, slosh=False),
    "tau3": dict(db=1., x=6., tau=.003, slosh=False),
    "tau30": dict(db=1., x=6., tau=.030, slosh=False),
    "plug135": dict(db=1., x=4.5, tau=.010, slosh=False),
    "slosh": dict(db=1., x=6., tau=.010, slosh=True),
}
BASE = dict(db=1., x=6., tau=.010, slosh=False)
ORDER = ["dip45", "dip60", "tau3", "tau30", "plug135", "slosh"]


# ---------------------------------------------------------------- geometry, bath, field

_GEOM = {}


def geometry(cfg):
    key = (cfg["db"], cfg["x"])
    if key not in _GEOM:
        geom = G2.full_geometry("M", cfg["db"], cfg["x"])
        _GEOM[key] = (geom, G.fpass_faces(geom))
    return _GEOM[key]


_SLOSH = {}


def slosh_arrays(cfg, geom):
    """(ds, qs, msr, nsl) for the kernel; zeros with nsl = 0 when the bath is off."""
    nf = geom.nf
    if not cfg["slosh"]:
        return np.zeros(nf, np.float32), np.zeros((2, nf), np.float32), np.zeros(2, np.float32), 0
    if "base" not in _SLOSH:
        dens, Ts = G2.slosh_faces(geom)
        _SLOSH["base"] = (dens, Ts)
    dens, Ts = _SLOSH["base"]
    return (dens.astype(np.float32), G2.slosh_q(Ts).astype(np.float32),
            G2.slosh_mass_factor().astype(np.float32), 1)


def species_params(geom, tau, ticks=P.TICKS, horizon=5.):
    dth, h, vs, invvt, nh, n5 = [], [], [], [], [], []
    for s in G.SPECIES:
        v = G.vstar(s)
        d = geom.L/ticks/2
        dth.append(d)
        h.append(2*d/v/G.tau0(s))
        vs.append(v)
        invvt.append(1/(v*tau))
        nh.append(int(math.ceil(horizon*tau*v/(2*d))))
        n5.append(int(math.ceil(horizon*tau*v/(2*d))))
    return (np.array(dth, np.float32), np.array(h, np.float32), np.array(vs, np.float32), np.array(invvt),
            np.array(nh, np.int32), np.array(n5, np.int32))


def simulate(geom, cfg, field, groups, species, check=lambda: None, device="cuda:0", target=4e7, nt0=64,
             block_cap=8192):
    """P.simulate restricted to the full warm model and the T-298 source, with the pump time, the sloshing bath and
    a species subset as parameters. Layout: for each group, one NPAR block per species in `species`."""
    wp.init()
    tau = cfg["tau"]
    m = P.FINE_ID//P.TICKS
    dth, hs, vs, invvt, nh, n5 = species_params(geom, tau)
    NPAR = P.NPAR
    ns = len(species)
    n = ns*NPAR*len(groups)
    pspec = np.tile(np.repeat(np.asarray(species, np.int32), NPAR), len(groups))
    plocal = np.tile(np.arange(NPAR, dtype=np.int32), ns*len(groups))
    pstream_k = np.concatenate([np.repeat([P.stream(1, g, s) for s in species], NPAR) for g in groups]).astype(np.int32)
    pstream_s = np.concatenate([np.repeat([P.stream(0, g, s) for s in species], NPAR) for g in groups]).astype(np.int32)
    A = lambda a, dt: wp.array(a, dtype=dt, device=device)
    gz, gr, gp = (A(np.asarray(v, np.float32), float) for v in (geom.z, geom.r, geom.phi))
    gk, gb = A(geom.kick.astype(np.int32), int), A(geom.bin_of.astype(np.int32), int)
    fp = A(field.fp, float)
    ftr = wp.array(field.ftr, dtype=float, device=device)
    tab = wp.array(P.tables(), dtype=wp.vec3, device=device)
    ds, qs, msr, nsl = slosh_arrays(cfg, geom)
    d_ds, d_msr = A(ds, float), A(msr, float)
    d_qs = wp.array(qs, dtype=float, device=device)
    d_dth, d_h, d_vs = A(dth, float), A(hs, float), A(vs, float)
    d_invvt = wp.array(invvt, dtype=wp.float64, device=device)
    d_nh, d_n5 = A(nh, int), A(n5, int)
    d_spec, d_stream, d_local = A(pspec, int), A(pstream_k, int), A(plocal, int)
    yh, yl, kh, kl, pos, wpar = (wp.zeros(n, dtype=float, device=device) for _ in range(6))
    cell, dirn, closed, tick, alive = (wp.zeros(n, dtype=int, device=device) for _ in range(5))
    surv = wp.zeros(n, dtype=wp.float64, device=device)
    tal = wp.zeros((n, K.NTAL), dtype=wp.float64, device=device)
    cnt = wp.zeros((n, K.NCNT), dtype=int, device=device)
    res = wp.zeros((n, 2*geom.nbins), dtype=wp.float64, device=device)
    lo, ew, hi, _ = P.strata_arrays()
    wp.launch(K.init_source, dim=n, inputs=[A(pstream_s, int), d_local, A(lo, float), A(ew, float), A(hi, float),
                                            float(G.R_T), yh, yl, kh, kl, cell, pos, wpar, dirn, surv, closed, tick,
                                            alive, tal, cnt], device=device)
    active = np.arange(n, dtype=np.int32)
    thread_ticks = 0
    launches = 0
    nt = nt0
    t0 = monotonic()
    while active.size:
        check()
        d_act = wp.array(active, dtype=int, device=device)
        wp.launch(K.walk, dim=active.size,
                  inputs=[d_act, int(nt), gz, gr, gp, gk, gb, geom.nf, float(geom.r_x), float(geom.phi_x),
                          int(geom.full), int(geom.p_face), 0, int(geom.nbins), fp, ftr, tab, 2,
                          d_ds, d_qs, d_msr, int(nsl),
                          d_dth, d_h, d_vs, d_invvt, wp.float64(tau), d_nh, d_n5, int(m),
                          int(P.FINE_ID), float(1/math.sqrt(m)), d_spec, d_stream, d_local, yh, yl, kh, kl, cell,
                          pos, wpar, dirn, surv, closed, tick, alive, tal, cnt, res], device=device)
        wp.synchronize_device(device)
        thread_ticks += active.size*nt
        launches += 1
        al = alive.numpy()
        active = active[al[active] != 0]
        nt = int(min(block_cap, max(nt0, target/max(active.size, 1))))
    return dict(tal=tal.numpy(), cnt=cnt.numpy(), res=res.numpy(), seconds=monotonic()-t0, thread_ticks=thread_ticks,
                launches=launches, ticks=tick.numpy())


def reduce(sim, geom, groups, species):
    """Per group rows (P.reduce_groups); a D-only block is padded with an empty T block and the T entry dropped."""
    if tuple(species) == (0, 1):
        return P.reduce_groups(sim, geom, groups)
    if tuple(species) != (0,):
        raise ValueError("species subset must be (0, 1) or (0,)")
    NPAR = P.NPAR
    pad = {}
    for key in ("tal", "cnt", "res"):
        a = sim[key]
        blocks = []
        for gi in range(len(groups)):
            blocks += [a[gi*NPAR:(gi+1)*NPAR], np.zeros_like(a[gi*NPAR:(gi+1)*NPAR])]
        pad[key] = np.concatenate(blocks)
    rows = P.reduce_groups(dict(sim, **pad), geom, groups)
    return [dict(D=r["D"], group=r["group"]) for r in rows]


# ---------------------------------------------------------------- units

def code_identity():
    return {p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in CODE}


def unit_path(key):
    return UNITS/(key.replace("/", "__")+".json")


def run_unit(name, cfg, field, chunk, check, rep=None):
    groups = list(range(chunk*CHUNK, (chunk+1)*CHUNK))
    species = (0, 1) if chunk in DT_CHUNKS else (0,)
    key = f"{name}/{field.key()}/u{chunk:02d}"
    if name == "base" and chunk in DT_CHUNKS:
        p = BASE_UNITS/f"M_iii__{field.key()}__u{chunk:02d}.json"
        r = json.loads(p.read_bytes())
        return dict(key=key, rows=r["rows"], seconds=0., active_ticks=0, thread_ticks=0, reused=p.name)
    path = unit_path(key)
    ident = dict(key=key, cfg=cfg, field=dict(fp=field.fp.astype(float).tolist(), ftr=field.ftr.astype(float).tolist()),
                 groups=groups, species=list(species), code=code_identity())
    if path.exists():
        data = path.read_bytes()
        r = json.loads(data)
        if r["ident"] != json.loads(encode(ident)):
            raise ValueError(f"changed identity for {key}")
        commit(BACKUP/"units"/path.name, data)
        if rep:
            rep.unit_done("Units", key, already=True)
        return r
    if rep:
        rep.unit_started("Units", key)
        rep.set_activity(key)
    geom, _ = geometry(cfg)
    sim = simulate(geom, cfg, field, groups, species, check=check)
    rows = reduce(sim, geom, groups, species)
    r = dict(key=key, ident=json.loads(encode(ident)), rows=rows, seconds=sim["seconds"],
             thread_ticks=int(sim["thread_ticks"]), launches=sim["launches"], max_ticks=int(sim["ticks"].max()),
             active_ticks=int(sim["ticks"].astype(np.int64).sum()), device=wp.get_device("cuda:0").name,
             warp=wp.__version__)
    data = encode(r)
    commit(path, data)
    commit(BACKUP/"units"/path.name, data)
    print(key, round(sim["seconds"], 2), "s", r["active_ticks"], "ticks", flush=True)
    if rep:
        rep.unit_done("Units", key)
    return r


# ---------------------------------------------------------------- pooling (D on 48 groups, T on 24)

def split_rows(rows):
    rD = {r["group"]: r["D"] for r in rows}
    rT = {r["group"]: r["T"] for r in rows if "T" in r}
    return rD, rT


def rate_of(rD, rT, drop=None, key="P_pump"):
    nu = {s: G.nu_entry(s) for s in G.SPECIES}
    d = [v[key] for g, v in rD.items() if g != drop]
    t = [v[key] for g, v in rT.items() if g != drop]
    return .5*nu["D"]*np.mean(d)+.5*nu["T"]*np.mean(t)


def pooled(rows, geom, tau):
    rD, rT = split_rows(rows)
    gs = sorted(set(rD) | set(rT))
    p = rate_of(rD, rT)
    jk = np.array([rate_of(rD, rT, g) for g in gs])
    n = len(gs)
    se = math.sqrt((n-1)/n*np.sum((jk-jk.mean())**2))
    nu = {s: G.nu_entry(s) for s in G.SPECIES}
    per_rows = {"D": rD, "T": rT}
    Vp = geom.Vp
    ftr = np.array([nu[s]*G.L_C*np.mean([np.asarray(v["R_closed"]) for v in per_rows[s].values()], axis=0)/(2*Vp)
                    for s in G.SPECIES])
    occ = 2*np.sum(Vp*np.sum(.5*ftr, axis=0))/(G.L_C*tau)
    per = {}
    for s in G.SPECIES:
        rr = list(per_rows[s].values())
        mean = lambda k: float(np.mean([v[k] for v in rr]))
        Pm = mean("P_pump")
        per[s] = dict(groups=len(rr), P_pump=Pm, P_ret=mean("P_ret"), P_esc=mean("P_esc"), P_res=mean("P_res"),
                      P_ever=mean("P_ever"), W_in_pumped=mean("E_in_pumped")/Pm, W_rem=mean("E_pump")/Pm,
                      K_rem=mean("E_kin")/Pm, t_rem_s=mean("T_rem")/Pm,
                      ess=float(sum(v["P_pump"] for v in rr)**2/max(sum(v["sum_wP2"] for v in rr), 1e-300)),
                      top10_share=float(max(v["top10"] for v in rr)/max(sum(v["P_pump"] for v in rr), 1e-300)),
                      fatal=sum(v["fatal"] for v in rr), cons_max=max(v["cons_max"] for v in rr),
                      energy_max=max(v["energy_max"] for v in rr), holds=sum(v["holds"] for v in rr))
    return dict(p=float(p), se=se, rel_se=se/p, f_tr=ftr.tolist(), occupancy_identity=float(occ), per_species=per,
                groups=dict(D=len(rD), T=len(rT)))


def evaluate(name, cfg, field, check, rep=None):
    units = [run_unit(name, cfg, field, c, check, rep) for c in list(DT_CHUNKS)+list(D_CHUNKS)]
    rows = [row for u in units for row in u["rows"]]
    geom, _ = geometry(cfg)
    out = pooled(rows, geom, cfg["tau"])
    out.update(seconds=sum(u["seconds"] for u in units), active_ticks=sum(u["active_ticks"] for u in units),
               field_key=field.key())
    return out, rows


def closure_step_stats(geom, fpb, ftr, new):
    w = np.asarray(geom.Vp)
    l1 = float(np.sum(w*np.abs(new-ftr).sum(0))/max(np.sum(w*new.sum(0)), 1e-300))
    pw = new.sum(0)*w
    order = np.argsort(pw)[::-1]
    keep = order[:np.searchsorted(np.cumsum(pw[order])/pw.sum(), .95)+1]
    local = fpb+.5*new.sum(0)
    return l1, float(np.max(np.abs(.5*(new-ftr).sum(0))[keep]/local[keep]))


def close(name, cfg, start, check, rep=None, log=print):
    """As P.close with max_iter 3, burn 1 and half mixing from the second update, at this case's pump time."""
    geom, fp = geometry(cfg)
    fpb = G.fpass_bins(geom, fp)
    ftr = np.asarray(start, float).reshape(2, -1)
    hist, iters = [], []
    mix = 1.
    for it in range(MAX_ITER):
        if it >= MIX_AFTER+1:
            mix = .5
        field = P.Field(fp, ftr)
        res, rows = evaluate(name, cfg, field, check, rep)
        new = np.asarray(res["f_tr"])
        l1, loc = closure_step_stats(geom, fpb, ftr, new)
        dp = abs(res["p"]-hist[-1]["p"])/res["p"] if hist else None
        hist.append(dict(it=it, p=res["p"], se=res["se"], dp=dp, l1=l1, loc_change=loc, mix=mix,
                         field_key=field.key(), f_tr_in=ftr.tolist(), f_tr_out=new.tolist(), result=res))
        iters.append(rows)
        log(name, "iter", it, "p", round(res["p"], 6), "se", round(res["se"], 6), "dp", dp, "L1", round(l1, 4),
            "loc", round(loc, 4))
        ftr = (1-mix)*ftr+mix*new
    return summarise(name, cfg, hist, iters, geom, fp, fpb)


def summarise(name, cfg, hist, iters, geom, fp, fpb):
    tail = list(range(BURN, len(hist)))
    ps = np.array([hist[i]["p"] for i in tail])
    avg = np.mean([np.asarray(hist[i]["f_tr_out"]) for i in tail], axis=0)
    # iterate-averaged per-group P (the closure estimate is linear in them)
    groups = {}
    for i in tail:
        rD, rT = split_rows(iters[i])
        for s, rr in (("D", rD), ("T", rT)):
            for g, v in rr.items():
                groups.setdefault((s, g), []).append(v["P_pump"])
    pg = {f"{s}:{g}": float(np.mean(v)) for (s, g), v in groups.items()}
    bD, bP = geom.b_face, fp[geom.b_face]
    Vp = np.asarray(geom.Vp)
    nb0 = geom.meta["bins"][0]
    tr_tot = .5*avg.sum(0)
    w = Vp[nb0-1:nb0+1]
    ftr_b = float(np.dot(w, tr_tot[nb0-1:nb0+1])/w.sum())
    stop = sum(1 for h in hist if h["dp"] is not None and h["dp"] < .005 and h["l1"] < .02 and h["loc_change"] < .02)
    last = hist[-1]["result"]
    return dict(name=name, cfg=cfg, p_mean=float(ps.mean()), p_sd=float(ps.std(ddof=1)) if len(ps) > 1 else None,
                iterations_averaged=tail, se_frozen_mean=float(np.mean([hist[i]["se"] for i in tail])),
                group_P=pg, avg_field=avg.tolist(), f_tr_b=ftr_b, f_pass_b=float(bP), f_tr_b_over_f_pass_b=ftr_b/bP,
                f_tr_b_species=[float(np.dot(w, avg[j, nb0-1:nb0+1])/w.sum()) for j in range(2)],
                f_tr_volume_mean=float(np.dot(Vp, tr_tot)/Vp.sum()),
                f_pass_volume_mean=float(np.dot(Vp, fpb)/Vp.sum()),
                per_species_last=last["per_species"], occupancy_identity_last=last["occupancy_identity"],
                p_last=last["p"], seconds=sum(h["result"]["seconds"] for h in hist),
                active_ticks=sum(h["result"]["active_ticks"] for h in hist), stop_rule_passes=stop,
                history=[{k: v for k, v in h.items() if k != "result"} for h in hist])


def paired(case, base):
    """Ratio of closure means with the delete-one-group jackknife dropping the same group in both."""
    nu = {s: G.nu_entry(s) for s in G.SPECIES}

    def rate(pg, drop=None):
        d = [v for k, v in pg.items() if k.startswith("D:") and int(k[2:]) != drop]
        t = [v for k, v in pg.items() if k.startswith("T:") and int(k[2:]) != drop]
        return .5*nu["D"]*np.mean(d)+.5*nu["T"]*np.mean(t)
    a, b = case["group_P"], base["group_P"]
    if set(a) != set(b):
        raise ValueError("unpaired groups")
    gs = sorted({int(k[2:]) for k in a})
    r = rate(a)/rate(b)
    jk = np.array([rate(a, g)/rate(b, g) for g in gs])
    n = len(gs)
    se = math.sqrt((n-1)/n*np.sum((jk-jk.mean())**2))
    clos = math.sqrt(sum(((x["p_sd"] or 0.)/x["p_mean"])**2 for x in (case, base)))*r
    return dict(ratio=float(r), se_jackknife=float(se), se_closure=float(clos), se=float(math.hypot(se, clos)),
                groups=n)


# ---------------------------------------------------------------- run control

def reporter(name, keys):
    from opentrap.runctl import PauseRequest, RunReporter, Phase, lower_priority
    lower_priority()
    pause = PauseRequest()
    rep = RunReporter(title=name, kind="generic", uses_gpu=True,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"{name}:{CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=keys, weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    return rep, check


def save(name, doc):
    data = encode(doc)
    for p in (CACHE/name, BACKUP/name):
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(data)
        if digest(p.read_bytes()) != digest(data):
            raise ValueError(f"readback {p}")


def base_history():
    prod = json.loads(BASE_PROD.read_bytes())["M_iii"]
    return prod


def mode_kat(args):
    """Bit-for-bit: T-302 kernel (sloshing off) on T-298 M (iii) unit u00 at its last closure field."""
    rep, check = reporter("T-302 known-answer", ["kat"])
    try:
        prod = base_history()
        geom, fp = geometry(BASE)
        g298 = G.full_geometry("M")
        same_geom = all(np.array_equal(getattr(geom, a), getattr(g298, a)) for a in ("z", "r", "phi", "Vp", "bin_of"))
        fp298 = P.fpass_of(P.CONFIGS["M_iii"])
        same_fp = bool(np.array_equal(fp, fp298))
        field = P.Field(fp, np.asarray(prod["field_ftr"]))
        ref = json.loads((BASE_UNITS/f"M_iii__{field.key()}__u00.json").read_bytes())
        rep.unit_started("Units", "kat")
        sim = simulate(geom, BASE, field, [0, 1, 2, 3], (0, 1), check=check)
        rows = reduce(sim, geom, [0, 1, 2, 3], (0, 1))
        a, b = encode(rows), encode(ref["rows"])
        doc = dict(geometry_bitwise=bool(same_geom), fpass_bitwise=same_fp, field_key=field.key(),
                   rows_bitwise=a == b, seconds=sim["seconds"], ref_seconds=ref["seconds"],
                   active_ticks=int(sim["ticks"].astype(np.int64).sum()), ref_active_ticks=ref["active_ticks"])
        if not doc["rows_bitwise"]:
            diffs = []
            for ra, rb in zip(rows, ref["rows"]):
                for s in G.SPECIES:
                    for k in ra[s]:
                        if ra[s][k] != rb[s][k]:
                            diffs.append((ra["group"], s, k))
            doc["first_differences"] = diffs[:20]
        save("kat.json", doc)
        rep.unit_done("Units", "kat")
        print(json.dumps(doc), flush=True)
        rep.close(state="finished", message="known-answer test done")
        return 0 if doc["rows_bitwise"] and same_geom and same_fp else 1
    except InterruptedError:
        rep.close(state="paused", message="rerun the known-answer test")
        return 3


def mode_run(args):
    names = args.cases.split(",")
    rep, check = reporter("T-302 levers", ["base"]+names)
    try:
        out = json.loads((CACHE/"levers.json").read_bytes()) if (CACHE/"levers.json").exists() else {}
        prod = base_history()
        geom, fp = geometry(BASE)
        if "base" not in out:
            hist, iters = [], []
            for h in prod["history"]:
                field = P.Field(fp, np.asarray(h["f_tr_in"]))
                if field.key() != h["field_key"]:
                    raise ValueError("base field does not reproduce its T-298 key")
                if h["it"] < BURN:
                    res, rows = dict(p=h["p"], se=h["se"], seconds=0., active_ticks=0,
                                     per_species=None, occupancy_identity=None), []
                else:
                    res, rows = evaluate("base", BASE, field, check, rep)
                if rows:
                    h = dict(h, p=res["p"], se=res["se"], f_tr_out=res["f_tr"])
                hist.append(dict(h, result=res))
                iters.append(rows)
            out["base"] = summarise("base", BASE, hist, iters, geom, fp, G.fpass_bins(geom, fp))
            save("levers.json", out)
            print("base p", out["base"]["p_mean"], flush=True)
        rep.unit_done("Units", "base")
        start = np.asarray(prod["avg_field"])
        spent = sum(json.loads(p.read_bytes())["seconds"] for p in UNITS.glob("*.json"))
        for name in names:
            if name in out:
                rep.unit_done("Units", name, already=True)
                continue
            est = max([out[n]["seconds"] for n in out if n != "base"] or [330.])
            if name == "tau30":
                est *= 1.6
            if spent+est > GPU_CAP_S:
                print("cap: skip", name, "spent", round(spent), "estimate", round(est), flush=True)
                out.setdefault("skipped", []).append(dict(name=name, spent=spent, estimate=est))
                save("levers.json", out)
                continue
            r = close(name, CASES[name], start, check, rep)
            r["paired"] = paired(r, out["base"])
            out[name] = r
            spent = sum(json.loads(p.read_bytes())["seconds"] for p in UNITS.glob("*.json"))
            save("levers.json", out)
            rep.unit_done("Units", name)
            print(name, "p", r["p_mean"], "ratio", r["paired"]["ratio"], "+-", r["paired"]["se"], "f_tr,b/f_pass,b",
                  r["f_tr_b_over_f_pass_b"], "spent", round(spent), flush=True)
        rep.close(state="finished", message="levers done")
        return 0
    except InterruptedError:
        rep.close(state="paused", message="resume reruns from the cached units")
        return 3


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("kat", "run"))
    ap.add_argument("--cases", default=",".join(ORDER))
    args = ap.parse_args()
    return dict(kat=mode_kat, run=mode_run)[args.mode](args)


if __name__ == "__main__":
    raise SystemExit(main())
