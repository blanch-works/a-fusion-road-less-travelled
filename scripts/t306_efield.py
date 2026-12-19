"""T-306. Radial-field scan of the T-293 guiding-centre pilot in the figure-eight tube (no new physics code).

Imports the sealed scripts/t293_orbits.py (kernel, collisions, sampling, strata, pairing) and runs it at
linear-profile radial fields phi = -E_a r^2/(2a) (E = E_a r/a) with edge values +10, +30, +60, -60, +120 kV/m:
- D and T, 4096 guiding centres per species (2048 starts, each with its opposite v_par), dt v0 = 0.05 m;
  +30, -60, +120 to 5 ms; +10 and +60 extended to 20 ms (windows to 20 ms), cut to 10 ms, then +120 dropped,
  if the timed estimate exceeds the 45-minute GPU cap;
- resolution check as T-293 (0.10 against 0.05 m, same starts) at +60 kV/m, here also on the same Philox stream
  so the two levels share noise (the coarse step sums the fine Gaussians);
- alphas at +60 kV/m for 1 ms (do MeV orbits notice the field?).
Reports <dr^2>/(2t) by window and stratum, the same with the connector-band stratum removed, crossings of a and of
the 1 m wall, and heavy-tail diagnostics per block (effective sample size of the weighted contributions, largest
single contribution).

Streams: Philox cases 20-29 of the T-293 family, i.e. 2,932,000-2,932,999 (T-293 used cases 0-6, 50, 96-99 and
gate streams 2,939,000-2,939,002); numpy pool and strata seeds 2,934,000-2,934,099. The regression reruns T-293's
Ep_0.1_T unit (its own stream, case 3) and must reproduce the saved arrays bit for bit.

Launcher frozen time: the launcher suspends this process while a short job holds the GPU. Wall time of a chunk
round beyond three times the median of the last 30 rounds is counted as frozen and kept out of the GPU cap.

Modes (Rule W launcher, GPU slot): regress, run.
"""
import argparse
import json
import math
import sys
from pathlib import Path
from time import monotonic

import numpy as np
import warp as wp

SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
import t293_orbits as m  # noqa: E402
from c17_batches import ROOT, MIRROR, digest, encode  # noqa: E402

HERE = Path(__file__).resolve()
OUT = ROOT/"findings/t306_efield.json"
CACHE = ROOT/"logs/t306"
BACKUP = MIRROR/"t306"
T293_UNITS = ROOT/"logs/t293/units"
DEVICE = m.DEVICE

CASE0 = 20                      # Philox cases 20-29 -> streams 2,932,000-2,932,999
SEED0 = m.STREAM0+4000          # numpy seeds 2,934,000-2,934,099
CAP_S = 45*60.
SNAP_TH = (2.5e-4, 5e-4, 1e-3, 2e-3, 5e-3, 1e-2, 2e-2)
SNAP_AL = m.SNAP["alpha"]
DT = .05
SPECIES = ("D", "T")
BAND = "C_band"


def stream_range():
    return m.stream_of(CASE0, 0, 0), m.stream_of(CASE0+9, 9, 9)


def snaps_for(sp, t_end):
    s = SNAP_AL if sp == "alpha" else SNAP_TH
    return tuple(t for t in s if t <= t_end*(1+1e-12))


def plan_units(t_ext=20e-3, drop=()):
    """Phase A: resolution pair at +60 kV/m; phase B: the rest. Each entry is one unit."""
    A, B = [], []
    for j, sp in enumerate(SPECIES):
        A.append(dict(key=f"E60_0.1_{sp}", sp=sp, field=6e4, dt_m=.10, t_end=5e-3, case=CASE0+1, spi=j, kind=0))
        A.append(dict(key=f"E60_0.05_{sp}", sp=sp, field=6e4, dt_m=DT, t_end=t_ext, case=CASE0+1, spi=j, kind=0))
    for name, fld, ci, tend in (("E30", 3e4, 2, 5e-3), ("Em60", -6e4, 3, 5e-3), ("E120", 1.2e5, 4, 5e-3),
                                ("E10", 1e4, 5, t_ext)):
        if name in drop:
            continue
        for j, sp in enumerate(SPECIES):
            B.append(dict(key=f"{name}_0.05_{sp}", sp=sp, field=fld, dt_m=DT, t_end=tend, case=CASE0+ci, spi=j,
                          kind=0))
    B.append(dict(key="E60_0.05_alpha", sp="alpha", field=6e4, dt_m=DT, t_end=1e-3, case=CASE0+6, spi=2, kind=0))
    return A, B


def unit_steps(u, n):
    return n*math.ceil(u["t_end"]*m.species(u["sp"])["v"]/u["dt_m"])


def group_estimate(units, n, lat, r_agg):
    chain = max(u["t_end"]*m.species(u["sp"])["v"]/u["dt_m"] for u in units)
    steps = sum(unit_steps(u, n) for u in units)
    return 1.1*max(chain*lat, steps/r_agg)


def choose_plan(n, lat, r_agg, budget):
    """Cut order of the brief: 20 ms extension to 10 ms, then drop +120 kV/m."""
    for t_ext, drop in ((20e-3, ()), (10e-3, ()), (10e-3, ("E120",))):
        A, B = plan_units(t_ext, drop)
        est = group_estimate(A, n, lat, r_agg)+group_estimate(B, n, lat, r_agg)
        if est <= budget:
            return t_ext, drop, est
    return t_ext, drop, est


# ---------------------------------------------------------------- group runner with frozen-time accounting

class Clock:
    """Active GPU seconds: chunk rounds longer than 3x the recent median count only up to that bound."""

    def __init__(self):
        self.rounds, self.active, self.wall = [], 0., 0.

    def add(self, dt):
        self.wall += dt
        if len(self.rounds) >= 5:
            cap = 3*float(np.median(self.rounds[-30:]))
            self.active += min(dt, cap)
        else:
            self.active += dt
        self.rounds.append(dt)

    @property
    def frozen(self):
        return self.wall-self.active


def run_group(fig, a, specs, check, on_done, clock, chunk=1024):
    """As t293_orbits.run_group, with per-unit field, end time and snapshot times."""
    trs, nst = [], []
    for u in specs:
        sp = m.species(u["sp"])
        tr = m.Tracer(fig, sp, u["rows"], Ea=u["field"], dt_m=u["dt_m"], nu_on=True, nu_mode=0,
                      stream=m.stream_of(u["case"], u["spi"], u["kind"]), a=a, snap_t=u["snaps"], s_lim=u.get("s_lim"))
        trs.append(tr)
        nst.append(int(math.ceil(u["t_end"]/tr.dt)))
    wp.synchronize_device(DEVICE)
    streams = [wp.Stream(DEVICE) for _ in trs]
    left, fired = list(nst), [False]*len(trs)
    t_prev = monotonic()
    while not all(fired):
        for i, tr in enumerate(trs):
            if left[i]:
                k = min(chunk, left[i])
                with wp.ScopedStream(streams[i], sync_enter=False):
                    m.launch_chunk(tr, k)
                left[i] -= k
        wp.synchronize_device(DEVICE)
        now = monotonic()
        clock.add(now-t_prev)
        t_prev = now
        for i, tr in enumerate(trs):
            if not left[i] and not fired[i]:
                fired[i] = True
                res = tr.read()
                res["steps_total"] = nst[i]*tr.n
                on_done(i, res)
        check()
        t_prev = monotonic()


# ---------------------------------------------------------------- summaries

def weights(labels, probs):
    lab = np.repeat(labels, 2)
    w = np.zeros(len(lab))
    for name, _, _ in m.STRATA:
        k = lab == name
        if k.any():
            w[k] = probs[name]/k.sum()
    return lab, w, np.repeat(np.arange(len(labels)) % 8, 2)


def estimate(x, w, grp, mask):
    """Weighted mean over mask with 8-group delete-one jackknife SE (as T-293)."""
    def mean(k):
        return float(np.sum(w[k]*x[k])/max(np.sum(w[k]), 1e-300))
    tot = mean(mask)
    jk = np.array([mean(mask & (grp != g)) for g in range(8)])
    return tot, float(math.sqrt(7/8*np.sum((jk-jk.mean())**2)))


def tail(x, w, mask):
    c = (w*x)[mask]
    s = c.sum()
    if s <= 0:
        return dict(ess=0., largest_share=0.)
    return dict(ess=float(s*s/np.sum(c*c)), largest_share=float(c.max()/s))


def radii(res):
    R = res["snap"][:, 0::3].copy()
    last = np.hypot(res["state"][:, 1], res["state"][:, 2])
    for k in range(R.shape[1]):
        miss = np.isnan(R[:, k])
        R[miss, k] = last[miss]
    return R, np.hypot(res["start"][:, 1], res["start"][:, 2])


def summarise(res, labels, probs, snaps):
    lab, w, grp = weights(labels, probs)
    n = len(lab)
    allm = w > 0
    noband = allm & (lab != BAND)
    ctrl = lab == "control"
    R, r0 = radii(res)
    ev = res["ev"]
    names = [s[0] for s in m.STRATA]
    out = dict(n=n, steps=int(res["steps_total"]), bad_g3=int((res["status"] == 2).sum()),
               bpar_steps_outside=int(res["cnt"][:, 7].sum()), max_bpar_dev=float(ev[:, 7].max()),
               max_energy_drift=float(ev[:, 6].max()))
    for key, col in (("wall_envelope", 1), ("wall_centre", 2), ("cross_a", 0)):
        hit = (ev[:, col] >= 0).astype(float)
        out[f"lost_{key}"] = estimate(hit, w, grp, allm)
        out[f"lost_{key}_no_band"] = estimate(hit, w, grp, noband)
        out[f"lost_{key}_control"] = float(hit[ctrl].mean())
        out[f"lost_{key}_by_stratum"] = {nm: float(hit[lab == nm].mean()) for nm in names+["control"]}
    blocks = []
    for k, tk in enumerate(snaps):
        dr = R[:, k]-r0
        x = dr*dr/(2*tk)
        D_, se = estimate(x, w, grp, allm)
        Dn, sen = estimate(x, w, grp, noband)
        mdr, mse = estimate(dr/tk, w, grp, allm)
        by = {nm: float(np.mean(x[lab == nm])) for nm in names+["control"]}
        share = {nm: probs[nm]*by[nm]/max(D_, 1e-300) for nm in names}
        blocks.append(dict(t_s=tk, D_m2_s=D_, D_se=se, D_no_band=Dn, D_no_band_se=sen, mean_dr_dt_m_s=mdr,
                           mean_dr_dt_se=mse, D_control=by["control"], D_by_stratum=by, share_by_stratum=share,
                           tail=tail(x, w, allm), tail_no_band=tail(x, w, noband)))
    out["blocks"] = blocks
    kk = res["kick"]
    nk = kk[:, 0].sum()
    out["kicks"] = dict(transits=float(nk), interrupted=float(kk[:, 6].sum()),
                        lag1_corr=float(kk[:, 3].sum()/max(kk[:, 2].sum(), 1e-300)),
                        mean_dr2=float(kk[:, 2].sum()/max(nk, 1)))
    out["tags"] = dict(turns_ramp=float(res["cnt"][:, 0].mean()), turns_curv=float(res["cnt"][:, 1].mean()),
                       transits_R=float(res["cnt"][:, 2].mean()), transits_L=float(res["cnt"][:, 3].mean()),
                       fraction_changed_class=float((ev[:, 3] >= 0).mean()))
    return out


def paired_change(A, B, labels, probs, key, snapsA, snapsB):
    """B - A on the same starts; key 'lost' or a snapshot time present in both."""
    lab, w, grp = weights(labels, probs)
    allm = w > 0

    def q(U, snaps):
        if key == "lost":
            return (U["ev"][:, 1] >= 0).astype(float)
        k = snaps.index(key)
        return (U["R"][:, k]-U["r0"])**2/(2*key)
    d = q(B, snapsB)-q(A, snapsA)
    tot, se = estimate(d, w, grp, allm)
    base, _ = estimate(q(B, snapsB), w, grp, allm)
    return tot, se, base


def arrays(res):
    R, r0 = radii(res)
    return dict(R=R, r0=r0, ev=res["ev"], cnt=res["cnt"], kick=res["kick"], status=res["status"])


# ---------------------------------------------------------------- regression

def regression(fig, a, check, clock):
    """Rerun T-293 unit Ep_0.1_T (scale 1/2, case 3, species index 1) and compare with its saved arrays."""
    ref = dict(np.load(T293_UNITS/"Ep_0.1_T_s0.5.npz"))
    alloc = {k: max(1, int(v*.5)) for k, v in m.ALLOC.items()}
    P = m.pool("T", a, m.POOL_N, m.STREAM0+801)
    _, S, _ = m.stratify(P, alloc, m.STREAM0+811)
    u = dict(sp="T", field=m.EA["Ep"], dt_m=.10, t_end=m.T_END["T"], case=m.unit_cases().index(("Ep", .10)),
             spi=1, kind=0, snaps=m.SNAP["thermal"], rows=m.paired_states(fig, m.species("T"), S))
    got = {}
    run_group(fig, a, [u], check, lambda i, res: got.setdefault(i, res), clock)
    new = m.unit_arrays(got[0], a)
    same = {k: bool(np.array_equal(new[k], ref[k], equal_nan=True)) for k in ref}
    return dict(unit="Ep_0.1_T_s0.5", stream=m.stream_of(u["case"], 1, 0), arrays_identical=same,
                passed=all(same.values()), n=int(len(new["r0"])))


# ---------------------------------------------------------------- campaign

def run(mode):
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    if not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("D unavailable")
    wp.init()
    m.verify_rng(DEVICE)
    ident = digest(HERE.read_bytes()+(SCRIPTS/"t293_orbits.py").read_bytes()+(SCRIPTS/"t292_geometry.py").read_bytes())
    udir = CACHE/"units"
    udir.mkdir(parents=True, exist_ok=True)
    A0, B0 = plan_units()
    keys = ["regression"] if mode == "regress" else \
        ["regression", "timing_single", "timing_concurrent"]+[u["key"] for u in A0+B0]+["write"]
    rep = RunReporter(title=f"t306_efield {mode}", kind="generic", uses_gpu=True,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"t306_efield_{mode}:{CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=keys, weights_quality="prior")])

    def cached(k):
        p = udir/f"{k}.json"
        if p.exists():
            row = json.loads(p.read_text())
            if row.get("identity") == ident:
                return row
        return None

    def save(k, value, active, wall, arr=None):
        data = encode(json.loads(json.dumps(dict(identity=ident, seconds=active, wall_seconds=wall, value=value),
                                            default=float)))
        for d in (udir, BACKUP/"units"):
            d.mkdir(parents=True, exist_ok=True)
            (d/f"{k}.json").write_bytes(data)
            if arr is not None:
                np.savez_compressed(d/f"{k}.npz", **arr)

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    fig = m.fig8_table()
    a = float(json.loads((ROOT/"findings/t292_geometry.json").read_text())["plasma"]["a_m"])
    doc = dict(a_m=a, cap_s=CAP_S, streams=list(stream_range()), seeds=[SEED0, SEED0+99], units={}, stopped=None)
    spent = [0., 0.]   # active, wall
    try:
        check()
        got = cached("regression")
        if got is None:
            rep.unit_started("Units", "regression")
            rep.set_activity("regression: T-293 Ep_0.1_T")
            clock = Clock()
            val = regression(fig, a, check, clock)
            save("regression", val, clock.active, clock.wall)
            rep.unit_done("Units", "regression")
            got = dict(value=val, seconds=clock.active, wall_seconds=clock.wall)
        else:
            rep.unit_done("Units", "regression", already=True)
        spent[0] += got["seconds"]
        spent[1] += got["wall_seconds"]
        doc["regression"] = got["value"]
        if mode == "regress" or not got["value"]["passed"]:
            if not got["value"]["passed"]:
                doc["stopped"] = "regression failed"
            print(json.dumps(got["value"]), flush=True)
            if mode == "regress":
                rep.close(state="finished", message=f"regression passed: {got['value']['passed']}")
                return 0 if got["value"]["passed"] else 1
            return finish(doc, rep, spent)
        # timing: one production unit alone, then twelve side by side
        pools = {}
        for j, sp in enumerate(SPECIES+("alpha",)):
            P = m.pool(sp, a, m.POOL_N, SEED0+j)
            probs, S, labels = m.stratify(P, dict(m.ALLOC), SEED0+10+j)
            pools[sp] = (probs, S, labels)
        doc["strata"] = {sp: dict(probs=pools[sp][0], alloc=m.ALLOC, pool=m.POOL_N) for sp in pools}
        n = 2*sum(m.ALLOC.values())
        for k in ("timing_single", "timing_concurrent"):
            check()
            got = cached(k)
            if got is None:
                rep.unit_started("Units", k)
                rep.set_activity(k)
                rows = m.paired_states(fig, m.species("D"), pools["D"][1])
                cnt = 1 if k == "timing_single" else 12
                specs = [dict(sp="D", field=6e4, dt_m=DT, t_end=2.5e-4 if cnt == 1 else 1e-4, case=CASE0+8+(cnt > 1),
                              spi=i//10, kind=i % 10, snaps=(), rows=rows) for i in range(cnt)]
                tot = []
                clock = Clock()
                run_group(fig, a, specs, check, lambda i, res: tot.append(res["steps_total"]), clock)
                val = dict(units=cnt, particles=cnt*len(rows), steps=sum(tot), active_seconds=clock.active,
                           steps_per_second=sum(tot)/clock.active)
                save(k, val, clock.active, clock.wall)
                rep.unit_done("Units", k)
                got = dict(value=val, seconds=clock.active, wall_seconds=clock.wall)
            else:
                rep.unit_done("Units", k, already=True)
            spent[0] += got["seconds"]
            spent[1] += got["wall_seconds"]
            doc[k] = got["value"]
        lat = n/doc["timing_single"]["steps_per_second"]
        r_agg = doc["timing_concurrent"]["steps_per_second"]
        t_ext, drop, est = choose_plan(n, lat, r_agg, .95*CAP_S-spent[0])
        A, B = plan_units(t_ext, drop)
        doc["plan"] = dict(t_ext_s=t_ext, dropped=list(drop), estimate_s=est, latency_s_per_step=lat,
                           concurrent_steps_per_second=r_agg, spent_before_production_s=spent[0],
                           phase_estimates_s=[group_estimate(A, n, lat, r_agg), group_estimate(B, n, lat, r_agg)])
        for u in A0+B0:
            if u["key"] not in [v["key"] for v in A+B]:
                rep.unit_done("Units", u["key"], already=True)
        arr_all = {}
        for pi, ph in enumerate((A, B)):
            if pi == 1 and not doc["resolution"]["passed"]:
                doc["stopped"] = "resolution check failed at +60 kV/m; phase B not run"
                break
            need = group_estimate(ph, n, lat, r_agg)
            if spent[0]+need > CAP_S:
                doc["stopped"] = f"GPU cap: phase {'AB'[pi]} needs about {need:.0f} s with {spent[0]:.0f} s spent"
                break
            todo = []
            for u in ph:
                u["snaps"] = snaps_for(u["sp"], u["t_end"])
                got = cached(u["key"])
                if got is None:
                    u["rows"] = m.paired_states(fig, m.species(u["sp"]), pools[u["sp"]][1])
                    todo.append(u)
                    rep.unit_started("Units", u["key"])
                else:
                    rep.unit_done("Units", u["key"], already=True)
                    spent[0] += got["seconds"]
                    spent[1] += got["wall_seconds"]
                    doc["units"][u["key"]] = got["value"]
                    arr_all[u["key"]] = dict(np.load(udir/f"{u['key']}.npz"))
            clock = Clock()
            mark = [0., 0.]

            def done(i, res, todo=todo, clock=clock, mark=mark):
                u = todo[i]
                act, wall = clock.active-mark[0], clock.wall-mark[1]
                mark[0], mark[1] = clock.active, clock.wall
                probs, S, labels = pools[u["sp"]]
                val = summarise(res, labels, probs, u["snaps"])
                val.update(field_V_m=u["field"], dt_m=u["dt_m"], t_end_s=u["t_end"], snaps=list(u["snaps"]),
                           stream=m.stream_of(u["case"], u["spi"], u["kind"]), done_after_active_s=clock.active)
                arr = arrays(res)
                save(u["key"], val, act, wall, arr)
                rep.unit_done("Units", u["key"])
                spent[0] += act
                spent[1] += wall
                doc["units"][u["key"]] = val
                arr_all[u["key"]] = arr
            if todo:
                rep.set_activity(f"phase {'AB'[pi]}: {len(todo)} units together")
                run_group(fig, a, todo, check, done, clock)
                spent[0] += clock.active-mark[0]
                spent[1] += clock.wall-mark[1]
            if pi == 0:
                res_ = {}
                ok = True
                snA = snaps_for("D", 5e-3)
                for sp in SPECIES:
                    probs, S, labels = pools[sp]
                    UA, UB = arr_all[f"E60_0.1_{sp}"], arr_all[f"E60_0.05_{sp}"]
                    snB = snaps_for(sp, [u for u in A if u["key"] == f"E60_0.05_{sp}"][0]["t_end"])
                    rows = {}
                    d, se, base = paired_change(UA, UB, labels, probs, "lost", snA, snB)
                    good = abs(d) < max(3*se, .002)
                    rows["lost_envelope"] = dict(change=d, se=se, value=base, passed=bool(good))
                    ok &= good
                    for tk in snA:
                        d, se, base = paired_change(UA, UB, labels, probs, tk, snA, snB)
                        good = abs(d) < max(3*se, .1*abs(base))
                        rows[f"D_{tk:g}"] = dict(change=d, se=se, value=base, passed=bool(good))
                        ok &= good
                    res_[sp] = rows
                res_["passed"] = bool(ok)
                doc["resolution"] = res_
    except InterruptedError:
        rep.close(state="paused", message="resume at the first unfinished unit")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    return finish(doc, rep, spent)


# ---------------------------------------------------------------- scoring

def scale_table(doc):
    """Stratified <dr^2>/(2t) by field and window for D and T (dt 0.05 m), with and without the band."""
    out = {}
    for sp in SPECIES:
        rows = {}
        for k, u in doc["units"].items():
            if k.endswith(f"_0.05_{sp}"):
                rows[k.split("_")[0]] = {f"{b['t_s']:g}": dict(D=b["D_m2_s"], se=b["D_se"], D_no_band=b["D_no_band"],
                                                                 se_no_band=b["D_no_band_se"], ess=b["tail"]["ess"],
                                                                 largest_share=b["tail"]["largest_share"])
                                         for b in u["blocks"]}
        out[sp] = rows
    return out


def longest(doc, sp, name):
    u = doc["units"].get(f"{name}_0.05_{sp}")
    return None if u is None else u["blocks"][-1]


def block_at(doc, sp, name, t):
    u = doc["units"].get(f"{name}_0.05_{sp}")
    if u is None:
        return None
    for b in u["blocks"]:
        if abs(b["t_s"]-t) < 1e-12:
            return b
    return None


def forecast(doc):
    f = {}
    r = []
    for sp in SPECIES:
        b10, b60 = block_at(doc, sp, "E10", 5e-3), block_at(doc, sp, "E60", 5e-3)
        if b10 and b60:
            r.append(b10["D_m2_s"]/b60["D_m2_s"])
    if r:
        f["falls_about_1_over_E_10_to_60"] = dict(ratio_5ms=r, hit=all(3 <= x <= 12 for x in r),
                                                  rule="D(10)/D(60) at 5 ms within a factor two of 6")
    v = []
    for sp in SPECIES:
        for b in (block_at(doc, sp, "E60", 5e-3), block_at(doc, sp, "Em60", 5e-3), longest(doc, sp, "E60")):
            if b:
                v.append(b["D_m2_s"])
    if v:
        f["0.02_0.04_at_pm60"] = dict(value=v, hit=all(.02 <= x <= .04 for x in v),
                                      rule="+60 and -60 at 5 ms and +60 at the longest window")
    fl = []
    for sp in SPECIES:
        for name in ("E10", "E60"):
            b1, bl = block_at(doc, sp, name, 1e-3), longest(doc, sp, name)
            if b1 and bl:
                fl.append(bl["D_m2_s"]/b1["D_m2_s"])
    if fl:
        f["flat_in_window"] = dict(ratio_longest_to_1ms=fl, hit=all(2/3 <= x <= 1.5 for x in fl),
                                   rule="longest block / 1 ms block within 2/3-3/2 for +10 and +60")
    al = doc["units"].get("E60_0.05_alpha")
    ref = OUT_T293_ALPHA
    if al:
        lw, se = al["lost_wall_envelope"]
        d = lw-ref["lost"][0]
        f["alphas_unchanged"] = dict(lost=[lw, se], t293_E0=ref["lost"], change=d,
                                     hit=abs(d) < 3*math.hypot(se, ref["lost"][1]),
                                     rule="wall loss by 1 ms within 3 combined SE of T-293 E = 0")
    th = []
    for sp in SPECIES:
        b = longest(doc, sp, "E60")
        if b:
            th.append(b["D_m2_s"])
    if th:
        cls = "parks this layout" if max(th) > .1 else ("clears thermal ions for the next test" if max(th) < .045
                                                        else "between the two thresholds")
        f["threshold"] = dict(value=th, window_s=longest(doc, "D", "E60")["t_s"], outcome=cls)
    return f


OUT_T293_ALPHA = dict(lost=(0.028895323350694446, 0.0007362933965565254))   # T-293 E0_0.05_alpha, wall by 1 ms


def finish(doc, rep, spent):
    if doc["units"]:
        doc["scale_table"] = scale_table(doc)
        doc["forecast"] = forecast(doc)
    doc["gpu_seconds_active"], doc["wall_seconds"] = spent
    doc["frozen_seconds_excluded"] = spent[1]-spent[0]
    doc["sources"] = {p.relative_to(ROOT).as_posix(): digest(p.read_bytes())
                      for p in (HERE, SCRIPTS/"t293_orbits.py", SCRIPTS/"t292_geometry.py")}
    data = encode(json.loads(json.dumps(doc, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))))
    for path in (OUT, BACKUP/OUT.name):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        if digest(path.read_bytes()) != digest(data):
            raise ValueError(f"readback {path}")
    print(digest(data), doc.get("stopped"), flush=True)
    rep.unit_done("Units", "write")
    rep.close(state="finished", message=f"{spent[0]:.0f} active GPU s; stopped: {doc.get('stopped')}")
    return 0


def main():
    p = argparse.ArgumentParser()
    p.add_argument("mode", choices=("regress", "run"))
    return run(p.parse_args().mode)


if __name__ == "__main__":
    raise SystemExit(main())
