"""T-383. CPU audit of T-347 near-face capture, T-365 bounce classes and T-311 counters.

Run once via the Rule W CPU launcher with --self-reporting. Only reads the parent
archives. Every shell, geometry and counter rescore is a restartable unit.
"""
import json
import math
from pathlib import Path
import sys
import time

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.special import gammaln, xlogy

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
from c17_batches import ROOT, MIRROR, digest, encode, commit, sources, checked  # noqa: E402
import t347_straight_throat as throat  # noqa: E402
import t365_short_bends as bends  # noqa: E402

OUT = ROOT/"findings/t383_bend_alpha_checks.json"
CACHE, BACKUP = ROOT/"logs/t383", MIRROR/"t383"
TABLE = throat.CACHE/"prep/tables_15.json"
STARTS = throat.CACHE/"prep/starts_bc15.npz"
TRACES = {e: throat.CACHE/f"tracers/bc15_E{e}.npz" for e in (3500, 1000)}
CLASSES = ("face_pass", "face_trap")
EXPECTED = {3500: (104, 102), 1000: (141, 165)}
UNITS = {(te, i): ROOT/f"logs/t311/units/prod_{te}_1024_{i}.json" for te in (30, 24) for i in (0, 1)}
LAWS = ("cum", "walk", "reset")
PARENT = ROOT/"findings/t311_alpha_dwell.json"
LEVELS = (1, 2, 4)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    return json.loads(path.read_bytes())


def integrate_edges(beta, limit, weight, edges, check):
    """Same T-347 nodes. Only unsaturated nodes need a square root at each new edge.

    S = sum w sqrt(1 - beta min(edge,1/H)). M is the drop in S across a cell.
    Keep equality on the accessible side of K, including any exactly flat plateaux.
    """
    order = np.argsort(limit)
    b, l, w = (v[order] for v in (beta, limit, weight))
    prefix = np.r_[0., np.cumsum(w*np.sqrt(np.maximum(0., 1-b*l)))]
    idx = np.searchsorted(l, edges, side="left")
    active = np.empty_like(edges)
    for j, (e, k) in enumerate(zip(edges, idx)):
        if j % 32 == 0:
            check()
        a = b[k:]*(-e)
        a += 1.
        np.maximum(a, 0., out=a)
        np.sqrt(a, out=a)
        active[j] = np.dot(w[k:], a)
    K = active*edges
    K[[0, -1]] = 0.
    return -np.diff(active+prefix[idx])/w.sum(), K/w.sum()


def tables(shell, tab, check):
    """Reintegrate on a single nested fine grid and restrict to each coarser grid."""
    p, q, lf, top = (tab[k] for k in ("profile", "quad", "lam_f", "top"))
    base = tab["shells"][shell]
    x0, x1 = base["x_edges"]
    gx, gw = np.polynomial.legendre.leggauss(q["nr"])
    x = (x0+x1+(x1-x0)*gx)/2
    th = (np.arange(q["nth"])+.5)*2*np.pi/q["nth"]
    r = throat.A*np.sqrt(x[:, None])
    u, v = (r*np.cos(th)).ravel(), (r*np.sin(th)).ravel()
    w = np.repeat((x1-x0)/2*gw*(1-x*x)**2*throat.A**2/2*2*np.pi/q["nth"], q["nth"])
    bl = p["b_leg"]
    # The leg is analytic. Keep it separate from the well conductance.
    nodes = [(np.array([bl]), np.array([bl]), np.array([w.sum()*throat.leg_length(p)/bl]))]
    for grid in throat.grids_p(p, q["ds"]):
        for i in range(0, len(w), 16):
            check()
            sl = slice(i, i+16)
            b, g3 = throat.band.profiles(grid, u[sl], v[sl])
            h = throat.band.access_max(b)
            nodes.append((b.ravel(), h.ravel(), (w[sl, None]*g3*grid["ds"]).ravel()))
    b, h, wt = (np.concatenate(a) for a in zip(*nodes))
    lim = 1/h
    fine = throat.edges_p(lf, top, refine=4)
    mass, conduct = integrate_edges(b, lim, wt, fine, check)
    result = {}
    for ref in LEVELS:
        stride = 4//ref
        edges = throat.edges_p(lf, top, refine=ref)
        require(np.allclose(fine[::stride], edges, atol=1e-14, rtol=0), "non-nested grid")
        M, K = mass.reshape(-1, stride).sum(1), conduct[::stride]
        f = int(np.argmin(abs(edges-lf)))
        well = (h > b) & (lf <= lim) & (lim < edges[f+1])
        # Test h > b using the original h at ties. Inverting 1/h twice could
        # misclassify a passing node as a well node.
        kw = np.dot(wt[well], lf*np.sqrt(np.maximum(0., 1-lf*b[well])))/wt.sum()
        ps = kw/K[f]
        require(np.all(M > 0) and 0 < ps < 1 and edges[f] == lf, "bad table")
        err = max(np.max(abs(M-np.asarray(base["M"]))), np.max(abs(K-np.asarray(base["K"]))),
                  abs(ps-base["p_split"])) if ref == 1 else None
        if ref == 1:
            require(err < 2e-10, f"coarse reconstruction {err}")
        result[str(ref)] = dict(edges=edges.tolist(), M=M.tolist(), K=K.tolist(), face=f,
                                p_split=float(ps), base_error=None if err is None else float(err))
    return result


def poisson_survival(up, down, face, prob, cells, clocks):
    """Uniformise the killed backward chain. Keep the full diagonal at the split.

    One survival vector per Poisson order, only the required starting cells retained.
    Evaluate the Poisson weights in log space even when the mean exceeds 1000.
    """
    rate = (up+down).max()
    if rate == 0:
        return np.ones_like(clocks, float)
    mu = np.asarray(clocks)*rate
    top = mu.max()
    orders = np.arange(int(math.ceil(top+14*math.sqrt(top+1)+35))+1)
    weights = np.exp(xlogy(orders, mu[:, None])-mu[:, None]-gammaln(orders+1.))
    require(np.max(abs(weights.sum(1)-1)) < 1e-8, "Poisson truncation")
    a, d, c = up[:-1]/rate, down[1:]/rate, 1-(up+down)/rate
    a[face-1] *= 1-prob
    y = np.ones_like(up, float)
    ans = np.zeros_like(mu, float)
    for j in orders:
        ans += weights[:, j]*y[cells]
        z = c*y
        z[:-1] += a*y[1:]
        z[1:] += d*y[:-1]
        y = z
    return ans


def spectral_survival(up, down, M, face, p, cells, clocks):
    """Symmetrise via detailed balance. At p=1 solve only below the absorbing face."""
    n = face if p == 1 else len(up)
    require(np.all(cells < n), "black control starts below face")
    a = up[:n-1].copy()
    w = np.asarray(M[:n], float).copy()
    if p != 1:
        a[face-1] *= 1-p
        w[face:] *= 1-p
    lam, V = eigh_tridiagonal(-(up+down)[:n], np.sqrt(a*down[1:n]), lapack_driver="stev")
    scale = np.sqrt(w)
    return ((V[cells]*np.exp(clocks[:, None]*lam)) @ (V.T @ scale))/scale[cells]


def near_face(tab):
    traces = read(throat.OUT)["units"]["tracers_bc15"]
    with np.load(STARTS, allow_pickle=False) as z:
        S, labels = z["S"], z["labels"]
    r2 = np.sum(S[:, 1:3]**2, axis=1)/throat.A**2
    sh = np.searchsorted(throat.band.shell_x(4), r2, side="right")-1
    out = {}
    for energy, path in TRACES.items():
        meta = traces[str(energy)]
        with np.load(path, allow_pickle=False) as z:
            ev, start = z["ev"], z["start"]
            require(not (z["status"] == 2).any(), "invalid metric")
        require(np.array_equal(start[:, :3], np.repeat(S[:, :3], 2, axis=0)), "start mismatch")
        require(np.allclose(start[::2, 3], -start[1::2, 3]), "broken pairs")
        horizon = meta["horizon_s"]
        hit = ((ev[:, 1] >= 0) & (ev[:, 1] <= horizon)).reshape(-1, 2)
        for name, expected in zip(CLASSES, EXPECTED[energy]):
            sel = labels == name
            lam = S[sel, 4]
            require(sel.sum() == 256 and hit[sel].sum() == expected, "archive loss mismatch")
            require(np.all((lam < tab["lam_f"]) == (name == "face_pass")), "class side")
            require(np.all((sh[sel] >= 0) & (sh[sel] < 4)), "invalid shell")
            out[f"{energy}_{name}"] = dict(lam=lam, shell=sh[sel], hit=hit[sel].mean(1),
                                          Q=meta["nu_pk"]*(1-r2[sel]**2)*horizon)
    return out


def predict(shell, grid, data, check):
    use = {k: d["shell"] == shell for k, d in data.items()}
    ls, qs = (np.concatenate([d[key][use[k]] for k, d in data.items()]) for key in ("lam", "Q"))
    out = {}
    for ref, row in grid.items():
        check()
        e, M, K = map(np.asarray, (row["edges"], row["M"], row["K"]))
        up, dn = throat.band.rates_from(M, K, e)
        f, p = row["face"], row["p_split"]
        cells = np.searchsorted(e, ls, side="right")-1
        low = cells < f
        cons = poisson_survival(up, dn, f, 0., cells, qs)
        black = poisson_survival(up, dn, f, 1., cells, qs)
        exact = spectral_survival(up, dn, M, f, 1., cells[low], qs[low])
        check()
        surv = poisson_survival(up, dn, f, p, cells, qs)
        other = spectral_survival(up, dn, M, f, p, cells, qs)
        errors = dict(closed=float(np.max(abs(cons-1))), black_below=float(np.max(abs(black[low]-exact))),
                      partial=float(np.max(abs(surv-other))))
        require(max(errors.values()) <= 1e-8 and np.all((black <= surv+1e-8) & (surv <= 1+1e-8)),
                f"generator controls {errors}")
        parts = np.split(1-surv, np.cumsum([v.sum() for v in use.values()])[:-1])
        out[ref] = dict(controls=errors, cells=len(M), **row,
                        loss={k: part.tolist() for k, part in zip(use, parts)})
    return out


def score_a(data, shells):
    rows = {}
    for key, d in data.items():
        stats = []
        for level in LEVELS:
            pred = np.full(len(d["hit"]), np.nan)
            for i, sh in enumerate(shells):
                pred[d["shell"] == i] = sh[str(level)]["loss"][key]
            delta = pred-d["hit"]
            se = delta.std(ddof=1)/math.sqrt(len(pred))
            require(np.isfinite(se) and se > 0, "degenerate SE")
            stats.append(dict(refine=level, predicted=float(pred.mean()), se=float(se),
                              model_minus_direct=float(delta.mean()), z=float(delta.mean()/se)))
        shift = stats[-1]["predicted"]-stats[-2]["predicted"]
        z = stats[-1]["z"]
        verdict = ("repeated-kill excess" if z > 3 else "deficit" if z < -3 else
                   "mesh unresolved" if abs(shift) >= .01 else "match")
        rows[key] = dict(lost=int(2*d["hit"].sum()), pairs=len(d["hit"]), direct=float(d["hit"].mean()),
                         estimates=stats, mesh_shift=shift, mesh_ok=bool(abs(shift) < .01), verdict=verdict)
    return rows


def arc_share(b, left_guard, right_guard, old=False):
    """Fraction blocked from both joins. An outer guard closes that side."""
    if old:
        k = np.argmin(b)
        left, right = b[:k+1].max(), b[k:].max()
    else:
        left = np.maximum.accumulate(b)
        right = np.maximum.accumulate(b[::-1])[::-1]
    barrier = np.minimum(np.inf if left_guard else left, np.inf if right_guard else right)
    return 1-bends.T.F_of(bends.T.q_of(b, barrier))


def direct_interval_share(b, left_guard, right_guard):
    """Independent pitch integration. Sweep the mirror field between successive
    peaks and join values. At each open interval the accessible end components
    terminate at the first forbidden sample from that end. Integrate (3+3xi²)/4
    on each remaining node's allowed pitch interval, including its local cutoff.
    """
    require(not (left_guard and right_guard), "no open join")
    peaks = (b[1:-1] >= b[:-2]) & (b[1:-1] >= b[2:])
    levels = np.unique(np.r_[b[0], b[-1], b[1:-1][peaks]])
    out = np.zeros_like(b, float)
    lo = 0.
    for hi in levels:
        # Just above lo, all samples strictly above lo block the path until
        # their own level. A change of connectivity requires an intervening peak.
        # Use just below hi so that passing down a slope counts as accessible.
        blocked = np.flatnonzero(b >= hi)
        first = 0 if left_guard else blocked[0]+1
        end = len(b) if right_guard else blocked[-1]
        if first < end:
            z = b[first:end]
            high = np.sqrt(np.maximum(0., (hi-z)/hi))
            low = np.sqrt(np.maximum(0., (lo-z)/lo)) if lo else 0.
            out[first:end] += (3*(high-low)+high**3-low**3)/4
        lo = hi
    return out


def toy():
    b = np.array([1., 2., 1.])
    out = {}
    for old in (True, False):
        f = arc_share(b, True, False, old)
        r = arc_share(b[::-1], False, True, old)[::-1]
        out["old" if old else "new"] = dict(forward=f.tolist(), reverse_mapped=r.tolist(),
                                             error=float(np.max(abs(f-r))))
    direct = direct_interval_share(b, True, False)
    require(out["old"]["error"] > .6 and out["new"]["error"] < 1e-12 and
            np.max(abs(f-direct)) < 1e-12 and f[-1] == 0., "toy arc")
    return out


def bend_row(row, fine, check):
    nr, nth, panel = (12, 48, .125) if fine else (6, 24, .25)
    R, B = row["R"], row["B"]
    h = bends.host(R, B, panel)
    rs = (np.arange(nr)+.5)/nr
    means = []
    max_direct = max_reverse = 0.
    for ip, pk in enumerate(h["pockets"]):
        masks = [m[pk] for m in bends.arcs_of(h, ip+1)]
        k, b, sw = h["k"][pk], h["b"][pk], h["sw"][pk]
        scores = np.zeros((nr, nth, 2))
        for i, r in enumerate(rs):
            check()
            for j, angle in enumerate(np.arange(nth)*2*np.pi/nth):
                co, si = math.cos(angle), math.sin(angle)
                x, y = r*h["a_leg"]*np.array([co, si])
                bx = b/(1-(k.real*(x/np.sqrt(b))+k.imag*(y/np.sqrt(b))))
                source = sw*(-k.imag*co+k.real*si)/bx**1.5
                norm = np.sum(sw*np.abs(k)/bx**1.5)
                for ia, m in enumerate(masks):
                    seg, s = bx[m], source[m]
                    a, z = ia == 0, ia == 2
                    old = arc_share(seg, a, z, True)
                    new = arc_share(seg, a, z)
                    direct = direct_interval_share(seg, a, z)
                    reverse = arc_share(seg[::-1], z, a)[::-1]
                    max_direct = max(max_direct, float(np.max(abs(new-direct))))
                    max_reverse = max(max_reverse, float(np.max(abs(new-reverse))))
                    scores[i, j, 0] += abs(np.sum(s*old))/norm
                    scores[i, j, 1] += abs(np.sum(s*new))/norm
        means.append(np.average(scores.mean(1), axis=0, weights=rs**2))
    old, new = map(float, np.max(means, axis=0))
    archive = row["single"] if fine else row["classes"]["single"]["mean"]
    require(abs(old-archive) < 1e-9, f"old barrier mismatch {R} {B}: {old} vs {archive}")
    require(max_reverse < 1e-12 and max_direct < 1e-8, f"arc controls {max_reverse} {max_direct}")
    return dict(R=R, B=B, doubled=fine, old=old, new=new, archive=archive, old_above=old > .01,
                new_above=new > .01, delta_points=100*(new-old), within_0p2=abs(new-old) <= .002,
                max_direct=max_direct, max_reverse=max_reverse, pocket_means=np.asarray(means).tolist())


def counter_row(values, law):
    """Recover the overflow as the residual of the unrestricted exit ledger."""
    masks = [u["masks"][law] for u in values]
    def total(key):
        return math.fsum(x for m in masks for x in m[key])
    E0 = math.fsum(x for u in values for x in u["E0"])
    wall = total("Ewall")
    prompt = math.fsum(x for m in masks for x in m["side_E"]["3"])
    bins = np.sum([m["loss_E_energy"] for m in masks], axis=0)
    above = int(total("lost")-total("prompt")-total("loss_E_hist"))
    overflow = wall-prompt-math.fsum(bins)
    require(all(m["prompt"] == m["side_n"]["3"] for m in masks) and total("unres") == 0,
            "unresolved or non-pocket prompt loss")
    require(above >= 0 and overflow >= 3600*above-1e-5, "overflow count or energy")
    late = math.fsum(x for m in masks for side in ("0", "1", "2") for x in m["side_E"][side])
    require(abs(late+prompt-wall) < 1e-5, "side totals")
    hot = late-math.fsum(bins[:3])
    require(abs(hot-overflow-math.fsum(bins[3:])) < 1e-5, "inconsistent residual")
    return dict(denominator_keV=E0, old_points=100*math.fsum(bins[3:])/E0,
                new_points=100*hot/E0, above_3600_count=above, above_3600_keV=overflow,
                overflow_points=100*overflow/E0, prompt_points=100*prompt/E0,
                all_hot_points=100*(hot+prompt)/E0, retained_pct=100*(1-wall/E0))


def reset_visits(values):
    rows = [u["masks"]["reset"] for u in values]
    started, lost = [np.sum([m[key] for m in rows], axis=0, dtype=np.int64)
                     for key in ("visits_started", "visits_lost")]
    n, l = int(started[:3].sum()), int(lost[:3].sum())
    return dict(started=n, lost=l, safe=n-l, safe_pct=100*(n-l)/n,
                old_bin_pct=100*(1-float(lost[2])/started[2]))


def rescore():
    parent = read(PARENT)
    result = {}
    for te in (30, 24):
        units = [read(UNITS[te, i]) for i in range(2)]
        require(all(u["key"] == f"prod/{te}/1024/{i}" for i, u in enumerate(units)), "T-311 keys")
        values = [u["values"] for u in units]
        laws = {law: counter_row(values, law) for law in LAWS}
        for law, r in laws.items():
            old = parent["energy_at_loss"][str(te)][law]
            require(old["edges_keV"] == [0, 100, 300, 1000, 2000, 3000, 3600] and
                    abs(sum(old["lost_points"][3:])-r["old_points"]) < 1e-10 and
                    abs(parent["results"][str(te)][law]["f_g"]*100-r["retained_pct"]) < 1e-10,
                    "T-311 archive mismatch")
        hot = [r["new_points"] for r in laws.values()]
        result[str(te)] = dict(laws=laws, range_points=[min(hot), max(hot)], reset=reset_visits(values))
    return result


def main():
    from opentrap.runctl import RunReporter, Phase, PauseRequest, lower_priority
    lower_priority()
    start = time.monotonic()
    pause = PauseRequest()
    if pause.requested():
        return 3
    files = [HERE, *(Path(x.__file__) for x in (throat, throat.band, bends, bends.T, bends.r12)),
             TABLE, STARTS, *TRACES.values(), *UNITS.values(), PARENT, throat.OUT, bends.OUT]
    manifest = dict(sources=sources(files))
    ident = digest(encode(manifest))
    archive = read(bends.OUT)
    cases = [(row, fine) for fine, group in enumerate(("rows", "doubled")) for row in archive[group]]
    require(len(archive["rows"]) == 21 and len(cases) == 29, "T-365 roster")
    keys = ["C", "toy"]+[f"shell{i}" for i in range(4)]+[f"bend{i}" for i in range(len(cases))]
    rep = RunReporter(title="T-383 bend and alpha checks", uses_gpu=False, artifacts={"score": OUT},
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE)], workers=1,
                      workers_max=1, run_key=f"t383-{ident[:12]}")
    rep.plan([Phase("Checks", keys=keys, weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
        require(time.process_time() < 770, "CPU budget")

    def unit(key, solve):
        check()
        name = Path("checks")/ident/(key+".json")
        path = CACHE/name
        if path.exists():
            obj = read(path)
            require(obj["key"] == key and obj["manifest"] == ident, "checkpoint identity")
            commit(BACKUP/name, encode(obj))
            rep.unit_done("Checks", key, already=True)
        else:
            rep.unit_started("Checks", key)
            rep.set_activity(key)
            obj = dict(key=key, manifest=ident, result=solve())
            data = encode(obj)
            commit(path, data)
            commit(BACKUP/name, data)
            rep.unit_done("Checks", key)
        print(key, "CPU s", time.process_time(), flush=True)
        return obj["result"]

    try:
        check()
        tab = read(TABLE)["value"]
        data = near_face(tab)
        c = unit("C", rescore)
        toy_result = unit("toy", toy)
        shells = [unit(f"shell{i}", lambda: predict(i, tables(i, tab, check), data, check)) for i in range(4)]
        a = dict(rows=score_a(data, shells), lam_f=tab["lam_f"], quad=tab["quad"],
                 shells=[{r: {k: v for k, v in d.items() if k not in ("loss", "edges", "M", "K")}
                          for r, d in s.items()} for s in shells])
        print(a["rows"], flush=True)
        results = [unit(f"bend{i}", lambda: bend_row(row, bool(fine), check))
                   for i, (row, fine) in enumerate(cases)]
        b = dict(toy=toy_result, rows=results[:21], doubled=results[21:])
        b["above_cut"] = {k: {method: sum(r[method+"_above"] for r in b[k]) for method in ("old", "new")}
                          for k in ("rows", "doubled")}
        check()
        report = dict(test="T-383", **checked(manifest), checkpoint_id=ident, A=a, B=b, C=c,
                      cpu_s=time.process_time(), wall_s=time.monotonic()-start)
        raw = encode(report)
        commit(BACKUP/OUT.name, raw)
        commit(OUT, raw)
    except InterruptedError:
        rep.close("paused", "Resume at first unfinished check")
        return 3
    except Exception as exc:
        rep.close("failed", str(exc))
        raise
    finally:
        bends.set_radius(bends.R0)
        print("CPU seconds", time.process_time(), flush=True)
    rep.close("finished", "Results and D readback complete")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
