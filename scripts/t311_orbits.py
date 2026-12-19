"""T-311 orbit measurement: do successive band visits keep, repeat or undo their radial displacement?

1.0 MeV alphas on the sealed T-293 guiding-centre kernel (t293_orbits.Tracer, pitch scattering on at T-307's
nu_pk(1 MeV), dt = 0.10 m / v), launched just outside each band edge: lambda uniform in [.2425, .2435) (passing
shoulder) and [.2565, .2575) (trapped shoulder), 1024 starts each, positions from T-307 batch-0 births weighted by the
supply law of T-307 stage 2 (lambda sqrt(1 - lambda beta) n/n_pk, leg access), each start launched with +|xi| and -|xi|
(4096 paths). Horizon 1.2 ms, state read every 0.5 us.

Radius r = |X| in the field-line coordinates of T-292 (constant along a field line, so r moves only by drift).
lambda = 2 M B_L / (v_par^2 + 2 M B_L beta) changes only by scattering. A visit starts when lambda enters
C = [.2435, .2565) and ends when it leaves [.24068, .25932) (the hysteresis of the dwell clock); a visit that ends at
the wall is a loss. For each visit k: d_k = rbar(after exit) - rbar(before entry), rbar the mean r over a window W
(5 and 20 us); g_k = rbar(before entry k+1) - rbar(after exit k), the change between visits.

Reported for successive completed visits with re-entry within 1 ms of the exit: Pearson correlation of (d_k, d_k+1),
sign agreement, median |d_k+1| / |d_k|, and the slope of g_k on d_k. Rule fixed before the run: slope below -0.5
(the displacement is given back between visits) supports reset; otherwise correlation above +0.3 supports
cumulative, between -0.3 and +0.3 random sign, below -0.3 an anti-persistent walk (random sign is then the
pessimistic bound). Bootstrap over starts for 90% intervals.

Streams: start draws [3,112,000, 0], tracer Philox 3,112,001. Rule W: launcher, GPU slot; PAUSE honoured per chunk.
"""
import json
import math
import sys
from pathlib import Path
from time import monotonic

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from c17_batches import ROOT, MIRROR  # noqa: E402
import t307_alpha_band as band  # noqa: E402

CACHE = ROOT/"logs/t311"
BACKUP = MIRROR/"t311"
OUT = CACHE/"orbits.json"
SEED = 3_112_000
E_KEV = 1000.
N_EDGE = 1024
SHOULDERS = (("passing_shoulder", .2425, .2435), ("trapped_shoulder", .2565, .2575))
HORIZON_S = 1.2e-3
SAMPLE_S = .5e-6
C_LO, C_HI = .2435, .2565
B_LO, B_HI = .24068, .25932
REENTRY_S = 1e-3
WINDOWS_S = (5e-6, 20e-6)


def starts():
    core = band.birth_core(0, band.BATCH)
    s, X1, X2, beta, H = core["s"], core["X1"], core["X2"], core["beta"], core["H"]
    r = np.hypot(X1, X2)
    nrel = np.clip(1-(r/band.A_PLASMA)**4, 0., None)
    rng = np.random.default_rng([SEED, 0])
    rows, labels = [], []
    for name, lo, hi in SHOULDERS:
        for _ in range(N_EDGE):
            lam = rng.uniform(lo, hi)
            ok = (lam*beta < 1) & (lam*H <= 1)
            arg = np.where(ok, 1-lam*beta, 1.)
            w = np.where(ok, lam*np.sqrt(arg)*nrel, 0.)
            j = rng.choice(len(s), p=w/w.sum())
            rows.append([s[j], X1[j], X2[j], math.sqrt(1-lam*beta[j]), lam])
            labels.append(name)
    return np.array(rows), np.array(labels)


def visits(lam, r, alive, dt_s):
    """Per path: list of (entry sample, exit sample, lost) with hysteresis; exit = first sample outside the buffer."""
    out = []
    n_s, n_p = lam.shape
    inC = (lam >= C_LO) & (lam < C_HI)
    inB = (lam >= B_LO) & (lam < B_HI)
    for p in range(n_p):
        vs, cur = [], -1
        for k in range(n_s):
            if not alive[k, p]:
                if cur >= 0:
                    vs.append((cur, k, True))
                    cur = -1
                break
            if cur < 0 and inC[k, p]:
                cur = k
            elif cur >= 0 and not inB[k, p]:
                vs.append((cur, k, False))
                cur = -1
        if cur >= 0:
            vs.append((cur, n_s, None))           # open at the horizon
        out.append(vs)
    return out


def rbar(r, p, k0, k1):
    k0, k1 = max(k0, 0), min(k1, r.shape[0])
    if k1 <= k0:
        return np.nan
    return float(r[k0:k1, p].mean())


def pairs(V, r, W, n_reentry):
    rows = []
    for p, vs in enumerate(V):
        done = [(a, b) for a, b, lost in vs if lost is False]
        for (a1, b1), (a2, b2) in zip(done[:-1], done[1:]):
            if a2-b1 > n_reentry:
                continue
            d1 = rbar(r, p, b1, b1+W)-rbar(r, p, a1-W, a1)
            d2 = rbar(r, p, b2, b2+W)-rbar(r, p, a2-W, a2)
            g1 = rbar(r, p, a2-W, a2)-rbar(r, p, b1, b1+W)
            if np.isfinite(d1) and np.isfinite(d2) and np.isfinite(g1):
                rows.append((p, d1, d2, g1))
    return np.array(rows).reshape(-1, 4)


def stats(P):
    d1, d2, g = P[:, 1], P[:, 2], P[:, 3]
    corr = float(np.corrcoef(d1, d2)[0, 1]) if len(P) > 2 else float("nan")
    slope = float(np.polyfit(d1, g, 1)[0]) if len(P) > 2 else float("nan")
    return dict(pairs=int(len(P)), corr=corr, sign_agree=float((np.sign(d1) == np.sign(d2)).mean()),
                size_ratio_median=float(np.median(np.abs(d2)/np.maximum(np.abs(d1), 1e-12))),
                slope_between_on_visit=slope, d_rms_m=float(np.sqrt((d1*d1).mean())),
                g_rms_m=float(np.sqrt((g*g).mean())))


def verdict(s):
    if not np.isfinite(s["slope_between_on_visit"]):
        return "undetermined"
    if s["slope_between_on_visit"] < -.5:
        return "reset"
    if s["corr"] > .3:
        return "cumulative"
    if s["corr"] >= -.3:
        return "random_sign"
    return "anti_persistent (random sign is the pessimistic bound)"


def boot(P, fn, n=400, seed=1):
    rng = np.random.default_rng([SEED, seed])
    ids = np.unique(P[:, 0])
    vals = []
    for _ in range(n):
        pick = rng.choice(ids, size=len(ids))
        Q = np.concatenate([P[P[:, 0] == i] for i in pick]) if len(ids) < 200 else \
            P[np.isin(P[:, 0], pick)]
        vals.append(fn(Q))
    return [float(np.nanpercentile(vals, 5)), float(np.nanpercentile(vals, 95))]


def reporter(title, keys_):
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    rep = RunReporter(title=title, kind="generic", uses_gpu=True,
                      resume_argv=[sys.executable, "-X", "utf8", str(Path(__file__).resolve()), *sys.argv[1:]],
                      run_key=f"{title}:{CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=keys_, weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    return pause, rep, check


def main():
    import warp as wp
    import t293_orbits as t93
    import t307_calibrate as cal
    from t271_paths import verify_rng
    pause, rep, check = reporter("t311_orbits", ["orbits"])
    if pause.requested():
        return 3
    wp.init()
    verify_rng(t93.DEVICE)
    t0 = monotonic()
    try:
        rep.unit_started("Units", "orbits")
        fig = t93.fig8_table(ds=.01)
        sp = cal.species_at(E_KEV)
        S, labels = starts()
        rows = t93.paired_states(fig, sp, S)
        lab = np.repeat(labels, 2)
        tr = t93.Tracer(fig, sp, rows, a=band.A_PLASMA, Ea=0., dt_m=cal.DT_M, nu_on=True, nu_mode=0,
                        nu_pk=sp["nu_pk"], stream=SEED+1)
        k = max(1, int(round(SAMPLE_S/tr.dt)))
        n_s = int(math.ceil(HORIZON_S/(k*tr.dt)))
        lam = np.empty((n_s+1, tr.n), np.float32)
        rr = np.empty((n_s+1, tr.n), np.float32)
        alive = np.empty((n_s+1, tr.n), bool)

        def sample(j):
            st = tr.st.numpy()
            stt = tr.status.numpy()
            beta = tr.beta(st[:, 0], st[:, 1], st[:, 2])
            lam[j] = 2*st[:, 4]*t93.g2.BL/(st[:, 3]**2+2*st[:, 4]*t93.g2.BL*beta)
            rr[j] = np.hypot(st[:, 1], st[:, 2])
            alive[j] = stt == 0
        sample(0)
        for j in range(1, n_s+1):
            t93.launch_chunk(tr, k)
            sample(j)
            if j % 200 == 0:
                check()
        dt_s = k*tr.dt
        V = visits(lam, rr, alive, dt_s)
        n_re = int(round(REENTRY_S/dt_s))
        res = dict(E_keV=E_KEV, nu_pk_s=float(tr.nu_pk), dt_s=float(tr.dt), sample_s=float(dt_s), samples=n_s,
                   paths=int(tr.n), horizon_s=HORIZON_S, seconds=None)
        nv = [len(v) for v in V]
        allv = [x for v in V for x in v]
        res["visits"] = dict(total=len(allv), per_path_mean=float(np.mean(nv)),
                             paths_with_visit=float(np.mean([n > 0 for n in nv])),
                             ended_without_loss=int(sum(1 for x in allv if x[2] is False)),
                             ended_by_loss=int(sum(1 for x in allv if x[2] is True)),
                             open_at_horizon=int(sum(1 for x in allv if x[2] is None)),
                             lost_paths=float(1-alive[-1].mean()),
                             dwell_us_median=float(np.median([(b-a)*dt_s*1e6 for a, b, l in allv if l is False]))
                             if any(x[2] is False for x in allv) else None)
        res["by_window"] = {}
        for W_s in WINDOWS_S:
            W = max(1, int(round(W_s/dt_s)))
            P = pairs(V, rr, W, n_re)
            st_ = stats(P) if len(P) else dict(pairs=0)
            if len(P) > 10:
                st_["corr_90"] = boot(P, lambda Q: np.corrcoef(Q[:, 1], Q[:, 2])[0, 1])
                st_["slope_90"] = boot(P, lambda Q: np.polyfit(Q[:, 1], Q[:, 3], 1)[0], seed=2)
                st_["law"] = verdict(st_)
                for nm, _, _ in SHOULDERS:
                    Pm = P[lab[P[:, 0].astype(int)] == nm]
                    st_[nm] = stats(Pm) if len(Pm) > 2 else dict(pairs=int(len(Pm)))
            res["by_window"][f"{W_s*1e6:g}us"] = st_
        res["seconds"] = monotonic()-t0
        band.write_json(OUT, res, BACKUP/"orbits.json")
        np.savez_compressed(CACHE/"orbits_visits.npz", lam_end=lam[-1], r0=rr[0], r_end=rr[-1], alive=alive[-1],
                            labels=lab, visits=np.array([(p, a, b, -1 if l is None else int(l))
                                                         for p, v in enumerate(V) for a, b, l in v]).reshape(-1, 4))
        rep.unit_done("Units", "orbits")
    except InterruptedError:
        rep.close(state="paused", message="rerun from the start (one short unit)")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message="orbits")
    print(json.dumps(dict(visits=res["visits"], by_window=res["by_window"], seconds=res["seconds"]), default=float),
          flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
