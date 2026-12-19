"""T-307 stage 2: conditional band response on the T-293 orbit kernel and a calibrated band rate (notes/t307_alpha_band_spec.md 1.3,
reduced to the cap).

Launches (GPU, the sealed T-293 tracer imported, never edited): alphas at 3.50, 1.00 and 0.30 MeV, Δt v = 0.10 m, zero
radial field, pitch scattering on with nu_pk(E) = (sum_j b_j / y)(n_pk / n0)/tau*_0 from T-297's coefficients at
T_e = T_i = 30 keV and T-293's radial multiplier (1 - (r/a)^4 inside a, zero outside), no drag (frozen energy);
horizons 1.0, 3.5 and 2.5 ms (the 0.3 MeV run keeps only the first window the spec treats as physical). 2048 starts x
two signs per energy: 512 non-pocket births in the four C- cells, 256 in two C+ bins, 384 on each shoulder of C-
(.2425-.2435 passing side, .2500-.2510 trapped side) sampled at fixed lambda with the diffusive-supply weight
lambda sqrt(1 - lambda beta) n(r) from leg-connected phases (lambda <= 1/H), and 512 physical births stratified as T-293
(validation only). The nu-off geometry copies of the spec are not run (cap).

Fit (CPU): the frozen-energy jump generator of stage 1 (same cells and shell tables) with a killing rate on C-, from the
same initial cells, nu_i = nu_pk (1 - (r_i/a)^4) at the start radius; grouped exit-time likelihood on the scaled windows
.05, .1, .2, .5, 1 ms x 3500/E (capped at the horizon), on the even start pairs; odd pairs and the physical births held
out. One uniform C- rate per energy (used downstream) and a two-rate split at .24675 (diagnostic). Jackknife SE over
16 groups of start pairs. Power law kappa(E) = k0 (E/3500)^gamma through the three energies; brackets from k +- 2 SE.

Calibrated production (GPU): stage 1's kernel and births (scripts/t307_alpha_band.py run_paths, imported) with masks
closed, pockets, and the fitted law at central, low and high; 4 x 65,536 births at T_e = 30 and 24 keV, 1024 steps per
tau*, the same streams as stage 1 (paired).

Streams: tracers 3,076,000 + energy index, start sampling seeds [3,076,500, k]. Modes: tracers | fit | prod (Rule W).
"""
import argparse
import json
import math
import sys
from pathlib import Path
from time import monotonic

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from c17_batches import ROOT, MIRROR, commit, digest, encode  # noqa: E402
import t307_alpha_band as band  # noqa: E402

HERE = Path(__file__).resolve()
CACHE = ROOT/"logs/t307/calib"
BACKUP = MIRROR/"t307"/"calib"
FIT = CACHE/"fit.json"
CAL0 = 3_076_000
ENERGIES = (3500., 1000., 300.)
HORIZON_MS = {3500.: 1.0, 1000.: 3.5, 300.: 2.5}
DT_M = .10
WINDOWS_MS = (.05, .1, .2, .5, 1.)
CLASSES = (("Cminus", .2435, .25, 512, "birth"), ("Cplus", .25, .2565, 256, "birth"),
           ("shoulder_passing", .2425, .2435, 384, "supply"), ("shoulder_trapped", .25, .251, 384, "supply"))
PHYS_ALLOC = {"control": 64, "A_passing": 64, "B_near_passing": 96, "C_band": 128, "D_near_trapped": 96, "E_deep": 64}
TE_FIT = 30.


def nu_pk(E):
    import t297_alpha_te as t97
    y = E/band.TI
    B = float(t97.triples_te([math.sqrt(y)], TE_FIT)[:, 0, 2].sum())
    return B/y*(band.N_PK/band.N0)/band.TAU0


def bin_edges_ms(E):
    w = [x*3500./E for x in WINDOWS_MS if x*3500./E < HORIZON_MS[E]]
    return np.array([0.]+w+[HORIZON_MS[E]])


# ---------------------------------------------------------------- starts

def start_set(seed=0):
    """(S rows s, X1, X2, xi, lam), labels, target lambda, physical stratum probabilities."""
    import t293_orbits as t93
    core = band.birth_core(0, band.BATCH)
    s, X1, X2, beta, H = core["s"], core["X1"], core["X2"], core["beta"], core["H"]
    r = np.hypot(X1, X2)
    nrel = np.clip(1-(r/band.A_PLASMA)**4, 0., None)
    rng = np.random.default_rng([CAL0+500, seed])
    rows, labels = [], []
    for name, lo, hi, n, kind in CLASSES:
        for _ in range(n):
            lam = rng.uniform(lo, hi)
            ok = (lam*beta < 1) & (lam*H <= 1)
            arg = np.where(ok, 1-lam*beta, 1.)
            w = np.where(ok, beta/np.sqrt(arg) if kind == "birth" else lam*np.sqrt(arg)*nrel, 0.)
            j = rng.choice(len(s), p=w/w.sum())
            rows.append([s[j], X1[j], X2[j], math.sqrt(1-lam*beta[j]), lam])
            labels.append(name)
    P = np.column_stack([s, X1, X2, core["xi"], core["lam"]])
    probs, S, lab = t93.stratify(P, PHYS_ALLOC, CAL0+600+seed)
    S = np.concatenate([np.array(rows), S])
    labels = np.array(labels+[f"phys_{x}" for x in lab])
    return S, labels, probs


def species_at(E):
    import t293_orbits as t93
    sp = dict(t93.species("alpha"))
    f = math.sqrt(E/3500.)
    sp.update(v=sp["v"]*f, rho_L=sp["rho_L"]*f, nu_pk=nu_pk(E), E_keV=E)
    return sp


# ---------------------------------------------------------------- tracers (GPU)

def run_tracers():
    import warp as wp
    import t293_orbits as t93
    from t271_paths import verify_rng
    keys = [f"E{E:g}" for E in ENERGIES]
    pause, rep, check = band.reporter("t307_calibrate", keys)
    if pause.requested():
        return 3
    wp.init()
    verify_rng(t93.DEVICE)
    t0 = monotonic()
    try:
        fig = t93.fig8_table(ds=.01)
        S, labels, probs = start_set()
        trs, left, nst = [], [], []
        for k, E in enumerate(ENERGIES):
            if (CACHE/f"E{E:g}.npz").exists():
                trs.append(None)
                left.append(0)
                nst.append(0)
                rep.unit_done("Units", f"E{E:g}", already=True)
                continue
            sp = species_at(E)
            rows = t93.paired_states(fig, sp, S)
            tr = t93.Tracer(fig, sp, rows, a=band.A_PLASMA, Ea=0., dt_m=DT_M, nu_on=True, nu_mode=0,
                            nu_pk=sp["nu_pk"], stream=CAL0+k, snap_t=tuple(x*1e-3 for x in bin_edges_ms(E)[1:-1]))
            trs.append(tr)
            n_ = int(math.ceil(HORIZON_MS[E]*1e-3/tr.dt))
            left.append(n_)
            nst.append(n_)
            rep.unit_started("Units", f"E{E:g}")
        streams = [wp.Stream(t93.DEVICE) for _ in trs]
        fired = [tr is None for tr in trs]
        done_t = {}
        while not all(fired):
            for i, tr in enumerate(trs):
                if tr is not None and left[i]:
                    k = min(1024, left[i])
                    with wp.ScopedStream(streams[i], sync_enter=False):
                        t93.launch_chunk(tr, k)
                    left[i] -= k
            wp.synchronize_device(t93.DEVICE)
            for i, tr in enumerate(trs):
                if tr is not None and not left[i] and not fired[i]:
                    fired[i] = True
                    E = ENERGIES[i]
                    res = tr.read()
                    st = res["state"]
                    beta = tr.beta(res["start"][:, 0], res["start"][:, 1], res["start"][:, 2])
                    st0 = res["start"]
                    lam0 = 2*st0[:, 4]*t93.g2.BL/(st0[:, 3]**2+2*st0[:, 4]*t93.g2.BL*beta)
                    done_t[f"E{E:g}"] = monotonic()-t0
                    data = dict(S=S, labels=labels, start=st0, lam0=lam0, ev=res["ev"], status=res["status"],
                                cls0=res["cls0"], cnt=res["cnt"], steps=np.array(res["steps"]), dt=np.array(res["dt"]),
                                nu_pk=np.array(tr.nu_pk), seconds=np.array(done_t[f"E{E:g}"]),
                                path_steps=np.array(nst[i]*tr.n))
                    for p in (CACHE/f"E{E:g}.npz", BACKUP/f"E{E:g}.npz"):
                        p.parent.mkdir(parents=True, exist_ok=True)
                        np.savez(p, **data)
                    rep.unit_done("Units", f"E{E:g}")
                    print(f"tracers E{E:g}: {done_t[f'E{E:g}']:.1f} s, {nst[i]} steps x {tr.n}", flush=True)
            check()
        band.write_json(CACHE/"probs.json", dict(probs=probs, seconds=done_t, wall=monotonic()-t0),
                        BACKUP/"probs.json")
    except InterruptedError:
        rep.close(state="paused", message="tracers restart from the first unfinished energy")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message="three energies")
    print(f"done: tracers in {monotonic()-t0:.1f} s", flush=True)
    return 0


# ---------------------------------------------------------------- fit (CPU)

class Model:
    """Frozen-energy jump generator with killing on C- (one uniform rate or two halves), survival by
    symmetrised eigen-decomposition per (shell, radial bin)."""

    def __init__(self, tab, cells0, shells, nus):
        self.e, self.up, self.dn = band.shell_rates(tab)
        self.M = [np.array(sh["M"]) for sh in tab["shells"]]
        lo, hi = band.region_cells(self.e, .2435, .25)
        mid = band.region_cells(self.e, .24675, .25)[0]
        self.outer = np.zeros(len(self.e)-1, bool)
        self.outer[lo:mid] = True
        self.inner = np.zeros(len(self.e)-1, bool)
        self.inner[mid:hi] = True
        self.cells0, self.shells, self.nus = cells0, shells, nus
        # radial bins inside each shell by nu quantiles
        self.groups = []
        for sh in range(band.SHELLS):
            idx = np.nonzero(shells == sh)[0]
            if not len(idx):
                continue
            q = np.quantile(nus[idx], np.linspace(0, 1, 7))
            b = np.clip(np.searchsorted(q, nus[idx], side="right")-1, 0, 5)
            for k in range(6):
                sel = idx[b == k]
                if len(sel):
                    self.groups.append((sh, float(nus[sel].mean()), sel))
        self.Q = []
        for sh in range(band.SHELLS):
            n = len(self.M[sh])
            Q = np.zeros((n, n))
            i = np.arange(n)
            Q[i[:-1], i[:-1]+1] = self.up[sh, :-1]
            Q[i[1:], i[1:]-1] = self.dn[sh, 1:]
            Q[i, i] = -(self.up[sh]+self.dn[sh])
            self.Q.append(Q)

    def survival(self, k_out, k_in, times_s):
        """S[start, time] for kill rates (s^-1) on the outer and inner halves of C-."""
        out = np.empty((len(self.cells0), len(times_s)))
        kill = k_out*self.outer+k_in*self.inner
        for sh, nu, sel in self.groups:
            d = np.sqrt(self.M[sh])
            A = nu*self.Q[sh]-np.diag(kill)
            As = (d[:, None]*A)/d[None, :]
            As = (As+As.T)/2
            lam, V = np.linalg.eigh(As)
            proj = V.T @ d                                   # V^T D^1/2 1
            rows = V[self.cells0[sel]]/d[self.cells0[sel], None]
            ex = np.exp(np.clip(lam[None, :]*np.asarray(times_s)[:, None], -700, 50))   # (times, modes)
            out[sel] = (rows*proj[None, :]) @ ex.T
        return np.clip(out, 0., 1.)


def loglik(S, binidx, cens):
    """Grouped exit-time likelihood: S at the bin edges (starts, edges incl. 0 and the horizon)."""
    n = len(binidx)
    p = np.where(cens, S[:, -1], S[np.arange(n), np.maximum(binidx-1, 0)]-S[np.arange(n), np.minimum(binidx, S.shape[1]-1)])
    return float(np.sum(np.log(np.maximum(p, 1e-300))))


def fit_energy(E, tab, report=print):
    from scipy.optimize import minimize
    z = np.load(CACHE/f"E{E:g}.npz", allow_pickle=False)
    labels = z["labels"]
    lab2 = np.repeat(labels, 2)
    ev, lam0, st0 = z["ev"], z["lam0"], z["start"]
    nu = float(z["nu_pk"])
    r0 = np.hypot(st0[:, 1], st0[:, 2])
    nus = nu*np.clip(1-(r0/band.A_PLASMA)**4, 0., None)
    nus = np.maximum(nus, 1e-9)
    e = np.array(tab["edges"])
    cells0 = np.clip(np.searchsorted(e, lam0, side="right")-1, 0, len(e)-2)
    xr = (r0/band.A_PLASMA)**2
    shells = np.clip(np.searchsorted(band.shell_x(band.SHELLS), xr, side="right")-1, 0, band.SHELLS-1)
    edges = bin_edges_ms(E)*1e-3
    T = ev[:, 1]
    lost = (T >= 0) & (T <= edges[-1])
    binidx = np.where(lost, np.clip(np.searchsorted(edges, T, side="left"), 1, len(edges)-1), len(edges))
    cens = ~lost
    pair = np.arange(len(T))//2
    is_fit = np.array([not lb.startswith("phys") for lb in lab2])
    even = (pair % 2 == 0)
    model = Model(tab, cells0, shells, nus)
    pockets = np.zeros(len(T), bool)                   # physical births only (other classes are connected)

    def nll(theta, sel, two):
        ko, ki = (np.exp(theta[0]), np.exp(theta[1])) if two else (np.exp(theta[0]),)*2
        Sm = model.survival(ko, ki, edges)
        return -loglik(Sm[sel], binidx[sel], cens[sel])

    def fit(sel, two, x0=None):
        x0 = x0 if x0 is not None else (np.log([1000., 1000.]) if two else np.log([1000.]))
        r = minimize(nll, x0, args=(sel, two), method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-6,
                                                                                    maxiter=400))
        return np.exp(r.x), r.fun
    sel_fit = is_fit & even
    k1, f1 = fit(sel_fit, False)
    k2, f2 = fit(sel_fit, True)
    # jackknife over 16 groups of start pairs
    grp = (pair//2) % 16
    jk1, jk2 = [], []
    for g in range(16):
        s_ = sel_fit & (grp != g)
        jk1.append(fit(s_, False, np.log(k1))[0][0])
        jk2.append(fit(s_, True, np.log(k2))[0])
    jk1, jk2 = np.array(jk1), np.array(jk2)
    se1 = float(math.sqrt(15/16*np.sum((jk1-jk1.mean())**2)))
    se2 = np.sqrt(15/16*np.sum((jk2-jk2.mean(0))**2, 0))
    # goodness of fit on held-out odd pairs, per class
    Sm1 = model.survival(k1[0], k1[0], edges)
    Sm2 = model.survival(k2[0], k2[1], edges)
    gof, ok = {}, True
    for name, *_ in CLASSES:
        sel = (lab2 == name) & ~even
        rows = []
        for j, t in enumerate(edges[1:], start=1):
            data = float((lost[sel] & (T[sel] <= t)).mean())
            m1 = float(1-Sm1[sel, j].mean())
            m2 = float(1-Sm2[sel, j].mean())
            se = math.sqrt(max(data*(1-data), 1e-4)/sel.sum()*2)     # pairs counted once
            good = abs(data-m1) <= max(3*se, .05)
            ok &= good
            rows.append(dict(t_ms=float(t*1e3), data=data, model_one_rate=m1, model_two_rates=m2, se=se, passed=good))
        gof[name] = rows
    # physical births: weighted wall loss by the horizon (and by 1 ms scaled), data against the model
    probs = json.loads((CACHE/"probs.json").read_bytes())["probs"]
    isp = np.array([lb.startswith("phys") for lb in lab2])
    beta0 = band.g2.metric(st0[isp, 0], st0[isp, 1], st0[isp, 2])["beta"]
    pockets[isp] = lam0[isp] > 1/band.birth_access(st0[isp, 0], st0[isp, 1], st0[isp, 2], beta0)
    phys = {}
    for j, t in enumerate(edges[1:], start=1):
        dat, mod, var = 0., 0., 0.
        for st_name, p in probs.items():
            sel = lab2 == f"phys_{st_name}"
            if not sel.any():
                continue
            d = (lost[sel] & (T[sel] <= t)).mean()
            dat += p*d
            mod += p*np.where(pockets[sel], 1., 1-Sm1[sel, j]).mean()
            var += p*p*max(d*(1-d), 1e-4)/sel.sum()*2
        phys[f"{t*1e3:g}"] = dict(data=dat, model_one_rate=mod, se=math.sqrt(var),
                                  passed=bool(abs(dat-mod) <= max(3*math.sqrt(var), .003)))
    phys_pockets = dict(fraction_of_phys_rows=float(pockets[isp].mean()),
                        lost_by_horizon=float(lost[pockets].mean()) if pockets.any() else None)
    res = dict(E_keV=E, nu_pk_s=nu, windows_ms=(edges*1e3).tolist(), one_rate=dict(kappa_s=float(k1[0]), se=se1, nll=f1),
               two_rates=dict(kappa_outer_s=float(k2[0]), kappa_inner_s=float(k2[1]), se=se2.tolist(), nll=f2),
               gof=gof, gof_passed=bool(ok), physical=phys, physical_pockets=phys_pockets,
               lost_fraction_by_class={name: float(lost[lab2 == name].mean()) for name, *_ in CLASSES},
               starts=int(len(T)))
    report(f"E {E:g}: kappa {k1[0]:.1f} +- {se1:.1f} s^-1, two rates {k2[0]:.1f} / {k2[1]:.1f}, gof {ok}")
    return res


def run_fit():
    t0 = monotonic()
    tab = band.load_tables()["tables"]["1"]
    keys = [f"fit_E{E:g}" for E in ENERGIES]
    pause, rep, check = band.reporter("t307_fit", keys, gpu=False)
    if pause.requested():
        return 3
    rows = {}
    try:
        for E in ENERGIES:
            check()
            p = CACHE/f"fit_E{E:g}.json"
            if p.exists():
                rows[f"{E:g}"] = json.loads(p.read_bytes())
                rep.unit_done("Units", f"fit_E{E:g}", already=True)
                continue
            rep.unit_started("Units", f"fit_E{E:g}")
            rows[f"{E:g}"] = fit_energy(E, tab)
            band.write_json(p, rows[f"{E:g}"], BACKUP/p.name)
            rep.unit_done("Units", f"fit_E{E:g}")
    except InterruptedError:
        rep.close(state="paused", message="resume at the first unfitted energy")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message="three energies fitted")
    E = np.array(ENERGIES)
    k = np.array([rows[f"{x:g}"]["one_rate"]["kappa_s"] for x in ENERGIES])
    se = np.array([rows[f"{x:g}"]["one_rate"]["se"] for x in ENERGIES])
    laws = {}
    for name, kk in (("central", k), ("low", np.maximum(k-2*se, 1e-3*k)), ("high", k+2*se)):
        A = np.column_stack([np.ones(3), np.log(E/3500.)])
        c, *_ = np.linalg.lstsq(A, np.log(kk), rcond=None)
        laws[name] = dict(k0_s=float(math.exp(c[0])), gamma=float(c[1]),
                          residual_log=(np.log(kk)-A @ c).tolist())
    out = dict(energies=list(ENERGIES), fits=rows, laws=laws, seconds=monotonic()-t0,
               gof_passed=all(r["gof_passed"] for r in rows.values()))
    band.write_json(FIT, out, BACKUP/"fit.json")
    print(json.dumps(dict(laws=laws, gof=out["gof_passed"])), flush=True)
    return 0


# ---------------------------------------------------------------- calibrated production (GPU)

def cal_masks():
    return [dict(name="closed", kind=0, reg=0, hz=0, scale=0., pocket=False),
            dict(name="pockets", kind=0, reg=0, hz=0, scale=0., pocket=True),
            dict(name="cal_central", kind=2, reg=1, hz=0, scale=1., pocket=True),
            dict(name="cal_low", kind=2, reg=1, hz=1, scale=1., pocket=True),
            dict(name="cal_high", kind=2, reg=1, hz=2, scale=1., pocket=True),
            dict(name="black_Cminus", kind=1, reg=1, hz=0, scale=0., pocket=True)]


def cal_keys():
    return [f"cal/{te:g}/1024/{b}" for b in range(band.BATCHES) for te in band.TE_KEV]


def run_prod():
    import warp as wp
    from t271_paths import verify_rng
    fit = json.loads(FIT.read_bytes())
    laws = fit["laws"]
    haz = tuple((nm, 1, laws[nm]["gamma"]) for nm in ("central", "low", "high"))
    k0 = [laws[nm]["k0_s"] for nm in ("central", "low", "high")]
    masks = cal_masks()
    ident = digest((HERE.read_text(encoding="utf-8")+band.compute_identity()+json.dumps(laws, sort_keys=True)).encode())
    todo = cal_keys()
    pause, rep, check = band.reporter("t307_cal_prod", todo)
    if pause.requested():
        return 3
    wp.init()
    verify_rng("cuda:0")
    tab = band.load_tables()["tables"]["1"]
    edges, up, dn = band.shell_rates(tab)
    t0 = monotonic()
    try:
        for key in todo:
            check()
            p = CACHE/"units"/(key.replace("/", "_")+".json")
            if p.exists() and json.loads(p.read_bytes())["identity"] == ident:
                rep.unit_done("Units", key, already=True)
                continue
            rep.unit_started("Units", key)
            _, te, rate, b = key.split("/")
            te, rate, b = float(te), int(rate), int(b)
            B = band.births(b, band.BATCH, edges)
            st0, side0 = band.prompt_status(B, edges, masks=masks)
            t = monotonic()
            out = band.run_paths(B["U0"], st0, side0, B["cell"], B["shell"], B["tstar"], B["thr"], B["wait_u"], up,
                                 dn, edges, te, band.stream("speed", b), band.stream("jump", b), rate, check,
                                 masks=masks, haz=haz, kappa0=k0)
            sec = monotonic()-t
            v = band.summarise(B, out, rate, masks=masks)
            v.update(key=key, te_keV=te, rate=rate, batch=b, gpu_seconds=sec, laws=laws)
            data = encode(json.loads(json.dumps(dict(key=key, identity=ident, values=v), default=float)))
            commit(p, data)
            commit(BACKUP/"units"/p.name, data)
            rep.unit_done("Units", key)
            print(f"unit {key}: {sec:.1f} s", flush=True)
    except InterruptedError:
        rep.close(state="paused", message="resume at the first unfinished unit")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message=f"{len(todo)} units")
    print(f"done: {len(todo)} units in {monotonic()-t0:.1f} s", flush=True)
    return 0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("tracers", "fit", "prod"))
    mode = parser.parse_args().mode
    return dict(tracers=run_tracers, fit=run_fit, prod=run_prod)[mode]()


if __name__ == "__main__":
    raise SystemExit(main())
