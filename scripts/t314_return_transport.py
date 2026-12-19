"""T-314. Do locally closed returns still throw thermal ions out under rotation? (notes/t310_options.md section 6.1)

A kinematic screen of the T-312 circuit (two 150 m legs at 3 T, three 12 T pi-turns per end, 16 m log-B ramps):
the round vacuum tube has no stabiliser yet (notes/t315_return_stability.md), so a fail parks the geometry and a pass
earns no design credit.

Kernel: the sealed T-293 guiding-centre kernel (scripts/t293_orbits.py), read as text and compiled as its own Warp
module with these replacements (as T-309 did for its potentials; the sealed file is untouched):
  - the T-292 geometry module is replaced by a shim with T-312's axis, geometry and metric and B_L = 3 T (field
    model, birth weights g3 n through pool(), Larmor radii, magnetic moment, orbit envelope);
  - n_pk = 5.939e19 (T-312: 3 GW at the new volume), which sets the pitch-scattering rate (profile 1 - x^4);
  - the wall: a/sqrt(b(s)) + 0.5 m (T-312's physical wall), evaluated at both step endpoints, the event time from the
    linear interpolant of (envelope - wall) and (centre - wall); a = 1.644 m is passed where T-293 passed 1 m;
  - the pitch band from the measured local |B| maxima of the two connectors over the plasma cross-section, and the
    strata B and D .031 wide either side of it as in T-293; strata allocation halved (1,024 starts, 2,048 paths);
  - for the shear case, T-309's r4 potential blocks (Phi = -E_eq a x^4/2).
The wall block sits behind a compile-time constant; the same patched source built on the old T-292 axis (old mode)
must reproduce the archived T-306 unit E60_0.1_T bit for bit.

Region tags (0 legs, 1 and 2 connectors), kind tags and connector lengths come from t312_return_geometry.table().
Launch: Maxwellian speeds (T-309: 18 quantile bins, Latin hypercube, E/T ~ Gamma(3/2), one tracer per bin with
nu = b_perp(u)/u^2 (n_pk/5e19)/tau0 at the bin's median speed); the launch speed is the local kinetic energy and the
pitch is isotropic at the launch point (lambda from the local |B|). Step 0.10 m (fine noise grid 0.05 m, so the
0.05 m twins share noise); deciding rows repeated at 0.05 m on identical starts.

Cases (E_a = edge field of a rigid-rotation linear profile, E_a > 0 outward): 0; +-10 (5 ms); +-20 (20 ms); the
largest signed one-circuit response between 40 and 120 kV/m from T-312's table (20 ms) with the opposite sign as a
5 ms control; then r4 at |E_eq| = 150 kV/m with the sign of the +-20 pair that has the smaller worst-species 5 ms
scale (20 ms).

Streams: T-293 Philox cases 50-59 (2,935,000-2,935,999); numpy seeds 2,937,000-2,937,099.
Modes (Rule W launcher): plan (CPU: band, response peak) | timing (GPU: gates, E0 timing, projection) |
all (GPU: everything, cached groups skipped). Scoring: scripts/t314_score.py (CPU).
"""
import argparse
import json
import linecache
import math
import sys
import types
from pathlib import Path
from time import monotonic

import numpy as np

SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
from c17_batches import ROOT, MIRROR, digest, encode  # noqa: E402
import t292_geometry as g2o  # noqa: E402
import t312_return_geometry as g12  # noqa: E402

HERE = Path(__file__).resolve()
CACHE = ROOT/"logs/t314"
BACKUP = MIRROR/"t314"
PLAN = CACHE/"plan.json"
T312 = ROOT/"findings/t312_return_geometry.json"

A = g12.A_PL                    # 1.644 m
BL = g12.B_L                    # 3 T
WGAP = g12.WALL_GAP             # 0.5 m
STRATUM_W = .031                # width of strata B and D (as T-293)
ALLOC = {"control": 128, "A_passing": 128, "B_near_passing": 192, "C_band": 256, "D_near_trapped": 192, "E_deep": 128}
CASE0 = 50                      # Philox 2,935,000-2,935,999
SEED_OFF = 7000                 # numpy seeds STREAM0 + 7000 = 2,937,000-2,937,099
SPECIES = ("D", "T")
L_PROD, L_FINE, X_STEP = .10, .05, 1.25
CAP_S = 30*60.
E_SHEAR = 1.5e5


def n_pk():
    return float(json.loads(T312.read_text())["normalisation"]["n_pk"])


# ---------------------------------------------------------------- patched kernel modules

_IMPORT_OLD = "import t292_geometry as g2  # noqa: E402\n"
_NPK_OLD = "N_PK = 2.44e20               # section 2.3\n"
_WALL_OLD = "WALL = 1.0\n"
_LAM_OLD = "LAM_LO, LAM_HI = .2435, .2565   # pitch-parameter band containing every |B| maximum of the connectors (T-292)\n"
_STRATA_OLD = ('STRATA = (("A_passing", 0., .2125), ("B_near_passing", .2125, LAM_LO), ("C_band", LAM_LO, LAM_HI),\n'
               '          ("D_near_trapped", LAM_HI, .2875), ("E_deep", .2875, 2.))\n')
_ALLOC_OLD = ('ALLOC = {"control": 256, "A_passing": 256, "B_near_passing": 384, "C_band": 512, "D_near_trapped": 384, '
              '"E_deep": 256}\n')
_CONST_ANCHOR = "vec8d = wp.types.vector(length=8, dtype=wp.float64)\n"
_WALLEV_OLD = """        if ev[i, 1] < zero and envn >= wall:
            ev[i, 1] = t+dt*(wall-env)/(envn-env)
        if xan >= wall:
            ev[i, 2] = t+dt*(wall-xa)/(xan-xa)
            status[i] = 1
"""
_WALLEV_NEW = """        if LOCAL_WALL == 0:
            if ev[i, 1] < zero and envn >= wall:
                ev[i, 1] = t+dt*(wall-env)/(envn-env)
            if xan >= wall:
                ev[i, 2] = t+dt*(wall-xa)/(xan-xa)
                status[i] = 1
        else:
            aw0 = axis8(tv, td, n, ds, total, s)
            aw1 = axis8(tv, td, n, ds, total, yn[0])
            w0 = wall/wp.sqrt(aw0[0])+WGAP
            w1 = wall/wp.sqrt(aw1[0])+WGAP
            if ev[i, 1] < zero and envn >= w1:
                ev[i, 1] = t+dt*(w0-env)/((envn-w1)-(env-w0))
            if xan >= w1:
                ev[i, 2] = t+dt*(w0-xa)/((xan-w1)-(xa-w0))
                status[i] = 1
"""


BLOCK_DIM = 32                  # one warp per block: each bin's few hundred paths spread over several SMs (FP64 bound)
_LAUNCH_OLD = ("        tr.stream, tr.fac, tr.steps, k], device=tr.dev)\n",
               "                self.stream, self.fac, self.steps, k], device=self.dev)\n")
_LAUNCH_NEW = ("        tr.stream, tr.fac, tr.steps, k], device=tr.dev, block_dim=BLOCK_DIM)\n",
               "                self.stream, self.fac, self.steps, k], device=self.dev, block_dim=BLOCK_DIM)\n")


def shim():
    """T-292's namespace with T-312's axis, geometry, metric and B_L = 3 T."""
    if "t314_g2shim" in sys.modules:
        return sys.modules["t314_g2shim"]
    mod = types.ModuleType("t314_g2shim")
    mod.__dict__.update({k: v for k, v in vars(g2o).items() if not k.startswith("__")})
    mod.BL = BL
    mod.geometry = g12.geometry
    mod.metric = g12.metric
    mod.axis = g12.axis
    mod.locate = g12.locate
    mod.position = g12.position
    sys.modules["t314_g2shim"] = mod
    return mod


def patched_source(mode, shape, band=None):
    import t309_resonance as t9
    src = (SCRIPTS/"t293_orbits.py").read_text(encoding="utf-8")
    consts = (f"LOCAL_WALL = wp.constant({1 if mode == 'new' else 0})\n"
              f"WGAP = wp.constant(wp.float64({WGAP!r}))\nBLOCK_DIM = {BLOCK_DIM}\n")
    reps = [(_WALLEV_OLD, _WALLEV_NEW), (_CONST_ANCHOR, _CONST_ANCHOR+consts)]+list(zip(_LAUNCH_OLD, _LAUNCH_NEW))
    if mode == "new":
        lo, hi = band
        reps += [(_IMPORT_OLD, "import t314_g2shim as g2  # noqa: E402\n"),
                 (_NPK_OLD, f"N_PK = {n_pk()!r}\n"), (_WALL_OLD, f"WALL = {A!r}\n"),
                 (_LAM_OLD, f"LAM_LO, LAM_HI = {lo!r}, {hi!r}\n"),
                 (_STRATA_OLD, f'STRATA = (("A_passing", 0., {lo-STRATUM_W!r}), ("B_near_passing", {lo-STRATUM_W!r}, '
                               f'LAM_LO), ("C_band", LAM_LO, LAM_HI),\n          ("D_near_trapped", LAM_HI, '
                               f'{hi+STRATUM_W!r}), ("E_deep", {hi+STRATUM_W!r}, 2.))\n'),
                 (_ALLOC_OLD, f"ALLOC = {ALLOC!r}\n")]
    if shape == "r4":
        dev_phi, dp = t9._NEW["r4"]
        reps += [(t9._DEV_PHI_OLD, dev_phi), (t9._DP_OLD, dp), (t9._HOST_OLD, "        return PHI_HOST(r, E, a)\n")]
    elif shape != "linear":
        raise ValueError(shape)
    for old, new in reps:
        if src.count(old) != 1:
            raise ValueError(f"patch anchor not unique: {old[:50]!r}")
        src = src.replace(old, new)
    return src


_MODULES = {}


def kernel_module(mode, shape="linear", band=None, merged=False):
    """merged: T-323's per-particle rewrite of the push kernel (dt, nu, stream, step limit per particle)."""
    key = (mode, shape, merged)
    if key not in _MODULES:
        import t309_resonance as t9
        if mode == "new":
            shim()
        src = patched_source(mode, shape, band)
        if merged:
            import t323_tracer as t23
            src = t23.per_particle(src)
        name = f"t314_kernel_{mode}_{shape}"+("_pp" if merged else "")
        CACHE.mkdir(parents=True, exist_ok=True)
        fname = CACHE/f"{name}.py"
        fname.write_text(src, encoding="utf-8")
        linecache.cache[str(fname)] = (len(src), None, src.splitlines(True), str(fname))
        mod = types.ModuleType(name)
        mod.__file__ = str(fname)
        mod.PHI_HOST = lambda r, E, a, _s=shape: t9.phi_host(_s, r, E, a)
        sys.modules[name] = mod
        exec(compile(src, str(fname), "exec"), mod.__dict__)
        _MODULES[key] = (mod, digest(src.encode()))
    return _MODULES[key][0]


# ---------------------------------------------------------------- host: band, response peak, pools

def band_edges(nr=12, nth=24, ds=.05):
    """Pitch band from the local |B| maxima of each connector along every field line (X fixed, leg-referred)
    over the plasma cross-section: lambda in [1/max, 1/min] of the per-line, per-connector maxima of |B|/B_L."""
    g = g12.geometry()
    tags = {1: ("ramp1_up", "B1_arc0", "B1_arc1", "B1_arc2", "ramp2_dn")}
    tags[2] = tuple(sg["name"] for sg in g["segs"] if sg["kind"] != "leg" and sg["name"] not in tags[1])
    rr = np.r_[0., A*np.sqrt((np.arange(nr)+.5)/nr), A]
    lines = [(0., 0.)]+[(r*math.cos(t), r*math.sin(t)) for r in rr[1:] for t in 2*np.pi*np.arange(nth)/nth]
    X = np.array(lines)
    out, per = {}, {}
    for c, names in tags.items():
        S = []
        for sg in g["segs"]:
            if sg["name"] in names:
                k = max(2, int(math.ceil(sg["L"]/ds)))
                S.append(sg["s0"]+sg["L"]*(np.arange(k)+.5)/k)
        S = np.concatenate(S)
        mx = np.empty(len(X))
        for i0 in range(0, len(X), 16):
            xs = X[i0:i0+16]
            beta = g12.metric(np.repeat(S[None, :], len(xs), 0).ravel(), np.repeat(xs[:, 0], len(S)),
                              np.repeat(xs[:, 1], len(S)))["beta"].reshape(len(xs), len(S))
            mx[i0:i0+16] = beta.max(1)
        per[c] = mx
        out[f"connector{c}"] = dict(beta_max_max=float(mx.max()), beta_max_min=float(mx.min()),
                                    beta_max_axis=float(mx[0]), n_s=int(len(S)))
    allmax = np.concatenate([per[1], per[2]])
    lo, hi = 1/allmax.max(), 1/allmax.min()
    return dict(lam_lo=float(lo), lam_hi=float(hi), p_lo=float(4*lo), p_hi=float(4*hi), lines=len(X), **out)


def response_peak(lo=40., hi=120.):
    """Largest abs one-circuit response (both connectors) over species, directions and pitches, at fields of either
    sign with lo <= abs(E) <= hi, from T-312's table (2 kV/m grid)."""
    doc = json.loads(T312.read_text())["response"]
    E = np.array(doc["E_grid_kVm"])
    sel = (np.abs(E) >= lo-1e-9) & (np.abs(E) <= hi+1e-9)
    best = (-1., None, None)
    for key, row in doc["table"].items():
        R = np.array(row["both"])
        mag = np.hypot(R[:, 0], R[:, 1])
        i = int(np.argmax(np.where(sel, mag, -1.)))
        if mag[i] > best[0]:
            best = (float(mag[i]), float(E[i]), key)
    by_sign = {}
    for sgn in (1., -1.):
        b = (-1., None, None)
        for key, row in doc["table"].items():
            R = np.array(row["both"])
            mag = np.hypot(R[:, 0], R[:, 1])
            msk = sel & (np.sign(E) == sgn)
            i = int(np.argmax(np.where(msk, mag, -1.)))
            if mag[i] > b[0]:
                b = (float(mag[i]), float(E[i]), key)
        by_sign["+" if sgn > 0 else "-"] = dict(abs_R=b[0], E_kVm=b[1], line=b[2])
    return dict(abs_R=best[0], E_kVm=best[1], line=best[2], by_sign=by_sign, window_kVm=[lo, hi])


def nu_of_u(sp, u):
    import t309_resonance as t9
    import t293_orbits as m
    return float(t9.nu_of_u(sp, u))*n_pk()/m.N_PK


def bins_for(sp, q, eT, L0):
    """T-309's 18 quantile bins; step L0 (fixed length) at every speed; fine noise grid L_FINE."""
    import t309_resonance as t9
    from scipy.special import gammaincinv
    out = []
    for b in range(len(t9.Q_EDGES)-1):
        lo, hi = t9.Q_EDGES[b], t9.Q_EDGES[b+1]
        k = np.nonzero((q >= lo) & (q < hi))[0]
        if not len(k):
            continue
        u = math.sqrt(gammaincinv(1.5, .5*(lo+hi)))
        out.append(dict(bin=b, starts=k, u=u, nu=nu_of_u(sp, u), dt_m=L0, fine_m=L_FINE))
    return out


def pools(mod):
    import t293_orbits as m
    import t309_resonance as t9
    out = {}
    for j, sp in enumerate(SPECIES):
        P = mod.pool(sp, A, m.POOL_N, m.STREAM0+SEED_OFF+j)
        probs, S, labels = mod.stratify(P, dict(mod.ALLOC), m.STREAM0+SEED_OFF+10+j)
        q, eT = t9.energies(len(S), m.STREAM0+SEED_OFF+20+j)
        out[sp] = dict(probs=probs, labels=labels, q=q, eT=eT, S=S,
                       pool_lam_quantiles=np.quantile(P[:, 4], [.01, .1, .5, .9, .99]).tolist())
    return out


def plan():
    t0 = monotonic()
    band = band_edges()
    peak = response_peak()
    doc = dict(band=band, response_peak=peak, n_pk=n_pk(), a_m=A, B_L=BL, wall_gap_m=WGAP)
    doc["seconds"] = monotonic()-t0
    write_json(PLAN, doc, BACKUP/"plan.json")
    print(json.dumps(doc, default=float), flush=True)
    return 0


def write_json(path, value, mirror):
    data = encode(json.loads(json.dumps(value, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))))
    for p in (path, mirror):
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(data)
    if digest(mirror.read_bytes()) != digest(data):
        raise ValueError("mirror readback")


# ---------------------------------------------------------------- runner (T-309's, with the module passed in)

def build_unit(u, fig, mod, S):
    sp0 = mod.species(u["sp"])
    trs = []
    for bi, b in enumerate(u["bins"]):
        k = b["starts"]
        if u.get("maxwell", True):
            rows = mod.paired_states(fig, dict(sp0, v=np.sqrt(u["eT"][k])*sp0["v"]), S[k])
        else:
            rows = mod.paired_states(fig, sp0, S[k])
        sp = dict(sp0, v=b["u"]*sp0["v"], nu_pk=b["nu"])
        stream = mod.stream_of(u["case"], u["spi0"]+bi//10, bi % 10)
        tr = mod.Tracer(fig, sp, rows, A if u.get("a") is None else u["a"], Ea=u["field"], dt_m=b["dt_m"],
                        nu_on=True, nu_mode=0, stream=stream, fine_m=b["fine_m"], snap_t=u["snaps"])
        idx = np.empty(2*len(k), int)
        idx[0::2], idx[1::2] = 2*k, 2*k+1
        trs.append(dict(tr=tr, mod=mod, idx=idx, nst=int(math.ceil(u["t_end"]/tr.dt)), stream=stream))
    return trs


def run_units(units, check, on_done, clock, chunk=1024, spawn=None):
    """As T-309's runner; spawn(units, parts) may return further units after any round (added to the run)."""
    import warp as wp
    import t309_resonance as t9
    units = list(units)
    parts, streams, left, done = [], [], [], []

    def add(us):
        for u in us:
            ui = len(units)
            units.append(u)
            done.append(False)
            for p in build_unit(u, u["fig"], u["mod"], u["S"]):
                p["unit"] = ui
                parts.append(p)
                left.append(p["nst"])
                streams.append(wp.Stream("cuda:0"))
    first, units = units, []
    add(first)
    wp.synchronize_device("cuda:0")
    t_prev = monotonic()
    while not all(done):
        for i, p in enumerate(parts):
            if left[i]:
                k = min(chunk, left[i])
                with wp.ScopedStream(streams[i], sync_enter=False):
                    p["mod"].launch_chunk(p["tr"], k)
                left[i] -= k
        wp.synchronize_device("cuda:0")
        now = monotonic()
        clock.add(now-t_prev)
        for ui, u in enumerate(units):
            if not done[ui] and all(left[i] == 0 for i, p in enumerate(parts) if p["unit"] == ui):
                done[ui] = True
                mine = [p for p in parts if p["unit"] == ui]
                res = t9.assemble([(p, p["tr"].read()) for p in mine], 2*len(u["S"]))
                on_done(u, res)
        check()
        if spawn is not None:
            new = spawn(units, parts)
            if new:
                add(new)
                wp.synchronize_device("cuda:0")
        t_prev = monotonic()


def path_steps(u, mod):
    v = mod.species(u["sp"])["v"]
    return sum(math.ceil(u["t_end"]*b["u"]*v/b["dt_m"])*2*len(b["starts"]) for b in u["bins"])


# ---------------------------------------------------------------- summaries

GROUPS = dict(passing=("A_passing", "B_near_passing"), band=("C_band",), deep=("D_near_trapped", "E_deep"))


def rate_block(R, r0, snaps, t1, t2, w, grp, mask, lab, eTp):
    import t306_efield as t6
    i2 = snaps.index(t2)
    if t1 == 0.:
        d = R[:, i2]-r0
    else:
        d = R[:, i2]-R[:, snaps.index(t1)]
    x = d*d/(2*(t2-t1))
    D, se = t6.estimate(x, w, grp, mask)
    Dh, seh = t6.estimate(x, w*eTp, grp, mask)
    tot = np.sum((w*x)[mask])
    toth = np.sum((w*eTp*x)[mask])
    share = {g: float(np.sum((w*x)[mask & np.isin(lab, names)])/max(tot, 1e-300)) for g, names in GROUPS.items()}
    share_h = {g: float(np.sum((w*eTp*x)[mask & np.isin(lab, names)])/max(toth, 1e-300)) for g, names in GROUPS.items()}
    half = {}
    for h in (0, 1):
        mk = mask & (grp % 2 == h)
        sub = [np.sum((w*x)[mk & (grp == g)])/max(np.sum(w[mk & (grp == g)]), 1e-300) for g in range(h, 8, 2)]
        half[str(h)] = (float(np.sum((w*x)[mk])/max(np.sum(w[mk]), 1e-300)), float(np.std(sub, ddof=1)/2))
    agree = abs(half["0"][0]-half["1"][0]) <= 2*math.hypot(half["0"][1], half["1"][1])+1e-12
    return dict(t1=t1, t2=t2, D=D, se=se, lo95=D-1.96*se, hi95=D+1.96*se, D_heat=Dh, se_heat=seh,
                share=share, share_heat=share_h, tail=t6.tail(x, w, mask), split_half=half, split_half_agree=bool(agree))


def summarise(res, pool, snaps, t_end, mod=None, fig=None, shape="linear", field=0.):
    import t306_efield as t6
    labels, probs, eT = pool["labels"], pool["probs"], pool["eT"]
    out = t6.summarise(res, labels, probs, snaps)
    kk = res["kick"]
    nk = max(kk[:, 0].sum(), 1.)
    out["kicks"].update(mean_dr=float(kk[:, 1].sum()/nk), lag1_mean=float(kk[:, 3].sum()/nk),
                        per_particle_transits=float(kk[:, 0].mean()), mean_dX2=float(kk[:, 5].sum()/nk),
                        interrupted_mean_dr2=float(kk[:, 8].sum()/max(kk[:, 6].sum(), 1.)))
    lab, w, grp = t6.weights(labels, probs)
    allm = w > 0
    R, r0 = t6.radii(res)
    eTp = np.repeat(eT, 2)
    rates = {}
    rates["0-5ms"] = rate_block(R, r0, snaps, 0., 5e-3, w, grp, allm, lab, eTp)
    msd = []
    for k, tk in enumerate(snaps):
        d = R[:, k]-r0
        mm, se = t6.estimate(d*d/2, w, grp, allm)
        msd.append(dict(t=tk, half_msd=mm, se=se))
    out["half_msd"] = msd
    flags = {}
    if t_end >= 2e-2-1e-12:
        rates["5-10ms"] = rate_block(R, r0, snaps, 5e-3, 1e-2, w, grp, allm, lab, eTp)
        rates["10-20ms"] = rate_block(R, r0, snaps, 1e-2, 2e-2, w, grp, allm, lab, eTp)
        rates["0-20ms"] = rate_block(R, r0, snaps, 0., 2e-2, w, grp, allm, lab, eTp)
        a_, b_ = rates["5-10ms"], rates["10-20ms"]
        flags["rising"] = bool(b_["D"]-a_["D"] > 2*math.hypot(a_["se"], b_["se"]))
    flags["msd_drops"] = bool(any(msd[k+1]["half_msd"] < msd[k]["half_msd"]-2*math.hypot(msd[k]["se"], msd[k+1]["se"])
                                  for k in range(len(msd)-1)))
    mdr = [b for b in [t6.estimate((R[:, k]-r0)/tk, w, grp, allm) for k, tk in enumerate(snaps)]]
    flags["coherent_mean_drift"] = bool(abs(mdr[-1][0]) > 2*mdr[-1][1]+1e-12)
    out["mean_dr_dt"] = [dict(t=tk, v=v_, se=s_) for tk, (v_, s_) in zip(snaps, mdr)]
    out["rates"] = rates
    out["flags"] = flags
    wall_t = res["ev"][:, 1]
    hit = wall_t >= 0
    wt = {}
    for lo, hi in ((0., 5e-3), (5e-3, 1e-2), (1e-2, 2e-2)):
        if t_end >= hi-1e-12:
            k = hit & (wall_t >= lo) & (wall_t < hi)
            f, se = t6.estimate(k.astype(float), w, grp, allm)
            wt[f"{lo*1e3:g}-{hi*1e3:g}ms"] = dict(n=int(k.sum()), frac=f, se=se, per_ms=f/((hi-lo)*1e3),
                                                 per_ms_se=se/((hi-lo)*1e3))
    out["wall_envelope_windows"] = wt
    if "10-20ms" in wt:
        a_, b_ = wt["5-10ms"], wt["10-20ms"]
        flags["growing_wall_flux"] = bool(b_["per_ms"]-a_["per_ms"] > 2*math.hypot(a_["per_ms_se"], b_["per_ms_se"])
                                          and b_["n"] >= 3)
    out["status_counts"] = {str(s): int((res["status"] == s).sum()) for s in (0, 1, 2)}
    out["max_energy_drift"] = float(res["ev"][:, 6].max())
    if mod is not None and fig is not None:
        st, s0 = res["state"], res["start"]
        b1 = mod.field_host(fig, st[:, 0], st[:, 1], st[:, 2])[:, 1]
        b0 = mod.field_host(fig, s0[:, 0], s0[:, 1], s0[:, 2])[:, 1]
        K1 = .5*st[:, 3]**2+st[:, 4]*BL*b1
        K0 = .5*s0[:, 3]**2+s0[:, 4]*BL*b0
        dk = np.abs(K1/K0-1)
        out["kinetic_change"] = dict(mean=float(dk.mean()), p90=float(np.quantile(dk, .9)), max=float(dk.max()),
                                     frac_over_0p2=float((dk > .2).mean()))
    return out


def arrays(res):
    import t306_efield as t6
    return t6.arrays(res)


# ---------------------------------------------------------------- gates

def gate_regression(check, clock, merged_block=None):
    """T-306 unit E60_0.1_T through the patched source in old mode (T-292 axis, constant 1 m wall branch);
    merged_block: through T-323's merged per-particle path at that block size instead of the binned runner."""
    import t293_orbits as m
    import t306_efield as t6
    mod = kernel_module("old")
    ref = dict(np.load(t6.CACHE/"units"/"E60_0.1_T.npz"))
    a = float(json.loads((ROOT/"findings/t292_geometry.json").read_text())["plasma"]["a_m"])
    fig = mod.fig8_table()
    P = mod.pool("T", a, m.POOL_N, t6.SEED0+1)
    _, S, _ = mod.stratify(P, dict(mod.ALLOC), t6.SEED0+11)
    sp = mod.species("T")
    u = dict(key="regression", sp="T", field=6e4, case=t6.CASE0+1, spi0=1, t_end=5e-3, a=a, maxwell=False,
             snaps=t6.snaps_for("T", 5e-3), eT=np.ones(len(S)), fig=fig, mod=mod, S=S,
             bins=[dict(bin=0, starts=np.arange(len(S)), u=1., nu=sp["nu_pk"], dt_m=.10, fine_m=.05)])
    got = {}
    if merged_block is None:
        run_units([u], check, lambda uu, res: got.setdefault("r", res), clock)
    else:
        import t323_tracer as t23
        t23.run_merged([u], lambda uu: build_unit(uu, fig, mod, S), kernel_module("old", merged=True), check,
                       lambda uu, res: got.setdefault("r", res), clock, block_dim=merged_block)
    new = t6.arrays(got["r"])
    same = {k: bool(np.array_equal(new[k], ref[k], equal_nan=True)) for k in ref}
    return dict(unit="T-306 E60_0.1_T", arrays_identical=same, passed=all(same.values()), n=int(len(new["r0"])),
                layout="binned" if merged_block is None else f"merged (T-323), block {merged_block}")


def gate_kinematics(mod, mod_r4, fig):
    """At 3 T: uniform tube, T-293's analytic arc kicks at b = 4, straight-tube E x B rotation (linear and r4),
    time reversal and an energy / mu monitor on the new circuit."""
    out = {}
    D = mod.species("D")
    tub = mod.synthetic_table(100., 1., [])
    rows = mod.state(tub, D, 10., .2, .1, .7)
    tr = mod.Tracer(tub, D, rows, dt_m=.05, nu_on=False, a=A)
    tr.advance(2000)
    r = tr.read()
    dX = float(np.max(np.abs(r["state"][0, 1:3]-rows[0, 1:3])))
    out["uniform_tube"] = dict(dX=dX, dE=float(r["ev"][0, 6]), passed=bool(dX < 1e-12 and r["ev"][0, 6] < 1e-12))
    one = mod.synthetic_table(200., 4., [(40., 50., -.1)])
    pair = mod.synthetic_table(200., 4., [(40., 50., -.1), (100., 110., .1)])
    rows_k = []
    for ekev in (30., 3.):
        sp = dict(D)
        sp["v"] = D["v"]*math.sqrt(ekev/30.)
        sp["rho_L"] = sp["v"]/(sp["qm"]*BL)
        for p in (0., .5, .9):
            xi = math.sqrt(1-p)
            for X0 in (.005, .0025):
                res = {}
                for name, tab, s0, sg in (("single", one, 20., 1.), ("pair", pair, 20., 1.), ("reverse", one, 80., -1.)):
                    path = 100. if name == "pair" else 60.
                    rw = mod.state(tab, sp, s0, X0, 0., sg*xi)
                    trk = mod.Tracer(tab, sp, rw, dt_m=.05*math.sqrt(ekev/30.), fine_m=.05*math.sqrt(ekev/30.),
                                     nu_on=False, a=A)
                    trk.advance(int(path/(xi*.05*math.sqrt(ekev/30.)))+1)
                    st = trk.read()["state"][0]
                    res[name] = (st[1]-X0, st[2])
                pred = sp["rho_L"]*mod.H(p)*1./2.
                k = res["single"][1]
                rows_k.append(dict(E_keV=ekev, p=p, X0=X0, kick_X2=k, predicted=pred, rel_err=abs(abs(k)/pred-1),
                                   pair_sum_over_kick=abs(res["pair"][1])/abs(k),
                                   reverse_same_direction=bool(np.sign(res["reverse"][1]) == np.sign(k))))
    small = [q for q in rows_k if q["E_keV"] == 3. and q["X0"] == .0025]
    out["arc_kicks"] = dict(rows=rows_k, worst_rel_err_small=max(q["rel_err"] for q in small),
                            worst_pair_small=max(q["pair_sum_over_kick"] for q in small),
                            passed=bool(max(q["rel_err"] for q in small) < .005
                                        and max(q["pair_sum_over_kick"] for q in small) < .001
                                        and all(q["reverse_same_direction"] for q in rows_k)))
    import t309_resonance as t9
    rot = {}
    for shape, md in (("linear", mod), ("r4", mod_r4)):
        rs = np.array([.3, .8, 1.3])
        rw = md.state(tub, D, np.full(3, 10.), rs, np.zeros(3), np.full(3, .7))
        trr = md.Tracer(tub, D, rw, A, Ea=2e4, dt_m=.05, nu_on=False)
        nst = 200
        trr.advance(nst)
        rr = trr.read()
        ang = np.arctan2(rr["state"][:, 2], rr["state"][:, 1])
        Bf = BL*md.field_host(tub, np.full(3, 10.), rs, np.zeros(3))[:, 1]
        want = t9.er_host(shape, rs, 2e4, A)/(rs*Bf)*trr.dt*nst
        rel = np.abs(np.abs(ang)-want)/want
        dr = np.abs(np.hypot(rr["state"][:, 1], rr["state"][:, 2])-rs)
        rot[shape] = dict(rel_err=rel.tolist(), dr=dr.tolist(), energy=rr["ev"][:, 6].tolist(), sign=np.sign(ang).tolist(),
                          passed=bool(rel.max() < 1e-6 and dr.max() < 1e-9 and rr["ev"][:, 6].max() < 1e-10))
    rot["same_direction"] = rot["linear"]["sign"] == rot["r4"]["sign"]
    rot["passed"] = bool(rot["linear"]["passed"] and rot["r4"]["passed"] and rot["same_direction"])
    out["rotation"] = rot
    rows = mod.state(fig, D, 75., .3, .2, .6)
    tr = mod.Tracer(fig, D, rows, dt_m=.05, nu_on=False, a=A)
    tr.advance(4000)
    tr.dt = -tr.dt
    tr.advance(4000)
    back = tr.read()["state"][0]
    err = float(np.max(np.abs(back[:3]-rows[0, :3])))
    out["time_reversal"] = dict(position_error_m=err, passed=bool(err < 1e-6))
    S = np.array([[s, x1, x2] for s in np.linspace(0, g12.TOTAL, 64, endpoint=False) for x1, x2 in ((.4, 0.), (0., 1.2))])
    for name in ("D", "T"):
        sp = mod.species(name)
        rws = mod.state(fig, sp, S[:, 0], S[:, 1], S[:, 2], np.tile([.3, -.95], len(S)//2))
        trm = mod.Tracer(fig, sp, rws, A, Ea=2e4, dt_m=.10, fine_m=.05, nu_on=False)
        trm.advance(int(2e-3/trm.dt))
        q = trm.read()
        out[f"monitor_{name}"] = dict(max_energy_drift=float(q["ev"][:, 6].max()),
                                      mu_change=float(np.max(np.abs(q["state"][:, 4]/rws[:, 4]-1))),
                                      max_bpar_dev=float(q["ev"][:, 7].max()), bad=int((q["status"] == 2).sum()),
                                      bpar_steps_outside=int(q["cnt"][:, 7].sum()),
                                      wall=int((q["status"] == 1).sum()), n=int(len(rws)),
                                      note="recorded, not blocking: judged against the production units")
    col = mod.gate_collisions(A, report=lambda *_: None)
    out["lorentz"] = dict(col, passed=bool(all(col[k]["passed"] for k in ("legendre_decay", "isotropy", "narrow_escape"))))
    out["passed"] = bool(all(out[k]["passed"] for k in ("uniform_tube", "arc_kicks", "rotation", "time_reversal",
                                                        "lorentz")))
    return out


# ---------------------------------------------------------------- campaign

def case_list(peakE):
    E = abs(peakE)*1e3
    s = 1. if peakE > 0 else -1.
    return [dict(name="E0", field=0., t_end=5e-3, case=CASE0+0),
            dict(name="Ep10", field=1e4, t_end=5e-3, case=CASE0+1), dict(name="Em10", field=-1e4, t_end=5e-3, case=CASE0+2),
            dict(name="Ep20", field=2e4, t_end=2e-2, case=CASE0+3), dict(name="Em20", field=-2e4, t_end=2e-2, case=CASE0+4),
            dict(name="Epk", field=s*E, t_end=2e-2, case=CASE0+5), dict(name="Epk_ctrl", field=-s*E, t_end=5e-3,
                                                                          case=CASE0+6)]


def make_units(cases, P, mod, fig, L0=L_PROD, suffix=""):
    import t306_efield as t6
    out = []
    for c in cases:
        for j, sp in enumerate(SPECIES):
            out.append(dict(c, key=f"{c['name']}_{sp}{suffix}", sp=sp, spi0=4*j, eT=P[sp]["eT"], S=P[sp]["S"],
                            bins=bins_for(sp, P[sp]["q"], P[sp]["eT"], L0), snaps=t6.snaps_for(sp, c["t_end"]),
                            fig=fig, mod=c.get("mod", mod), dt_m=L0))
    return out



# trim order (section 6.1: finish the low fields and the shear case first)
TRIMS = ("Epk to 5 ms", "drop +-10 kV/m", "twins to 5 ms")


def plan_variant(level, cases, keep_pm10=False):
    """Case list and twin end time after the first `level` trims."""
    cs = [dict(c) for c in cases]
    twin_end = 2e-2
    if level >= 1:
        for c in cs:
            if c["name"] == "Epk":
                c["t_end"] = 5e-3
    if level >= 2 and not keep_pm10:
        cs = [c for c in cs if c["name"] not in ("Ep10", "Em10")]
    if level >= 3:
        twin_end = 5e-3
    return cs, twin_end


class CapReached(InterruptedError):
    pass


# Gates and E0 from commit 6608674 (job t314_all 00:24): accepted after the change to orchestration only (run_units
# gained an optional spawn hook, run() reordered its groups, CUDA_DEVICE_MAX_CONNECTIONS 32); kernel sources, gates,
# pools, bins and summaries are unchanged, so those results are what this version would compute.
LEGACY_IDENT = "f543ed3102652684468757b669a5ea27083fc4d42bf611a0d833eb19b5927204"
LEGACY_OK = ("group_regression", "group_kinematics", "group_E0", "E0_D", "E0_T")


def run(upto, spent_before=0., within_cap=False, layout="binned", block=64, thr_override=None, keep_pm10=False):
    """spent_before: active GPU seconds of earlier attempts of this test, charged against the cap. within_cap: when
    no trimmed plan fits the projection, run the fully trimmed order anyway and let the cap guard stop it."""
    import os
    os.environ.setdefault("CUDA_DEVICE_MAX_CONNECTIONS", "32")
    import warp as wp
    import t309_resonance as t9
    import t293_orbits as m
    import t306_efield as t6
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    if not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("D unavailable")
    pl = json.loads(PLAN.read_bytes())
    band = (pl["band"]["lam_lo"], pl["band"]["lam_hi"])
    wp.init()
    m.verify_rng("cuda:0")
    ident = digest(b"".join((SCRIPTS/f).read_bytes() for f in
                            ("t314_return_transport.py", "t293_orbits.py", "t309_resonance.py", "t306_efield.py",
                             "t312_return_geometry.py", "t292_geometry.py")+(("t323_tracer.py",) if layout == "merged"
                                                                             else ()))+PLAN.read_bytes())
    udir = CACHE/"units"
    udir.mkdir(parents=True, exist_ok=True)
    merged = layout == "merged"
    groups = ["regression", "kinematics", "E0"]+(["regression_merged", "decide", "shear", "rest"] if merged else
                                                 ["decide", "rest"])
    rep = RunReporter(title=f"t314_return_transport {upto}", kind="generic", uses_gpu=True,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"t314_return_transport_{upto}:{CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=groups if upto == "all" else groups[:3], weights_quality="prior")])

    live = {"clock": None}

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
        now = spent_before+spent[0]+partial()+(live["clock"].active if live["clock"] is not None else 0.)
        if now >= CAP_S:
            raise CapReached

    def cached(k):
        p = udir/f"{k}.json"
        if p.exists():
            row = json.loads(p.read_text())
            if row.get("identity") == ident or (k in LEGACY_OK and row.get("identity") == LEGACY_IDENT):
                return row
        return None

    def save(k, value, active, wall, arr=None):
        data = encode(json.loads(json.dumps(dict(identity=ident, seconds=active, wall_seconds=wall, value=value),
                                            default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))))
        for d in (udir, BACKUP/"units"):
            d.mkdir(parents=True, exist_ok=True)
            (d/f"{k}.json").write_bytes(data)
            if arr is not None:
                np.savez_compressed(d/f"{k}.npz", **arr)

    def partial(add=0.):
        p = udir/"partial_seconds.json"
        cur = json.loads(p.read_text()) if p.exists() else dict(identity=ident, seconds=0.)
        if cur.get("identity") != ident:
            cur = dict(identity=ident, seconds=0.)
        if add:
            cur["seconds"] += add
            p.write_text(json.dumps(cur))
        return cur["seconds"]

    spent = [0.]
    L = {}

    def dump(status):
        if "strata" not in L:
            return
        ss = L.get("shear_state") or {}
        log = dict(identity=ident, plan=pl, status=status, layout=layout,
                   **{k: v for k, v in L.items() if k != "shear_state"},
                   shear=dict(worst_0_5ms=ss.get("worst_0_5ms"), sign=ss.get("sign"),
                              field=(ss.get("sign") or 0.)*E_SHEAR, scales=ss.get("scales")),
                   active_seconds=spent[0], interrupted_seconds=partial(), spent_before_s=spent_before,
                   compile_s=compile_s[0], gpu_minutes=(spent_before+spent[0]+partial())/60)
        write_json(CACHE/"run_log.json", log, BACKUP/"run_log.json")

    def group(name, fn):
        check()
        got = cached(f"group_{name}")
        if got is not None:
            rep.unit_done("Units", name, already=True)
        else:
            rep.unit_started("Units", name)
            clock = t6.Clock()
            live["clock"] = clock
            try:
                val = fn(clock)
            except InterruptedError:
                live["clock"] = None
                partial(clock.active)
                raise
            live["clock"] = None
            save(f"group_{name}", val, clock.active, clock.wall)
            rep.unit_done("Units", name)
            got = dict(value=val, seconds=clock.active)
        spent[0] += got["seconds"]
        print(f"{name}: {got['seconds']:.1f} s active (total {spent[0]:.0f} s, plus {partial():.0f} s interrupted)",
              flush=True)
        return got["value"]

    def timed(fn):
        def inner(clock):
            t0 = monotonic()
            val = fn()
            clock.add(monotonic()-t0)
            return val
        return inner

    compile_s = [0.]
    try:
        t0 = monotonic()
        for key in (("old", "linear"), ("new", "linear"), ("new", "r4")):
            wp.load_module(kernel_module(key[0], key[1], band), device="cuda:0", block_dim=BLOCK_DIM)
            if merged:
                wp.load_module(kernel_module(key[0], key[1], band, merged=True), device="cuda:0", block_dim=block)
        compile_s[0] = monotonic()-t0
        print(f"modules loaded in {compile_s[0]:.1f} s (outside the GPU clock)", flush=True)
        reg = group("regression", lambda clock: gate_regression(check, clock))
        print("REGRESSION " + json.dumps(dict(passed=reg["passed"], arrays=reg["arrays_identical"])), flush=True)
        if not reg["passed"]:
            rep.close(state="failed", message="T-306 regression not bit for bit")
            return 1
        mod = kernel_module("new", "linear", band)
        mod_r4 = kernel_module("new", "r4", band)
        fig = g12.table()
        kin = group("kinematics", timed(lambda: gate_kinematics(mod, mod_r4, fig)))
        print("KINEMATICS " + json.dumps({k: v.get("passed") for k, v in kin.items() if isinstance(v, dict)}),
              flush=True)
        if not kin["passed"]:
            print(json.dumps(kin, default=float), flush=True)
            rep.close(state="failed", message="kinematic gate failed")
            return 1
        if merged:
            regm = group("regression_merged", lambda clock: gate_regression(check, clock, merged_block=block))
            print("REGRESSION_MERGED " + json.dumps(dict(passed=regm["passed"], arrays=regm["arrays_identical"])),
                  flush=True)
            if not regm["passed"]:
                rep.close(state="failed", message="T-306 regression through the merged path not bit for bit")
                return 1
        P = pools(mod)
        L.update(strata={sp: dict(probs=P[sp]["probs"], pool_lam_quantiles=P[sp]["pool_lam_quantiles"],
                                  mean_E_over_T=float(P[sp]["eT"].mean())) for sp in SPECIES},
                 nu_u1={sp: [nu_of_u(sp, 1.), mod.species(sp)["nu_pk"]] for sp in SPECIES})
        cases = case_list(pl["response_peak"]["E_kVm"])

        def execute(us, on_done, clock, spawn=None):
            if not merged:
                run_units(us, check, on_done, clock, spawn=spawn)
                return
            import t323_tracer as t23
            for shape in ("linear", "r4"):
                sub = [u for u in us if u.get("shape", "linear") == shape]
                if sub:
                    t23.run_merged(sub, lambda u: build_unit(u, u["fig"], u["mod"], u["S"]),
                                   kernel_module("new", shape, band, merged=True), check, on_done, clock,
                                   block_dim=block)

        def runner(us):
            def fn(clock):
                todo = [u for u in us if cached(u["key"]) is None]

                def done(u, res):
                    val = summarise(res, P[u["sp"]], u["snaps"], u["t_end"], mod=u["mod"], fig=fig)
                    val.update(key=u["key"], field=u["field"], t_end=u["t_end"], dt_m=u["dt_m"],
                               shape=u.get("shape", "linear"), case=u["case"], path_steps=path_steps(u, u["mod"]),
                               steps_total=int(res["steps_total"]))
                    save(u["key"], val, 0., 0., arrays(res))
                    rep.set_activity(f"unit {u['key']} done")
                    print(f"  unit {u['key']} done", flush=True)
                if todo:
                    execute(todo, done, clock)
                return dict(units=[u["key"] for u in us], steps=sum(path_steps(u, u["mod"]) for u in todo))
            return fn

        e0 = [u for u in make_units(cases, P, mod, fig) if u["name"] == "E0"]
        tm = group("E0", runner(e0))
        t_e0 = cached("group_E0")["seconds"]
        thr = sum(path_steps(u, mod) for u in e0)/max(t_e0, 1e-9)
        thr_source = "E0, binned layout, this run"
        if thr_override:
            thr, thr_source = thr_override, "T-323 measured merged rate on this setup (findings/t323_tracer.json)"
        shear_proto = [dict(c, name="shear", shape="r4", mod=mod_r4, case=CASE0+7, field=E_SHEAR, t_end=2e-2)
                       for c in cases[:1]]
        proj = dict(throughput_path_steps_s=thr, throughput_source=thr_source, layout=layout,
                    block_dim=block if merged else BLOCK_DIM, E0_active_s=t_e0, E0_steps_rerun=tm["steps"],
                    gates_and_E0_s=spent[0], spent_before_s=spent_before, compile_s=compile_s[0],
                    cap_s=CAP_S, variants=[])
        choice = None
        for level in range(len(TRIMS)+1):
            cs, twin_end = plan_variant(level, cases)
            main = [u for u in make_units(cs, P, mod, fig) if u["name"] != "E0"]
            sh = make_units(shear_proto, P, mod, fig)
            tw = make_units([dict(c, t_end=twin_end) for c in cs if c["name"] in ("Ep20", "Em20")]
                            + [dict(shear_proto[0], t_end=twin_end)], P, mod, fig, L0=L_FINE, suffix="_fine")
            sec = {k: sum(path_steps(u, mod) for u in v)/thr for k, v in (("main", main), ("shear", sh), ("twins", tw))}
            tot = spent_before+spent[0]+sum(sec.values())
            proj["variants"].append(dict(level=level, trims=list(TRIMS[:level]), seconds=sec, total_s=tot,
                                         total_min=tot/60))
            if choice is None and tot <= .9*CAP_S:
                choice = level
        proj["chosen_level"] = choice
        proj["chosen_trims"] = None if choice is None else list(TRIMS[:choice])
        write_json(CACHE/"projection.json", proj, BACKUP/"projection.json")
        print("PROJECTION " + json.dumps(proj, default=float), flush=True)
        if upto == "timing":
            rep.close(state="finished", message=f"gates and timing: {spent[0]:.0f} s active; projection written")
            return 0
        if choice is None:
            if not within_cap:
                rep.close(state="failed", message="projection above the cap after every trim")
                return 4
            choice = len(TRIMS)
            proj["run_inside_cap"] = ("no trimmed plan fits the projection; fully trimmed order run anyway under the "
                                      "cap guard (chair, 00:24: binned layout, low fields and the shear case first)")
            write_json(CACHE/"projection.json", proj, BACKUP/"projection.json")
        proj["run_level"] = choice
        L.update(projection=proj, chosen_level=choice)
        # deciding group: +-20 (20 ms) and their twins from the start; the shear case and its twin are added once
        # every +-20 tracer has passed 5 ms (sign of the smaller worst-species 0-5 ms scale); the rest after
        cs, twin_end = plan_variant(choice, cases, keep_pm10)
        L.update(keep_pm10=keep_pm10)
        lows = [c for c in cs if c["name"] in ("Ep20", "Em20")]
        dec = make_units(lows, P, mod, fig)+make_units([dict(c, t_end=twin_end) for c in lows], P, mod, fig,
                                                       L0=L_FINE, suffix="_fine")
        shear_state = {}
        L.update(twin_t_end=twin_end, cases=[{k: v for k, v in c.items() if k != "mod"} for c in cs],
                 shear_state=shear_state)

        def scale5(u, res):
            R, r0 = t6.radii(res)
            lab, w, grp = t6.weights(P[u["sp"]]["labels"], P[u["sp"]]["probs"])
            d = R[:, list(u["snaps"]).index(5e-3)]-r0
            return t6.estimate(d*d/(2*5e-3), w, grp, w > 0)[0]

        def shear_units():
            sc = [dict(shear_proto[0], field=shear_state["sign"]*E_SHEAR)]
            return make_units(sc, P, mod, fig)+make_units([dict(sc[0], t_end=twin_end)], P, mod, fig, L0=L_FINE,
                                                          suffix="_fine")

        def spawn(units_now, parts):
            if "sign" in shear_state:
                return None
            got = cached("shear_sign")
            if got is not None:
                shear_state.update(got["value"])
            else:
                vals = {}
                for nm in ("Ep20", "Em20"):
                    for sp in SPECIES:
                        k = f"{nm}_{sp}"
                        c = cached(k)
                        if c is not None:
                            vals[k] = c["value"]["rates"]["0-5ms"]["D"]
                            continue
                        ui = [i for i, u in enumerate(units_now) if u["key"] == k]
                        if not ui:
                            return None
                        mine = [p for p in parts if p["unit"] == ui[0]]
                        if any(p["tr"].steps*p["tr"].dt < 5e-3*(1+1e-6)+p["tr"].dt for p in mine):
                            return None
                        res = t9.assemble([(p, p["tr"].read()) for p in mine], 2*len(units_now[ui[0]]["S"]))
                        vals[k] = scale5(units_now[ui[0]], res)
                worst = {nm: max(vals[f"{nm}_{sp}"] for sp in SPECIES) for nm in ("Ep20", "Em20")}
                shear_state.update(sign=1. if worst["Ep20"] <= worst["Em20"] else -1., worst_0_5ms=worst, scales=vals)
                save("shear_sign", dict(shear_state), 0., 0.)
            print("SHEAR " + json.dumps(shear_state, default=float), flush=True)
            return [u for u in shear_units() if cached(u["key"]) is None]

        def decide(clock):
            todo = [u for u in dec if cached(u["key"]) is None]

            def on_done(u, res):
                val = summarise(res, P[u["sp"]], u["snaps"], u["t_end"], mod=u["mod"], fig=fig)
                val.update(key=u["key"], field=u["field"], t_end=u["t_end"], dt_m=u["dt_m"],
                           shape=u.get("shape", "linear"), case=u["case"], path_steps=path_steps(u, u["mod"]),
                           steps_total=int(res["steps_total"]))
                save(u["key"], val, 0., 0., arrays(res))
                rep.set_activity(f"unit {u['key']} done")
                print(f"  unit {u['key']} done", flush=True)
            if not todo:
                todo = spawn([], []) or []
            if todo:
                run_units(todo, check, on_done, clock, spawn=spawn)
            if "sign" not in shear_state:
                raise RuntimeError("shear sign never set")
            return dict(units=[u["key"] for u in dec+shear_units()], shear=dict(shear_state))
        if merged:
            # merged layout: no mid-run spawn; +-20 and their twins, then the shear case and its twin, then the rest
            group("decide", runner(dec))
            spawn([], [])
            group("shear", runner(shear_units()))
        else:
            dval = group("decide", decide)
            shear_state.update(dval["shear"])
        rest = [u for u in make_units(cs, P, mod, fig) if u["name"] not in ("E0", "Ep20", "Em20")]
        group("rest", runner(rest))
        dump("finished")
    except InterruptedError as exc:
        capped = isinstance(exc, CapReached)
        dump("stopped at the cap" if capped else "paused")
        rep.close(state="paused", message=("stopped by the cap guard; " if capped else "")
                  + "resume reruns unfinished groups (finished units are cached)")
        print("STOPPED AT THE CAP" if capped else "PAUSED", flush=True)
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message=f"{spent[0]:.0f} s active")
    print(f"done: {spent[0]:.0f} s active", flush=True)
    return 0


def main():
    p = argparse.ArgumentParser()
    p.add_argument("mode", choices=("plan", "timing", "all"))
    p.add_argument("--spent-before", type=float, default=0., help="active GPU s of earlier attempts (cap)")
    p.add_argument("--within-cap", action="store_true", help="run the fully trimmed order under the cap guard")
    p.add_argument("--layout", choices=("binned", "merged"), default="binned", help="merged: T-323 per-particle")
    p.add_argument("--block", type=int, default=64, help="block size of the merged launch")
    p.add_argument("--throughput", type=float, default=None, help="path steps per second for the projection")
    p.add_argument("--keep-pm10", action="store_true", help="keep +-10 kV/m (5 ms) at every trim level")
    a = p.parse_args()
    return plan() if a.mode == "plan" else run(a.mode, a.spent_before, a.within_cap, a.layout, a.block, a.throughput,
                                                       a.keep_pm10)


if __name__ == "__main__":
    raise SystemExit(main())
