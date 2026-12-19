"""T-344. Does the E x B transit resonance of the figure-eight make a helium-ash sieve? (Council 18 seat C concept 3.)

Lead (untested): T-306 found the fuel scale peaks where the E x B rotation turns half a revolution per
connector-to-connector transit (+60 kV/m) and collapses at a full turn (+120 kV/m). The resonance needs
f_E = E_a/(2 pi a B) about the passing transit rate v/L, so at 100-200 kV/m it falls on helium of roughly
0.1-0.45 MeV. If cooled ash resonates while thermal fuel sits in the trough, ash walks out selectively.

Kernel family, imported, never edited: the sealed scripts/t293_orbits.py (guiding centres in the T-292 figure-eight,
strata, pairing), scripts/t306_efield.py (summaries, frozen-time clock), scripts/t309_resonance.py (Maxwellian
quantile bins, the r^4 potential patch), scripts/t323_tracer.py (per-particle dt, collision rate and Philox stream,
so a whole unit runs as one tracer), scripts/t276_alpha.py (alpha collision coefficients and slowing-down).

Runs (rigid-rotation linear E_r = E r/a, edge fields E = +100, +120, +140, +160, +200 kV/m):
 1. He2+ (m 4.0015 u, Z 2) at fixed launch kinetic energy 0.05-3.5 MeV, launched like T-306's ions (volume x n,
    isotropic, T-293 strata and weights, paired signs), 512 starts (1,024 paths) per energy, step 0.10 m, to 5 ms.
    Pitch scattering at fixed energy with nu_D(E) on the D37 plasma (n_e 5e19 at peak, the kernel's 1 - x^4
    profile, n_D = n_T = n_e/2, T_e = T_i = 30 keV, ln Lambda 20):
        nu_D = sum_b (n_b Z^2 e^4 lnL / (4 pi eps0^2 m^2 v^3)) [erf(x_b) - G(x_b)],  x_b = v / v_th,b
             = sum_b b_b(u) / (u^2 tau*),  u^2 = E / 30 keV   (t276_alpha.triples, tau_star)
 2. D and T, Maxwellian launch at 30 keV (T-309's quantile bins and steps), 1,024 starts (2,048 paths) per species,
    to 20 ms, collision rate T-309's b_perp(u)/u^2 (n/5e19)/tau0 at n = 5e19 peak (T-306 and T-309 used the
    T-293 design density 2.44e20; the D37 plasma is used here so fuel and helium share one plasma).
    Particle value <dr^2>/(2t) and energy-weighted value (each dr^2 weighted by its launch energy over 1.5 T),
    with the contribution by launch-energy band (below 1 T, 1-2, 2-4, above 4).
 3. Sheared profile at the best field of 1-2 (largest selectivity): E_r = E x^3 (potential -E a x^4 / 4, the
    T-309/T-314 r^4 shape at half its Ea so the edge field matches), helium at 0.15-0.6 MeV and fuel, on the same
    starts and Philox streams as the linear case (paired comparison).
 4. Slowing-down convolution (host): from the per-energy values, a diffusive first-passage estimate in a cylinder
    of radius 1.644 m (the 300 m D37 row) with births ~ n^2, n ~ 1 - x^4, D(E) interpolated log-log, alphas slowing
    by dE/dt = -(2E/t_s)(1 + (E_c/E)^1.5) (t276_alpha.stix: n 5e19, T_e 30 keV): share leaving in each band before
    0.1 MeV, the mean energy carried out, the alpha heat forgone. Sensitivity: the tube radius 0.504 m and the
    2-5 ms increments instead of the 0-5 ms values.

Regression: T-306 units E60_0.05_T and E120_0.05_D (mono 30 keV, their streams and starts) rerun to 5 ms through the
merged per-particle path; radii at every common snapshot and the 5 ms values must equal the archive bit for bit.
Gates: rigid rotation in a uniform tube through the per-particle linear and r^4 modules with this test's
normalisation; helium merged path equal to the sealed binned tracer bit for bit; host checks of nu_D against an
independent quadrature.

Streams: Philox cases 80-88 of the T-293 family (helium 2,938,000-2,938,090, fuel 2,938,100-2,938,159, gate
2,938,800); numpy seeds 2,938,900-2,938,999. Common streams across fields and between the linear and sheared cases.

Budget: GPU cap 25 active minutes. The first production chunk is timed and projected; cut order of the brief: drop
+100 and +200 kV/m, then (the 1 ms windows are snapshots of the 5 ms runs and cost nothing) the shear case's fuel
window to 5 ms. Tracer state is checkpointed every two minutes; a pause resumes from the last checkpoint.

Modes (Rule W launcher, GPU slot): gates, run.
"""
import argparse
import json
import math
import os
import sys
from pathlib import Path
from time import monotonic

import numpy as np

SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
import t293_orbits as m  # noqa: E402
import t306_efield as t6  # noqa: E402
import t309_resonance as t9  # noqa: E402
import t323_tracer as t3  # noqa: E402
import t276_alpha as ta  # noqa: E402
from c17_batches import ROOT, MIRROR, digest, encode  # noqa: E402

HERE = Path(__file__).resolve()
OUT = ROOT/"findings/t344_ash_sieve.json"
CACHE = ROOT/"logs/t344"
BACKUP = MIRROR/"t344"
DEVICE = m.DEVICE
g2 = m.g2

CASE_HE, CASE_FUEL, CASE_GATE = 80, 81, 88
SEED0 = m.STREAM0+8900            # numpy seeds 2,938,900-2,938,999
CAP_S = 25*60.
CKPT_S = 120.
FIELDS = (1e5, 1.2e5, 1.4e5, 1.6e5, 2e5)
CUT_FIELDS = (1e5, 2e5)
HE_E = (.05, .1, .15, .2, .3, .45, .6, 1., 2., 3.5)     # MeV, launch kinetic energy
HE_BAND = (.15, .6)
HE_SCALE, FUEL_SCALE = .25, .5     # of the T-293 allocation (2,048 starts)
HE_DS = .10
HE_T, FUEL_T = 5e-3, 20e-3
HE_SNAPS = t6.snaps_for("D", HE_T)
FUEL_SNAPS = t6.SNAP_TH
N_D37 = 5e19                      # peak electron density of the D37 plasma (kernel profile 1 - x^4)
BIRTH_MEV = 3.5
E_STOP = .1
R_PLASMA = ta.RADIUS_M            # 1.644 m, the 300 m D37 row
FUEL_BANDS = (0., 1., 2., 4., np.inf)
SPECIES_FUEL = ("D", "T")
STATE_ATTRS = ("st", "tt", "status", "ev", "cnt", "kick", "conn", "snap", "snapk", "lim")

# pass marks (chair, set before the run)
PASS_A_SHARE, PASS_A_ENERGY = .75, .15
PASS_B_PARTICLE, PASS_B_ENERGY = .04, .06
PASS_C_FACTOR = 2.


# ---------------------------------------------------------------- physics inputs (host)

def alloc(scale):
    return {k: max(1, int(v*scale)) for k, v in m.ALLOC.items()}


def ea_kernel(shape, edge):
    """Kernel Ea for an edge field: linear Phi = -Ea r^2/(2a); T-309's r4 Phi = -Ea r^4/(2a^3) has edge field 2 Ea."""
    return edge if shape == "linear" else edge/2


def er_edge_norm(shape, r, edge, a):
    """Radial field of this test's profiles: E x (linear) or E x^3 (r4)."""
    x = np.minimum(np.asarray(r, float)/a, 1.)
    return edge*x if shape == "linear" else edge*x**3


def nu_helium(e_mev, n_pk=N_D37, quad=False):
    """Pitch-angle (deflection) rate of He2+ at kinetic energy e_mev on the D37 plasma, s^-1 at density n_pk."""
    u = math.sqrt(e_mev*1e3/ta.T_KEV)
    if quad:
        b = ta.triples_quad(u)[:, 2].sum()
    else:
        b = ta.triples(u)[:, 0, 2].sum()
    return float(b/(u*u)/ta.tau_star()*(n_pk/ta.N0))


def helium(e_mev, n_pk=N_D37):
    sp = dict(m.species("alpha"))
    sp["v"] = sp["v"]*math.sqrt(e_mev/BIRTH_MEV)
    sp["rho_L"] = sp["v"]/(sp["qm"]*g2.BL)
    sp["nu_pk"] = nu_helium(e_mev, n_pk)
    sp["name"] = f"He{e_mev:g}"
    return sp


def fuel_bins(sp, q, eT, n_pk=N_D37):
    """T-309 quantile bins with the collision rate moved from the T-293 density to n_pk."""
    bins = t9.bins_for(sp, q, eT)
    for b in bins:
        b["nu"] = b["nu"]*n_pk/m.N_PK
    return bins


def he_stream(k):
    return m.stream_of(CASE_HE, k, 0)


def stream_blocks():
    he = [he_stream(k) for k in range(len(HE_E))]
    fu = [m.stream_of(CASE_FUEL, s0+bi//10, bi % 10) for s0 in (0, 4) for bi in range(18)]
    return dict(helium=[min(he), max(he)], fuel=[min(fu), max(fu)], gate=m.stream_of(CASE_GATE, 0, 0),
                numpy=[SEED0, SEED0+99])


# ---------------------------------------------------------------- slowing-down convolution (host)

_BESSEL = {}


def survival_series(nmodes=400):
    """Coefficients A_k with S(tau) = sum A_k exp(-j_k^2 tau / R^2) for births ~ (1 - x^4)^2 in a unit disc."""
    if nmodes not in _BESSEL:
        from scipy.integrate import quad
        from scipy.special import j0, j1, jn_zeros
        js = jn_zeros(0, nmodes)
        f = lambda x: (1-x**4)**2  # noqa: E731
        norm = quad(lambda x: f(x)*x, 0, 1)[0]
        A = []
        for j in js:
            ck = quad(lambda x: f(x)*j0(j*x)*x, 0, 1, limit=400)[0]/(j1(j)**2/2)
            A.append(ck*j1(j)/j/norm)
        _BESSEL[nmodes] = (js, np.array(A))
    return _BESSEL[nmodes]


def survival(tau_over_R2):
    js, A = survival_series()
    t = np.atleast_1d(np.asarray(tau_over_R2, float))
    return np.clip((A[None, :]*np.exp(-np.outer(t, js*js))).sum(1), 0., 1.)


def slowing():
    st = ta.stix()
    return st["t_s"], st["E_c_keV"]/1e3


def convolution(e_grid, d_grid, radius=R_PLASMA, birth=BIRTH_MEV, e_stop=E_STOP, band=HE_BAND, npts=6000):
    """Diffusive first-passage of slowing helium: D(E) log-log between the measured energies (held flat outside)."""
    ts, ec = slowing()
    le, ld = np.log(np.asarray(e_grid, float)), np.log(np.maximum(np.asarray(d_grid, float), 1e-12))
    E = np.geomspace(birth, e_stop, npts)                 # descending
    D = np.exp(np.interp(np.log(E), le, ld))
    rate = 2*E/ts*(1+(ec/E)**1.5)                         # MeV/s
    dE = -np.diff(E)
    w = .5*(D[:-1]/rate[:-1]+D[1:]/rate[1:])*dE          # tau increments, m^2
    dt = .5*(1/rate[:-1]+1/rate[1:])*dE
    tau = np.r_[0., np.cumsum(w)]
    time = np.r_[0., np.cumsum(dt)]
    S = survival(tau/radius**2)
    S[0] = 1.
    dP = -np.diff(S)                                      # leaves between E[i] and E[i+1]
    Em = .5*(E[:-1]+E[1:])
    lo, hi = band
    inb = (Em >= lo) & (Em <= hi)
    above = Em > hi
    below = Em < lo
    left = float(dP.sum())
    carried = float(np.sum(dP*Em))

    def at(e):
        return float(np.interp(-e, -E, time)), float(np.interp(-e, -E, tau))
    bands = []
    edges = sorted(set([birth, e_stop]+[x for x in e_grid if e_stop < x < birth]), reverse=True)
    for e1, e2 in zip(edges[:-1], edges[1:]):
        (t1, u1), (t2, u2) = at(e1), at(e2)
        k = (Em <= e1) & (Em > e2)
        bands.append(dict(E_hi=e1, E_lo=e2, time_s=t2-t1, tau_m2=u2-u1, leave=float(dP[k].sum())))
    return dict(radius_m=radius, t_s=ts, E_c_MeV=ec, birth_MeV=birth, stop_MeV=e_stop,
                time_to_stop_s=float(time[-1]), tau_to_stop_m2=float(tau[-1]),
                leave_above_band=float(dP[above].sum()), leave_in_band=float(dP[inb].sum()),
                leave_below_band=float(dP[below].sum()), remain_at_stop=float(S[-1]), left=left,
                mean_exit_MeV=carried/left if left > 0 else None,
                mean_exit_over_birth=carried/left/birth if left > 0 else None,
                heat_forgone=carried/birth, bands=bands)


# ---------------------------------------------------------------- tracers

def he_parts(fig, a, S, shape, edge, energies=HE_E, t_end=HE_T, stream_of=he_stream):
    """One binned tracer per helium energy on the binned module, rows in blocks of 2N per energy."""
    mod = t9.kernel_module(shape)
    parts, n2 = [], 2*len(S)
    for k, e in enumerate(energies):
        ki = HE_E.index(e)
        sp = helium(e)
        rows = m.paired_states(fig, sp, S)
        tr = mod.Tracer(fig, sp, rows, a, Ea=ea_kernel(shape, edge), dt_m=HE_DS, fine_m=HE_DS, nu_on=True,
                        nu_mode=0, stream=stream_of(ki), snap_t=HE_SNAPS)
        parts.append(dict(tr=tr, idx=k*n2+np.arange(n2), nst=int(math.ceil(t_end/tr.dt))))
    return parts


def fuel_unit(sp, shape, edge, pools, t_end=FUEL_T):
    P = pools[sp]
    return dict(key=f"{sp}", sp=sp, shape=shape, maxwell=True, field=ea_kernel(shape, edge), case=CASE_FUEL,
                spi0=4*SPECIES_FUEL.index(sp), bins=fuel_bins(sp, P["q"], P["eT"]), eT=P["eT"], t_end=t_end,
                snaps=tuple(t for t in FUEL_SNAPS if t <= t_end*(1+1e-12)))


class Unit:
    def __init__(self, key, kind, sp, shape, edge, part, n, meta):
        self.key, self.kind, self.sp, self.shape, self.edge = key, kind, sp, shape, edge
        self.part, self.n, self.meta = part, n, meta
        self.done = False

    @property
    def left(self):
        return max(0, self.part["nst"]-self.part["tr"].steps)


def build_units(specs, fig, a, pools):
    out = []
    for s in specs:
        if s["kind"] == "he":
            P = pools["He"]
            parts = he_parts(fig, a, P["S"], s["shape"], s["edge"], s["energies"], s["t_end"])
            part = t3.merge_parts(parts, t3.kernel_module(s["shape"]))
            meta = dict(energies=list(s["energies"]), nst=[p["nst"] for p in parts], n2=2*len(P["S"]),
                        dt_s=[p["tr"].dt for p in parts], nu=[p["tr"].nu_pk for p in parts])
            out.append(Unit(s["key"], "he", "He", s["shape"], s["edge"], part, len(s["energies"])*2*len(P["S"]), meta))
        else:
            P = pools[s["sp"]]
            u = fuel_unit(s["sp"], s["shape"], s["edge"], pools, s["t_end"])
            parts = t9.build_unit(u, fig, a, P["S"], s["sp"])
            part = t3.merge_parts(parts, t3.kernel_module(s["shape"]))
            meta = dict(bins=[dict(bin=b["bin"], n=len(b["starts"]), u=b["u"], nu=b["nu"], dt_m=b["dt_m"])
                              for b in u["bins"]], t_end=s["t_end"], snaps=list(u["snaps"]))
            out.append(Unit(s["key"], "fuel", s["sp"], s["shape"], s["edge"], part, 2*len(P["S"]), meta))
    return out


def save_state(units, path, ident):
    import warp as wp  # noqa: F401
    arr = {}
    for u in units:
        if u.done:
            continue
        tr = u.part["tr"]
        for nm in STATE_ATTRS:
            arr[f"{u.key}|{nm}"] = getattr(tr, nm).numpy()
        arr[f"{u.key}|steps"] = np.array([tr.steps])
    arr["__ident__"] = np.frombuffer(ident.encode(), np.uint8)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp.npz")
    np.savez(tmp, **arr)
    os.replace(tmp, path)


def load_state(units, path, ident):
    import warp as wp
    if not path.exists():
        return 0
    z = np.load(path)
    if bytes(z["__ident__"]).decode() != ident:
        return 0
    got = 0
    for u in units:
        if f"{u.key}|steps" not in z:
            continue
        tr = u.part["tr"]
        for nm in STATE_ATTRS:
            old = getattr(tr, nm)
            setattr(tr, nm, wp.array(np.ascontiguousarray(z[f"{u.key}|{nm}"]), dtype=old.dtype, device=DEVICE))
        tr.steps = int(z[f"{u.key}|steps"][0])
        got += 1
    return got


def run_units(units, check, on_done, clock, ckpt=None, chunk=1024, limit_rounds=None, cap_guard=None):
    """Merged units side by side, one CUDA stream each (as t323.run_merged), resumable, with checkpoints."""
    import warp as wp
    wp.synchronize_device(DEVICE)
    streams = [wp.Stream(DEVICE) for _ in units]
    t_prev = monotonic()
    t_ck = monotonic()
    rounds = 0
    while not all(u.done for u in units):
        for i, u in enumerate(units):
            if not u.done and u.left:
                with wp.ScopedStream(streams[i], sync_enter=False):
                    t3.launch_chunk(u.part["tr"], min(chunk, u.left))
        wp.synchronize_device(DEVICE)
        now = monotonic()
        clock.add(now-t_prev)
        for u in units:
            if not u.done and u.left == 0:
                u.done = True
                on_done(u, t3.assemble(u.part, u.n))
        rounds += 1
        if ckpt is not None and monotonic()-t_ck > CKPT_S:
            ckpt()
            t_ck = monotonic()
        check()
        if cap_guard is not None:
            cap_guard()
        if limit_rounds is not None and rounds >= limit_rounds:
            return
        t_prev = monotonic()


# ---------------------------------------------------------------- summaries

def subset(res, sl, steps):
    out = {k: res[k][sl] for k in ("state", "start", "ev", "cnt", "kick", "snap", "status")}
    out["steps_total"] = steps
    return out


def increment(res, labels, probs, snaps, t1, t2):
    lab, w, grp = t6.weights(labels, probs)
    R, _ = t6.radii(res)
    d = R[:, snaps.index(t2)]-R[:, snaps.index(t1)]
    return t6.estimate(d*d/(2*(t2-t1)), w, grp, w > 0)


def he_summary(res, unit, pools):
    P = pools["He"]
    n2 = unit.meta["n2"]
    rows = {}
    for k, e in enumerate(unit.meta["energies"]):
        sub = subset(res, slice(k*n2, (k+1)*n2), unit.meta["nst"][k]*n2)
        s = t6.summarise(sub, P["labels"], P["probs"], HE_SNAPS)
        b1, b5 = s["blocks"][HE_SNAPS.index(1e-3)], s["blocks"][HE_SNAPS.index(5e-3)]
        inc, inc_se = increment(sub, P["labels"], P["probs"], HE_SNAPS, 2e-3, 5e-3)
        rows[f"{e:g}"] = dict(
            E_MeV=e, nu_s=unit.meta["nu"][k], dt_s=unit.meta["dt_s"][k],
            D_1ms=b1["D_m2_s"], se_1ms=b1["D_se"], D_5ms=b5["D_m2_s"], se_5ms=b5["D_se"],
            D_no_band_5ms=b5["D_no_band"], inc_2_5ms=inc, inc_se=inc_se,
            passing_5ms=b5["D_by_stratum"]["A_passing"], band_5ms=b5["D_by_stratum"]["C_band"],
            passing_share_5ms=b5["share_by_stratum"]["A_passing"], band_share_5ms=b5["share_by_stratum"]["C_band"],
            cross_a=s["lost_cross_a"], wall=s["lost_wall_centre"], lag1=s["kicks"]["lag1_corr"],
            mean_dr_dt_5ms=b5["mean_dr_dt_m_s"], tail_5ms=b5["tail"], max_energy_drift=s["max_energy_drift"],
            bad_g3=s["bad_g3"], max_bpar_dev=s["max_bpar_dev"], blocks=[(b["t_s"], b["D_m2_s"], b["D_se"])
                                                                       for b in s["blocks"]])
    return dict(key=unit.key, shape=unit.shape, edge_V_m=unit.edge, energies=rows)


def fuel_summary(res, unit, pools):
    P = pools[unit.sp]
    labels, probs, eT = P["labels"], P["probs"], P["eT"]
    snaps = tuple(unit.meta["snaps"])
    s = t6.summarise(res, labels, probs, snaps)
    lab, w, grp = t6.weights(labels, probs)
    allm = w > 0
    R, r0 = t6.radii(res)
    eTp = np.repeat(eT, 2)
    ew = eTp/1.5
    out = dict(key=unit.key, sp=unit.sp, shape=unit.shape, edge_V_m=unit.edge, t_end_s=unit.meta["t_end"],
               mean_energy_weight=float(np.sum(w*ew)/np.sum(w)), windows={},
               cross_a=s["lost_cross_a"], wall=s["lost_wall_centre"], lag1=s["kicks"]["lag1_corr"],
               max_energy_drift=s["max_energy_drift"], bad_g3=s["bad_g3"], max_bpar_dev=s["max_bpar_dev"],
               blocks=[(b["t_s"], b["D_m2_s"], b["D_se"]) for b in s["blocks"] if b["t_s"] in snaps],
               passing_share={f"{b['t_s']:g}": b["share_by_stratum"]["A_passing"] for b in s["blocks"]},
               band_share={f"{b['t_s']:g}": b["share_by_stratum"]["C_band"] for b in s["blocks"]})
    for tk in (5e-3, 2e-2):
        if tk not in snaps:
            continue
        k = snaps.index(tk)
        x = (R[:, k]-r0)**2/(2*tk)
        D_, se = t6.estimate(x, w, grp, allm)
        De, see = t6.estimate(x*ew, w, grp, allm)
        tp, te = np.sum((w*x)[allm]), np.sum((w*x*ew)[allm])
        bands = []
        for lo, hi in zip(FUEL_BANDS[:-1], FUEL_BANDS[1:]):
            b = allm & (eTp >= lo) & (eTp < hi)
            sw = np.sum(w[b])
            bands.append(dict(lo=lo, hi=None if hi == np.inf else hi, population=float(sw/np.sum(w[allm])),
                              value=float(np.sum((w*x)[b])/sw) if sw > 0 else None,
                              share_particle=float(np.sum((w*x)[b])/tp), share_energy=float(np.sum((w*x*ew)[b])/te)))
        out["windows"][f"{tk:g}"] = dict(D=D_, se=se, D_energy=De, se_energy=see, energy_over_particle=De/D_,
                                         bands=bands, tail=t6.tail(x, w, allm))
    if 1e-2 in snaps and 2e-2 in snaps:
        out["late_10_20"] = increment(res, labels, probs, snaps, 1e-2, 2e-2)
    return out


# ---------------------------------------------------------------- regression and gates (GPU)

def regression(fig, a, check, clock):
    """T-306 E60_0.05_T and E120_0.05_D (mono 30 keV) to 5 ms through the merged path, against the archive."""
    out = {}
    doc6 = json.loads((ROOT/"findings/t306_efield.json").read_text())
    units, refs = [], {}
    for key, sp, ci, fld in (("E60_0.05_T", "T", 1, 6e4), ("E120_0.05_D", "D", 4, 1.2e5)):
        j = ("D", "T", "alpha").index(sp)
        Pp = m.pool(sp, a, m.POOL_N, t6.SEED0+j)
        probs, S, labels = m.stratify(Pp, dict(m.ALLOC), t6.SEED0+10+j)
        spd = m.species(sp)
        u = dict(key=key, sp=sp, shape="linear", maxwell=False, field=fld, case=t6.CASE0+ci, spi0=j, t_end=5e-3,
                 snaps=t6.snaps_for(sp, 5e-3), eT=np.ones(len(S)),
                 bins=[dict(bin=0, starts=np.arange(len(S)), u=1., nu=spd["nu_pk"], dt_m=.05, fine_m=.05,
                            stream=m.stream_of(t6.CASE0+ci, j, 0))])
        part = t3.merge_parts(t9.build_unit(u, fig, a, S, sp), t3.kernel_module("linear"))
        units.append(Unit(key, "reg", sp, "linear", fld, part, 2*len(S), dict(labels=labels, probs=probs)))
        refs[key] = dict(np.load(t6.CACHE/"units"/f"{key}.npz"))
    got = {}
    run_units(units, check, lambda uu, res: got.setdefault(uu.key, (uu, res)), clock)
    ok = True
    for key, (uu, res) in got.items():
        ref = refs[key]
        new = t6.arrays(res)
        ncol = new["R"].shape[1]
        same = dict(R=bool(np.array_equal(new["R"], ref["R"][:, :ncol], equal_nan=True)),
                    r0=bool(np.array_equal(new["r0"], ref["r0"])))
        if ref["R"].shape[1] == ncol:      # same end time: every array
            same.update({k: bool(np.array_equal(new[k], ref[k], equal_nan=True)) for k in ref})
        s = t6.summarise(res, uu.meta["labels"], uu.meta["probs"], t6.snaps_for(uu.sp, 5e-3))
        d5 = [b for b in s["blocks"] if abs(b["t_s"]-5e-3) < 1e-12][0]["D_m2_s"]
        a5 = [b for b in doc6["units"][key]["blocks"] if abs(b["t_s"]-5e-3) < 1e-12][0]["D_m2_s"]
        same["D_5ms"] = bool(d5 == a5)
        out[key] = dict(identical=same, D_5ms=d5, archive_D_5ms=a5, passed=all(same.values()))
        ok &= out[key]["passed"]
    out["passed"] = bool(ok)
    return out


def rotation_gate(a):
    """Uniform straight tube, collisionless D, per-particle modules: angle after 200 steps against E_r/(r B)."""
    tub = m.synthetic_table(100., 1., [])
    D = m.species("D")
    rs = np.array([.1, .25, .4])
    out, ok = {}, True
    for shape in ("linear", "r4"):
        rows = m.state(tub, D, np.full(3, 10.), rs, np.zeros(3), np.full(3, .7))
        tr = t9.kernel_module(shape).Tracer(tub, D, rows, a, Ea=ea_kernel(shape, 6e4), dt_m=.05, nu_on=False)
        part = t3.merge_parts([dict(tr=tr, idx=np.arange(3), nst=200)], t3.kernel_module(shape))
        t3.launch_chunk(part["tr"], 200)
        r = part["tr"].read()
        ang = np.arctan2(r["state"][:, 2], r["state"][:, 1])
        B = g2.BL*m.field_host(tub, np.full(3, 10.), rs, np.zeros(3))[:, 1]
        want = er_edge_norm(shape, rs, 6e4, a)/(rs*B)*tr.dt*200
        rel = np.abs(np.abs(ang)-want)/want
        dr = np.abs(np.hypot(r["state"][:, 1], r["state"][:, 2])-rs)
        good = bool(rel.max() < 1e-6 and dr.max() < 1e-9 and r["ev"][:, 6].max() < 1e-10)
        out[shape] = dict(rel_err=rel.tolist(), dr=dr.tolist(), energy=r["ev"][:, 6].tolist(),
                          sign=np.sign(ang).tolist(), passed=good)
        ok &= good
    out["same_direction"] = out["linear"]["sign"] == out["r4"]["sign"]
    out["passed"] = bool(ok and out["same_direction"])
    return out


def helium_identity_gate(fig, a, S):
    """0.3 MeV helium at +140 kV/m, 32 paths, 400 steps: sealed binned tracer against the merged path."""
    S = S[:16]
    rows_sp = helium(.3)
    mk = lambda: m.Tracer(fig, rows_sp, m.paired_states(fig, rows_sp, S), a, Ea=1.4e5, dt_m=HE_DS,  # noqa: E731
                          fine_m=HE_DS, nu_on=True, nu_mode=0, stream=m.stream_of(CASE_GATE, 0, 0), snap_t=HE_SNAPS)
    A = mk()
    part = t3.merge_parts([dict(tr=mk(), idx=np.arange(32), nst=400)], t3.kernel_module("linear"))
    m.launch_chunk(A, 400)
    t3.launch_chunk(part["tr"], 400)
    import warp as wp
    wp.synchronize_device(DEVICE)
    ra, rb = A.read(), part["tr"].read()
    same = {k: bool(np.array_equal(ra[k], rb[k], equal_nan=True)) for k in ("state", "ev", "cnt", "kick", "snap",
                                                                              "status")}
    return dict(identical=same, passed=all(same.values()), max_energy_drift=float(ra["ev"][:, 6].max()))


def host_gates():
    rows = []
    for e in HE_E:
        a_, b_ = nu_helium(e), nu_helium(e, quad=True)
        rows.append(dict(E_MeV=e, nu=a_, nu_quad=b_, rel=abs(a_/b_-1)))
    t293 = nu_helium(3.5, m.N_PK)
    conv = convolution(HE_E, [1.]*len(HE_E))
    return dict(nu=rows, nu_3p5_at_T293_density=t293, T293_NU_ALPHA_PK=m.NU_ALPHA_PK,
                survival_at_zero=float(survival(0.)[0]),
                convolution_closes=abs(conv["left"]+conv["remain_at_stop"]-1),
                passed=bool(max(r["rel"] for r in rows) < 1e-6 and abs(survival(0.)[0]-1) < 2e-3
                            and abs(conv["left"]+conv["remain_at_stop"]-1) < 1e-9))


# ---------------------------------------------------------------- plan

def specs_for(fields, shape="linear", he_energies=HE_E, fuel_t=FUEL_T, tag=""):
    out = []
    for f in fields:
        nm = f"{tag}{'lin' if shape == 'linear' else 'r4'}{f/1e3:g}"
        out.append(dict(key=f"He_{nm}", kind="he", shape=shape, edge=f, energies=tuple(he_energies), t_end=HE_T))
        for sp in SPECIES_FUEL:
            out.append(dict(key=f"{sp}_{nm}", kind="fuel", sp=sp, shape=shape, edge=f, t_end=fuel_t))
    return out


def unit_work(s, pools):
    """(path steps, longest chain) of a spec, from the step lengths alone."""
    if s["kind"] == "he":
        n2 = 2*len(pools["He"]["S"])
        ch = [math.ceil(s["t_end"]*helium(e)["v"]/HE_DS) for e in s["energies"]]
        return n2*sum(ch), max(ch)
    P = pools[s["sp"]]
    v = m.species(s["sp"])["v"]
    steps, ch = 0, 0
    for b in fuel_bins(s["sp"], P["q"], P["eT"]):
        ns = math.ceil(s["t_end"]*b["u"]*v/b["dt_m"])
        steps += 2*len(b["starts"])*ns
        ch = max(ch, ns)
    return steps, ch


def estimate(specs, pools, lat, r_agg):
    if not specs:
        return 0.
    w = [unit_work(s, pools) for s in specs]
    return 1.1*max(max(c for _, c in w)*lat, sum(s for s, _ in w)/r_agg)


# ---------------------------------------------------------------- campaign

def make_pools(a):
    pools = {}
    P = m.pool("He", a, m.POOL_N, SEED0)
    probs, S, labels = m.stratify(P, alloc(HE_SCALE), SEED0+10)
    pools["He"] = dict(probs=probs, S=S, labels=labels)
    for j, sp in enumerate(SPECIES_FUEL):
        P = m.pool(sp, a, m.POOL_N, SEED0+1+j)
        probs, S, labels = m.stratify(P, alloc(FUEL_SCALE), SEED0+11+j)
        q, eT = t9.energies(len(S), SEED0+21+j)
        pools[sp] = dict(probs=probs, S=S, labels=labels, q=q, eT=eT)
    return pools


def run(mode):
    import warp as wp
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    if not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("D unavailable")
    wp.init()
    m.verify_rng(DEVICE)
    ident = digest(b"".join((SCRIPTS/f).read_bytes() for f in
                            ("t344_ash_sieve.py", "t323_tracer.py", "t309_resonance.py", "t306_efield.py",
                             "t293_orbits.py", "t292_geometry.py", "t276_alpha.py")))
    udir = CACHE/"units"
    udir.mkdir(parents=True, exist_ok=True)
    lin_keys = [s["key"] for s in specs_for(FIELDS)]
    keys = ["regression", "gates"] if mode == "gates" else \
        ["regression", "gates", "timing"]+lin_keys+["shear_He", "shear_D", "shear_T", "write"]
    rep = RunReporter(title=f"t344_ash_sieve {mode}", kind="generic", uses_gpu=True,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"t344_ash_sieve_{mode}:{CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=keys, weights_quality="prior")])

    def cached(k):
        p = udir/f"{k}.json"
        if p.exists():
            row = json.loads(p.read_text())
            if row.get("identity") == ident:
                return row
        return None

    def save(k, value, active, wall):
        data = encode(json.loads(json.dumps(dict(identity=ident, seconds=active, wall_seconds=wall, value=value),
                                            default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))))
        for d in (udir, BACKUP/"units"):
            d.mkdir(parents=True, exist_ok=True)
            (d/f"{k}.json").write_bytes(data)

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    fig = m.fig8_table()
    a = float(json.loads((ROOT/"findings/t292_geometry.json").read_text())["plasma"]["a_m"])
    pools = make_pools(a)
    doc = dict(a_m=a, cap_s=CAP_S, streams=stream_blocks(), fields_V_m=list(FIELDS), helium_MeV=list(HE_E),
               plasma=dict(n_peak=N_D37, T_keV=30., lnL=ta.LNL, profile="1 - x^4"),
               sizes=dict(helium_paths_per_energy=2*len(pools["He"]["S"]),
                          fuel_paths_per_species=2*len(pools["D"]["S"])),
               strata={k: dict(probs=v["probs"]) for k, v in pools.items()}, units={}, stopped=None)
    spent = [0., 0.]
    try:
        def step(k, fn):
            check()
            got = cached(k)
            if got is None:
                rep.unit_started("Units", k)
                rep.set_activity(k)
                clock = t6.Clock()
                t0 = monotonic()
                val = fn(clock)
                if clock.wall == 0.:
                    clock.add(monotonic()-t0)
                save(k, val, clock.active, clock.wall)
                rep.unit_done("Units", k)
                got = dict(value=val, seconds=clock.active, wall_seconds=clock.wall)
            else:
                rep.unit_done("Units", k, already=True)
            spent[0] += got["seconds"]
            spent[1] += got["wall_seconds"]
            doc[k] = got["value"]
            print(json.dumps({k: got["value"]}, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))[:3000],
                  flush=True)
            return got["value"]
        reg = step("regression", lambda clock: regression(fig, a, check, clock))

        def gates(clock):
            t1 = monotonic()
            out = dict(rotation=rotation_gate(a), helium_identity=helium_identity_gate(fig, a, pools["He"]["S"]),
                       host=host_gates())
            clock.add(monotonic()-t1)
            out["passed"] = bool(out["rotation"]["passed"] and out["helium_identity"]["passed"]
                                 and out["host"]["passed"])
            return out
        g = step("gates", gates)
        if mode == "gates":
            rep.close(state="finished", message=f"regression {reg['passed']}, gates {g['passed']}")
            return 0 if (reg["passed"] and g["passed"]) else 1
        if not (reg["passed"] and g["passed"]):
            doc["stopped"] = "regression or gates failed"
            return finish(doc, rep, spent)

        # ---- phase 1: linear fields, every unit side by side; the first chunk is timed
        ckpath = CACHE/"state_phase1.npz"
        plan_row = cached("timing")
        specs_all = specs_for(FIELDS)
        todo_specs = [s for s in specs_all if cached(s["key"]) is None]
        units = build_units(todo_specs, fig, a, pools) if todo_specs else []
        resumed = load_state(units, ckpath, ident) if units else 0
        doc["phase1_resumed_units"] = resumed
        clock1 = t6.Clock()
        if plan_row is None:
            rep.unit_started("Units", "timing")
            run_units(units, check, lambda u, r: None, clock1, chunk=128, limit_rounds=1)
            st_all = sum(min(128, u.part["nst"])*u.n for u in units)
            r_agg = st_all/clock1.active
            # chain latency: the tail of a phase is a few long-chain paths on a near-empty GPU, so time a
            # 1,024-path tracer of 3.5 MeV helium alone (gate stream, thrown away)
            sp35 = helium(3.5)
            tl = m.Tracer(fig, sp35, m.paired_states(fig, sp35, pools["He"]["S"]), a, Ea=1.4e5, dt_m=HE_DS,
                          fine_m=HE_DS, nu_on=True, nu_mode=0, stream=m.stream_of(CASE_GATE, 1, 0), snap_t=HE_SNAPS)
            m.launch_chunk(tl, 8)
            wp.synchronize_device(DEVICE)
            t1 = monotonic()
            m.launch_chunk(tl, 256)
            wp.synchronize_device(DEVICE)
            lat = (monotonic()-t1)/256
            clock1.add(lat*256)
            est = {}
            ws = {}
            for lvl, (flds, shear_t) in enumerate(((FIELDS, FUEL_T),
                                                   (tuple(f for f in FIELDS if f not in CUT_FIELDS), FUEL_T),
                                                   (tuple(f for f in FIELDS if f not in CUT_FIELDS), 5e-3))):
                sp1 = specs_for(flds)
                sp2 = specs_for((1.4e5,), "r4", [e for e in HE_E if HE_BAND[0] <= e <= HE_BAND[1]], shear_t, "s")
                est[lvl] = dict(fields=list(flds), shear_fuel_t=shear_t, phase1_s=estimate(sp1, pools, lat, r_agg),
                                phase2_s=estimate(sp2, pools, lat, r_agg))
                ws[lvl] = sp1
            spent_now = spent[0]+clock1.active
            level = None
            for lvl in sorted(est):
                if spent_now+est[lvl]["phase1_s"]+est[lvl]["phase2_s"] <= .95*CAP_S:
                    level = lvl
                    break
            val = dict(r_agg_steps_per_s=r_agg, latency_s_per_step=lat, timed_active_s=clock1.active,
                       levels=est, level=level if level is not None else 2, fits=level is not None,
                       spent_before_s=spent[0])
            save("timing", val, clock1.active, clock1.wall)
            rep.unit_done("Units", "timing")
            spent[0] += clock1.active
            spent[1] += clock1.wall
            plan_row = dict(value=val)
        else:
            rep.unit_done("Units", "timing", already=True)
            spent[0] += plan_row["seconds"]
            spent[1] += plan_row["wall_seconds"]
        doc["timing"] = plan = plan_row["value"]
        print(json.dumps(dict(plan=plan), default=float), flush=True)
        lvl = plan["levels"][str(plan["level"])] if str(plan["level"]) in plan["levels"] else plan["levels"][plan["level"]]
        keep_fields = tuple(lvl["fields"])
        shear_t = lvl["shear_fuel_t"]
        doc["plan_level"] = plan["level"]
        for s in specs_all:
            if s["edge"] not in keep_fields:
                rep.unit_done("Units", s["key"], already=True)
        units = [u for u in units if u.edge in keep_fields]
        for s in specs_all:
            row = cached(s["key"])
            if row is not None and s["edge"] in keep_fields:
                doc["units"][s["key"]] = row["value"]
                spent[0] += row["seconds"]
                spent[1] += row["wall_seconds"]
                rep.unit_done("Units", s["key"], already=True)
        clock = t6.Clock()
        mk = [0., 0.]

        def done(u, res):
            act, wall = clock.active-mk[0], clock.wall-mk[1]
            mk[0], mk[1] = clock.active, clock.wall
            val = he_summary(res, u, pools) if u.kind == "he" else fuel_summary(res, u, pools)
            val["meta"] = u.meta
            val["done_after_active_s"] = clock.active
            save(u.key, val, act, wall)
            for d in (udir, BACKUP/"units"):
                np.savez_compressed(d/f"{u.key}.npz", **t6.arrays(res))
            rep.unit_done("Units", u.key)
            spent[0] += act
            spent[1] += wall
            doc["units"][u.key] = val
            print(json.dumps(dict(done=u.key, active=spent[0])), flush=True)

        def guard():
            if spent[0]+clock.active-mk[0] > 1.15*CAP_S:
                save_state(units, ckpath, ident)
                raise StopIteration("GPU cap: phase 1 passed 1.15 x cap; state checkpointed")
        if units:
            rep.set_activity(f"phase 1: {len(units)} units, fields {', '.join(f'{f/1e3:g}' for f in keep_fields)} kV/m")
            try:
                run_units(units, check, done, clock, ckpt=lambda: save_state(units, ckpath, ident), cap_guard=guard)
            except InterruptedError:
                save_state(units, ckpath, ident)
                raise
            spent[0] += clock.active-mk[0]
            spent[1] += clock.wall-mk[1]

        # ---- phase 2: sheared profile at the best field
        sel = selectivity_table(doc)
        doc["selectivity"] = sel
        if not sel:
            raise StopIteration("no field has helium and both fuels complete; shear not run")
        best = max((r for r in sel if r.get("selectivity") is not None), key=lambda r: r["selectivity"])
        doc["best_field_V_m"] = best["edge_V_m"]
        sp2 = specs_for((best["edge_V_m"],), "r4", [e for e in HE_E if HE_BAND[0] <= e <= HE_BAND[1]], shear_t, "s")
        names = {"he": "shear_He", "D": "shear_D", "T": "shear_T"}
        for s in sp2:
            s["rkey"] = names["he" if s["kind"] == "he" else s["sp"]]
            row = cached(s["key"])
            if row is not None:
                doc["units"][s["key"]] = row["value"]
                spent[0] += row["seconds"]
                spent[1] += row["wall_seconds"]
                rep.unit_done("Units", s["rkey"], already=True)
        todo2 = [s for s in sp2 if s["key"] not in doc["units"]]
        if todo2:
            need = estimate(todo2, pools, plan["latency_s_per_step"], plan["r_agg_steps_per_s"])
            if spent[0]+need > CAP_S:
                raise StopIteration(f"GPU cap: shear phase needs about {need:.0f} s with {spent[0]:.0f} s spent")
            units2 = build_units(todo2, fig, a, pools)
            ck2 = CACHE/"state_phase2.npz"
            load_state(units2, ck2, ident)
            for s, u in zip(todo2, units2):
                u.rkey = s["rkey"]
                rep.unit_started("Units", s["rkey"])
            clock = t6.Clock()
            mk[0] = mk[1] = 0.

            def done2(u, res):
                done(u, res)
                rep.unit_done("Units", u.rkey)
            rep.set_activity(f"phase 2: shear at {best['edge_V_m']/1e3:g} kV/m")
            try:
                run_units(units2, check, done2, clock, ckpt=lambda: save_state(units2, ck2, ident))
            except InterruptedError:
                save_state(units2, ck2, ident)
                raise
            spent[0] += clock.active-mk[0]
            spent[1] += clock.wall-mk[1]
    except StopIteration as exc:
        doc["stopped"] = str(exc)
    except InterruptedError:
        rep.close(state="paused", message="resume from the last checkpoint")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    return finish(doc, rep, spent)


# ---------------------------------------------------------------- scoring

def he_band_value(u):
    vals = [r["D_5ms"] for r in u["energies"].values() if HE_BAND[0] <= r["E_MeV"] <= HE_BAND[1]]
    return float(np.mean(vals)) if vals else None


def selectivity_table(doc):
    out = []
    for f in doc["fields_V_m"]:
        nm = f"lin{f/1e3:g}"
        he = doc["units"].get(f"He_{nm}")
        fu = {sp: doc["units"].get(f"{sp}_{nm}") for sp in SPECIES_FUEL}
        if he is None or not all(fu.values()):
            continue
        hb = he_band_value(he)
        fp = {sp: fu[sp]["windows"]["0.02"]["D"] for sp in SPECIES_FUEL}
        fe = {sp: fu[sp]["windows"]["0.02"]["D_energy"] for sp in SPECIES_FUEL}
        out.append(dict(edge_V_m=f, helium_band_value=hb, fuel_particle_20ms=fp, fuel_energy_20ms=fe,
                        selectivity=hb/max(fp.values()), selectivity_by_species={sp: hb/fp[sp] for sp in fp}))
    return out


def he_curve(u, key="D_5ms"):
    rows = sorted(u["energies"].values(), key=lambda r: r["E_MeV"])
    return [r["E_MeV"] for r in rows], [r[key] for r in rows]


def score(doc):
    out = dict(selectivity=selectivity_table(doc), fields={})
    for row in out["selectivity"]:
        f = row["edge_V_m"]
        he = doc["units"][f"He_lin{f/1e3:g}"]
        E, D5 = he_curve(he)
        _, Dinc = he_curve(he, "inc_2_5ms")
        _, D1 = he_curve(he, "D_1ms")
        conv = convolution(E, D5)
        sens = dict(tube_radius=convolution(E, D5, radius=doc["a_m"]), increments_2_5ms=convolution(E, Dinc),
                    window_1ms=convolution(E, D1))
        pa = bool(conv["leave_in_band"] >= PASS_A_SHARE and conv["mean_exit_over_birth"] is not None
                  and conv["mean_exit_over_birth"] <= PASS_A_ENERGY)
        pb = bool(all(v <= PASS_B_PARTICLE for v in row["fuel_particle_20ms"].values())
                  and all(v <= PASS_B_ENERGY for v in row["fuel_energy_20ms"].values()))
        peak = max(he["energies"].values(), key=lambda r: r["D_5ms"])
        out["fields"][f"{f/1e3:g}"] = dict(convolution=conv, sensitivity=sens, pass_a=pa, pass_b=pb,
                                           helium_peak=dict(E_MeV=peak["E_MeV"], D_5ms=peak["D_5ms"]))
    best = doc.get("best_field_V_m")
    if best is not None:
        nm = f"{best/1e3:g}"
        lin = {k: doc["units"].get(f"{k}_lin{nm}") for k in ("He",)+SPECIES_FUEL}
        sh = {k: doc["units"].get(f"{k}_sr4{nm}") for k in ("He",)+SPECIES_FUEL}
        if all(sh.values()):
            win = "0.02" if "0.02" in sh["D"]["windows"] else "0.005"
            hl, hs = he_band_value(lin["He"]), he_band_value(sh["He"])
            fl = {sp: (lin[sp]["windows"][win]["D"], lin[sp]["windows"][win]["D_energy"]) for sp in SPECIES_FUEL}
            fs = {sp: (sh[sp]["windows"][win]["D"], sh[sp]["windows"][win]["D_energy"]) for sp in SPECIES_FUEL}
            E, D5 = he_curve(lin["He"])
            Es = {r["E_MeV"]: r["D_5ms"] for r in sh["He"]["energies"].values()}
            D5s = [Es.get(e, d) for e, d in zip(E, D5)]
            conv_s = convolution(E, D5s)
            ratio_he = hs/hl
            ratio_fuel = {sp: (fs[sp][0]/fl[sp][0], fs[sp][1]/fl[sp][1]) for sp in SPECIES_FUEL}
            pc = bool(ratio_he >= 1/PASS_C_FACTOR and all(max(v) <= PASS_C_FACTOR for v in ratio_fuel.values()))
            out["shear"] = dict(edge_V_m=best, fuel_window_s=float(win), helium_band_linear=hl, helium_band_shear=hs,
                                helium_ratio=ratio_he, fuel_linear=fl, fuel_shear=fs, fuel_ratio=ratio_fuel,
                                selectivity_shear=hs/max(v[0] for v in fs.values()),
                                convolution_shear_band=conv_s, pass_c=pc,
                                helium_by_energy={f"{r['E_MeV']:g}": dict(linear=lin["He"]["energies"][f"{r['E_MeV']:g}"]["D_5ms"],
                                                                         shear=r["D_5ms"])
                                                  for r in sh["He"]["energies"].values()})
            fb = out["fields"].get(nm, {})
            out["all_three_at_best"] = bool(fb.get("pass_a") and fb.get("pass_b") and pc)
    out["any_field_a_and_b"] = [k for k, v in out["fields"].items() if v["pass_a"] and v["pass_b"]]
    return out


def finish(doc, rep, spent):
    if doc["units"]:
        doc["score"] = score(doc)
    doc["gpu_seconds_active"], doc["wall_seconds"] = spent
    doc["frozen_seconds_excluded"] = spent[1]-spent[0]
    doc["sources"] = {p.relative_to(ROOT).as_posix(): digest(p.read_bytes())
                      for p in (HERE, SCRIPTS/"t323_tracer.py", SCRIPTS/"t309_resonance.py", SCRIPTS/"t306_efield.py",
                                SCRIPTS/"t293_orbits.py", SCRIPTS/"t292_geometry.py", SCRIPTS/"t276_alpha.py")}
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
    p.add_argument("mode", choices=("gates", "run"))
    return run(p.parse_args().mode)


if __name__ == "__main__":
    raise SystemExit(main())
