"""T-309. Does the rotation-transit resonance of T-306 survive an energy spread and a sheared rotation?

Same kernel family: the sealed scripts/t293_orbits.py (kernel, collisions, sampling, strata, pairing) and
scripts/t306_efield.py (summaries, frozen-time clock). Cases, D and T, 2048 paired starts (4096 guiding centres) per
species, the T-293 strata and weights, windows to 20 ms:
(a) Maxwellian launch energies, linear field E = E_a r/a, E_a = +30, +60, +90 kV/m;
(b) mono-energetic 30 keV, non-rigid potentials at the +60 kV/m equivalent:
    log:  e Phi = kappa T ln n_eff(r), n_eff = 1 - (1-f) x^4, f = 0.2 (edge density 20% of peak; the kernel's
          1 - x^4 profile has n = 0 at the edge, where ln n diverges), kappa set so the mean radial field inside
          r = a/2, [Phi(0) - Phi(a/2)]/(a/2), equals that of the linear case (E_a/4); the field points outward;
    r4:   Phi = -Phi_e x^4 with the linear case's edge potential Phi_e = E_a a/2;
    both continued outside a with their edge field (C1);
(c) Maxwellian and the log potential together at the (a) field with the largest late rate.

Maxwellian: T = 30 keV, launch speed from the volume Maxwellian (E/T ~ Gamma(3/2)), Latin-hypercube in the
quantile. The kernel takes one collision rate and one time step per tracer, so the starts are split into 18
quantile bins (sixteenths, the last split at 0.97 and 0.99), each bin its own tracer with
  nu = b_perp(u)/u^2 (n/5e19)/tau0   (T-271 table, u = v/v(30 keV) at the bin's median quantile; at u = 1 this is
                                      the T-293 rate),
  step length 0.05 m at the bin's speed up to 1.25 v(30 keV), above that a fixed time step (that of 1.25 v), so the
  fastest bin steps about 0.10 m (T-306: 0.10 and 0.05 m agree at +60 kV/m); one fine Gaussian per step.
Within a bin the rate and step follow the bin's median speed, not each particle's (stated approximation).

Non-rigid potentials need the kernel's potential and its gradient changed. The sealed source is read, three text
blocks are replaced (device phi, the radial-field block of rhs, host Tracer.phi) plus four float64 constants, and the
result is compiled as its own Warp module (logs/t309/t309_kernel_<shape>.py keeps the generated source). Gate: in a
uniform straight tube a collisionless guiding centre must rotate at E_r/(r B) at three radii for linear, log and r4.

Streams: Philox cases 30-39 of the T-293 family (2,933,000-2,933,999); numpy seeds 2,936,000-2,936,099.
Regression: T-306 unit E60_0.1_T rerun through this driver's binned runner, bit for bit.

Modes (Rule W launcher, GPU slot): regress, run.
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
import warp as wp
from scipy.special import gammaincinv

SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
import t293_orbits as m  # noqa: E402
import t306_efield as t6  # noqa: E402
from c17_batches import ROOT, MIRROR, digest, encode  # noqa: E402
from t271_paths import coefficients, RES  # noqa: E402

HERE = Path(__file__).resolve()
OUT = ROOT/"findings/t309_resonance.json"
CACHE = ROOT/"logs/t309"
BACKUP = MIRROR/"t309"
DEVICE = m.DEVICE
g2 = m.g2

CASE0 = 30                      # Philox cases 30-39 -> 2,933,000-2,933,999
SEED0 = m.STREAM0+6000          # numpy seeds 2,936,000-2,936,099
CAP_S = 35*60.
T_KEV = 30.
T_END = 20e-3
SNAPS = t6.SNAP_TH
SPECIES = ("D", "T")
L0, X_STEP, L_MAX = .05, 1.25, .10
Q_EDGES = tuple(np.r_[np.arange(16)/16, .97, .99, 1.])
F_EDGE = .2
LOGQ = 1-F_EDGE
L16 = -math.log(1-LOGQ/16)
R_EDGES = tuple(np.arange(9)/8)           # launch radius / a
E_EDGES = (0., .5, 1., 1.5, 2.5, 4., 1e9)  # launch energy / T
PAIRS = ((5e-3, 2e-2), (1e-2, 2e-2))


def stream_range():
    return m.stream_of(CASE0, 0, 0), m.stream_of(CASE0+9, 9, 9)


# ---------------------------------------------------------------- potentials

def phi_host(shape, r, Ea, a):
    r = np.asarray(r, float)
    x = np.minimum(r/a, 1.)
    if shape == "linear":
        return np.where(r <= a, -Ea*r*r/(2*a), -Ea*(r-a/2))
    if shape == "log":
        A = Ea*a/(8*L16)
        return np.where(r <= a, A*np.log(1-LOGQ*x**4), A*math.log(F_EDGE)-Ea*LOGQ/(2*L16*F_EDGE)*(r-a))
    if shape == "r4":
        return np.where(r <= a, -Ea*r**4/(2*a**3), -Ea*a/2-2*Ea*(r-a))
    raise ValueError(shape)


def er_host(shape, r, Ea, a):
    """Radial field E_r = -dPhi/dr."""
    r = np.asarray(r, float)
    x = np.minimum(r/a, 1.)
    if shape == "linear":
        return Ea*x
    if shape == "log":
        return Ea*LOGQ*x**3/(2*L16*(1-LOGQ*x**4))
    if shape == "r4":
        return 2*Ea*x**3
    raise ValueError(shape)


def rotation_hz(shape, r, Ea, a, B=g2.BL):
    r = np.asarray(r, float)
    return er_host(shape, r, Ea, a)/(r*B)/(2*math.pi)


_DEV_PHI_OLD = """    if r <= a:
        return -Ea*r*r/(wp.float64(2.0)*a)
    return -Ea*(r-a*wp.float64(0.5))
"""
_DP_OLD = """    if Ea != wp.float64(0.0):
        if r <= a:
            dp1 = -Ea*X1/a
            dp2 = -Ea*X2/a
        else:
            dp1 = -Ea*X1/r
            dp2 = -Ea*X2/r
"""
_HOST_OLD = "        return np.where(r <= a, -E*r*r/(2*a), -E*(r-a/2))\n"
_CONST_ANCHOR = "vec8d = wp.types.vector(length=8, dtype=wp.float64)\n"

_NEW = {
    "log": (
        """    if r <= a:
        x = r/a
        return Ea*a/(wp.float64(8.0)*PL16)*wp.log(wp.float64(1.0)-PQ*x*x*x*x)
    return Ea*a/(wp.float64(8.0)*PL16)*PLNF-Ea*PQ/(wp.float64(2.0)*PL16*PF)*(r-a)
""",
        """    if Ea != wp.float64(0.0):
        g = wp.float64(0.0)
        if r <= a:
            x = r/a
            g = -Ea*PQ*x*x/(wp.float64(2.0)*PL16*a*(wp.float64(1.0)-PQ*x*x*x*x))
        else:
            g = -Ea*PQ/(wp.float64(2.0)*PL16*PF)/r
        dp1 = g*X1
        dp2 = g*X2
"""),
    "r4": (
        """    if r <= a:
        return -Ea*r*r*r*r/(wp.float64(2.0)*a*a*a)
    return -Ea*a*wp.float64(0.5)-wp.float64(2.0)*Ea*(r-a)
""",
        """    if Ea != wp.float64(0.0):
        g = wp.float64(0.0)
        if r <= a:
            g = -wp.float64(2.0)*Ea*r*r/(a*a*a)
        else:
            g = -wp.float64(2.0)*Ea/r
        dp1 = g*X1
        dp2 = g*X2
"""),
}


def patched_source(shape):
    src = (SCRIPTS/"t293_orbits.py").read_text(encoding="utf-8")
    consts = (f"PQ = wp.constant(wp.float64({LOGQ!r}))\nPL16 = wp.constant(wp.float64({L16!r}))\n"
              f"PF = wp.constant(wp.float64({F_EDGE!r}))\nPLNF = wp.constant(wp.float64({math.log(F_EDGE)!r}))\n")
    dev_phi, dp = _NEW[shape]
    for old, new in ((_DEV_PHI_OLD, dev_phi), (_DP_OLD, dp), (_HOST_OLD, "        return PHI_HOST(r, E, a)\n"),
                     (_CONST_ANCHOR, _CONST_ANCHOR+consts)):
        if src.count(old) != 1:
            raise ValueError(f"patch anchor not unique: {old[:40]!r}")
        src = src.replace(old, new)
    return src


_MODULES = {}


def kernel_module(shape):
    """The sealed T-293 module for 'linear'; a patched copy compiled as its own Warp module otherwise."""
    if shape == "linear":
        return m
    if shape not in _MODULES:
        src = patched_source(shape)
        name = f"t309_kernel_{shape}"
        CACHE.mkdir(parents=True, exist_ok=True)
        fname = CACHE/f"{name}.py"
        fname.write_text(src, encoding="utf-8")
        linecache.cache[str(fname)] = (len(src), None, src.splitlines(True), str(fname))
        mod = types.ModuleType(name)
        mod.__file__ = str(fname)
        mod.PHI_HOST = lambda r, E, a, _s=shape: phi_host(_s, r, E, a)
        sys.modules[name] = mod
        exec(compile(src, str(fname), "exec"), mod.__dict__)
        _MODULES[shape] = (mod, digest(src.encode()))
    return _MODULES[shape][0]


# ---------------------------------------------------------------- Maxwellian bins

_COEF = {}


def nu_of_u(sp, u):
    """Pitch-angle rate at peak density for speed u = v/v(30 keV): b_perp(u)/u^2 (n/5e19)/tau0."""
    if sp not in _COEF:
        _COEF[sp] = coefficients(sp)[:, 2].astype(float)
    b = np.interp(u*RES, np.arange(len(_COEF[sp])), _COEF[sp])
    return b/(u*u)*(m.N_PK/5e19)/m.TAU0_5E19[sp]


def energies(n, seed):
    """Latin-hypercube quantiles and E/T from the volume Maxwellian."""
    rng = np.random.default_rng(seed)
    q = (rng.permutation(n)+rng.uniform(0, 1, n))/n
    return q, gammaincinv(1.5, q)


def bins_for(sp, q, eT):
    """Per bin: start indices, representative speed u, collision rate, step length."""
    out = []
    for b in range(len(Q_EDGES)-1):
        lo, hi = Q_EDGES[b], Q_EDGES[b+1]
        k = np.nonzero((q >= lo) & (q < hi))[0]
        if not len(k):
            continue
        u = math.sqrt(gammaincinv(1.5, .5*(lo+hi)))
        L = L0 if u <= X_STEP else min(L0*u/X_STEP, L_MAX)
        out.append(dict(bin=b, starts=k, u=u, nu=float(nu_of_u(sp, u)), dt_m=L, fine_m=L))
    return out


# ---------------------------------------------------------------- runner

def build_unit(u, fig, a, S, sp_name):
    """Tracers for one unit: one per bin (mono: one bin). Rows interleave the paired partners as in T-293."""
    sp0 = m.species(sp_name)
    mod = kernel_module(u["shape"])
    trs = []
    for bi, b in enumerate(u["bins"]):
        k = b["starts"]
        v = b["u"]*sp0["v"]
        if u["maxwell"]:
            vk = np.sqrt(u["eT"][k])*sp0["v"]
            rows = m.paired_states(fig, dict(sp0, v=vk), S[k])
        else:
            rows = m.paired_states(fig, sp0, S[k])
        sp = dict(sp0, v=v, nu_pk=b["nu"])
        stream = m.stream_of(u["case"], u["spi0"]+bi//10, bi % 10) if "stream" not in b else b["stream"]
        tr = mod.Tracer(fig, sp, rows, a, Ea=u["field"], dt_m=b["dt_m"], nu_on=True, nu_mode=0, stream=stream,
                        fine_m=b["fine_m"], snap_t=u["snaps"])
        idx = np.empty(2*len(k), int)
        idx[0::2], idx[1::2] = 2*k, 2*k+1
        trs.append(dict(tr=tr, mod=mod, idx=idx, nst=int(math.ceil(u["t_end"]/tr.dt)), stream=stream))
    return trs


def assemble(parts, n):
    res = None
    for p, r in parts:
        if res is None:
            res = {k: np.zeros((n,)+np.shape(r[k])[1:], np.asarray(r[k]).dtype)
                   for k in ("state", "start", "ev", "cnt", "kick", "snap", "status")}
            res["steps_total"] = 0
        for k in ("state", "start", "ev", "cnt", "kick", "snap", "status"):
            res[k][p["idx"]] = r[k]
        res["steps_total"] += p["nst"]*p["tr"].n
    return res


def run_units(units, fig, a, starts, check, on_done, clock, chunk=1024):
    """All tracers of all units side by side, one CUDA stream each; on_done(unit, res) once a unit's bins end."""
    parts = []
    for ui, u in enumerate(units):
        for p in build_unit(u, fig, a, starts[u["sp"]], u["sp"]):
            p["unit"] = ui
            parts.append(p)
    wp.synchronize_device(DEVICE)
    streams = [wp.Stream(DEVICE) for _ in parts]
    left = [p["nst"] for p in parts]
    done = [False]*len(units)
    got = [[] for _ in units]
    t_prev = monotonic()
    while not all(done):
        for i, p in enumerate(parts):
            if left[i]:
                k = min(chunk, left[i])
                with wp.ScopedStream(streams[i], sync_enter=False):
                    p["mod"].launch_chunk(p["tr"], k)
                left[i] -= k
        wp.synchronize_device(DEVICE)
        now = monotonic()
        clock.add(now-t_prev)
        for ui, u in enumerate(units):
            if not done[ui] and all(left[i] == 0 for i, p in enumerate(parts) if p["unit"] == ui):
                done[ui] = True
                mine = [p for p in parts if p["unit"] == ui]
                res = assemble([(p, p["tr"].read()) for p in mine], 2*len(starts[u["sp"]]))
                on_done(u, res)
        check()
        t_prev = monotonic()


# ---------------------------------------------------------------- summaries

def binned(x, w, mask_all, key, edges):
    """Weighted mean, population fraction and share of the total in each bin of key."""
    tot = np.sum((w*x)[mask_all])
    wt = np.sum(w[mask_all])
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        k = mask_all & (key >= lo) & (key < hi)
        sw = np.sum(w[k])
        out.append(dict(lo=float(lo), hi=float(min(hi, 1e3)), n=int(k.sum()), population=float(sw/wt),
                        value=float(np.sum((w*x)[k])/sw) if sw > 0 else None,
                        share=float(np.sum((w*x)[k])/tot) if tot > 0 else None))
    return out


def concentration(rows):
    """Smallest population fraction of bins that carry half the transport (bins taken by value)."""
    rows = [r for r in rows if r["value"] is not None]
    rows = sorted(rows, key=lambda r: -r["value"])
    sh = pop = 0.
    for r in rows:
        sh += r["share"]
        pop += r["population"]
        if sh >= .5:
            return pop
    return pop


def summarise(res, labels, probs, eT, a):
    out = t6.summarise(res, labels, probs, SNAPS)
    lab, w, grp = t6.weights(labels, probs)
    allm = w > 0
    noband = allm & (lab != t6.BAND)
    R, r0 = t6.radii(res)
    x0 = r0/a
    eTp = np.repeat(eT, 2)
    late = {}
    for t1, t2 in PAIRS:
        d = R[:, SNAPS.index(t2)]-R[:, SNAPS.index(t1)]
        x = d*d/(2*(t2-t1))
        D_, se = t6.estimate(x, w, grp, allm)
        Dn, sen = t6.estimate(x, w, grp, noband)
        by = {nm: float(np.mean(x[lab == nm])) for nm in list(probs)+["control"]}
        late[f"{t1:g}-{t2:g}"] = dict(D=D_, se=se, D_no_band=Dn, se_no_band=sen, by_stratum=by,
                                      share_by_stratum={nm: probs[nm]*by[nm]/max(D_, 1e-300) for nm in probs},
                                      tail=t6.tail(x, w, allm), by_radius=binned(x, w, allm, x0, R_EDGES),
                                      by_energy=binned(x, w, allm, eTp, E_EDGES))
    out["late"] = late
    for tk in (5e-3, 2e-2):
        k = SNAPS.index(tk)
        x = (R[:, k]-r0)**2/(2*tk)
        out[f"by_radius_{tk:g}"] = binned(x, w, allm, x0, R_EDGES)
        out[f"by_energy_{tk:g}"] = binned(x, w, allm, eTp, E_EDGES)
    lr = late["0.01-0.02"]
    out["concentration_late"] = dict(radius=concentration(lr["by_radius"]), energy=concentration(lr["by_energy"]))
    return out


# ---------------------------------------------------------------- plan

def cases(fields=(3e4, 6e4, 9e4), shapes=("log", "r4")):
    out = []
    for ci, f in zip((1, 2, 3), (3e4, 6e4, 9e4)):
        if f in fields:
            out.append(dict(name=f"a_E{f/1e3:g}", group="a", shape="linear", maxwell=True, field=f, case=CASE0+ci))
    for ci, s in zip((4, 5), ("log", "r4")):
        if s in shapes:
            out.append(dict(name=f"b_{s}60", group="b", shape=s, maxwell=False, field=6e4, case=CASE0+ci))
    return out


def case_c(field):
    return dict(name=f"c_log{field/1e3:g}", group="c", shape="log", maxwell=True, field=field, case=CASE0+6)


def units_for(cs, pools):
    out = []
    for c in cs:
        for j, sp in enumerate(SPECIES):
            q, eT = pools[sp]["q"], pools[sp]["eT"]
            if c["maxwell"]:
                bins = bins_for(sp, q, eT)
            else:
                bins = [dict(bin=0, starts=np.arange(len(q)), u=1., nu=m.species(sp)["nu_pk"], dt_m=L0, fine_m=L0)]
            out.append(dict(c, key=f"{c['name']}_{sp}", sp=sp, spi0=4*j, bins=bins, eT=eT, t_end=T_END,
                            snaps=SNAPS))
    return out


def phase_estimate(units, lat, r_agg):
    chain = steps = 0.
    for u in units:
        v = m.species(u["sp"])["v"]
        for b in u["bins"]:
            ns = math.ceil(u["t_end"]*b["u"]*v/b["dt_m"])
            chain = max(chain, ns)
            steps += ns*2*len(b["starts"])
    return 1.1*max(chain*lat, steps/r_agg)


def choose(pools, lat, r_agg, budget):
    """Cut order of the brief: drop +90 kV/m, then the r4 profile. Phase 2 is (b) plus (c) at one field."""
    for fields, shapes in (((3e4, 6e4, 9e4), ("log", "r4")), ((3e4, 6e4), ("log", "r4")), ((3e4, 6e4), ("log",))):
        cs = cases(fields, shapes)
        p1 = units_for([c for c in cs if c["group"] == "a"], pools)
        p2 = units_for([c for c in cs if c["group"] == "b"]+[case_c(6e4)], pools)
        est = phase_estimate(p1, lat, r_agg)+phase_estimate(p2, lat, r_agg)
        if est <= budget:
            return fields, shapes, est, True
    return fields, shapes, est, False


# ---------------------------------------------------------------- gates

def rotation_gate(a):
    """Uniform straight tube, collisionless D: poloidal angle after N steps against E_r/(r B), radius held."""
    tub = m.synthetic_table(100., 1., [])
    D = m.species("D")
    out = {}
    ok = True
    for shape in ("linear", "log", "r4"):
        mod = kernel_module(shape)
        rs = np.array([.1, .25, .4])
        rows = m.state(tub, D, np.full(3, 10.), rs, np.zeros(3), np.full(3, .7))
        tr = mod.Tracer(tub, D, rows, a, Ea=6e4, dt_m=.05, nu_on=False)
        nst = 200    # largest angle about 1 rad (log profile at 0.4 m), no wrap of atan2
        tr.advance(nst)
        r = tr.read()
        ang = np.arctan2(r["state"][:, 2], r["state"][:, 1])
        B = g2.BL*m.field_host(tub, np.full(3, 10.), rs, np.zeros(3))[:, 1]
        want = er_host(shape, rs, 6e4, a)/(rs*B)*tr.dt*nst
        rel = np.abs(np.abs(ang)-want)/want
        dr = np.abs(np.hypot(r["state"][:, 1], r["state"][:, 2])-rs)
        good = bool(rel.max() < 1e-6 and dr.max() < 1e-9 and r["ev"][:, 6].max() < 1e-10)
        out[shape] = dict(r=rs, angle=ang, expected=want, rel_err=rel, dr=dr, energy=r["ev"][:, 6],
                          sign=np.sign(ang), passed=good)
        ok &= good
    signs = {s: out[s]["sign"].tolist() for s in out}
    out["same_direction"] = len({tuple(v) for v in signs.values()}) == 1
    out["passed"] = bool(ok and out["same_direction"])
    return out


def host_gates(pools):
    out = {}
    for sp in SPECIES:
        eT = pools[sp]["eT"]
        out[f"mean_E_over_T_{sp}"] = float(eT.mean())
        out[f"nu_u1_{sp}"] = [float(nu_of_u(sp, 1.)), m.species(sp)["nu_pk"]]
    a = .504
    xs = np.linspace(.01, 1.2, 240)*a
    out["log_mean_inner_field"] = float((phi_host("log", 0., 6e4, a)-phi_host("log", a/2, 6e4, a))/(a/2))
    out["linear_mean_inner_field"] = 6e4/4
    out["passed"] = bool(all(abs(out[f"mean_E_over_T_{sp}"]-1.5) < .03 for sp in SPECIES) and
                         all(abs(out[f"nu_u1_{sp}"][0]/out[f"nu_u1_{sp}"][1]-1) < 1e-4 for sp in SPECIES) and
                         abs(out["log_mean_inner_field"]/out["linear_mean_inner_field"]-1) < 1e-9 and
                         np.all(np.isfinite(phi_host("log", xs, 6e4, a))))
    return out


def rotation_table(a, worst=None):
    xs = np.array([.1, .2, .3, .4, .5, .6, .7, .8, .9, .95, 1.])
    tab = dict(x=xs.tolist(), B_T=g2.BL)
    for name, shape, f in (("linear30", "linear", 3e4), ("linear60", "linear", 6e4), ("linear90", "linear", 9e4),
                           ("log60", "log", 6e4), ("r4_60", "r4", 6e4)) + \
            ((("log_c", "log", worst),) if worst else ()):
        tab[name] = dict(field=f, f_kHz=(rotation_hz(shape, xs*a, f, a)/1e3).tolist(),
                         E_r_kV_m=(er_host(shape, xs*a, f, a)/1e3).tolist(),
                         phi_drop_kV=float((phi_host(shape, 0., f, a)-phi_host(shape, a, f, a))/1e3),
                         vE_over_v30_D_edge=float(er_host(shape, a, f, a)/g2.BL/m.species("D")["v"]))
    L = g2.geometry()["total"]
    tab["transit_kHz_30keV"] = {sp: m.species(sp)["v"]/L/1e3 for sp in SPECIES}
    tab["axis_m"] = L
    return tab


# ---------------------------------------------------------------- regression

def regression(fig, a, check, clock):
    """T-306 unit E60_0.1_T through build_unit/run_units (one bin) against its saved arrays."""
    ref = dict(np.load(t6.CACHE/"units"/"E60_0.1_T.npz"))
    P = m.pool("T", a, m.POOL_N, t6.SEED0+1)
    _, S, _ = m.stratify(P, dict(m.ALLOC), t6.SEED0+11)
    sp = m.species("T")
    u = dict(key="regression", sp="T", shape="linear", maxwell=False, field=6e4, case=t6.CASE0+1, spi0=1,
             t_end=5e-3, snaps=t6.snaps_for("T", 5e-3), eT=np.ones(len(S)),
             bins=[dict(bin=0, starts=np.arange(len(S)), u=1., nu=sp["nu_pk"], dt_m=.10, fine_m=.05)])
    got = {}
    run_units([u], fig, a, {"T": S}, check, lambda uu, res: got.setdefault("r", res), clock)
    new = t6.arrays(got["r"])
    same = {k: bool(np.array_equal(new[k], ref[k], equal_nan=True)) for k in ref}
    return dict(unit="T-306 E60_0.1_T", stream=m.stream_of(t6.CASE0+1, 1, 0), arrays_identical=same,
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
    ident = digest(b"".join((SCRIPTS/f).read_bytes() for f in
                            ("t309_resonance.py", "t306_efield.py", "t293_orbits.py", "t292_geometry.py")))
    udir = CACHE/"units"
    udir.mkdir(parents=True, exist_ok=True)
    all_keys = [f"{c['name']}_{sp}" for c in cases() for sp in SPECIES]+[f"c_{sp}" for sp in SPECIES]
    keys = ["regression", "gates"] if mode == "regress" else \
        ["regression", "gates", "timing_single", "timing_concurrent"]+all_keys+["write"]
    rep = RunReporter(title=f"t309_resonance {mode}", kind="generic", uses_gpu=True,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"t309_resonance_{mode}:{CACHE}", workers=1, workers_max=1)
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
                                            default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))))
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
    doc = dict(a_m=a, cap_s=CAP_S, T_keV=T_KEV, streams=list(stream_range()), seeds=[SEED0, SEED0+99],
               log_profile=dict(edge_density_fraction=F_EDGE, kappa_60=6e4*a/(8*L16)/(T_KEV*1e3)),
               units={}, stopped=None)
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
            return got["value"]
        reg = step("regression", lambda clock: regression(fig, a, check, clock))
        if not reg["passed"]:
            print(json.dumps(reg), flush=True)
            if mode == "regress":
                rep.close(state="finished", message="regression failed")
                return 1
            doc["stopped"] = "regression failed"
            return finish(doc, rep, spent)
        # pools: common starts and energies for every case
        pools, starts = {}, {}
        for j, sp in enumerate(SPECIES):
            P = m.pool(sp, a, m.POOL_N, SEED0+j)
            probs, S, labels = m.stratify(P, dict(m.ALLOC), SEED0+10+j)
            q, eT = energies(len(S), SEED0+20+j)
            pools[sp] = dict(probs=probs, labels=labels, q=q, eT=eT)
            starts[sp] = S
        doc["strata"] = {sp: dict(probs=pools[sp]["probs"], alloc=m.ALLOC) for sp in SPECIES}
        doc["bins"] = {sp: [dict(bin=b["bin"], n_starts=len(b["starts"]), u=b["u"], nu=b["nu"], dt_m=b["dt_m"])
                            for b in bins_for(sp, pools[sp]["q"], pools[sp]["eT"])] for sp in SPECIES}
        t0 = monotonic()
        for shape in ("log", "r4"):
            kernel_module(shape)
            wp.load_module(sys.modules[f"t309_kernel_{shape}"], device=DEVICE)
        doc["compile_seconds"] = monotonic()-t0
        doc["kernel_sources"] = {s: _MODULES[s][1] for s in _MODULES}

        def gates(clock):
            t1 = monotonic()
            out = dict(rotation=rotation_gate(a), host=host_gates(pools))
            clock.add(monotonic()-t1)
            out["passed"] = bool(out["rotation"]["passed"] and out["host"]["passed"])
            return out
        g = step("gates", gates)
        if mode == "regress":
            print(json.dumps(dict(regression=reg["passed"], gates=g["passed"], compile_s=doc["compile_seconds"],
                                  rotation={s: g["rotation"][s]["rel_err"] for s in ("linear", "log", "r4")},
                                  host=g["host"]), default=lambda o: o.tolist() if hasattr(o, "tolist") else o),
                  flush=True)
            rep.close(state="finished", message=f"regression {reg['passed']}, gates {g['passed']}")
            return 0 if g["passed"] else 1
        if not g["passed"]:
            doc["stopped"] = "gates failed"
            return finish(doc, rep, spent)
        doc["rotation"] = rotation_table(a)
        n = 2*sum(m.ALLOC.values())

        def timing(cnt):
            def fn(clock):
                rows = m.paired_states(fig, m.species("D"), starts["D"])
                sp = m.species("D")
                us = [dict(key=f"t{i}", sp="D", shape="linear", maxwell=False, field=6e4, case=CASE0+7+(cnt > 1),
                           spi0=i//10, t_end=2.5e-4 if cnt == 1 else 1e-4, snaps=(), eT=np.ones(len(rows)//2),
                           bins=[dict(bin=0, starts=np.arange(len(rows)//2), u=1., nu=sp["nu_pk"], dt_m=L0, fine_m=L0,
                                      stream=m.stream_of(CASE0+7+(cnt > 1), i//10, i % 10))]) for i in range(cnt)]
                tot = []
                run_units(us, fig, a, {"D": starts["D"]}, check, lambda u, res: tot.append(res["steps_total"]), clock)
                return dict(units=cnt, steps=sum(tot), active_seconds=clock.active,
                            steps_per_second=sum(tot)/clock.active)
            return fn
        step("timing_single", timing(1))
        step("timing_concurrent", timing(12))
        lat = n/doc["timing_single"]["steps_per_second"]
        r_agg = doc["timing_concurrent"]["steps_per_second"]
        fields, shapes, est, fits = choose(pools, lat, r_agg, .95*CAP_S-spent[0])
        doc["plan"] = dict(fields=list(fields), shapes=list(shapes), estimate_s=est, fits=fits, latency_s_per_step=lat,
                           concurrent_steps_per_second=r_agg, spent_before_production_s=spent[0])
        if not fits:
            doc["stopped"] = f"estimate {est:.0f} s exceeds the cap after both cuts; nothing run"
            return finish(doc, rep, spent)
        cs = cases(fields, shapes)
        for c in cases():
            if c not in cs:
                for sp in SPECIES:
                    rep.unit_done("Units", f"{c['name']}_{sp}", already=True)
        arrays_all = {}

        def run_phase(units, label):
            todo = []
            for u in units:
                got = cached(u["key"])
                if got is None:
                    todo.append(u)
                    rep.unit_started("Units", u["rkey"])
                else:
                    rep.unit_done("Units", u["rkey"], already=True)
                    spent[0] += got["seconds"]
                    spent[1] += got["wall_seconds"]
                    doc["units"][u["key"]] = got["value"]
            if not todo:
                return
            need = phase_estimate(todo, lat, r_agg)
            if spent[0]+need > CAP_S:
                raise StopIteration(f"GPU cap: {label} needs about {need:.0f} s with {spent[0]:.0f} s spent")
            clock = t6.Clock()
            mark = [0., 0.]

            def done(u, res):
                act, wall = clock.active-mark[0], clock.wall-mark[1]
                mark[0], mark[1] = clock.active, clock.wall
                pl = pools[u["sp"]]
                val = summarise(res, pl["labels"], pl["probs"], pl["eT"] if u["maxwell"] else np.ones(len(pl["eT"])), a)
                val.update(case=u["name"], shape=u["shape"], maxwell=u["maxwell"], field_V_m=u["field"],
                           done_after_active_s=clock.active)
                arr = t6.arrays(res)
                arr["eT"] = pl["eT"]
                save(u["key"], val, act, wall, arr)
                rep.unit_done("Units", u["rkey"])
                spent[0] += act
                spent[1] += wall
                doc["units"][u["key"]] = val
            rep.set_activity(f"{label}: {len(todo)} units together")
            run_units(todo, fig, a, starts, check, done, clock)
            spent[0] += clock.active-mark[0]
            spent[1] += clock.wall-mark[1]
        p1 = units_for([c for c in cs if c["group"] == "a"], pools)
        for u in p1:
            u["rkey"] = u["key"]
        run_phase(p1, "phase 1 (a)")
        late = {c["field"]: np.mean([doc["units"][f"{c['name']}_{sp}"]["late"]["0.01-0.02"]["D"] for sp in SPECIES])
                for c in cs if c["group"] == "a"}
        worst = max(late, key=late.get)
        doc["worst_field"] = dict(field_V_m=worst, late_rates=late)
        p2 = units_for([c for c in cs if c["group"] == "b"]+[case_c(worst)], pools)
        for u in p2:
            u["rkey"] = f"c_{u['sp']}" if u["group"] == "c" else u["key"]
        run_phase(p2, "phase 2 (b, c)")
        doc["rotation"] = rotation_table(a, worst)
    except StopIteration as exc:
        doc["stopped"] = str(exc)
    except InterruptedError:
        rep.close(state="paused", message="resume at the first unfinished unit")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    return finish(doc, rep, spent)


# ---------------------------------------------------------------- scoring

T306_LATE = None


def t306_late():
    s = json.loads((ROOT/"findings/t306_score.json").read_text())["increments"]
    return {sp: s[f"E60_0.05_{sp}"]["0.01-0.02"]["D"] for sp in SPECIES}


def forecast(doc):
    ref = t306_late()
    f = dict(t306_late_60=ref)

    def late(name, sp):
        u = doc["units"].get(f"{name}_{sp}")
        return None if u is None else u["late"]["0.01-0.02"]["D"]
    a60 = [late("a_E60", sp) for sp in SPECIES]
    if all(v is not None for v in a60):
        r = [v/ref[sp] for v, sp in zip(a60, SPECIES)]
        f["spread_cuts_by_a_third"] = dict(ratio=r, hit=all(x <= 2/3 for x in r))
    for s in ("log", "r4"):
        b = [late(f"b_{s}60", sp) for sp in SPECIES]
        if all(v is not None for v in b):
            r = [v/ref[sp] for v, sp in zip(b, SPECIES)]
            f[f"shear_{s}_cuts_by_a_third"] = dict(ratio=r, hit=all(x <= 2/3 for x in r))
    cname = [k.rsplit("_", 1)[0] for k in doc["units"] if k.startswith("c_")]
    if cname:
        c = [late(cname[0], sp) for sp in SPECIES]
        f["together_0.05_0.09"] = dict(value=c, hit=all(.05 <= v <= .09 for v in c))
        conc = [doc["units"][f"{cname[0]}_{sp}"]["concentration_late"] for sp in SPECIES]
        f["shell_and_energy_band"] = dict(value=conc, hit=all(x["radius"] <= 1/3 and x["energy"] <= 1/3 for x in conc),
                                          rule="bins carrying half the late transport hold at most a third of ions")
        v = max(c)
        f["threshold"] = dict(value=c, outcome="parks thermal confinement for 30-90 kV/m" if v > .1 else
                              ("clears it for the alpha and equilibrium questions" if v < .06 else "between"))
    return f


def finish(doc, rep, spent):
    if doc["units"]:
        doc["forecast"] = forecast(doc)
    doc["gpu_seconds_active"], doc["wall_seconds"] = spent
    doc["frozen_seconds_excluded"] = spent[1]-spent[0]
    doc["sources"] = {p.relative_to(ROOT).as_posix(): digest(p.read_bytes())
                      for p in (HERE, SCRIPTS/"t306_efield.py", SCRIPTS/"t293_orbits.py", SCRIPTS/"t292_geometry.py")}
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
