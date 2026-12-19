"""T-316 (GPU). Can helium reach a cheap enough extraction radius on the rotating line? (notes/t310_options.md 6.2)

Settings: inner-edge K_D 220/260/320 keV at T_e 24 keV, 220/260 at T_e 21.6; the inner, middle and outer of the 16
equal-area shells of T-313 (indices 0, 8, 15); 5% ash in the potential (T-313's primary case). Barriers x_s(b) and
shells are imported from scripts/t313_centrifugal_veto.py (not re-derived).

Kernel `walk`: T-279's `advance` line for line (Philox counter = (path, step, stream, rate), Box-Muller, Ito update,
velocity cap) with M nested coincident masks u^2 >= x_s(b) + b k at b = b_a = 1.25, 1.5, 1.75, 2, 2.5 and the
throat control 8.333, each with its own first-hit step and squared speed at the hit (common noise across masks).
x_s(b) <= x_s(b_a) on 1 <= b <= b_a is checked per family, so the single face at b_a is the escape envelope.
  He2+ : t297_alpha_te.tables_te(T_e) (collisions on D, T at T_i and electrons at T_e, the 45 keV handoff absent),
         births from the two-temperature stationary density in speed with isotropic pitch; clock tau* (t276).
  D, T : the T-271 tables (D/T background, no electron drag or diffusion: neglected electron corrections),
         Maxwellian births exactly as t279_paths.sample; clock tau0 of T-313.
8 x 65,536 paths per family at 256/512/1024 steps per own tau0 for 32 tau0; 2048 added on rows that decide the 5%
ash boundary or the 78 s fuel line within 10%. Lifetimes: T-274 ladder (16-32 tau0 window, a + b sqrt(h), batch
jackknife); rows with fewer than 100 hits per level get a one-sided 95% upper rate from the 8-32 tau0 exposure
(a lower lifetime bound, never an infinite lifetime); rows emptied before 32 tau0 get the mean first-hit time.

Gates (a failure makes the result PRELIMINARY): (1) zero-depth cone fraction 1 - sqrt(1 - 1/b); (2) analytic
birth fraction at finite x for every family and mask (3 SE, exact binomial tails for small counts); (3) closed He
moments with all baths at T_i (2nd 1.5 +- .03, 4th 3.75 +- .17); (4) two-temperature stationary density (closed He
at T_e 24 and 21.6: mean y and y^2 within 4 SE of the exact density); (5) T-286 fuel regression (x 6, R_T 5, R_p .3,
D: 1149.7 tau0 within 3%); (6) classwise particle and energy sums (every path in exactly one class per mask);
(7) at the deciding rows the rate changes by at most 5% between windows and under refinement.
Checks (reported): the kernel against t279_paths.sample bit for bit; nesting order of first hits; one helium row
with the electrons removed against the T-313 finite-volume ruler (same tensor).

Streams: 3,160,000 + 100 family + batch (seed = stream); gates 3,169,000+. Nothing else uses 3,160,000-3,169,999
(T-311 3,110,000-3,112,xxx; T-308 3,080,000-3,089,999).
Modes (Rule W launcher, GPU slot): run (gates, trial unit and projected total, production, extras, score) | score.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from functools import lru_cache
from pathlib import Path
from time import monotonic

import numpy as np
import warp as wp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from c17_batches import ROOT, MIRROR, commit, digest, encode
import t271_paths as tp
from t271_paths import philox, uniform, RES
import t274_ladder as tl
import t276_alpha as ta
import t279_paths as t9
import t297_alpha_te as t7
import t313_centrifugal_veto as t3

HERE = Path(__file__).resolve()
SCRIPTS = HERE.parent
CODE = [HERE, *(SCRIPTS/f"{n}.py" for n in ("t271_paths", "t274_ladder", "t276_alpha", "t279_paths",
                                             "t297_alpha_te", "t313_centrifugal_veto", "c17_batches"))]
CACHE = ROOT/"logs/t316"
BACKUP = MIRROR/"t316"
OUT = ROOT/"findings/t316_rotor_ash.json"
T313 = ROOT/"findings/t313_centrifugal_veto.json"
T305 = ROOT/"findings/t305_electrons.json"

STREAM0 = 3_160_000
GATE0 = 3_169_000
SETTINGS = ((220., 24.), (260., 24.), (320., 24.), (220., 21.6), (260., 21.6))
NS = 16
SHELLS = (("inner", 0), ("middle", 8), ("outer", 15))
BA = (1.25, 1.5, 1.75, 2., 2.5, t3.R_NECK)
SPECIES = ("D", "T", "He")
ASH = .05
RATES = (256, 512, 1024)
EXTRA = 2048
BATCH, BATCHES, DURATION = 65536, 8, 32
TIMES = (0, 8, 16, 24, 32)
FIT_MIN = 100                       # hits per level in the 16-32 window for a ladder fit
DEPLETED = 1000                     # fewer alive at 32 tau0 than this: mean first-hit time
GPU_CAP = 1800.
LAUNCH = 512                        # steps per kernel launch (the Philox counter is the absolute step)
FUEL_FLOOR = 78.
NEAR = .10                          # 2048 on rows within 10% of a decision line
REG = dict(name="reg_t286_x6_rp0.3_D", species="D", rt=5., rp=.3, x=6., value=1149.7, tol=.03, batches=24)
TAU0_S = {"D": t3.TAU0["D"], "T": t3.TAU0["T"], "He": ta.tau_star()}
TOP = {"D": 12., "T": 12., "He": ta.ULIM}


# ---------------------------------------------------------------- families, masks, tables

def families():
    out, f = {}, 0
    for kd, te in SETTINGS:
        for sh, idx in SHELLS:
            for s in SPECIES:
                out[f"k{kd:g}_te{te:g}_{sh}_{s}"] = dict(kd=kd, te=te, shell=sh, index=idx, species=s,
                                                       table="He_e" if s == "He" else s, fam=f, batches=BATCHES)
                f += 1
    out["noe_k320_te24_middle_He"] = dict(kd=320., te=24., shell="middle", index=8, species="He", table="He_noe",
                                          fam=f, batches=BATCHES)
    out[REG["name"]] = dict(species="D", table="D", fam=f+1, batches=REG["batches"],
                            masks=[(REG["rt"], REG["rp"], REG["x"])])
    return out


FAMILIES = families()


def shell_kd(kd, index):
    return kd*float(t3.shells(NS)[index])/t3.RI**2


def masks(c):
    """[(R_T, R_p, x)] in nesting order (each a superset of the next)."""
    if "masks" in c:
        return [tuple(m) for m in c["masks"]]
    k = shell_kd(c["kd"], c["index"])
    return [(b, b, t3.barriers(b, k, c["te"], ASH)[c["species"]]) for b in BA]


def envelope_ok(c):
    """x_s(b) <= x_s(b_a) on 1 <= b <= b_a (81 points, as T-313), so the face at b_a is the escape envelope."""
    if "masks" in c:
        return True
    k = shell_kd(c["kd"], c["index"])
    return all(max(t3.barriers(b, k, c["te"], ASH)[c["species"]] for b in np.linspace(1., ba, 81))
               <= t3.barriers(ba, k, c["te"], ASH)[c["species"]]+1e-12 for ba in BA)


@lru_cache(maxsize=None)
def table(name, te=30.):
    """FP32 (A, C, B) on u = 0..TOP at RES per unit."""
    if name in ("D", "T"):
        return tp.coefficients(name)
    if name == "He_e":
        return t7.tables_te(te)[0]
    if name == "He_noe":                    # the T-271 D/T reference for helium: no electron bath
        u = np.arange(int(ta.ULIM*RES)+1)/RES
        return t7.triples_te(u, te)[1:].sum(0).astype(np.float32)
    raise ValueError(name)


# ---------------------------------------------------------------- two-temperature stationary density

@lru_cache(maxsize=None)
def stationary(te, top=10., n=400001):
    """Grid density of the closed He speed process, m = 2 u^2 exp(phi) / C, phi' = 2 mu / C - 2 / u (t297)."""
    u = np.linspace(1e-6, top, n)
    tr = t7.triples_te(u, te).sum(0)
    A, C, B = tr[:, 0], tr[:, 1], tr[:, 2]
    g = 2*(-A*u+B/u)/C-2/u
    phi = np.r_[0., np.cumsum(.5*(g[1:]+g[:-1])*np.diff(u))]
    pdf = 2*u*u*np.exp(phi-phi.max())/C
    cdf = np.r_[0., np.cumsum(.5*(pdf[1:]+pdf[:-1])*np.diff(u))]
    z = cdf[-1]
    pdf, cdf = pdf/z, cdf/z
    w = np.r_[np.diff(u), 0.]*.5+np.r_[0., np.diff(u)]*.5
    return dict(u=u, pdf=pdf, cdf=cdf, mean_y=float(np.sum(w*pdf*u**2)), mean_y2=float(np.sum(w*pdf*u**4)))


def birth_fraction_he(te, rt, rp, x):
    """Analytic isotropic prompt-loss fraction of the stationary density (quadrature over the grid)."""
    s = stationary(te)
    w = np.r_[np.diff(s["u"]), 0.]*.5+np.r_[0., np.diff(s["u"])]*.5
    return float(np.sum(w*s["pdf"]*ta.prompt_probability(s["u"]**2, x, rt, rp)))


def births(c, seed, n):
    """Fuel and electron-free helium: t279_paths.sample's Maxwellian; helium: the stationary density."""
    rng = np.random.default_rng(seed)
    if c["species"] != "He" or c["table"] == "He_noe" or c.get("maxwell"):
        return rng.standard_normal((n, 3))/np.sqrt(2.)
    s = stationary(c["te"])
    u = np.interp(rng.random(n), s["cdf"], s["u"])
    mu = 2*rng.random(n)-1
    ph = 2*math.pi*rng.random(n)
    r = np.sqrt(1-mu*mu)
    return np.column_stack([r*np.cos(ph), r*np.sin(ph), mu])*u[:, None]


def lost_host(v, mk):
    """Host FP64 birth test per mask, T-279 expression order."""
    return np.column_stack([t9.lost_np(v, rt, rp, x, False) for rt, rp, x in mk])


# ---------------------------------------------------------------- kernel

@wp.kernel
def walk(vs: wp.array(dtype=wp.vec3), hit: wp.array2d(dtype=int), yex: wp.array2d(dtype=float),
         bad: wp.array(dtype=int), table: wp.array(dtype=wp.vec3), top: float, mrt: wp.array(dtype=float),
         mrp: wp.array(dtype=float), mx: wp.array(dtype=float), M: int, stream: int, rate: int, start: int,
         n: int, dt: float):
    i = wp.tid()
    if bad[i] != 0:
        return
    live = int(0)
    for mm in range(M):
        if hit[i, mm] < 0:
            live = live+1
    if live == 0:
        return
    v = vs[i]
    for j in range(n):
        a = wp.dot(v, v)
        pos = wp.sqrt(a)*float(wp.static(RES))
        if pos >= top:
            bad[i] = 1
            break
        kk = int(pos)
        f = pos-float(kk)
        z = table[kk]*(1.0-f)+table[kk+1]*f
        p = wp.sqrt(z[1]*dt)
        t = wp.sqrt(z[2]*dt)
        u0, u1, u2, u3 = philox(i, start+j, stream, rate)
        radius = wp.sqrt(-2.0*wp.log(uniform(u0)))
        phase = 6.283185307179586*uniform(u1)
        gx = radius*wp.cos(phase)
        gy = radius*wp.sin(phase)
        gz = wp.sqrt(-2.0*wp.log(uniform(u2)))*wp.cos(6.283185307179586*uniform(u3))
        g = wp.vec3(gx, gy, gz)
        v = v*(1.0-z[0]*dt+(p-t)*wp.dot(g, v)/wp.max(a, 1.e-20))+g*t
        k = v[0]*v[0]+v[1]*v[1]
        for mm in range(M):
            if hit[i, mm] < 0:
                if v[2]*v[2]-(mrt[mm]-1.0)*k >= 0.0:
                    if v[2]*v[2]-(mrp[mm]-1.0)*k >= mx[mm]:
                        hit[i, mm] = start+j+1
                        yex[i, mm] = wp.dot(v, v)
                        live = live-1
        if live == 0:
            break
    vs[i] = v


class Clock:
    """Active GPU seconds (T-308): a launch longer than three times the median of the last 30 (and 1 s) counts
    only up to that bound, so time frozen by the launcher for another job is not charged."""

    def __init__(self):
        self.rounds, self.active, self.wall = [], 0., 0.

    def add(self, el):
        self.wall += el
        if len(self.rounds) >= 5:
            self.active += min(el, max(3*float(np.median(self.rounds[-30:])), 1.))
        else:
            self.active += el
        self.rounds.append(el)


def run_paths(v0, mk, tab, top, stream, rate, duration, check, clock=None, device="cuda:0"):
    """Advance until 32 tau0. Returns hit (n, M) (-1 alive, 0 at birth, else step), yex, final velocities."""
    n, M = len(v0), len(mk)
    hit0 = np.where(lost_host(v0, mk), 0, -1).astype(np.int32)
    vs = wp.array(np.asarray(v0, np.float32), dtype=wp.vec3, device=device)
    hit = wp.array(hit0, dtype=int, device=device)
    yex = wp.zeros((n, M), dtype=float, device=device)
    bad = wp.zeros(n, dtype=int, device=device)
    tb = wp.array(tab, dtype=wp.vec3, device=device)
    mrt, mrp, mx = (wp.array(np.array([m[j] for m in mk], np.float32), dtype=float, device=device)
                    for j in range(3))
    total = duration*rate
    for start in range(0, total, LAUNCH):
        check()
        t0 = monotonic()
        wp.launch(walk, dim=n, inputs=[vs, hit, yex, bad, tb, float(top*RES), mrt, mrp, mx, M, int(stream),
                                       int(rate), start, min(LAUNCH, total-start), 1./rate], device=device)
        wp.synchronize_device(device)
        if clock is not None:
            clock.add(monotonic()-t0)
    h, y, fin = hit.numpy(), yex.numpy().astype(float), vs.numpy().astype(float)
    if bad.numpy().any() or not np.isfinite(fin).all():
        raise ValueError(f"velocity range: {int(bad.numpy().sum())} paths")
    return h, y, fin


# ---------------------------------------------------------------- unit tallies

def tally(h, yex, v0, fin, rate, mk):
    """Per mask: alive counts at 0/8/16/24/32 tau0, classes (birth, four windows, alive) with particle and energy
    sums, 8-32 exposure, first-hit time sum, exit energy and excess over the barrier."""
    y0, yf = np.sum(v0*v0, 1), np.sum(fin*fin, 1)
    out = []
    for m, (rt, rp, x) in enumerate(mk):
        s = h[:, m].astype(np.int64)
        classes = [s == 0]+[(s > a*rate) & (s <= b*rate) for a, b in zip(TIMES, TIMES[1:])]+[s < 0]
        member = np.sum(classes, 0)
        e = np.where(s == 0, y0, np.where(s < 0, yf, yex[:, m]))
        cn = [int(c.sum()) for c in classes]
        ce = [float(e[c].sum()) for c in classes]
        tt = np.where(s > 0, s/rate, np.inf)
        alive8 = (s < 0) | (s > 8*rate)
        expo = float(np.sum(np.where(s < 0, 24., np.minimum(tt, 32.)-8.)[alive8]))
        exc = [float((yex[c, m]-x).sum()) for c in classes[1:5]]
        out.append(dict(R_T=rt, R_p=rp, x=x, counts=[int(((s < 0) | (s > t*rate)).sum()) for t in TIMES],
                        class_n=cn, class_e=ce, partition=bool(np.all(member == 1)) and sum(cn) == len(s),
                        energy_sum_ok=bool(abs(sum(ce)-float(e.sum())) <= 1e-9*max(1., abs(float(e.sum())))),
                        exposure_8_32=expo, hit_time_sum=float(tt[np.isfinite(tt)].sum()),
                        n_hit=int(np.isfinite(tt).sum()), exit_excess_sum=exc))
    order = 0
    for m in range(len(mk)-1):
        a = np.where(h[:, m] < 0, np.iinfo(np.int64).max, h[:, m].astype(np.int64))
        b = np.where(h[:, m+1] < 0, np.iinfo(np.int64).max, h[:, m+1].astype(np.int64))
        order += int(np.sum(b < a))
    return dict(masks=out, nesting_violations=order, n=len(s), birth_mean_y=float(y0.mean()),
                updates=int(np.sum(np.where(h.min(1) >= 0, h.max(1), DURATION*rate))))


def stream_of(c, batch):
    if not 0 <= batch < 100:
        raise ValueError(batch)
    return STREAM0+100*c["fam"]+batch


def solve(key, check, clock=None, device="cuda:0", n=BATCH, duration=DURATION):
    name, rate, batch = key.split("/")
    rate, batch = int(rate), int(batch)
    if name.startswith("gate_"):
        return solve_gate(name, rate, batch, check, clock, device, n)
    c = FAMILIES[name]
    mk = masks(c)
    s = stream_of(c, batch)
    v0 = births(c, s, n)
    h, y, fin = run_paths(v0, mk, table(c["table"], c.get("te", 30.)), TOP[c["species"]], s, rate, duration,
                          check, clock, device)
    return tally(h, y, v0, fin, rate, mk)


# ---------------------------------------------------------------- GPU gates

GATE_UNITS = {"gate_closed_te30": (30., "maxwell", 4), "gate_stat_te24": (24., "stationary", 8),
              "gate_stat_te21.6": (21.6, "stationary", 8), "gate_bitwise_t279": (None, "t279", 32)}


def solve_gate(name, rate, batch, check, clock, device, n):
    te, kind, dur = GATE_UNITS[name]
    s = GATE0+100*list(GATE_UNITS).index(name)+10*RATES.index(rate)+batch
    if kind == "t279":
        # the kernel against T-279's sampler on one fresh stream: R_T 5, R_p .3, x 6, D
        mk = [(REG["rt"], REG["rp"], REG["x"])]
        c = dict(species="D", table="D")
        v0 = births(c, s, n)
        h, _, fin = run_paths(v0, mk, table("D"), TOP["D"], s, rate, dur, check, clock, device)
        t0 = monotonic()
        ref, rfin = t9.sample("D", REG["rt"], REG["rp"], REG["x"], False, rate, s, s, check, device, size=n,
                              duration=dur)
        if clock is not None:
            clock.add(monotonic()-t0)
        return dict(kind=kind, identical_hits=bool(np.array_equal(h[:, 0], ref)),
                    differing_paths=int(np.sum(h[:, 0] != ref)), identical_final=bool(np.array_equal(fin, rfin)),
                    hits=int((h[:, 0] > 0).sum()))
    c = dict(species="He", table="He_e", te=te, maxwell=kind == "maxwell")
    v0 = births(c, s, n)
    mk = [(1., 1., 1e9)]                      # closed: escape impossible
    h, _, fin = run_paths(v0, mk, table("He_e", te), TOP["He"], s, rate, dur, check, clock, device)
    y = np.sum(fin*fin, 1)
    G = 16
    gy = y.reshape(G, -1).mean(1)
    gy2 = (y*y).reshape(G, -1).mean(1)
    return dict(kind=kind, te=te, duration=dur, escaped=int((h >= 0).sum()), mean_y=float(y.mean()),
                mean_y2=float((y*y).mean()), se_y=float(gy.std(ddof=1)/math.sqrt(G)),
                se_y2=float(gy2.std(ddof=1)/math.sqrt(G)), birth_mean_y=float(np.sum(v0*v0, 1).mean()))


def gate_keys():
    out = [f"{g}/{r}/0" for g in GATE_UNITS if g != "gate_bitwise_t279" for r in (256, 1024)]
    return out+["gate_bitwise_t279/256/0"]


def base_keys():
    out = []
    for name, c in FAMILIES.items():
        out += [f"{name}/{r}/{b}" for r in RATES for b in range(c["batches"])]
    return out


def extra_candidates():
    return [f"{n}/{EXTRA}/{b}" for n, c in FAMILIES.items() if c.get("species") in ("He", "D") and "kd" in c
            and c["table"] != "He_noe" for b in range(BATCHES)]


def work(key):
    name, rate, _ = key.split("/")
    dur = GATE_UNITS[name][2] if name.startswith("gate_") else DURATION
    return int(rate)*dur*(2 if name == "gate_bitwise_t279" else 1)


# ---------------------------------------------------------------- storage

def code_identity():
    return digest("\n".join(digest(p.read_bytes()) for p in CODE).encode())


def unit_path(key):
    return CACHE/"units"/(key.replace("/", "_")+".json")


def load(key):
    p = unit_path(key)
    return json.loads(p.read_bytes()) if p.exists() else None


def clean(o):
    """NaN and infinities as null (JSON)."""
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (float, np.floating)):
        return float(o) if math.isfinite(o) else None
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


def save(key, doc):
    data = encode(clean(doc))
    commit(unit_path(key), data)
    commit(BACKUP/"units"/unit_path(key).name, data)
    return doc


# ---------------------------------------------------------------- lifetimes

def chi2_upper(k, q=.95):
    from scipy.stats import chi2
    return float(chi2.ppf(q, 2*k+2)/2)


def lifetime(units_by_rate, mask):
    """units_by_rate[rate] = list of unit tallies (batch order). Lifetime in own tau0 with its kind."""
    rates = sorted(units_by_rate)
    per = {r: np.array([u["masks"][mask]["counts"] for u in units_by_rate[r]], float) for r in rates}
    pooled = {r: per[r].sum(0) for r in rates}
    fine = rates[-1]
    us = units_by_rate[fine]
    m = [u["masks"][mask] for u in us]
    out = dict(rates=rates, pooled={str(r): pooled[r].tolist() for r in rates}, x=m[0]["x"], R=m[0]["R_T"])
    n_born = pooled[fine][0]
    exits = np.sum([q["class_n"] for q in m], 0)
    exc = np.sum([q["exit_excess_sum"] for q in m], 0)
    ce = np.sum([q["class_e"] for q in m], 0)
    hit_n = exits[1:5].sum()
    out["exit_mean_y"] = float(ce[1:5].sum()/hit_n) if hit_n else None
    out["exit_mean_excess"] = float(exc.sum()/hit_n) if hit_n else None
    out["birth_lost"] = int(exits[0])
    hits = {r: pooled[r][2]-pooled[r][4] for r in rates}
    if min(pooled[r][4] for r in rates) < DEPLETED:
        c = pooled[fine]
        for i in (2, 1, 0):                     # latest 8 tau0 window that still ends with DEPLETED alive
            if c[i+1] >= DEPLETED and c[i] > c[i+1]:
                tau = 8/math.log(c[i]/c[i+1])
                rel = tau/8*math.sqrt(1/c[i+1]-1/c[i])
                out.update(kind=f"window_{8*i}_{8*i+8}", tau=float(tau), se=float(tau*rel), rel_se=float(rel),
                           note="emptied before 32 tau0: decay rate of the latest populated window, finest rate")
                return out
        tsum = sum(q["hit_time_sum"] for q in m)
        alive = pooled[fine][4]
        out.update(kind="depleted", tau=float((tsum+32*alive)/max(n_born, 1)), se=None,
                   note="mean first-hit time from birth (32 tau0 for survivors); used for selectivity only")
        return out
    if min(hits.values()) >= FIT_MIN:
        levels, fits = tl.gpu_fits(rates, [pooled[r] for r in rates])
        jk = tl.jackknife(rates, [per[r] for r in rates])
        f = fits[tl.HEADLINE]
        se = max(jk[tl.HEADLINE], f["se"])
        lv = levels[-1]
        c = pooled[fine]
        early = 8/math.log(c[1]/c[2]) if c[1] > c[2] else math.inf
        out.update(kind="ladder", tau=float(f["intercept"]), se=float(se), se_jackknife=jk[tl.HEADLINE],
                   se_formal=f["se"], chi2_per_dof=f["chi2_per_dof"],
                   levels=[dict(rate=r, tau=q["lifetime"], se=q["se"], hits_16_32=int(hits[r]))
                           for r, q in zip(rates, levels)],
                   finest_over_fit=float(lv["lifetime"]/f["intercept"]),
                   window_8_16_over_16_32=float(early/lv["lifetime"]), late_ratio=float(lv["late_ratio"]))
        return out
    k = int(sum(q["class_n"][2]+q["class_n"][3]+q["class_n"][4] for q in m))
    expo = float(sum(q["exposure_8_32"] for q in m))
    up = chi2_upper(k)/expo
    out.update(kind="lower_bound", tau=float(1/up), se=None, hits_8_32=k, exposure_tau0=expo,
               upper_rate_95=float(up), hits_16_32_per_level={str(r): int(hits[r]) for r in rates})
    return out


# ---------------------------------------------------------------- rulers (T-313 tables, same spline)

@lru_cache(maxsize=None)
def t313():
    return json.loads(T313.read_bytes())


def ruler(species, R, x):
    """T-313's ln tau - x cubic spline rebuilt from its stored rows; lifetime in seconds (T-313 tau0)."""
    from scipy.interpolate import CubicSpline
    rows = t313()["tables"].get(f"{species}_R{R:g}")
    if rows is None:
        return None
    rows = rows["rows"]
    xs = np.array([q["x"] for q in rows])
    if not xs[0] <= x <= xs[-1]:
        return None
    sp = CubicSpline(xs, [math.log(q["tau"])-q["x"] for q in rows])
    return math.exp(float(sp(x))+x)*t3.TAU0[species]


# ---------------------------------------------------------------- scoring

def collect(units):
    """units: key -> tally. Returns per family the lifetime of every mask in seconds."""
    by = {}
    for key, u in units.items():
        name, rate, batch = key.split("/")
        if name.startswith("gate_") or u.get("skipped"):
            continue
        by.setdefault(name, {}).setdefault(int(rate), []).append((int(batch), u))
    res = {}
    for name, d in by.items():
        c = FAMILIES[name]
        d = {r: [u for _, u in sorted(v, key=lambda q: q[0])] for r, v in d.items()}
        d = {r: v for r, v in d.items() if len(v) == c["batches"]}      # a rate cut short by the cap is dropped
        if not all(r in d for r in RATES):
            continue
        rows = []
        for m in range(len(d[min(d)][0]["masks"])):
            lt = lifetime(d, m)
            lt["tau_s"] = lt["tau"]*TAU0_S[c["species"]]
            lt["se_s"] = lt["se"]*TAU0_S[c["species"]] if lt["se"] is not None else None
            rows.append(lt)
        res[name] = rows
    return res


def interp_shells(vals, bound):
    """ln value linear in mean r^2 between the measured shells (0, 8, 15) for all 16 shells."""
    r2 = t3.shells(NS)
    idx = [i for _, i in SHELLS]
    lv = np.log(vals)
    full = np.interp(r2, r2[idx], lv)
    b = np.zeros(NS, bool)
    for i in range(NS):
        lo = 0 if i <= idx[1] else 1
        b[i] = bound[lo] or bound[lo+1]
    check = float(math.exp(np.interp(r2[idx[1]], r2[[idx[0], idx[2]]], lv[[0, 2]])-lv[1])-1)
    return np.exp(full), b, check


def setting_score(kd, te, life):
    """Torque, ash, currents and selectivity with measured lifetimes (ratio to the T-313 ruler interpolated
    between the measured shells, applied to the ruler on all 16 shells)."""
    r2 = t3.shells(NS)
    kds = kd*r2/t3.RI**2
    names = {s: [f"k{kd:g}_te{te:g}_{sh}_{s}" for sh, _ in SHELLS] for s in SPECIES}
    if not all(n in life for s in SPECIES for n in names[s]):
        return None
    out = dict(K_D=kd, T_e=te, masks={}, ratios={})
    per = {}
    for s in SPECIES:
        for m, b in enumerate(BA):
            rows = [life[n][m] for n in names[s]]
            meas = np.array([q["tau_s"] for q in rows])
            bound = [q["kind"] == "lower_bound" for q in rows]
            xs = [t3.barriers(b, k, te, ASH)[s] for k in kds]
            rul = [ruler(s, b, x) for x in xs]
            key = f"{s}_b{b:g}"
            if all(q is not None for q in rul):
                ratio = meas/np.array([rul[i] for _, i in SHELLS])
                rfull, bfull, chk = interp_shells(ratio, bound)
                tau = np.array(rul)*rfull
                out["ratios"][key] = dict(shells=[dict(shell=sh, x=q["x"], measured_s=q["tau_s"],
                                                       se_s=q["se_s"], kind=q["kind"], ruler_s=rul[i],
                                                       ratio=float(meas[j]/rul[i]))
                                                  for j, ((sh, i), q) in enumerate(zip(SHELLS, rows))],
                                          interpolation_check=chk)
            else:
                tau, bfull, chk = interp_shells(meas, bound)
            exc = [q["exit_mean_excess"] for q in rows if q["exit_mean_excess"] is not None]
            per[key] = dict(tau=tau, bound=bfull, kinds=[q["kind"] for q in rows],
                            rel=max([q["se"]/q["tau"] for q in rows if q["se"] is not None] or [0.]),
                            excess=float(np.mean(exc)) if exc else None)
            out["masks"][key] = dict(b=b, x_range=[min(xs), max(xs)], tau_mean_s=float(tau.mean()),
                                     lower_bound=bool(bfull.any()), interpolation_check=chk,
                                     kinds=[q["kind"] for q in rows],
                                     exit_mean_y=[q["exit_mean_y"] for q in rows],
                                     exit_mean_excess=[q["exit_mean_excess"] for q in rows])
    EN = t3.EN
    neck = f"{t3.R_NECK:g}"
    fuel = {}
    for s, m in (("D", t3.MD), ("T", t3.MT)):
        p = per[f"{s}_b{neck}"]
        I = float(np.sum(.5*EN/NS/p["tau"]))
        fuel[s] = dict(I_A=I, tau_eff_s=.5*EN/I, lower_bound=bool(p["bound"].any()),
                       torque_MW=float(np.sum(.5*EN/NS/p["tau"]*2*kds*m/t3.MD/t3.R_NECK))*1e-3)
    out["fuel"] = fuel
    floor_ok = all(f["tau_eff_s"] >= FUEL_FLOOR for f in fuel.values())
    mk = float(np.mean(kds))
    p_n = t3.I_PAIR*2*t3.MN/t3.MD*mk*1e-3
    p_he = t3.I_PAIR*2*t3.MHE/t3.MD*mk*1e-3
    p_fuel = fuel["D"]["torque_MW"]+fuel["T"]["torque_MW"]
    rows = []
    for ph in t3.PH_LIST:
        for b in BA:
            he = per[f"He_b{b:g}"]
            tau = float(he["tau"].mean())
            inv = t3.ASH_SRC*ph*tau
            ok = inv <= .05
            undetermined = bool(ok and he["bound"].any())   # a lower bound below the limit decides nothing
            # fuel reaching the absorber at b_a (pooled D + T; the per-species collector rescoring is collector())
            reach = sum(float(np.sum(.5*EN/NS/per[f"{s}_b{b:g}"]["tau"])) for s in ("D", "T"))
            allow = 2*.5*EN/FUEL_FLOOR-(fuel["D"]["I_A"]+fuel["T"]["I_A"])
            he_I = ph*t3.I_PAIR
            tq = p_n+p_he*(ph/b+(1-ph)/t3.R_NECK)
            rows.append(dict(P_H=ph, b_a=b, tau_He_s=tau, tau_He_lower_bound=bool(he["bound"].any()),
                             inventory_n0=inv, ash_ok=bool(ok and not undetermined), undetermined=undetermined,
                             neutron_MW=p_n, he_thermal_MW=p_he*ph/b, he_fast_MW=p_he*(1-ph)/t3.R_NECK,
                             fuel_MW=p_fuel, total_MW={f"x{l:g}": tq+l*p_fuel for l in t3.LEVER},
                             fuel_floor_ok=floor_ok, he_current_A=he_I, fuel_reaching_A=reach,
                             fuel_allowance_A=allow, selectivity_needed=(reach/allow if allow > 0 else math.inf),
                             fuel_to_he_flux=reach/he_I))
    out["torque"] = rows
    out["neutron_MW"], out["he_all_birth_MW"] = p_n, p_he
    out["Omega"] = t3.omega(kd)
    acc = {f"{ph:g}": [r["b_a"] for r in rows if r["P_H"] == ph and r["ash_ok"]] for ph in t3.PH_LIST}
    out["accessible_b_a"] = acc
    mins = {}
    for floor in (False, True):
        best = None
        for r in rows:
            if not r["ash_ok"] or (floor and not r["fuel_floor_ok"]):
                continue
            if best is None or r["total_MW"]["x1"] < best["total_MW"]["x1"]:
                best = r
        mins["fuel78" if floor else "any"] = (None if best is None else
                                              dict(P_H=best["P_H"], b_a=best["b_a"], total_MW=best["total_MW"]["x1"],
                                                   lever2_MW=best["total_MW"]["x2"], lever4_MW=best["total_MW"]["x4"]))
    out["minimum"] = mins
    out["electron"] = electron_line(kd, te, fuel)
    try:
        out["collector"] = collector(per, kds, rows, p_n, p_he)
    except Exception as e:                  # the GPU run's own scoring must not stop on this addition
        out["collector"] = dict(error=repr(e))
    return out


# ---------------------------------------------------------------- real collector (T-317 audit, priority 1)

COLLECTOR_LIMIT, COLLECTOR_ABS = 260., 300.


def collector(per, kds, rows, p_n, p_he):
    """A non-selective solid face at b_a: D and T first-hit currents to the face rebuilt separately from the three
    sampled shells (T-316 interpolation); the face replaces the neck (nested masks: every neck loss crosses b_a
    first, so the neck current is the overlap and is subtracted, and fast alphas leaving axially also land on the
    face). Optimistic fractional diversion: the face takes a fraction f of the extra first-hit fuel current
    (face minus neck), neck losses unchanged. Lower power: lifetimes raised by 2 relative SE. A lifetime that is
    only a lower bound makes the current an upper bound, which cannot prove failure."""
    EN, R = t3.EN, t3.R_NECK
    mass = {"D": t3.MD, "T": t3.MT}
    lever = {s: 2*kds*mass[s]/t3.MD*1e-3 for s in mass}           # MW per A for a corotating exit at b = 1
    neck = {s: per[f"{s}_b{R:g}"] for s in mass}
    i_neck = {s: .5*EN/NS/neck[s]["tau"] for s in mass}
    out = []
    for b in BA[:-1]:
        face = {s: per[f"{s}_b{b:g}"] for s in mass}
        i_face = {s: .5*EN/NS/face[s]["tau"] for s in mass}
        i_lo = {s: .5*EN/NS/(face[s]["tau"]*(1+2*face[s]["rel"])) for s in mass}
        upper_only = {s: bool(face[s]["bound"].any()) for s in mass}
        ident = {s: bool(np.all(i_face[s] >= i_neck[s]*(1-1e-9))) for s in mass}
        extra = {s: i_face[s]-i_neck[s] for s in mass}
        neck_mw = sum(float(np.sum(i_neck[s]*lever[s]))/R for s in mass)
        face_mw = sum(float(np.sum(i_face[s]*lever[s]))/b for s in mass)
        face_lo = sum(float(np.sum(i_lo[s]*lever[s]))/b for s in mass)
        d_mw = sum(float(np.sum(extra[s]*lever[s]))/b for s in mass)
        sums = dict(particles=all(abs(float(np.sum(i_neck[s]+extra[s]-i_face[s]))) <= 1e-9*float(np.sum(i_face[s]))
                                  for s in mass),
                    ordered_energy=all(abs(float(np.sum(i_face[s]*kds*mass[s]/t3.MD*1e-3))/b*2-
                                           float(np.sum(i_face[s]*lever[s]))/b) <= 1e-9 for s in mass))
        flux = {s: dict(face_A=float(np.sum(i_face[s])), face_lower_A=float(np.sum(i_lo[s])),
                        neck_A=float(np.sum(i_neck[s])), extra_A=float(np.sum(extra[s])),
                        upper_bound_only=upper_only[s], neck_identity=ident[s], kinds=face[s]["kinds"],
                        random_energy_MW=(float(np.sum(i_face[s]))*face[s]["excess"]*t3.TI*1e-3
                                          if face[s]["excess"] is not None else None),
                        ordered_energy_MW=float(np.sum(i_face[s]*kds*mass[s]/t3.MD*1e-3))/b) for s in mass}
        for ph in t3.PH_LIST:
            row = next(r for r in rows if r["P_H"] == ph and r["b_a"] == b)
            base = row["total_MW"]["x1"]
            full = base-neck_mw-p_he*(1-ph)/R+face_mw+p_he*(1-ph)/b
            direct = p_n+p_he/b+face_mw
            full_lo = p_n+p_he/b+face_lo
            f_power = (COLLECTOR_LIMIT-base)/d_mw if d_mw > 0 else math.inf
            f78 = min(((.5*EN/FUEL_FLOOR-float(np.sum(i_neck[s])))/float(np.sum(extra[s]))
                       if float(np.sum(extra[s])) > 0 else math.inf) for s in mass)
            f_both = min(f_power, f78)
            out.append(dict(b_a=b, P_H=ph, ash_ok=row["ash_ok"], selective_MW=base, nonselective_MW=full,
                            nonselective_lower_MW=full_lo, torque_identity=bool(abs(full-direct) <= 1e-9*full),
                            fuel_face_MW=face_mw, fuel_neck_MW_replaced=neck_mw,
                            nonselective_floor_ok=all(.5*EN/float(np.sum(i_face[s])) >= FUEL_FLOOR for s in mass),
                            f_max_power=f_power, f_max_78=f_both,
                            reject_power=None if f_power < 0 else max(0., 1-min(f_power, 1.)),
                            reject_78=None if f_both < 0 else max(0., 1-min(f_both, 1.)),
                            species=flux, sums=sums))
    live = [r for r in out if r["ash_ok"]]
    best = min(live, key=lambda r: r["nonselective_lower_MW"]) if live else None
    proven = bool(best and not any(best["species"][s]["upper_bound_only"] for s in mass))
    if not live:
        verdict = "drop the ordinary collector: ash above 0.05 at every b_a"
    elif best["nonselective_lower_MW"] > COLLECTOR_LIMIT:
        verdict = ("drop the ordinary collector: favourable lower power "
                   f"{best['nonselective_lower_MW']:.0f} MW exceeds 260 MW with reserve"
                   + (" and 300 MW absolute" if best["nonselective_lower_MW"] > COLLECTOR_ABS else "")
                   + ("" if proven else " (not proven: an upper loss bound only)"))
    else:
        verdict = f"ordinary collector survives at {best['nonselective_lower_MW']:.0f} MW (lower power)"
    keep = [r for r in live if r["f_max_power"] >= 0]
    return dict(rows=out, best_nonselective=best, verdict=verdict, proven=proven,
                best_reject_power=min((r["reject_power"] for r in keep), default=None),
                best_reject_78=min((r["reject_78"] for r in keep if r["reject_78"] is not None), default=None),
                identities_ok=all(r["torque_identity"] and r["sums"]["particles"] and r["sums"]["ordered_energy"]
                                  and all(r["species"][s]["neck_identity"] for s in mass) for r in out))


# ---------------------------------------------------------------- electron line

@lru_cache(maxsize=None)
def t305():
    return json.loads(T305.read_bytes())


def electron_line(kd, te, fuel):
    """Gamma_e = Gamma_D + Gamma_T + 2 Gamma_He through the throat (fast alphas leave at the neck; the thermal
    helium charge, 2 P_H I_pair, goes to the absorber and is booked as diverted electron current).
    Throat-only estimate: coincident face at R = 8.33 with x_e = V(neck)/T_e per shell, Cohen time x F, where
    T-305's coincident fit was measured at R_T 5 (mask does not match: flagged). Zero-bias two-face control:
    T-305 part B's 3 T two-face mask (R_T 25/3, r_W .25/3) does match; solve the wall drop it needs."""
    import t287_electrons as t8
    from estimate_stage3a_axial_potential import tau_0
    ne = (1+2*ASH)*t3.N0
    Ne = ne*t3.VOL
    tau0e = tau_0(t8.M_E*t3.AMU, 1., ne, te*1e3*t3.E_CH)
    r2 = t3.shells(NS)
    xe = np.array([t3.barriers(t3.R_NECK, kd*q/t3.RI**2, te, ASH)["e"] for q in r2])
    sm = t305()["smooth_fit"]["coin"]
    a, b = sm["lnF_fit"]["coefficients"]
    I_cohen = float(np.sum(t3.E_CH*Ne/NS/(tau0e*np.array([t8.pastukhov(x, t3.R_NECK) for x in xe]))))
    I_coin = float(np.sum(t3.E_CH*Ne/NS/(tau0e*np.array([t8.pastukhov(x, t3.R_NECK)*math.exp(a+b*(x-8))
                                                            for x in xe]))))
    two = sorted((r["x"], r["F"]) for r in t305()["table"] if r["mask"] == "3T_two_face")
    tx, tf = np.array([q[0] for q in two]), np.log([q[1] for q in two])

    def i_two(x):
        F = math.exp(float(np.interp(x, tx, tf)) if tx[0] <= x <= tx[-1] else
                     float(tf[0]+(tf[-1]-tf[0])/(tx[-1]-tx[0])*(x-tx[0])))
        return t3.E_CH*Ne/(tau0e*t8.pastukhov(x, 25/3)*F)
    from scipy.optimize import brentq
    rows = []
    for ph in t3.PH_LIST:
        req = fuel["D"]["I_A"]+fuel["T"]["I_A"]+2*(1-ph)*t3.I_PAIR
        try:
            xw = brentq(lambda x: i_two(x)-req, 1., 40.)
        except ValueError:
            xw = None
        rows.append(dict(P_H=ph, I_required_A=req, I_diverted_absorber_A=2*ph*t3.I_PAIR,
                         throat_only_cohen_A=I_cohen, throat_only_F_coin_A=I_coin,
                         throat_over_required=I_coin/req,
                         zero_bias_two_face_x=xw, zero_bias_two_face_kV=None if xw is None else xw*te,
                         zero_bias_in_T305_range=bool(xw is not None and tx[0] <= xw <= tx[-1])))
    return dict(x_e_throat=[float(xe.min()), float(xe.max())], tau0e_s=tau0e, N_e=Ne, rows=rows,
                status=("fresh electron solve needed: the rotor's throat face carries V/T_e = "
                        f"{xe.min():.2f}-{xe.max():.2f} at R 8.33; T-305's coincident fit is at R_T 5 and its "
                        "two-face mask has no throat potential (only the zero-bias control matches)"))


# ---------------------------------------------------------------- gates (scoring side)

P3 = .0026998                       # two-sided 3 SE


def binom_p(k, n, p):
    """Two-sided p-value of k births lost out of n against the analytic fraction p (normal, or exact binomial
    tails below 25 expected variance), and z where the normal form applies."""
    from scipy.stats import binom, norm
    if n*p*(1-p) >= 25:
        z = (k/n-p)/math.sqrt(p*(1-p)/n)
        return float(2*norm.sf(abs(z))), float(z)
    return float(min(1., 2*min(binom.cdf(k, n, p), binom.sf(k-1, n, p)))), float("nan")


def familywise(rows):
    """Each comparison at 3 SE; with N comparisons the gate passes if the smallest p-value times N is at least the
    3 SE level (Bonferroni), so chance excursions among hundreds of comparisons do not fail it. The strict
    per-comparison count is reported beside it."""
    n = len(rows)
    pmin = min((r["p"] for r in rows), default=1.)
    return dict(compared=n, beyond_3se=sum(r["p"] < P3 for r in rows), expected_by_chance=n*P3, min_p=pmin,
                passed=bool(pmin*n >= P3))


def gate_cone(n=1 << 22):
    """Zero-depth cone with the production helium sampler (T_e 24) and the fuel Maxwellian."""
    rows, ok = [], True
    for label, c in (("He_te24", dict(species="He", table="He_e", te=24.)), ("fuel", dict(species="D", table="D"))):
        v = births(c, GATE0+900, n)
        for b in BA:
            k = int(lost_host(v, [(b, b, 0.)])[:, 0].sum())
            p = 1-math.sqrt(1-1/b)
            pv, z = binom_p(k, n, p)
            rows.append(dict(sampler=label, b=b, sampled=k/n, analytic=p, z=z, p=pv))
    return dict(rows=rows, **familywise(rows))


def gate_birth(units):
    """Analytic isotropic birth fraction at finite x against every family and mask (pooled batches, one rate)."""
    rows, ok = [], True
    for name, c in FAMILIES.items():
        us = [load(f"{name}/{RATES[0]}/{b}") or units.get(f"{name}/{RATES[0]}/{b}") for b in range(c["batches"])]
        if any(u is None for u in us):
            continue
        for m, (rt, rp, x) in enumerate(masks(c)):
            k = sum(u["masks"][m]["class_n"][0] for u in us)
            n = sum(u["n"] for u in us)
            if c["species"] == "He" and c["table"] == "He_e":
                p = birth_fraction_he(c["te"], rt, rp, x)
            else:
                p = t9.removed_reference(rt, rp, x, False)
            pv, z = binom_p(k, n, p)
            rows.append(dict(family=name, mask=m, x=x, sampled=k/n, analytic=p, z=z, p=pv))
    return dict(rows=rows, **familywise(rows))


def gate_closed(units):
    out, ok = {}, True
    for name in ("gate_closed_te30",):
        for r in (256, 1024):
            u = units.get(f"{name}/{r}/0")
            if u is None:
                ok = False
                continue
            good = u["escaped"] == 0 and abs(u["mean_y"]-1.5) <= .03 and abs(u["mean_y2"]-3.75) <= .17
            ok &= good
            out[str(r)] = dict(second=u["mean_y"], fourth=u["mean_y2"], passed=bool(good))
    return dict(rows=out, passed=bool(ok))


def gate_stationary(units):
    out, ok = {}, True
    for te in (24., 21.6):
        ex = t7.exact_stationary(te)
        s = stationary(te)
        host = abs(s["mean_y"]/ex["mean_y"]-1) <= 1e-4
        ok &= host
        rows = {}
        for r in (256, 1024):
            u = units.get(f"gate_stat_te{te:g}/{r}/0")
            if u is None:
                ok = False
                continue
            gy = abs(u["mean_y"]-ex["mean_y"]) <= 4*u["se_y"]
            gy2 = abs(u["mean_y2"]-s["mean_y2"]) <= 4*u["se_y2"]
            ok &= gy and gy2 and u["escaped"] == 0
            rows[str(r)] = dict(mean_y=u["mean_y"], se_y=u["se_y"], mean_y2=u["mean_y2"], se_y2=u["se_y2"],
                                birth_mean_y=u["birth_mean_y"], passed=bool(gy and gy2))
        out[f"{te:g}"] = dict(exact_mean_y=ex["mean_y"], grid_mean_y=s["mean_y"], grid_mean_y2=s["mean_y2"],
                              host_passed=bool(host), levels=rows)
    return dict(rows=out, passed=bool(ok))


def gate_regression(life):
    rows = life.get(REG["name"])
    if not rows:
        return dict(passed=False, note="missing")
    q = rows[0]
    rel = q["tau"]/REG["value"]-1
    return dict(tau0=q["tau"], se=q["se"], recorded=REG["value"], rel=rel, tol=REG["tol"],
                passed=bool(q["kind"] == "ladder" and abs(rel) <= REG["tol"]))


def gate_sums(units):
    bad = [k for k, u in units.items() if "masks" in u and not all(m["partition"] and m["energy_sum_ok"]
                                                                       for m in u["masks"])]
    nest = sum(u.get("nesting_violations", 0) for k, u in units.items() if not k.startswith("reg_"))
    return dict(units=sum("masks" in u for u in units.values()), failed=bad, passed=not bad,
                nesting_violations=nest)


# ---------------------------------------------------------------- deciding rows (2048 and gate 7)

def deciding(scores):
    """Family names whose lifetime puts an ash or 78 s decision within 10%."""
    out = set()
    for sc in scores:
        if sc is None:
            continue
        tag = f"k{sc['K_D']:g}_te{sc['T_e']:g}"
        for r in sc["torque"]:
            lim = .05/(t3.ASH_SRC*r["P_H"])
            if abs(r["tau_He_s"]/lim-1) <= NEAR and not r["tau_He_lower_bound"]:
                out |= {f"{tag}_{sh}_He" for sh, _ in SHELLS}
        f = sc["fuel"]["D"]
        if abs(f["tau_eff_s"]/FUEL_FLOOR-1) <= NEAR and not f["lower_bound"]:
            out |= {f"{tag}_{sh}_D" for sh, _ in SHELLS}
    return sorted(out)


def gate_boundary(life, names):
    rows, ok = [], True
    for n in names:
        for m, q in enumerate(life.get(n, [])):
            if q["kind"] != "ladder":
                continue
            if n.endswith("_He") and BA[m] == t3.R_NECK:
                continue
            if n.endswith("_D") and BA[m] != t3.R_NECK:
                continue
            w, r = abs(q["window_8_16_over_16_32"]-1), abs(q["finest_over_fit"]-1)
            good = w <= .05 and r <= .05
            ok &= good
            rows.append(dict(family=n, b=BA[m], window_change=w, refinement_change=r, passed=good))
    return dict(rows=rows, passed=bool(ok), families=names)


# ---------------------------------------------------------------- score

def all_units():
    out = {}
    for p in sorted((CACHE/"units").glob("*.json")):
        stem = p.stem
        name, rate, batch = stem.rsplit("_", 2)
        out[f"{name}/{rate}/{batch}"] = json.loads(p.read_bytes())
    return out


def stop_rule(scores):
    acc_any = any(sc["accessible_b_a"][k] for sc in scores for k in sc["accessible_b_a"])
    mins = [sc["minimum"]["any"]["total_MW"] for sc in scores if sc["minimum"]["any"]]
    best = min(mins) if mins else math.inf
    if not acc_any and best > 300:
        return "park: no accessible b_a meets the ash limit and the favourable torque exceeds 300 MW"
    if not acc_any:
        return "no accessible b_a meets the ash limit"
    if best > 300:
        return "favourable torque above 300 MW at every accessible b_a"
    if best >= 260:
        return "260-300 MW: name what replaces the reserve"
    return "below 260 MW: provisional, pending extractor, charge/power balances and bias source"


def score(extra_info=None):
    units = all_units()
    life = collect(units)
    scores = [setting_score(kd, te, life) for kd, te in SETTINGS]
    scores = [s for s in scores if s is not None]
    dec = deciding(scores)
    gates = dict(cone=gate_cone(), birth=gate_birth(units), closed=gate_closed(units),
                 stationary=gate_stationary(units), regression=gate_regression(life), sums=gate_sums(units),
                 boundary=gate_boundary(life, dec))
    env = {n: envelope_ok(c) for n, c in FAMILIES.items() if "kd" in c}
    gates["envelope"] = dict(rows=env, passed=all(env.values()))
    bit = units.get("gate_bitwise_t279/256/0")
    # electron-free helium row against the T-313 finite-volume ruler (same tensor, Maxwellian background)
    noe = life.get("noe_k320_te24_middle_He")
    fv = None
    if noe:
        k = shell_kd(320., 8)
        fv = []
        for m, b in enumerate(BA):
            x = t3.barriers(b, k, 24., ASH)["He"]
            rul = ruler("He", b, x)
            q = noe[m]
            fv.append(dict(b=b, x=x, kind=q["kind"], measured_s=q["tau_s"], se_s=q["se_s"],
                           ruler_s=rul, ratio=None if rul is None else q["tau_s"]/rul,
                           with_electrons_s=life["k320_te24_middle_He"][m]["tau_s"]))
    failed = [k for k, g in gates.items() if not g["passed"]]
    verdict = stop_rule(scores) if scores else None
    # forecast
    f320 = next((s for s in scores if s["K_D"] == 320. and s["T_e"] == 24.), None)
    largest = max(f320["accessible_b_a"]["0.75"]) if f320 and f320["accessible_b_a"]["0.75"] else None
    ratios = [sh["ratio"] for s in scores for b in (1.5, 1.75, 2.)
              for sh in s["ratios"].get(f"He_b{b:g}", {}).get("shells", [])]
    m78 = min((s["minimum"]["fuel78"]["total_MW"] for s in scores if s["minimum"]["fuel78"]), default=None)
    forecast = dict(astra=dict(predicted="1.5 (1.3-1.9)", measured=largest,
                               score="HIT" if largest is not None and 1.3 <= largest <= 1.9 else "MISS"),
                    chair_ratio=dict(predicted="0.7-1.4", measured=[min(ratios), max(ratios)] if ratios else None,
                                     score="HIT" if ratios and min(ratios) >= .7 and max(ratios) <= 1.4 else "MISS"),
                    chair_torque=dict(predicted="140-200 MW", measured=m78,
                                      score="HIT" if m78 is not None and 140 <= m78 <= 200 else "MISS"))
    doc = dict(test="T-316", status="PRELIMINARY" if failed else "FINAL (within the stated model)",
               failed_gates=failed, gates=gates, bitwise_t279=bit, fv_check=fv, settings=scores,
               lifetimes=life, deciding_families=dec, stop_rule=verdict, forecast=forecast,
               run=extra_info or {}, sources={p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in CODE},
               constants=dict(tau0_s=TAU0_S, tau_star_over_t313_tau0_He=TAU0_S["He"]/t3.TAU0["He"], ash=ASH,
                              shells={sh: i for sh, i in SHELLS}, b_a=list(BA), rates=list(RATES),
                              batch=BATCH, batches=BATCHES, duration_tau0=DURATION))
    data = encode(clean(json.loads(json.dumps(doc, default=float))))
    for p in (OUT, BACKUP/OUT.name):
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(data)
    print("sha", digest(data)[:16], "status", doc["status"], "failed", failed, "verdict", verdict, flush=True)
    return doc


# ---------------------------------------------------------------- driver

def mode_run(args):
    from opentrap.runctl import PauseRequest, RunReporter, Phase, lower_priority
    lower_priority()
    wp.init()
    tp.verify_rng(args.device)
    pause = PauseRequest()
    keys = gate_keys()+base_keys()
    extra = extra_candidates()
    rep = RunReporter(title="T-316 rotor ash", kind="generic", uses_gpu=True,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key="T-316", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=keys, weights_quality="prior"),
              Phase("Extras", keys=extra, weights_quality="prior")])
    clock = Clock()
    used = args.used
    info = dict(identity=code_identity())

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError

    def do(key, phase):
        if load(key):
            rep.unit_done(phase, key)
            return False
        if clock.active+used > GPU_CAP:
            save(key, dict(skipped=True, reason="30-minute cap", used_s=clock.active+used))
            rep.unit_done(phase, key)
            return False
        rep.unit_started(phase, key)
        a0 = clock.active
        u = solve(key, check, clock, args.device)
        u.update(active_s=clock.active-a0, identity=info["identity"])
        save(key, u)
        rep.unit_done(phase, key)
        return True
    try:
        # warm-up (module compile and load), not timed: 256 paths for one launch
        c0 = FAMILIES["k320_te24_middle_He"]
        run_paths(births(c0, GATE0+999, 256), masks(c0), table("He_e", 24.), TOP["He"], GATE0+999, 1024, 1,
                  check, None, args.device)
        trial = "k320_te24_middle_He/1024/0"
        a0 = clock.active
        if do(trial, "Units"):
            t = clock.active-a0
            total = sum(work(k) for k in keys)+.5*sum(work(k) for k in extra)
            proj = t*total/work(trial)
            info.update(trial_s=t, projected_total_s=proj)
            print(f"trial unit {trial}: {t:.2f} active s; projected total {proj:.0f} s "
                  f"({proj/60:.1f} min, extras at half) against the {GPU_CAP/60:.0f}-minute cap", flush=True)
        for key in keys:
            if do(key, "Units"):
                print(key, f"{load(key).get('active_s', 0):.2f}s", flush=True)
        doc = score(info)
        dec = set(doc["deciding_families"])
        for key in extra:
            if key.split("/")[0] in dec:
                do(key, "Extras")
            else:
                rep.unit_done("Extras", key)
        info.update(active_s=clock.active+used, wall_s=clock.wall, frozen_s=clock.wall-clock.active,
                    extras=sorted(dec))
        doc = score(info)
    except InterruptedError:
        rep.close("paused", "PAUSE requested")
        print("paused; active GPU s", clock.active+used, flush=True)
        return 75
    rep.close("finished", doc["stop_rule"] or "")
    print("active GPU s", clock.active+used, "wall", clock.wall, flush=True)
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("run", "score"))
    ap.add_argument("--device", default="cuda:0")
    ap.add_argument("--used", type=float, default=0., help="active GPU seconds used by an earlier session")
    a = ap.parse_args()
    if a.mode == "score":
        score()
        return 0
    return mode_run(a)


if __name__ == "__main__":
    sys.exit(main())
