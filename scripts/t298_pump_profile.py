"""T-298. GPU Monte Carlo of the fuel pump on a resolved end-cell profile (notes/t289_end_cell_profile.md, with the
chair's rulings in the T-298 lab-record row: plateau bridge in place of the legacy clone, gates 1, 5 and 6 kept,
D and T baths only, group jackknife at frozen converged density, 24 groups per production case).

Modes (Rule W GPU launcher, pythonw, self-reporting; each writes checkpointed units under logs/t298/units and the
D mirror D:/Fusion Lab/Checkpoints/c17/t298/units):
  gates   gate 1 (determinism, orbits, quadrature, b density) and gate 5 (conservation, pump-only survival,
          Maxwellian relaxation, one-step moments, pitch decay, spatial equilibrium) -> logs/t298/gates.json
  pilot   timing panel: one unit of 4 groups of the M full warm model
  bridge  plateau bridge at f = 0.02684 and 0.95 x that, flat-limit closure, layer formula
  run     production ladder (M cold, i, ii, iv, iii; S and Lg iii) with the occupancy fixed point
  gate6   M (iii) at its converged field: dz/2, dt/2, density bins x 2 (re-closed), horizon 8 tau
Streams: 2,980,000 + 2000 purpose + 2 group + species (purpose 0 source, 1 kicks, 2 gate source, 3 gate kicks,
4 gate misc); Philox4x32-10 counter (local parent index, fine kick index, stream, 32 = fine ticks per L/v*).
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
from scipy.special import erf

from c17_batches import ROOT, MIRROR, commit, digest, encode
import t298_geometry as G
import t298_kernel as K

HERE = Path(__file__).resolve()
SCRIPTS = HERE.parent
CODE = [HERE, SCRIPTS/"t298_geometry.py", SCRIPTS/"t298_kernel.py", SCRIPTS/"t271_paths.py",
        SCRIPTS/"c17_batches.py", SCRIPTS/"t276_alpha.py"]
CACHE = ROOT/"logs/t298"
UNITS = CACHE/"units"
BACKUP = MIRROR/"t298"

STREAM0 = 2_980_000
PURPOSES = 5
FINE_ID = 32                       # fine ticks per L/v*: base 16 ticks use m = 2, dt/2 uses m = 1
TICKS = 16
NPAR = 65536                       # births per species per group
STRATA = ((0., .9, 4096), (.9, .99, 8192), (.99, .999, 32768), (.999, 1., 20480))
CHUNK = 4                          # groups per unit
GROUPS = 24
W_EDGES = (0., 113/30, 5.25, 6., math.inf)
ETA_EDGES = (0., .9, .99, .999, 1.)
F_UNI = G.F_T282


def stream(purpose, group, sp):
    if not (0 <= purpose < PURPOSES and 0 <= group < 1000 and sp in (0, 1)):
        raise ValueError("stream word out of range")
    s = STREAM0+2000*purpose+2*group+sp
    if not s < 2**31:
        raise ValueError("stream does not fit")
    return s


def strata_arrays():
    lo, w, hi, mass = [], [], [], []
    for a, b, n in STRATA:
        lo += [a]*n
        w += [b-a]*n
        hi += [b]*n
        mass += [(b-a)/n]*n
    if len(lo) != NPAR:
        raise ValueError("strata do not fill the group")
    return (np.array(lo, np.float32), np.array(w, np.float32), np.array(hi, np.float32), np.array(mass))


# ---------------------------------------------------------------- collision tables (host FP64 -> FP32)

def triple(u, m_test, m_bath):
    """Unit-density (A, C, B) of a test ion in one Maxwellian bath at the same temperature (section 4.1)."""
    from scipy.special import gammainc
    from t276_alpha import series
    u = np.atleast_1d(np.asarray(u, float))
    q2 = m_bath/m_test
    q = math.sqrt(q2)
    z = q2*u*u
    safe = np.where(u > 0, u, 1.)
    small = z <= .05
    c = np.where(small, 4*q*series(z, 3)/math.sqrt(math.pi), gammainc(1.5, z)/(q2*safe**3))
    e = np.where(small, 2*q*series(z, 1)/math.sqrt(math.pi), erf(q*u)/safe)
    b = e-c/2
    a = (1+m_test/m_bath)*q2*c
    return np.column_stack([a, c, b])


@lru_cache(maxsize=None)
def tables():
    u = np.arange(K.NTAB)/K.RES
    out = np.zeros((4, K.NTAB, 3))
    for i, s in enumerate(G.SPECIES):
        for j, b in enumerate(G.SPECIES):
            out[2*i+j] = triple(u, G.MASS[s], G.MASS[b])
    if not (np.all(np.isfinite(out)) and np.all(out > 0)):
        raise ValueError("invalid collision table")
    return out.astype(np.float32)


# ---------------------------------------------------------------- one device evaluation

class Field:
    """Bath on a geometry: passing density at faces and trapped density per species per bin (units n0)."""

    def __init__(self, fp_faces, ftr):
        self.fp = np.asarray(fp_faces, np.float32)
        self.ftr = np.asarray(ftr, np.float32).reshape(2, -1)

    def key(self):
        return digest(self.fp.tobytes()+self.ftr.tobytes())[:16]


def species_params(geom, ticks, horizon, snap):
    dth, h, vs, invvt, nh, n5 = [], [], [], [], [], []
    for s in G.SPECIES:
        v = G.vstar(s)
        d = geom.L/ticks/2                          # half tick in metres of flight at v*
        dth.append(d)
        h.append(2*d/v/G.tau0(s))
        vs.append(v)
        invvt.append(1/(v*G.TAU_PUMP))
        nh.append(int(math.ceil(horizon*G.TAU_PUMP*v/(2*d))))
        n5.append(int(math.ceil((snap if snap else horizon)*G.TAU_PUMP*v/(2*d))))
    return (np.array(dth, np.float32), np.array(h, np.float32), np.array(vs, np.float32), np.array(invvt),
            np.array(nh, np.int32), np.array(n5, np.int32))


def simulate(geom, mode, field, groups, *, ticks=TICKS, horizon=5., snap=None, src_purpose=0, kick_purpose=1,
             inner_reflect=False, custom=None, check=lambda: None, device="cuda:0", target=4e7, nt0=64,
             keep_state=False, block_cap=8192, pump=True):
    """Run histories to their fates. groups: list of group indices (all births of both species), or custom
    initial state dict(y, k, cell, pos, wpar, dirn, sp, local, stream). Returns host arrays and counters."""
    wp.init()
    if FINE_ID % ticks:
        raise ValueError("ticks must divide the fine grid")
    m = FINE_ID//ticks
    dth, hs, vs, invvt, nh, n5 = species_params(geom, ticks, horizon, snap)
    if custom is None:
        n = 2*NPAR*len(groups)
        pspec = np.tile(np.repeat(np.arange(2, dtype=np.int32), NPAR), len(groups))
        plocal = np.tile(np.arange(NPAR, dtype=np.int32), 2*len(groups))
        pstream_k = np.concatenate([np.repeat([stream(kick_purpose, g, 0), stream(kick_purpose, g, 1)], NPAR)
                                    for g in groups]).astype(np.int32)
        pstream_s = np.concatenate([np.repeat([stream(src_purpose, g, 0), stream(src_purpose, g, 1)], NPAR)
                                    for g in groups]).astype(np.int32)
    else:
        n = len(custom["y"])
        pspec = np.asarray(custom["sp"], np.int32)
        plocal = np.asarray(custom["local"], np.int32)
        pstream_k = np.asarray(custom["stream"], np.int32)
    A = lambda a, dt=None: wp.array(a, dtype=dt, device=device) if dt else wp.array(a, device=device)
    gz, gr, gp = (A(np.asarray(v, np.float32), float) for v in (geom.z, geom.r, geom.phi))
    gk, gb = A(geom.kick.astype(np.int32), int), A(geom.bin_of.astype(np.int32), int)
    fp = A(field.fp, float)
    ftr = wp.array(field.ftr, dtype=float, device=device)
    tab = wp.array(tables(), dtype=wp.vec3, device=device)
    d_dth, d_h, d_vs = A(dth, float), A(hs, float), A(vs, float)
    d_invvt = wp.array(invvt if pump else np.zeros(2), dtype=wp.float64, device=device)
    d_nh, d_n5 = A(nh, int), A(n5, int)
    d_spec, d_stream, d_local = A(pspec, int), A(pstream_k, int), A(plocal, int)
    yh, yl, kh, kl, pos, wpar = (wp.zeros(n, dtype=float, device=device) for _ in range(6))
    cell, dirn, closed, tick, alive = (wp.zeros(n, dtype=int, device=device) for _ in range(5))
    surv = wp.zeros(n, dtype=wp.float64, device=device)
    tal = wp.zeros((n, K.NTAL), dtype=wp.float64, device=device)
    cnt = wp.zeros((n, K.NCNT), dtype=int, device=device)
    res = wp.zeros((n, 2*geom.nbins), dtype=wp.float64, device=device)
    if custom is None:
        lo, ew, hi, _ = strata_arrays()
        wp.launch(K.init_source, dim=n, inputs=[A(pstream_s, int), d_local, A(lo, float), A(ew, float),
                                                A(hi, float), float(G.R_T), yh, yl, kh, kl, cell, pos, wpar, dirn,
                                                surv, closed, tick, alive, tal, cnt], device=device)
    else:
        for arr, key, dt in ((yh, "y", np.float32), (kh, "k", np.float32), (cell, "cell", np.int32),
                             (pos, "pos", np.float32), (wpar, "wpar", np.float32), (dirn, "dirn", np.int32)):
            arr.assign(np.asarray(custom[key], dt))
        surv.assign(np.ones(n))
        alive.assign(np.ones(n, np.int32))
        closed.assign(np.asarray(custom.get("closed", np.zeros(n)), np.int32))
        t = np.zeros((n, K.NTAL))
        t[:, K.W_IN] = np.asarray(custom["y"], np.float32).astype(float)
        tal.assign(t)
    y0 = yh.numpy().copy() if keep_state else None
    k0 = kh.numpy().copy() if keep_state else None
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
                          int(geom.full), int(geom.p_face), int(inner_reflect), int(geom.nbins), fp, ftr, tab,
                          int(mode), d_dth, d_h, d_vs, d_invvt, wp.float64(G.TAU_PUMP), d_nh, d_n5, int(m),
                          int(FINE_ID), float(1/math.sqrt(m)), d_spec, d_stream, d_local, yh, yl, kh, kl, cell,
                          pos, wpar, dirn, surv, closed, tick, alive, tal, cnt, res], device=device)
        wp.synchronize_device(device)
        thread_ticks += active.size*nt
        launches += 1
        al = alive.numpy()
        active = active[al[active] != 0]
        nt = int(min(block_cap, max(nt0, target/max(active.size, 1))))
    seconds = monotonic()-t0
    out = dict(tal=tal.numpy(), cnt=cnt.numpy(), res=res.numpy(), seconds=seconds, thread_ticks=thread_ticks,
               launches=launches, ticks=tick.numpy(), m=m, nh=nh.tolist(), n5=n5.tolist(),
               dth=dth.tolist(), h=hs.tolist())
    if keep_state:
        out.update(y0=y0, k0=k0, y=yh.numpy(), k=kh.numpy(), cell=cell.numpy(), pos=pos.numpy(),
                   wpar=wpar.numpy(), dirn=dirn.numpy())
    return out


# ---------------------------------------------------------------- host reductions (FP64, fixed order)

def reduce_groups(sim, geom, groups):
    """Per group, per species sufficient statistics (weighted by stratum mass / count)."""
    tal, cnt, res = sim["tal"], sim["cnt"], sim["res"]
    _, _, _, wts = strata_arrays()
    nb = geom.nbins
    out = []
    for gi, g in enumerate(groups):
        row = {}
        for si, s in enumerate(G.SPECIES):
            sl = slice((2*gi+si)*NPAR, (2*gi+si+1)*NPAR)
            t, c, r = tal[sl], cnt[sl], res[sl]
            w = wts
            P = t[:, K.T_PUMP]
            wP = w*P
            win, eta = t[:, K.W_IN], t[:, K.ETA]
            ever = c[:, K.C_EVER] != 0
            fates = t[:, K.T_RET]+t[:, K.T_ESC]+t[:, K.T_PUMP]+t[:, K.T_RES]
            efate = t[:, K.E_RET]+t[:, K.E_ESC]+t[:, K.E_RES]+t[:, K.E_PUMP]+t[:, K.WORK]
            band = np.zeros((len(W_EDGES)-1, len(ETA_EDGES)-1))
            wb = np.digitize(win, W_EDGES[1:-1])
            eb = np.digitize(eta, ETA_EDGES[1:-1])
            np.add.at(band, (wb, eb), wP)
            top = np.sort(wP)[::-1]
            row[s] = dict(
                P_pump=float(wP.sum()), P_ret=float((w*t[:, K.T_RET]).sum()), P_esc=float((w*t[:, K.T_ESC]).sum()),
                P_res=float((w*t[:, K.T_RES]).sum()), P_pump5=float((w*t[:, K.PUMP5]).sum()),
                P_ret_ever=float((w*t[:, K.T_RET])[ever].sum()), P_esc_ever=float((w*t[:, K.T_ESC])[ever].sum()),
                P_ever=float(w[ever].sum()), n_ever=int(ever.sum()),
                E_pump=float((w*t[:, K.E_PUMP]).sum()), E_kin=float((w*t[:, K.E_KIN]).sum()),
                E_in_pumped=float((wP*win).sum()), T_rem=float((w*t[:, K.T_REM]).sum()),
                work=float((w*t[:, K.WORK]).sum()), E_ret=float((w*t[:, K.E_RET]).sum()),
                E_esc=float((w*t[:, K.E_ESC]).sum()), E_res=float((w*t[:, K.E_RES]).sum()),
                T_closed=float((w*t[:, K.T_CLOSED]).sum()), T_fate=float((w*t[:, K.T_FATE]).sum()),
                R_closed=(w@r[:, nb:]).tolist(), R_open=(w@r[:, :nb]).tolist(),
                band_pump=band.tolist(), sum_wP2=float((wP**2).sum()), max_wP=float(top[0]),
                top10=float(top[:10].sum()), n_pumping=int((P > 0).sum()),
                cons_max=float(np.abs(fates-1).max()), cons_mean=float(np.abs(fates-1).mean()),
                energy_max=float(np.abs(win-efate).max()), energy_mean=float(np.abs(win-efate).mean()),
                fatal=int((c[:, K.C_FATAL] != 0).sum()), holds=int(c[:, K.C_HOLD].sum()),
                kicks=int(c[:, K.C_KICK].sum()), turns=int(c[:, K.C_TURN].sum()),
                closures=int(c[:, K.C_CLOS].sum()), events=int(c[:, K.C_EV].astype(np.int64).sum()),
                w_mean=float((w*win).sum()))
        row["group"] = g
        out.append(row)
    return out


def pooled(rows, geom):
    """Pooled rates over groups; p = sum_j .5 nu_j P_j; trapped density map; frozen-density jackknife."""
    Gn = len(rows)
    nu = {s: G.nu_entry(s) for s in G.SPECIES}

    def mean(key, s, sub=None):
        rr = rows if sub is None else [r for i, r in enumerate(rows) if i != sub]
        return np.mean([np.asarray(r[s][key]) for r in rr], axis=0)

    def rate(sub=None, key="P_pump"):
        return sum(.5*nu[s]*mean(key, s, sub) for s in G.SPECIES)
    p = rate()
    jk = np.array([rate(g) for g in range(Gn)])
    se = math.sqrt((Gn-1)/Gn*np.sum((jk-jk.mean())**2)) if Gn > 1 else float("nan")
    Vp = geom.Vp
    ftr = np.array([nu[s]*G.L_C*mean("R_closed", s)/(2*Vp) for s in G.SPECIES])
    fopen = np.array([nu[s]*G.L_C*mean("R_open", s)/(2*Vp) for s in G.SPECIES])
    occ = 2*np.sum(Vp*np.sum(.5*ftr, axis=0))/(G.L_C*G.TAU_PUMP)
    per = {s: {k: float(mean(k, s)) for k in ("P_pump", "P_ret", "P_esc", "P_res", "P_pump5", "P_ever", "E_pump",
                                               "E_kin", "E_in_pumped", "T_rem", "work", "T_closed", "T_fate")}
           for s in G.SPECIES}
    for s in G.SPECIES:
        P = per[s]["P_pump"]
        per[s].update(W_in_pumped=per[s]["E_in_pumped"]/P if P else None,
                      W_rem=per[s]["E_pump"]/P if P else None, K_rem=per[s]["E_kin"]/P if P else None,
                      t_rem_s=per[s]["T_rem"]/P if P else None,
                      ess=float(sum(r[s]["P_pump"] for r in rows)**2/max(sum(r[s]["sum_wP2"] for r in rows), 1e-300)),
                      top10_share=float(sorted([r[s]["top10"] for r in rows])[-1]/max(sum(r[s]["P_pump"] for r in rows), 1e-300)),
                      band_pump=(mean("band_pump", s)/P).tolist() if P else None,
                      P_ret_ever=float(mean("P_ret_ever", s)), P_esc_ever=float(mean("P_esc_ever", s)))
    return dict(p=float(p), se=se, rel_se=se/p if p else None, jackknife=jk.tolist(), per_species=per,
                p5=float(rate(key="P_pump5")), f_tr=ftr.tolist(), f_open=fopen.tolist(), occupancy_identity=float(occ),
                groups=Gn)


# ---------------------------------------------------------------- configurations

def geometry_of(cfg):
    kind, case = cfg["geom"], cfg.get("case", "M")
    ref, bref = cfg.get("refine", 1), cfg.get("bin_refine", 1)
    if kind == "full":
        return G.full_geometry(case, ref, bref)
    if kind == "step":
        return G.step_geometry(case, cfg.get("x", 6.), ref, bref)
    if kind == "bridge":
        return G.bridge_geometry(cfg.get("x", 6.), refine=ref)
    raise KeyError(kind)


@lru_cache(maxsize=None)
def _fpass(kind, case, ref, bref, x):
    geom = geometry_of(dict(geom=kind, case=case, refine=ref, bin_refine=bref, x=x))
    return G.fpass_faces(geom)


def fpass_of(cfg):
    return _fpass(cfg["geom"], cfg.get("case", "M"), cfg.get("refine", 1), cfg.get("bin_refine", 1), cfg.get("x", 6.))


def base_field(cfg, geom, ftr=None):
    if cfg["bath"] == "uniform":
        fp = np.full(geom.nf, cfg.get("f", F_UNI))
    else:
        fp = fpass_of(cfg)
    return Field(fp, np.zeros((2, geom.nbins)) if ftr is None else ftr)


CONFIGS = {
    "bridge": dict(geom="bridge", mode=0, bath="uniform", f=F_UNI),
    "bridge_f95": dict(geom="bridge", mode=0, bath="uniform", f=.95*F_UNI),
    "M_cold": dict(geom="full", case="M", mode=0, bath="uniform"),
    "M_i": dict(geom="step", case="M", mode=1, bath="uniform"),
    "M_ii": dict(geom="full", case="M", mode=1, bath="uniform"),
    "M_iv": dict(geom="full", case="M", mode=1, bath="closed"),
    "M_iii": dict(geom="full", case="M", mode=2, bath="closed"),
    "S_iii": dict(geom="full", case="S", mode=2, bath="closed"),
    "Lg_iii": dict(geom="full", case="Lg", mode=2, bath="closed"),
    "M_iii_dz2": dict(geom="full", case="M", mode=2, bath="closed", refine=2),
    "M_iii_dt2": dict(geom="full", case="M", mode=2, bath="closed", ticks=32),
    "M_iii_bins2": dict(geom="full", case="M", mode=2, bath="closed", bin_refine=2),
    "M_iii_h8": dict(geom="full", case="M", mode=2, bath="closed", horizon=8., snap=5.),
}


def code_identity():
    return {p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in CODE}


# ---------------------------------------------------------------- units and checkpoints

def unit_path(key):
    return UNITS/(key.replace("/", "__")+".json")


def run_unit(name, cfg, field, chunk, check, rep=None):
    """One unit: CHUNK groups of one configuration at one field. Cached and mirrored (c17_batches.commit)."""
    groups = list(range(chunk*CHUNK, (chunk+1)*CHUNK))
    key = f"{name}/{field.key()}/u{chunk:02d}"
    path = unit_path(key)
    ident = dict(key=key, cfg=cfg, field=dict(fp=field.fp.astype(float).tolist(), ftr=field.ftr.astype(float).tolist()),
                 groups=groups, code=code_identity())
    if path.exists():
        data = path.read_bytes()
        r = json.loads(data)
        if r["ident"] != json.loads(encode(ident)) and not compatible(r["ident"], json.loads(encode(ident))):
            raise ValueError(f"changed identity for {key}")
        commit(BACKUP/"units"/path.name, data)
        if rep:
            rep.unit_done("Units", key, already=True)
        return r
    if rep:
        rep.unit_started("Units", key)
        rep.set_activity(key)
    geom = geometry_of(cfg)
    sim = simulate(geom, cfg["mode"], field, groups, ticks=cfg.get("ticks", TICKS), horizon=cfg.get("horizon", 5.),
                   snap=cfg.get("snap"), check=check)
    rows = reduce_groups(sim, geom, groups)
    r = dict(key=key, ident=json.loads(encode(ident)), rows=rows, seconds=sim["seconds"],
             thread_ticks=int(sim["thread_ticks"]), launches=sim["launches"],
             max_ticks=int(sim["ticks"].max()), active_ticks=int(sim["ticks"].astype(np.int64).sum()),
             device=wp.get_device("cuda:0").name, warp=wp.__version__)
    data = encode(r)
    commit(path, data)
    commit(BACKUP/"units"/path.name, data)
    print(key, round(sim["seconds"], 2), "s", r["active_ticks"], "ticks", flush=True)
    if rep:
        rep.unit_done("Units", key)
    return r


def evaluate(name, cfg, field, ngroups, check, rep=None):
    nchunk = ngroups//CHUNK
    units = [run_unit(name, cfg, field, c, check, rep) for c in range(nchunk)]
    rows = [row for u in units for row in u["rows"]]
    geom = geometry_of(cfg)
    out = pooled(rows, geom)
    out.update(seconds=sum(u["seconds"] for u in units), active_ticks=sum(u["active_ticks"] for u in units),
               thread_ticks=sum(u["thread_ticks"] for u in units), field_key=field.key(),
               fatal=sum(r[s]["fatal"] for r in rows for s in G.SPECIES),
               cons_max=max(r[s]["cons_max"] for r in rows for s in G.SPECIES),
               energy_max=max(r[s]["energy_max"] for r in rows for s in G.SPECIES),
               energy_mean=float(np.mean([r[s]["energy_mean"] for r in rows for s in G.SPECIES])),
               holds=sum(r[s]["holds"] for r in rows for s in G.SPECIES))
    return out, rows


def close(name, cfg, ngroups, check, rep=None, start=None, max_iter=8, log=print, burn=3, mix_after=None):
    """Occupancy fixed point (section 4.3): common field for all groups, update f_tr from the pooled closed
    residence. Mixing: half mixing once p oscillates (mix_after None), or half mixing from update mix_after on.
    The note's stop rule (two successive |dp|/p < .005 with the L1 residual < .02 and the 95%-weight bins changing
    by < .02 of the total local density) is evaluated and reported. Because the sample map at 24 groups is rough at
    the 1% level, the estimate is the mean of p over iterations >= burn, with their scatter reported as closure
    noise, and the field handed on is the mean of the output fields over the same iterations."""
    geom = geometry_of(cfg)
    fp = fpass_of(cfg)
    fpb = G.fpass_bins(geom, fp)
    ftr = np.zeros((2, geom.nbins)) if start is None else np.asarray(start, float).reshape(2, -1)
    hist = []
    ok = 0
    mix = 1.
    converged = False
    for it in range(max_iter):
        if mix_after is not None and it >= mix_after+1:
            mix = .5
        field = Field(fp, ftr)
        res, rows = evaluate(name, cfg, field, ngroups, check, rep)
        new = np.asarray(res["f_tr"])
        w = np.asarray(geom.Vp)
        l1 = float(np.sum(w*np.abs(new-ftr).sum(0))/max(np.sum(w*new.sum(0)), 1e-300))
        pw = np.asarray(res["f_tr"]).sum(0)*w
        order = np.argsort(pw)[::-1]
        keep = order[:np.searchsorted(np.cumsum(pw[order])/pw.sum(), .95)+1]
        local = fpb+.5*(new.sum(0))
        loc_change = float(np.max(np.abs(.5*(new-ftr).sum(0))[keep]/local[keep]))
        dp = abs(res["p"]-hist[-1]["p"])/res["p"] if hist else None
        hist.append(dict(it=it, p=res["p"], se=res["se"], dp=dp, l1=l1, loc_change=loc_change, mix=mix,
                         field_key=field.key(), f_tr_in=ftr.tolist(), f_tr_out=new.tolist()))
        log(name, "iter", it, "p", round(res["p"], 6), "se", round(res["se"], 6), "dp", dp, "L1", round(l1, 4),
            "loc", round(loc_change, 4))
        good = dp is not None and dp < .005 and l1 < .02 and loc_change < .02
        ok = ok+1 if good else 0
        if ok >= 2:
            converged = True
            break
        if mix_after is None and len(hist) >= 3 and (hist[-1]["p"]-hist[-2]["p"])*(hist[-2]["p"]-hist[-3]["p"]) < 0:
            mix = .5
        ftr = (1-mix)*ftr+mix*new
    tail = hist[min(burn, len(hist)-1):]
    ps = np.array([h["p"] for h in tail])
    avg_field = np.mean([np.asarray(h["f_tr_out"]) for h in tail], axis=0)
    summary = dict(p_mean=float(ps.mean()), p_sd=float(ps.std(ddof=1)) if len(ps) > 1 else None,
                   p_sem_closure=float(ps.std(ddof=1)/math.sqrt(len(ps))) if len(ps) > 1 else None,
                   iterations_averaged=[h["it"] for h in tail], se_frozen_last=res["se"],
                   se_frozen_mean=float(np.mean([h["se"] for h in tail])), stop_rule_met=converged)
    return dict(result=res, rows=rows, history=hist, converged=converged, field=field, fpass_bins=fpb.tolist(),
                summary=summary, avg_field=avg_field)


# Units written by the driver of commit 5fbffcc stay valid: up to `def close(` (the simulation and reduction path)
# that driver and the current one are byte-identical apart from the compatibility clause in run_unit, which is
# removed before hashing; only the closure loop and the run modes changed after it.
DRIVER_5FBFFCC = "57967f0305de8ecc57ca1a9bb235129beac9823f6af027e09e798f9b05b96020"
PREFIX_5FBFFCC = "5c627d53328fb8d79213618f499144060decbd59afc480a078b35a943ea16ff0"
CLAUSE = b' and not compatible(r["ident"], json.loads(encode(ident)))'


def compatible(old, new):
    me = HERE.relative_to(ROOT).as_posix()
    if old.get("code", {}).get(me) != DRIVER_5FBFFCC:
        return False
    data = HERE.read_bytes()
    prefix = data[:data.index(b"\ndef close(")+1]
    if prefix.count(CLAUSE) != 1 or digest(prefix.replace(CLAUSE, b"")) != PREFIX_5FBFFCC:
        return False
    old = dict(old, code=dict(old["code"], **{me: new["code"][me]}))
    return old == new


# ---------------------------------------------------------------- run modes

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
    return rep, check, pause


def save(name, doc):
    data = encode(doc)
    for p in (CACHE/name, BACKUP/name):
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(data)
        if digest(p.read_bytes()) != digest(data):
            raise ValueError(f"readback {p}")
    return data


def mode_pilot(args):
    rep, check, pause = reporter("T-298 pilot", ["pilot"])
    try:
        cfg = dict(CONFIGS["M_iii"])
        geom = geometry_of(cfg)
        field = Field(fpass_of(cfg), np.zeros((2, geom.nbins)))
        rep.unit_started("Units", "pilot")
        t0 = monotonic()
        sim = simulate(geom, cfg["mode"], field, [900, 901], check=check)
        rows = reduce_groups(sim, geom, [900, 901])
        tk = sim["ticks"].astype(np.int64)
        q = np.quantile(tk, [.5, .9, .99, .999, 1.])
        doc = dict(seconds=sim["seconds"], wall=monotonic()-t0, thread_ticks=sim["thread_ticks"],
                   active_ticks=int(tk.sum()), launches=sim["launches"], tick_quantiles=q.tolist(),
                   slowest_1pct_ticks=int(np.sort(tk)[-len(tk)//100:].sum()),
                   rate_active=float(tk.sum()/sim["seconds"]), rows=rows,
                   note="groups 900-901 are timing-only (not production streams); full warm, mapped f_pass, "
                        "f_tr = 0, 5 tau")
        save("pilot.json", doc)
        rep.unit_done("Units", "pilot")
        print(json.dumps({k: v for k, v in doc.items() if k != "rows"}), flush=True)
        rep.close(state="finished", message="pilot timed")
        return 0
    except InterruptedError:
        rep.close(state="paused", message="pilot paused")
        return 3


def mode_bridge(args):
    keys = [f"bridge/u{c:02d}" for c in range(GROUPS//CHUNK)]+[f"bridge_f95/u{c:02d}" for c in range(GROUPS//CHUNK)]
    rep, check, pause = reporter("T-298 bridge", keys)
    try:
        out = {}
        for name in ("bridge", "bridge_f95"):
            cfg = CONFIGS[name]
            geom = geometry_of(cfg)
            res, rows = evaluate(name, cfg, base_field(cfg, geom), GROUPS, check, rep)
            out[name] = res
            print(name, res["p"], res["se"], flush=True)
        p1, p2 = out["bridge"]["p"], out["bridge_f95"]["p"]
        beta = math.log(p1/p2)/math.log(1/.95)
        fpb = float(G.fpass_faces(G.bridge_geometry())[-1])
        f = F_UNI
        for _ in range(200):
            f = fpb+.075*p1*(f/F_UNI)**beta
        lay = G.p_layer(F_UNI)
        doc = dict(runs=out, beta=beta, fpass_plateau=fpb, f_closed=f, p_closed=p1*(f/F_UNI)**beta,
                   p_layer=lay, ratio_t282=p1/G.P_T282, ratio_layer=p1/lay["p"],
                   passed=abs(p1/G.P_T282-1) <= .10)
        save("bridge.json", doc)
        print(json.dumps({k: v for k, v in doc.items() if k != "runs"}), flush=True)
        rep.close(state="finished", message="bridge scored")
        return 0
    except InterruptedError:
        rep.close(state="paused", message="resume at the first unfinished unit")
        return 3


def mode_run(args):
    names = args.cases.split(",")
    keys = [n for n in names]
    rep, check, pause = reporter("T-298 production", keys)
    try:
        done = {}
        prod = CACHE/"production.json"
        if prod.exists():
            done = json.loads(prod.read_bytes())
        for name in names:
            cfg = CONFIGS[name]
            geom = geometry_of(cfg)
            if cfg["bath"] == "uniform":
                res, rows = evaluate(name, cfg, base_field(cfg, geom), args.groups, check, rep)
                done[name] = dict(result=res, converged=None, cfg=cfg)
            else:
                start = None
                src = cfg.get("start") or {"M_iii": "M_iv", "S_iii": "M_iii", "Lg_iii": "M_iii",
                                           "M_iii_bins2": None}.get(name)
                if src and src in done:
                    start = done[src]["avg_field"]
                if name == "M_iv":
                    r = close(name, cfg, args.groups, check, rep, start=start, max_iter=8, burn=3)
                else:
                    r = close(name, cfg, args.groups, check, rep, start=start, max_iter=4, burn=1, mix_after=1)
                done[name] = dict(result=r["result"], converged=r["converged"], history=r["history"], cfg=cfg,
                                  field_ftr=np.asarray(r["field"].ftr, float).tolist(), fpass_bins=r["fpass_bins"],
                                  fpass_faces=fpass_of(cfg).tolist(), Vp=geom.Vp.tolist(), start_from=src,
                                  summary=r["summary"], avg_field=np.asarray(r["avg_field"]).tolist())
            save("production.json", done)
            rep.unit_done("Units", name)
            print(name, "p", done[name]["result"]["p"], "se", done[name]["result"]["se"], flush=True)
        rep.close(state="finished", message="production cases done")
        return 0
    except InterruptedError:
        rep.close(state="paused", message="resume reruns from the cached units")
        return 3


def mode_gate6(args):
    names = ["M_iii_dz2", "M_iii_dt2", "M_iii_h8", "M_iii_bins2"]
    rep, check, pause = reporter("T-298 gate 6", names)
    try:
        prod = json.loads((CACHE/"production.json").read_bytes())
        base = prod["M_iii"]
        ftr = np.asarray(base["field_ftr"])
        out = {}
        for name in names:
            cfg = CONFIGS[name]
            geom = geometry_of(cfg)
            if name == "M_iii_bins2":
                start = np.repeat(np.asarray(base["avg_field"]), 2, axis=1)
                r = close(name, cfg, args.groups, check, rep, start=start, max_iter=3, burn=1, mix_after=1)
                out[name] = dict(result=r["result"], history=r["history"], converged=r["converged"],
                                 summary=r["summary"])
            else:
                if name == "M_iii_dz2":
                    field = Field(fpass_of(cfg), ftr)
                else:
                    field = Field(fpass_of(cfg), ftr)
                res, rows = evaluate(name, cfg, field, args.groups, check, rep)
                out[name] = dict(result=res)
            rep.unit_done("Units", name)
            print(name, out[name]["result"]["p"], flush=True)
            save("gate6.json", out)
        rep.close(state="finished", message="gate 6 runs done")
        return 0
    except InterruptedError:
        rep.close(state="paused", message="resume reruns from the cached units")
        return 3


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("gates", "pilot", "bridge", "run", "gate6"))
    ap.add_argument("--cases", default="M_cold,M_i,M_ii,M_iv,M_iii,S_iii,Lg_iii")
    ap.add_argument("--groups", type=int, default=GROUPS)
    args = ap.parse_args()
    if args.mode == "gates":
        import t298_gates
        return t298_gates.main()
    return dict(pilot=mode_pilot, bridge=mode_bridge, run=mode_run, gate6=mode_gate6)[args.mode](args)


if __name__ == "__main__":
    raise SystemExit(main())
