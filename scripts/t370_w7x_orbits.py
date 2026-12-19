"""T-370 stage B: collisionless 3.5 MeV alpha prompt-loss screen on a SCALED VACUUM COPY of W7-X standard.

Spec: notes/t368_industry_look_scope.md section 3c and queue row 4.  Stage A (scripts/t370_w7x_field.py)
supplies the vacuum field interpolant, the axis, the closed surfaces, the edge and the launch shells.

Scaled vacuum copy: lengths x L so the edge encloses 444 m^3, field x kB so the volume-mean |B| is 5.86 T
(as T-339).  It is the W7-X standard coil geometry at reactor size, not a published plant and not a
plasma-loaded equilibrium.

Guiding centre (scope 3c, static vacuum field, no electric field).  With curl B = 0, curl b = b x grad|B| / |B|,
so B* = B + (m u / q|B|) b x grad|B| and D = b.B* = |B|.  In units of path length (t~ = v0 t) and speed v0:
    dX/dt~ = u b + rho0 (u^2 + mu |B|) / |B|^2  b x grad|B|,     du/dt~ = -mu b.grad|B|,
    rho0 = m v0 / q,   mu = (1 - xi^2) / (2 |B_birth|),   energy u^2/2 + mu |B| = 1/2.
Step: implicit midpoint with the Gonzalez discrete gradient of |B| in both equations, so the energy is
conserved to the fixed-point tolerance (the T-339 divided-difference idea in Cartesian coordinates).
Loss: first reach of the certified edge, s >= 1, from an s-map (fifth interpolated field) built from the
stage A surfaces.  Full-orbit references: Boris push in the direct coil sum (the T-261 filaments, scaled).

Modes: smap (CPU), gates (GPU: controls, references, probe), run (GPU, checkpointed), score (CPU), finding.
"""
import argparse
import json
import sys
from math import pi, sqrt
from pathlib import Path
from time import monotonic

import numpy as np
import warp as wp
from scipy.ndimage import spline_filter1d
from scipy.spatial import cKDTree
from scipy.stats import beta as beta_dist

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import t370_w7x_field as fa  # noqa: E402
from c17_batches import ROOT, MIRROR, digest, encode  # noqa: E402

LOGD, BACKUP = fa.LOGD, fa.BACKUP
STATE = LOGD/"stageB.json"
GRID5 = LOGD/"w7x_grid5.npz"
CKPT = LOGD/"stageB_run.npz"
CKPT2 = LOGD/"stageB_half.npz"

QE = 1.602176634e-19
MA = 6.6446573450e-27          # alpha particle mass, kg
E0 = 3.5e6*QE
V0 = sqrt(2*E0/MA)
RHO0 = MA*V0/(2*QE)            # T m
STEP = 0.3                     # guiding-centre step, m of path
TOL = 1e-12                    # fixed-point tolerance, m
MAXIT = 30
NPER_SHELL = 4096
EXTRA_SURFACES = (0.19, 0.21, 0.23, 0.25)
# loss surface: nominal s = 1 (the inner edge); the s-map edge error (max 0.0127 in s) is bracketed by first
# reach of s = 0.975 and s = 1.025 (paths stop at 1.025)
S_LO, S_NOM, S_HI = 0.975, 1.0, 1.025
T1, T10 = 1e-3, 1e-2           # s

vec8d = wp.types.vector(length=8, dtype=wp.float64)


def stage_a():
    st = json.loads(fa.STATE.read_bytes())
    if st.get("verdict", {}).get("outcome") not in ("interior and edge usable", "interior only"):
        raise RuntimeError("stage A gives no usable interior")
    return st


def scaling(st):
    sc = st["derive"]["scaled_copy"]
    return sc["length_factor"], sc["field_factor"], sc["minor_radius_m"]


# ---------------------------------------------------------------- s-map (CPU)
def smap_lines(st):
    rows = st["scan"]["rows"]+st["bisect1"]["rows"]+st["bisect2"]["rows"]
    lo = st["bisect2"]["edge_lo"]
    held = {r["r_start"] for r in st["bisect2"]["rows"][-2:]}
    use = {}
    for r in rows:
        if r["closed"] and r["r_start"] <= lo+1e-12 and r["r_start"] not in held:
            use[r["r_start"]] = r
    use = sorted(use.values(), key=lambda r: r["r_start"])
    phi_e = use[-1]["flux_Wb"]
    rho = np.sqrt([r["flux_Wb"]/phi_e for r in use])
    if np.any(np.diff(rho) <= 0) or abs(use[-1]["r_start"]-lo) > 1e-12:
        raise ValueError("surface fluxes not monotone or edge missing")
    return use, rho


def smooth_curve(P, n):
    """Periodic cubic spline through an ordered closed point set, by cumulative chord length; n samples."""
    from scipy.interpolate import CubicSpline
    Q = np.vstack([P, P[:1]])
    t = np.concatenate([[0.], np.cumsum(np.linalg.norm(np.diff(Q, axis=0), axis=1))])
    spl = CubicSpline(t, Q, bc_type="periodic", axis=0)
    return spl(np.linspace(0, t[-1], n, endpoint=False))


def u_smap(sb, check, log):
    from matplotlib.path import Path as MPath
    st = stage_a()
    grid = fa.Grid.load()
    use, rho = smap_lines(st)
    x = st["axis"]["true_axis_phi0"]
    extra = np.array(EXTRA_SURFACES)
    radii = np.concatenate([[r["r_start"] for r in use], extra])
    t0 = monotonic()
    tr = fa.trace(grid.fn, x[0]+radii, np.full(len(radii), x[1]), 500, 128, sections=128, check=check)
    ax = fa.trace(grid.fn, [x[0]], [x[1]], 1, 128, sections=128)["sec"][0]
    log(f"s-map lines traced in {monotonic()-t0:.0f} s")
    # extra candidate surfaces in the wide gaps: keep those that pass the stage A closed test, inside the edge
    ctr = np.array(st["axis"]["axis_sections"][0])
    phi_e = use[-1]["flux_Wb"]
    a_w = st["derive"]["minor_radius_m"]
    keep = list(range(len(use)))
    flux = [r["flux_Wb"] for r in use]
    added = []
    for q in range(len(use), len(radii)):
        p0 = tr["sec"][q, 0::128][1:501]
        c = fa.classify(p0, ctr, fa.CLOSE_TOL*a_w) if tr["alive"][q] else dict(closed=False, reason="lost")
        fl = fa.flux(grid, ctr, fa.section_geometry(p0, ctr)[0]) if c["closed"] else None
        added.append(dict(r_start=float(radii[q]), closed=c["closed"], reason=c["reason"], flux_Wb=fl))
        if c["closed"] and fl < phi_e:
            keep.append(q)
            flux.append(fl)
    keep = [keep[i] for i in np.argsort([flux[i] for i in range(len(keep))])]
    rho = np.sqrt(np.sort(flux)/phi_e)
    if np.any(np.diff(radii[keep]) <= 0) or np.any(np.diff(rho) <= 0):
        raise ValueError("surface order")
    sec = tr["sec"][keep]
    use = [None]*len(keep)
    order = [np.argsort(np.arctan2(sec[i, 0::128][:500, 1]-ax[0, 1], sec[i, 0::128][:500, 0]-ax[0, 0]))
             for i in range(len(use))]
    spec = fa.GRID_SPEC
    nR, nZ, nphi = spec["nR"], spec["nZ"], spec["nphi"]
    Z0 = -spec["hZ"]*(nZ-1)/2
    RR, ZZ = np.meshgrid(spec["R0"]+spec["hR"]*np.arange(nR), Z0+spec["hZ"]*np.arange(nZ), indexing="ij")
    nodes = np.stack([RR.ravel(), ZZ.ravel()], 1)
    S = np.empty((nphi, nR, nZ))
    viol = 0
    a_w = st["derive"]["minor_radius_m"]
    nL = len(use)
    kref = int(np.argmin(np.abs(rho[:-1]-0.9)))
    for p in range(nphi):
        if p % 16 == 0:
            check()
        polys = [smooth_curve(sec[i, p::128][:500][order[i]], 2000) for i in range(nL)]
        lo_, hi_ = polys[-1].min(0)-.01, polys[-1].max(0)+.01
        box = np.all((nodes >= lo_) & (nodes <= hi_), axis=1)
        inside = np.zeros((nL, len(nodes)), bool)
        for i, P in enumerate(polys):
            inside[i, box] = MPath(np.vstack([P[::2], P[:1]]), closed=True).contains_points(nodes[box])
        viol += int(np.sum(inside[:-1] & ~inside[1:]))
        c = inside.sum(0)
        j = nL-c                    # innermost surface containing the node (nL: outside the edge)
        d = np.full((nL+1, len(nodes)), np.nan)
        for q in range(nL):
            need = (j == q) | (j == q+1)
            if q == nL-1:
                need |= j == nL
            if need.any():
                d[q, need] = cKDTree(polys[q]).query(nodes[need])[0]
        dax = np.hypot(nodes[:, 0]-ax[p, 0], nodes[:, 1]-ax[p, 1])
        r_ = np.empty(len(nodes))
        out = j == nL
        # outside the edge: continue with the local normal slope of rho (edge against the surface nearest rho 0.9)
        if out.any():
            de, foot = cKDTree(polys[-1]).query(nodes[out])
            dk = cKDTree(polys[kref]).query(polys[-1][foot])[0]
            r_[out] = 1+de*(1-rho[kref])/dk
        core = j == 0
        r_[core] = rho[0]*dax[core]/(dax[core]+d[0, core])
        mid = ~out & ~core
        jj = j[mid]
        di, do = d[jj-1, np.nonzero(mid)[0]], d[jj, np.nonzero(mid)[0]]
        r_[mid] = rho[jj-1]+(rho[jj]-rho[jj-1])*di/(di+do)
        S[p] = (r_*r_).reshape(nR, nZ)
    F = spline_filter1d(S, order=3, axis=0, mode="grid-wrap")
    F = spline_filter1d(F, order=3, axis=1, mode="mirror")
    F = spline_filter1d(F, order=3, axis=2, mode="mirror")
    with np.load(fa.GRID) as g:
        coef = np.concatenate([g["coef"], np.concatenate([F[-1:], F, F[:2]], axis=0)[..., None]], axis=-1)
        meta = {k: g[k] for k in ("R0", "hR", "Z0", "hZ", "nphi")}
    fa.save_npz(GRID5, BACKUP/GRID5.name, coef=coef, **meta)
    # validation on the held-out shell lines and on the edge and axis
    g5 = Grid5.load()
    sh = np.load(fa.SHELLS)
    shells = st["derive"]["shells"]
    val = {}
    for q, s_row in enumerate(shells):
        pts = sh["store"][q][::7]
        v, ok = g5.eval(pts[:, 0], pts[:, 1], pts[:, 2])
        val[s_row["label"]] = dict(s_target=s_row["s"], points=len(pts), max_abs_err=float(np.abs(v[:, 4]-s_row["s"]).max()),
                                   max_reff_err_over_a=float((np.abs(np.sqrt(np.clip(v[:, 4], 0, None))-np.sqrt(s_row["s"]))).max()),
                                   mean_err=float(np.mean(v[:, 4]-s_row["s"])))
    e = sec[-1, ::3]
    phe = np.arange(0, sec.shape[1], 3)*fa.PERIOD/128
    v, _ = g5.eval(e[:, 0], phe, e[:, 1])
    val["edge"] = dict(max_abs_err=float(np.abs(v[:, 4]-1).max()))
    v, _ = g5.eval(ax[:, 0], np.arange(len(ax))*fa.PERIOD/128, ax[:, 1])
    val["axis"] = dict(max_abs=float(np.abs(v[:, 4]).max()))
    sb["smap"] = dict(lines=nL, extra_surfaces=added, nested_violations=viol, validation=val, seconds=monotonic()-t0,
                      file_sha256=digest(GRID5.read_bytes()),
                      passed=bool(viol == 0 and all(val[k]["max_abs_err"] < 0.005 for k in ("s025", "s050"))
                                  and val["edge"]["max_abs_err"] < 0.005))
    log(f"s-map: {sb['smap']}")
    return sb["smap"]["passed"]


class Grid5(fa.Grid):
    def __init__(self, coef, R0, hR, Z0, hZ, nphi):
        # same layout as fa.Grid, five fields (the parent reshapes to four)
        self.coef = coef
        self.flat = coef.reshape(-1, coef.shape[-1])
        self.R0, self.hR, self.Z0, self.hZ = R0, hR, Z0, hZ
        self.nphi = nphi
        self.hp = fa.PERIOD/nphi
        _, self.nR, self.nZ, _ = coef.shape
        a, b, c = np.meshgrid(np.arange(4), np.arange(4), np.arange(4), indexing="ij")
        self.off = ((a*self.nR+b)*self.nZ+c).ravel()

    @classmethod
    def load(cls, path=GRID5):
        with np.load(path) as d:
            return cls(d["coef"], *[float(d[k]) for k in ("R0", "hR", "Z0", "hZ")], int(d["nphi"]))


# ---------------------------------------------------------------- device code
@wp.func
def bw(t: wp.float64):
    one = wp.float64(1.0)
    six = wp.float64(6.0)
    s = one-t
    return wp.vec4d(s*s*s/six, (wp.float64(3.0)*t*t*t-wp.float64(6.0)*t*t+wp.float64(4.0))/six,
                    (wp.float64(-3.0)*t*t*t+wp.float64(3.0)*t*t+wp.float64(3.0)*t+one)/six, t*t*t/six)


@wp.func
def dbw(t: wp.float64):
    one = wp.float64(1.0)
    half = wp.float64(0.5)
    return wp.vec4d(-(one-t)*(one-t)*half, (wp.float64(3.0)*t*t-wp.float64(4.0)*t)*half,
                    (wp.float64(-3.0)*t*t+wp.float64(2.0)*t+one)*half, t*t*half)


@wp.func
def fld(c: wp.array2d(dtype=wp.float64), gp: wp.array(dtype=wp.float64), x: wp.float64, y: wp.float64,
        z: wp.float64, grad: int):
    """(Bx, By, Bz, |B|, d|B|/dx, d|B|/dy, d|B|/dz, s) of the scaled copy at the scaled point (x, y, z).
    gp: R0, hR, Z0, hZ, hphi, nR, nZ, nphi, L, kB, period.  Outside the grid: |B| = -1, s = 1e9."""
    zero = wp.float64(0.0)
    L = gp[8]
    kB = gp[9]
    X = x/L
    Y = y/L
    Zc = z/L
    R = wp.sqrt(X*X+Y*Y)
    per = gp[10]
    ph = wp.atan2(Y, X)
    ph = ph-per*wp.floor(ph/per)
    u = (R-gp[0])/gp[1]
    w = (Zc-gp[2])/gp[3]
    v = ph/gp[4]
    i = int(wp.floor(u))
    k = int(wp.floor(w))
    j = int(wp.floor(v))
    nR = int(gp[5])
    nZ = int(gp[6])
    nphi = int(gp[7])
    if i < 1 or i > nR-3 or k < 1 or k > nZ-3:
        return vec8d(zero, zero, zero, wp.float64(-1.0), zero, zero, zero, wp.float64(1.0e9))
    if j > nphi-1:
        j = nphi-1
    if j < 0:
        j = 0
    tu = u-wp.float64(i)
    tv = v-wp.float64(j)
    tw = w-wp.float64(k)
    wu = bw(tu)
    wv = bw(tv)
    ww = bw(tw)
    du = dbw(tu)
    dv = dbw(tv)
    dw = dbw(tw)
    BR = zero
    Bp = zero
    BZ = zero
    Bm = zero
    S = zero
    gR = zero
    gP = zero
    gZ = zero
    for a in range(4):
        for b in range(4):
            base = ((j+a)*nR+(i-1+b))*nZ+(k-1)
            for cc in range(4):
                n = base+cc
                wt = wv[a]*wu[b]*ww[cc]
                m = c[n, 3]
                BR = BR+wt*c[n, 0]
                Bp = Bp+wt*c[n, 1]
                BZ = BZ+wt*c[n, 2]
                Bm = Bm+wt*m
                S = S+wt*c[n, 4]
                if grad == 1:
                    gR = gR+wv[a]*du[b]*ww[cc]*m
                    gP = gP+dv[a]*wu[b]*ww[cc]*m
                    gZ = gZ+wv[a]*wu[b]*dw[cc]*m
    cs = X/R
    sn = Y/R
    gR = gR/gp[1]
    gP = gP/(gp[4]*R)
    gZ = gZ/gp[3]
    sc = kB/L
    return vec8d(kB*(BR*cs-Bp*sn), kB*(BR*sn+Bp*cs), kB*BZ, kB*Bm, sc*(gR*cs-gP*sn), sc*(gR*sn+gP*cs), sc*gZ, S)


@wp.func
def gc_step(c: wp.array2d(dtype=wp.float64), gp: wp.array(dtype=wp.float64), x0: wp.vec3d, u0: wp.float64,
            mu: wp.float64, B0: wp.float64, h: wp.float64, rho0: wp.float64, tol: wp.float64, maxit: int):
    """Implicit midpoint with the discrete gradient of |B|.  Returns x1, u1, |B|(x1), iterations, ok, s(x1)."""
    zero = wp.float64(0.0)
    half = wp.float64(0.5)
    f0 = fld(c, gp, x0[0], x0[1], x0[2], 1)
    bv = wp.vec3d(f0[0], f0[1], f0[2])
    b0 = bv/wp.length(bv)
    g0 = wp.vec3d(f0[4], f0[5], f0[6])
    cc0 = rho0*(u0*u0+mu*B0)/(B0*B0)
    x1 = x0+h*(u0*b0+cc0*wp.cross(b0, g0))
    u1 = u0-h*mu*wp.dot(b0, g0)
    ok = zero
    its = zero
    for it in range(maxit):
        xm = (x0+x1)*half
        fm = fld(c, gp, xm[0], xm[1], xm[2], 1)
        f1 = fld(c, gp, x1[0], x1[1], x1[2], 0)
        if fm[3] < zero or f1[3] < zero:
            ok = wp.float64(-1.0)
            break
        bm = wp.vec3d(fm[0], fm[1], fm[2])
        bm = bm/wp.length(bm)
        gm = wp.vec3d(fm[4], fm[5], fm[6])
        dX = x1-x0
        g = gm+(f1[3]-B0-wp.dot(gm, dX))/wp.dot(dX, dX)*dX
        um = half*(u0+u1)
        Bmid = fm[3]
        ccm = rho0*(um*um+mu*Bmid)/(Bmid*Bmid)
        x1n = x0+h*(um*bm+ccm*wp.cross(bm, g))
        u1n = u0-h*mu*wp.dot(bm, g)
        err = wp.max(wp.length(x1n-x1), h*wp.abs(u1n-u1))
        x1 = x1n
        u1 = u1n
        its = its+wp.float64(1.0)
        if err < tol:
            ok = wp.float64(1.0)
            break
    f1 = fld(c, gp, x1[0], x1[1], x1[2], 0)
    return vec8d(x1[0], x1[1], x1[2], u1, f1[3], its, ok, f1[7])


@wp.kernel
def gc_run(st: wp.array2d(dtype=wp.float64), c: wp.array2d(dtype=wp.float64), gp: wp.array(dtype=wp.float64),
           out: wp.array2d(dtype=wp.float64), status: wp.array(dtype=int), snap: wp.array3d(dtype=wp.float64),
           h: wp.float64, rho0: wp.float64, tol: wp.float64, maxit: int, tmax: wp.float64, n: int, every: int,
           swall: wp.float64, s_lo: wp.float64, s_nom: wp.float64):
    """st: x, y, z, u, mu, t~, |B|, E0, steps.  out: t~ lost, s lost, max |E/E0-1|, iterations, max iterations,
    half-step retries.  status 0 alive, 1 lost (s >= swall), 2 reached tmax, 3 step failure."""
    i = wp.tid()
    if status[i] != 0:
        return
    half = wp.float64(0.5)
    one = wp.float64(1.0)
    x = wp.vec3d(st[i, 0], st[i, 1], st[i, 2])
    u = st[i, 3]
    mu = st[i, 4]
    t = st[i, 5]
    B = st[i, 6]
    E0 = st[i, 7]
    k = int(st[i, 8])
    for jj in range(n):
        if t >= tmax:
            status[i] = 2
            break
        r = gc_step(c, gp, x, u, mu, B, h, rho0, tol, maxit)
        its = r[5]
        if r[6] < half:
            hh = half*h
            r1 = gc_step(c, gp, x, u, mu, B, hh, rho0, tol, maxit)
            r = r1
            its = r1[5]
            if r1[6] > half:
                r = gc_step(c, gp, wp.vec3d(r1[0], r1[1], r1[2]), r1[3], mu, r1[4], hh, rho0, tol, maxit)
                its = its+r[5]
            out[i, 5] = out[i, 5]+one
            if r[6] < half:
                status[i] = 3
                break
        out[i, 3] = out[i, 3]+its
        out[i, 4] = wp.max(out[i, 4], its)
        x = wp.vec3d(r[0], r[1], r[2])
        u = r[3]
        B = r[4]
        t = t+h
        k = k+1
        E = half*u*u+mu*B
        out[i, 2] = wp.max(out[i, 2], wp.abs(E/E0-one))
        if every > 0:
            if k % every == 0:
                q = k//every-1
                if q < snap.shape[1]:
                    snap[i, q, 0] = x[0]
                    snap[i, q, 1] = x[1]
                    snap[i, q, 2] = x[2]
                    snap[i, q, 3] = t
                    if snap.shape[2] > 4:
                        snap[i, q, 4] = u
        if r[7] >= s_lo and out[i, 6] == wp.float64(0.0):
            out[i, 6] = t
        if r[7] >= s_nom and out[i, 7] == wp.float64(0.0):
            out[i, 7] = t
        if r[7] >= swall:
            status[i] = 1
            out[i, 0] = t
            out[i, 1] = r[7]
            break
    st[i, 0] = x[0]
    st[i, 1] = x[1]
    st[i, 2] = x[2]
    st[i, 3] = u
    st[i, 5] = t
    st[i, 6] = B
    st[i, 8] = wp.float64(k)


@wp.func
def bsum(xs: wp.array(dtype=wp.vec3d), ss: wp.array(dtype=wp.vec3d), p: wp.vec3d):
    B = wp.vec3d()
    for q in range(xs.shape[0]):
        d = p-xs[q]
        dd = wp.dot(d, d)
        B = B+wp.cross(ss[q], d)/(dd*wp.sqrt(dd))
    return B


@wp.kernel
def fo_run(st: wp.array2d(dtype=wp.float64), xs: wp.array(dtype=wp.vec3d), ss: wp.array(dtype=wp.vec3d),
           rec: wp.array3d(dtype=wp.float64), h: wp.float64, rho0: wp.float64, n: int, every: int, k0: int):
    """Boris push in the direct coil sum, normalised units.  Records X = x - rho0 B x v / B^2 every `every` steps."""
    i = wp.tid()
    half = wp.float64(0.5)
    one = wp.float64(1.0)
    two = wp.float64(2.0)
    x = wp.vec3d(st[i, 0], st[i, 1], st[i, 2])
    v = wp.vec3d(st[i, 3], st[i, 4], st[i, 5])
    for jj in range(n):
        B = bsum(xs, ss, x)
        tv = B*(h*half/rho0)
        sv = tv*(two/(one+wp.dot(tv, tv)))
        vp = v+wp.cross(v, tv)
        v = v+wp.cross(vp, sv)
        x = x+h*v
        kk = k0+jj+1
        if kk % every == 0:
            q = kk//every-1
            if q < rec.shape[1]:
                Bx = bsum(xs, ss, x)
                X = x-rho0*wp.cross(Bx, v)/wp.dot(Bx, Bx)
                rec[i, q, 0] = X[0]
                rec[i, q, 1] = X[1]
                rec[i, q, 2] = X[2]
                rec[i, q, 3] = wp.float64(kk)*h
                if rec.shape[2] > 4:
                    rec[i, q, 4] = wp.dot(v, Bx)/wp.length(Bx)
    st[i, 0] = x[0]
    st[i, 1] = x[1]
    st[i, 2] = x[2]
    st[i, 3] = v[0]
    st[i, 4] = v[1]
    st[i, 5] = v[2]


@wp.kernel
def fog_run(st: wp.array2d(dtype=wp.float64), c: wp.array2d(dtype=wp.float64), gp: wp.array(dtype=wp.float64),
            rec: wp.array3d(dtype=wp.float64), ev: wp.array2d(dtype=wp.float64), status: wp.array(dtype=int),
            h: wp.float64, rho0: wp.float64, n: int, every: int, chk: int, k0: int, kmax: int,
            s_lo: wp.float64, s_nom: wp.float64, s_hi: wp.float64):
    """Boris push in the interpolated field (same step and recording as fo_run).  Every `chk` steps the
    first-order gyrocentre X = x - rho0 B x v / B^2 is located on the s-map: ev[i, 0..2] = path at first
    s(X) >= s_lo, s_nom, s_hi (stop at s_hi, status 1).  status 2: reached kmax steps; 3: left the grid."""
    i = wp.tid()
    if status[i] != 0:
        return
    half = wp.float64(0.5)
    one = wp.float64(1.0)
    two = wp.float64(2.0)
    zero = wp.float64(0.0)
    x = wp.vec3d(st[i, 0], st[i, 1], st[i, 2])
    v = wp.vec3d(st[i, 3], st[i, 4], st[i, 5])
    f = fld(c, gp, x[0], x[1], x[2], 0)
    for jj in range(n):
        kk = k0+jj+1
        if kk > kmax:
            status[i] = 2
            break
        if f[3] < zero:
            status[i] = 3
            ev[i, 3] = wp.float64(kk-1)*h
            break
        B = wp.vec3d(f[0], f[1], f[2])
        tv = B*(h*half/rho0)
        sv = tv*(two/(one+wp.dot(tv, tv)))
        vp = v+wp.cross(v, tv)
        v = v+wp.cross(vp, sv)
        x = x+h*v
        f = fld(c, gp, x[0], x[1], x[2], 0)
        rq = kk % every == 0
        cq = kk % chk == 0
        if (rq or cq) and f[3] > zero:
            Bx = wp.vec3d(f[0], f[1], f[2])
            X = x-rho0*wp.cross(Bx, v)/wp.dot(Bx, Bx)
            fX = fld(c, gp, X[0], X[1], X[2], 0)
            s = fX[7]
            t = wp.float64(kk)*h
            if rq:
                q = kk//every-1
                if q < rec.shape[1]:
                    rec[i, q, 0] = X[0]
                    rec[i, q, 1] = X[1]
                    rec[i, q, 2] = X[2]
                    rec[i, q, 3] = t
                    if rec.shape[2] > 4:
                        rec[i, q, 4] = wp.dot(v, Bx)/wp.length(Bx)
            if cq:
                if s >= s_lo and ev[i, 0] == zero:
                    ev[i, 0] = t
                if s >= s_nom and ev[i, 1] == zero:
                    ev[i, 1] = t
                if s >= s_hi:
                    ev[i, 2] = t
                    status[i] = 1
                    break
    st[i, 0] = x[0]
    st[i, 1] = x[1]
    st[i, 2] = x[2]
    st[i, 3] = v[0]
    st[i, 4] = v[1]
    st[i, 5] = v[2]


# ---------------------------------------------------------------- host helpers
def gparams(meta, L, kB):
    R0, hR, Z0, hZ, nphi = meta
    return np.array([R0, hR, Z0, hZ, fa.PERIOD/nphi, 0, 0, nphi, L, kB, fa.PERIOD], float)


class Device:
    def __init__(self, coef, meta, L, kB, device="cuda:0"):
        self.dev = device
        nR, nZ = coef.shape[1], coef.shape[2]
        gp = gparams(meta, L, kB)
        gp[5], gp[6] = nR, nZ
        self.c = wp.array(np.ascontiguousarray(coef.reshape(-1, coef.shape[-1])), dtype=wp.float64, device=device)
        self.gp = wp.array(gp, dtype=wp.float64, device=device)

    def A(self, x, dtype=wp.float64):
        return wp.array(np.ascontiguousarray(x), dtype=dtype, device=self.dev)


def load_device(L, kB):
    with np.load(GRID5) as d:
        coef = d["coef"]
        meta = tuple(float(d[k]) for k in ("R0", "hR", "Z0", "hZ"))+(int(d["nphi"]),)
    return Device(coef, meta, L, kB)


def gc_state(X, xi, Bmag):
    """Initial st rows for births at scaled Cartesian X with pitch xi (|B| scaled at X)."""
    n = len(X)
    st = np.zeros((n, 9))
    st[:, :3] = X
    st[:, 3] = xi
    st[:, 4] = (1-xi*xi)/(2*Bmag)
    st[:, 6] = Bmag
    st[:, 7] = 0.5
    return st


def run_gc(D, st, h, tmax, check=lambda: None, every=0, nsnap=1, chunk=2000, wall=None, rep=None, ck=None,
           out=None, status=None, log=print, budget=None):
    n = len(st)
    S = D.A(st)
    O = D.A(np.zeros((n, 8)) if out is None else out)
    Q = D.A(np.zeros(n, np.int32) if status is None else status, dtype=int)
    snap = D.A(np.zeros((n if every else 1, nsnap if every else 1, 5)))         # x, y, z, t~, u
    t0 = monotonic()
    last = t0
    while True:
        check()
        tl = monotonic()
        wp.launch(gc_run, dim=n, inputs=[S, D.c, D.gp, O, Q, snap, h, RHO0, TOL, MAXIT, tmax, chunk, every, S_HI, S_LO, S_NOM],
                  device=D.dev)
        wp.synchronize_device(D.dev)
        # keep single launches near 1.5 s (display watchdog, PAUSE response)
        chunk = int(max(50, min(20000, chunk*1.5/max(monotonic()-tl, 1e-3))))
        q = Q.numpy()
        if not (q == 0).any():
            break
        if ck is not None and monotonic()-last > 60:
            ck(S.numpy(), O.numpy(), q)
            last = monotonic()
            done = float(np.minimum(S.numpy()[:, 5], tmax).sum()/(n*tmax))
            log(f"run: {monotonic()-t0:.0f} s, {(q == 0).sum()} alive, {(q == 1).sum()} lost, progress {done:.3f}")
            if rep is not None:
                rep.set_activity(f"{(q == 1).sum()} lost, progress {done:.3f}")
        if budget is not None and monotonic()-t0 > budget:
            if ck is not None:
                ck(S.numpy(), O.numpy(), q)
            raise TimeoutError("cap")
    return S.numpy(), O.numpy(), Q.numpy(), snap.numpy(), monotonic()-t0


def births(st, n_shell, seed, L):
    """Paired births on each launch shell: uniform volume weight dl/B along the shell line, isotropic pitch,
    xi and -xi at one point.  Returns scaled Cartesian X, xi, shell index, pair index."""
    sh = np.load(fa.SHELLS)["store"]
    rng = np.random.default_rng(seed)
    X, xi, shell, pair = [], [], [], []
    for q in range(2):
        s = sh[q]
        w = s[:, 3]/s[:, 3].sum()
        npair = n_shell//2
        idx = rng.choice(len(s), npair, p=w)
        x = (np.arange(npair)+rng.uniform(0, 1, npair))/npair         # stratified |xi|
        rng.shuffle(x)
        P = fa.cart(s[idx, 0], s[idx, 1], s[idx, 2])*L
        X.append(np.repeat(P, 2, axis=0))
        xi.append(np.stack([x, -x], 1).ravel())
        shell.append(np.full(2*npair, q))
        pair.append(np.repeat(np.arange(npair)+q*npair, 2))
    return np.concatenate(X), np.concatenate(xi), np.concatenate(shell), np.concatenate(pair)


def bmag_scaled(g5, X, L, kB):
    R = np.hypot(X[:, 0], X[:, 1])/L
    ph = np.arctan2(X[:, 1], X[:, 0])
    v, ok = g5.eval(R, ph, X[:, 2]/L)
    if not ok.all():
        raise ValueError("birth outside the grid")
    return v[:, 3]*kB, v[:, 4]


def s_of(g5, X, L):
    P = X.reshape(-1, 3)
    out = np.full(len(P), np.nan)
    fin = np.isfinite(P).all(1)
    if fin.any():
        Q = P[fin]
        v, ok = g5.eval(np.hypot(Q[:, 0], Q[:, 1])/L, np.arctan2(Q[:, 1], Q[:, 0]), Q[:, 2]/L)
        out[fin] = np.where(ok, v[:, 4], np.nan)
    return out.reshape(X.shape[:-1])


def clopper(k, n, conf=0.95):
    a = (1-conf)/2
    lo = 0.0 if k == 0 else float(beta_dist.ppf(a, k, n-k+1))
    hi = 1.0 if k == n else float(beta_dist.ppf(1-a, k+1, n-k))
    return lo, hi


# ---------------------------------------------------------------- GPU units
def control_grid(kind, spec=fa.GRID_SPEC):
    nR, nZ, nphi = spec["nR"], spec["nZ"], spec["nphi"]
    Z0 = -spec["hZ"]*(nZ-1)/2
    R = spec["R0"]+spec["hR"]*np.arange(nR)
    F = np.zeros((nphi, nR, nZ, 5))
    if kind == "uniform":
        F[..., 2] = 5.0
        F[..., 3] = 5.0
    else:
        F[..., 1] = 27.5/R[None, :, None]
        F[..., 3] = 27.5/R[None, :, None]
    for ax, mode in ((0, "grid-wrap"), (1, "mirror"), (2, "mirror")):
        F = spline_filter1d(F, order=3, axis=ax, mode=mode)
    coef = np.concatenate([F[-1:], F, F[:2]], axis=0)
    return Device(coef, (spec["R0"], spec["hR"], Z0, spec["hZ"], nphi), 1.0, 1.0)


def u_controls(sb, check, log):
    out = {}
    # uniform field along z: straight motion at u, no drift, energy exact
    D = control_grid("uniform")
    X = np.array([[5.5, 0., 0.], [5.6, .1, -.2]])
    xi = np.array([.6, -.3])
    st = gc_state(X, xi, np.full(2, 5.0))
    h = 0.01
    S, O, Q, _, _ = run_gc(D, st, h, 100*h-1e-9, chunk=100)
    exact = X+np.outer(xi, [0, 0, 1])*100*h
    out["uniform"] = dict(max_dev_m=float(np.abs(S[:, :3]-exact).max()), max_dE=float(O[:, 2].max()),
                          max_iter=float(O[:, 4].max()))
    # straight wire, B_phi = 27.5/R: R fixed, u fixed, z drift rho0 (u^2 + mu B)/(B R) per unit path
    D = control_grid("wire")
    R0 = np.array([5.5, 5.2])
    X = np.stack([R0, np.zeros(2), np.zeros(2)], 1)
    xi = np.array([.5, -.8])
    B = 27.5/R0
    st = gc_state(X, xi, B)
    # second-order scheme: the chord midpoint sits inside the circle, so the drift error falls as h^2
    n = 300
    mu = (1-xi*xi)/(2*B)
    vz = RHO0*(xi*xi+mu*B)/(B*R0)
    err, Rdev, udev, dE = [], [], [], []
    for m_ in (1, 2):
        S, O, Q, _, _ = run_gc(D, st, STEP/m_, n*STEP-1e-9, chunk=n*m_)
        err.append(float(np.abs(S[:, 2]/(vz*n*STEP)-1).max()))
        Rdev.append(float(np.abs(np.hypot(S[:, 0], S[:, 1])-R0).max()))
        udev.append(float(np.abs(S[:, 3]-xi).max()))
        dE.append(float(O[:, 2].max()))
    out["wire"] = dict(R_dev_m=max(Rdev), z_rel_err=err[0], z_rel_err_half=err[1], order_ratio=err[0]/err[1],
                       z_drift_m=(vz*n*STEP).tolist(), u_dev=max(udev), max_dE=max(dE))
    out["passed"] = bool(out["uniform"]["max_dev_m"] < 1e-11 and out["uniform"]["max_dE"] < 1e-12
                         and out["wire"]["R_dev_m"] < 1e-6 and out["wire"]["z_rel_err"] < 1e-3
                         and 3 < out["wire"]["order_ratio"] < 5
                         and out["wire"]["max_dE"] < 1e-10)
    sb["controls"] = out
    log(f"controls: {out}")
    return out["passed"]


def ref_births(st, L):
    sh = np.load(fa.SHELLS)["store"]
    rng = np.random.default_rng(3701)
    xis = np.array([.05, .15, .25, .35, .45, .6, .8, .95])
    X, xi, lab = [], [], []
    for q in range(2):
        idx = rng.choice(len(sh[q]), 16, p=sh[q][:, 3]/sh[q][:, 3].sum())
        X.append(fa.cart(sh[q][idx, 0], sh[q][idx, 1], sh[q][idx, 2])*L)
        xi.append(np.concatenate([xis, -xis]))
        lab += [q]*16
    return np.concatenate(X), np.concatenate(xi), np.array(lab)


def scaled_coils(n, L, kB):
    c = fa.Coils(fa.coil_set(n))
    return c.x.T*L, c.s.T*kB*L*L


def fo_init(X, xi, xs, ss, phases, psi=None):
    """Full-orbit start points whose first-order guiding centre is X, for each gyrophase (or one given
    gyrophase psi[k] per point)."""
    f = fa.Coils.__new__(fa.Coils)
    f.x, f.s = np.ascontiguousarray(xs.T), np.ascontiguousarray(ss.T)
    B = f(X)
    Bm = np.linalg.norm(B, axis=1)
    b = B/Bm[:, None]
    e1 = np.cross(b, [0, 0, 1.])
    e1 /= np.linalg.norm(e1, axis=1)[:, None]
    e2 = np.cross(b, e1)
    rows = []
    for k in range(len(X)):
        for ps in (2*pi*np.arange(phases)/phases if psi is None else [psi[k]]):
            vperp = sqrt(max(1-xi[k]**2, 0.))
            v = xi[k]*b[k]+vperp*(np.cos(ps)*e1[k]+np.sin(ps)*e2[k])
            x = X[k]+RHO0*np.cross(B[k], v)/Bm[k]**2
            rows.append(np.concatenate([x, v]))
    return np.array(rows)


def u_refs(sb, check, log):
    st = stage_a()
    L, kB, a = scaling(st)
    g5 = Grid5.load()
    D = load_device(L, kB)
    X, xi, lab = ref_births(st, L)
    Bm, s0 = bmag_scaled(g5, X, L, kB)
    span = 2*2*pi*st["derive"]["major_radius_m"]*L          # two transits of path
    dsnap = 2*STEP
    nsnap = int(span/dsnap)
    res = {}
    for nm, h in (("h", STEP), ("h2", STEP/2)):
        every = int(round(dsnap/h))
        S, O, Q, snap, sec = run_gc(D, gc_state(X, xi, Bm), h, nsnap*dsnap+1e-9, check=check, every=every,
                                    nsnap=nsnap, chunk=4000)
        res[nm] = dict(snap=snap, status=Q, out=O, seconds=sec)
    # full orbits, 8 gyrophases per reference, direct coil sum
    xs, ss = scaled_coils(st["quadrature"]["n_grid"], L, kB)
    phases = 8
    fo0 = fo_init(X, xi, xs, ss, phases)
    hf = dsnap/150
    Sfo = D.A(fo0)
    rec = D.A(np.full((len(fo0), nsnap, 4), np.nan))
    XS, SS = D.A(xs, wp.vec3d), D.A(ss, wp.vec3d)
    t0 = monotonic()
    nsteps = nsnap*150
    k0 = 0
    while k0 < nsteps:
        check()
        n = min(2000, nsteps-k0)
        wp.launch(fo_run, dim=len(fo0), inputs=[Sfo, XS, SS, rec, hf, RHO0, n, 150, k0], device=D.dev)
        wp.synchronize_device(D.dev)
        k0 += n
    fo_sec = monotonic()-t0
    R = rec.numpy().reshape(len(X), phases, nsnap, 4)
    Xfo = R[..., :3].mean(axis=1)
    sfo = s_of(g5, Xfo, L)
    rows = []
    worst = 0.
    for k in range(len(X)):
        g = res["h"]["snap"][k]
        g2 = res["h2"]["snap"][k]
        sg = s_of(g5, g[:, :3], L)
        sg2 = s_of(g5, g2[:, :3], L)
        valid = (g[:, 3] > 0) & np.isfinite(sfo[k]) & (sfo[k] < 1) & (sg < 1)
        reff = lambda s: a*np.sqrt(np.clip(s, 0, None))
        ds = (reff(sg)-reff(sfo[k]))[valid]
        d = np.abs(ds)
        dh = np.abs(reff(sg)-reff(sg2))[valid & (g2[:, 3] > 0)]
        near = bool(np.any(reff(np.maximum(sg, sfo[k]))[valid] > a-RHO0/5.86))
        dmax = float(d.max()) if d.size else None
        rows.append(dict(shell=int(lab[k]), xi=float(xi[k]), s0=float(s0[k]), snaps=int(valid.sum()),
                         gc_lost=int(res["h"]["status"][k] == 1), max_dreff_m=dmax,
                         max_dreff_less_start_offset_m=float(np.abs(ds-ds[0]).max()) if ds.size else None,
                         max_dreff_halfstep_m=float(dh.max()) if dh.size else None,
                         max_3d_m=float(np.linalg.norm(g[:, :3]-Xfo[k], axis=1)[valid].max()) if valid.any() else None,
                         near_edge=near, max_dE=float(res["h"]["out"][k, 2])))
        if dmax is not None and not near:
            worst = max(worst, dmax)
    passed = all(r["max_dreff_m"] is not None and (r["max_dreff_m"] < 0.002*a or r["near_edge"]) for r in rows)
    sb["refs"] = dict(rows=rows, worst_dreff_over_a=worst/a, tol_over_a=0.002, transits=2, path_m=span,
                      gc_seconds=res["h"]["seconds"], fo_seconds=fo_sec, fo_phases=phases, fo_step_m=hf,
                      max_dE=float(max(res["h"]["out"][:, 2].max(), res["h2"]["out"][:, 2].max())),
                      passed=bool(passed and worst < 0.002*a))
    log(f"refs: worst {worst/a:.2e} a, passed {sb['refs']['passed']}, fo {fo_sec:.0f} s")
    return True


def u_probe(sb, check, log):
    st = stage_a()
    L, kB, a = scaling(st)
    g5 = Grid5.load()
    D = load_device(L, kB)
    X, xi, shell, pair = births(st, NPER_SHELL, 370, L)
    Bm, s0 = bmag_scaled(g5, X, L, kB)
    out = {}
    for n, steps in ((64, 2000), (len(X), 1000)):
        sel = np.linspace(0, len(X)-1, n).astype(int)
        st_ = D.A(gc_state(X[sel], xi[sel], Bm[sel]))
        O_ = D.A(np.zeros((n, 8)))
        Q_ = D.A(np.zeros(n, np.int32), dtype=int)
        sn = D.A(np.zeros((1, 1, 4)))
        wp.launch(gc_run, dim=n, inputs=[st_, D.c, D.gp, O_, Q_, sn, STEP, RHO0, TOL, MAXIT, 1e9, 10, 0, S_HI, S_LO, S_NOM],
                  device=D.dev)
        wp.synchronize_device(D.dev)
        st_ = D.A(gc_state(X[sel], xi[sel], Bm[sel]))
        O_ = D.A(np.zeros((n, 8)))
        Q_ = D.A(np.zeros(n, np.int32), dtype=int)
        t0 = monotonic()
        wp.launch(gc_run, dim=n, inputs=[st_, D.c, D.gp, O_, Q_, sn, STEP, RHO0, TOL, MAXIT, 1e9, steps, 0, S_HI, S_LO, S_NOM],
                  device=D.dev)
        wp.synchronize_device(D.dev)
        dt = monotonic()-t0
        o = O_.numpy()
        stp = st_.numpy()[:, 8]
        out[str(n)] = dict(steps=steps, seconds=dt, per_thread_steps_s=float(stp.max()/dt),
                           aggregate_steps_s=float(stp.sum()/dt), mean_iter=float(o[:, 3].sum()/max(stp.sum(), 1)),
                           max_iter=float(o[:, 4].max()), lost=int((Q_.numpy() == 1).sum()))
        check()
    steps10 = T10*V0/STEP
    lat = steps10/out["64"]["per_thread_steps_s"]
    thr = steps10*len(X)/out[str(len(X))]["aggregate_steps_s"]
    proj = max(lat, thr)
    out["projection_10ms_s"] = proj
    out["projection_10ms_half_s"] = 2*proj
    out["latency_bound_s"] = lat
    out["throughput_bound_s"] = thr
    out["s0_check"] = dict(s025=[float(s0[shell == 0].min()), float(s0[shell == 0].max())],
                           s050=[float(s0[shell == 1].min()), float(s0[shell == 1].max())])
    sb["probe"] = out
    log(f"probe: {out}")
    return True


def u_run(sb, check, log, rep, half=False, budget=None):
    # ruling 3: production to 10 ms only if the ensemble gate passed, otherwise to 1 ms
    tmax_s = T10 if sb.get("ensemble", {}).get("passed") else T1
    st = stage_a()
    L, kB, a = scaling(st)
    g5 = Grid5.load()
    D = load_device(L, kB)
    X, xi, shell, pair = births(st, NPER_SHELL, 370, L)
    Bm, s0 = bmag_scaled(g5, X, L, kB)
    h = STEP/2 if half else STEP
    sel = np.arange(len(X)) if not half else sb["halving_subset"]
    ckp = CKPT2 if half else CKPT
    ident = digest(HERE.read_bytes())+f":{h}:{len(sel)}:{tmax_s}"
    st0 = gc_state(X[sel], xi[sel], Bm[sel])
    out = status = None
    if ckp.exists():
        with np.load(ckp) as d:
            if str(d["ident"]) == ident:
                st0, out, status = d["st"], d["out"], d["status"]
                log(f"resumed from {ckp.name}: {(status == 0).sum()} alive")

    def ck(S, O, Q):
        fa.save_npz(ckp, BACKUP/ckp.name, st=S, out=O, status=Q, ident=np.array(ident))

    key = "half" if half else "main"
    try:
        S, O, Q, _, sec = run_gc(D, st0, h, tmax_s*V0, check=check, chunk=4000, ck=ck, out=out, status=status,
                                 log=log, rep=rep, budget=budget)
    except TimeoutError:
        sb[key+"_stopped"] = dict(reason="projection passed the GPU cap", budget_s=budget)
        log(f"{key}: stopped at the cap, checkpoint kept")
        return False
    ck(S, O, Q)
    sb[key] = dict(h=h, paths=len(sel), tmax_s=tmax_s, seconds=sec, failures=int((Q == 3).sum()), lost=int((Q == 1).sum()),
                   max_dE=float(O[:, 2].max()), mean_iter=float(O[:, 3].sum()/max(S[:, 8].sum(), 1)),
                   retries=float(O[:, 5].sum()))
    log(f"{key}: {sb[key]}")
    return True


# ---------------------------------------------------------------- ruling 3: field gate and ensemble gate
FG_NPZ = LOGD/"fieldgate.npz"
ENS_NPZ = LOGD/"ensemble.npz"
FO_H = 2*STEP/150              # full-orbit step, m of path (about 85 steps per gyration at 5.86 T)
FO_EVERY = 75                  # full-orbit records every 0.3 m of path (one guiding-centre step)
FO_CHK = 8                     # gyrocentre located on the s-map every 8 steps (3.2 cm of path)
FO_BLOCK = 32                  # one warp per block, so the few hundred orbits spread over the SMs


def run_fo(D, rows, xs, ss, nsteps, every, nsnap, check=lambda: None, log=print, chunk=200):
    """Direct coil-sum Boris for nsteps; returns final rows, records (n, nsnap, 5), seconds."""
    S = D.A(rows)
    rec = D.A(np.full((len(rows), nsnap, 5), np.nan))
    XS, SS = D.A(xs, wp.vec3d), D.A(ss, wp.vec3d)
    t0 = last = monotonic()
    k0 = 0
    while k0 < nsteps:
        check()
        m = min(chunk, nsteps-k0)
        tl = monotonic()
        wp.launch(fo_run, dim=len(rows), inputs=[S, XS, SS, rec, FO_H, RHO0, m, every, k0], device=D.dev,
                  block_dim=FO_BLOCK)
        wp.synchronize_device(D.dev)
        k0 += m
        chunk = int(max(20, min(100000, m*1.5/max(monotonic()-tl, 1e-3))))
        if monotonic()-last > 60:
            log(f"direct orbits: step {k0} of {nsteps}, {monotonic()-t0:.0f} s")
            last = monotonic()
    return S.numpy(), rec.numpy(), monotonic()-t0


def run_fog(D, rows, kmax, every=0, nsnap=1, check=lambda: None, log=print, chunk=2000):
    """Interpolated-field Boris to kmax steps; returns final rows, records, events, status, seconds."""
    n = len(rows)
    S = D.A(rows)
    rec = D.A(np.full((n, nsnap, 5), np.nan) if every else np.zeros((1, 1, 5)))
    ev = D.A(np.zeros((n, 4)))
    Q = D.A(np.zeros(n, np.int32), dtype=int)
    every_ = every if every else kmax+1
    t0 = last = monotonic()
    k0 = 0
    while k0 < kmax:
        check()
        m = min(chunk, kmax-k0)
        tl = monotonic()
        wp.launch(fog_run, dim=n, inputs=[S, D.c, D.gp, rec, ev, Q, FO_H, RHO0, m, every_, FO_CHK, k0, kmax,
                                          S_LO, S_NOM, S_HI], device=D.dev, block_dim=FO_BLOCK)
        wp.synchronize_device(D.dev)
        k0 += m
        chunk = int(max(100, min(2000000, m*1.5/max(monotonic()-tl, 1e-3))))
        q = Q.numpy()
        if not (q == 0).any():
            break
        if monotonic()-last > 30:
            log(f"interpolated orbits: step {k0} of {kmax}, {(q == 1).sum()} lost, {monotonic()-t0:.0f} s")
            last = monotonic()
    return S.numpy(), rec.numpy(), ev.numpy(), Q.numpy(), monotonic()-t0


def gate_span(st, L):
    span = 2*2*pi*st["derive"]["major_radius_m"]*L          # two transits of path, as u_refs
    nsteps = int(span/(2*STEP))*150                          # the u_refs step count
    return span, nsteps, nsteps//FO_EVERY


def u_fo_probe(sb, check, log):
    """Ruling 4: time the full-orbit kernels on 16 paths, declare (i) and (ii) from that, size (ii)."""
    st = stage_a()
    L, kB, a = scaling(st)
    D = load_device(L, kB)
    X, xi, lab = ref_births(st, L)
    xs, ss = scaled_coils(st["quadrature"]["n_grid"], L, kB)
    rows = fo_init(X[:2], xi[:2], xs, ss, 8)
    run_fo(D, rows, xs, ss, 5, 10**9, 1)                       # compile and warm
    run_fog(D, rows, 5)
    _, _, t_dir = run_fo(D, rows, xs, ss, 400, 10**9, 1, check=check, chunk=400)
    _, _, _, _, t_grid = run_fog(D, rows, 40000, check=check, chunk=40000)
    rate_dir, rate_grid = 400/t_dir, 40000/t_grid
    # 256-path check of the spread over the SMs (short)
    rows256 = fo_init(X, xi, xs, ss, 8)
    _, _, t256 = run_fo(D, rows256, xs, ss, 100, 10**9, 1, check=check, chunk=100)
    span, nsteps, nsnap = gate_span(st, L)
    steps1 = int(np.ceil(T1*V0/FO_H))
    gc_rate = sb["probe"]["64"]["per_thread_steps_s"]
    proj_i = nsteps/min(rate_dir, 100/t256)+nsteps/rate_grid+2*(span/STEP)/gc_rate
    # 256 or 128 orbits are 8 or 4 one-warp blocks on separate SMs: the 16-path per-path rate holds for both
    proj_ii = steps1/rate_grid+T1*V0/STEP/gc_rate
    total = proj_i+proj_ii
    n_ens = 256 if total <= 720 else 128
    sb["fo_probe"] = dict(paths=16, direct_steps_s_per_path=rate_dir, interp_steps_s_per_path=rate_grid,
                          direct_256_steps_s=100/t256, gate_i_steps=nsteps, gate_ii_steps=steps1,
                          projection_i_s=proj_i, projection_ii_s=proj_ii, projection_total_s=total,
                          rule="cut (ii) to 128 paths if (i) plus (ii) project over 720 s", ensemble_paths=n_ens,
                          block_dim=FO_BLOCK,
                          note="the T-370 reference run (689 s) launched 256 orbits as one 256-thread block on one SM; "
                               "one warp per block spreads them over the SMs")
    sb["ensemble_n"] = n_ens
    log(f"fo_probe: {sb['fo_probe']}")
    return True


def reff_of(g5, X, L, a):
    s = s_of(g5, X, L)
    return a*np.sqrt(np.clip(s, 0, None)), s


def u_field_gate(sb, check, log):
    """Ruling 3 (i): the same 256 full orbits (32 references x 8 gyrophases) over the same two transits in the
    direct coil sum and in the interpolated field.  Marks: median over paths of the max |delta r_eff| below
    0.002 a, worst below 0.01 a (snapshots where both gyrocentres are inside s = 1)."""
    st = stage_a()
    L, kB, a = scaling(st)
    g5 = Grid5.load()
    D = load_device(L, kB)
    X, xi, lab = ref_births(st, L)
    Bm, s0 = bmag_scaled(g5, X, L, kB)
    xs, ss = scaled_coils(st["quadrature"]["n_grid"], L, kB)
    rows = fo_init(X, xi, xs, ss, 8)
    span, nsteps, nsnap = gate_span(st, L)
    Sd, rec_d, t_d = run_fo(D, rows, xs, ss, nsteps, FO_EVERY, nsnap, check=check, log=log)
    Sg, rec_g, ev_g, Q_g, t_g = run_fog(D, rows, nsteps, every=FO_EVERY, nsnap=nsnap, check=check, log=log)
    # guiding centres of the same 32 references, snapshots every step (outlier analysis)
    gc = {}
    for nm, h, ev_ in (("h", STEP, 1), ("h2", STEP/2, 2)):
        S, O, Q, snap, sec = run_gc(D, gc_state(X, xi, Bm), h, nsnap*FO_EVERY*FO_H+1e-9, check=check, every=ev_,
                                    nsnap=nsnap, chunk=4000)
        gc[nm] = (snap, Q, O)
    np.savez_compressed(FG_NPZ, rec_d=rec_d, rec_g=rec_g, gc_h=gc["h"][0], gc_h2=gc["h2"][0], gc_status=gc["h"][1],
                        X=X, xi=xi, lab=lab, s0=s0, rows=rows, status_g=Q_g, fin_d=Sd, fin_g=Sg)
    out = field_gate_score(a, L, g5)
    out.update(seconds_direct=t_d, seconds_interp=t_g, steps=nsteps, path_m=nsteps*FO_H, records_every_m=FO_EVERY*FO_H,
               interp_left_grid=int((Q_g == 3).sum()))
    sb["field_gate"] = out
    log(f"field_gate: median {out['median_over_a']:.2e} a, worst {out['worst_over_a']:.2e} a, passed {out['passed']}")
    return True


def field_gate_score(a, L, g5=None):
    g5 = g5 or Grid5.load()
    d = np.load(FG_NPZ)
    rd, rg = d["rec_d"], d["rec_g"]
    r_d, s_d = reff_of(g5, rd[..., :3], L, a)
    r_g, s_g = reff_of(g5, rg[..., :3], L, a)
    both = np.isfinite(s_d) & np.isfinite(s_g) & (s_d < 1) & (s_g < 1)
    dr = np.where(both, np.abs(r_d-r_g), np.nan)
    d3 = np.where(both, np.linalg.norm(rd[..., :3]-rg[..., :3], axis=-1), np.nan)
    per = np.nanmax(dr, axis=1)
    per3 = np.nanmax(d3, axis=1)
    nph = 8
    worst_i = int(np.nanargmax(per))
    out = dict(paths=len(per), median_over_a=float(np.nanmedian(per)/a), worst_over_a=float(np.nanmax(per)/a),
               p90_over_a=float(np.nanpercentile(per, 90)/a), median_3d_m=float(np.nanmedian(per3)),
               worst_3d_m=float(np.nanmax(per3)), worst_path=dict(ref=worst_i//nph, phase=worst_i % nph,
                                                                  xi=float(d["xi"][worst_i//nph]),
                                                                  shell=int(d["lab"][worst_i//nph])),
               paths_leaving_s1_direct=int((np.nanmax(np.where(np.isfinite(s_d), s_d, 0), axis=1) >= 1).sum()),
               paths_leaving_s1_interp=int((np.nanmax(np.where(np.isfinite(s_g), s_g, 0), axis=1) >= 1).sum()),
               speed_dev_direct=float(np.nanmax(np.abs(np.linalg.norm(d["fin_d"][:, 3:], axis=1)-1))),
               speed_dev_interp=float(np.nanmax(np.abs(np.linalg.norm(d["fin_g"][:, 3:], axis=1)-1))),
               marks=dict(median=0.002, worst=0.01))
    # per reference: worst over the 8 phases, and the spread of the 8 direct gyrophases themselves
    refs = []
    for k in range(len(d["xi"])):
        sl = slice(k*nph, (k+1)*nph)
        rr = r_d[sl]
        spread = np.nanmax(np.nanmax(rr, axis=0)-np.nanmin(rr, axis=0))
        refs.append(dict(shell=int(d["lab"][k]), xi=float(d["xi"][k]), max_dreff_over_a=float(np.nanmax(per[sl])/a),
                         direct_phase_spread_over_a=float(spread/a)))
    out["refs"] = refs
    out["passed"] = bool(out["median_over_a"] < 0.002 and out["worst_over_a"] < 0.01)
    return out


def bounces(t, vpar):
    """Path positions of the sign changes of v_par (linear interpolation), for finite samples."""
    ok = np.isfinite(vpar) & np.isfinite(t)
    t, v = t[ok], vpar[ok]
    i = np.nonzero(np.sign(v[1:]) != np.sign(v[:-1]))[0]
    return t[i]-v[i]*(t[i+1]-t[i])/(v[i+1]-v[i])


def outlier_report(a, L, refs_idx=None):
    """Deeply trapped references: bounce points and lengths along the line, the period index of each bounce,
    radial excursion, for the guiding centre (h, h/2) and each direct gyrophase."""
    g5 = Grid5.load()
    d = np.load(FG_NPZ)
    xi, lab = d["xi"], d["lab"]
    per_len = 2*pi*stage_a()["derive"]["major_radius_m"]*L/fa.NFP
    if refs_idx is None:
        refs_idx = [int(k) for k in np.nonzero(np.abs(xi) <= 0.25)[0]]
    rep = []
    for k in refs_idx:
        r = dict(ref=k, shell=int(lab[k]), xi=float(xi[k]))
        for nm, arr in (("gc_h", d["gc_h"][k]), ("gc_h2", d["gc_h2"][k])):
            ok = arr[:, 3] > 0
            b = bounces(arr[ok, 3], arr[ok, 4])
            re, s = reff_of(g5, arr[ok, :3], L, a)
            phi = np.unwrap(np.arctan2(arr[ok, 1], arr[ok, 0]))
            r[nm] = dict(n_bounce=len(b), bounce_gaps_m=np.round(np.diff(b), 2).tolist()[:40],
                         reff_start_over_a=float(re[0]/a), reff_min_over_a=float(np.nanmin(re)/a),
                         reff_max_over_a=float(np.nanmax(re)/a), reff_end_over_a=float(re[np.isfinite(re)][-1]/a),
                         phi_range_periods=float((phi.max()-phi.min())/(2*pi/fa.NFP)))
        ph = []
        for p in range(8):
            arr = d["rec_d"][k*8+p]
            ok = np.isfinite(arr[:, 3])
            b = bounces(arr[ok, 3], arr[ok, 4])
            re, s = reff_of(g5, arr[ok, :3], L, a)
            phi = np.unwrap(np.arctan2(arr[ok, 1], arr[ok, 0]))
            ph.append(dict(n_bounce=len(b), median_gap_m=float(np.median(np.diff(b))) if len(b) > 1 else None,
                           max_gap_m=float(np.max(np.diff(b))) if len(b) > 1 else None,
                           reff_min_over_a=float(np.nanmin(re)/a), reff_max_over_a=float(np.nanmax(re)/a),
                           reff_end_over_a=float(re[np.isfinite(re)][-1]/a),
                           phi_range_periods=float((phi.max()-phi.min())/(2*pi/fa.NFP))))
        r["direct_phases"] = ph
        rep.append(r)
    # guiding centre against each direct gyrophase (same record times, 0.3 m of path), against the old stage B
    # metric (r_eff of the MEAN of the 8 phase positions), and against the mean of the 8 phase r_eff values
    gh = d["gc_h"]
    rd = d["rec_d"].reshape(len(xi), 8, -1, 5)
    r_g, s_g = reff_of(g5, gh[..., :3], L, a)
    r_p, s_p = reff_of(g5, rd[..., :3], L, a)
    r_m, s_m = reff_of(g5, rd[..., :3].mean(axis=1), L, a)
    cmp_ = []
    for k in range(len(xi)):
        ok = (gh[k, :, 3] > 0) & (s_g[k] < 1)
        per_phase = [float(np.nanmax(np.abs(r_g[k]-r_p[k, p])[ok & (s_p[k, p] < 1)])/a) for p in range(8)]
        cmp_.append(dict(ref=k, shell=int(lab[k]), xi=float(xi[k]),
                         gc_vs_phase_median_over_a=float(np.median(per_phase)), gc_vs_phase_max_over_a=max(per_phase),
                         gc_vs_mean_of_phase_reff_over_a=float(np.nanmax(np.abs(r_g[k]-np.nanmean(r_p[k], axis=0))[ok])/a),
                         gc_vs_reff_of_mean_position_over_a=float(np.nanmax(np.abs(r_g[k]-r_m[k])[ok & (s_m[k] < 1)])/a)))
    worst = max(cmp_, key=lambda c: c["gc_vs_phase_median_over_a"])
    return dict(period_length_along_axis_m=per_len, refs=rep, gc_vs_fo=cmp_,
                gc_vs_fo_summary=dict(
                    median_over_refs_of_phase_median_over_a=float(np.median([c["gc_vs_phase_median_over_a"] for c in cmp_])),
                    worst_ref_phase_median=worst,
                    max_old_metric_over_a=max(c["gc_vs_reff_of_mean_position_over_a"] for c in cmp_),
                    note="the stage B reference metric averaged the 3-D gyrocentre positions of the 8 phases before "
                         "taking r_eff; phases whose bounce points fall at different times give a mean point off "
                         "every orbit"))


def ens_select(st, L, n):
    """n paths (n/2 per shell) from the production births: whole pairs at evenly spaced ranks of |xi|,
    so the deeply trapped end is included; one seeded gyrophase per path."""
    X, xi, shell, pair = births(st, NPER_SHELL, 370, L)
    pick = []
    for q in range(2):
        idx = np.nonzero((shell == q) & (xi > 0))[0]                  # first member of each pair
        idx = idx[np.argsort(xi[idx])]
        m = n//4
        sel = idx[np.floor((np.arange(m)+0.5)*len(idx)/m).astype(int)]
        pick += [sel, sel+1]
    sel = np.sort(np.concatenate(pick))
    psi = np.random.default_rng(3702).uniform(0, 2*pi, len(sel))
    return sel, X, xi, shell, pair, psi


def paired_diff_ci(b, c, n, conf=0.95):
    """Exact conditional interval for p1 - p2 from paired binary data: b = only method 1 lost, c = only
    method 2 lost, n paths.  Conditional on m = b + c discordant pairs, b ~ Bin(m, pi); diff = m (2 pi - 1)/n."""
    m = b+c
    if m == 0:
        return 0.0, 0.0
    lo, hi = clopper(b, m, conf)
    return m*(2*lo-1)/n, m*(2*hi-1)/n


def jaccard(A, B):
    u = A | B
    return float((A & B).sum()/u.sum()) if u.any() else None


def u_ensemble(sb, check, log):
    """Ruling 3 (ii): full orbits in the interpolated field to 1 ms on production starts, against the guiding
    centre on the same paths.  Marks: the paired 95% interval of the lost-fraction difference contains zero,
    and the lost paths agree (intersection over union) at 0.85 or better."""
    st = stage_a()
    L, kB, a = scaling(st)
    g5 = Grid5.load()
    D = load_device(L, kB)
    n = int(sb["ensemble_n"])
    sel, X, xi, shell, pair, psi = ens_select(st, L, n)
    Bm, s0 = bmag_scaled(g5, X[sel], L, kB)
    xs, ss = scaled_coils(st["quadrature"]["n_grid"], L, kB)
    rows = fo_init(X[sel], xi[sel], xs, ss, 1, psi=psi)
    kmax = int(np.ceil(T1*V0/FO_H))
    Sf, _, ev, Qf, t_f = run_fog(D, rows, kmax, check=check, log=log)
    Sg, Og, Qg, _, t_g = run_gc(D, gc_state(X[sel], xi[sel], Bm), STEP, T1*V0, check=check, chunk=4000)
    np.savez_compressed(ENS_NPZ, sel=sel, psi=psi, rows=rows, ev=ev, status_fo=Qf, out_gc=Og, status_gc=Qg)
    sb["ensemble"] = ensemble_score(sb, st, L)
    sb["ensemble"].update(seconds_fo=t_f, seconds_gc=t_g, fo_steps=kmax)
    e = sb["ensemble"]
    log(f"ensemble: {e['all']}, passed {e['passed']}")
    return True


def ensemble_score(sb, st, L):
    d = np.load(ENS_NPZ)
    sel, ev, Qf, Og, Qg = d["sel"], d["ev"], d["status_fo"], d["out_gc"], d["status_gc"]
    _, X, xi, shell, pair, _ = ens_select(st, L, len(sel))
    T = T1*V0
    lf = (ev[:, 1] > 0) & (ev[:, 1] <= T)                 # full orbit: first gyrocentre reach of s = 1
    lg = (Og[:, 7] > 0) & (Og[:, 7] <= T)                 # guiding centre: first reach of s = 1
    bf = (ev[:, 0] > 0) & (ev[:, 0] <= T)                 # reached s = 0.975
    bg = (Og[:, 6] > 0) & (Og[:, 6] <= T)
    res = {}
    for nm, m in (("all", np.ones(len(sel), bool)), ("s025", shell[sel] == 0), ("s050", shell[sel] == 1)):
        nn = int(m.sum())
        b = int((lf & ~lg & m).sum())
        c = int((lg & ~lf & m).sum())
        lo, hi = paired_diff_ci(b, c, nn)
        res[nm] = dict(n=nn, lost_fo=int((lf & m).sum()), lost_gc=int((lg & m).sum()), only_fo=b, only_gc=c,
                       diff=float((lf & m).sum()-(lg & m).sum())/nn, diff_ci95=[lo, hi],
                       jaccard=jaccard(lf & m, lg & m),
                       jaccard_band=jaccard(lf & m, (lg & m) | (bg & m & lf)) if (lf | lg)[m].any() else None,
                       fo_cp95=list(clopper(int((lf & m).sum()), nn)), gc_cp95=list(clopper(int((lg & m).sum()), nn)))
    a_ = res["all"]
    dis = [dict(path=int(sel[k]), shell=int(shell[sel][k]), xi=float(xi[sel][k]), fo_lost=bool(lf[k]),
                gc_lost=bool(lg[k]), fo_reached_0975=bool(bf[k]), gc_reached_0975=bool(bg[k]),
                t_fo_ms=float(ev[k, 1]/V0*1e3) if lf[k] else None, t_gc_ms=float(Og[k, 7]/V0*1e3) if lg[k] else None)
           for k in np.nonzero(lf != lg)[0]]
    trapped = [dict(path=int(sel[k]), shell=int(shell[sel][k]), xi=float(xi[sel][k]), fo_lost=bool(lf[k]),
                    gc_lost=bool(lg[k])) for k in np.nonzero(np.abs(xi[sel]) < 0.1)[0]]
    ci_ok = a_["diff_ci95"][0] <= 0 <= a_["diff_ci95"][1]
    jac_ok = a_["jaccard"] is None or a_["jaccard"] >= 0.85
    return dict(shells=res, all=a_, discordant=dis, deeply_trapped_abs_xi_below_0_1=trapped,
                fo_left_grid=int((Qf == 3).sum()), gc_failures=int((Qg == 3).sum()),
                lost_energy_note="collisionless: every lost path carries 3.5 MeV, so the lost-energy fraction equals "
                                 "the lost fraction",
                overlap_definition="intersection over union of the paths lost by 1 ms (first reach of s = 1)",
                no_losses=a_["jaccard"] is None,
                passed=bool(ci_ok and jac_ok))


def u_gc_snaps(sb, check, log):
    """Guiding-centre snapshots (with u) of the 32 references for the outlier analysis; rewrites them in FG_NPZ."""
    st = stage_a()
    L, kB, a = scaling(st)
    g5 = Grid5.load()
    D = load_device(L, kB)
    d = dict(np.load(FG_NPZ))
    X, xi = d["X"], d["xi"]
    Bm, _ = bmag_scaled(g5, X, L, kB)
    nsnap = d["rec_d"].shape[1]
    for nm, h, ev_ in (("gc_h", STEP, 1), ("gc_h2", STEP/2, 2)):
        S, O, Q, snap, sec = run_gc(D, gc_state(X, xi, Bm), h, nsnap*FO_EVERY*FO_H+1e-9, check=check, every=ev_,
                                    nsnap=nsnap, chunk=4000)
        d[nm] = snap
    np.savez_compressed(FG_NPZ, **d)
    sb["gc_snaps"] = dict(refs=len(X), snaps=nsnap)
    return True


def u_ens_phase(sb, check, log):
    """Diagnostic beside ruling 3 (ii), not a gate: the same full-orbit paths with the gyrophase turned by pi.
    How well do full orbits reproduce their own lost-path list at 1 ms?"""
    st = stage_a()
    L, kB, a = scaling(st)
    D = load_device(L, kB)
    d = np.load(ENS_NPZ)
    sel, psi = d["sel"], d["psi"]
    _, X, xi, shell, pair, _ = ens_select(st, L, len(sel))
    xs, ss = scaled_coils(st["quadrature"]["n_grid"], L, kB)
    rows = fo_init(X[sel], xi[sel], xs, ss, 1, psi=psi+pi)
    kmax = int(np.ceil(T1*V0/FO_H))
    _, _, ev2, Q2, t2 = run_fog(D, rows, kmax, check=check, log=log)
    T = T1*V0
    l1 = (d["ev"][:, 1] > 0) & (d["ev"][:, 1] <= T)
    l2 = (ev2[:, 1] > 0) & (ev2[:, 1] <= T)
    lg = (d["out_gc"][:, 7] > 0) & (d["out_gc"][:, 7] <= T)
    b, c = int((l2 & ~l1).sum()), int((l1 & ~l2).sum())
    sb["ens_phase"] = dict(n=len(sel), lost_fo_psi=int(l1.sum()), lost_fo_psi_plus_pi=int(l2.sum()), only_new=b,
                           only_first=c, diff_ci95=list(paired_diff_ci(b, c, len(sel))), jaccard_fo_fo=jaccard(l1, l2),
                           jaccard_gc_fo_new=jaccard(lg, l2), lost_by_both_fo_also_gc=int((l1 & l2 & lg).sum()),
                           lost_by_both_fo=int((l1 & l2).sum()), seconds=t2,
                           note="diagnostic only; ruling 3 (ii) is scored on the first gyrophase")
    np.savez_compressed(LOGD/"ens_phase.npz", ev=ev2, status=Q2, psi=psi+pi)
    log(f"ens_phase: {sb['ens_phase']}")
    return True


# ---------------------------------------------------------------- scoring
def score(sb, st):
    L, kB, a = scaling(st)
    X, xi, shell, pair = births(st, NPER_SHELL, 370, L)
    with np.load(CKPT) as d:
        O, Q = d["out"], d["status"]
    t_lost = np.where(O[:, 7] > 0, O[:, 7]/V0, np.inf)               # first reach of the nominal edge s = 1
    t_in = np.where(O[:, 6] > 0, O[:, 6]/V0, np.inf)                 # s = 0.975
    t_out = np.where(Q == 1, O[:, 0]/V0, np.inf)                     # s = 1.025
    tmax_s = sb["main"]["tmax_s"]
    times = [(T, nm) for T, nm in ((T1, "1ms"), (T10, "10ms")) if T <= tmax_s*(1+1e-9)]
    rows = {}
    for q, lab in ((0, "s025"), (1, "s050")):
        m = shell == q
        n = int(m.sum())
        r = {}
        for T, nm in times:
            k = int((t_lost[m] <= T).sum())
            lo, hi = clopper(k, n)
            # pair clusters: variance from pair totals
            pl = (t_lost[m] <= T).reshape(-1, 2).sum(1)
            se = float(np.std(pl, ddof=1)/sqrt(len(pl))/2) if len(pl) > 1 else 0.
            r[nm] = dict(lost=k, n=n, fraction=k/n, cp95=[lo, hi], pair_se=se,
                         band_s0975=float((t_in[m] <= T).mean()), band_s1025=float((t_out[m] <= T).mean()))
        r["trapped_like_lost"] = int(((t_lost[m] <= tmax_s) & (np.abs(xi[m]) < 0.45)).sum())
        r["median_loss_time_ms"] = float(np.median(t_lost[m][np.isfinite(t_lost[m])])*1e3) if np.isfinite(t_lost[m]).any() else None
        rows[lab] = r
    out = dict(shells=rows, failures=int((Q == 3).sum()), energy_max=float(O[:, 2].max()), horizon_s=tmax_s,
               label=("guiding-centre screen, not confirmed by full orbits" if not sb["ensemble"]["passed"]
                      else "guiding-centre screen, confirmed by the full-orbit ensemble gate"))
    if "half" in sb and CKPT2.exists():
        sel = np.asarray(sb["halving_subset"])
        with np.load(CKPT2) as d:
            O2, Q2 = d["out"], d["status"]
        t2 = np.where(O2[:, 7] > 0, O2[:, 7]/V0, np.inf)
        hv = {}
        for q, lab in ((0, "s025"), (1, "s050")):
            m = shell[sel] == q
            for T, nm in times:
                f1 = float((t_lost[sel][m] <= T).mean())
                f2 = float((t2[m] <= T).mean())
                hv[f"{lab}_{nm}"] = dict(h=f1, h2=f2, change_points=100*(f2-f1))
        out["halving"] = dict(paths=len(sel), rows=hv, max_change_points=max(abs(v["change_points"]) for v in hv.values()),
                              passed=bool(max(abs(v["change_points"]) for v in hv.values()) < 1.0))
    return out


# ---------------------------------------------------------------- driver
GPU_CAP_S = 3000.0                # ruling 4: 50 GPU minutes for T-370
PRIOR_UNCOUNTED_S = 78.0         # first controls launch that failed its gate before the unit timer was kept


def gpu_left(sb):
    """Seconds left under the 50 GPU minute cap (GPU units only; CPU s-map and scoring excluded)."""
    used = sum(sb["seconds"].get(k, 0.) for k in GPU_UNITS)
    return GPU_CAP_S-used-PRIOR_UNCOUNTED_S-60.0


GPU_UNITS = ("controls", "refs", "probe", "fo_probe", "field_gate", "ensemble", "gc_snaps", "ens_phase", "main", "half")


def reporter(title, keys_, gpu):
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    rep = RunReporter(title=title, kind="generic", uses_gpu=gpu,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"{title}:{digest(HERE.read_bytes())[:12]}", workers=1, workers_max=1)
    rep.plan([Phase("Stage B", keys=list(keys_), weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    return pause, rep, check


def drive(units, gpu):
    if not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("D unavailable")
    pause, rep, check = reporter("t370_stageB", units, gpu)
    if pause.requested():
        return 3
    sb = json.loads(STATE.read_bytes()) if STATE.exists() else dict(seconds={})
    if gpu:
        wp.init()

    def log(msg):
        print(msg, flush=True)
    fns = dict(smap=lambda: u_smap(sb, check, log), controls=lambda: u_controls(sb, check, log),
               refs=lambda: u_refs(sb, check, log), probe=lambda: u_probe(sb, check, log),
               main=lambda: u_run(sb, check, log, rep, budget=gpu_left(sb)),
               half=lambda: u_run(sb, check, log, rep, half=True, budget=gpu_left(sb)),
               fo_probe=lambda: u_fo_probe(sb, check, log), field_gate=lambda: u_field_gate(sb, check, log),
               ensemble=lambda: u_ensemble(sb, check, log), ens_phase=lambda: u_ens_phase(sb, check, log),
               gc_snaps=lambda: u_gc_snaps(sb, check, log))
    try:
        for k in units:
            check()
            if k in sb.get("done", []):
                rep.unit_done("Stage B", k, already=True)
                continue
            rep.unit_started("Stage B", k)
            rep.set_activity(k)
            t = monotonic()
            if k == "ensemble" and not sb.get("field_gate", {}).get("passed"):
                log("field gate not passed: ensemble gate and production not run (ruling 3)")
                rep.close(state="finished", message="stopped after the field gate")
                return 0
            ok = fns[k]()
            sb["seconds"][k] = monotonic()-t
            sb.setdefault("code_at", {})[k] = digest(HERE.read_bytes())
            fa.write_json(STATE, sb, BACKUP/STATE.name)
            if ok:
                sb.setdefault("done", []).append(k)
                fa.write_json(STATE, sb, BACKUP/STATE.name)
            rep.unit_done("Stage B", k)
            log(f"unit {k}: ok {ok} in {sb['seconds'][k]:.1f} s")
            if not ok:
                rep.close(state="failed", message=f"unit {k} failed")
                return 1
    except InterruptedError:
        fa.write_json(STATE, sb, BACKUP/STATE.name)
        rep.close(state="paused", message="resume at the first unfinished unit")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message="units done: "+", ".join(units))
    return 0


def accept_smap():
    """Record the s-map edge-tolerance miss and accept the map for stage B with the loss band S_LO..S_HI."""
    sb = json.loads(STATE.read_bytes())
    m = sb["smap"]
    if digest(GRID5.read_bytes()) != m["file_sha256"] or m["nested_violations"] != 0:
        raise ValueError("s-map file or nesting")
    v = m["validation"]
    if not (v["s025"]["max_abs_err"] < 0.005 and v["s050"]["max_abs_err"] < 0.005):
        raise ValueError("launch shells off the map")
    m["accepted"] = dict(declared_edge_tol=0.005, edge_max_abs_err=v["edge"]["max_abs_err"],
                         reason="edge error at the 2.5 cm grid resolution of the curved section tips; losses scored at "
                                "s = 1 with first reach of s = 0.975 and 1.025 recorded as the band",
                         band=[S_LO, S_HI])
    sb.setdefault("done", []).append("smap")
    fa.write_json(STATE, sb, BACKUP/STATE.name)
    print(m["accepted"])
    return 0


def set_halving(n):
    sb = json.loads(STATE.read_bytes())
    st = stage_a()
    L, _, _ = scaling(st)
    _, _, shell, pair = births(st, NPER_SHELL, 370, L)
    npairs = n//4
    pick = []
    for q in range(2):
        pairs = np.unique(pair[shell == q])[:npairs]
        pick += [np.nonzero(pair == p)[0] for p in pairs]
    sb["halving_subset"] = np.sort(np.concatenate(pick)).tolist()
    fa.write_json(STATE, sb, BACKUP/STATE.name)
    print(f"halving subset: {len(sb['halving_subset'])} paths")
    return 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["smap", "accept_smap", "gates", "fo_probe", "ruling3", "ens_phase", "production", "outliers", "main", "half", "set_halving", "score"])
    ap.add_argument("--n", type=int, default=2048)
    args = ap.parse_args()
    if args.mode == "smap":
        sys.exit(drive(["smap"], False))
    if args.mode == "gates":
        sys.exit(drive(["controls", "refs", "probe"], True))
    if args.mode == "fo_probe":
        sys.exit(drive(["fo_probe"], True))
    if args.mode == "ruling3":
        sys.exit(drive(["field_gate", "ensemble"], True))
    if args.mode == "ens_phase":
        sys.exit(drive(["gc_snaps", "ens_phase"], True))
    if args.mode == "production":
        sys.exit(drive(["main", "half"], True))
    if args.mode == "outliers":
        sb = json.loads(STATE.read_bytes())
        L_, _, a_ = scaling(stage_a())
        sb["outliers"] = outlier_report(a_, L_)
        fa.write_json(STATE, sb, BACKUP/STATE.name)
        print(json.dumps(sb["outliers"], indent=1))
        sys.exit(0)
    if args.mode == "main":
        sys.exit(drive(["main"], True))
    if args.mode == "half":
        sys.exit(drive(["half"], True))
    if args.mode == "accept_smap":
        sys.exit(accept_smap())
    if args.mode == "set_halving":
        sys.exit(set_halving(args.n))
    sb = json.loads(STATE.read_bytes())
    sb["score"] = score(sb, stage_a())
    fa.write_json(STATE, sb, BACKUP/STATE.name)
    doc = json.loads(fa.FINDING.read_bytes())
    doc["stage_b"] = {k: v for k, v in sb.items() if k != "halving_subset"}
    doc["stage_b"]["label"] = "scaled vacuum copy of W7-X standard (444 m3, mean 5.86 T), collisionless"
    doc["stage_b"]["script_sha256"] = digest(HERE.read_bytes())
    fa.write_json(fa.FINDING, doc, BACKUP/fa.FINDING.name)
    print(json.dumps(sb["score"], indent=1))
