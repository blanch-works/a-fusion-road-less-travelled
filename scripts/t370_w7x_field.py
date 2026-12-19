"""T-370 stage A: the public W7-X standard coil set as a vacuum field (T-368 queue row 3).

Spec: notes/t368_industry_look_scope.md section 3 and the ranked queue row 3.  CPU only.

Data: SIMSOPT src/simsopt/configs/W7-X.dat (MIT licence), the only commit touching it is 4dc3a3a
(2023-02-14); fetched from master 05258a6 with an identical digest.  Column order per coil
(SIMSOPT CurveXYZFourier.load_curves_from_file): sin x, cos x, sin y, cos y, sin z, cos z; row m is mode m.
Standard configuration (SIMSOPT zoo.get_data("w7x")): five non-planar coils at 108 turns x 15 kA,
planar A and B at zero; five field periods; stellarator reflection (x, y, z) -> (x, -y, -z) with the
current negated (SIMSOPT coils_via_symmetries); supplied axis R = sum cR cos(5 m phi), Z = sum sZ sin(5 m phi).

Field: T-261 periodic Biot-Savart (scripts/t261_clearance.py field) for the gates; the same sum written
without the per-point Python loop for the interpolation grid (checked against T-261 to round-off).
Interpolant: cubic B-spline on a cylindrical (phi, R, Z) grid over one period, periodic in phi,
carrying B_R, B_phi, B_Z and |B| (stage B reads the same file).

Modes: probe (timings for the launcher), run (stage A gates, resumable by unit).
"""
import argparse
import io
import json
import sys
from hashlib import sha256
from math import pi
from pathlib import Path
from time import monotonic

import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.ndimage import spline_filter1d

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
from c17_batches import ROOT, MIRROR, digest, encode  # noqa: E402

EXT = ROOT/"logs/t370_ext"
LOGD = ROOT/"logs/t370"
BACKUP = MIRROR/"t370"
STATE = LOGD/"stageA.json"
GRID = LOGD/"w7x_grid.npz"
SHELLS = LOGD/"stageA_shells.npz"
FINDING = ROOT/"findings/t370_w7x_real_field.json"

SOURCES = dict(
    coil_file=("W7-X.dat", "7c17c0c589026915414676fe47c10cd0aefa581c23dccbb390b08f8b73580de6"),
    licence=("LICENSE", "c4c5baf2047f7065714f9ab856e9e18985cfab64982fc454fa29ef08a1411af3"),
    zoo=("zoo.py", "1c836910d0d492ecd46c9965d96f0ab1c3bd452fde9923fc53df725c5e3383ac"),
)
COMMIT_FILE = "4dc3a3a300fc1212ff373cb7ebb0d403113bd63b"
COMMIT_MASTER = "05258a65d5673ae66475fa7eef951bca0e6d123b"

NFP = 5
PERIOD = 2*pi/NFP
TURNS = 108
AMP = 15000.0
CR = [5.56069066955626, 0.370739830964738, 0.0161526928867275,
      0.0011820724983052, 3.43773868380292e-06, -4.71423775536881e-05,
      -6.23133271265022e-05, 2.06622580616597e-06, -0.000113256675159501,
      5.0296895894932e-07, 7.02308687052046e-05, 5.13479338167885e-05,
      1.90731007856885e-05]
SZ = [0.308156954586225, 0.0186374002410851,
      0.000261743895528833, -5.78207516751575e-05, 0.000129121205314107,
      -3.08849630026052e-05, -1.95450172782866e-05, 8.32136392792337e-05,
      -6.19785500011441e-05, -1.36521157246782e-05, 1.46281683516623e-05,
      1.5142136543872e-06]

A_PROV = 0.5          # provisional minor radius for line classification before the edge is known (m)
CLOSE_TOL = 0.005     # contour repeatability, fraction of a
AXIS_TOL = 0.002      # axis return and orbit match, fraction of a
QUAD_TOL = 1e-5
INTERP_TOL = 1e-4


# ---------------------------------------------------------------- data and coils
def read_source(key):
    name, want = SOURCES[key]
    raw = (EXT/name).read_bytes()
    if sha256(raw).hexdigest() != want:
        raise ValueError(f"{name} digest")
    return raw


def coil_coefs():
    d = np.loadtxt(io.StringIO(read_source("coil_file").decode()), delimiter=",")
    if d.shape != (49, 42):
        raise ValueError(f"coil table shape {d.shape}")
    c = d.reshape(49, 7, 6)
    if np.any(c[0, :, 0::2] != 0):
        raise ValueError("mode-0 sine column not zero")
    return c


def base_curves(n, c=None):
    """Seven unique coil filaments sampled at theta_j = 2 pi j/n, shape (7, n, 3)."""
    c = coil_coefs() if c is None else c
    order = c.shape[0]-1
    if n <= 2*order:
        raise ValueError("quadrature does not resolve the coil order")
    t = 2*pi*np.arange(n)/n
    m = np.arange(order+1)
    C, S = np.cos(np.outer(t, m)), np.sin(np.outer(t, m))
    out = np.empty((7, n, 3))
    for q in range(3):
        out[:, :, q] = (C @ c[:, :, 2*q+1] + S @ c[:, :, 2*q]).T
    return out


def coil_set(n, energised=True, c=None):
    """SIMSOPT coils_via_symmetries(curves, currents, 5, True): (label, path, current)."""
    base = base_curves(n, c)
    cur = [AMP*TURNS]*5 + [0.0, 0.0]
    out = []
    for k in range(NFP):
        a = 2*pi*k/NFP
        rot = np.array([[np.cos(a), -np.sin(a), 0.], [np.sin(a), np.cos(a), 0.], [0., 0., 1.]])
        for flip in (1, -1):
            for i in range(7):
                if energised and cur[i] == 0:
                    continue
                out.append((f"{i}/{k}/{flip}", (base[i]*[1, flip, flip]) @ rot.T, flip*cur[i]))
    return out


class Coils:
    """T-261 periodic Biot-Savart sum, vectorised over points (same terms, same order of operations per segment)."""

    def __init__(self, coils):
        paths = np.array([p for _, p, _ in coils])
        n = paths.shape[1]
        mode = np.fft.fftfreq(n, 1/n)
        tangent = np.fft.ifft(1j*mode[None, :, None]*np.fft.fft(paths, axis=1), axis=1).real
        src = tangent*np.array([a for _, _, a in coils])[:, None, None]*(2*pi*1e-7/n)
        self.x = np.ascontiguousarray(paths.reshape(-1, 3).T)
        self.s = np.ascontiguousarray(src.reshape(-1, 3).T)
        self.n = n

    def __call__(self, pts, chunk=96):
        pts = np.atleast_2d(np.asarray(pts, float))
        out = np.empty((len(pts), 3))
        sx, sy, sz = self.s
        for i in range(0, len(pts), chunk):
            p = pts[i:i+chunk]
            dx = p[:, 0:1]-self.x[0]
            dy = p[:, 1:2]-self.x[1]
            dz = p[:, 2:3]-self.x[2]
            dd = dx*dx+dy*dy+dz*dz
            inv = 1.0/(dd*np.sqrt(dd))
            dx *= inv
            dy *= inv
            dz *= inv
            out[i:i+chunk, 0] = dz @ sy - dy @ sz
            out[i:i+chunk, 1] = dx @ sz - dz @ sx
            out[i:i+chunk, 2] = dy @ sx - dx @ sy
        return out


def cart(R, phi, Z):
    R, phi, Z = np.broadcast_arrays(np.asarray(R, float), np.asarray(phi, float), np.asarray(Z, float))
    return np.stack([R*np.cos(phi), R*np.sin(phi), Z], axis=-1).reshape(-1, 3)


def to_cyl(B, phi):
    phi = np.broadcast_to(np.asarray(phi, float).ravel(), (len(B),)) if np.ndim(phi) else np.full(len(B), phi)
    c, s = np.cos(phi), np.sin(phi)
    return np.stack([B[:, 0]*c+B[:, 1]*s, -B[:, 0]*s+B[:, 1]*c, B[:, 2]], axis=1)


def direct_fn(coils):
    def fn(R, phi, Z):
        B = to_cyl(coils(cart(R, phi, Z)), np.broadcast_to(phi, np.shape(R)))
        return B[:, 0], B[:, 1], B[:, 2], np.linalg.norm(B, axis=1), np.ones(len(B), bool)
    return fn


# ---------------------------------------------------------------- supplied axis
def axis_rz(phi):
    phi = np.asarray(phi, float)
    m = NFP*np.arange(len(CR))
    k = NFP*np.arange(1, len(SZ)+1)
    R = np.cos(np.multiply.outer(phi, m)) @ CR
    Z = np.sin(np.multiply.outer(phi, k)) @ SZ
    dR = -(np.sin(np.multiply.outer(phi, m))*m) @ CR
    dZ = (np.cos(np.multiply.outer(phi, k))*k) @ SZ
    return R, Z, dR, dZ


# ---------------------------------------------------------------- B-spline grid
def bsp(t):
    s = 1-t
    return np.stack([s*s*s/6, (3*t*t*t-6*t*t+4)/6, (-3*t*t*t+3*t*t+3*t+1)/6, t*t*t/6], axis=-1)


def dbsp(t):
    return np.stack([-(1-t)**2/2, (3*t*t-4*t)/2, (-3*t*t+2*t+1)/2, t*t/2], axis=-1)


class Grid:
    """Cubic B-spline interpolant of (B_R, B_phi, B_Z, |B|) on phi in [0, period), R, Z."""

    def __init__(self, coef, R0, hR, Z0, hZ, nphi):
        self.coef = coef                     # (nphi+3, nR, nZ, 4), padded 1 before and 2 after in phi
        self.flat = coef.reshape(-1, 4)
        self.R0, self.hR, self.Z0, self.hZ = R0, hR, Z0, hZ
        self.nphi = nphi
        self.hp = PERIOD/nphi
        _, self.nR, self.nZ, _ = coef.shape
        a, b, c = np.meshgrid(np.arange(4), np.arange(4), np.arange(4), indexing="ij")
        self.off = ((a*self.nR+b)*self.nZ+c).ravel()

    @classmethod
    def load(cls, path=GRID):
        with np.load(path) as d:
            return cls(d["coef"], *[float(d[k]) for k in ("R0", "hR", "Z0", "hZ")], int(d["nphi"]))

    def _cell(self, R, phi, Z):
        R = np.asarray(R, float).ravel()
        Z = np.asarray(Z, float).ravel()
        phi = np.broadcast_to(np.asarray(phi, float), R.shape).ravel()
        fin = np.isfinite(R) & np.isfinite(Z) & np.isfinite(phi)
        u = np.where(fin, (R-self.R0)/self.hR, 2.)
        w = np.where(fin, (Z-self.Z0)/self.hZ, 2.)
        v = np.where(fin, np.mod(phi, PERIOD)/self.hp, 0.)
        i, k = np.floor(u).astype(np.int64), np.floor(w).astype(np.int64)
        j = np.minimum(np.floor(v).astype(np.int64), self.nphi-1)
        ok = fin & (i >= 1) & (i <= self.nR-3) & (k >= 1) & (k <= self.nZ-3)
        i, k = np.clip(i, 1, self.nR-3), np.clip(k, 1, self.nZ-3)
        return u-i, v-j, w-k, i, j, k, ok, R

    def eval(self, R, phi, Z, grad=False):
        tu, tv, tw, i, j, k, ok, R = self._cell(R, phi, Z)
        idx = ((j*self.nR+(i-1))*self.nZ+(k-1))[:, None]+self.off[None]
        g = self.flat[idx]
        wu, wv, ww = bsp(tu), bsp(tv), bsp(tw)
        W = (wv[:, :, None, None]*wu[:, None, :, None]*ww[:, None, None, :]).reshape(len(R), 64)
        val = np.einsum("nm,nmf->nf", W, g)
        if not grad:
            return val, ok
        du, dv, dw = dbsp(tu), dbsp(tv), dbsp(tw)
        gm = g[:, :, 3]
        dR = np.einsum("nm,nm->n", (wv[:, :, None, None]*du[:, None, :, None]*ww[:, None, None, :]).reshape(-1, 64), gm)/self.hR
        dP = np.einsum("nm,nm->n", (dv[:, :, None, None]*wu[:, None, :, None]*ww[:, None, None, :]).reshape(-1, 64), gm)/(self.hp*R)
        dZ = np.einsum("nm,nm->n", (wv[:, :, None, None]*wu[:, None, :, None]*dw[:, None, None, :]).reshape(-1, 64), gm)/self.hZ
        return val, ok, np.stack([dR, dP, dZ], axis=1)

    def fn(self, R, phi, Z):
        val, ok = self.eval(R, phi, Z)
        return val[:, 0], val[:, 1], val[:, 2], val[:, 3], ok


GRID_SPEC = dict(R0=4.30, hR=0.025, nR=105, hZ=0.025, nZ=105, nphi=128)


def build_grid(coils, check=lambda: None, spec=GRID_SPEC, log=print):
    R0, hR, nR, hZ, nZ, nphi = (spec[k] for k in ("R0", "hR", "nR", "hZ", "nZ", "nphi"))
    Z0 = -hZ*(nZ-1)/2
    Rg = R0+hR*np.arange(nR)
    Zg = Z0+hZ*np.arange(nZ)
    hp = PERIOD/nphi
    half = nphi//2
    vals = np.empty((nphi, nR, nZ, 3))
    RR, ZZ = np.meshgrid(Rg, Zg, indexing="ij")
    t0 = monotonic()
    for j in range(half+1):
        phi = j*hp
        vals[j] = to_cyl(coils(cart(RR.ravel(), phi, ZZ.ravel())), phi).reshape(nR, nZ, 3)
        check()
        if j % 8 == 0:
            log(f"grid plane {j}/{half} at {monotonic()-t0:.0f} s")
    flip = np.array([-1., 1., 1.])
    for j in range(half+1, nphi):
        vals[j] = vals[nphi-j][:, ::-1, :]*flip
    scale = np.abs(vals).max()
    sym = max(np.abs(vals[q]-vals[q][:, ::-1, :]*flip).max() for q in (0, half))/scale
    F = np.concatenate([vals, np.linalg.norm(vals, axis=-1)[..., None]], axis=-1)
    F = spline_filter1d(F, order=3, axis=0, mode="grid-wrap")
    F = spline_filter1d(F, order=3, axis=1, mode="mirror")
    F = spline_filter1d(F, order=3, axis=2, mode="mirror")
    coef = np.concatenate([F[-1:], F, F[:2]], axis=0)
    return dict(coef=coef, R0=R0, hR=hR, Z0=Z0, hZ=hZ, nphi=nphi), dict(
        planes_computed=half+1, planes_by_symmetry=nphi-half-1, self_symmetry_planes_rel=float(sym),
        seconds=monotonic()-t0, nodes=int(nphi*nR*nZ))


# ---------------------------------------------------------------- field lines
def trace(fn, R, Z, nper, M, sections=16, keep=False, check=lambda: None, phi0=0.0):
    """RK4 in phi.  Records (R, Z) at `sections` planes per period; integrates dl/B and dl."""
    R = np.array(R, float)
    Z = np.array(Z, float)
    L = len(R)
    h = PERIOD/M
    every = M//sections
    sec = np.full((L, nper*sections+1, 2), np.nan)
    sec[:, 0, 0], sec[:, 0, 1] = R, Z
    alive = np.ones(L, bool)
    dlB = np.zeros(L)
    dl = np.zeros(L)
    store = []

    def f(R, phi, Z):
        BR, Bp, BZ, Bm, ok = fn(R, phi, Z)
        return R*BR/Bp, R*BZ/Bp, ok, R/np.abs(Bp), R*Bm/np.abs(Bp)

    for n in range(nper):
        if n % 5 == 0:
            check()
        for s in range(M):
            phi = phi0+(n*M+s)*h
            k1R, k1Z, ok1, a1, b1 = f(R, phi, Z)
            if keep:
                store.append(np.stack([R, np.full(L, phi), Z, a1], axis=1))
            dlB += np.where(alive & ok1, a1, 0.)*h
            dl += np.where(alive & ok1, b1, 0.)*h
            k2R, k2Z, ok2, _, _ = f(R+h/2*k1R, phi+h/2, Z+h/2*k1Z)
            k3R, k3Z, ok3, _, _ = f(R+h/2*k2R, phi+h/2, Z+h/2*k2Z)
            k4R, k4Z, ok4, _, _ = f(R+h*k3R, phi+h, Z+h*k3Z)
            alive &= ok1 & ok2 & ok3 & ok4
            R = np.where(alive, R+h/6*(k1R+2*k2R+2*k3R+k4R), np.nan)
            Z = np.where(alive, Z+h/6*(k1Z+2*k2Z+2*k3Z+k4Z), np.nan)
            if (s+1) % every == 0:
                q = n*sections+(s+1)//every
                sec[:, q, 0], sec[:, q, 1] = R, Z
    out = dict(sec=sec, alive=alive, dlB=dlB, dl=dl, nper=nper, M=M, sections=sections)
    if keep:
        out["store"] = np.stack(store, axis=1)       # (L, nsteps, 4): R, phi, Z, dl/(B dphi)
    return out


def periodic_fit(th, r):
    o = np.argsort(th)
    t, rr = th[o], r[o]
    keep = np.concatenate([[True], np.diff(t) > 1e-12])
    t, rr = t[keep], rr[keep]
    spl = CubicSpline(np.concatenate([t, [t[0]+2*pi]]), np.concatenate([rr, [rr[0]]]), bc_type="periodic")
    return lambda x: spl(np.mod(np.asarray(x)-t[0], 2*pi)+t[0])


def classify(pts, centre, tol):
    """Closed-surface test on one section: periodic spline from the first half, deviation of the second half."""
    if not np.all(np.isfinite(pts)):
        return dict(closed=False, reason="lost", dev=None, gap=None)
    th = np.arctan2(pts[:, 1]-centre[1], pts[:, 0]-centre[0])
    r = np.hypot(pts[:, 1]-centre[1], pts[:, 0]-centre[0])
    half = len(th)//2
    dev = float(np.abs(periodic_fit(th[:half], r[:half])(th[half:])-r[half:]).max())
    ts = np.sort(th)
    gap = float(max(np.diff(ts).max(), ts[0]+2*pi-ts[-1]))
    # sparse angular cover near a rational transform is not an island: the repeat test alone decides
    closed = dev < tol
    return dict(closed=bool(closed), reason=("closed" if gap < 0.2 else "sparse") if closed else "repeat",
                dev=dev, gap=gap)


def iota(sec, axis_sec, nper, sections):
    """Poloidal turns per toroidal turn from the unwrapped angle about the axis on every section."""
    q = np.arange(sec.shape[1]) % sections
    th = np.unwrap(np.arctan2(sec[:, :, 1]-axis_sec[q, 1], sec[:, :, 0]-axis_sec[q, 0]), axis=1)
    return np.abs(th[:, -1]-th[:, 0])/(2*pi*nper/NFP)


def section_geometry(pts, centre, n=512):
    th = np.arctan2(pts[:, 1]-centre[1], pts[:, 0]-centre[0])
    r = np.hypot(pts[:, 1]-centre[1], pts[:, 0]-centre[0])
    fit = periodic_fit(th, r)
    t = 2*pi*np.arange(n)/n
    rb = fit(t)
    # polar integrals about the centre, periodic trapezoid in angle
    area = float(np.mean(rb*rb/2)*2*pi)
    rint = float(np.mean(centre[0]*rb*rb/2+rb**3*np.cos(t)/3)*2*pi)      # integral of R dR dZ
    return fit, area, rint


def polygon_geometry(P):
    """Area and integral of R dR dZ inside an ordered closed polygon in (R, Z)."""
    R, Z = P[:, 0], P[:, 1]
    R1, Z1 = np.roll(R, -1), np.roll(Z, -1)
    return float(abs(0.5*np.sum(R*Z1-R1*Z))), float(abs(np.sum((R*R+R*R1+R1*R1)/6*(Z1-Z))))


def flux(grid, centre, fit, M=256, G=16):
    th = 2*pi*(np.arange(M)+0.5)/M
    rb = fit(th)
    x, w = np.polynomial.legendre.leggauss(G)
    rho = rb[:, None]*(x[None]+1)/2
    wt = w[None]*rb[:, None]/2
    R = centre[0]+rho*np.cos(th)[:, None]
    Z = centre[1]+rho*np.sin(th)[:, None]
    val, ok = grid.eval(R.ravel(), 0.0, Z.ravel())
    if not ok.all():
        raise ValueError("flux quadrature left the grid")
    return float(abs(np.sum(val[:, 1].reshape(M, G)*rho*wt))*2*pi/M)


# ---------------------------------------------------------------- run plumbing
def write_json(path, value, mirror):
    data = encode(json.loads(json.dumps(value, default=float)))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    mirror.parent.mkdir(parents=True, exist_ok=True)
    mirror.write_bytes(data)
    if digest(mirror.read_bytes()) != digest(data):
        raise ValueError("mirror readback")


def save_npz(path, mirror, **arrays):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.stem+".part.npz")
    np.savez(tmp, **arrays)
    tmp.replace(path)
    mirror.parent.mkdir(parents=True, exist_ok=True)
    mirror.write_bytes(path.read_bytes())
    if digest(mirror.read_bytes()) != digest(path.read_bytes()):
        raise ValueError("mirror readback")


def code_identity():
    return digest(HERE.read_bytes()+b"".join(read_source(k) for k in SOURCES))


def reporter(title, keys_):
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    rep = RunReporter(title=title, kind="generic", uses_gpu=False,
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]],
                      run_key=f"{title}:{code_identity()[:12]}", workers=1, workers_max=1)
    rep.plan([Phase("Stage A", keys=list(keys_), weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    return pause, rep, check


# ---------------------------------------------------------------- stage A units
def u_field(st, check):
    from t261_clearance import field as t261_field
    t = np.arange(64)*2*pi/64
    ring = np.stack([np.cos(t), np.sin(t), np.zeros_like(t)], axis=1)
    ring_err = float(np.abs(t261_field([[0, 0, 1]], [("ring", ring, 1e6)])[0]-[0, 0, .2*pi/2**1.5]).max())
    c = coil_coefs()
    all70 = coil_set(128, energised=False, c=c)
    live = coil_set(128, c=c)
    rng = np.random.default_rng(370)
    ph = rng.uniform(0, 2*pi, 48)
    Ra, Za, _, _ = axis_rz(ph)
    rr, aa = rng.uniform(0, .45, 48), rng.uniform(0, 2*pi, 48)
    pts = cart(Ra+rr*np.cos(aa), ph, Za+rr*np.sin(aa))
    ref = t261_field(pts, live)
    fast = Coils(live)(pts)
    vec_err = float(np.abs(fast-ref).max()/np.linalg.norm(ref, axis=1).min())
    zero = float(np.abs(t261_field(pts[:4], all70)-t261_field(pts[:4], live)).max())
    # stellarator symmetry and five-fold periodicity of the assembled set (checks the reflection current signs)
    R, Z = Ra+rr*np.cos(aa), Za+rr*np.sin(aa)
    f = Coils(live)
    B0 = to_cyl(f(cart(R, ph, Z)), ph)
    Bm = to_cyl(f(cart(R, -ph, -Z)), -ph)
    Bp = to_cyl(f(cart(R, ph+PERIOD, Z)), ph+PERIOD)
    scale = np.linalg.norm(B0, axis=1).min()
    sym = float(np.abs(Bm*[-1, 1, 1]-B0).max()/scale)
    per = float(np.abs(Bp-B0).max()/scale)
    # the same set with unflipped reflected currents must break the symmetry (sign sensitivity)
    bad = Coils([(lab, p, abs(a)) for lab, p, a in live])
    B0b = to_cyl(bad(cart(R, ph, Z)), ph)
    Bmb = to_cyl(bad(cart(R, -ph, -Z)), -ph)
    sym_bad = float(np.abs(Bmb*[-1, 1, 1]-B0b).max()/scale)
    # vacuum: divergence and curl by central differences
    h = 1e-4
    P = cart(R[:16], ph[:16], Z[:16])
    J = np.empty((16, 3, 3))
    for q in range(3):
        e = np.zeros(3)
        e[q] = h
        J[:, :, q] = (f(P+e)-f(P-e))/(2*h)
    gscale = np.abs(J).max(axis=(1, 2))
    div = float((np.abs(np.trace(J, axis1=1, axis2=2))/gscale).max())
    curl = float((np.abs(np.stack([J[:, 2, 1]-J[:, 1, 2], J[:, 0, 2]-J[:, 2, 0], J[:, 1, 0]-J[:, 0, 1]], 1)).max(1)/gscale).max())
    passed = ring_err < 1e-14 and vec_err < 1e-12 and zero == 0 and sym < 1e-12 and per < 1e-12 and sym_bad > 1e-3
    st["field"] = dict(coils_total=len(all70), coils_energised=len(live), amp_turns=AMP*TURNS,
                       t261_ring_abs=ring_err, vectorised_vs_t261_rel=vec_err, zero_current_coils_abs=zero,
                       stellarator_symmetry_rel=sym, period_rel=per, symmetry_with_unflipped_currents_rel=sym_bad,
                       div_rel=div, curl_rel=curl, passed=bool(passed and div < 1e-6 and curl < 1e-6))
    return st["field"]["passed"]


def u_quadrature(st, check):
    from t261_clearance import field as t261_field
    rng = np.random.default_rng(371)
    ph = rng.uniform(0, 2*pi, 32)
    Ra, Za, _, _ = axis_rz(ph)
    aa = rng.uniform(0, 2*pi, 32)
    sets = dict(axis=cart(Ra, ph, Za), r035=cart(Ra+.35*np.cos(aa), ph, Za+.35*np.sin(aa)),
                r045=cart(Ra+.45*np.cos(aa), ph, Za+.45*np.sin(aa)))
    c = coil_coefs()
    B = {n: {k: t261_field(p, coil_set(n, c=c)) for k, p in sets.items()} for n in (128, 256, 512)}
    check()
    out = {}
    for k in sets:
        ref = B[512][k]
        nb = np.linalg.norm(ref, axis=1)
        out[k] = {str(n): float((np.linalg.norm(B[n][k]-ref, axis=1)/nb).max()) for n in (128, 256)}
    n_grid = 128 if max(out[k]["128"] for k in out) < QUAD_TOL/10 else 256
    st["quadrature"] = dict(rel_change_vs_512=out, n_grid=n_grid,
                            passed=bool(max(out[k]["256"] for k in out) < QUAD_TOL and
                                        max(out[k][str(n_grid)] for k in out) < QUAD_TOL))
    return st["quadrature"]["passed"]


def period_map(fn, R, Z, M):
    r = trace(fn, R, Z, 1, M, sections=1)
    return r["sec"][:, -1, 0], r["sec"][:, -1, 1]


def u_axis(st, check):
    f = Coils(coil_set(st["quadrature"]["n_grid"]))
    fn = direct_fn(f)
    M = 128
    # tangent of the supplied axis against the field
    ph = np.arange(512)*2*pi/512
    R, Z, dR, dZ = axis_rz(ph)
    t = np.stack([dR*np.cos(ph)-R*np.sin(ph), dR*np.sin(ph)+R*np.cos(ph), dZ], axis=1)
    B = f(cart(R, ph, Z))
    ang = np.linalg.norm(np.cross(B, t), axis=1)/(np.linalg.norm(B, axis=1)*np.linalg.norm(t, axis=1))
    # field line from the supplied axis at phi = 0, one full turn
    R0, Z0, _, _ = axis_rz(np.array([0.]))
    one = trace(fn, R0, Z0, NFP, M, sections=16)
    ph16 = np.arange(NFP*16+1)*PERIOD/16
    Rs, Zs, _, _ = axis_rz(ph16)
    dev_supplied = float(np.hypot(one["sec"][0, :, 0]-Rs, one["sec"][0, :, 1]-Zs).max())
    ret = float(np.hypot(one["sec"][0, -1, 0]-R0[0], one["sec"][0, -1, 1]-Z0[0]))
    check()
    # true axis: fixed point of the one-period map (Newton, central-difference Jacobian)
    x = np.array([R0[0], Z0[0]])
    hist = []
    for it in range(8):
        e = 1e-5
        Rin = np.array([x[0], x[0]+e, x[0]-e, x[0], x[0]])
        Zin = np.array([x[1], x[1], x[1], x[1]+e, x[1]-e])
        PR, PZ = period_map(fn, Rin, Zin, M)
        Fx = np.array([PR[0]-x[0], PZ[0]-x[1]])
        D = np.array([[(PR[1]-PR[2])/(2*e), (PR[3]-PR[4])/(2*e)], [(PZ[1]-PZ[2])/(2*e), (PZ[3]-PZ[4])/(2*e)]])
        step = np.linalg.solve(D-np.eye(2), -Fx)
        hist.append(float(np.hypot(*Fx)))
        x = x+step
        check()
        if np.hypot(*step) < 1e-11:
            break
    tr = np.trace(D)
    iota_axis = float(NFP*np.arccos(np.clip(tr/2, -1, 1))/(2*pi))
    true = trace(fn, [x[0]], [x[1]], 1, M, sections=16)
    tsec = true["sec"][0]
    Rs1, Zs1, _, _ = axis_rz(np.arange(17)*PERIOD/16)
    axis_err = float(np.hypot(tsec[:, 0]-Rs1, tsec[:, 1]-Zs1).max())
    closure = float(np.hypot(*(tsec[-1]-tsec[0])))
    # |B| along the true axis: mirror term (Bmax-Bmin)/(Bmax+Bmin)
    ax = trace(fn, [x[0]], [x[1]], 1, M, sections=1, keep=True)["store"][0]
    Bax = np.linalg.norm(f(cart(ax[:, 0], ax[:, 1], ax[:, 2])), axis=1)
    st["axis"] = dict(tangent_max_rad=float(ang.max()), tangent_mean_rad=float(ang.mean()),
                      supplied_return_one_turn_m=ret, supplied_line_max_departure_m=dev_supplied,
                      true_axis_phi0=[float(x[0]), float(x[1])], newton_residuals_m=hist,
                      true_vs_supplied_max_m=axis_err, true_axis_period_closure_m=closure,
                      iota_axis=iota_axis, axis_sections=tsec.tolist(),
                      dl_over_B_per_turn=float(true["dlB"][0]*NFP), dl_per_turn=float(true["dl"][0]*NFP),
                      B_axis_min=float(Bax.min()), B_axis_max=float(Bax.max()),
                      mirror_term=float((Bax.max()-Bax.min())/(Bax.max()+Bax.min())), steps_per_period=M)
    return True


def u_grid(st, check, log):
    f = Coils(coil_set(st["quadrature"]["n_grid"]))
    g, info = build_grid(f, check, log=log)
    save_npz(GRID, BACKUP/GRID.name, **g)
    info["file_sha256"] = digest(GRID.read_bytes())
    info.update(GRID_SPEC)
    info["passed"] = bool(info["self_symmetry_planes_rel"] < 1e-12)
    st["grid"] = info
    return info["passed"]


def scan_lines(st, grid, radii, nper, check, keep=False):
    x = st["axis"]["true_axis_phi0"]
    return trace(grid.fn, x[0]+np.asarray(radii), np.full(len(radii), x[1]), nper, 64, sections=16,
                 keep=keep, check=check)


def summarise(st, grid, radii, tr):
    axis_sec = np.array(st["axis"]["axis_sections"])[:16]
    ctr = axis_sec[0]
    tol = CLOSE_TOL*A_PROV
    io_ = iota(np.nan_to_num(tr["sec"]), axis_sec, tr["nper"], 16)
    rows = []
    for q, r in enumerate(radii):
        pts = tr["sec"][q, ::16]
        c = classify(pts[1:], ctr, tol)
        row = dict(r_start=float(r), closed=c["closed"], reason=c["reason"], dev_m=c["dev"], gap=c["gap"],
                   iota=float(io_[q]) if tr["alive"][q] else None)
        if c["closed"]:
            fit, area, rint = section_geometry(pts[1:], ctr)
            row["flux_Wb"] = flux(grid, ctr, fit)
            row["dl_over_B_per_turn"] = float(tr["dlB"][q]/(tr["nper"]/NFP))
            row["dl_per_turn"] = float(tr["dl"][q]/(tr["nper"]/NFP))
        rows.append(row)
    return rows


def edge_bracket(rows):
    closed = [r["closed"] for r in rows]
    n = len(closed)
    for i in range(1, n):
        if not any(closed[i:i+3]):
            inner = [k for k in range(i) if closed[k]]
            return (inner[-1], i) if inner else None
    return None


def u_scan(st, check, log):
    grid = Grid.load()
    radii = np.round(np.arange(1, 31)*0.02, 6)
    tr = scan_lines(st, grid, radii, 500, check)
    rows = summarise(st, grid, radii, tr)
    br = edge_bracket(rows)
    log(f"scan bracket {br}: " + " ".join(f"{r['r_start']:.2f}{'c' if r['closed'] else 'x'}" for r in rows))
    st["scan"] = dict(rows=rows, bracket=br, nper=500, steps_per_period=64)
    np.save(LOGD/"scan_sec.npy", tr["sec"][:, ::16])
    return br is not None


def shell_targets(st, rows, phi_edge):
    pts = [(r["flux_Wb"]/phi_edge, r["r_start"]) for r in rows if r.get("flux_Wb") and r["flux_Wb"] <= phi_edge]
    s, r = np.array(sorted(pts)).T
    f = PchipInterpolator(s, r)
    return [float(f(.25)), float(f(.5))]


def u_bisect(st, check, log, rnd):
    grid = Grid.load()
    prev = st["scan"] if rnd == 1 else st[f"bisect{rnd-1}"]
    rows_all = st["scan"]["rows"]+sum((st[f"bisect{q}"]["rows"] for q in range(1, rnd)), [])
    lo, hi = prev["edge_lo"] if rnd > 1 else rows_all[prev["bracket"][0]]["r_start"], \
        prev["edge_hi"] if rnd > 1 else rows_all[prev["bracket"][1]]["r_start"]
    inner = np.linspace(lo, hi, 10)[1:-1]
    closed_rows = [r for r in rows_all if r["closed"] and r["r_start"] <= lo]
    phi_edge = max(r["flux_Wb"] for r in closed_rows)
    if rnd == 1:
        shells = shell_targets(st, closed_rows, phi_edge)
    else:
        # secant refinement on the shell candidates of the previous round
        shells = []
        for tgt, lab in ((.25, "s025"), (.5, "s050")):
            cand = sorted(((abs(r["flux_Wb"]/phi_edge-tgt), r["r_start"], r["flux_Wb"]/phi_edge)
                           for r in closed_rows), key=lambda z: z[0])[:2]
            (_, r1, s1), (_, r2, s2) = cand
            shells.append(float(r1+(tgt-s1)*(r2-r1)/(s2-s1)))
    radii = np.concatenate([inner, shells])
    tr = scan_lines(st, grid, radii, 500, check, keep=(rnd == 2))
    rows = summarise(st, grid, radii, tr)
    b = rows[:len(inner)]
    seq = [(lo, True)]+[(r["r_start"], r["closed"]) for r in b]+[(hi, False)]
    k = 0
    while k+1 < len(seq) and seq[k+1][1]:
        k += 1
    new_lo, new_hi = seq[k][0], seq[k+1][0]
    st[f"bisect{rnd}"] = dict(rows=rows, edge_lo=float(new_lo), edge_hi=float(new_hi), shell_starts=shells)
    log(f"bisect {rnd}: edge in [{new_lo:.5f}, {new_hi:.5f}]")
    if rnd == 2:
        save_npz(SHELLS, BACKUP/SHELLS.name, radii=radii, store=tr["store"][len(inner):],
                 sec=tr["sec"], alive=tr["alive"])
    return True


def u_derive(st, check, log):
    grid = Grid.load()
    f = Coils(coil_set(st["quadrature"]["n_grid"]))
    fn = direct_fn(f)
    axis_sec = np.array(st["axis"]["axis_sections"])[:16]
    rows = st["scan"]["rows"]+st["bisect1"]["rows"]+st["bisect2"]["rows"]
    lo = st["bisect2"]["edge_lo"]
    inside = sorted((r for r in rows if r["r_start"] <= lo+1e-12), key=lambda r: r["r_start"])
    holes = [r for r in inside if not r["closed"]]
    closed = [r for r in inside if r["closed"]]
    edge = closed[-1]
    phi_edge = edge["flux_Wb"]
    # the edge line again with sections at all 16 planes: area, volume, minor radius
    x = st["axis"]["true_axis_phi0"]
    tr = trace(grid.fn, [x[0]+edge["r_start"]], [x[1]], 500, 64, sections=16, check=check)
    # sections need not be star-shaped about the axis away from phi = 0: order every plane by the phi = 0
    # polar rank (a field line keeps its circular order on an invariant surface) and use polygon integrals
    p0 = tr["sec"][0, 0::16][:500]
    order = np.argsort(np.arctan2(p0[:, 1]-axis_sec[0, 1], p0[:, 0]-axis_sec[0, 0]))
    areas, rints = [], []
    for q in range(16):
        a_, r_ = polygon_geometry(tr["sec"][0, q::16][:500][order])
        areas.append(a_)
        rints.append(r_)
    V_sec = 2*pi/16*sum(rints)
    A_mean = float(np.mean(areas))
    a = (A_mean/pi)**.5
    R_major = V_sec/(2*pi*A_mean)
    # volume and mean |B| from the field-line integrals (dV/dPsi = <dl/B> per turn)
    pairs = sorted((r["flux_Wb"], r["dl_over_B_per_turn"], r["dl_per_turn"]) for r in closed)
    P = np.array([0.]+[p[0] for p in pairs])
    dV = np.array([st["axis"]["dl_over_B_per_turn"]]+[p[1] for p in pairs])
    dB = np.array([st["axis"]["dl_per_turn"]]+[p[2] for p in pairs])
    V_line = float(np.trapezoid(dV, P))
    BV = float(np.trapezoid(dB, P))/V_line
    check()
    # nested sections at phi = 0
    th = 2*pi*np.arange(256)/256
    ctr = axis_sec[0]
    secs = np.load(LOGD/"scan_sec.npy")
    radii_scan = [r["r_start"] for r in st["scan"]["rows"]]
    prof = []
    for r in closed:
        if r["r_start"] in radii_scan:
            p = secs[radii_scan.index(r["r_start"]), 1:]
            fit = periodic_fit(np.arctan2(p[:, 1]-ctr[1], p[:, 0]-ctr[0]), np.hypot(p[:, 1]-ctr[1], p[:, 0]-ctr[0]))
            prof.append(fit(th))
    prof = np.array(prof)
    nested_margin = float(np.diff(prof, axis=0).min()) if len(prof) > 1 else None
    # interpolation against the coil sum on points inside the edge
    rng = np.random.default_rng(372)
    sh = np.load(SHELLS)["store"]
    secs_edge = tr["sec"][0, 1:]
    q = rng.choice(len(secs_edge), 300, replace=False)
    phq = (q+1) % 16*PERIOD/16+np.floor((q+1)/16)*PERIOD
    pts_R = np.concatenate([secs_edge[q, 0], sh[:, ::97, 0].ravel()[:700]])
    pts_P = np.concatenate([phq, sh[:, ::97, 1].ravel()[:700]])
    pts_Z = np.concatenate([secs_edge[q, 1], sh[:, ::97, 2].ravel()[:700]])
    # plus random interior points between the axis and the edge on random sections
    lam = rng.uniform(0, 1, 1000)
    pick = rng.choice(len(secs_edge), 1000)
    ctrs = axis_sec[(pick+1) % 16]
    pts_R = np.concatenate([pts_R, ctrs[:, 0]+lam*(secs_edge[pick, 0]-ctrs[:, 0])])
    pts_Z = np.concatenate([pts_Z, ctrs[:, 1]+lam*(secs_edge[pick, 1]-ctrs[:, 1])])
    pts_P = np.concatenate([pts_P, (pick+1) % 16*PERIOD/16+np.floor((pick+1)/16)*PERIOD])
    Bd = to_cyl(f(cart(pts_R, pts_P, pts_Z)), pts_P)
    val, ok, gr = grid.eval(pts_R, pts_P, pts_Z, grad=True)
    nb = np.linalg.norm(Bd, axis=1)
    err_vec = float((np.linalg.norm(val[:, :3]-Bd, axis=1)/nb).max())
    err_mod = float((np.abs(val[:, 3]-nb)/nb).max())
    hh = 1e-4
    sub = np.arange(0, len(pts_R), 10)
    gd = np.empty((len(sub), 3))
    for k_, (dRr, dPp, dZz) in enumerate(((hh, 0, 0), (0, hh, 0), (0, 0, hh))):
        Rp, Pp, Zp = pts_R[sub]+dRr, pts_P[sub]+dPp/pts_R[sub], pts_Z[sub]+dZz
        Rm, Pm, Zm = pts_R[sub]-dRr, pts_P[sub]-dPp/pts_R[sub], pts_Z[sub]-dZz
        gd[:, k_] = (np.linalg.norm(f(cart(Rp, Pp, Zp)), axis=1)-np.linalg.norm(f(cart(Rm, Pm, Zm)), axis=1))/(2*hh)
    err_grad = float((np.linalg.norm(gr[sub]-gd, axis=1)/(nb[sub]/a)).max())
    check()
    # step-size check: one mid line, 10 turns at 64 and 128 steps per period
    mid = closed[len(closed)//2]["r_start"]
    t64 = trace(grid.fn, [x[0]+mid], [x[1]], 50, 64, sections=16)["sec"][0]
    t128 = trace(grid.fn, [x[0]+mid], [x[1]], 50, 128, sections=16)["sec"][0]
    step_dev = float(np.hypot(*(t64-t128).T).max())
    # direct coil-sum lines: the edge (5 turns) and the s = 0.5 shell (2 turns) against their interpolant contours
    sh_npz = np.load(SHELLS)
    s_rows = st["bisect2"]["rows"][-2:]
    checks = {}
    for lab, r0, nper, ref_pts in (("edge", edge["r_start"], 25, tr["sec"][0, 16::16]),
                                   ("s050", s_rows[1]["r_start"], 10, sh_npz["sec"][-1, 16::16])):
        d = trace(fn, [x[0]+r0], [x[1]], nper, 64, sections=16, check=check)["sec"][0]
        fit = periodic_fit(np.arctan2(ref_pts[:, 1]-ctr[1], ref_pts[:, 0]-ctr[0]),
                           np.hypot(ref_pts[:, 1]-ctr[1], ref_pts[:, 0]-ctr[0]))
        dp = d[16::16]
        dev = np.abs(fit(np.arctan2(dp[:, 1]-ctr[1], dp[:, 0]-ctr[0]))-np.hypot(dp[:, 1]-ctr[1], dp[:, 0]-ctr[0]))
        gi = trace(grid.fn, [x[0]+r0], [x[1]], nper, 64, sections=16)["sec"][0]
        checks[lab] = dict(turns=nper/NFP, contour_dev_m=float(dev.max()),
                           pointwise_direct_vs_grid_m=float(np.hypot(*(d-gi).T).max()))
    # shells actually launched
    shells = []
    for lab, row in zip(("s025", "s050"), s_rows):
        shells.append(dict(label=lab, r_start=row["r_start"], s=row["flux_Wb"]/phi_edge if row["closed"] else None,
                           closed=row["closed"], dev_m=row["dev_m"], iota=row["iota"]))
    outside = [r for r in sorted(rows, key=lambda r: r["r_start"]) if r["r_start"] > lo+1e-12][:6]
    L = (444/V_sec)**(1/3)
    st["derive"] = dict(
        edge=dict(r_start=edge["r_start"], bracket=[lo, st["bisect2"]["edge_hi"]], bracket_width_m=st["bisect2"]["edge_hi"]-lo,
                  flux_Wb=phi_edge, iota=edge["iota"], dev_m=edge["dev_m"],
                  first_outside=[dict(r_start=r["r_start"], closed=r["closed"], reason=r["reason"], iota=r["iota"]) for r in outside]),
        interior_nonclosed=[dict(r_start=r["r_start"], reason=r["reason"], iota=r["iota"]) for r in holes],
        nested_min_gap_m=nested_margin, nested_lines=len(prof),
        volume_sections_m3=V_sec, volume_line_integrals_m3=V_line, volume_rel_diff=abs(V_line/V_sec-1),
        mean_area_m2=A_mean, minor_radius_m=a, major_radius_m=R_major, mean_B_volume_T=BV,
        iota_profile=[(r["flux_Wb"]/phi_edge, r["iota"]) for r in closed],
        interp=dict(points=len(pts_R), B_vector_rel_max=err_vec, B_mod_rel_max=err_mod,
                    grad_B_rel_max_in_B_over_a=err_grad, grad_points=len(sub)),
        step_check_m=step_dev, direct_checks=checks, shells=shells,
        scaled_copy=dict(volume_m3=444., length_factor=L, field_factor=5.86/BV, minor_radius_m=a*L,
                         major_radius_m=R_major*L, mean_B_T=5.86))
    return True


def u_verdict(st, check, log):
    d = st["derive"]
    a = d["minor_radius_m"]
    g = dict(
        field=st["field"]["passed"],
        quadrature=st["quadrature"]["passed"],
        grid_symmetry=st["grid"]["passed"],
        axis_tangent=st["axis"]["tangent_max_rad"] < 1e-3,
        axis_error=st["axis"]["true_vs_supplied_max_m"] < AXIS_TOL*a,
        interpolation=d["interp"]["B_vector_rel_max"] < INTERP_TOL and d["interp"]["B_mod_rel_max"] < INTERP_TOL,
        step=d["step_check_m"] < 0.1*AXIS_TOL*a,
        nested=d["nested_min_gap_m"] is not None and d["nested_min_gap_m"] > 0,
        reference_surface=all(s["closed"] and s["dev_m"] < CLOSE_TOL*a for s in d["shells"])
        and d["direct_checks"]["s050"]["contour_dev_m"] < CLOSE_TOL*a,
        volume_consistency=d["volume_rel_diff"] < 0.01,
    )
    edge_ok = (d["edge"]["bracket_width_m"] < CLOSE_TOL*a and d["edge"]["dev_m"] < CLOSE_TOL*a
               and d["direct_checks"]["edge"]["contour_dev_m"] < CLOSE_TOL*a
               and sum(not r["closed"] for r in d["edge"]["first_outside"][:3]) >= 2)
    interior = all(g.values())
    outcome = ("interior and edge usable" if interior and edge_ok else
               "interior only" if interior else "data or convention failure")
    st["verdict"] = dict(gates=g, edge_identified=bool(edge_ok), outcome=outcome,
                         axis_error_over_a=st["axis"]["true_vs_supplied_max_m"]/a,
                         axis_return_over_a=st["axis"]["supplied_return_one_turn_m"]/a)
    log(f"outcome: {outcome}; gates {g}; edge {edge_ok}")
    return True


UNITS = ["field", "quadrature", "axis", "grid", "scan", "bisect1", "bisect2", "derive", "verdict"]
# version 2 (scan onward): sparse-cover lines count as closed; section volume from rank-ordered polygons;
# the axis gate reads the true-axis error, the literal supplied-axis return is reported beside it
UNIT_VERSION = dict(field=1, quadrature=1, axis=1, grid=1, scan=2, bisect1=2, bisect2=2, derive=2, verdict=2)


def run():
    if not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("D unavailable")
    pause, rep, check = reporter("t370_stageA", UNITS)
    if pause.requested():
        return 3
    st = json.loads(STATE.read_bytes()) if STATE.exists() else dict(seconds={})
    if "ident" not in st:
        # first-version state: every stored unit ran under the one script digest in st["code"]
        st["ident"] = {k: 1 for k in UNITS if k in st}
        st["code_at"] = {k: st.get("code") for k in UNITS if k in st}
    stale = False
    for k in UNITS:
        if stale or (k in st and st["ident"].get(k) != UNIT_VERSION[k]):
            stale = True
            for d_ in (st, st["ident"], st["code_at"]):
                d_.pop(k, None)
    st["code"] = digest(HERE.read_bytes())

    def log(msg):
        print(msg, flush=True)
    fns = dict(field=lambda: u_field(st, check), quadrature=lambda: u_quadrature(st, check),
               axis=lambda: u_axis(st, check), grid=lambda: u_grid(st, check, log),
               scan=lambda: u_scan(st, check, log), bisect1=lambda: u_bisect(st, check, log, 1),
               bisect2=lambda: u_bisect(st, check, log, 2), derive=lambda: u_derive(st, check, log),
               verdict=lambda: u_verdict(st, check, log))
    try:
        for k in UNITS:
            check()
            if k in st:
                rep.unit_done("Stage A", k, already=True)
                continue
            rep.unit_started("Stage A", k)
            rep.set_activity(k)
            t = monotonic()
            ok = fns[k]()
            st["seconds"][k] = monotonic()-t
            st["ident"][k] = UNIT_VERSION[k]
            st["code_at"][k] = st["code"]
            write_json(STATE, st, BACKUP/STATE.name)
            rep.unit_done("Stage A", k)
            log(f"unit {k}: ok {ok} in {st['seconds'][k]:.1f} s")
            if not ok:
                rep.close(state="failed", message=f"unit {k} failed")
                write_finding(st)
                return 1
    except InterruptedError:
        rep.close(state="paused", message="resume at the first unfinished unit")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    write_finding(st)
    rep.close(state="finished", message=st["verdict"]["outcome"])
    return 0


def write_finding(st):
    doc = json.loads(FINDING.read_bytes()) if FINDING.exists() else {}
    doc["test"] = "T-370"
    doc["label"] = "W7-X standard coil set, vacuum field; stage B on a scaled vacuum copy"
    doc["sources"] = dict(repository="https://github.com/hiddenSymmetries/simsopt", licence="MIT",
                          commit_adding_file=COMMIT_FILE, commit_fetched=COMMIT_MASTER,
                          sha256={v[0]: v[1] for v in SOURCES.values()},
                          script_sha256=digest(HERE.read_bytes()))
    keep = {k: v for k, v in st.items() if k not in ("scan", "bisect1", "bisect2")}
    if "axis" in keep:
        keep["axis"] = {k: v for k, v in keep["axis"].items() if k != "axis_sections"}
    keep["scan_rows"] = [dict(r_start=r["r_start"], closed=r["closed"], reason=r["reason"], iota=r["iota"],
                              flux_Wb=r.get("flux_Wb")) for r in st.get("scan", {}).get("rows", [])]
    doc["stage_a"] = keep
    write_json(FINDING, doc, BACKUP/FINDING.name)


def probe():
    c = coil_coefs()
    f = Coils(coil_set(128, c=c))
    pts = cart(np.full(4096, 5.9), np.linspace(0, 1, 4096), np.linspace(-.5, .5, 4096))
    t = monotonic()
    f(pts)
    per = (monotonic()-t)/4096
    nodes = (GRID_SPEC["nphi"]//2+1)*GRID_SPEC["nR"]*GRID_SPEC["nZ"]
    print(f"coil sum 128: {per*1e6:.1f} us per point; grid {nodes} nodes ~ {nodes*per:.0f} s (x2 at 256)")
    # a tiny grid to time the interpolant tracer
    g = Grid(np.random.default_rng(0).normal(size=(131, 105, 105, 4))*0+np.array([0, 1, 0, 1.]), 4.3, .025, -1.3, .025, 128)
    t = monotonic()
    for _ in range(200):
        g.fn(np.full(16, 5.9), 0.1, np.zeros(16))
    per_call = (monotonic()-t)/200
    print(f"interpolant call, 16 lines: {per_call*1e6:.0f} us; 100 turns at 64 steps: {per_call*4*64*500:.0f} s per round")
    return 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["probe", "run"])
    args = ap.parse_args()
    sys.exit(probe() if args.mode == "probe" else run())
