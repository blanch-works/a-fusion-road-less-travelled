"""T-397 trial 303, 1.5x, stage C. Run stages via Rule W with --self-reporting.

The pre-run plan and marks live in findings/t397_linked_mirror_alphas.md.
All distance variables in the orbit kernels are metres (speed times seconds).
Map construction uses the original unscaled T-391 coordinates.
"""
import argparse
from contextlib import nullcontext
from pathlib import Path
import sys
from time import monotonic, process_time

STARTED = monotonic()

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.ndimage import spline_filter1d
from scipy.spatial import cKDTree
import warp as wp

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import t391_linked_mirror_well as w  # noqa: E402
import t370_w7x_orbits as o  # noqa: E402
from opentrap.runctl import RunReporter, PauseRequest, Phase, lower_priority  # noqa: E402

lm = w.lm
LOG = lm.ROOT/"logs/t397"
OUT = lm.ROOT/"findings/t397_linked_mirror_alphas.json"
F, V, V2 = wp.float64, wp.vec4d, wp.vec2d
PI = np.pi
SPEED = o.V0*np.sqrt(3.52/3.5)
RHO = o.RHO0*np.sqrt(3.52/3.5)
HF = 2*PI*RHO/(85*25)
DTH = PI/2048
SURFS = (0, 18, 1, 2, 4, 6, 8, 10, 12, 14, 15, 16, 17, 19, 20, 9)
FIT = (1, 2, 4, 6, 8, 10, 12, 14, 15, 16, 17, 19, 20)
CHECK = (9, 18)
CPU, GPU = 1800., 4500.
read, save, say = w.read, w.save_json, w.say


class Job(w.Session):
    """One slot. CPU process seconds for map, elapsed slot seconds for GPU."""
    def __init__(self, stage, keys, gpu=False):
        lower_priority()
        self.pause = PauseRequest()
        self.name = "t397_"+stage
        self.path = LOG/(stage+".json")
        self.state = read(self.path) if self.path.exists() else dict(seconds=0., rows={})
        self.rows = self.state["rows"]
        self.gpu = gpu
        self.start = STARTED if gpu else 0.
        self.base = self.state["seconds"]
        self.cap = (GPU if gpu else CPU-11.1875)-sum(  # invalid section pilot
            read(LOG/(k+".json"))["seconds"] for k in (GPU_STAGES if gpu else CPU_STAGES)
            if k != stage and (LOG/(k+".json")).exists())
        self.sha = lm.digest(HERE.read_bytes())
        self.rep = RunReporter(title=self.name, kind="generic", uses_gpu=gpu,
                               resume_argv=[sys.executable, "-X", "utf8", str(HERE), stage],
                               run_key=self.name+":"+self.sha[:12], workers=1, workers_max=1)
        self.rep.plan([Phase(self.name, keys=list(keys), weights_quality="prior")])

    def used(self):
        return self.base + (monotonic()-self.start if self.gpu else process_time())

    def checkpoint(self):
        self.state["seconds"] = self.used()
        save(self.path, self.state)

    def run(self, fn):
        try:
            fn(self)
        except InterruptedError:
            self.checkpoint()
            self.rep.close(state="paused", message="resume from checkpoint")
            return 3
        except TimeoutError:
            self.state["stopped"] = "time cap"
        except BaseException:
            self.checkpoint()
            self.rep.close(state="failed", message="see log")
            raise
        self.checkpoint()
        self.rep.close(state="finished", message=self.state.get("stopped", "complete"))
        say(f"{self.name} {self.state['seconds']:.3f} s")
        return 0


def store(path, **values):
    tmp = path.with_suffix(".part.npz")
    np.savez(tmp, **values)
    tmp.replace(path)


def candidate():
    r = read(w.OUT)["stageB"]["rows"]["trial303"]
    assert r["passed"] and r["segments"] == 64
    return r


def model():
    r = candidate()
    _, field, target, k, _, current = w.fit(r["P"])

    def coils(n):
        return lm.fa.Coils(lm.pair_coils(lm.coil_paths(target, k, n, r["P"])[0], current))
    return r, field, k*r["k_traced_over_k"]*1.5, coils


@wp.func
def flow(src: wp.array2d(dtype=V), p: V2, phi: F):
    cs, sn = wp.cos(phi), wp.sin(phi)
    d = w.rhs(src, V(p[0]*cs, p[0]*sn, p[1], F(0.0)))
    bphi = d[1]*cs-d[0]*sn
    return V2(d[0]*cs+d[1]*sn, d[2])*(p[0]/bphi), bphi, F(1.0)/d[3]


@wp.kernel(enable_backward=False)
def section(src: wp.array2d(dtype=V), starts: wp.array(dtype=V2), h: F, data: wp.array2d(dtype=V)):
    i = wp.tid()
    p = starts[i]
    hh = F(0.5)*h
    for j in range(data.shape[0]):
        phi = (F(j)-F(data.shape[0]-1)*F(0.5))*h
        a, bp, bm = flow(src, p, phi)
        data[j, i] = V(p[0], p[1], bp, bm)
        b, bp2, bm2 = flow(src, p+hh*a, phi+hh)
        c, bp3, bm3 = flow(src, p+hh*b, phi+hh)
        d, bp4, bm4 = flow(src, p+h*c, phi+h)
        p = p+(h/F(6.0))*(a+F(2.0)*(b+c)+d)


def trace_surfaces(job):
    r, field, L, coils = model()
    qs = np.array(r["fixed"]["q"])
    src = w.Map(field).src
    for j in SURFS:
        def unit():
            line = r["full"]["lines"][j]
            q = qs[None, :].copy() if not j else qs+lm.curve_rel(line["surf"], np.arange(64)*PI/32)
            q[:, 0] += lm.RB
            data = np.empty((2049, len(q), 4))
            for start in range(0, len(q), 16):
                job.check()
                batch = q[start:start+16]
                out = wp.empty((2049, len(batch)), dtype=V, device="cpu")
                wp.launch(section, len(batch), inputs=[src, wp.array(batch, dtype=V2, device="cpu"),
                          DTH, out], device="cpu")
                data[:, start:start+16] = out.numpy()
            store(LOG/f"trace{j}.npz", data=data)
            row = dict(s=line["s"], min_bphi_over_B=float(data[..., 2].min()),
                       Bmin=float(data[..., 3].min()), Bmax=float(data[..., 3].max()))
            if not j:
                ax = lm.trace(field, lm.q_to_xyz(qs), 2, 512, record=True, check=job.check)
                assert np.array_equal(qs, r["fixed"]["q"])
                assert np.isclose(L*ax["cross"][0, -1, 2], 142.51910853165086)
                row.update(L=L, kB=25/float(ax["profile"][0][1].max()), a=lm.A0*L,
                           circuit=L*float(ax["cross"][0, -1, 2]),
                           closure=float(np.linalg.norm(data[-1, 0, :2]-q[0])))
            say(f"section {j}: {row} at {job.used():.2f} s")
            return row
        row = job.unit(str(j), unit)
        if row["min_bphi_over_B"] <= 0:
            job.state["stopped"] = "Bphi reversal"
            return


def trace(j):
    with np.load(LOG/f"trace{j}.npz") as z:
        return z["data"]


def scales():
    return read(LOG/"tube.json")["rows"]["0"]


# Adapted from T-370 fld. gp[11:] holds the periodic moving-frame spline.
bw, dbw, vec8d = o.bw, o.dbw, o.vec8d
vec6d = wp.types.vector(length=6, dtype=F)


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
    ph = wp.atan2(Y, X)+per*F(0.5)
    ph = ph-per*wp.floor(ph/per)
    v = ph/gp[4]
    nR = int(gp[5])
    nZ = int(gp[6])
    j = wp.clamp(int(wp.floor(v)), 0, int(gp[7])-1)
    tv = v-F(j)
    wv = bw(tv)
    dv = dbw(tv)
    # Interpolate the two centre coordinates and four entries of A.
    fr = vec6d(zero)
    fd = vec6d(zero)
    for a in range(4):
        for b in range(6):
            val = gp[11+6*(j+a)+b]
            fr[b] = fr[b]+wv[a]*val
            if grad == 1:
                fd[b] = fd[b]+dv[a]*val
    dr = R-fr[0]
    dz = Zc-fr[1]
    u = (fr[2]*dr+fr[3]*dz-gp[0])/gp[1]
    w = (fr[4]*dr+fr[5]*dz-gp[2])/gp[3]
    i = int(wp.floor(u))
    k = int(wp.floor(w))
    if i < 1 or i > nR-3 or k < 1 or k > nZ-3:
        return vec8d(zero, zero, zero, F(-1.0), zero, zero, zero, F(1.0e9))
    tu = u-wp.float64(i)
    tw = w-wp.float64(k)
    wu = bw(tu)
    ww = bw(tw)
    du = dbw(tu)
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
    gu = gR/gp[1]
    gw = gZ/gp[3]
    gR = gu*fr[2]+gw*fr[4]
    gZ = gu*fr[3]+gw*fr[5]
    gP = (gP + gu*(fd[2]*dr+fd[3]*dz) + gw*(fd[4]*dr+fd[5]*dz)
          - gR*fd[0]-gZ*fd[1])/(gp[4]*R)
    sc = kB/L
    return vec8d(kB*(BR*cs-Bp*sn), kB*(BR*sn+Bp*cs), kB*BZ, kB*Bm, sc*(gR*cs-gP*sn), sc*(gR*sn+gP*cs), sc*gZ, S)


@wp.kernel(enable_backward=False)
def interpolate(c: wp.array2d(dtype=F), gp: wp.array(dtype=F), X: wp.array(dtype=wp.vec3d),
                values: wp.array(dtype=vec8d)):
    i = wp.tid()
    x = X[i]
    values[i] = fld(c, gp, x[0], x[1], x[2], 1)


@wp.kernel(enable_backward=False)
def sample(src: wp.array2d(dtype=V), pos: wp.array(dtype=wp.vec3d), out: wp.array(dtype=wp.vec3d)):
    i = wp.tid()
    p = pos[i]
    d = w.rhs(src, V(p[0], p[1], p[2], F(0.0)))
    out[i] = wp.vec3d(d[0], d[1], d[2])/d[3]


def direct(src, X):
    p = wp.array(np.ascontiguousarray(X), dtype=wp.vec3d, device="cpu")
    out = wp.empty(len(X), dtype=wp.vec3d, device="cpu")
    wp.launch(sample, len(X), inputs=[src, p, out], device="cpu")
    return out.numpy().copy()


def periodic(coef):
    a = spline_filter1d(coef, axis=0, mode="grid-wrap")
    return np.concatenate((a[-1:], a, a[:2]))


def prepare(grid, frame, x0, hx, z0, hz, L, kB, angular=True):
    n, nx, nz, channels = grid.shape
    for d in (1, 2):
        spline_filter1d(grid, axis=d, mode="mirror", output=grid)
    gp = np.r_[x0, hx, z0, hz, PI/n, nx, nz, n, L, kB, PI, periodic(frame).ravel()]
    return periodic(grid) if angular else grid, gp


class Device:
    def __init__(self, coef, gp, dev="cpu"):
        self.dev = dev
        self.c = wp.array(coef.reshape(-1, 5), dtype=F, device=dev)
        self.g = wp.array(gp, dtype=F, device=dev)

    def __call__(self, X):
        p = wp.array(np.ascontiguousarray(X), dtype=wp.vec3d, device=self.dev)
        out = wp.empty(len(X), dtype=vec8d, device=self.dev)
        wp.launch(interpolate, len(X), inputs=[self.c, self.g, p, out], device=self.dev)
        return out.numpy().copy()


def frames(axis, edge):
    """Symmetric whitening using exact polygon area moments about the axis."""
    p = edge-axis[:, None, :]
    q = np.roll(p, 1, axis=1)
    area = p[..., 0]*q[..., 1]-p[..., 1]*q[..., 0]
    wt = area/area.sum(axis=1)[:, None]
    cov = sum(np.einsum("ni,nij,nik->njk", wt, v, v) for v in (p, q, p+q))/3
    vals, U = np.linalg.eigh(cov)
    A = (U/np.sqrt(vals)[:, None, :])@U.transpose(0, 2, 1)
    return np.column_stack([axis, A.reshape(-1, 4)])


def frame_at(frame, phi):
    spline = CubicSpline(np.linspace(-PI/2, PI/2, len(frame)+1),
                         np.vstack([frame, frame[0]]), bc_type="periodic")
    return spline(phi)


def to_uv(fr, rz):
    return np.einsum("...ij,...j->...i", fr[..., 2:].reshape(fr.shape[:-1]+(2, 2)), rz-fr[..., :2])


def xyz(fr, uv, phi):
    mat = np.linalg.inv(fr[..., 2:].reshape(fr.shape[:-1]+(2, 2)))
    rz = fr[..., :2]+np.einsum("...ij,...j->...i", mat, uv)
    return lm.fa.cart(rz[..., 0], phi, rz[..., 1])


def geometry():
    axis = trace(0)[:-1, 0, :2]
    edge = trace(18)[:-1, :, :2]
    p = edge-axis[:, None, :]
    q = np.roll(p, 1, axis=1)
    area = p[..., 0]*q[..., 1]-p[..., 1]*q[..., 0]
    centre = axis+np.einsum("ij,ijk->ik", area/area.sum(axis=1)[:, None], p+q)/3
    fr = frames(centre, edge)
    uv = to_uv(fr[:, None, :], edge)
    norm = np.linalg.norm(uv, axis=-1)
    _, _, L, coils = model()
    fil = coils(2048).x.T
    f = frame_at(fr, np.arctan2(fil[:, 1], fil[:, 0]))
    wire_uv = to_uv(f, np.column_stack([np.hypot(*fil[:, :2].T), fil[:, 2]]))
    nmin, nmax = float(norm.min()), float(norm.max())
    wire = float(np.min(np.linalg.norm(wire_uv, axis=-1)))
    # Compare each filament to its own section. The smallest wire radius
    # need not occur in the section or direction of the largest tube radius.
    phi = np.arctan2(fil[:, 1], fil[:, 0])
    k = np.mod(np.rint((phi+PI/2)/DTH).astype(int), 2048)
    diff = np.linalg.norm(wire_uv[:, None]-uv[k], axis=2)
    edge3 = surface_xyz(18, L)
    d3 = cKDTree(edge3).query(fil*L)[0]
    nearest = int(np.argmin(diff.min(axis=1)))
    say(dict(inner=nmin, outer=nmax, nearest_wire=wire, L=L, spatial_min_m=float(d3.min()),
             section_gap=float(diff.min()), where=k[nearest], at_wire=wire_uv[nearest], axis_offset=float(
                 np.linalg.norm(to_uv(fr, axis), axis=1).max())))
    h = min(.04, 2*nmin/41)
    radius = min(wire-.10, nmax+.45)
    if radius < nmax+4*h:
        raise ValueError("insufficient radial interpolation support")
    width = int(np.ceil(radius/h))
    store(LOG/"frame.npz", frame=fr)
    return dict(min_edge=nmin, max_edge=nmax, min_wire=wire, radius=radius, h=h, width=width,
                narrow_cells=2*nmin/h, padding=(radius-nmax)/h)


def flux_label(q, radii, labels):
    """Interpolate sqrt(flux) on each ray, including the axis knot."""
    if np.any(np.diff(radii, axis=0) <= 0):
        raise ValueError("crossing contours in the map")
    r = np.hypot(*q.T)
    k = np.minimum(np.sum(radii <= r, axis=0)-1, len(labels)-2)
    j = np.arange(len(q))
    t = (r-radii[k, j])/(radii[k+1, j]-radii[k, j])
    return ((1-t)*np.sqrt(labels[k])+t*np.sqrt(labels[k+1]))**2


def flux_on_mesh(uv, edge_uv, labels):
    theta = np.arctan2(uv[:, 1], uv[:, 0])
    radii = np.zeros((len(labels), len(uv)))
    for i, contour in enumerate(edge_uv, 1):
        angle = np.arctan2(contour[:, 1], contour[:, 0])
        order = np.argsort(angle)
        rad = np.hypot(*contour.T)[order]
        ang = angle[order]
        cs = CubicSpline(np.r_[ang, ang[0]+2*PI], np.r_[rad, rad[0]], bc_type="periodic")
        radii[i] = cs(theta)
    return flux_label(uv, radii, labels)


class Sampler:
    def __init__(self, geo):
        self.geo = geo
        self.frame = np.load(LOG/"frame.npz")["frame"]
        self.axis = trace(0)[:-1, 0, :2]
        r, field, self.L, coils = model()
        self.src = w.Map(field).src
        self.ref = w.Map(coils(128)).src
        self.kB = scales()["kB"]
        self.labels = np.array([r["full"]["lines"][j]["s"] for j in (0, *FIT)])
        self.contours = np.stack([trace(j)[:-1, :, :2] for j in FIT], axis=1)

    def plane(self, i, uv, flux=True):
        phi = i*DTH-PI/2
        fr = self.frame[i]
        # Radial constant continuation at the mask. No direct evaluations beyond it.
        r = np.linalg.norm(uv, axis=1)
        bounded = uv/np.maximum(1., r/self.geo["radius"])[:, None]
        X = xyz(fr, bounded, phi)
        B = lm.fa.to_cyl(direct(self.src, X), phi)
        offset = to_uv(fr, self.axis[i])
        s = flux_on_mesh(uv-offset, to_uv(fr, self.contours[i])-offset, self.labels) if flux else np.zeros(len(uv))
        return np.column_stack([B, np.linalg.norm(B, axis=1), s])

    def group(self, idx, uv, job, path, flux=True):
        size = int(np.sqrt(len(uv)))
        block = np.empty((len(idx), size, size, 5))
        for j, i in enumerate(idx):
            job.check()
            block[j] = self.plane(i, uv, flux).reshape(size, size, 5)
        store(path, idx=idx, block=block)
        inside = block[block[..., 4] <= 1]
        return dict(points=len(idx)*len(uv), min_Bphi=float(inside[:, 1].min()) if len(inside) else None,
                    max_abs_B=float(block[..., 3].max()))

    def references(self):
        rng = np.random.default_rng(39700)
        # Random angles and area fractions, bounded by the directly traced edge.
        phi = rng.uniform(-PI/2, PI/2, 2048)
        edge = trace(18)[..., :2]
        # Dense traces have their own field-line label through the seam.
        idx = np.arange(2048)
        ff = (phi+PI/2)/DTH
        k, l = np.floor(ff).astype(int), rng.integers(0, 64, len(phi))
        rz = edge[k, l]+(ff-k)[:, None]*(edge[k+1, l]-edge[k, l])
        fr = frame_at(self.frame, phi)
        t = np.sqrt(rng.random(len(phi)))
        t[::8] = .999
        X = xyz(fr, to_uv(fr, rz)*t[:, None], phi)
        return self.reference(X)

    def reference(self, X):
        def b(x):
            return direct(self.ref, x)*self.kB
        h = 1.e-5
        grad = [(np.linalg.norm(b(X+d), axis=1)-np.linalg.norm(b(X-d), axis=1))/(2*h*self.L)
                for d in h*np.eye(3)]
        return X*self.L, b(X), np.stack(grad, axis=1)


def mesh(width, h, centre=(0., 0.)):
    u = np.arange(-width, width+1)*h
    return np.stack(np.meshgrid(u, u, indexing="ij"), axis=-1).reshape(-1, 2)+centre


def errors(values, B, grad):
    ve = np.linalg.norm(values[:, :3]-B, axis=1)/np.linalg.norm(B, axis=1)
    ge = np.linalg.norm(values[:, 4:7]-grad)/np.linalg.norm(grad)
    return dict(field_max_rel=float(ve.max()), field_rms_rel=float(np.sqrt(np.mean(ve**2))),
                grad_rms_rel=float(ge), passed=bool(ve.max() < 1.e-4 and ge < .005))


def surface_xyz(j, L):
    data = trace(j)
    return L*lm.fa.cart(data[..., 0], np.linspace(-PI/2, PI/2, len(data))[:, None], data[..., 1])


def validate_map(D, sm, refs, previous):
    X, B, grad = refs
    values = D(X)
    err = errors(values, B, grad)
    r = candidate()
    delta = {}
    bm, ref = [], []
    for j in (0, *CHECK):
        vals = D(surface_xyz(j, sm.L))
        delta[str(j)] = float(np.abs(vals[:, 7]-r["full"]["lines"][j]["s"]).max())
        bm.extend([vals[:, 3].min(), vals[:, 3].max()])
        field = trace(j)[..., 3]*sm.kB
        ref.extend([field.min(), field.max()])
    bm, ref = np.asarray(bm), np.asarray(ref)
    dref = float(np.max(abs(bm/ref-1)))
    change = None if not previous else float(np.max(abs(bm/np.asarray(previous["extrema_T"])-1)))
    err.update(extrema_T=bm.tolist(), direct_T=ref.tolist(), extrema_direct_rel=dref,
               extrema_change_rel=change, max_ds=delta,
               min_Bphi_ref_T=float(((X[:, 0]*B[:, 1]-X[:, 1]*B[:, 0])/np.hypot(*X[:, :2].T)).min()))
    err["passed"] = bool(err["passed"] and max(delta.values()) <= .025 and err["min_Bphi_ref_T"] > 0
                         and dref < .001 and change is not None and change < .001)
    return err


LEVELS = (256, 512, 1024, 2048)
PATCHES = ((0., 0.), (.8, .1), (-.15, -.81))


def batches(n, patch=False):
    idx = np.arange(0, 2048, 2048//n)
    if not patch and n > LEVELS[0]:
        idx = idx[1::2]
    for start in range(0, len(idx), 32):
        yield idx[start:start+32]


def map_keys():
    yield "geometry"
    for n in LEVELS:
        for j, _ in enumerate(batches(n)):
            yield f"fill{n}_{j}"
        yield str(n)
    for i in range(len(PATCHES)):
        for j, _ in enumerate(batches(LEVELS[-1], True)):
            yield f"p{i}_{j}"
        yield f"patch{i}"


def assemble(sm, files, uv, h, n):
    k = int(np.sqrt(len(uv)))
    grid = np.empty((n, k, k, 5))
    found = np.zeros(n, bool)
    for path in files:
        with np.load(path) as z:
            index = z["idx"]//(2048//n)
            grid[index] = z["block"]
            found[index] = True
    assert found.all()
    return prepare(grid, sm.frame[::2048//n], uv[0, 0], h, uv[0, 1], h, sm.L, sm.kB)


def refine_patch(job, sm, main, n, i, centre):
    h = sm.geo["h"]/2
    uv = mesh(15, h, centre)
    files = []
    for j, idx in enumerate(batches(n, True)):
        key = f"p{i}_{j}"
        path = LOG/(key+".npz")
        job.unit(key, lambda: sm.group(idx, uv, job, path, False))
        files.append(path)

    def score():
        D = Device(*assemble(sm, files, uv, h, n))
        rng = np.random.default_rng(39710+i)
        phi = rng.uniform(-PI/2, PI/2, 512)
        q = centre+rng.uniform(-4*h, 4*h, (len(phi), 2))
        X, B, grad = sm.reference(xyz(frame_at(sm.frame, phi), q, phi))
        a, b = main(X), D(X)
        first = errors(a, B, grad)
        second = errors(b, B, grad)
        delta = errors(a, b[:, :3], b[:, 4:7])
        ext = np.array([np.min(a[:, 3]), np.max(a[:, 3])])/np.array([np.min(b[:, 3]), np.max(b[:, 3])])
        return dict(centre=centre, coarse=first, fine=second, change=delta, extrema_change=float(max(abs(ext-1))),
                    passed=bool(first["passed"] and second["passed"] and delta["passed"] and max(abs(ext-1)) < .001))

    return job.unit(f"patch{i}", score)


def field_map(job):
    tube = read(LOG/"tube.json")
    if "stopped" in tube or len(tube["rows"]) != len(SURFS):
        raise ValueError("incomplete direct sections")
    geo = job.unit("geometry", geometry)
    sm = Sampler(geo)
    refs = sm.references()
    uv = mesh(geo["width"], geo["h"])
    files, previous = [], None
    for n in LEVELS:
        for j, idx in enumerate(batches(n)):
            key = f"fill{n}_{j}"
            path = LOG/(key+".npz")
            row = job.unit(key, lambda: sm.group(idx, uv, job, path))
            if row["min_Bphi"] <= 0.:
                job.state["stopped"] = "sign reversal inside the tube"
                return
            files.append(path)
        coef, gp = assemble(sm, files, uv, geo["h"], n)
        D = Device(coef, gp)
        result = job.unit(str(n), lambda: validate_map(D, sm, refs, previous))
        say(f"map n={n} at {job.used():.2f} s: {result}")
        if result["passed"]:
            break
        previous = result
        del D, coef
    else:
        job.state["stopped"] = "map not resolved"
        return
    passed = True
    for i, centre in enumerate(PATCHES):
        patch = refine_patch(job, sm, D, n, i, centre)
        say(f"patch {i} at {job.used():.2f} s: {patch}")
        passed &= patch["passed"]
    if passed:
        store(LOG/"map.npz", coef=coef, gp=gp)
        job.state.update(passed=True, planes=n, shape=list(coef.shape))
    else:
        job.state["stopped"] = "transverse resolution"


def audit(job):
    """An explicit distance witness from the field-map mask, no wall model."""
    sc = scales()
    L = sc["L"]
    r, _, _, coils = model()
    with np.load(LOG/"map.npz") as z:
        D = Device(z["coef"], z["gp"])

    def witness(j):
        X = surface_xyz(j, L)
        tree = cKDTree(X)
        row = dict(section_s=r["full"]["lines"][j]["s"], by_n={})
        for n in (1024, 2048, 4096):
            job.check()
            wire = coils(n).x.T*L
            d, idx = tree.query(wire)
            k = int(np.argmin(d))
            row["by_n"][str(n)] = float(d[k])
        i = int(idx[k])
        row.update(wire_index=k//n, sample=k % n, plane=i//64, label=i % 64, X_m=X[i].tolist(),
                   wire_m=wire[k].tolist(), map_s=float(D(X[i:i+1])[0, 7]), distance_m=float(d[k]))
        say(row)
        return row

    for j in (16, 17, 18):
        job.unit(str(j), lambda: witness(j))
    job.checkpoint()
    m = read(LOG/"map.json")
    tube = read(LOG/"tube.json")
    doc = dict(candidate="T-391 trial 303", size=1.5, alpha_MeV=3.52, speed_m_s=SPEED, rigidity_Tm=RHO,
               scales=sc, map_pass=m["passed"], planes=m["planes"], map_shape=m["shape"],
               geometry=m["rows"]["geometry"], min_Bphi_over_B=min(
                   v["min_bphi_over_B"] for v in tube["rows"].values()),
               min_Bphi_T=sc["kB"]*min(v["min_Bphi"] for k, v in m["rows"].items() if k.startswith("fill")),
               levels={k: v for k, v in m["rows"].items() if k.isnumeric() or k.startswith("patch")},
               distance_witness=job.rows, cpu_map_s=11.1875+tube["seconds"]+m["seconds"]+job.used())
    save(OUT, doc)


# T-370 gc_step, gc_run and Boris pushes adapted for the remapped field.
# Retain T-370's half-step retry, add first-hit details and per-step Boris energy.
bsum = o.bsum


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


@wp.kernel(enable_backward=False)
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
            out[i, 8] = x[0]
            out[i, 9] = x[1]
            out[i, 10] = x[2]
            out[i, 11] = u
            out[i, 12] = B
            out[i, 13] = E/E0
            out[i, 14] = r[7]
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


@wp.kernel(enable_backward=False)
def fo_run(st: wp.array2d(dtype=wp.float64), xs: wp.array(dtype=wp.vec3d), ss: wp.array(dtype=wp.vec3d),
           rec: wp.array3d(dtype=wp.float64), ev: wp.array2d(dtype=F), h: wp.float64, rho0: wp.float64, n: int, every: int, k0: int):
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
        ev[i, 4] = wp.max(ev[i, 4], wp.abs(wp.dot(v, v)-one))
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


@wp.kernel(enable_backward=False)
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
        ev[i, 4] = wp.max(ev[i, 4], wp.abs(wp.dot(v, v)-one))
        x = x+h*v
        f = fld(c, gp, x[0], x[1], x[2], 0)
        rq = kk % every == 0
        cq = kk % chk == 0
        if f[3] <= zero:
            status[i] = 3
            break
        if rq or cq:
            Bx = wp.vec3d(f[0], f[1], f[2])
            X = x-rho0*wp.cross(Bx, v)/wp.dot(Bx, Bx)
            fX = fld(c, gp, X[0], X[1], X[2], 0)
            if fX[3] < zero:
                status[i] = 3
                break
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


def birth_positions(D, rng, count, u=None):
    """Rejection sample in dphi d²uv with the physical volume Jacobian and n².

    A full toroidal domain is used. Bound R/det(A) using the frame and
    headroom outside the edge. Check the bound on each proposal batch.
    """
    frame = np.load(LOG/"frame.npz")["frame"]
    L = scales()["L"]
    mat = frame[:, 2:].reshape(-1, 2, 2)
    edge = read(LOG/"map.json")["rows"]["geometry"]["max_edge"]
    bound = edge+.06
    maxw = 1.1*np.max((frame[:, 0]+bound*np.linalg.norm(np.linalg.inv(mat)[:, 0], axis=1))/np.linalg.det(mat))
    accepted = []
    while len(accepted) < count:
        phi = rng.uniform(-PI, PI, 8192)
        fr = frame_at(frame, phi)
        r = bound*np.sqrt(rng.random(len(phi)))
        angle = rng.uniform(0., 2*PI, len(phi))
        uv = np.column_stack([r*np.cos(angle), r*np.sin(angle)])
        X = xyz(fr, uv, phi)*L
        f = D(X)
        b, s = f[:, 3], f[:, 7]
        weight = np.hypot(*X[:, :2].T)/(L*np.linalg.det(fr[:, 2:].reshape(-1, 2, 2)))
        if np.any(weight > maxw) or np.any(b <= 0.) or np.any((s < 1) & (r >= bound-.02)):
            raise ArithmeticError("invalid rejection envelope")
        keep = (s < 1) & (rng.random(len(phi))*maxw < weight*(1-s**2)**2)
        for i in np.flatnonzero(keep):
            if u is None or b[i]*u[len(accepted)] <= 25:
                accepted.append((*X[i], b[i], s[i]))
                if len(accepted) == count:
                    break
    return np.array(accepted)


def births(D, seed, count, paired, band=False):
    rng = np.random.default_rng(seed)
    n = count//2 if paired else count
    u = .9+.4*(np.arange(n)+rng.random(n))/n if band else None
    data = birth_positions(D, rng, n, u)
    pitch = np.sqrt(1.-data[:, 3]*u/25) if band else rng.random(n)
    if paired:
        data = np.repeat(data, 2, axis=0)
        pitch = np.repeat(pitch, 2)*np.tile([1., -1.], n)
    else:
        pitch *= rng.choice([-1., 1.], n)
    return np.column_stack([data, pitch, rng.uniform(0., 2*PI, len(pitch))])


def gc_births(data):
    return o.gc_state(data[:, :3], data[:, 5], data[:, 3])


def fo_births(data, xs, ss, phase=0.):
    X = data[:, :3]
    rows = o.fo_init(X, data[:, 5], xs, ss, 1, data[:, 6]+phase)
    rows[:, :3] = X+(rows[:, :3]-X)*(RHO/o.RHO0)
    return rows


def scaled_coils():
    _, field, L, _ = model()
    return np.ascontiguousarray(field.x.T*L), np.ascontiguousarray(field.s.T*(L*L*scales()["kB"]))


# One group per time slice, all paths advanced together, immutable checkpoint
# every group. An interrupted group alone is replayed. Times exclude queueing.
DEV = "cuda:0"
EVERY = 184
STEPS = (.15, .075)
HORIZONS = (50, 100, 300, 600)


def arrays(*xs, dtype=F):
    return tuple(wp.array(x, dtype=dtype, device=DEV) for x in xs)


def load_map():
    if not read(LOG/"map.json").get("passed"):
        raise ValueError("field map not passed")
    with np.load(LOG/"map.npz") as z:
        return Device(z["coef"], z["gp"], DEV)


def span(kind):
    length = scales()["circuit"]
    if kind in ("direct", "grid"):
        n = int(np.ceil(2*length/HF/EVERY))*EVERY
        return n, 2*length/n
    if kind in ("phase", "shift"):
        n = int(np.ceil(SPEED*.001/HF/o.FO_CHK))*o.FO_CHK
        return n, SPEED*.001/n
    h = dict(matched=.15, coarse=.15, fine=.075)[kind]
    return int(np.ceil((SPEED*.001 if kind == "matched" else length*600)/h)), h


class Batch:
    def __init__(self, kind, D, starts, h, end, wire=None, saved=None):
        self.kind, self.D, self.h, self.end = kind, D, h, end
        self.gc = kind in ("matched", "coarse", "fine", "analytic")
        self.record = kind in ("direct", "grid")
        self.n = len(starts)
        if saved:
            self.k = int(saved["k"])
            self.st, self.ev, self.rec = arrays(saved["st"], saved["ev"], saved["rec"])
            self.q, = arrays(saved["q"], dtype=int)
        else:
            self.k = 0
            self.st, = arrays(starts)
            self.ev = wp.zeros((self.n, 15 if self.gc else 5), dtype=F, device=DEV)
            size = (self.n, end//EVERY, 5) if self.record else (1, 1, 5)
            self.rec = wp.full(size, np.nan, dtype=F, device=DEV)
            self.q = wp.zeros(self.n, dtype=int, device=DEV)
        if kind == "direct":
            self.xs, self.ss = arrays(*wire, dtype=wp.vec3d)

    def run(self, count):
        h, k, end = self.h, self.k, self.end
        D = self.D
        if self.gc:
            kernel = gc_run
            args = [self.st, D.c, D.g, self.ev, self.q, self.rec, h, RHO, o.TOL, o.MAXIT,
                    (end-.5)*h, count, 0, o.S_HI, o.S_LO, o.S_NOM]
        elif self.kind == "direct":
            kernel = fo_run
            args = [self.st, self.xs, self.ss, self.rec, self.ev, h, RHO, count, EVERY, k]
        else:
            kernel = fog_run
            args = [self.st, D.c, D.g, self.rec, self.ev, self.q, h, RHO, count, EVERY if self.record else end+1,
                    o.FO_CHK, k, end, o.S_LO, o.S_NOM, o.S_HI]
        wp.launch(kernel, dim=self.n, inputs=args, device=DEV, block_dim=32)
        wp.synchronize_device(DEV)
        self.k += count

    def results(self):
        q, ev, st = self.q.numpy(), self.ev.numpy(), self.st.numpy()
        if self.gc:
            de = ev[:, 2]
        else:
            de = ev[:, 4]
        failed = (q == 3) | (~np.isfinite(st).all(axis=1)) | (~np.isfinite(ev).all(axis=1))
        return dict(steps=self.k, failures=int(failed.sum()), max_dE=float(de.max()),
                    losses_hi=int((q == 1).sum()), max_iter=int(ev[:, 4].max()) if self.gc else 0,
                    retries=int(ev[:, 5].sum()) if self.gc else 0,
                    passed=bool(not failed.any() and de.max() < 1.e-8))

    def dump(self, path):
        store(path, st=self.st.numpy(), ev=self.ev.numpy(), q=self.q.numpy(), rec=self.rec.numpy(), k=self.k)


def synthetic(kind):
    grid = np.zeros((8, 121, 81, 5))
    frame = np.tile([0., 0., 1., 0., 0., 1.], (8, 1))
    if kind == "uniform":
        grid[..., 2:4] = 5.
    else:
        grid[..., 1] = grid[..., 3] = 27.5/(4.2+.02*np.arange(121))[None, :, None]
    return Device(*prepare(grid, frame, 4.2, .02, -2., .05, 1., 1.), DEV)


def analytic():
    X = np.array([[5.5, 0., 0.], [5.6, .1, -.2]])
    xi = np.array([.6, -.3])
    uniform = Batch("analytic", synthetic("uniform"), o.gc_state(X, xi, np.full(2, 5.)), .01, 100)
    uniform.run(100)
    u = uniform.results()
    u["max_dev_m"] = float(np.abs(uniform.st.numpy()[:, :3]-X-np.outer(xi, [0, 0, 1])).max())
    u["passed"] &= u["max_dev_m"] < 1.e-11 and u["max_dE"] < 1.e-12
    D = synthetic("wire")
    R = np.array([5.5, 5.2])
    X = np.stack([R, np.zeros(2), np.zeros(2)], axis=1)
    xi, B = np.array([.5, -.8]), 27.5/R
    st = o.gc_state(X, xi, B)
    z = 90*RHO*(xi**2+st[:, 4]*B)/(B*R)
    details = []
    for n in (300, 600):
        batch = Batch("analytic", D, st, 90./n, n)
        batch.run(n)
        row = batch.results()
        y = batch.st.numpy()
        row.update(radius_dev_m=float(np.max(abs(np.hypot(*y[:, :2].T)-R))),
                   drift_rel=float(np.max(abs(y[:, 2]/z-1))), z_m=y[:, 2].tolist(), exact=z.tolist())
        row["passed"] &= row["radius_dev_m"] < 1.e-6 and row["drift_rel"] < .001 and row["max_dE"] < 1.e-10
        details.append(row)
    ratio = details[0]["drift_rel"]/details[1]["drift_rel"]
    return dict(uniform=u, wire=details, order_ratio=ratio,
                passed=u["passed"] and all(d["passed"] for d in details) and 3. < ratio < 5.)


KINDS = ("direct", "grid", "phase", "matched", "coarse", "fine")


def initialise(kind, data, wire):
    if kind in ("coarse", "fine", "matched"):
        return gc_births(data)
    return fo_births(data, *wire, PI if kind == "shift" else 0.)


def timing(kind, D, data, wire, job):
    end, h = span(kind)
    if kind in ("coarse", "fine"):
        # Only control births in the rate probe. Permute duplicates across warps.
        data = np.random.default_rng(39704).permutation(np.tile(data, (9, 1)), axis=0)
    rows = initialise(kind, data, wire)
    warm = Batch(kind, D, rows, h, 2000, wire=wire)
    warm.run(32)
    batch = Batch(kind, D, rows, h, 2000, wire=wire)
    wp.synchronize_device(DEV)
    tic = monotonic()
    piece = 100 if kind == "direct" else 400 if batch.gc else 2000
    while batch.k < 2000:
        job.check()
        batch.run(piece)
    elapsed = monotonic()-tic
    row = batch.results()
    row.update(seconds=elapsed, steps_per_s=2000/elapsed, projected_s=end*elapsed/2000,
               n_paths=len(rows), required_steps=end, h=h)
    say(f"probe {kind}: {row}")
    return row


def probe(job):
    check = job.unit("analytic", analytic)
    say(f"controls: {check}")
    if not check["passed"]:
        job.state["stopped"] = "analytic controls"
        return
    D = load_map()
    data = births(D, 39701, 256, False)
    wire = scaled_coils()
    store(LOG/"controls.npz", data=data, xs=wire[0], ss=wire[1])
    budget = {}
    for kind in KINDS:
        row = job.unit(kind, lambda: timing(kind, D, data, wire, job))
        if not row["passed"]:
            job.state["stopped"] = "probe path failure"
            return
        budget[kind] = row["projected_s"]
    budget["shift"] = budget["phase"]
    elapsed = GPU-job.cap+job.used()
    total = sum(budget.values())+elapsed
    job.state.update(rate_projection=budget, elapsed_s=elapsed, total_s=total, passed=bool(total <= GPU))
    if total > GPU:
        job.state["stopped"] = "forecast exceeds 75 GPU minutes"
    say(f"total {total/60:.2f} GPU min, already used {elapsed/60:.2f}, terms {budget}")


def groups(kind):
    n = span(kind)[0]
    step = {"direct": 4800, "grid": 300000, "phase": 500000, "shift": 500000,
            "matched": 20000, "coarse": 20000, "fine": 20000}[kind]
    return [(f"{kind}_{k}", min(n, k+step)) for k in range(0, n, step)]


def advance_group(job, kind, D, data, wire=None):
    all_groups = groups(kind)
    end, h = span(kind)
    done = sum(key in job.rows for key, _ in all_groups)
    restore = LOG/(kind+".npz")
    if done == len(all_groups):
        return job.rows[all_groups[-1][0]]
    initial = initialise(kind, data, wire)
    with np.load(restore) if restore.exists() else nullcontext() as saved:
        batch = Batch(kind, D, initial, h, end, wire=wire, saved=saved)
    sample = read(LOG/"probe.json")["rows"]["phase" if kind == "shift" else kind]
    rate = sample["steps_per_s"]
    chunk = max(1, int(.45*rate))
    for key, target in all_groups[done:]:
        def unit():
            nonlocal chunk
            t0 = monotonic()
            while batch.k < target:
                job.check()
                n = min(chunk, target-batch.k)
                tic = monotonic()
                batch.run(n)
                chunk = max(1, min(chunk*2, int(n*.65/max(monotonic()-tic, .001))))
            row = batch.results()
            batch.dump(restore)
            row["elapsed_s"] = monotonic()-t0
            say(f"{kind} {batch.k}/{end}, {job.used():.2f}s, dE {row['max_dE']:.3g}, "
                f"{row['failures']} failed, {row['losses_hi']} outer exits")
            return row
        row = job.unit(key, unit)
        if not row["passed"]:
            job.state["stopped"] = "orbit failure or energy drift"
            return row
    return row


def field_score(D):
    with np.load(LOG/"direct.npz") as a, np.load(LOG/"grid.npz") as b:
        x, y = a["rec"][..., :3], b["rec"][..., :3]
    sd = D(x.reshape(-1, 3))[:, 7].reshape(x.shape[:-1])
    sg = D(y.reshape(-1, 3))[:, 7].reshape(y.shape[:-1])
    both = (sd < 1.) & (sg < 1.) & np.isfinite(y).all(axis=-1)
    diff = abs(np.sqrt(np.maximum(sd, 0.))-np.sqrt(np.maximum(sg, 0.)))
    per = np.max(np.where(both, diff, 0.), axis=1)
    per3 = np.max(np.where(both, np.linalg.norm(x-y, axis=-1), 0.), axis=1)
    valid = int(np.count_nonzero(both.any(axis=1)))
    p90 = float(np.percentile(per, 90))
    return dict(paths=len(per), with_comparison=valid, median_over_a=float(np.median(per)), p90_over_a=p90,
                max_over_a=float(np.max(per)), p90_3d_m=float(np.percentile(per3, 90)),
                max_3d_m=float(np.max(per3)), snapshots=x.shape[1], spacing_m=span("grid")[1]*EVERY,
                passed=bool(valid == len(per) and p90 < .01))


def compare(a, b):
    n = len(a)
    only_a, only_b = int((a & ~b).sum()), int((~a & b).sum())
    lo, hi = o.paired_diff_ci(only_a, only_b, n)
    diff = (only_a-only_b)/n
    return dict(n=n, lost_a=int(a.sum()), lost_b=int(b.sum()), only_a=only_a, only_b=only_b,
                both=int((a & b).sum()), overlap=o.jaccard(a, b), delta=diff, paired95=[float(lo), float(hi)],
                passed=bool(abs(diff) <= .03 and lo > -.06 and hi < .06))


def model_score():
    with np.load(LOG/"phase.npz") as a, np.load(LOG/"shift.npz") as b, np.load(LOG/"matched.npz") as c:
        fo, shifted, gc = a["ev"][:, 1] > 0, b["ev"][:, 1] > 0, c["ev"][:, 7] > 0
    result = compare(fo, gc)
    return dict(full_vs_gc=result, full_vs_shift=compare(fo, shifted), shift_vs_gc=compare(shifted, gc),
                passed=result["passed"])


FIELDS = ("direct", "grid")
MATCH = ("phase", "shift", "matched")
MAIN = ("coarse", "fine")


def run_gates(job):
    if not read(LOG/"probe.json").get("passed"):
        raise ValueError("rate or analytical gate")
    D = load_map()
    with np.load(LOG/"controls.npz") as z:
        data, wire = z["data"], (z["xs"], z["ss"])
    for kinds, key, score in ((FIELDS, "field", lambda: field_score(D)), (MATCH, "model", model_score)):
        for kind in kinds:
            if not advance_group(job, kind, D, data, wire)["passed"]:
                return
        row = job.unit(key, score)
        say(f"{key}: {row}")
        if not row["passed"]:
            job.state["stopped"] = key+" gate"
            return
    job.state["passed"] = True


def paired_estimate(x):
    y = np.asarray(x, float).reshape(-1, 2).mean(axis=1)
    return dict(mean=float(y.mean()), se=float(y.std(ddof=1)/np.sqrt(len(y))))


def step_score(a, b, length):
    result = {}
    for t in HORIZONS:
        row, alive, edge = {}, [], []
        for k, ev in zip(MAIN, (a, b)):
            times = ev[:, [6, 7, 0]]
            mask = (times == 0) | (times > t*length)
            surv = mask.mean(axis=0)
            alive.append(mask[:, 1].astype(float))
            edge.append(float(surv[2]-surv[0]))
            row[k] = dict(**paired_estimate(mask[:, 1]), counts=mask.sum(axis=0).tolist(),
                          edge_span=edge[-1], losses=int((~mask[:, 1]).sum()))
        paired = paired_estimate(alive[1]-alive[0])
        limit = .01+2*paired["se"]
        row.update(fine_minus_coarse=paired, limit=limit, step_pass=abs(paired["mean"]) < limit,
                   edge_pass=bool(min(edge) >= 0 and max(edge) < .02))
        result[str(t)] = row
    return result


def summary(x):
    if not len(x):
        return None
    return dict(zip(("min", "p10", "median", "p90", "max"), np.percentile(x, [0, 10, 50, 90, 100]).tolist()))


def loss_score(data, ev, length, L):
    lost = (ev[:, 7] > 0) & (ev[:, 7] <= 600*length)
    impact = ev[lost]
    x, y, z = impact[:, 8:11].T/L
    pitch = impact[:, 11]
    u = (1.-pitch**2)*25/impact[:, 12]
    ub = (1.-data[:, 5]**2)*25/data[:, 3]
    bends = np.abs(x) > lm.LS/2
    # Nominal straight/bend boundary in scaled coordinates. Phi and Cartesian
    # hits are retained in the per-path table even at displaced joins.
    return dict(count=int(lost.sum()), loss_u=summary(u), birth_u_lost=summary(ub[lost]),
                pitch=summary(pitch), energy_MeV=summary(3.52*impact[:, 13]),
                path_circuits=summary(impact[:, 7]/length),
                u_below_1=int((u < 1.).sum()), near_1=int((np.abs(u-1.) < .1).sum()),
                positive_pitch=int((pitch > 0).sum()), right_bend=int((bends & (x > 0)).sum()),
                left_bend=int((bends & (x < 0)).sum()), upper_leg=int((~bends & (y >= 0)).sum()),
                lower_leg=int((~bends & (y < 0)).sum()), z_positive=int((z > 0).sum()),
                mean_energy_lost_MeV_per_birth=float(3.52*impact[:, 13].sum()/len(data)))


def production_score(data):
    sc = scales()
    length = sc["circuit"]
    rows, raw = {}, {}
    for k in MAIN:
        with np.load(LOG/(k+".npz")) as d:
            ev = d["ev"]
        raw[k] = ev
        rows[k] = loss_score(data[:2048], ev[:2048], length, sc["L"])
    primary = step_score(*(raw[k][:2048] for k in MAIN), length)
    band = []
    for i in range(8):
        idx = slice(2048+32*i, 2080+32*i)
        band.append(dict(u0=.9+i*.05, n=32, survival=step_score(*(raw[k][idx] for k in MAIN), length),
                         losses=loss_score(data[idx], raw["fine"][idx], length, sc["L"])))
    passed = all(row["step_pass"] and row["edge_pass"] for row in primary.values())
    fine = primary["600"]["fine"]["mean"]
    verdict = ("unresolved numerics" if not passed else "advance" if fine >= .9 else
               "open" if fine >= .8 else "live collision check required")
    return dict(survival=primary, losses=rows, strata=band, resolved=passed, verdict=verdict)


def production(job):
    if not read(LOG/"gates.json").get("passed"):
        raise ValueError("orbit controls required")
    # Operator checks the replication verdict and pins its exact file before launch.
    report = lm.ROOT/"findings/t396_well_replication.md"
    if not report.exists() or lm.digest(report.read_bytes()) != REPLICATION_PASS:
        raise ValueError("T-396 written pass not pinned")
    D = load_map()
    def draw():
        data = np.vstack([births(D, 39702, 2048, True), births(D, 39703, 256, True, True)])
        store(LOG/"births.npz", data=data)
        return dict(sha256=lm.digest(data.tobytes()), replication_sha256=REPLICATION_PASS)
    job.unit("draw", draw)
    data = np.load(LOG/"births.npz")["data"]
    for kind in MAIN:
        if not advance_group(job, kind, D, data)["passed"]:
            return
    row = job.unit("score", lambda: production_score(data))
    say(f"{row['verdict']}: {row['survival']['600']}")


REPLICATION_PASS = "370de5e9137239bdbfa51591f78234d855a1d5c4e37334a573249a6018a75c21"
WINDING = "e71f8a1d7998ea93fa821bb010f5884ce01b26ecfff4afd15405ea3eca5b4c1e"


def polygon_field(x, a, b, current):
    """Analytic finite straight wires, for the T-396 convention check only."""
    aa, bb = x[:, None, :]-a, x[:, None, :]-b
    r, s = np.linalg.norm(aa, axis=2), np.linalg.norm(bb, axis=2)
    ab = r*s
    factor = 1.e-7*current*(1/r+1/s)/(ab+np.sum(aa*bb, axis=2))
    return np.einsum("ij,ijk->ik", factor, np.cross(aa, bb))


def compare_wires(job):
    path = lm.ROOT/"findings/t396_trial303_filaments.csv"
    digest = lm.digest(path.read_bytes())
    if digest != WINDING:
        raise ValueError("unexpected reference coil file")
    rows = np.loadtxt(path, delimiter=",", skiprows=1)
    r = candidate()
    _, field, _, k, _, current = w.fit(r["P"])
    endpoints = field.x.T.reshape(56, 64, 3)*k
    start = endpoints.reshape(-1, 3)
    end = np.roll(endpoints, -1, axis=1).reshape(-1, 3)
    signed = np.repeat(current, 128)*k
    assert rows.shape == (3584, 8)
    assert np.array_equal(rows[:, 0], np.repeat(np.arange(56), 64))
    sc = scales()
    ratio = sc["L"]/k
    with np.load(LOG/"controls.npz") as z:
        X = z["data"][:, :3]/ratio
        node_diff = np.max(abs(z["xs"]-start*ratio))
        source_diff = np.max(abs(z["ss"]-field.s.T*(sc["L"]**2*sc["kB"])))
    polygon = np.concatenate([polygon_field(x, rows[:, 1:4], rows[:, 4:7], rows[:, 7]) for x in np.split(X, 16)])
    smooth = field(X/k)
    delta = np.linalg.norm(smooth-polygon, axis=1)/np.linalg.norm(smooth, axis=1)
    result = dict(sha256=digest, rows=len(rows), k=k, length_ratio=ratio, current_ratio=ratio*sc["kB"],
                  max_start_m=float(np.max(abs(start-rows[:, 1:4]))),
                  max_end_m=float(np.max(abs(end-rows[:, 4:7]))),
                  max_current_A=float(np.max(abs(signed-rows[:, 7]))),
                  sign_errors=int(np.sum(np.sign(signed) != np.sign(rows[:, 7]))),
                  max_orbit_node_m=float(node_diff), max_orbit_source_Tm2=float(source_diff),
                  control_positions=len(X), rms_rel_B=float(np.sqrt(np.mean(delta**2))),
                  max_rel_B=float(delta.max()))
    say(result)
    return result


def wire_check(job):
    job.unit("wires", lambda: compare_wires(job))


def run_keys(stages):
    for kind in stages:
        for key, _ in groups(kind):
            yield key


def by_pitch(data, events, horizon):
    """Descriptive cross-tab only, using the isotropic births and fixed u band."""
    u = (1-data[:, 5]**2)*25/data[:, 3]
    lost = (events[:, 7] > 0) & (events[:, 7] <= horizon)
    impact = events[lost]
    delta = (1-impact[:, 11]**2)*25/impact[:, 12]-u[lost]
    bins = np.array([0., .9, 1., 1.1, 1.3, np.inf])
    return dict(boundaries=["0", "0.9", "1", "1.1", "1.3", "inf"],
                born=np.histogram(u, bins)[0].tolist(), lost=np.histogram(u[lost], bins)[0].tolist(),
                delta_u_max=float(np.max(abs(delta), initial=0.)))


def loss_table(data, events, horizon):
    selected = np.flatnonzero((events[:, 7] > 0) & (events[:, 7] <= horizon))
    hits = events[selected]
    pitch = hits[:, 11]
    u = (1-pitch**2)*25/hits[:, 12]
    born = data[selected]
    return dict(id=selected.tolist(), birth_s=born[:, 4].tolist(), birth_pitch=born[:, 5].tolist(),
                birth_u=((1-born[:, 5]**2)*25/born[:, 3]).tolist(),
                path_m=hits[:, 7].tolist(), x_m=hits[:, 8].tolist(), y_m=hits[:, 9].tolist(),
                z_m=hits[:, 10].tolist(), s=hits[:, 14].tolist(),
                energy_MeV=(3.52*hits[:, 13]).tolist(), pitch=pitch.tolist(), u=u.tolist(),
                side=["passing" if x < 1 else "trapped" for x in u])


def score_summary(state, kinds):
    """Collapse redundant time slices. Energy, retries and failures are cumulative."""
    out = dict(wall_s=state["seconds"], kernels={})
    for kind in kinds:
        records = [v for k, v in state["rows"].items() if k.startswith(kind+"_")]
        if not records:
            continue
        last = records[-1]
        out["kernels"][kind] = dict(steps=last["steps"], h=span(kind)[1],
                                    groups=len(records), elapsed_s=sum(v["elapsed_s"] for v in records),
                                    retries=last["retries"], max_iter=last["max_iter"],
                                    max_dE=last["max_dE"], failures=last["failures"])
    if "stopped" in state:
        out["stopped"] = state["stopped"]
    for k in ("draw", "score", "field", "model"):
        if k in state["rows"]:
            out[k] = state["rows"][k]
    return out


def publish(job):
    doc = read(OUT)
    doc["winding"] = read(LOG/"wires.json")
    doc["probe"] = read(LOG/"probe.json")
    gates = read(LOG/"gates.json")
    doc["gates"] = score_summary(gates, FIELDS+MATCH)
    if "model" in doc["gates"]:
        times = {}
        for k in MATCH:
            with np.load(LOG/(k+".npz")) as z:
                times[k] = z["ev"][:, 7 if k == "matched" else 1]
                idx = np.flatnonzero(times[k] > 0)
                row = doc["gates"]["kernels"][k]
                row.update(lost_ids=idx.tolist(), first_m=times[k][idx].tolist(),
                           outer_count=int((z["q"] == 1).sum()))
        full = times["phase"]
        pairs = {}
        for k in ("shift", "matched"):
            both = (full > 0) & (times[k] > 0)
            pairs[k] = summary(abs(full[both]-times[k][both]))
        doc["gates"]["hit_time_diff_m"] = pairs
        if np.array_equal(full > 0, times["matched"] > 0):
            doc["gates"]["zero_discordance_95_upper"] = 1-.025**(1/len(full))
    if (LOG/"production.json").exists():
        state = read(LOG/"production.json")
        prod = score_summary(state, MAIN)
        doc["production"] = prod
        if "score" in prod:
            data = np.load(LOG/"births.npz")["data"]
            horizon = scales()["circuit"]*600
            prod["index"] = "IDs 0..2047 isotropic, 2048..2303 stratified, adjacent IDs share a position"
            prod["first_hits"] = {}
            for k in MAIN:
                with np.load(LOG/(k+".npz")) as z:
                    ev = z["ev"]
                prod["first_hits"][k] = loss_table(data, ev, horizon)
                prod["kernels"][k]["isotropic_by_birth_u"] = by_pitch(data[:2048], ev[:2048], horizon)
                assert len([i for i in prod["first_hits"][k]["id"] if i < 2048]) == prod["score"]["losses"][k]["count"]
                assert prod["score"]["survival"]["600"][k]["losses"] == prod["score"]["losses"][k]["count"]
    save(OUT, doc)
    job.rows.pop("packed", None)
    job.unit("packed", lambda: dict(bytes=OUT.stat().st_size, sha256=lm.digest(OUT.read_bytes())))


CPU_STAGES = {
    "publish": (publish, ["packed"]),
    "audit": (audit, ["16", "17", "18"]),
    "wires": (wire_check, ["wires"]),
    "map": (field_map, list(map_keys())),
    "tube": (trace_surfaces, [str(i) for i in SURFS]),
}
GPU_STAGES = {
    "probe": (probe, ["analytic", *KINDS]),
    "gates": (run_gates, lambda: [*run_keys(FIELDS), "field", *run_keys(MATCH), "model"]),
    "production": (production, lambda: ["draw", *run_keys(MAIN), "score"]),
}


def main():
    LOG.mkdir(parents=True, exist_ok=True)
    stages = {**CPU_STAGES, **GPU_STAGES}
    p = argparse.ArgumentParser()
    p.add_argument("stage", choices=list(stages))
    stage = p.parse_args().stage
    fn, keys = stages[stage]
    return Job(stage, keys() if callable(keys) else keys, stage in GPU_STAGES).run(fn)


if __name__ == "__main__":
    sys.exit(main())
