"""T-396. Independent CPU return map and flux-volume measurement for a frozen winding.

Run build and score at each resolution, then report. See the matching finding
for the launcher commands, conventions and error budget. Only freeze imports
the original coil constructor.
"""
from __future__ import annotations

import csv
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import sys
import time

import numpy as np
from scipy.integrate import DOP853, simpson
from scipy.interpolate import CubicSpline

ROOT = Path(__file__).resolve().parents[1]
CSV = ROOT / "findings/t396_trial303_filaments.csv"
WORK = ROOT / "logs/t396"
RESULT = ROOT / "findings/t396_well_replication.json"
SHA = "e71f8a1d7998ea93fa821bb010f5884ce01b26ecfff4afd15405ea3eca5b4c1e"
TAU = 2 * np.pi


def freeze():
    # The only interface with the search. Decode only the requested parameter object.
    if CSV.exists():
        raise FileExistsError("Filaments already frozen")
    from t391_linked_mirror_well import fit
    raw = (ROOT / "findings/t391_linked_mirror_well.json").read_text(encoding="utf8")
    start = raw.index('"trial303":')
    params, _ = json.JSONDecoder().raw_decode(raw[raw.index("{", raw.index('"P":', start)):])
    _, _, target, k, _, amps = fit(params, segments=64)
    from t373_linked_mirror_search import coil_paths, pair_coils
    paths, _ = coil_paths(target, k, 64, params)
    # Both length and ampere-turns scale with k to preserve the target teslas.
    assert np.isclose(target.B0(np.array([2.4]))[0], 1.)
    with CSV.open("x", newline="", encoding="ascii") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow("coil,x0_m,y0_m,z0_m,x1_m,y1_m,z1_m,current_A".split(","))
        for i, (_, p, current) in enumerate(pair_coils(paths, amps)):
            p = p*k
            for a, b in zip(p, np.roll(p, -1, axis=0)):
                writer.writerow([i, *a, *b, current*k])
    print(hashlib.sha256(CSV.read_bytes()).hexdigest())


class Wires:
    """Exact finite segments, including open wires. All storage in SI."""

    def __init__(self, a, b, current):
        self.a, self.b = np.asarray(a, float), np.asarray(b, float)
        self.d = self.b - self.a
        self.d2 = (self.d**2).sum(1)
        self.p = np.column_stack((self.d, np.cross(self.a, self.d))) * (
            2.e-7 * np.broadcast_to(current, self.d2.shape)[:, None])
        # If paths are closed, reuse the distance to each vertex.
        self.next = (np.arange(len(a)) + 1) % len(a)
        breaks = np.where(np.any(np.roll(self.a, -1, axis=0) != self.b, axis=1))[0]
        self.next[breaks] = (np.roll(breaks, 1)+1) % len(a)
        if not np.array_equal(self.a[self.next], self.b):
            self.next = None

    def __call__(self, xyz):
        xyz = np.asarray(xyz, float).reshape(-1, 3)
        out = np.empty_like(xyz)
        chunk = 10  # keep vertex distances in cache
        for i in range(0, len(xyz), chunk):
            q = xyz[i:i+chunk]

            def distance(ends):
                r = np.square(q[None, :, 0] - ends[:, None, 0])
                r += np.square(q[None, :, 1] - ends[:, None, 1])
                r += np.square(q[None, :, 2] - ends[:, None, 2])
                return np.sqrt(r, out=r)

            a = distance(self.a)
            b = a[self.next] if self.next is not None else distance(self.b)
            h = a + b
            # (ra cross rb)(1/a + 1/b)/(ab + ra dot rb), with ra cross rb = d cross (q-a0).
            a *= b
            a *= np.square(h) - self.d2[:, None]
            h /= a
            sums = h.T @ self.p
            out[i:i+len(q)] = sums[:, 3:] + np.cross(sums[:, :3], q)
        return out


def winding():
    if hashlib.sha256(CSV.read_bytes()).hexdigest() != SHA:
        raise ValueError("filament digest")
    f = np.loadtxt(CSV, skiprows=1, delimiter=",")
    assert f.shape == (56*64, 8)
    # Plane centres of two straight coils fix the scale. No target object here.
    centres = f[:, 1:4].reshape(56, 64, 3).mean(axis=1)
    k = (centres[2, 0] - centres[0, 0]) / .3
    assert np.allclose(f.reshape(28, 2, 64, 8)[:, 0, :, 1:],
                       f.reshape(28, 2, 64, 8)[:, 1, :, 1:] * [-1,-1,1,-1,-1,1,1])
    return Wires(f[:, 1:4], f[:, 4:7], f[:, 7]), k


def frame(k, block, l):
    """Local coordinates (outward u, vertical z) from first midplane to opposite one."""
    R = 1.2*k
    if block == 0:
        return l, -R, 1., 0., 0.
    if block == 2:
        return 2*R-l, R, -1., 0., 0.
    c, s = np.cos(l/R), np.sin(l/R)
    return 2*R+R*s, -R*c, c, s, 1/R


def rhs(wires, k, block, l, uv):
    x, y, c, s, curv = frame(k, block, l)
    u, z = uv[:, 0], uv[:, 1]
    b = wires(np.column_stack((x+s*u, y-c*u, z)))
    bx, by, bz = b.T
    bt = bx*c+by*s
    if np.any(bt <= 0):
        raise ValueError("tangential field reversal")
    return np.column_stack((bx*s-by*c, bz, np.ones_like(bt))) * ((1+curv*u)/bt)[:, None]


def advance(fun, t, y, h):
    """One explicit DOP853 order-eight main step, fixed h. Vectorised over lines."""
    stages = np.empty((12, *y.shape))
    for j in range(12):
        tmp = y if j == 0 else y + h*np.einsum("i,ijk->jk", DOP853.A[j, :j], stages[:j])
        stages[j] = fun(t+h*DOP853.C[j], tmp)
    return y + h*np.einsum("i,ijk->jk", DOP853.B, stages)


# The spectral disk covers initial conditions on the midplane only. Every
# node, including off-grid checks, sees the analytic wire sum at every stage.
CENTRE = np.array([.52, .09])
RADII = np.array([1.535, 1.17])


def nodes(nr, m):
    # nr Chebyshev roots on signed diameters, m directions in [0,pi).
    r = np.cos(np.pi*(np.arange(nr)+.5)/nr)
    th = np.pi*np.arange(m)/m
    return CENTRE + RADII*(r[:, None, None]*np.stack([np.cos(th), np.sin(th)], 1)).reshape(-1,2)


def basis(uv, nr, m):
    x, z = ((uv-CENTRE)/RADII).T
    r, th = np.hypot(x,z), np.arctan2(z,x)
    # Cardinal functions of the signed Chebyshev nodes, via discrete cosines.
    v = np.polynomial.chebyshev.chebvander(r, nr-1)
    v[:,0] *= .5
    a = v @ radial(nr)
    f = np.arange(1,m+1)
    b = np.exp(1j*th[:,None]*f)
    b[:,-1] *= .5
    t = (1+2*(b @ fourier(m)).real)/(2*m)
    return (a[:,:,None]*t[:,None,:m] + a[:,::-1,None]*t[:,None,m:]).reshape(len(uv), -1)


@lru_cache(None)
def radial(nr):
    return (2/nr)*np.cos(np.pi/nr*np.outer(np.arange(nr),np.arange(nr)+.5))


@lru_cache(None)
def fourier(m):
    return np.exp(-1j*np.pi/m*np.outer(np.arange(1,m+1),np.arange(2*m)))


def probes():
    # Fixed validation points, including a pilot estimate of the axis.
    t = TAU*(np.arange(32)+.37)/32
    return np.vstack(([[.75328131, .09541574], [0., 0.]],
                      np.concatenate([CENTRE+RADII*r*np.column_stack((np.cos(t), np.sin(t)))
                                      for r in [.65, .91, .954]])))


def prefix(nr, m, n):
    return WORK / f"map-{SHA[:12]}-{nr}-{m}-{n}"


def build(nr, m, n):
    """Checkpoint 8 DOP steps at a time. Re-running the same command resumes."""
    sys.path.insert(0, str(ROOT / "src"))
    from opentrap.runctl import PauseRequest, Phase, RunReporter
    w, k = winding()
    folder = prefix(nr, m, n)
    folder.mkdir(exist_ok=True, parents=True)
    pause = PauseRequest()
    title = "t396-" + folder.name
    rep = RunReporter(title=title, kind="generic", uses_gpu=False, workers=1, workers_max=1,
                      run_key=title, resume_argv=[sys.executable, "-X", "utf8", str(Path(__file__).resolve()),
                                                  "build", str(nr), str(m), str(n)])
    assert n % 8 == 0
    keys = [f"{block}-{i:03}" for block, steps in enumerate((n, 2*n, n)) for i in range(0, steps, 8)]
    rep.plan([Phase(title, keys=keys, weights_quality="prior")])
    uv = np.vstack((nodes(nr,m), probes()))
    val = np.column_stack((uv, np.zeros(len(uv))))
    state = "failed"
    try:
        for key in keys:
            if pause.requested():
                state = "paused"
                raise SystemExit(3)
            file = folder / (key+".npy")
            if file.exists():
                val = np.load(file)[-1]
                rep.unit_done(title,key,already=True)
                continue
            block, i = map(int,key.split("-"))
            h = (2.4*k, .6*np.pi*k, 2.4*k)[block]/n
            rep.unit_started(title,key)
            hist = []
            for j in range(8):
                val = advance(lambda l, q: rhs(w,k,block,l,q), (i+j)*h, val, h)
                hist.append(val)
            tmp = file.with_suffix(".part.npy")
            np.save(tmp, hist)
            tmp.replace(file)
            rep.unit_done(title,key)
            print(key, "CPU s", time.process_time(), flush=True)
        state = "finished"
    finally:
        rep.close(state)


def readmap(nr, m, n):
    files = sorted(prefix(nr,m,n).glob("?-???.npy"))
    assert len(files) == n//2, "incomplete map"
    uv = np.vstack((nodes(nr,m), probes()))
    initial = np.column_stack((uv, np.zeros(len(uv))))
    tracks = np.concatenate([initial[None], *[np.load(f) for f in files]])
    direct = tracks[:,nr*m:]
    tracks = tracks[:,:nr*m].copy()
    err = basis(probes(),nr,m) @ tracks.transpose(1,0,2).reshape(nr*m,-1)
    err = np.abs(err.reshape(len(uv)-nr*m,-1,3).transpose(1,0,2)-direct)
    print("off grid",err.max(axis=(0,1)), "axis",err[:,0].max(axis=0),flush=True)
    return tracks, direct, err


LAUNCH = np.array([.08, .14, .20, .26, .32, .38, .44, .50, .55, .60, .65, .69,
                   .73, .76, .79, .81, .83, .86, .89, .92, .95, .975, .995,
                   1.015, 1.035, 1.055, 1.075, 1.095])


def jac(fun, u, eps=1.e-5):
    offsets = np.eye(2)*eps
    return ((fun(u+offsets)-fun(u-offsets))/(2*eps)).T


def newton(fun, guess):
    p = np.array(guess, float)
    for _ in range(12):
        f = fun(p[None])[0] - p
        if np.linalg.norm(f) <= 2.e-12:
            return p, jac(fun,p), np.linalg.norm(f)
        p -= np.linalg.solve(jac(fun,p)-np.eye(2), f)
    raise ArithmeticError("full-circuit Newton did not converge")


class Map:
    """One half-turn expressed in frames related by a pi rotation about z."""

    def __init__(self, nr, m, n):
        self.nr, self.m, self.n = nr, m, n
        self.tracks, self.direct, self.err = readmap(nr,m,n)
        self.end = self.tracks[-1].copy()
        self.axis, self.M, self.residual = newton(self.lap,[.75,.095])
        self.iota = np.sign(self.M[1,0])*np.arccos(self.M.trace()/2)/TAU
        self.integral = 2*self.half(self.axis[None])[0,2]

    def weights(self, q):
        if np.max(np.linalg.norm((q-CENTRE)/RADII,axis=1)) > 1.:
            raise ArithmeticError("outside interpolation disk")
        return basis(q,self.nr,self.m)

    def half(self, q):
        return self.weights(q) @ self.end

    def lap(self, q):
        return self.half(self.half(q)[:,:2])[:,:2]

    def lines(self, laps):
        start = self.axis + np.column_stack((LAUNCH,np.zeros(len(LAUNCH))))
        history = [start]
        integral = []
        for i in range(laps):
            a = self.half(history[-1])
            b = self.half(a[:,:2])
            history.append(b[:,:2])
            integral.append(a[:,2]+b[:,2])
        return np.array(history), np.array(integral)


def harmonics(theta, order):
    phase = theta[:,None]*np.arange(1,order+1)
    return np.column_stack((np.ones(len(theta)), np.cos(phase), np.sin(phase)))


def average(x):
    # A smooth window suppresses endpoint phase error in time averages.
    w = np.sin(np.pi*(np.arange(len(x))+.5)/len(x))**4
    return (w/w.sum()) @ x


def sections(model, history, order, angles):
    s = history-model.axis
    theta = np.unwrap(np.arctan2(s[:,:,1],s[:,:,0]), axis=0)
    rad = np.linalg.norm(s,axis=2)
    iota = average(np.diff(theta,axis=0))/TAU
    coef, residuals, test, gaps, conds = [], [], [], [], []
    for t, r in zip(theta.T,rad.T):
        design = harmonics(t,order)
        coef.append(np.linalg.lstsq(design,r,rcond=1.e-12)[0])
        conds.append(np.linalg.cond(design))
        residuals.append(np.max(abs(design@coef[-1]-r)))
        cut = len(t)//2
        pred = design[cut:]@np.linalg.lstsq(design[:cut],r[:cut],rcond=1.e-12)[0]
        test.append(np.max(abs(pred-r[cut:])))
        gaps.append(np.max(np.diff(np.sort(t % TAU),append=TAU+min(t % TAU))))
    theta = TAU*np.arange(angles)/angles
    radii = np.array(coef)@harmonics(theta,order).T
    check = np.array(coef)@harmonics(TAU*np.arange(4096)/4096,order).T
    gap = np.diff(check,axis=0,prepend=0).min(axis=1)
    points = model.axis + radii[:,:,None]*np.stack([np.cos(theta),np.sin(theta)],axis=1)
    return dict(iota=iota, radial_fit_m=np.array(residuals), split_m=np.array(test),
                max_angle_gap_rad=np.array(gaps), condition=np.array(conds), separation_m=gap), points


def dtheta(values):
    n = values.shape[1]
    spec = np.fft.rfft(values, axis=1)
    modes = 1j*np.arange(n//2+1)
    if n % 2 == 0:
        modes[-1] = 0.
    spec *= modes.reshape(1, -1, *([1]*(values.ndim-2)))
    return np.fft.irfft(spec, n=n, axis=1)


def flux(w, k, centre, points, ng=12):
    """Integrate Bx over straight fans from centre to each parametrised rim."""
    direction = points-centre
    tangent = dtheta(direction)
    det = direction[:,:,0]*tangent[:,:,1] - direction[:,:,1]*tangent[:,:,0]
    if np.min(det) <= 0:
        raise ValueError("non-star-shaped contour")
    t, weights = np.polynomial.legendre.leggauss(ng)
    r = .5*(t+1)
    samples = centre + direction[:,:,None,:]*r[:,None]
    u, z = samples.reshape(-1,2).T
    xyz = np.column_stack((0*u,-1.2*k-u,z))
    bx = w(xyz)[:,0].reshape(*det.shape,ng)
    return TAU*np.mean(det*(bx @ (.5*weights*r)),axis=1)


def volume(model,k,points):
    """Transport each rim. Green's theorem includes the exact bend Jacobian."""
    ns, nt, _ = points.shape
    n = model.n
    curves = model.tracks[:,:,:2].transpose(1,0,2).reshape(model.nr*model.m,-1).copy()
    q = points.reshape(-1,2)
    full, coarse = np.zeros(ns), np.zeros(ns)
    for _ in range(2):
        vals = (model.weights(q)@curves).reshape(ns,nt,4*n+1,2)
        u, z = vals[:,:,:,0], vals[:,:,:,1]
        dz = dtheta(z)
        for lo, hi, dl, curv in [(0,n,2.4*k/n,0.),(n,3*n,.6*np.pi*k/n,1/(1.2*k)),
                                 (3*n,4*n,2.4*k/n,0.)]:
            g = u[:,:,lo:hi+1]
            area = TAU*np.mean((g+.5*curv*g*g)*dz[:,:,lo:hi+1],axis=1)
            full += simpson(area, dx=dl, axis=1)
            coarse += simpson(area[:,::2], dx=2*dl, axis=1)
        q = vals[:,:,-1].reshape(-1,2).copy()
    return full, coarse, q.reshape(ns,nt,2)


MARKS = np.array([.5,.9])


def local(x,y,t,degree=4,count=7,deriv=False):
    near = np.argsort(abs(x-t))[:count]
    scale = np.max(abs(x[near]-t))
    mat = np.vander((x[near]-t)/scale,degree+1,increasing=True)
    coeff = np.linalg.lstsq(mat,y[near],rcond=None)[0]
    return coeff[1]/scale if deriv else coeff[0]


def evaluate(s,v,dl,axis_dl):
    x, y = np.r_[0.,s], np.r_[0.,v]
    assert np.all(np.diff(x)>0) and s[-1] >= .9
    fit = np.array([local(x,y,t,deriv=True) for t in [0.,*MARKS]])
    # Uneven-spacing, three-point derivative. One-sided on axis.
    fd = np.gradient(y,x,edge_order=2)
    dif = np.interp(MARKS,x,fd)
    along = np.array([local(s,dl,t) for t in MARKS])
    alt = np.array([local(x,y,t,degree=5,count=8,deriv=True) for t in [0.,*MARKS]])
    return dict(fit=100*(1-fit[1:]/fit[0]), difference=100*(1-dif/fd[0]),
                line=100*(1-along/axis_dl), fit5=100*(1-alt[1:]/alt[0]),
                fit_slopes_m3_per_s=fit, fd_slopes_m3_per_s=fd, dl_at_s=along)


def axis_field(model,w,k):
    n = model.n
    p = (model.weights(model.axis[None]) @ model.tracks[:,:,:2].transpose(1,0,2)
         .reshape(model.nr*model.m,-1)).reshape(4*n+1,2)
    xyz = []
    for i,(u,z) in enumerate(p):
        if i <= n:
            b,l = 0, i*2.4*k/n
        elif i <= 3*n:
            b,l = 1, (i-n)*.6*np.pi*k/n
        else:
            b,l = 2, (i-3*n)*2.4*k/n
        x,y,c,s,_ = frame(k,b,l)
        xyz.append([x+s*u,y-c*u,z])
    strength = np.linalg.norm(w(xyz),axis=1)
    # Periodic interpolation handles extrema on either side of the section.
    strength[-1] = strength[0]
    spl = CubicSpline(np.arange(len(strength)),strength,bc_type="periodic")
    extrema = spl(spl.derivative().roots(extrapolate=False))
    return dict(Bmin_T=extrema.min(),Bmax_T=extrema.max(),mirror=extrema.max()/extrema.min())


def measure(model, w, k, history, line, order=24, nt=160, ng=12, check=False):
    info, p = sections(model,history,order,nt)
    a0 = .2*k
    ref = np.pi*a0**2
    phi = flux(w,k,model.axis,p,ng)
    s = phi/ref
    v, vs, last = volume(model,k,p)
    dl = average(line)
    raw = line.mean(axis=0)
    stats = evaluate(s,v,dl,model.integral)
    coarse = evaluate(s,vs,dl,model.integral)
    untapered = evaluate(s,v,raw,model.integral)
    one = dict(laps=len(line), harmonic_order=order, theta_count=nt, gauss=ng,
               launch_m=LAUNCH, s=s, flux_Wb=phi, volume_m3=v, line_m_per_T=dl,
               raw_m_per_T=raw, line_well_pct=100*(1-dl/model.integral),
               coarse_simpson_pct=coarse["fit"], raw_pct=untapered["line"],
               **stats, **info)
    if check:
        end = flux(w,k,model.axis,last,ng)
        one["flux_change_relative"] = end/phi-1
    print("laps",len(line),"s",s[0],s[-1],"axis",model.iota,"edge",info["iota"][-1],flush=True)
    for key in ["fit","difference","fit5","line","raw_pct","coarse_simpson_pct"]:
        print(key, one[key], flush=True)
    print("CPU s",time.process_time(),flush=True)
    return one


def convert(obj):
    if isinstance(obj,np.ndarray):
        return obj.tolist()
    if isinstance(obj,np.generic):
        return obj.item()
    raise TypeError(type(obj))


def score(nr,m,n):
    model = Map(nr,m,n)
    w, k = winding()
    field = axis_field(model,w,k)
    print(field,flush=True)
    h, line = model.lines(1000)
    summary, _ = sections(model,h,24,160)
    for key, values in summary.items():
        print(key, values,flush=True)
    results = dict(nr=nr,m=m,n=n,k=k,axis_m=model.axis,iota0=model.iota,
                   residual_m=model.residual, matrix=model.M, determinant=np.linalg.det(model.M),
                   axis_m_per_T=model.integral, max_probe_error=model.err.max(axis=(0,1)),**field)
    for laps in (500,1000):
        results[str(laps)] = measure(model,w,k,h[:laps+1],line[:laps],check=laps==1000)
    results["reduced"] = measure(model,w,k,h,line,order=18,nt=96,ng=8)
    results["cpu_seconds"] = time.process_time()
    file = prefix(nr,m,n)/"summary.json"
    file.write_text(json.dumps(results,default=convert,indent=2,allow_nan=False)+"\n",encoding="utf8")


def budget(fine, coarse):
    """All contributions are full shifts in percentage points, not standard errors."""
    final = fine["1000"]
    uncertainty = {}
    for key in ("fit", "difference", "line", "raw_pct"):
        y = np.array(final[key])
        terms = dict(halve_step=abs(y-coarse["1000"][key]),
                     double_laps=abs(y-fine["500"][key]),
                     section_and_flux=abs(y-fine["reduced"][key]))
        if key in ("fit", "difference"):
            terms["derivative"] = abs(y-final["fit5" if key == "fit" else "fit"])
            terms["longitudinal_quadrature"] = abs(np.subtract(final["fit"],final["coarse_simpson_pct"]))
        if key in ("line","raw_pct"):
            dl = final["line_m_per_T" if key == "line" else "raw_m_per_T"]
            interp = np.interp(MARKS,final["s"],dl)
            terms["radial_interpolation"] = abs(y-100*(1-interp/fine["axis_m_per_T"]))
            if key == "line":
                terms["untapered"] = abs(y-final["raw_pct"])
        uncertainty[key] = dict(value_pct=y, shifts_pp=terms, allowance_pp=sum(terms.values()))
    return uncertainty


def report():
    _, k = winding()
    coarse,fine = [json.loads((prefix(26,40,n)/"summary.json").read_text(encoding="utf8"))
                   for n in (40,80)]
    for run in (coarse, fine):
        run.pop("cpu_seconds", None)
    lo = readmap(26,40,40)
    hi = readmap(26,40,80)
    # Interior and outer validation lines separate map interpolation from ODE error.
    delta = np.abs(hi[1][::2]-lo[1]).max(axis=(0,1))
    if np.max(delta) > 1.e-6 or np.max(hi[2]) > 1.e-8:
        raise ArithmeticError(f"direct trace tolerance: {delta}, {np.max(hi[2])}")
    ref = np.pi*(.2*k)**2
    final = fine["1000"]
    s = np.array(final["s"])
    v = np.array(final["volume_m3"])
    stats = budget(fine,coarse)
    x, y = np.r_[0.,s], np.r_[0.,v]
    fit = np.array([local(x,y,t,deriv=True) for t in x])/ref
    fd = np.asarray(final["fd_slopes_m3_per_s"])/ref
    final["fit_dV_dPhi_axis_then_lines"] = fit
    final["fd_dV_dPhi_axis_then_lines"] = fd
    final["fit_W_pct"] = 100*(1-fit[1:]/fit[0])
    final["fd_W_pct"] = 100*(1-fd[1:]/fd[0])
    split = np.array(final["split_m"])
    clear = np.array(final["separation_m"])-split-np.r_[0.,split[:-1]]
    count = int(np.searchsorted(s,.9)+1)
    diff = abs(final["fit"][1]-final["line"][1])
    checks = dict(closure_max_m=split.max(), closure_over_a0=split.max()/(.2*k),
                  minimum_gap_m=min(final["separation_m"]), minimum_gap_minus_errors_m=clear.min(),
                  sections_to_first_ge_09=count, sections_below_09=int(sum(s<.9)),
                  failed_closure=int(sum(split>=.005*.2*k)), unresolved_pairs=int(sum(clear<=0)),
                  max_relative_flux_change=max(abs(np.array(final["flux_change_relative"]))),
                  max_relative_volume_change=max(abs(v/np.array(coarse["1000"]["volume_m3"])-1)),
                  max_transform_change=max(abs(np.subtract(final["iota"],coarse["1000"]["iota"]))),
                  probe_step_change=delta, fit_vs_line_pp=diff,
                  axis_dV_dPhi_m_per_T=fit[0], axis_line_m_per_T=fine["axis_m_per_T"])
    marks = dict(positive_half=final["fit"][0]>0, outer=final["fit"][1]>=.2,
                 two_routes=diff<=.10, axis=.08<=abs(fine["iota0"])<=.32,
                 edge=.08<=abs(final["iota"][-1])<=.32,
                 nested=count>=12 and s[-1]>=.9 and clear.min()>0 and split.max()<.005*.2*k,
                 target_agreement=abs(final["fit"][1]-.794)<=.15,
                 contradiction=final["fit"][1]<.20)
    packet = dict(test="T-396", sha256=SHA, exposure="T-396 marks disclosed +0.794% before replication",
                  flux_ref_Wb=ref, s_marks=MARKS, W_units="percent", shift_units="percentage point",
                  positive_rotation="outboard toward positive z, turns per full circuit",
                  W=stats, checks=checks, marks=marks, fine=fine, coarse=coarse)
    data = json.dumps(packet,default=convert,indent=2,allow_nan=False)+"\n"
    if RESULT.exists() and RESULT.read_text(encoding="utf8") != data:
        raise FileExistsError("Preserve the original replication. Use a new labelled output.")
    RESULT.write_bytes(data.encode("utf8"))
    print(json.dumps(dict(W=stats,checks=checks,marks=marks),default=convert,indent=2))


def compare():
    """Post-seal diagnostic only. Test the effect of smooth periodic filaments.

    T-391 reports roundoff-level 64/128 field differences. Use the Fourier
    interpolant through the frozen vertices, tangent quadrature at the vertices
    and a smaller independent map. No output file or original code is used.
    """
    polygon, k = winding()
    p = polygon.a.reshape(56, 64, 3)
    dl = (dtheta(p)*TAU/64).reshape(-1, 3)
    current = np.loadtxt(CSV, delimiter=",", skiprows=1, usecols=7)
    coeff = np.column_stack((dl, np.cross(polygon.a, dl))) * (1.e-7*current[:, None])

    def smooth(xyz):
        out = np.empty_like(xyz)
        for j in range(0, len(xyz), 10):
            q = xyz[j:j+10]
            rr = np.square(q[None, :, 0]-polygon.a[:, None, 0])
            for i in (1, 2):
                rr += np.square(q[None, :, i]-polygon.a[:, None, i])
            sums = (1/(rr*np.sqrt(rr))).T @ coeff
            out[j:j+len(q)] = np.cross(sums[:, :3], q) + sums[:, 3:]
        return out

    nr, m, n = 20, 28, 32
    uv = np.vstack([nodes(nr,m), probes()])
    q = np.column_stack([uv, np.zeros(len(uv))])
    for b, count in enumerate([n, 2*n, n]):
        h = (2.4*k, .6*np.pi*k, 2.4*k)[b]/n
        for i in range(count):
            q = advance(lambda l, v: rhs(smooth,k,b,l,v), i*h, q, h)
        print("smooth block", b, "CPU s", time.process_time(), flush=True)

    def half(x):
        if np.max(np.linalg.norm((x-CENTRE)/RADII, axis=1)) > 1.:
            raise ValueError("diagnostic outside interpolation disk")
        return basis(x,nr,m) @ q[:nr*m]

    print("probe error", np.max(abs(half(probes())-q[nr*m:]),axis=0))
    axis, matrix, _ = newton(lambda v: half(half(v)[:,:2])[:,:2], [.75,.095])
    print("smooth axis", axis, "iota", np.arccos(matrix.trace()/2)/TAU)
    from types import SimpleNamespace
    history = [axis + np.column_stack((LAUNCH,np.zeros(len(LAUNCH))))]
    integrals = []
    for _ in range(1000):
        first = half(history[-1])
        second = half(first[:,:2])
        integrals.append(first[:,2]+second[:,2])
        history.append(second[:,:2])
    for laps in (500,1000):
        info, rim = sections(SimpleNamespace(axis=axis), np.array(history[:laps+1]),24,96)
        s = flux(smooth,k,axis,rim,8)/(np.pi*(.2*k)**2)
        dl = average(np.array(integrals[:laps]))
        J0 = 2*half(axis[None])[0,2]
        print(laps, "smooth weighted W pct", [100*(1-local(s,dl,t)/J0) for t in MARKS],
              "max split residual m", max(info["split_m"]))


if __name__ == "__main__":
    {"freeze":freeze, "build":build, "score":score, "report":report,
     "compare":compare}[sys.argv[1]](*map(int,sys.argv[2:]))
    print("process CPU", time.process_time(), flush=True)
