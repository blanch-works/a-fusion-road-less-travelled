"""T-395 stage 0. Warp guiding centres with local test-alpha collisions.

Only identity, controls, short timing and price are exposed. Use the Rule W
GPU launcher with --self-reporting. Time in s, kinetic and ledger in keV.
"""
import argparse
from io import BytesIO
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import time

import numpy as np
import warp as wp

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
from c17_batches import ROOT, MIRROR, commit, digest, sources, checked, encode  # noqa: E402
from t271_paths import philox, uniform, verify_rng  # noqa: E402
from t276_alpha import interp  # noqa: E402
import t293_orbits as orb  # noqa: E402
import t297_alpha_te as bath  # noqa: E402
import t307_calibrate as cal  # noqa: E402
import t347_straight_throat as th  # noqa: E402
from t385_straight_throat_rate import read, require, split_pairs, NEAR, FRACTIONS, audit  # noqa: E402
from t390_straight_throat_dwell import BIRTHS, replace_checked  # noqa: E402

DEV = th.DEVICE
PLAN = "c9172eca7b180ec0b8a02144140d29b3ec862e26"
OUT = ROOT/"findings/t395_direct_slowing.json"
TESTS = ROOT/"tests/test_t395_direct_slowing.py"
DESK = ROOT/"findings/t394_straight_throat_bracket.json"
CACHE, BACKUP = ROOT/"logs/t395", MIRROR/"t395"
BIRTH = th.ta.E_MONO
TEMP = th.TI
TAU = th.band.TAU0*th.band.N0/th.band.N_PK
STREAM = 3950000
FIELD, FREE, FROZEN, SLOW, MIXED = -1, 0, 1, 2, 3
# Columns in double state. The original row number is also the Philox particle id.
# s X1 X2 vp M | time E | Qe QD QT bias | net orbit drift peak | envelope
T, E, Q, BIAS, DRIFT, PEAK, ENV = 5, 6, slice(7, 10), 10, 11, 12, 13

# No gradients in the direct integrator. Avoid compiling the unused adjoints.
wp.set_module_options({"enable_backward": False})


@wp.func
def normals(i: int, j: int, fac: int, stream: int, salt: int):
    # T-293's two transverse normals and T-297's parallel normal.
    g = wp.vec3(0.0, 0.0, 0.0)
    for q in range(fac):
        a, b, c, d = philox(i, j*fac+q, stream, salt)
        rad = wp.sqrt(-2.0*wp.log(uniform(a)))
        phase = 6.283185307179586*uniform(b)
        gz = wp.sqrt(-2.0*wp.log(uniform(c)))*wp.cos(6.283185307179586*uniform(d))
        g = g+wp.vec3(rad*wp.cos(phase), rad*wp.sin(phase), gz)
    return wp.vec3d(g)*(wp.float64(1.0)/wp.sqrt(wp.float64(fac)))


@wp.func_native("return fma(x, y, z);")
def rounded_fma(x: wp.float64, y: wp.float64, z: wp.float64) -> wp.float64:
    """Explicit T-293 contraction order. Both factors of z round before adding."""
    ...


@wp.func
def scatter(xi: wp.float64, nudt: wp.float64, g: wp.vec3d):
    # Frozen-speed control only. Same rotation as T-293 push, lines 428-445.
    one = wp.float64(1.0)
    gn = wp.sqrt(g[0]*g[0]+g[1]*g[1])
    if gn > wp.float64(0.0):
        dl = wp.sqrt(nudt)*gn
        tangent = wp.sqrt(wp.max(one-xi*xi, wp.float64(0.0)))*wp.sin(dl)*(g[0]/gn)
        return wp.clamp(rounded_fma(xi, wp.cos(dl), tangent), -one, one)
    return xi


@wp.func
def heat(z: wp.vec3, y: wp.float64):
    return wp.float64(2.0)*wp.float64(z[0])*y-wp.float64(z[1])-wp.float64(2.0)*wp.float64(z[2])


@wp.func
def collide(y: wp.float64, xi: wp.float64, h: wp.float64, g: wp.vec3d, mixed: int,
            agg: wp.array(dtype=wp.vec3), el: wp.array(dtype=wp.vec3),
            de: wp.array(dtype=wp.vec3), tr: wp.array(dtype=wp.vec3)):
    # T-297 alpha_step_te in the instantaneous velocity frame. Local z is
    # along v, x is the projection of the field direction onto its normal plane.
    u = wp.sqrt(y)
    pos = float(u)*float(wp.static(th.RES))
    k = wp.min(int(pos), wp.static(int(th.ta.ULIM*th.RES)-1))
    f = pos-float(k)
    z = interp(agg, k, f)
    q = wp.vec3d(heat(interp(el, k, f), y), heat(interp(de, k, f), y), heat(interp(tr, k, f), y))
    ah = wp.float64(z[0])*h
    du = -ah*u+wp.sqrt(wp.float64(z[1])*h)*g[2]
    t = wp.sqrt(wp.float64(z[2])*h)
    x = t*g[0]
    b = t*g[1]
    if mixed != 0:
        # Pricing variant only. Compute the increment, never round the carried speed.
        du = wp.float64(-z[0]*float(h)*float(u)+wp.sqrt(z[1]*float(h))*float(g[2]))
        x = wp.float64(wp.sqrt(z[2]*float(h))*float(g[0]))
        b = wp.float64(wp.sqrt(z[2]*float(h))*float(g[1]))
    along = u+du
    yn = along*along+x*x+b*b
    one = wp.float64(1.0)
    costh = (along*xi+x*wp.sqrt(wp.max(one-xi*xi, wp.float64(0.0))))/wp.sqrt(yn)
    return yn, wp.clamp(costh, -one, one), q*(wp.float64(30.0)*h), wp.float64(30.0)*ah*ah*y


@wp.func
def guiding(vp: wp.float64, mu: wp.float64, bl: wp.float64, qm: wp.float64, stage: int,
            g3: wp.float64, ls: wp.float64, l1: wp.float64, l2: wp.float64,
            grad: wp.vec3d, curl: wp.vec3d):
    # T-293 rhs with zero electric field. Calling rhs directly in this kernel
    # changes the contractions of the two dot products (saved row 1566).
    dUs = mu*bl*grad[0]
    dU1 = mu*bl*grad[1]
    dU2 = mu*bl*grad[2]
    k = vp/qm
    bs = rounded_fma(k, curl[0], bl)/g3
    b1 = k*curl[1]/g3
    b2 = k*curl[2]/g3
    par = rounded_fma(l1, b1, ls*bs)
    if stage > 2:
        par = rounded_fma(ls, bs, l1*b1)
    par = rounded_fma(l2, b2, par)
    den = qm*g3
    step = wp.vec3d(rounded_fma(vp, bs, (l1*dU2-l2*dU1)/den)/par,
                    rounded_fma(vp, b1, (l2*dUs-ls*dU2)/den)/par,
                    rounded_fma(vp, b2, (ls*dU1-l1*dUs)/den)/par)
    acc = -rounded_fma(b2, dU2, rounded_fma(bs, dUs, b1*dU1))/par
    return step, acc


@wp.func
def derivative(y: wp.vec3d, vp: wp.float64, mu: wp.float64, tv: wp.array2d(dtype=wp.float64),
               td: wp.array2d(dtype=wp.float64), n: int, ds: wp.float64, total: wp.float64,
               bl: wp.float64, qm: wp.float64, h: wp.float64, stage: int):
    # Same seven sealed fields and centred differences as T-293 rhs.
    s, x, z = y[0], y[1], y[2]
    axis = orb.axis8(tv, td, n, ds, total, s)
    f = orb.fld(axis, x, z)
    plus = orb.axis8(tv, td, n, ds, total, s+h)
    minus = orb.axis8(tv, td, n, ds, total, s-h)
    dsf = (orb.fld(plus, x, z)-orb.fld(minus, x, z))/(h+h)
    d1 = (orb.fld(axis, x+h, z)-orb.fld(axis, x-h, z))/(h+h)
    d2 = (orb.fld(axis, x, z+h)-orb.fld(axis, x, z-h))/(h+h)
    grad = wp.vec3d(dsf[1], d1[1], d2[1])
    curl = wp.vec3d(d1[4]-d2[3], d2[2]-dsf[4], dsf[3]-d1[2])
    return guiding(vp, mu, bl, qm, stage, f[0], f[2], f[3], f[4], grad, curl)


@wp.func
def march(y: wp.vec3d, vp: wp.float64, mu: wp.float64, dt: wp.float64,
          tv: wp.array2d(dtype=wp.float64), td: wp.array2d(dtype=wp.float64), n: int, ds: wp.float64,
          total: wp.float64, bl: wp.float64, qm: wp.float64, a: wp.float64, h: wp.float64):
    # RK4 composition from T-293 push.
    two = wp.float64(2.0)
    half = dt*wp.float64(0.5)
    p, v = derivative(y, vp, mu, tv, td, n, ds, total, bl, qm, h, 1)
    p2, v2 = derivative(y+p*half, vp+v*half, mu, tv, td, n, ds, total, bl, qm, h, 2)
    p3, v3 = derivative(y+p2*half, vp+v2*half, mu, tv, td, n, ds, total, bl, qm, h, 3)
    p4, v4 = derivative(y+p3*dt, vp+v3*dt, mu, tv, td, n, ds, total, bl, qm, h, 4)
    yn = y+(p+p2*two+p3*two+p4)*(dt/wp.float64(6.0))
    vn = vp+(v+v2*two+v3*two+v4)*(dt/wp.float64(6.0))
    field = orb.fld(orb.axis8(tv, td, n, ds, total, yn[0]), yn[1], yn[2])
    return yn, vn, field


@wp.kernel
def push(ids: wp.array(dtype=int), st: wp.array2d(dtype=wp.float64), status: wp.array(dtype=int),
         steps: wp.array(dtype=int), tv: wp.array2d(dtype=wp.float64), td: wp.array2d(dtype=wp.float64),
         n: int, ds: wp.float64, total: wp.float64, bl: wp.float64, qm: wp.float64, a: wp.float64,
         h: wp.float64, vstar2: wp.float64, dt: wp.float64, nu: wp.float64, tau: wp.float64, stream: int,
         fac: int, mode: int, count: int, agg: wp.array(dtype=wp.vec3), el: wp.array(dtype=wp.vec3),
         de: wp.array(dtype=wp.vec3), tr: wp.array(dtype=wp.vec3)):
    i = ids[wp.tid()]
    if status[i] != 0:
        return
    zero = wp.float64(0.0)
    one = wp.float64(1.0)
    two = wp.float64(2.0)
    y = wp.vec3d(st[i, 0], st[i, 1], st[i, 2])
    vp = st[i, 3]
    mu = st[i, 4]
    t = st[i, 5]
    energy = st[i, 6]
    q = wp.vec3d(st[i, 7], st[i, 8], st[i, 9])
    bias = st[i, 10]
    drift = st[i, 11]
    peak = st[i, 12]
    env = st[i, 13]
    j = steps[i]
    if env >= one and mode >= 0:
        status[i] = 1
        return
    for it in range(count):
        yn, vn, f = march(y, vp, mu, dt, tv, td, n, ds, total, bl, qm, a, h)
        y = yn
        vp = vn
        if mode < 0:
            # Timing ablation: RK4 plus endpoint field only.
            energy = f[1]
            env = f[5]
            j = j+1
            continue
        if not (f[0] > zero and f[1] > zero):
            status[i] = 3
            break
        v2 = vp*vp+two*mu*bl*f[1]
        en = wp.float64(30.0)*(v2/vstar2)
        drift = drift+(en-energy)
        peak = wp.max(peak, wp.abs(drift))
        energy = en
        if not (en > zero and en < wp.float64(12000.0)):
            status[i] = 3
            break
        end = f[5]+wp.sqrt(two*mu*bl*f[1])/(qm*bl*f[1])
        if end >= one:
            t = t+dt*(one-env)/(end-env)
            env = end
            status[i] = 1
            j = j+1
            break
        env = end
        t = t+dt
        # At T-293's endpoint the x square rounds first, then the z square
        # is fused. Reversing this can change one pitch bit (row 1101).
        r = wp.sqrt(rounded_fma(y[2], y[2], y[1]*y[1]))
        if mode > 0 and r < a:
            sf = r*r/(a*a)
            rel = one-sf*sf
            v = wp.sqrt(v2)
            xi = vp/v
            if mode == 1:
                g = normals(i, j, fac, stream, 0)
                xi = scatter(xi, (nu*rel)*dt, g)
            else:
                g = normals(i, j, fac, stream, 1024)
                yy, ct, dq, db = collide(v2/vstar2, xi, dt*rel/tau, g, mode-2, agg, el, de, tr)
                xi = ct
                v2 = yy*vstar2
                v = wp.sqrt(v2)
                energy = wp.float64(30.0)*yy
                q = q+dq
                bias = bias+db
            vp = v*xi
            mu = v2*(one-xi*xi)/(two*bl*f[1])
            env = f[5]+wp.sqrt(two*mu*bl*f[1])/(qm*bl*f[1])
            if not (energy > zero and energy < wp.float64(12000.0)):
                status[i] = 3
            elif env >= one:
                status[i] = 1
            elif energy <= wp.float64(30.0):
                status[i] = 2
        j = j+1
        if status[i] != 0:
            break
    st[i, 0] = y[0]
    st[i, 1] = y[1]
    st[i, 2] = y[2]
    st[i, 3] = vp
    st[i, 4] = mu
    st[i, 5] = t
    st[i, 6] = energy
    st[i, 7] = q[0]
    st[i, 8] = q[1]
    st[i, 9] = q[2]
    st[i, 10] = bias
    st[i, 11] = drift
    st[i, 12] = peak
    st[i, 13] = env
    steps[i] = j


@wp.kernel
def uniform_bath(st: wp.array2d(dtype=wp.float64), step: wp.array(dtype=int), stream: int, count: int,
                 agg: wp.array(dtype=wp.vec3), el: wp.array(dtype=wp.vec3),
                 de: wp.array(dtype=wp.vec3), tr: wp.array(dtype=wp.vec3)):
    i = wp.tid()
    y = st[i, 0]
    xi = st[i, 1]
    q = wp.vec3d(st[i, 2], st[i, 3], st[i, 4])
    bias = st[i, 5]
    j = step[i]
    for it in range(count):
        if y <= wp.float64(1.0) or not (y < wp.float64(400.0)):
            break
        g = normals(i, j, 1, stream, 1024)
        yn, ct, dq, db = collide(y, xi, wp.float64(1.0)/wp.float64(1024.0), g, 0, agg, el, de, tr)
        y = yn
        xi = ct
        q = q+dq
        bias = bias+db
        j = j+1
    st[i, 0] = y
    st[i, 1] = xi
    st[i, 2] = q[0]
    st[i, 3] = q[1]
    st[i, 4] = q[2]
    st[i, 5] = bias
    step[i] = j


def dev(arr, dtype=wp.float64):
    return wp.array(np.ascontiguousarray(arr), dtype=dtype, device=DEV)


class Deck:
    def __init__(self):
        self.table = th.throat_table(th.profile(15.))
        self.grid = [dev(self.table[key]) for key in ("val", "der")]
        agg, baths = bath.tables_te(TEMP)
        self.coeff = [dev(z, wp.vec3) for z in (agg, *baths)]
        with np.load(BIRTHS) as b:
            self.births = np.column_stack([b[key] for key in ("s", "X1", "X2", "xi")])
        self.sp = cal.species_at(BIRTH)
        self.vstar2 = self.sp["v"]**2*TEMP/BIRTH

    def physical(self, n):
        s, x1, x2, xi = self.births[:n].T
        return self.initial(orb.state(self.table, self.sp, s, x1, x2, xi), BIRTH)

    def initial(self, rows, energy):
        z = np.zeros((len(rows), 14))
        z[:, :5] = rows
        z[:, E] = energy
        f = orb.field_host(self.table, *rows[:, :3].T)
        b = th.g2.BL*f[:, 1]
        z[:, ENV] = f[:, 5]+np.sqrt(2*rows[:, 4]*b)/(self.sp["qm"]*b)
        return z


def snapshot(arrays, ident, done, elapsed):
    buf = BytesIO()
    np.savez(buf, identity=ident, done=done, elapsed=elapsed, **arrays)
    return buf.getvalue()


def restore(raw, ident):
    with np.load(BytesIO(raw), allow_pickle=False) as z:
        require(str(z["identity"]) == ident, "checkpoint identity")
        return {k: z[k] for k in ("st", "status", "step")}, int(z["done"]), float(z["elapsed"])


class Batch:
    """Only live row IDs move. All carried values and counters stay in original order."""
    def __init__(self, deck, initial, mode=SLOW, stream=STREAM, dx=.1, energy=BIRTH, saved=None):
        self.mode = mode
        self.dt = dx/cal.species_at(energy)["v"]
        self.n = len(initial)
        require(dx in (.05, .1), "unsupported step")
        if saved is None:
            saved = dict(st=initial, status=np.zeros(self.n, np.int32), step=np.zeros(self.n, np.int32))
        self.st = dev(saved["st"])
        self.status = dev(saved["status"], int)
        self.step = dev(saved["step"], int)
        self.live = None
        self.compact(saved["status"])
        tab = deck.table
        self.args = [self.st, self.status, self.step, *deck.grid, tab["n"],
                     *map(wp.float64, (tab["ds"], tab["total"], th.g2.BL, deck.sp["qm"], th.A, 2.e-5,
                                      deck.vstar2, self.dt, cal.nu_pk(energy), TAU)),
                     stream, round(dx/.05), mode]
        self.coeff = deck.coeff
        wp.synchronize_device(DEV)

    def compact(self, status):
        require(np.all((status >= 0) & (status < 3)), "invalid metric or collision state")
        ids = np.flatnonzero(status == 0).astype(np.int32)
        if self.live != len(ids):
            self.live = len(ids)
            self.ids = dev(ids, int) if self.live else None

    def advance(self, count):
        if self.live:
            wp.launch(push, dim=self.live, inputs=[self.ids, *self.args, count, *self.coeff], device=DEV)
            self.compact(self.status.numpy())

    def arrays(self):
        return dict(st=self.st.numpy().copy(), status=self.status.numpy().copy(), step=self.step.numpy().copy())


def fingerprint(arr):
    return digest(b"".join(arr[k].tobytes() for k in ("st", "status", "step")))


def ledger(energy, heats, bias):
    residual = BIRTH-energy-heats.sum(1)+bias
    se = float(residual.std(ddof=1)/np.sqrt(len(residual)))
    return dict(mean_keV=float(residual.mean()), se_keV=se, z=float(residual.mean()/se) if se else None)


def metrics(arr, birth=BIRTH):
    z, status = arr["st"], arr["status"]
    require(np.isfinite(z).all() and np.all((status >= 0) & (status <= 2)), "invalid paths")
    return dict(live=int((status == 0).sum()), lost=int((status == 1).sum()), handoff=int((status == 2).sum()),
                live_steps=int(arr["step"].astype(np.int64).sum()), max_drift=float(z[:, PEAK].max()/birth),
                ledger=ledger(z[:, E], z[:, Q], z[:, BIAS]) if birth == BIRTH else None)


def mesh_observables(arr):
    ew = np.where(arr["status"] == 1, arr["st"][:, E], 0.)
    return np.column_stack([arr["status"] == 1, ew/BIRTH, np.where(ew >= 1000., ew/BIRTH, 0.)])


def paired_shifts(a, b):
    delta = (mesh_observables(a)-mesh_observables(b))*100
    result = {}
    for col, name in zip(delta.T, ("hits", "gross", "hot")):
        se = float(col.std(ddof=1)/np.sqrt(len(col)))
        result[name] = dict(shift_points=float(col.mean()), se_points=se, upper_points=abs(float(col.mean()))+2*se)
    return result


def same(a, b):
    return all(a[k].tobytes() == b[k].tobytes() for k in ("st", "status", "step"))


def identity(deck, check):
    z = deck.physical(256)
    outputs = {}
    for k in (1, 16, 256, 4096):
        obj = Batch(deck, z)
        for start in range(0, 4096, k):
            if start % 256 == 0:
                check()
            obj.advance(k)
        outputs[k] = obj.arrays()
    local = Batch(deck, z)
    local.advance(1537)
    raw = snapshot(local.arrays(), "interrupted", 1537, 0.)
    for root in (CACHE, BACKUP):
        replace_checked(root/"identity-restart.npz", raw)
    previous, done, _ = restore((BACKUP/"identity-restart.npz").read_bytes(), "interrupted")
    reload = Batch(deck, z, saved=previous)
    reload.advance(4096-done)
    equal = {str(k): same(outputs[1], v) for k, v in outputs.items()}
    equal["restart"] = same(outputs[1], reload.arrays())
    return dict(passed=all(equal.values()), equal=equal, state_sha256=fingerprint(outputs[1]),
                counts=metrics(outputs[1]))


def summary_frozen(arr, labels, energy, horizon):
    t = np.where(arr["status"] == 1, arr["st"][:, T], np.inf).reshape(-1, 2)
    with np.load(audit.TRACES[energy]) as archive:
        hit = archive["ev"][:, 1].reshape(-1, 2)
        old = np.where(hit < 0, np.inf, hit)
    _, held = split_pairs(labels)
    rows = {}
    for name in NEAR:
        for part, ix in (("odd", held[name]), ("all", np.flatnonzero(labels == name))):
            def counts(x):
                return [int((x[ix] <= horizon*f).sum()) for f in FRACTIONS]
            rows[name+"_"+part] = dict(replay=counts(t), archive=counts(old))
    met = metrics(arr, energy)
    expected = {3500: [44, 104, 51, 102], 1000: [66, 141, 79, 165]}[energy]
    matches = all(v["replay"][-1] == v["archive"][-1] == mark for v, mark in zip(rows.values(), expected))
    return dict(passed=matches and met["max_drift"] <= 5.e-6, counts=rows, **met)


def run_bath(deck, check):
    n = 16384
    z = np.zeros((n, 6))
    z[:, 0] = BIRTH/TEMP
    st = dev(z)
    step = wp.zeros(n, dtype=int, device=DEV)
    for _ in range(256):
        check()
        wp.launch(uniform_bath, dim=n, inputs=[st, step, STREAM+1, 1024, *deck.coeff], device=DEV)
        wp.synchronize_device(DEV)
        if np.all(st.numpy()[:, 0] <= 1):
            break
    data = st.numpy()
    require(np.isfinite(data).all() and np.all(data[:, 0] > 0), "invalid uniform state")
    unresolved = int((data[:, 0] > 1).sum())
    ref = bath.exact_passage(TEMP, yh=1.)
    time_tau = step.numpy()/1024.
    heat_out = data[:, 2:5]
    ref_q = np.array(list(ref["heat_keV"].values()))
    qse = heat_out.std(0, ddof=1)/np.sqrt(n)
    relative_se = float(time_tau.std(ddof=1)/np.sqrt(n)/ref["mean_time_tau_star"])
    err = float(time_tau.mean()/ref["mean_time_tau_star"]-1)
    limits = np.maximum(.0025*BIRTH, 4*qse)
    diffs = heat_out.mean(0)-ref_q
    led = ledger(data[:, 0]*TEMP, heat_out, data[:, 5])
    passed = (unresolved == 0 and abs(err) <= max(.005, 4*relative_se) and
              np.all(abs(diffs) <= limits) and abs(ref["heat_total_keV"]-3490) <= 1.e-5 and abs(led["z"]) <= 4)
    return dict(passed=bool(passed), paths=n, unresolved=unresolved, exact=ref, time_tau=float(time_tau.mean()),
                relative_time_error=err, relative_time_limit=max(.005, 4*relative_se), ledger=led,
                heat_keV=heat_out.mean(0).tolist(), heat_errors_keV=diffs.tolist(), heat_limits_keV=limits.tolist())


def block(deck, initial, k, count, check, mode=SLOW, restart=None, **kw):
    """Measure stepping, host launch and compaction. Exclude reporting and file I/O."""
    state, done, elapsed = None, 0, 0.
    if restart and (CACHE/restart).exists():
        state, done, elapsed = restore((CACHE/restart).read_bytes(), restart.as_posix())
    b = Batch(deck, initial, mode=mode, saved=state, **kw)
    until_save = time.monotonic()+20

    def save():
        if restart:
            raw = snapshot(b.arrays(), restart.as_posix(), done, elapsed)
            for root in (CACHE, BACKUP):
                replace_checked(root/restart, raw)

    try:
        while done < count and b.live:
            check()
            target = min(count, done+max(k, 1024))
            before = time.perf_counter()
            while done < target and b.live:
                size = min(k, target-done)
                b.advance(size)
                done += size
            elapsed += time.perf_counter()-before
            if time.monotonic() >= until_save:
                save()
                until_save = time.monotonic()+20
    except (InterruptedError, TimeoutError):
        save()
        raise
    save()
    return b.arrays(), elapsed


def frozen(deck, energy, rel, check):
    with np.load(audit.STARTS) as ar:
        starts, labels = ar["S"], ar["labels"]
    sp = cal.species_at(energy)
    rows = orb.paired_states(deck.table, sp, starts)
    with np.load(audit.TRACES[energy]) as ar:
        require(np.array_equal(rows, ar["start"]), "T-347 states changed")
    initial = deck.initial(rows, energy)
    hz = th.TR_HORIZON_MS[energy]*.001
    total = math.ceil(hz/(th.TR_DT_M/sp["v"]))
    stream = th.STREAM0+20+th.TR_E.index(energy)
    result, sec = block(deck, initial, 1024, total, check, FROZEN, rel, stream=stream, energy=energy)
    return dict(seconds=sec, **summary_frozen(result, labels, energy, hz))


def invariants(deck, check):
    z = deck.physical(256)
    arr, sec = block(deck, z, 1024, 32768, check, FREE)
    conserved = np.array_equal(arr["st"][:, 4], z[:, 4])
    met = metrics(arr)
    met.pop("ledger")
    return dict(passed=conserved and met["max_drift"] <= 5.e-6, constant_moment=conserved, seconds=sec, **met)


def millisecond(dx=.1):
    return math.ceil(.001*cal.species_at(BIRTH)["v"]/dx)


def mesh(deck, directory, check):
    z = deck.physical(2188)
    count = millisecond()
    a, sa = block(deck, z, 1024, count, check, restart=directory/"coarse.npz", stream=STREAM+2)
    b, sb = block(deck, z, 1024, 2*count, check, restart=directory/"fine.npz", stream=STREAM+2, dx=.05)
    shifts = paired_shifts(a, b)
    coarse, fine = metrics(a), metrics(b)
    passed = all(rec["upper_points"] <= 1 for rec in shifts.values()) and all(
        abs(m["ledger"]["z"]) <= 3 and m["max_drift"] <= 5.e-6 for m in (coarse, fine))
    return dict(passed=passed, shifts=shifts, coarse=coarse, fine=fine, seconds=[sa, sb])


def sweep(deck, n, check):
    z = deck.physical(n)
    block(deck, z, 256, 256, check)
    medians, times = {}, {}
    for k in (1, 16, 256, 1024, 4096):
        if k == 4096 and medians["1024"] >= 1.8:
            break
        samples = []
        for _ in range(3):
            arr, sec = block(deck, z, k, 4096, check)
            samples.append(sec)
        times[str(k)] = samples
        medians[str(k)] = float(np.median(samples))
    best = min(medians, key=medians.get)
    return dict(passed=True, n=n, trials_s=times, median_s=medians, steps=4096, best_k=int(best),
                speedup=medians["1"]/medians[best])


# Timing surrogates live in a separate Warp module. Neither can advance a Batch.
coeff12 = wp.types.vector(length=12, dtype=wp.float64)
GRID = 16384


@wp.func(module="t395_tariff")
def reference_coeff(y: wp.vec3d, tv: wp.array2d(dtype=wp.float64), td: wp.array2d(dtype=wp.float64),
                    n: int, ds: wp.float64, total: wp.float64):
    s, x, z = y[0], y[1], y[2]
    h = wp.float64(1.0)/wp.float64(50000.0)
    axis = orb.axis8(tv, td, n, ds, total, s)
    f = orb.fld(axis, x, z)
    plus = orb.axis8(tv, td, n, ds, total, s+h)
    minus = orb.axis8(tv, td, n, ds, total, s-h)
    dsf = (orb.fld(plus, x, z)-orb.fld(minus, x, z))/(h+h)
    d1 = (orb.fld(axis, x+h, z)-orb.fld(axis, x-h, z))/(h+h)
    d2 = (orb.fld(axis, x, z+h)-orb.fld(axis, x, z-h))/(h+h)
    return coeff12(f[0], f[2], f[3], f[4], dsf[1], d1[1], d2[1],
                   d1[4]-d2[3], d2[2]-dsf[4], dsf[3]-d1[2], f[1], f[5])


@wp.kernel(module="t395_tariff", enable_backward=False)
def build_grid(start: int, tv: wp.array2d(dtype=wp.float64), td: wp.array2d(dtype=wp.float64),
               n: int, ds: wp.float64, total: wp.float64, grid: wp.array(dtype=coeff12)):
    i = start+wp.tid()
    y = wp.vec3d(wp.float64(i//289)*total/wp.float64(16384.0),
                 wp.float64((i//17)%17-8)*wp.float64(0.1875),
                 wp.float64(i%17-8)*wp.float64(0.1875))
    grid[i] = reference_coeff(y, tv, td, n, ds, total)


@wp.func(module="t395_tariff")
def lookup(y: wp.vec3d, total: wp.float64, grid: wp.array(dtype=coeff12)):
    zero = wp.float64(0.0)
    one = wp.float64(1.0)
    s = y[0]*wp.float64(16384.0)/total
    x = wp.clamp(y[1]/wp.float64(0.1875)+wp.float64(8.0), zero, wp.float64(16.0))
    z = wp.clamp(y[2]/wp.float64(0.1875)+wp.float64(8.0), zero, wp.float64(16.0))
    i = int(wp.floor(s))
    j = wp.min(int(x), 15)
    k = wp.min(int(z), 15)
    u = s-wp.float64(i)
    v = x-wp.float64(j)
    w = z-wp.float64(k)
    a = (i&16383)*289+j*17+k
    b = ((i+1)&16383)*289+j*17+k
    r0 = (grid[a]*(one-w)+grid[a+1]*w)*(one-v)+(grid[a+17]*(one-w)+grid[a+18]*w)*v
    r1 = (grid[b]*(one-w)+grid[b+1]*w)*(one-v)+(grid[b+17]*(one-w)+grid[b+18]*w)*v
    return r0*(one-u)+r1*u


@wp.kernel(module="t395_tariff", enable_backward=False)
def accuracy(st: wp.array2d(dtype=wp.float64), tv: wp.array2d(dtype=wp.float64),
             td: wp.array2d(dtype=wp.float64), n: int, ds: wp.float64, total: wp.float64,
             grid: wp.array(dtype=coeff12), exact: wp.array(dtype=coeff12), coarse: wp.array(dtype=coeff12)):
    i = wp.tid()
    y = wp.vec3d(st[i, 0], st[i, 1], st[i, 2])
    exact[i] = reference_coeff(y, tv, td, n, ds, total)
    coarse[i] = lookup(y, total, grid)


@wp.func(module="t395_tariff")
def proxy_rhs(y: wp.vec3d, vp: wp.float64, mu: wp.float64, bl: wp.float64, qm: wp.float64,
              stage: int, total: wp.float64, grid: wp.array(dtype=coeff12), local: coeff12, mode: int):
    # Keep data dependence on every intermediate position for the cheap ablation.
    c = local
    if mode == 1:
        c = lookup(y, total, grid)
    else:
        c[0] = local[0]+(y[0]+y[1]+y[2])*wp.float64(1.e-9)
    return guiding(vp, mu, bl, qm, stage, c[0], c[1], c[2], c[3],
                   wp.vec3d(c[4], c[5], c[6]), wp.vec3d(c[7], c[8], c[9]))


@wp.kernel(module="t395_tariff", enable_backward=False)
def costing(st: wp.array2d(dtype=wp.float64), bl: wp.float64, qm: wp.float64,
            dt: wp.float64, total: wp.float64, grid: wp.array(dtype=coeff12),
            local: wp.array(dtype=coeff12), mode: int, count: int):
    i = wp.tid()
    y = wp.vec3d(st[i, 0], st[i, 1], st[i, 2])
    vp = st[i, 3]
    mu = st[i, 4]
    f = local[i]
    two = wp.float64(2.0)
    half = dt*wp.float64(0.5)
    # Sum the endpoint values so all four stages and endpoint are live.
    audit_sum = wp.float64(0.0)
    for it in range(count):
        p, v = proxy_rhs(y, vp, mu, bl, qm, 1, total, grid, f, mode)
        p2, v2 = proxy_rhs(y+p*half, vp+v*half, mu, bl, qm, 2, total, grid, f, mode)
        p3, v3 = proxy_rhs(y+p2*half, vp+v2*half, mu, bl, qm, 3, total, grid, f, mode)
        p4, v4 = proxy_rhs(y+p3*dt, vp+v3*dt, mu, bl, qm, 4, total, grid, f, mode)
        y = y+(p+p2*two+p3*two+p4)*(dt/wp.float64(6.0))
        vp = vp+(v+v2*two+v3*two+v4)*(dt/wp.float64(6.0))
        if mode == 1:
            end = lookup(y, total, grid)
            audit_sum += end[10]+end[11]
    st[i, 0] = y[0]
    st[i, 1] = y[1]
    st[i, 2] = y[2]
    st[i, 3] = vp
    st[i, 6] = audit_sum


class Probes:
    """Costs on the original positions. No wall or collision updates in either probe."""
    def __init__(self, deck, z, check):
        tab = deck.table
        self.z = z
        self.n = len(z)
        self.grid = wp.empty(GRID*289, dtype=coeff12, device=DEV)
        self.local = wp.empty(self.n, dtype=coeff12, device=DEV)
        coarse = wp.empty(self.n, dtype=coeff12, device=DEV)
        self.total = wp.float64(tab["total"])
        args = [*deck.grid, tab["n"], wp.float64(tab["ds"]), self.total]
        t0 = time.perf_counter()
        for start in range(0, GRID*289, 32768):
            check()
            wp.launch(build_grid, dim=min(32768, GRID*289-start), inputs=[start, *args, self.grid], device=DEV)
            wp.synchronize_device(DEV)
        self.build = time.perf_counter()-t0
        wp.launch(accuracy, dim=self.n, inputs=[dev(z), *args, self.grid, self.local, coarse], device=DEV)
        orig, interp = self.local.numpy(), coarse.numpy()
        sealed = orb.field_host(deck.table, *z[:, :3].T)
        np.testing.assert_allclose(orig[:, [10, 11]], sealed[:, [1, 5]], rtol=1.e-12, atol=1.e-14)
        require(np.isfinite(interp).all(), "invalid interpolant at sampled positions")
        err = np.abs(interp-orig)
        beta = err[:, 10]/orig[:, 10]
        # A fixed position and magnetic moment isolate the kinetic energy error.
        effect = beta*(1-(z[:, 3]/deck.sp["v"])**2)
        self.error = dict(grid=[GRID, 17, 17], grid_bytes=GRID*289*96, build_s=self.build,
                          ds=tab["total"]/GRID, dx=.1875, points=self.n,
                          max_relative_B=float(beta.max()), p95_relative_B=float(np.quantile(beta, .95)),
                          max_relative_energy=float(effect.max()), exceed_energy=int((effect > 5.e-6).sum()),
                          max_absolute_radius_m=float(err[:, 11].max()), max_abs_coeff=err.max(0).tolist())
        self.args = [wp.float64(th.g2.BL), wp.float64(deck.sp["qm"]), wp.float64(.1/deck.sp["v"]),
                     self.total, self.grid, self.local]

    def measure(self, mode):
        state = dev(self.z)
        wp.synchronize_device(DEV)
        t0 = time.perf_counter()
        wp.launch(costing, dim=self.n, inputs=[state, *self.args, mode, 1024], device=DEV)
        wp.synchronize_device(DEV)
        elapsed = time.perf_counter()-t0
        require(np.isfinite(state.numpy()).all(), "nonfinite costing probe")
        return elapsed


def profile(deck, check):
    caps = cap_scenarios(deck, 2000.)
    for goal in (1, 3):
        scenarios = caps[str(goal)]
        require(scenarios["energy"]["width_points"] <= goal
                and scenarios["count"]["count_width_points"] <= goal
                and scenarios["energy"]["cap_s"] <= scenarios["count"]["cap_s"], f"inconsistent cap {scenarios}")
    z = deck.physical(2188)
    probes = Probes(deck, z, check)
    modes = dict(guiding=None, table=None, field=FIELD, bookkeeping=FREE, complete=SLOW, mixed=MIXED)
    samples = {name: [] for name in modes}
    # One full warm-up, then reverse alternate rounds to limit clock bias.
    for rep in range(-1, 7):
        for name in (modes if rep % 2 == 0 else reversed(modes)):
            check()
            if modes[name] is None:
                sec = probes.measure(int(name == "table"))
            else:
                _, sec = block(deck, z, 1024, 1024, check, modes[name])
            if rep >= 0:
                samples[name].append(sec)
    m = {key: float(np.median(vals)) for key, vals in samples.items()}
    s = m["complete"]
    return dict(passed=True, n=2188, steps=1024, samples_s=samples, median_s=m, interpolation=probes.error,
                fractions=dict(guiding=m["guiding"]/s, field=(m["field"]-m["guiding"])/s,
                               bookkeeping=(m["bookkeeping"]-m["field"])/s,
                               collisions=(s-m["bookkeeping"])/s),
                mixed_speedup=s/m["mixed"], table_speedup=s/(s-m["field"]+m["table"]))


def saturation(deck, n, check):
    # Short depth to bound any one dispatch on a display GPU. Keep the trial
    # entirely within the first 512 steps of the authorised timing block.
    z = deck.physical(n)
    limit = 64 if n == 65536 else 128 if n == 32768 else 256
    block(deck, z, 16, 16, check)
    results = {}
    for k in (16, limit):
        trials = []
        for _ in range(3):
            arr, sec = block(deck, z, k, 512, check)
            trials.append(sec)
        results[str(k)] = trials
    medians = {k: float(np.median(s)) for k, s in results.items()}
    best = min(medians, key=medians.get)
    elapsed = medians[best]
    met = metrics(arr)
    return dict(passed=True, n=n, steps=512, k=int(best), trials_s=results,
                lane_per_s=512/elapsed, live_steps_per_s=met["live_steps"]/elapsed,
                seconds_per_ms=elapsed*deck.sp["v"]*.001/(512*.1), **met)


def timed(deck, n, k, rel, check):
    z = deck.physical(n)
    block(deck, z, 256, 256, check)
    count = millisecond()
    data, sec = block(deck, z, k, count, check, restart=rel)
    met = metrics(data)
    require(met["live"] > 0, "timing batch depleted")
    sim_ms = 1000*count*.1/deck.sp["v"]
    return dict(passed=True, n=n, k=k, steps=count, seconds=sec, sim_ms=sim_ms, seconds_per_ms=sec/sim_ms,
                live_steps_per_s=met["live_steps"]/sec, per_initial_per_s=met["live_steps"]/n/sec,
                lane_per_s=count/sec, **met)


def cap_scenarios(deck, sparse):
    """Invert T-394's mean clock at each saved birth radius for a planning proxy."""
    from scipy.integrate import cumulative_trapezoid
    from scipy.special import erfcx
    clock = read(DESK)["closing_desk"]["clock"]["30"]
    u0 = np.sqrt(BIRTH/TEMP)
    u = np.linspace(u0, 1., 65537)
    c = th.ta.aggregate(u)[:, 1]
    t = TAU*cumulative_trapezoid((1+np.sqrt(np.pi)*erfcx(u)/(2*u))/(u*c), -u, initial=0)
    dt = .1/deck.sp["v"]
    steps = TAU/dt*cumulative_trapezoid((1+1/u**2)/(u0*c), -u, initial=0)
    density = 1-((deck.births[:, 1]**2+deck.births[:, 2]**2)/th.A**2)**2
    require(len(density) == 65536 and np.all(density > 0), "unexpected saved radii")
    require(np.allclose([t[-1], (t[-1]/density).mean(), steps[-1]],
                        [clock["peak_s"], clock["birth_mean_s"], clock["peak_steps_speed"]], rtol=1.e-8),
            "cap quadrature failed to reproduce T-394")

    def data(cap):
        local = cap*density
        # Test equality against the same quotient used for the order
        # statistic. Multiplication back can put that one row a bit below.
        live = cap < t[-1]/density
        energy = np.where(live, (np.interp(local, t, u)/u0)**2, 0.)
        work = np.interp(local, t, steps)/density
        return dict(cap_s=float(cap), live=int(live.sum()), width_points=float(100*energy.mean()),
                    count_width_points=float(100*live.mean()), fixed_h=float(cap/dt/sparse/3600),
                    speed_h=float(work.max()/sparse/3600),
                    hot_now_points=float(100*np.mean(energy*(energy*BIRTH >= 1000.))))
    estimates = {}
    for points in (1, 3):
        low = 0.
        high = float(np.quantile(t[-1]/density, 1-points/100, method="higher"))
        count = data(high)
        for _ in range(36):
            mid = (low+high)/2
            if data(mid)["width_points"] <= points:
                high = mid
            else:
                low = mid
        estimates[str(points)] = dict(energy=data(high), count=count)
    for hours in (12, 24):
        estimates[str(hours)+"h"] = data(dt*sparse*3600*hours)
    return estimates


GAP = (9216, 10240, 11264, 12288, 14336, 16384, 24576)


def price(deck, results):
    prior = read(DESK)["closing_desk"]
    clock = prior["clock"]["30"]
    sparse = results["time256"]["lane_per_s"]
    normal = results["time2188"]["lane_per_s"]
    rate = results["time2188"]["live_steps_per_s"]
    rows = {}
    for n in (256, 547, 2188):
        fac = prior["hours"][str(n)]["median_max_inverse"]
        rows[str(n)] = dict(median_max_inverse=fac)
        for step in ("fixed", "speed"):
            work = clock["mean_steps_"+step]*n/rate/3600
            tail = clock["peak_steps_"+step]*fac/3600
            rows[str(n)][step] = dict(work_hours=work, hours=max(work, tail/sparse),
                                      sensitivity_hours=max(work, tail/normal))
    shares = results["profile"]
    spread = prior["planning_variance"]
    for n in (256, 547, 2188):
        row = rows[str(n)]
        row["margin_points"] = [float(200*sd/np.sqrt(n)) for sd in spread["sigma_envelope"]]
        row["hot_margin_points"] = [float(200*sd/np.sqrt(n)) for sd in spread["hot_sigma_envelope"]]
        row["table_fixed_h"] = row["fixed"]["hours"]/shares["table_speedup"]
        row["table_speed_h"] = row["speed"]["hours"]/shares["table_speedup"]
        row["mixed_fixed_h"] = row["fixed"]["hours"]/shares["mixed_speedup"]
    scale = {}
    for n in (256, 2188, 3072, 4096, 5120, 6144, 7168, 8192, *GAP, 32768, 65536):
        # Use the best 4096-step median for the original sweep, and best
        # 512-step median for the extra short probes.
        name = str(n)
        if "sweep"+name in results:
            rate = 4096/min(results["sweep"+name]["median_s"].values())
        else:
            rate = results["probe"+name]["lane_per_s"]
        scale[name] = rate
    threshold = next((int(n) for n, v in scale.items() if v <= .8*scale["256"]), None)
    return dict(passed=True, hours=rows, speedup_vs_2000=normal/2000, fixed_in_12=rows["2188"]["fixed"]["hours"] <= 12,
                fixed_in_24=rows["2188"]["fixed"]["hours"] <= 24,
                first_20pct_drop=threshold, lane_per_s=scale, caps=cap_scenarios(deck, sparse))


EDGE = (8193, 8448, 8449, 8704, 8705, 8960, 8961)
STAGES = dict(identity=["identity"], frozen=["f3500", "f1000"], controls=["invariants", "bath", "mesh"],
              profile=["profile", "sweep256", "sweep2188", "sweep8192",
                       *("probe"+str(n) for n in (3072, 4096, 5120, 6144, 7168, 32768, 65536))],
              timing=[*("probe"+str(n) for n in GAP), "time256", "time2188", "time8192", "price"],
              edge=[*("probe"+str(n) for n in EDGE), "boundary"])


def solve(key, deck, directory, prior, check):
    if key == "identity":
        return identity(deck, check)
    if key.startswith("f"):
        return frozen(deck, int(key[1:]), directory/(key+".npz"), check)
    if key == "invariants":
        return invariants(deck, check)
    if key == "bath":
        return run_bath(deck, check)
    if key == "mesh":
        return mesh(deck, directory, check)
    if key.startswith("sweep"):
        return sweep(deck, int(key[5:]), check)
    if key == "profile":
        return profile(deck, check)
    if key.startswith("probe"):
        return saturation(deck, int(key[5:]), check)
    if key.startswith("time"):
        return timed(deck, int(key[4:]), prior["sweep"+key[4:]]["best_k"], directory/(key+".npz"), check)
    if key == "boundary":
        rates = {int(n): rate for n, rate in prior["price"]["lane_per_s"].items()}
        rates.update({n: prior["probe"+str(n)]["lane_per_s"] for n in EDGE})
        limit = .8*rates[256]
        first = min(n for n, rate in rates.items() if rate <= limit)
        last = max(n for n in rates if n < first)
        return dict(passed=True, threshold=limit, first_20pct_drop=first, previous_n=last,
                    lane_per_s={str(n): rates[n] for n in sorted(rates)})
    require(key == "price", "unknown task")
    return price(deck, prior)


def inputs():
    inputs = sources([HERE, TESTS, BIRTHS, audit.STARTS, *audit.TRACES.values(), DESK, th.HERE,
                      ROOT/"notes/t390_t392_reopening_tests.md",
                      *(HERE.with_name(name+".py") for name in ("t271_paths", "t276_alpha", "t292_geometry",
                        "t293_orbits", "t297_alpha_te", "t307_calibrate", "t307_alpha_band", "t383_bend_alpha_checks",
                        "t385_straight_throat_rate", "t390_straight_throat_dwell"))])
    parent = read(DESK)["validate"]["sources"]
    for name, value in inputs.items():
        if name in parent and not name.startswith("notes/"):
            require(parent[name] == value, "sealed input changed: "+name)
    return inputs


def previous(stage, after, src):
    idx = list(STAGES).index(stage)
    require(re.fullmatch("[a-f0-9]{40}", after or ""), "full preceding commit required")

    def git(*args):
        return subprocess.check_output(["git", *args], cwd=ROOT,
                                       creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))

    git("merge-base", "--is-ancestor", after, "origin/main")
    raw = git("show", after+":"+OUT.relative_to(ROOT).as_posix())
    prior = json.loads(raw)
    if idx == 0:
        require(after == "6c9dc066c8ed42ed3587e54c57cc6daa23315408" and raw == OUT.read_bytes()
                and "diagnosis" in prior and not prior["passed"], "preserve previous scored gates")
        first = prior.pop("first_attempt")
        return dict(test="T-395", plan_commit=PLAN, sources=src, units={}, stages={},
                    first_attempt=first, second_attempt=prior)
    if stage in ("profile", "timing", "edge"):
        # Only the post-control timing and pricing code may change. Keep the
        # exact source identities used at scoring in the combined result.
        name = HERE.relative_to(ROOT).as_posix()
        old = git("show", after+":"+name).replace(b"\r\n", b"\n")
        new = HERE.read_bytes().replace(b"\r\n", b"\n")
        cut = {"profile": b"def profile(", "timing": b"def price(", "edge": b"STAGES = dict"}[stage]
        require(new.startswith(old.split(cut)[0]), "validated code changed")
        prior[{"profile": "control_sources", "timing": "profile_sources", "edge": "timing_sources"}[stage]] = prior["sources"].copy()
        prior["sources"][name] = src[name]
    # A new T-396 result was added to the shared note after controls.
    # Keep the entire brief through T-395 byte-identical, including its rules.
    note = "notes/t390_t392_reopening_tests.md"
    if stage in ("profile", "timing", "edge") and prior["sources"][note] != src[note]:
        original = git("show", after+":"+note)
        current = (ROOT/note).read_bytes()
        require(digest(original) == prior["sources"][note] and
                original.split(b"## T-396")[0] == current.split(b"## T-396")[0],
                "T-395 brief changed")
        prior["sources"][note] = src[note]
    require(prior["last_stage"] == list(STAGES)[idx-1] and prior["passed"] and prior["plan_commit"] == PLAN
            and prior["sources"] == src and OUT.read_bytes() == raw, "missing pass or inputs changed")
    return prior


def run():
    from opentrap.runctl import RunReporter, Phase, PauseRequest, lower_priority
    import os
    start = time.monotonic()
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=STAGES)
    parser.add_argument("--after")
    args = parser.parse_args()
    stage = args.stage
    src = inputs()
    doc = previous(stage, args.after, src)
    manifest = dict(stage=stage, plan_commit=PLAN, after=args.after, sources=src)
    ident = digest(encode(manifest))
    directory = Path(stage)/ident
    keys = STAGES[stage]
    require(Path(MIRROR.anchor).is_dir(), "D mirror unavailable")
    rep = RunReporter(title="T-395 direct slowing "+stage, uses_gpu=True, workers=1, workers_max=1,
                      run_key="t395-"+stage+"-"+ident[:12], artifacts={"result": OUT},
                      resume_argv=[sys.executable, "-X", "utf8", str(HERE), *sys.argv[1:]])
    rep.plan([Phase(stage, keys=keys, weights_quality="prior")])
    meter = CACHE/"budget.json"
    used = read(meter)["seconds"] if meter.exists() else 0.
    limit = min(1080., 5230.-used)

    def check():
        if time.monotonic()-start >= limit:
            raise TimeoutError("T-395 stage time cap, saved current block")
        if pause.requested() or rep.control().pause:
            raise InterruptedError

    try:
        check()
        wp.init()
        verify_rng(DEV)
        deck = Deck()
        if stage == "identity":
            import pytest
            os.environ["T395_GPU_TESTS"] = "1"
            require(pytest.main(["-q", str(TESTS)]) == 0, "identity tests failed")
        for root in (CACHE, BACKUP):
            commit(root/directory/"manifest.json", encode(manifest))
        for key in keys:
            check()
            path = directory/(key+".json")
            cached = (CACHE/path).exists()
            if cached:
                result = read(CACHE/path)
            else:
                rep.unit_started(stage, key)
                rep.set_activity(key)
                t0 = time.monotonic()
                result = solve(key, deck, directory, doc["units"], check)
                result["unit_seconds"] = time.monotonic()-t0
                result["identity"] = ident
                commit(CACHE/path, encode(result))
            require(result["identity"] == ident, "wrong cached result")
            commit(BACKUP/path, encode(result))
            doc["units"][key] = result
            print(key, result, flush=True)
            rep.unit_done(stage, key, already=cached)
            if not result["passed"]:
                break
        checked(manifest)
        doc.update(last_stage=stage, passed=result["passed"], pilot=None, production=None)
        doc["stages"][stage] = dict(after=args.after, identity=ident, elapsed_s=time.monotonic()-start,
                                    device=wp.get_device(DEV).name, warp=wp.__version__)
        for root in (CACHE, BACKUP):
            commit(root/directory/"result.json", encode(doc))
        replace_checked(OUT, encode(doc))
    except InterruptedError:
        rep.close("paused", "Resume from the last saved block")
        return 3
    except Exception as exc:
        rep.close("failed", str(exc))
        raise
    finally:
        replace_checked(meter, encode(dict(seconds=used+time.monotonic()-start)))
    rep.close("finished", "Stage complete" if doc["passed"] else "Stopped at "+key)
    return 0


if __name__ == "__main__":
    sys.modules.setdefault(HERE.stem, sys.modules[__name__])
    raise SystemExit(run())
