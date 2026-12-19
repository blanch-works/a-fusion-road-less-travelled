"""T-391 linked-mirror vacuum well. Run via Rule W, --slot cpu --self-reporting.

The scoring and search contract is in findings/t391_linked_mirror_well.md.
FP64 on the CPU throughout. Only the short proxy and return-map traces need
a compiled loop. The section fits, flux, currents and final scores use T-373.
"""
import argparse
import json
import os
from pathlib import Path
import sys
from time import monotonic, process_time

import numpy as np
from scipy.stats import qmc

if __name__ == "__main__":
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
import warp as wp

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import t373_linked_mirror_search as lm  # noqa: E402
from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority  # noqa: E402

LOG = lm.ROOT / "logs/t391"
OUT = lm.ROOT / "findings/t391_linked_mirror_well.json"
RATIOS = ("R3", "R4", "R6", "R8")
A_CAP, B_CAP = 7200, 9000
F = wp.float64
V = wp.vec4d
STEPS = dict(h=.05, d=.02, xi0=.03, iota=.02, delta=.05, so=.05, se=.10, cs=.025,
             c2=.05, s2=.05, c3=.05, s3=.05, c4=.05, s4=.05, bc=.025, bs=.025,
             jic=.025, jis=.025, joc=.025, jos=.025, ic3=.025, is3=.025, oc3=.025, os3=.025)
BOX = dict(lm.BOX, h=(.2, .5), d=(-.03, .06), xi0=(.18, .48), iota=(.05, .26),
           se=(.8, 1.4), s2=(-.4, .2))
for key in STEPS.keys()-BOX.keys():
    extent = .2 if key in ("s3", "c4", "s4") else .15 if key in ("bc", "bs") else .3
    BOX[key] = (-extent, extent)


class Target(lm.Target):
    """Additional harmonics act only on coils. Target surface stays unchanged."""

    def section(self, l, th, off=0., coil=None):
        base = super().section(l, th, off, coil)
        if coil is None:
            return base
        l = np.atleast_1d(l)
        p, tangent, _ = self.frame(l)
        _, _, W = self.shape(l)
        lh = np.mod(l, lm.L0/2)
        Ji = np.exp(-((lh-lm.LS)/lm.JOIN_W)**2)
        Jo = np.exp(-(np.minimum(lh, lm.L0/2-lh)/lm.JOIN_W)**2)
        # Unshifted, unwarped ellipse including T-373's triangular term.
        raw = super().section(l, th, off, dict(lm.DEFAULT_GEOM, se=coil["se"], so=coil["so"]))
        g = self.P
        c, s = np.cos(3*th), np.sin(3*th)
        radial = (W[:, None]*(g.get("bc", 0.)*c+g.get("bs", 0.)*s)
                  + Ji[:, None]*(g.get("ic3", 0.)*c+g.get("is3", 0.)*s)
                  + Jo[:, None]*(g.get("oc3", 0.)*c+g.get("os3", 0.)*s))
        axial = lm.A0*W[:, None]*(g.get("s3", 0.)*s + g.get("c4", 0.)*np.cos(4*th)
                                  + g.get("s4", 0.)*np.sin(4*th))
        return base + radial[..., None]*(raw-p[:, None]) + axial[..., None]*tangent[:, None]


def fit(P, segments=64):
    """Adapted from T-373 fit. Supply the extended target without changing the original module."""
    T = Target(P)
    k, volume = lm.scale_k(T)
    paths, _ = lm.coil_paths(T, k, segments, P)
    N, M, L = lm.N_STATIONS, lm.N_THETA, lm.NPAIR
    la = (np.arange(N)+.5)/N*lm.L0/2
    pa, ta, _ = T.frame(la)
    Ba = T.B0(la)
    th = 2*np.pi*np.arange(M)/M
    S = T.section(la, th)
    eps = 1e-4
    dl = (T.section(la+eps, th)-T.section(la-eps, th))/(2*eps)
    dt = (T.section(la, th+eps)-T.section(la, th-eps))/(2*eps)
    nrm = np.cross(dl, dt)
    nrm /= np.linalg.norm(nrm, axis=-1)[..., None]
    G = lm.responses(paths, np.concatenate([pa, S.reshape(-1, 3)]))
    Iu = P["R"]*lm.L0/(56*lm.MU0)
    Gax = G[:, :N]/Ba[None, :, None]
    Gn = np.einsum("pjk,jk->pj", G[:, N:], nrm.reshape(-1, 3))/np.repeat(Ba, M)[None]
    D = (np.roll(np.eye(L), -1, 1)-np.eye(L))/Iu
    A = np.concatenate([Gax.transpose(1, 2, 0).reshape(-1, L)*np.sqrt(1/N),
                        Gn.T*np.sqrt(10/(N*M)), D*np.sqrt(1e-4/L)])*Iu
    b = np.concatenate([ta.reshape(-1)*np.sqrt(1/N), np.zeros(N*M+L)])
    x, _ = lm.nnls(A, b, maxiter=2000)
    I = x*Iu
    Bax = np.einsum("p,pjk->jk", I, G[:, :N])
    err = np.linalg.norm(Bax-Ba[:, None]*ta, axis=1)/Ba
    Bn = np.einsum("p,pj->j", I, Gn)
    field = lm.fa.Coils(lm.pair_coils(paths, I))
    Bf = np.linalg.norm(field(T.frame((np.arange(512)+.5)/512*lm.L0/2)[0]), axis=1)
    fine, _ = lm.coil_paths(T, k, 256, P)
    geom = lm.geometry_checks(T, fine, k)
    geom.pop("plasma_distance_per_coil_m")
    row = dict(P=P, axis_rms=float(np.sqrt(np.mean(err**2))), normal_rms=float(np.sqrt(np.mean(Bn**2))),
               R_meas=float(Bf.max()/Bf.min()), peak=float(abs(Bf.max()/P["R"]-1)), **geom)
    return row, field, T, k, volume, I


def starts():
    leaders = {c["group"]: c["P"] for c in lm.b_candidates()}
    draws = qmc.Sobol(d=len(STEPS), scramble=True, seed=391).random_base2(5)
    for i, name in enumerate(RATIOS):
        p = dict(R=leaders[name]["R"], **{k: leaders[name].get(k, 0.) for k in STEPS})
        yield name, p
        for j, u in enumerate(draws[i*8:(i+1)*8]):
            step = .5 if j < 4 else 1.
            yield f"{name}-sobol{j}", dict(R=p["R"], **{
                k: float(np.clip(p[k]+step*(2*x-1)*STEPS[k], *BOX[k])) for k, x in zip(STEPS, u)})


# Same segment positions, tangents and current factors as T-370 Coils.
# Four independent lanes of the direct sum. Reduction order differs from numpy.
@wp.func
def rhs(src: wp.array2d(dtype=V), p: V):
    bx = V(F(0.0))
    by = V(F(0.0))
    bz = V(F(0.0))
    for j in range(src.shape[1]):
        x = V(p[0]) - src[0, j]
        y = V(p[1]) - src[1, j]
        z = V(p[2]) - src[2, j]
        r2 = wp.cw_mul(x, x) + wp.cw_mul(y, y) + wp.cw_mul(z, z)
        r = V(wp.sqrt(r2[0]), wp.sqrt(r2[1]), wp.sqrt(r2[2]), wp.sqrt(r2[3]))
        fac = wp.cw_div(V(F(1.0)), wp.cw_mul(r2, r))
        x, y, z = wp.cw_mul(fac, x), wp.cw_mul(fac, y), wp.cw_mul(fac, z)
        sx, sy, sz = src[3, j], src[4, j], src[5, j]
        bx += wp.cw_mul(z, sy) - wp.cw_mul(y, sz)
        by += wp.cw_mul(x, sz) - wp.cw_mul(z, sx)
        bz += wp.cw_mul(y, sx) - wp.cw_mul(x, sy)
    ones = V(F(1.0))
    b = wp.vec3d(wp.dot(bx, ones), wp.dot(by, ones), wp.dot(bz, ones))
    return V(b[0], b[1], b[2], F(1.0)) / wp.length(b)


@wp.func
def advance(src: wp.array2d(dtype=V), p: V, h: F, a: V):
    b = rhs(src, p + (F(0.5)*h)*a)
    c = rhs(src, p + (F(0.5)*h)*b)
    d = rhs(src, p + h*c)
    return p + (h/F(6.0))*(a + F(2.0)*b + F(2.0)*c + d)


@wp.kernel(enable_backward=False)
def integrate(src: wp.array2d(dtype=V), h: F, limit: int, goal: int,
              x: wp.array(dtype=V), arc: wp.array(dtype=F), counts: wp.array(dtype=int),
              lost: wp.array(dtype=int), crosses: wp.array2d(dtype=V)):
    # T-373 trace, forwards only. Keep the unsplit RK4 trajectory after
    # recording the crossing. Each period ends at the other straight centre.
    i = wp.tid()
    p = x[i]
    length = arc[i]
    n = counts[i]
    for k in range(limit):
        if n >= goal or lost[i] != 0:
            break
        a = rhs(src, p)
        pn = advance(src, p, h, a)
        if not wp.isfinite(pn) or F(1.0)/a[3] > F(40.0) or wp.abs(pn[2]) > F(2.0):
            lost[i] = 1
            break
        if p[0]*pn[0] < F(0.0):
            t = h*p[0]/(p[0]-pn[0])
            mid = advance(src, p, t, a)
            t -= mid[0]/rhs(src, mid)[0]
            hit = advance(src, p, t, a)
            q = wp.abs(hit[1])-F(1.2)
            crosses[i, n] = V(q, hit[2], length+t, hit[3])
            n += 1
            if q*q + hit[2]*hit[2] > F(0.36):
                lost[i] = 1
        p = pn
        length += h
    counts[i] = n
    x[i] = p
    arc[i] = length


class Map:
    """T-373 half-turn integration with pause points. Locations are section q."""

    def __init__(self, field, check=lambda: None):
        self.field, self.check = field, check
        data = np.vstack((field.x, field.s)).reshape(6, -1, 4)
        self.src = wp.array(data, dtype=V, device="cpu")

    def trace(self, q, goal, steps, ckpt=None):
        p = lm.q_to_xyz(q)
        m = len(p)
        data = dict(x=np.column_stack((p, np.zeros(m))), arc=np.zeros(m),
                    n=np.zeros(m, np.int32), lost=np.zeros(m, np.int32),
                    cross=np.full((m, goal, 4), np.nan))
        it = 0
        if ckpt and ckpt.exists():
            with np.load(ckpt) as z:
                if not (np.array_equal(z["p"], p) and int(z["steps"]) == steps and int(z["goal"]) == goal):
                    raise ValueError("incompatible return-map checkpoint")
                data = {k: z[k] for k in data}
                it = int(z["it"])
        arrays = [wp.array(a, dtype=dt, device="cpu", copy=False)
                  for a, dt in zip(data.values(), (V, F, int, int, V))]

        def save():
            if ckpt:
                tmp = ckpt.with_suffix(".part.npz")
                np.savez(tmp, **data, p=p, steps=steps, goal=goal, it=it)
                tmp.replace(ckpt)

        limit = int(goal*steps*1.6)+16
        last = monotonic()
        try:
            while it < limit and np.any((data["lost"] == 0) & (data["n"] < goal)):
                self.check()
                batch = min(limit-it, max(64, 8192//m))
                wp.launch(integrate, dim=m, device="cpu",
                          inputs=[self.src, lm.L0/2/steps, batch, goal, *arrays])
                it += batch
                if ckpt and monotonic()-last > 15:
                    save()
                    last = monotonic()
        finally:
            save()
        return dict(n=data["n"], lost=(data["lost"] != 0) | (data["n"] < goal), cross=data["cross"])

    def fixed(self, steps=512, start=(0., 0.)):
        # Central differences and Newton tolerance from T-373 fixed_point.
        q = np.array(start, float)
        d = 1e-5
        for _ in range(12):
            tr = self.trace(q + np.array([[0., 0.], [d, 0.], [-d, 0.], [0., d], [0., -d]]), 1, steps)
            if tr["lost"].any():
                return dict(found=False, reason="lost")
            a = tr["cross"][:, 0]
            J = np.column_stack((a[1, :2]-a[2, :2], a[3, :2]-a[4, :2]))/(2*d)
            res = float(np.linalg.norm(a[0, :2]-q))
            if res < 1e-11:
                break
            try:
                q -= np.linalg.solve(J-np.eye(2), a[0, :2]-q)
            except np.linalg.LinAlgError:
                return dict(found=False, reason="singular")
            if np.linalg.norm(q) > lm.R_LOST:
                return dict(found=False, reason="diverged")
        if res >= 1e-7:
            return dict(found=False, reason="Newton residual", residual=res)
        half, det = float(np.trace(J)/2), float(np.linalg.det(J))
        return dict(found=True, q=q.tolist(), residual=res, J=J.tolist(), det_J=det,
                    iota_axis_abs=float(np.arccos(half)/np.pi) if abs(half) < 1 else None,
                    U0=float(2*a[0, 3]))


def s_per_f(J, bx):
    return bx*abs(J[0, 1])/np.sqrt(np.linalg.det(J)-(np.trace(J)/2)**2)


def proxy(tracer, fp):
    """One local flux measurement. The reference wells never enter here."""
    out = dict(attempts=[], well=None)
    if fp.get("iota_axis_abs") is None:
        return out
    q = np.array(fp["q"])
    bx = tracer.field(lm.q_to_xyz(q))[0, 0]
    scale = s_per_f(np.array(fp["J"]), bx)
    if not np.isfinite(scale) or scale <= 0:
        return out
    f = 0.9/scale
    for circuits in (16, 64, 64, 64, 64):
        start = q + [0., lm.A0*np.sqrt(f)]
        tr = tracer.trace(start, 2*circuits, 256)
        row = dict(circuits=circuits, f=float(f), crossings=int(tr["n"][0]))
        out["attempts"].append(row)
        if tr["lost"][0]:
            return out
        cross = tr["cross"][0]
        surf, cl, cover, io = lm.surface_fit(np.vstack([start, cross[:, :2]]), q)
        s = lm.flux_area(tracer.field, q, surf)[0]/lm.PHI_T
        row.update(s=s, closure=cl/lm.A0, cover=cover, iota=abs(io))
        if not np.isfinite(s) or s <= 0 or not cover:
            return out
        if circuits == 64 and abs(s-.9) <= .002:
            if cl/lm.A0 < lm.GATES_B["closure"]:
                U = float(cross[-1, 3]/circuits)
                out.update(s=s, U=U, well=1-U/fp["U0"], edge=abs(io), closure=cl/lm.A0)
            return out
        f *= .9/s
    return out


def validation_score(w, ref):
    sign = bool(w is not None and np.sign(w) == np.sign(ref))
    err = None if w is None else abs(w-ref)*100
    return dict(reference=ref, same_sign=sign, error_points=err, passed=sign and err <= .15)


def geometry_marks(row):
    return dict(axis_rms=row["axis_rms"] <= .05, normal_rms=row["normal_rms"] <= .025,
                peak=row["peak"] <= .04, ratio=2.8 <= row["R_meas"] <= 8.2,
                filament=row["filament_to_plasma_min_m"] >= 1.2,
                separation=row["separation_min_m"] >= .4, curvature=row["curvature_radius_min_m"] >= .3,
                winding=row["monotone_sections"])


def transform_ok(x):
    return x is not None and .08 <= abs(x) <= .32


def assess(row, fp, p):
    row.update(fixed=fp, proxy=p)
    ia, ie = fp.get("iota_axis_abs"), p.get("edge")
    marks = dict(**geometry_marks(row), axis_transform=transform_ok(ia), edge_transform=transform_ok(ie),
                 proxy_well=p.get("well") is not None and p["well"] >= .003)
    row.update(marks=marks, feasible=all(v for k, v in marks.items() if k != "proxy_well"),
               qualifies=all(marks.values()))
    return row


def score(row):
    if row["feasible"]:
        return 0, -row["proxy"]["well"]
    if not all(geometry_marks(row).values()):
        return 3, sum(max(0., x-1) for x in (
            row["axis_rms"]/.05, row["normal_rms"]/.025, row["peak"]/.04,
            row["R_meas"]/8.2, 2-row["R_meas"]/2.8, 2-row["filament_to_plasma_min_m"]/1.2,
            2-row["separation_min_m"]/.4, 2-row["curvature_radius_min_m"]/.3,
            2-int(row["monotone_sections"])))
    ia = row["fixed"].get("iota_axis_abs")
    if ia is None:
        return 2, 1.
    # Only trace off-axis when the axis is feasible. An unresolved edge
    # gets a full unit penalty on this tier.
    ie = row["proxy"].get("edge")
    excess = lambda x: max(0., 1-x/.08, x/.32-1)
    return 1, excess(ia) + (excess(ie) if ie is not None else float(transform_ok(ia)))


def evaluate(P, check, known=None):
    row, field, *_ = fit(P)
    fp, p = {}, {}
    if known is not None:
        if any(P[k] != known["P"].get(k, 0.) for k in P):
            raise ValueError("different leader")
        fp, p = known["fixed"], known["proxy"]
    elif all(geometry_marks(row).values()):
        mp = Map(field, check)
        fp = mp.fixed()
        if transform_ok(fp.get("iota_axis_abs")):
            p = proxy(mp, fp)
    return assess(row, fp, p)


def distinct(x, y):
    return (x["R"] != y["R"] or
            any(abs(x[k]-y[k]) >= step-1e-12 for k, step in STEPS.items()))


def select(rows, verify):
    eligible = sorted((r for r in rows if r["qualifies"]), key=score)
    chosen = []
    for different_R in (True, False):
        for row in eligible:
            if different_R and any(row["P"]["R"] == c["P"]["R"] for c in chosen):
                continue
            if not all(distinct(row["P"], c["P"]) for c in chosen):
                continue
            result = verify(row)
            if result["passed"]:
                chosen.append(dict(row, verification=result))
            if len(chosen) == 3:
                return sorted(chosen, key=score)
    return sorted(chosen, key=score)


def finalist(P, check):
    out = {}
    for n in (128, 256):
        check()
        r, field, T, k, _, I = fit(P, n)
        r.pop("P")
        out[str(n)] = r
        if n == 128:
            out["field_error"] = lm.field_model_check(T, k, P, I)
            paths = lm.coil_paths(T, k, n, P)[0]
            eng = lm.engineering(T, paths, I, k, r["R_meas"], P)
            out["engineering"] = {key: eng[key] for key in ("peak_current_MA", "total_conductor_MAm", "coil_length_m")}
    out["passed"] = all(all(geometry_marks(out[str(n)]).values()) for n in (128, 256))
    return out


def trial_key(p):
    return lm.digest(json.dumps(p, sort_keys=True).encode())[:16]


def search(job):
    validation = validation_gate()
    seen, leaders = {}, {}
    trials = job.rows

    def trial(p, label):
        uid = trial_key(p)
        if uid in seen:
            return seen[uid]
        key = f"trial{len(seen):03d}"
        if key in trials and trials[key]["P"] != p:
            raise ValueError(f"resume mismatch at {key}")
        row = job.unit(key, lambda: dict(evaluate(p, job.check, validation["rows"].get(label)),
                                         key=key, label=label))
        seen[uid] = row
        say(f"{key} {label} W={row['proxy'].get('well')} score={score(row)} "
            f"{row['cpu_s']:.2f} s, total {job.used():.1f} s")
        return row

    def improve(name, p, label):
        r = trial(p, label)
        if name not in leaders or score(r) < score(leaders[name]):
            leaders[name] = r

    def move(name, change, label):
        base = leaders[name]["P"]
        new = dict(base)
        for k, d in change.items():
            new[k] = float(np.clip(base[k]+d, *BOX[k]))
        improve(name, new, label)
        return leaders[name]["P"] != base

    def sweeps():
        for label, p in starts():
            improve(label[:2], p, label)
        for sweep, scale in enumerate((1., .5), 1):
            for name in RATIOS:
                old = leaders[name]["P"]
                for k, step in STEPS.items():
                    for sign in (1, -1):
                        if job.used() >= job.cap-120:
                            return "finalist reserve"
                        if move(name, {k: scale*sign*step}, f"{name} sweep{sweep} {k} {sign:+d}"):
                            break
                new = leaders[name]["P"]
                if new != old:
                    move(name, {k: new[k]-old[k] for k in STEPS}, f"{name} extend{sweep}")
        return "sweeps complete"

    def verify(row):
        return job.unit("verify-"+row["key"], lambda: finalist(row["P"], job.check))

    end = sweeps()
    promoted = select(seen.values(), verify)
    job.state.update(stopped=end, leaders=leaders, promoted=promoted)
    job.checkpoint()
    summary = dict(cpu_s=job.state["cpu_s"], stopped=end, leaders=leaders, promoted=promoted,
                   n_trials=len(seen), n_feasible=sum(r["feasible"] for r in seen.values()),
                   n_qualify=sum(r["qualifies"] for r in seen.values()),
                   n_proxy=sum(r["proxy"].get("well") is not None for r in seen.values()),
                   starts=list(seen.values())[:36],
                   trials=[dict(key=r["key"], label=r["label"], P=r["P"], feasible=r["feasible"],
                                well=r["proxy"].get("well")) for r in seen.values()][36:])
    save_json(OUT, dict(validation=validation, stageA=summary))
    say(f"{end}, {len(seen)} trials, promoted {[p['key'] for p in promoted]}")


def validation_gate():
    data = read(LOG/"validate.json")
    if (set(data["rows"]) != set(RATIOS) or not all(r["passed"] for r in data["rows"].values())
            or not data.get("passed") or lm.digest(lm.FINDING.read_bytes()) != data["t373_sha256"]):
        raise ValueError("no passing validation on these references")
    return data


def read(path):
    return json.loads(path.read_text(encoding="utf8"))


def save_json(path, value):
    tmp = path.with_suffix(".part")
    tmp.write_text(json.dumps(value, allow_nan=False, indent=1)+"\n", encoding="utf8")
    tmp.replace(path)


def say(msg):
    print(msg, flush=True)


class Session:
    """One launcher slot. Charge process time, excluding the launcher's queue and freezes."""

    def __init__(self, stage, keys, cap):
        lower_priority()
        self.pause = PauseRequest()
        self.name = "t391_"+stage
        self.path = LOG/(stage+".json")
        self.state = read(self.path) if self.path.exists() else dict(cpu_s=0., rows={})
        self.rows = self.state["rows"]
        self.base = self.state["cpu_s"]
        self.cap = cap
        self.sha = lm.digest(HERE.read_bytes())
        self.rep = RunReporter(title=self.name, kind="generic", uses_gpu=False,
                               resume_argv=[sys.executable, "-X", "utf8", str(HERE), stage],
                               run_key=self.name+":"+self.sha[:12], workers=1, workers_max=1)
        self.rep.plan([Phase(self.name, keys=list(keys), weights_quality="prior")])

    def used(self):
        return self.base+process_time()

    def check(self):
        if self.pause.requested() or self.rep.control().pause:
            raise InterruptedError
        if self.used() >= self.cap-2:
            raise TimeoutError

    def checkpoint(self):
        self.state["cpu_s"] = self.used()
        save_json(self.path, self.state)

    def unit(self, key, fn):
        if key not in self.rows:
            self.check()
            self.rep.unit_started(self.name, key)
            tic = process_time()
            row = fn()
            row.update(cpu_s=process_time()-tic, driver_sha256=self.sha)
            self.rows[key] = row
            self.checkpoint()
        self.rep.unit_done(self.name, key)
        return self.rows[key]

    def run(self, fn):
        try:
            fn(self)
        except InterruptedError:
            self.checkpoint()
            self.rep.close(state="paused", message="resume from checkpoint")
            return 3
        except TimeoutError:
            self.state["stopped"] = "CPU cap"
        except BaseException:
            self.checkpoint()
            self.rep.close(state="failed", message="see log")
            raise
        self.checkpoint()
        self.rep.close(state="finished", message=self.state.get("stopped", "complete"))
        say(f"{self.name} CPU {self.state['cpu_s']:.3f} s")
        return 0


def validate(job):
    d = read(lm.FINDING)
    inputs = {c["group"]: c["P"] for c in d["stageA_continued"]["promoted"]}
    job.state["t373_sha256"] = lm.digest(lm.FINDING.read_bytes())
    for name in RATIOS:
        mode = "full" if name == "R4" else "coarse"
        ref = d["stageB"][mode][name]

        def one():
            field, *_ = lm.candidate_field(inputs[name])
            mp = Map(field, job.check)
            fp = mp.fixed()
            # Compare a direct, off-axis two-period integration with T-373.
            q = np.array([[.01, .02], [-.02, .01]])
            a = mp.trace(q, 2, 256)
            b = lm.trace(field, lm.q_to_xyz(q), 2, 256, check=job.check)
            err = float(np.max(np.abs(a["cross"]-b["cross"])))
            if not err < 1e-8 or not fp["found"] or abs(fp["det_J"]-1) > 1e-5:
                raise ArithmeticError(f"map consistency {name} {err} {fp}")
            # Held numerical oracle, not the proxy launch. Compare all 128
            # returns via the published coarse line's fit, flux and U.
            base = d["stageB"]["coarse"][name]
            idx = min(base["nested"], key=lambda j: abs(base["lines"][j]["s"]-.9))
            origin = np.array(base["fixed_point"]["q"])
            start = origin + [0., lm.A0*np.sqrt(base["launch_f"][idx])]
            line = mp.trace(start, 128, 256)["cross"][0]
            surf, cl, _, io = lm.surface_fit(np.vstack([start, line[:, :2]]), origin)
            measured = dict(s=lm.flux_area(field, origin, surf)[0]/lm.PHI_T, U=float(line[-1, 3]/64),
                            closure_over_a=cl/lm.A0, iota=io)
            errors = {key: abs(val-base["lines"][idx][key]) for key, val in measured.items()}
            if not max(errors.values()) < 1e-6:
                raise ArithmeticError(f"64-circuit parity {name} {errors}")
            p = proxy(mp, fp)
            return dict(P=inputs[name], fixed=fp, proxy=p, reference_mode=mode, reference_circuits=ref["circuits"],
                        parity_max_abs=err, coarse_line=idx, coarse_abs_errors=errors,
                        **validation_score(p["well"], ref["well"]["0.9"]))

        r = job.unit(name, one)
        say(f"{name} {mode} {r['reference']} vs proxy {r['proxy']['well']}, "
            f"error {r['error_points']} point, pass {r['passed']}, {r['cpu_s']:.2f} s")
    job.state["passed"] = all(r["passed"] for r in job.rows.values())
    job.checkpoint()
    save_json(OUT, dict(validation=job.state))


def cut_result(field, qs, starts, tr, circuits):
    """Same labelling, flux integral, closure, nesting and cubic as T-373 analyse."""
    r = lm.analyse(field, qs, starts, lm.truncated(tr, 2*circuits), circuits)
    r.update(lm.nested_counts(r))
    r["circuits"] = circuits
    r["max_closure"] = max((r["lines"][i]["closure_over_a"] for i in r["nested"]), default=None)
    r["edge"] = abs(r["iota_surfaces"][-1]) if r.get("iota_surfaces") else None
    return r


def short_cut(r):
    return {k: r.get(k) for k in ("circuits", "n_nested", "s_outer", "n_nested_to_90",
                                 "crossing_found", "max_closure", "edge", "well")}


def compare_steps(a, b):
    """T-373 halving_check on the common ray, no re-interpolation of launch points."""
    common = [i for i in a["nested"] if i in b["nested"]]
    if not common or "U_fit" not in a or "U_fit" not in b:
        return {}

    def volume(r):
        lines = [r["lines"][i] for i in [0]+common]
        s = np.array([x["s"] for x in lines])
        U = np.array([x["U"] for x in lines])
        return float(lm.PHI_T*np.sum((U[1:]+U[:-1])/2*np.diff(s)))

    va, vb = volume(a), volume(b)
    di = max(abs(a["lines"][i]["iota"]-b["lines"][i]["iota"]) for i in common)
    return dict(common=len(common), volume_rel=abs(va-vb)/va, iota_max_diff=di,
                well_diff={k: diff(a, b, k) for k in ("0.5", "0.9")})


def diff(a, b, key="0.9"):
    x, y = a.get("well", {}).get(key), b.get("well", {}).get(key)
    return abs(x-y) if x is not None and y is not None else None


def decide_b(fp, full, half, circuit_error):
    """Require evidence for every mark. Unavailable comparisons cannot earn a pass."""
    g = lm.GATES_B
    w5, w9 = (full.get("well", {}).get(s) for s in ("0.5", "0.9"))
    volume, transform = half.get("volume_rel"), half.get("iota_max_diff")
    step_well = half.get("well_diff", {}).get("0.9")
    closure = full.get("max_closure")
    marks = dict(fixed=fp["found"], nested=full.get("n_nested_to_90", 0) >= g["n_nested"],
                 reaches_edge=full.get("s_outer", 0.) >= .9,
                 closure=closure is not None and closure < g["closure"],
                 no_crossing=full.get("crossing_found") is False,
                 axis_transform=transform_ok(fp.get("iota_axis_abs")), edge_transform=transform_ok(full.get("edge")),
                 well_05=w5 is not None and w5 > 0, well_09=w9 is not None and w9 >= g["well_09"],
                 well_circuits=circuit_error is not None and circuit_error <= g["well_res"],
                 volume_half=volume is not None and volume <= g["vol_half"],
                 transform_half=transform is not None and transform <= g["iota_half"],
                 well_half=step_well is not None and step_well <= g["well_res"])
    return dict(marks=marks, passed=all(marks.values()))


def stage_b(row, job):
    """T-373 stage_b_candidate, 64 then 500 circuits. Save all three ray traces independently."""
    P = row["P"]
    _, field, T, k, volume, I = fit(P)
    tag = row["key"]+"-"+trial_key(P)
    if row["verification"]["field_error"] >= 1e-4:
        field = lm.fa.Coils(lm.pair_coils(lm.coil_paths(T, k, 128, P)[0], I))
    mp = Map(field, job.check)
    fp = mp.fixed()
    out = dict(key=row["key"], P=P, fixed=fp, segments=field.n, steps_per_period=256,
               proxy=row["proxy"], **decide_b(fp, {}, {}, None))
    if not fp["found"]:
        return out
    qs = np.array(fp["q"])

    def ray(stage, fractions, circuits):
        q = np.vstack([qs]+[qs+[0., lm.A0*np.sqrt(f)] for f in fractions])
        say(f"{tag} {stage} {circuits} circuits at {job.used():.2f} CPU s")
        tr = mp.trace(q, 2*circuits, 256, LOG/(tag+"-"+stage+".npz"))
        r = cut_result(field, qs, q, tr, circuits)
        r["launch_f"] = [0.] + list(fractions)
        return r, q, tr

    coarse, _, _ = ray("coarse", lm.F_RAY, 64)
    out["coarse"] = short_cut(coarse)
    if not coarse["n_nested"]:
        out["stopped"] = "no nested coarse launch from which to invert flux"
        return out
    full, q, tr = ray("full", lm.launch_for_s(coarse), 500)
    out["full"] = full
    cuts = {str(m): cut_result(field, qs, q, tr, m) for m in (64, 100, 250)}
    out["cuts"] = {m: short_cut(r) for m, r in cuts.items()}
    out["circuit_error"] = diff(full, cuts["250"])
    say(f"{tag} full {short_cut(full)}, now halving at {job.used():.2f} CPU s")
    fp2 = mp.fixed(1024, qs)
    half = {}
    if fp2["found"]:
        fine = mp.trace(q, 200, 512, LOG/(tag+"-half.npz"))
        b = cut_result(field, np.array(fp2["q"]), q, fine, 100)
        half = compare_steps(cuts["100"], b)
        half.update(fine=short_cut(b), fixed_point_shift=float(np.linalg.norm(np.array(fp2["q"])-qs)))
    out["halving"] = half
    out.update(decide_b(fp, full, half, out["circuit_error"]))
    ax = lm.trace(field, lm.q_to_xyz(qs), 2, 512, record=True, check=job.check)
    bmag = ax["profile"][0][1]
    labels = lm.j_lines(field, qs, full, 32, 512, check=job.check)
    out.update(R_axis=float(bmag.max()/bmag.min()), J=lm.j_spread(labels, float(bmag.max())))
    all_j = [(float(u), r) for group in out["J"].values() for u, r in group.items()]
    out["topology_changes"] = sum(r["topology_changes"] or 0 for _, r in all_j)
    out["max_spread"] = {str(floor): max((r["spread"] for u, r in all_j if u >= floor and
                                          r["spread"] is not None), default=None) for floor in (.98, 1.01)}
    if "profile_ratio" in full:
        out["pressure"] = lm.pressure_rows(full["profile_ratio"], out["R_axis"], k)
        out["k_traced_over_k"] = (volume/full["V_traced_s1_compact"])**(1/3)
    return out


def full_pass(job):
    doc = read(OUT)
    for row in doc["stageA"]["promoted"]:
        item = job.unit(row["key"], lambda: stage_b(row, job))
        say(f"{row['key']} {item['marks']} {item['cpu_s']:.3f} CPU s")
        job.state["passed"] = item["passed"]
        job.checkpoint()
        doc["stageB"] = job.state
        save_json(OUT, doc)
        if item["passed"]:
            break


def probe_cost(circuit_m, seconds_ratio, rates, h, v):
    """Project the T-372 C kernel workload. Approximate unchanged spline costs."""
    direct_rate = rates["fo_probe"]["direct_256_steps_s"]/seconds_ratio
    interp_rate = rates["fo_probe"]["interp_steps_s_per_path"]
    direct_steps = int(np.ceil(2*circuit_m/h))
    ensemble_steps = int(np.ceil(1e-3*v/h))
    # Two-circuit direct/grid comparison, then grid and shifted-phase ensemble.
    direct_s = direct_steps/direct_rate
    grid_s = (direct_steps+2*ensemble_steps)/interp_rate
    # 2,048 + 256 starts together, both resolutions. Time without early exits.
    gc_steps = sum(int(np.ceil(600*circuit_m/dl)) for dl in (.15, .075))
    gc_steps += int(np.ceil(1e-3*v/.15))
    cases = {}
    for name, size in (("latency", "64"), ("large_batch", "8192")):
        rate = rates["probe"][size]["per_thread_steps_s"]
        gc_s = gc_steps/rate
        kernel_min = (direct_s+grid_s+gc_s)/60
        # Two additional K waypoints at R 4. Budget H separately if needed.
        k_min = 2*np.ceil(571*circuit_m/.15)/rate/60
        h_min = np.ceil(808*circuit_m/.15)/rate/60
        cases[name] = dict(gc_steps_per_path_s=rate, gc_s=gc_s, total_gpu_min=kernel_min,
                           K_min=k_min, optional_H_min=h_min, with_K_min=kernel_min+k_min,
                           with_K_and_H_min=kernel_min+k_min+h_min)
    return dict(circuit_m=circuit_m, direct_rate=direct_rate, grid_rate=interp_rate,
                direct_steps=direct_steps, ensemble_steps=ensemble_steps, gc_steps=gc_steps,
                direct_s=direct_s, grid_s=grid_s, cases=cases)


def time_probe(job):
    """Cost only. Benchmark T-370's direct Boris inner loop and field fill on the CPU.
    Scale the recorded on-machine GPU timings by the measured direct work ratio.
    No interpolation build, loss scoring or production births.
    """
    import t370_w7x_orbits as orbit
    doc = read(OUT)
    passed = [r for r in doc["stageB"]["rows"].values() if r["passed"]]
    if len(passed) != 1:
        raise ValueError("cost probe requires one B pass")
    r = passed[0]
    ref = read(lm.ROOT/"findings/t370_w7x_real_field.json")
    _, field, T, k, _, _ = fit(r["P"])
    k *= r["k_traced_over_k"]
    ax = lm.trace(field, lm.q_to_xyz(r["fixed"]["q"]), 2, 512, record=True, check=job.check)
    bmax = float(ax["profile"][0][1].max())
    scale = 25/bmax
    v = orbit.V0*np.sqrt(3.52/3.5)
    rho = orbit.RHO0*np.sqrt(3.52/3.5)
    h = float(2*np.pi*rho/(85*25))
    old_k, old_b, _ = orbit.scaling(ref["stage_a"])
    old_x, old_s = orbit.scaled_coils(ref["stage_a"]["quadrature"]["n_grid"], old_k, old_b)
    old_R = orbit.fa.axis_rz(np.array([0.]))[0][0]
    starts = {"T370": (old_x, old_s, np.array([old_k*old_R, 0., 0.])),
              "T391": (field.x.T*k, field.s.T*k*k*scale, k*lm.q_to_xyz(r["fixed"]["q"])[0])}

    def timed(name):
        xs, ss, loc = starts[name]
        xs, ss = (wp.array(np.ascontiguousarray(a), dtype=wp.vec3d, device="cpu") for a in (xs, ss))
        # Short synthetic inputs for rate only, with no loss surface.
        rec = wp.zeros((16, 1, 5), dtype=F, device="cpu")
        ang = np.arange(16)*np.pi/8
        rows = np.column_stack((np.tile(loc, (16, 1)), np.cos(ang), np.sin(ang), np.zeros(16)))
        def run(count):
            st = wp.array(rows.copy(), dtype=F, device="cpu")
            t = process_time()
            wp.launch(orbit.fo_run, dim=16, inputs=[st, xs, ss, rec, h, rho, count, 10**9, 0], device="cpu")
            wp.synchronize_device("cpu")
            duration = process_time()-t
            error = float(np.max(np.abs(np.sum(st.numpy()[:, 3:]**2, axis=1)-1.)))
            if not error < 1e-8:
                raise ArithmeticError(error)
            return duration, error
        run(5)
        samples = []
        for _ in range(3):
            job.check()
            samples.append(run(2000))
        return dict(segments=xs.shape[0], paths=16, steps=2000, cpu_s_samples=[s[0] for s in samples],
                    energy_error=max(s[1] for s in samples), median_s=float(np.median([s[0] for s in samples])))

    old = job.unit("T370", lambda: timed("T370"))
    new = job.unit("T391", lambda: timed("T391"))

    def grid_sample():
        # Cost per direct field sample, with padded transverse stencil for the projection.
        l = (np.arange(256)+.5)*lm.L0/512
        pts = T.section(l, np.arange(32)*np.pi/16).reshape(-1, 3)
        field(pts[:96])
        t = process_time()
        b = field(pts)
        duration = process_time()-t
        if not np.isfinite(b).all() or duration <= 0:
            raise ArithmeticError("no finite field timing")
        return dict(samples=len(pts), field_cpu_s=duration, cpu_s_per_million=duration*1e6/len(pts),
                    nominal_grid_min={str(n): duration*n*49*49/len(pts)/60 for n in (256, 512)})

    sample = job.unit("grid", grid_sample)
    ratio = new["median_s"]/old["median_s"]
    # Circuit as actual fixed-point length. Nominal cost at compact and area challenger scales.
    length = float(k*ax["cross"][0, -1, 2])
    cost = {str(size): probe_cost(length*size, ratio, ref["stage_b"], h, v) for size in (1., 1.5)}
    job.state.update(key=r["key"], h_m=h, speed_m_s=v, median_ratio=ratio, cost=cost,
                     source="T-370 stage_b.fo_probe and stage_b.probe, measured GPU rates from this PC",
                     exclusions="s-map, grid validation, controls, compiler, retries, live collisions")
    job.checkpoint()
    doc["cost_probe"] = job.state
    save_json(OUT, doc)
    say(f"cost probe {cost} grid {sample}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=("validate", "search", "full", "probe"))
    opt = ap.parse_args()
    LOG.mkdir(exist_ok=True, parents=True)
    if opt.stage == "probe":
        return Session(opt.stage, ["T370", "T391", "grid"], 120).run(time_probe)
    if opt.stage == "validate":
        return Session(opt.stage, RATIOS, A_CAP).run(validate)
    if opt.stage == "search":
        cap = A_CAP-validation_gate()["cpu_s"]
        return Session(opt.stage, [f"trial{i:03d}" for i in range(36+8*49)], cap).run(search)
    if opt.stage == "full":
        validation_gate()
        promoted = read(LOG/"search.json")["promoted"]
        if not 1 <= len(promoted) <= 3 or promoted != read(OUT)["stageA"]["promoted"]:
            raise ValueError("no matching promotions")
        for i, r in enumerate(promoted):
            if not (r["qualifies"] and r["verification"]["passed"] and
                    all(distinct(r["P"], p["P"]) for p in promoted[:i])):
                raise ValueError("ineligible promotion")
        return Session(opt.stage, [r["key"] for r in promoted], B_CAP).run(full_pass)


if __name__ == "__main__":
    sys.exit(main())
