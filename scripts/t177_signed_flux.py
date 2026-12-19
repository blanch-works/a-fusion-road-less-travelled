"""T-177. CPU reference for signed flux by |m_y|, one frozen state, no time integration.

Run scripts/launch.py --slot cpu --self-reporting --expect-seconds 120 -- scripts/t177_signed_flux.py
"""
from pathlib import Path
import json
import sys
from types import SimpleNamespace

import numpy as np
from scipy.special import j0, j1

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import t167_start_audit as deposit
import t173_branch_work as replay


def spectrum(source, field):
    """The source grid is a *sum* of CIC weights divided by marker count."""
    if source.ndim != 2 or source.shape != field.shape or not np.isrealobj(source) or not np.isrealobj(field):
        raise ValueError("expected two real grids of the same shape")
    signed = (np.fft.fft2(source) * np.conj(np.fft.fft2(field, norm="forward"))).real
    if not np.isfinite(signed).all():
        raise ValueError("nonfinite cross spectrum")
    my = np.abs(np.rint(np.fft.fftfreq(len(field))*len(field))).astype(int)
    return dict(total=float(signed.sum()), absolute=float(np.abs(signed).sum()),
                by_abs_my=np.bincount(my, weights=signed.sum(axis=1)).tolist())


def sources(c, m, factor, check):
    """Apply the transpose of the gather. Use the solver's float32 ring angles."""
    def cic(x, y, v):
        return deposit.cic_deposit(x, y, v, c.lx, c.ly, c.nx, c.ny)

    a = m["ions"]
    sums = dict(gi=cic(a[0], a[1], a[4])/c.n_ion,
                qi=cic(a[0], a[1], a[4]*(a[2]**2+a[3]**2)/2)/c.n_ion)
    rings = np.zeros((4, c.ny, c.nx))
    if factor not in (1, 2) or np.any(m["nring"] < 1):
        raise ValueError("invalid ring count")
    for n0 in np.unique(m["nring"]):
        ix = np.flatnonzero(m["nring"] == n0)
        n = int(n0)*factor
        chunk = max(1, 262144//n)
        for first in range(0, len(ix), chunk):
            check()
            sl = ix[first:first+chunk]
            x, y, w = m["ele"][:, sl, None]
            r = m["radius"][sl, None]
            theta = (m["phase"][sl, None]+(2*np.pi/n)*np.arange(n)).astype(np.float32)
            st = np.sin(theta).astype(float)
            xp = (x + r*np.cos(theta).astype(float)).ravel()
            yp = (y + r*st).ravel()
            b = c.tau*r*st/c.rho_e**2
            g = np.broadcast_to(w/n, theta.shape)
            q = g*c.tau*m["s"][sl, None]
            for grid, v in zip(rings, (g, q, g*b, q*b)):
                grid += cic(xp, yp, v.ravel())
    sums.update(zip(("ge_E", "qe_E", "ge_B", "qe_B"), rings / c.n_ele))
    return sums


def wave(my, check):
    """Centres on a uniform fine lattice suppress CIC aliases in the analytic average."""
    n, fine = 8, 8*48
    c = SimpleNamespace(nx=n, ny=n, lx=1., ly=1., tau=1.4, rho_e=.05, n_ion=1, n_ele=fine**2)
    mx, s = 1, 1.7
    r = c.rho_e*np.sqrt(2*s)
    x, y = (np.indices((fine, fine)).reshape(2,-1)+.5)/fine
    a = 2*np.pi*(mx*x+my*y)
    m = dict(ions=np.zeros((5,1)), ele=np.array([x, y, np.cos(a)]), phase=np.full(c.n_ele, .3),
             s=np.full(c.n_ele, s), radius=np.full(c.n_ele, r), nring=np.full(c.n_ele, 16))
    grids = sources(c, m, 1, check)
    gy, gx = np.indices((n,n))
    arg = 2*np.pi*(mx*gx+my*gy)/n
    k = np.hypot(mx,my)
    z = 2*np.pi*k*r
    half_shape = .5*(np.sinc(mx/n)*np.sinc(my/n))**2
    out = {}
    for kind, field, ref in (("E", np.cos(arg), half_shape*j0(z)),
                             ("B", np.sin(arg), half_shape*c.tau*r/c.rho_e**2*my/k*j1(z))):
        for q, scale in (("ge", 1.), ("qe", c.tau*s)):
            key = q+"_"+kind
            got = spectrum(grids[key], field)["by_abs_my"][abs(my)]
            out[key] = dict(expected=float(ref*scale), measured=got, error=float(abs(got/(ref*scale)-1)))
    return out


def sums_from_box(c, sums):
    return dict(gi=sums[2]/c.n_ion, qi=sums[3]/c.n_ion,
                ge_E=(sums[8]-sums[12])/c.n_ele, qe_E=c.tau*(sums[9]-sums[13])/c.n_ele,
                ge_B=sums[12]/c.n_ele, qe_B=c.tau*sums[13]/c.n_ele)


def score(orig, doubled, direct, waves):
    errors, change = {}, {}
    for key, val in orig.items():
        if not val["absolute"] > 0:
            raise ValueError("empty spectrum "+key)
        errors[key] = float(abs(val["total"]-direct[key])/val["absolute"])
    for q in ("ge", "qe"):
        keys = (q+"_E", q+"_B")
        diff = sum(doubled[k]["total"]-orig[k]["total"] for k in keys)
        scale = sum(abs(orig[k]["total"]) for k in keys)
        if not scale > 0:
            raise ValueError("zero scale "+q)
        change[q] = dict(delta=diff, scale=scale, relative=diff/scale)
    return dict(direct_error=errors, doubling=change, hits=dict(
        wave=all(z["error"] < .001 for w in waves.values() for z in w.values()),
        signed_sum=max(errors.values()) < 1e-5, doubling=max(abs(x["relative"]) for x in change.values()) < .01))


def analyse(root, check, done):
    waves = {str(my): wave(my, check) for my in (-2, 2)}
    done("wave")
    deps = replay.real_deps(root)
    c, B = deps["cfg"], deps["B"]
    meta, ions, ele, _ = replay.read_t172(root, deps, c)
    if meta["split_step"] != 39498:
        raise ValueError("unexpected production step")
    check()
    m = B.load_markers(c)
    if deps["fingerprint"](m) != deps["expected_fp"]:
        raise ValueError("production ring fingerprint mismatch")
    check()
    B._ensure_warp_init()
    box = B._Device(c, "cpu", m)
    if not (box.stage2 and box.em and box.f32 and str(box.dev) == "cpu"):
        raise ValueError("wrong CPU diagnostic path")
    replay.restore_arrays(box, m, ions, ele)
    m.update(ions=ions, ele=ele)
    # diag_enqueue reconstructs double fields even on the single-precision path.
    direct = sums_from_box(c, box.diagnose()[0])
    ey, db = box.ey.numpy(), box.db.numpy()
    _, steps, data = deps["load_t172"](root)
    i = int(np.searchsorted(steps, meta["split_step"]))
    gpu = {k: float(data[k][i]) for k in ("gi","qi","ge","qe","geb","qeb")}
    done("restore")
    def project(factor):
        return {k: spectrum(v, db if k.endswith("_B") else ey)
                for k, v in sources(c, m, factor, check).items()}
    orig = project(1)
    done("original")
    doubled = project(2)
    done("doubled")
    return dict(test="T-177", step=meta["split_step"], branch_sha256=meta["branch_sha256"],
                solver_sha256=meta["sources"]["lhd_box2d.py"], ky_unit=2*np.pi/c.ly,
                cpu_direct=direct, gpu_saved=gpu, waves=waves, original=orig, doubled=doubled,
                **score(orig, doubled, direct, waves))


def main():
    from opentrap.runctl import Phase, RunReporter, PauseRequest, lower_priority
    lower_priority("idle")
    path = ROOT/"findings/t177_signed_flux.json"
    pause = PauseRequest()
    if pause.requested():
        return 3
    rep = RunReporter(title="T-177 signed flux, frozen branch", kind="generic", uses_gpu=False,
                      artifacts={"result": path}, resume_argv=[sys.executable,"-X","utf8",str(Path(__file__).resolve())],
                      run_key="t177_signed_flux", workers=1, workers_max=1)
    keys = ["wave","restore","original","doubled"]
    rep.plan([Phase("Checks", keys=keys, weights_quality="prior")])
    def check():
        if pause.requested() or rep.control().pause:
            raise replay.Paused()
    def done(k):
        rep.unit_done("Checks", k)
        print(k, flush=True)
        if k != keys[-1]:
            rep.unit_started("Checks", keys[keys.index(k)+1])
    try:
        rep.unit_started("Checks", keys[0])
        result = analyse(ROOT, check, done)
        tmp = path.with_suffix(".tmp")
        tmp.write_text(json.dumps(result, allow_nan=False, indent=1)+"\n", encoding="utf8")
        tmp.replace(path)
        print(result["hits"], flush=True)
    except replay.Paused:
        rep.close(state="paused", message="Resume recomputes this one snapshot")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message="Saved "+path.name)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
