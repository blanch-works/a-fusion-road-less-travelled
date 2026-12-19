"""T-206. Reconstruct field cross terms on two stationary T-200 snapshots.
Run via GPU launcher with --self-reporting and --folder pointing at the checkpoint root.
Raw diagnostic-grid units. No claim about the pullback to physical energy transport.
"""
import argparse
from pathlib import Path
import sys

import numpy as np
from scipy.special import ive

ROOT = Path(__file__).resolve().parents[1]


def cross(c, phi, db, pressure, ey_grid, db_grid, qe_e):
    """The real part of (-i ky phi) phi* vanishes for every Fourier coefficient."""
    if c.beta_i != c.beta_e or c.tau != 1 or not c.shape_correction or c.beta_i <= 0:
        raise ValueError("expected equal temperatures and shape correction")
    for arr in (phi, db, pressure, ey_grid, db_grid, qe_e):
        if not np.isfinite(arr).all():
            raise ValueError("non-finite data")
    for spec in (phi, db, pressure):
        if spec.shape != (c.ny, c.nx//2+1):
            raise ValueError("spectral shape")
    if ey_grid.shape != (c.ny, c.nx) or db_grid.shape != ey_grid.shape:
        raise ValueError("real shape")
    mx = np.fft.rfftfreq(c.nx)*c.nx
    my = np.fft.fftfreq(c.ny)[:, None]*c.ny
    x, y = 2*np.pi*mx/c.lx, 2*np.pi*my/c.ly
    b = (x*x+y*y)*c.rho_e**2
    g = ive(0,b) - ive(1,b)
    shape = (np.sinc(mx/c.nx)*np.sinc(my/c.ny))**2
    mult = np.full(len(mx), 2.)
    mult[0] = 1.
    if c.nx % 2 == 0:
        mult[-1] = 1.
    ey = -1j*y*phi
    def prod(f):
        return float(np.sum(mult*(ey*f.conj()).real))
    grid = float(np.mean(ey_grid*db_grid)*2/c.beta_i)
    spectral = prod(db)*2/c.beta_i
    disc = -prod(pressure/(shape**2*(1+c.beta_e*g)))
    smooth = -prod(pressure/(1+c.beta_e*g))
    def error(v):
        return abs(v-grid)/abs(grid) if grid else None
    return dict(grid=grid, spectral=spectral, disc=disc,
                without_shape_deconvolution=smooth, qe_E=float(qe_e),
                approx=-.88*float(qe_e), ratio=grid/float(qe_e) if qe_e else None,
                error_spectral=error(spectral), error_disc=error(disc), error_approx=error(-.88*qe_e),
                identity="INCONCLUSIVE" if not grid else
                ("HIT" if max(error(spectral),error(disc),abs(spectral-disc)/abs(grid))<1e-7 else "MISS"),
                approximation="INCONCLUSIVE" if not grid else ("HIT" if error(-.88*qe_e)<.10 else "MISS"))


def snapshot(t, tag, folder, stop):
    from t173_branch_work import restore_arrays
    run, ions, ele, digest = t.load(ROOT, folder, tag)
    donor, ref = t.reference(tag, run)
    if t.read(t.OUT/f"{tag}_r1/state.json")["header"]["archive"] != digest:
        raise ValueError("T-200 archive changed")
    cfg = t.B.BoxConfig(**run["config"])
    if stop():
        raise t.Paused
    m = t.B.load_markers(cfg)
    if t.electron_sha(m) != donor or np.max(ions[4]) >= 1 or np.max(ele[2]) >= 1:
        raise ValueError("marker state")
    if stop():
        raise t.Paused
    box = t.B._Device(cfg, "cuda", m)
    if not (str(box.dev).startswith("cuda") and box.em and box.stage2 and box.f32):
        raise ValueError("unexpected field path")
    restore_arrays(box, m, ions, ele)
    rec = t.Recorder(box)
    raw = box.diagnose()[0]
    first = rec.rows.pop()
    first.update({k:[raw[i]/cfg.n_ion] for k,i in zip(t.FLUX,(2,8,3,9,12,13))})
    errors = t.compare_start(first,ref)
    def z(a):
        v = a.numpy()
        return v[...,0]+1j*v[...,1]
    a = dict(phi=z(box.phi_hat), db=z(box.db_hat), pressure=z(box.pe_hat),
             ey_grid=box.ey.numpy(), db_grid=box.db.numpy(), qe_e=(raw[9]-raw[13])/cfg.n_ele)
    out = cross(cfg, **a)
    path = ROOT/"logs"/"t206"/(tag+".npz")
    tmp = path.with_suffix(".tmp.npz")
    np.savez(tmp, **a)
    tmp.replace(path)
    return dict(tag=tag, step=t.STEPS[tag], archive=digest, spectra=t.sha(path),
                first_errors=errors, values=out)


def main():
    import t200_replay as t
    p = argparse.ArgumentParser()
    p.add_argument("--folder", type=Path, required=True)
    folder = p.parse_args().folder
    t.lower_priority("idle")
    pause = t.PauseRequest()
    if pause.requested():
        return 3
    dest = ROOT/"logs"/"t206"
    dest.mkdir(exist_ok=True)
    rep = t.RunReporter(title="T-206 frozen field cross terms", kind="generic", uses_gpu=True,
                        run_key="t206:field_cross", workers=1, workers_max=1,
                        resume_argv=[sys.executable,str(Path(__file__).resolve()),*sys.argv[1:]])
    rep.plan([t.Phase("Snapshots",keys=list(t.TAGS),weights_quality="prior")])
    def stop():
        return pause.requested() or rep.control().pause
    try:
        t.B._ensure_warp_init()
        header = {str(f.name):t.sha(f) for f in [Path(__file__),Path(t.__file__),Path(t.B.__file__),
                  ROOT/"scripts/t200_inputs.py",ROOT/"scripts/t191_diag.py",ROOT/"scripts/t173_branch_work.py"]}
        rows = {}
        for tag in t.TAGS:
            if stop():
                raise t.Paused
            rep.unit_started("Snapshots",tag)
            path = dest/(tag+".json")
            if path.exists():
                saved = t.read(path)
                row = saved["row"]
                if (saved["header"] != header or row["tag"] != tag or row["spectra"] != t.sha(dest/(tag+".npz"))
                        or row["archive"] != t.read(t.OUT/f"{tag}_r1/state.json")["header"]["archive"]):
                    raise ValueError("stale checkpoint")
            else:
                row = snapshot(t,tag,folder,stop)
                t.write_json(path, dict(header=header,row=row))
            rows[tag] = row
            print(tag,row["values"],flush=True)
            rep.unit_done("Snapshots",tag)
        t.write_json(ROOT/"findings/t206_field_cross.json",dict(test="T-206",sources=header,rows=rows,
                     scope="Separate instantaneous grid products. No time average or surface-energy correction."))
    except t.Paused:
        rep.close(state="paused",message="T-206 paused")
        return 3
    except Exception as exc:
        rep.close(state="failed",message=str(exc))
        raise
    rep.close(state="finished",message="Both frozen field checks saved")
    return 0


if __name__=="__main__":
    raise SystemExit(main())
