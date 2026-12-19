"""T-197. Double the domain at fixed spacing on the T-196 A100."""
from dataclasses import replace
import json
from pathlib import Path

import numpy as np
import t196_control as control
from t191_start import CountStart, Recorder, donor, fields, matched, recipe

ROOT = Path(__file__).resolve().parents[1]


def wide_config(c):
    control.validate(c)
    w = replace(c, nx=2*c.nx, ny=2*c.ny, lx=2*c.lx, ly=2*c.ly,
                n_ion=4*c.n_ion, n_ele=4*c.n_ele,
                track_modes=tuple((2*x, 2*y) for x, y in c.track_modes))
    if w.k_cut != c.k_cut or w.dt != c.dt or w.n_steps != c.n_steps:
        raise ValueError("changed physical cutoff or time grid")
    return w


def wide_recipe():
    x, y, p = recipe.mode_recipe()
    return 2*x, 2*y, p


def weights(x, y, c, check, chunk=1 << 20):
    modes = wide_recipe()
    out = np.empty(len(x))
    for i in range(0, len(x), chunk):
        sl = slice(i, i+chunk)
        out[sl] = recipe.prescribed_weights(x[sl], y[sl], c.lx, c.ly, modes, recipe.AMP, check)
    return out


def _real(a, n):
    if any(a[k].shape != (n, n//2+1) for k in ("phi_hat", "db_hat")) or any(
            a[k].shape != (n, n) for k in ("ex", "ey")):
        raise ValueError("wrong field grid")
    return {"phi": fields.real_field(a["phi_hat"], n, n),
            "db": fields.real_field(a["db_hat"], n, n),
            "e": np.stack((a["ex"], a["ey"]), axis=-1)}


def compare_tiles(wide, small):
    """Resolve new odd modes in real space. Use the same origin on every tile."""
    a, b = _real(wide, 192), _real(small, 96)
    den = {k: np.linalg.norm(v) for k, v in b.items()}
    if not all(np.isfinite(v) and v > 0 for v in den.values()):
        raise ValueError("invalid reference field")
    errors = []
    for j in (0, 96):
        for i in (0, 96):
            err = {k: float(np.linalg.norm(a[k][j:j+96, i:i+96]-v)/den[k])
                   for k, v in b.items()}
            if not all(np.isfinite(v) and v < .01 for v in err.values()):
                raise ValueError(f"initial field mismatch at {(j,i)}: {err}")
            errors.append(err)
    return errors


def independent(c, ions):
    rho = recipe.cic_deposit(ions[0], ions[1], ions[4], c.lx, c.ly, c.nx, c.ny)
    _, power = recipe.spectrum(rho, c.n_ion, wide_recipe(), m_cut=64)
    leak = power["leak_fraction"]
    if not 0 <= leak < .001:
        raise ValueError(f"wide seed density leakage {leak}")
    mask = fields.retained_mask(c.nx, c.ny, 64)
    if not np.array_equal(mask, control.B.response_table(c) != 0):
        raise ValueError("retained modes differ from physical cutoff")
    phi, db = fields.reference_solve(np.fft.rfft2(rho)/c.n_ion, fields.solve_params(c), mask)
    ex, ey = fields.e_from_phi(phi, c.lx, c.ly, c.nx, c.ny)
    return dict(phi_hat=phi, db_hat=db, ex=ex, ey=ey), leak, mask


def main():
    ref = json.loads((ROOT/"reference.json").read_text())
    cfg = wide_config(control.B.BoxConfig(**ref["config"]))
    small = matched.read_fields(ROOT/"control.npz", ref["control_sha256"])
    saver = control.Periodic(ROOT, 1)
    saver.tag = "t197_seed1"

    class Wide(CountStart):
        def __init__(self, c, out, pause):
            if c.to_dict() != cfg.to_dict():
                raise ValueError("unexpected wide configuration")
            self.cfg, self.out, self.pause, self.paused = c, out, pause, control.driver.Paused
            self.record = self.recorder = None

        def prepare(self, markers):
            self.check()
            u = markers["ions"]
            if u.shape != (6, cfg.n_ion) or markers["ele"].shape != (3, cfg.n_ele) or np.any(markers["ele"][2]):
                raise ValueError("unexpected marker load")
            u[4] = weights(u[0], u[1], cfg, self.check)
            self.cpu, self.leak, self.mask = independent(cfg, u)
            compare_tiles(self.cpu, small)
            self.ion = fields.sha(u)
            self.electron = donor.electron_sha(markers)
            self.weight = fields.sha(u[4])
            self.check()

        def verify(self, box):
            self.check()
            if not (str(box.dev).startswith("cuda") and box.em and box.f32 and box.stage2):
                raise ValueError("expected production GPU grid")
            if fields.sha(box.ions0.numpy()) != self.ion or self.electron != donor.electron_sha({
                    k: getattr(box, "ele0" if k == "ele" else k).numpy() for k in donor.ELECTRON}):
                raise ValueError("GPU marker load mismatch")
            ex, ey, _ = box.fields_numpy()
            a = dict(phi_hat=fields.vec2_complex(box.phi_hat.numpy()),
                     db_hat=fields.vec2_complex(box.db_hat.numpy()), ex=ex, ey=ey)
            err = fields.matched(a, self.cpu, self.mask, fields.multiplicity(cfg.nx, cfg.ny))
            if not all(np.isfinite(v) and v < 1e-5 for v in err.values()):
                raise ValueError(f"wide CPU mismatch: {err}")
            tiles = compare_tiles(a, small)
            self.out.mkdir(parents=True, exist_ok=True)
            tmp = self.out/"initial.tmp.npz"
            np.savez(tmp, **a)
            digest = fields._file_sha(tmp)
            tmp.replace(self.out/f"initial-{digest}.npz")
            self.recorder = Recorder(box)
            self.record = dict(passed=True, experiment="T-197", recipe="T-167 x2", seed=1,
                               ion_ppc=512, electron_ppc=512, device=str(box.dev),
                               ions_sha256=self.ion, electrons_sha256=self.electron,
                               weights_sha256=self.weight, arrays_sha256=digest,
                               control_sha256=ref["control_sha256"], cpu_relative=err,
                               tile_relative=tiles, leak_fraction=self.leak)
            saver.attach(box, self.diagnostics)
            print("T-197 accepted", err, tiles, self.leak, flush=True)

    return control.execute(ROOT, "T-197", Wide, cfg, saver, ref)


if __name__ == "__main__":
    raise SystemExit(main())
