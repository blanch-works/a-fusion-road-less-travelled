"""T-203. Wide gradient arm on the T-197 A100. Same ion draw, revised orbit coordinate."""
from dataclasses import replace
import json
from pathlib import Path

import numpy as np

import t197_wide as wide
from t197_wide import control, fields, matched, donor, CountStart, Recorder

ROOT = Path(__file__).resolve().parents[1]


def gradient(c):
    if (c.nx, c.ny, c.n_ion, c.n_ele, c.d, c.tau, c.beta, c.eta_i, c.eta_e,
        c.rng_seed, c.em, c.ion_grad_b, c.ion_orbit, c.grid_fp32, c.dt_lh, c.diag_every, c.n_steps) != (
            192,192,512*192**2,512*192**2,.2,1.,.3,0.,0.,1,True,True,"true",True,.2,87,87000):
        raise ValueError("unexpected T-197 configuration")
    cfg = replace(c, eta_e=.5)
    if c.kappa_b != .15 or cfg.kappa_b != .1875:
        raise ValueError("invalid pressure balance")
    return cfg


def match_ions(flat, ions, start):
    """Use the stable quadratic root, then reconstruct the flat donor for an exact hash check."""
    if ions.shape != (6, flat.n_ion) or not np.isfinite(ions).all():
        raise ValueError("bad ions")
    vy = ions[3]
    disc = 1 - 2*(.2*.1875)*vy
    if np.min(disc) <= 0:
        raise ValueError("no regular root")
    error = float(np.max(abs(ions[5]+2*vy/(1+np.sqrt(disc)))))
    if error >= 1e-12:
        raise ValueError("wrong gradient orbit")
    original = ions.copy()
    original[5] = control.B.initial_xi(flat, vy)
    if (fields.sha(original) != start["ions_sha256"] or fields.sha(ions[4]) != start["weights_sha256"]):
        raise ValueError("unmatched ion draw")
    return error


def compare(actual, ref, mask):
    err = fields.matched(actual, ref, mask, fields.multiplicity(192,192))
    if not all(np.isfinite(v) and 0 <= v < 1e-5 for v in err.values()):
        raise ValueError(f"starting field error {err}")
    return err


def main():
    ref = json.loads((ROOT/"reference.json").read_bytes())
    flat = control.B.BoxConfig(**ref["config"])
    cfg = gradient(flat)
    ms = ref["matched_start"]
    if (ms["experiment"] != "T-197" or ms["passed"] is not True or ms["seed"] != 1
            or ref["origin"] != "T-197 seed1 192x192" or ref["small_sha256"] != ms["control_sha256"]):
        raise ValueError("wrong reference")
    small = matched.read_fields(ROOT/"control.npz", ms["control_sha256"])
    prior = matched.read_fields(ROOT/"flat.npz", ms["arrays_sha256"])
    saver = control.Periodic(ROOT, 1)
    saver.tag = "t203_seed1"

    class Gradient(CountStart):
        def __init__(self, c, out, pause):
            if c.to_dict() != cfg.to_dict():
                raise ValueError("changed wide configuration")
            self.cfg, self.out, self.pause, self.paused = c, out, pause, control.driver.Paused
            self.record = self.recorder = None

        def prepare(self, markers):
            self.check()
            if donor.electron_sha(markers) != ms["electrons_sha256"] or np.any(markers["ele"][2]):
                raise ValueError("electron load changed")
            u = markers["ions"]
            u[4] = wide.weights(u[0], u[1], cfg, self.check)
            self.error = match_ions(flat, u, ms)
            self.ion = fields.sha(u)
            self.check()
            self.cpu, self.leak, self.mask = wide.independent(cfg, u)
            wide.compare_tiles(self.cpu, small)
            self.check()

        def verify(self, box):
            self.check()
            if not (str(box.dev).startswith("cuda") and box.em and box.f32 and box.stage2):
                raise ValueError("expected production GPU path")
            if fields.sha(box.ions0.numpy()) != self.ion or donor.electron_sha({
                    k: getattr(box, "ele0" if k == "ele" else k).numpy()
                    for k in donor.ELECTRON}) != ms["electrons_sha256"]:
                raise ValueError("device load changed")
            ex, ey, _ = box.fields_numpy()
            a = dict(phi_hat=fields.vec2_complex(box.phi_hat.numpy()),
                     db_hat=fields.vec2_complex(box.db_hat.numpy()), ex=ex, ey=ey)
            cpu = compare(a, self.cpu, self.mask)
            delta = compare(a, prior, self.mask)
            tiles = wide.compare_tiles(a, small)
            self.out.mkdir(parents=True, exist_ok=True)
            tmp = self.out/"initial.tmp.npz"
            np.savez(tmp, **a)
            digest = fields._file_sha(tmp)
            tmp.replace(self.out/f"initial-{digest}.npz")
            self.recorder = Recorder(box)
            self.record = dict(passed=True, experiment="T-203", recipe="T-167 x2", seed=1,
                               ion_ppc=512, electron_ppc=512, device=str(box.dev), ions_sha256=self.ion,
                               electrons_sha256=ms["electrons_sha256"], weights_sha256=ms["weights_sha256"],
                               arrays_sha256=digest, control_sha256=ms["arrays_sha256"], cpu_relative=cpu,
                               tile_relative=tiles, leak_fraction=self.leak, xi_max_error=self.error,
                               reference_ions_sha256=ms["ions_sha256"], gpu_vs_flat=delta)
            saver.attach(box, self.diagnostics)
            print("T-203 verified", delta, self.error, flush=True)

    return control.execute(ROOT, "T-203", Gradient, cfg, saver, ref)


if __name__ == "__main__":
    raise SystemExit(main())
