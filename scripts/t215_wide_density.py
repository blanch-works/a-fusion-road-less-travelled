"""T-215. Wide density-only companion to T-203 with identical magnetic slope."""
from dataclasses import replace
import json
from pathlib import Path

import numpy as np

import t197_wide as wide
from t197_wide import control, fields, matched, donor, CountStart, Recorder
from t203_wide_gradient import compare, gradient

ROOT = Path(__file__).resolve().parents[1]


def density_config(mixed):
    # Verify the complete wide gradient recipe against its flat precursor.
    if gradient(replace(mixed, eta_e=0.)) != mixed:
        raise ValueError("unexpected T-203 configuration")
    product = mixed.d * mixed.kappa_b
    result = replace(mixed, eta_e=0., d=product / .15)
    if (result.kappa_b != .15 or result.d * result.kappa_b != product
            or abs(2*result.d - mixed.d*(2+mixed.eta_e)) > 2e-16):
        raise ValueError("changed pressure balance")
    return result


def match_ions(mixed, ions, start):
    """Both arms use the same complete marker state, including the orbit row."""
    if ions.shape != (6, mixed.n_ion) or not np.isfinite(ions).all():
        raise ValueError("invalid ion markers")
    vy = ions[3]
    disc = 1 - 2*(mixed.d*mixed.kappa_b)*vy
    if np.min(disc) <= 0:
        raise ValueError("no regular orbit")
    error = float(np.max(abs(ions[5]+2*vy/(1+np.sqrt(disc)))))
    if error >= 1e-12:
        raise ValueError("wrong orbit")
    if fields.sha(ions) != start["ions_sha256"] or fields.sha(ions[4]) != start["weights_sha256"]:
        raise ValueError("changed markers")
    return error


def main():
    ref = json.loads((ROOT/"reference.json").read_bytes())
    mixed = control.B.BoxConfig(**ref["config"])
    cfg = density_config(mixed)
    ms = ref["matched_start"]
    if (ms["experiment"] != "T-203" or ms["passed"] is not True or ms["seed"] != 1
            or ref["origin"] != "T-203 seed1 192x192"):
        raise ValueError("wrong reference")
    small = matched.read_fields(ROOT/"control.npz", ref["small_sha256"])
    prior = matched.read_fields(ROOT/"mixed.npz", ms["arrays_sha256"])
    saver = control.Periodic(ROOT, 1)
    saver.tag = "t215_seed1"

    class Density(CountStart):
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
            self.error = match_ions(mixed, u, ms)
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
            self.record = dict(passed=True, experiment="T-215", recipe="T-167 x2", seed=1,
                               ion_ppc=512, electron_ppc=512, device=str(box.dev), ions_sha256=self.ion,
                               electrons_sha256=ms["electrons_sha256"], weights_sha256=ms["weights_sha256"],
                               arrays_sha256=digest, control_sha256=ms["arrays_sha256"], cpu_relative=cpu,
                               tile_relative=tiles, leak_fraction=self.leak, xi_max_error=self.error,
                               reference_ions_sha256=ms["ions_sha256"], gpu_vs_mixed=delta)
            saver.attach(box, self.diagnostics)
            print("T-215 verified", delta, self.error, flush=True)

    return control.execute(ROOT, "T-215", Density, cfg, saver, ref)


if __name__ == "__main__":
    raise SystemExit(main())
