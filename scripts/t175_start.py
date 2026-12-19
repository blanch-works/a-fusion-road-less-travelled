"""T-175. Assemble two verified equal-count donor loads into a mixed-count start."""
from dataclasses import replace
import hashlib
import json
from pathlib import Path

import numpy as np

import t167_start_audit as density
import t168_start_fields as fields
import t169_start as matched

ELECTRON = ("ele", "s", "radius", "nring", "phase")


def electron_sha(m):
    return hashlib.sha256("".join(fields.sha(m[k]) for k in ELECTRON).encode()).hexdigest()


def mix(cfg, load, expected, check):
    """Draw each species with the same RNG history it had in the corresponding T-169 run."""
    donors = {}
    for n in (cfg.n_ion, cfg.n_ele):
        check()
        m = load(replace(cfg, n_ion=n, n_ele=n))
        if density.fingerprint(m) != expected[n] or np.any(m["ele"][2]):
            raise ValueError(f"T-175 donor mismatch for {n} markers")
        if n == cfg.n_ion:
            donors["ions"] = m["ions"]
        else:
            donors.update({k: m[k] for k in ELECTRON})
        del m
    return donors


class SpeciesStart:
    def __init__(self, root, cfg, output_dir, pause_wanted, paused_exception_type):
        self.cfg, self.out = cfg, Path(output_dir)
        self.pause, self.paused = pause_wanted, paused_exception_type
        self.record = None
        nc = cfg.nx * cfg.ny
        if (cfg.nx != 96 or cfg.ny != 96 or cfg.rng_seed not in (1, 2)
                or sorted((cfg.n_ion, cfg.n_ele)) != [128*nc, 256*nc]):
            raise ValueError("expected a T-169 seed and the two T-169 counts")
        seed = f"seed{cfg.rng_seed}"
        self.i, self.e = cfg.n_ion // nc, cfg.n_ele // nc
        root = Path(root)
        cpu = json.loads((root / "findings/t168_start_fields.json").read_text(encoding="utf8"))
        original = json.loads((root / "findings/t169_matched_score.json").read_text(encoding="utf8"))
        if cpu["device"] != "cpu" or not cpu["flags"]["all_predictions_pass"]:
            raise ValueError("T-168 reference failed")
        self.expected = {p*nc: cpu["settings"][f"{seed}|m{p}"]["fingerprint_non_weight"] for p in (128, 256)}
        self.weights = cpu["settings"][f"{seed}|m{self.i}"]["sha256"]["ion_weights"]
        info = original["pairs"][seed]["matched_start"][str(self.i)]
        if (not info["passed"] or info["weights_sha256"] != self.weights
                or info["seed"] != cfg.rng_seed or info["ppc"] != self.i):
            raise ValueError("T-169 start inconsistent with T-168")
        self.ref = matched.read_fields(root / f"logs/t169_initial/{seed}_m{self.i}.npz", info["arrays_sha256"])
        saved = cpu["checkpoint_arrays"][f"{seed}|m{self.i}"]
        self.cpu = matched.read_fields(root / saved["npz"].replace(chr(92), "/"), saved["sha256"])

    def check(self):
        if self.pause():
            raise self.paused()

    def prepare(self, markers):
        from opentrap import lhd_box2d as B
        # The implicit unequal-count load has a different electron shuffle. Rebuild
        # both donors, including immutable ring data, on every resume.
        markers.clear()
        markers.update(mix(self.cfg, B.load_markers, self.expected, self.check))
        u = markers["ions"]
        u[4] = density.prescribed_weights(u[0], u[1], self.cfg.lx, self.cfg.ly,
                                          density.mode_recipe(), density.AMP, self.check)
        if fields.sha(u[4]) != self.weights:
            raise ValueError("prescribed ion weights differ from T-169")
        self.ih, self.eh = fields.sha(u), electron_sha(markers)

    def verify(self, box):
        self.check()
        if not (str(box.dev).startswith("cuda") and box.em and box.stage2 and box.f32):
            raise ValueError("expected production GPU grid")
        e = {k: getattr(box, "ele0" if k == "ele" else k).numpy() for k in ELECTRON}
        if fields.sha(box.ions0.numpy()) != self.ih or electron_sha(e) != self.eh:
            raise ValueError("device load differs from donor arrays")
        ex, ey, _ = box.fields_numpy()
        arrays = dict(phi_hat=fields.vec2_complex(box.phi_hat.numpy()),
                      db_hat=fields.vec2_complex(box.db_hat.numpy()), ex=ex, ey=ey)
        vs169 = matched.compare(arrays, self.ref, 1e-5)
        vs168 = matched.compare(arrays, self.cpu, 1e-5)
        self.out.mkdir(parents=True, exist_ok=True)
        tmp = self.out / "initial.tmp.npz"
        np.savez(tmp, **arrays)
        digest = fields._file_sha(tmp)
        tmp.replace(self.out / f"initial-{digest}.npz")
        self.record = dict(passed=True, seed=self.cfg.rng_seed, ion_ppc=self.i, electron_ppc=self.e, device=str(box.dev),
                           ions_sha256=self.ih, electrons_sha256=self.eh, weights_sha256=self.weights,
                           arrays_sha256=digest, t169_relative=vs169, cpu_relative=vs168)
        print("Species initial fields", json.dumps(self.record, allow_nan=False), flush=True)
