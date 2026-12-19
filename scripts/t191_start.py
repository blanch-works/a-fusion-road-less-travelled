"""Verified T-190 ions with the original electron and ring draw. Only the ion count changes."""
from pathlib import Path
import json
import numpy as np
import t167_start_audit as recipe
import t168_start_fields as fields
import t169_start as matched
import t175_start as donor
from t191_diag import Recorder


class CountStart:
    def __init__(self, root, cfg, output_dir, pause_wanted, paused_exception_type):
        self.cfg, self.out = cfg, Path(output_dir)
        self.pause, self.paused = pause_wanted, paused_exception_type
        self.record = None
        self.recorder = None
        seed = cfg.rng_seed
        n = 96**2
        if (cfg.nx != 96 or cfg.ny != 96 or seed not in (1, 2) or cfg.n_ion != 512*n
                or cfg.n_ele not in (256*n, 512*n)):
            raise ValueError("unexpected T-191 count or seed")
        self.e = cfg.n_ele//n
        root = Path(root)

        def finding(name):
            return json.loads((root/"findings"/(name+".json")).read_text(encoding="utf8"))

        cpu = finding("t190_donors")
        self.high = h = cpu["settings"][f"seed{seed}|m512"]
        origin = finding("t169_matched_score")["pairs"][f"seed{seed}"]["matched_start"]["256"]
        if not (cpu["all_passed"] and h["passed"] and all(h["flags"].values())
                and origin["passed"] and origin["seed"] == seed and origin["ppc"] == 256):
            raise ValueError("unqualified starting data")
        self.cpu = matched.read_fields(root/f"logs/t190/seed{seed}_m512.npz", h["arrays_sha256"])
        self.ref = matched.read_fields(root/f"logs/t169_initial/seed{seed}_m256.npz", origin["arrays_sha256"])
        matched.compare(self.cpu, self.ref, .01)
        self.expected = {512*n: h["fingerprint_non_weight"]}
        self.expected_e = h["electrons_sha256"]
        if self.e == 256:
            low = finding("t168_start_fields")["settings"][f"seed{seed}|m256"]
            if origin["weights_sha256"] != low["sha256"]["ion_weights"]:
                raise ValueError("m256 reference has changed")
            self.expected[256*n] = low["fingerprint_non_weight"]
            prior = finding("t175_species_score" if seed == 1 else "t182_species_score")
            e = prior["runs"]["E"]["matched_start"]
            if not (e["passed"] and e["seed"] == seed and e["electron_ppc"] == 256):
                raise ValueError("invalid electron reference")
            self.expected_e = e["electrons_sha256"]

    def check(self):
        if self.pause():
            raise self.paused()

    def prepare(self, markers):
        from opentrap import lhd_box2d as B
        self.check()
        c = self.cfg
        if c.n_ion != c.n_ele:
            markers.clear()
            markers.update(donor.mix(c, B.load_markers, self.expected, self.check))
        elif recipe.fingerprint(markers) != self.expected[c.n_ion]:
            raise ValueError("m512 load mismatch")
        u = markers["ions"]
        if donor.electron_sha(markers) != self.expected_e or np.any(markers["ele"][2]):
            raise ValueError("electron donor mismatch")
        u[4] = recipe.prescribed_weights(u[0], u[1], c.lx, c.ly, recipe.mode_recipe(), recipe.AMP, self.check)
        if fields.sha(u[4]) != self.high["weights_sha256"] or fields.sha(u) != self.high["ions_sha256"]:
            raise ValueError("ion donor mismatch")

    def verify(self, box):
        self.check()
        if not (str(box.dev).startswith("cuda") and box.em and box.stage2 and box.f32):
            raise ValueError("expected production GPU grid")
        e = {k: getattr(box, "ele0" if k == "ele" else k).numpy() for k in donor.ELECTRON}
        if fields.sha(box.ions0.numpy()) != self.high["ions_sha256"] or donor.electron_sha(e) != self.expected_e:
            raise ValueError("device arrays differ from donors")
        ex, ey, _ = box.fields_numpy()
        arrays = dict(phi_hat=fields.vec2_complex(box.phi_hat.numpy()),
                      db_hat=fields.vec2_complex(box.db_hat.numpy()), ex=ex, ey=ey)
        vs190 = matched.compare(arrays, self.cpu, 1e-5)
        vs256 = matched.compare(arrays, self.ref, .01)
        self.out.mkdir(parents=True, exist_ok=True)
        tmp = self.out/"initial.tmp.npz"
        np.savez(tmp, **arrays)
        digest = fields._file_sha(tmp)
        tmp.replace(self.out/f"initial-{digest}.npz")
        self.recorder = Recorder(box)
        self.record = dict(passed=True, seed=self.cfg.rng_seed, ion_ppc=512, electron_ppc=self.e,
                           device=str(box.dev), recipe="T-167", ions_sha256=self.high["ions_sha256"],
                           electrons_sha256=self.expected_e, weights_sha256=self.high["weights_sha256"],
                           arrays_sha256=digest, t169_relative=vs256, cpu_relative=vs190)
        print("T-191 verified", json.dumps(self.record, allow_nan=False), flush=True)

    def diagnostics(self):
        return self.recorder.diagnostics()
