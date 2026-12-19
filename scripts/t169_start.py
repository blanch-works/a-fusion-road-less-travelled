"""T-169 controlled initialisation and pre-step checks on the actual GPU box."""
import json
from pathlib import Path

import numpy as np

import t167_start_audit as density
import t168_start_fields as fields


def compare(actual, reference, limit):
    mask = fields.retained_mask(96, 96)
    delta = fields.matched(actual, reference, mask, fields.multiplicity(96, 96))
    if not all(np.isfinite(v) and v < limit for v in delta.values()):
        raise ValueError(f"T-169 initial field mismatch at limit {limit}: {delta}")
    return delta


def read_fields(path, digest):
    if fields._file_sha(path) != digest:
        raise ValueError(f"T-169 initial fields changed: {path}")
    with np.load(path, allow_pickle=False) as z:
        return {k: z[k] for k in ("phi_hat", "db_hat", "ex", "ey")}


class MatchedStart:
    def __init__(self, root, cfg, ppc, rows, pause, paused):
        self.root, self.cfg, self.ppc = Path(root), cfg, ppc
        self.pause, self.paused = pause, paused
        self.seed = cfg.rng_seed
        self.name = f"seed{self.seed}|m{ppc}"
        cpu = json.loads((self.root / "findings/t168_start_fields.json").read_text(encoding="utf-8"))
        if not cpu["flags"]["all_predictions_pass"] or cpu["device"] != "cpu":
            raise ValueError("T-168 prerequisite failed")
        self.expected = cpu["settings"][self.name]
        saved = cpu["checkpoint_arrays"][self.name]
        self.reference = read_fields(self.root / saved["npz"].replace(chr(92), "/"), saved["sha256"])
        self.pair = None
        self.directory = self.root / "logs" / "t169_initial"
        if ppc == 256:
            prev = rows.get(f"S2|d0.2|m128|fixed{self.seed}", {})
            info = prev.get("matched_start", {})
            if not (prev.get("complete") and prev.get("counts") and info.get("passed")
                    and info.get("recipe") == "T-167" and info.get("seed") == self.seed and info.get("ppc") == 128):
                raise ValueError("T-169 requires the completed matching 128 row")
            self.pair = read_fields(self.directory / f"seed{self.seed}_m128.npz", info["arrays_sha256"])
        self.record = None

    def check_pause(self):
        if self.pause():
            raise self.paused()

    def prepare(self, markers):
        self.check_pause()
        ions = markers["ions"]
        if (density.fingerprint(markers) != self.expected["fingerprint_non_weight"]
                or np.any(markers["ele"][2])):
            raise ValueError("T-169 marker state differs from T-168")
        w = density.prescribed_weights(ions[0], ions[1], self.cfg.lx, self.cfg.ly,
                                       density.mode_recipe(), density.AMP, self.check_pause)
        if fields.sha(w) != self.expected["sha256"]["ion_weights"]:
            raise ValueError("T-169 prescribed weights differ from T-168")
        ions[4] = w

    def verify(self, box):
        self.check_pause()
        if not str(box.dev).startswith("cuda") or not (box.em and box.f32 and box.stage2):
            raise ValueError("T-169 requires the production electromagnetic GPU grid")
        ex, ey, _ = box.fields_numpy()
        actual = dict(phi_hat=fields.vec2_complex(box.phi_hat.numpy()),
                      db_hat=fields.vec2_complex(box.db_hat.numpy()), ex=ex, ey=ey)
        against_cpu = compare(actual, self.reference, 1e-5)
        against_128 = compare(actual, self.pair, .01) if self.pair is not None else None
        self.directory.mkdir(parents=True, exist_ok=True)
        path = self.directory / f"seed{self.seed}_m{self.ppc}.npz"
        tmp = path.with_suffix(".tmp.npz")
        np.savez(tmp, **actual)
        tmp.replace(path)
        self.record = dict(recipe="T-167", seed=self.seed, ppc=self.ppc, passed=True,
                           device=str(box.dev), cpu_relative=against_cpu, paired_relative=against_128,
                           arrays_sha256=fields._file_sha(path), weights_sha256=self.expected["sha256"]["ion_weights"])
        print("T-169 initial fields " + json.dumps(self.record, allow_nan=False), flush=True)
