"""T-194. Same-machine electron doubling on the A100. Run via scripts/launch.py."""
from pathlib import Path
from functools import partial
import dataclasses
import json
import platform
import subprocess
import sys
import time

import numpy as np
import scipy
import warp as wp
import t193_donor as donor
import t191_counts as driver
from t194_checkpoint import Periodic
from t191_start import CountStart
from t169_start import read_fields
from opentrap import lhd_box2d as B
from opentrap.runctl import lower_priority, PauseRequest

ROOT = Path(__file__).resolve().parents[1]


def validate_control(ref, low, cfg, sources):
    seed = cfg.rng_seed
    if (cfg.nx, cfg.ny, cfg.d, cfg.n_ion, cfg.n_ele, cfg.diag_every, cfg.n_steps) != (
            96, 96, .2, 512*9216, 512*9216, 87, 87000) or seed not in (1, 2):
        raise ValueError("wrong high config")
    ms = low["matched_start"]
    if (not low["complete"] or low["seed"] != seed or low["combo"] != f"seed{seed}_i512_e256"
            or not ms["passed"] or ms["experiment"] != "T-193" or ms["seed"] != seed
            or low["config"] != dict(cfg.to_dict(), n_ele=256*9216)
            or ref["config"] != cfg.to_dict()):
        raise ValueError("wrong A100 low control")
    for k in ("src/opentrap/lhd_box2d.py", "scripts/t191_diag.py", "scripts/t191_counts.py"):
        if low["sources"][k] != sources[k]:
            raise ValueError(f"control source changed: {k}")


def check_markers(h, weights, ref, low):
    expected = ref["hashes"]
    if set(h) != set(expected):
        raise ValueError("donor keys")
    matches = {k: h[k] == v for k, v in expected.items()}
    if not all(v for k, v in matches.items() if not k.endswith("_sha256")):
        raise ValueError("donor differs beyond quantisation")
    if matches["ions_sha256"] and weights != ref["weights_sha256"]:
        raise ValueError("local weight hash")
    if (h["ions_sha256"] != low["ions_sha256"] or weights != low["weights_sha256"]
            or h["electrons_sha256"] == low["electrons_sha256"]):
        raise ValueError("expected identical A100 ions and different electrons")
    return matches


class High(CountStart):
    def __init__(self, cfg, out, pause, *, reference, low, low_dir, checkpoints):
        self.cfg, self.out, self.pause, self.paused = cfg, out, pause, driver.Paused
        self.e, self.record, self.recorder = 512, None, None
        self.reference, self.low = reference, low
        self.checkpoints = checkpoints
        digest = low["arrays_sha256"]
        self.ref = read_fields(low_dir/f"start/initial-{digest}.npz", digest)
        self.cpu = read_fields(ROOT/"cpu.npz", reference["local_cpu"])

    def prepare(self, markers):
        self.check()
        if self.cfg.to_dict() != self.reference["config"] or np.any(markers["ele"][2]):
            raise ValueError("config or electron weights")
        u = markers["ions"]
        u[4] = donor.recipe.prescribed_weights(u[0], u[1], self.cfg.lx, self.cfg.ly,
                                                donor.recipe.mode_recipe(), donor.recipe.AMP, self.check)
        h = donor.hashes(markers)
        weights = donor.fields.sha(u[4])
        self.matches = check_markers(h, weights, self.reference, self.low)
        self.expected_e = h["electrons_sha256"]
        self.high = dict(ions_sha256=h["ions_sha256"], weights_sha256=weights)
        print("T-194 matched A100 ions, local hash checks", self.matches, flush=True)

    def verify(self, box):
        super().verify(box)
        delta = self.record.pop("t169_relative")
        if max(delta.values()) >= 1e-5:
            raise ValueError("A100 high vs low initial fields")
        self.record.update(gpu_vs_low=delta, hash_checks=self.matches, experiment="T-194")
        self.checkpoints.attach(box, self.diagnostics)
        print("T-194 verified", delta, flush=True)


def main():
    start = time.monotonic()
    ref = json.loads((ROOT/"reference.json").read_text())
    cfg = B.BoxConfig(**ref["config"])
    seed = cfg.rng_seed
    low_dir = ROOT.parent / ("fusion_t193" if seed == 1 else "fusion_t193_seed2") / "output"
    low = json.loads((low_dir/"run.json").read_text())
    info = json.loads((low_dir/"platform.json").read_text())
    hw = subprocess.check_output(["nvidia-smi", "--query-gpu=name,driver_version",
                                  "--format=csv,noheader"], text=True)
    versions = dict(gpu=hw.strip(), python=platform.python_version(), numpy=np.__version__,
                    scipy=scipy.__version__, warp=wp.__version__)
    if ("A100" not in hw or not B.default_device().startswith("cuda") or info["test"] != "T-193"
            or info["versions"] != versions or info["sources"] != low["sources"]):
        raise ValueError("different platform")
    for name in ("series", "diagnostics"):
        if driver.sha(low_dir/f"{name}.npz") != low[name+"_sha256"]:
            raise ValueError("control archive changed")
    src = {str(p.relative_to(ROOT)): driver.sha(p) for folder in ("src", "scripts")
           for p in (ROOT/folder).rglob("*.py")}
    src["reference.json"] = driver.sha(ROOT/"reference.json")
    src["control/run.json"] = driver.sha(low_dir/"run.json")
    validate_control(ref, low, cfg, src)
    checkpoints = Periodic(ROOT, seed)
    deps = dict(cfg=dataclasses.replace(cfg, n_ion=128*9216, n_ele=128*9216),
                run_box=checkpoints.wrap(B.run_box),
                count_start=partial(High, reference=ref, low=low["matched_start"],
                                    low_dir=low_dir, checkpoints=checkpoints),
                pause=PauseRequest(), lower_priority=lower_priority,
                sources=src, config_check=dict(identical=True, reference=f"T-193 seed{seed} A100"))
    out = ROOT/"output"
    rc = driver.main(["--ions", "512", "--electrons", "512", "--seed", str(seed),
                      "--out-dir", str(out)], deps=deps)
    if not rc:
        result = dict(test="T-194", elapsed=time.monotonic()-start, versions=versions, sources=src)
        (out/"platform.json").write_text(json.dumps(result, indent=1))
        print("T-194 complete", result["elapsed"], flush=True)
    return rc


if __name__ == "__main__":
    sys.exit(main())
