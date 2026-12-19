"""96² control on the second A100. Same T-190 512/512 start as T-194."""
import dataclasses
import json
import platform
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import scipy
import warp as wp
from opentrap import lhd_box2d as B
from opentrap.runctl import PauseRequest, lower_priority
import t191_counts as driver
import t193_donor as donor
from t169_start import read_fields
from t191_start import CountStart
from t194_checkpoint import Periodic

ROOT = Path(__file__).resolve().parents[1]


def validate(c):
    if (c.nx, c.ny, c.n_ion, c.n_ele, c.rng_seed, c.diag_every, c.n_steps,
            c.d, c.eta_i, c.eta_e) != (96, 96, 512*9216, 512*9216, 1, 87, 87000, .2, 0., 0.):
        raise ValueError("unexpected control")


def execute(root, test, starter, cfg, checkpoint, ref):
    begin = time.monotonic()
    hw = subprocess.check_output(["nvidia-smi", "--query-gpu=name,driver_version",
                                  "--format=csv,noheader"], text=True).strip()
    versions = dict(gpu=hw, python=platform.python_version(), numpy=np.__version__,
                    scipy=scipy.__version__, warp=wp.__version__)
    if "A100" not in hw or "80GB" not in hw or not B.default_device().startswith("cuda"):
        raise ValueError("wrong assignment")
    sources = {p.relative_to(root).as_posix(): driver.sha(p) for folder in ("src","scripts")
               for p in (root/folder).rglob("*.py")}
    sources["reference.json"] = driver.sha(root/"reference.json")
    for name, digest in ref["sources"].items():
        if sources[name] != digest:
            raise ValueError("changed source: "+name)
    n = cfg.nx * cfg.ny
    deps = dict(cfg=dataclasses.replace(cfg, n_ion=128*n, n_ele=128*n),
                count_start=starter, run_box=checkpoint.wrap(B.run_box),
                pause=PauseRequest(), lower_priority=lower_priority, sources=sources,
                config_check=dict(identical=True, reference=ref["origin"]))
    out = root/"output"
    rc = driver.main(["--ions","512","--electrons","512","--seed","1","--out-dir",str(out)], deps=deps)
    if not rc:
        driver.write_json(out/"platform.json",dict(test=test, elapsed=time.monotonic()-begin,
                                                     versions=versions, sources=sources))
    return rc


def main():
    ref = json.loads((ROOT/"reference.json").read_text())
    cfg = B.BoxConfig(**ref["config"])
    validate(cfg)
    saver = Periodic(ROOT, 1)
    saver.tag = "t196_seed1"

    class Control(CountStart):
        def __init__(self, c, out, pause):
            validate(c)
            if c.to_dict() != ref["config"]:
                raise ValueError("control changed")
            self.cfg, self.out, self.pause, self.paused = c, out, pause, driver.Paused
            self.e, self.record, self.recorder = 512, None, None
            self.cpu = read_fields(ROOT/"cpu.npz", ref["local_cpu"])
            self.ref = read_fields(ROOT/"initial.npz", ref["local_gpu"])

        def prepare(self, markers):
            self.check()
            if np.any(markers["ele"][2]):
                raise ValueError("electron weights")
            u = markers["ions"]
            u[4] = donor.recipe.prescribed_weights(u[0], u[1], cfg.lx, cfg.ly,
                                                  donor.recipe.mode_recipe(), donor.recipe.AMP, self.check)
            h = donor.hashes(markers)
            self.matches = {k: v == ref["hashes"][k] for k, v in h.items()}
            if not all(v for k,v in self.matches.items() if not k.endswith("_sha256")):
                raise ValueError("T-190 quantised start mismatch")
            self.high = dict(ions_sha256=h["ions_sha256"], weights_sha256=donor.fields.sha(u[4]))
            self.expected_e = h["electrons_sha256"]

        def verify(self, box):
            super().verify(box)
            delta = self.record.pop("t169_relative")
            if max(delta.values()) >= 1e-5:
                raise ValueError("control field mismatch")
            self.record.update(gpu_vs_local=delta, experiment="T-196", hash_checks=self.matches)
            saver.attach(box, self.diagnostics)
            print("T-196 accepted", delta, self.matches, flush=True)

    return execute(ROOT, "T-196", Control, cfg, saver, ref)


if __name__ == "__main__":
    sys.exit(main())
