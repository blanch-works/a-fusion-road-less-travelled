"""T-199. Paired change of electron count in the T-198 temperature-gradient box."""
from dataclasses import replace
from functools import partial
import json
from pathlib import Path
import platform
import subprocess
import time

import numpy as np
import t198_gradient as warm

flat = warm.flat
ROOT = Path(__file__).resolve().parents[1]
sha = flat.driver.sha


def configs(c):
    high = warm.gradient_config(c)
    low = replace(c, n_ele=c.n_ion // 2)
    return low, high, replace(low, eta_e=high.eta_e)


def control(folder, test, cfg, versions, src):
    meta = json.loads((folder / "run.json").read_text())
    info = json.loads((folder / "platform.json").read_text())
    ms = meta["matched_start"]
    # ripple_window_kre may be a tuple in memory. Compare on the archive's JSON representation.
    expected = json.loads(json.dumps(cfg.to_dict(), allow_nan=False))
    if (info["test"] != test or info["versions"] != versions or info["sources"] != meta["sources"]
            or meta["config"] != expected or not meta["complete"] or not ms["passed"]
            or meta["seed"] != cfg.rng_seed or ms["seed"] != cfg.rng_seed or ms["experiment"] != test
            or ms["ion_ppc"] != 512 or ms["electron_ppc"] != cfg.n_ele // (cfg.nx*cfg.ny)):
        raise ValueError(f"{test} control mismatch")
    for key in ("src/opentrap/lhd_box2d.py", "scripts/t191_diag.py", "scripts/t191_counts.py"):
        if meta["sources"][key] != src[key]:
            raise ValueError(f"{test} changed source {key}")
    for name in ("series", "diagnostics"):
        if sha(folder / f"{name}.npz") != meta[name+"_sha256"]:
            raise ValueError(f"{test} changed archive")
    return ms


def check_load(markers, c, low, high):
    u = markers["ions"]
    original, error = warm.match_ions(c, u, low)
    ions, weights = warm.fields.sha(u), warm.fields.sha(u[4])
    electrons = warm.donor.electron_sha(markers)
    if (ions != high["ions_sha256"] or original != high["reference_ions_sha256"]
            or weights != high["weights_sha256"] or electrons != low["electrons_sha256"]
            or electrons == high["electrons_sha256"] or np.any(markers["ele"][2]) or error >= 1e-12):
        raise ValueError("gradient ions or flat electrons differ from matched controls")
    return original, error, electrons, dict(ions_sha256=ions, weights_sha256=weights)


class Gradient(flat.High):
    def __init__(self, cfg, out, pause, *, high_start, **kwargs):
        super().__init__(cfg, out, pause, **kwargs)
        c = flat.B.BoxConfig(**self.reference["config"])
        self.original_cfg, _, expected = configs(c)
        if cfg.to_dict() != expected.to_dict():
            raise ValueError("wrong T-199 config")
        self.e, self.high_start = 256, high_start

    def prepare(self, markers):
        self.check()
        markers.clear()
        # Separate equal-count loads preserve the exact T-193 random streams.
        markers.update(flat.donor.load(self.cfg, self.check))
        self.original, self.error, self.expected_e, self.high = check_load(
            markers, self.original_cfg, self.low, self.high_start)
        self.check()

    def verify(self, box):
        warm.CountStart.verify(self, box)
        delta = self.record.pop("t169_relative")
        if not all(0 <= v < 1e-5 for v in delta.values()):
            raise ValueError("initial fields differ from T-193")
        self.record.update(experiment="T-199", gpu_vs_flat=delta, xi_max_error=self.error,
                           control_sha256=self.low["arrays_sha256"], reference_ions_sha256=self.original)
        self.checkpoints.attach(box, self.diagnostics)
        print("T-199 verified", delta, self.error, flush=True)


def main():
    start = time.monotonic()
    ref = json.loads((ROOT / "reference.json").read_text())
    low, high, c = configs(flat.B.BoxConfig(**ref["config"]))
    seed = c.rng_seed
    gpu = subprocess.check_output(["nvidia-smi", "--query-gpu=name,driver_version",
                                   "--format=csv,noheader"], text=True).strip()
    if "A100" not in gpu or "40GB" not in gpu or not flat.B.default_device().startswith("cuda"):
        raise ValueError("expected the 40 GB A100")
    versions = dict(gpu=gpu, python=platform.python_version(), numpy=np.__version__,
                    scipy=flat.scipy.__version__, warp=flat.wp.__version__)
    src = {p.relative_to(ROOT).as_posix(): sha(p) for d in ("src", "scripts") for p in (ROOT/d).rglob("*.py")}
    src["reference.json"] = sha(ROOT / "reference.json")
    prior = ROOT.parent / ("fusion_t193" if seed == 1 else "fusion_t193_seed2") / "output"
    other = ROOT.parent / f"fusion_t198_seed{seed}" / "output"
    ms = control(prior, "T-193", low, versions, src)
    ws = control(other, "T-198", high, versions, src)
    for name, path in (("flat", prior), ("gradient", other)):
        src[name+"/run.json"] = sha(path/"run.json")
    saver = flat.Periodic(ROOT, seed)
    saver.tag = f"t199_seed{seed}"
    deps = dict(cfg=replace(c, n_ion=128*9216, n_ele=128*9216),
                run_box=saver.wrap(flat.B.run_box), pause=flat.PauseRequest(),
                lower_priority=flat.lower_priority, sources=src,
                config_check=dict(identical=True, reference=f"T-193 seed{seed} A100"),
                count_start=partial(Gradient, reference=ref, low=ms, low_dir=prior,
                                    high_start=ws, checkpoints=saver))
    out = ROOT/"output"
    rc = flat.driver.main(["--ions", "512", "--electrons", "256", "--seed", str(seed),
                           "--out-dir", str(out)], deps=deps)
    if not rc:
        flat.driver.write_json(out/"platform.json", dict(test="T-199", elapsed=time.monotonic()-start,
                                                         versions=versions, sources=src))
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
