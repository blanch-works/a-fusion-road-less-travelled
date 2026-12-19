"""T-211. Local weak density-only drive for comparison with T-192 draw one."""
from dataclasses import replace
import json
from pathlib import Path
import sys

import numpy as np
import t191_counts as driver
import t191_start as start
from opentrap import lhd_box2d as box

ROOT = driver.ROOT
N = 130500
OUT = ROOT / "logs/t211/seed1"
ARGS = ["--seed", "1", "--ions", "512", "--electrons", "512", "--out-dir", str(OUT)]


def read(path):
    return json.loads(path.read_text(encoding="utf8"))


def configurations(base, saved):
    if (base.nx, base.ny, base.d, base.eta_e, base.eta_i, base.rng_seed,
            base.ion_grad_b, base.kappa_b, base.diag_every) != (96, 96, .2, 0, 0, 1, True, .15, 87):
        raise ValueError("unexpected density reference")
    high = replace(base, n_ion=512*96**2, n_ele=512*96**2, t_end=87000*base.dt)
    low = replace(high, d=.16, t_end=N*base.dt)
    # BoxConfig.to_dict leaves ripple_window_kre as a tuple. JSON stores a list.
    if json.loads(json.dumps(high.to_dict())) != saved or low.n_steps != N or high.n_steps != 87000:
        raise ValueError("T-192 control or time grid changed")
    return high, low


def orbit_error(c, u):
    disc = 1 - 2*c.d*c.kappa_b*u[3]
    if not np.all(disc > 0):
        raise ValueError("invalid orbit root")
    err = float(np.max(np.abs(u[5] + 2*u[3]/(1+np.sqrt(disc)))))
    if not err < 1e-12:
        raise ValueError("incorrect initial orbit")
    return err


class DensityStart(start.CountStart):
    def __init__(self, cfg, out, pause, high, control, ref):
        super().__init__(ROOT, cfg, out, pause, driver.Paused)
        self.base, self.control, self.ref = high, control, ref
        if any(self.high[k] != control[k] for k in ("ions_sha256", "weights_sha256", "electrons_sha256")):
            raise ValueError("T-190 donor differs from local control")

    def prepare(self, markers):
        self.check()
        u = markers["ions"]
        self.err = orbit_error(self.cfg, u)
        original = u[5].copy()
        self.high = dict(self.high, ions_sha256=self.control["ions_sha256"])
        try:
            # Check the entire original donor, including the different orbit row.
            u[5] = box.initial_xi(self.base, u[3])
            super().prepare(markers)
        finally:
            u[5] = original
        self.high["ions_sha256"] = start.fields.sha(u)
        if self.high["ions_sha256"] == self.control["ions_sha256"]:
            raise ValueError("orbit did not change")

    def verify(self, device):
        super().verify(device)
        rel = self.record.pop("t169_relative")
        if set(rel) != {"phi", "db", "e"} or not all(0 <= x < 1e-5 for x in rel.values()):
            raise ValueError("initial fields differ from T-192")
        self.record.update(experiment="T-211", reference_ions_sha256=self.control["ions_sha256"],
                           control_sha256=self.control["arrays_sha256"], xi_max_error=self.err,
                           gpu_vs_local=rel)
        print("T-211 verified", json.dumps(self.record, allow_nan=False), flush=True)


def dependencies():
    deps = driver.real_deps(str(ROOT/"findings/t145_lhd_box.json"), 1)
    parent = ROOT/"logs/t191/seed1_i512_e512"
    score_path = ROOT/"findings/t192_seed1.json"
    score, run, state = read(score_path), read(parent/"run.json"), read(parent/"state.json")
    high, low = configurations(deps["cfg"], run["config"])
    h = score["seeds"]["seed1"]["runs"]["H"]
    control = h["matched_start"]
    if not (score["test"] == "T-192" and score["seed1_only"] and run["complete"] and state["complete"]
            and run["sources"] == deps["sources"] and run["n_samples"] == 1001
            and run["matched_start"] == state["matched_start"] == control and control["passed"]
            and run["combo"] == h["combo"] == "seed1_i512_e512"):
        raise ValueError("unverified T-192 control")
    for key in ("series", "diagnostics"):
        digest = driver.sha(parent/f"{key}.npz")
        if digest != h[key+"_sha256"] or digest != run[key+"_sha256"]:
            raise ValueError(f"altered control {key}")
    digest = control["arrays_sha256"]
    ref = start.matched.read_fields(parent/f"start/initial-{digest}.npz", digest)

    def factory(cfg, out, pause):
        if cfg.to_dict() != low.to_dict():
            raise ValueError("T-211 configuration mismatch")
        return DensityStart(cfg, out, pause, high, control, ref)

    deps["sources"].update({"t211_density.py": driver.sha(__file__),
                            "parent/run.json": driver.sha(parent/"run.json"),
                            "t192_seed1.json": driver.sha(score_path)})
    deps.update(cfg=replace(deps["cfg"], d=.16), count_start=factory,
                config_check=dict(identical=True, reference="T-192 seed1 local"))
    return deps


def run(deps, out=OUT):
    # The frozen driver builds its resume command from __file__ and argv.
    # Scope the three overrides to this single solver call, after source checks.
    saved = driver.N_END, driver.TEST, driver.__file__
    try:
        driver.N_END, driver.TEST, driver.__file__ = N, "T-211", __file__
        return driver.main([*ARGS[:-1], str(out)], deps=deps)
    finally:
        driver.N_END, driver.TEST, driver.__file__ = saved


def main(argv):
    if argv and argv != ARGS:
        raise ValueError("only the fixed T-211 configuration is allowed")
    return run(dependencies())


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
