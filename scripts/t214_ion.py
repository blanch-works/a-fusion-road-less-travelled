"""T-214. Ion temperature gradient replacing the T-198 electron gradient at equal pressure slope."""
from dataclasses import replace
from functools import partial
import json
from pathlib import Path
import platform
import subprocess
import time

import numpy as np
from t198_gradient import flat, gradient_config as mixed_config
from t191_start import donor, fields, recipe, matched
from t213_diag import Recorder

NEW = {'scripts/t214_ion.py', 'scripts/t213_diag.py'}

ROOT = Path(__file__).resolve().parents[1]


def ion_config(c):
    if (c.nx, c.ny, c.n_ion, c.n_ele, c.diag_every, c.n_steps, c.d, c.tau, c.beta,
            c.eta_i, c.eta_e, c.em, c.ion_grad_b, c.grid_fp32, c.ion_orbit) != (
            96, 96, 512*9216, 512*9216, 87, 87000, .2, 1., .3, 0., .5, True, True, True, "true"):
        raise ValueError("wrong mixed control")
    g = replace(c, eta_e=0., eta_i=.5)
    if c.rng_seed not in (1, 2) or c.kappa_b != .1875 or g.kappa_b != c.kappa_b:
        raise ValueError("pressure balance or seed")
    if g.d * (2 + g.eta_i) != c.d * (2 + c.eta_e):
        raise ValueError("total pressure slope")
    return g


def match_ions(c, ions, ms):
    # Fixed d kappa_b preserves the complete array, including the orbit coordinate.
    if ions.shape != (6, c.n_ion) or not np.isfinite(ions).all():
        raise ValueError("invalid ion state")
    vy = ions[3]
    arg = 1 - 2 * (c.d * c.kappa_b) * vy
    if np.min(arg) <= 0:
        raise ValueError("no regular orbit root")
    error = float(np.max(np.abs(ions[5] + 2*vy/(1+np.sqrt(arg)))))
    if error > 1e-12:
        raise ValueError("incorrect initial orbit")
    original = fields.sha(ions)
    if original != ms["ions_sha256"] or fields.sha(ions[4]) != ms["weights_sha256"]:
        raise ValueError("mixed markers changed")
    return original, error


class IonGradient(flat.High):
    def __init__(self, cfg, out, pause, **kwargs):
        super().__init__(cfg, out, pause, **kwargs)
        self.mixed_cfg = mixed_config(flat.B.BoxConfig(**self.reference["config"]))
        if ion_config(self.mixed_cfg).to_dict() != cfg.to_dict():
            raise ValueError("unexpected ion configuration")

    def prepare(self, markers):
        self.check()
        self.expected_e = donor.electron_sha(markers)
        if self.expected_e != self.low["electrons_sha256"] or np.any(markers["ele"][2]):
            raise ValueError("electron load changed")
        u = markers["ions"]
        u[4] = recipe.prescribed_weights(u[0], u[1], self.cfg.lx, self.cfg.ly,
                                         recipe.mode_recipe(), recipe.AMP, self.check)
        self.original, self.error = match_ions(self.mixed_cfg, u, self.low)
        self.high = dict(ions_sha256=fields.sha(u), weights_sha256=fields.sha(u[4]))
        self.check()

    def verify(self, box):
        # Keep T-191 frozen. Its verify binds a flat-ion recorder directly.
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
        delta = self.record.pop("t169_relative")
        if not all(0 <= v < 1e-5 for v in delta.values()):
            raise ValueError("starting fields changed")
        self.record.update(experiment="T-214", gpu_vs_mixed=delta, xi_max_error=self.error,
                           control_sha256=self.low["arrays_sha256"], reference_ions_sha256=self.original)
        self.checkpoints.attach(box, self.diagnostics)
        print("T-214 verified", delta, self.error, flush=True)


def main():
    start = time.monotonic()
    ref = json.loads((ROOT/"reference.json").read_text())
    c = mixed_config(flat.B.BoxConfig(**ref["config"]))
    cfg = ion_config(c)
    seed = cfg.rng_seed
    prior = ROOT.parent/f"fusion_t198_seed{seed}"/"output"
    record = json.loads((prior/"run.json").read_text())
    info = json.loads((prior/"platform.json").read_text())
    ms = record["matched_start"]
    hw = subprocess.check_output(["nvidia-smi","--query-gpu=name,driver_version",
                                  "--format=csv,noheader"], text=True,
                                  creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0)).strip()
    versions = dict(gpu=hw, python=platform.python_version(), numpy=np.__version__,
                    scipy=flat.scipy.__version__, warp=flat.wp.__version__)
    if ("A100" not in hw or "40GB" not in hw or versions != info["versions"]
            or not flat.B.default_device().startswith("cuda") or info["test"] != "T-198"
            or info["sources"] != record["sources"] or record["config"] != c.to_dict()
            or not record["complete"] or record["seed"] != seed or not ms["passed"]
            or ms["experiment"] != "T-198" or ms["seed"] != seed):
        raise ValueError("wrong A100 or control")
    sha = flat.driver.sha
    for name in ("series", "diagnostics"):
        if sha(prior/f"{name}.npz") != record[name+"_sha256"]:
            raise ValueError("control archive changed")
    src = {p.relative_to(ROOT).as_posix(): sha(p) for d in ("src","scripts") for p in (ROOT/d).rglob("*.py")}
    src["reference.json"] = sha(ROOT/"reference.json")
    for name, digest in src.items():
        if name not in NEW and record["sources"].get(name) != digest:
            raise ValueError(f"changed input {name}")
    if not NEW <= set(src) or set(src) - NEW != set(record["sources"]) - {"control/run.json"}:
        raise ValueError("wrong source set")
    src["control/run.json"] = sha(prior/"run.json")
    saver = flat.Periodic(ROOT, seed)
    saver.tag = f"t214_seed{seed}"
    deps = dict(cfg=replace(cfg, n_ion=128*9216, n_ele=128*9216),
                run_box=saver.wrap(flat.B.run_box), pause=flat.PauseRequest(),
                lower_priority=flat.lower_priority, sources=src,
                config_check=dict(identical=True, reference=f"T-198 seed{seed} A100"),
                count_start=partial(IonGradient, reference=ref, low=ms, low_dir=prior, checkpoints=saver))
    out = ROOT/"output"
    rc = flat.driver.main(["--ions","512","--electrons","512","--seed",str(seed),
                           "--out-dir",str(out)], deps=deps)
    if not rc:
        flat.driver.write_json(out/"platform.json", dict(test="T-214", elapsed=time.monotonic()-start,
                                                           versions=versions, sources=src))
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
