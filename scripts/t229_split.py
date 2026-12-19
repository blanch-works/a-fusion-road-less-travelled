"""T-229. One local equal-slope run. Preserve the T-213 and T-191 archived sources."""
from dataclasses import replace
import json
from pathlib import Path
import sys
import numpy as np
import warp as wp

from opentrap import lhd_box2d as B
import t191_counts as driver
from t191_start import donor, fields, matched
from t191_diag import MOMENTS, STRIPES, Recorder as FlatRecorder, _init, _zero, _rings, bands
from t211_density import DensityStart, read
from t213_diag import _ions

ROOT = driver.ROOT
N = 130500
OUT = ROOT/"logs/t229/seed2"
ARGS = ["--seed", "2", "--ions", "512", "--electrons", "512", "--out-dir", str(OUT)]


# Preserve the T-213 enqueue/fetch contract. Reuse its actual Warp ion kernel.
class Recorder(FlatRecorder):
    def __init__(self, box):
        c = box.cfg
        if not (box.em and box.stage2 and box.f32 and c.ion_orbit == "true" and c.shape_correction
                and c.ion_grad_b and c.eta_e == c.eta_i == .25
                and not c.linear and not getattr(box, "_has_t191", False)):
            raise ValueError("expected one attachment to the T-229 equal-gradient box")
        self.rows = []
        kx, ky = np.meshgrid(*B.wavenumbers(c))
        mask = B.response_table(c) != 0
        shape = (np.sinc(kx*c.lx/c.nx/(2*np.pi))*np.sinc(ky*c.ly/c.ny/(2*np.pi)))**2
        debye = ((kx*kx+ky*ky)*c.lambda_de2*shape/c.tau)[mask]
        grids = wp.empty((8*box.kmax, c.ny, c.nx), dtype=wp.float64, device=box.dev)
        buf = wp.empty((box.kmax, STRIPES, 5), dtype=wp.float64, device=box.dev)
        enqueue, fetch = box.diag_enqueue, box.fetch

        def record():
            enqueue()  # increments slot on device, including in a captured graph
            wp.launch(_init, (c.ny, c.nx), inputs=[box.slot, box.ey, box.db, grids], device=box.dev)
            wp.launch(_zero, (STRIPES, 5), inputs=[box.slot, buf], device=box.dev)
            args = [box.inv_dx, box.inv_dy, c.nx, c.ny]
            wp.launch(_ions, c.n_ion, inputs=[box.slot, grids, box.ions0, *args, box.ex,
                                             box.ey, c.d, c.eta_i, buf, STRIPES], device=box.dev)
            wp.launch(_rings, c.n_ele, inputs=[box.slot, grids, box.ele0, *args, box.radius,
                                              box.nring, box.phase, box.s, c.tau, box.coef_psi], device=box.dev)

        def collect(n):
            sums, phi, ni = fetch(n)
            data = bands(grids[:8*n].numpy().reshape(n, 8, c.ny, c.nx), c, sums)
            m = buf[:n].numpy().sum(axis=1)/c.n_ion
            if not np.allclose(m[:, 1], sums[:, 3]/c.n_ion, atol=1e-14, rtol=1e-9):
                raise ValueError("ion anchor mismatch")
            data.update(zip(MOMENTS, m.T))
            # Retained rfft2 coefficients in C mask order, physical density normalisation.
            data["ni"] = ni[:, mask]/shape[mask]
            data["ne"] = data["ni"] - phi[:, mask]*debye
            self.rows.append(data)
            return sums, phi, ni

        box.diag_enqueue, box.fetch = record, collect
        box._has_t191 = True



class SplitStart(DensityStart):
    # The parent prepare() restores the unshifted local donor to check the full
    # fingerprint, then rechecks the exact shifted array at upload.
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
        vs_w = matched.compare(arrays, self.ref, 1e-5)
        self.out.mkdir(parents=True, exist_ok=True)
        tmp = self.out/"initial.tmp.npz"
        np.savez(tmp, **arrays)
        digest = fields._file_sha(tmp)
        tmp.replace(self.out/f"initial-{digest}.npz")
        self.recorder = Recorder(box)
        self.record = dict(passed=True, seed=self.cfg.rng_seed, ion_ppc=512, electron_ppc=self.e,
                           device=str(box.dev), recipe="T-167", ions_sha256=self.high["ions_sha256"],
                           electrons_sha256=self.expected_e, weights_sha256=self.high["weights_sha256"],
                           arrays_sha256=digest, gpu_vs_W=vs_w, cpu_relative=vs190,
                           experiment="T-229", xi_max_error=self.err)
        print("T-229 verified", json.dumps(self.record, allow_nan=False), flush=True)


def configs(base, control):
    if (base.d, base.eta_e, base.eta_i, base.rng_seed, base.nx, base.ny, base.diag_every,
            base.ion_grad_b, base.kappa_b) != (.2, 0., 0., 2, 96, 96, 87, True, .15):
        raise ValueError("wrong local donor")
    flat = replace(base, n_ion=512*96**2, n_ele=512*96**2, t_end=87000*base.dt)
    w = replace(flat, eta_e=.5)
    if json.loads(json.dumps(w.to_dict())) != control:
        raise ValueError("unexpected W configuration")
    split = replace(flat, eta_i=.25, eta_e=.25, t_end=N*base.dt)
    # Two half increments round one binary64 step below one full increment.
    if (split.n_steps != N or abs(split.kappa_b - w.kappa_b) > np.spacing(w.kappa_b)
            or split.dt != w.dt):
        raise ValueError("changed magnetic slope or clock")
    return flat, split


def dependencies():
    deps = driver.real_deps(str(ROOT/"findings/t145_lhd_box.json"), 2)
    score_path = ROOT/"findings/t218_seed2.json"
    score = read(score_path)
    if score["test"] != "T-218" or score["seed"] != 2:
        raise ValueError("wrong reference score")
    parent = ROOT/"logs/t198/seed2"
    w = read(parent/"run.json")
    flat, split = configs(deps["cfg"], w["config"])
    for arm, test in (("W", "t198"), ("J", "t214")):
        folder = ROOT/"logs"/test/"seed2"
        run = read(folder/"run.json")
        saved = score["runs"][arm]
        if not (run["complete"] and run["matched_start"] == saved["matched_start"]
                and run["matched_start"]["passed"] and run["seed"] == 2):
            raise ValueError("invalid control")
        for key in ("series", "diagnostics"):
            if not driver.sha(folder/f"{key}.npz") == saved[key+"_sha256"] == run[key+"_sha256"]:
                raise ValueError("control changed")
        for path in ("src/opentrap/lhd_box2d.py", "scripts/t191_diag.py", "scripts/t191_counts.py"):
            if driver.sha(ROOT/path) != run["sources"][path]:
                raise ValueError("control source mismatch")
    for key in ("ions_sha256", "electrons_sha256", "weights_sha256"):
        if w["matched_start"][key] != score["runs"]["J"]["matched_start"][key]:
            raise ValueError("inconsistent cloud starts")
    sha = w["matched_start"]["arrays_sha256"]
    ref = matched.read_fields(parent/f"start/initial-{sha}.npz", sha)
    donor_path = ROOT/"findings/t190_donors.json"
    local = read(donor_path)["settings"]["seed2|m512"]
    def factory(cfg, out, pause):
        if cfg.to_dict() != split.to_dict():
            raise ValueError("wrong treatment")
        return SplitStart(cfg, out, pause, flat, local, ref)
    sources = (Path(__file__), ROOT/"scripts/t211_density.py", ROOT/"scripts/t213_diag.py",
               score_path, parent/"run.json", ROOT/"logs/t214/seed2/run.json")
    deps["sources"].update({p.relative_to(ROOT).as_posix(): driver.sha(p) for p in sources})
    deps.update(cfg=replace(deps["cfg"], eta_e=.25, eta_i=.25), count_start=factory,
                config_check=dict(identical=True, reference="T-198 seed2, config except slopes and length",
                                  scope="Cross-platform comparison. Local T-190 donor, W field gate."))
    return deps


def main(argv):
    if argv and argv != ARGS:
        raise ValueError("fixed seed and output only")
    deps = dependencies()
    saved = driver.N_END, driver.TEST, driver.__file__
    try:
        driver.N_END, driver.TEST, driver.__file__ = N, "T-229", __file__
        return driver.main(ARGS, deps=deps)
    finally:
        driver.N_END, driver.TEST, driver.__file__ = saved


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
