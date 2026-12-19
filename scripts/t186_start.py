"""T-186 unperturbed branch. The mesh arm has its own CPU field reference."""
from dataclasses import replace
import json
from pathlib import Path

import numpy as np

import t172_dense_run as io
import t173_branch_work as replay
import t175_start as donor
import t178_mesh_translation as grid
import t185_start as prior


def configs(B, base):
    if (base.nx, base.ny, base.dt_lh, base.n_ion, base.n_ele) != (96, 96, .2, 128*96**2, 128*96**2):
        raise io.Invalid("unexpected T-172 reference")
    end = base.dt * prior.STEPS
    cases = dict(time=replace(base, dt_lh=.1, t_end=end, diag_every=2),
                 mesh=replace(grid.grid_config(base, 192), t_end=end, diag_every=1))
    modes = grid.retained_modes(B, base)
    for arm, cfg in cases.items():
        if (cfg.n_steps != prior.STEPS * cfg.diag_every or cfg.dt*cfg.diag_every != base.dt
                or cfg.k_cut != base.k_cut or not modes or grid.retained_modes(B, cfg) != modes):
            raise io.Invalid(f"{arm} changes the sample clock, physical cutoff or retained modes")
    return cases, modes


def references(data, meta, cases, ions, ele):
    if (data["test"] != "T-178" or data["step"] != meta["split_step"] or data["step"] != prior.SPLIT
            or data["branch_sha256"] != meta["branch_sha256"]):
        raise io.Invalid("T-178 branch identity")
    ih, eh = replay.array_sha(ions), replay.array_sha(ele)
    flux = {}
    for arm, c in cases.items():
        key = f"{c.nx}:0,0"
        row = data["settings"][key]
        if (row["ions_sha256"], row["ele_sha256"]) != (ih, eh):
            raise io.Invalid(f"{arm} marker mismatch with T-178")
        grid.check_saved(row, c, key, c.d)
        flux[arm] = {k:row["values"][k] for k in grid.CHANNELS}
        if any(not np.isfinite(v) or v == 0 for v in flux[arm].values()):
            raise io.Invalid(f"{arm} invalid flux reference")
    return flux


class Refinement:
    def __init__(self, arm, pause, deps, cfg, ions, ele, flux):
        self.arm, self.pause, self.deps = arm, pause, deps
        self.cfg, self.ions, self.ele = cfg, ions, ele
        self.ref = dict(flux=flux)
        self.record = None

    def prepare(self, markers):
        if self.pause():
            raise io.Paused()
        if self.deps["fingerprint"](markers) != self.deps["expected_fp"]:
            raise io.Invalid("ring or load fingerprint differs from T-168")
        markers.update(ions=self.ions.copy(), ele=self.ele.copy())
        self.e_hash = donor.electron_sha(markers)
        # Redeposit the unchanged branch on THIS mesh. A 96² field interpolated
        # to the finer nodes would remove the very CIC dependence under test.
        B = self.deps["B"]
        B._ensure_warp_init()
        cpu = B._Device(self.cfg, "cpu", markers)
        if not (str(cpu.dev) == "cpu" and cpu.em and cpu.stage2 and cpu.f32):
            raise io.Failed("CPU reference path")
        try:
            replay.restore_arrays(cpu, markers, self.ions, self.ele)
            actual = grid.quantities(self.cfg, cpu.diagnose()[0], self.cfg.d)
            self.cpu_delta = grid.prerequisite(actual, self.ref["flux"])
        except replay.Failed as exc:
            raise io.Failed(f"{self.arm} CPU check against T-178 failed: {exc}") from exc
        ex, ey, db = cpu.fields_numpy()
        self.ref.update(E=np.stack((ex, ey)), db=db.copy())
        if self.pause():
            raise io.Paused()

    def verify(self, box):
        if self.pause():
            raise io.Paused()
        if not (str(box.dev).startswith("cuda") and box.em and box.f32 and box.stage2):
            raise io.Invalid("expected production CUDA path")
        rings = {k:getattr(box, "ele0" if k == "ele" else k).numpy() for k in donor.ELECTRON}
        if (donor.electron_sha(rings) != self.e_hash or not np.array_equal(box.eles.numpy(), self.ele)
                or not np.array_equal(box.ions0.numpy(), self.ions)
                or not np.array_equal(box.ionss.numpy(), self.ions)):
            raise io.Failed("GPU marker or ring mismatch")
        fields, flux = prior.compare(box, self.cfg, self.ref)
        self.record = dict(passed=True, arm=self.arm, device=str(box.dev), ratio=1.,
                           max_w=float(max(self.ions[4].max(), self.ele[2].max())),
                           fields=fields, flux=flux, cpu_vs_t178=self.cpu_delta,
                           ions_sha256=replay.array_sha(self.ions), electrons_sha256=self.e_hash)
        print("T-186 verified", json.dumps(self.record, allow_nan=False), flush=True)


def real_deps(root):
    root = Path(root)
    try:
        deps = replay.real_deps(root)
        if deps["pause"].requested():
            raise io.Paused()
        meta, ions, ele, _ = replay.read_t172(root, deps, deps["cfg"])
        cases, modes = configs(deps["B"], deps["cfg"])
        path = root / "findings/t178_mesh_translation.json"
        flux = references(json.loads(path.read_bytes()), meta, cases, ions, ele)
        files = (__file__, replay.__file__, donor.__file__, grid.__file__, prior.__file__,
                 prior.projection.__file__, prior.signed.__file__, io.__file__)
        sources = {**deps["sources"], **{Path(p).name:io.sha(p) for p in files}}
        header = dict(sources=sources, branch_sha256=meta["branch_sha256"],
                      series_sha256=meta["series_sha256"], config=deps["cfg"].to_dict(),
                      expected_fp=deps["expected_fp"], t178_sha256=io.sha(path),
                      modes_sha256=replay.array_sha(np.asarray(modes, dtype="<i8")),
                      n_modes=len(modes), k_cut=deps["cfg"].k_cut)
    except (replay.Invalid, replay.Failed, replay.t172.Invalid, ValueError, KeyError, OSError, TypeError) as exc:
        raise io.Invalid(str(exc)) from exc

    def start(arm, pause_wanted):
        return Refinement(arm, pause_wanted, deps, cases[arm], ions, ele, flux[arm])
    return dict(deps, start=start, header=replay.jsonable(header))
