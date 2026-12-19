"""Construct T-185 replay states without changing either the solver or its checkpoint.

Use the original T-172 electron ring draws even when ion count doubles. The driver
restores the working snapshot after checking this branch start on every invocation.
"""
from dataclasses import replace
import json
from pathlib import Path

import numpy as np

import t172_dense_run as io
import t173_branch_work as replay
import t175_start as donor
import t177_signed_flux as signed
import t183_ion_projection as projection
import t184_paired_ions as paired

SPLIT = 39498
STEPS = 66816 - SPLIT
TOL = 1e-5


def eligible(score):
    """Repeat the ordering check on primary means, independently of the label."""
    a = score["primary"]
    if score.get("interim_ion_only") or a["verdicts"]["ion_over_electron"]["verdict"] != "HIT":
        raise io.Invalid("T-185 needs both fixed-clock ion orderings")
    for key in ("D", "qe"):
        lo, hi, i, e = (a["means"][k][key] for k in "ABIE")
        if not np.isfinite([lo, hi, i, e]).all() or hi <= lo or i <= e:
            raise io.Invalid(f"ordering or joint gap failed for {key}")


def prerequisites(root):
    paths = [root/"findings"/f"t{n}_species_score.json" for n in (175, 182)]
    for p in paths:
        if not p.is_file():
            raise io.Invalid(f"waiting for {p.name}")
        eligible(json.loads(p.read_bytes()))
    return {p.name: io.sha(p) for p in paths}


def states_from_archive(root, meta, ions):
    t183 = root/"findings/t183_ion_projection.json"
    t184 = root/"findings/t184_paired_ions.json"
    a, b = (json.loads(p.read_bytes()) for p in (t183, t184))
    if (meta["split_step"] != SPLIT or a["step"] != SPLIT or a["branch_sha256"] != meta["branch_sha256"]
            or any(a["verdicts"][k] != "HIT" for k in ("variance", "moments", "fields", "flux"))
            or any(b["results"][g]["verdicts"][k] != "HIT" for g in ("single", "double")
                   for k in ("pooled", "cancellation", "separation"))):
        raise io.Invalid("failed T-183 or T-184 prerequisite")
    def load(key, names):
        path = root / "logs/t183" / (key + ".npz")
        if io.sha(path) != a["archive_sha256"][key]:
            raise io.Invalid(f"T-183 {key} checksum")
        with np.load(path, allow_pickle=False) as z:
            return {k: z[k] for k in names}

    u = load("direction", ("u",))["u"]
    states = paired.arms(ions, u)
    n = ions.shape[1]
    if (not np.array_equal(states["twins"][:, :n], states["plus"])
            or not np.array_equal(states["twins"][:, n:], states["minus"])):
        raise io.Invalid("twins do not pool both signs")
    ref = load("base", ("E", "db"))
    ref["flux"] = a["original"]
    return states, ref, dict(direction_sha256=a["archive_sha256"]["direction"],
                             t183_sha256=io.sha(t183), t184_sha256=io.sha(t184))


def compare(box, cfg, ref):
    raw = box.diagnose()[0]
    direct = signed.sums_from_box(cfg, raw)
    x, y, db = box.fields_numpy()
    fields = dict(E=projection.relative(np.stack((x, y)), ref["E"]),
                  db=projection.relative(db, ref["db"]))
    flux = {k: projection.relative(v, ref["flux"][k]) for k, v in direct.items()}
    if not all(0 <= v < TOL for v in (*fields.values(), *flux.values())):
        raise io.Failed(f"initial field/flux mismatch {fields}, {flux}")
    return fields, flux


class Branch:
    def __init__(self, arm, pause, deps, states, ele, ref):
        self.arm, self.pause, self.deps = arm, pause, deps
        self.ions, self.ele, self.ref = states[arm], ele, ref
        base = deps["cfg"]
        self.cfg = replace(base, n_ion=self.ions.shape[1], diag_every=1, t_end=STEPS*base.dt)
        if (self.cfg.n_steps != STEPS or self.cfg.n_ion != base.n_ion*(2 if arm=="twins" else 1)
                or self.cfg.tau != 1 or self.cfg.d != .2 or self.cfg.linear):
            raise io.Invalid("unexpected branch config")
        replay.check_state(self.cfg, self.ions, ele)
        self.ratio = float(np.mean(self.ions[4]**2)/np.mean(states["base"][4]**2))
        if not abs(self.ratio - (1 if arm=="base" else 1.25)) < 1e-10:
            raise io.Invalid("initial mean-square ratio")
        self.record = None

    def prepare(self, markers):
        if self.pause():
            raise io.Paused()
        if self.arm == "twins":
            # The ion shuffle consumes random draws before electron phases are loaded.
            markers.clear()
            markers.update(self.deps["B"].load_markers(self.deps["cfg"]))
        if self.deps["fingerprint"](markers) != self.deps["expected_fp"]:
            raise io.Invalid("T-168 ring fingerprint")
        markers.update(ions=self.ions.copy(), ele=self.ele.copy())
        self.e_hash = donor.electron_sha(markers)
        if self.pause():
            raise io.Paused()

    def verify(self, box):
        if self.pause():
            raise io.Paused()
        if not (str(box.dev).startswith("cuda") and box.em and box.f32 and box.stage2):
            raise io.Invalid("expected production CUDA path")
        rings = {k:getattr(box, "ele0" if k=="ele" else k).numpy() for k in donor.ELECTRON}
        if (donor.electron_sha(rings) != self.e_hash or not np.array_equal(box.ions0.numpy(), self.ions)
                or not np.array_equal(box.ionss.numpy(), self.ions)
                or not np.array_equal(box.eles.numpy(), self.ele)):
            raise io.Failed("inconsistent marker copy")
        fields, flux = compare(box, self.cfg, self.ref)
        self.record = dict(passed=True, arm=self.arm, device=str(box.dev), ratio=self.ratio,
                           max_w=float(max(self.ions[4].max(), self.ele[2].max())),
                           fields=fields, flux=flux, ions_sha256=replay.array_sha(self.ions),
                           electrons_sha256=self.e_hash)
        print("T-185 verified", json.dumps(self.record, allow_nan=False), flush=True)


def real_deps(root):
    root = Path(root)
    try:
        scores = prerequisites(root)
        deps = replay.real_deps(root)
        if deps["pause"].requested():
            raise io.Paused()
        meta, ions, ele, _ = replay.read_t172(root, deps, deps["cfg"])
        states, ref, hashes = states_from_archive(root, meta, ions)
        sources = {**deps["sources"], **{Path(p).name:io.sha(p) for p in (
            __file__, replay.__file__, donor.__file__, signed.__file__,
            projection.__file__, paired.__file__)}}
        header = dict(sources=sources, scores=scores, branch_sha256=meta["branch_sha256"],
                      series_sha256=meta["series_sha256"], config=deps["cfg"].to_dict(),
                      expected_fp=deps["expected_fp"], **hashes)
    except (replay.Invalid, replay.Failed, replay.t172.Invalid, KeyError, OSError, ValueError, TypeError) as exc:
        raise io.Invalid(str(exc)) from exc

    def start(arm, pause_wanted):
        return Branch(arm, pause_wanted, deps, states, ele, ref)
    return dict(deps, start=start, header=replay.jsonable(header))
