"""T-213. Small CPU check of the ion-gradient recorder and its storage balance."""
from dataclasses import replace
import hashlib
import json
from pathlib import Path

import numpy as np

from opentrap import lhd_box2d as B
from opentrap.runctl import PauseRequest
from t171_work_cadence import gather
from t187_ion_flux import balance
from t191_diag import MOMENTS, Recorder as FlatRecorder
from t213_diag import Recorder

ROOT = Path(__file__).resolve().parents[1]


def reference(box):
    """Gather on the host. Separate the density, thermal and electric work terms."""
    c = box.cfg
    x, y, vx, vy, w, xi = box.state()["ions"]
    ex, ey = (gather(f.numpy(), x, y, c.lx, c.ly) for f in (box.ex, box.ey))
    k = (vx**2 + vy**2) / 2
    power = vx*ex + vy*ey
    a = xi*k*(1-w)
    flat = a*(power + c.d*ey)
    thermal = c.d*c.eta_i*ey*(k-1)*a
    samples = (w*k*vx, w*k*ey, w*k*xi, xi*w*power, flat+thermal)
    means = np.array([np.mean(v) for v in samples])
    limits = 1e-14 + 1e-9*np.array([np.mean(abs(v)) for v in samples])
    return means, limits, float(np.mean(flat))


def run(c, markers, stop):
    def device():
        return B._Device(c, "cpu", {k: v.copy() for k, v in markers.items()})

    box, plain = device(), device()
    rec = Recorder(box)
    old = FlatRecorder(plain) if c.eta_i == 0 else None
    rows, errors, omitted = [], [], []
    for i in range(c.n_steps+1):
        if stop():
            raise InterruptedError
        if i:
            box.step()
            plain.step()
        actual, baseline = box.diagnose(), plain.diagnose()
        for x, y in zip(actual, baseline, strict=True):
            np.testing.assert_array_equal(x, y)
        for key, value in box.state().items():
            np.testing.assert_array_equal(value, plain.state()[key])
        expected, limits, flat_source = reference(box)
        measured = np.array([rec.rows[-1][k][0] for k in MOMENTS])
        errors.append(abs(measured-expected)/limits)
        omitted.append(abs(flat_source-expected[-1])/limits[-1])
        rows.append(dict(zip(MOMENTS, measured.tolist(), strict=True)))
    if old is not None:
        current, previous = rec.diagnostics(), old.diagnostics()
        if current.keys() != previous.keys():
            raise ValueError("changed keys")
        for k in current:
            np.testing.assert_array_equal(current[k], previous[k])
    return dict(samples=len(rows), dt=c.dt, history_identical=True,
                flat_recorder_identical=True if old else None,
                max_error_over_limit=dict(zip(MOMENTS, np.max(errors, axis=0).tolist(), strict=True)),
                old_source_max_error_over_limit=float(max(omitted)),
                balance=balance(rows, c.dt))


def check(stop):
    cases = {}
    for eta in (0., .5):
        cfg = B.BoxConfig(d=.2, nx=16, ny=16, lx=.5, ly=.5, n_ion=4096, n_ele=2048,
                          beta=.3, tau=1., sigma=.645, eta_i=eta, eta_e=0., em=True,
                          ion_grad_b=True, grid_fp32=True, rng_seed=213, diag_every=1,
                          dt_lh=.2, t_end=16*.2/np.sqrt(B.MASS_RATIO_D),
                          seed_mode=(1, 2), seed_amp=.002, seed_noise=0.,
                          modes=((1, 2),), track_modes=((1, 2),))
        markers = B.load_markers(cfg)
        for r in (1, 2):
            c = replace(cfg, dt_lh=.2/r)
            if c.n_steps != 16*r:
                raise ValueError("time grid")
            result = run(c, markers, stop)
            cases[f"eta{eta}_r{r}"] = dict(result, config=c.to_dict())
    gates = dict(
        independent_moments=all(max(v["max_error_over_limit"].values()) < 1 for v in cases.values()),
        active_gradient=all(cases[f"eta0.5_r{r}"]["old_source_max_error_over_limit"] > 1 for r in (1, 2)),
        dense_half_step=all(cases[f"eta{eta}_r2"]["balance"]["error"] < .01 for eta in (0., .5)),
        unchanged_histories=all(v["history_identical"] for v in cases.values()),
        flat_regression=all(cases[f"eta0.0_r{r}"]["flat_recorder_identical"] for r in (1, 2)))
    files = [Path(__file__), Path(B.__file__), *(ROOT/"scripts"/name for name in
             ("t171_work_cadence.py", "t187_ion_flux.py", "t191_diag.py", "t213_diag.py"))]
    return dict(test="T-213", device="cpu", gates=gates, passed=all(gates.values()), cases=cases,
                sources={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files})


def main():
    stop = PauseRequest().requested
    if stop():
        return 3
    try:
        result = check(stop)
    except InterruptedError:
        return 3
    path = ROOT/"findings/t213_check.json"
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf8")
    tmp.replace(path)
    print(result["gates"])
    for k, v in result["cases"].items():
        print(k, v["balance"]["error"], v["old_source_max_error_over_limit"])
    return 0 if result["passed"] else 4


if __name__ == "__main__":
    raise SystemExit(main())
