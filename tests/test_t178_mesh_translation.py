from pathlib import Path
from types import SimpleNamespace
import json

import numpy as np
import pytest


@pytest.fixture
def audit(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path/"home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    import t178_mesh_translation
    return t178_mesh_translation


def test_shift_wraps_positions_only(audit):
    c = SimpleNamespace(lx=4., ly=2., nx=8, ny=4)
    ions = np.array([[0.1, 3.9], [0.2, 1.9], [1., 2.], [3., 4.], [.1, .2], [.5, .6]])
    ele = np.array([[3.8, 0.], [1.95, 1.], [.3, .4]])
    keep = ions.copy(), ele.copy()
    si, se = audit.shift_state(c, ions, ele, .5, .5)
    np.testing.assert_allclose(si[:2], [[0.35, 0.15], [0.45, 0.15]])
    np.testing.assert_allclose(se[:2], [[0.05, 0.25], [0.2, 1.25]])
    np.testing.assert_array_equal(si[2:], ions[2:])
    np.testing.assert_array_equal(se[2:], ele[2:])
    np.testing.assert_array_equal(ions, keep[0])
    np.testing.assert_array_equal(ele, keep[1])
    oi, oe = audit.shift_state(c, ions, ele, 0., 0.)
    np.testing.assert_array_equal(oi, ions)
    assert oi is not ions
    wi, _ = audit.shift_state(c, ions, ele, 1., 1.)
    np.testing.assert_allclose(wi[0], [0.6, 0.4])


def test_fixed_cutoff_keeps_integer_modes(audit):
    from opentrap import lhd_box2d as B
    base = B.BoxConfig(d=.2, lx=3., ly=3., nx=16, ny=16, n_ion=1, n_ele=1, t_end=1., em=True, beta=.3)
    modes = {n: audit.retained_modes(B, audit.grid_config(base, n)) for n in (16, 24, 32)}
    assert modes[16] == modes[24] == modes[32] and len(modes[16]) > 0
    assert (1, 1) in modes[16] and (1, -1) in modes[16] and (0, 1) in modes[16] and (0, -1) in modes[16]
    import dataclasses
    free = dataclasses.replace(base, nx=32, ny=32)
    assert audit.retained_modes(B, free) != modes[16]


def test_quantities_and_prerequisite(audit):
    c = SimpleNamespace(n_ion=2, n_ele=4, tau=1.)
    q = audit.quantities(c, np.arange(14.), .2)
    assert q["ge"] == pytest.approx(2.) and q["qe"] == pytest.approx(2.25)
    assert q["gi_minus_ge"] == pytest.approx(-1.) and q["D"] == pytest.approx(7.5)
    ref = {k: q[k] for k in audit.CHANNELS}
    assert max(audit.prerequisite({k: v*(1+5e-8) for k, v in ref.items()}, ref).values()) < 1e-7
    with pytest.raises(audit.replay.Failed):
        audit.prerequisite({**ref, "qe_B": ref["qe_B"]*(1+2e-7)}, ref)


def _vals(audit, spans, means, whole=0.):
    out = {}
    for n in audit.GRIDS:
        out[n] = {}
        for s, f in zip(audit.SHIFTS, (-.5, .5, -.5, .5, 0.)):
            v = {k: 1. for k in audit.QUANTS}
            for q in audit.FORECAST_Q:
                v[q] = means[n]*(1 + f*spans[n])
            out[n][s] = v
        for q in audit.FORECAST_Q:
            out[n]["1,1"][q] = out[n]["0,0"][q]*(1+whole)
    return out


def test_forecasts_scored_separately(audit):
    ok = _vals(audit, {96: .04, 144: .03, 192: .01}, {96: 1., 144: 1.01, 192: 1.02})
    phase, whole, f = audit.forecasts(ok)
    assert phase[96]["ge"]["span"] == pytest.approx(.04)
    assert all(v["verdict"] == "HIT" for v in f.values())
    bad = _vals(audit, {96: .06, 144: .05, 192: .04}, {96: 1., 144: 1., 192: 1.1}, whole=2e-5)
    _, _, f = audit.forecasts(bad)
    assert {k: v["verdict"] for k, v in f.items()} == {
        "whole_cell_below_1e-5": "MISS", "span96_below_5pct": "MISS",
        "span192_below_half_span96": "MISS", "mean192_within_5pct": "MISS"}
    zero = _vals(audit, {96: .04, 144: .03, 192: .01}, {96: 0., 144: 1., 192: 1.})
    _, _, f = audit.forecasts(zero)
    assert f["span96_below_5pct"]["verdict"] == "INCONCLUSIVE"
    assert f["mean192_within_5pct"]["verdict"] == "INCONCLUSIVE"


def test_resume_refuses_changed_header(audit, tmp_path):
    p = tmp_path/"state.json"
    assert audit.load_state(p, {"a": 1}) == {"header": {"a": 1}, "settings": {}}
    p.write_text(json.dumps({"header": {"a": 1}, "settings": {"96:0,0": {}}}))
    assert audit.load_state(p, {"a": 1})["settings"] == {"96:0,0": {}}
    with pytest.raises(audit.replay.Invalid):
        audit.load_state(p, {"a": 2})
    p.write_text(json.dumps({"header": {"a": 1}, "settings": {"48:0,0": {}}}))
    with pytest.raises(audit.replay.Invalid):
        audit.load_state(p, {"a": 1})


def test_checkpoint_and_live_flags(audit):
    c = SimpleNamespace(n_ion=2, n_ele=4, tau=1., lx=1., ly=1., nx=96, ny=96)
    raw = np.arange(14.)
    e = dict(shift_cells=[0., 0.], shift=[0., 0.], raw_sums=raw.tolist(),
             values=audit.quantities(c, raw, .2))
    audit.check_saved(e, c, "96:0,0", .2)
    vals = {n: {s: dict(e["values"]) for s in audit.SHIFTS} for n in audit.GRIDS}
    vals[192]["1,1"]["ge"] = np.float64(4.)
    _, _, f = audit.forecasts(vals)
    assert f["whole_cell_below_1e-5"]["verdict"] == "MISS"
    json.dumps(f, allow_nan=False)
    e["values"]["qe"] *= 2
    with pytest.raises(audit.replay.Invalid):
        audit.check_saved(e, c, "96:0,0", .2)
