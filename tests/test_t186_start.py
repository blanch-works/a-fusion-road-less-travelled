"""Isolate the refinement knobs and the T-178 origin checks."""
from dataclasses import replace
import importlib
from pathlib import Path
from types import SimpleNamespace as NS

import numpy as np
import pytest


@pytest.fixture
def s(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    return importlib.import_module("t186_start")


def test_exact_settings_and_cut(s, monkeypatch):
    from opentrap import lhd_box2d as B
    base = B.BoxConfig(nx=96, ny=96, n_ion=128*96**2, n_ele=128*96**2, dt_lh=.2,
                       lx=3., ly=3., t_end=600., d=.2, diag_every=87, em=True, beta=.3)
    cases, modes = s.configs(B, base)
    assert cases["time"] == replace(base, dt_lh=.1, t_end=27318*base.dt, diag_every=2)
    assert cases["mesh"] == replace(base, nx=192, ny=192, t_end=27318*base.dt, diag_every=1,
                                     k_cut_abs=base.k_cut)
    assert (0, -31) in modes and (32, 1) not in modes
    for c in cases.values():
        assert c.n_steps // c.diag_every == 27318
        assert c.dt*c.n_steps == base.dt*27318
    with pytest.raises(s.io.Invalid):
        s.configs(B, replace(base, n_ion=42))
    monkeypatch.setattr(s.grid, "retained_modes", lambda B, c: [(1, c.nx)])
    with pytest.raises(s.io.Invalid):
        s.configs(B, base)


def test_reference_identity_and_contributions(s):
    ions, ele = np.zeros((6,4)), np.zeros((3,4))
    c = NS(nx=96, ny=96, d=.2, lx=1., ly=1., n_ion=4, n_ele=4, tau=1.)
    raw = list(range(1, 15))
    values = s.grid.quantities(c, np.array(raw), c.d)
    row = dict(ions_sha256=s.replay.array_sha(ions), ele_sha256=s.replay.array_sha(ele),
               values=values, raw_sums=raw, shift_cells=[0,0], shift=[0,0])
    meta = dict(branch_sha256="hash", split_step=39498)
    data = dict(test="T-178", branch_sha256="hash", step=39498, settings={"96:0,0":row})
    def read():
        return s.references(data, meta, {"time":c}, ions, ele)["time"]
    assert read() == {k:values[k] for k in s.grid.CHANNELS}
    meta["branch_sha256"] = "wrong"
    with pytest.raises(s.io.Invalid):
        read()
    meta["branch_sha256"] = "hash"
    row["raw_sums"][2] += 1
    with pytest.raises(s.replay.Invalid):
        read()
    row["raw_sums"][2] -= 1
    ele[2, 0] += .01
    with pytest.raises(s.io.Invalid):
        read()


def test_marker_and_device_checks(s, monkeypatch):
    ions, ele = np.zeros((6,4)), np.zeros((3,4))
    markers = {k:np.ones(4) for k in ("radius", "s", "nring", "phase")}
    def wrapped(a):
        return NS(numpy=lambda:a)
    def device(cfg, dev, m):
        return NS(dev=dev, stage2=True, em=True, f32=True,
                  ions0=wrapped(m["ions"]), ionss=wrapped(m["ions"]), ele0=wrapped(m["ele"]),
                  eles=wrapped(m["ele"]), **{k:wrapped(m[k]) for k in ("radius","s","nring","phase")},
                  set_state=lambda *a:None, diagnose=lambda:([1.]*14,),
                  fields_numpy=lambda:np.ones((3, 2, 2)))
    deps = dict(B=NS(_ensure_warp_init=lambda:None, _Device=device),
                fingerprint=lambda m:m["phase"][0], expected_fp=1)
    c = NS(n_ion=4, n_ele=4, d=.2, tau=1.)
    raw = np.arange(1.,15.)
    flux = s.prior.signed.sums_from_box(c, raw)
    b = s.Refinement("mesh", lambda:True, deps, c, ions, ele, flux)
    with pytest.raises(s.io.Paused):
        b.prepare(markers)
    b.pause = lambda:False
    markers["phase"][0] = 2
    with pytest.raises(s.io.Invalid):
        b.prepare(markers)
    markers["phase"][0] = 1
    with pytest.raises(s.io.Failed):
        b.prepare(markers)
    monkeypatch.setattr(s.grid, "quantities", lambda *args:flux)
    b.prepare(markers)
    with pytest.raises(s.io.Invalid):
        b.verify(device(c, "cpu", markers))
    gpu = device(c, "cuda:0", markers)
    gpu.diagnose = lambda:(raw,)
    b.verify(gpu)
    assert b.record["passed"] and b.record["arm"] == "mesh"
    assert max(b.record["fields"].values()) == 0
    markers["phase"][1] += .01
    with pytest.raises(s.io.Failed):
        b.verify(gpu)
