"""Gate, donor and device checks without launching a GPU or reading experiment data."""
from pathlib import Path
from types import SimpleNamespace as NS
import importlib
import json

import numpy as np
import pytest


@pytest.fixture
def start(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path/"home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    return importlib.import_module("t185_start")


def test_requires_positive_gap_and_both_orderings(start):
    means = {k:dict(D=v, qe=v) for k,v in zip("ABIE", (1., 2., 1.6, 1.4))}
    record = dict(primary=dict(means=means, verdicts=dict(ion_over_electron=dict(verdict="HIT"))))
    start.eligible(record)
    for k,q,v in (("I","qe",1.4), ("E","D",1.7), ("B","D",.9), ("E","qe",np.nan)):
        old = means[k][q]
        means[k][q] = v
        with pytest.raises(start.io.Invalid):
            start.eligible(record)
        means[k][q] = old
    record["interim_ion_only"] = True
    with pytest.raises(start.io.Invalid):
        start.eligible(record)


def tiny(start):
    from opentrap.lhd_box2d import BoxConfig
    c = BoxConfig(nx=8, ny=8, lx=.4, ly=.4, n_ion=4, n_ele=4, d=.2, t_end=1.,
                  em=True, grid_fp32=True, ion_grad_b=True, beta=.3)
    ions = np.zeros((6,4))
    ions[4] = [.1,-.1,.1,-.1]
    states = start.paired.arms(ions, np.full(4, .05))
    ele = np.full((3,4), .01)
    def markers(cfg):
        return dict(ions=np.zeros((6,cfg.n_ion)), ele=np.zeros((3,4)), s=np.ones(4),
                    radius=np.ones(4), nring=np.ones(4,dtype=np.int32)*4, phase=np.full(4,float(cfg.n_ion)))
    def fp(m):
        return tuple(m["phase"])
    deps = dict(cfg=c, B=NS(load_markers=markers), fingerprint=fp, expected_fp=fp(markers(c)))
    return deps, states, ele


@pytest.mark.parametrize("arm", ["base","plus","minus","twins"])
def test_device_and_donor(start, arm, monkeypatch):
    deps, states, ele = tiny(start)
    branch = start.Branch(arm, lambda:False, deps, states, ele, {})
    m = deps["B"].load_markers(branch.cfg)
    branch.prepare(m)
    assert np.all(m["phase"] == 4)
    assert branch.cfg.diag_every == 1 and branch.cfg.n_steps == 27318
    assert branch.cfg.n_ion == (8 if arm == "twins" else 4)
    def wrap(a):
        return NS(numpy=lambda:a)
    box = NS(dev="cuda:0", em=True, stage2=True, f32=True, ions0=wrap(m["ions"]), ionss=wrap(m["ions"]),
             ele0=wrap(m["ele"]), eles=wrap(m["ele"]),
             **{k:wrap(m[k]) for k in ("s","radius","phase","nring")})
    monkeypatch.setattr(start,"compare",lambda *args: ({},{}))
    branch.verify(box)
    assert branch.record["passed"] and branch.record["arm"] == arm
    assert branch.record["ratio"] == pytest.approx(1. if arm=="base" else 1.25)
    m["phase"][0] += .1
    with pytest.raises(start.io.Failed):
        branch.verify(box)
    m["phase"][0] -= .1
    m["ions"][4,0] = .7
    assert states[arm][4,0] != .7
    with pytest.raises(start.io.Failed):
        branch.verify(box)


def test_pause_fingerprint_and_amplitude(start):
    d,s,e = tiny(start)
    b = start.Branch("base",lambda:True,d,s,e,{})
    with pytest.raises(start.io.Paused):
        b.prepare({})
    d["expected_fp"] = ()
    with pytest.raises(start.io.Invalid):
        start.Branch("twins",lambda:False,d,s,e,{}).prepare({})
    s["plus"][4] *= .9
    with pytest.raises(start.io.Invalid):
        start.Branch("plus",lambda:False,d,s,e,{})


def test_reference_errors(start):
    d,_,_ = tiny(start)
    c = d["cfg"]
    grid = np.ones((8,8))
    raw = np.arange(15,dtype=float)
    box = NS(diagnose=lambda:(raw,None,None),fields_numpy=lambda:(grid,grid,grid))
    ref = dict(E=np.stack((grid,grid)), db=grid.copy(), flux=start.signed.sums_from_box(c,raw))
    fields, flux = start.compare(box,c,ref)
    assert max(*fields.values(),*flux.values()) == 0.
    ref["db"] *= 1.001
    with pytest.raises(start.io.Failed):
        start.compare(box,c,ref)
    ref["db"] = grid
    raw[13] *= 1.01
    with pytest.raises(start.io.Failed):
        start.compare(box,c,ref)


def test_archive_hashes(start,tmp_path):
    _,s,_ = tiny(start)
    d = tmp_path/"logs/t183"
    d.mkdir(parents=True)
    (tmp_path/"findings").mkdir()
    np.savez(d/"direction.npz",u=np.full(4,.05))
    np.savez(d/"base.npz",E=np.ones(2),db=np.ones(1))
    a = dict(step=39498,branch_sha256="x",original={},
             verdicts=dict.fromkeys(("variance","moments","fields","flux"),"HIT"),
             archive_sha256={k:start.io.sha(d/f"{k}.npz") for k in ("direction","base")})
    b = dict(results={k:dict(verdicts=dict.fromkeys(("pooled","cancellation","separation"),"HIT"))
                      for k in ("single","double")})
    (tmp_path/"findings/t183_ion_projection.json").write_text(json.dumps(a))
    (tmp_path/"findings/t184_paired_ions.json").write_text(json.dumps(b))
    meta = dict(split_step=39498,branch_sha256="x")
    states,_,_ = start.states_from_archive(tmp_path,meta,s["base"])
    np.testing.assert_array_equal(states["twins"],s["twins"])
    np.savez(d/"direction.npz",u=np.zeros(4))
    with pytest.raises(start.io.Invalid):
        start.states_from_archive(tmp_path,meta,s["base"])
