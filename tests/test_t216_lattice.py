"""Synthetic lattice selection and contour widening, run under Rule W."""
import importlib
from pathlib import Path
from types import SimpleNamespace

import pytest


@pytest.fixture
def mod(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    return importlib.import_module("t216_lattice")


def test_near_edge_researched(mod, monkeypatch):
    spans = []
    def search(p,b,**kw):
        assert kw["deep"] and kw["stage_floors"] == ()
        spans.append(kw["re_span"])
        return SimpleNamespace(complete=True,deep=True,roots=[complex(-.74*p.k_ve(b),.04*p.omega_ci),
                                                          complex(0,.03*p.omega_ci)])
    monkeypatch.setattr(mod.scan.L,"magnetised_roots",search)
    row = mod.sample(.2,0.,0.,mod.LENGTHS["wide"],5)
    assert spans==[(-.75,1.25),(-1.25,1.25)]
    assert len(row["spans"])==2
    assert row["roots"][0]["selected"] is False
    assert mod.best([row])["gamma"] == pytest.approx(.03)
    assert mod.best([row])["m"]==5


@pytest.mark.parametrize("case",["incomplete","shallow","edge"])
def test_bad_search(mod, monkeypatch, case):
    def search(p,b,**kw):
        return SimpleNamespace(complete=case!="incomplete",deep=case!="shallow",
            roots=[complex((kw["re_span"][1]-.01)*p.k_ve(b),.01*p.omega_ci)])
    monkeypatch.setattr(mod.scan.L,"magnetised_roots",search)
    with pytest.raises(ValueError):
        mod.sample(.2,0.,.5,25.6,20)


def test_empty(mod):
    assert mod.best([{"m":5,"roots":[]}]) == dict(gamma=0.,m=None,amplitude_efolds_per_100=0.)
