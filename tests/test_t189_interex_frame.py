import importlib
from pathlib import Path
import math

import pytest


@pytest.fixture
def frame(tmp_path,monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME",str(tmp_path/"home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    return importlib.import_module("t189_interex_frame")


def test_signed_intersection(frame):
    # First mode shifts 1 MHz per km/s, second 2 MHz per km/s.
    k = 2000*math.pi
    a = frame.interval([k,2*k],[-4,3])
    assert a["low"] == pytest.approx(-6) and a["high"] == pytest.approx(3.5)
    assert (a["low_k"],a["high_k"]) == (k,2*k)
    empty = frame.interval([k,k],[15,-15])
    assert empty["high"] < empty["low"]


@pytest.mark.parametrize("k,f", [([],[]),([0],[1]),([1,2],[1]),([1],[float("nan")])])
def test_bad_rows(frame,k,f):
    with pytest.raises(ValueError):
        frame.interval(k,f)
