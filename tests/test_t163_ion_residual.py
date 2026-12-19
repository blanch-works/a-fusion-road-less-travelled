"""A constant residual survives a time-varying source, unequal steps and cropped endpoints."""
import importlib
from pathlib import Path

import numpy as np
import pytest


def test_integrated_proxy(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    mod = importlib.import_module("t163_ion_residual")
    t = np.linspace(0, 2, 65)**2
    gi, qe = 1+t, .5*t
    # 2d(gi - kappa*qe) = 0.4 + 0.37 t
    w2 = .01 + .41*t + .185*t**2
    out = mod.residual(t, w2, gi, qe, .2, .15, (t[8], t[60]))
    assert out == pytest.approx({"endpoint": .01, "slope": .01})
    for key in ("endpoint", "slope"):
        assert mod.residual(t, .1*t, t*0, t*0, .2, .15, (.13, 2.1))[key] == pytest.approx(.1)
    with pytest.raises(ValueError):
        mod.residual(t, w2, gi, qe, .2, .15, (-1, 3))
