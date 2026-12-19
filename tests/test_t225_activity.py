import math
from pathlib import Path
import numpy as np
import pytest


def test_known_rise_and_late_flux(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    import t225_activity as a
    t = np.arange(200)
    e = 1e-10*np.exp(.25*np.minimum(t, 50))
    r = a.measure(t, e, e*3, 50)
    assert r["first"] == pytest.approx(math.log(10)/.25)
    assert r["amplitude_rise"] == pytest.approx(.125)
    assert r["count"] == 96 and r["start"] == 80
    assert r["per_field"] == pytest.approx(3)
    with pytest.raises(ValueError):
        a.measure(t[:170], e[:170], e[:170], 50)
    with pytest.raises(ValueError):
        a.measure(t, e*1e-8, e, 50)
