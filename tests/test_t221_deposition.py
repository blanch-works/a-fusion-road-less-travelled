"""Conditional inverse power requirements in a temporary lab."""
import json
from pathlib import Path

import pytest


@pytest.fixture
def calc(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    import t221_deposition
    return t221_deposition


def test_forward_then_inverse(calc):
    src = calc.budget.source(2.5, .8, 12., "cool")
    for case in ("Q10", "ignition"):
        for reserve in (0., .2):
            forward = calc.budget.balance(src, case, .7, reserve)
            back = calc.invert(src, case, forward["tau_s"]/(1-reserve), reserve)
            assert back["required_fraction"] == pytest.approx(.7)
            assert back["full_deposition_margin_W"] == pytest.approx(.3/.7*forward["deposited_alpha_W"])
    assert calc.invert(src, "ignition", .001, 0.)["required_fraction"] > 1
    for t, r in [(0, .2), (1, 1.), (float("nan"), 0.)]:
        with pytest.raises(ValueError):
            calc.invert(src, "Q10", t, r)


def test_entire_grid(calc, tmp_path):
    path = tmp_path / "in.json"
    report = calc.budget.calculate(lambda: False)
    path.write_text(json.dumps(report))
    result = calc.calculate(path)
    assert len(result["rows"]) == 18
    for row in result["rows"]:
        s, r = row["side"], row["reduced_side"]
        f = r["active_radius_m"]/s["active_radius_m"]
        assert r["fusion_W"]/s["fusion_W"] == pytest.approx(f*f)
        assert r["offered_s"]/s["offered_s"] == pytest.approx(f)
        assert r["required_fraction"] > s["required_fraction"] > row["total"]["required_fraction"]
    report["rows"][0]["thermal_J"] *= 1.01
    path.write_text(json.dumps(report))
    with pytest.raises(ValueError, match="changed"):
        calc.calculate(path)
