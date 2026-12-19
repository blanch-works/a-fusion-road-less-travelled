"""T-204 fixed and matched-age sums using the synthetic T-199 histories."""
import importlib
import json

import pytest
import test_t199_score as cases
from test_t199_score import mod


@pytest.fixture
def energy(mod):
    return importlib.import_module("t204_energy_sum")


def test_sum_of_means(energy):
    q = dict(L=2, V=5, H=10, W=9)
    p = dict(L=3, V=5, H=2, W=1)
    clock = {"comparison": {"qe": {"total": q}},
             "diagnostics": {"particle": {"mean": p}, "anchor": {"mean": q}}}
    m = energy.moments(clock)
    assert m["qe_plus_particle"]["low"] == 1
    assert m["qe_plus_particle"]["high"] == pytest.approx(-1/6)
    assert m["qe_plus_anchor"]["low_minus_high"] == pytest.approx(1.6)
    assert energy.moments({"comparison": None}) is None


@pytest.mark.parametrize("gap,ion,v1,v2", [
    (.05, 0, "MISS", "MISS"), (.050001, .001, "HIT", "HIT"),
    (None, .002, "INCONCLUSIVE", "HIT"), (.1, None, "HIT", "INCONCLUSIVE")])
def test_thresholds(energy, gap, ion, v1, v2):
    result = energy.forecasts({"qe_plus_particle": {"low_minus_high": gap},
                               "particle": {"low_minus_high": ion}})
    assert result == {"sum_gap_gt_005": v1, "ion_change_lower_at_high": v2}


def test_invalid(energy):
    assert energy.contrast(dict(L=0, V=1, H=3, W=4))["low_minus_high"] is None
    assert energy.contrast(dict(L=1, V=1, H=-1, W=1))["high"] is None
    with pytest.raises(ValueError):
        energy.contrast(dict(L=1, V=float("nan"), H=3, W=4))


@pytest.mark.parametrize("seed", (1, 2))
def test_real_chain(energy, mod, tmp_path, seed):
    cases.build(mod, tmp_path, seed=seed)
    assert mod.main(["--root", str(tmp_path), "--seed", str(seed)]) == 0
    out = energy.score(tmp_path, seed)
    assert (out["forecasts"] is None) == (seed == 1)
    assert out["secondary"] is not None
    p = tmp_path / "findings" / f"t199_seed{seed}.json"
    data = json.loads(p.read_bytes())
    data["primary"]["diagnostics"]["particle"]["mean"]["L"] += 1.
    p.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="differs"):
        energy.score(tmp_path, seed)
