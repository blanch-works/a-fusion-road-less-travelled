"""T-275 anchors: cross-section against the repository reactivity, the T-271 sensitivity, the hand ash
values, charge and power closure. Functions only; no production writes."""
from pathlib import Path
import json
import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path/"home"))
    monkeypatch.syspath_prepend(str(ROOT/"scripts"))
    import t275_closure
    return t275_closure


def test_cross_section_matches_reactivity(mod):
    for t, row in mod.cross_section_check().items():
        assert abs(row["ratio"]-1) <= .01, t


def test_pair_energy_above_thermal_bound(mod):
    pe = mod.pair_energy_over_t(30.)
    assert pe["centre_of_mass"] == 1.5
    assert 3 < pe["total"] < 10


def test_zero_ash_reproduces_t271(mod):
    ref = mod.reference()
    prior = json.loads((ROOT/"findings/t271_sensitivity.json").read_bytes())["after40_MW"]
    n = 0
    for f, row in prior.items():
        for name, value in row.items():
            rate, dep = name.split("_", 1)
            got = mod.t249_style(ref, (float(f), float(f)), ref["pumps"][rate], mod.DEPOSITIONS[dep])/1e6
            assert got == pytest.approx(value, abs=1e-6)
            n += 1
    assert n == 20


def test_hand_ash_values(mod):
    ref = mod.reference()
    r = mod.closure(ref, (1., 1.), ref["pumps"]["nominal"], .7, 1., 1.5, 3.)
    assert r["a"] == pytest.approx(.00835, rel=.01)
    assert 2*r["a"]*mod.N*ref["V"]*1.602176634e-19 == pytest.approx(341, rel=.01)


@pytest.mark.parametrize("phi", (0., .5, 1.))
def test_charge_and_power_closure(mod, phi):
    ref = mod.reference()
    r = mod.closure(ref, (.79, .76), ref["pumps"]["upper"], .7, phi, 2.5, 4.)
    assert abs(r["charge_residual"]) <= 1e-12
    assert abs(r["line_residual"]) <= 1.
    assert r["j"] == pytest.approx(r["d"]+r["p"]+2*r["a"]*phi, abs=1e-15)


def test_margin_falls_with_phi_and_ash_terms_cost(mod):
    ref = mod.reference()
    pump = ref["pumps"]["nominal"]
    m = [mod.closure(ref, (.8, .8), pump, .7, phi, 1.5, 4.)["margin"] for phi in mod.PHIS]
    assert all(b < a for a, b in zip(m, m[1:]))
    assert m[0] < mod.t249_style(ref, (.8, .8), pump, .7)
