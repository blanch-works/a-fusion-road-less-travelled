"""Independent geometric integrations at the three T-237 fields. CPU only."""
import importlib
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    return importlib.import_module("t237_hill")


@pytest.mark.parametrize("index", range(3))
def test_integrals(mod, index):
    m = mod
    r = m.screen()["rows"][index]
    b, a, c = r["B_T"], m.A, m.C
    null = a/np.sqrt(2)
    def j(x):
        return -m.hill.current_density(np.array([x, 0., 0.]), a, c, b)[1]
    def width(x):
        return 2*c*np.sqrt(1-(x/a)**2)
    def weighted(x):
        field = m.hill.field(np.array([x, 0., 0.]), a, c, b)[2]
        return x*abs(field)/(a*b*r["rho_i_m"])
    assert quad(weighted, null, a)[0] == pytest.approx(r["sbar"], rel=1e-10)
    assert quad(lambda x: j(x)*width(x), 0, a)[0] == pytest.approx(r["I_phi_A"], rel=1e-9)
    diss = quad(lambda x: j(x)**2*width(x)*2*np.pi*x, 0, a)[0]*r["eta_ohm_m"]
    assert diss == pytest.approx(r["ohmic_W"], rel=1e-9)
    flux = abs(m.hill.flux(np.array([null, 0., 0.]), a, c, b))
    assert flux/(null*r["eta_ohm_m"]*j(null)) == pytest.approx(r["initial_decay_s"])
    assert r["Sstar_pure_single_mass"]/r["sbar"] == pytest.approx(2*np.sqrt(4+(a/c)**2))
    assert r["thermal_J"] == pytest.approx(m.composition.budget.source(b)["thermal_J"])
    assert r["alpha_birth_W"]*r["seconds_for_40pct_total_energy"] == pytest.approx(r["thermal_J"]*2/3)


def test_scales(mod):
    lo, mid, hi = mod.screen()["rows"]
    assert lo["deposition_floor"] < lo["required"]
    assert mid["deposition_floor"] > mid["required"]
    assert lo["initial_decay_s"] == pytest.approx(hi["initial_decay_s"])
    assert hi["ideal_fraction_aux"]/lo["ideal_fraction_aux"] == pytest.approx(9/16)
    assert hi["sbar"]/lo["sbar"] == pytest.approx(4/3)
    assert hi["rho_alpha_m"]/lo["rho_alpha_m"] == pytest.approx(3/4)
    assert 0 < mid["electron_thermal_drift_edge_distance_m"] < 1e-3
