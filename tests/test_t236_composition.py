"""Independent fixed-pressure budgets and density-envelope checks for T-236."""
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def grid(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    import t236_composition
    return t236_composition


def test_feasible_mix(grid):
    for h in (.05, .10):
        with pytest.raises(ValueError):
            grid.mix(1., h)
    assert grid.mix(1.2, .1)[-1][2] == 0


@pytest.mark.parametrize("field, zeff, h", [(3, 1., 0.), (3, 1.2, .05),
                                          (3.5, 1.2, .05), (4, 1.5, .1)])
def test_volume_and_rate(grid, field, zeff, h):
    # Solve for all densities from pressure, neutrality and effective charge.
    # Units of total particle density. Unknowns are fuel, carbon and electrons.
    ref = grid.budget.requirement(field)
    r = grid.case(ref, zeff, h)
    fuel, carbon, electron = np.linalg.solve([[1,1,1+h],[1,6,2*h-1],[1,36,4*h-zeff]], [1,0,0])
    np.testing.assert_allclose([r["fuel_per_electron"], r["carbon_per_electron"]],
                               [fuel/electron, carbon/electron], atol=1e-14)
    a, w = np.polynomial.legendre.leggauss(16)
    radius2 = (1-a[:, None]**2)*(1+a[None,:])/2
    pos = np.stack([np.sqrt(radius2), np.zeros_like(radius2), np.broadcast_to(5*a[:, None], radius2.shape)], axis=-1)
    n = grid.hill.pressure(pos, B0=field)/(12*grid.fuel.KEV)
    volume = (5*np.pi/2)*(1-a[:, None]**2)*np.outer(w,w)
    fusion = np.sum(volume*(fuel*n/2)**2)*grid.fuel.bosch_hale_sv("DT",12)*1e-6*17.6*grid.fuel.MEV
    radiation = np.sum(volume*grid.fuel.brems_W_m3(electron*n, zeff, 12))
    np.testing.assert_allclose([fusion,radiation], [r["fusion_W"], r["brems_W"]], rtol=1e-11)
    assert .8*(fusion*(.1+r["required"]*3.5/17.6)-radiation)*.578 == pytest.approx(ref["thermal_J"])

    energy = np.geomspace(100., 3500., 100)
    v = grid.hill.SPEED*np.sqrt(energy/3500)
    ions = grid.mix(zeff, h)
    upper = grid.rates(energy, ions, r["peak_ne_m3"])
    for f in (1., .05, 1e-6):
        ne = f*r["peak_ne_m3"]
        total = {k: 0. for k in ("nu_s","nu_perp","nu_par")}
        for mass, z, fraction in [(grid.ME,1,1.)]+ions:
            bg = grid.esc.rates.Background("b",mass,z,ne*fraction,12*grid.fuel.KEV)
            log = grid.coulomb_log(v*v, mass, z, ne)
            rr = grid.esc.rates.test_particle_rates(grid.MA, 2., v, bg, log)
            for k in total:
                total[k] += rr[k]
        ratio = total["nu_perp"]/(2*total["nu_s"]-total["nu_perp"]-total["nu_par"])
        assert np.all(ratio <= upper*(1+1e-6))
