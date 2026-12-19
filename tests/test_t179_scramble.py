from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest


@pytest.fixture
def mod(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path/"home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    import t179_scramble
    return t179_scramble


def test_conditional_moment_by_exhaustive_relative_shift(mod):
    c = SimpleNamespace(lx=3., ly=5., nx=8, ny=6, n_ion=2)
    m = np.zeros((6, 2))
    m[0], m[1], m[4] = [2.9, .35], [4.9, 3.5], [.1, -.23]
    # Common integer shifts do not change power. Fix marker 0 at the seam.
    powers = []
    for i in range(c.nx):
        for j in range(c.ny):
            x, y = m[0]+[0,i*c.lx/c.nx], m[1]+[0,j*c.ly/c.ny]
            mesh = mod.fields.T167.cic_deposit(x,y,m[4],c.lx,c.ly,c.nx,c.ny)
            p = abs(np.fft.fft2(mesh)/2)**2
            p[c.ny//2,:] = p[:,c.nx//2] = p[0,0] = 0
            powers.append(p.sum())
    assert mod.expected_ion_power(c,m) == pytest.approx(np.mean(powers),rel=1e-13)


def test_randomisation_keeps_all_marker_data_and_subcell_location(mod):
    c = SimpleNamespace(nx=96, ny=96, lx=3.7, ly=3.7)
    a = np.random.default_rng(7).random((6,1000))
    b = a[:3].copy()
    originals = (a.copy(),b.copy())
    first = mod.scramble(c,a,b,1)
    assert not np.array_equal(first[0][:2],first[1][:2])
    for orig, x, unshifted, same, other in zip(originals,first,mod.scramble(c,a,b,0),
                                               mod.scramble(c,a,b,1),mod.scramble(c,a,b,2)):
        np.testing.assert_array_equal(orig,unshifted)
        np.testing.assert_array_equal(x,same)
        np.testing.assert_array_equal(x[2:],orig[2:])
        assert np.all((x[:2]>=0)&(x[:2]<c.lx))
        d = (x[:2]-orig[:2])*96/c.lx
        np.testing.assert_allclose(d,np.rint(d),atol=4e-14)
        assert not np.array_equal(x,other)
    with pytest.raises(ValueError):
        mod.scramble(c,a,b,17)


def test_band_boundaries_and_cross_term(mod):
    c = SimpleNamespace(nx=96,ny=96,lx=2*np.pi,ly=2*np.pi,tau=1.,mass_ratio=3670.48,sigma=.645,beta=.3)
    _,_,keep,_,bands = mod.modes(c)
    assert bands["long"][4,0] and bands["middle"][-20,0] and bands["short"][0,32]
    assert sum(int(bands[b].sum()) for b in ("long","middle","short")) == keep.sum() == 1636
    arr = lambda x: SimpleNamespace(numpy=lambda: x)
    vec = lambda x: arr(np.stack((x.real,x.imag),axis=-1))
    ni = np.zeros(keep.shape,complex)
    ni[3,1] = 1+2j
    pi,_ = mod.fields.reference_solve(ni,mod.fields.solve_params(c),keep)
    ey = mod.fields.e_from_phi(.5*pi,c.lx,c.ly,c.nx,c.ny)[1]
    box = SimpleNamespace(keep=arr(keep), ni_hat=vec(ni), ne_hat=vec(.5*ni), phi_hat=vec(.5*pi),
                          db_hat=vec(0*pi), ey=arr(ey))
    p = mod.spectral(c,box)["long"]
    assert p["ni"] == pytest.approx(10.)
    assert p["ey"] == pytest.approx(p["ey_ion"]*.25)
    assert p["ey_cross"] == pytest.approx(-p["ey_ion"])
    box.ey = arr(ey*2)
    with pytest.raises(ValueError, match="Parseval"):
        mod.spectral(c,box)


def test_signed_rms_and_gates(mod):
    r = {str(i):dict(values=dict(ge=10. if not i else (-1.)**i*3, qe=-10. if not i else 2.),
                      spectral=dict(long=dict(ey=1. if not i else 2.), all=dict(ni=1.))) for i in range(17)}
    s = mod.score(r,1.)
    assert s["flux"]["ge"]["mean"] == 0
    assert s["flux"]["ge"]["negative"] == 8
    assert s["verdicts"] == dict(ion_power="HIT", long_ey="MISS", rms_flux="MISS")
    r["0"]["values"]["ge"] = 0.
    r["0"]["spectral"]["long"]["ey"] = 0.
    assert mod.score(r,2.)["verdicts"] == dict(ion_power="MISS", long_ey="INCONCLUSIVE", rms_flux="INCONCLUSIVE")
    del r["1"]
    with pytest.raises(ValueError):
        mod.score(r,1.)
