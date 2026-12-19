from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pytest


@pytest.mark.parametrize("mx,my", [(0,2),(2,-3),(3,1)])
def test_wave(monkeypatch,tmp_path,mx,my):
    monkeypatch.setenv("OPENTRAP_HOME",str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    from t206_field_cross import cross
    c = SimpleNamespace(lx=7.,ly=5.,nx=12,ny=10,rho_e=0.,beta_e=.15,beta_i=.15,tau=1,shape_correction=True)
    j,i = np.indices((10,12))
    arg = 2*np.pi*(mx*i/12+my*j/10)
    phi = np.cos(arg)
    ey = 2*np.pi*my/5*np.sin(arg)
    db = .7*np.sin(arg)+.3*phi
    shape = (np.sinc(mx/12)*np.sinc(my/10))**2
    p = shape**2*(phi-2*1.15/.15*db)
    def fft(a):
        return np.fft.rfft2(a)/120
    grid = .7*2*np.pi*my/5/.15
    a = cross(c,fft(phi),fft(db),fft(p),ey,db,-grid/.88)
    assert a["grid"] == pytest.approx(grid)
    assert a["identity"] == a["approximation"] == "HIT"
    assert a["without_shape_deconvolution"] == pytest.approx(grid*shape**2)
    a = cross(c,fft(phi),fft(db),fft(-p),ey,db,grid)
    assert a["identity"] == a["approximation"] == "MISS"
    a = cross(c,fft(phi),fft(db),fft(p),ey*0,db,0.)
    assert a["identity"] == a["approximation"] == "INCONCLUSIVE"
    with pytest.raises(ValueError):
        cross(c,fft(phi),fft(db),fft(p),ey,db,np.nan)
