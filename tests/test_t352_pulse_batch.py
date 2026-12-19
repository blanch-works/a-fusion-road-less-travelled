import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t352_pulse_batch as b  # noqa: E402
import t240_pulse as t240  # noqa: E402


def test_h1_fixed_temperature_burn_matches_t240():
    row = dict(n=5e23, a=.1, L=100., B=10., T0=10., P0=0., delta=0., fdep=1., cend=5.)
    s, W0, _, _ = b.h1_ode(row, fixed_T=True, losses=False, rtol=1e-12, t_max=1.24e-3)
    assert abs(s.y[4, -1]/W0/t240.burn(5e23, 10., 20., 1.24e-3)["Q_fill"]-1) < 1e-8


def test_c1_peak_and_bound():
    pk = b.c1_peak()
    assert 20 < pk["T_keV"] < 35
    c1 = b.c1_block()
    x = 300e6*5e-3*pk["sv_over_T"]/(4*b.KEV)
    assert abs(c1["bound_300MPa_5ms"]-x/(1+x)) < 1e-15


def test_parabola_and_adiabatic_stop():
    p = 2*1.4e25*7.5*b.KEV
    par = b.parabola(p, p*1e-8/8, 4e4)
    assert abs(par["z_max"]-1) < 1e-12 and abs(par["t_return"]-1e-4) < 1e-16
    cfg = dict(b.A8_BASE, cond=0, brems=0, fdep=0., J=60, grade=1.1)
    r = b.a8_run(cfg)
    z_ad = 10*(1-(1+r["KE_in"]/r["E0"])**-1.5)
    assert abs(r["z_max"]/z_ad-1) < 1e-3
    assert abs(r["KE_out"]/r["KE_in"]-1) < 1e-3          # reversible bounce
    assert r["closure"] < 1e-9


def test_drift_quadrature_moments():
    assert abs(float(np.sum(b.WQ))-1) < 1e-12
    assert abs(float(np.sum(b.WQ*b.WDRIFT))-2) < 1e-10
    assert abs(float(np.sum(b.WQ*(b.EPERP+b.EPAR)))-1.5) < 1e-10
    # energy-weighted drift per leaving ion: <E w>/<w> = 2.5 T
    assert abs(float(np.sum(b.WQ*(b.EPERP+b.EPAR)*b.WDRIFT))/2-2.5) < 1e-9


def test_taylor_energy_identity():
    ty = b.taylor()
    lam2 = ty["kr"]**2+ty["kz"]**2
    rr = np.linspace(0, ty["R"], 200001)
    xr = ty["kr"]*rr
    num = 2/ty["R"]**2*np.trapezoid(rr*(ty["kz"]**2*b.j1(xr)**2+ty["kr"]**2*b.j0(xr)**2+lam2*b.j1(xr)**2)/2, rr)
    assert abs(num/(lam2*float(b.j0(b.jn_zeros(1, 1)[0]))**2)-1) < 1e-6


def test_spin_loss_law():
    assert abs(float(b.loss338(np.array([1e-3]))[0])/1e-6-12.34) < .05
    assert abs(float(b.loss338(np.array([.1]))[0])-.1094) < 1e-3
    assert float(b.loss338(np.array([.5]))[0]) == float(b.loss338(np.array([.3]))[0])


def test_hard_core_current_ratio():
    hc = b.hard_core(10e6, .1, 1., rw=1e9)
    assert abs(10e6/hc["I_jet"]-math.sqrt(1+2.5)) < 1e-9
