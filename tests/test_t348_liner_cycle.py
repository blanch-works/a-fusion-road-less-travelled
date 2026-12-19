"""T-348: imported T-345 pieces, liner energy, and gates (a)-(d) of the chair's brief."""
import math
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t348_liner_cycle as L  # noqa: E402

d = L.d


def test_t345_pieces_generalise_and_vectorise():
    n, b = 3e23, 20.
    li, le = d.log_i(n), d.log_e(n)
    assert d.chi(n, b, li, le) == d.chi(n, b, li, le, 10.)
    for n, tk in ((1e21, .4), (3e23, 7.), (5e23, 40.)):
        li, le = L.logs(np.array([n]), np.array([tk]))
        assert abs(li[0]-d.log_i(n, tk)) < 1e-10 and abs(le[0]-d.log_e(n, tk)) < 1e-10
        assert abs(L.sv(np.array([tk]))[0]/(L.fuel.bosch_hale_sv("DT", tk)*1e-6)-1) < 1e-8
        assert abs(L.CBR*n*n*math.sqrt(tk)/d.brems(n, tk)-1) < 1e-12


def test_liner_kinetic_energy():
    p = dict(rho=np.array([9800.]), S=np.array([1.3**2-.3**2]))
    r, u = np.array([.3]), np.array([-400.])
    ro = math.sqrt(r[0]**2+p["S"][0])
    num = quad(lambda x: .5*p["rho"][0]*(r[0]*u[0]/x)**2*2*math.pi*x, r[0], ro)[0]
    assert abs(L.kinetic(r, u, p)[0]/num-1) < 1e-10
    m, dm = L.mass(r, p)
    h = 1e-6
    assert abs((L.mass(r+h, p)[0]-L.mass(r-h, p)[0])/(2*h)/dm[0]-1) < 1e-6


def test_gate_a_vacuum():
    g = L.gate_vacuum()
    assert g["turn_err"] < 1e-8 and g["closure"] < 1e-8 and g["recovery_err"] < 1e-6


def test_gate_b_adiabatic():
    g = L.gate_adiabatic()
    assert g["T_law_err"] < 1e-6 and g["recovery_err"] < 1e-6 and g["closure"] < 1e-8


def test_gate_c_frozen():
    assert L.gate_frozen()["rel_max"] < 1e-6


def test_gate_d_step_halving_small():
    rows = L.make_rows("Li", 1.)[::97][:6]
    L.shoot(rows)
    a = L.stroke(L.row_params(rows, "ref"))
    b = L.stroke(L.row_params(rows, "ref"), L.C_STEP/2)
    for k in ("Y", "Eret"):
        assert np.nanmax(np.abs(b[k]/a[k]-1)) < .005
    assert np.nanmax(np.abs(a["closure"])) < 1e-6
