"""T-338 field models, handedness decomposition and small-angle prediction checks (NumPy only)."""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t338_d_spin_wobble as W  # noqa: E402


def div(geom, p, x, h=1e-6):
    s = 0
    for j in range(3):
        d = np.zeros(3)
        d[j] = h
        s = s+(W.b_np(geom, x+d, p)[:, j]-W.b_np(geom, x-d, p)[:, j])/(2*h)
    return np.abs(s).max()


def test_fields_divergence_free():
    rng = np.random.default_rng(0)
    x = rng.uniform(-.5, .5, (200, 3))+np.array([1.5, 0, 0])
    assert div("slab", (3., 1.), x) < 1e-6
    assert div("screw", (3., 1., 1.), x) < 1e-6
    assert div("screw", (3., 1., -1.), x) < 1e-6
    assert div("tor", (3., 1.), x) < 1e-6


def test_slab_constant_magnitude():
    x = np.random.default_rng(1).normal(size=(100, 3))
    assert np.abs(np.linalg.norm(W.b_np("slab", x, (1.5, 1.)), axis=1)-1.5).max() < 1e-14


@pytest.mark.parametrize("geom,p,co,ctr", [("slab", (3., 1.), .5, .5), ("screw", (3., 1., 1.), 1., 0.),
                                           ("screw", (3., 1., -1.), 0., 1.)])
def test_handedness(geom, p, co, ctr):
    x = np.zeros((1, 3))
    J = W.jac_bhat(lambda y: W.b_np(geom, y, p), x)
    b = W.unit(W.b_np(geom, x, p))
    a_co, a_ctr, dl = W.handed(J, b, np.array([.01]))
    assert abs(a_co[0]/.01-co) < 1e-6 and abs(a_ctr[0]/.01-ctr) < 1e-6


def test_handedness_basis_invariant():
    rng = np.random.default_rng(2)
    J = rng.normal(size=(50, 3, 3))
    b = W.unit(rng.normal(size=(50, 3)))
    J = J-np.einsum("ni,nj->nij", b, np.einsum("ni,nij->nj", b, J))   # transverse rows
    a1 = W.handed(J, b, np.ones(50))
    # rotate the reference: handed picks e1 from x or y; compare with an explicit rotated basis
    e1, e2 = W.basis(b, np.broadcast_to([0., 0., 1.], b.shape))
    ref = W.unit(np.cos(.7)*e1+np.sin(.7)*e2)
    D1 = np.einsum("nij,nj->ni", J, ref)
    f2 = np.cross(b, ref)
    D2 = np.einsum("nij,nj->ni", J, f2)
    d1 = np.sum(D1*ref, 1)+1j*np.sum(D1*f2, 1)
    d2 = np.sum(D2*ref, 1)+1j*np.sum(D2*f2, 1)
    assert np.allclose(a1[0], np.abs(d1-1j*d2)/2) and np.allclose(a1[1], np.abs(d1+1j*d2)/2)


def test_prediction_limits():
    Om, ws = W.freqs("D", 3.)
    assert abs(ws/Om-.857) < .002
    k = W.predict(.5, .5, 0., Om, ws)
    assert abs(k-(.5**2/(1-ws/Om)**2+.5**2/(1+ws/Om)**2)) < 1e-12
    # time-resolved form averages to the time-averaged one
    t = np.linspace(0, 2000*2*math.pi/Om, 400001)
    assert abs(W.predict(.5, .5, .3, Om, ws, t).mean()/W.predict(.5, .5, .3, Om, ws)-1) < 1.5e-3
    th = W.theory("slab", "D")
    assert abs(th["co"]-3.5) < .05 and abs(W.theory("slab", "T")["co"]-.063) < .002
