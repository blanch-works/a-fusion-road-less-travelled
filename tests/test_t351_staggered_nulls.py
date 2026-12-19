"""T-351: surface harmonics and gradients, isotropic exact conductance, bound ordering, radial-T invariance."""
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t351_staggered_nulls as T  # noqa: E402


def test_real_harmonics_orthonormal_and_gradients():
    th1, wth = T.theta_grid()
    ph1 = 2*math.pi*np.arange(48)/48
    TH, PH = np.meshgrid(th1, ph1, indexing="ij")
    W = (wth[:, None]*np.full(48, 2*math.pi/48)[None, :]).ravel()
    Y, Gt, Gp, ells = T.real_sh(6, TH.ravel(), PH.ravel())
    assert np.max(np.abs((Y*W[:, None]).T@Y-np.eye(Y.shape[1]))) < 1e-12
    # surface gradient against finite differences
    th, ph, h = np.array([.7, 2.1]), np.array([.4, 4.0]), 1e-6
    Y0, g_t, g_p, _ = T.real_sh(6, th, ph)
    Yt = (T.real_sh(6, th+h, ph)[0]-T.real_sh(6, th-h, ph)[0])/(2*h)
    Yp = (T.real_sh(6, th, ph+h)[0]-T.real_sh(6, th, ph-h)[0])/(2*h)/np.sin(th)[:, None]
    assert np.max(np.abs(Yt-g_t)) < 1e-6 and np.max(np.abs(Yp-g_p)) < 1e-6
    # integral identity: int grad Y . grad Y = l(l+1)
    G = (Gt*W[:, None]).T@Gt+(Gp*W[:, None]).T@Gp
    assert np.max(np.abs(G-np.diag(ells*(ells+1.)))) < 1e-9


def test_isotropic_exact_and_bounds_ordered():
    P = T.plasma(1.)
    iso = lambda B: (np.full_like(B, 3.), np.full_like(B, 3.))      # noqa: E731
    ex = T.iso_exact(3., P["R"])
    for tw in (False, True):
        b = T.bounds(T.assemble(P, tw, L=2, kfun=iso), 2)
        assert abs(b["upper"]/ex-1) < 1e-10 and abs(b["lower"]/ex-1) < 1e-10
    A = T.assemble(P, True, L=4)
    for Lc in (0, 2, 4):
        b = T.bounds(A, Lc)
        assert b["upper"] >= b["lower"]


def test_radial_trial_invariant_under_twist():
    P = T.plasma(1.)
    a = T.bounds(T.assemble(P, False, L=2), 0)
    t = T.bounds(T.assemble(P, True, L=2), 0)
    assert abs(t["upper"]/a["upper"]-1) < 1e-12
