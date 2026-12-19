import math
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t307_alpha_band as band  # noqa: E402
import t307_calibrate as c  # noqa: E402


def fake_table():
    e, M, K = band.table_5t(1)
    return dict(edges=e.tolist(), shells=[dict(M=M.tolist(), K=K.tolist()) for _ in range(band.SHELLS)])


def test_model_survival_matches_the_matrix_exponential():
    tab = fake_table()
    e = np.array(tab["edges"])
    rng = np.random.default_rng(3)
    n = 40
    cells = rng.integers(60, 90, n)
    shells = rng.integers(0, band.SHELLS, n)
    nus = rng.uniform(.5, 2., n)
    m = c.Model(tab, cells, shells, nus)
    t = np.array([0., .01, .05, .2])
    S = m.survival(300., 900., t)
    up, dn = band.rates_from(np.array(tab["shells"][0]["M"]), np.array(tab["shells"][0]["K"]), e)
    nc = len(e)-1
    Q = np.zeros((nc, nc))
    i = np.arange(nc)
    Q[i[:-1], i[:-1]+1] = up[:-1]
    Q[i[1:], i[1:]-1] = dn[1:]
    Q[i, i] = -(up+dn)
    kill = 300.*m.outer+900.*m.inner
    for sh, nu, sel in m.groups:
        for j in sel[:3]:
            want = [expm((nu*Q-np.diag(kill))*tt)[cells[j]].sum() for tt in t]
            assert np.allclose(S[j], want, atol=1e-9)
    assert np.allclose(S[:, 0], 1., atol=1e-12)


def test_windows_and_nu_scale():
    assert list(c.bin_edges_ms(3500.)) == [0., .05, .1, .2, .5, 1.]
    e1 = c.bin_edges_ms(1000.)
    assert e1[-1] == 3.5 and np.allclose(e1[1:-1], [.175, .35, .7, 1.75])
    e3 = c.bin_edges_ms(300.)
    assert e3[-1] == 2.5 and np.allclose(e3[1:-1], [.58333333, 1.16666667, 2.33333333])
    nu = c.nu_pk(3500.)
    assert .08 < nu < .3                                   # T-293 prescribed 0.15 s^-1 at peak density
    assert 25*nu < c.nu_pk(300.) < 45*nu                   # spec 1.2: about 5-6 s^-1 at .3 MeV (ion nu ~ E^-3/2)


def test_loglik_bins_and_censoring():
    S = np.array([[1., .8, .5, .4], [1., .8, .5, .4]])
    ll = c.loglik(S, np.array([2, 4]), np.array([False, True]))
    assert ll == pytest.approx(math.log(.3)+math.log(.4))


def test_calibrated_masks_and_keys():
    names = [m["name"] for m in c.cal_masks()]
    assert names[:2] == ["closed", "pockets"] and len(set(names)) == len(names)
    assert len(c.cal_keys()) == 2*band.BATCHES
    assert c.CAL0 >= 3_075_000 and c.CAL0+700 < 3_080_000
