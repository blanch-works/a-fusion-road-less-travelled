"""T-304 host-side checks: template convention, orbit oracle, baths, counters and the scoring helpers."""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))

import t300_veto_check as V  # noqa: E402
import t304_host as H  # noqa: E402
import t304_sloshing as S  # noqa: E402


@pytest.fixture(scope="module")
def geom():
    return H.geometry()


def test_template_matches_t300_lengths(geom):
    t = H.template(geom, 32)
    assert abs(t["L_eff"]/10.53-1) < .01
    for a, b in zip(t["legs"], (4.73, 4.01, 1.80)):
        assert abs(a/b-1) < .01
    assert abs(sum(t["f_bins"])-1) < 1e-12


def test_turns_bracket_and_close(geom):
    for e in (13., 19., 25.):
        y, k = H.yk_of_eps(e)
        zi, ci, zo, co, js, closed = H.turns(geom, float(y), float(k))
        assert closed
        assert geom.z[ci] <= zi <= geom.z[ci+1] and geom.z[co] <= zo <= geom.z[co+1]
        z1, z2, *_ = V.turns(e)
        assert abs(zi-z1) < .05 and abs(zo-z2) < .05
    y, k = H.yk_of_eps(33.)
    assert not H.turns(geom, float(y), float(k))[5]


def test_outer0_moves_the_saddle():
    go = H.geometry("outer0")
    for e, closed in ((40., True), (50., True), (60., False)):
        y, k = H.yk_of_eps(e)
        assert H.turns(go, float(y), float(k))[5] == closed
    assert go.phi[-1] == 0. and go.phi[go.p_face] == 6.


def test_shell_and_triple_limits():
    tr = H.triple(np.array([1e-7]), H.ME_MD, 1.)[0]
    q = math.sqrt(H.ME_MD)
    assert abs(tr[1]/(4*q/(3*math.sqrt(math.pi)))-1) < 1e-6
    for u in (.5, 2., 5.):
        a = H.triple(u, 1., 1.)[0]
        b = H.triple_quad(u, 1., 1.)
        assert np.allclose(a, b, rtol=1e-9)


def test_cx_cross_section_reference():
    # Janev-Smith equal-speed estimate at E ~ 236 keV/u: about 2.5e-23 m^2 (spec section 4.2)
    assert 2.0e-23 < H.sigma_cx(475/2.013553) < 3.0e-23


def test_streams_disjoint_and_in_block():
    s = [S.stream(p, g) for p in range(10) for g in range(1000)]
    assert len(set(s)) == len(s)
    assert min(s) >= 3_040_000 and max(s) < 3_050_000
    with pytest.raises(ValueError):
        S.stream(10, 0)


def test_gstats_top_ten_merges_groups():
    x = np.zeros(1000)
    x[[3, 500]] = 1.                         # two large histories in different groups
    gid = np.repeat(np.arange(4), 250)
    st = S.gstats(x, gid)
    assert st["top10"] == 1.
    assert abs(st["ess"]-2) < 1e-12


def test_least_s_reweighting():
    # age histogram of a single exponential occupancy: R(t) dt = e^{-t/T} dt with T = 1 s, f0 = 1
    T = 1.
    edges = np.concatenate([[0.], 1e-4*10**(np.arange(S.KK.NAGE)/12.)])
    lo, hi = edges[:-1], edges[1:]
    hi[-1] = 1e3
    R = T*(np.exp(-lo/T)-np.exp(-hi/T))
    tm = (T*(lo+T)*np.exp(-lo/T)-T*(hi+T)*np.exp(-hi/T))/np.where(R > 0, R, 1)
    age = np.empty(2*len(R))
    age[0::2], age[1::2] = R, R*tm
    s, tau = S.least_s(age, 1., need=.5)
    # exact: tau(s) = 1/(1/T + 100/s) = .5 at s = 100
    assert abs(s/100-1) < .02
    assert abs(tau(1e30)-1) < 1e-3
