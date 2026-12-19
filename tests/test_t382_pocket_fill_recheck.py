"""Independent inventory and turning-cell checks for the T-382 pocket correction."""
import math
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t382_pocket_fill_recheck as P  # noqa: E402


def chain(scale):
    # One occupied level with a lower open neighbour and unit integrated slowing.
    return dict(ub=np.ones(1), full=np.ones(1), dk=np.array([scale]), Dk=np.array([scale**2]),
                nu_s=np.ones(1), g=np.array([1]), s=np.array([1]), e=np.array([1]),
                allruns=dict(g=[1], s=[1], e=[1], j=[0]), wi=np.zeros(2, int),
                kap_levels=np.array([0., scale]))


def test_unit_invariance():
    assert P.steady(chain(10.), legacy=True)[0] == pytest.approx(1/11, abs=1e-12)
    for a in (1., 10.):
        assert P.steady(chain(a))[0] == pytest.approx(.5, abs=1e-12)


def test_signed_turn_and_accessible_rates(monkeypatch):
    H, _, _, S = P.old.p1_modules()
    # K_infinity = -2 on the first low-energy row. Two symmetric 1 m cells.
    # At kappa*r=1, the signed face values of P are exactly -2m,+2m,-2m.
    g = SimpleNamespace(z=np.arange(3.), r=np.ones(3), nf=3, b_face=1, p_face=1,
                        bin_of=np.zeros(2, int))
    pop = dict(ne=np.ones(3), nw=np.zeros(3), nh=np.zeros(3))
    cells = np.arange(2)
    pcs = [(cells, np.zeros(2), np.ones(2), True),
           (cells[:1], np.zeros(1), np.array([.5]), False)]
    monkeypatch.setattr(P.old, "p1_levels", lambda *args: (np.array([2]), np.ones(1), np.ones(1)))
    rates, samples = S.electron_rates, []

    def observed(E, *args):
        samples.extend((E-S.MEC2).ravel())
        return rates(E, *args)

    monkeypatch.setattr(S, "electron_rates", observed)
    def solve(legacy):
        return P.columns(SimpleNamespace(g=g), np.array([1., 3., 1.]), pcs, (2, 1), pop, legacy=legacy)

    with np.errstate(divide="ignore"):  # legacy midpoint gives K=0
        prev = solve(True)
    assert prev["A"][1, 0] > .1 and min(samples) == 0
    samples.clear()
    pk = solve(False)
    assert pk["A"][1, 0] == pytest.approx(0., abs=1e-12)
    # Integrating E dz/sqrt(P) on both allowed halves gives 2*(m+1/3)/sqrt(2m).
    m, T = S.MEC2, H.T_WARM
    normal = H.N_T_WARM*math.exp(-1.5+2/T)*2*math.pi*2/(2*math.pi*m*T)**1.5
    normal *= 2*math.pi*H.A_C**2*H.B_C/5
    fraction = pk["full"][0]/normal*math.sqrt(2*m)/(4*(m+1/3))
    assert fraction == pytest.approx(.5, abs=1e-12)
    assert samples and min(samples) > 0 and max(samples) < 1


def test_closed_boundary_and_nonuniform_internal_edge():
    # Full = width, J = 1. Closed source edge 1/2, internal edge 1/3,
    # integrated losses 1 and 2. Matrix [[11,-2],[-2,14]]/6.
    pk = dict(ub=np.ones(2), full=np.array([1., 2.]), dk=np.array([1., 2.]),
              Dk=np.ones(2), nu_s=np.ones(2), g=[1, 2], s=[1, 1], e=[2, 2],
              allruns=dict(g=[0, 1, 2], s=[1]*3, e=[2]*3, j=[-1, 0, 1]),
              wi=np.zeros(3, int), kap_levels=np.array([0., 2., 5.]))
    for factor in (1., 1.e-6, 10.):
        diag = {}
        f = P.steady(pk, .5, scale=factor, diagnostics=diag)
        np.testing.assert_allclose(f, [.14, .02], rtol=0., atol=1e-12)
        assert diag["edges"] == 1 and diag["residual_L1_over_inflow"] < 1e-12


def test_publication_marks():
    assert P.verdict(117., 120.) == "removed"
    assert P.verdict(121., 124.) == "stands"
    assert P.verdict(119., 121.) == "unresolved"
    assert P.verdict(100., 105.) == "unresolved"
    assert P.verdict(135., 125.) == "unresolved"
