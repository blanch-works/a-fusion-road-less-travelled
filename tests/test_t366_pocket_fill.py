"""T-366 pocket fill: the flux balance on a hand chain, and P1's pocket columns unchanged with the rates on."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t364_exit_pocket_gate as G  # noqa: E402


def chain(nu):
    """Three kappa levels of one row (levels 1-3 after an open level 0), one overlapping run each."""
    return dict(ub=np.ones(3), full=np.ones(3), dk=np.ones(3), Dk=np.ones(3), nu_s=np.full(3, nu),
                g=np.array([1, 2, 3]), s=np.array([5, 5, 5]), e=np.array([9, 9, 9]),
                allruns=dict(g=np.array([1, 2, 3]), s=np.array([5, 5, 5]), e=np.array([9, 9, 9]),
                             j=np.array([0, 1, 2])),
                wi=np.zeros(4, int), kap_levels=np.arange(4.))


def test_steady_chain():
    f, kind = G.p2_steady(chain(0.), 0.)
    assert np.allclose(f, 1.) and list(kind) == [1, 3, 3]      # no loss: filled to the open boundary value
    f, _ = G.p2_steady(chain(.5), 0.)
    assert 0 < f[2] < f[1] < f[0] < 1
    # flux balance: inflow at the boundary equals the total slowing loss
    assert abs(1*(1-f[0]) - .5*f.sum()) < 1e-12


def test_closed_neighbour_bracket():
    pk = chain(.5)
    pk["allruns"] = dict(g=np.array([0, 1, 2, 3]), s=np.array([5, 5, 5, 5]), e=np.array([9, 9, 9, 9]),
                         j=np.array([-1, 0, 1, 2]))
    f0, kind = G.p2_steady(pk, 0.)
    f1, _ = G.p2_steady(pk, 1.)
    assert kind[0] == 2 and np.allclose(f0, 0.) and np.all(f1 > 0)


def test_pocket_columns_unchanged_with_rates():
    HH, C2, T5, SP = G.p1_modules()
    M = C2.mesh(1)
    drawn = T5.drawn_phi(M)
    pcs = T5.pieces(M, SP.ROWS_ALL)
    r, _ = SP.ridge_field(M)
    Mf = SP.field_mesh(M, r)
    pop = C2.populations(Mf, drawn)
    a = G.pocket_columns(Mf, drawn, pcs, (24, 2))
    b = G.pocket_columns(Mf, drawn, pcs, (24, 2), pop=pop)
    assert np.array_equal(a["A"], b["A"]) and np.array_equal(a["ub"], b["ub"])
    assert len(b["nu_s"]) == len(b["ub"]) and np.all(b["nu_s"] > 0) and np.all(b["Dk"] >= 0)
    assert int((b["allruns"]["j"] >= 0).sum()) == len(b["ub"])
