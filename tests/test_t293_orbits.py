"""T-293 device field, sampling, streams and short guiding-centre runs. GPU slot only; no campaign records."""
from pathlib import Path
import math
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def m():
    import os
    import sys
    import tempfile
    os.environ["OPENTRAP_HOME"] = tempfile.mkdtemp()
    sys.path.insert(0, str(ROOT/"scripts"))
    import warp as wp
    wp.init()
    import t293_orbits
    return t293_orbits


@pytest.fixture(scope="module")
def fig(m):
    return m.fig8_table()


def test_streams_in_own_range(m):
    keys = [m.stream_of(ci, j, k) for ci in range(len(m.unit_cases())) for j in range(3) for k in (0, 1)]
    keys += [m.stream_of(50, j, 1) for j in range(3)]+[m.stream_of(99, 0, 9)]
    keys += [m.STREAM0+9000, m.STREAM0+9001, m.STREAM0+9002]
    assert len(set(keys)) == len(keys)
    assert min(keys) >= 2930000 and max(keys) < 2940000


def test_device_field_matches_t292(m, fig):
    g2 = m.g2
    rng = np.random.default_rng(1)
    s = rng.uniform(0, fig["total"], 4000)
    X1, X2 = rng.uniform(-.7, .7, (2, 4000))
    F = m.field_host(fig, s, X1, X2)
    mm = g2.metric(s, X1, X2)
    G = mm["G"]
    l1 = (mm["xs"]*mm["J"][:, 0]).sum(0)/G
    l2 = (mm["xs"]*mm["J"][:, 1]).sum(0)/G
    xabs = np.hypot(*mm["x"])
    for col, ref in ((0, mm["g3"]), (1, mm["beta"]), (2, G), (3, l1), (4, l2), (5, xabs)):
        assert np.max(np.abs(F[:, col]-ref)) < 1e-7*max(1., np.max(np.abs(ref)))


def test_species_rates(m):
    D, T, A = m.species("D"), m.species("T"), m.species("alpha")
    assert abs(D["rho_L"]-.00708) < 5e-5 and abs(T["rho_L"]-.00866) < 5e-5 and abs(A["rho_L"]-.0539) < 3e-4
    assert 30 < D["nu_pk"] < 45 and 22 < T["nu_pk"] < 35 and A["nu_pk"] == .15


def test_pool_and_strata(m):
    a = .5042
    P = m.pool("D", a, 5000, 5)
    assert np.all(np.hypot(P[:, 1], P[:, 2]) < a) and np.all(np.abs(P[:, 3]) <= 1)
    beta = m.g2.metric(P[:, 0], P[:, 1], P[:, 2])["beta"]
    assert np.all(P[:, 4] <= 1/beta+1e-12)
    probs, S, labels = m.stratify(P, {k: 8 for k in m.ALLOC}, 6)
    assert abs(sum(probs.values())-1) < 1e-12 and len(S) == 8*len(m.ALLOC)


def test_uniform_tube_no_drift_and_energy(m):
    tub = m.synthetic_table(100., 1., [])
    D = m.species("D")
    rows = m.state(tub, D, 10., .2, .1, .7)
    tr = m.Tracer(tub, D, rows, .5, dt_m=.05, nu_on=False)
    tr.advance(500)
    r = tr.read()
    assert np.max(np.abs(r["state"][0, 1:3]-rows[0, 1:3])) < 1e-12
    assert r["ev"][0, 6] < 1e-12 and r["status"][0] == 0
    assert abs(r["state"][0, 0]-(10.+500*.05*.7)) < 1e-9


def test_short_figure_eight_run(m, fig):
    D = m.species("D")
    rows = m.state(fig, D, np.array([25., 150., 300.]), np.array([.1, .2, -.1]), np.array([.1, 0., .2]),
                   np.array([.9, .45, -.3]))
    tr = m.Tracer(fig, D, rows, .5042, dt_m=.1, nu_on=True, stream=m.STREAM0+9999)
    tr.advance(3000)
    r = tr.read()
    assert np.all(r["status"] == 0)
    assert np.max(r["ev"][:, 6]) < 1e-6
    assert np.max(r["ev"][:, 7]) < .1


def test_group_run_matches_single_units(m, fig):
    """Units run side by side on separate streams give the same bits as run_unit one at a time."""
    a = .5042
    specs = []
    for j, (sp, e, dt) in enumerate((("D", "E0", .2), ("alpha", "Ep", .1), ("T", "Em", .2))):
        S = m.species(sp)
        rows = m.state(fig, S, np.array([25., 150., 300., 40.]), np.array([.1, .2, -.1, .3]),
                       np.array([.1, 0., .2, -.2]), np.array([.9, .45, -.3, .1]))
        specs.append(dict(sp=sp, e=e, dt_m=dt, rows=rows, case=96, spi=j, kind=5, t_end=3e-5*(j+1)))
    got = {}
    m.run_group(fig, a, specs, lambda: None, lambda i, res, t: got.setdefault(i, res), chunk=64)
    for i, u in enumerate(specs):
        ref = m.run_unit(fig, a, u["sp"], u["e"], u["dt_m"], u["rows"], u["case"], u["spi"], u["kind"],
                         t_end=u["t_end"])
        assert got[i]["steps_total"] == ref["steps_total"]
        for k in ("state", "ev", "cnt", "kick", "snap", "status"):
            assert np.array_equal(got[i][k], ref[k], equal_nan=True), (i, k)
