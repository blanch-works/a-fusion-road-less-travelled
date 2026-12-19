import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t311_alpha_dwell as m  # noqa: E402
import t307_alpha_band as band  # noqa: E402


def test_kaplan_meier_by_hand_and_quantiles():
    t = np.array([1., 2., 2., 3., 4., 5.])
    ev = np.array([1, 1, 0, 1, 0, 1], bool)
    tk, Sk, vk = m.km_points(t, ev)
    assert np.allclose(tk, [1., 2., 3., 5.])
    assert np.allclose(Sk, [5/6, 5/6*4/5, 5/6*4/5*2/3, 0.])
    T = m.quantiles(tk, Sk)
    assert np.all(np.diff(T) <= 0)                       # survival level up, threshold down
    assert T[-1] == 1. and T[0] == 5.
    u = np.linspace(0, 1, m.NU)
    assert np.all(T[(u > 5/6)] == 1.) and np.all(T[(u <= 2/3*5/6+1e-12) & (u > 4/9)] == 3.)
    fb = np.full(m.NU, .5)
    T2 = m.quantiles(tk[:-1], Sk[:-1], fallback=fb, horizon=4.)
    assert np.all(T2[u <= Sk[-2]] == 4.)                 # beyond the horizon: max(fallback, horizon)


def test_threshold_tables_on_disk():
    th = json.loads(m.THRESH.read_bytes())
    for s in m.SETS:
        q = np.array(th["sets"][s])
        assert q.shape == (3, m.NU)
        assert np.all(np.isfinite(q)) and np.all(q > 0)
        assert np.all(np.diff(q, axis=1) <= 1e-15)
    q = np.array(th["sets"]["by_energy"])
    assert np.all(q[0][:int(.02*m.NU)] >= 1.0-1e-12)      # 3.5 MeV tail held at least at its horizon
    w = th["w_trapped"]
    assert .4 < w[0] < .6 and .9 < w[1] < 1.1 and .9 < w[2] < 1.2
    assert th["weights"]["by_energy"] == w


def test_masks_clocks_and_cells():
    assert len(m.MASKS) <= 30 and len(m.GATE_MASKS) <= 30
    assert len({x["name"] for x in m.MASKS}) == len(m.MASKS)
    th = json.loads(m.THRESH.read_bytes())
    clocks = m.clock_list(th)
    assert len(clocks) == len(m.CLOCK_IX)
    edges = band.cell_edges(1)
    cc = m.clock_cells(edges, clocks)
    lo, hi, blo, bhi, mid = cc[0]
    assert abs(edges[lo]-.2435) < 1e-12 and abs(edges[hi]-.2565) < 1e-12
    assert abs(edges[blo]-.24068) < 1e-5 and abs(edges[bhi]-.25932) < 1e-5
    assert abs(edges[mid]-.25) < 1e-12
    lo3, hi3, blo3, bhi3, _ = cc[m.CLOCK_IX["exp_Cminus"]]
    assert (blo3, bhi3) == (lo3, hi3) and abs(edges[hi3]-.25) < 1e-12
    assert clocks[m.CLOCK_IX["exp_Cminus"]]["k0"] == band.KAPPA0


def test_streams_stay_in_the_reserved_block():
    for b in range(band.BATCHES):
        for cl in range(len(m.CLOCK_IX)):
            assert 3_110_000 <= m.vstream(b)+cl < 3_111_000
    assert m.STREAM0+1000+band.BATCHES < 3_112_000
    with pytest.raises(ValueError):
        m.vstream(100)


def test_host_state_prompt_kills():
    th = json.loads(m.THRESH.read_bytes())
    edges = band.cell_edges(1)
    rng = np.random.default_rng(1)
    n = 400
    lam = rng.uniform(.2, .3, n)
    cell = np.clip(np.searchsorted(edges, lam, side="right")-1, 0, len(edges)-2)
    B = dict(cell=cell, pocket=rng.random(n) < .1, U0=np.tile([0., 0., (3520./30)**.5], (n, 1)))
    hs = m.host_state(B, 0, edges, m.clock_list(th), m.GATE_MASKS)
    inC = (lam >= .2435) & (lam < .2565)
    ix = {x["name"]: k for k, x in enumerate(m.GATE_MASKS)}
    assert np.all((hs["st"][:, ix["zero_cum"]] == 3) == (inC | B["pocket"]))
    assert np.all(hs["st"][:, ix["inf_cum"]] == 0)
    assert np.all(hs["invis"][:, 0] == inC)
    inCm = (lam >= .2435) & (lam < .25)
    assert np.all(hs["invis"][:, m.CLOCK_IX["exp_Cminus"]] == inCm)
    assert hs["vstart"][ix["zero_cum"]].sum() == (inC & ~B["pocket"]).sum() == hs["vloss"][ix["zero_cum"]].sum()


def test_kernel_on_cpu_reproduces_black_closed_and_k1():
    """The GPU gates in small: on the CPU device, 64 T-307 paths for 3 tau*."""
    import warp as wp
    wp.init()
    edges, up, dn = band.shell_rates(band.load_tables()["tables"]["1"])
    B = m.sub(band.births(0, band.BATCH, edges), 64)
    ref_masks = [x for x in band.MASKS if x["name"] in ("closed", "black_C", "k1")]
    st0, side0 = band.prompt_status(B, edges, ref_masks)
    chk = lambda: None
    ref = band.run_paths(B["U0"], st0, side0, B["cell"], B["shell"], B["tstar"], B["thr"], B["wait_u"], up, dn, edges,
                         30., band.stream("speed", 0), band.stream("jump", 0), 1024, chk, masks=ref_masks,
                         horizon=3, device="cpu")
    mine = m.run_dwell(B, 0, edges, up, dn, 30., 1024, chk, masks=m.GATE_MASKS, horizon=3, device="cpu")
    ix = {x["name"]: k for k, x in enumerate(m.GATE_MASKS)}
    rx = {x["name"]: k for k, x in enumerate(ref_masks)}
    assert ref["status"][:, rx["black_C"]].astype(bool).any()
    for nm in ("zero_cum", "zero_walk", "zero_reset", "zero_redraw", "zero_nobuffer"):
        r = m.compare(ref, rx["black_C"], mine, ix[nm])
        assert r["same_status_step"] == 1.
    for nm in ("inf_cum", "inf_reset", "closed"):
        assert m.compare(ref, rx["closed"], mine, ix[nm])["same_status_step"] == 1.
    assert m.compare(ref, rx["k1"], mine, ix["k1_exp"])["same_status_step"] == 1.
    assert np.all(mine["vloss"] <= mine["vstart"])
    fz = dict(steps=512, frozen=True, dqf=1e-3, handoff=False)
    args = (B["U0"], st0, side0, B["cell"], B["shell"], B["tstar"], B["thr"], B["wait_u"], up, dn, edges, 30.,
            band.stream("speed", 0), band.stream("jump", 0), 1024, chk)
    ref_f = band.run_paths(*args, masks=ref_masks, device="cpu", **fz)
    mine_f = m.run_dwell(B, 0, edges, up, dn, 30., 1024, chk, masks=m.GATE_MASKS, device="cpu", **fz)
    for a, b in m.PAIRS:
        assert m.compare(ref_f, rx[b], mine_f, ix[a])["bitwise"] == 1.
    assert m.compare(ref_f, rx["black_C"], mine_f, ix["zero_cum"])["lost_a"] > 0


def test_orbit_visits_pairs_and_rule():
    import t311_orbits as o
    lam = np.array([[.240], [.244], [.250], [.255], [.262], [.250], [.245], [.240], [.250], [.251]], float)
    r = np.linspace(.1, .2, len(lam))[:, None]
    alive = np.ones_like(lam, bool)
    V = o.visits(lam, r, alive, 1e-6)
    assert V == [[(1, 4, False), (5, 7, False), (8, 10, None)]]     # .262 and .240 leave the buffer
    alive[9, 0] = False
    assert o.visits(lam, r, alive, 1e-6)[0][-1] == (8, 9, True)
    P = o.pairs([[(1, 4, False), (5, 7, False)]], r, 1, 100)
    assert P.shape == (1, 4) and np.allclose(P[0, 1:], [r[4, 0]-r[0, 0], r[7, 0]-r[4, 0], r[4, 0]-r[4, 0]])
    rng = np.random.default_rng(0)
    d1 = rng.normal(size=500)
    keep = np.c_[np.arange(500), d1, rng.normal(size=500), .05*rng.normal(size=500)]
    assert o.verdict(o.stats(keep)) == "random_sign"
    cum = np.c_[np.arange(500), d1, d1+.3*rng.normal(size=500), .05*rng.normal(size=500)]
    assert o.verdict(o.stats(cum)) == "cumulative"
    back = np.c_[np.arange(500), d1, rng.normal(size=500), -d1]
    assert o.verdict(o.stats(back)) == "reset"
