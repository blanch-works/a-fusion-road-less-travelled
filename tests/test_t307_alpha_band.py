import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t307_alpha_band as m  # noqa: E402


def test_cells_have_the_exact_faces_and_the_spec_spacing():
    e = m.cell_edges(1)
    assert np.all(np.diff(e) > 0) and e[0] == 0 and e[-1] == 1
    for f in m.FACES:
        assert np.min(np.abs(e-f)) < 1e-12
    lo, hi = m.region_cells(e, .2435, .2565)
    assert hi-lo == 8                                   # four cells per .0065
    assert np.diff(e)[(e[:-1] >= .2125-1e-12) & (e[1:] <= .2435+1e-12)].max() <= .003+1e-12
    assert np.diff(e)[(e[:-1] >= .2875-1e-12)].max() <= .01+1e-12
    e2 = m.cell_edges(2)
    assert len(e2)-1 == 2*(len(e)-1)
    with pytest.raises(ValueError):
        m.region_cells(e, .2436, .25)


def test_5t_chain_reproduces_lorentz_drift_and_diffusion():
    e, M, K = m.table_5t(4)
    assert abs(M.sum()-1) < 1e-12
    up, dn = m.rates_from(M, K, e)
    c = (e[1:]+e[:-1])/2
    assert np.allclose(M[:-1]*up[:-1], M[1:]*dn[1:], rtol=1e-13)
    for lam in (.1, .3, .5, .8):
        i = int(np.argmin(np.abs(c-lam)))
        drift = up[i]*(c[i+1]-c[i])-dn[i]*(c[i]-c[i-1])
        var = up[i]*(c[i+1]-c[i])**2+dn[i]*(c[i]-c[i-1])**2
        assert drift == pytest.approx(2-3*c[i], rel=2e-3, abs=2e-3)
        assert var == pytest.approx(4*c[i]*(1-c[i]), rel=2e-3)     # 2 D, D = 2 lambda (1 - lambda)


def test_black_strip_analytic_control_and_refined_chain():
    l, h, slope, tau = m.analytic_black()
    assert h-l == pytest.approx(.00751, abs=2e-5)
    assert slope == pytest.approx(.798, abs=1e-3)
    assert tau(.5) == pytest.approx(math.log(.75/(1-l*l)))
    c = m.chain_black(4)
    assert c["F0"] == pytest.approx(h-l, rel=1e-9)
    assert c["slope_fit"]/slope-1 == pytest.approx(0, abs=.03)
    for x in m.X_POINTS:
        assert c["tau"][str(x)]["cell"]/tau(x)-1 == pytest.approx(0, abs=.01)


def test_shells_hold_equal_birth_mass():
    xs = m.shell_x(4)
    F = lambda x: x-2*x**3/3+x**5/5
    assert np.allclose(np.diff([F(x) for x in xs]), F(1)/4, rtol=1e-12)


def test_access_and_cumulative_mass():
    beta = np.array([[1., 2., 4.1, 4.0, 4.2, 4.0, 2., 1.]])
    H = m.access_max(beta)
    assert np.allclose(H[0], [1., 2., 4.1, 4.1, 4.2, 4.0, 2., 1.])
    b, Hn = beta[0], H[0]
    lam = np.array([0., .2, .2435, .25, .2565, 1.])
    C = m.cum_mass(b, Hn, lam)
    assert np.all(np.diff(C, axis=1) >= 0)
    assert np.allclose(C[:, -1], 1-np.sqrt(1-b/Hn))
    pocket = np.sqrt(np.maximum(1-b/Hn, 0.))
    assert pocket[3] > 0 and pocket[0] == 0 and pocket[4] == 0


def test_masks_and_prompt_kills():
    names = [mk["name"] for mk in m.MASKS]
    assert len(set(names)) == len(names) <= 30
    assert names[0] == "closed" and not m.MASKS[0]["pocket"]
    e = m.cell_edges(1)
    lo, hi = m.region_cells(e, .2435, .2565)
    lo_m, hi_m = m.region_cells(e, .2435, .25)
    B = dict(cell=np.array([0, lo, hi_m, lo, 50]), pocket=np.array([False, False, False, True, False]))
    st, side = m.prompt_status(B, e)
    k = {n: i for i, n in enumerate(names)}
    assert list(st[:, k["closed"]]) == [0]*5
    assert list(st[:, k["pockets"]]) == [0, 0, 0, 3, 0]
    assert list(st[:, k["black_C"]]) == [0, 3, 3, 3, 0] and list(side[:, k["black_C"]]) == [-1, 0, 0, 3, -1]
    assert list(st[:, k["black_Cminus"]]) == [0, 3, 0, 3, 0]
    assert list(st[:, k["k1"]]) == [0, 0, 0, 3, 0]
    assert list(st[:, k["k1_pockets_kept"]]) == [0]*5


def test_streams_stay_in_the_reserved_block():
    s = [m.stream(kd, b) for kd in ("speed", "jump", "host") for b in (0, 999)]
    assert min(s) >= 3_070_000 and max(s) < 3_075_000
    assert m.GATE0 >= 3_075_000 and m.GATE0+999 < 3_080_000
    with pytest.raises(ValueError):
        m.stream("speed", 1000)


def test_plasma_radius_matches_t292():
    txt = (m.ROOT/"findings/t292_geometry.json").read_text()
    assert f'"a_m": {m.A_PLASMA!r}' in txt


def test_summarise_counts_and_ledger_on_synthetic_paths():
    n = m.GROUP
    rng = np.random.default_rng(1)
    U0 = m.ta.directions(5, n)*math.sqrt(m.ta.E_MONO/m.TI)
    y0 = np.sum(np.asarray(U0, np.float32).astype(float)**2, axis=1)
    M = len(m.MASKS)
    status = rng.choice([2, 3], size=(n, M)).astype(np.int32)
    status[:5, 1] = 0
    step = rng.integers(1, 1000, size=(n, M))
    step[:7, 2] = 0
    status[:7, 2] = 3
    ystop = np.where(status == 2, 1.4, rng.uniform(2, 100, size=(n, M))).astype(np.float32)
    ystop[:7, 2] = y0[:7]
    Q = rng.uniform(0, 1, size=(n, M, 3))
    snap = np.zeros((n, 5*M))
    for k in range(M):
        # a consistent ledger: E0 - Estop - Q + bias = 0
        tot = (y0-ystop[:, k])
        snap[:, 5*k+1:5*k+4] = Q[:, k]/Q[:, k].sum(1, keepdims=True)*tot[:, None]
    out = dict(status=status, step=step, ystop=ystop, side=rng.integers(-1, 4, size=(n, M)),
               snap64=snap, base64=np.zeros((n, 5)), v=np.tile([0., 0., 1.], (n, 1)), jumps=np.ones(n, int),
               steps_run=1000)
    out["base64"][:, 1] = y0-1.
    lam = rng.uniform(0, 1, n)
    B = dict(cell=np.zeros(n, int), U0=U0, pocket=rng.random(n) < .01, shell=rng.integers(0, 4, n), lam=lam,
             tstar=np.full(n, .006), over=0)
    s = m.summarise(B, out, 1024)
    for name, c in s["masks"].items():
        assert sum(c["lost"])+sum(c["hand"])+sum(c["unres"]) == n
        if name not in ("pockets",):
            assert abs(sum(c["L"])) < 1e-6*n
    assert sum(s["masks"]["black_C"]["prompt"]) == 7
    assert sum(s["masks"]["pockets"]["unres"]) == 5


def test_unit_identity_marker_splits_physics_from_gates():
    src = m.HERE.read_text(encoding="utf-8")
    assert src.count(m.GATES_MARK) == 1
    head = src.split(m.GATES_MARK)[0]
    assert "def band_step" in head and "def summarise" in head and "def pilot_gates" not in head
