"""T-276 alpha primitives, masks and a small kernel run. GPU slot only; no campaign records."""
from pathlib import Path
import copy
import json
import math
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def al():
    import os
    import sys
    import tempfile
    os.environ["OPENTRAP_HOME"] = tempfile.mkdtemp()
    sys.path.insert(0, str(ROOT/"scripts"))
    import t276_alpha
    return t276_alpha


def test_triples_two_routes(al):
    for u in (0., 1e-5, .01, .3, 1., math.sqrt(1.5), 3., math.sqrt(al.E_MONO/al.T_KEV), 19.9):
        assert np.allclose(al.triples(u)[:, 0, :], al.triples_quad(u), rtol=1e-11, atol=0)


def test_series_switch_continuous(al):
    for _, mass, _ in al.BATHS:
        zc = math.sqrt(al.SMALL_Z*al.M_ALPHA/mass)
        if zc < al.ULIM:
            lo, hi = al.triples(zc*(1-1e-12))[:, 0], al.triples(zc*(1+1e-12))[:, 0]
            assert np.allclose(lo, hi, rtol=1e-10)


def test_orientation_and_clock(al):
    A, C, B = al.aggregate(math.sqrt(al.E_MONO/al.T_KEV))[0]
    assert C == pytest.approx(.0100, abs=5e-4) and B == pytest.approx(.100, abs=5e-3)
    assert A == pytest.approx(.0108, abs=5e-4)
    assert al.tau_star() == pytest.approx(.0287, rel=2e-3)
    s = al.stix()
    assert s["t_s"] == pytest.approx(3.26, rel=3e-3) and s["E_c_keV"] == pytest.approx(985, rel=3e-3)


def test_prompt_probability(al):
    y = al.E_MONO/al.T_KEV
    assert al.prompt_probability(y, al.CHI, 5., 5.) == pytest.approx(.098423, abs=5e-7)
    assert al.prompt_probability(y, al.CHI, 5., .3) == pytest.approx(.105573, abs=5e-7)
    U, _, _ = al.mono(al.stream_of("open", 999), 400000, al.E_MONO)
    lost = al.lost_host(U).mean(0)
    for m, mk in enumerate(al.MASKS):
        p = al.prompt_probability(y, mk["chi"], mk["rt"], mk["rp"])
        assert abs(lost[m]-p) < 4*math.sqrt(p*(1-p)/len(U))+1/len(U)


def test_masks_nest(al):
    r = np.random.default_rng(1)
    V = r.normal(size=(100000, 3))*4
    L = al.lost_host(V)
    for m, mk in enumerate(al.MASKS):
        if mk["parent"] >= 0:
            assert not np.any(L[:, m] & ~L[:, mk["parent"]])
    assert np.array_equal(al.classify_gpu(V.astype(np.float32).astype(float)).mean(0) > 0, L.mean(0) > 0)


def test_F_sum_and_quadrature(al):
    ys = np.array([.02, .9, 1.5, 7.53, 50., 117.3, 300.])
    Ft = al.F(ys)
    assert np.max(np.abs(Ft.sum(0)-ys)) < 1e-9
    for y, col in zip(ys[[1, 4, 5]], Ft.T[[1, 4, 5]]):
        assert np.max(np.abs(al.F_quad(y)-col)) < 1e-6


def test_small_open_run(al):
    n = 8192
    stream = al.stream_of("open", 998)
    U0, y0, _ = al.mono(stream, n, al.E_MONO)
    prompt = al.lost_host(U0)
    out = al.run_paths(U0, prompt.astype(np.int32), stream, 1024, al.HORIZON, lambda: None)
    assert (out["status"] != 0).all()
    v = al.summarise(U0, y0, al.T_KEV*y0, prompt, out, 1024, al.MASKS)
    assert v["nesting_violations"] == 0 and v["unresolved"] == 0
    s = v["masks"]["b"]["sums"]
    assert sum(s["n_prompt"])+sum(s["n_late"])+sum(s["n_H"]) == n
    heat = sum(s["Qe"])+sum(s["QD"])+sum(s["QT"])
    assert heat == pytest.approx(sum(s["E0"])-sum(s["Ex"])-45.*sum(s["n_H"]), rel=1e-9)
    assert v["masks"]["b"]["min_plug_residual"] >= -1e-4 and v["masks"]["a"]["min_plug_residual"] >= -1e-4
    fg = 1-sum(s["Ex"])/sum(s["E0"])
    assert .6 < fg < .95


def test_antithetic_kick(al):
    n = 4096
    U = np.tile(np.array([3., -2., 9.], np.float32), (n, 1))
    outs = [al.run_paths(U, np.zeros((n, 1), np.int32), al.stream_of("kick", 999), 512, 0, lambda: None,
                         masks=al.ONE, escape=False, handoff=False, heat=False, sign=s, steps=1)["v"]
            for s in (1., -1.)]
    u = float(np.linalg.norm(U[0].astype(float)))
    A = al.aggregate(u)[0, 0]
    assert np.max(np.abs(.5*(outs[0]+outs[1])-(1-A/512)*U[0].astype(float))) < 5e-6*u


def test_score_ladder_rule(al):
    import t276_score as sc
    rng = np.random.default_rng(5)
    units = {}
    for b in range(4):
        for r, f in zip(al.RATES, (.800, .797, .7955)):
            n = np.full(al.GROUPS, 8192.)
            e0 = n*3520.
            ex = e0*(1-f)*(1+rng.normal(0, 1e-4, al.GROUPS))
            sums = dict(n=n, E0=e0, Ex=ex, n_H=.6*n)
            units[f"mono3520/{r}/{b}"] = dict(values=dict(source="mono3520", rate=r, batch=b,
                                                          masks=dict(b=dict(sums={k: v.tolist() for k, v in sums.items()}))))
    pool = sc.Pool(units)
    assert pool.G == 32
    lad = sc.ladder(pool, sc.q_fg, "b")
    f1, f2, f3 = (lad["levels"][r] for r in al.RATES)
    assert lad["values"]["R23"] == pytest.approx(f3+(f3-f2)/(math.sqrt(2)-1))
    assert lad["values"]["R12"] == pytest.approx(f2+(f2-f1)/(math.sqrt(2)-1))
    # |f3 - f2| = 0.0015 gives a finest allowance of about 0.0036 + 2.04 SE: finest is picked.
    assert lad["pick"] == "finest" and lad["allowance"] < .005
    assert sc.q_ph(pool.getter(), "mono3520", 1024, "b") == pytest.approx(.6)


@pytest.mark.parametrize("rate", [256, 1024])
def test_hits_invariant_to_launch_chunk(al, monkeypatch, rate):
    # Same births and streams, launches of 128 and 127 steps: every hit record must agree bit for bit.
    n = 8192
    stream = al.stream_of("open", 997)
    U0, _, _ = al.mono(stream, n, al.E_MONO)
    prompt = al.lost_host(U0).astype(np.int32)
    runs = []
    for block in (128, 127):
        monkeypatch.setattr(al, "BLOCK", block)
        runs.append(al.run_paths(U0, prompt, stream, rate, al.HORIZON, lambda: None))
    a, b = runs
    assert (a["status"] != 0).all() and (a["status"] == 2).any() and (a["status"] == 1).any()
    for k in ("status", "step", "ystop", "resid", "fatal", "umax"):
        assert np.array_equal(a[k], b[k]), k


def _release_doc():
    return dict(gates=dict(passed=True, checks=dict(rng=True, masks=True, slowing=True)),
                unit_checks=dict(passed=True), prompt_passed=True, thermal_passed=True,
                budget=dict(rows={}, checks=dict(passed=True)),
                masks=dict(b=dict(ladder=dict(f_g=dict(pick="finest"))),
                           a=dict(ladder=dict(f_g=dict(pick="finest")), minus_b=dict(P_H=dict(pick="unresolved")))),
                forecast=dict(item=dict(hit=True)))


@pytest.mark.parametrize("bad", ["gate", "units", "prompt", "thermal", "budget", "no_budget"])
def test_scorer_refuses_failed_final_check(al, tmp_path, bad):
    import t276_score as sc
    out = tmp_path/"t276_alpha.json"
    sc.write_result(_release_doc(), paths=[out])
    before = out.read_bytes()
    rel = json.loads(before)["release"]
    assert rel == dict(passed=True, unresolved_picks=["a/minus_b/P_H"])
    doc = copy.deepcopy(_release_doc())
    if bad == "gate":
        doc["gates"]["checks"]["masks"] = False
    elif bad == "units":
        doc["unit_checks"]["passed"] = False
    elif bad == "prompt":
        doc["prompt_passed"] = False
    elif bad == "thermal":
        doc["thermal_passed"] = False
    elif bad == "budget":
        doc["budget"]["checks"]["passed"] = False
    else:
        doc["budget"] = None
    doc["forecast"]["item"]["hit"] = False
    with pytest.raises(ValueError, match="failed final checks"):
        sc.write_result(doc, paths=[out])
    assert out.read_bytes() == before
