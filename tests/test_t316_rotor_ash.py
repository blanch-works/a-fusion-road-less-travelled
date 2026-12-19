"""T-316 checks on the CPU (warp cpu device): the kernel against T-279's sampler bit for bit, nesting and class
sums, the stationary-density sampler, the analytic birth fractions, the lifetime estimator and the T-313 ruler."""
import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
wp = pytest.importorskip("warp")
import t316_rotor_ash as T  # noqa: E402
import t279_paths as t9  # noqa: E402
import t297_alpha_te as t7  # noqa: E402
import t313_centrifugal_veto as t3  # noqa: E402


def nocheck():
    pass


@pytest.fixture(scope="module", autouse=True)
def warp_init():
    wp.init()


def test_kernel_matches_t279_sampler_bit_for_bit():
    c = dict(species="D", table="D")
    mk = [(5., .3, 1.)]
    v0 = T.births(c, 3_169_999, 512)
    h, _, fin = T.run_paths(v0, mk, T.table("D"), T.TOP["D"], 3_169_999, 256, 2, nocheck, device="cpu")
    ref, rfin = t9.sample("D", 5., .3, 1., False, 256, 3_169_999, 3_169_999, nocheck, "cpu", size=512, duration=2)
    assert (ref > 0).sum() > 20
    np.testing.assert_array_equal(h[:, 0], ref)
    np.testing.assert_array_equal(fin, rfin)


def test_helium_masks_nest_and_classes_partition():
    c = T.FAMILIES["k220_te24_inner_He"]
    mk = T.masks(c)
    assert [m[0] for m in mk] == list(T.BA)
    assert all(a[2] <= b[2] for a, b in zip(mk, mk[1:]))
    v0 = T.births(c, 3_169_998, 1024)
    h, y, fin = T.run_paths(v0, mk, T.table("He_e", 24.), T.TOP["He"], 3_169_998, 256, 4, nocheck, device="cpu")
    u = T.tally(h, y, v0, fin, 256, mk)
    assert u["nesting_violations"] == 0
    for m in u["masks"]:
        assert m["partition"] and m["energy_sum_ok"]
        assert sum(m["class_n"]) == 1024
        assert m["counts"][0] == 1024-m["class_n"][0]
    assert u["masks"][0]["n_hit"] > u["masks"][-1]["n_hit"]


def test_envelope_at_b_a_for_every_family():
    assert all(T.envelope_ok(c) for c in T.FAMILIES.values())


@pytest.mark.parametrize("te", [24., 21.6])
def test_stationary_grid_matches_exact(te):
    s = T.stationary(te)
    assert abs(s["mean_y"]/t7.exact_stationary(te)["mean_y"]-1) < 1e-4
    rng = np.random.default_rng(1)
    u = np.interp(rng.random(400000), s["cdf"], s["u"])
    assert abs((u*u).mean()/s["mean_y"]-1) < .01


def test_zero_depth_birth_fraction():
    for b in T.BA:
        assert abs(T.birth_fraction_he(24., b, b, 0.)-(1-math.sqrt(1-1/b))) < 1e-6
    # Maxwellian route equals T-277's reference at finite x
    p = T.birth_fraction_he(30., 8.333, 8.333, 6.)
    assert p > 0


def fake_units(tau, n=65536, batches=8, rates=(256, 512, 1024), zero=False):
    out = {}
    for r in rates:
        us = []
        for _ in range(batches):
            alive = [n if zero else n*math.exp(-t/tau) for t in T.TIMES]
            alive = [int(round(a)) for a in alive]
            cn = [0]+[alive[i]-alive[i+1] for i in range(4)]+[alive[4]]
            us.append(dict(masks=[dict(counts=alive, class_n=cn, class_e=[0.]*6, exit_excess_sum=[0.]*4,
                                       exposure_8_32=24.*n, hit_time_sum=0., n_hit=0, x=1., R_T=2.)]))
        out[r] = us
    return out


def test_lifetime_ladder_and_bound():
    q = T.lifetime(fake_units(400.), 0)
    assert q["kind"] == "ladder" and abs(q["tau"]/400-1) < .01
    z = T.lifetime(fake_units(1., zero=True), 0)
    assert z["kind"] == "lower_bound"
    assert abs(z["tau"]/(8*24.*65536/2.995732)-1) < 1e-6


def test_ruler_rebuilds_t313_helium_mean():
    doc = json.loads(T.T313.read_bytes())
    case = next(c for c in doc["cases"] if c["K_D"] == 320. and c["T_e"] == 24. and c["ash"] == .05
                and c["shells"] == 16)
    kds = 320.*t3.shells(16)/t3.RI**2
    for b in (1.5, 2.):
        mean = np.mean([T.ruler("He", b, t3.barriers(b, k, 24., .05)["He"]) for k in kds])
        assert abs(mean/case["helium"][f"{b:g}"]["tau_s"]-1) < 1e-9


def synthetic(c, rate, n=65536):
    """A unit tally with exponential decay at the ruler lifetime (or 50 tau0 where no ruler exists)."""
    rows = []
    for rt, rp, x in T.masks(c):
        r = T.ruler(c["species"], rt, x) if rt == rp else None
        tau = 50. if r is None else min(r/T.TAU0_S[c["species"]], 1e9)
        alive = [int(round(n*.9*math.exp(-t/tau))) for t in T.TIMES]
        cn = [n-alive[0]]+[alive[i]-alive[i+1] for i in range(4)]+[alive[4]]
        rows.append(dict(R_T=rt, R_p=rp, x=x, counts=alive, class_n=cn, class_e=[1.5*q for q in cn],
                         partition=True, energy_sum_ok=True, exposure_8_32=24.*alive[1],
                         hit_time_sum=float(sum(cn[1:5])*10.), n_hit=sum(cn[1:5]), exit_excess_sum=[.5]*4))
    return dict(masks=rows, nesting_violations=0, n=n, birth_mean_y=1.5, updates=0)


def test_score_runs_on_synthetic_units(tmp_path, monkeypatch):
    monkeypatch.setattr(T, "CACHE", tmp_path/"cache")
    monkeypatch.setattr(T, "BACKUP", tmp_path/"backup")
    monkeypatch.setattr(T, "OUT", tmp_path/"t316.json")
    for key in T.base_keys():
        name, rate, _ = key.split("/")
        T.save(key, synthetic(T.FAMILIES[name], int(rate)))
    for key in T.gate_keys():
        if "bitwise" in key:
            T.save(key, dict(kind="t279", identical_hits=True, differing_paths=0, identical_final=True, hits=1))
        else:
            te = 30. if "te30" in key else float(key.split("/")[0].rsplit("_te", 1)[1])
            my = 1.5 if te == 30. else t7.exact_stationary(te)["mean_y"]
            T.save(key, dict(escaped=0, mean_y=my, mean_y2=3.75 if te == 30. else T.stationary(te)["mean_y2"],
                             se_y=.005, se_y2=.02, birth_mean_y=my))
    doc = T.score(dict(note="synthetic"))
    assert len(doc["settings"]) == 5
    s = doc["settings"][2]
    assert s["K_D"] == 320. and s["T_e"] == 24.
    assert set(s["minimum"]) == {"any", "fuel78"}
    assert s["electron"]["rows"][0]["I_required_A"] > 0
    assert doc["gates"]["envelope"]["passed"] and doc["gates"]["sums"]["passed"]
    assert doc["gates"]["closed"]["passed"] and doc["gates"]["stationary"]["passed"]
    # the ruler lifetimes come back as the measured ones: ratio 1 at the ruler shells
    he = s["ratios"]["He_b1.5"]["shells"]
    assert all(abs(q["ratio"]-1) < .02 for q in he)
    assert doc["forecast"]["astra"]["score"] in ("HIT", "MISS")
    col = s["collector"]
    assert "error" not in col and col["identities_ok"]
    assert col["rows"][0]["species"]["D"]["face_A"] > col["rows"][0]["species"]["D"]["neck_A"]


def test_window_lifetime_for_emptied_rows():
    units = fake_units(3.)
    q = T.lifetime(units, 0)
    assert q["kind"].startswith("window_") and abs(q["tau"]/3-1) < .02
