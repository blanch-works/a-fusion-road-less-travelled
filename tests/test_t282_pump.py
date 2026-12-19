import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))

import t282_pump as tp  # noqa: E402
import t282_sampler as smp  # noqa: E402

door = tp.door


def small(kv="157.5", sp="D", isp=0, f=.0271, tau=.01, seed=12345, nA=1500, nB=150):
    case = tp.case_for(kv)
    l = tp.L_B-door.LB_EXTRA
    rng = np.random.default_rng(seed)
    pd = door.fuel_population(sp, door.E_BB, l, 0.0, "sin2", nA, nB, rng,
                              wid_fn=door.strip_fn_D(sp, door.E_BB, l, 0.0, "sin2", f, 1.0, case=case), case=case)
    ions = door._ions_D(sp, pd, door.E_BB, l, "sin2", 0.0, 0.5*door.scat_coef(sp, f, 1.0, case=case), True,
                        case=case)
    return case, pd, ions, rng


def test_sampler_bit_for_bit():
    for kv, sp in (("113", "D"), ("180", "T")):
        case, pd, ions, rng = small(kv, sp)
        a = door.simulate_coll(ions, rng, taus=(.01,), t_max=.05, case=case)
        case, pd, ions, rng = small(kv, sp)
        b = smp.simulate_coll_x(ions, rng, taus=(.01,), t_max=.05, case=case)
        for k in ("P", "lost", "ret", "circ", "Nb", "trapped_ever"):
            assert np.array_equal(a[k], b[k]), k
        assert a["iterations"] == b["iterations"] and a["diag"] == b["diag"]
        assert b["trapped_ever"].sum() > 10


def test_extra_accumulators_close_per_ion():
    case, pd, ions, rng = small("157.5", "T", f=.03)
    o = smp.simulate_coll_x(ions, rng, taus=(.01,), t_max=.05, case=case)
    tr = o["trapped_ever"]
    ends = o["P"][:, 0]+o["lost_tr"][:, 0]+o["ret_tr"][:, 0]+o["circ"][:, 0]
    assert np.allclose(ends[tr], 1., atol=1e-12)
    assert np.all(o["lost_tr"][~tr] == 0) and np.all(o["ret_tr"][~tr] == 0) and np.all(o["P"][~tr] == 0)
    assert np.all(o["lost_tr"] <= o["lost"]+1e-15) and np.all(o["ret_tr"] <= o["ret"]+1e-15)
    P = o["P"][:, 0]
    m = P > 0
    tmean = o["tP"][m, 0]/P[m]
    assert np.all(tmean > 0) and np.all(tmean < .05)
    assert np.all(o["nbP"][m, 0]/P[m] >= 1-1e-12)


def test_mean_time_limits():
    assert math.isclose(smp._mean_time(np.array(1e-8), .01), .5e-8, rel_tol=1e-6)
    assert math.isclose(smp._mean_time(np.array(10.), .01), .01, rel_tol=1e-9)


def test_pooled_estimate_matches_door_reduce():
    case, pd, ions, rng = small("113", "D")
    o = smp.simulate_coll_x(ions, rng, taus=(.01,), t_max=.05, case=case)
    _, rows = door.fuel_reduce_D("D", o, np.ones(pd["W"].size, bool), pd, taus=(.01,), case=case)
    s = tp.sums(tp.per_ion(o, pd, case), pd)
    assert math.isclose(tp.estimate([s], "P"), rows[0]["P_pumped"], rel_tol=1e-12)
    assert math.isclose(tp.estimate([s], "lost"), rows[0]["P_lost_plug"], rel_tol=1e-12)
    bands = sum(tp.estimate([s], f"P_E{k}") for k in range(len(tp.EBANDS)))
    assert math.isclose(bands, rows[0]["P_pumped"], rel_tol=1e-12)
    ybands = sum(tp.estimate([s], f"P_Y{k}") for k in range(len(tp.YBANDS)))
    assert math.isclose(ybands, rows[0]["P_pumped"], rel_tol=1e-12)


def test_pass_split_reproduces_door():
    for kv in tp.VOLTS:
        case = tp.case_for(kv)
        for s in tp.SPECIES:
            r = tp.pass_split(s, case)
            assert math.isclose(r["t_pass_s"], door.t_pass_mean(s, door.E_BB, tp.L_B, case=case), rel_tol=1e-12)
            assert 0 < r["over_fraction"] < 1 and r["t_reflected_s"] > r["t_over_s"]


def test_jackknife_of_mean_is_standard_error():
    x = np.random.default_rng(1).normal(size=20)
    val, se = tp.jackknife(lambda d: float(np.delete(x, d).mean()) if d is not None else float(x.mean()), 20)
    assert math.isclose(se, x.std(ddof=1)/math.sqrt(20), rel_tol=1e-12)


def fake_group(P, sA=.05):
    S = {"P": P}
    return {s: dict(strata=[dict(sw=1., S=S), dict(sw=1., S={"P": 0.})], sA=1., sB=0.) for s in tp.SPECIES}


def test_fixed_point_is_iterate_E_map():
    v = tp.Voltage("157.5", .01, [(.025, [fake_group(1.2e-4)]), (.03, [fake_group(1.2e-4*(1.2)**.5)])])
    r = v.solve()
    P = {s: r[f"P_{s}"] for s in tp.SPECIES}
    assert math.isclose(v.implied(P), r["f"], rel_tol=1e-12)
    assert math.isclose(r["beta_D"], .5, rel_tol=1e-12)
    assert math.isclose(P["D"], 1.2e-4*(r["f"]/.025)**.5, rel_tol=1e-12)
    # the map: f_trapped = f_pass tau P / t_pass, as door.iterate_E
    ftr = {s: v.fp[s]*.01*P[s]/v.tp[s] for s in tp.SPECIES}
    assert math.isclose(door.f_scat_of({s: v.fp[s]+ftr[s] for s in tp.SPECIES}, case=v.case), r["f"],
                        rel_tol=1e-12)


def test_group_zero_is_t249_seed():
    assert all(door.E_SEED+100*i+tp.GSTEP*0 == door.E_SEED+100*i for i in range(2))
    assert len({door.E_SEED+100*i+tp.GSTEP*g for i in range(2) for g in range(64)}) == 128


def test_batch_ratio_formula():
    rng = np.random.default_rng(3)
    x1 = rng.gamma(2., 1., 50)
    x2 = 1.1*x1+rng.normal(0, .1, 50)
    b = tp.batch_ratio(x1, x2)
    r = x2.mean()/x1.mean()
    assert math.isclose(b["value"], r, rel_tol=1e-14)
    assert math.isclose(b["se"], np.std(x2-r*x1, ddof=1)/(math.sqrt(50)*x1.mean()), rel_tol=1e-14)


def test_chunk_keys_cover_groups():
    pts = tp.points()
    ks = tp.keys()
    for k, p in pts.items():
        assert sum(1 for x in ks if x.startswith(k+"/c")) * tp.CHUNK == p["G"]
