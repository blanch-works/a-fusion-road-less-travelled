"""T-314 CPU tests: patched kernel source, shim and constants, band and response-peak helpers, bins and streams,
trims, and the rate estimator on synthetic diffusion."""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

SCRIPTS = Path(__file__).resolve().parents[1]/"scripts"
sys.path.insert(0, str(SCRIPTS))
import t314_return_transport as t14  # noqa: E402

BAND = (.2340, .2500)


def test_patched_source_old_mode_changes_only_the_wall_block():
    import t309_resonance as t9  # noqa: F401
    src0 = (SCRIPTS/"t293_orbits.py").read_text(encoding="utf-8")
    old = t14.patched_source("old", "linear")
    assert old.count("LOCAL_WALL = wp.constant(0)") == 1
    assert old.count("block_dim=BLOCK_DIM") == 2
    back = old.replace(t14._WALLEV_NEW, t14._WALLEV_OLD)
    for o, n in zip(t14._LAUNCH_OLD, t14._LAUNCH_NEW):
        back = back.replace(n, o)
    back = back.replace("LOCAL_WALL = wp.constant(0)\n", "").replace(f"WGAP = wp.constant(wp.float64({t14.WGAP!r}))\n", "")
    back = back.replace(f"BLOCK_DIM = {t14.BLOCK_DIM}\n", "")
    assert back == src0


@pytest.mark.parametrize("shape", ["linear", "r4"])
def test_patched_source_new_mode(shape):
    src = t14.patched_source("new", shape, BAND)
    assert "import t314_g2shim as g2" in src
    assert "LOCAL_WALL = wp.constant(1)" in src
    assert f"WALL = {t14.A!r}" in src
    assert ("PHI_HOST" in src) == (shape == "r4")


def test_new_module_constants_and_species():
    mod = t14.kernel_module("new", "linear", BAND)
    assert mod.g2.BL == 3.0 and mod.g2.geometry is t14.g12.geometry
    assert mod.WALL == t14.A
    assert mod.N_PK == pytest.approx(5.9388550430364705e19, rel=1e-15)
    assert (mod.LAM_LO, mod.LAM_HI) == BAND
    assert sum(mod.ALLOC.values()) == 1024
    edges = [s[1:] for s in mod.STRATA]
    assert edges[1] == (BAND[0]-.031, BAND[0]) and edges[3] == (BAND[1], BAND[1]+.031)
    D = mod.species("D")
    assert D["rho_L"] == pytest.approx(D["v"]/(D["qm"]*3.0), rel=1e-14)
    for sp in ("D", "T"):
        assert t14.nu_of_u(sp, 1.) == pytest.approx(mod.species(sp)["nu_pk"], rel=1e-4)
    old = t14.kernel_module("old")
    assert old.g2.BL == 5.0 and old.WALL == 1.0 and old.N_PK == 2.44e20


def test_pool_and_strata_on_new_circuit():
    mod = t14.kernel_module("new", "linear", BAND)
    P = mod.pool("D", t14.A, 3000, 1234)
    assert P.shape == (3000, 5)
    assert np.all((P[:, 0] >= 0) & (P[:, 0] < t14.g12.TOTAL))
    assert np.all(np.hypot(P[:, 1], P[:, 2]) <= t14.A)
    probs, S, labels = mod.stratify(P, dict(mod.ALLOC), 99)
    assert len(S) == 1024 and abs(sum(probs.values())-1) < 1e-12


def test_band_edges_coarse():
    b = t14.band_edges(nr=2, nth=4, ds=.5)
    assert .2 < b["lam_lo"] < b["lam_hi"] < .26
    assert b["connector1"]["beta_max_axis"] == pytest.approx(4., rel=2e-3)


def test_response_peak_window():
    pk = t14.response_peak()
    assert 40 <= abs(pk["E_kVm"]) <= 120 and pk["abs_R"] > 0
    assert set(pk["by_sign"]) == {"+", "-"}
    assert pk["abs_R"] == max(v["abs_R"] for v in pk["by_sign"].values())


def test_bins_partition_and_streams():
    import t309_resonance as t9
    q, eT = t9.energies(1024, 5)
    for sp in ("D", "T"):
        bins = t14.bins_for(sp, q, eT, t14.L_PROD)
        assert len(bins) == 18
        allk = np.sort(np.concatenate([b["starts"] for b in bins]))
        assert np.array_equal(allk, np.arange(1024))
        assert all(b["dt_m"] == .10 and b["fine_m"] == .05 for b in bins)
    import t293_orbits as m
    lo, hi = 1e18, 0
    for c in t14.case_list(-40.)+[dict(case=t14.CASE0+7)]:
        for spi0 in (0, 4):
            for bi in range(18):
                s = m.stream_of(c["case"], spi0+bi//10, bi % 10)
                lo, hi = min(lo, s), max(hi, s)
    assert 2935000 <= lo and hi <= 2935999


def test_trims():
    cs = t14.case_list(40.)
    c0, e0 = t14.plan_variant(0, cs)
    assert e0 == 2e-2 and [c["t_end"] for c in c0 if c["name"] == "Epk"] == [2e-2]
    c1, _ = t14.plan_variant(1, cs)
    assert [c["t_end"] for c in c1 if c["name"] == "Epk"] == [5e-3]
    c2, _ = t14.plan_variant(2, cs)
    assert not any(c["name"] in ("Ep10", "Em10") for c in c2)
    _, e3 = t14.plan_variant(3, cs)
    assert e3 == 5e-3
    names = {c["name"]: c["field"] for c in cs}
    assert names["Epk"] == 4e4 and names["Epk_ctrl"] == -4e4


def test_rate_block_recovers_synthetic_diffusion():
    import t306_efield as t6
    import t293_orbits as m
    rng = np.random.default_rng(7)
    labels = np.array(sum(([nm]*t14.ALLOC[nm] for nm, _, _ in m.STRATA), [])+["control"]*t14.ALLOC["control"])
    probs = {nm: p for nm, p in zip([s[0] for s in m.STRATA], (.3, .1, .05, .15, .4))}
    lab, w, grp = t6.weights(labels, probs)
    n = len(lab)
    snaps = list(t6.snaps_for("D", 2e-2))
    Dtrue = .04
    r0 = np.full(n, .8)
    steps = rng.normal(0, 1, (n, len(snaps)))*np.sqrt(2*Dtrue*np.diff(np.r_[0., snaps]))
    R = r0[:, None]+np.cumsum(steps, 1)
    eTp = np.ones(n)
    rb = t14.rate_block(R, r0, snaps, 1e-2, 2e-2, w, grp, w > 0, lab, eTp)
    assert abs(rb["D"]-Dtrue) < 5*rb["se"]
    assert rb["D_heat"] == pytest.approx(rb["D"], rel=1e-12)
    assert sum(rb["share"].values()) == pytest.approx(1., abs=1e-9)
    assert rb["tail"]["ess"] > 100


def test_scorer_window_and_x_window():
    import t314_score as sc
    u = dict(rates={"0-5ms": dict(D=1.), "10-20ms": dict(D=2.)})
    assert sc.window(u)[0] == "10-20ms"
    assert sc.window(dict(rates={"0-5ms": dict(D=1.)}))[0] == "0-5ms"
    R = np.array([[1., 2., 4.]])
    x = sc.x_window(R, np.array([0.]), [1e-2, 1.5e-2, 2e-2], 1e-2, 2e-2)
    assert x[0] == pytest.approx(9/(2*1e-2))


def test_merged_module_builds_on_the_new_circuit():
    mod = t14.kernel_module("new", "linear", BAND, merged=True)
    assert mod.WALL == t14.A and mod.g2.BL == 3.0
    assert "pjmax" in (t14.CACHE/"t314_kernel_new_linear_pp.py").read_text(encoding="utf-8")
    assert t14.kernel_module("new", "r4", BAND, merged=True) is not mod


def test_keep_pm10():
    cs = t14.case_list(40.)
    c3, e3 = t14.plan_variant(3, cs, keep_pm10=True)
    assert {"Ep10", "Em10"} <= {c["name"] for c in c3} and e3 == 5e-3
