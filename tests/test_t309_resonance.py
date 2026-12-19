"""T-309 driver: streams, potential profiles, kernel patch anchors, collision rate, Maxwellian bins, cut order."""
import importlib
import math
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def t():
    sys.path.insert(0, str(ROOT/"scripts"))
    return importlib.import_module("t309_resonance")


def test_streams_disjoint(t):
    lo, hi = t.stream_range()
    assert (lo, hi) == (2933000, 2933999)
    t6 = t.t6
    assert hi < t6.stream_range()[0] or lo > t6.stream_range()[1]
    assert not (t.SEED0 <= t6.SEED0+99 and t6.SEED0 <= t.SEED0+99)


@pytest.mark.parametrize("shape", ["linear", "log", "r4"])
def test_profiles_c1_and_field(t, shape):
    a, E = .504, 6e4
    r = np.linspace(.02, 1.3, 400)*a
    h = 1e-6
    num = -(t.phi_host(shape, r+h, E, a)-t.phi_host(shape, r-h, E, a))/(2*h)
    inside = r < a-2*h
    assert np.allclose(num[inside], t.er_host(shape, r[inside], E, a), rtol=1e-6, atol=1e-3)
    out = r > a+2*h
    assert np.allclose(num[out], t.er_host(shape, a, E, a), rtol=1e-6)
    assert abs(t.phi_host(shape, a*(1+1e-12), E, a)-t.phi_host(shape, a, E, a)) < 1e-3
    assert np.all(t.er_host(shape, r[inside], E, a) > 0)       # outward, as the +60 kV/m linear case


def test_log_profile_matches_inner_mean_field(t):
    a = .504
    for E in (3e4, 6e4, 9e4):
        lin = (t.phi_host("linear", 0., E, a)-t.phi_host("linear", a/2, E, a))/(a/2)
        log = (t.phi_host("log", 0., E, a)-t.phi_host("log", a/2, E, a))/(a/2)
        assert abs(log/lin-1) < 1e-12
        assert abs(t.phi_host("r4", a, E, a)-t.phi_host("linear", a, E, a)) < 1e-9


def test_patch_anchors_unique(t):
    for shape in ("log", "r4"):
        src = t.patched_source(shape)
        assert "PHI_HOST(r, E, a)" in src
        assert src.count("dp1 = g*X1") == 1
        orig = (ROOT/"scripts/t293_orbits.py").read_text(encoding="utf-8")
        removed = set(orig.splitlines())-set(src.splitlines())
        assert len(removed) <= 9


def test_collision_rate_and_bins(t):
    for sp in ("D", "T"):
        assert abs(t.nu_of_u(sp, 1.)/t.m.species(sp)["nu_pk"]-1) < 1e-6
        assert t.nu_of_u(sp, .5) > t.nu_of_u(sp, 1.) > t.nu_of_u(sp, 2.)
        q, eT = t.energies(2048, 1)
        assert abs(eT.mean()-1.5) < .05
        bins = t.bins_for(sp, q, eT)
        allk = np.concatenate([b["starts"] for b in bins])
        assert sorted(allk.tolist()) == list(range(2048))
        assert max(b["dt_m"] for b in bins) <= t.L_MAX+1e-12
        assert all(b["dt_m"] == t.L0 for b in bins if b["u"] <= t.X_STEP)


def test_cut_order(t):
    q, eT = t.energies(2048, 2)
    pools = {sp: dict(q=q, eT=eT) for sp in ("D", "T")}
    lat, r = 6e-4, 1.6e7
    full = t.choose(pools, lat, r, 1e9)
    assert full[:2] == ((3e4, 6e4, 9e4), ("log", "r4")) and full[3]
    est_full = full[2]
    cut1 = t.choose(pools, lat, r, est_full*.99)
    assert cut1[:2] == ((3e4, 6e4), ("log", "r4"))
    cut2 = t.choose(pools, lat, r, cut1[2]*.99)
    assert cut2[:2] == ((3e4, 6e4), ("log",))
    assert not t.choose(pools, lat, r, cut2[2]*.99)[3]
