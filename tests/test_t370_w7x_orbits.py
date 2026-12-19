"""CPU tests for the T-370 stage B host pieces (the device kernels are gated by the controls and references)."""
import sys
from math import pi
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t370_w7x_orbits as wo  # noqa: E402


def test_alpha_constants():
    assert abs(wo.V0/1.2995e7-1) < 1e-3
    assert abs(wo.RHO0-wo.MA*wo.V0/(2*wo.QE)) < 1e-15 and 0.26 < wo.RHO0 < 0.28


def test_births_are_paired_stratified_and_on_the_shells():
    st = wo.stage_a()
    L, kB, a = wo.scaling(st)
    X, xi, shell, pair = wo.births(st, 64, 5, L)
    assert len(X) == 128 and (shell == 0).sum() == 64
    assert np.all(xi[0::2] == -xi[1::2]) and np.all(xi[0::2] > 0) and np.all(xi[0::2] < 1)
    assert np.all(X[0::2] == X[1::2]) and np.all(pair[0::2] == pair[1::2])
    # one |xi| per stratum on each shell
    for q in range(2):
        x = np.sort(xi[0::2][shell[0::2] == q])
        assert np.all(np.floor(x*32) == np.arange(32))


def test_clopper_zero_events():
    lo, hi = wo.clopper(0, 2048)
    assert lo == 0 and abs(hi-(1-0.025**(1/2048))) < 1e-9
    lo, hi = wo.clopper(100, 1000)
    assert lo < .1 < hi


def test_full_orbit_start_has_unit_speed_pitch_and_guiding_centre():
    st = wo.stage_a()
    L, kB, a = wo.scaling(st)
    xs, ss = wo.scaled_coils(128, L, kB)
    X = np.array([[13.9*np.cos(.1), 13.9*np.sin(.1), 0.1]])
    rows = wo.fo_init(X, np.array([.3]), xs, ss, 4)
    f = wo.fa.Coils.__new__(wo.fa.Coils)
    f.x, f.s = np.ascontiguousarray(xs.T), np.ascontiguousarray(ss.T)
    for r in rows:
        x, v = r[:3], r[3:]
        assert abs(np.linalg.norm(v)-1) < 1e-12
        B = f(x[None])[0]
        back = x-wo.RHO0*np.cross(B, v)/np.dot(B, B)
        assert np.linalg.norm(back-X[0]) < 3e-3
    BX = f(X)[0]
    assert abs(np.dot(rows[0, 3:], BX/np.linalg.norm(BX))-.3) < 1e-12


def test_smooth_curve_on_a_circle():
    t = np.sort(np.random.default_rng(1).uniform(0, 2*pi, 300))
    P = np.stack([5+.3*np.cos(t), .3*np.sin(t)], 1)
    Q = wo.smooth_curve(P, 2000)
    assert np.abs(np.hypot(Q[:, 0]-5, Q[:, 1])-.3).max() < 1e-6


def test_paired_difference_interval_and_overlap():
    assert wo.paired_diff_ci(0, 0, 128) == (0.0, 0.0)
    lo, hi = wo.paired_diff_ci(3, 1, 128)
    assert lo < 0 < hi and abs(hi-lo) <= 8/128+1e-12
    lo, hi = wo.paired_diff_ci(12, 0, 128)               # one-sided discordance: zero excluded
    assert lo > 0
    A = np.array([1, 1, 0, 0, 1], bool)
    B = np.array([1, 0, 0, 1, 1], bool)
    assert abs(wo.jaccard(A, B)-0.5) < 1e-15 and wo.jaccard(~A & ~B & A, A & ~A) is None


def test_bounce_points_of_a_sampled_cosine():
    t = np.linspace(0, 10, 2001)
    b = wo.bounces(t, np.cos(t))
    assert np.allclose(b, [pi/2, 3*pi/2, 5*pi/2], atol=1e-5)
    v = np.cos(t)
    v[100] = np.nan
    assert len(wo.bounces(t, v)) == 3


def test_ensemble_selection_whole_pairs_span_xi():
    st = wo.stage_a()
    L, kB, a = wo.scaling(st)
    sel, X, xi, shell, pair, psi = wo.ens_select(st, L, 128)
    assert len(sel) == 128 and (shell[sel] == 0).sum() == 64
    assert np.all(pair[sel][0::2] == pair[sel][1::2]) and np.all(xi[sel][0::2] == -xi[sel][1::2])
    ax = np.abs(xi[sel])
    assert ax.min() < 0.02 and ax.max() > 0.98 and len(psi) == 128


def test_s_of_tolerates_missing_records():
    st = wo.stage_a()
    L, kB, a = wo.scaling(st)
    g5 = wo.Grid5.load()
    X, xi, lab = wo.ref_births(st, L)
    P = np.stack([X[:3], np.full((3, 3), np.nan)])
    s = wo.s_of(g5, P, L)
    assert s.shape == (2, 3) and np.isnan(s[1]).all() and np.all((s[0] > 0.2) & (s[0] < 0.55))
