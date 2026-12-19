"""T-279 loss-set algebra, coincident limit and sphere flag. GPU slot only; no campaign records."""
from pathlib import Path
import math
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
X0 = 113/30


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path/"home"))
    monkeypatch.syspath_prepend(str(ROOT/"scripts"))
    import t279_paths
    return t279_paths


def velocities(u2, k, signs=True):
    """(k, 0, +vz), (0, k, -vz) and both mirror images for each (u^2, k)."""
    out = []
    for a, b in zip(u2, k):
        vz = math.sqrt(a-b)
        for v in ((math.sqrt(b), 0., vz), (0., math.sqrt(b), -vz), (-math.sqrt(b), 0., -vz),
                  (0., -math.sqrt(b), vz)):
            out.append(v)
    return np.array(out)


# (u^2, k, separated R_T = 5, R_p = 0.3, coincident R = 5, sphere) at x = 113/30
CASES = [(8., 1., True, False, True),      # throat 8 >= 5, plug 8 >= 4.07; coincident needs 8.77
         (6., 1.3, False, False, True),    # fails the throat (6 < 6.5) but outside the sphere
         (7., 0., True, True, True),       # on axis over the barrier
         (3., 0., False, False, False),    # on axis under the barrier
         (100., 19., True, True, True),    # coincident needs 98.77
         (100., 21., False, False, True)]  # throat closed (100 < 105)


def test_mask_algebra(mod):
    rows = CASES
    u2, k = np.array([c[0] for c in rows]), np.array([c[1] for c in rows])
    v = velocities(u2, k)
    rep = lambda a: np.repeat(np.array(a), 4)
    sep, co, sph = rep([c[2] for c in rows]), rep([c[3] for c in rows]), rep([c[4] for c in rows])
    for args, want in (((5., .3, X0, False), sep), ((5., 5., X0, False), co), ((1., 0., X0, True), sph)):
        assert np.array_equal(mod.lost_np(v, *args), want)
        assert np.array_equal(mod.lost_exact(np.repeat(u2, 4), np.repeat(k, 4), *args), want)
        assert np.array_equal(mod.classify_gpu(v, *args), want)


def test_equality_is_lost(mod):
    # Exactly representable: throat equality at k = 1, vz = 2 (R_T = 5); plug equality at R_p = 1, x = 4.
    below = np.nextafter(np.float32(2.), np.float32(0.))
    for args, on, off in (((5., .5, 4., False), (1., 0., 2.), (1., 0., float(below))),
                          ((5., 1., 4., False), (.5, 0., 2.), (.5, 0., float(below))),
                          ((1., 0., 4., True), (0., 0., 2.), (0., 0., float(below)))):
        v = np.array([on, off, (0., on[0], -on[2]), (0., off[0], -off[2])])
        want = np.array([True, False, True, False])
        assert np.array_equal(mod.lost_np(v, *args), want)
        assert np.array_equal(mod.classify_gpu(v, *args), want)


def test_coincident_limit_is_t271(mod):
    rng = np.random.default_rng(7)
    v = rng.standard_normal((200000, 3))*1.5
    t271 = v[:, 2]**2-4*(v[:, 0]**2+v[:, 1]**2) >= X0
    assert np.array_equal(mod.lost_np(v, 5., 5., X0, False), t271)
    v32 = v.astype(np.float32)
    k = v32[:, 0]*v32[:, 0]+v32[:, 1]*v32[:, 1]
    dev = v32[:, 2]*v32[:, 2]-np.float32(4.)*k >= np.float32(X0)
    gpu = mod.classify_gpu(v32, 5., 5., X0, False)
    assert np.mean(gpu != dev) < 1e-4          # FP32 rounding ties only
    # Separated set contains the coincident one; the sphere contains the separated one.
    sep = mod.lost_np(v, 5., .3, X0, False)
    assert np.all(sep >= t271) and np.all(mod.lost_np(v, 1., 0., X0, True) >= sep)


def test_sphere_flag_ignores_pitch(mod):
    v = np.array([(2., 0., 0.), (0., 0., 2.), (1.5, 1.5, 0.), (1., 1., 1.)])
    assert np.array_equal(mod.lost_np(v, 5., .3, X0, True), [True, True, True, False])
    assert np.array_equal(mod.classify_gpu(v, 5., .3, X0, True), [True, True, True, False])


def test_removed_reference(mod):
    from scipy.special import gammaincc
    assert mod.removed_reference(1., 0., X0, True) == pytest.approx(gammaincc(1.5, X0), rel=1e-14)
    import t271_mirror as tm
    assert mod.removed_reference(5., 5., X0, False) == pytest.approx(tm.initial_loss(5., X0), abs=1e-12)


def test_short_paths_match_t271(mod):
    """Coincident limit through the new kernel equals t271_paths.sample on the same streams."""
    import t271_paths as tp
    for sp in ("D", "T"):
        idx = 2*190+("D", "T").index(sp)
        a, va = tp.sample(sp, 5., 2., 256, 190, lambda: None, size=8192, duration=1)
        b, vb = mod.sample(sp, 5., 5., 2., False, 256, idx, 271000+idx, lambda: None, size=8192, duration=1)
        assert np.array_equal(a, b) and np.array_equal(va, vb)
        assert np.any(a > 0)


def test_identity_and_keys(mod):
    k = mod.keys()
    assert len(k) == len(set(k)) == 128+2*5*32+3*3*32
    streams = {mod.streams(c, b)[0] for c in mod.CASES for b in range(32)}
    assert len(streams) == 64+3*32 and min(streams) > 200000
    assert isinstance(mod.compute_identity(), str)
