"""T-336 field model and crossing diagnostic checks (CPU)."""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t336_guide_field as G  # noqa: E402
import t331_hill_spin as H  # noqa: E402


def pts(n=5000, seed=0):
    rng = np.random.default_rng(seed)
    return rng.uniform([-1, -1, -5], [1, 1, 5], (n, 3))


def test_bt0_is_hill_exactly():
    x = pts()
    for prof in ("lin", "sqrt"):
        assert np.array_equal(G.bfield(x, 0., prof), H.bfield(x))


@pytest.mark.parametrize("prof", ["lin", "sqrt"])
def test_null_ring_value_and_toroidal_direction(prof):
    th = np.linspace(0, 2*math.pi, 13)
    ring = np.stack([G.R_NULL*np.cos(th), G.R_NULL*np.sin(th), 0*th], -1)
    b = G.bfield(ring, .4, prof)
    assert np.abs(np.linalg.norm(b, axis=1)-.4).max() < 1e-12
    ephi = np.stack([-np.sin(th), np.cos(th), 0*th], -1)
    assert np.abs(np.sum(b*ephi, 1)-.4).max() < 1e-12


def test_lin_profile_is_F_of_psi_over_r():
    x = pts()
    x = x[H.h_of(x) < 1]
    b = G.bfield(x, .7, "lin")-H.bfield(x)
    r = np.hypot(x[:, 0], x[:, 1])
    bphi = (-b[:, 0]*x[:, 1]+b[:, 1]*x[:, 0])/r
    y = H.psi_label(x)
    assert np.abs(bphi-.7*G.R_NULL*y/r).max() < 1e-12
    assert np.abs(b[:, 2]).max() == 0


def test_zero_outside_and_on_separatrix():
    x = pts()
    out = x[H.h_of(x) >= 1]
    assert np.array_equal(G.bfield(out, 1., "lin"), H.bfield(out))
    assert np.array_equal(G.bfield(out, 1., "sqrt"), H.bfield(out))


def test_divergence_free():
    x = pts(2000, 1)
    x = x[H.h_of(x) < .95]
    for prof in ("lin", "sqrt"):
        eps = 1e-6
        div = 0
        for j in range(3):
            d = np.zeros(3)
            d[j] = eps
            div = div+(G.bfield(x+d, .5, prof)[:, j]-G.bfield(x-d, .5, prof)[:, j])/(2*eps)
        assert np.abs(div).max() < 1e-6


def test_crossing_kernel_counts_match_pusher_flips():
    import warp as wp
    wp.init()
    gb, ins = G.wp_funcs()
    P = G.SP.Pusher(gb, inside=ins)
    K = G.crossing_kernel(gb, ins)
    src = H.source(0, 64)
    x = np.concatenate([src["x0"], src["x0"]])
    v = np.concatenate([src["vD"], src["vT"]])
    sp = np.array(["D"]*64+["T"]*64)
    st = P.state(x, v, sp, params=G.params(.2, "lin"), device="cpu")
    P.advance(st, -1e-10, 3000)
    f = lambda a, d: wp.array(np.ascontiguousarray(a), dtype=d, device="cpu")
    b = G.bfield(x, .2, "lin")
    s0 = b/np.linalg.norm(b, axis=1)[:, None]
    nc = f(np.zeros(128, np.int32), int)
    pend = f(np.ones(128), wp.float64)
    rec = wp.zeros((128, G.KREC, 7), dtype=wp.float64, device="cpu")
    sv = f(s0, wp.vec3d)
    args = [f(x, wp.vec3d), f(v, wp.vec3d), sv,
            f(np.array([G.SP.E_CHARGE/G.SP.SPECIES[c][0] for c in sp]), wp.float64),
            f(np.array([G.SP.SPECIES[c][1] for c in sp]), wp.float64), f(np.ones(128, np.int32), int), nc,
            f(b[:, 2], wp.float64), f(np.abs(b[:, 2]), wp.float64), pend, rec,
            f(np.array(G.params(.2, "lin")), wp.float64), wp.float64(-1e-10), 3000, G.KREC]
    wp.launch(K, dim=128, inputs=args, device="cpu")
    assert np.array_equal(nc.numpy(), st.flips.numpy())
    # spin vector equals the pusher's rotation applied to the initial axis
    ref = G.SP.rotate(st.q.numpy(), s0)
    assert np.abs(sv.numpy()-ref).max() < 1e-9
    r = rec.numpy()
    m = nc.numpy() > 0
    assert np.all(r[m, 0, 1] > 0)
