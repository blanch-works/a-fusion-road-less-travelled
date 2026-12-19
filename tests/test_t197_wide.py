"""Synthetic tests for T-197 (192^2 wide box): config, recipe, weights and the per-tile field gate.

No GPU, no marker loads, no live files: every input is built here.
"""
import dataclasses
import math
from pathlib import Path

import numpy as np
import pytest

N = 96
L = 3.191060780883806


@pytest.fixture
def w(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    import t197_wide
    return t197_wide


@pytest.fixture
def B(w):
    from opentrap import lhd_box2d
    return lhd_box2d


@pytest.fixture
def density(w):
    import t167_start_audit
    return t167_start_audit


def production(B):
    c = B.BoxConfig(d=.2, lx=L, ly=L, nx=N, ny=N, n_ion=512*N*N, n_ele=512*N*N, t_end=1., tau=1., beta=.3,
                    sigma=.645, dt_lh=.2, seed_noise=.001, rng_seed=1, diag_every=87,
                    track_modes=((0, 10), (0, 5)), em=True, ion_grad_b=True, grid_fp32=True,
                    eta_e=0., eta_i=0.)
    c = dataclasses.replace(c, t_end=87000 * c.dt)
    assert c.n_steps == 87000
    return c


# ----------------------------------------------------------------------------------------------- config

def test_wide_config_doubles_only_geometry_and_counts(w, B):
    c = production(B)
    before = c.to_dict()
    wide = w.wide_config(c)
    assert c.to_dict() == before
    expected = dict(before, nx=2*N, ny=2*N, lx=2*L, ly=2*L, n_ion=4*c.n_ion, n_ele=4*c.n_ele,
                    track_modes=((0, 20), (0, 10)))
    got = wide.to_dict()
    assert [tuple(m) for m in got.pop("track_modes")] == [(0, 20), (0, 10)]
    expected.pop("track_modes")
    assert got == expected
    assert (wide.lx / wide.nx, wide.ly / wide.ny) == (c.lx / c.nx, c.ly / c.ny)
    assert wide.dt == c.dt and wide.n_steps == 87000 and wide.diag_every == 87
    assert wide.n_ion == wide.n_ele == 512 * (2*N) ** 2


@pytest.mark.parametrize("change", [dict(n_ion=512*N*N - 1), dict(n_ele=256*N*N), dict(n_ion=128*N*N),
                                    dict(rng_seed=2)])
def test_wide_config_rejects_wrong_counts_or_seed(w, B, change):
    with pytest.raises(ValueError):
        w.wide_config(dataclasses.replace(production(B), **change))


# ----------------------------------------------------------------------------------------------- recipe

def test_wide_recipe_doubles_indices_keeps_phases(w, density):
    mx, my, phi = density.mode_recipe()
    wx, wy, wphi = w.wide_recipe()
    np.testing.assert_array_equal(wx, 2 * mx)
    np.testing.assert_array_equal(wy, 2 * my)
    np.testing.assert_array_equal(wphi, phi)
    assert len(wx) == 99


# ----------------------------------------------------------------------------------------------- weights

def test_weights_match_scaled_recipe_and_each_tile(w, B, density):
    wide = w.wide_config(production(B))
    rng = np.random.default_rng(197)
    x0, y0 = rng.uniform(0, L, 257), rng.uniform(0, L, 257)
    small = density.prescribed_weights(x0, y0, L, L, density.mode_recipe(), density.AMP)
    calls = []
    for ty in (0, 1):
        for tx in (0, 1):
            x, y = x0 + tx * L, y0 + ty * L
            xc, yc = x.copy(), y.copy()
            got = w.weights(x, y, wide, lambda: calls.append(1), chunk=50)
            np.testing.assert_array_equal(x, xc)
            np.testing.assert_array_equal(y, yc)
            assert got.shape == (257,) and got.ndim == 1
            ref = density.prescribed_weights(x, y, wide.lx, wide.ly, w.wide_recipe(), density.AMP)
            np.testing.assert_allclose(got, ref, rtol=0, atol=1e-13 * np.abs(ref).max())
            np.testing.assert_allclose(got, small, rtol=0, atol=1e-9 * np.abs(small).max())
    assert calls


def test_weights_are_not_periodic_on_the_small_box_alone(w, B, density):
    """Guard against a recipe that ignores the doubling: shifting by half a wide box is a tile shift, a
    quarter-wide (half-tile) shift is not."""
    wide = w.wide_config(production(B))
    x, y = np.array([.3, 1.1, 2.7]), np.array([.2, 2.9, 1.4])
    base = w.weights(x, y, wide, lambda: None)
    assert not np.allclose(w.weights(x + L / 2, y, wide, lambda: None), base)


# ----------------------------------------------------------------------------------------------- tiles

def _hat(f):
    ny, nx = f.shape
    return np.fft.rfft2(f) / (nx * ny)


def _small_fields(seed=7):
    """Non-symmetric patterned fields on the 96^2 grid (no reflection or translation symmetry)."""
    rng = np.random.default_rng(seed)
    j, i = np.mgrid[0:N, 0:N]
    phi = np.cos(2*np.pi*(3*i + 5*j)/N + .4) + .3*np.sin(2*np.pi*(i - 7*j)/N) + .05*rng.standard_normal((N, N))
    db = .2*np.sin(2*np.pi*(2*i + j)/N + 1.) + .02*rng.standard_normal((N, N)) + .01*i/N
    db -= db.mean()
    ex, ey = rng.standard_normal((N, N)) + np.cos(2*np.pi*i/N), rng.standard_normal((N, N)) + .5
    return dict(phi=phi, db=db, ex=ex, ey=ey)


def _pack(real):
    return dict(phi_hat=_hat(real["phi"]), db_hat=_hat(real["db"]), ex=real["ex"], ey=real["ey"])


def _tile(real):
    return {k: np.tile(v, (2, 2)) for k, v in real.items()}


TILES = [(0, 0), (0, 1), (1, 0), (1, 1)]          # (y, x) order


def _block(a, ty, tx):
    return a[ty*N:(ty+1)*N, tx*N:(tx+1)*N]


def test_tiled_fields_pass_with_zero_error(w):
    small = _small_fields()
    out = w.compare_tiles(_pack(_tile(small)), _pack(small))
    assert isinstance(out, list) and len(out) == 4
    for row in out:
        assert set(row) == {"phi", "db", "e"}
        assert all(0 <= v < 1e-12 for v in row.values())


def test_single_tile_change_below_limit_is_reported_in_y_then_x_order(w):
    small = _small_fields()
    for k, (ty, tx) in enumerate(TILES):
        wide = _tile(small)
        rel = {"phi": .004, "db": .006, "e": .008}
        _block(wide["phi"], ty, tx)[:] *= 1 + rel["phi"]
        _block(wide["db"], ty, tx)[:] *= 1 + rel["db"]
        _block(wide["ex"], ty, tx)[:] *= 1 + rel["e"]
        _block(wide["ey"], ty, tx)[:] *= 1 + rel["e"]
        out = w.compare_tiles(_pack(wide), _pack(small))
        for n, row in enumerate(out):
            for key in ("phi", "db", "e"):
                if n == k:
                    assert row[key] == pytest.approx(rel[key], rel=1e-9)
                else:
                    assert row[key] < 1e-12


def test_e_is_compared_as_a_vector(w):
    small = _small_fields()
    wide = _tile(small)
    delta = .005 * np.linalg.norm(np.hypot(small["ex"], small["ey"])) / N
    _block(wide["ex"], 1, 0)[:] += delta
    out = w.compare_tiles(_pack(wide), _pack(small))
    expected = math.sqrt(N * N * delta**2) / math.sqrt(np.sum(small["ex"]**2 + small["ey"]**2))
    assert out[2]["e"] == pytest.approx(expected, rel=1e-9)
    assert out[2]["e"] < .01 and out[0]["e"] < 1e-12


@pytest.mark.parametrize("key", ["phi", "db", "ex", "ey"])
def test_sign_flip_in_one_tile_raises(w, key):
    small = _small_fields()
    wide = _tile(small)
    _block(wide[key], 1, 1)[:] *= -1
    with pytest.raises(ValueError):
        w.compare_tiles(_pack(wide), _pack(small))


@pytest.mark.parametrize("key", ["phi", "db", "ex", "ey"])
def test_above_limit_raises(w, key):
    small = _small_fields()
    wide = _tile(small)
    _block(wide[key], 0, 1)[:] *= 1.015
    with pytest.raises(ValueError):
        w.compare_tiles(_pack(wide), _pack(small))


@pytest.mark.parametrize("key", ["phi", "db", "ex", "ey"])
def test_odd_wide_harmonic_raises(w, key):
    """A mode with odd index on the 192^2 box is not periodic on a tile; at a few percent it must fail."""
    small = _small_fields()
    wide = _tile(small)
    j, i = np.mgrid[0:2*N, 0:2*N]
    scale = np.sqrt(np.mean(small[key] ** 2))
    wide[key] = wide[key] + .05 * scale * np.cos(2*np.pi*(1*i + 3*j)/(2*N) + .3)
    with pytest.raises(ValueError):
        w.compare_tiles(_pack(wide), _pack(small))


@pytest.mark.parametrize("key", ["phi", "db", "ex"])
def test_nonfinite_raises(w, key):
    small = _small_fields()
    wide = _pack(_tile(small))
    name = {"phi": "phi_hat", "db": "db_hat"}.get(key, key)
    wide[name] = wide[name].copy()
    wide[name][3, 4] = np.nan
    with pytest.raises(ValueError):
        w.compare_tiles(wide, _pack(small))


@pytest.mark.parametrize("key", ["phi", "db", "e"])
def test_zero_denominator_raises(w, key):
    small = _small_fields()
    wide = _tile(small)
    if key == "e":
        small["ex"] = np.zeros((N, N))
        small["ey"] = np.zeros((N, N))
    else:
        small[key] = np.zeros((N, N))
    with pytest.raises(ValueError):
        w.compare_tiles(_pack(wide), _pack(small))


def test_compare_tiles_does_not_mutate(w):
    small = _small_fields()
    a, b = _pack(_tile(small)), _pack(small)
    ca, cb = {k: v.copy() for k, v in a.items()}, {k: v.copy() for k, v in b.items()}
    w.compare_tiles(a, b)
    for d, c in ((a, ca), (b, cb)):
        for k in d:
            np.testing.assert_array_equal(d[k], c[k])
