"""T-183 ion weight projection: synthetic markers only (no real outputs, temporary OPENTRAP_HOME)."""
import copy
import importlib
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

MOMS = ("density", "vx", "vy", "K", "Kvx", "Kvy")
FLUX = ("gi", "qi", "ge_E", "qe_E", "ge_B", "qe_B")
NX, NY, LX, LY, PPC = 3, 2, 3.0, 1.5, 64
FLAT = (1, 0)                                               # cell (i, j) with one constant velocity


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    return importlib.import_module("t183_ion_projection")


def cfg(n):
    return SimpleNamespace(nx=NX, ny=NY, lx=LX, ly=LY, n_ion=n)


def markers(seed=7):
    """6 x N float64 rows x, y, vx, vy, w, xi; >=60 points per cell, cells interleaved."""
    r = np.random.default_rng(seed)
    dx, dy = LX / NX, LY / NY
    cols = []
    for i in range(NX):
        for j in range(NY):
            x = (i + r.uniform(.02, .98, PPC)) * dx
            y = (j + r.uniform(.02, .98, PPC)) * dy
            if (i, j) == FLAT:
                vx, vy = np.full(PPC, .7), np.full(PPC, -.4)
            else:
                vx, vy = .3 + r.normal(size=PPC), -.2 + r.normal(size=PPC)
            w = np.where(r.random(PPC) < .8, 1., -1.) * r.uniform(1e-3, 1e-2, PPC)
            cols.append(np.stack([x, y, vx, vy, w, r.normal(size=PPC)]))
    a = np.concatenate(cols, axis=1)
    return np.ascontiguousarray(a[:, r.permutation(a.shape[1])], dtype=np.float64)


def corners(a):
    """Cell index and the four bilinear corner shapes with their periodic node indices."""
    fx, fy = a[0] / (LX / NX), a[1] / (LY / NY)
    i, j = np.floor(fx).astype(int), np.floor(fy).astype(int)
    tx, ty = fx - i, fy - j
    sh = [((i, j), (1 - tx) * (1 - ty)), (((i + 1) % NX, j), tx * (1 - ty)),
          ((i, (j + 1) % NY), (1 - tx) * ty), (((i + 1) % NX, (j + 1) % NY), tx * ty)]
    return i, j, sh


def factors(a):
    vx, vy = a[2], a[3]
    k = .5 * (vx ** 2 + vy ** 2)
    return dict(zip(MOMS, (np.ones_like(vx), vx, vy, k, k * vx, k * vy)))


def deposit(a, q):
    """Independent nodal deposit of per-marker quantity q."""
    _, _, sh = corners(a)
    g = np.zeros((NX, NY))
    for (ni, nj), s in sh:
        np.add.at(g, (ni, nj), q * s)
    return g


def test_u_is_float_vector_with_exact_norm_and_orthogonal_weights(mod):
    a = markers()
    u = mod.project(cfg(a.shape[1]), a)
    assert isinstance(u, np.ndarray) and u.dtype == np.float64 and u.shape == (a.shape[1],)
    assert np.all(np.isfinite(u))
    w = a[4]
    assert np.linalg.norm(u) == pytest.approx(.5 * np.linalg.norm(w), rel=1e-12)
    for s in (1, -1):
        assert np.sum((w + s * u) ** 2) / np.sum(w ** 2) == pytest.approx(1.25, abs=1e-12)
    ci, cj, _ = corners(a)
    for i in range(NX):
        for j in range(NY):
            m = (ci == i) & (cj == j)
            assert m.sum() >= 60
            assert abs(np.dot(u[m], w[m])) <= 1e-12 * np.dot(np.abs(u[m]), np.abs(w[m]))


def test_moments_vanish_per_cell_corner_and_on_the_grid(mod):
    a = markers()
    u, w = mod.project(cfg(a.shape[1]), a), a[4]
    ci, cj, sh = corners(a)
    for name, f in factors(a).items():
        for i in range(NX):                                  # each cell, each corner
            for j in range(NY):
                m = (ci == i) & (cj == j)
                for _, s in sh:
                    scale = np.sum((np.abs(w[m]) + np.abs(u[m])) * np.abs(s[m] * f[m]))
                    assert abs(np.sum(u[m] * s[m] * f[m])) <= 1e-11 * scale, (name, i, j)
        ref = np.linalg.norm(deposit(a, w * f))              # relative L2 change of the deposited grid
        assert np.linalg.norm(deposit(a, u * f)) / ref < 1e-10, name


def test_rank_deficient_flat_cell_still_projected(mod):
    a = markers(11)
    u, w = mod.project(cfg(a.shape[1]), a), a[4]
    ci, cj, sh = corners(a)
    m = (ci == FLAT[0]) & (cj == FLAT[1])
    assert np.ptp(a[2, m]) == 0 and np.ptp(a[3, m]) == 0
    assert np.linalg.norm(u[m]) > 0
    assert abs(np.dot(u[m], w[m])) <= 1e-12 * np.dot(np.abs(u[m]), np.abs(w[m]))
    for _, s in sh:
        assert abs(np.dot(u[m], s[m])) <= 1e-11 * np.dot(np.abs(u[m]), s[m])


def test_reproducible_and_no_mutation(mod):
    a = markers()
    a0, c = a.copy(), cfg(a.shape[1])
    c0 = copy.deepcopy(vars(c))
    u1 = mod.project(c, a)
    u2 = mod.project(c, a)
    assert np.array_equal(u1, u2)
    assert np.array_equal(a, a0) and vars(c) == c0


def test_direction_matches_signs_and_independent_least_squares(mod):
    a = markers()
    n = a.shape[1]
    signs = np.random.Generator(np.random.PCG64(183)).choice([-1., 1.], size=n)
    i, j, shapes = corners(a)
    vx, vy = a[2:4]
    energy = (vx**2 + vy**2)/2
    columns = [weight*f for _, weight in shapes
               for f in (1, vx, vy, energy, energy*vx, energy*vy)] + [a[4]]
    ref = signs.copy()
    for cell in range(NX*NY):
        mask = i + NX*j == cell
        mat = np.stack(columns, axis=1)[mask]
        coeff, *_ = np.linalg.lstsq(mat, signs[mask], rcond=None)
        ref[mask] -= mat @ coeff
    ref *= np.linalg.norm(a[4])/(2*np.linalg.norm(ref))
    np.testing.assert_allclose(mod.project(cfg(n), a), ref, atol=1e-12, rtol=1e-12)


def test_bad_count_and_unsafe_pair(mod):
    a = markers()
    with pytest.raises(ValueError):
        mod.project(cfg(a.shape[1] + 1), a)
    a[4] = .99
    with pytest.raises(ValueError, match="perturbed weights"):
        mod.project(cfg(a.shape[1]), a)
    a[4, 1] = 1
    with pytest.raises(ValueError, match="invalid ion state"):
        mod.project(cfg(a.shape[1]), a)


@pytest.mark.parametrize("bad", ["zero_w", "nan", "inf", "five_rows", "transposed", "flat"])
def test_invalid_markers_raise(mod, bad):
    a = markers()
    if bad == "zero_w":
        a[4] = 0.0
    elif bad == "nan":
        a[2, 17] = np.nan
    elif bad == "inf":
        a[4, 3] = np.inf
    elif bad == "five_rows":
        a = a[:5]
    elif bad == "transposed":
        a = np.ascontiguousarray(a.T)
    else:
        a = a.ravel()
    with pytest.raises(ValueError):
        mod.project(cfg(markers().shape[1]), a)


def row(ratio=1.25, mom=1e-12, field=1e-7, flux=1e-7):
    return dict(ratio=ratio, moments=dict.fromkeys(MOMS, mom), fields=dict(E=field, db=field),
                flux=dict.fromkeys(FLUX, flux))


ALL_HIT = dict(variance="HIT", moments="HIT", fields="HIT", flux="HIT")


def test_verdicts_all_hit(mod):
    assert mod.verdicts(dict(plus=row(), minus=row(ratio=1.25 - 5e-11))) == ALL_HIT


@pytest.mark.parametrize("key, bad", [
    ("variance", dict(ratio=1.25 + 2e-10)),
    ("variance", dict(ratio=1.25 - 2e-10)),
    ("moments", dict(mom=1e-10)),                            # strict
    ("moments", dict(mom=3e-10)),
    ("fields", dict(field=1e-5)),                            # strict
    ("fields", dict(field=2e-5)),
    ("flux", dict(flux=1e-5)),
    ("flux", dict(flux=2e-5)),
])
@pytest.mark.parametrize("sign", ["plus", "minus"])
def test_verdict_miss_on_either_sign(mod, key, bad, sign):
    rows = dict(plus=row(), minus=row())
    rows[sign] = row(**bad)
    assert mod.verdicts(rows) == dict(ALL_HIT, **{key: "MISS"})


@pytest.mark.parametrize("group, k", [("moments", "Kvy"), ("moments", "density"), ("fields", "db"),
                                      ("fields", "E"), ("flux", "qe_B"), ("flux", "gi")])
def test_single_channel_miss(mod, group, k):
    rows = dict(plus=row(), minus=row())
    rows["minus"][group][k] = 1.0
    out = mod.verdicts(rows)
    assert out[group] == "MISS" and sum(v == "MISS" for v in out.values()) == 1


def test_both_signs_required(mod):
    with pytest.raises((ValueError, KeyError)):
        mod.verdicts(dict(plus=row()))
