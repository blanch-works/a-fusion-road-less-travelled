"""Tests for the check 4 counter map, inherited push, exact bridge and resume."""
import os
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t400_third_step as q  # noqa: E402

d, wp = q.d, q.wp


@pytest.fixture(autouse=True)
def home(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))


def test_pinned_push_and_depth():
    def body(path):
        return path.read_text(encoding="utf8").split("@wp.kernel\ndef push(")[1].split("\n\n")[0].rstrip()
    expected = body(d.HERE).replace("g = normals(i, j, fac, stream, 1024)", "g = bridge_normal(i, j, fac, stream)")
    assert body(q.HERE) == expected
    assert q.STREAM == q.t.STREAM[q.t.F] != q.EXTRA
    assert q.DEPTH == 19803816 == 2*q.FINE


@pytest.fixture(scope="module")
def deck():
    if os.environ.get("T400_GPU_TESTS") != "1":
        pytest.skip("via launcher verify")
    return d.Deck()


@pytest.mark.parametrize("dx", [.1, .05])
def test_original_slowing_bytes(deck, dx):
    z = deck.physical(256)
    old = d.Batch(deck, z, stream=q.STREAM, dx=dx)
    new = q.Batch(deck, z, stream=q.STREAM, dx=dx)
    for steps in (1, 512, 1024):
        old.advance(steps)
        new.advance(steps)
        assert d.same(old.arrays(), new.arrays())


def test_bridge_identity(deck):
    z = deck.physical(256)
    ref = q.Batch(deck, z)
    assert ref.dt == .025/deck.sp["v"]
    for _ in range(1024):
        ref.advance(1)
    for k in (16, 256, 1024):
        other = q.Batch(deck, z)
        for _ in range(1024//k):
            other.advance(k)
        assert d.same(other.arrays(), ref.arrays())
    # Restart in the middle of a parent draw, with the T-398 observer active.
    p = q.Paths(deck, q.m.PROD, dict(st=z, step=np.zeros(256, np.int32),
                status=np.zeros(256, np.int32)), np.zeros(256, bool), 0)
    p.advance(513)
    arr, low, depth, _ = q.m.unpack(q.m.pack(p, "test", []), "test")
    p = q.Paths(deck, q.m.PROD, arr, low, depth)
    p.advance(511)
    assert depth == 513 and not p.below.any() and d.same(p.arr, ref.arrays())


@wp.kernel
def probe(out: wp.array2d(dtype=wp.float64), stream: int):
    k = wp.tid()
    i = k%8192
    j = k/8192+9901780
    g = d.normals(i, j, 1, stream, 1024)
    z = d.normals(i, j, 1, wp.static(q.EXTRA), 1024)
    p = q.bridge_normal(i, 2*j, 0, stream)
    m = q.bridge_normal(i, 2*j+1, 0, stream)
    for axis in range(3):
        out[k, axis] = g[axis]
        out[k, axis+3] = z[axis]
        out[k, axis+6] = p[axis]
        out[k, axis+9] = m[axis]


def test_independent_children(deck):
    arr = wp.empty((2**20, 12), dtype=wp.float64, device=d.DEV)
    wp.launch(probe, dim=2**20, inputs=[arr, q.STREAM], device=d.DEV)
    g, z, left, right = np.hsplit(arr.numpy(), 4)
    np.testing.assert_allclose(left, (g+z)/np.sqrt(2.), rtol=1.e-15)
    np.testing.assert_allclose(right, (g-z)/np.sqrt(2.), rtol=1.e-15)
    assert np.max(abs(left.mean(0))) < .01 and np.max(abs(right.mean(0))) < .01
    np.testing.assert_allclose(np.cov(np.c_[left, right].T), np.eye(6), atol=.01)
