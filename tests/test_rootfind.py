"""Tests for the argument-principle root inventory (``opentrap.rootfind``)."""

from __future__ import annotations

import cmath
import math

import numpy as np
import pytest

from opentrap.rootfind import find_zeros_in_box, polish_zero


def _matches(found: list[complex], expected: list[complex], tol: float) -> bool:
    if len(found) != len(expected):
        return False
    left = list(found)
    for z in expected:
        j = int(np.argmin([abs(z - w) for w in left]))
        if abs(left[j] - z) > tol:
            return False
        left.pop(j)
    return True


def test_polynomial_zeros_inside_and_outside() -> None:
    inside = [0.3 + 0.2j, 0.31 + 0.21j, 1.7 + 0.9j, 2.5 + 0.05j, 0.9 + 0.55j]
    outside = [1.0 - 0.05j, 3.2 + 0.4j, -0.1 + 0.3j, 1.5 + 1.2j]

    def f(z: complex) -> complex:
        out = 1.0 + 0.0j
        for r in inside + outside:
            out *= z - r
        return out

    res = find_zeros_in_box(f, 0.0, 3.0, 0.0, 1.0, h_bottom=0.02)
    assert res.n_expected == len(inside)
    assert res.complete, res.warnings
    assert _matches(res.roots, inside, 1e-10)


def test_empty_box_and_box_with_no_zero() -> None:
    res = find_zeros_in_box(lambda z: cmath.exp(z) + 5.0, 0.0, 1.0, 0.0, 1.0, h_bottom=0.05)
    assert res.n_expected == 0 and res.roots == [] and res.complete
    with pytest.raises(ValueError):
        find_zeros_in_box(lambda z: z, 1.0, 1.0, 0.0, 1.0, h_bottom=0.1)


def test_zero_next_to_a_pole_just_outside_the_edge() -> None:
    # A zero 1e-3 above the bottom edge with a pole 1e-3 below it: the phase turns by ~2 pi over
    # ~2e-3 of the edge.  With h_bottom of that order the turn is seen and the zero is counted.
    zeros = [1.234 + 1.0e-3j, 2.1 + 0.4j]
    pole = 1.234 - 1.0e-3j

    def f(z: complex) -> complex:
        return (z - zeros[0]) * (z - zeros[1]) / (z - pole)

    res = find_zeros_in_box(f, 0.0, 3.0, 0.0, 1.0, h_bottom=1.0e-3)
    assert res.complete, res.warnings
    assert _matches(res.roots, zeros, 1e-10)


def test_many_resonance_like_zero_pole_pairs() -> None:
    # Dispersion-like structure: 1 + sum of narrow resonances.  Each pole on the real axis sits
    # 1e-4 below the box and pushes one zero ~1e-3 into it (the zero is ~10 edge-distances from
    # its pole: the hard case for a coarse contour).
    poles = [0.5 + 0.25 * n for n in range(12)]
    strength = 2.0e-3
    amp = strength * (1.0 - 0.5j)

    def f(z: complex) -> complex:
        return 1.0 + sum(amp / (z - p) for p in poles) + 0.02j * z

    gamma_lo = 1.0e-4
    box = (0.3, 3.6, gamma_lo, 0.5)
    res = find_zeros_in_box(f, *box, h_bottom=gamma_lo)
    assert res.complete, res.warnings
    for z in res.roots:
        assert abs(f(z)) < 1e-9
    # Independent inventory: the zeros of this rational function are the roots of a polynomial.
    den = np.poly(poles)
    num = np.polymul(np.array([0.02j, 1.0]), den)
    for p in poles:
        num = np.polyadd(num, amp * np.poly([q for q in poles if q != p]))
    ref = [complex(r) for r in np.roots(num) if box[0] < r.real < box[1] and box[2] < r.imag < box[3]]
    assert len(ref) == len(poles)
    assert res.n_expected == len(ref)
    assert _matches(res.roots, ref, 1e-5)          # np.roots is the less accurate of the two here
    # Adaptive refinement gives a margin on the sampling rule (30 x too coarse still works) ...
    coarse = find_zeros_in_box(f, *box, h_bottom=30.0 * gamma_lo)
    assert coarse.complete and _matches(coarse.roots, ref, 1e-5)
    # ... but the rule is not optional: 300 x too coarse and whole zero-pole pairs hide between
    # neighbouring samples.  The count comes out low *without any warning*.  This assertion pins
    # the known limit down so that nobody mistakes `complete` for a guarantee on a coarse contour.
    blind = find_zeros_in_box(f, *box, h_bottom=300.0 * gamma_lo)
    assert blind.complete and blind.n_expected < len(ref)


def test_double_zero_is_reported_as_not_separated() -> None:
    def f(z: complex) -> complex:
        return (z - (0.5 + 0.5j)) ** 2 * (z - (0.2 + 0.7j))

    res = find_zeros_in_box(f, 0.0, 1.0, 0.0, 1.0, h_bottom=0.02)
    assert res.n_expected == 3
    # The simple zero is found; the double one is either found once (Muller converges on it) or
    # flagged: in both cases the inventory must NOT claim to be complete.
    assert not res.complete
    assert any(abs(z - (0.2 + 0.7j)) < 1e-9 for z in res.roots)


def test_zero_on_the_boundary_is_flagged() -> None:
    res = find_zeros_in_box(lambda z: (z - 0.5) * (z - (0.5 + 0.5j)), 0.0, 1.0, 0.0, 1.0, h_bottom=0.02)
    assert not res.complete


def test_transcendental_function_with_known_zeros() -> None:
    # sin(pi (z - 0.3i)) has zeros at n + 0.3i.
    res = find_zeros_in_box(lambda z: cmath.sin(math.pi * (z - 0.3j)), -3.5, 4.5, 0.1, 1.0, h_bottom=0.05)
    assert res.complete, res.warnings
    assert _matches(res.roots, [n + 0.3j for n in range(-3, 5)], 1e-11)


def test_evaluations_are_shared_between_sub_boxes() -> None:
    calls = {"n": 0}
    inside = [0.2 + 0.3j, 0.8 + 0.6j, 0.5 + 0.1j, 0.65 + 0.85j]

    def f(z: complex) -> complex:
        calls["n"] += 1
        out = 1.0 + 0.0j
        for r in inside:
            out *= z - r
        return out

    res = find_zeros_in_box(f, 0.0, 1.0, 0.0, 1.0, h_bottom=0.01)
    assert res.complete and _matches(res.roots, inside, 1e-10)
    # The 100-point bottom edge is evaluated once; bisection adds cut lines and polishing only.
    assert res.n_evals < 900
    assert calls["n"] < res.n_evals + 4 * 60


def test_polish_zero_converges_quadratically_from_a_rough_guess() -> None:
    z, ok = polish_zero(lambda w: cmath.exp(w) - 2.0, 0.6 + 0.1j, 0.5)
    assert ok and abs(z - math.log(2.0)) < 1e-12
