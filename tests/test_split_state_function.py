"""The identity behind ``scripts/check_stage3a_split_all_births.py``, on a synthetic random walk.

Two waves kick a walker in ``K`` with independent Gaussian kicks of variance ``V_j(K)`` and mean ``V_j'(K) / 2``
(what a measure-preserving pass map gives).  The claim: the energy the walker has taken from wave ``j`` is,
on average over the phases, ``F_j(K_now) - F_j(K_start)`` with ``F_j' = V_j / (V_1 + V_2)``, for all walkers
and for any group picked by its path (absorbed at a boundary before a deadline, or not).
"""
from __future__ import annotations

import numpy as np


def _variances(K: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    s1, s2 = 1.0 + 0.8 * np.sin(3.0 * K), 1.0 + 0.8 * np.cos(2.0 * K + 1.0)     # their near-zeros do not coincide
    a1, a2 = 4.0e-4, 9.0e-4
    return a1 * s1 ** 2, a2 * s2 ** 2, a1 * 2.0 * s1 * 2.4 * np.cos(3.0 * K), -a2 * 2.0 * s2 * 1.6 * np.sin(2.0 * K + 1.0)


def test_work_on_each_wave_is_a_function_of_the_present_position():
    rng = np.random.default_rng(11)
    n, steps, K_start, K_edge = 40_000, 3000, 2.0, 1.2
    K = np.full(n, K_start)
    work = np.zeros((2, n))
    alive = np.ones(n, dtype=bool)
    for _ in range(steps):
        V1, V2, d1, d2 = _variances(K)
        k1 = np.where(alive, 0.5 * d1 + np.sqrt(V1) * rng.standard_normal(n), 0.0)
        k2 = np.where(alive, 0.5 * d2 + np.sqrt(V2) * rng.standard_normal(n), 0.0)
        K = K + k1 + k2
        work[0] += k1
        work[1] += k2
        alive &= K > K_edge
    grid = np.linspace(K.min() - 1e-9, K.max() + 1e-9, 20001)
    V1, V2, _, _ = _variances(grid)
    f = np.array([V1, V2]) / (V1 + V2)
    F = np.concatenate((np.zeros((2, 1)), np.cumsum(0.5 * (f[:, 1:] + f[:, :-1]) * np.diff(grid), axis=1)), axis=1)
    rule = np.array([np.interp(K, grid, F[j]) - np.interp(K_start, grid, F[j]) for j in range(2)])
    assert 0.2 < np.mean(~alive) < 0.8                                   # both groups are well populated
    assert np.allclose(work.sum(axis=0), K - K_start)
    assert abs(np.mean(work[0]) / np.mean(work[1]) - 1.0) > 0.2           # the two waves do receive different amounts
    for group in (np.ones(n, dtype=bool), alive, ~alive):
        for j in range(2):
            diff = (work[j] - rule[j])[group]
            se = diff.std(ddof=1) / np.sqrt(diff.size)
            assert abs(diff.mean()) < 4.0 * se + 2.0e-4, (j, diff.mean(), se)
            assert abs(rule[j][group].mean()) > 20.0 * se                # the rule is tested where it says something
