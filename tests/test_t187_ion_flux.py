"""Pure functions of scripts/t187_ion_flux.py: marker moments and the storage balance (no particles, no GPU)."""
from __future__ import annotations

import importlib
import math
import sys
from pathlib import Path

import numpy as np
import pytest

KEYS = ("particle", "anchor", "storage", "work", "source")


@pytest.fixture
def flux(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    sys.modules.pop("t187_ion_flux", None)
    return importlib.import_module("t187_ion_flux")


def _sample(n=7, seed=3):
    rng = np.random.default_rng(seed)
    x, y = rng.normal(0, 2, n), rng.normal(0, 2, n)
    vx, vy = rng.normal(0, 1.5, n), rng.normal(0, 1.5, n)
    w = rng.uniform(-2.0, 0.9, n)                    # mixed-sign weights, all below 1
    xi = rng.uniform(-20.0, 20.0, n)                 # unwrapped, both signs
    return np.array([x, y, vx, vy, w, xi]), rng.normal(0, 1, n), rng.normal(0, 1, n)


def _reference(u, ex, ey, d):
    n = u.shape[1]
    s = dict.fromkeys(KEYS, 0.0)
    for i in range(n):
        _, _, vx, vy, w, xi = (float(v) for v in u[:, i])
        k = 0.5 * (vx * vx + vy * vy)
        ev = float(ex[i]) * vx + float(ey[i]) * vy
        s["particle"] += w * k * vx
        s["anchor"] += w * k * float(ey[i])
        s["storage"] += xi * w * k
        s["work"] += xi * w * ev
        s["source"] += xi * k * (1.0 - w) * (d * float(ey[i]) + ev)
    return {key: v / n for key, v in s.items()}


def test_moments_match_independent_sums(flux):
    u, ex, ey = _sample()
    for d in (0.0, 0.7, -1.3):
        out = flux.moments(u, ex, ey, d)
        ref = _reference(u, ex, ey, d)
        for key in KEYS:
            assert isinstance(out[key], float)
            assert out[key] == pytest.approx(ref[key], rel=1e-12, abs=1e-14)
    assert any(v < 0 for v in ref.values()) and any(v > 0 for v in ref.values())


@pytest.mark.parametrize("case", ["rows5", "flat_u", "ex_len", "ey_len", "empty", "nan_u", "inf_ex",
                                  "nan_ey", "nan_d", "w_one", "w_big"])
def test_moments_rejects_bad_input(flux, case):
    u, ex, ey = _sample()
    d = 0.5
    if case == "rows5":
        u = u[:5]
    elif case == "flat_u":
        u = u.ravel()
    elif case == "ex_len":
        ex = ex[:-1]
    elif case == "ey_len":
        ey = np.append(ey, 0.0)
    elif case == "empty":
        u, ex, ey = np.zeros((6, 0)), np.zeros(0), np.zeros(0)
    elif case == "nan_u":
        u[2, 1] = np.nan
    elif case == "inf_ex":
        ex[0] = np.inf
    elif case == "nan_ey":
        ey[3] = np.nan
    elif case == "nan_d":
        d = math.nan
    elif case == "w_one":
        u[4, 2] = 1.0
    elif case == "w_big":
        u[4, 0] = 1.5
    with pytest.raises(ValueError):
        flux.moments(u, ex, ey, d)


def _trap(values, dt):
    return sum(0.5 * dt * (a + b) for a, b in zip(values[:-1], values[1:]))


def _linear_rows(dt=0.25, m=6):
    # net(t) = particle - anchor + work + source = 0.3 - 1.1 t; storage = 2 + integral of net (exact under trapezoid)
    rows = []
    for j in range(m):
        t = j * dt
        p, a, wk = -0.4 + 0.2 * t, 0.5 - 0.9 * t, 1.2 - 0.6 * t
        src = (0.3 - 1.1 * t) - (p - a + wk)
        rows.append(dict(particle=p, anchor=a, work=wk, source=src, storage=2.0 + 0.3 * t - 0.55 * t * t))
    return rows


def _scale(rows, dt):
    return _trap([abs(r["particle"]) + abs(r["anchor"]) + abs(r["work"]) + abs(r["source"]) for r in rows], dt)


def test_balance_closes_on_linear_fluxes(flux):
    dt, rows = 0.25, _linear_rows()
    out = flux.balance(rows, dt)
    assert out["residual"] == pytest.approx(0.0, abs=1e-12)
    assert out["scale"] == pytest.approx(_scale(rows, dt), rel=1e-12)
    assert out["error"] == pytest.approx(0.0, abs=1e-12)


def test_balance_reports_non_closing_perturbation(flux):
    dt, rows = 0.25, _linear_rows()
    rows[-1]["storage"] -= 0.04
    out = flux.balance(rows, dt)
    scale = _scale(rows, dt)
    assert out["residual"] == pytest.approx(-0.04, rel=1e-9)
    assert out["scale"] == pytest.approx(scale, rel=1e-12)
    assert out["error"] == pytest.approx(0.04 / scale, rel=1e-9)


@pytest.mark.parametrize("case", ["one_row", "no_rows", "missing_key", "nan_value", "inf_value", "zero_scale",
                                  "dt_zero", "dt_negative", "dt_nan"])
def test_balance_rejects_bad_input(flux, case):
    dt, rows = 0.25, _linear_rows()
    if case == "one_row":
        rows = rows[:1]
    elif case == "no_rows":
        rows = []
    elif case == "missing_key":
        del rows[2]["work"]
    elif case == "nan_value":
        rows[1]["anchor"] = math.nan
    elif case == "inf_value":
        rows[3]["storage"] = math.inf
    elif case == "zero_scale":
        rows = [dict(particle=0.0, anchor=0.0, work=0.0, source=0.0, storage=1.0) for _ in range(3)]
    elif case == "dt_zero":
        dt = 0.0
    elif case == "dt_negative":
        dt = -0.25
    elif case == "dt_nan":
        dt = math.nan
    with pytest.raises(ValueError):
        flux.balance(rows, dt)
