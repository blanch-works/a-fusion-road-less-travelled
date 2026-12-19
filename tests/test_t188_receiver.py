"""Unit tests for scripts/t188_receiver.py: band powers of a complex analytic density history and the
scattering-aperture weight (synthetic inputs only; no runs, no GPU, temp OPENTRAP_HOME)."""
from __future__ import annotations

import importlib
import sys

import numpy as np
import pytest

BANDS = [(10, 20), (20, 40), (40, 65), (65, 95), (95, 145), (145, 245)]
DT = 1.0 / 1024.0  # us -> 1024 MHz sampling, N = 1024 -> 1 MHz integer bins
N = 1024
T = np.arange(N) * DT
KY0 = 4.0 * np.pi * np.sin(0.005) / 10.6e-6


@pytest.fixture()
def rx(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "opentrap_home"))
    from pathlib import Path

    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    sys.modules.pop("t188_receiver", None)
    return importlib.import_module("t188_receiver")


def tone(f_mhz, amp=1.0):
    return amp * np.exp(2j * np.pi * f_mhz * T)


def onehot(i, p=1.0):
    out = np.zeros(6)
    out[i] = p
    return out


def check(rx, z, expected, shift=0.0):
    p = rx.receive(z, DT, shift_mhz=shift)
    assert isinstance(p, np.ndarray) and p.shape == (6,)
    np.testing.assert_allclose(p, expected, atol=1e-10)


# ---------------------------------------------------------------- receive: band edges and signs
@pytest.mark.parametrize("f,band", [(10, 0), (19, 0), (20, 1), (39, 1), (40, 2), (64, 2), (65, 3), (94, 3),
                                    (95, 4), (144, 4), (145, 5), (244, 5)])
def test_edges_half_open(rx, f, band):
    check(rx, tone(f), onehot(band))


@pytest.mark.parametrize("f", [1, 5, 9, 245, 246, 300, 511])
def test_outside_bands_is_zero(rx, f):
    check(rx, tone(f), np.zeros(6))


@pytest.mark.parametrize("f,band", [(15, 0), (30, 1), (50, 2), (80, 3), (120, 4), (200, 5), (10, 0), (245, None)])
def test_negative_frequency_folds(rx, f, band):
    check(rx, tone(-f), np.zeros(6) if band is None else onehot(band))


def test_amplitude_scaling_and_dc_excluded(rx):
    check(rx, 3.0 + tone(30, amp=2.0), onehot(1, 4.0))
    check(rx, np.full(N, 5.0 + 0j), np.zeros(6))


# ---------------------------------------------------------------- receive: Doppler shift before abs
@pytest.mark.parametrize("f,shift,band", [
    (5, 10.0, 0),      # sub-10 tone shifted into band 0
    (3, -13.0, 0),     # 3 - 13 = -10 -> |.| = 10, inclusive lower edge
    (-25, 10.0, 0),    # -25 + 10 = -15 -> 15 (abs after shift, not 35)
    (25, -10.0, 0),    # 15
    (15, 5.0, 1),      # 20, edge moves channel
    (240, 5.0, None),  # 245 excluded
    (-20, 15.0, None), # -5 -> 5, below band 0
    (-5, -15.0, 1),    # -20 -> 20
])
def test_doppler_before_abs(rx, f, shift, band):
    check(rx, tone(f), np.zeros(6) if band is None else onehot(band), shift=shift)


def test_shift_default_is_zero(rx):
    np.testing.assert_allclose(rx.receive(tone(30), DT), rx.receive(tone(30), DT, shift_mhz=0.0), atol=1e-12)


# ---------------------------------------------------------------- receive: phase, not |z|^2, sets channel
def test_same_modulus_different_channel(rx):
    za, zb = tone(15), tone(70)
    np.testing.assert_allclose(np.abs(za) ** 2, np.abs(zb) ** 2)
    pa, pb = rx.receive(za, DT), rx.receive(zb, DT)
    np.testing.assert_allclose(pa, onehot(0), atol=1e-10)
    np.testing.assert_allclose(pb, onehot(3), atol=1e-10)


def test_incoherent_distinct_tones_add(rx):
    z = tone(12, 1.0) + tone(17, 2.0) + tone(-50, 0.5) + tone(150, 3.0) + tone(300, 7.0)
    check(rx, z, np.array([1.0 + 4.0, 0.0, 0.25, 0.0, 0.0, 9.0]))


def test_parseval_sum_matches_fft(rx):
    rng = np.random.default_rng(188)
    z = rng.normal(size=N) + 1j * rng.normal(size=N)
    p = rx.receive(z, DT)
    spec = np.abs(np.fft.fft(z) / N) ** 2
    f = np.abs(np.fft.fftfreq(N, d=DT))
    want = [spec[(f >= lo) & (f < hi)].sum() for lo, hi in BANDS]
    np.testing.assert_allclose(p, want, rtol=1e-10, atol=1e-14)
    assert np.all(p >= 0)


# ---------------------------------------------------------------- receive: Nyquist and invalid input
@pytest.mark.parametrize("dt,shift", [(1.0 / 490.0, 0.0), (1.0 / 480.0, 0.0), (1.0 / 1024.0, 300.0),
                                      (1.0 / 1024.0, -267.0), (1.0 / 500.0, 6.0)])
def test_nyquist_must_strictly_exceed(rx, dt, shift):
    z = np.exp(2j * np.pi * 15 * np.arange(N) * dt)
    with pytest.raises(ValueError):
        rx.receive(z, dt, shift_mhz=shift)


def test_nyquist_just_above_ok(rx):
    dt = 1.0 / 492.0  # Nyquist 246 > 245
    z = np.exp(2j * np.pi * 15 * np.arange(N) * dt)
    assert rx.receive(z, dt).shape == (6,)


@pytest.mark.parametrize("bad", [
    lambda: (np.where(np.arange(N) == 3, np.nan, tone(15)), DT, 0.0),
    lambda: (np.where(np.arange(N) == 3, np.inf, tone(15)), DT, 0.0),
    lambda: (tone(15).reshape(32, 32), DT, 0.0),
    lambda: (np.array([], dtype=complex), DT, 0.0),
    lambda: (tone(15), 0.0, 0.0),
    lambda: (tone(15), -DT, 0.0),
    lambda: (tone(15), np.nan, 0.0),
    lambda: (tone(15), np.inf, 0.0),
    lambda: (tone(15), DT, np.nan),
    lambda: (tone(15), DT, np.inf),
])
def test_invalid_arguments_raise(rx, bad):
    z, dt, shift = bad()
    with pytest.raises(ValueError):
        rx.receive(z, dt, shift_mhz=shift)


# ---------------------------------------------------------------- aperture
def ap(rx, kx, ky, model):
    return np.asarray(rx.aperture(np.asarray(kx, float), np.asarray(ky, float), model), float)


@pytest.mark.parametrize("model", ["box", "tent", "wide"])
def test_aperture_normalised_at_centre(rx, model):
    np.testing.assert_allclose(ap(rx, 0.0, KY0, model), 1.0, atol=1e-12)


def test_box_shape(rx):
    kx = np.array([0.0, 130.0, -130.0, 131.0, -131.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    ky = KY0 + np.array([0.0, 0.0, 0.0, 0.0, 0.0, 1499.999, -1499.999, 1500.001, -1500.001, -KY0])
    want = np.array([1, 1, 1, 0, 0, 1, 1, 0, 0, 0], float)
    w = ap(rx, kx, ky, "box")
    assert w.shape == kx.shape
    np.testing.assert_array_equal(w, want)


def test_tent_shape(rx):
    kx = np.array([65.0, -65.0, 0.0, 65.0, 130.0, 200.0, 0.0, 0.0])
    ky = KY0 + np.array([0.0, 0.0, 750.0, -750.0, 0.0, 0.0, 1500.0 + 1.0, -KY0])
    want = np.array([0.5, 0.5, 0.5, 0.25, 0.0, 0.0, 0.0, 0.0])
    w = ap(rx, kx, ky, "tent")
    assert w.shape == kx.shape
    np.testing.assert_allclose(w, want, atol=1e-9)


def test_wide_shape(rx):
    kx = np.array([130.0, -130.0, 65.0, 260.0, 300.0, 130.0, 0.0])
    ky = KY0 + np.array([0.0, 0.0, 0.0, 0.0, 0.0, 750.0, 1600.0])
    want = np.array([0.5, 0.5, 0.75, 0.0, 0.0, 0.25, 0.0])
    w = ap(rx, kx, ky, "wide")
    assert w.shape == kx.shape
    np.testing.assert_allclose(w, want, atol=1e-9)


@pytest.mark.parametrize("model", ["box", "tent", "wide"])
def test_aperture_nonnegative_on_grid(rx, model):
    gx, gy = np.meshgrid(np.linspace(-600, 600, 41), np.linspace(KY0 - 4000, KY0 + 4000, 37))
    w = ap(rx, gx, gy, model)
    assert w.shape == gx.shape
    assert np.all(np.isfinite(w)) and np.all(w >= 0) and np.all(w <= 1 + 1e-12)


def test_unknown_model_raises(rx):
    with pytest.raises(ValueError):
        rx.aperture(np.array([0.0]), np.array([KY0]), "gaussian")
