"""The net-share reading of first-pass kicks against a case with a known answer."""
from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
from scipy.stats import gamma

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("fuel_net_share", ROOT / "scripts" / "estimate_stage3a_fuel_net_share.py")
ns = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ns)


def test_bulk_boundary_and_direct_readings_of_a_known_diffusion_coefficient():
    # D = c K_perp: the drift dD/dK_perp is c everywhere, the bulk term is c <K_perp> / T
    T, c, R = 1.0, 1.0e-3, 5.0
    u_lo, u_b = 0.25 ** 2 / (1 + 0.25 ** 2), 0.8
    n_k, n_u, n_ph = 400, 400, 16
    K = gamma.ppf((np.arange(n_k) + 0.5) / n_k, 2.0) * T                 # flux-weighted Maxwellian: K exp(-K / T)
    u = u_lo + (u_b - u_lo) * (np.arange(n_u) + 0.5) / n_u
    KK, UU = (x.ravel() for x in np.meshgrid(K, u, indexing="ij"))
    D = c * KK * (1.0 - UU)
    phase = 2.0 * np.pi * (np.arange(n_ph) + 0.25) / n_ph
    dk = 2.0 * np.sqrt(D)[:, None] * np.cos(phase)[None, :] + c         # variance 2 D over the phases, drift c
    i_v = np.repeat(np.arange(len(KK)), n_ph)
    k0 = np.repeat(KK, n_ph)
    pitch = np.repeat(np.sqrt(UU / (1.0 - UU)), n_ph)
    o = ns.net_share_from_first_pass(k0, k0 + dk.ravel(), i_v, pitch, T, R, strips=(0.05, 0.1))
    F = u_b - u_lo
    bulk = 2.0 * c * (1.0 - 0.5 * (u_lo + u_b))                           # <K> = 2 T
    assert abs(o["flux_share_of_pitch_range"] - F) < 1e-12
    assert abs(o["bulk_J_per_pass"] / bulk - 1.0) < 3e-3                  # the drift adds c^2 / 2 to D; quantile grid
    assert abs(o["net_over_bulk_direct"] - c / bulk) < 3e-3
    assert o["net_over_bulk_direct_se"] < 1e-12                           # the same drift for every sample
    for du in (0.05, 0.1):
        boundary = u_b * c * (1.0 - u_b + 0.5 * du) / F                   # exact strip average of D / K
        assert abs(o["strips"][f"{du:g}"]["net_over_bulk"] - (1.0 - boundary / bulk)) < 3e-3
    assert o["heating_share_pitch_below_1"] > o["heating_share_pitch_above_1p5"]


def test_the_ensemble_must_end_at_the_loss_cone():
    import pytest

    k0 = np.ones(32)
    with pytest.raises(ValueError):
        ns.net_share_from_first_pass(k0, k0, np.repeat(np.arange(2), 16), np.ones(32), 1.0, 3.0)
