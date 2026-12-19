"""Synthetic checks for the N09 arithmetic, independent of the saved histories."""
import importlib
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def audit(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    return importlib.import_module("t161_transport_audit")


def test_regression_and_degeneracy(audit):
    result = audit.regression([1e-5, 2e-5, 4e-5], [9e-4, 8e-4, 6e-4])
    assert result == pytest.approx(dict(intercept=.001, slope=-10, r2=1, n=3))
    with pytest.raises(ValueError):
        audit.regression([1, 1], [2, 3])


def test_cic_power_axis_mode_partial_bin(audit):
    # Only (1,0) and (0,1) in this shell, half of the bin is in the band.
    got = audit.cic_bounds([.75, 1.25], [2.0], 8, 2*np.pi, [1.0, 2.0])
    axis = (np.sin(np.pi/8)/(np.pi/8))**4
    assert got == pytest.approx([axis, axis])


def test_cic_bounds_mixed_modes_and_bad_input(audit):
    limits = audit.cic_bounds([.8, 1.5], [1.0], 8, 2*np.pi, [.8, 1.5])
    assert limits == pytest.approx([np.sinc(1/8)**8, np.sinc(1/8)**4])
    for bins, power in [([.1, .3], [1]), ([.8, 1.5], [-1]), ([.8, 1.5], [np.nan])]:
        with pytest.raises(ValueError):
            audit.cic_bounds(bins, power, 8, 2*np.pi, [.1, 1.5])
