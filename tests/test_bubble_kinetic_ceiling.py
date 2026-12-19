"""Tests for scripts/bubble_kinetic_ceiling.py (T-135)."""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import bubble_kinetic_ceiling as b  # noqa: E402


@pytest.fixture(scope="module")
def points():
    return b.analyse(json.loads(b.IN_JSON.read_text()))


def test_braginskii_single_species():
    # pure deuterium, 1 keV, 1e20 m^-3, lnL 17: 9.33e17 / (n lnL) = 5.49e-4 s
    assert math.isclose(b.braginskii_check(), 9.33e17 / (1e20 * 17.0), rel_tol=5e-3)


def test_n_req_independent_of_field(points):
    for k in ("0", "8/3"):
        vals = [points[f"DHe3_50_50|B{B:g}|k{k}|gain3.33"]["N_req_D"] for B in b.BS]
        assert (max(vals) - min(vals)) / min(vals) < 0.10


def test_flow_law_reproduces_stored_T134(points):
    n = 0
    for p in points.values():
        for fr in p["flow_ratio"].values():
            assert fr["stored_T134"] is not None
            assert math.isclose(fr["ion_skin"], fr["stored_T134"], rel_tol=5e-4)
            n += 1
    assert n == 3 * len(points) and len(points) == 48


def test_mach_solver():
    N = math.exp(4.0) / 2.0                     # exp(M^2)/M at M = 2
    assert math.isclose(b.solve_mach(N), 2.0, rel_tol=1e-9)
    N3 = math.exp(1.5 * 4.0) / (math.sqrt(1.5) * 2.0)   # helium-3 form at M = 2
    assert math.isclose(b.solve_mach(N3, 1.5), 2.0, rel_tol=1e-9)
    assert b.solve_mach(2.0) is None            # below the minimum sqrt(2e) = 2.33
