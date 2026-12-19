"""T-365 regressions: the T-353 gate (0.19027 a at 12 m, 15 T, full pockets) and the geometry reset."""
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t365_short_bends as G  # noqa: E402

BASE = G.T.baselines()


def test_gate_0p19027():
    G.set_radius(12.)
    h = G.T.host_312(15.)
    nrm = G.T.normalise(h, BASE, 1.)
    off = G.T.thin_string(h, G.T.weight(h, 1.), nrm["beta_leg"])["best_offset_over_a"]
    assert abs(off-G.GATE) < 1e-9


def test_radius_change_restores():
    t0 = G.r12.TOTAL
    G.set_radius(5.)
    assert abs(G.r12.LA-(5*math.pi+2*G.r12.SIG)) < 1e-12
    assert abs(G.r12.geometry()["total"]-G.r12.TOTAL) < 1e-9
    G.set_radius(12.)
    assert G.r12.TOTAL == t0 and G.r12.K0 == 1/12.


def test_closure_and_axis_classes():
    G.set_radius(5.)
    try:
        h = G.T.host_312(15.)
        assert G.closure_geom(h) < 1e-6
        # on the axis there is no single-arc well
        c = G.classes(h, nr=1, nth=4)
        assert c["single"]["mean"] < .2
    finally:
        G.set_radius(12.)


def test_half_turn_turns_pi():
    G.set_radius(6.9)
    try:
        h = G.T.host_312(18.)
        m = G.arcs_of(h, 1)[0]
        assert abs(float((h["sw"]*np.abs(h["k"])*m).sum())-math.pi) < 1e-6
    finally:
        G.set_radius(12.)
