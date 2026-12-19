"""T-284 screen: closed forms and the hand numbers of the T-281 note. CPU slot through the launcher."""
from pathlib import Path
import math
import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def sc():
    import os
    import sys
    import tempfile
    os.environ["OPENTRAP_HOME"] = tempfile.mkdtemp()
    sys.path.insert(0, str(ROOT/"scripts"))
    import t284_screen
    return t284_screen


def test_dip_closed_forms(sc):
    assert sc.e_conn() == pytest.approx(.0333, abs=5e-5)
    assert sc.e_flux_in() == pytest.approx(.01226, abs=2e-5)
    assert sc.e_mean_in() == pytest.approx(1.52, abs=.01)
    assert sc.convexity_floor() == pytest.approx(.0266, abs=1e-4)
    assert sc.ion_both_closed() == pytest.approx(.0212, abs=1e-4)
    assert sc.ion_pass(1., .3, both=True) == pytest.approx(sc.ion_both_closed(), abs=1e-9)
    assert sc.ion_pass(1., .3, d=0., both=True) == pytest.approx(1-math.sqrt(.94), abs=1e-9)
    assert sc.e_conn(0.) == pytest.approx(1-math.sqrt(.94), abs=1e-12)


def test_flat_passing_fuel(sc):
    for x, want in ((113/30, .0204963), (5.25, .0210230), (6., .0211142)):
        assert sc.ion_pass(x, .3) == pytest.approx(want, rel=2e-4)


def test_cohen_ratios_and_beam(sc):
    assert sc.ratio(120., 5.25, .83, "nu_half") == pytest.approx(9.54, abs=.01)
    assert sc.ratio(120., 6., .83, "nu_half") == pytest.approx(11.51, abs=.01)
    assert sc.ratio(60., 5.25, .83, "eq26") == pytest.approx(33.1, abs=.05)
    assert sc.ratio(60., 6., .83, "eq26") == pytest.approx(47.7, abs=.05)
    assert sc.ratio(60., 6., .3, "eq26") == sc.ratio(60., 6., .3, "nu_half")
    for x, want in ((5.25, 219.), (6., 246.)):
        assert (x+1)*30+x*30*.83/(5-.83) == pytest.approx(want, abs=1.)
    assert sc.rel_turn_ratio(820., 187.5) == pytest.approx(1.354, abs=1e-3)
    assert sc.rel_turn_ratio(820., 210.) == pytest.approx(1.400, abs=1e-3)


def test_limits(sc):
    assert sc.F_exch(5.25, .83, caps=False) == pytest.approx(1., abs=1e-9)
    for j in (0, 1):
        assert sc.clip(120., 5.25, .83, j, open_=True) == pytest.approx(1., abs=1e-9)
        assert 0 < sc.clip(120., 5.25, .83, j) < 1
    assert sc.P_V(5.25, .83, 30., .3) == 0.
    assert sc.thin(.02, sc.V_B, 3., 5.78)/sc.thin(.02, sc.V_B, 1.5, 5.78) == pytest.approx(4.)
    # note section 5: F about 0.022 / 0.020 to first order, P_V about 35 MW at 157.5 kV, 120 keV
    assert sc.F_exch(5.25, .83) == pytest.approx(.022, rel=.15)
    assert sc.F_exch(6., .83) == pytest.approx(.020, rel=.15)
    assert sc.P_V(5.25, .83, 120., .318) == pytest.approx(36., rel=.1)
    assert sc.V_P(.83) == pytest.approx(11.46, abs=.02) and sc.V_B == pytest.approx(84.9, abs=.1)
