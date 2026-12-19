"""T-360 plain-tandem rows: the T-356 extension (rows, fractions) and the T-358 driver's host and mask parameters."""
import importlib
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t356_alpha_waves as T  # noqa: E402
import t358_first_contact as F  # noqa: E402


def test_t356_unchanged_until_registered():
    importlib.reload(T)
    assert not set(T.T360_ROWS) & set(T.HOSTS) and len(T.units()) == 92
    T.t360_register()
    assert T.HOSTS["PT_S"] == dict(B=1.25, Te_keV=88.6134, R=20.)


def test_fractions_from_t350_proxy():
    fr = T.t360_fractions()
    s = fr["PT_S"]
    assert abs(s["p_fast_MPa"]-.365) < .005 and abs(s["p_fast_from_beta_MPa"]/s["p_fast_MPa"]-1) < 1e-4
    assert abs(s["E_mean_iso_keV"]-1890) < 15 and abs(s["frac_iso"]-.036) < .001
    for h, phi in (("PT_P", 80.3), ("PT_S", 137.), ("PT_F", 135.)):
        assert abs(fr[h]["ePhi_keV"]-phi) < .6
        assert fr[h]["frac_used"] == (fr[h]["frac_B"] if abs(fr[h]["frac_mine"]/fr[h]["frac_B"]-1) <= .1
                                      else fr[h]["frac_mine"])
    assert [u[0] for u in T.t360_units(fr)][:4] == ["PT_P"]*4 and len(T.t360_units(fr)) == 36


def test_masks():
    fr = {"PT_P": dict(src="R20_coincident", ePhi_keV=80.35), "PT_S": dict(src="R20_separated", ePhi_keV=136.8)}
    mp, ms = F.t360_mask("PT_P", fr), F.t360_mask("PT_S", fr)
    assert ms["rp"] == 3.07 and mp["rp"] == 20. and ms["rt"] == mp["rt"] == 20.
    assert F.escapes(920., 40., ms) and not F.escapes(990., 55., ms) and not F.escapes(195., 5., ms)   # (K_par, K_perp)
    assert F.escapes(960., 40., mp) and not F.escapes(860., 40., mp)        # W >= 20 K_perp + 160.7 = 960.7


def test_configure_slow_time_and_energy_scores():
    F.configure(1.25, 300., 5.)
    assert math.isclose(F.OM_A, 2*F.E*1.25/F.M_A) and F.L_PK == 300. and F.T_SLOW == 5.
    t30, t89 = F.slow_time(30., .5), F.slow_time(88.6134, .5-.036)
    assert 1.5 < t30 < 3.2 and t89 > 1.8*t30
    m = dict(rt=20., rp=3.07, phi_kV=136.8, Z=2)
    r = F.screen([], 88.6134, .464, 60, m, kind="exit")["base"]
    assert 0 < r["exit"] < 1 and math.isclose(r["E_out_hi"], r["E_out_lo"]) and r["E_out_hi"] < r["exit"]
    u, xf, xi = F.grid(60, 60)
    esc, sc, names, hv, top = F.targets(u, xi, m, 0., "exit")
    assert names == ("exit", "E_out_hi", "E_out_lo") and np.all(hv[2] <= hv[1]+1e-12) and top[1] > 1.6
    F.configure()
    assert math.isclose(F.OM_A, 2*F.E*3./F.M_A) and F.L_PK == 60. and F.T_SLOW == 2.30
