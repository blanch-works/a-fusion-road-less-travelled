"""T-363 regressions: one per screen, each recovering its parent result."""
import json
import math
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t363_council19_screens as S  # noqa: E402

pytestmark = pytest.mark.skipif(not S.ARCH.exists(), reason="T-350 archive mirror not mounted")


def test_e1_rows_and_closure():
    out = S.e1()
    for h, p in (("P", 396.37676668), ("S", 762.0898961542077), ("F", 895.5644010581942)):
        row = out[f"row_{h}"]
        assert abs(row["P_ext"]-p) < 1e-6
        assert row["charge_closure"] < .01 and row["power_closure"] < .01
    assert abs(out["D3"]["mark_MWe"]-66.36) < .05
    assert abs(out["row_S"]["I_total_A"]-920.26) < .05
    assert out["H1"]["verdict"]["word"] == "FAILS"


def test_e4_c7_regression_and_price():
    host = S.arch()["hosts"]["frank"]
    r = S.c7_point_res(host, 27.5, 0., 5., .2)
    assert abs(r["P_ext"]-S.arch()["C7"]["kappa_0"]["P_ext"]) < 1e-6
    assert abs(S.c7_price(210.4417526247487)["M_USD_per_kg"]-8.957) < .005


def test_e4_h2_need():
    P_abs = 396.37676668+50.
    assert abs((1.86*P_abs-.14*(.2+.8*1.75)*3000.)/.86-184.1) < .2


def test_e5_fixed_point():
    m, r, a = S.parent("S")
    assert abs(S.with_rw(.8, lambda: S.L.ledger(m, a["T_e"], a["x"], .5, a["d"]))["P_ext"]-a["P_ext"]) < 1e-9
    assert S.L.R_W == .8
    assert abs(r["sync"]-48.155) < .01


def test_v2_floor():
    import t352_pulse_batch as PB
    q = S.a6_credit(PB, 1e6, .15, "theta", .9, 0., mua=2.55)["Q"]
    assert abs(q-9.738938390469935) < 1e-9


def test_v1_heavy20():
    import t352_pulse_batch as PB
    r = PB.a8_run(dict(PB.A8_BASE, travel=.05/20))
    assert abs(r["E_wall"]/1.170240069e12-1) < 1e-8
    assert abs(r["Q_driver_eta0.9"]-14.575) < .001


def test_e3_cx_rate():
    out = S.e3()
    assert abs(out["45keV"]["swaps_per_failed_atom"]-.833) < .001
    assert 5e-14 < out["sv_cx_m3_s"] < 2e-13


def test_e2_window_and_isotropy():
    assert abs((math.sqrt(.846)-math.sqrt(.776))/2-.0194) < 1e-4
    # zero scattering: nothing reaches the boundary
    assert S.e2_mc(500, 2e-3, 1463., 0., 403., 30., math.cos(math.radians(50)), math.sqrt(.776), 0) == 0.


def test_s1_unpolarised_machine():
    m1, m0 = S.spin_machine(1.), S.L.machine()
    assert abs(m1["V"]/m0["V"]-1) < 1e-12 and abs(m1["a"]/m0["a"]-1) < 1e-12
    _, _, a = S.parent("P")
    assert abs(S.L.ledger(m1, a["T_e"], a["x"], 0., a["d"])["P_ext"]-a["P_ext"]) < 1e-9


def test_bounds_and_c16():
    b = S.bounds()
    assert abs(b["V3"]["handoff_0.60"]["seat_MW"]-252.1) < .1
    assert abs(b["J4"]["dI_A"]-207.7) < .1
    c = S.c16()
    assert abs(c["kappa0"]["ratio"]-2.17) < .005 and abs(c["kappa0.5_coincident"]["ratio"]-1.50) < .005


def test_json_roundtrip():
    assert json.loads(json.dumps(S.verdict("OPEN", None, "x")))["word"] == "OPEN"
