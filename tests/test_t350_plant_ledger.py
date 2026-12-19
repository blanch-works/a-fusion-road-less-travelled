"""T-350 plant ledger: desk recovery, inherited constants, product arithmetic, bidirectional boundary."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))

import t350_plant_ledger as T  # noqa: E402


def test_desk_recovery_551_695_836():
    m = T.machine()
    for k, target in T.DESK.items():
        r = T.ledger(m, 90., 4.5, k, T.desk_d(4.5), mode="desk")
        assert abs(r["P_ext"]/target-1) <= .03, (k, r["P_ext"])


def test_desk_inputs_and_inherited_constants():
    assert abs(T.desk_d(4.5, 20.)/.0119-1) < .02
    assert abs(T.desk_d(3., 5.)/.0956-1) < .01
    assert abs(T.desk_d(2., 20.)/.24-1) < .02            # kill-round row 11 extrapolation
    for R, c in ((5., 496.), (10., 428.), (20., 372.)):
        assert abs(T.C_R(R)/c-1) < .01
    c, m = T.t3.constants(), T.machine()
    assert abs(m["D"]/c["D"]-1) < 1e-12 and abs(m["share"]-c["share"]) < 1e-9
    assert abs(m["e_pair"]-c["e_pair"]) < 1e-9 and abs(m["a"]/c["a"]-1) < 1e-12
    for Te in (45., 90.):
        assert abs(T.tx.exchange(T.N0, 30., Te)[0]*T.V0/1e6+T.t6.exchange_MW(dict(ref=T.REF), Te)) < 1e-9


def test_product_arithmetic():
    assert abs(T.PF0/T.h2_b4_pmax(8.)-2.879) < .002      # H2: Q > 2.88 at M = 8
    assert abs(T.h2_b4_pmax(6.)-789.5) < 1.              # B4: P_abs <= 789 MW at M = 6
    assert abs(T.m_needed(T.h2_b4_pmax(8.))-8.) < 1e-12
    r = dict(P_ext=807., P_beam_incident=155.)
    assert abs(T.a5(r, 0.)[0]-2652.45/2400.) < 1e-3       # A5's own numbers
    assert abs(T.d3(3000/5.296)["net_import_MWe"]) < 1.   # D3 neutral at Q 5.30
    assert abs(T.tritium_kg_y(3000., .3, .7)-35.3) < .3
    assert abs(T.tritium_kg_y(25., 1., 1., 3.65)-6.76) < .05
    assert abs(T.c10_mark()-.2703) < .001


def test_bidirectional_boundary_small_mesh():
    mesh = (28, 40, 5, 8)
    K, _, _ = T.ts.operator(("D", 20., 2.), mesh, 20.)
    A, _, _ = T.return_operator("D", 20., 20., 2., mesh, 0., 1.)
    assert abs(K-A).max() <= 1e-12*abs(K).max()
    assert abs(T.bidir("D", 20., 20., 2., mesh, 1., 1.)["lam"]) < 1e-9
    b = [T.bidir("D", 20., 20., 2., mesh, r, .5) for r in (0., .5, .9)]
    assert b[0]["lifetime_tau0"] < b[1]["lifetime_tau0"] < b[2]["lifetime_tau0"]
    for x in b[1:]:
        assert abs((x["out_rate"]-x["return_rate"])/x["lam"]-1) < 1e-6


def test_dd_ledger_sane():
    m = T.dd_machine(60., 4.8e19)
    r = T.dd_ledger(m, 90., 3., 0., 1/T.tau_s(dict(x=[2., 6.], D=dict(lifetime=[50., 4000.]),
                                                  T=dict(lifetime=[50., 4000.])), "D", 3., 60., 4.8e19))
    assert 0 < r["Q_DD"] < 10 and .45 < r["branch_p"] < .55 and r["P_fus"] > 0
