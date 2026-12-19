"""T-345: burn inversion and independent pair rate, logs, pitch regression, geometry means, ledger closure."""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t345_dense_line as D  # noqa: E402


def test_burn_inverse_and_pair_rate():
    for n in (1e23, 5e23):
        for q in (10., 20.):
            t = D.q_time(n, q)
            ref = D.burn(n, D.TKEV, 2*D.TKEV, t)
            assert abs(ref["Q_fill"]/q-1) < 1e-12
            f, qq = D.pair_rate(n, t)
            assert abs(f/ref["fraction_burned"]-1) < 1e-6 and abs(qq/q-1) < 1e-6


def test_circle_fraction():
    for k in (.2, .5, .9):
        assert abs(D.circle(k)-(math.pi*k/2-2*k*k/3)) < 1e-10
    assert abs(D.circle(1-1e-9)-D.circle(1+1e-9)) < 1e-6
    assert D.circle(50.) > .99


def test_period_means_and_field_energy():
    g = D.magnet_period(1e23, .15, 1., 32)
    assert abs(g["inv_b"]-1/math.sqrt(2)) < 1e-12 and abs(g["b2"]-19/8) < 1e-12
    assert abs(g["WB_over_W"]-6.50) < .02


def test_tau_and_pitch_regressions():
    import t293_orbits as t293
    t246 = D.t246.transport(.1, 5., 1e6)["ion_tau_s"]
    ours = D.tau_i(D.t246.N, 20., D.t246.KT)*math.sqrt(D.t246.MI/D.MI)
    assert abs(ours/t246-1) < 1e-12
    for s in "DT":
        sp = t293.species(s)
        lam293 = sp["v"]/sp["nu_pk"]*(t293.N_PK/5e19)
        assert abs(D.pitch(s, 5e19, 30*D.fuel.KEV, 20.)/lam293-1) < .05


def test_wall_hand_number():
    n, a = 1e23, .15
    b = D.b_of_beta(n, 10)
    qt = n*D.TJ*float(D.chi(n, b, 17, 17))/a*D.q_time(n, 10)
    assert abs(qt/2.3e6-1) < .05


def test_no_refuel_recovers_t240_and_closes():
    n, t, vol = 1e23, D.q_time(1e23, 10), 1.
    w = 3*n*D.TJ*vol
    nr = D.no_refuel(n, t, 1e30, 5, w, vol, 0., .7)
    assert abs(nr["Y"]/w/10-1) < 1e-6 and nr["closure"] < 1e-6
    nr = D.no_refuel(n, t, t, 5, w, vol, 1e9, .7)
    assert nr["closure"] < 1e-6 and nr["Y"] < 10*w


def test_one_row():
    r = D.row_calc(1e23, .15, 1., 32, 15.)
    assert r["closure_max"] < 1e-6 and r["no_refuel"]["closure"] < 1e-6
    r64 = D.row_calc(1e23, .15, 1., 32, 15., nodes=64)
    assert max(abs(x/y-1) for x, y in zip(r64["reference"]["ratio"], r["reference"]["ratio"])) < .01
    assert r["reference"]["ratio"][0] < r["reference"]["ratio"][1] < r["reference"]["ratio"][2]
