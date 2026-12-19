"""T-377 P0 controls as tests (CPU only, no GPU): sealed operator, filed lifetimes, the zero-barrier cone, stepper and
switch bookkeeping, and the price plumbing on a synthetic unpulsed state."""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t377_pulsed_purge as P  # noqa: E402
import t350_plant_ledger as PL  # noqa: E402


@pytest.fixture(scope="module")
def f():
    return P.filed()


def test_row_P_ledger_reproduced(f):
    assert f["gate"]["P_ext"] <= 1e-7 and f["gate"]["d"] <= 1e-7
    assert abs(f["x"]-80.35/30) < 1e-3 and abs(f["P_H"]-.76719) < 1e-4
    # T-350's V2 holds both plugs (4pi/3 0.25^2 6.51 4.5 = 7.67 m3 = 2 x 3.83 m3 per plug at the T-285 reference),
    # so the pair holds ~107 N (20/R) MJ and one end 183 MJ, of which 156 MJ is refilled (kill round hand numbers).
    assert abs(4*math.pi/3*.25**2*6.51*4.5/2-3.83) < .01
    assert abs(2*f["U"]/(107*f["beam"]["N"])-1) < .02
    assert abs(f["U"]-183) < 3 and abs(f["dU"]-156) < 3
    assert abs(f["dU"]-f["U"]*(1-1/f["ratio"])) < 1e-9


@pytest.mark.parametrize("ms", P.MESHES)
def test_zero_barrier_cone_one_pitch_bin(ms):
    for sp in ("D", "He"):
        assert abs(P.Field(sp, 0., ms).lost-P.CONE) <= 1/ms[1]


def test_closed_lifetimes_mesh1(f):
    import json
    t350 = json.loads(P.T350J.read_bytes())["hosts"]["R20_coincident"]
    for sp in ("D", "T"):
        for i, x in enumerate(t350["x"][:2]):
            tau, _ = P.Field(sp, x, P.MESHES[1]).principal()
            assert abs(tau/t350[sp]["mesh"][i][1]-1) <= .01
    he = json.loads(P.T362J.read_bytes())["rows"]["P"]["mesh1"]["principal"]
    tau, _ = P.Field("He", 2*f["x"], P.MESHES[1]).principal()
    assert abs(tau/he-1) <= .01


def test_face_sinks_match_operator(f):
    for sp in P.SPECIES:
        for x in (0., f["x"]):
            assert P.Field(sp, P.SPECIES[sp]["Z"]*x, P.MESHES[0]).face_closure <= 1e-9


def test_switch_sequence_closure(f):
    c = P.switch_closure(f, P.MESHES[0])
    assert c["worst"] <= 1e-3
    assert c["D"]["lump"] > 0 and c["He"]["added"] > 0


def test_stepper_principal_decay():
    F = P.Field("D", 2., P.MESHES[0])
    tau, v = F.principal()
    y = v/(F.sv @ v)
    n = P.MESHES[0][3]
    lu = F.lu(1/n)
    steps = int(round(tau*n))
    for _ in range(steps):
        y = 2*lu.solve(y)-y
    assert abs((F.sv @ y)/math.exp(-steps/n/tau)-1) <= 1e-3


def test_ramp_and_phases(f):
    assert P.x_ramp(f, 0.) == 0. and abs(P.x_ramp(f, P.T_RAMP)-f["x"]) < 1e-12
    for case, c in P.CASES.items():
        for v in ("square", "ramp"):
            ph = P.phases(f, case, v, P.NLEV)
            assert abs(sum(p[2] for p in ph)-c["period"]) < 1e-12
            assert all(a[1] <= b[1] for a, b in zip(ph[:-1], ph[1:]))          # barrier never falls after opening


def test_y_vec_matches_ledger(f):
    for j in np.geomspace(.03, 3., 17):
        assert abs(P.y_vec(j, f["T_e"], f["m"])/PL.y_of(j, f["T_e"], f["m"])-1) <= 1e-6


def test_spread_conserves():
    g = P.grid("A2", "ramp")
    for rel, delay in P.RELEASE:
        for both in (False, True):
            assert abs(P.spread(g, 2.5, rel, delay, both).sum()-2.5) < 1e-12


def test_price_of_unpulsed_state_is_the_ledger_plus_plug_terms(f):
    """Steady thermal He exit at a P_H, fuel at its closed rate, no lumps: the price must be the filed P_ext + the
    anchor + the refill + the open-plug beam/drag change, nothing else."""
    case, T = "A2", P.CASES["A2"]["period"]
    m, r0 = f["m"], f["r0"]
    A = m["D"]*((1+2*f["x"])*PL.T_I-45.)*f["P_H_ledger"]
    he = np.array([[0., T, m["a"]*f["P_H"]*T, 1.*T, A/m["K"]*T, .04, .1, m["a"]*f["P_H"]*T]])
    fuel = np.array([[0., T, .08*T, .3*T, 0., 1., 1.5, .08*T]])
    unit = dict(recs={"D": fuel, "T": fuel, "He": he}, lumps={sp: [0., 0.] for sp in P.SPECIES},
                base={"D": dict(loss=.08, lossE=.3), "T": dict(loss=.08, lossE=.3)})
    got = P.price(f, unit, "square", case)
    frac, rho = P.CASES[case]["open"]/T, 1/f["ratio"]
    expect = (r0["P_ext"]+P.ANCHOR+f["dU"]/T-r0["P_beam"]/2*(1-rho**2)*frac
              + (r0["drag"]-r0["plug_rad"])/2*(1-rho**2)*frac)
    assert abs(got["P_total"]-expect) < .05
    assert abs(got["sinks"]["ion_deficit"]) < 1e-9
