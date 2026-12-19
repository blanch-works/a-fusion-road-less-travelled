"""T-355 screens: closed forms, gates and limits (CPU, seconds)."""
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t355_council18_screens as s  # noqa: E402


def test_tensor_limit_and_alignment():
    from t327_polarised_alphas import pitch_density
    g = lambda xi, q: float(pitch_density(xi, 0., q, 0.))
    assert abs(g(1., -1.)/g(0., -1.)-2.) < 1e-12
    assert abs(g(1., -2.)/g(0., -2.)-4.) < 1e-12
    q = -4/7
    assert abs(g(1., q)/g(0., q)-1.5) < 1e-12


def test_breit_rabi_limits():
    # tritium at zero field: full transfer at the peak, one half on time average
    t, pops, avg = s.transfer("T", 0.)
    assert abs(avg[0]-.75) < 1e-9 and abs(avg[1]-.25) < 1e-9
    assert s.vector("T", pops).max() > .999
    # deuterium: one polarised electron cannot push d above 2/3 at any field
    for B in (-.0039, 0., .01):
        _, p, _ = s.transfer("D", B)
        assert s.vector("D", p).max() <= 2/3+1e-9
    # high-field neutraliser keeps the nuclear state
    R = s.return_matrix("T", 3.)
    assert R[0, 0] > .999


def test_return_balance_recovers_t333():
    import t333_spin_supply as t
    for h, P in ((.8, .9), (.5, .8)):
        ref = t.balance(h, P, P)["G"]
        RD = h*np.outer(t.d_source(P), np.ones(3))+(1-h)*np.full((3, 3), 1/3)
        RT = h*np.outer(t.t_source(P), np.ones(2))+(1-h)*np.full((2, 2), .5)
        ours = s.balance_return(t.d_source(P), t.t_source(P), RD, RT, 1.)["G"]
        assert abs(ours-ref) < 1e-10


def test_pitch_ceiling_closed_form():
    c = s.ceiling(25/3, 4.15/3)
    assert abs(c["K_par_needed"]-(400-40/(4.15/3))) < 1e-6
    assert abs(c["fraction"]-(1-math.sqrt(c["K_par_needed"]/3520))) < 1e-12
    z = s.ceiling(25/3, 4.15/3, phi_kv=0.)
    assert abs(z["K_par_needed"]-400*(1-3/25)) < 1e-6


def test_rotor_turning_points_and_invariants():
    w = s.boris_check(n=3)
    assert w["H"] < 1e-7 and w["P"] < 1e-7 and w["r"] < 1e-4


def test_fermi_and_muon_arithmetic():
    ne = s.ne_for_EF(30.)
    assert abs(s.fermi(ne)[2]-30.) < 1e-9
    ke, _ = s.mean_ke(1e30)                       # non-relativistic limit: 0.6 E_F
    assert abs(ke/s.fermi(1e30)[2]-.6) < 1e-3
    lam0 = 1/2.1969811e-6
    assert abs(1/(.0012+lam0/(lam0/(1/400-.0012)))-400) < 1e-9
