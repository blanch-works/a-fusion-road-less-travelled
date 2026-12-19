"""T-339 stage 1-2: CPU tests of the field, units, Hamiltonian structure, certificate, quadrature control and strip
tables (the GPU gates run under the launcher)."""
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t339_qh_control as m  # noqa: E402


def test_units_and_normalisation():
    assert abs(m.J_analytic(2)-m.J_quad(2)) < 1e-10
    assert abs(m.J_analytic(1)-m.J_quad(1)) < 1e-10
    assert abs(m.J_analytic(2)-1.011) < 1e-3
    lab = m.norm("lab")
    assert abs(lab["a"]-1.406) < 1e-3 and abs(lab["R"]-11.25) < 1e-2
    V = 4*math.pi**2*lab["G"]*lab["psi_a"]*m.J_analytic(2)/lab["Bc"]**2
    assert abs(V/444-1) < 1e-12
    assert abs(lab["Bc"]*m.J_analytic(1)/m.J_analytic(2)-5.86) < 1e-12
    lp = m.norm("lp")
    assert abs(lp["R"]-13.6) < 1e-12 and abs(lp["D"]-2.76) < 1e-12


def test_rhs_is_hamiltonian():
    nm = m.norm("lp", delta=.03)
    nm["ph1"], nm["ph2"] = -2e4, 5e3
    sp = m.species_alpha(m.E_LP)
    rng = np.random.default_rng(1)
    for _ in range(20):
        s = rng.uniform(.05, .9)
        c, z = rng.uniform(0, 2*math.pi, 2)
        x, y = m.xy(s, c)
        st, mh, H = m.init_state(nm, sp, [x], [y], [z], [rng.uniform(-1, 1)])
        Y, mu = st[0, :4], st[0, 4]
        f = np.array(m.rhs_host(0, Y, mu, mh[0], nm))
        g = np.zeros(4)
        for j in range(4):
            e = np.zeros(4)
            h = 1e-6
            e[j] = h
            g[j] = (m.H_host(Y+e, mu, mh[0], nm)-m.H_host(Y-e, mu, mh[0], nm))/(2*h)
        ham = np.array([-g[1]/2, g[0]/2, g[3], -g[2]])
        assert np.allclose(f, ham, rtol=1e-6, atol=1e-6*np.abs(f).max())


def test_certificate_bound():
    nm = m.norm("lp")
    sp = m.species_alpha(m.E_LP)
    st, mh, H = m.init_state(nm, sp, [.5], [0.], [0.], [.3])
    c = m.certificate(nm, sp, st, mh)
    assert abs(c["generic_bound"]-.366) < .002 and c["generic_smax"] < .62


def test_strip_tables_balance():
    e, M, K, lam_c = m.strip_tables(256, 2048)
    assert abs(lam_c-.8435) < 1e-3
    assert abs(M.sum()-1) < 1e-12 and np.all(M > 0)
    for f in (lam_c-.01, lam_c, lam_c+.01):
        assert np.min(np.abs(e-f)) < 1e-15
    import t307_alpha_band as band
    up, dn = band.rates_from(M, K, e)
    assert np.max(np.abs(M[:-1]*up[:-1]-M[1:]*dn[1:])/(M[:-1]*up[:-1])) < 1e-12
    S = m.generator_survival(e, M, K, lam_c, (0., .01))
    hits = M[(e[:-1] >= lam_c-.01-1e-12) & (e[:-1] < lam_c+.01-1e-12)].sum()
    assert abs(S[0]-(1-hits)) < 1e-12 and S[1] < S[0]


def test_quadrature_period_against_dop853():
    """Item 5: the radial period by quadrature equals the s-oscillation period of an independent DOP853 orbit."""
    from scipy.integrate import solve_ivp
    nm = m.norm("lp")
    sp = m.species_alpha(m.E_LP)
    st, mh, H = m.init_state(nm, sp, [-.7], [.1], [0.], [.05])
    pr = m.edge_prediction(nm, sp, st[0], mh[0])
    assert not pr["hits"] and pr["root_residual"] < 1e-10
    P = pr["period"]
    sol = solve_ivp(m.rhs_host, (0, 3.2*P), st[0, :4], method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True,
                    args=(st[0, 4], mh[0], nm), events=None)
    t = np.linspace(0, 3.2*P, 200001)
    Y = sol.sol(t)
    s = Y[0]**2+Y[1]**2
    assert abs(s.max()-pr["hi"]) < 1e-6 and abs(s.min()-pr["lo"]) < 1e-6
    k = np.nonzero((Y[1][:-1] < 0) & (Y[1][1:] >= 0))[0]
    assert len(k) >= 3
    tc = t[k]-Y[1][k]*(t[k+1]-t[k])/(Y[1][k+1]-Y[1][k])
    assert abs(np.diff(tc).mean()/P-1) < 1e-4


def test_legendre_exact_row():
    r = m.legendre_row(np.full(1000, .5), 0.)
    assert abs(r["P1_exact"]-.5) < 1e-15 and abs(r["P2_exact"]+.125) < 1e-15
