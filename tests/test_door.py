"""Tests of scripts/check_stage3a_door.py: acceptance A1-A5 (full orbit of one coil transit), the RF-off control
and the ledger closure of part B (kick-map Monte Carlo), and the wave-off conservation of part C (one bounce)."""
from __future__ import annotations

import importlib.util
import math
from pathlib import Path

import numpy as np
import pytest

_PATH = Path(__file__).resolve().parents[1] / "scripts" / "check_stage3a_door.py"


@pytest.fixture(scope="module")
def door():
    spec = importlib.util.spec_from_file_location("check_stage3a_door", _PATH)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


KS = (0.1, 0.3, 0.5, 2.5)


def _he_batch(door, Ks=KS, direction=+1):
    q = np.empty(len(Ks)); m = np.empty(len(Ks)); v = np.empty(len(Ks))
    for i, K in enumerate(Ks):
        q[i], m[i], v[i] = door._entry("He", K)
    return q, m, direction * v


def _run(door, q, m, v, spp=200, env=0, L=4.0, B=2.0, u0=None):
    n = q.size
    return door.transit_full_orbit(q, m, np.full(n, B), np.full(n, L), np.full(n, 5e4), np.full(n, env, int), v,
                                   u0=u0, spp=spp)


@pytest.fixture(scope="module")
def outward(door):
    q, m, v = _he_batch(door)
    return q, m, v, _run(door, q, m, v)


# ------------------------------------------------------------------------------------------------ part A
def test_chair_quadrature_reproduces_ledger_values(door):
    vals = [door.chair_kick("He", K, 2.0, 4.0) for K in KS]
    assert [round(x) for x in vals[:3]] == [14, 11, 9]
    assert round(vals[3], 1) == 3.2
    assert door.chair_kick("p", 0.3, 2.0, 4.0) < 1e-4
    b2 = [door.chair_kick("B11", K, 2.0, 4.0) for K in (0.1, 0.3, 0.6, 1.0)]
    b3 = [door.chair_kick("B11", K, 3.0, 4.0) for K in (0.1, 0.3, 0.6, 1.0)]
    assert 6.5 < min(b2) and max(b2) < 10.5
    assert 0.15 < min(b3) and max(b3) < 1.7


def test_A1_full_orbit_equals_transit_integral(door, outward):
    """A1: within 1% of the quadrature that includes the wave's magnetic field (Doppler factor (1 - k v/omega));
    the chair's quadrature (no B1) differs by exactly that factor squared, so A1 as specified fails by 3.5-7%."""
    q, m, v, r = outward
    fo = 0.5 * m * np.abs(r["u"]) ** 2 / door.KEV
    quad = np.array([door.kick_quad("He", K, 2.0, 4.0, doppler=True) for K in KS])
    chair = np.array([door.chair_kick("He", K, 2.0, 4.0) for K in KS])
    assert np.all(np.abs(fo / quad - 1) < 0.01)
    dopp = (1 - door.K_PAR * v / r["om"]) ** 2
    assert np.all(np.abs(fo / (chair * dopp) - 1) < 0.01)
    assert np.all(np.abs(fo / chair - 1) > 0.03)      # the recorded discrepancy, not a pass of A1-as-written


def test_A1_law_matches_quadrature_both_envelopes(door):
    for env in ("sin2", "gauss"):
        for sp in ("He", "p", "B11"):
            for d in (+1, -1):
                a = door.kick_quad(sp, 0.3, 2.0, 4.0, env=env, direction=d)
                b = door.law_dK1(sp, 0.3, 2.0, 4.0, env=env, direction=d)
                assert abs(b / a - 1) < 1e-3, (env, sp, d, a, b)


def test_transit_functions_against_quadrature(door):
    x = np.array([-300.0, -40.0, -6.3, -1.0, 0.0, 1e-9, 2 * math.pi, 3.0, 12.5, 77.0, 900.0])
    s = np.linspace(0, 1, 400001)
    for xi, Fi in zip(x, door.F_sin2(x)):
        ref = abs(np.trapezoid(np.sin(np.pi * s) ** 2 * np.exp(1j * xi * s), s))
        assert abs(Fi - ref) <= 1e-6 * max(ref, 1e-6), (xi, Fi, ref)
    sg = np.linspace(-6, 6, 400001)   # in units of sigma
    for xi, Fi in zip(x[:9], door.F_gauss_exact(x[:9])):
        kap = xi / door.GAUSS_FWHM_DIV      # kappa sigma
        ref = abs(np.trapezoid(np.exp(-0.5 * sg ** 2) * np.exp(1j * kap * sg), sg)) / door.GAUSS_FWHM_DIV
        assert abs(Fi - ref) <= 1e-6 * max(ref, 1e-8), (xi, Fi, ref)
    xx = np.linspace(-50, 50, 1001)
    assert np.max(np.abs(door.F_gauss(xx) - door.F_gauss_exact(xx))) < 1e-6


def test_A2_linearity(door):
    q, m, v = door._entry("He", 0.3)
    r0 = _run(door, np.array([q]), np.array([m]), np.array([v]))
    dk1 = 0.5 * m * abs(r0["u"][0]) ** 2 / door.KEV
    nph = 64
    for Kp in (5.0, 20.0):
        u0 = math.sqrt(2 * Kp * door.KEV / m) * np.exp(2j * math.pi * np.arange(nph) / nph)
        r = _run(door, np.full(nph, q), np.full(nph, m), np.full(nph, v), u0=u0)
        d = r["dKperp"] / door.KEV
        assert abs(d.mean() / dk1 - 1) < 0.02
        assert abs(d.std() / math.sqrt(2 * Kp * dk1) - 1) < 0.02


def test_A3_energy_and_parallel_share(door, outward):
    q, m, v, r = outward
    assert np.all(np.abs(r["dK"] - r["work"]) <= 1e-6 * np.abs(r["dK"]))
    ratio = r["dKpar"] / r["dK"]
    assert np.all(np.abs(ratio / (door.K_PAR * v / r["om"]) - 1) < 0.05)


def test_A4_half_step(door, outward):
    q, m, v, r = outward
    r2 = _run(door, q, m, v, spp=400)
    a = np.abs(r["u"]) ** 2
    b = np.abs(r2["u"]) ** 2
    assert np.all(np.abs(b / a - 1) < 0.002)


def test_A5_inward_transit(door):
    q, m, v = _he_batch(door, direction=-1)
    r = _run(door, q, m, v)
    fo = 0.5 * m * np.abs(r["u"]) ** 2 / door.KEV
    quad = np.array([door.kick_quad("He", K, 2.0, 4.0, direction=-1) for K in KS])
    assert np.all(np.abs(fo / quad - 1) < 0.01)
    # the inward transit is a different kick from the outward one
    out = np.array([door.kick_quad("He", K, 2.0, 4.0, direction=+1) for K in KS])
    assert np.all(np.abs(quad / out - 1) > 0.02)


def test_gauss_envelope_full_orbit(door):
    q, m, v = door._entry("B11", 0.3)
    r = _run(door, np.array([q, q]), np.array([m, m]), np.array([v, -v]), env=1)
    fo = 0.5 * m * np.abs(r["u"]) ** 2 / door.KEV
    quad = [door.kick_quad("B11", 0.3, 2.0, 4.0, env="gauss", direction=d) for d in (+1, -1)]
    assert np.all(np.abs(fo / np.array(quad) - 1) < 0.01)


# ------------------------------------------------------------------------------------------------ part B
def _ions(door, sp, W, mu, B=2.0, L=4.0, env=0, E0=5e4, dfix=np.nan, revisit=False):
    n = W.size
    Z, A = door.SP[sp]
    return dict(Z=np.full(n, Z), m=np.full(n, A * door.AMU), B_b=np.full(n, B), L=np.full(n, L),
                env=np.full(n, env), E0=np.full(n, E0), dfix=np.full(n, dfix), W=W, mu=mu,
                revisit=np.full(n, revisit), pop=np.zeros(n, int))


def test_B_rf_off_control(door):
    rng = np.random.default_rng(3)
    # helium: nothing trapped, nothing pumped; the 2.5 MeV helium goes over the plug, the 0.3 MeV circulates
    W, mu = door.he_source(0.3, "full", 64, rng)
    o = door.simulate(_ions(door, "He", W, mu, E0=0.0, revisit=True), rng, t_max=2e-3)
    assert not o["trapped_ever"].any() and np.all(o["P"] == 0)
    assert np.allclose(o["circ"], 1.0)
    W, mu = door.he_source(2.5, "full", 64, rng)
    o = door.simulate(_ions(door, "He", W, mu, E0=0.0, revisit=True), rng, t_max=2e-3)
    assert np.allclose(o["lost"], 1.0)
    # fuel: no strip, nothing trapped, plug loss equals the analytic value
    for sp in ("p", "B11"):
        pd = door.fuel_population(sp, 2.0, 4.0, 0.0, "sin2", 100, 4000, rng)
        assert pd["sA"] == 0.0
        o = door.simulate(_ions(door, sp, pd["W"], pd["mu"], E0=0.0), rng)
        assert not o["trapped_ever"].any() and np.all(o["P"] == 0)
        P, Pe = door.stratified(o["lost"][:, 0], pd["w"], pd["stratum"], pd["sA"], pd["sB"])
        ref = door.plug_loss_analytic(sp, 2.0)
        assert abs(P - ref) < 4 * Pe + 1e-3 * ref, (sp, P, Pe, ref)
        assert np.allclose(o["lost"] + o["ret"], 1.0)


def test_B_ledger_closure(door):
    rng = np.random.default_rng(4)
    ions = []
    W, mu = door.he_source(0.5, "edge", 64, rng)
    oh = door.simulate(_ions(door, "He", W, mu, E0=1e4, revisit=True), rng, t_max=3e-3,
                       tgrid=np.geomspace(1e-6, 3e-3, 50))
    tot = oh["P"] + oh["lost"] + oh["ret"] + oh["circ"]
    assert np.max(np.abs(tot - 1)) < 1e-12
    assert oh["P"].sum() > 0
    # the cumulative pumped weight at the last grid time equals the pumped total
    assert np.allclose(oh["cdf"][0, -1], oh["P"].sum(axis=0), rtol=1e-12, atol=1e-12)
    for sp, kw in (("B11", dict(E0=5e4)), ("p", dict(E0=0.0, dfix=1e-4))):
        pd = door.fuel_population(sp, 2.0, 4.0, kw["E0"], "sin2", 300, 300, rng, dfix=kw.get("dfix"))
        o = door.simulate(_ions(door, sp, pd["W"], pd["mu"], **kw), rng, t_max=3e-3)
        tot = o["P"] + o["lost"] + o["ret"] + o["circ"]
        assert np.max(np.abs(tot - 1)) < 1e-12
        s = sum(door.stratified(o[k][:, j], pd["w"], pd["stratum"], pd["sA"], pd["sB"])[0]
                for k in ("P", "lost", "ret", "circ") for j in (2,))
        assert abs(s - 1) < 1e-12
        # the strip holds every ion that can be trapped
        assert not np.any(o["trapped_ever"] & (pd["stratum"] == 1))


def test_B_pump_weights_match_explicit_pumping(door):
    """The weighted pump equals the analytic survival exp(-n t_b / tau) for ions held without kicks."""
    rng = np.random.default_rng(7)
    n = 4000
    W = np.full(n, 0.3e6 * door.E)
    mu = (W + 30e3 * door.E) / door.B_T          # trapped from the start (passing visit is skipped)
    o = door.simulate(_ions(door, "He", W, mu, E0=0.0, revisit=True), rng, taus=(1e-4,), t_max=2e-3)
    # no kicks: deterministic bounce time, trapped forever after the first visit closes the throat
    Kpar = W[0] - mu[0] * 2.0 + 2 * door.E * 0.30e6
    v = math.sqrt(2 * Kpar / (door.SP["He"][1] * door.AMU))
    tb = 2 * (4.0 + door.LB_EXTRA) / v
    nb = math.ceil(2e-3 / tb) - 1       # pumped bounces (the first event is the trapping visit)
    expect = 1 - math.exp(-nb * tb / 1e-4)
    assert abs(o["P"][:, 0].mean() - expect) < 1e-9


# ------------------------------------------------------------------------------------------------ part C
def test_C_wave_off_one_bounce(door):
    rng = np.random.default_rng(5)
    q = [2 * door.E, 5 * door.E]
    m = [door.SP["He"][1] * door.AMU, door.SP["B11"][1] * door.AMU]
    W = [0.3e6 * door.E, 0.6e6 * door.E]
    r = door.orbit_bounces(None, W, q, m, 2.0, 4.0, [0.0, 0.0], 1, rng, log=lambda s: None)
    assert np.all(r["status"] == 1)
    assert np.all(np.abs(r["W"][:, 1] / r["W"][:, 0] - 1) < 1e-8)
    assert np.all(np.abs(r["mu"][:, 1] / r["mu"][:, 0] - 1) < 0.01)


# ------------------------------------------------------------------------------------------------ part D
def test_D1_no_scattering_is_part_B(door):
    """D1: with f_b = 0 part D (strip, population, simulate_coll) gives exactly part B's result for the same case
    and seed: the RF-off control (nothing trapped, nothing pumped) and an RF case where fuel is trapped."""
    r = door.check_D1(nA=150, nB=150, t_max=3e-3, configs=door.D_CONFIGS[:1],
                      extra=(("B2_L4_sin2_5e4", 2.0, 4.0, "sin2", 5e4),))
    assert r["pass"], r["rows"]
    assert r["rf_off_nothing_trapped_or_pumped"]
    rf = [x for x in r["rows"] if x["case"] == "B2_L4_sin2_5e4"]
    assert any(x["n_trapped"] > 0 for x in rf) and any(x["P_sum"] > 0 for x in rf)


def test_D2_kick_keeps_W_and_bounds(door):
    r = door.check_D2(n=20000)
    assert r["pass"], r["rows"]
    # inside the simulation: W of RF-off ions untouched, 0 <= K_perp_b <= K_b after every kick
    rng = np.random.default_rng(21)
    pd = door.fuel_population("B11", 2.0, 4.0, 0.0, "sin2", 1500, 100, rng,
                              wid_fn=door.strip_fn_D("B11", 2.0, 4.0, 0.0, "sin2", 0.03, 3.0))
    ions = door._ions_D("B11", pd, 2.0, 4.0, "sin2", 0.0, 0.5 * door.scat_coef("B11", 0.03, 3.0))
    o = door.simulate_coll(ions, rng, taus=(1e-4,), t_max=2e-3)
    assert o["diag"]["pass_scatter_kicks"] > 0
    assert o["diag"]["max_rel_dW_rf_off"] <= 1e-12
    assert o["diag"]["kperp_over_Kb_min"] >= 0.0 and o["diag"]["kperp_over_Kb_max"] <= 1.0 + 1e-14


def test_D3_rate_and_scaling(door):
    nu = float(door.nu_perp("p", 300.0 * door.KEV, 0.03, 1.0))
    assert abs(nu / 0.108 - 1) < 0.01
    r = door.check_D3()
    assert r["pass"] and r["sigma2_over_fb_s_tpass_spread"] < 1e-12
    W, mu = 300.0 * door.KEV, 0.5 * 300.0 * door.KEV / door.B_T
    s0 = float(door.sigma2_pass("p", W, mu, 2.0, 4.0, 0.03, 1.0))
    assert abs(float(door.sigma2_pass("p", W, mu, 2.0, 4.0, 0.003, 1.0)) / s0 - 0.1) < 1e-12
    assert abs(float(door.sigma2_pass("p", W, mu, 2.0, 4.0, 0.03, 3.0)) / s0 - 3.0) < 1e-12
    # t_pass: L_b = L_rf + 8 m at the same v_par
    assert abs(float(door.sigma2_pass("p", W, mu, 2.0, 12.0, 0.03, 1.0)) / s0 - 20.0 / 12.0) < 1e-12


def test_D4_ledger_closes_per_ion(door):
    rng = np.random.default_rng(22)
    arrs, pds = {}, []
    for sp, (b, l, env, E0) in (("p", (2.0, 4.0, "sin2", 0.0)), ("B11", (3.0, 12.0, "gauss", 3e3))):
        pd = door.fuel_population(sp, b, l, E0, env, 1500, 100, rng,
                                  wid_fn=door.strip_fn_D(sp, b, l, E0, env, 0.03, 3.0))
        pds.append(pd)
        for k, v in door._ions_D(sp, pd, b, l, env, E0, 0.5 * door.scat_coef(sp, 0.03, 3.0)).items():
            arrs.setdefault(k, []).append(v)
    ions = {k: np.concatenate(v) for k, v in arrs.items()}
    o = door.simulate_coll(ions, rng, taus=(1e-4, 1e-3, 1e-1), t_max=0.5)
    assert o["diag"]["splits"] > 0 and o["diag"]["macro_steps"] > 0 and o["trapped_ever"].any()
    tot = o["P"] + o["lost"] + o["ret"] + o["circ"]
    assert np.max(np.abs(tot - 1.0)) < 1e-12
    assert o["P"].sum() > 0


def test_D5_strip_doubling(door):
    """Doubling the strip leaves the pumped share per entry unchanged within its error; nothing outside is trapped."""
    sp, b, l, f_b, s = "p", 2.0, 4.0, 0.03, 3.0
    taus = (1e-4, 1e-3)
    res = []
    for mult, seed in ((1.0, 31), (2.0, 32)):
        rng = np.random.default_rng(seed)
        pd = door.fuel_population(sp, b, l, 0.0, "sin2", 6000, 300, rng,
                                  wid_fn=door.strip_fn_D(sp, b, l, 0.0, "sin2", f_b, s, mult))
        ions = door._ions_D(sp, pd, b, l, "sin2", 0.0, 0.5 * door.scat_coef(sp, f_b, s))
        o = door.simulate_coll(ions, rng, taus=taus, t_max=5e-3)
        c, rows = door.fuel_reduce_D(sp, o, np.ones(pd["W"].size, bool), pd, taus=taus)
        assert c["n_trapped_outside_strip"] == 0 and c["n_trapped"] > 20
        res.append(rows)
    for r1, r2 in zip(*res):
        assert r1["P_pumped"] > 0 and r2["P_pumped"] > 0
        z = (r2["P_pumped"] - r1["P_pumped"]) / math.hypot(r1["P_pumped_err"], r2["P_pumped_err"])
        assert abs(z) < 3.0, (r1, r2, z)


# ------------------------------------------------------------------------------------------------ part E
def test_E1_reproduces_part_D_B3_L12_rf_off(door):
    """E1: L_C = 20 m, fixed f_b = 0.03, B_b = 3 T, L_b = 20 m, tau = 1 s (horizon 5 s as in part D): the pumped
    share per entry agrees with part D's B3_L12_rf_off row (findings/stage3a_door_collisions.json) within 3 combined
    standard errors, and the drain time follows from it with the 20 m entry rate."""
    part_d = {"p": (7.075112069322527e-06, 2.008925043109531e-06, 3.304529115666151),
              "B11": (2.1461190776236246e-05, 1.587994768084878e-06, 3.601145691642878)}
    for i, sp in enumerate(("p", "B11")):
        r = door.sim_pop_E(sp, 20.0, 0.03, 1.0, nA=25000, nB=500, seed=401 + i, sph=False)   # part D: 1-D walk
        P_d, e_d, drain_d = part_d[sp]
        z = (r["P_pumped"] - P_d) / math.hypot(r["P_pumped_err"], e_d)
        assert abs(z) < 3.0, (sp, r["P_pumped"], r["P_pumped_err"], P_d, e_d)
        d, dl = door.drain_E(sp, r["P_pumped"], r["P_pumped_upper95"], 20.0)
        assert abs(d * r["P_pumped"] - drain_d * P_d) < 1e-9 * drain_d * P_d      # same entry rate at 20 m
        assert dl <= d
        assert r["closure_dev"] < 1e-12 and r["n_trapped_outside_strip"] == 0


def test_E2_drain_proportional_to_L_C(door):
    """E2: at fixed f_b the drain time scales as L_C (entries per central ion go as 1 / L_C): independent runs at
    100 m and 20 m give a ratio of 5 within the statistical error; on one run the ratio is exactly 5."""
    assert door.nu_entry("p") == door.nu_entry("p", L_c=20.0)                 # the default is unchanged
    r1 = door.sim_pop_E("B11", 12.0, 0.02, 0.1, nA=25000, nB=500, seed=411)
    r2 = door.sim_pop_E("B11", 12.0, 0.02, 0.1, nA=25000, nB=500, seed=412)
    d20 = door.drain_E("B11", r1["P_pumped"], r1["P_pumped_upper95"], 20.0)[0]
    d100 = door.drain_E("B11", r2["P_pumped"], r2["P_pumped_upper95"], 100.0)[0]
    rel_err = math.hypot(r1["P_pumped_err"] / r1["P_pumped"], r2["P_pumped_err"] / r2["P_pumped"])
    assert abs(d100 / d20 / 5.0 - 1.0) < 3.0 * rel_err, (d100 / d20, rel_err)
    same = door.drain_E("B11", r1["P_pumped"], r1["P_pumped_upper95"], 100.0)[0]
    assert abs(same / d20 - 5.0) < 1e-12


def test_E3_fixed_point_converges(door):
    """E3: the barrier-density iteration converges on a short-pump case and the converged f_b is not below f_pass."""
    st, tp, fp = door.iterate_E(L_bs=(12.0,), taus=(0.03,), nA=8000, nB=300, seed=421, log=lambda s: None)
    rows = door.case_rows_E(st, tp, fp, L_cs=(20.0,))
    assert any(r["converged"] for r in rows), [r["history"] for r in rows]
    for r in rows:
        assert r["f_b"] >= r["f_pass"] and r["f_scat_equiv_implied"] >= r["f_scat_equiv_pass_only"]
        assert r["iterations"] <= door.E_MAXIT


def test_E_f_pass_formula(door):
    """f_pass against the brief's estimate 2 (vbar/4)(1/R)(B_b/B0) / v_b with v_b at the mean entry energy (a rough
    check, 30%), independent of L_b; t_pass proportional to L_b."""
    for sp in ("p", "B11"):
        m, q = door.mass(sp), door.charge(sp)
        vbar = math.sqrt(8 * door.T_FUEL / (math.pi * m))
        vb = math.sqrt(2 * (2 * door.T_FUEL - q * door.PHI_B) / m)
        est = 2 * (vbar / 4) * (1 / 5) * (3.0 / door.B0) / vb
        f12 = door.f_pass_E(sp, 3.0, 12.0)
        assert abs(f12 / est - 1) < 0.3, (sp, f12, est)
        assert abs(door.f_pass_E(sp, 3.0, 6.0) / f12 - 1) < 1e-12
        assert abs(door.t_pass_mean(sp, 3.0, 20.0) / door.t_pass_mean(sp, 3.0, 10.0) - 2) < 1e-12


# ------------------------------------------------------------------------------------- part E: fuel cases (T-131)
def test_E_case_default_is_pb11(door):
    """The p-B11 case built from the module constants is exactly the old globals (barrier mix bit for bit), and an
    explicit p-B11 case gives a population bit-identical to ``case=None``."""
    c = door.pb11_case()
    assert c.order == door.E_SPECIES and c.mix == door.E_MIX
    assert c.barrier_mix == door.BARRIER_MIX                                   # exact, not approximate
    assert (c.T, c.n_central, c.phi_p, c.phi_b, c.ln_lambda) == (door.T_FUEL, door.N_CENTRAL, door.PHI_P,
                                                                 door.PHI_B, door.LN_LAMBDA)
    assert all(c.zm(sp) == door.SP[sp] for sp in ("p", "B11", "He"))
    a = door.sim_pop_E("B11", 6.0, 0.05, 0.03, nA=600, nB=60, seed=431)
    b = door.sim_pop_E("B11", 6.0, 0.05, 0.03, nA=600, nB=60, seed=431, case=c)
    a.pop("run_s"); b.pop("run_s")
    assert a == b


def test_E_dfuel_case_values(door):
    """The D-fuel cases as specified: potentials in the p-B11 ratio to T, the plug-depth variant, sum n Z^2 / n."""
    cs = door.dfuel_cases()
    d, h, s = cs["DHe3"], cs["HeCatDD"], cs["DHe3_plug_depth_2.5"]
    assert d.order == ("D", "He3") and d.species["D"] == (1, 2.013553) and d.species["He3"] == (2, 3.014932)
    assert abs(d.phi_p - 0.2637e6) < 50 and abs(d.phi_b + 0.0700e6) < 1e-6
    assert abs(h.phi_p - 0.1883e6) < 50 and abs(h.phi_b + 0.0500e6) < 1e-6
    assert abs(s.phi_p - 0.175e6) < 1e-6 and s.phi_b == d.phi_b and s.T == d.T
    for c, T_keV in ((d, 70.0), (h, 50.0)):
        assert abs(c.phi_p * door.E / c.T - door.PHI_P / 300e3) < 1e-12
        assert abs(c.phi_b * door.E / c.T - door.PHI_B / 300e3) < 1e-12
        assert c.n_central == 2e20 and abs(c.T / door.KEV - T_keV) < 1e-9 and c.ln_lambda == 20.0
    assert abs(d.barrier_mix - 2.5) < 1e-15 and abs(h.barrier_mix - (0.87 + 0.13 * 4)) < 1e-15
    assert abs(sum(h.mix.values()) - 1) < 1e-15 and abs(sum(d.mix.values()) - 1) < 1e-15


def test_E_case_reaches_the_kernels(door):
    """Each kernel takes the case's species, density, mix, T and potentials, not the module's."""
    c = door.dfuel_cases()["DHe3"]
    m = 2.013553 * door.AMU
    A = 0.04 * 2e20 * 2.5 * door.E ** 4 * 20.0 / (2 * math.pi * door.EPS0 ** 2 * m * m)
    assert abs(door.scat_coef("D", 0.04, case=c) / A - 1) < 1e-13
    vbar = math.sqrt(8 * 70 * door.KEV / (math.pi * m))
    assert abs(door.nu_entry("D", L_c=300.0, case=c) / (2 * vbar / 4 / 5 / 300.0) - 1) < 1e-13
    # theta_edge and pitch_angle with the case's potentials (by hand), and not p-B11's
    q = 2 * door.E
    W = np.array([0.6e6 * door.E])
    Kb = W[0] - q * c.phi_b
    thc = math.asin(math.sqrt(W[0] * 3.0 / (door.B_T * Kb)))
    thp = math.acos(math.sqrt(q * (c.phi_p - c.phi_b) / Kb))
    assert abs(door.theta_edge(W, q, 3.0, c)[0] - max(thc, thp)) < 1e-12
    assert abs(door.theta_edge(W, q, 3.0)[0] - max(thc, thp)) > 1e-3
    mu = np.array([0.3 * Kb / 3.0])
    assert abs(door.pitch_angle(W, mu, q, 3.0, c)[0][0] - math.asin(math.sqrt(0.3))) < 1e-12
    # f_pass by the brief's estimate with the case's T and phi_b; f_scat_of / f_dens_of with the case's mix
    for sp in ("D", "He3"):
        Z, Au = c.species[sp]
        ms, qs = Au * door.AMU, Z * door.E
        vb_ = math.sqrt(8 * c.T / (math.pi * ms))
        vb = math.sqrt(2 * (2 * c.T - qs * c.phi_b) / ms)
        est = 2 * (vb_ / 4) * (1 / 5) * (3.0 / door.B0) / vb
        assert abs(door.f_pass_E(sp, 3.0, 12.0, case=c) / est - 1) < 0.3
    assert abs(door.f_scat_of({"D": 0.1, "He3": 0.1}, case=c) - 0.1) < 1e-15
    assert abs(door.f_dens_of({"D": 0.1, "He3": 0.3}, case=c) - 0.2) < 1e-15
    assert abs(door.f_charge_of({"D": 0.1, "He3": 0.1}, case=c) - 0.15) < 1e-15


def test_E_case_does_not_read_module_globals(door, monkeypatch):
    """An explicit case is unaffected by the module's p-B11 constants (bound defaults and globals alike)."""
    c = door.dfuel_cases()["DHe3"]
    ref = door.sim_pop_E("He3", 6.0, 0.05, 0.01, nA=500, nB=50, seed=441, case=c)
    tp = door.t_pass_mean("D", 3.0, 6.0, case=c)
    for k, v in (("PHI_P", 9e6), ("PHI_B", -2e6), ("T_FUEL", 1e-12), ("N_CENTRAL", 1.0), ("BARRIER_MIX", 1e9),
                 ("LN_LAMBDA", 1e6), ("E_MIX", {"p": 1.0}), ("SP", {"He": door.SP["He"]})):
        monkeypatch.setattr(door, k, v)
    again = door.sim_pop_E("He3", 6.0, 0.05, 0.01, nA=500, nB=50, seed=441, case=c)
    ref.pop("run_s"); again.pop("run_s")
    assert again == ref
    assert door.t_pass_mean("D", 3.0, 6.0, case=c) == tp


def test_E_dfuel_part_E_tiny(door, tmp_path):
    """Part E end to end on a D case (tiny populations): both fuel ions as species, the He3 sensitivity, drain
    exactly proportional to L_C, the T-127 interpolation, and a JSON file written to a temp dir."""
    import json
    c = door.dfuel_cases()["DHe3"]
    res = door.run_partE(nA=600, nB=60, workers=1, log=lambda s: None, L_bs=(6.0,), taus=(0.01, 0.03),
                         sens=((6.0, 0.01),), case=c, L_cs=(100.0, 300.0), sens_sp="He3", pass_mark=2.0,
                         fail_mark=None)
    assert "He3_rate_halved" in res and "boron_rate_halved" not in res and len(res["He3_rate_halved"]) == 1
    rows = res["cases"]
    assert len(rows) == 4 and all(set(r["drain"]) == {"D", "He3"} for r in rows)
    for tau in (0.01, 0.03):
        r1, r3 = [r for r in rows if r["tau_pump_s"] == tau and r["L_b"] == 6.0]
        assert abs(r3["min_drain_s"] / r1["min_drain_s"] - 3.0) < 1e-12
        assert r1["f_pass"] > 0 and r1["f_b"] >= r1["f_pass"]
    v = res["verdict"]["primary"]["by_ratio_limit"]["1"]
    assert v["verdict"] in ("PASS", "BELOW_PASS_MARK", "NO_QUALIFYING_CASE")
    out = tmp_path / "dfuel.json"
    out.write_text(json.dumps(door.clean(res), allow_nan=False))
    assert json.loads(out.read_text())["cases"][0]["drain"]["He3"]["nu_entry_per_s"] > 0


def test_E_interp_ratio(door):
    """T-127's reading: linear in the ratio between the bracketing pump times, best barrier length."""
    def row(Lb, tau, ratio, drain):
        return {"L_C": 300.0, "L_b": Lb, "tau_pump_s": tau, "trapped_over_passing": ratio, "min_drain_s": drain}
    rows = [row(6.0, 0.01, 0.2, 2.0), row(6.0, 0.03, 0.4, 4.0), row(6.0, 0.1, 1.5, 9.0),
            row(12.0, 0.01, 0.35, 1.0), row(12.0, 0.03, 0.5, 2.0)]
    b = door.interp_ratio_E(rows, 0.3, 300.0)
    assert b["L_b"] == 6.0 and abs(b["drain_s"] - 3.0) < 1e-12
    assert door.interp_ratio_E(rows, 0.1, 300.0) is None
    b1 = door.interp_ratio_E(rows, 1.0, 300.0)
    assert abs(b1["drain_s"] - (4.0 + (0.6 / 1.1) * 5.0)) < 1e-12


# ------------------------------------------------------------------------------- part E run control (T-134)
# Part E end to end through main() on a tiny grid (one fixed point, small populations), temporary OPENTRAP_HOME;
# the PAUSE flag is the machine-wide one in that temporary home.
_TINY_E = dict(nA=400, nB=40, L_bs=(12.0,), taus=(0.03,), sens=((12.0, 0.03),))
_TINY_MAXIT = 2


def _e_setup(door, mp, root):
    import functools
    home = root / "home"
    home.mkdir(parents=True, exist_ok=True)
    mp.setenv("OPENTRAP_HOME", str(home))
    mp.setattr(door, "_e_kw", lambda smoke: dict(_TINY_E))
    if not isinstance(door.iterate_E, functools.partial):
        mp.setattr(door, "iterate_E", functools.partial(door.iterate_E, max_it=_TINY_MAXIT))
    mp.setattr(door, "E_MAXIT", _TINY_MAXIT)                  # the console plan follows the iteration cap
    return home, root / "e.json"


def _e_status(home):
    import json
    return [json.loads(p.read_text()) for p in sorted((home / "runs").glob("*/status.json"))]


def _e_result(out):
    """The output without its timing fields."""
    import json

    def strip(o):
        if isinstance(o, dict):
            return {k: strip(v) for k, v in o.items() if k not in ("run_s", "run_time_s")}
        if isinstance(o, list):
            return [strip(v) for v in o]
        return o
    return strip(json.loads(out.read_text()))


def _e_count(door, mp, real, pause_after=None, flag=None):
    calls = []

    def wrapped(*a, **k):
        r = real(*a, **k)
        calls.append(k.get("seed"))
        if pause_after is not None and len(calls) == pause_after:
            flag.write_text("")
        return r
    mp.setattr(door, "sim_pop_E", wrapped)
    return calls


@pytest.fixture(scope="module")
def e_uninterrupted(door, tmp_path_factory):
    root = tmp_path_factory.mktemp("door_e")
    with pytest.MonkeyPatch.context() as mp:
        home, out = _e_setup(door, mp, root)
        calls = _e_count(door, mp, door.sim_pop_E)
        code = door.main(["--part", "E", "--smoke", "--out-e", str(out)])
        return code, _e_result(out), _e_status(home), out, len(calls)


def test_E_run_console_status(e_uninterrupted):
    """Part E reports to status.json: a barrier-iteration phase (one unit per population; later iterations dropped
    from the plan once the fixed point converged) and the sensitivity phase; single process; checkpoint removed."""
    code, res, status, out, n_calls = e_uninterrupted
    assert code == 0 and len(status) == 1
    st = status[0]
    assert st["state"] == "finished" and st["workers"] == 1
    names = [p["name"] for p in st["phases"]]
    assert names == ["pB11: barrier iteration", "pB11: B11-rate sensitivity"]
    it, sens = st["phases"]
    n_it = res["partE"]["cases"][0]["iterations"]
    assert it["units_total"] == it["units_done"] == 2 * n_it                # p and B11 per iteration
    assert sens["units_total"] == sens["units_done"] == 2
    assert n_calls == 2 * n_it + 2 and st["units_done"] == st["units_total"] == n_calls
    assert not out.with_suffix(".checkpoint.jsonl").exists()


def test_E_pause_exits_3_and_resumes_to_same_result(door, e_uninterrupted, tmp_path, monkeypatch):
    """PAUSE after the third population: exit code 3 with three populations saved; the same command then runs only
    the rest and writes what the uninterrupted run wrote (all but timings)."""
    home, out = _e_setup(door, monkeypatch, tmp_path)
    real = door.sim_pop_E
    calls = _e_count(door, monkeypatch, real, pause_after=3, flag=home / "PAUSE")
    assert door.main(["--part", "E", "--smoke", "--out-e", str(out)]) == 3
    assert len(calls) == 3 and not out.exists() and out.with_suffix(".checkpoint.jsonl").exists()
    st = _e_status(home)[0]
    assert st["state"] == "paused" and st["units_done"] == 3
    (home / "PAUSE").unlink()
    calls = _e_count(door, monkeypatch, real)
    assert door.main(["--part", "E", "--smoke", "--out-e", str(out)]) == 0
    assert len(calls) == e_uninterrupted[4] - 3
    assert _e_result(out) == e_uninterrupted[1]
    st = _e_status(home)[0]
    assert st["state"] == "finished" and st["units_done"] == st["units_total"] == e_uninterrupted[4]


def test_E_fresh_starts_over(door, e_uninterrupted, tmp_path, monkeypatch):
    """After a paused run, --fresh discards the checkpoint and runs every population again."""
    home, out = _e_setup(door, monkeypatch, tmp_path)
    real = door.sim_pop_E
    _e_count(door, monkeypatch, real, pause_after=2, flag=home / "PAUSE")
    assert door.main(["--part", "E", "--smoke", "--out-e", str(out)]) == 3
    (home / "PAUSE").unlink()
    calls = _e_count(door, monkeypatch, real)
    assert door.main(["--part", "E", "--smoke", "--out-e", str(out), "--fresh"]) == 0
    assert len(calls) == e_uninterrupted[4]
    assert _e_result(out) == e_uninterrupted[1]
