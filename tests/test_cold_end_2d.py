"""The cold end in two dimensions (scripts/check_stage3a_cold_end_2d.py): benchmarks of the Monte Carlo."""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]


def _load(name: str, file: str):
    spec = importlib.util.spec_from_file_location(name, REPO / "scripts" / file)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


ce = _load("cold_end_2d", "check_stage3a_cold_end_2d.py")
R = ce.R_MIRROR


@pytest.fixture(scope="module")
def col():
    return ce.Collisions()


def test_the_langevin_coefficients_are_the_projects_operator(col):
    """Helium left alone ends as a Maxwellian near the ion temperature: ``A / (2 x D) = T_ref / T`` where ions dominate."""
    sp_a, bgs = ce.partners()
    x = np.array([0.15, 0.3])
    for name, T_MeV in (("p", 0.3), ("B11", 0.3), ("e", 0.15)):
        A, D, _ = ce.fs.rosenbluth_eq7_coeffs(x, sp_a, ce.T_REF_MEV * 1e6, [bgs[name]])
        assert np.allclose(A / (2.0 * x * D), ce.T_REF_MEV / T_MeV, rtol=0.02)
    # the energy an alpha of 3 MeV loses per second is the drag: all partners take, none gives
    _, _, _, gain = col.at(np.array([1.0]))
    assert all(gain[name][0] < 0.0 for name in ce.PARTNERS)
    # thermal helium at the ion temperature gains from the ions what it gives to the colder electrons, within a factor
    _, _, _, gain = col.at(np.array([np.sqrt(0.45 / ce.T_REF_MEV)]))
    assert gain["e"][0] < 0.0


def test_without_collisions_the_midplane_zone_is_the_open_mirror():
    r = ce.run((ce.Zone(1.0, (0.0, 6.5), 1e-3),), n=20000, collisions=False, t_max_s=5.0)
    assert abs(r["ledger_residual"]) < 1e-10
    assert r["share_to_waves"] == pytest.approx((2.0 / 3.0) * np.sqrt(1.0 - 1.0 / R), abs=0.01)      # 0.596
    assert r["fraction_born_in_the_cone"] == pytest.approx(1.0 - np.sqrt(1.0 - 1.0 / R), abs=0.01)   # 0.106
    assert r["share_leaving_to_the_cone_by_a_wave"] == pytest.approx(0.298, abs=0.01)
    assert r["fraction_not_out"] < 1e-3


def test_without_collisions_a_zone_at_twice_the_field_takes_what_the_path_allows():
    r = ce.run((ce.Zone(2.0, (0.0, 6.5), 1e-3),), n=20000, collisions=False, t_max_s=1.0)
    mu1, mu2 = np.sqrt(0.5), np.sqrt(1.0 - 1.0 / R)
    expected = (8.0 / 3.0) * (mu2 - mu1) - (10.0 / 9.0) * (mu2 ** 3 - mu1 ** 3)      # int [1 - (5/3)(2 mu^2 - 1)] d mu = 0.0974
    assert expected == pytest.approx(0.0974, abs=2e-4)
    assert r["share_to_waves"] == pytest.approx(expected, abs=0.006)
    assert r["fraction_to_the_cone_by_a_wave"] == pytest.approx(mu2 - mu1, abs=0.01)


@pytest.mark.parametrize("zone, Kres", [(ce.Zone(1.0, (0.01, 4.0), 1e-3), 0.3), (ce.Zone(2.0, (0.01, 4.0), 1e-3), 0.3),
                                        (ce.Zone(3.0, (0.01, 4.0), 1e-3, harmonic=(3, 1.0)), 0.05),
                                        (ce.Zone(1.5, (0.01, 4.0), 1e-3, weighted=True), 0.02)])
def test_a_flat_distribution_stays_flat_under_a_zone(zone, Kres):
    """Sample the phase-space weight ``y / sqrt(K_par)`` along one path; many kicks later it is still that."""
    rng = np.random.default_rng(3)
    ya, yb = ce._band_y(zone)                                                       # the band is in energy at the resonance
    yg = np.linspace(ya, yb, 20001)
    cdf = np.cumsum(yg / np.sqrt(Kres + (zone.r - 1.0) * yg ** 2))
    cdf = (cdf - cdf[0]) / (cdf[-1] - cdf[0])
    y = np.interp(rng.random(40000), cdf, yg)
    Kp = y ** 2
    Kl = Kres + (zone.r - 1.0) * Kp
    dt = np.full(Kp.size, (0.008 * (yb - ya)) ** 2 * zone.tau_w_s / (yb - ya) ** 2)   # one step for all: compared at equal time
    for _ in range(3000):
        Kp, Kl, _ = ce._zone_step(zone, Kp, Kl, dt, rng, R, False)
    assert np.allclose(Kl - (zone.r - 1.0) * Kp, Kres, atol=1e-9)                   # the path is kept
    got = np.sort(np.sqrt(Kp))
    ks = np.max(np.abs(np.interp(got, yg, cdf) - (np.arange(got.size) + 0.5) / got.size))
    assert ks < 0.012                                                               # 1.63 / sqrt(n) = 0.008 at 1%


def test_a_flat_distribution_stays_flat_at_constant_pitch():
    rng = np.random.default_rng(4)
    z = ce.Zone(None, (0.3, 5.0), 1e-3)
    xa, xb = np.sqrt(np.array(z.band_MeV) / ce.T_REF_MEV)
    x = (xa ** 3 + (xb ** 3 - xa ** 3) * rng.random(40000)) ** (1.0 / 3.0)          # weight x^2
    mu = rng.random(x.size)
    Kp, Kl = ce.T_REF_MEV * x ** 2 * (1.0 - mu ** 2), ce.T_REF_MEV * x ** 2 * mu ** 2
    dt = np.full(Kp.size, 0.008 ** 2 * z.tau_w_s)
    for _ in range(3000):
        Kp, Kl, _ = ce._zone_step(z, Kp, Kl, dt, rng, R, False)
    assert np.allclose(Kl / (Kp + Kl), mu ** 2, atol=1e-9)
    got = np.sort(np.sqrt((Kp + Kl) / ce.T_REF_MEV))
    ks = np.max(np.abs((got ** 3 - xa ** 3) / (xb ** 3 - xa ** 3) - (np.arange(got.size) + 0.5) / got.size))
    assert ks < 0.012


def test_collisions_alone_reproduce_the_grid_kernel(col):
    pd = _load("plugged_drive_for_cold_end", "check_stage3a_plugged_drive.py")
    grid = pd.plugged_falpha(0.0, inner="closed", tau_ash_s=None)
    r = ce.run((), n=6000, col=col, seed=5)
    assert abs(r["ledger_residual"]) < 1e-10
    assert r["fraction_born_in_the_cone"] == pytest.approx(grid["accounting"]["prompt"], abs=0.012)
    assert r["helium_held_s"] == pytest.approx(grid["tau_res_s"], rel=0.05)
    assert r["mean_energy_held_MeV"] == pytest.approx(grid["mean_energy_MeV"], rel=0.05)
    assert r["collisions_expected_over_actual"] == pytest.approx(1.0, abs=0.03)
    assert r["fraction_not_out"] == 0.0


@pytest.mark.parametrize("tau_pump, n", [(0.003, 6000), (0.01, 4000)])
def test_constant_pitch_with_a_pump_below_an_energy_is_check_24(col, tau_pump, n):
    sink = _load("sink_spec_for_cold_end", "estimate_stage3a_sink_spec.py")
    one_d = sink.solve(band_MeV=(0.3, 5.0), tau_wave_s=0.01, tau_pump_s=tau_pump, pump_below_MeV=0.5)
    r = ce.run((ce.Zone(None, (0.3, 5.0), 0.01),), n=n, cone=False, pump=(0.5, tau_pump), col=col, seed=6)
    assert abs(r["ledger_residual"]) < 1e-10
    tol = 0.03 * max(1.0, abs(one_d["share_to_waves"]))
    assert r["share_to_waves"] == pytest.approx(one_d["share_to_waves"], abs=tol)
    assert r["share_to_e"] == pytest.approx(one_d["share_to_electrons"], abs=tol)
    assert r["share_leaving"] == pytest.approx(one_d["share_leaving"], abs=tol)
    assert r["helium_held_s"] == pytest.approx(one_d["helium_held_s"], rel=0.06)


# ---- the parabolic well and the door (Council 10, lab record T-125)

def test_births_along_a_parabolic_field_line_put_a_fifth_in_the_cone():
    E, Kp, Kl = ce.birth_sample_parabolic(400000, np.random.default_rng(7))
    s = np.linspace(0.0, np.sqrt(R - 1.0), 200001)
    b = 1.0 + s * s
    expected = np.trapezoid((1.0 - np.sqrt(1.0 - b / R)) / b, s) / np.trapezoid(1.0 / b, s)
    assert expected == pytest.approx(0.2157, abs=2e-4)
    assert np.mean(Kl > (R - 1.0) * Kp) == pytest.approx(expected, abs=0.003)
    assert np.allclose(Kp + Kl, E)


def test_the_bounce_average_of_the_parabolic_well_has_its_closed_forms():
    w = ce.Well(R)
    q = np.linspace(w.q_c + 1e-3, 0.999, 50)
    Dq, drift, dlnw = w.at(q)
    assert np.allclose(Dq, q * (1.0 - q), atol=1e-6)                        # trapped: I / T = q (1 - q)
    assert np.allclose(drift, 1.0 - 2.0 * q, atol=1e-3) and np.allclose(dlnw, 0.0, atol=1e-9)
    sT = np.sqrt(R - 1.0)
    assert w.Dq[0] == pytest.approx(np.arctan(sT) / sT, rel=1e-4)           # along the axis: oint dz / b over the length
    # against the integrals themselves, inside the cone
    for qq in (0.1, 0.3, 0.43):
        s = np.linspace(0.0, sT, 400001)
        xi = np.sqrt(1.0 - qq * qq * (1.0 + s * s))
        T, I = np.trapezoid(1.0 / xi, s), np.trapezoid(xi / (1.0 + s * s), s)
        assert w.at(np.array([qq]))[0][0] == pytest.approx(I / T, rel=2e-4)


def test_pitch_scattering_in_the_parabolic_well_keeps_an_isotropic_population():
    """The weight per unit ``q`` is ``w(q)``, with a cusp at the edge of the cone.  Each alpha takes its own step, as
    in ``run``, so all are carried to the same elapsed time before they are compared: after equal numbers of unequal
    steps the ones that lingered at the edge of the cone are younger, and the sample is not one of the population
    (it then differs from ``w`` by 0.07 to 0.28 with a correct step)."""
    w = ce.Well(R)
    rng = np.random.default_rng(8)
    cdf = np.cumsum(np.exp(w.lnw))
    cdf = (cdf - cdf[0]) / (cdf[-1] - cdf[0])
    q = np.interp(rng.random(20000), cdf, w.q)
    t, t_end = np.zeros(q.size), 0.3
    while True:
        act = np.flatnonzero(t < t_end)
        if act.size == 0:
            break
        nu = np.ones(act.size)
        dt = np.minimum(np.minimum(2e-4, w.dt_max(q[act], nu)), t_end - t[act])
        q[act] = w.step(q[act], nu, dt, rng)
        t[act] += dt
    F = np.interp(np.sort(q), w.q, cdf)
    i = np.arange(1, q.size + 1) / q.size
    assert max(np.max(np.abs(F - i)), np.max(np.abs(F - i + 1.0 / q.size))) < 0.012
    assert abs(np.mean(q < w.q_c) - np.interp(w.q_c, w.q, cdf)) < 0.008


def test_without_collisions_the_midplane_zone_of_a_parabolic_well_takes_what_the_births_allow():
    """Each trapped alpha ends at the cone on its path, ``W = R K_par / (R - 1)``; the births in the cone leave whole."""
    r = ce.run((ce.Zone(1.0, (0.0, 6.5), 1e-3),), n=20000, collisions=False, t_max_s=5.0, well="parabolic")
    s = np.linspace(0.0, np.sqrt(R - 1.0), 4001)[:, None]
    xi = np.linspace(0.0, 1.0, 4001)[None, :]
    b = 1.0 + s * s
    kpar = 1.0 - (1.0 - xi ** 2) / b                                        # midplane K_par / E
    trapped = (1.0 - xi ** 2) / b > 1.0 / R
    to_waves = np.where(trapped, 1.0 - kpar * R / (R - 1.0), 0.0)
    wz = 1.0 / b
    expected = np.trapezoid(np.trapezoid(to_waves * wz, xi[0], axis=1), s[:, 0]) / np.trapezoid(np.trapezoid(wz * np.ones_like(xi), xi[0], axis=1), s[:, 0])
    assert abs(r["ledger_residual"]) < 1e-10
    assert r["share_to_waves"] == pytest.approx(expected, abs=0.012)
    assert r["fraction_born_inside_the_cone"] == pytest.approx(0.2157, abs=0.01)
    assert r["fraction_not_out"] < 1e-3


def test_the_door_lets_out_the_cold_and_those_that_clear_the_plug():
    door = (0.75, 2.26, 0.3)
    kp = np.array([0.01, 0.01, 0.01, 1.0, 0.5])
    kl = np.array([0.5, 1.5, 3.0, 1.0, 3.0])
    leave, over = ce._leaves(kp, kl, R, door)
    assert leave.tolist() == [True, False, True, False, True] and over.tolist() == [False, False, True, False, True]
    assert ce._leaves(kp, kl, R, None)[0].tolist() == [True, True, True, False, True]
    # no waves, no collisions: only births decide; what is neither cold nor over the plug stays
    r = ce.run((), n=20000, collisions=False, t_max_s=1e-3, well="parabolic", door=door, max_steps=3)
    assert r["fraction_born_in_the_cone"] + r["fraction_over_the_plug"] < r["fraction_born_inside_the_cone"]
    assert r["fraction_over_the_plug"] > 0.05

