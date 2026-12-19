"""Gate G0: Special functions accuracy and sum-rule verification."""

from __future__ import annotations

import math
import mpmath as mp
import numpy as np
from scipy.special import jv

from opentrap.specfun import (
    auto_max_harmonic_gamma,
    bessel_j_and_dj2,
    bessel_jn_range,
    bessel_jn_table,
    cauchy_pwlinear,
    cauchy_pwlinear_weights,
    gamma_n_table,
    one_plus_zeta_Z,
    plasma_Z,
    plasma_Z_prime,
    pwlinear_hat_moments,
)


def _mp_plasma_Z(z: complex) -> complex:
    """50-digit mpmath reference for Z(z) = i * sqrt(pi) * exp(-z^2) * erfc(-i * z)."""
    with mp.workdps(50):
        zm = mp.mpc(z.real, z.imag)
        val = mp.j * mp.sqrt(mp.pi) * mp.exp(-zm * zm) * mp.erfc(-mp.j * zm)
        return complex(float(mp.re(val)), float(mp.im(val)))


def test_g0_plasma_Z_against_mpmath_grid():
    """Gate G0: Z(zeta) matches mpmath to |err| <= 1e-12 + 1e-12 |Z| over Re in [-10,10], Im in [-5,5]."""
    re_vals = np.linspace(-10.0, 10.0, 21)
    im_vals = np.linspace(-5.0, 5.0, 11)
    max_ratio = 0.0
    for rx in re_vals:
        for iy in im_vals:
            z = complex(float(rx), float(iy))
            got = plasma_Z(z)
            ref = _mp_plasma_Z(z)
            err = abs(got - ref)
            tol = 1e-12 + 1e-12 * abs(ref)
            max_ratio = max(max_ratio, err / tol)
            assert err <= tol, f"Z({z}) err={err:.3e} > tol={tol:.3e} (got={got}, ref={ref})"
    assert max_ratio < 1.0


def test_g0_one_plus_zeta_Z_no_cancellation():
    """Verify 1 + zeta * Z(zeta) and Z'(zeta) at both moderate and huge |zeta| (k_par -> 0)."""
    test_points = [
        0.0 + 0.0j,
        0.5 + 0.2j,
        1.5 - 0.8j,
        -3.0 - 2.5j,
        10.0 + 0.01j,
        25.5 + 0.1j,
        27.0 + 0.0j,
        100.0 + 1.0j,
        1e4 + 5.0j,
        1e7 + 0.0j,
    ]
    for z in test_points:
        got = one_plus_zeta_Z(z)
        with mp.workdps(60):
            zm = mp.mpc(z.real, z.imag)
            ref_m = 1 + zm * (mp.j * mp.sqrt(mp.pi) * mp.exp(-zm * zm) * mp.erfc(-mp.j * zm))
            ref = complex(float(mp.re(ref_m)), float(mp.im(ref_m)))
        tol = 1e-13 + 1e-12 * abs(ref)
        assert abs(got - ref) <= tol, f"1+zZ({z}): got={got}, ref={ref}, err={abs(got-ref):.3e}"
        assert abs(plasma_Z_prime(z) - (-2.0 * got)) < 1e-15 * max(1.0, abs(got))


def test_g0_gamma_n_sum_rule():
    """Gate G0: |sum_{n=-inf}^{inf} Gamma_n(b) - 1| < 1e-12 over b in [1e-4, 50]."""
    b_vals = np.concatenate([np.geomspace(1e-4, 1.0, 12), np.linspace(1.5, 50.0, 20)])
    for b in b_vals:
        n_max = auto_max_harmonic_gamma(float(b))
        g = gamma_n_table(n_max, float(b))
        total = g[0] + 2.0 * float(np.sum(g[1:]))
        assert abs(total - 1.0) < 1e-12, f"b={b}: sum Gamma_n = {total} (err={abs(total-1.0):.3e})"


def test_g0_bessel_j2_sum_rule_and_derivative():
    """Gate G0: |sum J_n^2(lam) - 1| < 1e-12 over lam in [0, 150] and exact d(J_n^2)/dlam."""
    lam_vals = np.array([0.0, 0.1, 1.0, 5.0, 15.0, 50.0, 113.0, 150.0])
    n_max = 210
    jn, dj2 = bessel_jn_range(n_max, lam_vals)
    # Sum_{n=-n_max}^{n_max} J_n^2 = J_0^2 + 2 sum_{n=1}^{n_max} J_n^2
    sums = jn[0] ** 2 + 2.0 * np.sum(jn[1:] ** 2, axis=0)
    assert np.max(np.abs(sums - 1.0)) < 1e-12

    # Check d(J_n^2)/dlam against high-accuracy central finite difference and standalone helper
    lam_test = np.array([0.5, 4.2, 12.7, 113.1])
    h = 1e-6
    n_check = np.array([0, 1, 3, 7, 15])
    jn_s, dj2_s = bessel_j_and_dj2(n_check[:, None], lam_test[None, :])
    dj2_fd = (jv(n_check[:, None], lam_test[None, :] + h) ** 2 - jv(n_check[:, None], lam_test[None, :] - h) ** 2) / (2.0 * h)
    assert np.max(np.abs(dj2_s - dj2_fd)) < 1e-9
    # bessel_jn_range (Miller-recurrence table since 2026-12-06) vs bessel_j_and_dj2 (scipy jv): two
    # independent algorithms, so agreement is to roundoff of the recurrence (~1e-15 absolute at
    # lam ~ 113, see test_bessel_jn_table_against_mpmath), no longer bit-for-bit.
    jn_r, dj2_r = bessel_jn_range(15, lam_test)
    assert np.max(np.abs(jn_r[n_check] - jn_s)) < 1e-13
    assert np.max(np.abs(dj2_r[n_check] - dj2_s)) < 1e-13


def test_bessel_jn_table_against_mpmath():
    """Miller-recurrence table J_0..J_N: absolute error <= 5e-15 and relative error <= 2e-13 against mpmath."""
    rng = np.random.default_rng(7)
    cases = [(26, 5.0), (63, 22.2), (64, 47.0), (130, 113.1), (300, 280.0), (40, 0.3)]
    with mp.workdps(40):
        for n_max, x_max in cases:
            lam = np.concatenate([rng.uniform(0.0, x_max, 24), [0.0, 1e-9, 0.049999, 0.05, 0.050001, x_max]])
            tab = bessel_jn_table(n_max, lam)
            assert tab.shape == (n_max + 1, lam.size) and np.all(np.isfinite(tab))
            for n in sorted({0, 1, 2, n_max // 3, n_max // 2, n_max - 1, n_max}):
                for j, x in enumerate(lam):
                    ref = mp.besselj(n, mp.mpf(float(x)))
                    err = abs(mp.mpf(float(tab[n, j])) - ref)
                    # Oscillatory region (n < x): values are O(x^-1/2), so the absolute bound is the
                    # meaningful one (a relative bound is ill-posed next to the zeros of J_n).
                    assert err <= 5e-15, f"J_{n}({x}): abs err {float(err):.2e}"
                    # Evanescent region (n > x): values are tiny, so demand relative accuracy.
                    if 1e-250 < abs(ref) and n > x + 5.0:
                        assert err / abs(ref) <= 2e-13, f"J_{n}({x}) (evanescent): rel err {float(err / abs(ref)):.2e}"
    # Overflow-rescaling path (start order >> x), parity for negative arguments, array shape passthrough
    big = bessel_jn_table(700, np.array([0.05, 0.3, 5.0, 40.0]))
    assert np.all(np.isfinite(big)) and abs(big[0, 2] - float(mp.besselj(0, 5))) < 1e-15
    neg = bessel_jn_table(9, np.array([[-3.3, 3.3], [-0.01, 0.01]]))
    assert neg.shape == (10, 2, 2)
    sign = (-1.0) ** np.arange(10)
    assert np.allclose(neg[:, 0, 0], sign * neg[:, 0, 1], rtol=0, atol=1e-16)
    assert np.allclose(neg[:, 1, 0], sign * neg[:, 1, 1], rtol=0, atol=1e-16)


def _random_pole_battery(v: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Poles in every regime of the piecewise-linear Cauchy integral (upper/lower half plane, real axis, far)."""
    span = float(v[-1] - v[0])
    dv = float(v[1] - v[0])
    zs = [
        complex(0.3 * v[-1], 0.2 * span),                 # upper half plane, far from the axis
        complex(0.13 * v[-1], 0.3 * dv),                  # within a panel of the axis
        complex(v[40], 1e-3 * dv),                        # almost on a node
        complex(0.5 * (v[60] + v[61]), 0.0),              # exactly on the real axis (PV + i pi g)
        complex(v[25], 0.0),                              # real axis, exactly on a node
        complex(-0.4 * v[-1], -0.4 * dv),                 # lower half plane inside the grid (continuation)
        complex(0.2 * v[-1], -0.05 * span),
        complex(1.7 * v[-1], -0.3 * dv),                  # lower half plane, outside the grid
        complex(-2.5 * v[-1], 0.0),                       # real, outside the grid
        complex(40.0 * v[-1], 3.0 * v[-1]),               # far pole
    ]
    zs += [complex(rng.uniform(-1.5, 1.5) * v[-1], rng.normal() * 3.0 * dv) for _ in range(30)]
    return np.array(zs, dtype=np.complex128)


def test_cauchy_pwlinear_weights_reproduce_cauchy_pwlinear():
    """The nodal-weight form W @ g equals cauchy_pwlinear(v, g, z) in every pole regime, uniform and stretched grids."""
    rng = np.random.default_rng(11)
    for v in (np.linspace(-1.3e7, 1.3e7, 181), 1.0e7 * np.sinh(np.linspace(-1.6, 1.6, 141))):
        g = np.stack(
            [
                np.exp(-((v / 4.0e6) ** 2)),
                (v / 5.0e6) * np.exp(-((v / 5.0e6) ** 2)),
                rng.normal(size=v.size),
            ]
        )
        zs = _random_pole_battery(v, rng)
        W = cauchy_pwlinear_weights(v, zs)
        assert W.shape == (zs.size, v.size)
        scale = np.sum(np.abs(W)[:, None, :] * np.abs(g)[None, :, :], axis=-1)     # sum_j |W_j g_j|
        for i, z in enumerate(zs):
            ref = cauchy_pwlinear(v, g, np.full(g.shape[0], z))
            got = g @ W[i]
            assert np.all(np.abs(got - ref) <= 2e-13 * scale[i]), f"z={z}: {got} vs {ref}"


def test_pwlinear_hat_moments_exact():
    """mu[0] are the trapezoid weights; a globally linear g has closed-form moments on any grid."""
    v_s = 1.3e7
    for v in (np.linspace(-1.3e7, 1.3e7, 181), 1.0e7 * np.sinh(np.linspace(-1.6, 1.6, 141)) + 2.0e6):
        r_max = 37
        mu = pwlinear_hat_moments(v, r_max, v_s)
        w_trap = np.empty_like(v)
        w_trap[0] = 0.5 * (v[1] - v[0])
        w_trap[-1] = 0.5 * (v[-1] - v[-2])
        w_trap[1:-1] = 0.5 * (v[2:] - v[:-2])
        assert np.allclose(mu[0] * v_s, w_trap, rtol=1e-14, atol=0.0)
        u = v / v_s
        a, b = 0.7, -1.9
        g = a + b * u                                    # its piecewise-linear interpolant is itself
        u0, u1 = mp.mpf(float(u[0])), mp.mpf(float(u[-1]))
        with mp.workdps(40):
            for r in (0, 1, 2, 3, 10, 21, 37):
                exact = a * (u1 ** (r + 1) - u0 ** (r + 1)) / (r + 1) + b * (u1 ** (r + 2) - u0 ** (r + 2)) / (r + 2)
                size = float(sum(abs(float(mu[r, j] * g[j])) for j in range(v.size)))
                assert abs(float(mu[r] @ g) - float(exact)) <= 1e-13 * max(size, 1e-300), f"r={r}"


def test_far_pole_moment_series_and_near_kernel_against_mpmath():
    """Both branches of the GyrotropicGrid kernel reproduce the exact Cauchy moments of the interpolant.

    C_m(z) = integral v^m g(v) / (v - z) dv for the piecewise-linear interpolant of g, m = 0, 1, 2:
    far-pole series -sum_k M_{m+k} / z^{k+1} (36 terms) and the near-pole nodal weights with the
    recurrences C_1 = M_0 + z C_0, C_2 = M_1 + z M_0 + z^2 C_0, each against 40-digit panel sums.
    """
    v = np.linspace(-1.0, 1.0, 81)                        # units of v_max
    g = np.exp(-((v - 0.15) / 0.35) ** 2) * (1.0 + 0.4 * v)
    n_terms = 36
    mu = pwlinear_hat_moments(v, n_terms + 1, 1.0)
    mom = mu @ g

    def exact(z: complex, m: int) -> complex:
        with mp.workdps(40):
            zz = mp.mpc(z.real, z.imag)
            tot = mp.mpc(0)
            for j in range(v.size - 1):
                a, b = mp.mpf(float(v[j])), mp.mpf(float(v[j + 1]))
                ga, gb = mp.mpf(float(g[j])), mp.mpf(float(g[j + 1]))
                s = (gb - ga) / (b - a)
                # g(t) t^m / (t - z) with g linear: polynomial part plus g(z) z^m log((b - z)/(a - z))
                c0 = ga - s * a                               # g(t) = c0 + s t
                lg = mp.log((b - zz) / (a - zz))
                # integral of (c0 + s t) t^m / (t - z): divide the degree m+1 polynomial by (t - z)
                coeffs = [mp.mpc(0)] * (m + 2)                # p(t) = sum coeffs[i] t^i
                coeffs[m] = c0
                coeffs[m + 1] = s
                quo = [mp.mpc(0)] * (m + 1)
                rem = mp.mpc(0)
                carry = mp.mpc(0)
                for i in range(m + 1, 0, -1):                 # synthetic division by (t - z)
                    carry = coeffs[i] + carry * zz
                    quo[i - 1] = carry
                rem = coeffs[0] + carry * zz
                poly = sum(quo[i] * (b ** (i + 1) - a ** (i + 1)) / (i + 1) for i in range(m + 1))
                tot += poly + rem * lg
            return complex(tot)

    # (|z| / v_max, arg z).  The last pole lies below the real axis but outside the grid in Re z, so no
    # continuation term applies and both branches must still equal the plain integral.
    for rho, phase in [(3.0, 0.4), (3.0, 2.9), (4.07, 1.05), (10.0, 0.01), (126.0, 1.0), (126.0, -0.8), (6.0, -0.1)]:
        z = rho * complex(math.cos(phase), math.sin(phase))
        inv = (1.0 / z) ** np.arange(1, n_terms + 1)
        W = cauchy_pwlinear_weights(v, np.array([z]))[0]
        c0_near = complex(W @ g)
        near = [c0_near, mom[0] + z * c0_near, mom[1] + z * (mom[0] + z * c0_near)]
        for m in (0, 1, 2):
            ref = exact(z, m)
            far = -complex(np.sum(mom[m:m + n_terms] * inv))
            assert abs(far - ref) <= 1e-13 * abs(ref), f"far series m={m} z={z}: {far} vs {ref}"
            # the recurrences lose ~|z|^m digits to cancellation; this is why far poles use the series
            assert abs(near[m] - ref) <= 3e-15 * (abs(z) ** (m + 1)) * abs(mom[0]) + 1e-13 * abs(ref), (
                f"near kernel m={m} z={z}: {near[m]} vs {ref}"
            )

    # Damped side, pole below the axis and inside the grid: the nodal weights add the Landau
    # continuation 2 pi i g(z), with g continued linearly inside the panel that contains Re z.
    for z in (complex(0.2125, -0.004), complex(-0.61, -0.02)):
        j = int(np.searchsorted(v, z.real) - 1)
        g_z = g[j] + (g[j + 1] - g[j]) * (z - v[j]) / (v[j + 1] - v[j])
        W = cauchy_pwlinear_weights(v, np.array([z]))[0]
        ref = exact(z, 0) + 2j * math.pi * g_z
        assert abs(complex(W @ g) - ref) <= 1e-13 * abs(ref), f"continued kernel z={z}"
