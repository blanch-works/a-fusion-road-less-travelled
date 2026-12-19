"""Special functions for magnetized kinetic dispersion in exact FP64.

Provides:
- ``plasma_Z(zeta)``: Fried-Conte plasma dispersion function ``Z(zeta)`` analytically
  continued across the entire complex plane (including ``Im(zeta) < 0``) via
  ``scipy.special.wofz``.
- ``one_plus_zeta_Z(zeta)``: ``1 + zeta * Z(zeta)`` with asymptotic series fallback
  for large ``|zeta|`` (away from the Stokes region in the lower half-plane) to prevent
  catastrophic cancellation as ``k_par -> 0``.
- ``gamma_n(n, b)``: scaled modified Bessel function ``Gamma_n(b) = exp(-b) * I_n(b)``
  via ``scipy.special.ive``.
- ``bessel_j_and_dj2(n_arr, lam)``: exact ``J_n(lam)`` and ``d(J_n^2(lam))/dlam``.
- ``bessel_jn_table(n_max, lam)``: all orders ``J_0..J_{n_max}`` at once by Miller recurrence.
- ``cauchy_pwlinear(v_grid, g_vals, z)``: exact piecewise-linear Cauchy integral
  ``integral g(v) / (v - z) dv`` with upper-half-plane analytic continuation.
- ``cauchy_pwlinear_weights(v_grid, z)``: the same integral as nodal weights (logs paid once
  per pole, shared by every integrand); ``pwlinear_hat_moments``: exact moments of the
  piecewise-linear interpolant (far-pole expansion of the Cauchy integral).
- ``juttner_1d_parallel_moments``: 1D relativistic Maxwell-Juttner parallel distribution
  strictly supported on ``|v_par| < c`` (exact zero superluminal electron Landau damping).
"""

from __future__ import annotations

from functools import lru_cache
import math
import numpy as np
from scipy.special import ive, jv, wofz

SQRT_PI: float = math.sqrt(math.pi)


def plasma_Z(zeta: complex | np.ndarray) -> complex | np.ndarray:
    """Fried-Conte plasma dispersion function ``Z(zeta) = i * sqrt(pi) * w(zeta)``.

    Valid across the entire complex plane (``Im(zeta) > 0``, ``= 0``, and ``< 0``)
    because ``w(z) = exp(-z^2) * erfc(-i z)`` is entire.
    """
    if isinstance(zeta, (complex, float, int, np.number)):
        return (1j * SQRT_PI) * complex(wofz(complex(zeta)))
    z = np.asarray(zeta, dtype=np.complex128)
    return (1j * SQRT_PI) * wofz(z)


def _one_plus_zeta_Z_asymp_array(za: np.ndarray) -> np.ndarray:
    """7-term asymptotic expansion of ``1 + zeta * Z(zeta)`` via in-place Horner."""
    u = np.reciprocal(za * za)
    acc = -1055.7421875 * u
    acc -= 162.421875
    acc *= u
    acc -= 29.53125
    acc *= u
    acc -= 6.5625
    acc *= u
    acc -= 1.875
    acc *= u
    acc -= 0.75
    acc *= u
    acc -= 0.5
    acc *= u
    return acc


def one_plus_zeta_Z(zeta: complex | np.ndarray) -> complex | np.ndarray:
    """Compute ``1 + zeta * Z(zeta)`` without catastrophic cancellation at large ``|zeta|``.

    Uses ``1 + zeta * Z(zeta) = -1/(2 zeta^2) - 3/(4 zeta^4) - 15/(8 zeta^6) - ...``
    whenever ``|zeta| > 26`` and the lower-half-plane residue ``2 i sqrt(pi) zeta exp(-zeta^2)``
    is strictly below float64 roundoff (``Im(zeta) >= 0`` or ``Re(zeta)^2 - Im(zeta)^2 > 60``).
    """
    if isinstance(zeta, (complex, float, int, np.number)):
        zc = complex(zeta)
        re = zc.real
        im = zc.imag
        if abs(zc) > 26.0 and (im >= 0.0 or (re * re - im * im) > 60.0):
            u = 1.0 / (zc * zc)
            return u * (
                -0.5
                + u * (
                    -0.75
                    + u * (
                        -1.875
                        + u * (
                            -6.5625
                            + u * (-29.53125 + u * (-162.421875 - 1055.7421875 * u))
                        )
                    )
                )
            )
        if not (im >= -15.0):
            with np.errstate(over="ignore", invalid="ignore"):
                return complex(1.0 + zc * ((1j * SQRT_PI) * wofz(zc)))
        return 1.0 + zc * ((1j * SQRT_PI) * complex(wofz(zc)))

    z = np.asarray(zeta, dtype=np.complex128)
    if z.size == 0:
        return np.empty_like(z)

    im_z = z.imag
    abs_z = np.abs(z)

    if float(im_z.min()) >= 0.0:
        if float(abs_z.min()) > 26.0:
            return _one_plus_zeta_Z_asymp_array(z)
        if float(abs_z.max()) <= 26.0:
            return 1.0 + z * ((1j * SQRT_PI) * wofz(z))
        use_asymp = abs_z > 26.0
        out = np.empty_like(z)
        zm = z[~use_asymp]
        out[~use_asymp] = 1.0 + zm * ((1j * SQRT_PI) * wofz(zm))
        out[use_asymp] = _one_plus_zeta_Z_asymp_array(z[use_asymp])
        return out

    re_z = z.real
    use_asymp = (abs_z > 26.0) & ((im_z >= 0.0) | ((re_z * re_z - im_z * im_z) > 60.0))
    n_as = int(np.count_nonzero(use_asymp))
    if n_as == z.size:
        return _one_plus_zeta_Z_asymp_array(z)
    if n_as == 0:
        if not (float(im_z.min()) >= -15.0):
            with np.errstate(over="ignore", invalid="ignore"):
                return 1.0 + z * ((1j * SQRT_PI) * wofz(z))
        return 1.0 + z * ((1j * SQRT_PI) * wofz(z))

    out = np.empty_like(z)
    zm = z[~use_asymp]
    if not (float(zm.imag.min()) >= -15.0):
        with np.errstate(over="ignore", invalid="ignore"):
            out[~use_asymp] = 1.0 + zm * ((1j * SQRT_PI) * wofz(zm))
    else:
        out[~use_asymp] = 1.0 + zm * ((1j * SQRT_PI) * wofz(zm))
    out[use_asymp] = _one_plus_zeta_Z_asymp_array(z[use_asymp])
    return out


def plasma_Z_prime(zeta: complex | np.ndarray) -> complex | np.ndarray:
    """Derivative ``Z'(zeta) = -2 * (1 + zeta * Z(zeta))``."""
    return -2.0 * one_plus_zeta_Z(zeta)


def gamma_n(n: int | np.ndarray, b: float | np.ndarray) -> float | np.ndarray:
    """Scaled modified Bessel function ``Gamma_n(b) = exp(-b) * I_n(b)``."""
    return ive(np.abs(n), b)


def gamma_n_table(n_max: int, b: float) -> np.ndarray:
    """Return array ``[Gamma_0(b), Gamma_1(b), ..., Gamma_{n_max}(b)]``."""
    bf = float(b)
    if bf == 0.0:
        out = np.zeros(n_max + 1, dtype=np.float64)
        out[0] = 1.0
        return out
    if 6.0 <= bf <= 1e4:
        # All-positive Miller downward recurrence: I_{k-1} = (2k/b) I_k + I_{k+1},
        # normalized by Gamma_0 + 2 sum_{k>=1} Gamma_k = 1. Zero cancellation; 3-5x faster than ive.
        n_ref = max(n_max, int(math.ceil(10.0 * math.sqrt(bf))) + 10)
        m_start = n_ref + 24 + int(3.0 * math.sqrt(n_ref))
        two_over_b = 2.0 / bf
        g_next = 0.0
        g_cur = 1e-280
        vals = [0.0] * (n_max + 1)
        s_even = 0.0
        for k in range(m_start, 0, -1):
            g_prev = (two_over_b * k) * g_cur + g_next
            g_next = g_cur
            g_cur = g_prev
            if k - 1 <= n_max:
                vals[k - 1] = g_cur
            if k > 1:
                s_even += g_cur
            if g_cur > 1e200:
                scale = 1e-200
                g_cur *= scale
                g_next *= scale
                s_even *= scale
                if k - 1 <= n_max:
                    for j in range(k - 1, n_max + 1):
                        vals[j] *= scale
        norm = g_cur + 2.0 * s_even
        return np.array(vals, dtype=np.float64) * (1.0 / norm)
    n = np.arange(0, n_max + 1, dtype=np.int64)
    return np.asarray(ive(n, bf), dtype=np.float64)


def auto_max_harmonic_gamma(b: float, tol: float = 1e-14, min_n: int = 16) -> int:
    """Choose ``n_max`` such that ``Gamma_{n_max}(b) < tol`` and ``1 - sum Gamma_n < tol``."""
    n_est = max(min_n, int(math.ceil(b + 10.0 * math.sqrt(max(b, 1.0)) + 16)))
    # Double-check tail and expand if needed (handles extreme b smoothly)
    while True:
        val = float(ive(n_est, float(b)))
        if val < tol or n_est > 2000:
            return n_est
        n_est = int(n_est * 1.5) + 10


def bessel_j_and_dj2(n_arr: np.ndarray, lam: float | np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Compute ``J_n(lam)`` and ``d(J_n^2(lam))/dlam = 2 J_n(lam) J_n'(lam)``.

    Supports broadcasting: e.g. ``n_arr`` shape ``(N_harm, 1)`` and ``lam`` shape ``(1, N_v)``.
    Uses ``J_n'(lam) = 0.5 * (J_{n-1}(lam) - J_{n+1}(lam))`` for exact identity at ``lam = 0``.
    """
    n_arr = np.asarray(n_arr)
    lam_arr = np.asarray(lam, dtype=np.float64)
    jn = jv(n_arr, lam_arr)
    jm1 = jv(n_arr - 1, lam_arr)
    jp1 = jv(n_arr + 1, lam_arr)
    jn_prime = 0.5 * (jm1 - jp1)
    dj2 = 2.0 * jn * jn_prime
    return jn, dj2


_BESSEL_TABLE_MAX_ELEMENTS = 200_000_000   # 1.6 GB of float64 scratch


def bessel_jn_table(n_max: int, lam: float | np.ndarray) -> np.ndarray:
    """``J_n(lam)`` for all integer orders ``n = 0..n_max`` at once, shape ``(n_max + 1, *lam.shape)``.

    Miller downward recurrence ``J_{k-1} = (2k/x) J_k - J_{k+1}`` started well above
    ``max(n_max, x)`` and normalized with ``J_0 + 2 sum_k J_{2k} = 1``; vectorized over ``lam``.
    The downward direction is stable for every order (it damps the ``Y_n`` contamination), so
    tiny high-order values keep full relative accuracy.  Costs one short Python loop instead of
    one library call per ``(n, lam)`` pair: about 9x faster than ``scipy.special.jv`` on the
    ``(64, 140)`` tables of the hot-plasma tensor.  Accuracy against mpmath
    (``tests/test_specfun.py``): absolute error <= 5e-15; relative error ~1e-15 for orders
    above ``x``, rising to ~3e-14 for low orders at ``x ~ 100`` because the recurrence is only
    neutrally stable through the oscillatory region ``n < x`` (``scipy.special.jv`` is a few
    times more accurate there, a few times less accurate at high order).
    For ``|x| < 0.05`` the ascending series is used.
    """
    lam = np.asarray(lam, dtype=np.float64)
    x = np.abs(lam).ravel()
    out = np.empty((n_max + 1, x.size), dtype=np.float64)

    tiny = x < 0.05
    if tiny.any():
        # J_n(x) = (x/2)^n / n! * sum_m (-x^2/4)^m / (m! (n+1)...(n+m)); 6 terms, error < 1e-22 relative
        h = 0.5 * x[tiny]
        q = (-h * h)[None, :]
        n_col = np.arange(n_max + 1, dtype=np.float64)[:, None]
        ratio = np.ones((n_max + 1, h.size), dtype=np.float64)
        if n_max >= 1:
            ratio[1:] = h[None, :] / n_col[1:]
        pref = np.cumprod(ratio, axis=0)                       # (x/2)^n / n!
        ser = 1.0 + q / (5.0 * (n_col + 5.0))
        for m in (4.0, 3.0, 2.0, 1.0):
            ser = 1.0 + q / (m * (n_col + m)) * ser
        out[:, tiny] = pref * ser

    big = ~tiny
    if big.any():
        xb = x[big]
        n_ref = max(n_max, int(math.ceil(float(xb.max()))))
        m_start = n_ref + 24 + int(2.0 * math.sqrt(n_ref))
        m_start += m_start & 1
        if (m_start + 2) * xb.size > _BESSEL_TABLE_MAX_ELEMENTS:
            # The recurrence starts above the largest argument for every column: one huge argument
            # (k_perp -> infinity near a resonance, say) would ask for an enormous scratch table.
            raise ValueError(
                f"bessel_jn_table: largest argument {float(xb.max()):.3g} needs a "
                f"({m_start + 2} x {xb.size}) recurrence table, above the "
                f"{_BESSEL_TABLE_MAX_ELEMENTS:.0e}-element limit; k_perp v_perp / Omega is out of range"
            )
        two_over_x = 2.0 / xb
        coef = np.empty_like(xb)
        tab = np.empty((m_start + 2, xb.size), dtype=np.float64)
        tab[m_start + 1] = 0.0
        tab[m_start] = 1e-280
        for k in range(m_start, 0, -1):
            np.multiply(two_over_x, float(k), out=coef)
            np.multiply(coef, tab[k], out=tab[k - 1])
            tab[k - 1] -= tab[k + 1]
            # The unnormalized sequence grows by at most 2k/x <= 4e4 k per step for x >= 0.05:
            # checking every 8th step keeps it far below overflow.
            if (k & 7) == 0:
                grown = np.abs(tab[k - 1]) > 1e200
                if grown.any():
                    tab[k - 1:, grown] *= 1e-200
        norm = tab[0] + 2.0 * np.sum(tab[2::2], axis=0)
        out[:, big] = tab[: n_max + 1] / norm[None, :]

    if np.any(lam < 0.0):
        odd_neg = (np.arange(n_max + 1) % 2 == 1)[:, None] & (lam.ravel() < 0.0)[None, :]
        out = np.where(odd_neg, -out, out)                     # J_n(-x) = (-1)^n J_n(x)
    return out.reshape((n_max + 1,) + lam.shape)


def bessel_jn_range(n_max: int, lam: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Fast computation of ``J_n(lam)`` and ``d(J_n^2)/dlam`` for ``n = 0..n_max``.

    Computes ``J_0 .. J_{n_max+1}`` once and forms derivatives via three-term recurrence
    ``J_n' = 0.5 * (J_{n-1} - J_{n+1})`` (with ``J_{-1} = -J_1``), cutting Bessel calls by 3x.

    Returns
    -------
    jn : ndarray, shape ``(n_max + 1, *lam.shape)``
    dj2 : ndarray, shape ``(n_max + 1, *lam.shape)``
    """
    lam = np.asarray(lam, dtype=np.float64)
    j_all = bessel_jn_table(n_max + 1, lam)
    jn = j_all[:-1]  # n = 0 .. n_max
    j_prime = np.empty_like(jn)
    j_prime[0] = -j_all[1]  # J_0'(x) = -J_1(x)
    if n_max >= 1:
        j_prime[1:] = 0.5 * (j_all[:-2] - j_all[2:])
    dj2 = 2.0 * jn * j_prime
    return jn, dj2


def cauchy_pwlinear(v_grid: np.ndarray, g_vals: np.ndarray, z: complex | np.ndarray) -> np.ndarray:
    """Exact piecewise-linear Cauchy integral ``I(z) = integral g(v) / (v - z) dv``.

    Parameters
    ----------
    v_grid : ndarray, shape ``(M,)``
        Strictly increasing real grid.
    g_vals : ndarray, shape ``(..., M)``
        Real or complex function values on ``v_grid``.
    z : complex or ndarray broadcastable to ``g_vals.shape[:-1]``
        Complex pole location(s). Uses exact upper-half-plane convention (``Im(z) > 0``);
        if ``Im(z) == 0`` on the interior of ``v_grid``, returns ``PV + i * pi * g(Re z)``;
        if ``Im(z) < 0``, adds the analytic continuation residue ``+2 * pi * i * g(Re z)``
        (accurate for weak damping ``|Im(z)| <<`` smoothness scale of ``g``).
    """
    v = np.asarray(v_grid, dtype=np.float64)
    g = np.asarray(g_vals, dtype=np.complex128)
    z_arr = np.asarray(z, dtype=np.complex128)

    dv = np.diff(v)                          # (M-1,)
    dg = np.diff(g, axis=-1)                 # (..., M-1)
    slope = dg / dv                          # (..., M-1)
    g0 = g[..., :-1]                         # (..., M-1)
    v0 = v[:-1]
    v1 = v[1:]

    # Expand z to (..., 1) for panel broadcasting
    z_exp = z_arr[..., None]
    im_z = np.imag(z_arr)

    # For panels where Im(z) != 0, log((v1 - z)/(v0 - z)) is completely regular.
    # For Im(z) == 0 (real frequency forcing), evaluate at z + i * eps_small (upper limit)
    # where eps_small = 1e-13 * (v[-1] - v[0]) avoids 0/0 while giving exact PV + i*pi*g(x).
    span = float(v[-1] - v[0])
    z_eval = np.where(np.abs(np.imag(z_exp)) < 1e-15 * span, np.real(z_exp) + 1j * (1e-13 * span), z_exp)

    # Evaluate panel integral:
    # For near-field panels (|z - v_mid| <= 4 * dv): exact log formula
    #   int_{v0}^{v1} [g0 + s*(t - v0)] / (t - z) dt = dg + [g0 + s*(z - v0)] * log((v1 - z)/(v0 - z))
    # For far-field panels (|z - v_mid| > 4 * dv): centered Taylor series in u = (dv/2)/(z - v_mid)
    #   eliminates catastrophic cancellation at large |z| (small k_par -> 0 limit!).
    v_mid = 0.5 * (v0 + v1)
    h = 0.5 * dv
    g_mid = 0.5 * (g[..., :-1] + g[..., 1:])
    w = z_eval - v_mid
    far = np.abs(w) > (4.0 * dv)

    panel = np.empty(np.broadcast_shapes(g0.shape, z_eval.shape), dtype=np.complex128)
    # Broadcast helper arrays for indexed masking
    v0_b, v1_b, dg_b, g0_b, s_b, gm_b, h_b, w_b, ze_b = np.broadcast_arrays(
        v0, v1, dg, g0, slope, g_mid, h, w, z_eval
    )

    if np.any(~far):
        m = ~far
        log_term = np.log((v1_b[m] - ze_b[m]) / (v0_b[m] - ze_b[m]))
        panel[m] = dg_b[m] + (g0_b[m] + s_b[m] * (ze_b[m] - v0_b[m])) * log_term

    if np.any(far):
        m = far
        wm = w_b[m]
        hm = h_b[m]
        t = hm / wm
        t2 = t * t
        # int_{-h}^{h} (g_m + s x) / (x - w) dx
        # = -(2 h / w) * sum_{k=0}^{7} [ g_m * t^{2k} / (2k + 1) + (s * h) * t^{2k+1} / (2k + 3) ]
        # At |t| <= 1/8, k=7 truncation error is <= (1/8)^16 < 1e-14 (full FP64!).
        sh = s_b[m] * hm
        gm_m = gm_b[m]
        acc = gm_m + sh * (t / 3.0)
        pow_t2 = t2
        for k in range(1, 8):
            acc = acc + gm_m * (pow_t2 / (2 * k + 1)) + sh * (pow_t2 * t / (2 * k + 3))
            pow_t2 = pow_t2 * t2
        panel[m] = -(2.0 * hm / wm) * acc

    integral = np.sum(panel, axis=-1)

    # Analytic continuation from upper half-plane (Im z > 0) to lower half-plane (Im z < 0):
    # For Im z < 0 and v[0] < Re(z) < v[-1], the raw integral has Im(log) with the opposite sign
    # (-i*pi*g instead of +i*pi*g), so analytic continuation adds +2*pi*i * g(z).
    if np.any(im_z < -1e-15 * span):
        re_z = np.real(z_arr)
        need_ac = (im_z < -1e-15 * span) & (re_z > v[0]) & (re_z < v[-1])
        if np.any(need_ac):
            # Linear interpolation of g(Re z) + first-order Taylor in i * Im(z)
            # (exact for piecewise-linear g inside each panel)
            idx = np.clip(np.searchsorted(v, re_z) - 1, 0, len(v) - 2)
            # Broadcast gather along last axis
            g_interp = np.take_along_axis(g0, idx[..., None], axis=-1)[..., 0]
            s_interp = np.take_along_axis(slope, idx[..., None], axis=-1)[..., 0]
            v0_interp = v0[idx]
            g_at_z = g_interp + s_interp * (z_arr - v0_interp)
            integral = np.where(need_ac, integral + 2j * math.pi * g_at_z, integral)

    return integral


def cauchy_pwlinear_weights(v_grid: np.ndarray, z: complex | np.ndarray) -> np.ndarray:
    """Nodal weights ``W`` of the piecewise-linear Cauchy integral: ``cauchy_pwlinear(v, g, z) == W @ g``.

    The Cauchy integral of the piecewise-linear interpolant is linear in the nodal values ``g_j``,
    and the logarithms depend only on ``(v_grid, z)``.  Returning the weights lets a caller that
    needs the same pole for many integrands (e.g. the 12 Bessel-contracted arrays of one harmonic
    of the hot-plasma tensor) pay for the logs once instead of once per integrand.

    Like :func:`cauchy_pwlinear`, a pole on the real axis is nudged up by ``1e-13`` of the grid span,
    so every panel must be much wider than that (true for any sensible velocity grid).
    Uses exactly the conventions of :func:`cauchy_pwlinear` (real-axis nudge, cancellation-free
    Taylor series on far panels, ``+2 pi i g(z)`` lower-half-plane continuation).

    Parameters
    ----------
    v_grid : ndarray, shape ``(M,)``, strictly increasing.
    z : complex or ndarray, shape ``(P,)``.

    Returns
    -------
    W : complex ndarray, shape ``(P, M)``.
    """
    v = np.asarray(v_grid, dtype=np.float64)
    z_arr = np.atleast_1d(np.asarray(z, dtype=np.complex128))
    n_node = v.size
    dv = np.diff(v)
    v0 = v[:-1]
    span = float(v[-1] - v[0])

    z_eval = np.where(np.abs(z_arr.imag) < 1e-15 * span, z_arr.real + 1j * (1e-13 * span), z_arr)
    h = 0.5 * dv
    w = z_eval[:, None] - (0.5 * (v0 + v[1:]))[None, :]          # (P, M-1)
    far = np.abs(w) > (4.0 * dv)[None, :]

    # Per panel, with t = h / w:   L = log((v1 - z)/(v0 - z)) = log((1 - t)/(1 + t)),
    #                              S = 1 + w L / (2 h) = 1 + L / (2 t).
    # The panel contributes (L/2 - S) to its left node and (L/2 + S) to its right node.
    t = h[None, :] / w
    t2 = t * t
    # Far panels (|t| < 1/8): 8-term series, truncation < (1/8)^16 (identical to cauchy_pwlinear).
    ser_L = 1.0 / 15.0
    ser_S = 1.0 / 17.0
    for k in range(6, -1, -1):
        ser_L = ser_L * t2 + 1.0 / (2 * k + 1)
        ser_S = ser_S * t2 + 1.0 / (2 * k + 3)
    L_far = -2.0 * t * ser_L
    S_far = -t2 * ser_S
    with np.errstate(divide="ignore", invalid="ignore"):
        L_near = np.log((v[1:][None, :] - z_eval[:, None]) / (v0[None, :] - z_eval[:, None]))
        S_near = 1.0 + L_near / (2.0 * t)
    L = np.where(far, L_far, L_near)
    S = np.where(far, S_far, S_near)

    W = np.zeros((z_arr.size, n_node), dtype=np.complex128)
    W[:, :-1] += 0.5 * L - S
    W[:, 1:] += 0.5 * L + S

    # Lower-half-plane analytic continuation: + 2 pi i g(z), g linearly continued inside its panel.
    need_ac = (z_arr.imag < -1e-15 * span) & (z_arr.real > v[0]) & (z_arr.real < v[-1])
    if np.any(need_ac):
        rows = np.nonzero(need_ac)[0]
        idx = np.clip(np.searchsorted(v, z_arr.real[rows]) - 1, 0, n_node - 2)
        frac = (z_arr[rows] - v0[idx]) / dv[idx]
        W[rows, idx] += 2j * math.pi * (1.0 - frac)
        W[rows, idx + 1] += 2j * math.pi * frac
    return W


def pwlinear_hat_moments(v_grid: np.ndarray, r_max: int, v_scale: float) -> np.ndarray:
    """Exact moments of the piecewise-linear hat basis: ``mu[r, j] = integral (v/v_scale)^r phi_j(v) dv / v_scale``.

    For nodal values ``g_j`` the piecewise-linear interpolant has the exact moments
    ``integral v^r g(v) dv = v_scale^(r+1) * (mu[r] @ g)``.  Each panel integrand is a polynomial of
    degree ``r + 1``, integrated exactly by Gauss-Legendre with positive weights (no cancellation,
    unlike the closed-form power differences at high ``r``).  ``mu[0]`` equals the trapezoid weights.

    Returns
    -------
    mu : ndarray, shape ``(r_max + 1, M)``.
    """
    v = np.asarray(v_grid, dtype=np.float64)
    u = v / float(v_scale)
    mid = 0.5 * (u[:-1] + u[1:])
    hh = 0.5 * (u[1:] - u[:-1])
    xi, wq = _gauss_legendre_unit(r_max // 2 + 2)
    uq = mid[:, None] + hh[:, None] * xi[None, :]                 # (M-1, n_quad)
    w_left = wq * 0.5 * (1.0 - xi)
    w_right = wq * 0.5 * (1.0 + xi)
    mu = np.zeros((r_max + 1, v.size), dtype=np.float64)
    pw = np.ones_like(uq)
    for r in range(r_max + 1):
        mu[r, :-1] += hh * (pw @ w_left)
        mu[r, 1:] += hh * (pw @ w_right)
        pw = pw * uq
    return mu


@lru_cache(maxsize=64)
def _gauss_legendre_unit(n_quad: int) -> tuple[np.ndarray, np.ndarray]:
    """Cached Gauss-Legendre nodes and weights on [-1, 1]."""
    nodes, weights = np.polynomial.legendre.leggauss(n_quad)
    return nodes, weights


@lru_cache(maxsize=128)
def juttner_1d_grid(theta_e_rounded: float, n_quad: int = 96) -> tuple[np.ndarray, np.ndarray]:
    """1D relativistic Maxwell-Juttner distribution in ``beta = v_par / c in (-1, 1)``.

    Uses ``f_MJ(beta) dbeta proportional to exp(-(gamma - 1) / theta) * gamma^3 dbeta``
    where ``gamma = 1 / sqrt(1 - beta^2)`` and ``theta = T_e / (m_e c^2)``.
    Normalized so ``sum(weights * f_vals) = 1``.

    Returns
    -------
    beta_nodes : ndarray, shape ``(n_quad,)``
    w_f : ndarray, shape ``(n_quad,)``
        Combined quadrature weights ``w_i * f_MJ(beta_i)`` summing strictly to 1.0.
    """
    nodes, weights = _gauss_legendre_unit(n_quad)
    beta = nodes  # strictly in (-1, 1)
    inv_sqrt = 1.0 / np.sqrt(1.0 - beta * beta)
    gamma = inv_sqrt
    # Use gamma - 1 = beta^2 / (1 + sqrt(1 - beta^2)) * gamma? Wait: gamma - 1 = (1 - sqrt(1-b^2))/sqrt(1-b^2)
    gm1 = (beta * beta) / (np.sqrt(1.0 - beta * beta) * (1.0 + np.sqrt(1.0 - beta * beta)))
    exponent = -gm1 / theta_e_rounded
    # Guard underflow smoothly
    raw = np.where(exponent > -700.0, np.exp(np.maximum(exponent, -700.0)) * (gamma ** 3), 0.0)
    wf = weights * raw
    norm = float(np.sum(wf))
    wf = wf / norm
    return beta, wf


def juttner_1d_superluminal_chi_par_factor(
    omega: complex,
    k_par: float,
    T_e_eV: float,
    c_light: float,
    m_e_kg: float,
    e_charge: float,
    n_quad: int = 96,
) -> complex:
    """Exact 1D relativistic parallel susceptibility factor (momentum-space Vlasov derivation).

    From ``chi_{e, n=0} = +(omega_pe^2 / k^2) Gamma_0 int [k_par (df_0/du_par) / (omega - k_par v_par)] du_par``
    with ``u_par = p_par / m_e = gamma v_par`` and ``dv_par / du_par = gamma^{-3}``,
    integration by parts in ``u_par`` yields:
        ``-(k_par^2) * integral_{-1}^{1} gamma(beta)^{-3} f_MJ(beta) / (omega - k_par c beta)^2 dbeta``.

    Check non-relativistic cold limit (``theta_e -> 0, gamma -> 1, k_par c << |omega|``):
    returns ``-k_par^2 / omega^2``; at 150 keV (``theta_e = 0.294``) includes the exact
    relativistic longitudinal inertia factor ``<gamma^{-3}>``.
    For real ``omega`` with ``|omega / k_par| >= c``, the imaginary part is identically zero.
    """
    theta_e = (T_e_eV * e_charge) / (m_e_kg * c_light * c_light)
    theta_key = round(theta_e, 12)
    beta, wf = juttner_1d_grid(theta_key, n_quad=n_quad)
    inv_gamma3 = (1.0 - beta * beta) ** 1.5
    denom = omega - (k_par * c_light) * beta
    return complex(-(k_par * k_par) * np.sum(wf * inv_gamma3 / (denom * denom)))


@lru_cache(maxsize=128)
def juttner_1d_superluminal_weights(
    theta_e_rounded: float,
    c_light: float,
    n_quad: int = 96,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Cached ``(beta * c, wf * gamma^-3, sum(wf * gamma^-3))`` for fast superluminal Juttner evaluation."""
    beta, wf = juttner_1d_grid(theta_e_rounded, n_quad=n_quad)
    wf_inv_gamma3 = wf * ((1.0 - beta * beta) ** 1.5)
    beta_c = c_light * beta
    return beta_c, wf_inv_gamma3, float(np.sum(wf_inv_gamma3))


@lru_cache(maxsize=128)
def juttner_1d_subluminal_grid(
    theta_e_rounded: float,
    c_light: float,
    n_pts: int = 401,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Cached ``(v_g, df_du, trapz(df_du))`` for fast subluminal 1D Maxwell-Juttner Cauchy evaluation."""
    v_g = np.linspace(-0.9995 * c_light, 0.9995 * c_light, n_pts)
    b_g = v_g / c_light
    sqrt_1mb2 = np.sqrt(1.0 - b_g * b_g)
    gam_g = 1.0 / sqrt_1mb2
    gm1 = (b_g * b_g) / (sqrt_1mb2 * (1.0 + sqrt_1mb2))
    raw = np.where(-gm1 / theta_e_rounded > -700.0, np.exp(np.maximum(-gm1 / theta_e_rounded, -700.0)) * (gam_g ** 3), 0.0)
    f_mj = raw / np.trapezoid(raw, v_g)
    df_du = -(v_g / (c_light * c_light * theta_e_rounded)) * f_mj
    return v_g, df_du, float(np.trapezoid(df_du, v_g))
