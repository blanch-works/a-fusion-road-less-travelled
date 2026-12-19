"""T-231: analytic prolate Hill's-vortex FRC equilibrium, p^2-weighted 3.5 MeV alpha births, reference orbits.

Independent geometry screen (not the T-223 radial fit).  SI units throughout.

Equilibrium (axisymmetric, no toroidal field), inside the prolate separatrix s = (x^2 + y^2)/a^2 + z^2/c^2 <= 1:
    psi = (B0/2) r^2 (s - 1)                        poloidal flux per radian, r A_phi = psi, B = grad psi x grad phi
    Bx  = -B0 x z / c^2,  By = -B0 y z / c^2,  Bz = B0 (2 r^2/a^2 + z^2/c^2 - 1)
    p   = -B0 (4/a^2 + 1/c^2) psi / mu0             Grad-Shafranov: Delta* psi = B0 (4/a^2 + 1/c^2) r^2 = -mu0 r^2 dp/dpsi
    mu0 J = curl B = B0 (4/a^2 + 1/c^2) (y, -x, 0)
  p = 0 on the separatrix (psi = 0 there) and is set to 0 outside (s > 1); the field formula itself is used
  everywhere (it is not a vacuum field outside; orbits are stopped at the first outward s = 1 crossing).
  Defaults a = 1 m, c = 5 m, B0 = 3 T: Bz = +B0 at the separatrix midplane (r = a, z = 0), Bz = -B0 at the centre,
  O-point null ring at r = a/sqrt(2), z = 0 (psi_min = -B0 a^2/8), X-points on the axis at z = +-c.
  p_max = B0^2 (4 + a^2/c^2) / (8 mu0) on the null ring.

Births (launch): fixed 3.5 MeV alphas, isotropic, positions uniform in the ellipsoid reweighted by p^2 (fusion rate
  at fixed temperature) through the exact separable distribution.  With x = a rho sin(th) cos(ph), y = a rho sin(th)
  sin(ph), z = c rho cos(th): p^2 dV ~ rho^6 (1 - rho^2)^2 sin^4(th) drho dcos(th) dph, so u = rho^2 = s ~ Beta(7/2, 3),
  cos(th) = 2 w - 1 with w ~ Beta(3, 3), ph uniform, all independent.  Scrambled Sobol (5 dimensions, n a power of
  two) through the inverse CDFs; velocity direction cos = 2 U - 1, azimuth 2 pi U.  Non-relativistic speed
  SPEED = sqrt(2 E / M_ALPHA) (the relativistic value is 0.05 % lower), consistent with the Newton-Lorentz orbit.

Reference orbit (trace): solve_ivp DOP853 of dx/dt = v, dv/dt = (q/m) v x B, stopped at the first outward s = 1
  crossing (terminal event) or at tmax.  Conserved: kinetic energy, canonical angular momentum
  P_phi = m (x vy - y vx) + q psi (angular_momentum).

Checks (run_checks): force balance J x B = grad p and div B by central differences, J against curl B, separatrix
  topology (psi = 0 and B.n = 0 on s = 1, null ring, X-points, single interior psi minimum, field reversal), birth
  moments against the exact Beta moments and against a p^2-weighted uniform quadrature, energy and P_phi along
  orbits, and the analytic limits: an on-axis orbit (straight line, exits at z = +-c after (c -+ z0)/v) and
  midplane orbits from the null ring (z stays 0; radial turning points from |P_phi - q psi(r, 0)| = m v r; when the
  outer one lies beyond a, exit at r = a after Int dr / v_r).
  No slowing down, no heating claim, no CUDA.

Run (Rule W, through the launcher; about 10 s):
    .venv/Scripts/pythonw.exe scripts/launch.py --slot cpu --name "T-231 equilibrium" --expect-seconds 60 --
        scripts/t231_equilibrium.py [--root DIR] [--quick] [--a 1 --c 5 --B0 3] > out.txt 2>&1
Writes <root>/findings/t231_equilibrium.json (root defaults to the repository) only when run as a script.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from pathlib import Path

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import numpy as np  # noqa: E402
from scipy import stats  # noqa: E402
from scipy.integrate import quad, solve_ivp  # noqa: E402
from scipy.optimize import brentq  # noqa: E402
from scipy.stats import qmc  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT_NAME = "t231_equilibrium.json"

# CODATA 2022
E_CHARGE = 1.602176634e-19            # C (exact)
MU0 = 1.25663706127e-6                # N A^-2
M_ALPHA = 6.6446573450e-27            # kg
Q_ALPHA = 2.0 * E_CHARGE              # C
E_BIRTH = 3.5e6 * E_CHARGE            # J
SPEED = math.sqrt(2.0 * E_BIRTH / M_ALPHA)   # m/s, non-relativistic

# exact moments of the p^2-weighted birth distribution (s = u ~ Beta(7/2, 3), mu = cos(th) = 2 Beta(3, 3) - 1)
EXACT_MOMENTS = {
    "mean_s": 7.0 / 13.0,
    "mean_s2": 21.0 / 65.0,
    "mean_mu2": 1.0 / 7.0,
    "mean_mu4": 1.0 / 21.0,
    "mean_r2_a2": 6.0 / 13.0,
    "mean_z2_c2": 1.0 / 13.0,
    "mean_x_a": 0.0,
    "mean_y_a": 0.0,
    "mean_z_c": 0.0,
}

TOL = {
    "force_balance": 1e-7,      # max |J x B - grad p| / (B0^2 / (mu0 a))
    "current": 1e-7,            # max |curl B / mu0 - J| / (B0 / (mu0 a))
    "divergence": 1e-9,         # max |div B| / (B0 / a)
    "separatrix_flux": 1e-12,   # max |psi| / (B0 a^2 / 8) on s = 1
    "separatrix_normal": 1e-12, # max |B . grad s| / (|B| |grad s|) on s = 1
    "null_field": 1e-13,        # |B| / B0 at the null ring and the X-points
    "launch_moment": 3e-3,
    "quadrature_moment": 5e-3,
    "speed": 1e-12,
    "velocity_moment": 5e-3,
    "energy": 1e-7,             # max |v^2 / v0^2 - 1|
    "pphi": 1e-7,               # max |P_phi - P_phi0| / (m v a)
    "axis_time": 1e-9,
    "turning": 1e-6,            # turning radius error / a
    "exit_time": 1e-7,          # midplane exit time against the quadrature
}

FULL = {"n_launch": 2 ** 14, "n_quad_m": 17, "n_orbits": 16, "tmax": 4.0e-6, "tmax_mid": 2.0e-6, "grid": 401}
QUICK = {"n_launch": 2 ** 12, "n_quad_m": 16, "n_orbits": 2, "tmax": 5.0e-7, "tmax_mid": 1.0e-6, "grid": 161}


# --------------------------------------------------------------------------------------------- equilibrium

def _split(xyz):
    xyz = np.asarray(xyz, dtype=np.float64)
    if xyz.shape[-1] != 3:
        raise ValueError("xyz must have a last axis of length 3")
    return xyz[..., 0], xyz[..., 1], xyz[..., 2]


def shape_s(xyz, a=1.0, c=5.0):
    """Ellipsoid parameter s = (x^2 + y^2)/a^2 + z^2/c^2 (separatrix at s = 1)."""
    x, y, z = _split(xyz)
    return (x * x + y * y) / (a * a) + z * z / (c * c)


def flux(xyz, a=1.0, c=5.0, B0=3.0):
    """psi = (B0/2) r^2 (s - 1) [Wb/rad]; negative inside, zero on the separatrix and the axis."""
    x, y, z = _split(xyz)
    r2 = x * x + y * y
    s = r2 / (a * a) + z * z / (c * c)
    return 0.5 * B0 * r2 * (s - 1.0)


def field(xyz, a=1.0, c=5.0, B0=3.0):
    """B [T], shape (..., 3)."""
    x, y, z = _split(xyz)
    ic2 = 1.0 / (c * c)
    bz = B0 * (2.0 * (x * x + y * y) / (a * a) + z * z * ic2 - 1.0)
    return np.stack([-B0 * x * z * ic2, -B0 * y * z * ic2, bz], axis=-1)


def pressure(xyz, a=1.0, c=5.0, B0=3.0):
    """p [Pa] = -B0 (4/a^2 + 1/c^2) psi / mu0 inside s <= 1, 0 outside."""
    x, y, z = _split(xyz)
    r2 = x * x + y * y
    s = r2 / (a * a) + z * z / (c * c)
    p = -B0 * (4.0 / (a * a) + 1.0 / (c * c)) * (0.5 * B0 * r2 * (s - 1.0)) / MU0
    return np.where(s <= 1.0, p, 0.0)


def current_density(xyz, a=1.0, c=5.0, B0=3.0):
    """J = curl B / mu0 [A/m^2] (uniform toroidal current per unit radius), shape (..., 3)."""
    x, y, z = _split(xyz)
    k = B0 * (4.0 / (a * a) + 1.0 / (c * c)) / MU0
    return np.stack([k * y, -k * x, np.zeros_like(z)], axis=-1)


def angular_momentum(xyz, v, a=1.0, c=5.0, B0=3.0, m=M_ALPHA, q=Q_ALPHA):
    """Canonical angular momentum about the axis P_phi = m (x vy - y vx) + q psi [kg m^2/s] (r A_phi = psi)."""
    x, y, _ = _split(xyz)
    vx, vy, _ = _split(v)
    return m * (x * vy - y * vx) + q * flux(xyz, a, c, B0)


def p_max(a=1.0, c=5.0, B0=3.0):
    """Peak pressure, on the null ring: B0^2 (4 + a^2/c^2) / (8 mu0)."""
    return B0 * B0 * (4.0 + a * a / (c * c)) / (8.0 * MU0)


# ------------------------------------------------------------------------------------------------ births

def _sobol(d, seed):
    try:
        return qmc.Sobol(d=d, scramble=True, rng=seed)
    except TypeError:                                   # SciPy before the rng keyword
        return qmc.Sobol(d=d, scramble=True, seed=seed)


def launch(n, seed=1, a=1.0, c=5.0, B0=3.0):
    """n (a power of two) 3.5 MeV alpha births: positions ~ p^2 in the ellipsoid, isotropic velocities.

    Returns (xyz, v), each (n, 3) float64 in m and m/s.  B0 does not change the distribution (p^2 shape only).
    """
    n = int(n)
    if n < 1 or n & (n - 1):
        raise ValueError(f"n must be a power of two for the Sobol sequence, got {n}")
    U = _sobol(5, seed).random_base2(m=n.bit_length() - 1)
    u = stats.beta.ppf(U[:, 0], 3.5, 3.0)
    mu = 2.0 * stats.beta.ppf(U[:, 1], 3.0, 3.0) - 1.0
    ph = 2.0 * math.pi * U[:, 2]
    rho = np.sqrt(u)
    st = np.sqrt(np.clip(1.0 - mu * mu, 0.0, None))
    xyz = np.stack([a * rho * st * np.cos(ph), a * rho * st * np.sin(ph), c * rho * mu], axis=-1)
    cv = 2.0 * U[:, 3] - 1.0
    pv = 2.0 * math.pi * U[:, 4]
    sv = np.sqrt(np.clip(1.0 - cv * cv, 0.0, None))
    v = SPEED * np.stack([sv * np.cos(pv), sv * np.sin(pv), cv], axis=-1)
    return np.ascontiguousarray(xyz, dtype=np.float64), np.ascontiguousarray(v, dtype=np.float64)


def uniform_ellipsoid(m_pow, seed, a=1.0, c=5.0):
    """Points uniform in s <= 1: 2^m_pow scrambled Sobol points in the bounding box, those inside kept."""
    U = _sobol(3, seed).random_base2(m=int(m_pow))
    xyz = (2.0 * U - 1.0) * np.array([a, a, c])
    return xyz[shape_s(xyz, a, c) <= 1.0]


# ------------------------------------------------------------------------------------------------ orbits

def trace(xyz0, v0, tmax, a=1.0, c=5.0, B0=3.0, m=M_ALPHA, q=Q_ALPHA, rtol=1e-10, atol_rel=1e-12,
          max_step=None, turning=False):
    """Reference single orbit, DOP853, to the first outward s = 1 crossing or tmax.

    Returns a dict: t (N,), y (6, N) states at the accepted steps (last one the exit state if exited), exited,
    t_exit, y_exit, t_turn / y_turn (zeros of r v_r, if turning), status, message, nfev, energy_drift
    (max |v^2/v0^2 - 1|) and pphi_drift (max |P_phi - P_phi0| / (m |v0| a)).
    """
    y0 = np.concatenate([np.asarray(xyz0, dtype=np.float64).reshape(3), np.asarray(v0, dtype=np.float64).reshape(3)])
    v_mag = float(np.linalg.norm(y0[3:]))
    if v_mag == 0.0:
        raise ValueError("zero speed")
    qm = q / m
    ia2 = 1.0 / (a * a)
    ic2 = 1.0 / (c * c)
    b0 = float(B0)

    def rhs(_t, Y):
        x, y, z, vx, vy, vz = Y
        bx = -b0 * x * z * ic2
        by = -b0 * y * z * ic2
        bz = b0 * (2.0 * (x * x + y * y) * ia2 + z * z * ic2 - 1.0)
        return np.array([vx, vy, vz, qm * (vy * bz - vz * by), qm * (vz * bx - vx * bz), qm * (vx * by - vy * bx)])

    def exit_event(_t, Y):
        return (Y[0] * Y[0] + Y[1] * Y[1]) * ia2 + Y[2] * Y[2] * ic2 - 1.0

    exit_event.terminal = True
    exit_event.direction = 1.0
    events = [exit_event]
    if turning:
        def turn_event(_t, Y):
            return Y[0] * Y[3] + Y[1] * Y[4]
        turn_event.terminal = False
        turn_event.direction = 0.0
        events.append(turn_event)

    if max_step is None:
        max_step = 0.05 * min(a, c) / v_mag            # no step crosses more than 5 % of the minor radius
    atol = np.array([atol_rel * a] * 3 + [atol_rel * v_mag] * 3)
    # The event finder has an absolute tolerance in solver time. Resolve
    # crossings in units of one minor-radius transit, then restore SI.
    unit = a / v_mag
    sol = solve_ivp(lambda t, y: unit * rhs(t * unit, y), (0.0, float(tmax)/unit), y0,
                    method="DOP853", rtol=rtol, atol=atol, events=events, max_step=max_step/unit)
    if not sol.success:
        raise ArithmeticError(sol.message)
    sol.t *= unit
    for times in sol.t_events:
        times *= unit
    exited = sol.status == 1 and sol.t_events[0].size > 0
    Y = sol.y
    v2 = np.sum(Y[3:] ** 2, axis=0)
    P = angular_momentum(Y[:3].T, Y[3:].T, a, c, B0, m, q)
    out = {
        "t": sol.t, "y": Y, "exited": bool(exited),
        "t_exit": float(sol.t_events[0][0]) if exited else None,
        "y_exit": sol.y_events[0][0].copy() if exited else None,
        "status": int(sol.status), "message": str(sol.message), "nfev": int(sol.nfev),
        "energy_drift": float(np.max(np.abs(v2 / v2[0] - 1.0))),
        "pphi_drift": float(np.max(np.abs(P - P[0])) / (m * v_mag * a)),
        "pphi0": float(P[0]),
    }
    if turning:
        out["t_turn"] = sol.t_events[1].copy()
        out["y_turn"] = sol.y_events[1].copy() if sol.t_events[1].size else np.zeros((0, 6))
    return out


def psi_midplane(r, a=1.0, B0=3.0):
    r = np.asarray(r, dtype=np.float64)
    return 0.5 * B0 * r * r * (r * r / (a * a) - 1.0)


def midplane_turning_points(r0, vr0, vphi0, a=1.0, c=5.0, B0=3.0, m=M_ALPHA, q=Q_ALPHA, r_far=4.0, n_grid=40001):
    """Radial turning points of a z = 0 orbit started at radius r0 (vz = 0): roots of |P - q psi(r, 0)| = m v r
    nearest r0 on either side.  Returns (r_in, r_out); r_in = 0 if the orbit reaches the axis."""
    v = math.hypot(vr0, vphi0)
    P = m * r0 * vphi0 + q * float(psi_midplane(r0, a, B0))

    def g(r):
        return abs(P - q * float(psi_midplane(r, a, B0))) - m * v * r

    def first_root(grid):
        gv = np.abs(P - q * psi_midplane(grid, a, B0)) - m * v * grid
        idx = np.nonzero(gv > 0.0)[0]
        if idx.size == 0:
            return None
        k = int(idx[0])
        if k == 0:
            return float(grid[0])
        lo, hi = sorted((float(grid[k - 1]), float(grid[k])))
        return brentq(g, lo, hi, xtol=1e-15 * a, rtol=4.0 * np.finfo(float).eps)

    r_in = first_root(np.linspace(r0, 0.0, n_grid))
    r_out = first_root(np.linspace(r0, r_far * a, n_grid))
    return (0.0 if r_in is None else r_in), r_out


def midplane_exit_time(r0, vr0, vphi0, a=1.0, B0=3.0, m=M_ALPHA, q=Q_ALPHA):
    """Time for an outward (vr0 > 0) z = 0 orbit with no turning point in (r0, a) to reach r = a:
    t = Int_{r0}^{a} dr / v_r(r), v_phi(r) = (P - q psi(r, 0)) / (m r), v_r = sqrt(v^2 - v_phi^2)."""
    v2 = vr0 * vr0 + vphi0 * vphi0
    P = m * r0 * vphi0 + q * float(psi_midplane(r0, a, B0))

    def inv_vr(r):
        vphi = (P - q * float(psi_midplane(r, a, B0))) / (m * r)
        return 1.0 / math.sqrt(max(v2 - vphi * vphi, 0.0))

    val, _err = quad(inv_vr, r0, a, epsabs=0.0, epsrel=1e-13, limit=400)
    return float(val)


def midplane_case(chi_deg, a=1.0, c=5.0, B0=3.0, tmax=2.0e-6, rtol=1e-10):
    """Orbit from the null ring (r0 = a/sqrt 2, z = 0) in the midplane, velocity at angle chi from the outward
    radial direction towards +phi.  Compares traced turning radii and exit with the analytic midplane limit."""
    r0 = a / math.sqrt(2.0)
    chi = math.radians(chi_deg)
    vr0, vphi0 = SPEED * math.cos(chi), SPEED * math.sin(chi)
    r_in, r_out = midplane_turning_points(r0, vr0, vphi0, a, c, B0)
    res = trace((r0, 0.0, 0.0), (vr0, vphi0, 0.0), tmax, a, c, B0, rtol=rtol, turning=True)
    yt = res["y_turn"]
    rt = np.hypot(yt[:, 0], yt[:, 1]) if yt.size else np.zeros(0)
    expect_exit = r_out is not None and r_out >= a
    inner = rt[rt < r0]
    outer = rt[rt > r0]
    errs = []
    if inner.size:
        errs.append(float(np.max(np.abs(inner - r_in))) / a)
    if outer.size and not expect_exit:
        errs.append(float(np.max(np.abs(outer - r_out))) / a)
    exit_r_err = None
    if res["exited"]:
        exit_r_err = abs(math.hypot(res["y_exit"][0], res["y_exit"][1]) - a) / a
    t_exit_an = None
    if expect_exit and vr0 > 0.0:
        t_exit_an = midplane_exit_time(r0, vr0, vphi0, a, B0)
    t_exit_err = None
    if res["exited"] and t_exit_an is not None:
        t_exit_err = abs(res["t_exit"] / t_exit_an - 1.0)
    return {
        "chi_deg": chi_deg, "r0": r0, "r_in_analytic": r_in, "r_out_analytic": r_out,
        "expect_exit": bool(expect_exit), "exited": res["exited"], "t_exit": res["t_exit"],
        "t_exit_analytic": t_exit_an, "exit_time_error": t_exit_err,
        "exit_radius_error": exit_r_err,
        "n_turn_inner": int(inner.size), "n_turn_outer": int(outer.size),
        "turning_error": max(errs) if errs else None,
        "max_abs_z": float(np.max(np.abs(res["y"][2]))), "max_abs_vz": float(np.max(np.abs(res["y"][5]))),
        "energy_drift": res["energy_drift"], "pphi_drift": res["pphi_drift"], "nfev": res["nfev"],
    }


# ------------------------------------------------------------------------------------------------ checks

def _fd(fun, pts, h):
    """Central differences: returns D[..., k] = d fun / d x_k (fun scalar) or D[..., i, k] (fun vector)."""
    cols = []
    for k in range(3):
        e = np.zeros(3)
        e[k] = h
        cols.append((fun(pts + e) - fun(pts - e)) / (2.0 * h))
    return np.stack(cols, axis=-1)


def check_equilibrium(pts, a=1.0, c=5.0, B0=3.0, h_rel=1e-5):
    """Force balance, J = curl B / mu0 and div B on interior points (s < 0.999) by central differences."""
    pts = pts[shape_s(pts, a, c) < 0.999]
    h = h_rel * a
    D = _fd(lambda p: field(p, a, c, B0), pts, h)          # D[n, i, k] = dB_i/dx_k
    curl = np.stack([D[:, 2, 1] - D[:, 1, 2], D[:, 0, 2] - D[:, 2, 0], D[:, 1, 0] - D[:, 0, 1]], axis=-1)
    J_fd = curl / MU0
    gp = _fd(lambda p: pressure(p, a, c, B0), pts, h)
    B = field(pts, a, c, B0)
    resid = np.cross(J_fd, B) - gp
    f_scale = B0 * B0 / (MU0 * a)
    div = D[:, 0, 0] + D[:, 1, 1] + D[:, 2, 2]
    out = {
        "n_points": int(pts.shape[0]), "fd_step_m": h,
        "force_residual": float(np.max(np.linalg.norm(resid, axis=-1)) / f_scale),
        "max_grad_p_over_scale": float(np.max(np.linalg.norm(gp, axis=-1)) / f_scale),
        "current_error": float(np.max(np.linalg.norm(J_fd - current_density(pts, a, c, B0), axis=-1))
                               / (B0 / (MU0 * a))),
        "divergence": float(np.max(np.abs(div)) / (B0 / a)),
    }
    out["pass"] = bool(out["force_residual"] < TOL["force_balance"] and out["current_error"] < TOL["current"]
                       and out["divergence"] < TOL["divergence"])
    return out


def check_topology(pts, a=1.0, c=5.0, B0=3.0, n_grid=401):
    """Separatrix is the psi = 0 flux surface s = 1; one O-point null ring, X-points at z = +-c; field reversal."""
    s = shape_s(pts, a, c)
    pts = pts[s > 0.0]
    bnd = pts / np.sqrt(shape_s(pts, a, c))[:, None]
    psi_scale = B0 * a * a / 8.0
    grad_s = np.stack([2 * bnd[:, 0] / a ** 2, 2 * bnd[:, 1] / a ** 2, 2 * bnd[:, 2] / c ** 2], axis=-1)
    Bb = field(bnd, a, c, B0)
    bn = np.abs(np.sum(Bb * grad_s, axis=-1)) / np.maximum(
        np.linalg.norm(Bb, axis=-1) * np.linalg.norm(grad_s, axis=-1), 1e-300)
    inside = pts[shape_s(pts, a, c) < 1.0]
    inside = inside[np.hypot(inside[:, 0], inside[:, 1]) > 1e-9 * a]
    ring = a / math.sqrt(2.0) * np.array([[1.0, 0, 0], [0, 1.0, 0], [-0.6, 0.8, 0]])
    xpts = np.array([[0, 0, c], [0, 0, -c]], dtype=float)
    # (r, z) grid: interior minima of psi, midplane and axis field signs
    rg = np.linspace(0.0, a, n_grid)
    zg = np.linspace(-c, c, n_grid if n_grid % 2 else n_grid + 1)
    R, Z = np.meshgrid(rg, zg, indexing="ij")
    P3 = np.stack([R, np.zeros_like(R), Z], axis=-1)
    psi = flux(P3, a, c, B0)
    inn = shape_s(P3, a, c) < 1.0
    core = psi[1:-1, 1:-1]
    is_min = ((core < psi[:-2, 1:-1]) & (core < psi[2:, 1:-1]) & (core < psi[1:-1, :-2]) & (core < psi[1:-1, 2:])
              & inn[1:-1, 1:-1])
    imin = np.unravel_index(int(np.argmin(np.where(inn, psi, np.inf))), psi.shape)
    rm = np.linspace(0.0, a, 4 * n_grid)[1:-1]
    bz_mid = field(np.stack([rm, 0 * rm, 0 * rm], axis=-1), a, c, B0)[:, 2]
    flips = int(np.count_nonzero(np.diff(np.sign(bz_mid)) != 0))
    k_flip = int(np.nonzero(np.diff(np.sign(bz_mid)) != 0)[0][0]) if flips else -1
    za = np.linspace(-2 * c, 2 * c, 8 * n_grid + 2)
    bz_ax = field(np.stack([0 * za, 0 * za, za], axis=-1), a, c, B0)[:, 2]
    ax_ok = bool(np.all(bz_ax[np.abs(za) < c * (1 - 1e-9)] < 0) and np.all(bz_ax[np.abs(za) > c * (1 + 1e-9)] > 0))
    out = {
        "elongation_c_over_a": c / a,
        "separatrix_volume_m3": 4.0 / 3.0 * math.pi * a * a * c,
        "separatrix_flux": float(np.max(np.abs(flux(bnd, a, c, B0))) / psi_scale),
        "separatrix_pressure_over_pmax": float(np.max(np.abs(pressure(bnd, a, c, B0))) / p_max(a, c, B0)),
        "separatrix_normal_field": float(np.max(bn)),
        "interior_psi_negative": bool(np.all(flux(inside, a, c, B0) < 0.0)),
        "interior_p_positive": bool(np.all(pressure(inside, a, c, B0) > 0.0)),
        "outside_p_zero": bool(np.all(pressure(bnd * 1.01, a, c, B0) == 0.0)),
        "null_ring_radius": a / math.sqrt(2.0),
        "null_ring_field": float(np.max(np.linalg.norm(field(ring, a, c, B0), axis=-1)) / B0),
        "xpoint_field": float(np.max(np.linalg.norm(field(xpts, a, c, B0), axis=-1)) / B0),
        "psi_min_analytic": -B0 * a * a / 8.0,
        "psi_null": float(flux(ring[:1], a, c, B0)[0]),
        "grid_psi_minima": int(np.count_nonzero(is_min)),
        "grid_min_r": float(rg[imin[0]]), "grid_min_z": float(zg[imin[1]]),
        "midplane_bz_sign_changes": flips,
        "midplane_reversal_radius": float(0.5 * (rm[k_flip] + rm[k_flip + 1])) if flips else None,
        "bz_centre": float(field(np.zeros(3), a, c, B0)[2]),
        "bz_separatrix_midplane": float(field(np.array([a, 0.0, 0.0]), a, c, B0)[2]),
        "axis_reversal_at_xpoints": ax_ok,
        "p_max_pa": p_max(a, c, B0),
        "p_null_pa": float(pressure(ring[:1], a, c, B0)[0]),
        "p_max_over_B0sq_2mu0": p_max(a, c, B0) / (B0 * B0 / (2.0 * MU0)),
    }
    dr, dz = rg[1] - rg[0], zg[1] - zg[0]
    out["pass"] = bool(
        out["separatrix_flux"] < TOL["separatrix_flux"] and out["separatrix_normal_field"] < TOL["separatrix_normal"]
        and out["separatrix_pressure_over_pmax"] < TOL["separatrix_flux"]
        and out["interior_psi_negative"] and out["interior_p_positive"] and out["outside_p_zero"]
        and out["null_ring_field"] < TOL["null_field"] and out["xpoint_field"] < TOL["null_field"]
        and abs(out["psi_null"] / out["psi_min_analytic"] - 1.0) < 1e-12
        and abs(out["p_null_pa"] / out["p_max_pa"] - 1.0) < 1e-12
        and out["grid_psi_minima"] == 1
        and abs(out["grid_min_r"] - a / math.sqrt(2.0)) <= dr and abs(out["grid_min_z"]) <= dz
        and flips == 1 and abs(out["midplane_reversal_radius"] - a / math.sqrt(2.0)) <= rm[1] - rm[0]
        and abs(out["bz_centre"] + B0) < 1e-12 * B0 and abs(out["bz_separatrix_midplane"] - B0) < 1e-12 * B0
        and ax_ok)
    return out


def _moments(xyz, a, c, w=None):
    s = shape_s(xyz, a, c)
    zc2 = (xyz[:, 2] / c) ** 2
    mu2 = np.divide(zc2, s, out=np.zeros_like(s), where=s > 0)
    w = np.ones_like(s) if w is None else w
    W = np.sum(w)

    def mean(f):
        return float(np.sum(w * f) / W)

    return {
        "mean_s": mean(s), "mean_s2": mean(s * s), "mean_mu2": mean(mu2), "mean_mu4": mean(mu2 * mu2),
        "mean_r2_a2": mean((xyz[:, 0] ** 2 + xyz[:, 1] ** 2) / a ** 2), "mean_z2_c2": mean(zc2),
        "mean_x_a": mean(xyz[:, 0] / a), "mean_y_a": mean(xyz[:, 1] / a), "mean_z_c": mean(xyz[:, 2] / c),
    }


def check_distribution(xyz, v, a=1.0, c=5.0, B0=3.0, quad_m=17, seed=1):
    """Birth moments against the exact Beta moments and a p^2-weighted uniform Sobol quadrature; velocities."""
    emp = _moments(xyz, a, c)
    q_pts = uniform_ellipsoid(quad_m, seed + 7919, a, c)
    quad = _moments(q_pts, a, c, w=pressure(q_pts, a, c, B0) ** 2)
    sp = np.linalg.norm(v, axis=-1)
    vs = v / SPEED
    cov = vs.T @ vs / vs.shape[0]
    out = {
        "n": int(xyz.shape[0]), "exact": EXACT_MOMENTS, "launch": emp, "quadrature": quad,
        "quadrature_points": int(q_pts.shape[0]),
        "launch_vs_exact": max(abs(emp[k] - EXACT_MOMENTS[k]) for k in EXACT_MOMENTS),
        "quadrature_vs_exact": max(abs(quad[k] - EXACT_MOMENTS[k]) for k in EXACT_MOMENTS),
        "max_s": float(np.max(shape_s(xyz, a, c))),
        "speed_error": float(np.max(np.abs(sp / SPEED - 1.0))),
        "velocity_mean": float(np.max(np.abs(vs.mean(axis=0)))),
        "velocity_cov_error": float(np.max(np.abs(cov - np.eye(3) / 3.0))),
        "position_velocity_corr": float(np.max(np.abs(np.corrcoef(np.hstack([xyz, v]).T)[:3, 3:]))),
    }
    out["pass"] = bool(out["launch_vs_exact"] < TOL["launch_moment"]
                       and out["quadrature_vs_exact"] < TOL["quadrature_moment"]
                       and out["max_s"] <= 1.0 and out["speed_error"] < TOL["speed"]
                       and out["velocity_mean"] < TOL["velocity_moment"]
                       and out["velocity_cov_error"] < TOL["velocity_moment"])
    return out


def check_axis(a=1.0, c=5.0, B0=3.0):
    """On the axis B is along z: straight line, exits at z = +c (vz > 0) or -c (vz < 0) after |c -+ z0| / v."""
    cases = []
    for z0, sgn in ((0.0, 1.0), (-0.4 * c, 1.0), (0.3 * c, -1.0)):
        tmax = 4.0 * c / SPEED
        res = trace((0.0, 0.0, z0), (0.0, 0.0, sgn * SPEED), tmax, a, c, B0)
        t_an = (c - sgn * z0) / SPEED
        cases.append({
            "z0": z0, "vz_sign": sgn, "exited": res["exited"], "t_exit": res["t_exit"], "t_exit_analytic": t_an,
            "time_error": abs(res["t_exit"] / t_an - 1.0) if res["exited"] else None,
            "z_exit": float(res["y_exit"][2]) if res["exited"] else None,
            "max_offaxis": float(np.max(np.abs(res["y"][:2]))) + float(np.max(np.abs(res["y"][3:5]))),
            "energy_drift": res["energy_drift"],
        })
    ok = all(cs["exited"] and cs["time_error"] < TOL["axis_time"] and cs["max_offaxis"] == 0.0
             and abs(cs["z_exit"] - cs["vz_sign"] * c) < 1e-9 * c for cs in cases)
    return {"cases": cases, "pass": bool(ok)}


def check_midplane(a=1.0, c=5.0, B0=3.0, tmax=2.0e-6):
    cases = [midplane_case(chi, a, c, B0, tmax) for chi in (0.0, 60.0, -60.0)]
    ok = True
    for cs in cases:
        ok &= cs["max_abs_z"] == 0.0 and cs["max_abs_vz"] == 0.0
        ok &= cs["energy_drift"] < TOL["energy"] and cs["pphi_drift"] < TOL["pphi"]
        if cs["turning_error"] is not None:
            ok &= cs["turning_error"] < TOL["turning"]
        if cs["expect_exit"]:
            ok &= bool(cs["exited"]) and cs["exit_radius_error"] is not None and cs["exit_radius_error"] < 1e-9
            ok &= cs["exit_time_error"] is not None and cs["exit_time_error"] < TOL["exit_time"]
        else:
            ok &= (not cs["exited"]) and cs["n_turn_inner"] > 0 and cs["n_turn_outer"] > 0
    # integrator convergence on the regular chi = 0 orbit
    scan = {f"{rt:.0e}": midplane_case(0.0, a, c, B0, tmax, rtol=rt)["turning_error"] for rt in (1e-7, 1e-9)}
    scan["1e-10"] = cases[0]["turning_error"]
    return {"cases": cases, "rtol_scan_turning_error": scan, "pass": bool(ok)}


def check_sample_orbits(xyz, v, n_orbits, tmax, a=1.0, c=5.0, B0=3.0):
    rows = []
    for i in range(min(n_orbits, xyz.shape[0])):
        res = trace(xyz[i], v[i], tmax, a, c, B0)
        rows.append({"i": i, "s0": float(shape_s(xyz[i], a, c)), "exited": res["exited"], "t_exit": res["t_exit"],
                     "energy_drift": res["energy_drift"], "pphi_drift": res["pphi_drift"], "nfev": res["nfev"]})
    e = max((r["energy_drift"] for r in rows), default=0.0)
    p = max((r["pphi_drift"] for r in rows), default=0.0)
    return {"tmax_s": tmax, "n": len(rows), "n_exited_before_tmax": sum(r["exited"] for r in rows),
            "max_energy_drift": e, "max_pphi_drift": p, "orbits": rows,
            "pass": bool(e < TOL["energy"] and p < TOL["pphi"])}


def run_checks(a=1.0, c=5.0, B0=3.0, seed=1, n_launch=FULL["n_launch"], n_quad_m=FULL["n_quad_m"],
               n_orbits=FULL["n_orbits"], tmax=FULL["tmax"], tmax_mid=FULL["tmax_mid"], grid=FULL["grid"]):
    t0 = time.perf_counter()
    xyz, v = launch(n_launch, seed, a, c, B0)
    fb_pts = np.vstack([xyz, uniform_ellipsoid(12, seed + 104729, a, c)])
    res = {
        "test": "T-231",
        "description": "analytic prolate Hill's-vortex FRC; independent geometry screen, not the T-223 radial fit",
        "scope": "equilibrium, p^2-weighted 3.5 MeV alpha births and collisionless reference orbits only; "
                 "no slowing down, no heating claim",
        "parameters": {"a_m": a, "c_m": c, "B0_T": B0, "seed": seed, "n_launch": n_launch, "n_quad_pow2": n_quad_m,
                       "n_orbits": n_orbits, "tmax_s": tmax, "tmax_midplane_s": tmax_mid, "grid": grid},
        "constants": {"M_ALPHA": M_ALPHA, "Q_ALPHA": Q_ALPHA, "MU0": MU0, "E_BIRTH_J": E_BIRTH, "SPEED": SPEED,
                      "larmor_radius_at_B0_m": M_ALPHA * SPEED / (Q_ALPHA * B0),
                      "gyro_period_at_B0_s": 2.0 * math.pi * M_ALPHA / (Q_ALPHA * B0)},
        "tolerances": TOL,
        "equilibrium": check_equilibrium(fb_pts, a, c, B0),
        "topology": check_topology(xyz, a, c, B0, grid),
        "distribution": check_distribution(xyz, v, a, c, B0, n_quad_m, seed),
        "axis_orbits": check_axis(a, c, B0),
        "midplane_null_orbits": check_midplane(a, c, B0, tmax_mid),
        "sample_orbits": check_sample_orbits(xyz, v, n_orbits, tmax, a, c, B0),
    }
    res["all_pass"] = bool(all(res[k]["pass"] for k in ("equilibrium", "topology", "distribution", "axis_orbits",
                                                         "midplane_null_orbits", "sample_orbits")))
    res["wall_seconds"] = time.perf_counter() - t0
    return res


def _jsonable(o):
    if isinstance(o, dict):
        return {str(k): _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return _jsonable(o.tolist())
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, (float, np.floating)):
        f = float(o)
        return f if math.isfinite(f) else None
    return o


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--root", default=str(ROOT), help="output root; the JSON goes to <root>/findings/")
    ap.add_argument("--quick", action="store_true", help="small sizes (tests)")
    ap.add_argument("--a", type=float, default=1.0)
    ap.add_argument("--c", type=float, default=5.0)
    ap.add_argument("--B0", type=float, default=3.0)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--n-launch", type=int, default=None)
    ap.add_argument("--n-orbits", type=int, default=None)
    ap.add_argument("--tmax", type=float, default=None)
    args = ap.parse_args(argv)
    cfg = dict(QUICK if args.quick else FULL)
    for key, val in (("n_launch", args.n_launch), ("n_orbits", args.n_orbits), ("tmax", args.tmax)):
        if val is not None:
            cfg[key] = val
    res = run_checks(args.a, args.c, args.B0, args.seed, cfg["n_launch"], cfg["n_quad_m"], cfg["n_orbits"],
                     cfg["tmax"], cfg["tmax_mid"], cfg["grid"])
    res["parameters"]["quick"] = bool(args.quick)
    out = Path(args.root) / "findings" / OUT_NAME
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(_jsonable(res), indent=2) + "\n", encoding="utf-8")
    eq, tp, ds = res["equilibrium"], res["topology"], res["distribution"]
    print(f"T-231 a={args.a} c={args.c} B0={args.B0}: all_pass={res['all_pass']} ({res['wall_seconds']:.1f} s)")
    print(f"  force {eq['force_residual']:.2e}  divB {eq['divergence']:.2e}  J {eq['current_error']:.2e}  "
          f"sep psi {tp['separatrix_flux']:.1e} B.n {tp['separatrix_normal_field']:.1e}  topology {tp['pass']}")
    print(f"  births: launch-exact {ds['launch_vs_exact']:.2e}  quad-exact {ds['quadrature_vs_exact']:.2e}  "
          f"speed {ds['speed_error']:.1e}")
    print(f"  axis {res['axis_orbits']['pass']}  midplane {res['midplane_null_orbits']['pass']}  "
          f"sample dE {res['sample_orbits']['max_energy_drift']:.1e} dP {res['sample_orbits']['max_pphi_drift']:.1e}")
    print(f"  wrote {out}")
    return 0 if res["all_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
