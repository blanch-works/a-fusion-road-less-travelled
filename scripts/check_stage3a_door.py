"""Particle test of "the door": an RF coil in a low-field barrier cell that traps helium ash behind a 50 T throat.

Tandem mirror for p-B11.  Central cell potential 0; inner throat ``B_t = 50 T`` at potential 0; behind it a flat
barrier cell (field ``B_b``, potential ``phi_b = -0.30 MV``) with an RF coil of length ``L_rf`` (transverse field
rotating in the ion sense, ``omega = 1.02 Omega_alpha(B_b)``, ``k_par = 0.30 1/m``, travelling outward); behind it the
plug at ``phi_p = +1.13 MV``.  The coil is meant to raise the perpendicular energy of helium so that it can no longer
pass back through the throat; a pump removes what is trapped in the barrier cell.

Parts (see the task brief of 2026-12-08, "particle test of the door"):

* ``A``  the kick of one coil transit by full orbit (Boris, exact rotation angle) in the uniform barrier field,
         against the transit-integral quadrature; acceptance A1-A5 and table A.
* ``B``  Monte Carlo of the fate of helium (several visits) and of fuel ions (one entry) on the kick map, with the
         pump as a per-bounce hazard carried as exact weights for all pump times at once; control with the wave
         off; tolerance curves for an off-resonant fuel kick; pass marks M1-M3 per case.
* ``C``  full orbits over 40 bounces in the throat / barrier / plug profiles, testing the random-phase assumption
         of part B.
* ``D``  part B's fuel model with Coulomb pitch scattering in the barrier cell (one Gaussian kick in pitch angle at
         fixed W per one-way pass, fast-test-ion rate), pump times 0.1 ms - 1 s, horizon 5 s; acceptance D1-D5;
         written to its own file (``--out-d``).
* ``E``  part D's RF-off model at reactor length: central cell 20 - 1000 m, barrier 6 - 20 m at 3 T, pump times
         10 ms - 10 s, the barrier's scatterer density iterated to be that of the fuel ions that enter it (passing
         plus trapped); drain times of both fuels; written to ``--out-e``.

Physics note found while building it (reported, not tuned): the wave's magnetic field ``B1 = (k/omega) z x E``
adds ``v_par z x B1 = -(k v_par/omega) E`` to the perpendicular force, so the full orbit gives the transit integral
times the Doppler factor ``(1 - k v_par / omega)``; the chair's quadrature leaves it out.  Part B uses the factor
(``DOPPLER = True``) because part A shows that the full orbit carries it.  ``Delta K_par = k v/(omega - k v)
Delta K_perp`` for the same reason (equivalently ``Delta K_par / Delta K = k v / omega``).

CPU only, NumPy, one process, idle priority.

Usage:
    python scripts/check_stage3a_door.py [--part A B C D E] [--out findings/stage3a_door.json]
        [--out-d findings/stage3a_door_collisions.json] [--out-e findings/stage3a_plug_reactor_length.json]
        [--workers N] [--smoke] [--fresh]

Parts E and Edfuel (minutes to tens of minutes) report to the Run Console (``opentrap.runctl.RunReporter``): one
phase per fuel case for the barrier iteration (one unit per population, i.e. one ``sim_pop_E`` call; planned for
``E_MAXIT`` iterations, the later ones dropped as each fixed point converges) and one for the scattering-rate
sensitivity.  Every finished population goes at once to ``<out>.checkpoint.jsonl`` (results bit for bit); re-running
the same command continues from it, ``--fresh`` starts over, and it is deleted once the output is written.  A
``PAUSE`` flag (repo root or ``OPENTRAP_HOME``), ``<out>.pause`` or the console's pause stops the run after the
populations in flight (exit code 3).  ``--workers`` processes (default 1), each at idle priority.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
import time
import warnings
from pathlib import Path
from typing import Any, NamedTuple

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_var] = "1"

import numpy as np  # noqa: E402
from scipy.special import wofz  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

# ----------------------------------------------------------------------------------------------- constants
E = 1.602176634e-19
AMU = 1.66053906660e-27
ME_U = 5.485799e-4
KEV = 1e3 * E
MEV = 1e6 * E
SP = {  # (charge number, mass in u)
    "He": (2, 4.002602 - 2 * ME_U),
    "p": (1, 1.007276),
    "B11": (5, 11.009305 - 5 * ME_U),
}
B0 = 10.0
B_T = 50.0
PHI_B = -0.30e6          # V
PHI_P = 1.13e6           # V
K_PAR = 0.30             # 1/m
W_RATIO = 1.02           # omega / Omega_alpha(B_b)
GAUSS_FWHM_DIV = 4.7096  # sigma = L_rf / 4.7096
GAUSS_TRUNC = 6.0
LB_EXTRA = 8.0           # L_b = L_rf + 8 m
L_C = 20.0
T_FUEL = 300.0 * KEV
T_MAX = 0.05             # s
TAUS = (1e-4, 3e-4, 1e-3, 3e-3, 1e-2)
DOPPLER = True
SEED = 20261208
ENV_CODE = {"sin2": 0, "gauss": 1}


def mass(sp: str) -> float:
    return SP[sp][1] * AMU


def charge(sp: str) -> float:
    return SP[sp][0] * E


def omega_alpha(B_b):
    Z, A = SP["He"]
    return Z * E * np.asarray(B_b, float) / (A * AMU)


def wave_omega(B_b):
    return W_RATIO * omega_alpha(B_b)


# ------------------------------------------------------------------------------- transit integral |I| / tau
def F_sin2(x):
    """|int_0^1 sin^2(pi s) exp(i x s) ds| (= |I| / tau for the sin2 envelope, x = dw tau)."""
    x = np.asarray(x, float)
    ax = np.abs(x)
    out = np.empty_like(x)
    big = ax > 10.0
    if np.any(big):
        xb = x[big]
        out[big] = 4.0 * math.pi ** 2 * np.abs(np.sin(0.5 * xb)) / (np.abs(xb) * np.abs(xb * xb - 4.0 * math.pi ** 2))
    sm = ~big
    if np.any(sm):
        xs = x[sm]
        tp = 2.0 * math.pi
        out[sm] = np.abs(0.5 * np.sinc(xs / tp) + 0.25 * np.sinc((xs + tp) / tp) + 0.25 * np.sinc((xs - tp) / tp))
    return out


def F_gauss_exact(x):
    """|int g(s) exp(i x s / L) ds| / L for the Gaussian envelope (sigma = L/4.7096, truncated at +-6 sigma)."""
    x = np.asarray(x, float)
    A = GAUSS_TRUNC / math.sqrt(2.0)
    beta = x * math.sqrt(2.0) / GAUSS_FWHM_DIV
    w = wofz(-0.5 * beta + 1j * A)
    val = np.exp(-0.25 * beta * beta) - math.exp(-A * A) * np.real(np.exp(-1j * A * beta) * w)
    return math.sqrt(2.0 * math.pi) / GAUSS_FWHM_DIV * np.abs(val)


_GX_MAX = 4000.0
_GX_STEP = 0.005
_GX = np.arange(-_GX_MAX, _GX_MAX + 0.5 * _GX_STEP, _GX_STEP)
_GF = None


def F_gauss(x):
    """Tabulated ``F_gauss_exact`` (linear interpolation, step 0.005; exact outside the table)."""
    global _GF
    if _GF is None:
        _GF = F_gauss_exact(_GX)
    x = np.asarray(x, float)
    out = np.interp(x, _GX, _GF)
    far = np.abs(x) > _GX_MAX
    if np.any(far):
        out[far] = F_gauss_exact(x[far])
    return out


def F_env(x, env):
    """``env``: integer array (0 sin2, 1 gauss) broadcast against ``x``."""
    x = np.asarray(x, float)
    env = np.broadcast_to(np.asarray(env), x.shape)
    out = np.empty_like(x)
    m0 = env == 0
    if np.any(m0):
        out[m0] = F_sin2(x[m0])
    if np.any(~m0):
        out[~m0] = F_gauss(x[~m0])
    return out


def du_law(q, m, B_b, L, E0, env, v, doppler=DOPPLER):
    """|Delta u| of one coil transit at signed parallel speed ``v`` (> 0 outward), no initial perpendicular speed."""
    om = wave_omega(B_b)
    Om = q * B_b / m
    av = np.abs(v)
    tau = L / av
    x = (om - K_PAR * v - Om) * tau
    D = np.abs(1.0 - K_PAR * v / om) if doppler else 1.0
    return (q / m) * E0 * D * tau * F_env(x, env)


def chair_kick(sp, K_cell_MeV, B_b, L_rf, E0=5e4, k_par=0.30, phi_b_MV=0.30, n=4001):
    """Verbatim the chair's quadrature (ledger check 27): keV, sin2, outward, all entry energy parallel."""
    Z, A = SP[sp]
    mu = AMU
    e = E
    m = A * mu
    q = Z * e
    Om = q * B_b / m
    Om_a = SP["He"][0] * e * B_b / (SP["He"][1] * mu)
    w = 1.02 * Om_a
    Kpar = (K_cell_MeV + Z * phi_b_MV) * 1e6 * e
    v = np.sqrt(2 * Kpar / m)
    tau = L_rf / v
    t = np.linspace(0, tau, n)
    env = np.sin(np.pi * t / tau) ** 2
    dw = w - k_par * v - Om
    I = np.trapezoid(env * np.exp(1j * dw * t), t)
    dv = (q / m) * E0 * abs(I)
    return 0.5 * m * dv ** 2 / e / 1e3


def kick_quad(sp, K_cell_MeV, B_b, L_rf, E0=5e4, env="sin2", direction=+1, doppler=True, n=20001):
    """Numerical transit quadrature (keV) for either envelope and direction, with or without the Doppler factor."""
    Z, A = SP[sp]
    m, q = A * AMU, Z * E
    Kpar = (K_cell_MeV * 1e6 - Z * PHI_B) * E
    v = direction * math.sqrt(2 * Kpar / m)
    om = float(wave_omega(B_b))
    Om = q * B_b / m
    dw = om - K_PAR * v - Om
    if env == "sin2":
        s = np.linspace(0.0, L_rf, n)
        g = np.sin(np.pi * s / L_rf) ** 2
    else:
        sig = L_rf / GAUSS_FWHM_DIV
        s = np.linspace(-GAUSS_TRUNC * sig, GAUSS_TRUNC * sig, n)
        g = np.exp(-0.5 * (s / sig) ** 2)
    t = s / abs(v)
    I = np.trapezoid(g * np.exp(1j * dw * t), t)
    D = abs(1.0 - K_PAR * v / om) if doppler else 1.0
    dv = (q / m) * E0 * D * abs(I)
    return 0.5 * m * dv ** 2 / KEV


def law_dK1(sp, K_cell_MeV, B_b, L_rf, E0=5e4, env="sin2", direction=+1, doppler=True):
    Z, A = SP[sp]
    m, q = A * AMU, Z * E
    Kpar = (K_cell_MeV * 1e6 - Z * PHI_B) * E
    v = direction * math.sqrt(2 * Kpar / m)
    du = du_law(q, m, B_b, L_rf, E0, np.array([ENV_CODE[env]]), np.array([v]), doppler=doppler)[0]
    return 0.5 * m * du * du / KEV


# ----------------------------------------------------------------------------------- part A: full orbit
def transit_full_orbit(q, m, B_b, L, E0, env, v_par, u0=None, theta0=None, spp=200, margin_frac=0.01):
    """Boris (exact rotation angle) through one coil in the uniform field ``B_b z`` plus the wave (E and B1).

    All arguments are arrays of one length (``env`` integer codes).  Returns a dict of arrays: ``u`` (final complex
    perpendicular velocity), ``dKperp``, ``dKpar``, ``dK``, ``work`` (sum of q E . v dt), all in J, and ``nsteps``.
    """
    q, m, B_b, L, E0, v_par = (np.asarray(a, float) for a in (q, m, B_b, L, E0, v_par))
    env = np.asarray(env)
    n = q.size
    u0 = np.zeros(n, complex) if u0 is None else np.asarray(u0, complex)
    theta0 = np.zeros(n) if theta0 is None else np.asarray(theta0, float)
    om = wave_omega(B_b)
    Om = q * B_b / m
    sig = L / GAUSS_FWHM_DIV
    a = np.where(env == 0, 0.0, 0.5 * L - GAUSS_TRUNC * sig)
    b = np.where(env == 0, L, 0.5 * L + GAUSS_TRUNC * sig)
    length = b - a
    margin = margin_frac * length
    z = np.where(v_par > 0, a - margin, b + margin)
    T = (length + 2 * margin) / np.abs(v_par)
    N = int(math.ceil(np.max(spp * T * Om / (2 * math.pi))))
    dt = T / N
    vx, vy, vz = u0.real.copy(), u0.imag.copy(), v_par.copy()
    v0sq = vx * vx + vy * vy + vz * vz
    vz0 = vz.copy()
    uperp0 = vx * vx + vy * vy
    work = np.zeros(n)
    qm = q / m
    kk = K_PAR / om
    for i in range(N):
        t = i * dt
        if True:
            s = z - np.where(env == 0, 0.0, 0.5 * L)
            g = np.where(env == 0,
                         np.where((z > 0) & (z < L), np.sin(np.pi * z / np.maximum(L, 1e-30)) ** 2, 0.0),
                         np.where(np.abs(s) <= GAUSS_TRUNC * sig, np.exp(-0.5 * (s / sig) ** 2), 0.0))
        ph = om * t - K_PAR * z - theta0
        Ex = E0 * g * np.cos(ph)
        Ey = -E0 * g * np.sin(ph)
        B1x = -kk * Ey
        B1y = kk * Ex
        h = 0.5 * qm * dt
        mx, my, mz = vx + h * Ex, vy + h * Ey, vz
        Bx, By, Bz = B1x, B1y, B_b
        Bm = np.sqrt(Bx * Bx + By * By + Bz * Bz)
        tf = np.tan(0.5 * qm * Bm * dt) / Bm
        tx, ty, tz = Bx * tf, By * tf, Bz * tf
        px = mx + (my * tz - mz * ty)
        py = my + (mz * tx - mx * tz)
        pz = mz + (mx * ty - my * tx)
        sf = 2.0 / (1.0 + tx * tx + ty * ty + tz * tz)
        sx, sy, sz = tx * sf, ty * sf, tz * sf
        nx = mx + (py * sz - pz * sy) + h * Ex
        ny = my + (pz * sx - px * sz) + h * Ey
        nz = mz + (px * sy - py * sx)
        work += q * dt * 0.5 * (Ex * (vx + nx) + Ey * (vy + ny))
        vx, vy, vz = nx, ny, nz
        z = z + vz * dt
    u = vx + 1j * vy
    return {
        "u": u,
        "dKperp": 0.5 * m * (vx * vx + vy * vy - uperp0),
        "dKpar": 0.5 * m * (vz * vz - vz0 * vz0),
        "dK": 0.5 * m * (vx * vx + vy * vy + vz * vz - v0sq),
        "work": work,
        "nsteps": N,
        "vz0": vz0,
        "om": om,
    }


def _entry(sp, K_cell_MeV):
    Z, A = SP[sp]
    m = A * AMU
    Kpar = (K_cell_MeV * 1e6 - Z * PHI_B) * E
    return Z * E, m, math.sqrt(2 * Kpar / m)


def table_A(E0=5e4, spp=200):
    """Full-orbit dK1 (keV) for the table; one vectorised batch per species."""
    energies = {"He": (0.1, 0.3, 0.5, 0.75, 1.5, 2.5), "p": (0.15, 0.3, 0.6, 1.2), "B11": (0.15, 0.3, 0.6, 1.2)}
    rows = []
    for sp, Ks in energies.items():
        recs = []
        for B_b in (2.0, 2.5, 3.0):
            for L in (4.0, 8.0, 12.0):
                for env in ("sin2", "gauss"):
                    for K in Ks:
                        for d in (+1, -1):
                            recs.append((B_b, L, env, K, d))
        q = np.empty(len(recs)); m = np.empty(len(recs)); v = np.empty(len(recs))
        for i, (B_b, L, env, K, d) in enumerate(recs):
            qi, mi, vi = _entry(sp, K)
            q[i], m[i], v[i] = qi, mi, d * vi
        res = transit_full_orbit(q, m, [r[0] for r in recs], [r[1] for r in recs], np.full(len(recs), E0),
                                 np.array([ENV_CODE[r[2]] for r in recs]), v, spp=spp)
        dK1 = 0.5 * m * np.abs(res["u"]) ** 2 / KEV
        for i, (B_b, L, env, K, d) in enumerate(recs):
            law = law_dK1(sp, K, B_b, L, E0, env, d, doppler=True)
            law0 = law_dK1(sp, K, B_b, L, E0, env, d, doppler=False)
            rows.append({"species": sp, "B_b": B_b, "L_rf": L, "env": env, "K_cell_MeV": K,
                         "direction": "out" if d > 0 else "in", "dK1_keV": float(dK1[i]),
                         "law_keV": float(law), "law_no_doppler_keV": float(law0)})
    return rows


def acceptance_A(spp=200, fast=False):
    """A1-A5.  Returns a dict of results with pass flags (the A1 flag against the chair's quadrature as specified,
    and against the Doppler-corrected quadrature)."""
    res: dict[str, Any] = {}
    Ks = (0.1, 0.3, 0.5, 2.5)
    q = np.empty(4); m = np.empty(4); v = np.empty(4)
    for i, K in enumerate(Ks):
        q[i], m[i], v[i] = _entry("He", K)
    fo = transit_full_orbit(q, m, np.full(4, 2.0), np.full(4, 4.0), np.full(4, 5e4), np.zeros(4, int), v, spp=spp)
    dk_fo = 0.5 * m * np.abs(fo["u"]) ** 2 / KEV
    chair = np.array([chair_kick("He", K, 2.0, 4.0) for K in Ks])
    corr = np.array([kick_quad("He", K, 2.0, 4.0, doppler=True) for K in Ks])
    dopp = (1 - K_PAR * v / fo["om"]) ** 2
    res["A1"] = {
        "K_cell_MeV": list(Ks), "full_orbit_keV": dk_fo.tolist(), "chair_keV": chair.tolist(),
        "doppler_quad_keV": corr.tolist(),
        "rel_dev_vs_chair": (dk_fo / chair - 1).tolist(), "rel_dev_vs_doppler_quad": (dk_fo / corr - 1).tolist(),
        "doppler_factor_sq": dopp.tolist(),
        "pass_vs_chair_1pct": bool(np.all(np.abs(dk_fo / chair - 1) < 0.01)),
        "pass_vs_doppler_quad_1pct": bool(np.all(np.abs(dk_fo / corr - 1) < 0.01)),
    }
    # A3 on the same transits
    rel_energy = np.abs(fo["dK"] - fo["work"]) / np.abs(fo["dK"])
    ratio = fo["dKpar"] / fo["dK"]
    expect = K_PAR * v / fo["om"]
    res["A3"] = {
        "K_cell_MeV": list(Ks), "rel_err_energy_vs_work": rel_energy.tolist(),
        "dKpar_over_dK": ratio.tolist(), "k_vpar_over_omega": expect.tolist(),
        "rel_dev_ratio": (ratio / expect - 1).tolist(),
        "pass": bool(np.all(rel_energy < 1e-6) and np.all(np.abs(ratio / expect - 1) < 0.05)),
    }
    # A4 halving the step
    fo2 = transit_full_orbit(q, m, np.full(4, 2.0), np.full(4, 4.0), np.full(4, 5e4), np.zeros(4, int), v,
                             spp=2 * spp)
    dk2 = 0.5 * m * np.abs(fo2["u"]) ** 2 / KEV
    res["A4"] = {"K_cell_MeV": list(Ks), "dK1_spp": dk_fo.tolist(), "dK1_2spp": dk2.tolist(),
                 "rel_change": (dk2 / dk_fo - 1).tolist(), "pass": bool(np.all(np.abs(dk2 / dk_fo - 1) < 0.002))}
    # A2 linearity: K_cell 0.3 MeV helium, Kperp_b 5 and 20 keV, 64 phases
    nph = 64
    qh, mh, vh = _entry("He", 0.3)
    a2 = []
    for Kp in (5.0, 20.0):
        uabs = math.sqrt(2 * Kp * KEV / mh)
        ph = 2 * math.pi * np.arange(nph) / nph
        u0 = uabs * np.exp(1j * ph)
        r = transit_full_orbit(np.full(nph, qh), np.full(nph, mh), np.full(nph, 2.0), np.full(nph, 4.0),
                               np.full(nph, 5e4), np.zeros(nph, int), np.full(nph, vh), u0=u0, spp=spp)
        d = r["dKperp"] / KEV
        dk1 = dk_fo[1]
        mean, std = float(d.mean()), float(d.std())
        expect_std = math.sqrt(2 * Kp * dk1)
        a2.append({"Kperp_b_keV": Kp, "mean_dKperp_keV": mean, "dK1_keV": float(dk1),
                   "rel_dev_mean": mean / dk1 - 1, "std_dKperp_keV": std, "sqrt_2K_dK1_keV": expect_std,
                   "rel_dev_std": std / expect_std - 1})
    res["A2"] = {"rows": a2, "pass": bool(all(abs(r["rel_dev_mean"]) < 0.02 and abs(r["rel_dev_std"]) < 0.02
                                              for r in a2))}
    # A5 inward transit
    vin = -v
    fi = transit_full_orbit(q, m, np.full(4, 2.0), np.full(4, 4.0), np.full(4, 5e4), np.zeros(4, int), vin, spp=spp)
    dk_in = 0.5 * m * np.abs(fi["u"]) ** 2 / KEV
    quad_in = np.array([kick_quad("He", K, 2.0, 4.0, direction=-1, doppler=True) for K in Ks])
    quad_in0 = np.array([kick_quad("He", K, 2.0, 4.0, direction=-1, doppler=False) for K in Ks])
    res["A5"] = {"K_cell_MeV": list(Ks), "full_orbit_keV": dk_in.tolist(), "doppler_quad_keV": quad_in.tolist(),
                 "no_doppler_quad_keV": quad_in0.tolist(),
                 "rel_dev_vs_doppler_quad": (dk_in / quad_in - 1).tolist(),
                 "rel_dev_vs_no_doppler_quad": (dk_in / quad_in0 - 1).tolist(),
                 "pass_vs_doppler_quad_1pct": bool(np.all(np.abs(dk_in / quad_in - 1) < 0.01)),
                 "pass_vs_no_doppler_quad_1pct": bool(np.all(np.abs(dk_in / quad_in0 - 1) < 0.01))}
    # the ledger's other numbers (information)
    if not fast:
        info = {}
        for sp, B_b in (("p", 2.0), ("B11", 2.0), ("B11", 3.0)):
            Kl = (0.1, 0.3, 0.6, 1.0)
            qq = np.empty(4); mm = np.empty(4); vv = np.empty(4)
            for i, K in enumerate(Kl):
                qq[i], mm[i], vv[i] = _entry(sp, K)
            r = transit_full_orbit(qq, mm, np.full(4, B_b), np.full(4, 4.0), np.full(4, 5e4), np.zeros(4, int), vv,
                                   spp=spp)
            info[f"{sp}_B{B_b:g}"] = {"K_cell_MeV": list(Kl),
                                      "full_orbit_keV": (0.5 * mm * np.abs(r["u"]) ** 2 / KEV).tolist(),
                                      "chair_keV": [chair_kick(sp, K, B_b, 4.0) for K in Kl],
                                      "doppler_quad_keV": [kick_quad(sp, K, B_b, 4.0) for K in Kl]}
        res["ledger_other_values"] = info
    return res


# ----------------------------------------------------------------------------- part B: Monte Carlo on the map
def simulate(ions: dict[str, np.ndarray], rng, taus=TAUS, t_max=T_MAX, tgrid=None, npop=1, max_iter=200000):
    """Follow ions on the kick map.  ``ions``: per-ion arrays ``Z, m, B_b, L, env, E0, dfix (nan: law), W, mu,
    revisit (bool), pop (int)``.  Pumping is carried as exact per-bounce weights for every ``tau`` at once.

    Per-ion outputs (shape ``(n, ntau)``): ``P`` pumped, ``lost`` over the plug, ``ret`` returned to the central
    cell (one-entry ions), ``circ`` still in the system at ``t_max``; ``Tw, Ew, Kw`` sums of pump weight times
    time, ``W - W0`` and ``K_perp_b`` at pump-out; ``dWterm`` terminal weight times ``W - W0``.  Per ion:
    ``trapped_ever``, ``visits_to_trap``, ``n_events``, ``W_end``, ``t_end``.  ``cdf`` (npop, nq, ntau): sum over
    ions of the pumped weight by ``tgrid[j]``.
    """
    taus = np.asarray(taus, float)
    ntau = taus.size
    inv_tau = 1.0 / taus
    n = ions["W"].size
    out = {k: np.zeros((n, ntau)) for k in ("P", "lost", "ret", "circ", "Tw", "Ew", "Kw", "dWterm")}
    out["trapped_ever"] = np.zeros(n, bool)
    out["visits_to_trap"] = np.zeros(n, np.int64)
    out["n_events"] = np.zeros(n, np.int64)
    out["W_end"] = np.zeros(n)
    out["t_end"] = np.zeros(n)
    out["kpar_clamped"] = 0
    tgrid = np.array([t_max]) if tgrid is None else np.asarray(tgrid, float)
    nq = tgrid.size
    cdf = np.zeros((npop, nq, ntau))
    tail = np.zeros((npop, nq + 1, ntau))
    L = dict(
        gid=np.arange(n), q=ions["Z"] * E, m=ions["m"].astype(float), Bb=ions["B_b"].astype(float),
        L=ions["L"].astype(float), env=ions["env"].astype(np.int64), E0=ions["E0"].astype(float),
        dfix=ions["dfix"].astype(float), W=ions["W"].astype(float).copy(), mu=ions["mu"].astype(float).copy(),
        W0=ions["W"].astype(float).copy(), t=np.zeros(n), trapped=np.zeros(n, bool), visits=np.ones(n, np.int64),
        revisit=ions["revisit"].astype(bool), pop=ions["pop"].astype(np.int64), qptr=np.zeros(n, np.int64),
        S=np.ones((n, ntau)), nev=np.zeros(n, np.int64),
    )
    L["om"] = wave_omega(L["Bb"])
    dPhi_plug = PHI_P - PHI_B
    floor = 1.0 * E
    it = 0
    while L["gid"].size and it < max_iter:
        it += 1
        q, m, Bb, W, mu = L["q"], L["m"], L["Bb"], L["W"], L["mu"]
        om = L["om"]
        k = L["gid"].size
        Kpar = W - mu * Bb - q * PHI_B
        bad = Kpar < floor
        if np.any(bad):
            out["kpar_clamped"] += int(bad.sum())
            Kpar = np.maximum(Kpar, floor)
        v = np.sqrt(2.0 * Kpar / m)
        tb = 2.0 * (L["L"] + LB_EXTRA) / v
        fixed = ~np.isnan(L["dfix"])
        # outward transit
        du = du_law(q, m, Bb, L["L"], L["E0"], L["env"], v)
        if np.any(fixed):
            du = np.where(fixed, np.sqrt(2.0 * np.where(fixed, L["dfix"], 0.0) * KEV / m), du)
        uabs = np.sqrt(np.maximum(2.0 * mu * Bb / m, 0.0))
        c = np.cos(2.0 * math.pi * rng.random(k))
        dKp = 0.5 * m * du * (du + 2.0 * uabs * c)
        eta = K_PAR * v / (om - K_PAR * v)
        W = W + dKp * (1.0 + eta)
        mu = np.maximum(mu + dKp / Bb, 0.0)
        Kpar = W - mu * Bb - q * PHI_B
        lost = Kpar > q * dPhi_plug
        # inward transit
        bad = Kpar < floor
        if np.any(bad & ~lost):
            out["kpar_clamped"] += int((bad & ~lost).sum())
        v2 = np.sqrt(2.0 * np.maximum(Kpar, floor) / m)
        du2 = du_law(q, m, Bb, L["L"], L["E0"], L["env"], -v2)
        if np.any(fixed):
            du2 = np.where(fixed, np.sqrt(2.0 * np.where(fixed, L["dfix"], 0.0) * KEV / m), du2)
        uabs = np.sqrt(np.maximum(2.0 * mu * Bb / m, 0.0))
        c = np.cos(2.0 * math.pi * rng.random(k))
        dKp2 = 0.5 * m * du2 * (du2 + 2.0 * uabs * c)
        eta2 = -K_PAR * v2 / (om + K_PAR * v2)
        keep = ~lost
        W = np.where(keep, W + dKp2 * (1.0 + eta2), W)
        mu = np.where(keep, np.maximum(mu + dKp2 / Bb, 0.0), mu)
        L["W"], L["mu"] = W, mu
        t0 = L["t"]
        L["nev"] += 1
        # pump hazard over a completed trapped bounce
        hz = L["trapped"] & keep
        if np.any(hz):
            ih = np.nonzero(hz)[0]
            e1 = -np.expm1(-tb[ih, None] * inv_tau[None, :])
            w = L["S"][ih] * e1
            L["S"][ih] -= w
            g = L["gid"][ih]
            out["P"][g] += w
            out["Tw"][g] += w * (t0[ih] + 0.5 * tb[ih])[:, None]
            out["Ew"][g] += w * (W[ih] - L["W0"][ih])[:, None]
            out["Kw"][g] += w * (mu[ih] * Bb[ih])[:, None]
        t = t0 + np.where(lost, 0.5 * tb, tb)
        open_ = keep & (W - mu * B_T > 0.0)
        done = lost.copy()
        if np.any(lost):
            out["lost"][L["gid"][lost]] = L["S"][lost]
        ret = open_ & ~L["revisit"]
        if np.any(ret):
            out["ret"][L["gid"][ret]] = L["S"][ret]
            done |= ret
        rv = open_ & L["revisit"]
        if np.any(rv):
            vc = np.sqrt(2.0 * W[rv] / m[rv])
            t[rv] += 2.0 * L_C / vc
            L["visits"][rv] += 1
            L["trapped"][rv] = False
        closed = keep & ~open_
        newtrap = closed & ~L["trapped"]
        if np.any(newtrap):
            g = L["gid"][newtrap]
            first = ~out["trapped_ever"][g]
            out["visits_to_trap"][g[first]] = L["visits"][newtrap][first]
            out["trapped_ever"][g] = True
        L["trapped"] = L["trapped"] | closed
        L["t"] = t
        tl = ~done & (t >= t_max)
        if np.any(tl):
            out["circ"][L["gid"][tl]] = L["S"][tl]
            done |= tl
        # cumulative pumped weight at the grid times
        while True:
            qp = L["qptr"]
            ok = qp < nq
            cross = ok & (t >= tgrid[np.minimum(qp, nq - 1)])
            if not np.any(cross):
                break
            ic = np.nonzero(cross)[0]
            np.add.at(cdf, (L["pop"][ic], qp[ic]), out["P"][L["gid"][ic]])
            L["qptr"][ic] += 1
        if np.any(done):
            idn = np.nonzero(done)[0]
            g = L["gid"][idn]
            out["dWterm"][g] = L["S"][idn] * (W[idn] - L["W0"][idn])[:, None]
            out["W_end"][g] = W[idn]
            out["t_end"][g] = t[idn]
            out["n_events"][g] = L["nev"][idn]
            np.add.at(tail, (L["pop"][idn], L["qptr"][idn]), out["P"][g])
            kp = ~done
            for key in list(L.keys()):
                L[key] = L[key][kp]
    if L["gid"].size:
        raise RuntimeError(f"simulate: {L['gid'].size} ions left after max_iter={max_iter}")
    cdf += np.cumsum(tail[:, :nq], axis=1)
    out["cdf"] = cdf
    out["iterations"] = it
    return out


# ------------------------------------------------------------------------------------- part B: sources
HE_W = (0.1, 0.3, 0.5, 0.75, 1.5, 2.5)
HE_SRC = ("edge", "full")


def he_source(W_MeV, source, n, rng):
    W = W_MeV * MEV
    lo = 0.0 if source == "full" else max(0.0, 1.0 - 50.0 * KEV / W)
    y = lo + (1.0 - lo) * rng.random(n)
    y = np.clip(y, 1e-15, 1 - 1e-15)
    return np.full(n, W), y * W / B_T


def flux_maxwell_pdf(W, T):
    return W * np.exp(-W / T) / (T * T)


def strip_width(sp, W, B_b, L, E0, env, dfix=None, safety=1.2, case=None):
    """Upper bound on the fraction of the loss cone (in y) from which one visit can trap an ion of energy ``W``."""
    Z, A = SP[sp] if case is None else case.zm(sp)
    phi_b = PHI_B if case is None else case.phi_b
    q, m = Z * E, A * AMU
    W = np.asarray(W, float)
    if dfix is not None:
        do = di = np.full_like(W, dfix * KEV)
    elif E0 == 0.0:
        return np.zeros_like(W)
    else:
        om = float(wave_omega(B_b))
        Om = q * B_b / m
        dmax = []
        for d in (+1, -1):
            vals = []
            for y in (0.0, 1.0):
                Kpar = W * (1 - y * B_b / B_T) - q * phi_b
                v = d * np.sqrt(2 * Kpar / m)
                vals.append((om - K_PAR * v - Om) * L / np.abs(v))
            xlo = np.minimum(vals[0], vals[1]) - 1.0
            xhi = np.maximum(vals[0], vals[1]) + 1.0
            # max of F over [xlo, xhi], tau and Doppler factor at their largest
            ss = np.linspace(0.0, 1.0, 65)
            xs = xlo[:, None] + (xhi - xlo)[:, None] * ss[None, :]
            Fm = F_env(xs, np.full(xs.shape, ENV_CODE[env])).max(axis=1)
            Kmin = W * (1 - B_b / B_T) - q * phi_b
            vmin = np.sqrt(2 * Kmin / m)
            tau = L / vmin
            D = 1.0 + K_PAR * np.sqrt(2 * (W - q * phi_b) / m) / om
            du = (q / m) * E0 * D * tau * Fm
            dmax.append(0.5 * m * du * du)
        do, di = dmax
    K = W * B_b / B_T
    dKmax = (np.sqrt(K) + np.sqrt(do) + np.sqrt(di)) ** 2 - K
    D = safety * (B_T / B_b) * dKmax
    return np.minimum(1.0, D / W)


def fuel_population(sp, B_b, L, E0, env, nA, nB, rng, dfix=None, T=None, wid_fn=None, case=None):
    """Importance-sampled entries of fuel ions.  Returns dict with arrays (W, mu, weight, stratum) and the
    stratum probabilities ``sA`` (by quadrature) and ``sB = 1 - sA``.  ``wid_fn(W)`` replaces ``strip_width``
    (part D: the strip that covers the collisional reach); ``None`` keeps part B exactly as it was.  ``T`` defaults
    to the case's fuel temperature (``T_FUEL`` for p-B11)."""
    if T is None:
        T = T_FUEL if case is None else case.T
    if wid_fn is None:
        def wid_fn(Wx):
            return strip_width(sp, Wx, B_b, L, E0, env, dfix, case=case)
    Wg = np.linspace(0.0, 40.0 * T, 40001)[1:]
    wid_g = wid_fn(Wg)
    sA = float(np.trapezoid(flux_maxwell_pdf(Wg, T) * wid_g, Wg))
    sA = min(max(sA, 0.0), 1.0)

    def draw(nn):
        pick = rng.random(nn) < 0.5
        W = np.where(pick, rng.gamma(2.0, T, nn), rng.gamma(2.0, 4.0 * T, nn))
        qW = 0.5 * flux_maxwell_pdf(W, T) + 0.5 * flux_maxwell_pdf(W, 4.0 * T)
        return W, flux_maxwell_pdf(W, T) / qW

    out = {"W": [], "mu": [], "w": [], "stratum": []}
    if sA > 0 and nA > 0:
        W, wW = draw(nA)
        wid = wid_fn(W)
        y = 1.0 - wid * rng.random(nA)
        out["W"].append(W); out["mu"].append(np.clip(y, 0, 1 - 1e-15) * W / B_T)
        out["w"].append(wW * wid); out["stratum"].append(np.zeros(nA, int))
    if nB > 0:
        # rejection of energies whose loss cone lies wholly in the strip (zero weight); the self-normalised
        # estimate in the stratum stays exact because the weight f (1 - wid) / q is unchanged up to a constant
        Ws, wWs, wids, got = [], [], [], 0
        for _ in range(400):
            Wd, wWd = draw(max(nB, 256))
            widd = wid_fn(Wd)
            ok = widd < 1.0
            Ws.append(Wd[ok]); wWs.append(wWd[ok]); wids.append(widd[ok]); got += int(ok.sum())
            if got >= nB:
                break
        W = np.concatenate(Ws)[:nB]; wW = np.concatenate(wWs)[:nB]; wid = np.concatenate(wids)[:nB]
        nB = W.size
        y = (1.0 - wid) * rng.random(nB)
        out["W"].append(W); out["mu"].append(np.clip(y, 1e-15, 1) * W / B_T)
        out["w"].append(wW * (1.0 - wid)); out["stratum"].append(np.ones(nB, int))
    res = {k: np.concatenate(v) if v else np.zeros(0) for k, v in out.items()}
    res["stratum"] = res["stratum"].astype(int)
    res["sA"], res["sB"] = sA, 1.0 - sA
    return res


def nu_entry(sp, T=None, L_c=L_C, case=None):
    """Entries per second per central-cell ion into the loss cone at both ends (central cell of length ``L_c``);
    ``T`` defaults to the case's fuel temperature (``T_FUEL`` for p-B11)."""
    if T is None:
        T = T_FUEL if case is None else case.T
    m = mass(sp) if case is None else case.zm(sp)[1] * AMU
    vbar = math.sqrt(8 * T / (math.pi * m))
    return 2.0 * (vbar / 4.0) * (1.0 / 5.0) / L_c


def stratified(values, w, stratum, sA, sB):
    """Self-normalised importance estimate over two strata; returns (estimate, standard error)."""
    est, var = 0.0, 0.0
    for s, ps in ((0, sA), (1, sB)):
        msk = stratum == s
        if ps <= 0 or not np.any(msk):
            continue
        ww, vv = w[msk], values[msk]
        sw = ww.sum()
        if sw <= 0:
            continue
        mu = float((ww * vv).sum() / sw)
        est += ps * mu
        var += ps * ps * float((ww * ww * (vv - mu) ** 2).sum() / sw ** 2)
    return est, math.sqrt(var)


# ------------------------------------------------------------------------------------- part B: driver
def tgrid_default():
    return np.geomspace(1e-6, T_MAX, 400)


def he_reduce(o, sel, pop, tgrid, taus=TAUS):
    """Helium statistics for the ions in ``sel`` (one population); one dict per tau."""
    n = int(sel.sum())
    rows = []
    trapped = o["trapped_ever"][sel]
    vis = o["visits_to_trap"][sel][trapped]
    for j, tau in enumerate(taus):
        P = o["P"][sel, j]; Lo = o["lost"][sel, j]; C = o["circ"][sel, j]
        Tw = o["Tw"][sel, j]; Ew = o["Ew"][sel, j]; Kw = o["Kw"][sel, j]
        sP = P.sum()

        def ratio(X):
            if sP <= 0:
                return None, None
            r = X.sum() / sP
            return float(r), float(math.sqrt(((X - r * P) ** 2).sum()) / sP)

        mt, mte = ratio(Tw)
        me, mee = ratio(Ew)
        mk, mke = ratio(Kw)
        cdf = o["cdf"][pop, :, j] / n
        fin = float(P.mean())

        def t_at(level):
            if level <= 0 or cdf[-1] < level:
                return None
            i = int(np.searchsorted(cdf, level))
            if i == 0:
                return float(tgrid[0])
            c0, c1 = cdf[i - 1], cdf[i]
            f = (level - c0) / (c1 - c0) if c1 > c0 else 1.0
            return float(math.exp(math.log(tgrid[i - 1]) + f * (math.log(tgrid[i]) - math.log(tgrid[i - 1]))))

        med = t_at(0.5)
        medc = t_at(0.5 * cdf[-1]) if cdf[-1] > 0 else None
        rows.append({
            "tau_pump_ms": tau * 1e3,
            "f_pumped": fin, "f_pumped_err": float(P.std() / math.sqrt(n)),
            "f_lost_plug": float(Lo.mean()), "f_lost_plug_err": float(Lo.std() / math.sqrt(n)),
            "f_circulating_50ms": float(C.mean()), "f_circulating_err": float(C.std() / math.sqrt(n)),
            "closure_max_dev": float(np.max(np.abs(P + Lo + C + o["ret"][sel, j] - 1.0))),
            "median_pumpout_ms": None if med is None else med * 1e3,
            "median_pumpout_among_pumped_ms": None if medc is None else medc * 1e3,
            "mean_pumpout_ms": None if mt is None else mt * 1e3, "mean_pumpout_err_ms": None if mte is None else mte * 1e3,
            "rf_energy_per_pumped_keV": None if me is None else me / KEV,
            "rf_energy_per_pumped_err_keV": None if mee is None else mee / KEV,
            "mean_Kperp_b_at_pumpout_keV": None if mk is None else mk / KEV,
            "mean_Kperp_b_err_keV": None if mke is None else mke / KEV,
        })
    common = {"n_ions": n, "f_trapped_ever": float(trapped.mean()),
              "mean_visits_to_trap": float(vis.mean()) if vis.size else None,
              "mean_visits_to_trap_err": float(vis.std() / math.sqrt(vis.size)) if vis.size > 1 else None}
    return common, rows


def fuel_reduce(sp, o, sel, popd, taus=TAUS):
    w = popd["w"]; st = popd["stratum"]; sA, sB = popd["sA"], popd["sB"]
    nu = nu_entry(sp)
    rows = []
    trapped = o["trapped_ever"][sel].astype(float)
    pt, pte = stratified(trapped, w, st, sA, sB)
    nA = int((st == 0).sum())
    nB_trapped = int((o["trapped_ever"][sel] & (st == 1)).sum())
    for j, tau in enumerate(taus):
        vals = {}
        for key in ("P", "lost", "ret", "circ"):
            vals[key] = stratified(o[key][sel, j], w, st, sA, sB)
        dW = (o["Ew"][sel, j] + o["dWterm"][sel, j]) / KEV
        dWm, dWe = stratified(dW, w, st, sA, sB)
        P, Pe = vals["P"]
        pumped_any = bool(np.any(o["P"][sel, j] > 0))
        P_up = P + 2 * Pe if pumped_any else (sA * 3.0 / max(nA, 1))
        clos = vals["P"][0] + vals["lost"][0] + vals["ret"][0] + vals["circ"][0]
        per_ion = float(np.max(np.abs(o["P"][sel, j] + o["lost"][sel, j] + o["ret"][sel, j] + o["circ"][sel, j] - 1)))
        tdr = (1.0 / (nu * P)) if P > 0 else None
        tdr_lo = 1.0 / (nu * P_up) if P_up > 0 else None
        rows.append({
            "tau_pump_ms": tau * 1e3,
            "P_pumped": P, "P_pumped_err": Pe, "P_pumped_upper95": P_up,
            "P_lost_plug": vals["lost"][0], "P_lost_plug_err": vals["lost"][1],
            "P_returned": vals["ret"][0], "P_still_trapped_50ms": vals["circ"][0],
            "mean_dW_per_entry_keV": dWm, "mean_dW_err_keV": dWe,
            "tau_drain_s": tdr, "tau_drain_lower95_s": tdr_lo,
            "closure_dev": abs(clos - 1.0), "closure_per_ion_max_dev": per_ion,
        })
    return {"P_trapped": pt, "P_trapped_err": pte, "strip_prob_sA": sA, "n_strip": nA,
            "n_trapped_outside_strip": nB_trapped, "nu_entry_per_s": nu}, rows


def run_partB(n_he=256, nA=3000, nB=1000, nA_tol=2000, smoke=False, seed=SEED, log=print):
    rng = np.random.default_rng(seed)
    tgrid = tgrid_default()
    BBs, LLs, ENVs, E0s = (2.0, 3.0), (4.0, 12.0), ("sin2", "gauss"), (5e4, 1e4, 3e3)
    if smoke:
        BBs, LLs, ENVs, E0s = (2.0,), (4.0,), ("sin2",), (5e4,)
    dyn = [(b, l, e, E0) for b in BBs for l in LLs for e in ENVs for E0 in E0s]
    controls = [(b, 4.0, "sin2", 0.0) for b in BBs]
    cases = dyn + controls
    # ---- helium
    arrs = {k: [] for k in ("Z", "m", "B_b", "L", "env", "E0", "dfix", "W", "mu", "revisit", "pop")}
    he_pops = []
    for ci, (b, l, e, E0) in enumerate(cases):
        for Wm in HE_W:
            for src in HE_SRC:
                pid = len(he_pops)
                he_pops.append((ci, Wm, src))
                W, mu = he_source(Wm, src, n_he, rng)
                Z, A = SP["He"]
                for key, val in (("Z", Z), ("m", A * AMU), ("B_b", b), ("L", l), ("env", ENV_CODE[e]), ("E0", E0),
                                 ("dfix", np.nan), ("revisit", True), ("pop", pid)):
                    arrs[key].append(np.full(n_he, val))
                arrs["W"].append(W); arrs["mu"].append(mu)
    ions = {k: np.concatenate(v) for k, v in arrs.items()}
    t0 = time.time()
    log(f"[B] helium: {ions['W'].size} ions, {len(cases)} cases")
    oh = simulate(ions, rng, tgrid=tgrid, npop=len(he_pops))
    log(f"[B] helium done in {time.time() - t0:.0f} s, {oh['iterations']} iterations, Kpar clamps {oh['kpar_clamped']}")
    # ---- fuel (dynamic cases + control)
    arrs = {k: [] for k in ("Z", "m", "B_b", "L", "env", "E0", "dfix", "W", "mu", "revisit", "pop")}
    fuel_pops = []
    for ci, (b, l, e, E0) in enumerate(cases):
        for sp in ("p", "B11"):
            pd = fuel_population(sp, b, l, E0, e, nA, nB, rng)
            nn = pd["W"].size
            pid = len(fuel_pops)
            fuel_pops.append((ci, sp, pd))
            Z, A = SP[sp]
            for key, val in (("Z", Z), ("m", A * AMU), ("B_b", b), ("L", l), ("env", ENV_CODE[e]), ("E0", E0),
                             ("dfix", np.nan), ("revisit", False), ("pop", pid)):
                arrs[key].append(np.full(nn, val))
            arrs["W"].append(pd["W"]); arrs["mu"].append(pd["mu"])
    ions = {k: np.concatenate(v) for k, v in arrs.items()}
    t0 = time.time()
    log(f"[B] fuel: {ions['W'].size} ions")
    of = simulate(ions, rng, npop=len(fuel_pops))
    log(f"[B] fuel done in {time.time() - t0:.0f} s, {of['iterations']} iterations")
    # ---- tolerance curves
    dgrid = np.logspace(-12, -2, 11)
    tol_cases = [(b, l) for b in BBs for l in LLs]
    arrs = {k: [] for k in ("Z", "m", "B_b", "L", "env", "E0", "dfix", "W", "mu", "revisit", "pop")}
    tol_pops = []
    for (b, l) in tol_cases:
        for sp in ("p", "B11"):
            for d in dgrid:
                pd = fuel_population(sp, b, l, 0.0, "sin2", nA_tol, 0, rng, dfix=float(d))
                nn = pd["W"].size
                pid = len(tol_pops)
                tol_pops.append((b, l, sp, float(d), pd))
                Z, A = SP[sp]
                for key, val in (("Z", Z), ("m", A * AMU), ("B_b", b), ("L", l), ("env", 0), ("E0", 0.0),
                                 ("dfix", d), ("revisit", False), ("pop", pid)):
                    arrs[key].append(np.full(nn, val))
                arrs["W"].append(pd["W"]); arrs["mu"].append(pd["mu"])
    ions = {k: np.concatenate(v) for k, v in arrs.items()}
    t0 = time.time()
    log(f"[B] tolerance: {ions['W'].size} ions")
    ot = simulate(ions, rng, npop=len(tol_pops))
    log(f"[B] tolerance done in {time.time() - t0:.0f} s, {ot['iterations']} iterations")

    # ---- reduce
    he_pop_id = np.concatenate([np.full(n_he, i) for i in range(len(he_pops))])
    he_res = {}
    for pid, (ci, Wm, src) in enumerate(he_pops):
        sel = he_pop_id == pid
        he_res[pid] = he_reduce(oh, sel, pid, tgrid)
    fuel_res = {}
    sizes = [p[2]["W"].size for p in fuel_pops]
    fid = np.concatenate([np.full(s, i) for i, s in enumerate(sizes)])
    for pid, (ci, sp, pd) in enumerate(fuel_pops):
        fuel_res[pid] = fuel_reduce(sp, of, fid == pid, pd)
    sizes = [p[4]["W"].size for p in tol_pops]
    tid = np.concatenate([np.full(s, i) for i, s in enumerate(sizes)])
    tol_rows = []
    for pid, (b, l, sp, d, pd) in enumerate(tol_pops):
        common, rows = fuel_reduce(sp, ot, tid == pid, pd)
        tol_rows.append({"B_b": b, "L_rf": l, "species": sp, "dK1_keV": d, "P_trapped": common["P_trapped"],
                         "strip_prob_sA": common["strip_prob_sA"],
                         "by_tau": [{k: r[k] for k in ("tau_pump_ms", "P_pumped", "P_pumped_err", "P_pumped_upper95",
                                                       "tau_drain_s", "tau_drain_lower95_s", "closure_dev",
                                                       "closure_per_ion_max_dev")} for r in rows]})
    tolerance = tolerance_summary(tol_rows, tol_cases, dgrid)

    # ---- assemble cases
    case_list = []
    for ci, (b, l, e, E0) in enumerate(cases):
        he_by_pop = [(pid, Wm, src) for pid, (cj, Wm, src) in enumerate(he_pops) if cj == ci]
        fu = {sp: fuel_res[pid] for pid, (cj, sp, pd) in enumerate(fuel_pops) if cj == ci}
        for j, tau in enumerate(TAUS):
            he_list = []
            for pid, Wm, src in he_by_pop:
                common, rows = he_res[pid]
                d = {"W_MeV": Wm, "source": src}
                d.update(common)
                d.update(rows[j])
                he_list.append(d)
            fuel = {}
            for sp in ("p", "B11"):
                common, rows = fu[sp]
                d = dict(common)
                d.update(rows[j])
                fuel[sp] = d
            case = {"B_b": b, "L_rf": l, "env": e, "E0": E0, "tau_pump_ms": tau * 1e3, "control": E0 == 0.0,
                    "helium": he_list, "fuel": fuel}
            case["marks"] = pass_marks(case)
            case_list.append(case)
    closure = max(max(h["closure_max_dev"] for h in c["helium"]) for c in case_list)
    closure_f = max(max(max(c["fuel"][sp]["closure_dev"], c["fuel"][sp]["closure_per_ion_max_dev"])
                        for sp in ("p", "B11")) for c in case_list)
    ctrl = [c for c in case_list if c["control"]]
    control_summary = {
        "helium_f_trapped_ever_max": max(h["f_trapped_ever"] for c in ctrl for h in c["helium"]),
        "fuel_P_trapped_max": max(c["fuel"][sp]["P_trapped"] for c in ctrl for sp in ("p", "B11")),
        "fuel_P_pumped_max": max(c["fuel"][sp]["P_pumped"] for c in ctrl for sp in ("p", "B11")),
        "fuel_P_lost_plug": {f"{sp}_B{c['B_b']:g}": [c["fuel"][sp]["P_lost_plug"], c["fuel"][sp]["P_lost_plug_err"]]
                             for c in ctrl if c["tau_pump_ms"] == 0.1 for sp in ("p", "B11")},
        "fuel_P_lost_plug_analytic": {f"{sp}_B{b:g}": plug_loss_analytic(sp, b) for b in BBs for sp in ("p", "B11")},
    }
    together = [{k: c[k] for k in ("B_b", "L_rf", "env", "E0", "tau_pump_ms")} for c in case_list
                if not c["control"] and c["marks"]["all"]]
    return {
        "n_he_per_population": n_he, "n_fuel_strip": nA, "n_fuel_rest": nB, "n_tol_strip": nA_tol,
        "taus_ms": [t * 1e3 for t in TAUS], "t_max_ms": T_MAX * 1e3,
        "cases": case_list, "control": control_summary, "tolerance": {"rows": tol_rows, "summary": tolerance},
        "closure": {"helium_max_dev": closure, "fuel_max_dev": closure_f,
                    "pass_1e-12": bool(closure < 1e-12 and closure_f < 1e-12)},
        "marks_hold_together": together,
        "pass_mark_table": [{**{k: c[k] for k in ("B_b", "L_rf", "env", "E0", "tau_pump_ms")}, **c["marks"]}
                            for c in case_list if not c["control"]],
        "diagnostics": {"kpar_clamped_events_helium": oh["kpar_clamped"], "kpar_clamped_events_fuel": of["kpar_clamped"]},
    }


def plug_loss_analytic(sp, B_b, T=T_FUEL, n=20001):
    """Probability per entry of passing the plug with the wave off (y uniform, flux-Maxwellian W)."""
    Z = SP[sp][0]
    thr = Z * E * (PHI_P - PHI_B) + Z * E * PHI_B   # W (1 - y B_b/B_t) > Z e phi_p
    y = np.linspace(0, 1, n)
    x = thr / ((1 - y * B_b / B_T) * T)
    return float(np.trapezoid((1 + x) * np.exp(-x), y))


def tolerance_summary(rows, tol_cases, dgrid):
    out = []
    for (b, l) in tol_cases:
        for sp in ("p", "B11"):
            nu = nu_entry(sp)
            pmax = 1.0 / (3000.0 * nu)
            sel = [r for r in rows if r["B_b"] == b and r["L_rf"] == l and r["species"] == sp]
            sel.sort(key=lambda r: r["dK1_keV"])
            for j, tau in enumerate(TAUS):
                P = np.array([r["by_tau"][j]["P_pumped"] for r in sel])
                d = np.array([r["dK1_keV"] for r in sel])
                best = None
                if P[0] > pmax:
                    best = f"< {d[0]:g}"
                else:
                    for i in range(len(P) - 1):
                        if P[i] <= pmax < P[i + 1]:
                            if P[i] > 0:
                                f = (math.log(pmax) - math.log(P[i])) / (math.log(P[i + 1]) - math.log(P[i]))
                                best = float(math.exp(math.log(d[i]) + f * (math.log(d[i + 1]) - math.log(d[i]))))
                            else:
                                best = float(d[i])
                            break
                    else:
                        best = f"> {d[-1]:g}" if P[-1] <= pmax else None
                # power-law extrapolation below the grid from its four lowest points (information only)
                ext, slope = None, None
                lo = P[:4]
                if np.all(lo > 0):
                    slope, icpt = np.polyfit(np.log(d[:4]), np.log(lo), 1)
                    slope = float(slope)
                    if slope > 0:
                        ext = float(math.exp((math.log(pmax) - icpt) / slope))
                out.append({"B_b": b, "L_rf": l, "species": sp, "tau_pump_ms": tau * 1e3, "P_max_for_3000s": pmax,
                            "dK1_tolerance_keV": best, "P_pumped_curve": P.tolist(),
                            "low_end_power_law_exponent": slope, "dK1_tolerance_extrapolated_keV": ext})
    return out


def pass_marks(case):
    he = {(h["W_MeV"], h["source"]): h for h in case["helium"]}
    m1_rows, m2_rows = {}, {}
    for Wm in (0.1, 0.3, 0.5, 0.75):
        h = he[(Wm, "edge")]
        med = h["median_pumpout_ms"]
        m1_rows[str(Wm)] = med
        m2_rows[str(Wm)] = h["rf_energy_per_pumped_keV"]
    M1 = all(v is not None and v <= 10.0 for v in m1_rows.values())
    M2 = all(v is not None and v <= 150.0 for v in m2_rows.values())
    m3 = {}
    M3 = True
    M3_res = True
    for sp in ("p", "B11"):
        f = case["fuel"][sp]
        td = f["tau_drain_s"]
        ok = td is None or td >= 3000.0
        lo = f["tau_drain_lower95_s"]
        res = lo is not None and lo >= 3000.0
        m3[sp] = {"tau_drain_s": td, "tau_drain_lower95_s": lo, "pass": ok,
                  "resolved": bool(res or not ok)}
        M3 &= ok
        M3_res &= m3[sp]["resolved"]
    M4 = {f"{Wm}_full": {"f_pumped": he[(Wm, "full")]["f_pumped"], "f_lost_plug": he[(Wm, "full")]["f_lost_plug"],
                         "f_circulating": he[(Wm, "full")]["f_circulating_50ms"],
                         "median_pumpout_ms": he[(Wm, "full")]["median_pumpout_ms"]} for Wm in (1.5, 2.5)}
    return {"M1": M1, "M1_median_ms": m1_rows, "M2": M2, "M2_rf_keV": m2_rows, "M3": M3,
            "M3_statistically_resolved": M3_res, "M3_detail": m3, "M4_info": M4, "all": bool(M1 and M2 and M3)}


# ------------------------------------------------------------------------- part C: full orbits, many bounces
W_T = 1.5
W_P = 1.0
COIL_Z0 = 9.0


def sech2(a):
    e = np.exp(-2.0 * np.abs(a))
    return 4.0 * e / (1.0 + e) ** 2


def profiles(z, B_b, L_rf):
    """On-axis B, dB/dz, phi, dphi/dz."""
    a = z / W_T
    s2 = sech2(a)
    th = np.tanh(a)
    z_p = COIL_Z0 + L_rf + 6.0
    b = (z - z_p) / W_P
    Bz = B_b + (B_T - B_b) * s2
    dB = (B_T - B_b) * (-2.0 * s2 * th) / W_T
    phi = PHI_B * (1.0 - s2) + (PHI_P - PHI_B) * 0.5 * (1.0 + np.tanh(b))
    dphi = PHI_B * (2.0 * s2 * th) / W_T + (PHI_P - PHI_B) * 0.5 * sech2(b) / W_P
    return Bz, dB, phi, dphi


def orbit_bounces(sp_list, W_list, q_arr, m_arr, B_b, L_rf, E0_arr, n_bounce, rng, spp=104, z_ref=None,
                  max_steps=5_000_000, log=print, extra_K=50.0):
    """Full orbits (Boris, exact rotation, DKD with step 2 pi/(spp Omega(z))) in the throat/barrier/plug profiles.

    Ions start at ``z_ref - 0.1 m`` moving outward with ``mu B_t = W + extra_K keV``.  Records at every outward
    crossing of ``z_ref``: K_perp, mu = K_perp / B, W_total = K + q phi.  Stops an ion after ``n_bounce`` recorded
    crossings beyond the first, or when it passes the throat (z < -0.5 m) or the plug (z > z_p + 5 m).
    """
    q = np.asarray(q_arr, float); m = np.asarray(m_arr, float); E0 = np.asarray(E0_arr, float)
    W = np.asarray(W_list, float)
    n = q.size
    z_p = COIL_Z0 + L_rf + 6.0
    if z_ref is None:
        z_ref = 0.5 * (COIL_Z0 + L_rf + z_p)
    mu = (W + extra_K * KEV) / B_T
    z0 = np.full(n, z_ref - 0.1)
    Bz0, _, phi0, _ = profiles(z0, B_b, L_rf)
    Kperp = mu * Bz0
    K = W - q * phi0
    Kpar = K - Kperp
    alpha = 2 * math.pi * rng.random(n)
    vperp = np.sqrt(2 * Kperp / m)
    vx, vy = vperp * np.cos(alpha), vperp * np.sin(alpha)
    vz = np.sqrt(2 * Kpar / m)
    Om0 = q * Bz0 / m
    x, y = -vy / Om0, vx / Om0
    z = z0.copy()
    theta0 = 2 * math.pi * rng.random(n)
    om = float(wave_omega(B_b))
    kk = K_PAR / om
    t = np.zeros(n)
    rec_K = np.full((n, n_bounce + 1), np.nan)
    rec_mu = np.full((n, n_bounce + 1), np.nan)
    rec_W = np.full((n, n_bounce + 1), np.nan)
    rec_Kpar = np.full((n, n_bounce + 1), np.nan)
    nrec = np.zeros(n, np.int64)
    status = np.zeros(n, np.int64)   # 0 running, 1 done, 2 detrapped, 3 lost over plug
    qm = q / m
    c_h = 2 * math.pi / (spp * qm)
    dBt = B_T - B_b
    dPP = PHI_P - PHI_B
    inv_wt, inv_wp = 1.0 / W_T, 1.0 / W_P
    z_coil1 = COIL_Z0 + L_rf
    k_coil = math.pi / L_rf
    step = 0
    running = np.ones(n, bool)
    while step < max_steps:
        step += 1
        # step size from the field at the start of the step (on axis)
        ea = np.exp(-2.0 * np.abs(z * inv_wt))
        h = c_h / (B_b + dBt * 4.0 * ea / (1.0 + ea) ** 2)
        hh2 = 0.5 * h
        xh = x + hh2 * vx; yh = y + hh2 * vy; zh = z + hh2 * vz
        th_ = t + hh2
        a = zh * inv_wt
        ea = np.exp(-2.0 * np.abs(a))
        ia = 1.0 / (1.0 + ea)
        s2 = 4.0 * ea * ia * ia
        tha = np.copysign((1.0 - ea) * ia, a)
        eb = np.exp(-2.0 * np.abs((zh - z_p) * inv_wp))
        s2b = 4.0 * eb / (1.0 + eb) ** 2
        Bz = B_b + dBt * s2
        s2th = s2 * tha
        dB = (-2.0 * dBt * inv_wt) * s2th
        Ez = (-2.0 * PHI_B * inv_wt) * s2th - (0.5 * dPP * inv_wp) * s2b
        Bx = -0.5 * xh * dB; By = -0.5 * yh * dB
        g = np.where((zh > COIL_Z0) & (zh < z_coil1), np.sin(k_coil * (zh - COIL_Z0)) ** 2, 0.0) * E0
        ph = om * th_ - K_PAR * zh - theta0
        Ex = g * np.cos(ph); Ey = -g * np.sin(ph)
        Bx -= kk * Ey; By += kk * Ex
        hh = qm * hh2
        mx = vx + hh * Ex; my = vy + hh * Ey; mz = vz + hh * Ez
        Bm = np.sqrt(Bx * Bx + By * By + Bz * Bz)
        tf = np.tan(hh * Bm) / Bm
        tx = Bx * tf; ty = By * tf; tz = Bz * tf
        px = mx + (my * tz - mz * ty)
        py = my + (mz * tx - mx * tz)
        pz = mz + (mx * ty - my * tx)
        sf = 2.0 / (1.0 + tx * tx + ty * ty + tz * tz)
        vx = mx + (py * tz - pz * ty) * sf + hh * Ex
        vy = my + (pz * tx - px * tz) * sf + hh * Ey
        vz = mz + (px * ty - py * tx) * sf + hh * Ez
        zold = z
        x = xh + hh2 * vx; y = yh + hh2 * vy; z = zh + hh2 * vz
        t = t + h
        # crossings
        cr = (zold < z_ref) & (z >= z_ref) & running
        if cr.any():
            ic = np.nonzero(cr)[0]
            Bc, _, phc, _ = profiles(z[ic], B_b, L_rf)
            Kp = 0.5 * m[ic] * (vx[ic] ** 2 + vy[ic] ** 2)
            Kz = 0.5 * m[ic] * vz[ic] ** 2
            j = nrec[ic]
            rec_K[ic, j] = Kp
            rec_mu[ic, j] = Kp / Bc
            rec_W[ic, j] = Kp + Kz + q[ic] * phc
            rec_Kpar[ic, j] = Kz
            nrec[ic] += 1
            fin = ic[nrec[ic] > n_bounce]
            status[fin] = 1
            running[fin] = False
        if step % 64 == 0:
            det = running & (z < -0.5)
            status[det] = 2
            lp = running & (z > z_p + 5.0)
            status[lp] = 3
            running &= ~(det | lp)
            if not running.any():
                break
        if step % 200000 == 0:
            log(f"[C] step {step}: running {int(running.sum())}, mean records {nrec.mean():.2f}")
    return {"K": rec_K, "mu": rec_mu, "W": rec_W, "Kpar": rec_Kpar, "nrec": nrec, "status": status, "steps": step,
            "z_ref": z_ref}


def model_bounces(sp, W0, mu0, B_b, L_rf, E0, n_bounce, n_real, rng):
    """Part B's law for the part C geometry: from an outward crossing of z_ref, plug test, inward kick, throat
    test, outward kick; ``n_real`` independent-phase realisations per ion.  Returns K_perp_b (n, n_real, n_b+1)
    with NaN after an ion stops."""
    Z, A = SP[sp]
    q, m = Z * E, A * AMU
    W = np.repeat(np.asarray(W0, float)[:, None], n_real, axis=1)
    mu = np.repeat(np.asarray(mu0, float)[:, None], n_real, axis=1)
    alive = np.ones_like(W, bool)
    out = np.full(W.shape + (n_bounce + 1,), np.nan)
    out[..., 0] = mu * B_b
    om = float(wave_omega(B_b))
    for j in range(1, n_bounce + 1):
        Kpar = W - mu * B_b - q * PHI_B
        alive &= ~(Kpar > q * (PHI_P - PHI_B))
        for d in (-1, +1):
            Kpar = np.maximum(W - mu * B_b - q * PHI_B, E)
            v = d * np.sqrt(2 * Kpar / m)
            du = du_law(q, m, B_b, L_rf, E0, np.zeros(W.shape, int), v)
            uabs = np.sqrt(2 * mu * B_b / m)
            dKp = 0.5 * m * du * (du + 2 * uabs * np.cos(2 * math.pi * rng.random(W.shape)))
            eta = K_PAR * v / (om - K_PAR * v)
            W = W + dKp * (1 + eta)
            mu = np.maximum(mu + dKp / B_b, 0.0)
            if d == -1:
                alive &= ~(W - mu * B_T > 0)
        out[..., j] = np.where(alive, mu * B_b, np.nan)
    return out


def _curve_stats(dK):
    """mean and variance over rows (ions) at each bounce, ignoring NaN; and counts."""
    cnt = np.sum(~np.isnan(dK), axis=0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        mean = np.nanmean(dK, axis=0)
        var = np.nanvar(dK, axis=0)
    return mean, var, cnt


def _slope(n, y):
    ok = ~np.isnan(y)
    return float(np.sum(n[ok] * y[ok]) / np.sum(n[ok] ** 2))


def run_partC(n_ions=256, n_bounce=40, n_ctrl=32, n_real=400, spp=104, seed=SEED + 1, log=print, n_boot=400):
    rng = np.random.default_rng(seed)
    B_b, L_rf, E0 = 2.0, 4.0, 5e4
    specs = [("He", 0.3), ("B11", 0.6)]
    q, m, W, E0a, tag = [], [], [], [], []
    for sp, Wm in specs:
        for wave, nn in ((True, n_ions), (False, n_ctrl)):
            Z, A = SP[sp]
            q += [Z * E] * nn; m += [A * AMU] * nn; W += [Wm * MEV] * nn
            E0a += [E0 if wave else 0.0] * nn; tag += [(sp, wave)] * nn
    t0 = time.time()
    r = orbit_bounces(None, W, q, m, B_b, L_rf, E0a, n_bounce, rng, spp=spp, log=log)
    log(f"[C] orbits done in {time.time() - t0:.0f} s, {r['steps']} steps")
    tag = np.array([f"{s}_{'wave' if w else 'off'}" for s, w in tag])
    out: dict[str, Any] = {"B_b": B_b, "L_rf": L_rf, "E0": E0, "spp": spp, "n_bounce": n_bounce, "z_ref": r["z_ref"],
                           "steps": r["steps"], "run_s": time.time() - t0}
    # wave-off checks
    off = {}
    for sp, _ in specs:
        sel = tag == f"{sp}_off"
        Wr = r["W"][sel]; mur = r["mu"][sel]
        relW = np.nanmax(np.abs(Wr / Wr[:, :1] - 1))
        relmu = np.nanmax(np.abs(mur / mur[:, :1] - 1))
        off[sp] = {"n": int(sel.sum()), "max_rel_dW_total": float(relW), "max_rel_dmu": float(relmu),
                   "records_min": int(r["nrec"][sel].min()), "status_counts": np.bincount(r["status"][sel], minlength=4).tolist(),
                   "pass_W_1e-8": bool(relW < 1e-8), "pass_mu_1pct": bool(relmu < 0.01)}
    out["wave_off"] = off
    # wave on vs model
    res = {}
    nb = np.arange(1, n_bounce + 1, dtype=float)
    for sp, Wm in specs:
        sel = tag == f"{sp}_wave"
        K = r["K"][sel] / KEV
        st = r["status"][sel]
        # ions with a first record
        ok = ~np.isnan(K[:, 0])
        K = K[ok]
        dK = K - K[:, :1]
        mean_f, var_f, cnt_f = _curve_stats(dK[:, 1:])
        W0 = r["W"][sel][ok, 0]
        mu0 = r["mu"][sel][ok, 0]
        mod = model_bounces(sp, W0, mu0, B_b, L_rf, E0, n_bounce, n_real, rng) / KEV
        dKm = (mod - mod[..., :1]).reshape(-1, n_bounce + 1)
        mean_m, var_m, cnt_m = _curve_stats(dKm[:, 1:])
        s_mean = _slope(nb, mean_f) / _slope(nb, mean_m)
        s_var = _slope(nb, var_f) / _slope(nb, var_m)
        bm, bv = [], []
        nI = dK.shape[0]
        for _ in range(n_boot):
            ii = rng.integers(0, nI, nI)
            mf, vf, _ = _curve_stats(dK[ii, 1:])
            bm.append(_slope(nb, mf) / _slope(nb, mean_m))
            bv.append(_slope(nb, vf) / _slope(nb, var_m))
        dk1o = law_dK1_state(sp, W0, mu0, B_b, L_rf, E0, +1)
        dk1i = law_dK1_state(sp, W0, mu0, B_b, L_rf, E0, -1)
        res[sp] = {
            "W_MeV": Wm, "n_ions": int(nI), "status_counts": np.bincount(st, minlength=4).tolist(),
            "dK1_out_keV_mean": float(dk1o.mean()), "dK1_in_keV_mean": float(dk1i.mean()),
            "Kperp0_keV_mean": float(K[:, 0].mean()),
            "bounce": nb.tolist(),
            "mean_dKperp_full_keV": mean_f.tolist(), "var_dKperp_full_keV2": var_f.tolist(), "n_full": cnt_f.tolist(),
            "mean_dKperp_model_keV": mean_m.tolist(), "var_dKperp_model_keV2": var_m.tolist(),
            "n_model": cnt_m.tolist(),
            "ratio_slope_mean": s_mean, "ratio_slope_mean_err": float(np.std(bm)),
            "ratio_slope_var": s_var, "ratio_slope_var_err": float(np.std(bv)),
            "pass_mean_20pct": bool(abs(s_mean - 1) <= 0.2), "pass_var_20pct": bool(abs(s_var - 1) <= 0.2),
        }
        res[sp]["pass"] = res[sp]["pass_mean_20pct"] and res[sp]["pass_var_20pct"]
    out["wave_on"] = res
    out["pass"] = bool(all(v["pass"] for v in res.values()))
    return out


def law_dK1_state(sp, W, mu, B_b, L, E0, d):
    Z, A = SP[sp]
    q, m = Z * E, A * AMU
    Kpar = W - mu * B_b - q * PHI_B
    v = d * np.sqrt(2 * Kpar / m)
    du = du_law(q, m, B_b, L, E0, np.zeros(np.shape(W), int), v)
    return 0.5 * m * du * du / KEV


# ------------------------------------------------------------------- part D: Coulomb pitch scattering in the barrier
EPS0 = 8.8541878128e-12
LN_LAMBDA = 20.0
N_CENTRAL = 1e20                     # m^-3
BARRIER_MIX = 0.85 * 1 + 0.15 * 25   # sum_j n_j Z_j^2 / n over the barrier ions (85% p, 15% B11)
D_CONFIGS = (("B2_L4_rf_off", 2.0, 4.0, "sin2", 0.0),
             ("B3_L12_rf_off", 3.0, 12.0, "sin2", 0.0),
             ("B3_L12_gauss_3e3", 3.0, 12.0, "gauss", 3e3))
D_SCAT = ((0.003, 1.0), (0.01, 1.0), (0.03, 1.0), (0.03, 0.3), (0.03, 3.0))
D_TAUS = (1e-4, 1e-3, 1e-2, 1e-1, 1.0)
D_TMAX = 5.0 * max(D_TAUS)
D_SEED = SEED + 3
D_NSIG = 6.0                     # collisional strip: reach of two passes in standard deviations (times 1.2)
D_MACRO_K = 6.0                  # macro step only where the absorbing edge is >= 6 sigma of the step away
D_MACRO_MIN = 8.0                # ... and the step is worth at least 8 bounces
D_SPLIT_D0 = 4.0                 # splitting levels at d0 * 2^j, d0 = 4 sigma of one pass at theta = 0


class FuelCase(NamedTuple):
    """The fuel a part D / part E run is made for.  ``species`` maps each fuel ion to (Z, mass in u) in the order
    used everywhere (the order of the sums); ``mix`` is the central-cell fraction by number; ``T`` in J, ``n_central``
    the central ion density (m^-3), ``phi_p`` / ``phi_b`` the plug and barrier potentials (V).  ``None`` anywhere a
    function takes ``case`` means the p-B11 reference, built from the module constants at call time
    (``pb11_case``), so every p-B11 number is what it was before the case existed."""
    name: str
    species: dict
    mix: dict
    T: float
    n_central: float
    phi_p: float
    phi_b: float
    ln_lambda: float

    @property
    def order(self) -> tuple:
        return tuple(self.species)

    @property
    def barrier_mix(self) -> float:
        """sum_j n_j Z_j^2 / n over the barrier ions, in the central mix (part D's ``BARRIER_MIX``)."""
        return sum(self.mix[sp] * self.species[sp][0] ** 2 for sp in self.order)

    def zm(self, sp):
        """(Z, A) of a fuel ion of this case; other species (the alpha of parts A-C) from ``SP``."""
        return self.species[sp] if sp in self.species else SP[sp]

    def meta(self) -> dict:
        return {"name": self.name, "species": {k: {"Z": v[0], "A_u": v[1]} for k, v in self.species.items()},
                "central_mix_by_number": dict(self.mix), "T_fuel_keV": self.T / KEV, "n_central_m3": self.n_central,
                "phi_p_V": self.phi_p, "phi_b_V": self.phi_b, "e_phi_p_over_T": self.phi_p * E / self.T,
                "e_phi_b_over_T": self.phi_b * E / self.T, "lnLambda": self.ln_lambda,
                "sum_nZ2_over_n": self.barrier_mix}


def pb11_case() -> FuelCase:
    """The p-B11 reference from the module constants (read at call time)."""
    return FuelCase("pB11", {sp: SP[sp] for sp in E_SPECIES}, dict(E_MIX), T_FUEL, N_CENTRAL, PHI_P, PHI_B, LN_LAMBDA)


def _case(case):
    return pb11_case() if case is None else case


def scat_coef(sp, f_b, s=1.0, case=None):
    """``A`` with ``nu_perp = A / v^3`` (SI): s n_Z2 Z_t^2 e^4 lnLambda / (2 pi eps0^2 m_t^2); ``n_Z2 = f_b n_central
    sum_j x_j Z_j^2`` of the case (``BARRIER_MIX`` for p-B11)."""
    c = _case(case)
    Z, Am = c.zm(sp)
    m = Am * AMU
    nZ2 = f_b * c.n_central * c.barrier_mix
    return s * nZ2 * Z * Z * E ** 4 * c.ln_lambda / (2.0 * math.pi * EPS0 ** 2 * m * m)


def nu_perp(sp, W, f_b, s=1.0, case=None):
    """Fast-test-ion perpendicular deflection rate (1/s) in the barrier, kinetic energy ``W - q phi_b``."""
    c = _case(case)
    Z, Am = c.zm(sp)
    m = Am * AMU
    Kb = np.asarray(W, float) - Z * E * c.phi_b
    v = np.sqrt(2.0 * Kb / m)
    return scat_coef(sp, f_b, s, case=c) / v ** 3


def sigma2_pass(sp, W, mu, B_b, L_rf, f_b, s=1.0, case=None):
    """Variance of the pitch-angle kick of one one-way pass: 0.5 nu_perp L_b / v_par_b."""
    c = _case(case)
    Z, Am = c.zm(sp)
    m = Am * AMU
    Kpar = np.asarray(W, float) - np.asarray(mu, float) * B_b - Z * E * c.phi_b
    vpar = np.sqrt(2.0 * Kpar / m)
    return 0.5 * nu_perp(sp, W, f_b, s, case=c) * (L_rf + LB_EXTRA) / vpar


def fold_pitch(th):
    """Reflect at 0 and at pi/2 (any number of times)."""
    th = np.mod(np.abs(th), math.pi)
    return np.where(th > 0.5 * math.pi, math.pi - th, th)


def pitch_angle(W, mu, q, Bb, case=None):
    Kb = W - q * (PHI_B if case is None else case.phi_b)
    return np.arcsin(np.sqrt(np.clip(mu * Bb / Kb, 0.0, 1.0))), Kb


def pitch_kick(W, mu, q, Bb, dtheta, case=None):
    """The brief's kick: K_b fixed, theta -> |theta + dtheta| folded into [0, pi/2]; returns the new mu."""
    th, Kb = pitch_angle(W, mu, q, Bb, case)
    th = fold_pitch(th + dtheta)
    return Kb * np.sin(th) ** 2 / Bb


def pitch_kick_sphere(W, mu, q, Bb, a1, a2, case=None):
    """Information variant: the velocity direction rotated by the tangent vector (a1 along +theta, a2 along phi)
    on the sphere (two-dimensional scattering); the result folded into [0, pi/2] (direction of travel)."""
    th, Kb = pitch_angle(W, mu, q, Bb, case)
    alpha = np.hypot(a1, a2)
    c = np.cos(th) * np.cos(alpha) - np.sin(th) * a1 * np.sinc(alpha / math.pi)
    c = np.minimum(np.abs(c), 1.0)
    return Kb * (1.0 - c) * (1.0 + c) / Bb


def theta_edge(W, q, Bb, case=None):
    """Pitch angle (in the barrier) of the absorbing edge: the throat's loss cone, or the plug where higher."""
    phi_p, phi_b = (PHI_P, PHI_B) if case is None else (case.phi_p, case.phi_b)
    Kb = W - q * phi_b
    thc = np.arcsin(np.sqrt(np.clip(W * Bb / (B_T * Kb), 0.0, 1.0)))
    x = q * (phi_p - phi_b) / Kb
    thp = np.where(x < 1.0, np.arccos(np.sqrt(np.clip(x, 0.0, 1.0))), 0.0)
    return np.maximum(thc, thp)


def strip_width_coll(sp, W, B_b, L_rf, f_b, s=1.0, n_sig=D_NSIG, safety=1.2, case=None):
    """Fraction of the loss cone (in y = mu B_t / W) next to its edge from which the two scattering kicks of one
    passing visit can reach the edge: ``safety * n_sig`` standard deviations of the two-pass kick, with the pass
    time taken at the far side of the reach (largest)."""
    c = _case(case)
    Z, Am = c.zm(sp)
    q, m = Z * E, Am * AMU
    W = np.asarray(W, float)
    if f_b * s == 0.0:
        return np.zeros_like(W)
    Kb = W - q * c.phi_b
    sc = np.clip(W * B_b / (B_T * Kb), 0.0, 1.0)
    thc = np.arcsin(np.sqrt(sc))
    vt = np.sqrt(2.0 * Kb / m)
    nup = 0.5 * scat_coef(sp, f_b, s, case=c) / vt ** 3
    vfloor = math.sqrt(2.0 * E / m)
    Lb = L_rf + LB_EXTRA
    reach = np.zeros_like(W)
    for _ in range(4):
        th_hi = np.minimum(thc + reach, 0.5 * math.pi)
        tp = Lb / np.maximum(vt * np.cos(th_hi), vfloor)
        reach = safety * n_sig * np.sqrt(2.0 * nup * tp)
    th_lo = np.maximum(thc - reach, 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        wid = np.where(sc > 0, 1.0 - np.sin(th_lo) ** 2 / sc, 1.0)
    return np.clip(wid, 0.0, 1.0)


def strip_fn_D(sp, B_b, L_rf, E0, env, f_b, s, mult=1.0, case=None):
    """Strip of part D: the RF strip of part B plus the collisional reach, times ``mult`` (D5), at most 1."""
    def fn(W):
        w = strip_width(sp, W, B_b, L_rf, E0, env, case=case) + strip_width_coll(sp, W, B_b, L_rf, f_b, s, case=case)
        return np.minimum(1.0, mult * w)
    return fn


def simulate_coll(ions, rng, taus=D_TAUS, t_max=D_TMAX, macro_k=D_MACRO_K, macro_min=D_MACRO_MIN, split=True,
                  max_iter=2_000_000, max_active=4_000_000, log=None, case=None):
    """Part B's ``simulate`` for one-entry fuel ions, with pitch scattering once per one-way pass.

    Extra per-ion inputs: ``scatA`` (``nu_pitch = scatA / v^3``, 0: no scattering), optional ``sph`` (two-
    dimensional scattering on the sphere, information variant).  With ``scatA == 0`` everywhere the random
    numbers drawn, their order and every output are those of ``simulate`` (acceptance D1).

    The scattering kick of a pass follows the RF kick of that pass; its variance is ``nu_pitch L_b / v_par``
    with ``v_par`` at the start of the pass (the same speed that sets part B's bounce time).

    Scattered trapped ions far from the absorbing edge take a macro step: the brief's kick is a random walk in
    theta whose variance grows by ``nu_pitch`` per unit time whatever the pass time, so ``dt`` of bounces is one
    Gaussian step of variance ``nu_pitch dt`` (folded at pi/2), the edge at least ``macro_k`` standard deviations
    away.  Pumping over the step is exact (Poisson in time), the bounce count is ``dt / t_b``; the RF kicks of
    the step (part D's RF case only) are summed as a Gaussian with the random-phase mean and variance.  Trapped
    ions are split in two each time they double their distance from the edge (``d0 2^j``), each copy with half
    the weight (importance splitting for the long-lived tail).  Outputs are accumulated per original ion.

    Per-ion outputs (n, ntau): ``P`` pumped, ``lost`` over the plug, ``ret`` returned to the central cell,
    ``circ`` still trapped at ``t_max``, ``Nb`` bounces made by a trapped ion before it is pumped (sum of survival
    weights at the start of each trapped bounce).  Per ion: ``trapped_ever``.  ``case``: the plug and barrier
    potentials (``None``: p-B11).
    """
    cs = _case(case)
    PHI_P_, PHI_B_ = cs.phi_p, cs.phi_b
    taus = np.asarray(taus, float)
    ntau = taus.size
    inv_tau = 1.0 / taus
    n = ions["W"].size
    if np.any(ions["revisit"]):
        raise ValueError("simulate_coll follows one-entry fuel ions only")
    out = {k: np.zeros((n, ntau)) for k in ("P", "lost", "ret", "circ", "Nb")}
    out["trapped_ever"] = np.zeros(n, bool)
    diag = {"kpar_clamped": 0, "macro_steps": 0, "pass_scatter_kicks": 0, "splits": 0, "max_active": n,
            "kperp_over_Kb_min": math.inf, "kperp_over_Kb_max": -math.inf, "max_rel_dW_rf_off": 0.0,
            "macro_rf_steps": 0}
    A = np.asarray(ions.get("scatA", np.zeros(n)), float)
    sph = np.asarray(ions.get("sph", np.zeros(n, bool)), bool)
    q0 = ions["Z"] * E
    m0 = ions["m"].astype(float)
    Kb0 = ions["W"] - q0 * PHI_B_
    vt0 = np.sqrt(2.0 * Kb0 / m0)
    d0 = np.where(A > 0, D_SPLIT_D0 * np.sqrt(A / vt0 ** 3 * (ions["L"] + LB_EXTRA) / vt0), 0.0)
    L = dict(
        gid=np.arange(n), q=q0, m=m0, Bb=ions["B_b"].astype(float),
        L=ions["L"].astype(float), env=ions["env"].astype(np.int64), E0=ions["E0"].astype(float),
        dfix=ions["dfix"].astype(float), W=ions["W"].astype(float).copy(), mu=ions["mu"].astype(float).copy(),
        W0=ions["W"].astype(float).copy(), t=np.zeros(n), trapped=np.zeros(n, bool), S=np.ones((n, ntau)),
        A=A.copy(), sph=sph.copy(), mult=np.ones(n), lev=np.zeros(n, np.int64), d0=d0,
    )
    L["om"] = wave_omega(L["Bb"])
    dPhi_plug = PHI_P_ - PHI_B_
    floor = 1.0 * E
    half_pi = 0.5 * math.pi

    def scatter(idx, W, mu, dt_var):
        """Kick ions ``idx`` (in place on ``mu``) with pitch variance ``nu_pitch * dt_var``."""
        q, m, Bb = L["q"][idx], L["m"][idx], L["Bb"][idx]
        Wi = W[idx]
        mui = mu[idx]
        Kb = Wi - q * PHI_B_
        vt = np.sqrt(2.0 * Kb / m)
        sig = np.sqrt(L["A"][idx] / vt ** 3 * dt_var)
        s2 = L["sph"][idx]
        new = np.empty(idx.size)
        i1 = np.nonzero(~s2)[0]
        if i1.size:
            g = rng.standard_normal(i1.size)
            new[i1] = pitch_kick(Wi[i1], mui[i1], q[i1], Bb[i1], sig[i1] * g, cs)
        i2 = np.nonzero(s2)[0]
        if i2.size:
            g = rng.standard_normal((2, i2.size))
            new[i2] = pitch_kick_sphere(Wi[i2], mui[i2], q[i2], Bb[i2], sig[i2] * g[0], sig[i2] * g[1], cs)
        r = new * Bb / Kb
        diag["kperp_over_Kb_min"] = min(diag["kperp_over_Kb_min"], float(r.min()))
        diag["kperp_over_Kb_max"] = max(diag["kperp_over_Kb_max"], float(r.max()))
        mu[idx] = new

    it = 0
    while L["gid"].size and it < max_iter:
        it += 1
        q, m, Bb, W, mu = L["q"], L["m"], L["Bb"], L["W"], L["mu"]
        om = L["om"]
        k = L["gid"].size
        Kpar = W - mu * Bb - q * PHI_B_
        bad = Kpar < floor
        if np.any(bad):
            diag["kpar_clamped"] += int(bad.sum())
            Kpar = np.maximum(Kpar, floor)
        v = np.sqrt(2.0 * Kpar / m)
        tb = 2.0 * (L["L"] + LB_EXTRA) / v
        fixed = ~np.isnan(L["dfix"])
        coll = L["A"] > 0
        # ---- macro-step candidates: trapped, scattered, far from the absorbing edge
        mac = np.zeros(k, bool)
        dt_mac = None
        if macro_k:
            cand = np.nonzero(coll & L["trapped"])[0]
            if cand.size:
                th, Kb = pitch_angle(W[cand], mu[cand], q[cand], Bb[cand], cs)
                dd = th - theta_edge(W[cand], q[cand], Bb[cand], cs)
                vt = np.sqrt(2.0 * Kb / m[cand])
                nup = L["A"][cand] / vt ** 3
                dtm = (np.maximum(dd, 0.0) / macro_k) ** 2 / nup
                ok = dtm >= macro_min * tb[cand]
                mac[cand[ok]] = True
                dt_mac = np.minimum(dtm[ok], t_max - L["t"][cand[ok]])
        W_start, mu_start = W, mu
        # ---- outward transit (part B verbatim), then the scattering kick of the pass
        du = du_law(q, m, Bb, L["L"], L["E0"], L["env"], v)
        if np.any(fixed):
            du = np.where(fixed, np.sqrt(2.0 * np.where(fixed, L["dfix"], 0.0) * KEV / m), du)
        uabs = np.sqrt(np.maximum(2.0 * mu * Bb / m, 0.0))
        c = np.cos(2.0 * math.pi * rng.random(k))
        dKp = 0.5 * m * du * (du + 2.0 * uabs * c)
        eta = K_PAR * v / (om - K_PAR * v)
        W = W + dKp * (1.0 + eta)
        mu = np.maximum(mu + dKp / Bb, 0.0)
        sc1 = np.nonzero(coll & ~mac)[0]
        if sc1.size:
            scatter(sc1, W, mu, (L["L"][sc1] + LB_EXTRA) / v[sc1])
            diag["pass_scatter_kicks"] += int(sc1.size)
        Kpar = W - mu * Bb - q * PHI_B_
        lost = Kpar > q * dPhi_plug
        if np.any(mac):
            lost = lost & ~mac
        # ---- inward transit, then the scattering kick of the pass
        bad = Kpar < floor
        if np.any(bad & ~lost):
            diag["kpar_clamped"] += int((bad & ~lost).sum())
        v2 = np.sqrt(2.0 * np.maximum(Kpar, floor) / m)
        du2 = du_law(q, m, Bb, L["L"], L["E0"], L["env"], -v2)
        if np.any(fixed):
            du2 = np.where(fixed, np.sqrt(2.0 * np.where(fixed, L["dfix"], 0.0) * KEV / m), du2)
        uabs = np.sqrt(np.maximum(2.0 * mu * Bb / m, 0.0))
        c = np.cos(2.0 * math.pi * rng.random(k))
        dKp2 = 0.5 * m * du2 * (du2 + 2.0 * uabs * c)
        eta2 = -K_PAR * v2 / (om + K_PAR * v2)
        keep = ~lost
        W = np.where(keep, W + dKp2 * (1.0 + eta2), W)
        mu = np.where(keep, np.maximum(mu + dKp2 / Bb, 0.0), mu)
        sc2 = np.nonzero(coll & keep & ~mac)[0]
        if sc2.size:
            scatter(sc2, W, mu, (L["L"][sc2] + LB_EXTRA) / v2[sc2])
            diag["pass_scatter_kicks"] += int(sc2.size)
        # ---- macro steps replace the per-pass result
        im = np.nonzero(mac)[0]
        if im.size:
            diag["macro_steps"] += int(im.size)
            Wm, mum = W_start[im].copy(), mu_start[im].copy()
            rf = (L["E0"][im] > 0) | fixed[im]
            if np.any(rf):
                diag["macro_rf_steps"] += int(rf.sum())
                ir = im[rf]
                M = dt_mac[rf] / tb[ir]
                dK1o = 0.5 * m[ir] * du[ir] ** 2
                dui = du_law(q[ir], m[ir], Bb[ir], L["L"][ir], L["E0"][ir], L["env"][ir], -v[ir])
                fx = fixed[ir]
                if np.any(fx):
                    dui = np.where(fx, np.sqrt(2.0 * np.where(fx, L["dfix"][ir], 0.0) * KEV / m[ir]), dui)
                dK1i = 0.5 * m[ir] * dui ** 2
                s1 = dK1o + dK1i
                Kp = mum[rf] * Bb[ir]
                dK = M * s1 + np.sqrt(2.0 * M * np.maximum(Kp, 0.0) * s1) * rng.standard_normal(ir.size)
                vv = v[ir]
                e_o = K_PAR * vv / (om[ir] - K_PAR * vv)
                e_i = -K_PAR * vv / (om[ir] + K_PAR * vv)
                with np.errstate(divide="ignore", invalid="ignore"):
                    fW = np.where(s1 > 0, (dK1o * (1 + e_o) + dK1i * (1 + e_i)) / s1, 1.0)
                Wm[rf] = Wm[rf] + dK * fW
                mum[rf] = np.maximum(mum[rf] + dK / Bb[ir], 0.0)
            W = W.copy()
            W[im] = Wm
            mu = mu.copy()
            mu[im] = mum
            scatter(im, W, mu, dt_mac)
            keep = keep.copy()
            keep[im] = True
        L["W"], L["mu"] = W, mu
        t0 = L["t"]
        mult = L["mult"]
        # ---- pump hazard over a completed trapped bounce (per pass) or over the macro step
        hz = L["trapped"] & keep & ~mac
        if np.any(hz):
            ih = np.nonzero(hz)[0]
            e1 = -np.expm1(-tb[ih, None] * inv_tau[None, :])
            Sb = L["S"][ih]
            w = Sb * e1
            g = L["gid"][ih]
            np.add.at(out["Nb"], g, mult[ih, None] * Sb)
            L["S"][ih] -= w
            np.add.at(out["P"], g, mult[ih, None] * w)
        if im.size:
            e1 = -np.expm1(-dt_mac[:, None] * inv_tau[None, :])
            eb = -np.expm1(-tb[im, None] * inv_tau[None, :])
            Sb = L["S"][im]
            w = Sb * e1
            g = L["gid"][im]
            np.add.at(out["Nb"], g, mult[im, None] * Sb * e1 / eb)
            L["S"][im] -= w
            np.add.at(out["P"], g, mult[im, None] * w)
        t = t0 + np.where(lost, 0.5 * tb, tb)
        if im.size:
            t[im] = np.where(dt_mac >= t_max - t0[im], t_max, t0[im] + dt_mac)
        open_ = keep & (W - mu * B_T > 0.0)
        done = lost.copy()
        if np.any(lost):
            np.add.at(out["lost"], L["gid"][lost], mult[lost, None] * L["S"][lost])
        ret = open_
        if np.any(ret):
            np.add.at(out["ret"], L["gid"][ret], mult[ret, None] * L["S"][ret])
            done |= ret
        closed = keep & ~open_
        newtrap = closed & ~L["trapped"]
        if np.any(newtrap):
            out["trapped_ever"][L["gid"][newtrap]] = True
        L["trapped"] = L["trapped"] | closed
        L["t"] = t
        tl = ~done & (t >= t_max)
        if np.any(tl):
            np.add.at(out["circ"], L["gid"][tl], mult[tl, None] * L["S"][tl])
            done |= tl
        if np.any(done):
            idn = np.nonzero(done)[0]
            nrf = idn[(L["E0"][idn] == 0) & np.isnan(L["dfix"][idn])]
            if nrf.size:
                diag["max_rel_dW_rf_off"] = max(diag["max_rel_dW_rf_off"],
                                                float(np.max(np.abs(L["W"][nrf] / L["W0"][nrf] - 1.0))))
            kp = ~done
            for key in list(L.keys()):
                L[key] = L[key][kp]
        # ---- importance splitting of the trapped, scattered ions
        if split and L["gid"].size:
            its = np.nonzero(L["trapped"] & (L["A"] > 0))[0]
            if its.size:
                th, _ = pitch_angle(L["W"][its], L["mu"][its], L["q"][its], L["Bb"][its], cs)
                tha = theta_edge(L["W"][its], L["q"][its], L["Bb"][its], cs)
                dd = th - tha
                d0i = L["d0"][its]
                jmax = np.floor(np.log2(np.maximum(0.5 * (half_pi - tha) / d0i, 1.0)))
                lv = np.floor(np.log2(np.maximum(dd / d0i, 1e-300)))
                lv = np.clip(lv, 0, jmax).astype(np.int64)
                up = np.minimum(lv - L["lev"][its], 6)
                sel = up > 0
                if np.any(sel):
                    rep = np.ones(L["gid"].size, np.int64)
                    rep[its[sel]] = 2 ** up[sel]
                    L["lev"][its[sel]] += up[sel]
                    L["mult"] = L["mult"] / rep
                    diag["splits"] += int((rep - 1).sum())
                    for key in list(L.keys()):
                        L[key] = np.repeat(L[key], rep, axis=0)
                    diag["max_active"] = max(diag["max_active"], int(L["gid"].size))
                    if L["gid"].size > max_active:
                        raise RuntimeError(f"simulate_coll: {L['gid'].size} active ions after splitting")
        if log is not None and it % 20000 == 0:
            log(f"[D]   iteration {it}: {L['gid'].size} active, t_min {L['t'].min() if L['t'].size else 0:.3g} s")
    if L["gid"].size:
        raise RuntimeError(f"simulate_coll: {L['gid'].size} ions left after max_iter={max_iter}")
    out["iterations"] = it
    out["diag"] = diag
    return out


def fuel_reduce_D(sp, o, sel, popd, taus=D_TAUS, case=None):
    w = popd["w"]; st = popd["stratum"]; sA, sB = popd["sA"], popd["sB"]
    nu = nu_entry(sp, case=case)
    trapped = o["trapped_ever"][sel].astype(float)
    pt, pte = stratified(trapped, w, st, sA, sB)
    nA = int((st == 0).sum())
    rows = []
    for j, tau in enumerate(taus):
        vals = {key: stratified(o[key][sel, j], w, st, sA, sB) for key in ("P", "lost", "ret", "circ")}
        P, Pe = vals["P"]
        pumped_any = bool(np.any(o["P"][sel, j] > 0))
        P_up = P + 2 * Pe if pumped_any else (sA * 3.0 / max(nA, 1))
        nbm, nbe = None, None
        if pt > 0:
            Nb = o["Nb"][sel, j]
            nbm = stratified(Nb, w, st, sA, sB)[0] / pt
            nbe = stratified(Nb - nbm * trapped, w, st, sA, sB)[1] / pt
        tot = o["P"][sel, j] + o["lost"][sel, j] + o["ret"][sel, j] + o["circ"][sel, j]
        rows.append({
            "tau_pump_ms": tau * 1e3,
            "P_pumped": P, "P_pumped_err": Pe, "P_pumped_upper95": P_up,
            "P_lost_plug": vals["lost"][0], "P_returned": vals["ret"][0],
            "P_still_trapped_at_horizon": vals["circ"][0], "P_still_trapped_err": vals["circ"][1],
            "still_trapped_over_pumped": (vals["circ"][0] / P) if P > 0 else None,
            "P_pumped_if_all_still_trapped_were_pumped": P + vals["circ"][0],
            "tau_drain_s": (1.0 / (nu * P)) if P > 0 else None,
            "tau_drain_lower95_s": (1.0 / (nu * P_up)) if P_up > 0 else None,
            "mean_bounces_trapped": nbm, "mean_bounces_trapped_err": nbe,
            "closure_per_ion_max_dev": float(np.max(np.abs(tot - 1.0))) if tot.size else 0.0,
            "closure_dev": abs(sum(v[0] for v in vals.values()) - 1.0),
        })
    return {"P_trapped": pt, "P_trapped_err": pte, "strip_prob_sA": sA, "n_strip": nA,
            "n_trapped": int(o["trapped_ever"][sel].sum()),
            "n_trapped_outside_strip": int((o["trapped_ever"][sel] & (st == 1)).sum()),
            "nu_entry_per_s": nu}, rows


def edge_kick_rms(sp, W, B_b, L_rf, f_b, s=1.0, n_mc=200000, seed=0):
    """rms change of K_perp_b (keV) of one pass for an ion at the edge of the throat's loss cone (energy W):
    linearised ``K_b sin(2 theta_c) sigma`` and a Monte Carlo of the brief's kick."""
    Z, Am = SP[sp]
    q = Z * E
    Kb = W - q * PHI_B
    thc = math.asin(math.sqrt(W * B_b / (B_T * Kb)))
    mu = W / B_T
    sig2 = float(sigma2_pass(sp, W, mu, B_b, L_rf, f_b, s))
    lin = Kb * math.sin(2 * thc) * math.sqrt(sig2) / KEV
    g = np.random.default_rng(seed).standard_normal(n_mc) * math.sqrt(sig2)
    mun = pitch_kick(np.full(n_mc, W), np.full(n_mc, mu), q, B_b, g)
    mc = float(np.sqrt(np.mean(((mun - mu) * B_b) ** 2))) / KEV
    tp = (L_rf + LB_EXTRA) / math.sqrt(2 * (Kb - mu * B_b) / (Am * AMU))
    return {"W_keV": W / KEV, "theta_c_rad": thc, "sigma_theta_rad": math.sqrt(sig2),
            "nu_perp_per_s": float(nu_perp(sp, W, f_b, s)), "t_pass_s": tp,
            "dKperp_rms_linear_keV": lin, "dKperp_rms_mc_keV": mc, "Kperp_b_edge_keV": mu * B_b / KEV}


def _ions_D(sp, pd, b, l, env, E0, A, sph=False, case=None):
    nn = pd["W"].size
    Z, Am = SP[sp] if case is None else case.zm(sp)
    return {"Z": np.full(nn, Z), "m": np.full(nn, Am * AMU), "B_b": np.full(nn, b), "L": np.full(nn, l),
            "env": np.full(nn, ENV_CODE[env]), "E0": np.full(nn, E0), "dfix": np.full(nn, np.nan),
            "W": pd["W"], "mu": pd["mu"], "revisit": np.zeros(nn, bool), "pop": np.zeros(nn, int),
            "scatA": np.full(nn, A), "sph": np.full(nn, sph)}


def _fit_slope(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(y) & (y > 0)
    if ok.sum() < 2:
        return None
    return float(np.polyfit(np.log(x[ok]), np.log(y[ok]), 1)[0])


def check_D1(nA=400, nB=400, seed=D_SEED + 100, t_max=T_MAX, taus=TAUS, configs=D_CONFIGS, species=("p", "B11"),
             extra=(("B2_L4_sin2_5e4", 2.0, 4.0, "sin2", 5e4),)):
    """D1: part D with f_b = 0 against part B's ``fuel_population`` + ``simulate`` for the same case and seed."""
    rows = []
    for (name, b, l, env, E0) in tuple(configs) + tuple(extra):
        for sp in species:
            pdB = fuel_population(sp, b, l, E0, env, nA, nB, np.random.default_rng(seed))
            pdD = fuel_population(sp, b, l, E0, env, nA, nB, np.random.default_rng(seed),
                                  wid_fn=strip_fn_D(sp, b, l, E0, env, 0.0, 1.0))
            same_pop = all(np.array_equal(pdB[k], pdD[k]) for k in ("W", "mu", "w", "stratum")) and \
                pdB["sA"] == pdD["sA"]
            ions = _ions_D(sp, pdD, b, l, env, E0, 0.0)
            oB = simulate({k: v for k, v in ions.items() if k not in ("scatA", "sph")},
                          np.random.default_rng(seed + 1), taus=taus, t_max=t_max)
            oD = simulate_coll(ions, np.random.default_rng(seed + 1), taus=taus, t_max=t_max)
            same = same_pop and all(np.array_equal(oB[k], oD[k]) for k in ("P", "lost", "ret", "circ", "trapped_ever"))
            rows.append({"case": name, "species": sp, "identical": bool(same), "n_ions": int(pdD["W"].size),
                         "n_trapped": int(oD["trapped_ever"].sum()), "P_sum": float(oD["P"].sum()),
                         "max_abs_diff_P": float(np.max(np.abs(oB["P"] - oD["P"]))) if oD["P"].size else 0.0})
    ctrl = [r for r in rows if r["case"].endswith("rf_off")]
    return {"rows": rows, "pass": bool(all(r["identical"] for r in rows)),
            "rf_off_nothing_trapped_or_pumped": bool(all(r["n_trapped"] == 0 and r["P_sum"] == 0 for r in ctrl))}


def check_D2(n=200000, seed=D_SEED + 200):
    """D2: the kick keeps W (it is not touched) and 0 <= K_perp_b <= K_b, over wide random states and kicks."""
    rng = np.random.default_rng(seed)
    res = {}
    for sp in ("p", "B11"):
        Z, Am = SP[sp]
        q = Z * E
        W = rng.uniform(1.0, 5000.0, n) * KEV
        Kb = W - q * PHI_B
        Bb = rng.choice([2.0, 3.0], n)
        mu = rng.uniform(0.0, 1.0, n) * Kb / Bb
        for scale in (1e-4, 0.1, 3.0):
            mun = pitch_kick(W, mu, q, Bb, scale * rng.standard_normal(n))
            r = mun * Bb / Kb
            Wn = mun * Bb + (Kb - mun * Bb) + q * PHI_B     # K_perp + K_par + q phi_b with K_b unchanged
            res[f"{sp}_dtheta{scale:g}"] = {"min_Kperp_over_Kb": float(r.min()), "max_Kperp_over_Kb": float(r.max()),
                                            "max_rel_dW": float(np.max(np.abs(Wn / W - 1)))}
        a1, a2 = 0.1 * rng.standard_normal((2, n))
        mun = pitch_kick_sphere(W, mu, q, Bb, a1, a2)
        r = mun * Bb / Kb
        Wn = mun * Bb + (Kb - mun * Bb) + q * PHI_B
        res[f"{sp}_sphere0.1"] = {"min_Kperp_over_Kb": float(r.min()), "max_Kperp_over_Kb": float(r.max()),
                                  "max_rel_dW": float(np.max(np.abs(Wn / W - 1)))}
    ok = all(v["min_Kperp_over_Kb"] >= 0.0 and v["max_Kperp_over_Kb"] <= 1.0 + 1e-14 and v["max_rel_dW"] <= 1e-12
             for v in res.values())
    return {"rows": res, "pass": bool(ok)}


def check_D3():
    W = 300.0 * KEV
    nu = float(nu_perp("p", W, 0.03, 1.0))
    ratios = []
    for f_b, s in D_SCAT:
        for (b, l) in ((2.0, 4.0), (3.0, 12.0)):
            for y in (0.2, 0.9):
                mu = y * W / B_T
                s2 = float(sigma2_pass("p", W, mu, b, l, f_b, s))
                tp = (l + LB_EXTRA) / math.sqrt(2 * (W - mu * b - E * PHI_B) / mass("p"))
                ratios.append(s2 / (f_b * s * tp))
    ratios = np.array(ratios)
    spread = float(ratios.max() / ratios.min() - 1)
    return {"nu_perp_p_300keV_fb0.03": nu, "rel_dev_from_0.108": nu / 0.108 - 1,
            "sigma2_over_fb_s_tpass_spread": spread,
            "pass": bool(abs(nu / 0.108 - 1) < 0.01 and spread < 1e-12)}


def run_partD(nA=100000, nB=2000, smoke=False, seed=D_SEED, log=print, d5_scat=((0.003, 1.0), (0.03, 1.0)),
              sphere_scat=((0.03, 1.0),), d1_kw=None):
    rng = np.random.default_rng(seed)
    configs, scat, species = D_CONFIGS, D_SCAT, ("p", "B11")
    if smoke:
        d5_scat = ((0.03, 1.0),)
    pops = []      # (cfg_name, b, l, env, E0, f_b, s, sp, strip_mult, sphere)
    for (name, b, l, env, E0) in configs:
        for (f_b, s) in scat:
            for sp in species:
                pops.append((name, b, l, env, E0, f_b, s, sp, 1.0, False))
        for (f_b, s) in d5_scat:
            for sp in species:
                pops.append((name, b, l, env, E0, f_b, s, sp, 2.0, False))
        for (f_b, s) in sphere_scat:
            for sp in species:
                pops.append((name, b, l, env, E0, f_b, s, sp, 1.0, True))
    results = []
    diags = []
    t_sim = 0.0
    for (cname, *_r) in configs:          # one simulation per geometry / RF state (memory)
        cp = [p for p in pops if p[0] == cname]
        arrs: dict[str, list] = {}
        pds = []
        for p in cp:
            name, b, l, env, E0, f_b, s, sp, mult, sph = p
            pd = fuel_population(sp, b, l, E0, env, nA, nB, rng, wid_fn=strip_fn_D(sp, b, l, E0, env, f_b, s, mult))
            pds.append(pd)
            ions = _ions_D(sp, pd, b, l, env, E0, 0.5 * scat_coef(sp, f_b, s), sph)
            for key, val in ions.items():
                arrs.setdefault(key, []).append(val)
        ions = {k: np.concatenate(v) for k, v in arrs.items()}
        t0 = time.time()
        log(f"[D] {cname}: {len(cp)} populations, {ions['W'].size} ions, horizon {D_TMAX:g} s")
        o = simulate_coll(ions, rng, log=log)
        dt_ = time.time() - t0
        t_sim += dt_
        log(f"[D] {cname} done in {dt_:.0f} s, {o['iterations']} iterations, {o['diag']}")
        diags.append({"config": cname, "iterations": o["iterations"], "simulate_s": dt_, **o["diag"]})
        sizes = [pd["W"].size for pd in pds]
        pid = np.concatenate([np.full(sz, i) for i, sz in enumerate(sizes)])
        for i, (p, pd) in enumerate(zip(cp, pds)):
            name, b, l, env, E0, f_b, s, sp, mult, sph = p
            common, rows = fuel_reduce_D(sp, o, pid == i, pd)
            results.append({"config": name, "B_b": b, "L_rf": l, "env": env, "E0": E0, "f_b": f_b, "s": s,
                            "rate_scale_fb_times_s": f_b * s, "species": sp, "strip_mult": mult,
                            "scattering": "sphere_2d_information" if sph else "brief_1d",
                            **common, "by_tau": rows,
                            "edge_kick_W300keV": edge_kick_rms(sp, 300.0 * KEV, b, l, f_b, s)})
        del o, ions
    main_rows = [r for r in results if r["strip_mult"] == 1.0 and r["scattering"] == "brief_1d"]

    def find(cfg, f_b, s, sp, mult=1.0, kind="brief_1d"):
        for r in results:
            if (r["config"], r["f_b"], r["s"], r["species"], r["strip_mult"], r["scattering"]) == \
                    (cfg, f_b, s, sp, mult, kind):
                return r
        return None

    # ---- D4 closure
    clos = max(max(max(t["closure_per_ion_max_dev"], t["closure_dev"]) for t in r["by_tau"]) for r in results)
    # ---- D5 strip doubling
    d5 = []
    for (name, *_rest) in configs:
        for (f_b, s) in d5_scat:
            for sp in species:
                r1, r2 = find(name, f_b, s, sp), find(name, f_b, s, sp, 2.0)
                for t1, t2 in zip(r1["by_tau"], r2["by_tau"]):
                    den = math.hypot(t1["P_pumped_err"], t2["P_pumped_err"])
                    dP = t2["P_pumped"] - t1["P_pumped"]
                    z = dP / den if den > 0 else (0.0 if dP == 0 else math.inf)
                    d5.append({"config": name, "f_b": f_b, "s": s, "species": sp, "tau_pump_ms": t1["tau_pump_ms"],
                               "P_pumped_strip1": t1["P_pumped"], "err1": t1["P_pumped_err"],
                               "P_pumped_strip2": t2["P_pumped"], "err2": t2["P_pumped_err"], "z": z,
                               "P_trapped_strip1": r1["P_trapped"], "P_trapped_strip2": r2["P_trapped"]})
    zs = np.array([abs(x["z"]) for x in d5])
    d5_sum = {"rows": d5, "max_abs_z": float(zs.max()) if zs.size else None,
              "n_abs_z_gt_2": int((zs > 2).sum()), "n_comparisons": int(zs.size),
              "mean_z2": float(np.mean(zs ** 2)) if zs.size else None,
              "pass_all_abs_z_le_3": bool(np.all(zs <= 3.0)),
              "trapped_outside_strip_total": int(sum(r["n_trapped_outside_strip"] for r in results))}
    # ---- fitted exponents (report, not tuned)
    fits_rate, fits_tau = [], []
    for (name, *_rest) in configs:
        for sp in species:
            rs = [find(name, f_b, s, sp) for (f_b, s) in scat]
            x = [r["rate_scale_fb_times_s"] for r in rs]
            for j, tau in enumerate(D_TAUS):
                y = [r["by_tau"][j]["P_pumped"] for r in rs]
                fits_rate.append({"config": name, "species": sp, "tau_pump_ms": tau * 1e3, "exponent": _fit_slope(x, y),
                                  "exponent_fb_only_s1": _fit_slope(
                                      [r["f_b"] for r in rs if r["s"] == 1.0],
                                      [r["by_tau"][j]["P_pumped"] for r in rs if r["s"] == 1.0]),
                                  "exponent_s_only_fb0.03": _fit_slope(
                                      [r["s"] for r in rs if r["f_b"] == 0.03],
                                      [r["by_tau"][j]["P_pumped"] for r in rs if r["f_b"] == 0.03])})
            for r in rs:
                y = [t["P_pumped"] for t in r["by_tau"]]
                fits_tau.append({"config": name, "species": sp, "f_b": r["f_b"], "s": r["s"],
                                 "exponent_all_taus": _fit_slope(D_TAUS, y),
                                 "exponent_tau_ge_10ms": _fit_slope(D_TAUS[2:], y[2:]),
                                 "exponent_tau_le_10ms": _fit_slope(D_TAUS[:3], y[:3]),
                                 "local_exponents": [_fit_slope(D_TAUS[i:i + 2], y[i:i + 2]) for i in range(4)]})

    def summ(vals):
        v = np.array([x for x in vals if x is not None], float)
        return {"median": float(np.median(v)), "min": float(v.min()), "max": float(v.max()), "n": int(v.size)} \
            if v.size else None

    fit_summary = {
        "pumped_vs_rate_all": summ([f["exponent"] for f in fits_rate]),
        "pumped_vs_rate_by_tau_ms": {f"{t * 1e3:g}": summ([f["exponent"] for f in fits_rate
                                                           if f["tau_pump_ms"] == t * 1e3]) for t in D_TAUS},
        "pumped_vs_tau_all_taus": summ([f["exponent_all_taus"] for f in fits_tau]),
        "pumped_vs_tau_ge_10ms": summ([f["exponent_tau_ge_10ms"] for f in fits_tau]),
        "pumped_vs_tau_le_10ms": summ([f["exponent_tau_le_10ms"] for f in fits_tau]),
        "trapped_vs_rate": summ([_fit_slope([r["rate_scale_fb_times_s"] for r in main_rows
                                             if r["config"] == c and r["species"] == sp],
                                            [r["P_trapped"] for r in main_rows if r["config"] == c and r["species"] == sp])
                                 for (c, *_r) in configs for sp in species]),
    }
    # ---- two-dimensional scattering against the brief's kick (information)
    sph_cmp = []
    for (name, *_rest) in configs:
        for (f_b, s) in sphere_scat:
            for sp in species:
                r1, r2 = find(name, f_b, s, sp), find(name, f_b, s, sp, 1.0, "sphere_2d_information")
                for t1, t2 in zip(r1["by_tau"], r2["by_tau"]):
                    sph_cmp.append({"config": name, "species": sp, "f_b": f_b, "s": s, "tau_pump_ms": t1["tau_pump_ms"],
                                    "P_pumped_brief_1d": t1["P_pumped"], "err_1d": t1["P_pumped_err"],
                                    "P_pumped_sphere_2d": t2["P_pumped"], "err_2d": t2["P_pumped_err"],
                                    "ratio_2d_over_1d": t2["P_pumped"] / t1["P_pumped"] if t1["P_pumped"] > 0 else None})
    log("[D] acceptance D1-D3")
    acc = {"D1": check_D1(**(d1_kw or ({"nA": 100, "nB": 100, "configs": D_CONFIGS[:1]} if smoke else {}))),
           "D2": check_D2(), "D3": check_D3(),
           "D4": {"closure_max_dev": clos, "pass": bool(clos < 1e-12)},
           "D5": {k: v for k, v in d5_sum.items() if k != "rows"}}
    acc["D2"]["in_run"] = {"kperp_over_Kb_min": min(x["kperp_over_Kb_min"] for x in diags),
                           "kperp_over_Kb_max": max(x["kperp_over_Kb_max"] for x in diags),
                           "max_rel_dW_rf_off_ions": max(x["max_rel_dW_rf_off"] for x in diags)}
    acc["D2"]["pass_in_run"] = bool(acc["D2"]["in_run"]["kperp_over_Kb_min"] >= 0.0
                                    and acc["D2"]["in_run"]["kperp_over_Kb_max"] <= 1.0 + 1e-14
                                    and acc["D2"]["in_run"]["max_rel_dW_rf_off_ions"] <= 1e-12)
    log("[D] macro-step / splitting check against plain per-pass stepping")
    mcheck = check_macro_split(**({"nA": 2000} if smoke else {}))
    horizon = max(t["still_trapped_over_pumped"] or 0.0 for r in main_rows for t in r["by_tau"])
    return {
        "n_strip": nA, "n_rest": nB, "taus_ms": [t * 1e3 for t in D_TAUS], "horizon_s": D_TMAX,
        "acceptance": acc, "cases": results, "strip_doubling": d5_sum,
        "fits": {"summary": fit_summary, "vs_rate": fits_rate, "vs_tau": fits_tau},
        "sphere_2d_vs_brief_1d": sph_cmp,
        "macro_split_check": mcheck,
        "max_still_trapped_over_pumped": horizon,
        "diagnostics": {"per_config": diags, "simulate_s": t_sim},
    }


def check_macro_split(nA=20000, nB=200, seed=D_SEED + 300, taus=(1e-4, 1e-3, 1e-2), t_max=0.05,
                      cases=(("p", 2.0, 4.0, 0.03, 1.0), ("B11", 2.0, 4.0, 0.03, 1.0))):
    """The numerical devices of ``simulate_coll`` (macro steps, splitting) against plain stepping, once per
    pass, on the same entries and the same first visit (same seed), horizon 50 ms."""
    rows = []
    for (sp, b, l, f_b, s) in cases:
        pd = fuel_population(sp, b, l, 0.0, "sin2", nA, nB, np.random.default_rng(seed),
                             wid_fn=strip_fn_D(sp, b, l, 0.0, "sin2", f_b, s))
        ions = _ions_D(sp, pd, b, l, "sin2", 0.0, 0.5 * scat_coef(sp, f_b, s))
        res = {}
        for label, kw in (("macro_split", {}), ("plain", {"macro_k": None, "split": False})):
            t0 = time.time()
            o = simulate_coll(ions, np.random.default_rng(seed + 1), taus=taus, t_max=t_max, **kw)
            c, rr = fuel_reduce_D(sp, o, np.ones(pd["W"].size, bool), pd, taus=taus)
            res[label] = {"P_trapped": c["P_trapped"], "run_s": time.time() - t0, "iterations": o["iterations"],
                          "P_pumped": [r["P_pumped"] for r in rr], "P_pumped_err": [r["P_pumped_err"] for r in rr],
                          "mean_bounces": [r["mean_bounces_trapped"] for r in rr]}
        a, b_ = res["macro_split"], res["plain"]
        z = [(x - y) / math.hypot(ex, ey) if math.hypot(ex, ey) > 0 else 0.0
             for x, y, ex, ey in zip(a["P_pumped"], b_["P_pumped"], a["P_pumped_err"], b_["P_pumped_err"])]
        rows.append({"species": sp, "B_b": b, "L_rf": l, "f_b": f_b, "s": s, "taus_ms": [t * 1e3 for t in taus],
                     "t_max_s": t_max, **{f"{k}": v for k, v in res.items()},
                     "ratio_macro_split_over_plain": [x / y if y > 0 else None
                                                      for x, y in zip(a["P_pumped"], b_["P_pumped"])],
                     "z_uncorrelated_errors": z,
                     "note": "same entries and same first visit; the errors are not independent, so |z| < 1 "
                             "overstates nothing and |z| > 2 would flag a bias"})
    return rows


# ------------------------------------------------------- part E: plain plug, RF off, reactor length, own barrier density
E_BB = 3.0
E_LC = (20.0, 100.0, 300.0, 1000.0)
E_LB = (6.0, 12.0, 20.0)                 # barrier length L_b = L_rf + 8 m (part D's convention; L_rf = L_b - 8)
E_TAUS = (0.01, 0.03, 0.1, 0.3, 1.0, 10.0)
E_HORIZON = 5.0                          # horizon of each pump time: 5 tau (part D: 5 s at tau = 1 s)
E_MIX = {"p": 0.85, "B11": 0.15}         # central-cell fuel by number (the mix behind BARRIER_MIX)
E_TOL = 0.02
E_MAXIT = 8
E_NA = 60000
E_NB = 2000
E_SEED = SEED + 4
E_SENS = ((6.0, 0.1), (12.0, 1.0), (20.0, 10.0))     # (L_b, tau) of the boron-rate sensitivity, fixed before the run
E_SPECIES = ("p", "B11")

# D fuels (T-131): the same plug at the same potentials in units of T as the p-B11 reference (1.13 MV, -0.30 MV at
# 300 keV), central ion density 2e20; nuclear masses
DF_SPECIES = {"D": (1, 2.013553), "He3": (2, 3.014932)}
DF_LC = (100.0, 300.0, 1000.0)
DF_LB = (6.0, 12.0)
DF_PASS_MARK = 2.0                       # s, within L_C <= 300 m (chair, T-131)
DF_SENS_DEPTH = 2.5                      # e phi_p / T of the plug-depth sensitivity (DHe3, L_C 300 m, L_b 6 m)


def dfuel_case(name, mix, T_keV, n_central=2e20, phi_p_over_T=None):
    """A D-fuel case; potentials in the p-B11 reference's ratio to T unless ``phi_p_over_T`` (e phi_p / T) is given."""
    phi_p = PHI_P * T_keV / 300.0 if phi_p_over_T is None else phi_p_over_T * T_keV * 1e3
    return FuelCase(name, dict(DF_SPECIES), dict(mix), T_keV * KEV, n_central, phi_p, PHI_B * T_keV / 300.0,
                    LN_LAMBDA)


def dfuel_cases():
    return {"DHe3": dfuel_case("DHe3", {"D": 0.5, "He3": 0.5}, 70.0),
            "HeCatDD": dfuel_case("HeCatDD", {"D": 0.87, "He3": 0.13}, 50.0),
            "DHe3_plug_depth_2.5": dfuel_case("DHe3_plug_depth_2.5", {"D": 0.5, "He3": 0.5}, 70.0,
                                              phi_p_over_T=DF_SENS_DEPTH)}


def t_pass_mean(sp, B_b, L_b, T=None, nW=4001, ny=1001, case=None):
    """Flux-weighted mean time a passing fuel ion spends in the barrier cell per entry (RF off): ``2 L_b / v_par_b``
    for an ion the plug reflects, ``L_b / v_par_b`` for one that goes over it (``W - mu B_b > q phi_p``).  The entry
    distribution is ``fuel_population``'s: flux Maxwellian in W, ``y = mu B_t / W`` uniform on [0, 1]."""
    c = _case(case)
    T = c.T if T is None else T
    Z, Am = c.zm(sp)
    q, m = Z * E, Am * AMU
    W = np.linspace(0.0, 40.0 * T, nW)[1:]
    y = (np.arange(ny) + 0.5) / ny
    K = W[:, None] * (1.0 - y[None, :] * B_b / B_T) - q * c.phi_b
    v = np.sqrt(2.0 * K / m)
    over = W[:, None] * (1.0 - y[None, :] * B_b / B_T) > q * c.phi_p
    t = np.where(over, 1.0, 2.0) * L_b / v
    pdf = flux_maxwell_pdf(W, T)
    return float(np.trapezoid(pdf * t.mean(axis=1), W) / np.trapezoid(pdf, W))


def f_pass_E(sp, B_b, L_b, T=None, case=None):
    """Density of passing fuel ions of species ``sp`` in the barrier over that species' central-cell density.

    Flux conservation along the flux tube: the loss-cone flux per unit area at B0 into one end is
    ``Gamma_0 / n = nu_entry L_c / 2 = vbar / (4 R)`` (the code's entry rate, R = 5); the tube's area in the barrier
    is ``B0 / B_b`` times that at B0, each entering ion stays ``t_pass`` there, so
    ``f_pass = (vbar / 4R) (B_b / B0) <t_pass> / L_b``  (= 2 (vbar/4)(1/R)(B_b/B0) <1/v_par_b> for reflected ions)."""
    gam = 0.5 * nu_entry(sp, T, L_c=1.0, case=case)
    return gam * (B_b / B0) * t_pass_mean(sp, B_b, L_b, T, case=case) / L_b


def f_scat_of(f_by_sp, case=None):
    """Part D's ``f_b`` (it scales ``scat_coef`` through ``f_b * n_central * barrier_mix``) that carries the
    barrier's ``sum_j n_j Z_j^2`` when species j has density ``f_j`` times its own central density."""
    c = _case(case)
    return sum(c.mix[sp] * c.zm(sp)[0] ** 2 * f for sp, f in f_by_sp.items()) / c.barrier_mix


def f_dens_of(f_by_sp, case=None):
    """Total ion density in the barrier over the central ion density."""
    c = _case(case)
    return sum(c.mix[sp] * f for sp, f in f_by_sp.items())


def f_charge_of(f_by_sp, case=None):
    c = _case(case)
    return sum(c.mix[sp] * c.zm(sp)[0] * f for sp, f in f_by_sp.items())


def sim_pop_E(sp, L_b, f_scat, tau, s=1.0, nA=E_NA, nB=E_NB, seed=E_SEED, B_b=E_BB, t_max=None, sph=True,
              case=None):
    """One population of part D's RF-off fuel model (strip, entries, ``simulate_coll``) at barrier length ``L_b``,
    scattering ``f_scat`` (part D's f_b), one pump time; horizon ``E_HORIZON * tau`` unless given.  ``sph``: pitch kicks
    on the sphere (both perpendicular directions, ``pitch_kick_sphere``); ``False`` is part D's one-dimensional walk, which
    pumps 1.3-1.8 times less at a given density (audit of T-124).  ``case``: the fuel (``None``: p-B11)."""
    l = L_b - LB_EXTRA
    t_max = E_HORIZON * tau if t_max is None else t_max
    t0 = time.time()
    rng = np.random.default_rng(seed)
    pd = fuel_population(sp, B_b, l, 0.0, "sin2", nA, nB, rng,
                         wid_fn=strip_fn_D(sp, B_b, l, 0.0, "sin2", f_scat, s, case=case), case=case)
    ions = _ions_D(sp, pd, B_b, l, "sin2", 0.0, 0.5 * scat_coef(sp, f_scat, s, case=case), sph, case=case)
    o = simulate_coll(ions, rng, taus=(tau,), t_max=t_max, case=case)
    c, rows = fuel_reduce_D(sp, o, np.ones(pd["W"].size, bool), pd, taus=(tau,), case=case)
    r = rows[0]
    return {"species": sp, "L_b": L_b, "f_scat": f_scat, "s": s, "tau_pump_s": tau, "t_max_s": t_max,
            "seed": seed, "n_ions": int(pd["W"].size), "strip_prob_sA": c["strip_prob_sA"],
            "P_trapped": c["P_trapped"], "P_trapped_err": c["P_trapped_err"], "n_trapped": c["n_trapped"],
            "n_trapped_outside_strip": c["n_trapped_outside_strip"],
            "P_pumped": r["P_pumped"], "P_pumped_err": r["P_pumped_err"], "P_pumped_upper95": r["P_pumped_upper95"],
            "P_lost_plug": r["P_lost_plug"], "P_returned": r["P_returned"],
            "P_still_trapped_at_horizon": r["P_still_trapped_at_horizon"],
            "still_trapped_over_pumped": r["still_trapped_over_pumped"],
            "mean_bounces_trapped": r["mean_bounces_trapped"],
            "closure_dev": max(r["closure_per_ion_max_dev"], r["closure_dev"]),
            "iterations": o["iterations"], "max_active": o["diag"]["max_active"],
            "max_rel_dW_rf_off": o["diag"]["max_rel_dW_rf_off"], "run_s": time.time() - t0}


def _sim_pop_E_kw(kw):
    return sim_pop_E(**kw)


def _pool_init():
    from opentrap.runctl import lower_priority
    lower_priority("idle")


def _map(fn, jobs, workers):
    if workers <= 1 or len(jobs) <= 1:
        return [fn(j) for j in jobs]
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=min(workers, len(jobs)), initializer=_pool_init) as ex:
        return list(ex.map(fn, jobs))


def drain_E(sp, P, P_up, L_c, case=None):
    """Drain time (s) of species ``sp`` (central-cell inventory over pump current) and its 95% lower bound."""
    nu = nu_entry(sp, L_c=L_c, case=case)
    return ((1.0 / (nu * P)) if P > 0 else None), ((1.0 / (nu * P_up)) if P_up > 0 else None)


def iterate_E(L_bs=E_LB, taus=E_TAUS, nA=E_NA, nB=E_NB, seed=E_SEED, workers=1, log=print, tol=E_TOL,
              max_it=E_MAXIT, B_b=E_BB, species=None, case=None, units=None):
    """Fixed point of the barrier density for every (L_b, tau): ``f_j = f_pass_j + f_trapped_j`` per species, with
    ``f_trapped_j / f_pass_j = tau P_pumped_j / <t_pass_j>`` (Little's law: the pump current per entry is
    ``P_pumped``, so the trapped ions present per entry-rate are ``tau P_pumped``; passing ones ``<t_pass>``).
    The scattering of the next pass uses ``f_scat_of`` of both species.  Plain iteration from ``f = f_pass``;
    each population keeps its seed through the iterations (common random numbers).  ``case``: the fuel (``None``:
    p-B11); ``species`` defaults to the case's fuel ions in order.  ``units``: run control (``_ECase``) or None."""
    c = _case(case)
    if species is None:
        species = c.order
    tp = {(sp, Lb): t_pass_mean(sp, B_b, Lb, case=case) for sp in species for Lb in L_bs}
    fp = {(sp, Lb): f_pass_E(sp, B_b, Lb, case=case) for sp in species for Lb in L_bs}
    st = {}
    for iL, Lb in enumerate(L_bs):
        for j, tau in enumerate(taus):
            f0 = f_scat_of({sp: fp[(sp, Lb)] for sp in species}, case=case)
            st[(Lb, tau)] = {"iL": iL, "j": j, "f": f0, "hist": [], "converged": False, "res": None}
    for it in range(1, max_it + 1):
        act = [k for k, v in st.items() if not v["converged"]]
        if not act:
            break
        jobs, keys = [], []
        for k in act:
            v = st[k]
            for isp, sp in enumerate(species):
                jobs.append({"sp": sp, "L_b": k[0], "f_scat": v["f"], "tau": k[1], "nA": nA, "nB": nB, "B_b": B_b,
                             "seed": seed + 1000 * v["iL"] + 100 * isp + v["j"], "case": case})
                keys.append((k, sp))
        t0 = time.time()
        if units is None:
            res = _map(_sim_pop_E_kw, jobs, workers)
        else:
            res = units.map("it", jobs, [_it_label(it, k[0], k[1], sp) for k, sp in keys])
        by = {}
        for (k, sp), r in zip(keys, res):
            by.setdefault(k, {})[sp] = r
        for k in act:
            v = st[k]
            Lb, tau = k
            f_tr = {sp: fp[(sp, Lb)] * tau * by[k][sp]["P_pumped"] / tp[(sp, Lb)] for sp in species}
            f_new = f_scat_of({sp: fp[(sp, Lb)] + f_tr[sp] for sp in species}, case=case)
            # statistical error of f_new from the errors of P_pumped (species independent)
            f_err = math.sqrt(sum((c.mix[sp] * c.zm(sp)[0] ** 2 * fp[(sp, Lb)] * tau * by[k][sp]["P_pumped_err"]
                                   / tp[(sp, Lb)]) ** 2 for sp in species)) / c.barrier_mix
            rel = abs(f_new - v["f"]) / v["f"]
            v["hist"].append({"iteration": it, "f_scat_used": v["f"], "f_scat_implied": f_new,
                              "f_scat_implied_err": f_err, "rel_change": rel})
            v["res"] = {"f_scat_used": v["f"], "f_scat_implied": f_new, "f_scat_implied_err": f_err,
                        "f_trapped": f_tr, "pops": by[k], "iterations": it, "rel_change": rel}
            if rel < tol:
                v["converged"] = True
                if units is not None:
                    units.converged(Lb, tau, it, species)
            else:
                v["f"] = f_new
        nconv = sum(v["converged"] for v in st.values())
        log(f"[E] iteration {it}: {len(jobs)} populations in {time.time() - t0:.0f} s; converged {nconv}/{len(st)}; "
            f"max |df|/f of the rest {max([st[k]['hist'][-1]['rel_change'] for k in act if not st[k]['converged']] or [0]):.3f}")
    return st, tp, fp


def case_rows_E(st, tp, fp, L_cs=E_LC, species=None, case=None, B_b=E_BB):
    if species is None:
        species = _case(case).order
    rows = []
    for (Lb, tau), v in st.items():
        r = v["res"]
        fpass = {sp: fp[(sp, Lb)] for sp in species}
        ftr = r["f_trapped"]
        ftot = {sp: fpass[sp] + ftr[sp] for sp in species}
        base = {
            "L_b": Lb, "L_rf_equiv": Lb - LB_EXTRA, "B_b": B_b, "tau_pump_s": tau,
            "converged": v["converged"], "iterations": r["iterations"], "last_rel_change": r["rel_change"],
            "last_change_over_stat_err": abs(r["f_scat_implied"] - r["f_scat_used"]) / r["f_scat_implied_err"]
            if r["f_scat_implied_err"] > 0 else None,
            "f_pass_by_species": fpass, "f_trapped_by_species": ftr,
            "t_pass_mean_s": {sp: tp[(sp, Lb)] for sp in species},
            "f_pass": f_dens_of(fpass, case), "f_trapped": f_dens_of(ftr, case), "f_b": f_dens_of(ftot, case),
            "trapped_over_passing": f_dens_of(ftr, case) / f_dens_of(fpass, case),
            "trapped_over_passing_charge": f_charge_of(ftr, case) / f_charge_of(fpass, case),
            "trapped_over_passing_Z2": f_scat_of(ftr, case) / f_scat_of(fpass, case),
            "trapped_over_passing_by_species": {sp: ftr[sp] / fpass[sp] for sp in species},
            "f_scat_equiv_used": r["f_scat_used"], "f_scat_equiv_implied": r["f_scat_implied"],
            "f_scat_equiv_implied_err": r["f_scat_implied_err"],
            "f_scat_equiv_pass_only": f_scat_of(fpass, case),
            "pops": {sp: {k: x for k, x in r["pops"][sp].items() if k not in ("species", "L_b", "tau_pump_s")}
                     for sp in species},
            "history": v["hist"],
        }
        for Lc in L_cs:
            row = dict(base)
            row["L_C"] = Lc
            dr = {}
            for sp in species:
                p = r["pops"][sp]
                d, dl = drain_E(sp, p["P_pumped"], p["P_pumped_upper95"], Lc, case=case)
                dr[sp] = {"share_pumped_per_entry": p["P_pumped"], "err": p["P_pumped_err"],
                          "nu_entry_per_s": nu_entry(sp, L_c=Lc, case=case), "tau_drain_s": d,
                          "tau_drain_lower95_s": dl}
            row["drain"] = dr
            ds = [dr[sp]["tau_drain_s"] for sp in species if dr[sp]["tau_drain_s"] is not None]
            dls = [dr[sp]["tau_drain_lower95_s"] for sp in species if dr[sp]["tau_drain_lower95_s"] is not None]
            row["min_drain_s"] = min(ds) if ds else None
            row["min_drain_species"] = species[int(np.argmin([dr[sp]["tau_drain_s"] or math.inf for sp in species]))]
            row["min_drain_lower95_s"] = min(dls) if dls else None
            rows.append(row)
    rows.sort(key=lambda x: (x["L_C"], x["L_b"], x["tau_pump_s"]))
    return rows


def fits_E(rows, species=E_SPECIES):
    def get(Lc, Lb, tau):
        for r in rows:
            if (r["L_C"], r["L_b"], r["tau_pump_s"]) == (Lc, Lb, tau):
                return r
    Lcs = sorted({r["L_C"] for r in rows}); Lbs = sorted({r["L_b"] for r in rows})
    taus = sorted({r["tau_pump_s"] for r in rows})

    def val(r, which):
        return r["min_drain_s"] if which == "min" else r["drain"][which]["tau_drain_s"]
    out = {"vs_L_C": [], "vs_L_b": [], "vs_tau": []}
    for which in ("min",) + tuple(species):
        for Lb in Lbs:
            for tau in taus:
                rr = [get(Lc, Lb, tau) for Lc in Lcs]
                out["vs_L_C"].append({"drain": which, "L_b": Lb, "tau_pump_s": tau,
                                      "exponent": _fit_slope(Lcs, [val(r, which) for r in rr])})
        for tau in taus:
            rr = [get(Lcs[0], Lb, tau) for Lb in Lbs]
            out["vs_L_b"].append({"drain": which, "tau_pump_s": tau,
                                  "exponent": _fit_slope(Lbs, [val(r, which) for r in rr]),
                                  "local": [_fit_slope(Lbs[i:i + 2], [val(r, which) for r in rr[i:i + 2]])
                                            for i in range(len(Lbs) - 1)]})
        for Lb in Lbs:
            rr = [get(Lcs[0], Lb, tau) for tau in taus]
            y = [val(r, which) for r in rr]
            out["vs_tau"].append({"drain": which, "L_b": Lb, "exponent": _fit_slope(taus, y),
                                  "local": [_fit_slope(taus[i:i + 2], y[i:i + 2]) for i in range(len(taus) - 1)]})

    def summ(lst, which):
        v = np.array([x["exponent"] for x in lst if x["drain"] == which and x["exponent"] is not None], float)
        return {"median": float(np.median(v)), "min": float(v.min()), "max": float(v.max()), "n": int(v.size)} \
            if v.size else None
    out["summary"] = {k: {w: summ(out[k], w) for w in ("min",) + tuple(species)} for k in ("vs_L_C", "vs_L_b", "vs_tau")}
    return out


def verdict_E(rows, ratio_key="trapped_over_passing", pass_mark=280.0, fail_mark=75.0):
    """``fail_mark=None``: no fail band; a best row under the pass mark is ``BELOW_PASS_MARK``."""
    res = {"ratio_used": ratio_key, "L_C_max_m": 300.0, "pass_mark_s": pass_mark, "fail_mark_s": fail_mark,
           "by_ratio_limit": {}}
    for lim in (0.3, 1.0):
        q = [r for r in rows if r["L_C"] <= 300.0 and r[ratio_key] <= lim and r["min_drain_s"] is not None]
        if not q:
            v, best = "NO_QUALIFYING_CASE", None
        else:
            best = max(q, key=lambda r: r["min_drain_s"])
            if best["min_drain_s"] >= pass_mark:
                v = "PASS"
            elif fail_mark is None:
                v = "BELOW_PASS_MARK"
            elif all(r["min_drain_s"] < fail_mark for r in q):
                v = "FAIL"
            else:
                v = "MIXED"
        res["by_ratio_limit"][f"{lim:g}"] = {
            "verdict": v, "n_qualifying": len(q),
            "n_qualifying_not_converged": sum(not r["converged"] for r in q),
            "best": None if best is None else {k: best[k] for k in ("L_C", "L_b", "tau_pump_s", "min_drain_s",
                                                                   "min_drain_lower95_s", "min_drain_species",
                                                                   ratio_key, "converged")},
            "best_lower95_meets_pass_mark": None if best is None else bool((best["min_drain_lower95_s"] or 0) >= pass_mark),
        }
    return res


def sensitivity_E(st, cases=E_SENS, nA=E_NA, nB=E_NB, seed=E_SEED + 50000, workers=1, sp="B11", case=None,
                  units=None):
    """Boron's (``sp``'s) scattering rate halved (s = 0.5) at the converged barrier of three cases, against s = 1 on
    the same seed; the barrier density is held at its converged value (not re-iterated)."""
    jobs, meta = [], []
    for i, (Lb, tau) in enumerate(cases):
        f = st[(Lb, tau)]["res"]["f_scat_used"]
        for s in (1.0, 0.5):
            jobs.append({"sp": sp, "L_b": Lb, "f_scat": f, "tau": tau, "s": s, "nA": nA, "nB": nB, "seed": seed + i,
                         "case": case})
            meta.append((Lb, tau, s))
    if units is None:
        res = _map(_sim_pop_E_kw, jobs, workers)
    else:
        res = units.map("sens", jobs, [_sens_label(*m) for m in meta])
    out = []
    for i, (Lb, tau) in enumerate(cases):
        r1, r2 = res[2 * i], res[2 * i + 1]
        ratio = r1["P_pumped"] / r2["P_pumped"] if r2["P_pumped"] > 0 else None     # drain(s=0.5) / drain(s=1)
        err = ratio * math.hypot(r1["P_pumped_err"] / r1["P_pumped"], r2["P_pumped_err"] / r2["P_pumped"]) \
            if ratio else None
        out.append({"L_b": Lb, "tau_pump_s": tau, "f_scat_equiv": r1["f_scat"],
                    "P_pumped_s1": r1["P_pumped"], "err_s1": r1["P_pumped_err"],
                    "P_pumped_s0.5": r2["P_pumped"], "err_s0.5": r2["P_pumped_err"],
                    "drain_ratio_s0.5_over_s1": ratio, "drain_ratio_err_uncorrelated": err,
                    "drain_s_L_C_300_s1": drain_E(sp, r1["P_pumped"], r1["P_pumped_upper95"], 300.0, case)[0],
                    "drain_s_L_C_300_s0.5": drain_E(sp, r2["P_pumped"], r2["P_pumped_upper95"], 300.0, case)[0]})
    return out


def run_partE(nA=E_NA, nB=E_NB, workers=1, log=print, L_bs=E_LB, taus=E_TAUS, sens=E_SENS, case=None, L_cs=E_LC,
              sens_sp="B11", pass_mark=280.0, fail_mark=75.0, units=None):
    """Part E for one fuel case (``None``: p-B11, exactly as before the case existed).  ``units``: run control."""
    t0 = time.time()
    st, tp, fp = iterate_E(L_bs=L_bs, taus=taus, nA=nA, nB=nB, workers=workers, log=log, case=case, units=units)
    t_it = time.time() - t0
    rows = case_rows_E(st, tp, fp, L_cs=L_cs, case=case)
    log(f"[E] {sens_sp}-rate sensitivity")
    sens_rows = sensitivity_E(st, cases=[c for c in sens if c in st], nA=nA, nB=nB, workers=workers, sp=sens_sp,
                              case=case, units=units)
    species = _case(case).order
    fits = fits_E(rows, species=species)
    ver = {"primary": verdict_E(rows, "trapped_over_passing", pass_mark, fail_mark),
           "charge_weighted_ratio": verdict_E(rows, "trapped_over_passing_charge", pass_mark, fail_mark)}
    clos = max(max(p["closure_dev"] for p in r["pops"].values()) for r in rows)
    fb = [r["f_b"] for r in rows]
    return {"cases": rows, "fits": fits, ("boron" if sens_sp == "B11" else sens_sp) + "_rate_halved": sens_rows,
            "verdict": ver,
            "summary": {"n_cases": len(rows), "n_fixed_points": len(st),
                        "n_converged": sum(v["converged"] for v in st.values()),
                        "f_b_range": [min(fb), max(fb)], "f_pass_range": [min(r["f_pass"] for r in rows),
                                                                         max(r["f_pass"] for r in rows)],
                        "closure_max_dev": clos,
                        "n_trapped_outside_strip": int(sum(p["n_trapped_outside_strip"]
                                                           for r in rows if r["L_C"] == L_cs[0]
                                                           for p in r["pops"].values()))},
            "run_s": {"iteration": t_it, "total": time.time() - t0}}


def interp_ratio_E(rows, lim, L_C, ratio_key="trapped_over_passing"):
    """T-127's reading at a ratio limit: along the pump times of each barrier length, the fuel drain time linearly
    interpolated in the ratio between the last row at or under ``lim`` and the next row above it; the best barrier
    length.  Returns None where no row is at or under the limit."""
    best = None
    for Lb in sorted({r["L_b"] for r in rows if r["L_C"] == L_C}):
        rr = sorted([r for r in rows if r["L_C"] == L_C and r["L_b"] == Lb], key=lambda r: r["tau_pump_s"])
        val, how = None, None
        for i, r in enumerate(rr):
            if r[ratio_key] <= lim and r["min_drain_s"] is not None:
                val, how = r["min_drain_s"], {"rows": [r["tau_pump_s"]], "ratios": [r[ratio_key]]}
                if i + 1 < len(rr) and rr[i + 1][ratio_key] > lim and rr[i + 1]["min_drain_s"] is not None:
                    r2 = rr[i + 1]
                    x = (lim - r[ratio_key]) / (r2[ratio_key] - r[ratio_key])
                    val = r["min_drain_s"] + x * (r2["min_drain_s"] - r["min_drain_s"])
                    how = {"rows": [r["tau_pump_s"], r2["tau_pump_s"]], "ratios": [r[ratio_key], r2[ratio_key]],
                           "drains_s": [r["min_drain_s"], r2["min_drain_s"]], "x": x}
        if val is not None and (best is None or val > best["drain_s"]):
            best = {"L_C": L_C, "L_b": Lb, "drain_s": val, "interpolation": how}
    return best


# ------------------------------------------------------------------------------------------------ run control (E)
class _Paused(Exception):
    """Pause requested: the populations in flight were saved."""


def _it_label(it, Lb, tau, sp):
    return f"it{it} L_b {Lb:g} m, tau {tau:g} s, {sp}"


def _sens_label(Lb, tau, s):
    return f"L_b {Lb:g} m, tau {tau:g} s, rate x{s:g}"


def _enc(x):
    """Exact JSON form of a result for the checkpoint: numpy scalars and arrays, tuples and dicts with non-string
    keys are tagged so that ``_dec`` gives back the same types and the same bits (floats go through repr)."""
    if isinstance(x, dict):
        if all(type(k) is str and not k.startswith("__") for k in x):
            return {k: _enc(v) for k, v in x.items()}
        return {"__items__": [[_enc(k), _enc(v)] for k, v in x.items()]}
    if isinstance(x, tuple):
        return {"__tuple__": [_enc(v) for v in x]}
    if isinstance(x, list):
        return [_enc(v) for v in x]
    if isinstance(x, np.ndarray):
        return {"__ndarray__": x.dtype.str, "shape": list(x.shape), "v": x.ravel().tolist()}
    if isinstance(x, np.generic):
        return {"__np__": x.dtype.str, "v": x.item()}
    if x is None or type(x) in (bool, int, float, str):
        return x
    raise TypeError(f"cannot checkpoint a {type(x).__name__}")


def _dec(x):
    if isinstance(x, list):
        return [_dec(v) for v in x]
    if isinstance(x, dict):
        if len(x) == 1 and "__items__" in x:
            return {_dec(k): _dec(v) for k, v in x["__items__"]}
        if len(x) == 1 and "__tuple__" in x:
            return tuple(_dec(v) for v in x["__tuple__"])
        if len(x) == 2 and "__np__" in x:
            return np.dtype(x["__np__"]).type(x["v"])
        if len(x) == 3 and "__ndarray__" in x:
            return np.array(x["v"], dtype=np.dtype(x["__ndarray__"])).reshape(x["shape"])
        return {k: _dec(v) for k, v in x.items()}
    return x


def _job_key(tag, job):
    """Checkpoint key of one population: the case and every argument of ``sim_pop_E``, floats exact."""
    def r(v):
        return float.__repr__(float(v)) if isinstance(v, (float, np.floating)) else str(v)
    return tag + "|" + "|".join(f"{k}={r(job[k])}" for k in sorted(job) if k != "case")


class _ERun:
    """Run Console, checkpoint and pause for part E / Edfuel: one unit per population (one ``sim_pop_E`` call).

    ``cases``: list of (tag, species, kw, sens_sp) with ``kw`` as given to ``run_partE``.  Phases per case: the
    barrier iteration (planned for ``E_MAXIT`` iterations; the later iterations of a fixed point are dropped from
    the plan when it converges) and the scattering-rate sensitivity."""

    def __init__(self, args, part, out, title, cases):
        from opentrap.runctl import (CheckpointMismatch, JsonlCheckpoint, PauseRequest, Phase, RunReporter,
                                     set_priority)
        self._Phase, self._set_priority = Phase, set_priority
        self.workers = max(1, int(args.workers))
        self.limit_now = self.workers
        self.prio = "idle"
        out = Path(out).resolve()
        self.out = out
        self.ckpt_path = out.with_suffix(".checkpoint.jsonl")
        self.phases, self.done, self.tags = {}, {}, {}
        for tag, species, kw, sens_sp in cases:
            L_bs, taus, sens = kw.get("L_bs", E_LB), kw.get("taus", E_TAUS), kw.get("sens", E_SENS)
            ph = f"{tag}: barrier iteration"
            self.phases[ph] = [_it_label(it, Lb, tau, sp) for it in range(1, E_MAXIT + 1) for Lb in L_bs
                               for tau in taus for sp in species]
            sc = [(Lb, tau) for Lb, tau in sens if Lb in L_bs and tau in taus]
            ps = f"{tag}: {sens_sp}-rate sensitivity"
            if sc:
                self.phases[ps] = [_sens_label(Lb, tau, s) for Lb, tau in sc for s in (1.0, 0.5)]
            self.tags[tag] = (ph, ps)
        self.done = {p: set() for p in self.phases}
        header = {"script": "check_stage3a_door", "part": part, "smoke": bool(args.smoke),
                  "code": hashlib.sha1(Path(__file__).read_bytes()).hexdigest(),
                  "cases": [[tag, species, kw, sens_sp] for tag, species, kw, sens_sp in cases]}
        try:
            self.ckpt = JsonlCheckpoint(self.ckpt_path, header, fresh=args.fresh)
        except CheckpointMismatch as exc:
            print(f"{exc}\nThe checkpoint is from other settings or other code; re-run with --fresh to start over.",
                  flush=True)
            raise SystemExit(2)
        self.pause = PauseRequest(out.with_suffix(".pause"))
        opt = {"E": "--out-e", "Edfuel": "--out-dfuel"}[part]
        argv = [sys.executable, str(Path(__file__).resolve()), "--part", part, opt, str(out),
                "--workers", str(self.workers)] + (["--smoke"] if args.smoke else [])
        self.reporter = RunReporter(title + (" (smoke)" if args.smoke else ""), kind="generic", resume_argv=argv,
                                    artifacts={"checkpoint": self.ckpt_path, "output": out},
                                    run_key=f"check_stage3a_door:{part}:{out}", workers=self.workers,
                                    workers_max=self.workers, fresh=args.fresh)
        self._plan()
        for rec in self.ckpt.records.values():
            if rec["label"] in self.phases.get(rec["phase"], ()):
                self.done[rec["phase"]].add(rec["label"])
                self.reporter.unit_done(rec["phase"], rec["label"], seconds=rec["s"], already=True, flush=False)
        self.reporter.flush()

    def _plan(self):
        self.reporter.plan([self._Phase(p, keys=list(k), weights=None, weights_quality="none")
                            for p, k in self.phases.items()])
        for p, d in self.done.items():
            for k in d:
                self.reporter.unit_done(p, k, already=True, flush=False)
        self.reporter.flush()

    def case(self, tag):
        return _ECase(self, tag)

    def stop_requested(self):
        ctrl = self.reporter.control()
        if ctrl.priority and ctrl.priority != self.prio:
            self._set_priority(ctrl.priority)
            self.prio = ctrl.priority
        lim = min(self.workers, max(1, ctrl.workers or self.workers))
        if lim != self.limit_now:
            self.limit_now = lim
            self.reporter.set_workers(lim)
        return self.pause.requested() or ctrl.pause

    def _record(self, phase, label, ck, r):
        self.ckpt.append(ck, {"v": _enc(r), "s": float(r["run_s"]), "phase": phase, "label": label})
        self.done[phase].add(label)
        self.reporter.unit_done(phase, label, seconds=float(r["run_s"]))
        return _dec(self.ckpt.get(ck)["v"])

    def compute(self, phase, items, out):
        """``items``: (index, job, label, key) still to run; results into ``out[index]``.  On a pause request no
        new population starts; the ones in flight finish and are saved, then ``_Paused``."""
        if self.workers <= 1 or len(items) <= 1:
            for i, job, label, ck in items:
                if self.stop_requested():
                    raise _Paused(f"Paused before {phase}: {label}")
                self.reporter.unit_started(phase, label)
                self.reporter.set_activity(f"{phase}: {label}")
                out[i] = self._record(phase, label, ck, _sim_pop_E_kw(job))
            return
        from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
        pending, running, paused = list(items), {}, False
        with ProcessPoolExecutor(max_workers=min(self.workers, len(items)), initializer=_pool_init) as ex:
            while pending or running:
                if not paused and self.stop_requested():
                    paused = True
                while pending and not paused and len(running) < self.limit_now:
                    i, job, label, ck = pending.pop(0)
                    self.reporter.unit_started(phase, label)
                    running[ex.submit(_sim_pop_E_kw, job)] = (i, label, ck)
                self.reporter.set_activity(f"{phase}: {len(running)} population(s) running")
                if not running:
                    break
                fin, _ = wait(list(running), timeout=2.0, return_when=FIRST_COMPLETED)
                for f in fin:
                    i, label, ck = running.pop(f)
                    out[i] = self._record(phase, label, ck, f.result())
        if paused:
            raise _Paused(f"Paused in {phase}")

    def drop(self, phase, labels):
        labels = set(labels) - self.done[phase]
        if labels & set(self.phases[phase]):
            self.phases[phase] = [k for k in self.phases[phase] if k not in labels]
            self._plan()

    def close(self, state, message=""):
        self.reporter.close(state=state, message=message)

    def finish(self, message):
        self.ckpt_path.unlink(missing_ok=True)
        self.reporter.close(state="finished", message=message)


class _ECase:
    """One fuel case's view of an ``_ERun``: what ``iterate_E`` and ``sensitivity_E`` call instead of ``_map``."""

    def __init__(self, run, tag):
        self.run, self.tag = run, tag
        self.ph = dict(zip(("it", "sens"), run.tags[tag]))

    def map(self, kind, jobs, labels):
        phase = self.ph[kind]
        out, todo = [None] * len(jobs), []
        for i, (job, label) in enumerate(zip(jobs, labels)):
            ck = _job_key(self.tag, job)
            if ck in self.run.ckpt:
                out[i] = _dec(self.run.ckpt.get(ck)["v"])
            else:
                todo.append((i, job, label, ck))
        self.run.compute(phase, todo, out)
        return out

    def converged(self, Lb, tau, it, species):
        self.run.drop(self.ph["it"], [_it_label(j, Lb, tau, sp) for j in range(it + 1, E_MAXIT + 1)
                                      for sp in species])


def _e_kw(smoke):
    """Part E (p-B11) settings; the smoke test's small grid."""
    return dict(nA=3000, nB=300, L_bs=(12.0,), taus=(0.03, 1.0), sens=((12.0, 1.0),)) if smoke else {}


def _dfuel_kw(name, smoke):
    """Part Edfuel settings of one case; the smoke test's small grid."""
    if name.startswith("DHe3_plug_depth"):
        kw = dict(L_bs=(6.0,), L_cs=(300.0,), sens=())
    else:
        kw = dict(L_bs=DF_LB, L_cs=DF_LC, sens=E_SENS)
    if smoke:
        kw.update(nA=3000, nB=300, L_bs=(6.0,), taus=(0.03, 1.0), sens=((6.0, 0.03),) if kw["sens"] else ())
    return kw


def run_E_dfuel(args, prio, t_start, log):
    """Part E for the D fuels (T-131) into ``--out-dfuel``; the p-B11 file is not touched."""
    t0 = time.time()
    cases = dfuel_cases()
    smoke = args.smoke
    kws = {name: _dfuel_kw(name, smoke) for name in cases}
    out = Path(args.out_dfuel)
    run = _ERun(args, "Edfuel", out, "Stage 3A' pumped plug, D fuels (part Edfuel)",
                [(name, case.order, kws[name], "He3") for name, case in cases.items()])
    try:
        data = _run_E_dfuel(args, prio, log, t0, cases, kws, run)
    except _Paused as stop:
        run.close("paused", str(stop))
        raise
    except BaseException as exc:
        run.close("failed", f"{type(exc).__name__}: {exc}")
        raise
    run.finish(f"Saved {out.name}")
    return data


def _run_E_dfuel(args, prio, log, t0, cases, kws, run):
    smoke = args.smoke
    log(f"[Edfuel] start, {args.workers} worker(s), cases {list(cases)}")
    out_cases = {}
    for name, case in cases.items():
        tc = time.time()
        kw = kws[name]
        res = run_partE(workers=args.workers, log=log, case=case, sens_sp="He3", pass_mark=DF_PASS_MARK,
                        fail_mark=None, units=run.case(name), **kw)
        rows = res["cases"]
        Lcs = sorted({r["L_C"] for r in rows})
        res["interpolated_at_ratio"] = {f"{lim:g}": {f"{Lc:g}": interp_ratio_E(rows, lim, Lc) for Lc in Lcs}
                                        for lim in (0.3, 1.0)}
        res["case"] = case.meta()
        res["grid"] = {"L_C_m": list(kw.get("L_cs")), "L_b_m": list(kw.get("L_bs")),
                       "taus_s": list(kw.get("taus", E_TAUS)), "sensitivity_cases": [list(c) for c in kw["sens"]],
                       "nA_strip": kw.get("nA", E_NA), "nB_rest": kw.get("nB", E_NB)}
        res["run_time_s"] = time.time() - tc
        for k, v in res["verdict"]["primary"]["by_ratio_limit"].items():
            log(f"[Edfuel] {name}: trapped/passing <= {k}: {v['verdict']} (best {v['best']})")
        out_cases[name] = res
    data = {"fuel_cases": out_cases,
            "verdict": {k: v["verdict"] for k, v in out_cases.items()},
            "metadata": {
                "script": "scripts/check_stage3a_door.py --part Edfuel", "status": "PRELIMINARY",
                "date": time.strftime("%Y-%m-%d"), "lab_record": "T-131",
                "question": "How long does the audited pumped plug (part E: plain thermal barrier, RF off, barrier "
                            "density self-consistent, pitch kicks on the sphere) hold D-fuel ions?",
                "cases": {k: c.meta() for k, c in cases.items()},
                "constants": {"B0": B0, "B_t": B_T, "B_b": E_BB, "L_b": "L_rf + 8 m (RF off: only L_b enters)",
                              "horizon": f"{E_HORIZON:g} tau", "seed": E_SEED, "tol": E_TOL,
                              "max_iterations": E_MAXIT, "potentials": "phi_p, phi_b in the p-B11 reference's ratio "
                              "to T (1.13 MV and -0.30 MV at 300 keV) unless the case says otherwise",
                              "pass_mark_s": DF_PASS_MARK, "fail_mark_s": None,
                              "sensitivity": "He3's scattering rate halved at the converged barrier (E_SENS rows "
                                             "present in the grid; L_b 20 m is not in it)",
                              "interpolated_at_ratio": "T-127's reading: drain linear in the ratio between the "
                                                       "bracketing pump times, best barrier length"},
                "workers": args.workers, "priority": prio, "smoke": smoke, "run_time_s": time.time() - t0}}
    out = Path(args.out_dfuel)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(".tmp")
    tmp.write_text(json.dumps(clean(data), indent=1, allow_nan=False))
    tmp.replace(out)
    log(f"wrote {out}")
    return data


def run_E(args, prio, t_start, log):
    """Part E into its own file (``--out-e``)."""
    t0 = time.time()
    kw = _e_kw(args.smoke)
    out = Path(args.out_e)
    run = _ERun(args, "E", out, "Stage 3A' pumped plug at reactor length, p-B11 (part E)",
                [("pB11", _case(None).order, kw, "B11")])
    try:
        _run_E(args, prio, log, t0, kw, run)
    except _Paused as stop:
        run.close("paused", str(stop))
        raise
    except BaseException as exc:
        run.close("failed", f"{type(exc).__name__}: {exc}")
        raise
    run.finish(f"Saved {out.name}")


def _run_E(args, prio, log, t0, kw, run):
    log(f"[E] start, {args.workers} worker(s)")
    res = run_partE(workers=args.workers, log=log, units=run.case("pB11"), **kw)
    for k, v in res["verdict"]["primary"]["by_ratio_limit"].items():
        log(f"[E] trapped/passing <= {k}: {v['verdict']} (best {v['best']})")
    nA = kw.get("nA", E_NA); nB = kw.get("nB", E_NB)
    data = {"partE": res, "verdict": res["verdict"], "metadata": {
        "script": "scripts/check_stage3a_door.py --part E", "status": "PRELIMINARY", "date": "2026-12-08",
        "question": "Plain thermal-barrier plug, RF off, at reactor length, barrier density consistent with the "
                    "ions that enter it: how fast does the barrier pump drain the fuel?",
        "parameters": {"B_b": E_BB, "L_C_m": list(E_LC), "L_b_m": list(kw.get("L_bs", E_LB)),
                       "L_rf_equiv": "L_b - 8 m (RF off: only L_b enters)",
                       "taus_s": list(kw.get("taus", E_TAUS)), "horizon": f"{E_HORIZON:g} tau",
                       "central_mix": E_MIX, "T_fuel_keV": 300.0, "lnLambda": LN_LAMBDA, "n_central_m3": N_CENTRAL,
                       "nA_strip": nA, "nB_rest": nB, "seed": E_SEED, "tol": E_TOL, "max_iterations": E_MAXIT,
                       "f_pass": "(vbar/4R)(B_b/B0)<t_pass>/L_b, <t_pass> flux-weighted 2 L_b/v_par_b "
                                 "(L_b/v_par_b over the plug); per species over its own central density",
                       "f_trapped_over_f_pass": "tau P_pumped / <t_pass> (Little's law)",
                       "f_b": "sum_j x_j f_j (density); f_scat_equiv = sum_j x_j Z_j^2 f_j / BARRIER_MIX "
                              "is what part D's scat_coef takes",
                       "drain": "1 / (nu_entry(L_C) P_pumped); 95% lower bound with P + 2 err",
                       "pitch_operator": "sphere (both perpendicular directions)",
                       "sensitivity_cases": [list(c) for c in kw.get("sens", E_SENS)]},
        "priority": prio, "workers": args.workers, "smoke": args.smoke, "run_time_s": time.time() - t0}}
    out = Path(args.out_e)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(".tmp")
    tmp.write_text(json.dumps(clean(data), indent=1, allow_nan=False))
    tmp.replace(out)
    log(f"wrote {out}")


# ------------------------------------------------------------------------------------------------ output
def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return clean(o.tolist())
    if isinstance(o, (np.bool_, bool)):
        return bool(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (float, np.floating)):
        f = float(o)
        return f if math.isfinite(f) else None
    return o


def run_D(args, prio, t_start, log):
    """Part D into its own file (``--out-d``); ``findings/stage3a_door.json`` is not touched."""
    t0 = time.time()
    log("[D] start")
    kw = dict(nA=1500, nB=200, smoke=True) if args.smoke else {}
    res = run_partD(log=log, **kw)
    acc = res["acceptance"]
    log(f"[D] D1 {acc['D1']['pass']} D2 {acc['D2']['pass']} D3 {acc['D3']['pass']} D4 {acc['D4']} D5 {acc['D5']}")
    data = {"partD": res, "metadata": {
        "script": "scripts/check_stage3a_door.py --part D", "status": "PRELIMINARY", "date": time.strftime("%Y-%m-%d"),
        "question": "Coulomb pitch scattering in the barrier cell: how fast does the blind pump drain the fuel?",
        "parameters": {"lnLambda": LN_LAMBDA, "n_central_m3": N_CENTRAL, "barrier_ion_mix": "85% p, 15% B11",
                       "sum_nZ2_over_n": BARRIER_MIX, "nu_pitch": "0.5 nu_perp",
                       "sigma2": "nu_pitch L_b / v_par_b (v_par_b at the start of the pass)",
                       "configs": [list(c) for c in D_CONFIGS], "f_b_s": [list(x) for x in D_SCAT],
                       "taus_ms": [t * 1e3 for t in D_TAUS], "horizon_s": D_TMAX, "seed": D_SEED,
                       "strip_n_sigma": D_NSIG, "strip_safety": 1.2, "macro_k_sigma": D_MACRO_K,
                       "macro_min_bounces": D_MACRO_MIN, "split_d0_sigma": D_SPLIT_D0,
                       "phi_b_V": PHI_B, "phi_p_V": PHI_P, "B_t": B_T, "L_b": "L_rf + 8 m", "T_fuel_keV": 300.0},
        "priority": prio, "smoke": args.smoke, "run_time_s": time.time() - t0}}
    out = Path(args.out_d)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(".tmp")
    tmp.write_text(json.dumps(clean(data), indent=1, allow_nan=False))
    tmp.replace(out)
    log(f"wrote {out}")


def main(argv: list[str] | None = None) -> int:
    from opentrap.runctl import lower_priority

    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--part", nargs="+", default=["A", "B", "C"])
    ap.add_argument("--out", default=str(REPO / "findings" / "stage3a_door.json"))
    ap.add_argument("--out-d", default=str(REPO / "findings" / "stage3a_door_collisions.json"))
    ap.add_argument("--out-e", default=str(REPO / "findings" / "stage3a_plug_reactor_length.json"))
    ap.add_argument("--out-dfuel", default=str(REPO / "findings" / "stage3a_plug_dfuel.json"))
    ap.add_argument("--workers", type=int, default=1, help="worker processes for part E (idle priority)")
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--fresh", action="store_true", help="parts E, Edfuel: discard the checkpoint and start over")
    args = ap.parse_args(argv)
    prio = lower_priority("idle")
    t_start = time.time()

    def log(s):
        print(f"[{time.time() - t_start:7.1f} s] {s}", flush=True)

    out_path = Path(args.out)
    data: dict[str, Any] = {}
    smoke = args.smoke
    if "A" in args.part:
        log("[A] acceptance")
        acc = acceptance_A(fast=smoke)
        for k in ("A1", "A2", "A3", "A4", "A5"):
            log(f"[A] {k}: {json.dumps(clean({kk: vv for kk, vv in acc[k].items() if kk.startswith('pass') or 'rel' in kk}))}")
        log("[A] table")
        rows = [] if smoke else table_A()
        if rows:
            fo = np.array([r["dK1_keV"] for r in rows]); lw = np.array([r["law_keV"] for r in rows])
            big = fo > 1e-3
            log(f"[A] table vs law (dK1 > 1e-3 keV): max |rel dev| {np.max(np.abs(fo[big] / lw[big] - 1)):.4f}")
        data["partA"] = {"acceptance": acc, "table": rows, "E0": 5e4,
                         "law_vs_full_orbit_max_rel_dev_dK1_gt_1e-3keV":
                             float(np.max(np.abs(fo[big] / lw[big] - 1))) if rows else None}
    if "B" in args.part:
        log("[B] start")
        kw = dict(n_he=40, nA=300, nB=100, nA_tol=200, smoke=True) if smoke else {}
        data["partB"] = run_partB(log=log, **kw)
        log(f"[B] closure {data['partB']['closure']}; marks hold together in {len(data['partB']['marks_hold_together'])} cases")
    if "C" in args.part:
        log("[C] start")
        kw = dict(n_ions=16, n_bounce=4, n_ctrl=4, n_real=50, n_boot=50) if smoke else {}
        data["partC"] = run_partC(log=log, **kw)
        pc = data["partC"]
        log(f"[C] wave off {pc['wave_off']}")
        for sp, v in pc["wave_on"].items():
            log(f"[C] {sp}: mean slope ratio {v['ratio_slope_mean']:.3f} +- {v['ratio_slope_mean_err']:.3f}, "
                f"var slope ratio {v['ratio_slope_var']:.3f} +- {v['ratio_slope_var_err']:.3f}")
    if "D" in args.part:
        run_D(args, prio, t_start, log)
    try:
        if "E" in args.part:
            run_E(args, prio, t_start, log)
        if "Edfuel" in args.part:
            run_E_dfuel(args, prio, t_start, log)
    except _Paused as stop:
        log(f"PAUSED: {stop}. Finished populations are in the checkpoint; re-run the same command to continue.")
        paused = True
    else:
        paused = False
    abc = [p for p in args.part if p in ("A", "B", "C")]
    if not abc:
        return 3 if paused else 0
    # merge into what is on disk now (parts run in separate invocations add up in one file)
    if out_path.exists():
        try:
            old = json.loads(out_path.read_text())
        except (OSError, ValueError):
            old = {}
        old.update({k: v for k, v in data.items()})
        data = old
    meta = data.get("metadata", {})
    meta.update({
        "script": "scripts/check_stage3a_door.py", "status": "PRELIMINARY", "date": time.strftime("%Y-%m-%d"),
        "parameters": {"B0": B0, "B_t": B_T, "phi_b_V": PHI_B, "phi_p_V": PHI_P, "k_par": K_PAR,
                       "omega_over_Omega_alpha": W_RATIO, "gauss_sigma": "L_rf/4.7096, truncated +-6 sigma",
                       "L_b": "L_rf + 8 m", "L_c": L_C, "T_fuel_keV": 300.0, "t_max_ms": T_MAX * 1e3,
                       "taus_ms": [t * 1e3 for t in TAUS], "doppler_factor_in_law": DOPPLER, "seed": SEED,
                       "species": {k: {"Z": v[0], "A_u": v[1]} for k, v in SP.items()}},
        "priority": prio, "smoke": smoke,
    })
    meta.setdefault("run_time_s", {})
    meta["run_time_s"]["+".join(abc)] = time.time() - t_start
    data["metadata"] = meta
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_path.with_suffix(".tmp")
    tmp.write_text(json.dumps(clean(data), indent=1, allow_nan=False))
    tmp.replace(out_path)
    log(f"wrote {out_path}")
    return 3 if paused else 0


if __name__ == "__main__":
    sys.exit(main())
