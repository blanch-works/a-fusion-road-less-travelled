"""A compressional wave launched from the wall at an even alpha harmonic: does it get in, who absorbs it (work plan 2c; Fable).

The receiver proposed in Council 9 (ledger R51) is a wave at ``omega = n Omega_alpha`` on the axis, ``n = 4, 6, 8``,
launched from the wall with ``k_par c / omega = 0.12-0.30``.  Because ``Omega_alpha = 0.50345 Omega_p`` the wave is
0.69% above the proton harmonic ``m = n / 2`` on the axis, and the field of a column at ``beta = 0.22`` rises by 10.5%
from the axis to the edge (``B = B_0 sqrt(1 + beta u)``, ``u = r^2 / a^2``, pressure falling as ``1 - u``), so the
local ``omega / Omega_p`` falls from ``1.0069 m`` on the axis to ``0.91 m`` at the edge.

Method.  The frequency is real and fixed by the antenna.  At each radius the local plasma (protons, boron-11 and
electrons as Maxwellians, ``n ~ 1 - u``, flat temperatures) gives the wave matrix ``M(omega, k_perp, k_par)`` of
``opentrap.disp_em``.  A propagating wave is a real root in ``k_perp`` of the Hermitian part,
``lambda(omega, k_perp) = e^+ M_H e = 0``; where there is none the wave does not propagate.  First-order perturbation
with the anti-Hermitian part gives the absorption of each species along the path,

    kappa_s = 2 Im(e^+ Q_s e) / |d lambda / d k_perp|        (per metre; negative: the species feeds the wave),

and the damping in time ``Im omega = - sum_s Im(e^+ Q_s e) / (d lambda / d omega)``.  Against the complex root of
the full matrix the first order is within 5% at ``N_par = 0.12`` (``|Im omega| / Omega_p`` of 2 to 3e-4), a third
too large at ``N_par = 0.16`` (1 to 2e-3) and not usable at ``N_par = 0.30``, where the wave sits inside the
absorption line: ``weak_damping`` in the output says which (``kappa < 0.05 k_perp``).

What the script reports for each harmonic, ``k_par`` and field:
* the branches across the column: the compressional branch followed inward from the wall until it ends (it merges
  with a short-wavelength branch, a fold: the wave turns back on that branch), the branch of the core followed
  outward from the axis until it ends, and the band between them where the two roots are a complex pair;
* the e-foldings of amplitude across that band, ``int Im k_perp dr`` (the determinant of the Hermitian part is an
  entire function of ``k_perp^2`` and is continued off the real axis by a Chebyshev fit), with the textbook
  tunnelling factor of the second harmonic beside it, ``2 eta = (pi/2)(omega_pi/c) beta_i L_B``;
* the absorption of each species along the way in, along the way back out and across the core;
* on the axis: the absorption length by protons, the energies of the absorbing protons, and the alpha term with two
  populations of ``scripts/check_stage3a_plugged_drive.py`` (plugged cell with the helium pumped blindly in
  0.27 s; open loss cone, which a working cold end would restore);
* for contrast the odd harmonics 5 and 7, for which no proton harmonic lies in the column.

Why the band is there.  With the leading finite-gyroradius term of the proton harmonic ``m = 2`` the left-hand
element of the cold tensor becomes ``L + 2 delta``, ``delta = a N_perp^2``, ``a = (beta_p/4) omega/(2 Omega_p - omega)``,
and the fast wave obeys ``a x^2 + (S' - 2 R' a) x - R' L' = 0`` in ``x = N_perp^2`` (primes: minus ``N_par^2``).
On the side where ``omega < 2 Omega_p`` (the high-field side, which in a diamagnetic column is the wall side) the
two roots are complex for ``a_- < a < a_+``, ``a_+- = [D +- sqrt(-R'L')] / (2 R')``: the fast wave from the wall
merges with the Bernstein branch at ``a_-`` and does not propagate again before ``a_+``, just outside the layer.
``analytic_fold`` gives the two ends; the kernel is checked against it at low temperature in the tests.

The absorbing protons.  At the harmonic ``m`` a Maxwellian absorbs at the parallel speed
``v_par = (omega - m Omega_p) / k_par`` with the perpendicular weight
``x^3 |E_+ J_{m-1}(k_perp rho x) + E_- J_{m+1}(k_perp rho x)|^2 exp(-x^2)``, ``x = v_perp / v_t``, ``E_+`` the
component that rotates with the ions.  The weight is checked against the kernel's own proton absorption.

Usage:  python scripts/check_stage3a_compressional_wave.py            (about ten minutes at idle priority)
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.special import jv, kve

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

from opentrap.disp_em import ElectromagneticDispersion  # noqa: E402
from opentrap.disp_es import DispersionSpecies  # noqa: E402
from opentrap.runctl import lower_priority  # noqa: E402
from opentrap.scan import build_pb11_reactor_entries  # noqa: E402
from opentrap.species import C_LIGHT  # noqa: E402

N_P, N_B = 8.5e19, 1.5e19
T_P_EV = 300e3
A_M = 0.6
BETA_AT_10T = 0.22
ALPHA_FRACTION = 0.0122          # of the fuel ions, for quasineutrality only (the roots are found without alphas)
HARMONICS = (4, 6, 8)
N_PAR = (0.12, 0.16, 0.20, 0.30)
E_CHARGE = 1.602176634e-19
M_P_C2_MEV = 938.27208816
K_SCAN = np.linspace(0.02, 5.0, 499)          # k_perp rho_p (axis value of rho_p) searched for real roots
X_GRID = np.linspace(0.0, 7.0, 1401)


def beta_axis(B0: float) -> float:
    return BETA_AT_10T * (10.0 / B0) ** 2


def field_factor(u, beta: float):
    """``B(u) / B_0`` for a pressure falling as ``1 - u``."""
    return np.sqrt(1.0 + beta * np.asarray(u, dtype=float))


def local_plasma(B: float, dens: float = 1.0, T_eV: float = T_P_EV):
    """Maxwellian protons, boron-11 and electrons at field ``B`` and ``dens`` times the axis density."""
    e = build_pb11_reactor_entries(n_i_total=(N_P + N_B) * dens, nB_over_np=N_B / N_P, n_alpha_over_ni=ALPHA_FRACTION,
                                   T_p_eV=T_eV, B0=B, alpha_model="gaussian_ring")
    return ElectromagneticDispersion(e[:-1], B, electron_landau_mode="cutoff_c"), e


def gyro(B0: float = 10.0, T_eV: float = T_P_EV) -> dict:
    _, e = local_plasma(B0, T_eV=T_eV)
    p, a = e[0].species, e[-1].species
    return {"Om_p": p.omega_c(B0), "Om_alpha": a.omega_c(B0), "rho_p": np.sqrt(2.0) * p.rho_t(B0), "m_p": p.mass}


def cold_kperp(entries, B: float, w: float, k_par: float) -> float:
    """Cold fast wave: ``N_perp^2 = (R - N_par^2)(L - N_par^2) / (S - N_par^2)``."""
    S, D = 1.0, 0.0
    for d in entries[:-1]:
        sp = d.species
        wp2 = sp.density * sp.charge ** 2 / (8.8541878128e-12 * sp.mass)
        Om = sp.charge * B / sp.mass
        S -= wp2 / (w * w - Om * Om)
        D += Om * wp2 / (w * (w * w - Om * Om))
    n2 = (k_par * C_LIGHT / w) ** 2
    N2 = (S + D - n2) * (S - D - n2) / (S - n2)
    return (w / C_LIGHT) * np.sqrt(N2) if N2 > 0 else float("nan")


def cold_rls(entries, B: float, w: float):
    """Cold ``R, L, S, D`` of the species in ``entries[:-1]`` at field ``B``."""
    S, D = 1.0, 0.0
    for d in entries[:-1]:
        sp = d.species
        wp2 = sp.density * sp.charge ** 2 / (8.8541878128e-12 * sp.mass)
        Om = sp.charge * B / sp.mass
        S -= wp2 / (w * w - Om * Om)
        D += Om * wp2 / (w * (w * w - Om * Om))
    return S + D, S - D, S, D


def analytic_fold(entries, B: float, w: float, k_par: float) -> tuple[float, float]:
    """``(a_-, a_+)`` of the second proton harmonic: no real root for ``a = (beta_p/4) omega/(2 Omega_p - omega)`` between."""
    R, L, S, D = cold_rls(entries, B, w)
    n2 = (k_par * C_LIGHT / w) ** 2
    Rp, Lp = R - n2, L - n2
    root = np.sqrt(-Rp * Lp)
    return float((D - root) / (2.0 * Rp)), float((D + root) / (2.0 * Rp))


def _herm(em, w: float, k: float, k_par: float):
    M, Q = em.wave_matrix(complex(w, 0.0), k, k_par)
    return 0.5 * (M + M.conj().T), Q


def det_h(em, w: float, k: float, k_par: float) -> float:
    return float(np.prod(np.linalg.eigvalsh(_herm(em, w, k, k_par)[0])))


def real_roots(em, w: float, k_par: float, ks: np.ndarray) -> list[float]:
    """All real roots in ``k_perp`` of the determinant of the Hermitian part on the grid ``ks`` (1/m), refined."""
    d = np.array([det_h(em, w, k, k_par) for k in ks])
    out = []
    for i in range(len(ks) - 1):
        if not (np.isfinite(d[i]) and np.isfinite(d[i + 1])) or d[i] * d[i + 1] >= 0:
            continue
        a, b, fa = ks[i], ks[i + 1], d[i]
        for _ in range(50):
            m = 0.5 * (a + b)
            fm = det_h(em, w, m, k_par)
            if fa * fm <= 0:
                b = m
            else:
                a, fa = m, fm
        k = 0.5 * (a + b)
        ev = np.linalg.eigvalsh(_herm(em, w, k, k_par)[0])
        if np.min(np.abs(ev)) < 1e-7 * np.max(np.abs(ev)):                 # a root, not a pole
            out.append(k)
    return out


def wave_at(em, w: float, k: float, k_par: float) -> dict:
    """Polarisation, absorption of each species and the two derivatives of ``lambda`` at a real root."""
    MH, Q = _herm(em, w, k, k_par)
    ev, vec = np.linalg.eigh(MH)
    e = vec[:, int(np.argmin(np.abs(ev)))]

    def lam(ww, kk):
        return float(np.vdot(e, _herm(em, ww, kk, k_par)[0] @ e).real)

    dk, dw = 1e-4 * k, 1e-5 * w
    dl_dk = (lam(w, k + dk) - lam(w, k - dk)) / (2 * dk)
    dl_dw = (lam(w + dw, k) - lam(w - dw, k)) / (2 * dw)
    im_q = {name: float(np.vdot(e, Qs @ e).imag) for name, Qs in Q.items()}
    return {"e": e, "im_q": im_q, "dl_dk": dl_dk, "dl_dw": dl_dw,
            "kappa": {s: 2.0 * v / abs(dl_dk) for s, v in im_q.items()},
            "im_w": -sum(im_q.values()) / dl_dw, "group_velocity": -dl_dk / dl_dw,
            "E_plus": complex((e[0] + 1j * e[1]) / np.sqrt(2.0)), "E_minus": complex((e[0] - 1j * e[1]) / np.sqrt(2.0))}


def proton_weight(x: np.ndarray, lam_t: float, m: int, E_plus: complex, E_minus: complex) -> np.ndarray:
    """Absorption at harmonic ``m`` per unit ``x = v_perp / v_t`` (not normalised)."""
    th = E_plus * jv(m - 1, lam_t * x) + E_minus * jv(m + 1, lam_t * x)
    return x ** 3 * np.abs(th) ** 2 * np.exp(-x * x)


def absorbing_protons(lam_t: float, m: int, E_plus: complex, E_minus: complex, K_par_MeV: float) -> dict:
    wt = proton_weight(X_GRID, lam_t, m, E_plus, E_minus)
    cum = np.cumsum(wt) / wt.sum()
    K = T_P_EV / 1e6 * X_GRID ** 2 + K_par_MeV
    return {"K_perp_mean_MeV": float(np.sum(wt * X_GRID ** 2) / wt.sum()) * T_P_EV / 1e6, "K_par_MeV": K_par_MeV,
            "share_above_0p5MeV": float(1.0 - np.interp(0.5, K, cum)) if K_par_MeV < 0.5 else 1.0,
            "share_above_1MeV": float(1.0 - np.interp(1.0, K, cum)) if K_par_MeV < 1.0 else 1.0}


def relativistic_protons(lam_t: float, m: int, E_plus: complex, E_minus: complex, Y: float, n_par: float, *,
                         T_eV: float = T_P_EV, cold: float = 1.0, n_phi: int = 40001) -> dict:
    """The proton absorption at harmonic ``m`` with the relativistic mass in the resonance, over the one without it.

    Momenta in units of ``m_p c``.  A proton resonates where ``G = gamma - N p_par - Y = 0``, ``Y = m Omega_p / omega``,
    ``N = k_par c / omega``.  For ``N < 1`` that is the ellipse ``(1 - N^2)(p_par - p_c)^2 + p_perp^2 = A^2`` with
    ``p_c = Y N / (1 - N^2)`` and ``A^2 = Y^2 / (1 - N^2) - 1``: no proton with ``p_perp > A`` resonates (Astra,
    Council 10), and none at all if ``A^2 < 0``.  For an isotropic distribution the terms in ``k_par`` of the
    gradient cancel and the weight of ``proton_weight``, ``p_perp^3 |theta|^2 f``, is integrated along the curve,
    ``int dl / (gamma |grad G|)``, with a relativistic Maxwellian (one ``1 / gamma`` each from the gyrofrequency and
    from ``v_perp = p_perp / gamma``, one ``gamma`` from the resonance written in ``G``); the same weight along the
    line ``p_par = (1 - Y) / N`` with a Maxwellian is the kernel's term.  The wave (``k_perp``, polarisation) is the
    kernel's in both: the Hermitian part is not corrected, the proton harmonic being 7% or more away wherever the
    wave was followed across the column.

    ``cold``: temperature divided by ``cold^2`` and the detuning ``1 - Y`` by ``cold`` at fixed ``N``; the resonant
    speed in thermal units is unchanged and the ratio tends to 1 (the test of the limit).
    """
    tau = T_eV / (M_P_C2_MEV * 1e6) / cold ** 2
    Y = 1.0 - (1.0 - Y) / cold
    N = n_par
    pt = np.sqrt(2.0 * tau)

    def theta2(pp):
        return np.abs(E_plus * jv(m - 1, lam_t * pp / pt) + E_minus * jv(m + 1, lam_t * pp / pt)) ** 2

    pp = X_GRID * pt
    p0 = (1.0 - Y) / N
    w_nr = pp ** 3 * theta2(pp) * np.exp(-(pp ** 2 + p0 ** 2) / (2.0 * tau)) / (2.0 * np.pi * tau) ** 1.5 / N
    nr = float(np.trapezoid(w_nr, pp))
    A2 = Y * Y / (1.0 - N * N) - 1.0
    out = {"K_perp_max_MeV": 0.5 * max(A2, 0.0) * M_P_C2_MEV, "K_par_nonrelativistic_MeV": 0.5 * p0 ** 2 * M_P_C2_MEV}
    if A2 <= 0.0:
        return {**out, "ratio": 0.0, "K_perp_mean_MeV": None, "K_mean_MeV": None, "K_min_MeV": None}
    A = np.sqrt(A2)
    phi = np.linspace(0.0, np.pi, n_phi)
    p_perp = A * np.sin(phi)
    p_par = Y * N / (1.0 - N * N) + A * np.cos(phi) / np.sqrt(1.0 - N * N)
    gam = Y + N * p_par
    assert np.allclose(gam ** 2, 1.0 + p_perp ** 2 + p_par ** 2, rtol=0.0, atol=1e-12)
    dl = A * np.sqrt(np.cos(phi) ** 2 + np.sin(phi) ** 2 / (1.0 - N * N))
    grad = np.sqrt((p_perp / gam) ** 2 + (p_par / gam - N) ** 2)
    f = np.exp(-(gam - 1.0) / tau) / (4.0 * np.pi * tau * kve(2, 1.0 / tau))
    w_r = p_perp ** 3 * theta2(p_perp) * f * dl / (gam * grad)
    rel = float(np.trapezoid(w_r, phi))
    mean = (lambda q: float(np.trapezoid(w_r * q, phi) / rel)) if rel > 0.0 else (lambda q: None)
    return {**out, "ratio": rel / nr, "K_perp_mean_MeV": mean(0.5 * p_perp ** 2 * M_P_C2_MEV),
            "K_mean_MeV": mean((gam - 1.0) * M_P_C2_MEV), "K_min_MeV": float((gam.min() - 1.0) * M_P_C2_MEV)}


def complex_pair(em, w: float, k_par: float, k_ref: float, *, span: float = 1.9, deg: int = 10, n_pts: int = 48):
    """The root of the Hermitian determinant nearest ``k_ref`` continued off the real axis.

    The determinant is an entire function of ``k_perp^2``; a Chebyshev fit on ``0 < k_perp < span k_ref`` continues
    it.  Returns ``(Re k, |Im k|)`` of the root nearest ``k_ref`` (zero imaginary part where the roots are real).
    Checked against the real roots on both sides of the band (``tests/test_compressional_wave.py``).
    """
    x1 = (span * k_ref) ** 2
    t = np.cos(np.pi * (np.arange(n_pts) + 0.5) / n_pts)
    x = 0.5 * x1 * (1.0 + t) + 1e-6 * x1
    d = np.array([det_h(em, w, np.sqrt(xx), k_par) for xx in x])
    c = np.polynomial.chebyshev.chebfit(t, d / np.max(np.abs(d)), deg)
    xr = 0.5 * x1 * (1.0 + np.polynomial.chebyshev.chebroots(c))
    kr = np.sqrt(xr.astype(complex))
    kr = kr[(kr.real > 0.3 * k_ref) & (kr.real < 1.6 * k_ref)]
    if kr.size == 0:
        return float("nan"), float("nan")
    k = kr[np.argmin(np.abs(kr - k_ref))]
    return float(k.real), float(abs(k.imag))


def _follow(roots, order, k_start, skip=None):
    """Continue one branch through the list of roots; ``skip[i]`` is a root of radius ``i`` that is not to be taken."""
    path, k_prev = {}, k_start
    for i in order:
        rr = roots[i] if skip is None or i not in skip else roots[i][np.abs(roots[i] - skip[i]) > 1e-9]
        if len(rr) == 0:
            break
        k = rr[np.argmin(np.abs(rr - k_prev))]
        if abs(k - k_prev) > 0.25 * k_prev + 0.02:
            break
        path[i], k_prev = float(k), float(k)
    return path


def _leg(path: dict, u, b, B0, w, k_par, T_eV, rho_p) -> dict:
    """Absorption of each species along one branch: ``tau_s = int kappa_s dr`` between the ends of the branch."""
    idx = sorted(path)
    r = A_M * np.sqrt(u[idx])
    kap, vg = {"p": [], "B11": [], "e": []}, []
    for i in idx:
        em, _ = local_plasma(B0 * b[i], 1.0 - u[i], T_eV)
        wv = wave_at(em, w, path[i] / rho_p, k_par)
        for s in kap:
            kap[s].append(wv["kappa"][s])
        vg.append(wv["group_velocity"])
    tau = {s: float(np.trapezoid(v, r)) if len(idx) > 1 else 0.0 for s, v in kap.items()}
    return {"u": [float(x) for x in u[idx]], "k_perp_rho_p": [path[i] for i in idx], "kappa_per_m": kap, "tau": tau,
            "group_velocity_sign": float(np.sign(np.median(vg)))}


def column_map(n: int, n_par: float, B0: float = 10.0, *, n_u: int = 97, u_max: float = 0.96, T_eV: float = T_P_EV,
               detune: float = 0.0) -> dict:
    """Real roots at every radius; the branch from the wall, the branch of the core and the band between them.

    The wall branch is the root that starts within 15% of the cold fast wave at the outermost radius where there is
    one, followed inward until it ends.  Where it ends it has merged with a second root (a fold: the wave turns back
    on the second branch, which is followed outward again as the return branch).  The core branch is the root on the
    axis followed outward.  Between the two ends the pair of roots is complex and the wave decays as
    ``exp(-int Im k dr)``.
    """
    g = gyro(B0, T_eV)
    beta = beta_axis(B0) * T_eV / T_P_EV
    w = n * g["Om_alpha"] * (1.0 + detune)
    k_par = n_par * w / C_LIGHT
    u = np.linspace(0.0, u_max, n_u)
    b = field_factor(u, beta)
    r = A_M * np.sqrt(u)
    roots, cold = [], []
    for i in range(n_u):
        em, ent = local_plasma(B0 * b[i], 1.0 - u[i], T_eV)
        roots.append(np.array(real_roots(em, w, k_par, K_SCAN / g["rho_p"])) * g["rho_p"])
        cold.append(cold_kperp(ent, B0 * b[i], w, k_par) * g["rho_p"])
    m = n // 2
    u_layer = ((w / (m * g["Om_p"])) ** 2 - 1.0) / beta
    out = {"n": n, "n_par": n_par, "B0": B0, "beta": beta, "T_eV": T_eV, "omega_over_Omp_axis": w / g["Om_p"],
           "omega_over_Omp_edge": float(w / (g["Om_p"] * field_factor(1.0, beta))),
           "proton_harmonic": m, "layer_u": float(u_layer), "layer_r_m": float(A_M * np.sqrt(max(u_layer, 0.0))),
           "k_perp_rho_p_cold_axis": float(cold[0]), "wall_branch_reaches_the_axis": False,
           "roots": [[float(x) for x in rr] for rr in roots], "u": [float(x) for x in u], "cold": [float(x) for x in cold]}
    outside = (u > u_layer) if 0.0 < u_layer < u_max else np.ones(n_u, dtype=bool)
    i_start = next((i for i in range(n_u - 1, -1, -1) if outside[i] and len(roots[i]) and np.isfinite(cold[i])
                    and np.min(np.abs(roots[i] - cold[i])) < 0.15 * cold[i]), None)
    outer = _follow(roots, range(i_start, -1, -1), cold[i_start]) if i_start is not None else {}
    inner = _follow(roots, range(n_u), roots[0][0]) if len(roots[0]) else {}
    if inner:
        i_core = max(inner)
        out["k_perp_rho_p_axis"] = inner[0]
        out["core_branch_reaches_u"], out["core_branch_reaches_r_m"] = float(u[i_core]), float(r[i_core])
        out["core_branch_omega_over_Omp_there"] = float(w / (g["Om_p"] * b[i_core]))
        out["core_leg"] = _leg(inner, u, b, B0, w, k_par, T_eV, g["rho_p"])
    if not outer:
        return out
    i_turn = min(outer)
    out["wall_branch_starts_u"] = float(u[i_start])
    out["wall_branch_reaches_u"], out["wall_branch_reaches_r_m"] = float(u[i_turn]), float(r[i_turn])
    out["wall_branch_omega_over_Omp_there"] = float(w / (g["Om_p"] * b[i_turn]))
    out["wall_branch_k_perp_rho_p_there"] = outer[i_turn]
    out["wall_branch_reaches_the_axis"] = i_turn == 0
    out["wall_leg"] = _leg(outer, u, b, B0, w, k_par, T_eV, g["rho_p"])
    if i_turn == 0:
        return out
    others = roots[i_turn][np.abs(roots[i_turn] - outer[i_turn]) > 1e-9]
    if len(others) and np.min(np.abs(others - outer[i_turn])) < 0.5 * outer[i_turn]:
        back = _follow(roots, range(i_turn, n_u), others[np.argmin(np.abs(others - outer[i_turn]))], skip=outer)
        if back:
            out["return_branch_reaches_u"] = float(u[max(back)])
            out["return_leg"] = _leg(back, u, b, B0, w, k_par, T_eV, g["rho_p"])
    i_core = max(inner) if inner else -1
    if i_turn > i_core + 1:
        im, re_ = [], []
        for i in range(i_core + 1, i_turn):
            em, _ = local_plasma(B0 * b[i], 1.0 - u[i], T_eV)
            kr, ki = complex_pair(em, w, k_par, outer[i_turn] / g["rho_p"])
            re_.append(kr * g["rho_p"])
            im.append(ki * g["rho_p"])
        rr = r[i_core + 1:i_turn]
        ok = np.isfinite(im)
        ef = float(np.trapezoid(np.array(im)[ok] / g["rho_p"], rr[ok])) if ok.sum() > 1 else float("nan")
        # the band proper: where the pair is complex (between the layer and the band a pair of real roots returns)
        dark = ok & (np.array(im) > 5e-3)
        j_lo, j_hi = (int(np.flatnonzero(dark)[0]), int(np.flatnonzero(dark)[-1])) if dark.any() else (0, len(im) - 1)
        out["band_without_a_long_wave_m"] = [float(rr[j_lo]), float(rr[j_hi])]
        out["band_width_m"] = float(rr[j_hi] - rr[j_lo])
        out["band_omega_over_Omp"] = [float(w / (g["Om_p"] * b[i_core + 1 + j_lo])), float(w / (g["Om_p"] * b[i_core + 1 + j_hi]))]
        out["band_u"] = [float(x) for x in u[i_core + 1:i_turn]]
        out["band_re_k_rho_p"], out["band_im_k_rho_p"] = [float(x) for x in re_], [float(x) for x in im]
        out["band_radii_fitted"] = [int(ok.sum()), int(len(im))]
        out["band_efoldings_of_amplitude"] = ef
        out["band_power_transmission"] = float(np.exp(-2.0 * ef)) if np.isfinite(ef) else None
        # the textbook tunnelling factor for the second harmonic (Swanson; Stix 1992 ch. 13): 2 eta = (pi/2)(omega_pi/c) beta_i L_B
        j = i_core + 1 + (j_lo + j_hi) // 2
        wpi_c = np.sqrt(N_P * (1.0 - u[j]) * E_CHARGE ** 2 / (8.8541878128e-12 * g["m_p"])) / C_LIGHT
        beta_p = 2.0 * 4e-7 * np.pi * N_P * (1.0 - u[j]) * T_eV * E_CHARGE / (B0 * b[j]) ** 2
        L_B = b[j] ** 2 * A_M ** 2 / (beta * r[j])
        out["second_harmonic_tunnelling_2eta_textbook"] = float(0.5 * np.pi * wpi_c * beta_p * L_B) if m == 2 else None
    return out


def core(n: int, n_par: float, B0: float = 10.0, alpha_pops: dict | None = None, detune: float = 0.0) -> dict:
    """On the axis: the wave, its absorption by protons, who those protons are, and the alpha term."""
    g = gyro(B0)
    w = n * g["Om_alpha"] * (1.0 + detune)
    k_par = n_par * w / C_LIGHT
    em, ent = local_plasma(B0)
    rr = real_roots(em, w, k_par, K_SCAN / g["rho_p"])
    if not rr:
        return {"n": n, "n_par": n_par, "B0": B0, "root": False}
    k = rr[0]
    wv = wave_at(em, w, k, k_par)
    m = n // 2
    v_res = (w - m * g["Om_p"]) / k_par
    prot = absorbing_protons(k * g["rho_p"], m, wv["E_plus"], wv["E_minus"], 0.5 * g["m_p"] * v_res ** 2 / E_CHARGE / 1e6)
    rel = relativistic_protons(k * g["rho_p"], m, wv["E_plus"], wv["E_minus"], m * g["Om_p"] / w, n_par)
    kap_rel = wv["kappa"]["p"] * rel["ratio"] + sum(v for s_, v in wv["kappa"].items() if s_ != "p")
    out = {"n": n, "n_par": n_par, "B0": B0, "root": True, "k_perp_rho_p": k * g["rho_p"], "E_plus2": abs(wv["E_plus"]) ** 2,
           "kappa_per_m": wv["kappa"], "absorption_length_m": 1.0 / sum(wv["kappa"].values()),
           "protons_relativistic": rel, "absorption_length_relativistic_m": (1.0 / kap_rel) if kap_rel > 0.0 else None,
           "kappa_over_k_perp": sum(wv["kappa"].values()) / k, "weak_damping": bool(sum(wv["kappa"].values()) < 0.05 * k),
           "im_omega_over_Omp": wv["im_w"] / g["Om_p"], "group_velocity_m_s": wv["group_velocity"], "protons": prot}
    for label, (grid, frac) in (alpha_pops or {}).items():
        ent_a = build_pb11_reactor_entries(n_i_total=N_P + N_B, nB_over_np=N_B / N_P, n_alpha_over_ni=frac, B0=B0,
                                           alpha_model="gaussian_ring")
        emf = ElectromagneticDispersion(ent_a[:-1] + [DispersionSpecies(ent_a[-1].species, dist=grid)], B0,
                                        electron_landau_mode="cutoff_c")
        Qa = emf.species_Q_tensors(complex(w, 1e-4 * g["Om_p"]), k, k_par)["alpha"]
        ka = 2.0 * float(np.vdot(wv["e"], Qa @ wv["e"]).imag) / abs(wv["dl_dk"])
        out[f"alpha_{label}"] = {"fraction_of_fuel_ions": frac, "kappa_per_m": ka, "over_protons": ka / wv["kappa"]["p"],
                                 "over_protons_relativistic": (ka / (wv["kappa"]["p"] * rel["ratio"])) if rel["ratio"] > 0.0 else None}
    return out


def alpha_populations() -> dict:
    spec = importlib.util.spec_from_file_location("plugged_drive", REPO / "scripts" / "check_stage3a_plugged_drive.py")
    pd = importlib.util.module_from_spec(spec)
    sys.modules["plugged_drive"] = pd
    spec.loader.exec_module(pd)
    out = {}
    for label, (phi, tau, inner) in {"plugged_0p27s": (1.13, 0.27, "closed"), "open_cone": (0.0, None, "absorbing")}.items():
        sol = pd.plugged_falpha(phi, tau_ash_s=tau, inner=inner)
        out[label] = (pd.to_grid(sol), pd.S_ALPHA * sol["tau_res_s"] / (pd.N_P + pd.N_B))
    return out


def _line(mp: dict) -> str:
    f = lambda key, fmt="{:.3f}": fmt.format(mp[key]) if mp.get(key) is not None else "none"  # noqa: E731
    tau = lambda leg: " ".join(f"{s} {mp[leg]['tau'][s]:+.2f}" for s in ("p", "B11", "e")) if leg in mp else "none"  # noqa: E731
    return (f"B0 {mp['B0']:4.1f} T n {mp['n']} N_par {mp['n_par']:.2f}: omega/Om_p {mp['omega_over_Omp_axis']:.3f} (axis) to {mp['omega_over_Omp_edge']:.3f} (edge);"
            f" layer r {mp['layer_r_m']:.3f} m; wall branch ends r {f('wall_branch_reaches_r_m')} m at omega/Om_p {f('wall_branch_omega_over_Omp_there')}"
            f" (k rho_p {f('wall_branch_k_perp_rho_p_there')}); core branch out to r {f('core_branch_reaches_r_m')} m;"
            f" band r {' to '.join(f'{x:.3f}' for x in mp.get('band_without_a_long_wave_m', []))} m ({f('band_width_m')} m),"
            f" e-foldings {f('band_efoldings_of_amplitude', '{:.1f}')}, power through {f('band_power_transmission', '{:.1e}')}"
            f" (textbook 2 eta {f('second_harmonic_tunnelling_2eta_textbook', '{:.1f}')});"
            f" absorbed on the way in [{tau('wall_leg')}], on the way back out [{tau('return_leg')}], in the core [{tau('core_leg')}]")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", type=Path, default=REPO / "findings" / "stage3a_compressional_wave.json")
    ap.add_argument("--no-alphas", action="store_true")
    ap.add_argument("--core-only", action="store_true", help="keep the column maps of the existing file; compute the axis again")
    args = ap.parse_args()
    lower_priority("idle")
    t0 = time.perf_counter()
    pops = None if args.no_alphas else alpha_populations()
    maps, cores = [], []
    if args.core_only:
        maps = json.loads(args.out.read_text(encoding="utf-8"))["column"]
    print("-- the column: where the wave from the wall ends, where the wave of the core ends")
    for B0 in (() if args.core_only else (10.0, 7.0)):
        for n in HARMONICS:
            for npar in (0.16, 0.30):
                mp = column_map(n, npar, B0)
                maps.append(mp)
                print(_line(mp) + f"  [{time.perf_counter() - t0:.0f} s]", flush=True)
    print("-- for contrast, odd alpha harmonics: no proton harmonic anywhere in the column")
    for n in (() if args.core_only else (5, 7)):
        mp = column_map(n, 0.16, 10.0)
        mp["label"] = "odd harmonic, contrast"
        maps.append(mp)
        print(_line(mp) + f"  [{time.perf_counter() - t0:.0f} s]", flush=True)
    print("-- the core (on the axis): absorption by protons, the absorbing protons, the alpha term")
    for B0 in (10.0, 7.0):
        for n in HARMONICS:
            for npar in N_PAR:
                c = core(n, npar, B0, pops if npar in (0.16, 0.30) else None)
                cores.append(c)
                if not c["root"]:
                    print(f"B0 {B0:4.1f} T n {n} N_par {npar:.2f}: no root on the axis")
                    continue
                a = "".join(f"  alphas {lab}: {c['alpha_' + lab]['over_protons']:+.3f} of the protons" for lab in ("open_cone", "plugged_0p27s") if "alpha_" + lab in c)
                print(f"B0 {B0:4.1f} T n {n} N_par {npar:.2f}: k rho_p {c['k_perp_rho_p']:.3f}  E+^2 {c['E_plus2']:.3f}  absorption length {100 * c['absorption_length_m']:.1f} cm"
                      f"{'' if c['weak_damping'] else ' (inside the line: first order not valid)'}"
                      f"  protons: K_perp {c['protons']['K_perp_mean_MeV']:.2f} MeV, K_par {c['protons']['K_par_MeV']:.2f} MeV, above 0.5 MeV {100 * c['protons']['share_above_0p5MeV']:.0f}%{a}"
                      f"  relativistic: x {c['protons_relativistic']['ratio']:.3g}, K_perp below {c['protons_relativistic']['K_perp_max_MeV']:.2f} MeV"
                      f"  [{time.perf_counter() - t0:.0f} s]", flush=True)
    out = {"metadata": {"script": "scripts/check_stage3a_compressional_wave.py", "column_radius_m": A_M, "beta_at_10T": BETA_AT_10T,
                        "profile": "n ~ 1 - u, flat temperatures, B = B0 sqrt(1 + beta u)", "runtime_s": time.perf_counter() - t0,
                        "status": "PRELIMINARY: local real roots of the Hermitian part; weak-damping absorption; no full-wave solution"},
           "column": maps, "core": cores}
    args.out.write_text(json.dumps(out, indent=1), encoding="utf-8", newline="\n")
    print(f"Saved {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
