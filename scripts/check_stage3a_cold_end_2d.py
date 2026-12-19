"""The cold end of the alpha channel in two dimensions (work plan 2b, lab record T-110; Fable).

Checks 24 and 27 put the cold end as a specification in one dimension: speed only, as if pitch scattering were
fast, with a sink that takes helium below an energy.  Here the alphas live in ``(K_perp, K_par)`` at the midplane
of a square well with mirrors of ratio ``R``, pitch scattering has its true rate, and the sink is the loss cone
(opened for helium by a door behind the throat, taken as ideal: what enters the cone leaves at once).

Per alpha born, by Monte Carlo:

* births: the project's spectrum, isotropic;
* collisions with protons, boron and electrons: the Rosenbluth-Landau operator of the project (Mesa Dame Eq. 7,
  ``opentrap.falpha_semi.rosenbluth_eq7_coeffs``) as a Langevin step in speed and in pitch.  With
  ``df/dt = (1/x^2) d/dx [A f + D df/dx] + nu d/dmu [(1 - mu^2) df/dmu]`` the density in ``x`` obeys
  ``dx = a dt + sqrt(2 b dt) xi``, ``b = D/x^2``, ``a = -A/x^2 + 2D/x^3 + db/dx``, and
  ``dmu = -2 nu mu dt + sqrt(2 nu (1 - mu^2) dt) xi``;
* waves: a cyclotron resonance at the field ``B_res = r B_0`` moves an alpha along ``dW = B_res d(mu_m)``, in
  midplane energies ``dK_perp = delta``, ``dK_par = (r - 1) delta``, so that ``K_res = K_par - (r - 1) K_perp``
  (the parallel energy at the resonance) is kept.  Only alphas that reach the zone take part (``K_res > 0``).  A
  zone is a diffusion along that path in ``y = sqrt(K_perp)`` with the phase-space weight of the square well,
  ``rho(y) ~ y / sqrt(K_par)``:  ``dy = [D (1/y - (r - 1) y / K_par) + dD/dy] dt + sqrt(2 D dt) xi``, so that a
  flat distribution stays flat.  ``D = (y_b - y_a)^2 / (2 tau_w)`` inside a band of ``K_perp``, zero outside
  (reflecting edges); optionally with the profile of a harmonic ``n`` (``D ~ K_perp^(n-1)`` below ``K_ref``) and
  with the weight ``1/sqrt(K_res)`` of the time spent at the resonance.  ``r = 1`` is a zone at the midplane.
  The limit of a zone where the alpha turns (``K_res = 0``) keeps the pitch: a diffusion in speed at fixed pitch,
  ``dx = (2 D_x / x) dt + sqrt(2 D_x dt) xi``, the operator of check 24;
* exit: the vacuum loss cone ``K_par > (R - 1) K_perp``; along a zone's path the cone is met at
  ``K_perp = K_res / (R - r)`` and the alpha leaves with ``W = R K_res / (R - r)``.

Ledger per alpha: birth = to the waves + to the plasma by collisions (by partner) + leaves with the helium.

Stepping.  Every alpha takes the same kind of step for its collisions, set by the collision rates and by its
distance to the cone and capped at 2% of the shortest spread time; the wave kicks are taken in as many smaller
steps as the alpha needs inside that step.  A first version gave each alpha one step, short inside a wave band and
long outside it: collisions then carry alphas across the edge of a band with two different step lengths, which
piles up density on the long-step side (by the square root of the ratio of the steps) and overstates the leak out
of the band (helium held 0.157 s against 0.176 s in the benchmark against check 24).

Benchmarks (``tests/test_cold_end_2d.py``): without collisions the midplane zone gives the waves
``(2/3) sqrt(1 - 1/R)`` = 0.596 of the birth energy, the helium 0.298 and the births inside the cone 0.106; one
zone at ``2 B_0`` gives 0.0974; collisions alone reproduce the grid kernel of
``scripts/check_stage3a_plugged_drive.py``; constant pitch with a pump below an energy reproduces check 24.

The parabolic well (Council 10, lab record T-125).  The square well is one end of the range; the field stated for the
reference is ``B = B_0 (1 + z^2 / L^2)`` up to the throat.  With ``well="parabolic"``:

* births are uniform in volume along the field line (``dz / B``) and isotropic where they happen; 21.6% then lie in
  the cone of ratio 5, against 10.6% at the midplane;
* the bounce time is ``2 pi L / (v q)``, ``q = sqrt(K_perp / W)`` at the midplane, so phase space is flat in ``q``
  for trapped alphas and the weight along a zone's path is flat in ``y``;
* pitch scattering is bounce averaged.  With ``lambda = q^2`` the local operator is
  ``(4 nu xi / b) d/d lambda [lambda xi df/d lambda]``, ``xi^2 = 1 - lambda b``, ``b = B / B_0``, and its average is
  ``(1/T) d/d lambda [4 nu lambda I df/d lambda]`` with ``T = oint dz / xi`` and ``I = oint dz xi / b``.  For trapped
  alphas ``T = 2 pi L / q`` and ``I = 2 pi L (1 - q)``: ``d/dq [nu q (1 - q) df/dq]``.  Alphas inside the cone that
  the plug sends back cross the whole cell: ``T = (4 L / q) asin(s_T / s_t)``,
  ``I = 4 L [atan(s_T / (q sqrt(s_t^2 - s_T^2))) - q asin(s_T / s_t)]``, ``s_T = sqrt(R - 1)``,
  ``s_t = sqrt(1 - q^2) / q`` (``Well``);
* drag and energy diffusion keep the midplane pitch at every point of the orbit and are unchanged.

The door (``door=(W_door, W_plug, b_plug)``): an alpha inside the cone leaves only if its energy is below ``W_door``
(the door opens for cold helium) or if it clears the plug, ``W - b_plug K_perp > W_plug``; otherwise the plug sends
it back and it stays in the cell as a passing particle (Opus, Council 10: the births in the cone are not a floor).

Usage:  python scripts/check_stage3a_cold_end_2d.py            (about an hour at idle priority)
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

from opentrap import falpha_semi as fs  # noqa: E402
from opentrap.dist import pb11_birth_spectrum  # noqa: E402
from opentrap.runctl import lower_priority  # noqa: E402
from opentrap.species import make_species  # noqa: E402

N_P, N_B = 8.5e19, 1.5e19
T_REF_MEV = 2.9                                              # K = T_REF_MEV x^2
S_ALPHA = 3.0 * 0.86e6 / (8.68e6 * 1.602176634e-19)          # alphas born per m^3 and second
R_MIRROR = 5.0
X_MIN, X_MAX = 0.02, 1.45                                    # the range of the grid kernel
PARTNERS = ("p", "B11", "e")


def partners():
    n_a = 0.02 * (N_P + N_B)
    sp_a = make_species("alpha", n_a, T_eV=0.0, mass_mode="real", role="energetic")
    bgs = {"p": fs.BackgroundCollisionalSpecies(make_species("p", N_P, T_eV=300e3, mass_mode="real"), 25.15),
           "B11": fs.BackgroundCollisionalSpecies(make_species("B11", N_B, T_eV=300e3, mass_mode="real"), 24.53),
           "e": fs.BackgroundCollisionalSpecies(make_species("e", N_P + 5 * N_B + 2 * n_a, T_eV=150e3, mass_mode="real"), 23.45)}
    return sp_a, bgs


class Collisions:
    """Langevin coefficients of the project's operator, tabulated in ``x``."""

    def __init__(self, n: int = 6000):
        sp_a, bgs = partners()
        self.x = np.linspace(0.25 * X_MIN, 1.2 * X_MAX, n)
        x = self.x
        self.a_p, self.b_p = {}, {}
        self.nu = np.zeros(n)
        for name in PARTNERS:
            A, D, nu = fs.rosenbluth_eq7_coeffs(x, sp_a, T_REF_MEV * 1e6, [bgs[name]])
            b = D / x ** 2
            self.a_p[name] = -A / x ** 2 + 2.0 * D / x ** 3 + np.gradient(b, x)
            self.b_p[name] = b
            self.nu += nu
        self.a = sum(self.a_p.values())
        self.b = sum(self.b_p.values())
        # energy the alpha gains from each partner per second (MeV/s): T_ref d<x^2>/dt
        self.gain = {name: T_REF_MEV * (2.0 * x * self.a_p[name] + 2.0 * self.b_p[name]) for name in PARTNERS}

    def at(self, x: np.ndarray):
        f = lambda tab: np.interp(x, self.x, tab)  # noqa: E731
        return f(self.a), f(self.b), f(self.nu), {name: f(self.gain[name]) for name in PARTNERS}


@dataclass(frozen=True)
class Zone:
    """Waves resonant at ``B_res = r B_0`` (``r = 1``: the midplane); ``r = None``: constant pitch.

    ``band_MeV``: in ``K_perp`` at the resonance, ``r K_perp(midplane)`` (in total energy for constant pitch).  ``tau_w_s``: the time to
    spread a particle across the band.  ``harmonic``: ``(n, K_ref_MeV)`` puts ``D ~ K_perp^(n-1)`` below ``K_ref`` (at the resonance).
    ``weighted``: ``D ~ sqrt((1 + 0.05) / (K_res + 0.05))`` (MeV), the time spent at the resonance.
    ``k_par_below_MeV``: the zone acts on alphas with ``K_res`` below this only (a resonance narrow in ``v_par``).
    """
    r: float | None
    band_MeV: tuple[float, float]
    tau_w_s: float
    harmonic: tuple[int, float] | None = None
    weighted: bool = False
    k_par_below_MeV: float | None = None


class Well:
    """Bounce average of a parabolic well of mirror ratio ``R`` in ``q = sqrt(K_perp / W)`` (see the module text).

    ``Dq``: the diffusion coefficient in ``q`` over ``nu``, ``I / T``.  ``lnw``: the log of the phase-space weight per
    unit ``q``, ``w = 2 q T`` (constant for trapped alphas).  ``drift`` is ``dDq/dq + Dq dlnw/dq`` over ``nu``.
    """

    def __init__(self, R: float = R_MIRROR, n: int = 40001):
        self.R, self.q_c = R, 1.0 / np.sqrt(R)
        q = np.linspace(1e-4, 1.0, n)
        sT = np.sqrt(R - 1.0)
        st = np.sqrt(np.maximum(1.0 - q * q, 0.0)) / q
        trapped = st <= sT
        ang = np.where(trapped, 0.5 * np.pi, np.arcsin(np.minimum(sT / np.maximum(st, 1e-300), 1.0)))
        at = np.where(trapped, 0.5 * np.pi, np.arctan2(sT, q * np.sqrt(np.maximum(st * st - sT * sT, 0.0))))
        self.q = q
        self.Dq = q * (at - q * ang) / ang
        self.lnw = np.log(2.0 * ang)
        self.dlnw = np.gradient(self.lnw, q)
        # (1/w) d(w Dq)/dq: w Dq = 2 q (at - q ang) is smooth across the edge of the cone, its two factors are not
        self.drift = np.gradient(2.0 * q * (at - q * ang), q) / (2.0 * ang)

    def at(self, q: np.ndarray):
        f = lambda tab: np.interp(q, self.q, tab)  # noqa: E731
        return f(self.Dq), f(self.drift), f(self.dlnw)

    def step(self, q, nu, dt, rng):
        """One Langevin step of the bounce-averaged pitch scattering."""
        Dq, drift, _ = self.at(q)
        qn = q + nu * drift * dt + np.sqrt(2.0 * nu * Dq * dt) * rng.standard_normal(q.size)
        qn = np.abs(qn)
        return np.where(qn > 1.0, 2.0 - qn, qn)

    def dt_max(self, q, nu):
        Dq, drift, _ = self.at(q)
        d = np.maximum(np.abs(q - self.q_c), 0.004)
        return np.minimum((0.4 * d) ** 2 / (2.0 * nu * Dq + 1e-30), 0.3 * d / (nu * np.abs(drift) + 1e-30))


def birth_sample_parabolic(n: int, rng, R: float = R_MIRROR):
    """Births uniform in volume along a field line of ``B_0 (1 + s^2)``, isotropic where they happen.

    Returns the energy and the midplane ``(K_perp, K_par)``; ``K_par > (R - 1) K_perp`` is the cone.
    """
    E, xi = birth_sample(n, rng)
    s = np.tan(rng.random(n) * np.arctan(np.sqrt(R - 1.0)))                         # density ~ ds / (1 + s^2)
    Kp = E * (1.0 - xi ** 2) / (1.0 + s * s)
    return E, Kp, E - Kp


def birth_sample(n: int, rng) -> tuple[np.ndarray, np.ndarray]:
    """Energies (MeV) from the project's spectrum and pitches uniform in ``[0, 1]`` (the distribution is even)."""
    E = np.linspace(T_REF_MEV * X_MIN ** 2, T_REF_MEV * X_MAX ** 2, 20001)
    cdf = np.cumsum(pb11_birth_spectrum(E, kind="flat_secondary"))
    cdf = (cdf - cdf[0]) / (cdf[-1] - cdf[0])
    return np.interp(rng.random(n), cdf, E), rng.random(n)


def _zone_step(z: Zone, Kp, Kl, dt, rng, R, cone: bool, well: Well | None = None, door=None):
    """One step of a zone.  Returns the new ``(K_perp, K_par)`` and the mask of alphas that met the cone on its path.

    ``well``: the parabolic well (the weight along the path is then ``w(q)``: flat for trapped alphas); ``None`` is
    the square well.  ``door``: only alphas that meet the cone below ``door[0]`` leave there.
    """
    out = np.zeros(Kp.size, dtype=bool)
    if z.r is None:                                          # constant pitch: diffusion in speed
        W = Kp + Kl
        x = np.sqrt(W / T_REF_MEV)
        xa, xb = np.sqrt(np.array(z.band_MeV) / T_REF_MEV)
        act = (x > xa) & (x < xb)
        D = (xb - xa) ** 2 / (2.0 * z.tau_w_s)
        xn = x + 2.0 * D / x * dt + np.sqrt(2.0 * D * dt) * rng.standard_normal(x.size)
        xn = np.where(xn > xb, 2.0 * xb - xn, xn)
        xn = np.where(xn < xa, 2.0 * xa - xn, xn)
        s = np.where(act, (xn / x) ** 2, 1.0)
        return Kp * s, Kl * s, out
    r = z.r
    ya, yb = _band_y(z)
    y = np.sqrt(Kp)
    Kres = Kl - (r - 1.0) * Kp
    act = (Kres > 0.0) & (y > ya) & (y < yb)
    if z.k_par_below_MeV is not None:
        act &= Kres < z.k_par_below_MeV
    D, dD = _zone_D(z, y, Kres)
    if well is None:
        drift = D * (1.0 / y - (r - 1.0) * y / np.maximum(Kl, 1e-12)) + dD
    else:                                                    # d ln w / dy along the path, dq/dy = K_res / W^1.5
        W = np.maximum(Kp + Kl, 1e-12)
        drift = D * well.at(np.sqrt(np.minimum(Kp / W, 1.0)))[2] * np.maximum(Kres, 0.0) / W ** 1.5 + dD
    yn = y + drift * dt + np.sqrt(2.0 * D * dt) * rng.standard_normal(y.size)
    if cone and r < R:
        y_exit = np.sqrt(np.maximum(Kres, 0.0) / (R - r))
        out = act & (y_exit >= ya) & (y > y_exit) & (yn <= y_exit)
        if door is not None:                                 # the plug sends back what meets the cone above the door
            out &= R * Kres / (R - r) < door[0]
        yn = np.where(out, y_exit, yn)
    yn = np.where(yn > yb, 2.0 * yb - yn, yn)
    yn = np.where(~out & (yn < ya), 2.0 * ya - yn, yn)
    yn = np.abs(yn)
    Kp_n = np.where(act, yn ** 2, Kp)
    return Kp_n, np.where(act, Kres + (r - 1.0) * Kp_n, Kl), out


def _band_y(z: Zone):
    """The edges of a zone's band in ``y = sqrt(K_perp)`` at the midplane.

    The band is given in perpendicular energy at the resonance, ``r K_perp``: the upper edge stands for a zero of the
    wave's Bessel factor, which is a property of the gyroradius where the wave acts.  (The first run had it in
    midplane energy, which put the edge of a zone at ``4.5 B_0`` at 22 MeV.)
    """
    return np.sqrt(np.array(z.band_MeV) / z.r)


def _zone_D(z: Zone, y, Kres):
    """``D`` in ``y = sqrt(K_perp)`` (MeV/s) and its derivative along the path."""
    ya, yb = _band_y(z)
    D = np.full(y.shape, (yb - ya) ** 2 / (2.0 * z.tau_w_s))
    dD = np.zeros(y.shape)
    if z.weighted:
        D = D * np.sqrt(1.05 / (np.maximum(Kres, 0.0) + 0.05))
    if z.harmonic is not None:
        n, K_ref = z.harmonic
        y_ref = np.sqrt(K_ref / z.r)
        low = y < y_ref
        s = np.where(low, (y / y_ref) ** (2 * (n - 1)), 1.0)
        dD = np.where(low, D * s * 2.0 * (n - 1) / y, 0.0)
        D = D * s
    return D, dD


def _zone_dt(z: Zone, Kp, Kl, R, cone: bool):
    """Largest step for which the zone's kick stays small against the distance to its ends."""
    if z.r is None:
        x = np.sqrt((Kp + Kl) / T_REF_MEV)
        xa, xb = np.sqrt(np.array(z.band_MeV) / T_REF_MEV)
        D = (xb - xa) ** 2 / (2.0 * z.tau_w_s)
        L = np.minimum(0.03 * (xb - xa), 0.2 * x)
        return np.where((x > xa) & (x < xb), L ** 2 / (2.0 * D), np.inf)
    ya, yb = _band_y(z)
    y = np.sqrt(Kp)
    Kres = Kl - (z.r - 1.0) * Kp
    act = (Kres > 0.0) & (y > ya) & (y < yb)
    if z.k_par_below_MeV is not None:
        act &= Kres < z.k_par_below_MeV
    D, _ = _zone_D(z, y, Kres)
    L = np.minimum(0.03 * (yb - ya), 0.2 * y)
    if cone and z.r < R:
        y_exit = np.sqrt(np.maximum(Kres, 0.0) / (R - z.r))
        L = np.minimum(L, 0.4 * np.maximum(y - y_exit, 2e-3 * (yb - ya)))
    return np.where(act & (D > 0.0), L ** 2 / (2.0 * np.maximum(D, 1e-300)), np.inf)


def _leaves(kp, kl, R, door):
    """Inside the cone: with an ideal door every alpha leaves; with ``door`` the cold ones and those that clear the plug.

    Returns the mask of alphas that leave and, of those, the ones that went over the plug.
    """
    inside = kl > (R - 1.0) * kp
    if door is None:
        return inside, np.zeros(kp.size, dtype=bool)
    over = inside & (kp + kl - door[2] * kp > door[1])
    return (inside & (kp + kl < door[0])) | over, over


def run(zones: tuple[Zone, ...] = (), *, n: int = 40000, seed: int = 1, R: float = R_MIRROR, cone: bool = True,
        collisions: bool = True, pump: tuple[float | None, float] | None = None, t_max_s: float = 60.0,
        col: Collisions | None = None, max_steps: int = 4_000_000, well: str = "square",
        door: tuple[float, float, float] | None = None) -> dict:
    """Follow ``n`` alphas from birth to exit.  ``pump = (below_MeV or None, tau_s)`` removes helium at a rate.

    ``well``: ``"square"`` or ``"parabolic"``.  ``door = (W_door, W_plug, b_plug)`` in MeV, MeV and ``B_plug / B_0``.
    """
    rng = np.random.default_rng(seed)
    col = col or Collisions()
    wl = Well(R) if well == "parabolic" else None
    if wl is None:
        E0, mu0 = birth_sample(n, rng)
        Kp, Kl = E0 * (1.0 - mu0 ** 2), E0 * mu0 ** 2
    else:
        E0, Kp, Kl = birth_sample_parabolic(n, rng, R)
    mu_b = np.sqrt(1.0 - 1.0 / R)
    alive = np.ones(n, dtype=bool)
    how = np.zeros(n, dtype=np.int8)                         # 1 born in the cone, 2 by a wave, 3 by collisions, 4 pump, 5 not out
    to_waves, to_coll, t_held, Wt = np.zeros(n), np.zeros(n), np.zeros(n), np.zeros(n)
    to_partner = {name: np.zeros(n) for name in PARTNERS}
    born_in_cone = float(np.mean(Kl > (R - 1.0) * Kp))
    if cone:
        born_out, over = _leaves(Kp, Kl, R, door)
        alive &= ~born_out
        how[born_out] = 1
        how[over] = 6
    idx = np.flatnonzero(alive)
    steps = 0
    dt_cap = min([0.02] + [0.02 * z.tau_w_s for z in zones] + ([0.05 * pump[1]] if pump is not None else []))
    while idx.size and steps < max_steps:
        steps += 1
        kp, kl = Kp[idx], Kl[idx]
        W = kp + kl
        x = np.sqrt(W / T_REF_MEV)
        mu = np.sqrt(kl / W)
        # the step of the collisions: the same rule for every alpha, smooth in its state (see the note on stepping)
        dt = np.full(idx.size, dt_cap)
        if collisions:
            a, b, nu, gain = col.at(x)
            dt = np.minimum(dt, 0.02 / nu)
            dt = np.minimum(dt, (0.05 * x) ** 2 / (2.0 * b))
            dt = np.minimum(dt, 0.05 * x / np.abs(a))
            if cone and wl is None:
                dt = np.minimum(dt, (0.4 * np.maximum(np.abs(mu_b - mu), 0.004)) ** 2 / (2.0 * nu * (1.0 - mu ** 2) + 1e-30))
            elif cone:
                dt = np.minimum(dt, wl.dt_max(np.sqrt(np.minimum(kp / W, 1.0)), nu))
        gone = np.zeros(idx.size, dtype=bool)
        cause = np.zeros(idx.size, dtype=np.int8)
        # the waves, in as many smaller steps as each alpha needs within dt
        if zones:
            rem = dt.copy()
            j = np.arange(idx.size)
            while j.size:
                kpj, klj = kp[j], kl[j]
                h = rem[j].copy()
                for z in zones:
                    h = np.minimum(h, _zone_dt(z, kpj, klj, R, cone))
                out_j = np.zeros(j.size, dtype=bool)
                for z in zones:
                    kp_n, kl_n, out = _zone_step(z, kpj, klj, h, rng, R, cone, wl, door)
                    kp_n, kl_n = np.where(out_j, kpj, kp_n), np.where(out_j, klj, kl_n)
                    to_waves[idx[j]] += (kpj + klj) - (kp_n + kl_n)
                    kpj, klj = kp_n, kl_n
                    out_j |= out
                    if cone and door is not None:            # cooled below the door while inside the cone
                        out_j |= _leaves(kpj, klj, R, door)[0]
                kp[j], kl[j] = kpj, klj
                rem[j] -= h
                gone[j[out_j]] = True
                cause[j[out_j]] = 2
                j = j[~out_j & (rem[j] > 1e-15)]
        if collisions:
            W = kp + kl
            x = np.sqrt(W / T_REF_MEV)
            mu = np.sqrt(kl / W)
            a, b, nu, gain = col.at(x)
            xn = x + a * dt + np.sqrt(2.0 * b * dt) * rng.standard_normal(x.size)
            xn = np.where(xn < X_MIN, 2.0 * X_MIN - xn, xn)
            if wl is None:
                mun = mu - 2.0 * nu * mu * dt + np.sqrt(2.0 * nu * (1.0 - mu ** 2) * dt) * rng.standard_normal(x.size)
                mun = np.abs(mun)
                mun = np.where(mun > 1.0, 2.0 - mun, mun)
            else:
                mun = np.sqrt(np.maximum(1.0 - wl.step(np.sqrt(np.minimum(kp / W, 1.0)), nu, dt, rng) ** 2, 0.0))
            xn, mun = np.where(gone, x, xn), np.where(gone, mu, mun)
            Wn = T_REF_MEV * xn ** 2
            to_coll[idx] += W - Wn
            for name in PARTNERS:
                to_partner[name][idx] -= np.where(gone, 0.0, gain[name] * dt)
            kp, kl = Wn * (1.0 - mun ** 2), Wn * mun ** 2
            if cone:
                leave, over = _leaves(kp, kl, R, door)
                new = ~gone & leave
                cause[new] = np.where(over[new], 6, 3)
                gone |= new
        t_held[idx] += dt
        Wt[idx] += (kp + kl) * dt
        if pump is not None:
            rate = 1.0 / pump[1] if pump[0] is None else np.where(kp + kl < pump[0], 1.0 / pump[1], 0.0)
            new = ~gone & (rng.random(idx.size) < 1.0 - np.exp(-rate * dt))
            cause[new] = 4
            gone |= new
        late = ~gone & (t_held[idx] > t_max_s)
        cause[late] = 5
        gone |= late
        Kp[idx], Kl[idx] = kp, kl
        how[idx[gone]] = cause[gone]
        idx = idx[~gone]
    how[idx] = 5
    out = _summary(E0, Kp + Kl, how, to_waves, to_coll, to_partner, t_held, Wt, steps)
    out["well"], out["door"], out["fraction_born_inside_the_cone"] = well, list(door) if door is not None else None, born_in_cone
    return out


def _summary(E0, W_out, how, to_waves, to_coll, to_partner, t_held, Wt, steps) -> dict:
    birth = float(E0.sum())
    n = E0.size
    expected = sum(float(v.sum()) for v in to_partner.values())
    coll = float(to_coll.sum())
    out = {"alphas": int(n), "steps": int(steps), "birth_energy_MeV": birth / n,
           "share_to_waves": float(to_waves.sum()) / birth, "share_to_plasma_by_collisions": coll / birth,
           "share_leaving": float(W_out.sum()) / birth,
           "ledger_residual": float((E0 - to_waves - to_coll - W_out).sum()) / birth,
           "collisions_expected_over_actual": expected / coll if abs(coll) > 1e-9 * birth else None,
           "helium_held_s": float(t_held.mean()), "helium_per_cent_of_fuel_ions": 100.0 * S_ALPHA * float(t_held.mean()) / (N_P + N_B),
           "mean_energy_held_MeV": float(Wt.sum() / max(t_held.sum(), 1e-300)),
           "exit_energy_MeV": float(W_out.mean())}
    for name in PARTNERS:                                    # the split is the expected one, scaled to the actual total
        out[f"share_to_{name}"] = float(to_partner[name].sum()) / expected * coll / birth if expected else 0.0
    labels = {1: "born_in_the_cone", 2: "to_the_cone_by_a_wave", 3: "to_the_cone_by_collisions", 4: "pumped", 5: "not_out",
              6: "over_the_plug"}
    for k, lab in labels.items():
        m = how == k
        out[f"fraction_{lab}"] = float(m.mean())
        out[f"share_leaving_{lab}"] = float(W_out[m].sum()) / birth
        out[f"exit_energy_{lab}_MeV"] = float(W_out[m].mean()) if m.any() else None
        out[f"time_held_{lab}_s"] = float(t_held[m].mean()) if m.any() else None
    return out


BAND = (0.0, 5.0)


def cases() -> dict:
    """The cases of the run, by name."""
    M = lambda tau, **kw: Zone(1.0, BAND, tau, **kw)  # noqa: E731
    Zs = lambda tau, rs=(1.25, 1.5, 2.0, 3.0), **kw: tuple(Zone(r, BAND, tau, **kw) for r in rs)  # noqa: E731
    c = {"no waves": ()}
    for tau in (0.001, 0.01, 0.1, 1.0):
        c[f"midplane, to zero, {tau * 1e3:g} ms"] = (M(tau),)
    for n_h in (2, 3):
        for tau in (0.01, 0.1):
            c[f"midplane, harmonic {n_h} below 1 MeV, {tau * 1e3:g} ms"] = (M(tau, harmonic=(n_h, 1.0)),)
    c["midplane, band 0.05-5 MeV, 10 ms"] = (Zone(1.0, (0.05, 5.0), 0.01),)
    c["midplane, band 0.3-5 MeV, 10 ms"] = (Zone(1.0, (0.3, 5.0), 0.01),)
    for band in ((0.05, 5.0), (0.3, 5.0), (1.5, 5.0)):
        c[f"constant pitch, band {band[0]:g}-{band[1]:g} MeV, 10 ms"] = (Zone(None, band, 0.01),)
    c["midplane + zones 1.25-3, 10 ms"] = (M(0.01),) + Zs(0.01)
    c["midplane + zones 1.25-3, weighted, 10 ms"] = (M(0.01, weighted=True),) + Zs(0.01, weighted=True)
    c["zones 1.25-3 only, 10 ms"] = Zs(0.01)
    c["zones 1.25-4 only, weighted, 10 ms"] = Zs(0.01, rs=(1.25, 1.5, 2.0, 3.0, 4.0), weighted=True)
    c["zones 1.1-4.5 (ten), narrow in v_par (0.2 MeV), 10 ms"] = Zs(0.01, rs=(1.1, 1.25, 1.4, 1.6, 1.85, 2.2, 2.6, 3.2, 3.8, 4.5), k_par_below_MeV=0.2)
    c["midplane narrow in v_par (0.2 MeV) + ten zones narrow, 10 ms"] = (M(0.01, k_par_below_MeV=0.2),) + c["zones 1.1-4.5 (ten), narrow in v_par (0.2 MeV), 10 ms"]
    c["midplane harmonic 3 + zones 1.25-3 harmonic 3, 10 ms"] = (M(0.01, harmonic=(3, 1.0)),) + Zs(0.01, harmonic=(3, 1.0))
    # what the result for zones narrow in v_par rests on: the width of the window, the strength, the profile at low
    # perpendicular energy, the number of zones
    TEN = (1.1, 1.25, 1.4, 1.6, 1.85, 2.2, 2.6, 3.2, 3.8, 4.5)
    for w in (0.05, 0.1, 0.5, 1.0):
        c[f"ten zones narrow ({w:g} MeV), 10 ms"] = Zs(0.01, rs=TEN, k_par_below_MeV=w)
    c["ten zones narrow (0.2 MeV), 100 ms"] = Zs(0.1, rs=TEN, k_par_below_MeV=0.2)
    for n_h in (2, 3):
        c[f"ten zones narrow (0.2 MeV), harmonic {n_h} below 1 MeV, 10 ms"] = Zs(0.01, rs=TEN, k_par_below_MeV=0.2, harmonic=(n_h, 1.0))
        c[f"midplane + ten zones, all narrow (0.2 MeV), harmonic {n_h} below 1 MeV, 10 ms"] = (
            (M(0.01, k_par_below_MeV=0.2, harmonic=(n_h, 1.0)),) + Zs(0.01, rs=TEN, k_par_below_MeV=0.2, harmonic=(n_h, 1.0)))
    c["five zones 1.25-4 narrow (0.2 MeV), 10 ms"] = Zs(0.01, rs=(1.25, 1.6, 2.2, 3.0, 4.0), k_par_below_MeV=0.2)
    c["twenty zones 1.05-4.75 narrow (0.2 MeV), 10 ms"] = Zs(0.01, rs=tuple(np.round(np.geomspace(1.05, 4.75, 20), 3)), k_par_below_MeV=0.2)
    c["one zone at 1.12 narrow (0.2 MeV), 10 ms"] = Zs(0.01, rs=(1.12,), k_par_below_MeV=0.2)
    c["one zone at 1.12, 10 ms"] = Zs(0.01, rs=(1.12,))
    # like for like (Council 10): the same ten places without the window; five and twenty zones at the total strength of ten
    c["ten zones wide, 10 ms"] = Zs(0.01, rs=TEN)
    c["ten zones wide, harmonic 3 below 1 MeV, 10 ms"] = Zs(0.01, rs=TEN, harmonic=(3, 1.0))
    c["five zones 1.25-4 narrow (0.2 MeV), 5 ms"] = Zs(0.005, rs=(1.25, 1.6, 2.2, 3.0, 4.0), k_par_below_MeV=0.2)
    c["twenty zones 1.05-4.75 narrow (0.2 MeV), 20 ms"] = Zs(0.02, rs=tuple(np.round(np.geomspace(1.05, 4.75, 20), 3)), k_par_below_MeV=0.2)
    return c


DOOR = (0.75, 2.26, 0.3)                                     # opens below 0.75 MeV; plug of 1.13 MV at 0.3 B_0


def cases_parabolic() -> dict:
    """Lab record T-125: ``name -> (zones, well, door)``.  The square-well rows with the door are for comparison."""
    c = cases()
    ten = "zones 1.1-4.5 (ten), narrow in v_par (0.2 MeV), 10 ms"
    both = "midplane narrow in v_par (0.2 MeV) + ten zones narrow, 10 ms"
    out = {}
    for name in ("no waves", "midplane, to zero, 10 ms", "ten zones wide, 10 ms", ten, both):
        out[f"parabolic: {name}"] = (c[name], "parabolic", None)
    for name in ("midplane, to zero, 10 ms", ten, both):
        out[f"parabolic, door: {name}"] = (c[name], "parabolic", DOOR)
    for name in ("midplane, to zero, 10 ms", ten):
        out[f"square, door: {name}"] = (c[name], "square", DOOR)
    return out


def alphas_for(name: str, n: int) -> int:
    """Fewer alphas where the helium is held for seconds inside a band (the cost goes as the time held)."""
    if name.startswith("constant pitch"):
        return max(n // 10, 1000)
    if "harmonic" in name or "100 ms" in name or name.startswith("one zone"):
        return max(n // 4, 1000)
    return n


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", type=Path, default=REPO / "findings" / "stage3a_cold_end_2d.json")
    ap.add_argument("--alphas", type=int, default=40000)
    ap.add_argument("--only", nargs="*", default=None,
                    help="run the cases whose name contains one of these strings and merge them into the existing file")
    ap.add_argument("--parabolic", action="store_true", help="the cases of the parabolic well and of the door (T-125)")
    args = ap.parse_args()
    lower_priority("idle")
    col = Collisions()
    t0 = time.perf_counter()
    res = {}
    todo = cases_parabolic() if args.parabolic else {k: (v, "square", None) for k, v in cases().items()}
    if args.only is not None:
        todo = {k: v for k, v in todo.items() if any(o in k for o in args.only)}
    if (args.only is not None or args.parabolic) and args.out.exists():
        res = json.loads(args.out.read_text(encoding="utf-8"))["cases"]
    print(f"{'case':66s} waves  leaves  e     p     B11   held s   % fuel  exit MeV  by wave/coll/born/not  resid")
    for name, (zones, well, door) in todo.items():
        r = run(zones, n=alphas_for(name, args.alphas), col=col, well=well, door=door)
        res[name] = r
        print(f"{name:66s} {100 * r['share_to_waves']:+6.1f} {100 * r['share_leaving']:6.1f} {100 * r['share_to_e']:5.1f} {100 * r['share_to_p']:5.1f}"
              f" {100 * r['share_to_B11']:5.1f} {r['helium_held_s']:8.4f} {r['helium_per_cent_of_fuel_ions']:7.3f} {r['exit_energy_MeV']:8.3f}"
              f"  {100 * r['fraction_to_the_cone_by_a_wave']:.0f}/{100 * r['fraction_to_the_cone_by_collisions']:.0f}/{100 * r['fraction_born_in_the_cone']:.0f}/{100 * r['fraction_not_out']:.1f}"
              f"  {r['ledger_residual']:+.1e}  [{time.perf_counter() - t0:.0f} s]", flush=True)
        _save(args, res, t0)          # after every case, so that a stopped run keeps what it finished
    _save(args, res, t0)
    print(f"Saved {args.out}")
    return 0


def _save(args, res, t0) -> None:
    out = {"metadata": {"script": "scripts/check_stage3a_cold_end_2d.py", "alphas_per_case": args.alphas, "mirror_ratio": R_MIRROR,
                        "band_MeV": BAND, "runtime_s_of_the_last_call": time.perf_counter() - t0,
                        "status": "PRELIMINARY: prescribed diffusion along the paths; square or parabolic well (key 'well'); "
                                  "ideal door unless the case has one (key 'door')"},
           "cases": res}
    tmp = args.out.with_suffix(".tmp")
    tmp.write_text(json.dumps(out, indent=1), encoding="utf-8", newline="\n")
    tmp.replace(args.out)


if __name__ == "__main__":
    sys.exit(main())
