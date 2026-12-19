"""Many-crossing test particles in the paraxial mirror (Stage 3A' Task S3b).

Question.  Task S3 showed that a thermal ion gains energy on one pass through the wave layer of a
trapped mode (second-order cyclotron resonance ``2 omega = j Omega_s``).  A confined ion comes back
every half bounce.  Do the passes add up (irreversible heating) or does the ion hand the energy back
because it remembers its phase?  By the fluctuation identity ``<exp(-dK/T)> = 1`` the mean heating
after ``m`` passes is ``<(K_m - K_0)^2> / (2 T)``, so the question is whether the energy spread grows
linearly with the number of passes.

Model (identical to S3 Part B, see ``opentrap.testparticle.run_part_b``):

    B   = b B0 (-x z / L^2, -y z / L^2, 1 + z^2 / L^2)
    phi = (E0 / k_perp) psi(z) cos(k_perp x + theta0 - omega t),  psi = exp(-z^2 / (4 sigma_z^2))

with two differences that matter over many passes:

* the wave is switched off outside ``|z| < z_cut`` (default ``7 sigma_z``, where ``psi = 5e-6``), so the
  kinetic energy is an exact invariant of the scheme between passes and is recorded there;
* the Boris rotation angle is the exact ``Omega dt`` (``freq_corr=True``).  The plain Boris rotation
  runs slow by ``(Omega dt)^2 / 12``, which over a half bounce of several thousand radians shifts the
  resonant phase ``j phi_gyro - 2 omega t`` by more than a radian.

Ions are launched at ``z = -z_rec`` (just outside the wave) moving inward, with midplane-equivalent
velocities drawn from the one-way flux-weighted Maxwellian (the S3 ensemble) restricted to pitches
``p_min <= v_par0 / v_perp0 <= p_max``; the turning point is at ``z = p L``.  Each ion keeps its own
clock and stops after ``m_cross`` passes.  The kernel is a Warp kernel in FP64 and runs unchanged on
the CPU (one thread per process) or on the GPU.
"""

from __future__ import annotations

import math
import time
from typing import Any, Callable

import numpy as np
import warp as wp
from scipy.special import gammaincinv
from scipy.stats import qmc

from .species import ev_to_joule, make_species
from .testparticle import PartBCase, _boris_rotate_3d, mirror_field_B

J_RES: dict[str, int] = {"B11": 11, "p": 7}       # second-order resonance 2 omega = j Omega_s of the S3 cases
STEPS_PER_TP: dict[str, int] = {"B11": 140, "p": 280}

_WARP_READY = False

wp.set_module_options({"enable_backward": False})


def ensure_warp() -> None:
    """Initialise Warp once (quietly)."""
    global _WARP_READY
    if not _WARP_READY:
        wp.config.quiet = True
        wp.init()
        _WARP_READY = True


def cuda_available() -> bool:
    ensure_warp()
    return bool(wp.is_cuda_available())


@wp.kernel
def _bounce_kernel(
    x: wp.array(dtype=wp.float64),
    y: wp.array(dtype=wp.float64),
    z: wp.array(dtype=wp.float64),
    vx: wp.array(dtype=wp.float64),
    vy: wp.array(dtype=wp.float64),
    vz: wp.array(dtype=wp.float64),
    theta0: wp.array(dtype=wp.float64),
    amp: wp.array(dtype=wp.float64),
    bsc: wp.array(dtype=wp.float64),
    dtf: wp.array(dtype=wp.float64),
    sig: wp.array(dtype=wp.float64),
    sseed: wp.array(dtype=wp.int32),
    amp2: wp.array(dtype=wp.float64),
    theta2: wp.array(dtype=wp.float64),
    step_cap: wp.array(dtype=wp.int32),
    side: wp.array(dtype=wp.int32),
    n_cross: wp.array(dtype=wp.int32),
    n_step: wp.array(dtype=wp.int32),
    z_max: wp.array(dtype=wp.float64),
    k_hist: wp.array2d(dtype=wp.float64),
    s_hist: wp.array2d(dtype=wp.int32),
    kpar_hist: wp.array2d(dtype=wp.float64),
    w2_hist: wp.array2d(dtype=wp.float64),
    w2_acc: wp.array(dtype=wp.float64),
    ploss2: wp.array(dtype=wp.float64),
    lost: wp.array(dtype=wp.int32),
    n_sub: int,
    m_target: int,
    freq_corr: int,
    dt: wp.float64,
    tau_b0: wp.float64,
    inv_L2: wp.float64,
    e_kick: wp.float64,
    ez_kick: wp.float64,
    k_perp: wp.float64,
    w_dt: wp.float64,
    inv_4sig2: wp.float64,
    z_cut: wp.float64,
    z_rec: wp.float64,
    half_m: wp.float64,
    k2_perp: wp.float64,
    w2_dt: wp.float64,
    inv_4sig2_2: wp.float64,
):
    """Advance one ion by up to ``n_sub`` Boris steps; record its energy each time it leaves the layer.

    ``tau_b0 = (q dt / 2 m) B0``; ``e_kick = (q dt / 2 m) E0_sat``;
    ``ez_kick = (q dt / 2 m) (E0_sat / k_perp) / (2 sigma_z^2)``.  Ion ``i`` sees the field ``bsc[i] B`` and
    the wave amplitude ``amp[i] E0_sat`` and advances with the time step ``dtf[i] dt``, so several
    amplitudes and a finer-step control share one launch.  Velocities live at half steps.

    ``sig[i] > 0`` models weak collisions: each time the ion leaves the layer its velocity is turned by a
    random angle of standard deviation ``sig[i]`` radians about a random axis (energy unchanged).  The
    random numbers depend only on ``sseed[i]`` and the pass number, not on how the steps are batched.

    ``amp2[i] != 0`` adds a second wave with the same axial profile, perpendicular wavenumber ``k2_perp``,
    frequency ``w2_dt / dt``, amplitude ``amp2[i] E0_sat`` and phase ``theta2[i]`` (two modes sharing power).
    The work the second wave does on the ion is accumulated in ``w2_acc`` and recorded in ``w2_hist`` with
    the energy; a Boris step changes the energy by exactly ``m e . (v- + v+)`` (``e`` the half kick), which
    is linear in the field, so the work of the first wave is the rest.

    ``kpar_hist[i, m]`` is the midplane-equivalent parallel energy ``K - mu B(midplane)`` after ``m`` passes
    (``mu`` from the velocity and the field direction at the recording point).  ``ploss2[i] > 0`` is an
    absorbing loss cone: the ion stops once ``K_par0 > ploss2 K_perp0`` at a recording, and ``lost[i]`` holds
    that pass number (``-1`` while it is confined).
    """
    i = wp.tid()
    ncr = n_cross[i]
    ns = n_step[i]
    cap = step_cap[i]
    lst = lost[i]
    if ncr >= m_target or ns >= cap or lst >= 0:
        return

    dt_i = dt * dtf[i]
    wdt_i = w_dt * dtf[i]
    tau_i = tau_b0 * bsc[i] * dtf[i]
    ek = e_kick * amp[i] * dtf[i]
    ezk = ez_kick * amp[i] * dtf[i]
    zc = z_cut
    if amp[i] == wp.float64(0.0) and amp2[i] == wp.float64(0.0):
        zc = wp.float64(0.0)
    sg = sig[i]
    seed_i = sseed[i]
    a2 = amp2[i]
    ek2 = e_kick * a2 * dtf[i]
    ezk2 = ez_kick * (k_perp / k2_perp) * (inv_4sig2_2 / inv_4sig2) * a2 * dtf[i]
    w2dt_i = w2_dt * dtf[i]
    th2 = theta2[i]
    work2 = w2_acc[i]
    pl2 = ploss2[i]
    m_ion = wp.float64(2.0) * half_m

    xx = x[i]
    yy = y[i]
    zz = z[i]
    ux = vx[i]
    uy = vy[i]
    uz = vz[i]
    th0 = theta0[i]
    sd = side[i]
    zm = z_max[i]

    zero = wp.float64(0.0)
    one = wp.float64(1.0)
    two = wp.float64(2.0)
    # divide FP64 operands: arithmetic between bare literals is done in single precision by Warp
    c3 = wp.float64(1.0) / wp.float64(3.0)
    c5 = wp.float64(2.0) / wp.float64(15.0)
    c7 = wp.float64(17.0) / wp.float64(315.0)
    c9 = wp.float64(62.0) / wp.float64(2835.0)

    for _s in range(n_sub):
        # t = tan(Omega dt / 2) b_hat (exact rotation angle) or (Omega dt / 2) b_hat (plain Boris)
        zz2 = zz * zz
        cxy = -tau_i * inv_L2 * zz
        tx = cxy * xx
        ty = cxy * yy
        tz = tau_i * (one + zz2 * inv_L2)
        t2 = tx * tx + ty * ty + tz * tz
        if freq_corr != 0:
            f = one + t2 * (c3 + t2 * (c5 + t2 * (c7 + t2 * c9)))      # tan(u) / u, u^2 = t2 <= 4e-3
            tx = tx * f
            ty = ty * f
            tz = tz * f
            t2 = t2 * f * f

        # wave field at the integer-step position, first half kick
        ex = zero
        ez = zero
        ex2 = zero
        ez2 = zero
        in_wave2 = 0
        if wp.abs(zz) < zc:
            psi = wp.exp(-zz2 * inv_4sig2)
            th = k_perp * xx + th0 - wdt_i * wp.float64(ns)
            ex = ek * psi * wp.sin(th)
            ez = ezk * zz * psi * wp.cos(th)
            if a2 != zero:
                thb = k2_perp * xx + th2 - w2dt_i * wp.float64(ns)
                psi2 = wp.exp(-zz2 * inv_4sig2_2)
                ex2 = ek2 * psi2 * wp.sin(thb)
                ez2 = ezk2 * zz * psi2 * wp.cos(thb)
                ex = ex + ex2
                ez = ez + ez2
                in_wave2 = 1
            ux = ux + ex
            uz = uz + ez
        umx = ux
        umz = uz

        # rotation: v' = v- + v- x t ;  v+ = v- + v' x s ,  s = 2 t / (1 + t^2)
        fac = two / (one + t2)
        px = ux + uy * tz - uz * ty
        py = uy + uz * tx - ux * tz
        pz = uz + ux * ty - uy * tx
        sx = tx * fac
        sy = ty * fac
        sz = tz * fac
        ux = ux + py * sz - pz * sy
        uy = uy + pz * sx - px * sz
        uz = uz + px * sy - py * sx

        if in_wave2 == 1:
            work2 = work2 + m_ion * (ex2 * (umx + ux) + ez2 * (umz + uz))

        # second half kick, drift
        ux = ux + ex
        uz = uz + ez
        xx = xx + ux * dt_i
        yy = yy + uy * dt_i
        zz = zz + uz * dt_i
        ns = ns + 1

        az = wp.abs(zz)
        if az > zm:
            zm = az
        crossed = 0
        if zz > z_rec and sd < 0:
            sd = 1
            crossed = 1
        if zz < -z_rec and sd > 0:
            sd = -1
            crossed = 1
        if crossed == 1:
            ncr = ncr + 1
            u2 = ux * ux + uy * uy + uz * uz
            k_hist[i, ncr] = half_m * u2
            s_hist[i, ncr] = ns
            # midplane-equivalent parallel energy from the magnetic moment at the recording point
            bxr = -inv_L2 * zz * xx
            byr = -inv_L2 * zz * yy
            bzr = one + zz * zz * inv_L2
            bn2 = bxr * bxr + byr * byr + bzr * bzr
            upar = ux * bxr + uy * byr + uz * bzr
            kperp0 = half_m * (u2 - upar * upar / bn2) / wp.sqrt(bn2)
            kpar0 = half_m * u2 - kperp0
            kpar_hist[i, ncr] = kpar0
            w2_hist[i, ncr] = work2
            if pl2 > zero and kpar0 > pl2 * kperp0:
                lst = ncr
            if sg > zero:
                st = wp.rand_init(seed_i, ncr)
                n1 = wp.float64(wp.randn(st))
                n2 = wp.float64(wp.randn(st))
                n3 = wp.float64(wp.randn(st))
                wx = uy * n3 - uz * n2
                wy = uz * n1 - ux * n3
                wz = ux * n2 - uy * n1
                w2 = wx * wx + wy * wy + wz * wz
                if w2 > zero:
                    eps = sg * wp.float64(wp.randn(st))
                    cw = wp.cos(eps)
                    sw = wp.sin(eps) * wp.sqrt(u2 / w2)
                    ux = ux * cw + wx * sw
                    uy = uy * cw + wy * sw
                    uz = uz * cw + wz * sw
        if ncr >= m_target or ns >= cap or lst >= 0:
            break

    x[i] = xx
    y[i] = yy
    z[i] = zz
    vx[i] = ux
    vy[i] = uy
    vz[i] = uz
    side[i] = sd
    n_cross[i] = ncr
    n_step[i] = ns
    z_max[i] = zm
    w2_acc[i] = work2
    lost[i] = lst


def case_frequencies(case: PartBCase, b_scale: float = 1.0) -> dict[str, float]:
    """Frequencies of a Part B case: wave, proton and species cyclotron, resonance offset ``delta``."""
    sp = case.make_species()
    sp_p = make_species("p", 8.5e19, T_eV=case.T_eV, mass_mode="real")
    om_p = sp_p.omega_c(case.B0)
    om_s = sp.omega_c(case.B0) * b_scale
    omega = case.omega_over_Omp * om_p
    j = int(case.j_res) if getattr(case, "j_res", None) else J_RES[case.species_name]
    delta = 2.0 * omega / (j * om_s) - 1.0
    return {
        "Om_p": om_p, "T_p": 2.0 * math.pi / om_p, "Om_s0": om_s, "omega": omega, "j": float(j),
        "delta": delta, "z_res": case.L * math.sqrt(delta) if delta > 0.0 else float("nan"),
    }


def build_bounce_ensemble(
    case: PartBCase,
    *,
    n_v: int = 256,
    n_ph: int = 16,
    p_min: float = 0.25,
    p_max: float = 2.0,
    z_launch: float,
    b_scale: float = 1.0,
    seed: int = 20261207,
    chunk: tuple[int, int] | None = None,
    twin_eps: float = 0.0,
    phase_shift: str = "full",
) -> dict[str, np.ndarray]:
    """Ions at ``z = -z_launch`` moving inward, guiding centres on the axis.

    Velocities: scrambled Sobol samples of the one-way flux-weighted Maxwellian in midplane variables,
    ``v^2 / (2 v_t^2) ~ Gamma(2)`` and ``u = p^2 / (1 + p^2)`` uniform on the allowed pitch interval
    (``p = v_par0 / v_perp0``).  Phases: for velocity sample ``i`` a 16-point (``n_ph``) rank-1 lattice
    in (gyrophase, wave phase) with a random shift per sample: uniform over the whole period in both
    phases (``phase_shift = "full"``, an unbiased randomised lattice rule) or over one lattice cell only
    (``"cell"``: the rule the first S3b campaign was run with; biased for the harmonics the lattice
    aliases).  ``slot`` numbers the phases of a velocity sample.  ``chunk = (k, n)`` keeps the velocity
    samples ``i % n == k``.  ``twin_eps > 0`` appends a copy of every ion with its wave phase advanced
    by ``twin_eps`` radians (trajectory-divergence test).
    """
    if n_v < 1 or (n_v & (n_v - 1)) != 0:
        raise ValueError("n_v must be a power of two")
    if n_ph < 1:
        raise ValueError("n_ph must be >= 1")
    if not (0.0 < p_min < p_max):
        raise ValueError("need 0 < p_min < p_max")
    if p_min * case.L <= 1.1 * z_launch:
        raise ValueError("p_min too small: turning points must lie outside the recording plane")
    if phase_shift not in ("full", "cell"):
        raise ValueError("phase_shift must be 'full' or 'cell'")
    sp = case.make_species()
    v_t = sp.v_t
    u = qmc.Sobol(d=2, scramble=True, seed=seed).random_base2(m=int(round(math.log2(n_v))))
    u = np.clip(u, 1e-12, 1.0 - 1e-12)
    s = gammaincinv(2.0, u[:, 0])
    v = v_t * np.sqrt(2.0 * s)
    u_lo = p_min ** 2 / (1.0 + p_min ** 2)
    u_hi = p_max ** 2 / (1.0 + p_max ** 2)
    uu = u_lo + (u_hi - u_lo) * u[:, 1]
    p = np.sqrt(uu / (1.0 - uu))
    v_perp0 = v / np.sqrt(1.0 + p * p)

    rng = np.random.default_rng(seed + 1)
    shift = rng.random((n_v, 2))
    j = np.arange(n_ph)
    g = next(c for c in (7, 5, 3, 11, 13, 17, 19, 23, 29, 31, 37) if math.gcd(c, n_ph) == 1)   # lattice generator
    if phase_shift == "full":
        phi = 2.0 * math.pi * ((j[None, :] / n_ph + shift[:, :1]) % 1.0)
        th0 = 2.0 * math.pi * ((((g * j) % n_ph)[None, :] / n_ph + shift[:, 1:]) % 1.0)
    else:
        phi = 2.0 * math.pi * (j[None, :] + shift[:, :1]) / n_ph
        th0 = 2.0 * math.pi * (((g * j) % n_ph)[None, :] + shift[:, 1:]) / n_ph
    i_v = np.repeat(np.arange(n_v), n_ph)
    if chunk is not None:
        k, n_chunks = chunk
        keep = (np.arange(n_v) % n_chunks) == k
        sel = np.flatnonzero(keep)
        v, p, v_perp0, phi, th0 = v[sel], p[sel], v_perp0[sel], phi[sel], th0[sel]
        i_v = np.repeat(sel, n_ph)
    slot = np.tile(j, len(v))

    V = np.repeat(v, n_ph)
    P = np.repeat(p, n_ph)
    VP0 = np.repeat(v_perp0, n_ph)
    PH = phi.reshape(-1)
    TH = th0.reshape(-1)

    B0 = case.B0 * b_scale
    r_b = 1.0 + (z_launch / case.L) ** 2
    vp_l = VP0 * math.sqrt(r_b)                                  # magnetic moment conserved from the midplane
    vpar_l = np.sqrt(np.maximum(V * V - vp_l * vp_l, 0.0))      # moving towards +z
    om_l = sp.charge * B0 * r_b / sp.mass
    rho = vp_l / om_l
    x = -rho * np.sin(PH)
    y = rho * np.cos(PH)
    z = np.full_like(x, -z_launch)
    Bx, By, Bz = mirror_field_B(x, y, z, B0, case.L)
    Bm = np.sqrt(Bx * Bx + By * By + Bz * Bz)
    vx = vp_l * np.cos(PH) + vpar_l * Bx / Bm
    vy = vp_l * np.sin(PH) + vpar_l * By / Bm
    vz = vpar_l * Bz / Bm
    out = {"x": x, "y": y, "z": z, "vx": vx, "vy": vy, "vz": vz, "theta0": TH, "phi": PH,
           "v_perp0": VP0, "pitch0": P, "i_v": i_v.astype(np.int32), "slot": slot.astype(np.int32),
           "twin": np.zeros(len(x), dtype=np.int8)}
    if twin_eps > 0.0:
        out = {k_: np.concatenate([a_, a_]) for k_, a_ in out.items()}
        n1 = len(x)
        out["theta0"][n1:] += twin_eps
        out["twin"][n1:] = 1
    return {k_: np.ascontiguousarray(a_) for k_, a_ in out.items()}


def _ion_uniform(seed: int, i_v: np.ndarray, slot: np.ndarray, stream: int) -> np.ndarray:
    """One uniform number in [0, 1) per ion from (seed, velocity sample, phase slot, stream): splitmix64."""
    mask = (1 << 64) - 1
    key = np.asarray(i_v, dtype=np.uint64) * np.uint64(1 << 20) + np.asarray(slot, dtype=np.uint64)
    x = key ^ np.uint64((int(seed) * 0x9E3779B97F4A7C15 + int(stream) * 0xD1B54A32D192ED03) & mask)
    with np.errstate(over="ignore"):
        for _ in range(2):
            x = x + np.uint64(0x9E3779B97F4A7C15)
            x = (x ^ (x >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
            x = (x ^ (x >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
            x = x ^ (x >> np.uint64(31))
    return (x >> np.uint64(11)).astype(np.float64) * (1.0 / 9007199254740992.0)


MEMBER_DEFAULTS: dict[str, Any] = {
    "label": "", "b_scale": 1.0, "n_v": 256, "n_ph": 16, "p_min": 0.25, "p_max": 2.0, "seed": 20261207,
    "chunk": None, "twin_eps": 0.0, "ensemble": None, "steps_mult": 1, "scatter": 0.0, "a2": 0.0,
    "phase_shift": "full", "p_loss": 0.0,
}


def run_bounce_batch(
    case: PartBCase,
    members: list[dict[str, Any]],
    *,
    m_cross: int = 40,
    steps_per_Tp: int | None = None,
    z_cut_over_sigma: float = 7.0,
    freq_corr: bool = True,
    include_Ez: bool = True,
    device: str = "cpu",
    block_seconds: float | None = None,
    report_seconds: float = 0.5,
    cap_factor: float = 1.3,
    progress: Callable[[dict[str, Any]], bool | None] | None = None,
    second_wave: dict[str, float] | None = None,
    max_steps: int | None = None,
) -> list[dict[str, Any]]:
    """Follow several ensembles of one case through ``m_cross`` passes of the wave layer in one launch.

    ``max_steps`` caps the number of base time steps of every ion (members with ``steps_mult = k`` get ``k``
    times as many), i.e. the physical time followed, ``max_steps * dt``; an ion that reaches it stops with
    fewer than ``m_cross`` passes.

    Each member is a dict with the amplitude ``"a"`` (``E0 / E0_sat``) and optionally any key of
    ``MEMBER_DEFAULTS``: ``b_scale`` (field multiplier, for detuned controls), ``n_v``, ``n_ph``,
    ``p_min``, ``p_max``, ``seed``, ``chunk``, ``twin_eps``, ``label``, ``steps_mult`` (integer divisor of the
    time step, for step-convergence controls), ``scatter`` (standard deviation in radians of a random turn of
    the velocity after every pass: weak collisions), ``a2`` (amplitude of a second wave, see below).
    Members with the same seed use the same ions, so
    amplitudes are compared on common random numbers.  One result dict per member is returned (see
    ``run_bounce``).

    ``second_wave = {"domega_rel": x, "k_rel": y}`` defines the second wave of the members with ``a2 != 0``:
    frequency ``omega (1 + x)``, perpendicular wavenumber ``y k_perp``, axial width ``sigma_rel sigma_z``
    (``"sigma_rel"``, default 1: the first wave's profile; the cut-off stays at the first wave's
    ``z_cut``, so keep ``sigma_rel <= 1`` or widen ``z_cut_over_sigma``), and a phase drawn independently
    per ion (``"phase": "same"`` uses the first wave's phase instead; for tests).

    ``progress(info)`` is called about every ``report_seconds`` with ``info = {"frac", "frac_by_member",
    "n_active", "steps_done", "elapsed_s", "snapshot"}``; ``info["snapshot"]()`` returns, per member,
    ``{"label", "a", "k_hist", "n_cross", "T_J"}`` as they stand.  Returning ``False`` abandons the run
    (``aborted = True`` in the results).  Results do not depend on the block size or the device beyond
    rounding.
    """
    if not members:
        raise ValueError("no members")
    ensure_warp()
    sp = case.make_species()
    steps = int(steps_per_Tp) if steps_per_Tp is not None else STEPS_PER_TP.get(case.species_name, 280)
    fr0 = case_frequencies(case, 1.0)
    dt = fr0["T_p"] / steps
    z_cut = z_cut_over_sigma * case.sigma_z
    z_rec = z_cut + 0.05 * case.sigma_z
    T_J = ev_to_joule(case.T_eV)
    qm_hdt = 0.5 * (sp.charge / sp.mass) * dt

    mem: list[dict[str, Any]] = []
    cols: dict[str, list[np.ndarray]] = {k_: [] for k_ in (
        "x", "y", "z", "vx", "vy", "vz", "theta0", "amp", "bsc", "dtf", "sig", "amp2", "cap", "K0", "Kpar0",
        "ploss2")}
    start = 0
    for spec in members:
        unknown = set(spec) - set(MEMBER_DEFAULTS) - {"a"}
        if unknown:
            raise ValueError(f"unknown member keys {sorted(unknown)}")
        m_ = {**MEMBER_DEFAULTS, **spec}
        a = float(m_["a"])
        b_scale = float(m_["b_scale"])
        mult = int(m_["steps_mult"])
        if mult < 1:
            raise ValueError("steps_mult must be >= 1")
        if m_["ensemble"] is None:
            ens = build_bounce_ensemble(case, n_v=m_["n_v"], n_ph=m_["n_ph"], p_min=m_["p_min"], p_max=m_["p_max"],
                                        z_launch=z_rec, b_scale=b_scale, seed=m_["seed"], chunk=m_["chunk"],
                                        twin_eps=m_["twin_eps"], phase_shift=m_["phase_shift"])
        else:                                                    # tests: synchronised state at z = -z_rec
            ens = {k_: np.array(v_, copy=True) for k_, v_ in m_["ensemble"].items()}
            n_e = len(ens["x"])
            ens.setdefault("phi", np.zeros(n_e))
            ens.setdefault("pitch0", np.zeros(n_e))
            ens.setdefault("i_v", np.arange(n_e, dtype=np.int32))
            ens.setdefault("slot", np.zeros(n_e, dtype=np.int32))
            ens.setdefault("twin", np.zeros(n_e, dtype=np.int8))
        x, y, z = ens["x"], ens["y"], ens["z"]
        vx, vy, vz = ens["vx"], ens["vy"], ens["vz"]
        n_m = len(x)
        K0 = 0.5 * sp.mass * (vx * vx + vy * vy + vz * vz)
        # leapfrog start: v(-dt/2) = rotation by minus half the step angle (no wave at the launch plane)
        B0 = case.B0 * b_scale
        Bx, By, Bz = mirror_field_B(x, y, z, B0, case.L)
        Bm = np.sqrt(Bx * Bx + By * By + Bz * Bz)
        v_par = (vx * Bx + vy * By + vz * Bz) / Bm
        Kpar0 = K0 - (K0 - 0.5 * sp.mass * v_par * v_par) * (B0 / Bm)    # K - mu B(midplane) at launch
        p_loss = float(m_["p_loss"])
        if p_loss < 0.0:
            raise ValueError("p_loss must be >= 0 (0 switches the loss cone off)")
        tau = (qm_hdt / mult) * Bm
        half_angle = tau if freq_corr else np.arctan(tau)       # half of the rotation angle of one step
        th_fac = np.tan(0.5 * half_angle) / Bm
        vx, vy, vz = _boris_rotate_3d(vx, vy, vz, -th_fac * Bx, -th_fac * By, -th_fac * Bz)
        half_bounce_steps = math.pi * case.L / (ens["v_perp0"] * (dt / mult))
        cap = np.minimum(cap_factor * m_cross * half_bounce_steps + 2000.0 * mult, 2.0e9)
        if max_steps is not None:
            cap = np.minimum(cap, float(max_steps) * mult)
        cap = cap.astype(np.int32)
        for k_, arr in (("x", x), ("y", y), ("z", z), ("vx", vx), ("vy", vy), ("vz", vz), ("theta0", ens["theta0"]),
                        ("amp", np.full(n_m, a)), ("bsc", np.full(n_m, b_scale)), ("dtf", np.full(n_m, 1.0 / mult)),
                        ("sig", np.full(n_m, float(m_["scatter"]))), ("amp2", np.full(n_m, float(m_["a2"]))),
                        ("cap", cap), ("K0", K0), ("Kpar0", Kpar0), ("ploss2", np.full(n_m, p_loss * p_loss))):
            cols[k_].append(np.asarray(arr))
        mem.append({"spec": m_, "ens": ens, "sl": slice(start, start + n_m), "a": a, "b_scale": b_scale,
                    "mult": mult})
        start += n_m
    n = start
    cat = {k_: np.ascontiguousarray(np.concatenate(v_)) for k_, v_ in cols.items()}
    k_hist_np = np.zeros((n, m_cross + 1), dtype=np.float64)
    k_hist_np[:, 0] = cat["K0"]
    cap_np = cat["cap"]

    def dev_arr(arr: np.ndarray, dtype: Any) -> Any:
        return wp.array(np.ascontiguousarray(arr), dtype=dtype, device=device)

    d_ncr = dev_arr(np.zeros(n, dtype=np.int32), wp.int32)
    d_nst = dev_arr(np.zeros(n, dtype=np.int32), wp.int32)
    d_zmax = dev_arr(np.abs(cat["z"]), wp.float64)
    d_k = dev_arr(k_hist_np, wp.float64)
    d_s = dev_arr(np.zeros((n, m_cross + 1), dtype=np.int32), wp.int32)
    kpar_hist_np = np.zeros((n, m_cross + 1), dtype=np.float64)
    kpar_hist_np[:, 0] = cat["Kpar0"]
    d_kpar = dev_arr(kpar_hist_np, wp.float64)
    d_w2h = dev_arr(np.zeros((n, m_cross + 1), dtype=np.float64), wp.float64)
    d_lost = dev_arr(np.full(n, -1, dtype=np.int32), wp.int32)
    arrays = [dev_arr(cat[k_], wp.float64) for k_ in ("x", "y", "z", "vx", "vy", "vz", "theta0", "amp", "bsc", "dtf",
                                                      "sig")]
    # scattering stream of an ion: from (member seed, velocity sample, phase slot), so members with the same
    # seed and twins share it and the result does not depend on what else is in the batch
    sseed_np = np.concatenate([
        np.floor(_ion_uniform(int(m_["spec"]["seed"]), m_["ens"]["i_v"], m_["ens"]["slot"], 11) * 2147483647.0)
        for m_ in mem]).astype(np.int32)
    sw = {"domega_rel": 0.0, "k_rel": 1.0, "sigma_rel": 1.0, "phase": "random", **(second_wave or {})}
    if sw["phase"] not in ("random", "same"):
        raise ValueError("second_wave['phase'] must be 'random' or 'same'")
    if not float(sw["sigma_rel"]) > 0.0:
        raise ValueError("second_wave['sigma_rel'] must be positive")
    if any(float(m_["spec"]["a2"]) != 0.0 and float(m_["spec"]["twin_eps"]) > 0.0 for m_ in mem):
        raise ValueError("twin ensembles are not supported with a second wave")
    # members with the same seed share the ions and must share the second-wave phases as well
    theta2_np = np.concatenate([
        m_["ens"]["theta0"] if sw["phase"] == "same"
        else 2.0 * math.pi * _ion_uniform(int(m_["spec"]["seed"]), m_["ens"]["i_v"], m_["ens"]["slot"], 7)
        for m_ in mem])
    arrays += [dev_arr(sseed_np, wp.int32), dev_arr(cat["amp2"], wp.float64), dev_arr(theta2_np, wp.float64),
               dev_arr(cap_np, wp.int32),
               dev_arr(np.full(n, -1, dtype=np.int32), wp.int32), d_ncr, d_nst, d_zmax, d_k, d_s,
               d_kpar, d_w2h, dev_arr(np.zeros(n, dtype=np.float64), wp.float64), dev_arr(cat["ploss2"], wp.float64),
               d_lost]
    ez_kick = qm_hdt * (case.E0_sat / case.k_perp) / (2.0 * case.sigma_z ** 2) if include_Ez else 0.0
    scalars = [
        int(m_cross), int(1 if freq_corr else 0), float(dt), float(qm_hdt * case.B0), float(1.0 / case.L ** 2),
        float(qm_hdt * case.E0_sat), float(ez_kick), float(case.k_perp), float(fr0["omega"] * dt),
        float(1.0 / (4.0 * case.sigma_z ** 2)), float(z_cut), float(z_rec), float(0.5 * sp.mass),
        float(case.k_perp * sw["k_rel"]), float(fr0["omega"] * (1.0 + sw["domega_rel"]) * dt),
        float(1.0 / (4.0 * (case.sigma_z * float(sw["sigma_rel"])) ** 2)),
    ]
    is_cuda = str(device).startswith("cuda")
    # short launches on the GPU keep the desktop responsive (a launch cannot be interrupted)
    block_s = float(block_seconds) if block_seconds is not None else (0.04 if is_cuda else 1.0)
    n_sub_max = 20000 if is_cuda else 400000

    def snapshot() -> list[dict[str, Any]]:
        kh = d_k.numpy()
        nc = d_ncr.numpy()
        return [{"label": m_["spec"]["label"], "a": m_["a"], "k_hist": kh[m_["sl"]], "n_cross": nc[m_["sl"]],
                 "T_J": T_J} for m_ in mem]

    t_start = time.perf_counter()
    n_sub = 128 if is_cuda else 2000
    aborted = False
    steps_done = 0
    n_blocks = 0
    while True:
        t_rep = time.perf_counter()
        while True:
            t0 = time.perf_counter()
            wp.launch(_bounce_kernel, dim=n, inputs=arrays + [int(n_sub)] + scalars, device=device)
            if is_cuda:
                wp.synchronize_device(device)
            el = time.perf_counter() - t0
            n_blocks += 1
            n_sub = int(min(max(n_sub * block_s / max(el, 1e-5), 32), n_sub_max))
            if time.perf_counter() - t_rep >= report_seconds:
                break
        ncr = d_ncr.numpy()
        nst = d_nst.numpy()
        gone = d_lost.numpy() >= 0                                # absorbed by the loss cone: finished
        n_active = int(np.count_nonzero((ncr < m_cross) & (nst < cap_np) & ~gone))
        steps_done = int(nst.astype(np.int64).sum())
        if progress is not None:
            done = np.where(gone, m_cross, ncr)
            keep_going = progress({
                "frac": float(done.sum()) / float(n * m_cross),
                "frac_by_member": [float(done[m_["sl"]].sum()) / float(len(done[m_["sl"]]) * m_cross) for m_ in mem],
                "n_active": n_active, "steps_done": steps_done, "elapsed_s": time.perf_counter() - t_start,
                "snapshot": snapshot,
            })
            if keep_going is False:
                aborted = True
                break
        if n_active == 0:
            break

    wall = time.perf_counter() - t_start
    kh = d_k.numpy()
    sh = d_s.numpy()
    ncr = d_ncr.numpy()
    nst = d_nst.numpy()
    zmx = d_zmax.numpy()
    kph = d_kpar.numpy()
    w2h = d_w2h.numpy()
    lost_np = d_lost.numpy()
    results = []
    for m_ in mem:
        sl, spec, ens = m_["sl"], m_["spec"], m_["ens"]
        n_m = sl.stop - sl.start
        results.append({
            "case": case.name, "species": case.species_name, "label": spec["label"], "a": m_["a"],
            "E0": m_["a"] * case.E0_sat, "b_scale": m_["b_scale"], "m_cross": int(m_cross), "n_particles": int(n_m),
            "n_v": int(spec["n_v"]), "n_ph": int(spec["n_ph"]), "p_min": float(spec["p_min"]),
            "p_max": float(spec["p_max"]), "steps_per_Tp": int(steps * m_["mult"]), "dt": float(dt / m_["mult"]),
            "z_cut": float(z_cut),
            "z_rec": float(z_rec), "freq_corr": bool(freq_corr), "seed": int(spec["seed"]),
            "chunk": list(spec["chunk"]) if spec["chunk"] is not None else None, "twin_eps": float(spec["twin_eps"]),
            "scatter": float(spec["scatter"]), "a2": float(spec["a2"]), "second_wave": dict(sw),
            "phase_shift": str(spec["phase_shift"]),
            "device": str(device), "L": float(case.L), "sigma_z": float(case.sigma_z), "T_J": float(T_J),
            "mass": float(sp.mass), "frequencies": case_frequencies(case, m_["b_scale"]), "aborted": aborted,
            "wall_s": float(wall) * n_m / n, "batch_wall_s": float(wall), "batch_particles": int(n),
            "steps_done": int(nst[sl].astype(np.int64).sum()), "n_blocks": int(n_blocks),
            "k_hist": kh[sl].copy(), "s_hist": sh[sl].copy(), "n_cross": ncr[sl].copy(), "n_step": nst[sl].copy(),
            "z_max": zmx[sl].copy(), "step_cap": cap_np[sl].copy(),
            "kpar_hist": kph[sl].copy(), "w2_hist": w2h[sl].copy(), "lost": lost_np[sl].copy(),
            "p_loss": float(spec["p_loss"]),
            "v_perp0": ens["v_perp0"], "pitch0": ens["pitch0"], "phi": ens["phi"], "theta0": ens["theta0"],
            "i_v": ens["i_v"], "slot": ens["slot"], "twin": ens["twin"],
        })
    return results


def run_bounce(case: PartBCase, a: float, **kwargs: Any) -> dict[str, Any]:
    """One ensemble at amplitude ``a``: ``run_bounce_batch`` with a single member.

    Member keys (``b_scale``, ``n_v``, ``n_ph``, ``p_min``, ``p_max``, ``seed``, ``chunk``, ``twin_eps``,
    ``ensemble``, ``label``, ``steps_mult``, ``scatter``, ``a2``, ``phase_shift``) and batch keys (``m_cross``, ``steps_per_Tp``, ``device``, ...) are both
    accepted.  In the result ``k_hist[i, m]`` is the kinetic energy [J] of ion ``i`` after ``m`` passes
    (``m = 0``: at launch) and ``s_hist[i, m]`` the step at which it was recorded.
    """
    member = {"a": a}
    for k_ in list(kwargs):
        if k_ in MEMBER_DEFAULTS:
            member[k_] = kwargs.pop(k_)
    return run_bounce_batch(case, [member], **kwargs)[0]


def spread_curve(k_hist: np.ndarray, n_cross: np.ndarray, T_J: float, min_frac: float = 0.5) -> dict[str, list[float]]:
    """Energy spread against passes for a run in progress: passes reached by ``min_frac`` of the ions.

    Returns ``{"m", "var_over_T2", "D"}`` with ``D_m = var_m / (m var_1)``, each over the ions that have
    completed ``m`` passes (a display aid; ``bounce_statistics`` is the measurement).
    """
    n = len(n_cross)
    ms, var = [], []
    for m in range(1, k_hist.shape[1]):
        ok = n_cross >= m
        if np.count_nonzero(ok) < max(min_frac * n, 8):
            break
        d = (k_hist[ok, m] - k_hist[ok, 0]) / T_J
        ms.append(float(m))
        var.append(float(np.mean(d * d)))
    D = [v / (m * var[0]) if var[0] > 0.0 else 0.0 for m, v in zip(ms, var)] if var else []
    return {"m": ms, "var_over_T2": var, "D": D}


def merge_bounce_results(parts: list[dict[str, Any]]) -> dict[str, Any]:
    """Concatenate the per-ion arrays of chunked runs of the same case and settings."""
    if not parts:
        raise ValueError("nothing to merge")
    out = {k: v for k, v in parts[0].items() if not isinstance(v, np.ndarray)}
    for k, v in parts[0].items():
        if isinstance(v, np.ndarray):
            out[k] = np.concatenate([p[k] for p in parts], axis=0)
    out["n_particles"] = int(len(out["n_cross"]))
    out["wall_s"] = float(sum(p["wall_s"] for p in parts))
    out["steps_done"] = int(sum(p["steps_done"] for p in parts))
    out["aborted"] = bool(any(p["aborted"] for p in parts))
    out["chunk"] = None
    out.pop("batch_wall_s", None)
    out.pop("batch_particles", None)
    return out


def _d_table(dk: np.ndarray, var1: float) -> dict[str, list[float]]:
    m = np.arange(1, dk.shape[1] + 1, dtype=np.float64)
    var = np.mean(dk * dk, axis=0)
    return {"var_cum_over_T2": var.tolist(), "mean_cum_over_T": np.mean(dk, axis=0).tolist(),
            "D": (var / (m * var1)).tolist() if var1 > 0.0 else [float("nan")] * dk.shape[1]}


def bounce_statistics(res: dict[str, Any]) -> dict[str, Any]:
    """Reduce a run: growth of the energy spread with the number of passes.

    ``D_m = <(K_m - K_0)^2> / (m <(K_1 - K_0)^2>)`` over the ions that completed all passes: 1 for
    independent kicks (diffusion), falling as ``1/m`` if the energy change stays bounded.
    ``D_kick_m`` normalises by the mean square of all single kicks instead of the first.  Per velocity
    sample the kick amplitude and the phase slip per unit energy give the standard-map parameter
    ``K_i = |d(dPhi)/dK| sqrt(2) rms_i``; ``D`` at the last pass is tabulated by ``K_i`` class.
    """
    T_J = res["T_J"]
    M = int(res["m_cross"])
    k = res["k_hist"]
    done = (res["n_cross"] >= M) & (res["twin"] == 0)
    n_done = int(np.count_nonzero(done))
    out: dict[str, Any] = {
        "n_particles": int(np.count_nonzero(res["twin"] == 0)), "n_complete": n_done,
        "frac_complete": n_done / max(int(np.count_nonzero(res["twin"] == 0)), 1), "m_cross": M,
    }
    if n_done < 8:
        return out
    kd = k[done]
    dk = (kd[:, 1:] - kd[:, :1]) / T_J                         # cumulative change after m passes
    kick = np.diff(kd, axis=1) / T_J                             # single-pass changes
    var1 = float(np.mean(kick[:, 0] ** 2))
    kick_ms = np.mean(kick * kick, axis=0)
    out["all"] = _d_table(dk, var1)
    out["rms_kick1_over_T"] = math.sqrt(var1)
    out["kick_ms_by_pass_over_T2"] = kick_ms.tolist()
    m = np.arange(1, M + 1, dtype=np.float64)
    out["D_kick"] = (np.mean(dk * dk, axis=0) / (m * float(np.mean(kick_ms)))).tolist()
    if M >= 2:
        num = np.mean(kick[:, 1:] * kick[:, :-1])
        den = math.sqrt(float(np.mean(kick[:, 1:] ** 2)) * float(np.mean(kick[:, :-1] ** 2)))
        out["lag1_kick_correlation"] = float(num / den) if den > 0.0 else float("nan")
    out["identity_exp_minus_dK_over_T"] = float(np.mean(np.exp(-dk[:, -1])))
    out["mean_dK_last_over_T"] = float(np.mean(dk[:, -1]))
    out["half_var_last_over_T2"] = 0.5 * float(np.mean(dk[:, -1] ** 2))

    # standard error of D at the last pass from the scatter over velocity samples
    iv = res["i_v"][done]
    uniq, inv = np.unique(iv, return_inverse=True)
    cnt = np.bincount(inv).astype(np.float64)
    s_last = np.bincount(inv, weights=dk[:, -1] ** 2) / cnt
    s_first = np.bincount(inv, weights=kick[:, 0] ** 2) / cnt
    if len(uniq) > 1 and var1 > 0.0:
        ratio = float(np.sum(s_last * cnt) / (M * np.sum(s_first * cnt)))
        resid = cnt * (s_last - ratio * M * s_first)
        out["D_last"] = ratio
        out["D_last_se"] = float(math.sqrt(len(uniq) / (len(uniq) - 1.0) * float(np.dot(resid, resid)))
                                 / (M * float(np.sum(s_first * cnt))))

    # pitch classes: confined at mirror ratio 2 (p <= 1) and only at mirror ratio 5 (1 < p <= 2)
    p0 = res["pitch0"][done]
    for name, mask in (("p_le_1", p0 <= 1.0), ("p_gt_1", p0 > 1.0)):
        if np.count_nonzero(mask) >= 8:
            tab = _d_table(dk[mask], float(np.mean(kick[mask, 0] ** 2)))
            out[name] = {"n": int(np.count_nonzero(mask)), "D_last": tab["D"][-1], "D": tab["D"],
                         "rms_kick1_over_T": math.sqrt(float(np.mean(kick[mask, 0] ** 2)))}

    # standard-map parameter per velocity sample
    fr = res["frequencies"]
    vp = res["v_perp0"][done]
    slip = fr["j"] * fr["Om_s0"] * math.pi * res["L"] * np.abs(fr["delta"] - 1.5 * p0 * p0) / (res["mass"] * vp ** 3)
    amp_i = np.sqrt(2.0 * s_first)[inv] * T_J                   # kick amplitude of the ion's velocity sample [J]
    k_map = slip * amp_i
    out["K_map_median"] = float(np.median(k_map))
    edges = [0.0, 0.3, 1.0, 3.0, 10.0, 30.0, math.inf]
    classes = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        mask = (k_map >= lo) & (k_map < hi)
        nn = int(np.count_nonzero(mask))
        row: dict[str, Any] = {"K_lo": lo, "K_hi": hi if math.isfinite(hi) else None, "n": nn}
        if nn >= 16:
            v1 = float(np.mean(kick[mask, 0] ** 2))
            row["D_last"] = float(np.mean(dk[mask, -1] ** 2) / (M * v1)) if v1 > 0.0 else None
            row["share_of_var1"] = float(np.sum(kick[mask, 0] ** 2) / np.sum(kick[:, 0] ** 2))
        classes.append(row)
    out["by_K_map"] = classes
    out["z_turn_max_over_L"] = float(np.max(res["z_max"][done]) / res["L"])
    return out


def twin_divergence(res: dict[str, Any]) -> dict[str, Any]:
    """Median energy separation of twin ions (wave phases differing by ``twin_eps``) after each pass."""
    tw = res["twin"]
    ia, ib = np.flatnonzero(tw == 0), np.flatnonzero(tw == 1)
    if len(ia) == 0 or len(ib) != len(ia):
        return {}
    # pair by (velocity sample, phase slot); results stored before ``slot`` existed keep their order of
    # appearance, which is the pairing as long as chunks were not merged (checked through ``i_v``)
    slot = res["slot"] if "slot" in res else np.zeros(len(tw), dtype=np.int64)
    ia = ia[np.lexsort((slot[ia], res["i_v"][ia]))]
    ib = ib[np.lexsort((slot[ib], res["i_v"][ib]))]
    if not (np.array_equal(res["i_v"][ia], res["i_v"][ib]) and np.array_equal(slot[ia], slot[ib])):
        return {}
    M = int(res["m_cross"])
    ok = (res["n_cross"][ia] >= M) & (res["n_cross"][ib] >= M)
    d = np.abs(res["k_hist"][ia][ok, 1:] - res["k_hist"][ib][ok, 1:]) / res["T_J"]
    med = np.median(d, axis=0)
    slope = float("nan")
    if med[-1] > 0.0:
        above = np.flatnonzero(med > 0.01 * med[-1])              # end of the exponential phase
        n_fit = int(above[0]) if len(above) else M
        if n_fit >= 3 and np.all(med[:n_fit] > 0.0):
            slope = float(np.polyfit(np.arange(1, n_fit + 1), np.log(med[:n_fit]), 1)[0])
    return {"n_pairs": int(np.count_nonzero(ok)), "twin_eps": res["twin_eps"],
            "median_abs_dK_over_T": med.tolist(), "log_growth_per_pass": slope}


def persistence_statistics(res: dict[str, Any], keep: np.ndarray | None = None) -> dict[str, Any]:
    """How much of the single-pass heating survives many passes.

    ``D_last = Var(M) / (M Var_1)`` and the late slope ``D_late = [Var(M) - Var(h)] / ((M - h) Var_1)``,
    ``h = M // 2`` (``Var(0) = 0``), with ``Var(m) = <(K_m - K_0)^2>`` over the ions that completed all ``M`` passes (optionally only those
    with ``keep`` true).  By the fluctuation identity the mean energy gain per pass is the slope of the
    spread over ``2 T``, so ``D_late`` is the fraction of the single-pass heating rate that persists:
    1 for independent kicks, 0 if the energy change stays bounded.  Standard errors are clustered on
    velocity samples.
    """
    M = int(res["m_cross"])
    T = res["T_J"]
    ok = (res["n_cross"] >= M) & (res["twin"] == 0)
    if keep is not None:
        ok &= keep
    k = res["k_hist"][ok]
    iv = res["i_v"][ok]
    if len(k) < 16:
        return {"n": int(len(k))}
    d = (k[:, 1:] - k[:, :1]) / T
    h = M // 2
    q1, qM = d[:, 0] ** 2, d[:, M - 1] ** 2
    qh = d[:, h - 1] ** 2 if h >= 1 else np.zeros(len(d))
    uniq, inv = np.unique(iv, return_inverse=True)
    c = np.bincount(inv).astype(float)
    s1, sh, sM = (np.bincount(inv, weights=q) for q in (q1, qh, qM))
    n_c = len(uniq)

    def ratio(num: np.ndarray, den: np.ndarray, scale: float) -> tuple[float, float]:
        r = float(num.sum() / (scale * den.sum()))
        resid = num - r * scale * den
        se = math.sqrt(n_c / (n_c - 1.0) * float(resid @ resid)) / (scale * float(den.sum())) if n_c > 1 else float("nan")
        return r, se

    D, D_se = ratio(sM, s1, float(M))
    DL, DL_se = ratio(sM - sh, s1, float(M - h))
    kick = np.diff(k, axis=1) / T
    late_kick = float(np.mean(kick[:, h:] ** 2) / np.mean(kick[:, 0] ** 2))
    var = np.mean(d * d, axis=0)
    mean_last = float(np.mean(d[:, -1]))
    resid_mean = np.bincount(inv, weights=d[:, -1]) - c * mean_last          # cluster sums about the pooled mean
    se_mean = math.sqrt(n_c / (n_c - 1.0) * float(resid_mean @ resid_mean)) / float(c.sum()) if n_c > 1 else float("nan")
    return {"n": int(len(k)), "n_velocity_samples": int(n_c), "rms_kick1_over_T": math.sqrt(float(q1.mean())),
            "D_last": D, "D_last_se": D_se, "D_late": DL, "D_late_se": DL_se,
            "D_at": {str(m): float(var[m - 1] / (m * var[0])) for m in (5, 10, 20, 40, M) if m <= M},
            "late_kick_ms_over_first": late_kick,
            "lag1": (float(np.mean(kick[:, 1:] * kick[:, :-1]) / math.sqrt(np.mean(kick[:, 1:] ** 2) * np.mean(kick[:, :-1] ** 2)))
                     if M >= 2 else float("nan")),
            "mean_dK_last_over_T": mean_last, "mean_dK_last_se": se_mean,
            "half_var_last_over_T2": 0.5 * float(var[-1]), "identity": float(np.mean(np.exp(-d[:, -1])))}
