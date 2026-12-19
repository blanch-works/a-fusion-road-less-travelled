"""T-145: a local, doubly periodic 2D delta-f box for the flute drift (lower-hybrid / drift-cyclotron) family.

Stage 1 of the saturation-law test: electrostatic, uniform temperature, k . B = 0, local.

Units.  Length rho_i = sqrt(T_i/m_i)/Omega_i, time 1/Omega_i, velocity v_ti = rho_i Omega_i, potential
T_i/e.  Parameters: d = rho_i/L_n (density falls toward +x), tau = T_e/T_i, beta = total beta =
beta_i (1 + tau), sigma = omega_pe^2/omega_ce^2, M = m_i/m_e.  rho_e = sqrt(tau/M), lambda_De^2 =
rho_e^2/sigma.  B along +z, uniform in the box.  Frame: the E x B frame (no equilibrium E; guiding
centres at rest).  The kernel ``disp_lhd`` works in the frame where ions carry no current
(V_E = +d along +y here); its frequencies map to this box as omega_box = omega_kernel - k_y V_E for a
mode exp(i k_y y - i omega t) with k_y > 0.

Model.
* Ions, markers (x, y, v_x, v_y, w): dx/dt = v, dv/dt = E + v x z, dw/dt = (1 - w)(d E_y + E . v).
  Loaded Maxwellian (unit thermal speed per component), uniform in space, quiet (scrambled Sobol).
* Electrons, guiding-centre markers (X, Y, w) with s = mu B/T_e ~ Exp(1) sampled continuously:
  dX/dt = <E_y>, dY/dt = -<E_x> - s tau d beta/2, dw/dt = (1 - w) d (1 + s beta/2) <E_y>, where <.>
  is the gyro-average over a ring of radius sqrt(2 s) rho_e by N ring points in real space (gather
  and deposit), N per marker chosen so the ring average of a plane wave is J_0 within ``ring_tol``
  up to k_cut times the ring radius.
* Field, per Fourier mode k != 0: [k^2 lambda_De^2 + 1 - Gamma_0(k^2 rho_e^2)] e phi/T_e =
  (delta n_i - delta Nbar_e)/n_0; phi (T_i/e) = tau times that; E = -grad phi spectrally; k = 0 and
  |k| > k_cut set to zero.  Cloud-in-cell deposit and gather, with the CIC shape factor divided out
  (S^2 in the solve) so that a single mode feels the point-particle response.
* Time stepping: classical fourth-order Runge-Kutta for every marker variable (ion orbits included),
  four field solves per step.  A second-order Runge-Kutta amplifies the undamped lower-hybrid /
  ion-Bernstein oscillations by (omega dt)^4/8 per step, which at omega_lh dt = 0.2 is a spurious
  growth of order 0.01-0.06 Omega_i, comparable with the physical growth at gentle gradient; RK4's
  error there is (omega dt)^6/144 per step (damping).  The ion gyration error at Omega_i dt = 0.0033
  is below 1e-16 per step, so RK4 orbits are as good as Boris for this purpose.
* ``linear=True``: markers on unperturbed orbits, (1 - w) -> 1.

Everything is FP64 on the device (positions unwrapped inside a step and wrapped at its end), except the
cosine and sine of the electron ring-point angles, which are FP32 (offset error ~1e-7 of the ring radius,
~1e-9 rho_i; FP64 trig on this consumer GPU cost a factor 2 in speed).

Stage 2 (notes/t145_stage2_spec.md), switches on ``BoxConfig``, all off by default; with all off the stage-1
kernels run unchanged (bit for bit).  With any of ``em``, ``ion_grad_b``, ``eta_e``, ``eta_i`` on, the stage-2
kernels run (``run_box(..., stage2=True)`` forces them with the switches off, for tests).
* kappa_b = beta/2 + beta_e eta_e/2 + beta_i eta_i/2 (beta_e = beta tau/(1+tau), beta_i = beta/(1+tau)), so
  d ln B/dx = d kappa_b (pressure balance; the kernel's -eps_b_over_eps_n).
* Electrons (``em``): generalised potential psi = <phi>_ring - s tau <<db>>_disc, db = delta B_par / B;
  E_psi = <E>_ring + tau (rho/rho_e^2) <db n>_ring at the same ring points (one more grid gather per point);
  dX/dt = E_psi,y, dY/dt = -E_psi,x - s tau d kappa_b, dw/dt = (1 - w) d [1 + eta_e (s - 1) + s kappa_b] E_psi,y.
  Pbar_e = sum w s (disc average) from three ring deposits w s (1, cos 2 th, sin 2 th)/N (2 J_1/x = J_0 + J_2);
  ring points from ring_error(N - 2, x) <= ring_tol.  Field, per mode, 2 x 2 (``em_tables``):
  [k^2 lam^2 + 1 - G0] phi/tau + G01 db = n_i - Nbar_e,  -(beta_e/2) G01 phi/tau + (1 + beta_e G01) db =
  -(beta_e/2) Pbar_e, G0 = Gamma_0(k^2 rho_e^2), G01 = Gamma_0 - Gamma_1; both right sides over S^2 and db
  gathered through the same CIC shape as E.  Without ``em`` db = 0 and E_psi = <E>_ring.
* Ions (full orbit) feel E = -grad phi only.  ``ion_grad_b`` (section 4 as amended 2026-12-10, e7a970f): a
  sixth marker row xi, the distance along x from the marker's CURRENT guiding centre, eps = d kappa_b:
  d xi/dt = v_x - E_y (linear: v_x; never wrapped), dv/dt = E + (1 + eps xi) v x z,
  xi(0) = [-1 + sqrt(1 - 2 eps v_y(0))]/eps (so v_y + xi + eps xi^2/2 = 0), a divergence-free flow whose
  unperturbed orbit is that of a true field 1 + eps xi, drifting at +y eps v_perp^2/2, with the field at the
  guiding centre 1 however far the marker travels.  Weight (corrected 19:20, 86b689d; the equilibrium is a
  function of the anchor x - xi, which moves at E_y): dw/dt = (1 - w){d [1 + eta_i (v^2/2 - 1)] E_y + E . v}.
  ``ion_orbit="kernel"`` (diagnostic, linear runs with ion_grad_b only): the kernel's ion orbit, a uniform
  field with an explicit drift dy/dt = v_y + (eps/2) v^2 and dw/dt = d [1 + eta_i (v^2/2 - 1)] E_y + E . v
  + (eps/2) v^2 E_y (the work done on the drift).
* ``k_cut_abs``: the circular cut at this k rho_i instead of k_cut_frac x Nyquist.
* Caveat kept from the kernel: ion currents are neglected in the electromagnetic terms (only the electrons'
  perpendicular pressure enters db).  That is of order m_e/m_i at the short-wave peak but a few per cent at
  k rho_i 2 to 3 (the ions' Gamma_0 - Gamma_1 against the electrons'); the box copies the kernel so that the
  two can be compared.
* Diagnostics with the stage-2 kernels: the electron flux is the guiding-centre flux of E_psi; the field
  energy ``W`` is still the electrostatic part only; ``extra["db_rms"]`` and ``extra["db_modes"]`` hold db;
  ``extra["gamma_e_db"]`` and ``extra["q_e_db"]`` the db part of the electron particle and energy fluxes.

No side effects at import beyond defining Warp kernels.  ``run_box(cfg)`` returns a ``BoxResult``.
"""

from __future__ import annotations

import math
import time
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Callable

import numpy as np
import warp as wp
from scipy.special import ive, jv

MASS_RATIO_D = 3670.48

_N_STRIPES = 16
_WARP_INITIALIZED = False


def _ensure_warp_init() -> None:
    global _WARP_INITIALIZED
    if not _WARP_INITIALIZED:
        wp.config.quiet = True
        wp.init()
        _WARP_INITIALIZED = True


def default_device() -> str:
    _ensure_warp_init()
    return "cuda:0" if wp.is_cuda_available() else "cpu"


# ---------------------------------------------------------------------------------------------
# configuration
# ---------------------------------------------------------------------------------------------

@dataclass(frozen=True)
class BoxConfig:
    d: float                                  # rho_i / L_n
    lx: float                                 # box length along x (gradient), rho_i
    ly: float                                 # box length along y (drift), rho_i
    nx: int
    ny: int
    n_ion: int                                # ion markers
    n_ele: int                                # electron markers
    t_end: float                              # 1/Omega_i
    tau: float = 1.0                          # T_e / T_i
    beta: float = 0.0                         # total beta
    sigma: float = 2.0                        # omega_pe^2 / omega_ce^2
    mass_ratio: float = MASS_RATIO_D
    dt_lh: float = 0.2                        # omega_lh dt with omega_lh = sqrt(M) Omega_i
    linear: bool = False
    k_cut_frac: float = 2.0 / 3.0             # circular cut at this fraction of the smaller axis Nyquist k
    modes: tuple[tuple[int, int], ...] | None = None   # keep only these (mx, my) (and their conjugates)
    shape_correction: bool = True
    ring_tol: float = 0.01
    ring_nmax: int = 64
    seed_mode: tuple[int, int] | None = None  # ion weight seed A cos(kx x + ky y)
    seed_amp: float = 1e-4
    seed_noise: float = 0.0                   # ion weight seed: noise * N(0, 1) per marker
    rng_seed: int = 1
    diag_every: int = 20                      # steps between diagnostics
    track_modes: tuple[tuple[int, int], ...] = ()
    w2_flag: float = 0.1
    zero_ky0: bool = False                    # remove the k_y = 0 components of phi in every field solve
    # stage 2 (notes/t145_stage2_spec.md); the defaults reproduce stage 1 bit for bit
    em: bool = False                          # delta B_par: 2 x 2 field solve, generalised potential for electrons
    ion_grad_b: bool = False                  # ion grad-B drift (per-marker distance xi from the guiding centre)
    eta_e: float = 0.0                        # d ln T_e / d ln n
    eta_i: float = 0.0                        # d ln T_i / d ln n
    k_cut_abs: float | None = None            # circular cut at this k rho_i (instead of k_cut_frac x Nyquist)
    ion_orbit: str = "true"                   # "kernel": diagnostic circle-plus-drift ion orbit (linear runs only)
    # T-150 speed: single-precision grids (deposit, stripes, fields, ring arithmetic; markers and the spectral solve
    # stay double; stage-2 kernels only) and the number of deposit stripes (None: 16 in double, which reproduces the
    # earlier code exactly, and 4 with grid_fp32, the fastest of 4, 8, 16 at set-ups A and B of T-150)
    grid_fp32: bool = False
    n_stripes: int | None = None
    # T-153: density ripple diagnostic (extra["ripple"]): rms delta n_i / n_0 and delta n_e / n_0 (particle density,
    # N_bar_e + (1 - Gamma_0) e phi / T_e + G01 db) over the kept modes, inside the k rho_e window, and by |k| and k_y
    ripple_diag: bool = False
    ripple_window_kre: tuple[float, float] = (0.11, 0.78)

    @property
    def rho_e(self) -> float:
        return math.sqrt(self.tau / self.mass_ratio)

    @property
    def lambda_de2(self) -> float:
        return self.rho_e ** 2 / self.sigma

    @property
    def dt(self) -> float:
        return self.dt_lh / math.sqrt(self.mass_ratio)

    @property
    def n_steps(self) -> int:
        return int(math.ceil(self.t_end / self.dt - 1e-9))

    @property
    def k_cut(self) -> float:
        if self.k_cut_abs is not None:
            return float(self.k_cut_abs)
        k_nyq = min(math.pi * self.nx / self.lx, math.pi * self.ny / self.ly)
        return self.k_cut_frac * k_nyq

    @property
    def beta_e(self) -> float:
        return self.beta * self.tau / (1.0 + self.tau)

    @property
    def beta_i(self) -> float:
        return self.beta / (1.0 + self.tau)

    @property
    def kappa_b(self) -> float:
        """d ln B / dx = d kappa_b (pressure balance; the kernel's -eps_b_over_eps_n)."""
        return self.beta / 2.0 + self.beta_e * self.eta_e / 2.0 + self.beta_i * self.eta_i / 2.0

    @property
    def stage2(self) -> bool:
        """True when a stage-2 physics switch is on (the stage-2 kernels run); k_cut_abs alone is not one."""
        return bool(self.em or self.ion_grad_b or self.eta_e != 0.0 or self.eta_i != 0.0)

    def to_dict(self) -> dict:
        out = asdict(self)
        out["modes"] = None if self.modes is None else [list(m) for m in self.modes]
        out["track_modes"] = [list(m) for m in self.track_modes]
        out["seed_mode"] = None if self.seed_mode is None else list(self.seed_mode)
        return out


# ---------------------------------------------------------------------------------------------
# ring point count
# ---------------------------------------------------------------------------------------------

def ring_error(n: int, x: np.ndarray | float) -> np.ndarray:
    """Bound on |ring average - J_0(x)| for an n-point ring: 2 sum_m |J_{m n}(x)|."""
    x = np.asarray(x, dtype=float)
    return 2.0 * sum(np.abs(jv(m * n, x)) for m in range(1, 6))


def ring_points_needed(x: np.ndarray | float, tol: float = 0.01, n_min: int = 4, n_max: int = 64,
                       shift: int = 0) -> np.ndarray:
    """Smallest N (>= n_min) whose ring average equals J_0 within ``tol`` at argument x (array).  With
    ``shift`` s the test is ring_error(N - s, x) <= tol: s = 2 makes the J_1- and J_2-weighted ring sums of the
    electromagnetic electrons accurate as well (their aliases sit at orders N - 1 and N - 2)."""
    x = np.atleast_1d(np.asarray(x, dtype=float))
    out = np.full(x.shape, n_max, dtype=np.int32)
    todo = np.ones(x.shape, dtype=bool)
    for n in range(n_min, n_max + 1):
        ok = todo & (ring_error(n - shift, x) <= tol)
        out[ok] = n
        todo &= ~ok
        if not todo.any():
            break
    return out


def ring_average_plane_wave(k: float, r: float, n: int, psi: float = 0.3, phase0: float = 0.0) -> float:
    """Ring average of cos(k r cos(theta - psi)) over n points (the quantity the box uses)."""
    th = phase0 + 2.0 * math.pi * np.arange(n) / n
    return float(np.mean(np.cos(k * r * np.cos(th - psi))))


# ---------------------------------------------------------------------------------------------
# field response (host side)
# ---------------------------------------------------------------------------------------------

def wavenumbers(cfg: BoxConfig) -> tuple[np.ndarray, np.ndarray]:
    """kx (half spectrum, nx//2+1) and ky (full, ny) arrays in 1/rho_i."""
    nhx = cfg.nx // 2 + 1
    kx = 2.0 * math.pi * np.arange(nhx) / cfg.lx
    my = np.fft.fftfreq(cfg.ny, d=1.0 / cfg.ny)
    ky = 2.0 * math.pi * my / cfg.ly
    return kx, ky


def response_table(cfg: BoxConfig) -> np.ndarray:
    """G[my, mx] with phi_hat (T_i/e) = G * (n_i_hat - n_e_hat), shape (ny, nx//2+1)."""
    kx, ky = wavenumbers(cfg)
    KX, KY = np.meshgrid(kx, ky)
    k2 = KX ** 2 + KY ** 2
    denom = k2 * cfg.lambda_de2 + 1.0 - ive(0, k2 * cfg.rho_e ** 2)
    with np.errstate(divide="ignore"):
        g = cfg.tau / denom
    mask = (k2 > 0.0) & (np.sqrt(k2) <= cfg.k_cut * (1.0 + 1e-12))
    # Nyquist columns/rows are never kept
    mask[:, -1] &= (cfg.nx % 2 == 1)
    if cfg.ny % 2 == 0:
        mask[cfg.ny // 2, :] = False
    if cfg.zero_ky0:
        # flows removed: phi has no k_y = 0 part (row m_y = 0), so neither do E, the orbits or the drive,
        # in every stage of every step (the field solve is the only source of E)
        mask[0, :] = False
    if cfg.modes is not None:
        keep = np.zeros_like(mask)
        for mx, my in cfg.modes:
            if mx < 0:
                mx, my = -mx, -my
            keep[my % cfg.ny, mx] = True
            if mx == 0:
                keep[(-my) % cfg.ny, 0] = True
        mask &= keep
    if cfg.shape_correction:
        dx, dy = cfg.lx / cfg.nx, cfg.ly / cfg.ny
        s = np.sinc(KX * dx / (2 * math.pi)) ** 2 * np.sinc(KY * dy / (2 * math.pi)) ** 2
        g = g / (s * s)
    g = np.where(mask, g, 0.0)
    return g


def em_tables(cfg: BoxConfig) -> dict[str, np.ndarray]:
    """Tables of the electromagnetic 2 x 2 field solve (spec section 3), shape (ny, nx//2+1) each.

    Per mode, with b_e = k^2 rho_e^2, G0 = Gamma_0(b_e), G01 = Gamma_0(b_e) - Gamma_1(b_e), D1 = k^2 lambda^2 +
    1 - G0, a = (beta_e/2) G01, c = 1 + beta_e G01, det = D1 c + G01 a:
        D1 phi/tau + G01 db = (n_i - Nbar_e)/S^2,   -a phi/tau + c db = -(beta_e/2) Pbar_e/S^2
    solved as phi = gn (n_i - Nbar_e) + gp Pbar_e, db = hn (n_i - Nbar_e) + hp Pbar_e.  c2, s2 are cos 2 theta_k
    and sin 2 theta_k (Pbar_k = A_k - c2 C_k - s2 S_k).  The kept-mode mask is response_table's."""
    kx, ky = wavenumbers(cfg)
    KX, KY = np.meshgrid(kx, ky)
    k2 = KX ** 2 + KY ** 2
    mask = response_table(cfg) != 0.0
    be = k2 * cfg.rho_e ** 2
    g0 = ive(0, be)
    g01 = ive(0, be) - ive(1, be)
    d1 = k2 * cfg.lambda_de2 + 1.0 - g0
    a = 0.5 * cfg.beta_e * g01
    c = 1.0 + cfg.beta_e * g01
    det = d1 * c + g01 * a
    if cfg.shape_correction:
        dx, dy = cfg.lx / cfg.nx, cfg.ly / cfg.ny
        sh = np.sinc(KX * dx / (2 * math.pi)) ** 2 * np.sinc(KY * dy / (2 * math.pi)) ** 2
    else:
        sh = np.ones_like(k2)
    with np.errstate(divide="ignore", invalid="ignore"):       # k = 0 (det 0 at beta 0) is masked below
        q = 1.0 / (det * sh * sh)
        c2 = np.where(k2 > 0.0, (KX ** 2 - KY ** 2) / k2, 0.0)
        s2 = np.where(k2 > 0.0, 2.0 * KX * KY / k2, 0.0)
        out = {"gn": cfg.tau * c * q, "gp": cfg.tau * g01 * 0.5 * cfg.beta_e * q,
               "hn": a * q, "hp": -d1 * 0.5 * cfg.beta_e * q}
    out = {k: np.where(mask, v, 0.0) for k, v in out.items()}
    out["c2"] = c2
    out["s2"] = s2
    out["det"] = np.where(mask, det, 0.0)
    return out


# ---------------------------------------------------------------------------------------------
# Warp kernels
# ---------------------------------------------------------------------------------------------

@wp.func
def _wrap_index(j: int, n: int) -> int:
    """j mod n in [0, n) without an integer division (j is at most a few boxes outside [0, n))."""
    jj = j
    while jj < 0:
        jj += n
    while jj >= n:
        jj -= n
    return jj


@wp.func
def _gather_e(ex: wp.array2d(dtype=wp.float64), ey: wp.array2d(dtype=wp.float64),
              x: wp.float64, y: wp.float64, inv_dx: wp.float64, inv_dy: wp.float64, nx: int, ny: int):
    px = x * inv_dx
    py = y * inv_dy
    fx0 = wp.floor(px)
    fy0 = wp.floor(py)
    fx = px - fx0
    fy = py - fy0
    i0 = _wrap_index(int(fx0), nx)
    j0 = _wrap_index(int(fy0), ny)
    i1 = i0 + 1
    if i1 >= nx:
        i1 = 0
    j1 = j0 + 1
    if j1 >= ny:
        j1 = 0
    one = wp.float64(1.0)
    w00 = (one - fx) * (one - fy)
    w10 = fx * (one - fy)
    w01 = (one - fx) * fy
    w11 = fx * fy
    gx = w00 * ex[j0, i0] + w10 * ex[j0, i1] + w01 * ex[j1, i0] + w11 * ex[j1, i1]
    gy = w00 * ey[j0, i0] + w10 * ey[j0, i1] + w01 * ey[j1, i0] + w11 * ey[j1, i1]
    return wp.vec2d(gx, gy)


@wp.func
def _gather_e_db(ex: wp.array2d(dtype=wp.float64), ey: wp.array2d(dtype=wp.float64),
                 db: wp.array2d(dtype=wp.float64),
                 x: wp.float64, y: wp.float64, inv_dx: wp.float64, inv_dy: wp.float64, nx: int, ny: int):
    """Cloud-in-cell gather of (E_x, E_y, db) at one point (one set of weights)."""
    px = x * inv_dx
    py = y * inv_dy
    fx0 = wp.floor(px)
    fy0 = wp.floor(py)
    fx = px - fx0
    fy = py - fy0
    i0 = _wrap_index(int(fx0), nx)
    j0 = _wrap_index(int(fy0), ny)
    i1 = i0 + 1
    if i1 >= nx:
        i1 = 0
    j1 = j0 + 1
    if j1 >= ny:
        j1 = 0
    one = wp.float64(1.0)
    w00 = (one - fx) * (one - fy)
    w10 = fx * (one - fy)
    w01 = (one - fx) * fy
    w11 = fx * fy
    gx = w00 * ex[j0, i0] + w10 * ex[j0, i1] + w01 * ex[j1, i0] + w11 * ex[j1, i1]
    gy = w00 * ey[j0, i0] + w10 * ey[j0, i1] + w01 * ey[j1, i0] + w11 * ey[j1, i1]
    gb = w00 * db[j0, i0] + w10 * db[j0, i1] + w01 * db[j1, i0] + w11 * db[j1, i1]
    return wp.vec3d(gx, gy, gb)


@wp.func
def _deposit4(rho: wp.array3d(dtype=wp.float64), pa: wp.array3d(dtype=wp.float64),
              pc: wp.array3d(dtype=wp.float64), ps: wp.array3d(dtype=wp.float64), stripe: int,
              x: wp.float64, y: wp.float64, v0: wp.float64, va: wp.float64, vc: wp.float64, vs: wp.float64,
              inv_dx: wp.float64, inv_dy: wp.float64, nx: int, ny: int):
    """Cloud-in-cell deposit of four scalars at one point (one set of weights)."""
    px = x * inv_dx
    py = y * inv_dy
    fx0 = wp.floor(px)
    fy0 = wp.floor(py)
    fx = px - fx0
    fy = py - fy0
    i0 = _wrap_index(int(fx0), nx)
    j0 = _wrap_index(int(fy0), ny)
    i1 = i0 + 1
    if i1 >= nx:
        i1 = 0
    j1 = j0 + 1
    if j1 >= ny:
        j1 = 0
    one = wp.float64(1.0)
    w00 = (one - fx) * (one - fy)
    w10 = fx * (one - fy)
    w01 = (one - fx) * fy
    w11 = fx * fy
    wp.atomic_add(rho, stripe, j0, i0, v0 * w00)
    wp.atomic_add(rho, stripe, j0, i1, v0 * w10)
    wp.atomic_add(rho, stripe, j1, i0, v0 * w01)
    wp.atomic_add(rho, stripe, j1, i1, v0 * w11)
    wp.atomic_add(pa, stripe, j0, i0, va * w00)
    wp.atomic_add(pa, stripe, j0, i1, va * w10)
    wp.atomic_add(pa, stripe, j1, i0, va * w01)
    wp.atomic_add(pa, stripe, j1, i1, va * w11)
    wp.atomic_add(pc, stripe, j0, i0, vc * w00)
    wp.atomic_add(pc, stripe, j0, i1, vc * w10)
    wp.atomic_add(pc, stripe, j1, i0, vc * w01)
    wp.atomic_add(pc, stripe, j1, i1, vc * w11)
    wp.atomic_add(ps, stripe, j0, i0, vs * w00)
    wp.atomic_add(ps, stripe, j0, i1, vs * w10)
    wp.atomic_add(ps, stripe, j1, i0, vs * w01)
    wp.atomic_add(ps, stripe, j1, i1, vs * w11)


@wp.func
def _deposit(rho: wp.array3d(dtype=wp.float64), stripe: int, x: wp.float64, y: wp.float64, val: wp.float64,
             inv_dx: wp.float64, inv_dy: wp.float64, nx: int, ny: int):
    px = x * inv_dx
    py = y * inv_dy
    fx0 = wp.floor(px)
    fy0 = wp.floor(py)
    fx = px - fx0
    fy = py - fy0
    i0 = _wrap_index(int(fx0), nx)
    j0 = _wrap_index(int(fy0), ny)
    i1 = i0 + 1
    if i1 >= nx:
        i1 = 0
    j1 = j0 + 1
    if j1 >= ny:
        j1 = 0
    one = wp.float64(1.0)
    wp.atomic_add(rho, stripe, j0, i0, val * (one - fx) * (one - fy))
    wp.atomic_add(rho, stripe, j0, i1, val * fx * (one - fy))
    wp.atomic_add(rho, stripe, j1, i0, val * (one - fx) * fy)
    wp.atomic_add(rho, stripe, j1, i1, val * fx * fy)


@wp.kernel
def _deposit_ions(u: wp.array2d(dtype=wp.float64), rho: wp.array3d(dtype=wp.float64),
                  inv_dx: wp.float64, inv_dy: wp.float64, nx: int, ny: int, n_stripes: int):
    i = wp.tid()
    _deposit(rho, i % n_stripes, u[0, i], u[1, i], u[4, i], inv_dx, inv_dy, nx, ny)


@wp.kernel
def _deposit_electrons(u: wp.array2d(dtype=wp.float64), radius: wp.array(dtype=wp.float64),
                       nring: wp.array(dtype=wp.int32), phase: wp.array(dtype=wp.float64),
                       rho: wp.array3d(dtype=wp.float64),
                       inv_dx: wp.float64, inv_dy: wp.float64, nx: int, ny: int, n_stripes: int):
    i = wp.tid()
    n = nring[i]
    r = radius[i]
    val = u[2, i] / wp.float64(n)
    x = u[0, i]
    y = u[1, i]
    ph = phase[i]
    dth = wp.float64(6.283185307179586) / wp.float64(n)     # 2 pi (the float64 nearest 2 pi; exact literal)
    st = i % n_stripes
    for j in range(n):
        th = wp.float32(ph + dth * wp.float64(j))     # ring offsets: FP32 trig (error ~1e-7 r)
        _deposit(rho, st, x + r * wp.float64(wp.cos(th)), y + r * wp.float64(wp.sin(th)), val, inv_dx, inv_dy, nx, ny)


@wp.kernel
def _deposit_electrons_em(u: wp.array2d(dtype=wp.float64), s_mu: wp.array(dtype=wp.float64),
                          radius: wp.array(dtype=wp.float64),
                          nring: wp.array(dtype=wp.int32), phase: wp.array(dtype=wp.float64),
                          rho: wp.array3d(dtype=wp.float64), pa: wp.array3d(dtype=wp.float64),
                          pc: wp.array3d(dtype=wp.float64), ps: wp.array3d(dtype=wp.float64),
                          inv_dx: wp.float64, inv_dy: wp.float64, nx: int, ny: int, n_stripes: int):
    """Nbar_e (w/N at the ring points) and the three disc-average scalars w s (1, cos 2 th, sin 2 th)/N."""
    i = wp.tid()
    n = nring[i]
    r = radius[i]
    val = u[2, i] / wp.float64(n)
    vp = val * s_mu[i]
    x = u[0, i]
    y = u[1, i]
    ph = phase[i]
    dth = wp.float64(6.283185307179586) / wp.float64(n)     # 2 pi (the float64 nearest 2 pi; exact literal)
    st = i % n_stripes
    two = wp.float64(2.0)
    for j in range(n):
        th = wp.float32(ph + dth * wp.float64(j))     # ring offsets: FP32 trig (error ~1e-7 r)
        c = wp.float64(wp.cos(th))
        s = wp.float64(wp.sin(th))
        _deposit4(rho, pa, pc, ps, st, x + r * c, y + r * s, val, vp, vp * (c * c - s * s), vp * (two * c * s),
                  inv_dx, inv_dy, nx, ny)


@wp.kernel
def _reduce3(r1: wp.array3d(dtype=wp.float64), r2: wp.array3d(dtype=wp.float64), r3: wp.array3d(dtype=wp.float64),
             n_stripes: int, norm: wp.float64,
             o1: wp.array2d(dtype=wp.float64), o2: wp.array2d(dtype=wp.float64), o3: wp.array2d(dtype=wp.float64)):
    j, i = wp.tid()
    a1 = wp.float64(0.0)
    a2 = wp.float64(0.0)
    a3 = wp.float64(0.0)
    for s in range(n_stripes):
        a1 += r1[s, j, i]
        a2 += r2[s, j, i]
        a3 += r3[s, j, i]
    o1[j, i] = a1 * norm
    o2[j, i] = a2 * norm
    o3[j, i] = a3 * norm


@wp.kernel
def _dft_x_fwd3(s1: wp.array2d(dtype=wp.float64), s2: wp.array2d(dtype=wp.float64),
                s3: wp.array2d(dtype=wp.float64),
                cos_x: wp.array(dtype=wp.float64), sin_x: wp.array(dtype=wp.float64), nx: int,
                keep_col: wp.array(dtype=wp.int32),
                a1: wp.array2d(dtype=wp.vec2d), a2: wp.array2d(dtype=wp.vec2d), a3: wp.array2d(dtype=wp.vec2d)):
    l, mx = wp.tid()
    if keep_col[mx] == 0:
        # no kept mode in this column: the y transform drops it, so the partial transform is never read
        z = wp.vec2d(wp.float64(0.0), wp.float64(0.0))
        a1[l, mx] = z
        a2[l, mx] = z
        a3[l, mx] = z
        return
    r1 = wp.float64(0.0)
    i1 = wp.float64(0.0)
    r2 = wp.float64(0.0)
    i2 = wp.float64(0.0)
    r3 = wp.float64(0.0)
    i3 = wp.float64(0.0)
    q = int(0)                                   # (mx j) mod nx, kept incrementally (mx < nx)
    for j in range(nx):
        c = cos_x[q]
        s = sin_x[q]
        v1 = s1[l, j]
        v2 = s2[l, j]
        v3 = s3[l, j]
        r1 += v1 * c
        i1 -= v1 * s
        r2 += v2 * c
        i2 -= v2 * s
        r3 += v3 * c
        i3 -= v3 * s
        q += mx
        if q >= nx:
            q -= nx
    a1[l, mx] = wp.vec2d(r1, i1)
    a2[l, mx] = wp.vec2d(r2, i2)
    a3[l, mx] = wp.vec2d(r3, i3)


@wp.func
def _cmul_acc(v: wp.vec2d, c: wp.float64, s: wp.float64):
    """(v.x + i v.y)(c - i s)."""
    return wp.vec2d(v[0] * c + v[1] * s, v[1] * c - v[0] * s)


@wp.kernel
def _dft_y_fwd_solve_em(a_i: wp.array2d(dtype=wp.vec2d), a_e: wp.array2d(dtype=wp.vec2d),
                        a_pa: wp.array2d(dtype=wp.vec2d), a_pc: wp.array2d(dtype=wp.vec2d),
                        a_ps: wp.array2d(dtype=wp.vec2d),
                        cos_y: wp.array(dtype=wp.float64), sin_y: wp.array(dtype=wp.float64), ny: int,
                        inv_n: wp.float64, gn: wp.array2d(dtype=wp.float64), gp: wp.array2d(dtype=wp.float64),
                        hn: wp.array2d(dtype=wp.float64), hp: wp.array2d(dtype=wp.float64),
                        c2: wp.array2d(dtype=wp.float64), s2: wp.array2d(dtype=wp.float64),
                        kx: wp.array(dtype=wp.float64), ky: wp.array(dtype=wp.float64),
                        keep: wp.array2d(dtype=wp.int32),
                        ni_hat: wp.array2d(dtype=wp.vec2d), ne_hat: wp.array2d(dtype=wp.vec2d),
                        pe_hat: wp.array2d(dtype=wp.vec2d), phi_hat: wp.array2d(dtype=wp.vec2d),
                        db_hat: wp.array2d(dtype=wp.vec2d),
                        exh: wp.array2d(dtype=wp.vec2d), eyh: wp.array2d(dtype=wp.vec2d)):
    """Forward DFT along y of the five sources, Pbar = A - c2 C - s2 S, then the 2 x 2 solve (em_tables).
    Modes outside the kept set (keep = 0, the tables' mask) are not transformed: every output is zero there."""
    my, mx = wp.tid()
    zi = wp.vec2d(wp.float64(0.0), wp.float64(0.0))
    if keep[my, mx] == 0:
        ni_hat[my, mx] = zi
        ne_hat[my, mx] = zi
        pe_hat[my, mx] = zi
        phi_hat[my, mx] = zi
        db_hat[my, mx] = zi
        exh[my, mx] = zi
        eyh[my, mx] = zi
        return
    ze = wp.vec2d(wp.float64(0.0), wp.float64(0.0))
    za = wp.vec2d(wp.float64(0.0), wp.float64(0.0))
    zc = wp.vec2d(wp.float64(0.0), wp.float64(0.0))
    zs = wp.vec2d(wp.float64(0.0), wp.float64(0.0))
    q = int(0)                                   # (my l) mod ny, kept incrementally (my < ny)
    for l in range(ny):
        c = cos_y[q]
        s = sin_y[q]
        zi += _cmul_acc(a_i[l, mx], c, s)
        ze += _cmul_acc(a_e[l, mx], c, s)
        za += _cmul_acc(a_pa[l, mx], c, s)
        zc += _cmul_acc(a_pc[l, mx], c, s)
        zs += _cmul_acc(a_ps[l, mx], c, s)
        q += my
        if q >= ny:
            q -= ny
    ni = zi * inv_n
    ne = ze * inv_n
    pe = (za - c2[my, mx] * zc - s2[my, mx] * zs) * inv_n
    ni_hat[my, mx] = ni
    ne_hat[my, mx] = ne
    pe_hat[my, mx] = pe
    dn = ni - ne
    phi = gn[my, mx] * dn + gp[my, mx] * pe
    dbv = hn[my, mx] * dn + hp[my, mx] * pe
    phi_hat[my, mx] = phi
    db_hat[my, mx] = dbv
    k_x = kx[mx]
    k_y = ky[my]
    exh[my, mx] = wp.vec2d(k_x * phi[1], -k_x * phi[0])
    eyh[my, mx] = wp.vec2d(k_y * phi[1], -k_y * phi[0])


@wp.kernel
def _dft_y_inv1(fh: wp.array2d(dtype=wp.vec2d), cos_y: wp.array(dtype=wp.float64),
                sin_y: wp.array(dtype=wp.float64), ny: int, keep: wp.array2d(dtype=wp.int32),
                bf: wp.array2d(dtype=wp.vec2d)):
    l, mx = wp.tid()
    rr = wp.float64(0.0)
    ii = wp.float64(0.0)
    q = int(0)                                   # (my l) mod ny, kept incrementally (l < ny)
    for my in range(ny):
        qq = q
        q += l
        if q >= ny:
            q -= ny
        if keep[my, mx] == 0:                    # fh is zero outside the kept set
            continue
        c = cos_y[qq]
        s = sin_y[qq]
        v = fh[my, mx]
        rr += v[0] * c - v[1] * s
        ii += v[1] * c + v[0] * s
    bf[l, mx] = wp.vec2d(rr, ii)


@wp.kernel
def _dft_x_inv1(bf: wp.array2d(dtype=wp.vec2d), cos_x: wp.array(dtype=wp.float64),
                sin_x: wp.array(dtype=wp.float64), nx: int, nhx: int, keep_col: wp.array(dtype=wp.int32),
                f: wp.array2d(dtype=wp.float64)):
    l, j = wp.tid()
    a = wp.float64(0.0)
    q = int(0)                                   # (mx j) mod nx, kept incrementally (j < nx)
    for mx in range(nhx):
        qq = q
        q += j
        if q >= nx:
            q -= nx
        if keep_col[mx] == 0:                    # no kept mode in this column: bf is zero there
            continue
        c = cos_x[qq]
        s = sin_x[qq]
        w = wp.float64(2.0)
        if mx == 0 or 2 * mx == nx:
            w = wp.float64(1.0)
        v = bf[l, mx]
        a += w * (v[0] * c - v[1] * s)
    f[l, j] = a


@wp.kernel
def _reduce_sources(rho_i: wp.array3d(dtype=wp.float64), rho_e: wp.array3d(dtype=wp.float64),
                    n_stripes: int, norm_i: wp.float64, norm_e: wp.float64,
                    src_i: wp.array2d(dtype=wp.float64), src_e: wp.array2d(dtype=wp.float64)):
    j, i = wp.tid()
    ai = wp.float64(0.0)
    ae = wp.float64(0.0)
    for s in range(n_stripes):
        ai += rho_i[s, j, i]
        ae += rho_e[s, j, i]
    src_i[j, i] = ai * norm_i
    src_e[j, i] = ae * norm_e


@wp.kernel
def _dft_x_fwd(src_i: wp.array2d(dtype=wp.float64), src_e: wp.array2d(dtype=wp.float64),
               cos_x: wp.array(dtype=wp.float64), sin_x: wp.array(dtype=wp.float64), nx: int,
               keep_col: wp.array(dtype=wp.int32),
               a_i: wp.array2d(dtype=wp.vec2d), a_e: wp.array2d(dtype=wp.vec2d)):
    """a[l, mx] = sum_j src[l, j] exp(-i 2 pi mx j / nx) (zero in columns with no kept mode, never read)."""
    l, mx = wp.tid()
    ri = wp.float64(0.0)
    ii = wp.float64(0.0)
    re = wp.float64(0.0)
    ie = wp.float64(0.0)
    if keep_col[mx] == 0:
        a_i[l, mx] = wp.vec2d(ri, ii)
        a_e[l, mx] = wp.vec2d(re, ie)
        return
    q = int(0)                                   # (mx j) mod nx, kept incrementally (mx < nx)
    for j in range(nx):
        c = cos_x[q]
        s = sin_x[q]
        vi = src_i[l, j]
        ve = src_e[l, j]
        ri += vi * c
        ii -= vi * s
        re += ve * c
        ie -= ve * s
        q += mx
        if q >= nx:
            q -= nx
    a_i[l, mx] = wp.vec2d(ri, ii)
    a_e[l, mx] = wp.vec2d(re, ie)


@wp.kernel
def _dft_y_fwd_solve(a_i: wp.array2d(dtype=wp.vec2d), a_e: wp.array2d(dtype=wp.vec2d),
                     cos_y: wp.array(dtype=wp.float64), sin_y: wp.array(dtype=wp.float64), ny: int,
                     inv_n: wp.float64, g: wp.array2d(dtype=wp.float64),
                     kx: wp.array(dtype=wp.float64), ky: wp.array(dtype=wp.float64),
                     keep: wp.array2d(dtype=wp.int32),
                     ni_hat: wp.array2d(dtype=wp.vec2d), ne_hat: wp.array2d(dtype=wp.vec2d),
                     phi_hat: wp.array2d(dtype=wp.vec2d),
                     exh: wp.array2d(dtype=wp.vec2d), eyh: wp.array2d(dtype=wp.vec2d)):
    """Forward DFT along y, then phi_hat = G (n_i - n_e), E_hat = -i k phi_hat.  Modes outside the kept set
    (keep = 0, the mask of G) are not transformed: every output is zero there."""
    my, mx = wp.tid()
    ri = wp.float64(0.0)
    ii = wp.float64(0.0)
    re = wp.float64(0.0)
    ie = wp.float64(0.0)
    if keep[my, mx] == 0:
        z = wp.vec2d(ri, ii)
        ni_hat[my, mx] = z
        ne_hat[my, mx] = z
        phi_hat[my, mx] = z
        exh[my, mx] = z
        eyh[my, mx] = z
        return
    q = int(0)                                   # (my l) mod ny, kept incrementally (my < ny)
    for l in range(ny):
        c = cos_y[q]
        s = sin_y[q]
        vi = a_i[l, mx]
        ve = a_e[l, mx]
        # (v.x + i v.y)(c - i s)
        ri += vi[0] * c + vi[1] * s
        ii += vi[1] * c - vi[0] * s
        re += ve[0] * c + ve[1] * s
        ie += ve[1] * c - ve[0] * s
        q += my
        if q >= ny:
            q -= ny
    ni = wp.vec2d(ri * inv_n, ii * inv_n)
    ne = wp.vec2d(re * inv_n, ie * inv_n)
    ni_hat[my, mx] = ni
    ne_hat[my, mx] = ne
    gg = g[my, mx]
    pr = gg * (ni[0] - ne[0])
    pi = gg * (ni[1] - ne[1])
    phi_hat[my, mx] = wp.vec2d(pr, pi)
    # -i k (pr + i pi) = k pi - i k pr
    k_x = kx[mx]
    k_y = ky[my]
    exh[my, mx] = wp.vec2d(k_x * pi, -k_x * pr)
    eyh[my, mx] = wp.vec2d(k_y * pi, -k_y * pr)


@wp.kernel
def _dft_y_inv(exh: wp.array2d(dtype=wp.vec2d), eyh: wp.array2d(dtype=wp.vec2d),
               cos_y: wp.array(dtype=wp.float64), sin_y: wp.array(dtype=wp.float64), ny: int,
               keep: wp.array2d(dtype=wp.int32),
               bx: wp.array2d(dtype=wp.vec2d), by: wp.array2d(dtype=wp.vec2d)):
    """b[l, mx] = sum_my E_hat[my, mx] exp(+i 2 pi my l / ny) (E_hat is zero outside the kept set: skipped)."""
    l, mx = wp.tid()
    rx = wp.float64(0.0)
    ix = wp.float64(0.0)
    ry = wp.float64(0.0)
    iy = wp.float64(0.0)
    q = int(0)                                   # (my l) mod ny, kept incrementally (l < ny)
    for my in range(ny):
        qq = q
        q += l
        if q >= ny:
            q -= ny
        if keep[my, mx] == 0:
            continue
        c = cos_y[qq]
        s = sin_y[qq]
        vx = exh[my, mx]
        vy = eyh[my, mx]
        rx += vx[0] * c - vx[1] * s
        ix += vx[1] * c + vx[0] * s
        ry += vy[0] * c - vy[1] * s
        iy += vy[1] * c + vy[0] * s
    bx[l, mx] = wp.vec2d(rx, ix)
    by[l, mx] = wp.vec2d(ry, iy)


@wp.kernel
def _dft_x_inv(bx: wp.array2d(dtype=wp.vec2d), by: wp.array2d(dtype=wp.vec2d),
               cos_x: wp.array(dtype=wp.float64), sin_x: wp.array(dtype=wp.float64), nx: int, nhx: int,
               keep_col: wp.array(dtype=wp.int32),
               ex: wp.array2d(dtype=wp.float64), ey: wp.array2d(dtype=wp.float64)):
    """E[l, j] = sum_mx c_mx Re(b[l, mx] exp(+i 2 pi mx j / nx)), c = 1 at mx = 0 (and nx/2), else 2
    (columns with no kept mode, where b is zero, are skipped)."""
    l, j = wp.tid()
    ax = wp.float64(0.0)
    ay = wp.float64(0.0)
    q = int(0)                                   # (mx j) mod nx, kept incrementally (j < nx)
    for mx in range(nhx):
        qq = q
        q += j
        if q >= nx:
            q -= nx
        if keep_col[mx] == 0:
            continue
        c = cos_x[qq]
        s = sin_x[qq]
        f = wp.float64(2.0)
        if mx == 0 or 2 * mx == nx:
            f = wp.float64(1.0)
        vx = bx[l, mx]
        vy = by[l, mx]
        ax += f * (vx[0] * c - vx[1] * s)
        ay += f * (vy[0] * c - vy[1] * s)
    ex[l, j] = ax
    ey[l, j] = ay


@wp.kernel
def _stage_ions(u0: wp.array2d(dtype=wp.float64), us: wp.array2d(dtype=wp.float64),
                acc: wp.array2d(dtype=wp.float64),
                ex: wp.array2d(dtype=wp.float64), ey: wp.array2d(dtype=wp.float64),
                inv_dx: wp.float64, inv_dy: wp.float64, nx: int, ny: int, lx: wp.float64, ly: wp.float64,
                d: wp.float64, dt: wp.float64, stage: int, linear: int):
    i = wp.tid()
    x = us[0, i]
    y = us[1, i]
    vx = us[2, i]
    vy = us[3, i]
    w = us[4, i]
    e = _gather_e(ex, ey, x, y, inv_dx, inv_dy, nx, ny)
    fac = wp.float64(1.0) - w
    r2 = e[0] + vy
    r3 = e[1] - vx
    if linear != 0:
        fac = wp.float64(1.0)
        r2 = vy
        r3 = -vx
    r4 = fac * (d * e[1] + e[0] * vx + e[1] * vy)
    # classical RK4: b = (1/6, 1/3, 1/3, 1/6), c = (0, 1/2, 1/2, 1)
    b = wp.float64(1.0) / wp.float64(3.0)     # exact in FP64 (a folded literal may be emitted in FP32)
    if stage == 0 or stage == 3:
        b = wp.float64(1.0) / wp.float64(6.0)
    a0 = b * vx
    a1 = b * vy
    a2 = b * r2
    a3 = b * r3
    a4 = b * r4
    if stage > 0:
        a0 += acc[0, i]
        a1 += acc[1, i]
        a2 += acc[2, i]
        a3 += acc[3, i]
        a4 += acc[4, i]
    if stage < 3:
        acc[0, i] = a0
        acc[1, i] = a1
        acc[2, i] = a2
        acc[3, i] = a3
        acc[4, i] = a4
        c = wp.float64(0.5) * dt
        if stage == 2:
            c = dt
        us[0, i] = u0[0, i] + c * vx
        us[1, i] = u0[1, i] + c * vy
        us[2, i] = u0[2, i] + c * r2
        us[3, i] = u0[3, i] + c * r3
        us[4, i] = u0[4, i] + c * r4
    else:
        nxp = u0[0, i] + dt * a0
        nyp = u0[1, i] + dt * a1
        nxp = nxp - lx * wp.floor(nxp / lx)
        nyp = nyp - ly * wp.floor(nyp / ly)
        n2 = u0[2, i] + dt * a2
        n3 = u0[3, i] + dt * a3
        n4 = u0[4, i] + dt * a4
        u0[0, i] = nxp
        u0[1, i] = nyp
        u0[2, i] = n2
        u0[3, i] = n3
        u0[4, i] = n4
        us[0, i] = nxp
        us[1, i] = nyp
        us[2, i] = n2
        us[3, i] = n3
        us[4, i] = n4


@wp.kernel
def _stage_ions2(u0: wp.array2d(dtype=wp.float64), us: wp.array2d(dtype=wp.float64),
                 acc: wp.array2d(dtype=wp.float64),
                 ex: wp.array2d(dtype=wp.float64), ey: wp.array2d(dtype=wp.float64),
                 inv_dx: wp.float64, inv_dy: wp.float64, nx: int, ny: int, lx: wp.float64, ly: wp.float64,
                 d: wp.float64, gb: wp.float64, eta_i: wp.float64, dt: wp.float64, stage: int, linear: int,
                 korb: int):
    """Stage-2 ions, markers (x, y, v_x, v_y, w, xi), spec section 4 as corrected 2026-12-10 19:20 (86b689d): xi is
    the distance from the CURRENT guiding centre, eps = gb = d kappa_b (0 without the ion grad-B drift):
    dv/dt = E + (1 + eps xi) v x z, d xi/dt = v_x - E_y (linear: v_x; never wrapped),
    dw/dt = (1 - w){d [1 + eta_i (v^2/2 - 1)] E_y + E . v} (the equilibrium is a function of the anchor x - xi).
    korb = 1 (diagnostic, linear only): the kernel's orbit, uniform field plus an explicit drift,
    dy/dt = v_y + (eps/2) v^2, dv/dt = v x z, dw/dt = d [1 + eta_i (v^2/2 - 1)] E_y + E . v + (eps/2) v^2 E_y."""
    i = wp.tid()
    x = us[0, i]
    y = us[1, i]
    vx = us[2, i]
    vy = us[3, i]
    w = us[4, i]
    xi = us[5, i]
    e = _gather_e(ex, ey, x, y, inv_dx, inv_dy, nx, ny)
    one = wp.float64(1.0)
    f = one + gb * xi
    fac = one - w
    r2 = e[0] + f * vy
    r3 = e[1] - f * vx
    r5 = vx - e[1]
    if linear != 0:
        fac = one
        r2 = f * vy
        r3 = -f * vx
        r5 = vx
    en = wp.float64(0.5) * (vx * vx + vy * vy)
    r4 = fac * (d * (one + eta_i * (en - one)) * e[1] + e[0] * vx + e[1] * vy)
    r1 = vy
    if korb != 0:                                  # kernel orbit (linear only): circle plus explicit drift
        r1 = vy + gb * en
        r2 = vy
        r3 = -vx
        r4 = d * (one + eta_i * (en - one)) * e[1] + e[0] * vx + e[1] * vy + gb * en * e[1]
    b = wp.float64(1.0) / wp.float64(3.0)
    if stage == 0 or stage == 3:
        b = wp.float64(1.0) / wp.float64(6.0)
    a0 = b * vx
    a1 = b * r1
    a2 = b * r2
    a3 = b * r3
    a4 = b * r4
    a5 = b * r5
    if stage > 0:
        a0 += acc[0, i]
        a1 += acc[1, i]
        a2 += acc[2, i]
        a3 += acc[3, i]
        a4 += acc[4, i]
        a5 += acc[5, i]
    if stage < 3:
        acc[0, i] = a0
        acc[1, i] = a1
        acc[2, i] = a2
        acc[3, i] = a3
        acc[4, i] = a4
        acc[5, i] = a5
        c = wp.float64(0.5) * dt
        if stage == 2:
            c = dt
        us[0, i] = u0[0, i] + c * vx
        us[1, i] = u0[1, i] + c * r1
        us[2, i] = u0[2, i] + c * r2
        us[3, i] = u0[3, i] + c * r3
        us[4, i] = u0[4, i] + c * r4
        us[5, i] = u0[5, i] + c * r5
    else:
        nxp = u0[0, i] + dt * a0
        nyp = u0[1, i] + dt * a1
        nxp = nxp - lx * wp.floor(nxp / lx)
        nyp = nyp - ly * wp.floor(nyp / ly)
        n2 = u0[2, i] + dt * a2
        n3 = u0[3, i] + dt * a3
        n4 = u0[4, i] + dt * a4
        n5 = u0[5, i] + dt * a5
        u0[0, i] = nxp
        u0[1, i] = nyp
        u0[2, i] = n2
        u0[3, i] = n3
        u0[4, i] = n4
        u0[5, i] = n5
        us[0, i] = nxp
        us[1, i] = nyp
        us[2, i] = n2
        us[3, i] = n3
        us[4, i] = n4
        us[5, i] = n5


@wp.func
def _ring_gather_psi(ex: wp.array2d(dtype=wp.float64), ey: wp.array2d(dtype=wp.float64),
                     db: wp.array2d(dtype=wp.float64),
                     x: wp.float64, y: wp.float64, r: wp.float64, n: int, ph: wp.float64, coef: wp.float64,
                     em: int, inv_dx: wp.float64, inv_dy: wp.float64, nx: int, ny: int):
    """E_psi = <E>_ring + coef r <db n>_ring (coef = tau / rho_e^2; the db part only with em)."""
    dth = wp.float64(6.283185307179586) / wp.float64(n)     # 2 pi (the float64 nearest 2 pi; exact literal)
    gx = wp.float64(0.0)
    gy = wp.float64(0.0)
    bx = wp.float64(0.0)
    by = wp.float64(0.0)
    for j in range(n):
        th = wp.float32(ph + dth * wp.float64(j))
        c = wp.float64(wp.cos(th))
        s = wp.float64(wp.sin(th))
        if em != 0:
            e = _gather_e_db(ex, ey, db, x + r * c, y + r * s, inv_dx, inv_dy, nx, ny)
            gx += e[0]
            gy += e[1]
            bx += e[2] * c
            by += e[2] * s
        else:
            e2 = _gather_e(ex, ey, x + r * c, y + r * s, inv_dx, inv_dy, nx, ny)
            gx += e2[0]
            gy += e2[1]
    inv = wp.float64(1.0) / wp.float64(n)
    q = coef * r
    return wp.vec2d((gx + q * bx) * inv, (gy + q * by) * inv)


@wp.func
def _ring_db_part(ex: wp.array2d(dtype=wp.float64), ey: wp.array2d(dtype=wp.float64),
                  db: wp.array2d(dtype=wp.float64),
                  x: wp.float64, y: wp.float64, r: wp.float64, n: int, ph: wp.float64, coef: wp.float64,
                  inv_dx: wp.float64, inv_dy: wp.float64, nx: int, ny: int):
    """The db part of E_psi alone, coef r <db n>_ring (diagnostics only: the electron flux split)."""
    dth = wp.float64(6.283185307179586) / wp.float64(n)     # 2 pi (the float64 nearest 2 pi; exact literal)
    bx = wp.float64(0.0)
    by = wp.float64(0.0)
    for j in range(n):
        th = wp.float32(ph + dth * wp.float64(j))
        c = wp.float64(wp.cos(th))
        s = wp.float64(wp.sin(th))
        e = _gather_e_db(ex, ey, db, x + r * c, y + r * s, inv_dx, inv_dy, nx, ny)
        bx += e[2] * c
        by += e[2] * s
    inv = wp.float64(1.0) / wp.float64(n)
    q = coef * r
    return wp.vec2d(q * bx * inv, q * by * inv)


@wp.kernel
def _stage_electrons2(u0: wp.array2d(dtype=wp.float64), us: wp.array2d(dtype=wp.float64),
                      acc: wp.array2d(dtype=wp.float64),
                      s_mu: wp.array(dtype=wp.float64), radius: wp.array(dtype=wp.float64),
                      nring: wp.array(dtype=wp.int32), phase: wp.array(dtype=wp.float64),
                      ex: wp.array2d(dtype=wp.float64), ey: wp.array2d(dtype=wp.float64),
                      db: wp.array2d(dtype=wp.float64), coef: wp.float64, em: int,
                      inv_dx: wp.float64, inv_dy: wp.float64, nx: int, ny: int, lx: wp.float64, ly: wp.float64,
                      d: wp.float64, gradb_coef: wp.float64, kappa_b: wp.float64, eta_e: wp.float64,
                      dt: wp.float64, stage: int, linear: int):
    """Stage-2 electrons: dX/dt = E_psi,y, dY/dt = -E_psi,x - s gradb_coef (gradb_coef = tau d kappa_b),
    dw/dt = (1 - w) d [1 + eta_e (s - 1) + s kappa_b] E_psi,y."""
    i = wp.tid()
    x = us[0, i]
    y = us[1, i]
    w = us[2, i]
    s = s_mu[i]
    e = _ring_gather_psi(ex, ey, db, x, y, radius[i], nring[i], phase[i], coef, em, inv_dx, inv_dy, nx, ny)
    one = wp.float64(1.0)
    fac = one - w
    r0 = e[1]
    r1 = -e[0] - s * gradb_coef
    if linear != 0:
        fac = one
        r0 = wp.float64(0.0)
        r1 = -s * gradb_coef
    r2 = fac * d * (one + eta_e * (s - one) + s * kappa_b) * e[1]
    b = wp.float64(1.0) / wp.float64(3.0)
    if stage == 0 or stage == 3:
        b = wp.float64(1.0) / wp.float64(6.0)
    a0 = b * r0
    a1 = b * r1
    a2 = b * r2
    if stage > 0:
        a0 += acc[0, i]
        a1 += acc[1, i]
        a2 += acc[2, i]
    if stage < 3:
        acc[0, i] = a0
        acc[1, i] = a1
        acc[2, i] = a2
        c = wp.float64(0.5) * dt
        if stage == 2:
            c = dt
        us[0, i] = u0[0, i] + c * r0
        us[1, i] = u0[1, i] + c * r1
        us[2, i] = u0[2, i] + c * r2
    else:
        nxp = u0[0, i] + dt * a0
        nyp = u0[1, i] + dt * a1
        nxp = nxp - lx * wp.floor(nxp / lx)
        nyp = nyp - ly * wp.floor(nyp / ly)
        n2 = u0[2, i] + dt * a2
        u0[0, i] = nxp
        u0[1, i] = nyp
        u0[2, i] = n2
        us[0, i] = nxp
        us[1, i] = nyp
        us[2, i] = n2


@wp.kernel
def _diag_electrons2(u: wp.array2d(dtype=wp.float64), s_mu: wp.array(dtype=wp.float64),
                     radius: wp.array(dtype=wp.float64), nring: wp.array(dtype=wp.int32),
                     phase: wp.array(dtype=wp.float64),
                     ex: wp.array2d(dtype=wp.float64), ey: wp.array2d(dtype=wp.float64),
                     db: wp.array2d(dtype=wp.float64), coef: wp.float64, em: int,
                     inv_dx: wp.float64, inv_dy: wp.float64, nx: int, ny: int, n_stripes: int,
                     out: wp.array3d(dtype=wp.float64), slot: wp.array(dtype=wp.int32)):
    """As _diag_electrons with the guiding-centre velocity of the generalised potential (E_psi)."""
    i = wp.tid()
    k = slot[0]
    w = u[2, i]
    s = s_mu[i]
    e = _ring_gather_psi(ex, ey, db, u[0, i], u[1, i], radius[i], nring[i], phase[i], coef, em,
                         inv_dx, inv_dy, nx, ny)
    st = i % n_stripes
    wp.atomic_add(out, k, st, 6, w)
    wp.atomic_add(out, k, st, 7, w * w)
    wp.atomic_add(out, k, st, 8, w * e[1])
    wp.atomic_add(out, k, st, 9, w * e[1] * s)
    wp.atomic_add(out, k, st, 10, w * s)
    wp.atomic_add(out, k, st, 11, w * e[0])
    if em != 0:
        # the db part of the particle and energy fluxes (the rest is the <E> part)
        eb = _ring_db_part(ex, ey, db, u[0, i], u[1, i], radius[i], nring[i], phase[i], coef,
                           inv_dx, inv_dy, nx, ny)
        wp.atomic_add(out, k, st, 12, w * eb[1])
        wp.atomic_add(out, k, st, 13, w * eb[1] * s)


@wp.kernel
def _copy_spectrum_slot(f_hat: wp.array2d(dtype=wp.vec2d), buf: wp.array3d(dtype=wp.vec2d),
                        slot: wp.array(dtype=wp.int32)):
    j, m = wp.tid()
    buf[slot[0], j, m] = f_hat[j, m]


@wp.func
def _ring_gather(ex: wp.array2d(dtype=wp.float64), ey: wp.array2d(dtype=wp.float64),
                 x: wp.float64, y: wp.float64, r: wp.float64, n: int, ph: wp.float64,
                 inv_dx: wp.float64, inv_dy: wp.float64, nx: int, ny: int):
    dth = wp.float64(6.283185307179586) / wp.float64(n)     # 2 pi (the float64 nearest 2 pi; exact literal)
    gx = wp.float64(0.0)
    gy = wp.float64(0.0)
    for j in range(n):
        th = wp.float32(ph + dth * wp.float64(j))
        e = _gather_e(ex, ey, x + r * wp.float64(wp.cos(th)), y + r * wp.float64(wp.sin(th)), inv_dx, inv_dy, nx, ny)
        gx += e[0]
        gy += e[1]
    inv = wp.float64(1.0) / wp.float64(n)
    return wp.vec2d(gx * inv, gy * inv)


@wp.kernel
def _stage_electrons(u0: wp.array2d(dtype=wp.float64), us: wp.array2d(dtype=wp.float64),
                     acc: wp.array2d(dtype=wp.float64),
                     s_mu: wp.array(dtype=wp.float64), radius: wp.array(dtype=wp.float64),
                     nring: wp.array(dtype=wp.int32), phase: wp.array(dtype=wp.float64),
                     ex: wp.array2d(dtype=wp.float64), ey: wp.array2d(dtype=wp.float64),
                     inv_dx: wp.float64, inv_dy: wp.float64, nx: int, ny: int, lx: wp.float64, ly: wp.float64,
                     d: wp.float64, gradb_coef: wp.float64, half_beta: wp.float64,
                     dt: wp.float64, stage: int, linear: int):
    i = wp.tid()
    x = us[0, i]
    y = us[1, i]
    w = us[2, i]
    s = s_mu[i]
    e = _ring_gather(ex, ey, x, y, radius[i], nring[i], phase[i], inv_dx, inv_dy, nx, ny)
    fac = wp.float64(1.0) - w
    r0 = e[1]
    r1 = -e[0] - s * gradb_coef
    if linear != 0:
        fac = wp.float64(1.0)
        r0 = wp.float64(0.0)
        r1 = -s * gradb_coef
    r2 = fac * d * (wp.float64(1.0) + s * half_beta) * e[1]
    b = wp.float64(1.0) / wp.float64(3.0)     # exact in FP64 (a folded literal may be emitted in FP32)
    if stage == 0 or stage == 3:
        b = wp.float64(1.0) / wp.float64(6.0)
    a0 = b * r0
    a1 = b * r1
    a2 = b * r2
    if stage > 0:
        a0 += acc[0, i]
        a1 += acc[1, i]
        a2 += acc[2, i]
    if stage < 3:
        acc[0, i] = a0
        acc[1, i] = a1
        acc[2, i] = a2
        c = wp.float64(0.5) * dt
        if stage == 2:
            c = dt
        us[0, i] = u0[0, i] + c * r0
        us[1, i] = u0[1, i] + c * r1
        us[2, i] = u0[2, i] + c * r2
    else:
        nxp = u0[0, i] + dt * a0
        nyp = u0[1, i] + dt * a1
        nxp = nxp - lx * wp.floor(nxp / lx)
        nyp = nyp - ly * wp.floor(nyp / ly)
        n2 = u0[2, i] + dt * a2
        u0[0, i] = nxp
        u0[1, i] = nyp
        u0[2, i] = n2
        us[0, i] = nxp
        us[1, i] = nyp
        us[2, i] = n2


# diagnostics slots: ions 0..5, electrons 6..11; 12..13 the db part of the electron fluxes (em only)
_NDIAG = 14


@wp.kernel
def _diag_ions(u: wp.array2d(dtype=wp.float64), ex: wp.array2d(dtype=wp.float64), ey: wp.array2d(dtype=wp.float64),
               inv_dx: wp.float64, inv_dy: wp.float64, nx: int, ny: int, n_stripes: int,
               out: wp.array3d(dtype=wp.float64), slot: wp.array(dtype=wp.int32)):
    i = wp.tid()
    k = slot[0]
    w = u[4, i]
    vx = u[2, i]
    vy = u[3, i]
    e = _gather_e(ex, ey, u[0, i], u[1, i], inv_dx, inv_dy, nx, ny)
    en = wp.float64(0.5) * (vx * vx + vy * vy)
    st = i % n_stripes
    wp.atomic_add(out, k, st, 0, w)
    wp.atomic_add(out, k, st, 1, w * w)
    wp.atomic_add(out, k, st, 2, w * e[1])
    wp.atomic_add(out, k, st, 3, w * e[1] * en)
    wp.atomic_add(out, k, st, 4, w * en)
    wp.atomic_add(out, k, st, 5, w * e[0])


@wp.kernel
def _diag_electrons(u: wp.array2d(dtype=wp.float64), s_mu: wp.array(dtype=wp.float64),
                    radius: wp.array(dtype=wp.float64), nring: wp.array(dtype=wp.int32),
                    phase: wp.array(dtype=wp.float64),
                    ex: wp.array2d(dtype=wp.float64), ey: wp.array2d(dtype=wp.float64),
                    inv_dx: wp.float64, inv_dy: wp.float64, nx: int, ny: int, n_stripes: int,
                    out: wp.array3d(dtype=wp.float64), slot: wp.array(dtype=wp.int32)):
    i = wp.tid()
    k = slot[0]
    w = u[2, i]
    s = s_mu[i]
    e = _ring_gather(ex, ey, u[0, i], u[1, i], radius[i], nring[i], phase[i], inv_dx, inv_dy, nx, ny)
    st = i % n_stripes
    wp.atomic_add(out, k, st, 6, w)
    wp.atomic_add(out, k, st, 7, w * w)
    wp.atomic_add(out, k, st, 8, w * e[1])
    wp.atomic_add(out, k, st, 9, w * e[1] * s)
    wp.atomic_add(out, k, st, 10, w * s)
    wp.atomic_add(out, k, st, 11, w * e[0])


@wp.kernel
def _zero_diag_slot(out: wp.array3d(dtype=wp.float64), slot: wp.array(dtype=wp.int32)):
    st, c = wp.tid()
    out[slot[0], st, c] = wp.float64(0.0)


@wp.kernel
def _copy_spectra_slot(phi_hat: wp.array2d(dtype=wp.vec2d), ni_hat: wp.array2d(dtype=wp.vec2d),
                       phi_buf: wp.array3d(dtype=wp.vec2d), ni_buf: wp.array3d(dtype=wp.vec2d),
                       slot: wp.array(dtype=wp.int32)):
    j, m = wp.tid()
    k = slot[0]
    phi_buf[k, j, m] = phi_hat[j, m]
    ni_buf[k, j, m] = ni_hat[j, m]


@wp.kernel
def _next_slot(slot: wp.array(dtype=wp.int32)):
    slot[0] = slot[0] + 1


# ---------------------------------------------------------------------------------------------
# single-precision grid path (BoxConfig.grid_fp32, stage-2 kernels only; T-150)
#
# Markers, weights, RK4 accumulators, xi, s, radius and phase stay double, and so does the spectral solve: the
# single-precision stripes are reduced into the double source arrays and the double transforms run unchanged; only
# the last inverse transform writes the fields, interleaved as vec4f (E_x, E_y, db, 0).  In the deposit and the
# gather each marker turns (x, y) into a base cell and an in-cell fraction once, in double; the ring offsets (in
# cell units), the cloud-in-cell weights, the deposited values and the gather sums are single precision, and the
# ring averages are cast to double for the push.
# ---------------------------------------------------------------------------------------------

@wp.kernel
def _deposit_ions_f32(u: wp.array2d(dtype=wp.float64), rho: wp.array3d(dtype=wp.float32),
                      inv_dx: wp.float64, inv_dy: wp.float64, nx: int, ny: int, n_stripes: int):
    i = wp.tid()
    px = u[0, i] * inv_dx
    py = u[1, i] * inv_dy
    bx0 = wp.floor(px)
    by0 = wp.floor(py)
    fx = wp.float32(px - bx0)
    fy = wp.float32(py - by0)
    i0 = _wrap_index(int(bx0), nx)
    j0 = _wrap_index(int(by0), ny)
    i1 = i0 + 1
    if i1 >= nx:
        i1 = 0
    j1 = j0 + 1
    if j1 >= ny:
        j1 = 0
    v = wp.float32(u[4, i])
    one = wp.float32(1.0)
    st = i % n_stripes
    wp.atomic_add(rho, st, j0, i0, v * (one - fx) * (one - fy))
    wp.atomic_add(rho, st, j0, i1, v * fx * (one - fy))
    wp.atomic_add(rho, st, j1, i0, v * (one - fx) * fy)
    wp.atomic_add(rho, st, j1, i1, v * fx * fy)


@wp.kernel
def _deposit_electrons_f32(u: wp.array2d(dtype=wp.float64), s_mu: wp.array(dtype=wp.float64),
                           radius: wp.array(dtype=wp.float64),
                           nring: wp.array(dtype=wp.int32), phase: wp.array(dtype=wp.float64),
                           rho: wp.array3d(dtype=wp.vec4f),
                           inv_dx: wp.float64, inv_dy: wp.float64, nx: int, ny: int, n_stripes: int, em: int):
    """Interleaved electron sources (Nbar_e, A, C, S) per stripe, as _deposit_electrons_em (A, C, S zero
    without em)."""
    i = wp.tid()
    n = nring[i]
    r = radius[i]
    val = u[2, i] / wp.float64(n)
    vn = wp.float32(val)
    va = wp.float32(0.0)
    if em != 0:
        va = wp.float32(val * s_mu[i])
    px = u[0, i] * inv_dx
    py = u[1, i] * inv_dy
    bx0 = wp.floor(px)
    by0 = wp.floor(py)
    fx = wp.float32(px - bx0)
    fy = wp.float32(py - by0)
    i0 = int(bx0)
    j0 = int(by0)
    rcx = wp.float32(r * inv_dx)                  # ring radius in cells
    rcy = wp.float32(r * inv_dy)
    ph = wp.float32(phase[i])
    dth = wp.float32(wp.float64(6.283185307179586) / wp.float64(n))
    st = i % n_stripes
    one = wp.float32(1.0)
    two = wp.float32(2.0)
    for j in range(n):
        th = ph + dth * wp.float32(j)
        c = wp.cos(th)
        s = wp.sin(th)
        qx = fx + rcx * c
        qy = fy + rcy * s
        gx0 = wp.floor(qx)
        gy0 = wp.floor(qy)
        ax = qx - gx0
        ay = qy - gy0
        ia = _wrap_index(i0 + int(gx0), nx)
        ja = _wrap_index(j0 + int(gy0), ny)
        ib = ia + 1
        if ib >= nx:
            ib = 0
        jb = ja + 1
        if jb >= ny:
            jb = 0
        v = wp.vec4f(vn, va, va * (c * c - s * s), va * (two * c * s))
        wp.atomic_add(rho, st, ja, ia, v * ((one - ax) * (one - ay)))
        wp.atomic_add(rho, st, ja, ib, v * (ax * (one - ay)))
        wp.atomic_add(rho, st, jb, ia, v * ((one - ax) * ay))
        wp.atomic_add(rho, st, jb, ib, v * (ax * ay))


@wp.kernel
def _reduce_f32(rho_i: wp.array3d(dtype=wp.float32), rho_e: wp.array3d(dtype=wp.vec4f), n_stripes: int,
                norm_i: wp.float64, norm_e: wp.float64, em: int,
                src_i: wp.array2d(dtype=wp.float64), src_e: wp.array2d(dtype=wp.float64),
                src_pa: wp.array2d(dtype=wp.float64), src_pc: wp.array2d(dtype=wp.float64),
                src_ps: wp.array2d(dtype=wp.float64)):
    """Single-precision stripes summed in double into the double source arrays."""
    j, i = wp.tid()
    ai = wp.float64(0.0)
    an = wp.float64(0.0)
    aa = wp.float64(0.0)
    ac = wp.float64(0.0)
    as_ = wp.float64(0.0)
    for s in range(n_stripes):
        ai += wp.float64(rho_i[s, j, i])
        v = rho_e[s, j, i]
        an += wp.float64(v[0])
        aa += wp.float64(v[1])
        ac += wp.float64(v[2])
        as_ += wp.float64(v[3])
    src_i[j, i] = ai * norm_i
    src_e[j, i] = an * norm_e
    if em != 0:
        src_pa[j, i] = aa * norm_e
        src_pc[j, i] = ac * norm_e
        src_ps[j, i] = as_ * norm_e


@wp.kernel
def _dft_x_inv_f32(bx: wp.array2d(dtype=wp.vec2d), by: wp.array2d(dtype=wp.vec2d), bdb: wp.array2d(dtype=wp.vec2d),
                   cos_x: wp.array(dtype=wp.float64), sin_x: wp.array(dtype=wp.float64), nx: int, nhx: int,
                   keep_col: wp.array(dtype=wp.int32), em: int, fld: wp.array2d(dtype=wp.vec4f)):
    """_dft_x_inv and _dft_x_inv1 in one (double sums), written to the interleaved single-precision fields."""
    l, j = wp.tid()
    ax = wp.float64(0.0)
    ay = wp.float64(0.0)
    ab = wp.float64(0.0)
    q = int(0)                                   # (mx j) mod nx, kept incrementally (j < nx)
    for mx in range(nhx):
        qq = q
        q += j
        if q >= nx:
            q -= nx
        if keep_col[mx] == 0:
            continue
        c = cos_x[qq]
        s = sin_x[qq]
        f = wp.float64(2.0)
        if mx == 0 or 2 * mx == nx:
            f = wp.float64(1.0)
        vx = bx[l, mx]
        vy = by[l, mx]
        ax += f * (vx[0] * c - vx[1] * s)
        ay += f * (vy[0] * c - vy[1] * s)
        if em != 0:
            vb = bdb[l, mx]
            ab += f * (vb[0] * c - vb[1] * s)
    fld[l, j] = wp.vec4f(wp.float32(ax), wp.float32(ay), wp.float32(ab), wp.float32(0.0))


@wp.func
def _gather_e_f32(fld: wp.array2d(dtype=wp.vec4f), x: wp.float64, y: wp.float64, inv_dx: wp.float64,
                  inv_dy: wp.float64, nx: int, ny: int):
    """Cloud-in-cell gather of (E_x, E_y) at one point: base cell in double, weights and sums in single."""
    px = x * inv_dx
    py = y * inv_dy
    bx0 = wp.floor(px)
    by0 = wp.floor(py)
    fx = wp.float32(px - bx0)
    fy = wp.float32(py - by0)
    i0 = _wrap_index(int(bx0), nx)
    j0 = _wrap_index(int(by0), ny)
    i1 = i0 + 1
    if i1 >= nx:
        i1 = 0
    j1 = j0 + 1
    if j1 >= ny:
        j1 = 0
    one = wp.float32(1.0)
    v = ((one - fx) * (one - fy)) * fld[j0, i0] + (fx * (one - fy)) * fld[j0, i1] \
        + ((one - fx) * fy) * fld[j1, i0] + (fx * fy) * fld[j1, i1]
    return wp.vec2d(wp.float64(v[0]), wp.float64(v[1]))


@wp.func
def _ring_gather_psi_f32(fld: wp.array2d(dtype=wp.vec4f),
                         x: wp.float64, y: wp.float64, r: wp.float64, n: int, ph: wp.float64, coef: wp.float64,
                         em: int, inv_dx: wp.float64, inv_dy: wp.float64, nx: int, ny: int):
    """_ring_gather_psi on the single-precision fields: E_psi = <E>_ring + coef r <db n>_ring."""
    px = x * inv_dx
    py = y * inv_dy
    bx0 = wp.floor(px)
    by0 = wp.floor(py)
    fx = wp.float32(px - bx0)
    fy = wp.float32(py - by0)
    i0 = int(bx0)
    j0 = int(by0)
    rcx = wp.float32(r * inv_dx)
    rcy = wp.float32(r * inv_dy)
    ph32 = wp.float32(ph)
    dth = wp.float32(wp.float64(6.283185307179586) / wp.float64(n))
    one = wp.float32(1.0)
    gx = wp.float32(0.0)
    gy = wp.float32(0.0)
    bx = wp.float32(0.0)
    by = wp.float32(0.0)
    for j in range(n):
        th = ph32 + dth * wp.float32(j)
        c = wp.cos(th)
        s = wp.sin(th)
        qx = fx + rcx * c
        qy = fy + rcy * s
        gx0 = wp.floor(qx)
        gy0 = wp.floor(qy)
        ax = qx - gx0
        ay = qy - gy0
        ia = _wrap_index(i0 + int(gx0), nx)
        ja = _wrap_index(j0 + int(gy0), ny)
        ib = ia + 1
        if ib >= nx:
            ib = 0
        jb = ja + 1
        if jb >= ny:
            jb = 0
        v = ((one - ax) * (one - ay)) * fld[ja, ia] + (ax * (one - ay)) * fld[ja, ib] \
            + ((one - ax) * ay) * fld[jb, ia] + (ax * ay) * fld[jb, ib]
        gx += v[0]
        gy += v[1]
        if em != 0:
            bx += v[2] * c
            by += v[2] * s
    inv = wp.float64(1.0) / wp.float64(n)
    q = coef * r
    return wp.vec2d((wp.float64(gx) + q * wp.float64(bx)) * inv, (wp.float64(gy) + q * wp.float64(by)) * inv)


@wp.kernel
def _stage_ions2_f32(u0: wp.array2d(dtype=wp.float64), us: wp.array2d(dtype=wp.float64),
                     acc: wp.array2d(dtype=wp.float64),
                     fld: wp.array2d(dtype=wp.vec4f),
                     inv_dx: wp.float64, inv_dy: wp.float64, nx: int, ny: int, lx: wp.float64, ly: wp.float64,
                     d: wp.float64, gb: wp.float64, eta_i: wp.float64, dt: wp.float64, stage: int, linear: int,
                     korb: int):
    """Stage-2 ions, markers (x, y, v_x, v_y, w, xi), spec section 4 as corrected 2026-12-10 19:20 (86b689d): xi is
    the distance from the CURRENT guiding centre, eps = gb = d kappa_b (0 without the ion grad-B drift):
    dv/dt = E + (1 + eps xi) v x z, d xi/dt = v_x - E_y (linear: v_x; never wrapped),
    dw/dt = (1 - w){d [1 + eta_i (v^2/2 - 1)] E_y + E . v} (the equilibrium is a function of the anchor x - xi).
    korb = 1 (diagnostic, linear only): the kernel's orbit, uniform field plus an explicit drift,
    dy/dt = v_y + (eps/2) v^2, dv/dt = v x z, dw/dt = d [1 + eta_i (v^2/2 - 1)] E_y + E . v + (eps/2) v^2 E_y.
    (T-150) The same on the single-precision fields (grid_fp32)."""
    i = wp.tid()
    x = us[0, i]
    y = us[1, i]
    vx = us[2, i]
    vy = us[3, i]
    w = us[4, i]
    xi = us[5, i]
    e = _gather_e_f32(fld, x, y, inv_dx, inv_dy, nx, ny)
    one = wp.float64(1.0)
    f = one + gb * xi
    fac = one - w
    r2 = e[0] + f * vy
    r3 = e[1] - f * vx
    r5 = vx - e[1]
    if linear != 0:
        fac = one
        r2 = f * vy
        r3 = -f * vx
        r5 = vx
    en = wp.float64(0.5) * (vx * vx + vy * vy)
    r4 = fac * (d * (one + eta_i * (en - one)) * e[1] + e[0] * vx + e[1] * vy)
    r1 = vy
    if korb != 0:                                  # kernel orbit (linear only): circle plus explicit drift
        r1 = vy + gb * en
        r2 = vy
        r3 = -vx
        r4 = d * (one + eta_i * (en - one)) * e[1] + e[0] * vx + e[1] * vy + gb * en * e[1]
    b = wp.float64(1.0) / wp.float64(3.0)
    if stage == 0 or stage == 3:
        b = wp.float64(1.0) / wp.float64(6.0)
    a0 = b * vx
    a1 = b * r1
    a2 = b * r2
    a3 = b * r3
    a4 = b * r4
    a5 = b * r5
    if stage > 0:
        a0 += acc[0, i]
        a1 += acc[1, i]
        a2 += acc[2, i]
        a3 += acc[3, i]
        a4 += acc[4, i]
        a5 += acc[5, i]
    if stage < 3:
        acc[0, i] = a0
        acc[1, i] = a1
        acc[2, i] = a2
        acc[3, i] = a3
        acc[4, i] = a4
        acc[5, i] = a5
        c = wp.float64(0.5) * dt
        if stage == 2:
            c = dt
        us[0, i] = u0[0, i] + c * vx
        us[1, i] = u0[1, i] + c * r1
        us[2, i] = u0[2, i] + c * r2
        us[3, i] = u0[3, i] + c * r3
        us[4, i] = u0[4, i] + c * r4
        us[5, i] = u0[5, i] + c * r5
    else:
        nxp = u0[0, i] + dt * a0
        nyp = u0[1, i] + dt * a1
        nxp = nxp - lx * wp.floor(nxp / lx)
        nyp = nyp - ly * wp.floor(nyp / ly)
        n2 = u0[2, i] + dt * a2
        n3 = u0[3, i] + dt * a3
        n4 = u0[4, i] + dt * a4
        n5 = u0[5, i] + dt * a5
        u0[0, i] = nxp
        u0[1, i] = nyp
        u0[2, i] = n2
        u0[3, i] = n3
        u0[4, i] = n4
        u0[5, i] = n5
        us[0, i] = nxp
        us[1, i] = nyp
        us[2, i] = n2
        us[3, i] = n3
        us[4, i] = n4
        us[5, i] = n5


@wp.kernel
def _stage_electrons2_f32(u0: wp.array2d(dtype=wp.float64), us: wp.array2d(dtype=wp.float64),
                          acc: wp.array2d(dtype=wp.float64),
                          s_mu: wp.array(dtype=wp.float64), radius: wp.array(dtype=wp.float64),
                          nring: wp.array(dtype=wp.int32), phase: wp.array(dtype=wp.float64),
                          fld: wp.array2d(dtype=wp.vec4f), coef: wp.float64, em: int,
                          inv_dx: wp.float64, inv_dy: wp.float64, nx: int, ny: int, lx: wp.float64, ly: wp.float64,
                          d: wp.float64, gradb_coef: wp.float64, kappa_b: wp.float64, eta_e: wp.float64,
                          dt: wp.float64, stage: int, linear: int):
    """Stage-2 electrons: dX/dt = E_psi,y, dY/dt = -E_psi,x - s gradb_coef (gradb_coef = tau d kappa_b),
    dw/dt = (1 - w) d [1 + eta_e (s - 1) + s kappa_b] E_psi,y.
    (T-150) The same on the single-precision fields (grid_fp32)."""
    i = wp.tid()
    x = us[0, i]
    y = us[1, i]
    w = us[2, i]
    s = s_mu[i]
    e = _ring_gather_psi_f32(fld, x, y, radius[i], nring[i], phase[i], coef, em, inv_dx, inv_dy, nx, ny)
    one = wp.float64(1.0)
    fac = one - w
    r0 = e[1]
    r1 = -e[0] - s * gradb_coef
    if linear != 0:
        fac = one
        r0 = wp.float64(0.0)
        r1 = -s * gradb_coef
    r2 = fac * d * (one + eta_e * (s - one) + s * kappa_b) * e[1]
    b = wp.float64(1.0) / wp.float64(3.0)
    if stage == 0 or stage == 3:
        b = wp.float64(1.0) / wp.float64(6.0)
    a0 = b * r0
    a1 = b * r1
    a2 = b * r2
    if stage > 0:
        a0 += acc[0, i]
        a1 += acc[1, i]
        a2 += acc[2, i]
    if stage < 3:
        acc[0, i] = a0
        acc[1, i] = a1
        acc[2, i] = a2
        c = wp.float64(0.5) * dt
        if stage == 2:
            c = dt
        us[0, i] = u0[0, i] + c * r0
        us[1, i] = u0[1, i] + c * r1
        us[2, i] = u0[2, i] + c * r2
    else:
        nxp = u0[0, i] + dt * a0
        nyp = u0[1, i] + dt * a1
        nxp = nxp - lx * wp.floor(nxp / lx)
        nyp = nyp - ly * wp.floor(nyp / ly)
        n2 = u0[2, i] + dt * a2
        u0[0, i] = nxp
        u0[1, i] = nyp
        u0[2, i] = n2
        us[0, i] = nxp
        us[1, i] = nyp
        us[2, i] = n2


# ---------------------------------------------------------------------------------------------
# loading
# ---------------------------------------------------------------------------------------------

def _quasi_uniform(n: int, dim: int, seed: int) -> np.ndarray:
    from scipy.stats import qmc
    eng = qmc.Sobol(d=dim, scramble=True, seed=seed)
    m = int(math.ceil(math.log2(max(n, 2))))
    pts = eng.random_base2(m)[:n]
    return np.clip(pts, 1e-12, 1.0 - 1e-12)


def initial_xi(cfg: BoxConfig, vy: np.ndarray) -> np.ndarray:
    """xi(0) = [-1 + sqrt(1 - 2 eps v_y)]/eps, eps = d kappa_b, so that v_y + xi + eps xi^2/2 = 0 (the marker sits
    at its guiding centre's own field strength 1); -v_y where eps = 0 (no ion grad-B drift) or where
    1 - 2 eps v_y <= 0 (v_y above 1/(2 eps), 7.5 thermal speeds at eps 0.066)."""
    vy = np.asarray(vy, dtype=float)
    eps = cfg.d * cfg.kappa_b if cfg.ion_grad_b else 0.0
    if eps == 0.0:
        return -vy
    disc = 1.0 - 2.0 * eps * vy
    ok = disc > 0.0
    return np.where(ok, (-1.0 + np.sqrt(np.where(ok, disc, 1.0))) / eps, -vy)


def load_markers(cfg: BoxConfig, stage2: bool | None = None) -> dict[str, np.ndarray]:
    """Initial marker state (host arrays).  With the stage-2 kernels (``stage2``, default ``cfg.stage2``) the ions
    carry a sixth row xi = -v_y (distance from the guiding centre along x); with ``em`` the ring-point count
    makes the J_1- and J_2-weighted ring sums accurate too (ring_points_needed shift 2).  The random draws are
    the same either way."""
    if stage2 is None:
        stage2 = cfg.stage2
    rng = np.random.default_rng(cfg.rng_seed)
    qi = _quasi_uniform(cfg.n_ion, 4, cfg.rng_seed)
    rng.shuffle(qi, axis=0)
    x = qi[:, 0] * cfg.lx
    y = qi[:, 1] * cfg.ly
    rad = np.sqrt(-2.0 * np.log(qi[:, 2]))
    ang = 2.0 * math.pi * qi[:, 3]
    vx = rad * np.cos(ang)
    vy = rad * np.sin(ang)
    w = np.zeros(cfg.n_ion)
    if cfg.seed_mode is not None:
        mx, my = cfg.seed_mode
        w += cfg.seed_amp * np.cos(2 * math.pi * mx * x / cfg.lx + 2 * math.pi * my * y / cfg.ly)
    if cfg.seed_noise > 0.0:
        w += cfg.seed_noise * rng.standard_normal(cfg.n_ion)
    if stage2:
        ions = np.stack([x, y, vx, vy, w, initial_xi(cfg, vy)])
    else:
        ions = np.stack([x, y, vx, vy, w])
    qe =_quasi_uniform(cfg.n_ele, 3, cfg.rng_seed + 7919)
    rng.shuffle(qe, axis=0)
    s = -np.log(qe[:, 2])
    order = np.argsort(-s)                    # big rings first: warps see similar ring sizes
    qe = qe[order]
    s = s[order]
    xe = qe[:, 0] * cfg.lx
    ye = qe[:, 1] * cfg.ly
    radius = np.sqrt(2.0 * s) * cfg.rho_e
    nring = ring_points_needed(cfg.k_cut * radius, cfg.ring_tol, 4, cfg.ring_nmax,
                               shift=2 if cfg.em else 0).astype(np.int32)
    phase = rng.uniform(0.0, 2.0 * math.pi, cfg.n_ele)
    ele = np.stack([xe, ye, np.zeros(cfg.n_ele)])
    return {"ions": ions, "ele": ele, "s": s, "radius": radius, "nring": nring, "phase": phase}


# ---------------------------------------------------------------------------------------------
# result
# ---------------------------------------------------------------------------------------------

@dataclass
class BoxResult:
    config: dict
    t: np.ndarray                      # diagnostic times
    field_energy: np.ndarray           # sum_k |phi_k|^2 [k^2 lam^2 + 1 - Gamma0] / tau (e phi / T_e units), per area
    phi_rms: np.ndarray                # rms e phi / T_e
    dn_rms: np.ndarray                 # rms delta n_i / n_0 (grid, shape corrected)
    gamma_i: np.ndarray                # ion guiding-centre particle flux / n_0 (rho_i Omega_i)
    gamma_e: np.ndarray                # electron guiding-centre particle flux / n_0
    q_i: np.ndarray                    # ion energy flux / (n_0 T_i rho_i Omega_i), energy v^2/2
    q_e: np.ndarray                    # electron energy flux / (n_0 T_i rho_i Omega_i), energy s tau
    w2_i: np.ndarray
    w2_e: np.ndarray
    wmean_i: np.ndarray
    wmean_e: np.ndarray
    modes: dict                        # (mx, my) -> complex phi_hat history (T_i/e)
    ky_spectrum: np.ndarray            # (n_diag, ny//2+1): sum over kx of |phi|^2, both signs of ky folded
    ky: np.ndarray
    k_spectrum: np.ndarray             # (n_diag, n_bins): |phi|^2 binned in |k|
    k_bins: np.ndarray
    steps_done: int
    wall_seconds: float
    marker_steps_per_second: float
    complete: bool
    extra: dict = field(default_factory=dict)

    def summary_arrays(self) -> dict:
        return {k: v for k, v in self.__dict__.items() if isinstance(v, np.ndarray)}


# ---------------------------------------------------------------------------------------------
# the run
# ---------------------------------------------------------------------------------------------

class _Device:
    """All device arrays and launches for one box."""

    def __init__(self, cfg: BoxConfig, device: str, markers: dict[str, np.ndarray], stage2: bool | None = None):
        self.cfg = cfg
        self.dev = device
        self.stage2 = cfg.stage2 if stage2 is None else bool(stage2)
        self.em = bool(cfg.em)
        if cfg.ion_orbit not in ("true", "kernel"):
            raise ValueError(f"ion_orbit must be 'true' or 'kernel', not {cfg.ion_orbit!r}")
        if cfg.ion_orbit == "kernel" and not (cfg.linear and cfg.ion_grad_b):
            raise ValueError("ion_orbit='kernel' is a diagnostic for linear runs with ion_grad_b only")
        self.korb = 1 if cfg.ion_orbit == "kernel" else 0
        # profiling (scripts/t150_box_profile.py): a dict of bucket -> seconds turns on synchronised timers at the
        # bucket boundaries; None (the default, and always in run_box) does nothing
        self.prof: dict | None = None
        self._prof_t = 0.0
        if self.stage2 and markers["ions"].shape[0] != 6:
            raise ValueError("the stage-2 kernels need ion markers with six rows (load_markers(cfg, stage2=True))")
        self.f32 = bool(cfg.grid_fp32)
        if self.f32 and not self.stage2:
            raise ValueError("grid_fp32 runs only on the stage-2 kernels (set a stage-2 switch, or stage2=True)")
        self.ns = (4 if self.f32 else 16) if cfg.n_stripes is None else int(cfg.n_stripes)
        if self.ns < 1:
            raise ValueError("n_stripes must be at least 1")
        f64 = wp.float64
        nx, ny = cfg.nx, cfg.ny
        self.nhx = nx // 2 + 1
        self.inv_dx = cfg.nx / cfg.lx
        self.inv_dy = cfg.ny / cfg.ly
        dev = device
        self.ions0 = wp.array(markers["ions"], dtype=f64, device=dev)
        self.ionss = wp.array(markers["ions"], dtype=f64, device=dev)
        self.ionsa = wp.zeros(markers["ions"].shape, dtype=f64, device=dev)
        self.ele0 = wp.array(markers["ele"], dtype=f64, device=dev)
        self.eles = wp.array(markers["ele"], dtype=f64, device=dev)
        self.elea = wp.zeros(markers["ele"].shape, dtype=f64, device=dev)
        self.s = wp.array(markers["s"], dtype=f64, device=dev)
        self.radius = wp.array(markers["radius"], dtype=f64, device=dev)
        self.nring = wp.array(markers["nring"], dtype=wp.int32, device=dev)
        self.phase = wp.array(markers["phase"], dtype=f64, device=dev)
        if self.f32:
            # single-precision stripes: ions float32, electrons interleaved (Nbar_e, A, C, S); fields (E_x, E_y, db, 0)
            self.rho_i32 = wp.zeros((self.ns, ny, nx), dtype=wp.float32, device=dev)
            self.rho_e4 = wp.zeros((self.ns, ny, nx), dtype=wp.vec4f, device=dev)
            self.fld = wp.zeros((ny, nx), dtype=wp.vec4f, device=dev)
        else:
            self.rho_i = wp.zeros((self.ns, ny, nx), dtype=f64, device=dev)
            self.rho_e = wp.zeros((self.ns, ny, nx), dtype=f64, device=dev)
        self.src_i = wp.zeros((ny, nx), dtype=f64, device=dev)
        self.src_e = wp.zeros((ny, nx), dtype=f64, device=dev)
        self.a_i = wp.zeros((ny, self.nhx), dtype=wp.vec2d, device=dev)
        self.a_e = wp.zeros((ny, self.nhx), dtype=wp.vec2d, device=dev)
        self.ni_hat = wp.zeros((ny, self.nhx), dtype=wp.vec2d, device=dev)
        self.ne_hat = wp.zeros((ny, self.nhx), dtype=wp.vec2d, device=dev)
        self.phi_hat = wp.zeros((ny, self.nhx), dtype=wp.vec2d, device=dev)
        self.exh = wp.zeros((ny, self.nhx), dtype=wp.vec2d, device=dev)
        self.eyh = wp.zeros((ny, self.nhx), dtype=wp.vec2d, device=dev)
        self.bx = wp.zeros((ny, self.nhx), dtype=wp.vec2d, device=dev)
        self.by = wp.zeros((ny, self.nhx), dtype=wp.vec2d, device=dev)
        self.ex = wp.zeros((ny, nx), dtype=f64, device=dev)
        self.ey = wp.zeros((ny, nx), dtype=f64, device=dev)
        # diagnostics of up to ``kmax`` step boundaries are kept on the device and fetched in one copy
        self.kmax = int(max(1, min(64, 8e6 // (ny * self.nhx * 32))))
        self.diag_buf = wp.zeros((self.kmax, _N_STRIPES, _NDIAG), dtype=f64, device=dev)
        self.phi_buf = wp.zeros((self.kmax, ny, self.nhx), dtype=wp.vec2d, device=dev)
        self.ni_buf = wp.zeros((self.kmax, ny, self.nhx), dtype=wp.vec2d, device=dev)
        self.slot = wp.zeros(1, dtype=wp.int32, device=dev)
        self.ripple = bool(cfg.ripple_diag)
        if self.ripple:                                  # T-153: the electron (gyrocentre) density spectrum too
            self.ne_buf = wp.zeros((self.kmax, ny, self.nhx), dtype=wp.vec2d, device=dev)
        ax = 2.0 * math.pi * np.arange(nx) / nx
        ay = 2.0 * math.pi * np.arange(ny) / ny
        self.cos_x = wp.array(np.cos(ax), dtype=f64, device=dev)
        self.sin_x = wp.array(np.sin(ax), dtype=f64, device=dev)
        self.cos_y = wp.array(np.cos(ay), dtype=f64, device=dev)
        self.sin_y = wp.array(np.sin(ay), dtype=f64, device=dev)
        g_tab = response_table(cfg)
        self.g = wp.array(g_tab, dtype=f64, device=dev)
        # the kept modes: the mask of the response tables (em_tables uses the same one), which carries k_cut_frac,
        # k_cut_abs, modes, zero_ky0 and the Nyquist row and column; the transforms skip everything else
        keep = g_tab != 0.0
        self.keep = wp.array(keep.astype(np.int32), dtype=wp.int32, device=dev)
        self.keep_col = wp.array(keep.any(axis=0).astype(np.int32), dtype=wp.int32, device=dev)
        self.n_kept = int(keep.sum())
        kx, ky = wavenumbers(cfg)
        self.kx = wp.array(kx, dtype=f64, device=dev)
        self.ky = wp.array(ky, dtype=f64, device=dev)
        n_cells = nx * ny
        self.norm_i = float(n_cells / cfg.n_ion)
        self.norm_e = float(n_cells / cfg.n_ele)
        # stage 2: the grad-B coefficients and the electromagnetic arrays
        self.kappa_b = cfg.kappa_b
        self.gb_i = cfg.d * cfg.kappa_b if cfg.ion_grad_b else 0.0
        self.gradb_e = cfg.tau * cfg.d * cfg.kappa_b
        self.coef_psi = cfg.tau / cfg.rho_e ** 2
        self.db = wp.zeros((ny, nx), dtype=f64, device=dev)     # db = delta B_par / B on the grid (zero without em)
        if self.em:
            if not self.f32:
                self.rho_pa = wp.zeros((self.ns, ny, nx), dtype=f64, device=dev)
                self.rho_pc = wp.zeros((self.ns, ny, nx), dtype=f64, device=dev)
                self.rho_ps = wp.zeros((self.ns, ny, nx), dtype=f64, device=dev)
            self.src_pa = wp.zeros((ny, nx), dtype=f64, device=dev)
            self.src_pc = wp.zeros((ny, nx), dtype=f64, device=dev)
            self.src_ps = wp.zeros((ny, nx), dtype=f64, device=dev)
            self.a_pa = wp.zeros((ny, self.nhx), dtype=wp.vec2d, device=dev)
            self.a_pc = wp.zeros((ny, self.nhx), dtype=wp.vec2d, device=dev)
            self.a_ps = wp.zeros((ny, self.nhx), dtype=wp.vec2d, device=dev)
            self.pe_hat = wp.zeros((ny, self.nhx), dtype=wp.vec2d, device=dev)
            self.db_hat = wp.zeros((ny, self.nhx), dtype=wp.vec2d, device=dev)
            self.bdb = wp.zeros((ny, self.nhx), dtype=wp.vec2d, device=dev)
            self.db_buf = wp.zeros((self.kmax, ny, self.nhx), dtype=wp.vec2d, device=dev)
            t = em_tables(cfg)
            self.tab = {k: wp.array(t[k], dtype=f64, device=dev) for k in ("gn", "gp", "hn", "hp", "c2", "s2")}

    def _mark(self, bucket: str):
        """Profiling only: add the device time since the last mark to ``bucket`` (no-op unless self.prof is set)."""
        if self.prof is None:
            return
        wp.synchronize_device(self.dev)
        t = time.perf_counter()
        self.prof[bucket] = self.prof.get(bucket, 0.0) + (t - self._prof_t)
        self._prof_t = t

    def _field_em(self, ions, ele):
        cfg, dev = self.cfg, self.dev
        self._mark("rest")
        for a in (self.rho_i, self.rho_e, self.rho_pa, self.rho_pc, self.rho_ps):
            a.zero_()
        self._mark("zero")
        wp.launch(_deposit_ions, dim=cfg.n_ion, inputs=[ions, self.rho_i, self.inv_dx, self.inv_dy,
                                                        cfg.nx, cfg.ny, self.ns], device=dev)
        self._mark("dep_i")
        wp.launch(_deposit_electrons_em, dim=cfg.n_ele,
                  inputs=[ele, self.s, self.radius, self.nring, self.phase, self.rho_e, self.rho_pa, self.rho_pc,
                          self.rho_ps, self.inv_dx, self.inv_dy, cfg.nx, cfg.ny, self.ns], device=dev)
        self._mark("dep_e")
        wp.launch(_reduce_sources, dim=(cfg.ny, cfg.nx), inputs=[self.rho_i, self.rho_e, self.ns,
                                                                 self.norm_i, self.norm_e, self.src_i, self.src_e],
                  device=dev)
        wp.launch(_reduce3, dim=(cfg.ny, cfg.nx), inputs=[self.rho_pa, self.rho_pc, self.rho_ps, self.ns,
                                                          self.norm_e, self.src_pa, self.src_pc, self.src_ps],
                  device=dev)
        self._mark("reduce")
        wp.launch(_dft_x_fwd, dim=(cfg.ny, self.nhx), inputs=[self.src_i, self.src_e, self.cos_x, self.sin_x, cfg.nx,
                                                              self.keep_col, self.a_i, self.a_e], device=dev)
        wp.launch(_dft_x_fwd3, dim=(cfg.ny, self.nhx), inputs=[self.src_pa, self.src_pc, self.src_ps, self.cos_x,
                                                               self.sin_x, cfg.nx, self.keep_col, self.a_pa, self.a_pc,
                                                               self.a_ps],
                  device=dev)
        t = self.tab
        wp.launch(_dft_y_fwd_solve_em, dim=(cfg.ny, self.nhx),
                  inputs=[self.a_i, self.a_e, self.a_pa, self.a_pc, self.a_ps, self.cos_y, self.sin_y, cfg.ny,
                          1.0 / (cfg.nx * cfg.ny), t["gn"], t["gp"], t["hn"], t["hp"], t["c2"], t["s2"],
                          self.kx, self.ky, self.keep, self.ni_hat, self.ne_hat, self.pe_hat, self.phi_hat,
                          self.db_hat,
                          self.exh, self.eyh], device=dev)
        wp.launch(_dft_y_inv, dim=(cfg.ny, self.nhx), inputs=[self.exh, self.eyh, self.cos_y, self.sin_y, cfg.ny,
                                                              self.keep, self.bx, self.by], device=dev)
        wp.launch(_dft_x_inv, dim=(cfg.ny, cfg.nx), inputs=[self.bx, self.by, self.cos_x, self.sin_x, cfg.nx,
                                                            self.nhx, self.keep_col, self.ex, self.ey], device=dev)
        wp.launch(_dft_y_inv1, dim=(cfg.ny, self.nhx), inputs=[self.db_hat, self.cos_y, self.sin_y, cfg.ny, self.keep,
                                                               self.bdb], device=dev)
        wp.launch(_dft_x_inv1, dim=(cfg.ny, cfg.nx), inputs=[self.bdb, self.cos_x, self.sin_x, cfg.nx, self.nhx,
                                                             self.keep_col, self.db], device=dev)
        self._mark("spectral")

    def _field_f32(self, ions, ele):
        """grid_fp32: single-precision deposit and stripes, double reduction and spectral solve, the last inverse
        transform into the interleaved single-precision fields (self.fld)."""
        cfg, dev = self.cfg, self.dev
        em = 1 if self.em else 0
        self._mark("rest")
        self.rho_i32.zero_()
        self.rho_e4.zero_()
        self._mark("zero")
        wp.launch(_deposit_ions_f32, dim=cfg.n_ion, inputs=[ions, self.rho_i32, self.inv_dx, self.inv_dy,
                                                            cfg.nx, cfg.ny, self.ns], device=dev)
        self._mark("dep_i")
        wp.launch(_deposit_electrons_f32, dim=cfg.n_ele,
                  inputs=[ele, self.s, self.radius, self.nring, self.phase, self.rho_e4, self.inv_dx, self.inv_dy,
                          cfg.nx, cfg.ny, self.ns, em], device=dev)
        self._mark("dep_e")
        pa, pc, ps = (self.src_pa, self.src_pc, self.src_ps) if self.em else (self.src_e, self.src_e, self.src_e)
        wp.launch(_reduce_f32, dim=(cfg.ny, cfg.nx), inputs=[self.rho_i32, self.rho_e4, self.ns, self.norm_i,
                                                             self.norm_e, em, self.src_i, self.src_e, pa, pc, ps],
                  device=dev)
        self._mark("reduce")
        wp.launch(_dft_x_fwd, dim=(cfg.ny, self.nhx), inputs=[self.src_i, self.src_e, self.cos_x, self.sin_x, cfg.nx,
                                                              self.keep_col, self.a_i, self.a_e], device=dev)
        if self.em:
            wp.launch(_dft_x_fwd3, dim=(cfg.ny, self.nhx), inputs=[self.src_pa, self.src_pc, self.src_ps, self.cos_x,
                                                                   self.sin_x, cfg.nx, self.keep_col, self.a_pa,
                                                                   self.a_pc, self.a_ps], device=dev)
            t = self.tab
            wp.launch(_dft_y_fwd_solve_em, dim=(cfg.ny, self.nhx),
                      inputs=[self.a_i, self.a_e, self.a_pa, self.a_pc, self.a_ps, self.cos_y, self.sin_y, cfg.ny,
                              1.0 / (cfg.nx * cfg.ny), t["gn"], t["gp"], t["hn"], t["hp"], t["c2"], t["s2"],
                              self.kx, self.ky, self.keep, self.ni_hat, self.ne_hat, self.pe_hat, self.phi_hat,
                              self.db_hat, self.exh, self.eyh], device=dev)
        else:
            wp.launch(_dft_y_fwd_solve, dim=(cfg.ny, self.nhx),
                      inputs=[self.a_i, self.a_e, self.cos_y, self.sin_y, cfg.ny, 1.0 / (cfg.nx * cfg.ny), self.g,
                              self.kx, self.ky, self.keep, self.ni_hat, self.ne_hat, self.phi_hat, self.exh,
                              self.eyh], device=dev)
        wp.launch(_dft_y_inv, dim=(cfg.ny, self.nhx), inputs=[self.exh, self.eyh, self.cos_y, self.sin_y, cfg.ny,
                                                              self.keep, self.bx, self.by], device=dev)
        bdb = self.bx
        if self.em:
            wp.launch(_dft_y_inv1, dim=(cfg.ny, self.nhx), inputs=[self.db_hat, self.cos_y, self.sin_y, cfg.ny,
                                                                   self.keep, self.bdb], device=dev)
            bdb = self.bdb
        wp.launch(_dft_x_inv_f32, dim=(cfg.ny, cfg.nx), inputs=[self.bx, self.by, bdb, self.cos_x, self.sin_x, cfg.nx,
                                                                self.nhx, self.keep_col, em, self.fld], device=dev)
        self._mark("spectral")

    def _fields_double_from_spectra(self):
        """grid_fp32 diagnostics: the double fields (ex, ey, db) from the last solve's partial transforms."""
        cfg, dev = self.cfg, self.dev
        wp.launch(_dft_x_inv, dim=(cfg.ny, cfg.nx), inputs=[self.bx, self.by, self.cos_x, self.sin_x, cfg.nx,
                                                            self.nhx, self.keep_col, self.ex, self.ey], device=dev)
        if self.em:
            wp.launch(_dft_x_inv1, dim=(cfg.ny, cfg.nx), inputs=[self.bdb, self.cos_x, self.sin_x, cfg.nx, self.nhx,
                                                                 self.keep_col, self.db], device=dev)

    def fields_numpy(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """(E_x, E_y, db) on the grid as float64 host arrays, from the last field solve (the single-precision
        fields with grid_fp32)."""
        if self.f32:
            f = self.fld.numpy().astype(np.float64)
            return f[..., 0], f[..., 1], f[..., 2]
        return self.ex.numpy(), self.ey.numpy(), self.db.numpy()

    def field_from(self, ions, ele):
        if self.f32:
            self._field_f32(ions, ele)
            return
        if self.em:
            self._field_em(ions, ele)
            return
        cfg, dev = self.cfg, self.dev
        self._mark("rest")
        self.rho_i.zero_()
        self.rho_e.zero_()
        self._mark("zero")
        wp.launch(_deposit_ions, dim=cfg.n_ion, inputs=[ions, self.rho_i, self.inv_dx, self.inv_dy,
                                                        cfg.nx, cfg.ny, self.ns], device=dev)
        self._mark("dep_i")
        wp.launch(_deposit_electrons, dim=cfg.n_ele, inputs=[ele, self.radius, self.nring, self.phase, self.rho_e,
                                                             self.inv_dx, self.inv_dy, cfg.nx, cfg.ny, self.ns],
                  device=dev)
        self._mark("dep_e")
        wp.launch(_reduce_sources, dim=(cfg.ny, cfg.nx), inputs=[self.rho_i, self.rho_e, self.ns,
                                                                 self.norm_i, self.norm_e, self.src_i, self.src_e],
                  device=dev)
        self._mark("reduce")
        wp.launch(_dft_x_fwd, dim=(cfg.ny, self.nhx), inputs=[self.src_i, self.src_e, self.cos_x, self.sin_x, cfg.nx,
                                                              self.keep_col, self.a_i, self.a_e], device=dev)
        wp.launch(_dft_y_fwd_solve, dim=(cfg.ny, self.nhx),
                  inputs=[self.a_i, self.a_e, self.cos_y, self.sin_y, cfg.ny, 1.0 / (cfg.nx * cfg.ny), self.g,
                          self.kx, self.ky, self.keep, self.ni_hat, self.ne_hat, self.phi_hat, self.exh, self.eyh],
                  device=dev)
        wp.launch(_dft_y_inv, dim=(cfg.ny, self.nhx), inputs=[self.exh, self.eyh, self.cos_y, self.sin_y, cfg.ny,
                                                              self.keep, self.bx, self.by], device=dev)
        wp.launch(_dft_x_inv, dim=(cfg.ny, cfg.nx), inputs=[self.bx, self.by, self.cos_x, self.sin_x, cfg.nx,
                                                            self.nhx, self.keep_col, self.ex, self.ey], device=dev)
        self._mark("spectral")

    def step(self):
        if self.stage2:
            self._step2()
            return
        cfg, dev = self.cfg, self.dev
        lin = 1 if cfg.linear else 0
        gradb = cfg.tau * cfg.d * cfg.beta / 2.0
        for stage in range(4):
            self.field_from(self.ionss, self.eles)
            wp.launch(_stage_ions, dim=cfg.n_ion,
                      inputs=[self.ions0, self.ionss, self.ionsa, self.ex, self.ey, self.inv_dx, self.inv_dy,
                              cfg.nx, cfg.ny, cfg.lx, cfg.ly, cfg.d, cfg.dt, stage, lin], device=dev)
            self._mark("push_i")
            wp.launch(_stage_electrons, dim=cfg.n_ele,
                      inputs=[self.ele0, self.eles, self.elea, self.s, self.radius, self.nring, self.phase,
                              self.ex, self.ey, self.inv_dx, self.inv_dy, cfg.nx, cfg.ny, cfg.lx, cfg.ly,
                              cfg.d, gradb, cfg.beta / 2.0, cfg.dt, stage, lin], device=dev)
            self._mark("push_e")

    def _step2(self):
        cfg, dev = self.cfg, self.dev
        lin = 1 if cfg.linear else 0
        em = 1 if self.em else 0
        if self.f32:
            for stage in range(4):
                self.field_from(self.ionss, self.eles)
                wp.launch(_stage_ions2_f32, dim=cfg.n_ion,
                          inputs=[self.ions0, self.ionss, self.ionsa, self.fld, self.inv_dx, self.inv_dy,
                                  cfg.nx, cfg.ny, cfg.lx, cfg.ly, cfg.d, self.gb_i, cfg.eta_i, cfg.dt, stage, lin,
                                  self.korb],
                          device=dev)
                self._mark("push_i")
                wp.launch(_stage_electrons2_f32, dim=cfg.n_ele,
                          inputs=[self.ele0, self.eles, self.elea, self.s, self.radius, self.nring, self.phase,
                                  self.fld, self.coef_psi, em, self.inv_dx, self.inv_dy,
                                  cfg.nx, cfg.ny, cfg.lx, cfg.ly, cfg.d, self.gradb_e, self.kappa_b, cfg.eta_e,
                                  cfg.dt, stage, lin], device=dev)
                self._mark("push_e")
            return
        for stage in range(4):
            self.field_from(self.ionss, self.eles)
            wp.launch(_stage_ions2, dim=cfg.n_ion,
                      inputs=[self.ions0, self.ionss, self.ionsa, self.ex, self.ey, self.inv_dx, self.inv_dy,
                              cfg.nx, cfg.ny, cfg.lx, cfg.ly, cfg.d, self.gb_i, cfg.eta_i, cfg.dt, stage, lin,
                              self.korb],
                      device=dev)
            self._mark("push_i")
            wp.launch(_stage_electrons2, dim=cfg.n_ele,
                      inputs=[self.ele0, self.eles, self.elea, self.s, self.radius, self.nring, self.phase,
                              self.ex, self.ey, self.db, self.coef_psi, em, self.inv_dx, self.inv_dy,
                              cfg.nx, cfg.ny, cfg.lx, cfg.ly, cfg.d, self.gradb_e, self.kappa_b, cfg.eta_e,
                              cfg.dt, stage, lin], device=dev)
            self._mark("push_e")

    def diag_enqueue(self):
        """Queue the field and flux diagnostics of the current (step-boundary) state into the next buffer
        slot, without synchronising the host."""
        cfg, dev = self.cfg, self.dev
        self.field_from(self.ions0, self.ele0)
        if self.f32:
            self._fields_double_from_spectra()
        wp.launch(_zero_diag_slot, dim=(_N_STRIPES, _NDIAG), inputs=[self.diag_buf, self.slot], device=dev)
        wp.launch(_diag_ions, dim=cfg.n_ion, inputs=[self.ions0, self.ex, self.ey, self.inv_dx, self.inv_dy,
                                                     cfg.nx, cfg.ny, _N_STRIPES, self.diag_buf, self.slot],
                  device=dev)
        if self.stage2:
            wp.launch(_diag_electrons2, dim=cfg.n_ele,
                      inputs=[self.ele0, self.s, self.radius, self.nring, self.phase, self.ex, self.ey, self.db,
                              self.coef_psi, 1 if self.em else 0, self.inv_dx, self.inv_dy, cfg.nx, cfg.ny,
                              _N_STRIPES, self.diag_buf, self.slot], device=dev)
        else:
            wp.launch(_diag_electrons, dim=cfg.n_ele, inputs=[self.ele0, self.s, self.radius, self.nring, self.phase,
                                                              self.ex, self.ey, self.inv_dx, self.inv_dy, cfg.nx,
                                                              cfg.ny, _N_STRIPES, self.diag_buf, self.slot],
                      device=dev)
        wp.launch(_copy_spectra_slot, dim=(cfg.ny, self.nhx), inputs=[self.phi_hat, self.ni_hat, self.phi_buf,
                                                                      self.ni_buf, self.slot], device=dev)
        if self.em:
            wp.launch(_copy_spectrum_slot, dim=(cfg.ny, self.nhx), inputs=[self.db_hat, self.db_buf, self.slot],
                      device=dev)
        if self.ripple:
            wp.launch(_copy_spectrum_slot, dim=(cfg.ny, self.nhx), inputs=[self.ne_hat, self.ne_buf, self.slot],
                      device=dev)
        wp.launch(_next_slot, dim=1, inputs=[self.slot], device=dev)

    def fetch_ne(self, n: int):
        """ne_hat (the deposited, gyrocentre electron density) of the first n queued diagnostics (ripple_diag)."""
        z = self.ne_buf.numpy()[:n]
        return z[..., 0] + 1j * z[..., 1]

    def reset_slot(self):
        self.slot.zero_()

    def fetch(self, n: int):
        """Synchronise; the first n queued diagnostics as (sums (n, NDIAG), phi_hat (n, ny, nhx), n_i_hat)."""
        sums = self.diag_buf.numpy()[:n].sum(axis=1)
        phi = self.phi_buf.numpy()[:n]
        ni = self.ni_buf.numpy()[:n]
        return sums, phi[..., 0] + 1j * phi[..., 1], ni[..., 0] + 1j * ni[..., 1]

    def fetch_db(self, n: int):
        """db_hat (n, ny, nhx) of the first n queued diagnostics (em only; call after fetch)."""
        z = self.db_buf.numpy()[:n]
        return z[..., 0] + 1j * z[..., 1]

    def diagnose(self):
        """Diagnostics of the current state, synchronously."""
        self.reset_slot()
        self.diag_enqueue()
        sums, phi, ni = self.fetch(1)
        return sums[0], phi[0], ni[0]

    def state(self) -> dict[str, np.ndarray]:
        return {"ions": self.ions0.numpy(), "ele": self.ele0.numpy()}

    def set_state(self, ions: np.ndarray, ele: np.ndarray):
        for a in (self.ions0, self.ionss):
            a.assign(wp.array(ions, dtype=wp.float64, device=self.dev))
        for a in (self.ele0, self.eles):
            a.assign(wp.array(ele, dtype=wp.float64, device=self.dev))


def _hermitian_weights(cfg: BoxConfig) -> np.ndarray:
    c = np.full((cfg.ny, cfg.nx // 2 + 1), 2.0)
    c[:, 0] = 1.0
    if cfg.nx % 2 == 0:
        c[:, -1] = 1.0
    return c


def run_box(cfg: BoxConfig, *, device: str | None = None, progress: Callable[[dict], bool] | None = None,
            progress_every_s: float = 20.0, snapshot: str | Path | None = None,
            max_graph_steps: int = 50, host_wait: str = "sleep", batch_seconds: float = 2.0,
            stage2: bool | None = None, prepare_markers: Callable | None = None,
            check_initial: Callable | None = None) -> BoxResult:
    """Run the box.  ``progress(info)`` is called at least every ``progress_every_s`` seconds with the step,
    time and the diagnostic history so far (``info["hist"]``).  If it returns ``"finish"`` the run ends
    there and counts as complete; any other true value pauses it (state saved to ``snapshot`` if given,
    ``complete`` False).  If ``snapshot`` exists the run resumes from it.

    Host waiting.  The diagnostics of several step boundaries (as many as fill about ``batch_seconds`` of
    device time, at most ``kmax``) are queued on the device and fetched in one copy, and the host sleeps for
    90 % of the expected device time of the batch before that copy, so that it does not hold a core
    spin-waiting in the driver.  ``host_wait="spin"`` fetches every diagnostic at once without sleeping (the
    earlier behaviour).  The simulated-time cadence of diagnostics is the same either way; the progress
    callback, pause and finish checks act at batch boundaries."""
    _ensure_warp_init()
    dev = device or default_device()
    t_wall0 = time.perf_counter()
    snap = Path(snapshot) if snapshot is not None else None
    markers = load_markers(cfg, stage2)
    # Optional controlled-start checks always see t=0, even when restoring a
    # snapshot below. The default production path does no extra field solve.
    if prepare_markers is not None:
        prepare_markers(markers)
    box = _Device(cfg, dev, markers, stage2)
    if check_initial is not None:
        box.field_from(box.ions0, box.ele0)
        check_initial(box)
    kx, ky = wavenumbers(cfg)
    KX, KY = np.meshgrid(kx, ky)
    kk = np.sqrt(KX ** 2 + KY ** 2)
    herm = _hermitian_weights(cfg)
    g = response_table(cfg)
    keep = g != 0.0
    denom_e = (kk ** 2 * cfg.lambda_de2 + 1.0 - ive(0, kk ** 2 * cfg.rho_e ** 2))
    shape = np.ones_like(kk)
    if cfg.shape_correction:
        shape = (np.sinc(KX * cfg.lx / cfg.nx / (2 * math.pi)) ** 2 * np.sinc(KY * cfg.ly / cfg.ny / (2 * math.pi)) ** 2)
    n_ky = cfg.ny // 2 + 1
    my_abs = np.abs(np.fft.fftfreq(cfg.ny, d=1.0 / cfg.ny)).astype(int)
    rows_ky = np.repeat(my_abs[:, None], cfg.nx // 2 + 1, axis=1)
    k_bins = np.linspace(0.0, cfg.k_cut, 33)
    kbin_idx = np.clip(np.digitize(kk, k_bins) - 1, 0, len(k_bins) - 2)

    rip_keys = ("rne", "rnew", "rni", "rniw", "rneg", "kse", "ksi", "kyse", "kysi", "nmi", "nme", "nmg")
    hist: dict[str, list] = {k: [] for k in ("t", "W", "phi", "dn", "gi", "ge", "qi", "qe", "w2i", "w2e", "wmi", "wme",
                                              "kys", "ks") + (("dbr", "geb", "qeb") if box.em else ())
                             + (rip_keys if box.ripple else ())}
    mode_hist: dict[tuple[int, int], list] = {tuple(m): [] for m in cfg.track_modes}
    db_modes: dict[tuple[int, int], list] = {tuple(m): [] for m in cfg.track_modes} if box.em else {}
    step0 = 0
    if snap is not None and snap.exists():
        # Windows requires this handle closed before a later pause replaces the snapshot.
        with np.load(snap, allow_pickle=True) as z:
            box.set_state(z["ions"], z["ele"])
            step0 = int(z["step"])
            prev = z["hist"].item()
            for k in hist:
                hist[k] = list(prev.get(k, []))
            pm = z["modes"].item()
            for m in mode_hist:
                mode_hist[m] = list(pm.get(m, []))
            if box.em and "db_modes" in z.files:
                pdb = z["db_modes"].item()
                for m in db_modes:
                    db_modes[m] = list(pdb.get(m, []))

    def record_db(dbh):
        hist["dbr"].append(float(math.sqrt(np.sum(np.abs(dbh) ** 2 * herm))))
        for (mx, my), lst in db_modes.items():
            lst.append(complex(dbh[my % cfg.ny, mx]))

    if box.ripple:
        # particle electron density from the field equation: (k^2 lambda^2 + 1 - G0) phi/tau + G01 db = n_i - Nbar_e
        # (all over S^2), so n_e = Nbar_e + (1 - G0) phi/tau + G01 db and n_i - n_e = k^2 lambda^2 phi/tau
        be = kk ** 2 * cfg.rho_e ** 2
        pol_e = 1.0 - ive(0, be)
        g01_e = ive(0, be) - ive(1, be)
        k2l2 = kk ** 2 * cfg.lambda_de2
        lo_k, hi_k = (x / cfg.rho_e for x in cfg.ripple_window_kre)
        win = keep & (kk >= lo_k) & (kk <= hi_k)

    def record_ripple(phi, ni, ne, dbh):
        # the solve divides by S^2 (deposit and gather), so the field the particles feel is S phi_grid (and S db);
        # in those, D1 phi/tau + G01 db = n_i/S - Nbar_e/S exactly
        nI = np.where(keep, ni / shape, 0.0)
        nG = np.where(keep, ne / shape, 0.0)
        nE = nG + pol_e * np.where(keep, phi * shape, 0.0) / cfg.tau
        if dbh is not None:
            nE = nE + g01_e * np.where(keep, dbh * shape, 0.0)
        ae, ai = np.abs(nE) ** 2 * herm, np.abs(nI) ** 2 * herm
        hist["rne"].append(float(math.sqrt(np.sum(ae))))
        hist["rnew"].append(float(math.sqrt(np.sum(ae * win))))
        hist["rni"].append(float(math.sqrt(np.sum(ai))))
        hist["rniw"].append(float(math.sqrt(np.sum(ai * win))))
        hist["rneg"].append(float(math.sqrt(np.sum(np.abs(nG) ** 2 * herm))))
        for nm, a in (("kse", ae), ("ksi", ai)):
            hist[nm].append(np.bincount(kbin_idx.ravel(), weights=(a * keep).ravel(),
                                        minlength=len(k_bins) - 1).astype(np.float32))
        for nm, a in (("kyse", ae), ("kysi", ai)):
            hist[nm].append(np.bincount(rows_ky.ravel(), weights=a.ravel(), minlength=n_ky)[:n_ky].astype(np.float32))
        for nm, a in (("nmi", nI), ("nme", nE), ("nmg", nG)):
            hist[nm].append([complex(a[my % cfg.ny, mx]) for mx, my in cfg.track_modes])

    def record(step: int, sums, phi, ni):
        p2 = np.abs(phi) ** 2 * herm
        hist["t"].append(step * cfg.dt)
        hist["W"].append(float(np.sum(p2 * denom_e * keep) / cfg.tau ** 2))
        hist["phi"].append(float(math.sqrt(np.sum(p2)) / cfg.tau))
        dn = np.where(keep, ni / shape, 0.0)
        hist["dn"].append(float(math.sqrt(np.sum(np.abs(dn) ** 2 * herm))))
        hist["gi"].append(sums[2] / cfg.n_ion)
        hist["ge"].append(sums[8] / cfg.n_ele)
        hist["qi"].append(sums[3] / cfg.n_ion)
        hist["qe"].append(sums[9] * cfg.tau / cfg.n_ele)
        hist["w2i"].append(sums[1] / cfg.n_ion)
        hist["w2e"].append(sums[7] / cfg.n_ele)
        hist["wmi"].append(sums[0] / cfg.n_ion)
        hist["wme"].append(sums[6] / cfg.n_ele)
        if box.em:
            hist["geb"].append(sums[12] / cfg.n_ele)
            hist["qeb"].append(sums[13] * cfg.tau / cfg.n_ele)
        kys = np.bincount(rows_ky.ravel(), weights=p2.ravel(), minlength=n_ky)[:n_ky]
        hist["kys"].append(kys.astype(np.float32))
        ks = np.bincount(kbin_idx.ravel(), weights=(p2 * keep).ravel(), minlength=len(k_bins) - 1)
        hist["ks"].append(ks.astype(np.float32))
        for (mx, my), lst in mode_hist.items():
            lst.append(complex(phi[my % cfg.ny, mx]))

    use_graph = dev.startswith("cuda")
    n_steps = cfg.n_steps
    de = max(1, int(cfg.diag_every))
    graphs: dict[object, object] = {}
    captured = {"new": False}

    def advance(n: int):
        if n <= 0:
            return
        if not use_graph:
            for _ in range(n):
                box.step()
            return
        chunk = min(n, max_graph_steps)
        while n > 0:
            c = min(chunk, n)
            if c not in graphs:
                with wp.ScopedCapture(device=dev, force_module_load=False) as cap:
                    for _ in range(c):
                        box.step()
                graphs[c] = cap.graph
                captured["new"] = True
            wp.capture_launch(graphs[c])
            n -= c

    def diag_launch():
        if not use_graph:
            box.diag_enqueue()
            return
        if "diag" not in graphs:
            with wp.ScopedCapture(device=dev, force_module_load=False) as cap:
                box.diag_enqueue()
            graphs["diag"] = cap.graph
            captured["new"] = True
        wp.capture_launch(graphs["diag"])

    if use_graph:
        # compile modules outside capture
        box.field_from(box.ionss, box.eles)
        box.reset_slot()
        box.diag_enqueue()
        wp.synchronize_device(dev)
    if step0 == 0:
        s0, p0, n0 = box.diagnose()
        record(0, s0, p0, n0)
        db0 = box.fetch_db(1)[0] if box.em else None
        if box.em:
            record_db(db0)
        if box.ripple:
            record_ripple(p0, n0, box.fetch_ne(1)[0], db0)

    step = step0
    stopped = False
    finished_early = False
    last_prog = time.perf_counter()
    t_run0 = time.perf_counter()
    steps_this_call = 0
    sec_per_step = None
    bad = False
    while step < n_steps:
        if host_wait == "spin" or sec_per_step is None:
            k_batch = 1
        else:
            k_batch = int(max(1, min(box.kmax, batch_seconds / max(sec_per_step * de, 1e-9))))
        box.reset_slot()
        t_q = time.perf_counter()
        captured["new"] = False
        at = []
        cur = step
        for _ in range(k_batch):
            n = min(de, n_steps - cur)
            if n <= 0:
                break
            advance(n)
            diag_launch()
            cur += n
            at.append(cur)
        n_batch = cur - step
        if host_wait != "spin" and sec_per_step is not None and use_graph:
            wait = 0.9 * sec_per_step * n_batch - (time.perf_counter() - t_q)
            if wait > 0.002:
                time.sleep(wait)
        sums_b, phi_b, ni_b = box.fetch(len(at))
        dbb = box.fetch_db(len(at)) if box.em else None
        neb = box.fetch_ne(len(at)) if box.ripple else None
        if not captured["new"]:
            sec_per_step = (time.perf_counter() - t_q) / max(n_batch, 1)
        for j, s_at in enumerate(at):
            record(s_at, sums_b[j], phi_b[j], ni_b[j])
            if dbb is not None:
                record_db(dbb[j])
            if neb is not None:
                record_ripple(phi_b[j], ni_b[j], neb[j], None if dbb is None else dbb[j])
            bad = bad or not np.isfinite(hist["W"][-1])
        step = cur
        steps_this_call += n_batch
        if bad:
            break
        now = time.perf_counter()
        if progress is not None and now - last_prog >= progress_every_s:
            last_prog = now
            info = {"step": step, "n_steps": n_steps, "t": step * cfg.dt, "phi_rms": hist["phi"][-1],
                    "w2_i": hist["w2i"][-1], "w2_e": hist["w2e"][-1]}
            info["hist"] = hist
            ans = progress(info)
            if ans == "finish":
                finished_early = True
                break
            if ans:
                stopped = step < n_steps
                break
    wp.synchronize_device(dev)
    wall = time.perf_counter() - t_run0
    if stopped and snap is not None:
        st = box.state()
        tmp = snap.with_suffix(".tmp.npz")
        more = {"db_modes": np.array(db_modes, dtype=object)} if box.em else {}
        np.savez(tmp, ions=st["ions"], ele=st["ele"], step=step,
                 hist=np.array(hist, dtype=object), modes=np.array(mode_hist, dtype=object), **more)
        tmp.replace(snap)
    elif snap is not None and snap.exists() and not stopped:
        try:
            snap.unlink()
        except OSError:
            pass
    rate = (cfg.n_ion + cfg.n_ele) * steps_this_call / max(wall, 1e-9)
    res = BoxResult(
        config=cfg.to_dict(),
        t=np.asarray(hist["t"]), field_energy=np.asarray(hist["W"]), phi_rms=np.asarray(hist["phi"]),
        dn_rms=np.asarray(hist["dn"]), gamma_i=np.asarray(hist["gi"]), gamma_e=np.asarray(hist["ge"]),
        q_i=np.asarray(hist["qi"]), q_e=np.asarray(hist["qe"]), w2_i=np.asarray(hist["w2i"]),
        w2_e=np.asarray(hist["w2e"]), wmean_i=np.asarray(hist["wmi"]), wmean_e=np.asarray(hist["wme"]),
        modes={m: np.asarray(v) for m, v in mode_hist.items()},
        ky_spectrum=np.asarray(hist["kys"]), ky=2 * math.pi * np.arange(n_ky) / cfg.ly,
        k_spectrum=np.asarray(hist["ks"]), k_bins=k_bins,
        steps_done=step, wall_seconds=time.perf_counter() - t_wall0, marker_steps_per_second=rate,
        complete=(step >= n_steps or finished_early) and not stopped,
        extra={"device": dev, "mean_ring_points": float(np.mean(markers["nring"])),
               "max_ring_points": int(np.max(markers["nring"])), "dt": cfg.dt, "k_cut": cfg.k_cut,
               "k_cut_rho_e": cfg.k_cut * cfg.rho_e, "n_kept_modes": int(np.count_nonzero(g))},
    )
    if box.stage2:
        res.extra.update({"stage2_kernels": True, "kappa_b": cfg.kappa_b, "beta_e": cfg.beta_e,
                          "beta_i": cfg.beta_i})
        if cfg.ion_grad_b:
            xi = box.ions0.numpy()[5]                            # at the end of this call
            res.extra.update({"xi_min": float(xi.min()), "xi_max": float(xi.max()),
                              "xi_rms": float(np.sqrt(np.mean(xi * xi)))})
    if box.em:
        res.extra["db_rms"] = np.asarray(hist["dbr"])           # rms delta B_par / B (grid, all kept modes)
        res.extra["db_modes"] = {m: np.asarray(v) for m, v in db_modes.items()}
        # the db part of the electron particle and energy fluxes (gamma_e and q_e hold the totals; the <E> part is
        # the difference); shorter than t for a run resumed from a snapshot written before these were kept
        res.extra["gamma_e_db"] = np.asarray(hist["geb"])
        res.extra["q_e_db"] = np.asarray(hist["qeb"])
    if box.ripple:
        rip = {k: np.asarray(hist[k]) for k in rip_keys}
        rip.update(window_kre=tuple(cfg.ripple_window_kre), k_bins=k_bins, ky=2 * math.pi * np.arange(n_ky) / cfg.ly,
                   track_modes=[tuple(m) for m in cfg.track_modes],
                   k2lambda2_modes=[float(k2l2[my % cfg.ny, mx]) for mx, my in cfg.track_modes],
                   shape_modes=[float(shape[my % cfg.ny, mx]) for mx, my in cfg.track_modes],
                   n_kept_in_window=int(np.count_nonzero(win)))
        res.extra["ripple"] = rip
    return res


# ---------------------------------------------------------------------------------------------
# analysis
# ---------------------------------------------------------------------------------------------

def fit_mode(t: np.ndarray, z: np.ndarray, t0: float, t1: float) -> tuple[float, float, float]:
    """Fit z ~ exp(-i omega t) over [t0, t1]: returns (omega_r, gamma, rms residual of ln|z|)."""
    sel = (t >= t0) & (t <= t1) & (np.abs(z) > 0)
    tt = t[sel]
    lz = np.log(np.abs(z[sel]))
    ph = np.unwrap(np.angle(z[sel]))
    pa = np.polyfit(tt, lz, 1)
    pp = np.polyfit(tt, ph, 1)
    res = float(np.sqrt(np.mean((lz - np.polyval(pa, tt)) ** 2)))
    return float(-pp[0]), float(pa[0]), res


def linear_phase_growth(t: np.ndarray, energy: np.ndarray, lo: float = 2.0, hi: float = 7.0) -> dict:
    """Growth rate of the field energy in its linear phase: the fit of ln W / 2 over the last stretch
    before the first peak where W lies between W_peak e^-hi and W_peak e^-lo."""
    lw = np.log(np.maximum(energy, 1e-300))
    n = len(lw)
    # first peak: maximum over the run before the energy falls a factor e below it
    i_pk = int(np.argmax(lw))
    run_max = np.maximum.accumulate(lw)
    for j in range(n):
        if lw[j] < run_max[j] - 1.0 and run_max[j] > lw[0] + 4.0:
            i_pk = int(np.argmax(lw[:j]))
            break
    top = lw[i_pk]
    j1 = i_pk
    while j1 > 0 and lw[j1] > top - lo:
        j1 -= 1
    j0 = j1
    while j0 > 0 and lw[j0] > top - hi:
        j0 -= 1
    if j1 - j0 < 4:
        return {"gamma": float("nan"), "t0": float(t[j0]), "t1": float(t[j1]), "t_peak": float(t[i_pk]), "i_peak": i_pk}
    p = np.polyfit(t[j0:j1 + 1], lw[j0:j1 + 1], 1)
    return {"gamma": float(p[0] / 2.0), "t0": float(t[j0]), "t1": float(t[j1]), "t_peak": float(t[i_pk]), "i_peak": i_pk}


def block_mean(x: np.ndarray, n_blocks: int = 8) -> tuple[float, float]:
    """Mean and block-averaged standard error."""
    x = np.asarray(x, dtype=float)
    if len(x) < 2 * n_blocks:
        return float(np.mean(x)), float("nan")
    m = len(x) // n_blocks
    b = x[: m * n_blocks].reshape(n_blocks, m).mean(axis=1)
    return float(np.mean(b)), float(np.std(b, ddof=1) / math.sqrt(n_blocks))


def saturated_stats(res: BoxResult, t0: float, *, d: float, n_blocks: int = 8) -> dict:
    """Saturated-window averages from t0 to the end."""
    sel = res.t >= t0
    if np.count_nonzero(sel) < 2 * n_blocks:
        return {"ok": False}
    out: dict = {"ok": True, "t0": float(t0), "t1": float(res.t[-1])}
    for name, arr in (("gamma_i", res.gamma_i), ("gamma_e", res.gamma_e), ("q_i", res.q_i), ("q_e", res.q_e),
                      ("phi_rms", res.phi_rms), ("dn_rms", res.dn_rms)):
        m, e = block_mean(arr[sel], n_blocks)
        out[name] = m
        out[name + "_err"] = e
    gm = 0.5 * (res.gamma_i[sel] + res.gamma_e[sel])
    m, e = block_mean(gm, n_blocks)
    out["D"] = m / d
    out["D_err"] = e / d
    out["D_i"] = out["gamma_i"] / d
    out["D_e"] = out["gamma_e"] / d
    denom = max(abs(out["gamma_i"]), abs(out["gamma_e"]), 1e-300)
    out["flux_mismatch"] = float((out["gamma_i"] - out["gamma_e"]) / denom)
    # rms quantities are averaged as squares
    out["phi_rms"] = float(np.sqrt(np.mean(res.phi_rms[sel] ** 2)))
    out["dn_rms"] = float(np.sqrt(np.mean(res.dn_rms[sel] ** 2)))
    kys = res.ky_spectrum[sel].mean(axis=0)
    out["ky_peak"] = float(res.ky[int(np.argmax(kys[1:])) + 1])                 # peak of |phi|^2 (k_y != 0)
    ey2 = res.ky ** 2 * kys
    out["ky_peak_Ey"] = float(res.ky[int(np.argmax(ey2))])                       # peak of k_y^2 |phi|^2
    out["ky_mean_Ey"] = float(np.sum(res.ky * ey2) / max(np.sum(ey2), 1e-300))
    out["ky_mean"] = float(np.sum(res.ky * kys) / max(np.sum(kys), 1e-300))
    out["ky0_energy_fraction"] = float(kys[0] / max(np.sum(kys), 1e-300))
    out["w2_i_end"] = float(res.w2_i[-1])
    out["w2_e_end"] = float(res.w2_e[-1])
    # character: steady, bursty or decaying
    g = gm
    h = len(g) // 2
    first, second = np.mean(g[:h]), np.mean(g[h:])
    rel_sd = float(np.std(g) / max(abs(np.mean(g)), 1e-300))
    if abs(np.mean(g)) < 2.0 * (e if np.isfinite(e) else 0.0):
        char = "no measurable flux"
    elif second < 0.5 * first:
        char = "decaying"
    elif rel_sd > 1.0:
        char = "bursty"
    else:
        char = "steady"
    out["character"] = char
    out["flux_rel_sd"] = rel_sd
    out["first_half_D"] = float(first / d)
    out["second_half_D"] = float(second / d)
    return out
