"""Stage 2B: Tilted-B 1D3V kinetic Particle-In-Cell (PIC) solver in NVIDIA Warp.

Pure-Python, OS-portable GPU/CPU solver built to test the **irreversible nonlinear
heating partition** (Q_p, Q_B, Q_e) vs. linear coherent sloshing for open-trap
alpha-channeling modes (Stage 2B of the Open-Trap Moonshot Lab).

Geometry
--------
* 1D periodic spatial box ``x in [0, L_x)`` with ``N_x`` uniform cells.
* Uniform static magnetic field tilted in the x-z plane:
      B_0 = B_0 * (sin(theta) x_hat + cos(theta) z_hat)
  so any 1D electrostatic wavevector k = k_x x_hat has:
      k_par  = k_x * sin(theta)
      k_perp = k_x * cos(theta)
* Exact 3D Boris particle pusher in FP64 with tangent-exact cyclotron rotation
  (zero gyrofrequency dispersion error even at high harmonics n = 13).
* Striped FP64 Cloud-In-Cell (CIC) charge deposition + exact 1D spectral Poisson
  solver in FP64 with three electron models:
    1. ``"static_dielectric"``: exact magnetized perpendicular electron polarization
       ``eps_perp(k) = 1 + (w_pe^2/Om_e^2) * (1 - Gamma_0(b_e))/b_e`` (+ optional
       Baldwin N-3 inductive term). Exact for ``k_par = 0``.
    2. ``"fluid_parallel"``: adds exact leapfrog linearized parallel electron fluid
       along ``b_hat`` with relativistic effective inertia ``m_e / <gamma^-3>_MJ``.
       Because ``w_pe * |sin(theta)| < Om_p`` at ``k_par/k_perp ~ 1e-3``, this is
       100% stable at ion timesteps and conserves ``W_E + W_e_par + sum K_s``!
    3. ``"kinetic"``: full kinetic Boris electrons (optional mass scaling).
* Reversible vs. irreversible heating separation:
    - Tracks total ``Delta K_s``, perpendicular/parallel split ``(Delta K_perp, Delta K_par)``,
      and grid fluid sloshing ``K_coh_s`` throughout linear growth and nonlinear saturation.
    - Supports an **adiabatic field ramp-down** (``lambda: 1 -> 0`` via smooth cosine
      window at the end of the run) that adiabatically extracts residual reversible wave
      sloshing energy and leaves ONLY permanent irreversible heating ``Q_s = Delta K_s(end)``.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Literal, Sequence

import numpy as np
import warp as wp

from .dist import ColdRingDistribution, GyrotropicGrid, SeparableGaussianRing
from .species import C_LIGHT, E_CHARGE, EPS0, Species
from .specfun import gamma_n, juttner_1d_grid

ElectronPICModel = Literal["static_dielectric", "fluid_parallel", "kinetic"]

# Number of atomic reduction stripes for contention-free FP64 CIC deposition (must be a power of 2)
_N_STRIPES = 64
assert (_N_STRIPES & (_N_STRIPES - 1)) == 0, "_N_STRIPES must be a power of 2"

# Maximum timesteps captured in a single CUDA Graph chunk (caps graph capture/instantiation time)
_MAX_GRAPH_CHUNK_STEPS = 64

_WARP_INITIALIZED = False


def _ensure_warp_init() -> None:
    global _WARP_INITIALIZED
    if not _WARP_INITIALIZED:
        wp.config.quiet = True
        wp.init()
        _WARP_INITIALIZED = True


def default_device() -> str:
    """Return ``'cuda:0'`` if a CUDA device is available, else ``'cpu'``."""
    _ensure_warp_init()
    return "cuda:0" if wp.is_cuda_available() else "cpu"


# ---------------------------------------------------------------------------
# Warp GPU/CPU kernels (all FP64 for exact Boris & energy conservation)
# ---------------------------------------------------------------------------


@wp.kernel
def _deposit_cic_striped_kernel(
    x: wp.array(dtype=wp.float64),
    q_weight: wp.float64,
    inv_dx: wp.float64,
    nx: int,
    n_stripes: int,
    rho_striped: wp.array(dtype=wp.float64),
):
    i = wp.tid()
    pos = x[i] * inv_dx
    j0 = int(wp.floor(pos))
    frac = pos - wp.float64(j0)
    # Wrap defensively into [0, nx)
    j0 = j0 % nx
    if j0 < 0:
        j0 += nx
    j1 = j0 + 1
    if j1 >= nx:
        j1 -= nx

    stripe = i % n_stripes
    base = stripe * nx
    wp.atomic_add(rho_striped, base + j0, q_weight * (wp.float64(1.0) - frac))
    wp.atomic_add(rho_striped, base + j1, q_weight * frac)


@wp.kernel
def _reduce_stripes_kernel(
    rho_striped: wp.array(dtype=wp.float64),
    n_stripes: int,
    nx: int,
    bg_charge_density: wp.float64,
    rho_out: wp.array(dtype=wp.float64),
):
    j = wp.tid()
    acc = wp.float64(0.0)
    for s in range(n_stripes):
        acc += rho_striped[s * nx + j]
    rho_out[j] = acc + bg_charge_density


@wp.kernel
def _poisson_dft_modes_kernel(
    rho_ion: wp.array(dtype=wp.float64),
    ne1_re: wp.array(dtype=wp.float64),
    ne1_im: wp.array(dtype=wp.float64),
    k_modes: wp.array(dtype=wp.float64),
    eps_perp: wp.array(dtype=wp.float64),
    mode_mask: wp.array(dtype=wp.float64),
    nx: int,
    use_fluid_e: int,
    e_charge: wp.float64,
    eps0: wp.float64,
    Lx: wp.float64,
    dt: wp.float64,
    sigma_load: wp.float64,
    rho_free_prev_re: wp.array(dtype=wp.float64),
    rho_free_prev_im: wp.array(dtype=wp.float64),
    rho_ext_re: wp.array(dtype=wp.float64),
    rho_ext_im: wp.array(dtype=wp.float64),
    W_load_mode: wp.array(dtype=wp.float64),
    Ex_re: wp.array(dtype=wp.float64),
    Ex_im: wp.array(dtype=wp.float64),
):
    """Compute Fourier modes m = 1..n_modes of E_x from rho_ion, optional fluid n_e1, and exact CN resistive load."""
    idx = wp.tid()
    m = idx + 1
    inv_nx = wp.float64(1.0) / wp.float64(nx)
    two_pi_m_over_nx = wp.float64(2.0 * math.pi) * wp.float64(m) * inv_nx

    re_sum = wp.float64(0.0)
    im_sum = wp.float64(0.0)
    for j in range(nx):
        ang = two_pi_m_over_nx * wp.float64(j)
        rj = rho_ion[j]
        re_sum += rj * wp.cos(ang)
        im_sum -= rj * wp.sin(ang)

    rf_re = re_sum * inv_nx
    rf_im = im_sum * inv_nx
    if use_fluid_e != 0:
        rf_re -= e_charge * ne1_re[idx]
        rf_im -= e_charge * ne1_im[idx]

    mask = mode_mask[idx]
    if mask == wp.float64(0.0):
        Ex_re[idx] = wp.float64(0.0)
        Ex_im[idx] = wp.float64(0.0)
        rho_free_prev_re[idx] = rf_re
        rho_free_prev_im[idx] = rf_im
        return

    denom = eps0 * k_modes[idx] * eps_perp[idx]
    rext_old_re = rho_ext_re[idx]
    rext_old_im = rho_ext_im[idx]

    if sigma_load > wp.float64(0.0):
        # Crank-Nicolson update of external resistive screening charge:
        #   d rho_ext / dt = -i k sigma_load E = -(sigma_load / (eps0 * eps_perp)) * (rho_free + rho_ext)
        alpha = sigma_load * dt / (eps0 * eps_perp[idx])
        half_a = wp.float64(0.5) * alpha
        inv_1pa = wp.float64(1.0) / (wp.float64(1.0) + half_a)
        rext_new_re = ((wp.float64(1.0) - half_a) * rext_old_re - half_a * (rho_free_prev_re[idx] + rf_re)) * inv_1pa
        rext_new_im = ((wp.float64(1.0) - half_a) * rext_old_im - half_a * (rho_free_prev_im[idx] + rf_im)) * inv_1pa
        rho_ext_re[idx] = rext_new_re
        rho_ext_im[idx] = rext_new_im

        ex_old_re = Ex_re[idx]
        ex_old_im = Ex_im[idx]
        tot_re = rf_re + rext_new_re
        tot_im = rf_im + rext_new_im
        ex_new_re = (tot_im / denom) * mask
        ex_new_im = (-tot_re / denom) * mask
        Ex_re[idx] = ex_new_re
        Ex_im[idx] = ex_new_im

        emid_re = wp.float64(0.5) * (ex_old_re + ex_new_re)
        emid_im = wp.float64(0.5) * (ex_old_im + ex_new_im)
        W_load_mode[idx] = W_load_mode[idx] + wp.float64(2.0) * Lx * sigma_load * dt * (
            emid_re * emid_re + emid_im * emid_im
        )
    else:
        tot_re = rf_re + rext_old_re
        tot_im = rf_im + rext_old_im
        Ex_re[idx] = (tot_im / denom) * mask
        Ex_im[idx] = (-tot_re / denom) * mask

    rho_free_prev_re[idx] = rf_re
    rho_free_prev_im[idx] = rf_im


@wp.kernel
def _reconstruct_Ex_kernel(
    Ex_re: wp.array(dtype=wp.float64),
    Ex_im: wp.array(dtype=wp.float64),
    nx: int,
    n_modes: int,
    Ex_grid: wp.array(dtype=wp.float64),
):
    """Inverse DFT from positive modes m = 1..n_modes (exact Hermitian symmetry)."""
    j = wp.tid()
    two_pi_j_over_nx = wp.float64(2.0 * math.pi) * wp.float64(j) / wp.float64(nx)
    acc = wp.float64(0.0)
    for idx in range(n_modes):
        m = idx + 1
        ang = two_pi_j_over_nx * wp.float64(m)
        # 2 * Re(E_m * exp(+i ang)) = 2 * (E_re cos(ang) - E_im sin(ang))
        acc += Ex_re[idx] * wp.cos(ang) - Ex_im[idx] * wp.sin(ang)
    Ex_grid[j] = wp.float64(2.0) * acc


@wp.kernel
def _fluid_electron_step_kernel(
    Ex_re: wp.array(dtype=wp.float64),
    Ex_im: wp.array(dtype=wp.float64),
    k_modes: wp.array(dtype=wp.float64),
    mode_mask: wp.array(dtype=wp.float64),
    dt: wp.float64,
    lam_coupling: wp.float64,
    sin_theta: wp.float64,
    e_over_me_par: wp.float64,
    ne0: wp.float64,
    ue_re: wp.array(dtype=wp.float64),
    ue_im: wp.array(dtype=wp.float64),
    ne1_re: wp.array(dtype=wp.float64),
    ne1_im: wp.array(dtype=wp.float64),
):
    """Exact time-centered leapfrog for linearized parallel electron fluid modes."""
    idx = wp.tid()
    mask = mode_mask[idx]
    if mask == wp.float64(0.0):
        return
    # du_e/dt = -(e / m_e_par) * sin(theta) * (lambda * E_x)
    accel = -e_over_me_par * sin_theta * lam_coupling * dt
    ur = ue_re[idx] + accel * Ex_re[idx]
    ui = ue_im[idx] + accel * Ex_im[idx]
    ue_re[idx] = ur
    ue_im[idx] = ui

    # dn_e1/dt = -i * k_m * sin(theta) * ne0 * u_e
    # (-i) * (ur + i ui) = ui - i ur
    fac = k_modes[idx] * sin_theta * ne0 * dt
    ne1_re[idx] = ne1_re[idx] + fac * ui
    ne1_im[idx] = ne1_im[idx] - fac * ur


@wp.kernel
def _fluid_electron_half_kick_kernel(
    Ex_re: wp.array(dtype=wp.float64),
    Ex_im: wp.array(dtype=wp.float64),
    mode_mask: wp.array(dtype=wp.float64),
    half_dt: wp.float64,
    lam_coupling: wp.float64,
    sin_theta: wp.float64,
    e_over_me_par: wp.float64,
    ue_re: wp.array(dtype=wp.float64),
    ue_im: wp.array(dtype=wp.float64),
):
    idx = wp.tid()
    if mode_mask[idx] == wp.float64(0.0):
        return
    accel = -e_over_me_par * sin_theta * lam_coupling * half_dt
    ue_re[idx] = ue_re[idx] + accel * Ex_re[idx]
    ue_im[idx] = ue_im[idx] + accel * Ex_im[idx]


@wp.kernel
def _boris_push_kernel(
    x: wp.array(dtype=wp.float64),
    vx: wp.array(dtype=wp.float64),
    vy: wp.array(dtype=wp.float64),
    vz: wp.array(dtype=wp.float64),
    Ex_grid: wp.array(dtype=wp.float64),
    inv_dx: wp.float64,
    Lx: wp.float64,
    nx: int,
    dt: wp.float64,
    q_over_m_half_dt_lam: wp.float64,
    tx: wp.float64,
    tz: wp.float64,
    sx: wp.float64,
    sz: wp.float64,
    advance_x: int,
):
    """Exact 3D Boris push in tilted B0 = (Bx, 0, Bz) with CIC E_x gather."""
    i = wp.tid()
    xi = x[i]
    pos = xi * inv_dx
    j0 = int(wp.floor(pos))
    frac = pos - wp.float64(j0)
    j0 = j0 % nx
    if j0 < 0:
        j0 += nx
    j1 = j0 + 1
    if j1 >= nx:
        j1 -= nx

    ex = (wp.float64(1.0) - frac) * Ex_grid[j0] + frac * Ex_grid[j1]

    # Half electric acceleration
    vmx = vx[i] + q_over_m_half_dt_lam * ex
    vmy = vy[i]
    vmz = vz[i]

    # Magnetic rotation: v' = v- + v- x t   (with ty = 0!)
    # (v- x t)_x = vmy * tz
    # (v- x t)_y = vmz * tx - vmx * tz
    # (v- x t)_z = -vmy * tx
    vpx = vmx + vmy * tz
    vpy = vmy + (vmz * tx - vmx * tz)
    vpz = vmz - vmy * tx

    # v+ = v- + v' x s   (with sy = 0!)
    vpl_x = vmx + vpy * sz
    vpl_y = vmy + (vpz * sx - vpx * sz)
    vpl_z = vmz - vpy * sx

    # Second half electric acceleration
    vnew_x = vpl_x + q_over_m_half_dt_lam * ex
    vnew_y = vpl_y
    vnew_z = vpl_z

    vx[i] = vnew_x
    vy[i] = vnew_y
    vz[i] = vnew_z

    if advance_x != 0:
        xnew = xi + vnew_x * dt
        # Periodic wrap into [0, Lx)
        xnew = xnew - Lx * wp.floor(xnew / Lx)
        if xnew >= Lx or xnew < wp.float64(0.0):
            xnew = wp.float64(0.0)
        x[i] = xnew


@wp.kernel
def _diag_sync_species_kernel(
    x: wp.array(dtype=wp.float64),
    vx: wp.array(dtype=wp.float64),
    vy: wp.array(dtype=wp.float64),
    vz: wp.array(dtype=wp.float64),
    Ex_grid: wp.array(dtype=wp.float64),
    inv_dx: wp.float64,
    nx: int,
    n_stripes: int,
    q_over_m_quarter_dt_lam: wp.float64,
    tx_half: wp.float64,
    tz_half: wp.float64,
    sx_half: wp.float64,
    sz_half: wp.float64,
    sin_theta: wp.float64,
    cos_theta: wp.float64,
    # Outputs (accumulated via atomic_add):
    # totals[0] = sum(v_perp^2), totals[1] = sum(v_par^2), totals[2] = sum(vx)
    totals: wp.array(dtype=wp.float64),
    # Grid fluid moments (striped to avoid atomic bottlenecks):
    n_grid_s: wp.array(dtype=wp.float64),
    px_grid_s: wp.array(dtype=wp.float64),
    py_grid_s: wp.array(dtype=wp.float64),
    pz_grid_s: wp.array(dtype=wp.float64),
):
    """Synchronize v^{n-1/2} -> v^n via half-step Boris (non-mutating) and accumulate energy + fluid moments."""
    i = wp.tid()
    pos = x[i] * inv_dx
    j0 = int(wp.floor(pos))
    frac = pos - wp.float64(j0)
    j0 = j0 % nx
    if j0 < 0:
        j0 += nx
    j1 = j0 + 1
    if j1 >= nx:
        j1 -= nx

    ex = (wp.float64(1.0) - frac) * Ex_grid[j0] + frac * Ex_grid[j1]

    # Half-step Boris (+dt/2) without mutating vx, vy, vz
    vmx = vx[i] + q_over_m_quarter_dt_lam * ex
    vmy = vy[i]
    vmz = vz[i]

    vpx = vmx + vmy * tz_half
    vpy = vmy + (vmz * tx_half - vmx * tz_half)
    vpz = vmz - vmy * tx_half

    vsn_x = vmx + vpy * sz_half + q_over_m_quarter_dt_lam * ex
    vsn_y = vmy + (vpz * sx_half - vpx * sz_half)
    vsn_z = vmz - vpy * sx_half

    v_par = vsn_x * sin_theta + vsn_z * cos_theta
    v_e1 = vsn_x * cos_theta - vsn_z * sin_theta
    v_perp2 = v_e1 * v_e1 + vsn_y * vsn_y
    v_par2 = v_par * v_par

    # Accumulate into striped buffers for low contention
    stripe = i % n_stripes
    tbase = stripe * 3
    wp.atomic_add(totals, tbase + 0, v_perp2)
    wp.atomic_add(totals, tbase + 1, v_par2)
    wp.atomic_add(totals, tbase + 2, vsn_x)

    w0 = wp.float64(1.0) - frac
    w1 = frac
    gbase = stripe * nx
    wp.atomic_add(n_grid_s, gbase + j0, w0)
    wp.atomic_add(n_grid_s, gbase + j1, w1)
    wp.atomic_add(px_grid_s, gbase + j0, w0 * vsn_x)
    wp.atomic_add(px_grid_s, gbase + j1, w1 * vsn_x)
    wp.atomic_add(py_grid_s, gbase + j0, w0 * vsn_y)
    wp.atomic_add(py_grid_s, gbase + j1, w1 * vsn_y)
    wp.atomic_add(pz_grid_s, gbase + j0, w0 * vsn_z)
    wp.atomic_add(pz_grid_s, gbase + j1, w1 * vsn_z)


@wp.kernel
def _build_dft_trig_table_kernel(
    active_modes: wp.array(dtype=wp.int32),
    nx: int,
    cos_table: wp.array(dtype=wp.float64),
    sin_table: wp.array(dtype=wp.float64),
):
    """Precompute FP64 cos/sin DFT factors for all active modes once per run."""
    tid = wp.tid()
    a = tid // nx
    j = tid - a * nx
    m = active_modes[a] + 1
    inv_nx = wp.float64(1.0) / wp.float64(nx)
    ang = wp.float64(2.0 * math.pi) * wp.float64(m) * inv_nx * wp.float64(j)
    cos_table[tid] = wp.cos(ang)
    sin_table[tid] = wp.sin(ang)


@wp.kernel
def _boris_push_and_deposit_kernel(
    x: wp.array(dtype=wp.float64),
    vx: wp.array(dtype=wp.float64),
    vy: wp.array(dtype=wp.float64),
    vz: wp.array(dtype=wp.float64),
    Ex_grid: wp.array(dtype=wp.float64),
    inv_dx: wp.float64,
    Lx: wp.float64,
    nx: int,
    dt: wp.float64,
    q_over_m_half_dt_lam: wp.float64,
    tx: wp.float64,
    tz: wp.float64,
    sx: wp.float64,
    sz: wp.float64,
    q_weight: wp.float64,
    n_stripes: int,
    rho_striped: wp.array(dtype=wp.float64),
):
    """Fused 3D Boris push + striped FP64 CIC charge deposit (avoids re-reading x[i])."""
    i = wp.tid()
    xi = x[i]
    pos = xi * inv_dx
    j0 = int(wp.floor(pos))
    frac = pos - wp.float64(j0)
    if j0 < 0 or j0 >= nx:
        j0 = j0 % nx
        if j0 < 0:
            j0 += nx
    j1 = j0 + 1
    if j1 >= nx:
        j1 -= nx

    ex = (wp.float64(1.0) - frac) * Ex_grid[j0] + frac * Ex_grid[j1]

    # Half electric acceleration
    vmx = vx[i] + q_over_m_half_dt_lam * ex
    vmy = vy[i]
    vmz = vz[i]

    # Magnetic rotation: v' = v- + v- x t   (with ty = 0)
    vpx = vmx + vmy * tz
    vpy = vmy + (vmz * tx - vmx * tz)
    vpz = vmz - vmy * tx

    # v+ = v- + v' x s   (with sy = 0)
    vpl_x = vmx + vpy * sz
    vpl_y = vmy + (vpz * sx - vpx * sz)
    vpl_z = vmz - vpy * sx

    # Second half electric acceleration
    vnew_x = vpl_x + q_over_m_half_dt_lam * ex
    vnew_y = vpl_y
    vnew_z = vpl_z

    vx[i] = vnew_x
    vy[i] = vnew_y
    vz[i] = vnew_z

    xnew = xi + vnew_x * dt
    # Periodic wrap into [0, Lx) without unconditional FP64 division on the common in-box path
    if xnew >= Lx:
        xnew = xnew - Lx
        if xnew >= Lx:
            xnew = xnew - Lx * wp.floor(xnew / Lx)
    elif xnew < wp.float64(0.0):
        xnew = xnew + Lx
        if xnew < wp.float64(0.0):
            xnew = xnew - Lx * wp.floor(xnew / Lx)
    if xnew >= Lx or xnew < wp.float64(0.0):
        xnew = wp.float64(0.0)
    x[i] = xnew

    # Immediate striped FP64 CIC deposit using xnew already in register
    pos_d = xnew * inv_dx
    d0 = int(wp.floor(pos_d))
    frac_d = pos_d - wp.float64(d0)
    if d0 < 0 or d0 >= nx:
        d0 = d0 % nx
        if d0 < 0:
            d0 += nx
    d1 = d0 + 1
    if d1 >= nx:
        d1 -= nx

    stripe = i & (n_stripes - 1)
    base = stripe * nx
    wp.atomic_add(rho_striped, base + d0, q_weight * (wp.float64(1.0) - frac_d))
    wp.atomic_add(rho_striped, base + d1, q_weight * frac_d)


@wp.kernel
def _reduce_and_zero_stripes_kernel(
    rho_striped: wp.array(dtype=wp.float64),
    n_stripes: int,
    nx: int,
    bg_charge_density: wp.float64,
    rho_out: wp.array(dtype=wp.float64),
):
    """Reduce striped CIC density into rho_out and zero rho_striped for the next step."""
    j = wp.tid()
    acc = wp.float64(0.0)
    for s in range(n_stripes):
        k = s * nx + j
        acc += rho_striped[k]
        rho_striped[k] = wp.float64(0.0)
    rho_out[j] = acc + bg_charge_density


@wp.kernel
def _fluid_e_and_poisson_active_kernel(
    rho_ion: wp.array(dtype=wp.float64),
    active_modes: wp.array(dtype=wp.int32),
    cos_table: wp.array(dtype=wp.float64),
    sin_table: wp.array(dtype=wp.float64),
    k_modes: wp.array(dtype=wp.float64),
    eps_perp: wp.array(dtype=wp.float64),
    nx: int,
    use_fluid_e: int,
    sin_theta: wp.float64,
    e_over_me_par: wp.float64,
    ne0: wp.float64,
    e_charge: wp.float64,
    eps0: wp.float64,
    Lx: wp.float64,
    dt: wp.float64,
    n_steps_main: int,
    quench_steps: int,
    sigma_load_phys: wp.float64,
    step_d: wp.array(dtype=wp.int32),
    ue_re: wp.array(dtype=wp.float64),
    ue_im: wp.array(dtype=wp.float64),
    ne1_re: wp.array(dtype=wp.float64),
    ne1_im: wp.array(dtype=wp.float64),
    rho_free_prev_re: wp.array(dtype=wp.float64),
    rho_free_prev_im: wp.array(dtype=wp.float64),
    rho_ext_re: wp.array(dtype=wp.float64),
    rho_ext_im: wp.array(dtype=wp.float64),
    W_load_mode: wp.array(dtype=wp.float64),
    Ex_re: wp.array(dtype=wp.float64),
    Ex_im: wp.array(dtype=wp.float64),
):
    """Fused fluid-electron leapfrog + precomputed-trig active-mode spectral Poisson + CN load."""
    a = wp.tid()
    idx = active_modes[a]
    step = step_d[0]

    ex_old_re = Ex_re[idx]
    ex_old_im = Ex_im[idx]

    # 1. Exact time-centered leapfrog for linearized parallel electron fluid (steps >= 1)
    ne_r = ne1_re[idx]
    ne_i = ne1_im[idx]
    if use_fluid_e != 0 and step > 0:
        accel = -e_over_me_par * sin_theta * dt
        ur = ue_re[idx] + accel * ex_old_re
        ui = ue_im[idx] + accel * ex_old_im
        ue_re[idx] = ur
        ue_im[idx] = ui

        fac = k_modes[idx] * sin_theta * ne0 * dt
        ne_r = ne_r + fac * ui
        ne_i = ne_i - fac * ur
        ne1_re[idx] = ne_r
        ne1_im[idx] = ne_i

    # 2. Active-mode DFT using precomputed FP64 cos/sin table
    inv_nx = wp.float64(1.0) / wp.float64(nx)
    base = a * nx
    re_sum = wp.float64(0.0)
    im_sum = wp.float64(0.0)
    for j in range(nx):
        rj = rho_ion[j]
        re_sum += rj * cos_table[base + j]
        im_sum -= rj * sin_table[base + j]

    rf_re = re_sum * inv_nx
    rf_im = im_sum * inv_nx
    if use_fluid_e != 0:
        rf_re -= e_charge * ne_r
        rf_im -= e_charge * ne_i

    # 3. Fixed-omega resistive load ramp computed on-device from step counter
    sigma_load = wp.float64(0.0)
    if quench_steps > 0 and step > n_steps_main:
        frac_q = wp.float64(step - n_steps_main) / wp.float64(quench_steps)
        ramp_on = wp.min(wp.float64(1.0), frac_q / wp.float64(0.20))
        sigma_load = sigma_load_phys * (wp.float64(0.5) * (wp.float64(1.0) - wp.cos(wp.float64(math.pi) * ramp_on)))

    denom = eps0 * k_modes[idx] * eps_perp[idx]
    rext_old_re = rho_ext_re[idx]
    rext_old_im = rho_ext_im[idx]

    if sigma_load > wp.float64(0.0):
        alpha = sigma_load * dt / (eps0 * eps_perp[idx])
        half_a = wp.float64(0.5) * alpha
        inv_1pa = wp.float64(1.0) / (wp.float64(1.0) + half_a)
        rext_new_re = ((wp.float64(1.0) - half_a) * rext_old_re - half_a * (rho_free_prev_re[idx] + rf_re)) * inv_1pa
        rext_new_im = ((wp.float64(1.0) - half_a) * rext_old_im - half_a * (rho_free_prev_im[idx] + rf_im)) * inv_1pa
        rho_ext_re[idx] = rext_new_re
        rho_ext_im[idx] = rext_new_im

        tot_re = rf_re + rext_new_re
        tot_im = rf_im + rext_new_im
        ex_new_re = tot_im / denom
        ex_new_im = -tot_re / denom
        Ex_re[idx] = ex_new_re
        Ex_im[idx] = ex_new_im

        emid_re = wp.float64(0.5) * (ex_old_re + ex_new_re)
        emid_im = wp.float64(0.5) * (ex_old_im + ex_new_im)
        W_load_mode[idx] = W_load_mode[idx] + wp.float64(2.0) * Lx * sigma_load * dt * (
            emid_re * emid_re + emid_im * emid_im
        )
    else:
        tot_re = rf_re + rext_old_re
        tot_im = rf_im + rext_old_im
        Ex_re[idx] = tot_im / denom
        Ex_im[idx] = -tot_re / denom

    rho_free_prev_re[idx] = rf_re
    rho_free_prev_im[idx] = rf_im


@wp.kernel
def _reconstruct_Ex_active_kernel(
    Ex_re: wp.array(dtype=wp.float64),
    Ex_im: wp.array(dtype=wp.float64),
    active_modes: wp.array(dtype=wp.int32),
    cos_table: wp.array(dtype=wp.float64),
    sin_table: wp.array(dtype=wp.float64),
    nx: int,
    n_active: int,
    Ex_grid: wp.array(dtype=wp.float64),
    step_d: wp.array(dtype=wp.int32),
):
    """Inverse DFT over active modes using precomputed FP64 trig tables + step increment."""
    j = wp.tid()
    acc = wp.float64(0.0)
    for a in range(n_active):
        idx = active_modes[a]
        t_off = a * nx + j
        acc += Ex_re[idx] * cos_table[t_off] - Ex_im[idx] * sin_table[t_off]
    Ex_grid[j] = wp.float64(2.0) * acc
    if j == 0:
        step_d[0] = step_d[0] + 1


@wp.kernel
def _diag_fields_to_hist_kernel(
    Ex_re: wp.array(dtype=wp.float64),
    Ex_im: wp.array(dtype=wp.float64),
    eps_perp: wp.array(dtype=wp.float64),
    W_load_mode: wp.array(dtype=wp.float64),
    ue_re: wp.array(dtype=wp.float64),
    ue_im: wp.array(dtype=wp.float64),
    track_idx: wp.array(dtype=wp.int32),
    n_modes: int,
    n_track: int,
    use_fluid_e: int,
    eps0_Lx: wp.float64,
    accel_half_dt: wp.float64,
    we_par_fac: wp.float64,
    diag_cursor_d: wp.array(dtype=wp.int32),
    WE_hist: wp.array(dtype=wp.float64),
    We_par_hist: wp.array(dtype=wp.float64),
    Wload_hist: wp.array(dtype=wp.float64),
    Px_hist: wp.array(dtype=wp.float64),
    Em_re_hist: wp.array(dtype=wp.float64),
    Em_im_hist: wp.array(dtype=wp.float64),
):
    """Record field and fluid-electron diagnostics into device history slot diag_cursor_d[0]."""
    d_idx = diag_cursor_d[0]
    we_sum = wp.float64(0.0)
    wload_sum = wp.float64(0.0)
    wep_sum = wp.float64(0.0)
    for idx in range(n_modes):
        er = Ex_re[idx]
        ei = Ex_im[idx]
        we_sum += eps_perp[idx] * (er * er + ei * ei)
        wload_sum += W_load_mode[idx]
        if use_fluid_e != 0:
            ur = ue_re[idx] + accel_half_dt * er
            ui = ue_im[idx] + accel_half_dt * ei
            wep_sum += ur * ur + ui * ui

    WE_hist[d_idx] = eps0_Lx * we_sum
    Wload_hist[d_idx] = wload_sum
    We_par_hist[d_idx] = we_par_fac * wep_sum if use_fluid_e != 0 else wp.float64(0.0)
    Px_hist[d_idx] = wp.float64(0.0)

    base = d_idx * n_track
    for t_i in range(n_track):
        m_idx = track_idx[t_i]
        Em_re_hist[base + t_i] = Ex_re[m_idx]
        Em_im_hist[base + t_i] = Ex_im[m_idx]


@wp.kernel
def _diag_reduce_grid_and_zero_kernel(
    n_grid_s: wp.array(dtype=wp.float64),
    px_grid_s: wp.array(dtype=wp.float64),
    py_grid_s: wp.array(dtype=wp.float64),
    pz_grid_s: wp.array(dtype=wp.float64),
    n_stripes: int,
    nx: int,
    kcoh_cell: wp.array(dtype=wp.float64),
):
    """Reduce striped fluid-moment grids per cell and zero them for the next species/diag."""
    j = wp.tid()
    n_g = wp.float64(0.0)
    px_g = wp.float64(0.0)
    py_g = wp.float64(0.0)
    pz_g = wp.float64(0.0)
    for s in range(n_stripes):
        k = s * nx + j
        n_g += n_grid_s[k]
        px_g += px_grid_s[k]
        py_g += py_grid_s[k]
        pz_g += pz_grid_s[k]
        n_grid_s[k] = wp.float64(0.0)
        px_grid_s[k] = wp.float64(0.0)
        py_grid_s[k] = wp.float64(0.0)
        pz_grid_s[k] = wp.float64(0.0)
    if n_g > wp.float64(1e-12):
        kcoh_cell[j] = (px_g * px_g + py_g * py_g + pz_g * pz_g) / n_g
    else:
        kcoh_cell[j] = wp.float64(0.0)


@wp.kernel
def _diag_finish_species_kernel(
    totals: wp.array(dtype=wp.float64),
    kcoh_cell: wp.array(dtype=wp.float64),
    n_stripes: int,
    nx: int,
    s_idx: int,
    n_diag: int,
    half_m_wm: wp.float64,
    m_wm: wp.float64,
    is_last_species: int,
    diag_cursor_d: wp.array(dtype=wp.int32),
    Kp_hist: wp.array(dtype=wp.float64),
    Kz_hist: wp.array(dtype=wp.float64),
    Kcoh_hist: wp.array(dtype=wp.float64),
    Px_hist: wp.array(dtype=wp.float64),
):
    """Finish per-species diagnostic reduction into device history and zero totals buffer."""
    d_idx = diag_cursor_d[0]
    t0 = wp.float64(0.0)
    t1 = wp.float64(0.0)
    t2 = wp.float64(0.0)
    for s in range(n_stripes):
        base = s * 3
        t0 += totals[base + 0]
        t1 += totals[base + 1]
        t2 += totals[base + 2]
        totals[base + 0] = wp.float64(0.0)
        totals[base + 1] = wp.float64(0.0)
        totals[base + 2] = wp.float64(0.0)

    kcoh_sum = wp.float64(0.0)
    for j in range(nx):
        kcoh_sum += kcoh_cell[j]

    slot = s_idx * n_diag + d_idx
    Kp_hist[slot] = half_m_wm * t0
    Kz_hist[slot] = half_m_wm * t1
    Kcoh_hist[slot] = half_m_wm * kcoh_sum
    Px_hist[d_idx] = Px_hist[d_idx] + m_wm * t2

    if is_last_species != 0:
        diag_cursor_d[0] = d_idx + 1


# ---------------------------------------------------------------------------
# Public configuration, species loader, and result dataclasses
# ---------------------------------------------------------------------------


@dataclass
class PICSpeciesSpec:
    """One kinetic species in the 1D3V PIC simulation."""

    species: Species
    n_particles: int
    dist: ColdRingDistribution | SeparableGaussianRing | GyrotropicGrid | None = None
    k_phi: int = 8  # uniform gyro-angle quiet-start multiplicity (must divide n_particles)


@dataclass
class PICConfig:
    """Configuration for a 1D3V tilted-B electrostatic PIC run."""

    B0: float
    Lx: float
    nx: int
    theta_rad: float
    dt: float
    n_steps: int
    electron_species: Species | None = None
    electron_model: ElectronPICModel = "fluid_parallel"
    include_n3_em_inductive: bool = False
    use_rel_electron_inertia: bool = True
    allowed_modes: tuple[int, ...] | None = None  # None => all m = 1..nx//2 - 1
    seed_mode: int = 1
    seed_displacement_frac: float = 1e-4  # delta_x / Lx sinusoidal seed on mode seed_mode
    seed_species: str | None = None       # None => displace all kinetic species equally
    quench_steps: int = 0                 # fixed-omega resistive wave-load quench steps appended after n_steps
    quench_sigma_over_eps0_Omp: float = 40.0  # dimensionless load conductivity sigma_load / (eps0 * Om_p)
    diag_every: int = 20
    rng_seed: int = 42
    device: str | None = None
    fast_launch: bool = True


@dataclass
class PICResult:
    """Complete time-series and reversible-vs-irreversible heating summary from a 1D3V PIC run."""

    config: PICConfig
    species_names: list[str]
    t: np.ndarray                         # [s]
    t_gyro_p: np.ndarray                  # t * Om_p / (2 pi)
    lambda_ramp: np.ndarray               # 1.0 during main run, 0.0 during resistive load quench
    W_E: np.ndarray                       # total electric field energy [J/m^2]
    W_e_par: np.ndarray                   # parallel fluid electron kinetic energy [J/m^2]
    W_load: np.ndarray                    # cumulative reversible wave energy extracted into resistive load [J/m^2]
    E_mode_amp: np.ndarray                # shape (n_diag, n_track_modes): |E_m| [V/m]
    E_mode_re: np.ndarray                 # shape (n_diag, n_track_modes): Re(E_m) [V/m]
    E_mode_im: np.ndarray                 # shape (n_diag, n_track_modes): Im(E_m) [V/m]
    tracked_modes: tuple[int, ...]        # 1-based mode numbers corresponding to columns of E_mode_*
    K_species: dict[str, np.ndarray]      # total kinetic energy [J/m^2]
    K_perp_species: dict[str, np.ndarray] # perp kinetic energy [J/m^2]
    K_par_species: dict[str, np.ndarray]  # parallel kinetic energy [J/m^2]
    K_coh_species: dict[str, np.ndarray]  # coherent grid fluid sloshing energy [J/m^2]
    E_total: np.ndarray                   # W_E + W_e_par + W_load + sum(K_species) [J/m^2]
    P_x_total: np.ndarray                 # total x-momentum [kg/(m s)]
    wall_seconds: float
    device: str
    summary: dict[str, float] = field(default_factory=dict)


# ---------------------------------------------------------------------------
# Quiet-start velocity samplers
# ---------------------------------------------------------------------------


def _sample_vperp_vpar(
    sp: Species,
    dist: ColdRingDistribution | SeparableGaussianRing | GyrotropicGrid | None,
    n_sites: int,
    rng: np.random.Generator,
) -> tuple[np.ndarray, np.ndarray]:
    """Draw ``n_sites`` stratified ``(v_perp, v_par)`` pairs matching ``dist`` (or Maxwellian)."""
    # Stratified uniform quantiles in (0, 1) with random permutation for low discrepancy
    u1 = (np.arange(n_sites, dtype=np.float64) + rng.random(n_sites)) / float(n_sites)
    u2 = (np.arange(n_sites, dtype=np.float64) + rng.random(n_sites)) / float(n_sites)
    rng.shuffle(u1)
    rng.shuffle(u2)
    u1 = np.clip(u1, 1e-12, 1.0 - 1e-12)
    u2 = np.clip(u2, 1e-12, 1.0 - 1e-12)

    if dist is None:
        # Isotropic Maxwellian with v_th = sqrt(2 T / m)
        v_th = sp.v_th
        v_perp = v_th * np.sqrt(-np.log(1.0 - u1))
        # Exact inverse normal via erfinv from scipy
        from scipy.special import erfinv

        v_par = v_th * erfinv(2.0 * u2 - 1.0)
        return v_perp, v_par

    if isinstance(dist, ColdRingDistribution):
        v_perp = np.full(n_sites, dist.v_h0, dtype=np.float64)
        v_par = np.zeros(n_sites, dtype=np.float64)
        return v_perp, v_par

    if isinstance(dist, SeparableGaussianRing):
        from scipy.special import erfinv

        vp, wp_w, fp = dist.perp_grid_and_weights()
        pdf_vp = 2.0 * math.pi * vp * wp_w * fp
        pdf_vp = np.maximum(pdf_vp, 0.0)
        cdf_vp = np.cumsum(pdf_vp)
        cdf_vp /= cdf_vp[-1]
        # Centered Voronoi cell edges around each Gauss-Legendre node (unbiased mean & variance!)
        mids = 0.5 * (vp[:-1] + vp[1:])
        v_lo = max(0.0, float(vp[0] - 0.5 * wp_w[0]))
        v_hi = float(vp[-1] + 0.5 * wp_w[-1])
        vp_edges = np.concatenate(([v_lo], mids, [v_hi]))
        cdf_edges = np.concatenate(([0.0], cdf_vp))
        v_perp = np.interp(u1, cdf_edges, vp_edges)
        v_par = dist.v_th_par * erfinv(2.0 * u2 - 1.0)
        return v_perp, v_par

    if isinstance(dist, GyrotropicGrid):
        # 2D exact inverse-CDF over (v_perp, v_par) cylindrical volume weights with Voronoi cell interiors
        vp = dist.v_perp
        vz = dist.v_par
        wp_w = dist.w_perp
        wz_w = dist.w_par
        assert wp_w is not None and wz_w is not None
        prob_2d = (2.0 * math.pi * vp * wp_w)[:, None] * wz_w[None, :] * np.maximum(dist.f, 0.0)
        flat = prob_2d.ravel()
        total = float(np.sum(flat))
        if total <= 0.0:
            raise ValueError("GyrotropicGrid has zero probability mass.")
        cdf = np.cumsum(flat) / total
        idx_flat = np.searchsorted(cdf, u1, side="right")
        idx_flat = np.clip(idx_flat, 0, flat.size - 1)
        ip = idx_flat // vz.size
        iz = idx_flat % vz.size

        # Exact Voronoi cell edges (zero endpoint clipping atoms!)
        vp_mids = 0.5 * (vp[:-1] + vp[1:])
        vp_lo_arr = np.concatenate(([vp[0]], vp_mids))
        vp_hi_arr = np.concatenate((vp_mids, [vp[-1]]))
        vz_mids = 0.5 * (vz[:-1] + vz[1:])
        vz_lo_arr = np.concatenate(([vz[0]], vz_mids))
        vz_hi_arr = np.concatenate((vz_mids, [vz[-1]]))

        j1 = rng.random(n_sites)
        j2 = rng.random(n_sites)
        # Cylindrical-area draw in v_perp cell [a, b]: sqrt(a^2 + u * (b^2 - a^2)) preserves exact 2 pi v_perp dv_perp!
        a2 = vp_lo_arr[ip] ** 2
        b2 = vp_hi_arr[ip] ** 2
        v_perp = np.sqrt(a2 + j1 * (b2 - a2))
        v_par = vz_lo_arr[iz] + j2 * (vz_hi_arr[iz] - vz_lo_arr[iz])
        return v_perp, v_par

    raise TypeError(f"Unsupported distribution type {type(dist)!r}")


def _load_quiet_start_species(
    spec: PICSpeciesSpec,
    Lx: float,
    theta_rad: float,
    rng: np.random.Generator,
    seed_mode: int,
    seed_disp: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Load quiet-start ``(x, vx, vy, vz)`` with exact ``k_phi``-fold gyro-symmetry at every site."""
    k_phi = max(1, int(spec.k_phi))
    if spec.n_particles % k_phi != 0:
        raise ValueError(f"n_particles={spec.n_particles} must be divisible by k_phi={k_phi}")
    n_sites = spec.n_particles // k_phi

    # Uniform spatial sites across [0, Lx)
    x_sites = (np.arange(n_sites, dtype=np.float64) + 0.5) * (Lx / float(n_sites))
    if seed_disp != 0.0 and seed_mode > 0:
        k0 = 2.0 * math.pi * seed_mode / Lx
        x_sites = (x_sites + seed_disp * np.sin(k0 * x_sites)) % Lx

    vp_sites, vz_sites = _sample_vperp_vpar(spec.species, spec.dist, n_sites, rng)
    phi0_sites = rng.uniform(0.0, 2.0 * math.pi / k_phi, size=n_sites)

    # Expand k_phi gyro-angles per spatial site
    phi_offsets = (2.0 * math.pi / k_phi) * np.arange(k_phi, dtype=np.float64)
    phi = (phi0_sites[:, None] + phi_offsets[None, :]).ravel()
    vp = np.repeat(vp_sites, k_phi)
    vpar = np.repeat(vz_sites, k_phi)
    x = np.repeat(x_sites, k_phi)

    ct = math.cos(theta_rad)
    st = math.sin(theta_rad)
    cphi = np.cos(phi)
    sphi = np.sin(phi)

    vx = vp * cphi * ct + vpar * st
    vy = vp * sphi
    vz = -vp * cphi * st + vpar * ct
    return x, vx, vy, vz


def _boris_t_s(q_over_m: float, B0: float, dt: float, theta_rad: float) -> tuple[float, float, float, float]:
    """Exact tangent-corrected Boris rotation vectors ``(tx, tz, sx, sz)`` for tilted ``B0``."""
    om_signed = q_over_m * B0
    half_angle = 0.5 * om_signed * dt
    t_mag = math.tan(half_angle)
    st = math.sin(theta_rad)
    ct = math.cos(theta_rad)
    tx = t_mag * st
    tz = t_mag * ct
    denom = 1.0 + tx * tx + tz * tz
    sx = (2.0 * tx) / denom
    sz = (2.0 * tz) / denom
    return tx, tz, sx, sz


def _compute_eps_perp_modes(
    cfg: PICConfig,
    k_modes: np.ndarray,
) -> tuple[np.ndarray, float]:
    """Compute per-mode perpendicular electron dielectric ``eps_perp(k_m)`` and relativistic ``m_e_par``."""
    if cfg.electron_model == "kinetic" or cfg.electron_species is None:
        return np.ones_like(k_modes), 1.0

    sp_e = cfg.electron_species
    Om_e = sp_e.omega_c(cfg.B0, signed=False)
    wp_e2 = sp_e.omega_p2
    ct = math.cos(cfg.theta_rad)
    k_perp = np.abs(k_modes * ct)
    rho_e = sp_e.rho_t(cfg.B0)

    eps_p = np.ones_like(k_modes, dtype=np.float64)
    ct2 = ct * ct
    for idx, kp in enumerate(k_perp):
        be = (kp * rho_e) ** 2
        if be < 1e-12:
            flr_fac = 1.0 - 0.75 * be
        else:
            flr_fac = (1.0 - gamma_n(0, be)) / be
        # Exact projection of perpendicular electron polarization onto k_hat: cos^2(theta) * Q_{e,xx}!
        chi_e_perp = ct2 * (wp_e2 / (Om_e * Om_e)) * flr_fac
        if cfg.include_n3_em_inductive and kp > 0.0:
            chi_e_perp += ct2 * (wp_e2 * wp_e2) / (Om_e * Om_e * kp * kp * C_LIGHT * C_LIGHT)
        eps_p[idx] = 1.0 + chi_e_perp

    if cfg.use_rel_electron_inertia and sp_e.T_eV > 0.0:
        theta_e = round((sp_e.T_eV * E_CHARGE) / (sp_e.mass * C_LIGHT * C_LIGHT), 12)
        beta_mj, wf_mj = juttner_1d_grid(theta_e)
        inv_g3 = float(np.sum(wf_mj * ((1.0 - beta_mj * beta_mj) ** 1.5)))
        m_e_par = sp_e.mass / max(inv_g3, 1e-6)
    else:
        m_e_par = sp_e.mass
    return eps_p, m_e_par


# ---------------------------------------------------------------------------
# Main PIC runner
# ---------------------------------------------------------------------------


def run_pic1d3v(
    species_specs: Sequence[PICSpeciesSpec],
    cfg: PICConfig,
    *,
    omega_p_ref: float | None = None,
) -> PICResult:
    """Execute a full 1D3V tilted-B kinetic PIC simulation on GPU (or CPU fallback)."""
    import time

    _ensure_warp_init()
    dev = cfg.device if cfg.device is not None else default_device()
    t_wall0 = time.perf_counter()

    nx = int(cfg.nx)
    if nx < 8 or (nx % 2) != 0:
        raise ValueError(f"nx must be an even integer >= 8, got {nx}")
    n_modes = nx // 2 - 1
    dx = cfg.Lx / float(nx)
    inv_dx = 1.0 / dx
    dt = float(cfg.dt)
    st = math.sin(cfg.theta_rad)
    ct = math.cos(cfg.theta_rad)

    k_modes_np = (2.0 * math.pi / cfg.Lx) * np.arange(1, n_modes + 1, dtype=np.float64)
    mode_mask_np = np.ones(n_modes, dtype=np.float64)
    if cfg.allowed_modes is not None:
        mode_mask_np[:] = 0.0
        for m in cfg.allowed_modes:
            if 1 <= m <= n_modes:
                mode_mask_np[m - 1] = 1.0

    eps_perp_np, m_e_par = _compute_eps_perp_modes(cfg, k_modes_np)
    use_fluid_e = 1 if (cfg.electron_model == "fluid_parallel" and cfg.electron_species is not None and abs(st) > 0.0) else 0
    ne0 = cfg.electron_species.density if cfg.electron_species is not None else 0.0
    e_over_me_par = E_CHARGE / m_e_par if use_fluid_e else 0.0

    # Reference Om_p for dimensionless time axis
    if omega_p_ref is None:
        omega_p_ref = species_specs[0].species.omega_c(cfg.B0, signed=False)
        for s in species_specs:
            if s.species.name == "p":
                omega_p_ref = s.species.omega_c(cfg.B0, signed=False)
                break

    # Neutralizing uniform background charge density = -sum(q_s n_s) over kinetic species
    bg_charge_density = -sum(s.species.charge * s.species.density for s in species_specs)

    rng = np.random.default_rng(cfg.rng_seed)
    n_sp = len(species_specs)
    names = [s.species.name for s in species_specs]

    # Allocate device arrays per species
    x_arrs: list[wp.array] = []
    vx_arrs: list[wp.array] = []
    vy_arrs: list[wp.array] = []
    vz_arrs: list[wp.array] = []
    macro_weights: list[float] = []  # physical particles per m^2 per macroparticle
    q_weights_rho: list[float] = []  # q_s * macro_weight / dx [C / m^3 per deposit]
    q_over_ms: list[float] = []
    boris_full: list[tuple[float, float, float, float]] = []
    boris_half_fwd: list[tuple[float, float, float, float]] = []
    boris_half_bwd: list[tuple[float, float, float, float]] = []

    for spec in species_specs:
        sp = spec.species
        do_seed = (cfg.seed_species is None) or (sp.name == cfg.seed_species)
        disp_m = cfg.seed_displacement_frac * cfg.Lx if do_seed else 0.0
        x_np, vx_np, vy_np, vz_np = _load_quiet_start_species(
            spec, cfg.Lx, cfg.theta_rad, rng, cfg.seed_mode, disp_m
        )
        x_arrs.append(wp.array(x_np, dtype=wp.float64, device=dev))
        vx_arrs.append(wp.array(vx_np, dtype=wp.float64, device=dev))
        vy_arrs.append(wp.array(vy_np, dtype=wp.float64, device=dev))
        vz_arrs.append(wp.array(vz_np, dtype=wp.float64, device=dev))

        w_macro = sp.density * cfg.Lx / float(spec.n_particles)
        macro_weights.append(w_macro)
        q_weights_rho.append(sp.charge * w_macro * inv_dx)
        qm = sp.charge / sp.mass
        q_over_ms.append(qm)
        boris_full.append(_boris_t_s(qm, cfg.B0, dt, cfg.theta_rad))
        boris_half_fwd.append(_boris_t_s(qm, cfg.B0, 0.5 * dt, cfg.theta_rad))
        boris_half_bwd.append(_boris_t_s(qm, cfg.B0, -0.5 * dt, cfg.theta_rad))

    # Field & electron fluid arrays on device
    rho_striped = wp.zeros(_N_STRIPES * nx, dtype=wp.float64, device=dev)
    rho_ion = wp.zeros(nx, dtype=wp.float64, device=dev)
    Ex_grid = wp.zeros(nx, dtype=wp.float64, device=dev)
    k_modes_d = wp.array(k_modes_np, dtype=wp.float64, device=dev)
    eps_perp_d = wp.array(eps_perp_np, dtype=wp.float64, device=dev)
    mode_mask_d = wp.array(mode_mask_np, dtype=wp.float64, device=dev)
    Ex_re_d = wp.zeros(n_modes, dtype=wp.float64, device=dev)
    Ex_im_d = wp.zeros(n_modes, dtype=wp.float64, device=dev)
    ne1_re_d = wp.zeros(n_modes, dtype=wp.float64, device=dev)
    ne1_im_d = wp.zeros(n_modes, dtype=wp.float64, device=dev)
    ue_re_d = wp.zeros(n_modes, dtype=wp.float64, device=dev)
    ue_im_d = wp.zeros(n_modes, dtype=wp.float64, device=dev)
    rho_free_prev_re_d = wp.zeros(n_modes, dtype=wp.float64, device=dev)
    rho_free_prev_im_d = wp.zeros(n_modes, dtype=wp.float64, device=dev)
    rho_ext_re_d = wp.zeros(n_modes, dtype=wp.float64, device=dev)
    rho_ext_im_d = wp.zeros(n_modes, dtype=wp.float64, device=dev)
    W_load_mode_d = wp.zeros(n_modes, dtype=wp.float64, device=dev)

    # Diagnostic scratch buffers on device
    diag_totals_d = wp.zeros(_N_STRIPES * 3, dtype=wp.float64, device=dev)
    diag_n_s_d = wp.zeros(_N_STRIPES * nx, dtype=wp.float64, device=dev)
    diag_px_s_d = wp.zeros(_N_STRIPES * nx, dtype=wp.float64, device=dev)
    diag_py_s_d = wp.zeros(_N_STRIPES * nx, dtype=wp.float64, device=dev)
    diag_pz_s_d = wp.zeros(_N_STRIPES * nx, dtype=wp.float64, device=dev)

    sigma_load_phys = float(cfg.quench_sigma_over_eps0_Omp) * EPS0 * omega_p_ref
    use_fast = bool(cfg.fast_launch)
    use_graph = use_fast and wp.get_device(dev).is_cuda

    active_idx_np = np.flatnonzero(mode_mask_np > 0.0).astype(np.int32)
    n_active = int(active_idx_np.size)
    if use_fast:
        step_d = wp.array(np.array([0], dtype=np.int32), dtype=wp.int32, device=dev)
        if n_active > 0:
            active_modes_d = wp.array(active_idx_np, dtype=wp.int32, device=dev)
            cos_table_d = wp.zeros(n_active * nx, dtype=wp.float64, device=dev)
            sin_table_d = wp.zeros(n_active * nx, dtype=wp.float64, device=dev)
            wp.launch(
                _build_dft_trig_table_kernel,
                dim=n_active * nx,
                inputs=[active_modes_d, nx, cos_table_d, sin_table_d],
                device=dev,
            )
        else:
            active_modes_d = wp.zeros(1, dtype=wp.int32, device=dev)
            cos_table_d = wp.zeros(1, dtype=wp.float64, device=dev)
            sin_table_d = wp.zeros(1, dtype=wp.float64, device=dev)

    def _deposit_and_solve_E(sigma_val: float = 0.0) -> None:
        rho_striped.zero_()
        for s_idx, spec in enumerate(species_specs):
            wp.launch(
                _deposit_cic_striped_kernel,
                dim=spec.n_particles,
                inputs=[x_arrs[s_idx], q_weights_rho[s_idx], inv_dx, nx, _N_STRIPES, rho_striped],
                device=dev,
            )
        wp.launch(
            _reduce_stripes_kernel,
            dim=nx,
            inputs=[rho_striped, _N_STRIPES, nx, bg_charge_density, rho_ion],
            device=dev,
        )
        wp.launch(
            _poisson_dft_modes_kernel,
            dim=n_modes,
            inputs=[
                rho_ion,
                ne1_re_d,
                ne1_im_d,
                k_modes_d,
                eps_perp_d,
                mode_mask_d,
                nx,
                use_fluid_e,
                E_CHARGE,
                EPS0,
                cfg.Lx,
                dt,
                sigma_val,
                rho_free_prev_re_d,
                rho_free_prev_im_d,
                rho_ext_re_d,
                rho_ext_im_d,
                W_load_mode_d,
                Ex_re_d,
                Ex_im_d,
            ],
            device=dev,
        )
        wp.launch(
            _reconstruct_Ex_kernel,
            dim=nx,
            inputs=[Ex_re_d, Ex_im_d, nx, n_modes, Ex_grid],
            device=dev,
        )

    # Initial field at t = 0
    if use_fast:
        if n_active > 0:
            for s_idx, spec in enumerate(species_specs):
                wp.launch(
                    _deposit_cic_striped_kernel,
                    dim=spec.n_particles,
                    inputs=[x_arrs[s_idx], q_weights_rho[s_idx], inv_dx, nx, _N_STRIPES, rho_striped],
                    device=dev,
                )
            wp.launch(
                _reduce_and_zero_stripes_kernel,
                dim=nx,
                inputs=[rho_striped, _N_STRIPES, nx, bg_charge_density, rho_ion],
                device=dev,
            )
            wp.launch(
                _fluid_e_and_poisson_active_kernel,
                dim=n_active,
                inputs=[
                    rho_ion,
                    active_modes_d,
                    cos_table_d,
                    sin_table_d,
                    k_modes_d,
                    eps_perp_d,
                    nx,
                    use_fluid_e,
                    st,
                    e_over_me_par,
                    ne0,
                    E_CHARGE,
                    EPS0,
                    cfg.Lx,
                    dt,
                    int(cfg.n_steps),
                    int(cfg.quench_steps),
                    sigma_load_phys,
                    step_d,
                    ue_re_d,
                    ue_im_d,
                    ne1_re_d,
                    ne1_im_d,
                    rho_free_prev_re_d,
                    rho_free_prev_im_d,
                    rho_ext_re_d,
                    rho_ext_im_d,
                    W_load_mode_d,
                    Ex_re_d,
                    Ex_im_d,
                ],
                device=dev,
            )
            wp.launch(
                _reconstruct_Ex_active_kernel,
                dim=nx,
                inputs=[Ex_re_d, Ex_im_d, active_modes_d, cos_table_d, sin_table_d, nx, n_active, Ex_grid, step_d],
                device=dev,
            )
    else:
        _deposit_and_solve_E(0.0)

    # Track diagnostics (always include seed_mode even if > 8!)
    total_steps = int(cfg.n_steps) + int(cfg.quench_steps)
    track_list = list(range(1, min(8, n_modes) + 1))
    if 1 <= cfg.seed_mode <= n_modes and cfg.seed_mode not in track_list:
        track_list.append(int(cfg.seed_mode))
    tracked_modes = tuple(track_list)
    track_idx_np = np.array([m - 1 for m in tracked_modes], dtype=np.int64)
    n_track = len(tracked_modes)

    diag_steps = list(range(0, total_steps + 1, max(1, int(cfg.diag_every))))
    if diag_steps[-1] != total_steps:
        diag_steps.append(total_steps)
    diag_set = set(diag_steps)
    n_diag = len(diag_steps)

    t_out = np.zeros(n_diag, dtype=np.float64)
    lam_out = np.zeros(n_diag, dtype=np.float64)
    WE_out = np.zeros(n_diag, dtype=np.float64)
    We_par_out = np.zeros(n_diag, dtype=np.float64)
    Wload_out = np.zeros(n_diag, dtype=np.float64)
    Em_amp_out = np.zeros((n_diag, n_track), dtype=np.float64)
    Em_re_out = np.zeros((n_diag, n_track), dtype=np.float64)
    Em_im_out = np.zeros((n_diag, n_track), dtype=np.float64)
    K_sp_out = {name: np.zeros(n_diag, dtype=np.float64) for name in names}
    Kp_sp_out = {name: np.zeros(n_diag, dtype=np.float64) for name in names}
    Kz_sp_out = {name: np.zeros(n_diag, dtype=np.float64) for name in names}
    Kcoh_sp_out = {name: np.zeros(n_diag, dtype=np.float64) for name in names}
    Etot_out = np.zeros(n_diag, dtype=np.float64)
    Px_out = np.zeros(n_diag, dtype=np.float64)

    def _record_diag(d_idx: int, step: int, main_flag: float, synced_already: bool) -> None:
        t_out[d_idx] = step * dt
        lam_out[d_idx] = main_flag

        Ex_re_np = Ex_re_d.numpy()
        Ex_im_np = Ex_im_d.numpy()
        Em2 = Ex_re_np * Ex_re_np + Ex_im_np * Ex_im_np
        we_val = float(EPS0 * cfg.Lx * np.sum(eps_perp_np * Em2))
        WE_out[d_idx] = we_val
        Em_amp_out[d_idx, :] = np.sqrt(Em2[track_idx_np])
        Em_re_out[d_idx, :] = Ex_re_np[track_idx_np]
        Em_im_out[d_idx, :] = Ex_im_np[track_idx_np]

        wload_val = float(np.sum(W_load_mode_d.numpy()))
        Wload_out[d_idx] = wload_val

        we_par_val = 0.0
        if use_fluid_e:
            ur_np = ue_re_d.numpy()
            ui_np = ue_im_d.numpy()
            if not synced_already:
                accel = -e_over_me_par * st * (0.5 * dt)
                ur_np = ur_np + accel * Ex_re_np
                ui_np = ui_np + accel * Ex_im_np
            we_par_val = float(m_e_par * ne0 * cfg.Lx * np.sum(ur_np * ur_np + ui_np * ui_np))
        We_par_out[d_idx] = we_par_val

        etot = we_val + we_par_val + wload_val
        px_tot = 0.0

        for s_idx, spec in enumerate(species_specs):
            sp = spec.species
            name = sp.name
            diag_totals_d.zero_()
            diag_n_s_d.zero_()
            diag_px_s_d.zero_()
            diag_py_s_d.zero_()
            diag_pz_s_d.zero_()
            if synced_already:
                qm_q = 0.0
                txh, tzh, sxh, szh = 0.0, 0.0, 0.0, 0.0
            else:
                qm_q = q_over_ms[s_idx] * (0.25 * dt)
                txh, tzh, sxh, szh = boris_half_fwd[s_idx]

            wp.launch(
                _diag_sync_species_kernel,
                dim=spec.n_particles,
                inputs=[
                    x_arrs[s_idx],
                    vx_arrs[s_idx],
                    vy_arrs[s_idx],
                    vz_arrs[s_idx],
                    Ex_grid,
                    inv_dx,
                    nx,
                    _N_STRIPES,
                    qm_q,
                    txh,
                    tzh,
                    sxh,
                    szh,
                    st,
                    ct,
                    diag_totals_d,
                    diag_n_s_d,
                    diag_px_s_d,
                    diag_py_s_d,
                    diag_pz_s_d,
                ],
                device=dev,
            )
            tot_np = diag_totals_d.numpy().reshape(_N_STRIPES, 3).sum(axis=0)
            w_m = macro_weights[s_idx]
            kp_val = 0.5 * sp.mass * w_m * float(tot_np[0])
            kz_val = 0.5 * sp.mass * w_m * float(tot_np[1])
            k_val = kp_val + kz_val
            K_sp_out[name][d_idx] = k_val
            Kp_sp_out[name][d_idx] = kp_val
            Kz_sp_out[name][d_idx] = kz_val
            etot += k_val
            px_tot += sp.mass * w_m * float(tot_np[2])

            n_g = diag_n_s_d.numpy().reshape(_N_STRIPES, nx).sum(axis=0)
            px_g = diag_px_s_d.numpy().reshape(_N_STRIPES, nx).sum(axis=0)
            py_g = diag_py_s_d.numpy().reshape(_N_STRIPES, nx).sum(axis=0)
            pz_g = diag_pz_s_d.numpy().reshape(_N_STRIPES, nx).sum(axis=0)
            # Coherent bulk fluid sloshing kinetic energy: sum_j 0.5 m w_m (|P_j|^2 / n_j)
            valid = n_g > 1e-12
            p2 = px_g * px_g + py_g * py_g + pz_g * pz_g
            k_coh = float(0.5 * sp.mass * w_m * np.sum(np.where(valid, p2 / np.where(valid, n_g, 1.0), 0.0)))
            Kcoh_sp_out[name][d_idx] = k_coh

        Etot_out[d_idx] = etot
        Px_out[d_idx] = px_tot

    # Record t = 0 (velocities are currently at exact t = 0)
    d_cursor = 0
    _record_diag(d_cursor, 0, 1.0, synced_already=True)
    d_cursor += 1

    # Leapfrog startup: push v^0 -> v^{-1/2} by -dt/2 (advance_x = 0)
    for s_idx, spec in enumerate(species_specs):
        txb, tzb, sxb, szb = boris_half_bwd[s_idx]
        wp.launch(
            _boris_push_kernel,
            dim=spec.n_particles,
            inputs=[
                x_arrs[s_idx],
                vx_arrs[s_idx],
                vy_arrs[s_idx],
                vz_arrs[s_idx],
                Ex_grid,
                inv_dx,
                cfg.Lx,
                nx,
                -0.5 * dt,
                q_over_ms[s_idx] * (-0.25 * dt),
                txb,
                tzb,
                sxb,
                szb,
                0,
            ],
            device=dev,
        )
    if use_fluid_e:
        wp.launch(
            _fluid_electron_half_kick_kernel,
            dim=n_modes,
            inputs=[Ex_re_d, Ex_im_d, mode_mask_d, -0.5 * dt, 1.0, st, e_over_me_par, ue_re_d, ue_im_d],
            device=dev,
        )

    # Main time loop
    if not use_fast:
        for step in range(1, total_steps + 1):
            # Fixed-omega resistive wave-load during quench phase (drains reversible wave energy at fixed omega_r!)
            if step <= cfg.n_steps or cfg.quench_steps <= 0:
                main_flag = 1.0
                sigma_step = 0.0
            else:
                main_flag = 0.0
                # Smooth turn-on over first 20% of quench_steps to avoid step-function transient
                frac_q = float(step - cfg.n_steps) / float(cfg.quench_steps)
                ramp_on = min(1.0, frac_q / 0.20)
                sigma_step = sigma_load_phys * (0.5 * (1.0 - math.cos(math.pi * ramp_on)))

            # 1. Boris push v^{n-1/2} -> v^{n+1/2}, x^n -> x^{n+1} (always at exact physical lambda = 1)
            for s_idx, spec in enumerate(species_specs):
                txf, tzf, sxf, szf = boris_full[s_idx]
                wp.launch(
                    _boris_push_kernel,
                    dim=spec.n_particles,
                    inputs=[
                        x_arrs[s_idx],
                        vx_arrs[s_idx],
                        vy_arrs[s_idx],
                        vz_arrs[s_idx],
                        Ex_grid,
                        inv_dx,
                        cfg.Lx,
                        nx,
                        dt,
                        q_over_ms[s_idx] * (0.5 * dt),
                        txf,
                        tzf,
                        sxf,
                        szf,
                        1,
                    ],
                    device=dev,
                )

            # 2. Fluid parallel electron leapfrog step
            if use_fluid_e:
                wp.launch(
                    _fluid_electron_step_kernel,
                    dim=n_modes,
                    inputs=[
                        Ex_re_d,
                        Ex_im_d,
                        k_modes_d,
                        mode_mask_d,
                        dt,
                        1.0,
                        st,
                        e_over_me_par,
                        ne0,
                        ue_re_d,
                        ue_im_d,
                        ne1_re_d,
                        ne1_im_d,
                    ],
                    device=dev,
                )

            # 3. Charge deposition + Poisson solve (with optional CN resistive load) for E^{n+1}
            _deposit_and_solve_E(sigma_step)

            # 4. Diagnostics
            if step in diag_set:
                _record_diag(d_cursor, step, main_flag, synced_already=False)
                d_cursor += 1
    elif total_steps > 0:
        n_steps_main = int(cfg.n_steps)
        n_quench = int(cfg.quench_steps)

        def _emit_fast_step() -> None:
            if n_active > 0:
                for s_idx, spec in enumerate(species_specs):
                    txf, tzf, sxf, szf = boris_full[s_idx]
                    wp.launch(
                        _boris_push_and_deposit_kernel,
                        dim=spec.n_particles,
                        inputs=[
                            x_arrs[s_idx],
                            vx_arrs[s_idx],
                            vy_arrs[s_idx],
                            vz_arrs[s_idx],
                            Ex_grid,
                            inv_dx,
                            cfg.Lx,
                            nx,
                            dt,
                            q_over_ms[s_idx] * (0.5 * dt),
                            txf,
                            tzf,
                            sxf,
                            szf,
                            q_weights_rho[s_idx],
                            _N_STRIPES,
                            rho_striped,
                        ],
                        device=dev,
                    )
                wp.launch(
                    _reduce_and_zero_stripes_kernel,
                    dim=nx,
                    inputs=[rho_striped, _N_STRIPES, nx, bg_charge_density, rho_ion],
                    device=dev,
                )
                wp.launch(
                    _fluid_e_and_poisson_active_kernel,
                    dim=n_active,
                    inputs=[
                        rho_ion,
                        active_modes_d,
                        cos_table_d,
                        sin_table_d,
                        k_modes_d,
                        eps_perp_d,
                        nx,
                        use_fluid_e,
                        st,
                        e_over_me_par,
                        ne0,
                        E_CHARGE,
                        EPS0,
                        cfg.Lx,
                        dt,
                        n_steps_main,
                        n_quench,
                        sigma_load_phys,
                        step_d,
                        ue_re_d,
                        ue_im_d,
                        ne1_re_d,
                        ne1_im_d,
                        rho_free_prev_re_d,
                        rho_free_prev_im_d,
                        rho_ext_re_d,
                        rho_ext_im_d,
                        W_load_mode_d,
                        Ex_re_d,
                        Ex_im_d,
                    ],
                    device=dev,
                )
                wp.launch(
                    _reconstruct_Ex_active_kernel,
                    dim=nx,
                    inputs=[Ex_re_d, Ex_im_d, active_modes_d, cos_table_d, sin_table_d, nx, n_active, Ex_grid, step_d],
                    device=dev,
                )
            else:
                for s_idx, spec in enumerate(species_specs):
                    txf, tzf, sxf, szf = boris_full[s_idx]
                    wp.launch(
                        _boris_push_kernel,
                        dim=spec.n_particles,
                        inputs=[
                            x_arrs[s_idx],
                            vx_arrs[s_idx],
                            vy_arrs[s_idx],
                            vz_arrs[s_idx],
                            Ex_grid,
                            inv_dx,
                            cfg.Lx,
                            nx,
                            dt,
                            q_over_ms[s_idx] * (0.5 * dt),
                            txf,
                            tzf,
                            sxf,
                            szf,
                            1,
                        ],
                        device=dev,
                    )

        if not use_graph:
            # CPU device: plain launches with fused kernels (no CUDA graph capture)
            for step in range(1, total_steps + 1):
                _emit_fast_step()
                if step in diag_set:
                    main_flag = 1.0 if (step <= n_steps_main or n_quench <= 0) else 0.0
                    _record_diag(d_cursor, step, main_flag, synced_already=False)
                    d_cursor += 1
        else:
            # CUDA device: capture chunk-step graph + async GPU-buffered diagnostic graph
            wp.load_module(module=wp.get_module(__name__), device=dev)

            # Zero diagnostic scratch buffers once after t=0; _diag_*_and_zero kernels keep them zeroed
            diag_totals_d.zero_()
            diag_n_s_d.zero_()
            diag_px_s_d.zero_()
            diag_py_s_d.zero_()
            diag_pz_s_d.zero_()

            diag_kcoh_cell_d = wp.zeros(nx, dtype=wp.float64, device=dev)
            track_idx_d = wp.array(track_idx_np.astype(np.int32), dtype=wp.int32, device=dev)
            diag_cursor_d = wp.array(np.array([1], dtype=np.int32), dtype=wp.int32, device=dev)
            WE_hist_d = wp.zeros(n_diag, dtype=wp.float64, device=dev)
            We_par_hist_d = wp.zeros(n_diag, dtype=wp.float64, device=dev)
            Wload_hist_d = wp.zeros(n_diag, dtype=wp.float64, device=dev)
            Px_hist_d = wp.zeros(n_diag, dtype=wp.float64, device=dev)
            Em_re_hist_d = wp.zeros(n_diag * n_track, dtype=wp.float64, device=dev)
            Em_im_hist_d = wp.zeros(n_diag * n_track, dtype=wp.float64, device=dev)
            Kp_hist_d = wp.zeros(n_sp * n_diag, dtype=wp.float64, device=dev)
            Kz_hist_d = wp.zeros(n_sp * n_diag, dtype=wp.float64, device=dev)
            Kcoh_hist_d = wp.zeros(n_sp * n_diag, dtype=wp.float64, device=dev)

            eps0_Lx = EPS0 * cfg.Lx
            accel_half_dt = -e_over_me_par * st * (0.5 * dt)
            we_par_fac = m_e_par * ne0 * cfg.Lx

            def _emit_fast_diag() -> None:
                wp.launch(
                    _diag_fields_to_hist_kernel,
                    dim=1,
                    inputs=[
                        Ex_re_d,
                        Ex_im_d,
                        eps_perp_d,
                        W_load_mode_d,
                        ue_re_d,
                        ue_im_d,
                        track_idx_d,
                        n_modes,
                        n_track,
                        use_fluid_e,
                        eps0_Lx,
                        accel_half_dt,
                        we_par_fac,
                        diag_cursor_d,
                        WE_hist_d,
                        We_par_hist_d,
                        Wload_hist_d,
                        Px_hist_d,
                        Em_re_hist_d,
                        Em_im_hist_d,
                    ],
                    device=dev,
                )
                for s_idx, spec in enumerate(species_specs):
                    sp = spec.species
                    qm_q = q_over_ms[s_idx] * (0.25 * dt)
                    txh, tzh, sxh, szh = boris_half_fwd[s_idx]
                    wp.launch(
                        _diag_sync_species_kernel,
                        dim=spec.n_particles,
                        inputs=[
                            x_arrs[s_idx],
                            vx_arrs[s_idx],
                            vy_arrs[s_idx],
                            vz_arrs[s_idx],
                            Ex_grid,
                            inv_dx,
                            nx,
                            _N_STRIPES,
                            qm_q,
                            txh,
                            tzh,
                            sxh,
                            szh,
                            st,
                            ct,
                            diag_totals_d,
                            diag_n_s_d,
                            diag_px_s_d,
                            diag_py_s_d,
                            diag_pz_s_d,
                        ],
                        device=dev,
                    )
                    wp.launch(
                        _diag_reduce_grid_and_zero_kernel,
                        dim=nx,
                        inputs=[
                            diag_n_s_d,
                            diag_px_s_d,
                            diag_py_s_d,
                            diag_pz_s_d,
                            _N_STRIPES,
                            nx,
                            diag_kcoh_cell_d,
                        ],
                        device=dev,
                    )
                    m_wm = sp.mass * macro_weights[s_idx]
                    wp.launch(
                        _diag_finish_species_kernel,
                        dim=1,
                        inputs=[
                            diag_totals_d,
                            diag_kcoh_cell_d,
                            _N_STRIPES,
                            nx,
                            s_idx,
                            n_diag,
                            0.5 * m_wm,
                            m_wm,
                            1 if s_idx == n_sp - 1 else 0,
                            diag_cursor_d,
                            Kp_hist_d,
                            Kz_hist_d,
                            Kcoh_hist_d,
                            Px_hist_d,
                        ],
                        device=dev,
                    )

            max_rem = max(diag_steps[k] - diag_steps[k - 1] for k in range(1, n_diag))
            target_chunk = min(max(1, int(cfg.diag_every)), max_rem)
            if target_chunk <= _MAX_GRAPH_CHUNK_STEPS:
                chunk_steps = target_chunk
            else:
                chunk_steps = _MAX_GRAPH_CHUNK_STEPS
                for cand in range(_MAX_GRAPH_CHUNK_STEPS, 1, -1):
                    if target_chunk % cand == 0:
                        chunk_steps = cand
                        break

            with wp.ScopedCapture(device=dev, force_module_load=False) as cap_chunk:
                for _ in range(chunk_steps):
                    _emit_fast_step()
            graph_chunk = cap_chunk.graph

            with wp.ScopedCapture(device=dev, force_module_load=False) as cap_diag:
                _emit_fast_diag()
            graph_diag = cap_diag.graph

            graph_step = graph_chunk if chunk_steps == 1 else None

            for k in range(1, n_diag):
                s_prev = diag_steps[k - 1]
                s_curr = diag_steps[k]
                rem = s_curr - s_prev
                t_out[k] = s_curr * dt
                lam_out[k] = 1.0 if (s_curr <= n_steps_main or n_quench <= 0) else 0.0

                n_full = rem // chunk_steps
                n_tail = rem % chunk_steps
                for _ in range(n_full):
                    wp.capture_launch(graph_chunk)
                if n_tail > 0:
                    if graph_step is None:
                        with wp.ScopedCapture(device=dev, force_module_load=False) as cap_step:
                            _emit_fast_step()
                        graph_step = cap_step.graph
                    for _ in range(n_tail):
                        wp.capture_launch(graph_step)
                wp.capture_launch(graph_diag)

            # Single synchronization + bulk D2H transfer of all recorded diagnostic time series
            wp.synchronize()
            WE_out[1:] = WE_hist_d.numpy()[1:]
            We_par_out[1:] = We_par_hist_d.numpy()[1:]
            Wload_out[1:] = Wload_hist_d.numpy()[1:]
            Px_out[1:] = Px_hist_d.numpy()[1:]

            em_re_all = Em_re_hist_d.numpy().reshape(n_diag, n_track)
            em_im_all = Em_im_hist_d.numpy().reshape(n_diag, n_track)
            Em_re_out[1:, :] = em_re_all[1:, :]
            Em_im_out[1:, :] = em_im_all[1:, :]
            Em_amp_out[1:, :] = np.sqrt(Em_re_out[1:, :] * Em_re_out[1:, :] + Em_im_out[1:, :] * Em_im_out[1:, :])

            kp_all = Kp_hist_d.numpy().reshape(n_sp, n_diag)
            kz_all = Kz_hist_d.numpy().reshape(n_sp, n_diag)
            kcoh_all = Kcoh_hist_d.numpy().reshape(n_sp, n_diag)
            Etot_out[1:] = WE_out[1:] + We_par_out[1:] + Wload_out[1:]
            for s_idx, name in enumerate(names):
                kp_s = kp_all[s_idx, 1:]
                kz_s = kz_all[s_idx, 1:]
                k_s = kp_s + kz_s
                Kp_sp_out[name][1:] = kp_s
                Kz_sp_out[name][1:] = kz_s
                K_sp_out[name][1:] = k_s
                Kcoh_sp_out[name][1:] = kcoh_all[s_idx, 1:]
                Etot_out[1:] += k_s

    wp.synchronize()
    wall_s = time.perf_counter() - t_wall0
    t_gyro_p = t_out * (omega_p_ref / (2.0 * math.pi))

    # Build physics summary
    summary = _analyze_pic_run(
        cfg=cfg,
        names=names,
        t=t_out,
        lam=lam_out,
        W_E=WE_out,
        W_e_par=We_par_out,
        W_load=Wload_out,
        E_mode_amp=Em_amp_out,
        E_mode_re=Em_re_out,
        E_mode_im=Em_im_out,
        tracked_modes=tracked_modes,
        K_sp=K_sp_out,
        Kp_sp=Kp_sp_out,
        Kz_sp=Kz_sp_out,
        Kcoh_sp=Kcoh_sp_out,
        E_tot=Etot_out,
        omega_p_ref=omega_p_ref,
    )

    return PICResult(
        config=cfg,
        species_names=names,
        t=t_out,
        t_gyro_p=t_gyro_p,
        lambda_ramp=lam_out,
        W_E=WE_out,
        W_e_par=We_par_out,
        W_load=Wload_out,
        E_mode_amp=Em_amp_out,
        E_mode_re=Em_re_out,
        E_mode_im=Em_im_out,
        tracked_modes=tracked_modes,
        K_species=K_sp_out,
        K_perp_species=Kp_sp_out,
        K_par_species=Kz_sp_out,
        K_coh_species=Kcoh_sp_out,
        E_total=Etot_out,
        P_x_total=Px_out,
        wall_seconds=wall_s,
        device=dev,
        summary=summary,
    )


def _analyze_pic_run(
    *,
    cfg: PICConfig,
    names: list[str],
    t: np.ndarray,
    lam: np.ndarray,
    W_E: np.ndarray,
    W_e_par: np.ndarray,
    W_load: np.ndarray,
    E_mode_amp: np.ndarray,
    E_mode_re: np.ndarray,
    E_mode_im: np.ndarray,
    tracked_modes: tuple[int, ...],
    K_sp: dict[str, np.ndarray],
    Kp_sp: dict[str, np.ndarray],
    Kz_sp: dict[str, np.ndarray],
    Kcoh_sp: dict[str, np.ndarray],
    E_tot: np.ndarray,
    omega_p_ref: float,
) -> dict[str, float]:
    """Extract linear growth rate, frequency, energy conservation, and post-quench transfer breakdown."""
    # Separate main phase (lam == 1) from optional resistive load quench phase
    main_mask = lam >= 0.5
    n_main = int(np.sum(main_mask))
    t_m = t[:n_main]
    WE_m = W_E[:n_main]
    Etot_m = E_tot[:n_main]

    # Select exact tracked column for seed_mode (works for any mode, even > 8)
    m_idx = tracked_modes.index(cfg.seed_mode) if cfg.seed_mode in tracked_modes else 0
    re_m = E_mode_re[:n_main, m_idx]
    im_m = E_mode_im[:n_main, m_idx]

    # Restrict spectral FFT/demodulation strictly to uniform-cadence samples
    n_unif = n_main
    if n_main >= 3:
        dt_cad = float(t_m[1] - t_m[0])
        if abs(float(t_m[-1] - t_m[-2]) - dt_cad) > 1e-6 * max(dt_cad, 1e-30):
            n_unif = n_main - 1

    i_peak = int(np.argmax(WE_m))
    we_peak = float(WE_m[i_peak])
    e0 = float(E_tot[0]) if abs(E_tot[0]) > 0.0 else 1.0
    max_dE = float(np.max(np.abs(Etot_m - Etot_m[0])))
    max_dE_all = float(np.max(np.abs(E_tot - E_tot[0])))
    rel_dE_E0 = max_dE / abs(e0)
    rel_dE_WE = max_dE / max(we_peak, 1e-30)
    rel_dE_all_WE = max_dE_all / max(we_peak, 1e-30)
    w_wave_scale = max(we_peak, float(np.max(W_load)), 1e-30)
    if "alpha" in K_sp:
        w_wave_scale = max(w_wave_scale, float(np.max(np.abs(K_sp["alpha"] - K_sp["alpha"][0]))))
    rel_dE_all_Wwave = max_dE_all / w_wave_scale

    # Fit dominant growing real frequency omega_r and growth rate gamma via BOTH quadratures
    # (handles cosine Re(E_m), sine Im(E_m), or traveling waves with zero phase sensitivity!).
    gamma_fit = 0.0
    omega_r_fit = 0.0
    i_lin_mid = i_peak
    if n_unif >= 24:
        t_u = t_m[:n_unif]
        re_u = re_m[:n_unif]
        im_u = im_m[:n_unif]
        dt_d = float(t_u[1] - t_u[0])
        if "alpha" in K_sp:
            ext_u = -(K_sp["alpha"][:n_unif] - K_sp["alpha"][0])
            i_sat_ref = int(np.argmax(ext_u)) if float(np.max(ext_u)) > 0.0 else min(i_peak, n_unif - 1)
        else:
            i_sat_ref = min(i_peak, n_unif - 1)

        # 1. Combined-quadrature power spectrum sqrt(|rfft(re)|^2 + |rfft(im)|^2)
        i_fft_lo = max(0, i_sat_ref // 3)
        i_fft_hi = min(n_unif, max(i_sat_ref + max(16, i_sat_ref // 4), i_fft_lo + 24))
        w_late = np.hanning(i_fft_hi - i_fft_lo)
        n_fft = max(2048, 1 << int(math.ceil(math.log2(max(w_late.size, 64) * 4))))
        freqs_rad = 2.0 * math.pi * np.fft.rfftfreq(n_fft, d=dt_d)
        spec_late = np.hypot(
            np.abs(np.fft.rfft(re_u[i_fft_lo:i_fft_hi] * w_late, n=n_fft)),
            np.abs(np.fft.rfft(im_u[i_fft_lo:i_fft_hi] * w_late, n=n_fft)),
        )

        i_early_hi = max(16, min(i_sat_ref // 3, n_unif // 4))
        if i_early_hi >= 16 and i_early_hi < i_fft_hi:
            w_early = np.hanning(i_early_hi)
            spec_early = np.hypot(
                np.abs(np.fft.rfft(re_u[:i_early_hi] * w_early, n=n_fft)),
                np.abs(np.fft.rfft(im_u[:i_early_hi] * w_early, n=n_fft)),
            )
            spec_early *= float(w_late.size) / float(w_early.size)
            growth_spec = np.maximum(spec_late - 1.5 * spec_early, 0.0)
        else:
            growth_spec = spec_late

        if growth_spec.size > 4:
            growth_spec[:2] = 0.0
            i_dom = int(np.argmax(growth_spec))
            if growth_spec[i_dom] > 0.0:
                omega_r_fit = float(freqs_rad[i_dom])
            else:
                spec_late[:2] = 0.0
                omega_r_fit = float(freqs_rad[int(np.argmax(spec_late))])

        # 2. Demodulate BOTH Re(E_m) and Im(E_m) at omega_r_fit and combine quadrature envelopes
        if omega_r_fit > 0.0 and i_sat_ref >= 12:
            exp_m = np.exp(-1j * omega_r_fit * t_u)
            dem_re = re_u * exp_m
            dem_im = im_u * exp_m
            win_len = max(5, int(round(1.5 * (2.0 * math.pi / omega_p_ref) / max(dt_d, 1e-30))))
            win_len = min(win_len, max(5, i_sat_ref // 3))
            kernel = np.hanning(win_len)
            kernel /= np.sum(kernel)
            a_re2 = (np.convolve(dem_re.real, kernel, mode="same") ** 2) + (
                np.convolve(dem_re.imag, kernel, mode="same") ** 2
            )
            a_im2 = (np.convolve(dem_im.real, kernel, mode="same") ** 2) + (
                np.convolve(dem_im.imag, kernel, mode="same") ** 2
            )
            env_amp = 2.0 * np.sqrt(a_re2 + a_im2)

            i_env_pk = int(np.argmax(env_amp[: min(n_unif, i_sat_ref + win_len)]))
            a_pk = float(env_amp[i_env_pk])
            # Measure baseline amplitude after initial t=0 convolution edge transient
            i_fl_lo = min(win_len // 2, max(0, i_env_pk - 4))
            i_fl_hi = min(i_env_pk, i_fl_lo + max(6, win_len))
            a_floor = float(np.percentile(env_amp[i_fl_lo:i_fl_hi], 20)) if i_fl_hi > i_fl_lo else float(env_amp[0])
            if i_env_pk >= win_len + 4 and a_pk > 2.8 * max(a_floor, 1e-30):
                lo_thr = max(0.18 * a_pk, 2.5 * a_floor)
                hi_thr = min(0.75 * a_pk, max(0.60 * a_pk, 1.5 * lo_thr))
                idx_cand = np.where(
                    (np.arange(i_env_pk) >= win_len // 2)
                    & (env_amp[:i_env_pk] >= lo_thr)
                    & (env_amp[:i_env_pk] <= hi_thr)
                )[0]
                if idx_cand.size >= 6:
                    segs = np.split(idx_cand, np.where(np.diff(idx_cand) > 4)[0] + 1)
                    idx_cand = max(segs, key=len)
                    if idx_cand.size >= 6:
                        slope, _ = np.polyfit(t_u[idx_cand], np.log(np.maximum(env_amp[idx_cand], 1e-300)), 1)
                        gamma_fit = float(slope)
                        i_lin_mid = int(idx_cand[-1])

    out: dict[str, float] = {
        "W_E_peak": we_peak,
        "t_peak_gyro_p": float(t_m[i_peak] * omega_p_ref / (2.0 * math.pi)),
        "gamma_pic_over_Om_p": gamma_fit / omega_p_ref,
        "omega_r_pic_over_Om_p": omega_r_fit / omega_p_ref,
        "rel_energy_err_E0": rel_dE_E0,
        "rel_energy_err_WE": rel_dE_WE,
        "rel_energy_err_all_WE": rel_dE_all_WE,
        "rel_energy_err_all_Wwave": rel_dE_all_Wwave,
        "W_load_final": float(W_load[-1]),
        "has_quench": 1.0 if cfg.quench_steps > 0 else 0.0,
    }

    # Energy changes at 3 epochs:
    #   (1) lin: linear growth end (i_lin_mid)
    #   (2) sat: main-run end (n_main - 1, post-saturation)
    #   (3) post_quench: final post-load state ONLY when quench_steps > 0 (never mislabeled when unquenched!)
    epochs: list[tuple[str, int]] = [
        ("lin", i_lin_mid),
        ("sat", n_main - 1),
    ]
    if cfg.quench_steps > 0:
        epochs.append(("post_quench", len(t) - 1))

    w_field_0 = float(W_E[0] + W_e_par[0])
    for tag, idx in epochs:
        dK_alpha = float(K_sp["alpha"][idx] - K_sp["alpha"][0]) if "alpha" in K_sp else 0.0
        k_alpha_0 = float(K_sp["alpha"][0]) if "alpha" in K_sp else 0.0
        extracted = -dK_alpha
        out[f"dK_alpha_{tag}"] = dK_alpha
        out[f"alpha_extracted_frac_{tag}"] = extracted / k_alpha_0 if k_alpha_0 > 0.0 else 0.0
        out[f"W_E_{tag}"] = float(W_E[idx])
        out[f"W_e_par_{tag}"] = float(W_e_par[idx])
        out[f"W_load_{tag}"] = float(W_load[idx])

        pos_sum = 0.0
        dK_bg: dict[str, float] = {}
        for name in names:
            dK = float(K_sp[name][idx] - K_sp[name][0])
            dKp = float(Kp_sp[name][idx] - Kp_sp[name][0])
            dKz = float(Kz_sp[name][idx] - Kz_sp[name][0])
            dKcoh = float(Kcoh_sp[name][idx] - Kcoh_sp[name][0])
            out[f"dK_{name}_{tag}"] = dK
            out[f"dK_perp_{name}_{tag}"] = dKp
            out[f"dK_par_{name}_{tag}"] = dKz
            out[f"dK_coh_{name}_{tag}"] = dKcoh
            if name != "alpha":
                dK_bg[name] = dK
                if dK > 0.0:
                    pos_sum += dK

        denom_bg = sum(dK_bg.values())
        denom_use = denom_bg if denom_bg > 1e-30 else max(pos_sum, 1e-30)
        for name, val in dK_bg.items():
            out[f"share_{name}_{tag}"] = val / denom_use
        if extracted > 1e-30:
            for name, val in dK_bg.items():
                out[f"frac_of_alpha_{name}_{tag}"] = val / extracted
            # Subtract initial field+fluid energy so seed energy is not attributed to alpha transfer
            out[f"frac_of_alpha_WE_{tag}"] = float(W_E[idx] + W_e_par[idx] - w_field_0) / extracted
            out[f"frac_of_alpha_Wload_{tag}"] = float(W_load[idx]) / extracted

    return out
