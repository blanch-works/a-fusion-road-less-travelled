"""Full-orbit Boris push with spin transport for bare D and T nuclei (geometry-free, FP64, Warp).

Each step is drift - kick - drift.  The magnetic (and optional electric) field is sampled once at the
midpoint x_m = x + v dt/2, time t + dt/2.  The same midpoint field rotates the spin:

    dS/dt = gamma S x B   =>   S rotates about B_hat by the angle -gamma |B| dt.

The spin history is kept as one unit quaternion R per particle, composed on the left each step,
R <- Rot(B_hat, -gamma |B| dt) R, so that S(t) = R S(t0).  The step quaternion is written without B_hat:
vector part B * (-gamma dt / 2) * sinc(gamma |B| dt / 2), scalar part cos(gamma |B| dt / 2), with a series for
sinc near zero, so B = 0 gives the identity exactly.  A negative dt runs the history backwards: the Boris map
is exactly time-reversible and the composed R is then the backward propagator, so the spin at the starting
(fusion) time is R^T applied to the spin at the backtraced position.

Fields are supplied by the caller as Warp functions

    @wp.func
    def bfield(x: wp.vec3d, t: wp.float64, p: wp.array(dtype=wp.float64)) -> wp.vec3d
    @wp.func
    def efield(x: wp.vec3d, t: wp.float64, p: wp.array(dtype=wp.float64)) -> wp.vec3d   (optional)
    @wp.func
    def inside(x: wp.vec3d, p: wp.array(dtype=wp.float64)) -> int                      (optional, 0 stops)

and `make_pusher(bfield, efield, inside)` returns a Pusher whose kernel closes over them.  Nothing here knows a
geometry.  Per particle it also records the smallest |B| met (and where), the time spent below each of up to
four |B| thresholds, and the number of sign changes of B_z.

Gyromagnetic ratios gamma = 2 pi x (6.536 / 45.415) MHz/T for the bare deuteron / triton (CODATA 2022 moments,
as quoted in notes/t329_polarised_fuel.md section 2).  Masses are nuclear masses.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import warp as wp

E_CHARGE = 1.602176634e-19
M_D = 3.3435837768e-27          # deuteron mass, kg
M_T = 5.0073567512e-27          # triton mass, kg
GAMMA_D = 2*math.pi*6.536e6     # rad s^-1 T^-1
GAMMA_T = 2*math.pi*45.415e6
SPECIES = {"D": (M_D, GAMMA_D), "T": (M_T, GAMMA_T)}
NTHR = 4


@wp.func
def zero_e(x: wp.vec3d, t: wp.float64, p: wp.array(dtype=wp.float64)):
    return wp.vec3d(wp.float64(0.0), wp.float64(0.0), wp.float64(0.0))


@wp.func
def always_inside(x: wp.vec3d, p: wp.array(dtype=wp.float64)):
    return int(1)


@wp.func
def sinc(z: wp.float64):
    a = wp.abs(z)
    if a < wp.float64(1.0e-4):
        z2 = z*z
        return wp.float64(1.0) - z2/wp.float64(6.0) + z2*z2/wp.float64(120.0)
    return wp.sin(z)/z


@wp.func
def step_quat(b: wp.vec3d, gdt: wp.float64):
    """Rotation by -gdt |b| about b_hat (gdt = gamma dt)."""
    mag = wp.length(b)
    half = wp.float64(0.5)*gdt*mag
    s = -wp.float64(0.5)*gdt*sinc(half)
    return wp.quatd(b[0]*s, b[1]*s, b[2]*s, wp.cos(half))


def make_pusher(bfield, efield=zero_e, inside=always_inside):
    """Build the Warp kernel for one field (closure over the supplied Warp functions)."""

    @wp.kernel(enable_backward=False, module="unique")
    def push(x: wp.array(dtype=wp.vec3d), v: wp.array(dtype=wp.vec3d), q: wp.array(dtype=wp.quatd),
             qm: wp.array(dtype=wp.float64), gam: wp.array(dtype=wp.float64),
             alive: wp.array(dtype=int), nstep: wp.array(dtype=int),
             bmin: wp.array(dtype=wp.float64), xmin: wp.array(dtype=wp.vec3d),
             expo: wp.array2d(dtype=wp.float64), thr: wp.array(dtype=wp.float64),
             flips: wp.array(dtype=int), bzlast: wp.array(dtype=wp.float64),
             p: wp.array(dtype=wp.float64), t0: wp.float64, dt: wp.float64, steps: int):
        i = wp.tid()
        if alive[i] == 0:
            return
        r = x[i]
        u = v[i]
        rot = q[i]
        k = qm[i]
        g = gam[i]
        half = dt*wp.float64(0.5)
        adt = wp.abs(dt)
        bm = bmin[i]
        xm = xmin[i]
        bzl = bzlast[i]
        nf = flips[i]
        n0 = nstep[i]
        e0 = expo[i, 0]
        e1 = expo[i, 1]
        e2 = expo[i, 2]
        e3 = expo[i, 3]
        done = int(0)
        for j in range(steps):
            mid = r + u*half
            tm = t0 + dt*wp.float64(n0 + j) + half
            b = bfield(mid, tm, p)
            e = efield(mid, tm, p)
            # Boris: half electric kick, magnetic rotation, half electric kick
            um = u + e*(k*half)
            h = b*(k*half)
            w = um + wp.cross(um, h)
            up = um + wp.cross(w, h)*(wp.float64(2.0)/(wp.float64(1.0)+wp.dot(h, h)))
            u = up + e*(k*half)
            r = mid + u*half
            rot = wp.mul(step_quat(b, g*dt), rot)
            mag = wp.length(b)
            if mag < bm:
                bm = mag
                xm = mid
            if mag < thr[0]:
                e0 = e0 + adt
            if mag < thr[1]:
                e1 = e1 + adt
            if mag < thr[2]:
                e2 = e2 + adt
            if mag < thr[3]:
                e3 = e3 + adt
            if b[2]*bzl < wp.float64(0.0):
                nf = nf + 1
            if b[2] != wp.float64(0.0):
                bzl = b[2]
            if inside(r, p) == 0:
                done = j + 1
                alive[i] = 0
                break
        if done == 0:
            done = steps
        x[i] = r
        v[i] = u
        q[i] = rot
        nstep[i] = n0 + done
        bmin[i] = bm
        xmin[i] = xm
        bzlast[i] = bzl
        flips[i] = nf
        expo[i, 0] = e0
        expo[i, 1] = e1
        expo[i, 2] = e2
        expo[i, 3] = e3

    return push


@dataclass
class State:
    x: object
    v: object
    q: object
    qm: object
    gam: object
    alive: object
    nstep: object
    bmin: object
    xmin: object
    expo: object
    thr: object
    flips: object
    bzlast: object
    params: object
    device: str

    def numpy(self):
        return {k: getattr(self, k).numpy() for k in ("x", "v", "q", "alive", "nstep", "bmin", "xmin", "expo",
                                                      "flips")}


class Pusher:
    def __init__(self, bfield, efield=zero_e, inside=always_inside):
        self.kernel = make_pusher(bfield, efield, inside)

    def state(self, x, v, species, params=(), thresholds=(np.inf,)*NTHR, device="cpu", spin_q=None):
        """species: array of 'D'/'T' or a single letter; positions and velocities in SI (n, 3)."""
        x = np.ascontiguousarray(x, dtype=np.float64)
        v = np.ascontiguousarray(v, dtype=np.float64)
        n = len(x)
        sp = np.broadcast_to(np.asarray(species), (n,))
        qm = np.array([E_CHARGE/SPECIES[s][0] for s in sp])
        gam = np.array([SPECIES[s][1] for s in sp])
        return self.state_raw(x, v, qm, gam, params, thresholds, device, spin_q)

    def state_raw(self, x, v, qm, gam, params=(), thresholds=(np.inf,)*NTHR, device="cpu", spin_q=None):
        n = len(x)
        thr = np.full(NTHR, np.inf)
        thr[:len(thresholds)] = thresholds
        qq = np.tile([0., 0., 0., 1.], (n, 1)) if spin_q is None else np.asarray(spin_q, float)
        f = lambda a, dt: wp.array(np.ascontiguousarray(a), dtype=dt, device=device)
        par = np.asarray(params, float) if len(params) else np.zeros(1)
        return State(x=f(x, wp.vec3d), v=f(v, wp.vec3d), q=f(qq, wp.quatd), qm=f(np.asarray(qm, float), wp.float64),
                     gam=f(np.asarray(gam, float), wp.float64), alive=f(np.ones(n, np.int32), int),
                     nstep=f(np.zeros(n, np.int32), int), bmin=f(np.full(n, np.inf), wp.float64),
                     xmin=f(x, wp.vec3d), expo=wp.zeros((n, NTHR), dtype=wp.float64, device=device),
                     thr=f(thr, wp.float64), flips=f(np.zeros(n, np.int32), int),
                     bzlast=f(np.zeros(n), wp.float64), params=f(par, wp.float64), device=device)

    def advance(self, s: State, dt, steps, t0=0., chunk=512, check=None):
        """Advance every live particle by `steps` steps of dt (negative dt runs backwards).  Time of step j of a
        particle is t0 + dt*(its step count) so chunks resume exactly."""
        done = 0
        while done < steps:
            m = min(chunk, steps-done)
            wp.launch(self.kernel, dim=s.x.shape[0],
                      inputs=[s.x, s.v, s.q, s.qm, s.gam, s.alive, s.nstep, s.bmin, s.xmin, s.expo, s.thr,
                              s.flips, s.bzlast, s.params, wp.float64(t0), wp.float64(dt), m], device=s.device)
            done += m
            if check is not None:
                wp.synchronize_device(s.device)
                check()
        wp.synchronize_device(s.device)


# ---------------------------------------------------------------- host helpers (NumPy)

def quat_to_matrix(q):
    """(n, 4) Warp-order quaternions (x, y, z, w) -> (n, 3, 3) rotation matrices."""
    q = np.asarray(q, float)
    x, y, z, w = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    return np.stack([
        np.stack([1-2*(y*y+z*z), 2*(x*y-z*w), 2*(x*z+y*w)], -1),
        np.stack([2*(x*y+z*w), 1-2*(x*x+z*z), 2*(y*z-x*w)], -1),
        np.stack([2*(x*z-y*w), 2*(y*z+x*w), 1-2*(x*x+y*y)], -1)], -2)


def rotate(q, s):
    """Apply R(q) to vectors s (n, 3)."""
    return np.einsum("nij,nj->ni", quat_to_matrix(q), s)


def rotate_back(q, s):
    """Apply R(q)^T to vectors s (n, 3): the spin at the start time from the spin at the traced end."""
    return np.einsum("nji,nj->ni", quat_to_matrix(q), s)
