"""T-191. Read-only step-boundary diagnostics on one box, including CUDA graph batches.

Slots correspond to the solver's own buffered diagnostics. The spectra use T-177
signed sums. Particle electron density follows from the field equation in run_box.
Storage and sources are point samples only (see T-173, T-187).
"""
import numpy as np
import warp as wp
from opentrap import lhd_box2d as B

CHANNELS = ("gi", "qi", "ge_E", "qe_E", "ge_B", "qe_B")
MOMENTS = ("particle", "anchor", "storage", "work", "source")
STRIPES = 1024


@wp.kernel
def _init(slot: wp.array(dtype=int), ey: wp.array2d(dtype=wp.float64),
          db: wp.array2d(dtype=wp.float64), grids: wp.array3d(dtype=wp.float64)):
    j, i = wp.tid()
    k = (slot[0]-1)*8
    for a in range(6):
        grids[k+a, j, i] = wp.float64(0.)
    grids[k+6, j, i] = ey[j, i]
    grids[k+7, j, i] = db[j, i]


@wp.kernel
def _zero(slot: wp.array(dtype=int), buf: wp.array3d(dtype=wp.float64)):
    i, j = wp.tid()
    buf[slot[0]-1, i, j] = wp.float64(0.)


@wp.kernel
def _ions(slot: wp.array(dtype=int), grids: wp.array3d(dtype=wp.float64),
          u: wp.array2d(dtype=wp.float64), dx: wp.float64, dy: wp.float64, nx: int, ny: int,
          ex: wp.array2d(dtype=wp.float64), ey: wp.array2d(dtype=wp.float64),
          d: wp.float64, buf: wp.array3d(dtype=wp.float64), stripes: int):
    i = wp.tid()
    k = slot[0]-1
    j = i % stripes
    x, y = u[0, i], u[1, i]
    vx, vy = u[2, i], u[3, i]
    w, xi = u[4, i], u[5, i]
    e = B._gather_e(ex, ey, x, y, dx, dy, nx, ny)
    energy = wp.float64(.5)*(vx*vx+vy*vy)
    power = vx*e[0]+vy*e[1]
    wk = w*energy
    B._deposit(grids, k*8, x, y, w, dx, dy, nx, ny)
    B._deposit(grids, k*8+1, x, y, wk, dx, dy, nx, ny)
    wp.atomic_add(buf, k, j, 0, wk*vx)
    wp.atomic_add(buf, k, j, 1, wk*e[1])
    wp.atomic_add(buf, k, j, 2, wk*xi)
    wp.atomic_add(buf, k, j, 3, xi*w*power)
    wp.atomic_add(buf, k, j, 4, xi*energy*(wp.float64(1.)-w)*(d*e[1]+power))


@wp.kernel
def _rings(slot: wp.array(dtype=int), grids: wp.array3d(dtype=wp.float64),
           u: wp.array2d(dtype=wp.float64), dx: wp.float64, dy: wp.float64, nx: int, ny: int,
           radius: wp.array(dtype=wp.float64), nring: wp.array(dtype=int),
           phase: wp.array(dtype=wp.float64), s: wp.array(dtype=wp.float64),
           tau: wp.float64, coef: wp.float64):
    i = wp.tid()
    k = (slot[0]-1)*8+2
    r, n = radius[i], nring[i]
    g = u[2, i]/wp.float64(n)
    q = g*tau*s[i]
    delta = wp.float64(6.283185307179586)/wp.float64(n)
    for a in range(n):
        th = wp.float32(phase[i]+delta*wp.float64(a))
        ry = r*wp.float64(wp.sin(th))
        x = u[0, i]+r*wp.float64(wp.cos(th))
        y = u[1, i]+ry
        b = coef*ry
        B._deposit(grids, k, x, y, g, dx, dy, nx, ny)
        B._deposit(grids, k+1, x, y, q, dx, dy, nx, ny)
        B._deposit(grids, k+2, x, y, g*b, dx, dy, nx, ny)
        B._deposit(grids, k+3, x, y, q*b, dx, dy, nx, ny)


def bands(grids, cfg, sums):
    """Rows of source sums followed by Ey and db. Check every channel before folding."""
    z = np.fft.fft2(grids, axes=(-2, -1))
    spec = (z[:, :6] * z[:, [6, 6, 6, 6, 7, 7]].conj()).real
    spec /= cfg.nx*cfg.ny
    spec[:, :2] /= cfg.n_ion
    spec[:, 2:] /= cfg.n_ele
    direct = sums[:, [2, 3, 8, 9, 12, 13]].copy()
    direct[:, 2:4] -= direct[:, 4:6]
    direct[:, :2] /= cfg.n_ion
    direct[:, 2:] /= cfg.n_ele
    direct[:, [3, 5]] *= cfg.tau
    error = np.abs(spec.sum(axis=(-2, -1))-direct)
    if not np.all(error <= 1e-14 + 1e-5*np.abs(spec).sum(axis=(-2, -1))):
        raise ValueError("signed band sums disagree with solver")
    rows = spec.sum(axis=-1)
    folded = rows[:, :, :cfg.ny//2+1].copy()
    tail = rows[:, :, cfg.ny//2+1:]
    folded[:, :, 1:1+tail.shape[2]] += tail[:, :, ::-1]
    return {name+"_my": folded[:, i] for i, name in enumerate(CHANNELS)}


class Recorder:
    def __init__(self, box):
        c = box.cfg
        if not (box.em and box.stage2 and box.f32 and c.ion_orbit == "true" and c.shape_correction
                and c.eta_i == 0 and not c.linear and not getattr(box, "_has_t191", False)):
            raise ValueError("expected one attachment to the production flat-ion-T box")
        self.rows = []
        kx, ky = np.meshgrid(*B.wavenumbers(c))
        mask = B.response_table(c) != 0
        shape = (np.sinc(kx*c.lx/c.nx/(2*np.pi))*np.sinc(ky*c.ly/c.ny/(2*np.pi)))**2
        debye = ((kx*kx+ky*ky)*c.lambda_de2*shape/c.tau)[mask]
        grids = wp.empty((8*box.kmax, c.ny, c.nx), dtype=wp.float64, device=box.dev)
        buf = wp.empty((box.kmax, STRIPES, 5), dtype=wp.float64, device=box.dev)
        enqueue, fetch = box.diag_enqueue, box.fetch

        def record():
            enqueue()  # increments slot on device, including in a captured graph
            wp.launch(_init, (c.ny, c.nx), inputs=[box.slot, box.ey, box.db, grids], device=box.dev)
            wp.launch(_zero, (STRIPES, 5), inputs=[box.slot, buf], device=box.dev)
            args = [box.inv_dx, box.inv_dy, c.nx, c.ny]
            wp.launch(_ions, c.n_ion, inputs=[box.slot, grids, box.ions0, *args, box.ex,
                                             box.ey, c.d, buf, STRIPES], device=box.dev)
            wp.launch(_rings, c.n_ele, inputs=[box.slot, grids, box.ele0, *args, box.radius,
                                              box.nring, box.phase, box.s, c.tau, box.coef_psi], device=box.dev)

        def collect(n):
            sums, phi, ni = fetch(n)
            data = bands(grids[:8*n].numpy().reshape(n, 8, c.ny, c.nx), c, sums)
            m = buf[:n].numpy().sum(axis=1)/c.n_ion
            if not np.allclose(m[:, 1], sums[:, 3]/c.n_ion, atol=1e-14, rtol=1e-9):
                raise ValueError("ion anchor mismatch")
            data.update(zip(MOMENTS, m.T))
            # Retained rfft2 coefficients in C mask order, physical density normalisation.
            data["ni"] = ni[:, mask]/shape[mask]
            data["ne"] = data["ni"] - phi[:, mask]*debye
            self.rows.append(data)
            return sums, phi, ni

        box.diag_enqueue, box.fetch = record, collect
        box._has_t191 = True

    def diagnostics(self):
        if not self.rows:
            raise ValueError("empty diagnostic history")
        return {k: np.concatenate([row[k] for row in self.rows]) for k in self.rows[0]}
