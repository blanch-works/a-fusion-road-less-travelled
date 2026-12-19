"""T-213. Versioned ion-gradient diagnostic for the pressure-allocation test.

Preserve T-191's slots, masks, folding, output and captured graph ordering.
The sole changed moment is the point sample of xi K dw/dt. T-191 was frozen
with the flat-ion runs and its constructor binds its own flat-only kernel.
"""
import numpy as np
import warp as wp
from opentrap import lhd_box2d as B
from t191_diag import (MOMENTS, STRIPES, Recorder as FlatRecorder, _init,
                       _zero, _rings, bands)


@wp.kernel
def _ions(slot: wp.array(dtype=int), grids: wp.array3d(dtype=wp.float64),
          u: wp.array2d(dtype=wp.float64), dx: wp.float64, dy: wp.float64, nx: int, ny: int,
          ex: wp.array2d(dtype=wp.float64), ey: wp.array2d(dtype=wp.float64),
          d: wp.float64, eta_i: wp.float64, buf: wp.array3d(dtype=wp.float64), stripes: int):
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
    one = wp.float64(1.)
    drive = d * (one + eta_i * (energy - one)) * e[1]
    wp.atomic_add(buf, k, j, 4, xi*energy*(one-w)*(drive+power))


class Recorder(FlatRecorder):
    def __init__(self, box):
        c = box.cfg
        if not (box.em and box.stage2 and box.f32 and c.ion_orbit == "true" and c.shape_correction
                and c.ion_grad_b and c.eta_e == 0 and c.eta_i in (0., .5)
                and not c.linear and not getattr(box, "_has_t191", False)):
            raise ValueError("expected one attachment to the T-213 nonlinear ion-gradient box")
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
                                             box.ey, c.d, c.eta_i, buf, STRIPES], device=box.dev)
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
