"""N10 rectangular CPU smoke test. Synthetic markers only. Launch in the CPU slot."""
import math
import os
import tempfile

import numpy as np

import t168_start_fields as ref
from t191_diag import B, CHANNELS, Recorder


def check(nx, ny, lx, ly):
    c = B.BoxConfig(d=.22, lx=lx, ly=ly, nx=nx, ny=ny, n_ion=65536,
                    n_ele=32768, t_end=.01, beta=.3, sigma=.645,
                    grid_fp32=True, em=True, ion_grad_b=True,
                    seed_mode=(1, 20), seed_amp=1e-4)
    kx = 2*math.pi*np.fft.rfftfreq(nx, d=lx/nx)
    ky = 2*math.pi*np.fft.fftfreq(ny, d=ly/ny)
    k = np.hypot(kx, ky[:, None])
    cutoff = (2*math.pi/3)*min(nx/lx, ny/ly)
    keep = (k > 0) & (k <= cutoff*(1+1e-12))
    np.testing.assert_array_equal(keep, B.response_table(c) != 0)
    markers = B.load_markers(c)
    x, y, _, _, w, _ = markers["ions"]
    rho = ref.reference_density(x, y, w, lx, ly, nx, ny)
    phi, db = ref.reference_solve(rho, ref.solve_params(c), keep)
    e = np.stack(ref.e_from_phi(phi, lx, ly, nx, ny))
    box = B._Device(c, "cpu", markers)
    rec = Recorder(box)
    box.diagnose()
    actual_e = np.stack(box.fields_numpy()[:2])
    errors = {}
    for name, actual, expected in (("phi", ref.vec2_complex(box.phi_hat.numpy()), phi),
                                    ("db", ref.vec2_complex(box.db_hat.numpy()), db),
                                    ("E", actual_e, e)):
        err = np.linalg.norm(actual-expected)/np.linalg.norm(expected)
        errors[name] = float(err)
        if not err < 1e-5:
            raise ValueError((name, err))
    box.step()
    box.diagnose()  # Recorder checks all six signed sums and the ion anchor on fetch
    diag = rec.diagnostics()
    for name in CHANNELS:
        values = diag[name + "_my"]
        if values.shape != (2, ny//2+1) or not np.isfinite(values).all():
            raise ValueError(name)
    for name in ("ni", "ne"):
        if diag[name].shape != (2, keep.sum()) or not np.isfinite(diag[name]).all():
            raise ValueError(name)
    print(nx, ny, "cutoff", cutoff, "retained", keep.sum(), "errors", errors, "closures passed")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as home:
        os.environ["OPENTRAP_HOME"] = home
        B._ensure_warp_init()
        check(64, 512, 3.2, 25.6)
        check(96, 384, 6.4, 25.6)
