"""CPU check of discrete strip frequencies and recovery from T-191 density records."""
from dataclasses import replace
import json
import math
import os
from pathlib import Path
import tempfile

import numpy as np

import t144_eta_scan as scan
from t191_diag import B, Recorder


def search(c):
    p = scan.L.LayerParams(drift=c.d, tau=c.tau, beta_i=c.beta_i, sigma=c.sigma,
                           mass_ratio=c.mass_ratio, ions="magnetised")
    rows = {}
    for my in range(15, 25):
        ky = 2*math.pi*my/c.ly
        b = ky/p.k_rho_i(1.)
        # A staged search can stop on a strong root before visiting the near-axis strips.
        r = scan.L.magnetised_roots(p, b, stage_floors=(), deep=True,
                                    harmonic_floor=scan.HARMONIC_FLOOR_L, re_span=scan.lw_span(0.))
        if not r.complete or not r.deep:
            raise ValueError(r)
        roots = []
        for w in sorted(r.roots, key=lambda v: -v.imag):
            z = dict(gamma_over_Om=w.imag/p.omega_ci, wr_over_Om=w.real/p.omega_ci,
                     wr_over_kVE=w.real/p.k_ve(b), wr_ExB_over_Om=(w.real-p.k_ve(b))/p.omega_ci)
            if not -.75 + scan.LW_EDGE_GAP < z["wr_over_kVE"] < 1.25 - scan.LW_EDGE_GAP:
                raise ValueError("root near search boundary")
            roots.append(z)
        print(my, ky, roots, flush=True)
        rows[my] = dict(ky=ky, roots=roots)
    return rows


def recover(c, data):
    kx, ky = np.meshgrid(*B.wavenumbers(c))
    mask = B.response_table(c) != 0
    shape = (np.sinc(kx*c.lx/c.nx/(2*np.pi))*np.sinc(ky*c.ly/c.ny/(2*np.pi)))**2
    debye = ((kx*kx + ky*ky)*c.lambda_de2*shape/c.tau)[mask]
    if np.any(debye <= 0):
        raise ValueError("invalid retained mode")
    phi = (data["ni"] - data["ne"])/debye
    return phi, kx[mask], ky[mask]


def check(c, suppress):
    mask = B.response_table(c) != 0
    if suppress:
        mask[[19, 20, -19, -20]] = False
        modes = tuple((int(x), int(y if y <= c.ny//2 else y-c.ny))
                      for y, x in np.argwhere(mask))
        c = replace(c, modes=modes)
        np.testing.assert_array_equal(mask, B.response_table(c) != 0)
    box = B._Device(c, "cpu", B.load_markers(c))
    rec = Recorder(box)
    fields = [box.diagnose()[1].copy()]
    box.step()
    fields.append(box.diagnose()[1].copy())
    direct = np.stack(fields)
    np.testing.assert_array_equal(direct[:, ~mask], 0.)
    phi, kx, ky = recover(c, rec.diagnostics())
    ref = direct[:, mask]
    bands = {"phi": np.ones_like(kx), "shear": (ky == 0)*kx**2}
    if not suppress:
        my = np.rint(ky*c.ly/(2*np.pi)).astype(int)
        bands["target"] = (kx == 0) & np.isin(my, [19, 20])
    errors = {}
    for name, weights in bands.items():
        err = np.linalg.norm((phi-ref)*weights, axis=1)/np.linalg.norm(ref*weights, axis=1)
        if not np.isfinite(err).all():
            raise ValueError(name)
        errors[name] = err.tolist()
    print("suppressed", suppress, "relative errors", errors)
    return errors


def main():
    c = B.BoxConfig(d=.22, lx=3.2, ly=25.6, nx=64, ny=512, n_ion=65536,
                    n_ele=32768, t_end=.01, beta=.3, sigma=.645,
                    grid_fp32=True, em=True, ion_grad_b=True,
                    seed_mode=(1, 48), seed_amp=1e-4)
    rows = search(c)
    B._ensure_warp_init()
    out = dict(test="T-208", config=c.to_dict(), roots=rows, full=check(c, False),
               suppressed=check(c, True), harmonic_floor=scan.HARMONIC_FLOOR_L,
               span=scan.lw_span(0.))
    path = Path(__file__).resolve().parents[1]/"findings/t208_strip_modes.json"
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(out, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    tmp.replace(path)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as home:
        os.environ["OPENTRAP_HOME"] = home
        main()
