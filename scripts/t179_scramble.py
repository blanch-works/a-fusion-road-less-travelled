"""Spatial randomisation at fixed subcell position, T-179. No time evolution.

The random phase calculation is conditional on every marker's original weight.
Independent phases destroy collective shielding as well as turbulent correlations.
"""
import math

import numpy as np

import t168_start_fields as fields


def scramble(cfg, ions, ele, draw):
    if not isinstance(draw, int) or draw not in range(17):
        raise ValueError("expected draw 0 to 16")
    a, b = ions.copy(), ele.copy()
    if draw:
        rng = np.random.Generator(np.random.PCG64([179, draw]))
        for markers in (a, b):
            for row, L, n in ((0, cfg.lx, cfg.nx), (1, cfg.ly, cfg.ny)):
                x = markers[row]
                jumps = rng.integers(0, n, len(x))
                x[:] = np.remainder(x + jumps * (L / n), L)
    return a, b


def modes(c):
    mx, my = (np.rint(a).astype(int) for a in fields.half_plane_modes(c.nx, c.ny))
    m2 = mx*mx + my*my
    keep = fields.retained_mask(c.nx, c.ny, 32)
    return mx, my, keep, fields.multiplicity(c.nx, c.ny), dict(
        long=keep & (m2 <= 16), middle=keep & (m2 > 16) & (m2 <= 400),
        short=keep & (m2 > 400), all=keep)


def expected_ion_power(c, ions):
    """Sum the exact second moment of the periodic bilinear deposit.

    For one axis |1-u+u exp(-2 pi i m/n)|² = 1-4u(1-u) sin²(pi m/n).
    Expand the product so the cost is linear in markers plus modes.
    """
    if ions.shape[1] != c.n_ion or not np.isfinite(ions).all():
        raise ValueError("invalid ion state")
    mx, my, keep, mult, _ = modes(c)
    u = (ions[0]*(c.nx/c.lx)) % 1
    v = (ions[1]*(c.ny/c.ly)) % 1
    a, b = 4*u*(1-u), 4*v*(1-v)
    p, q = np.sin(np.pi*mx/c.nx)**2, np.sin(np.pi*my/c.ny)**2
    w2 = (ions[4]/c.n_ion)**2
    expected = w2.sum() - p*(w2*a).sum() - q*(w2*b).sum() + p*q*(w2*a*b).sum()
    return float(np.sum(mult[keep]*expected[keep]))


def spectral(c, box):
    _, my, keep, mult, bands = modes(c)
    if not np.array_equal(keep, box.keep.numpy()):
        raise ValueError("mode mask differs from the frozen grid")
    ni, ne, phi, db = (fields.vec2_complex(a.numpy()) for a in
                       (box.ni_hat, box.ne_hat, box.phi_hat, box.db_hat))
    # Ion-only response is linear in ni. The remainder contains both electron
    # sources, including the perpendicular pressure term. Retain the cross term.
    pi, _ = fields.reference_solve(ni, fields.solve_params(c), keep)
    ky = 2*np.pi*my/c.ly
    total, ion, electron = ky*phi, ky*pi, ky*(phi-pi)
    data = dict(ni=abs(ni)**2, ne=abs(ne)**2, charge=abs(ni-ne)**2,
                db=abs(db)**2, ey=abs(total)**2, ey_ion=abs(ion)**2,
                ey_electron=abs(electron)**2, ey_cross=2*(ion*electron.conj()).real)
    if any(not np.isfinite(x).all() or np.any(x[~keep]) for x in data.values()):
        raise ValueError("invalid spectrum or support")
    out = {name: {key: float(np.sum(mult[mask]*x[mask])) for key, x in data.items()}
           for name, mask in bands.items()}
    if not math.isclose(out["all"]["ey"], float(np.mean(box.ey.numpy()**2)), rel_tol=1e-10):
        raise ValueError("E_y spectrum failed Parseval check")
    return out


def summary(original, samples):
    a = np.asarray(samples, dtype=float)
    if a.shape != (16,) or not np.isfinite(a).all() or not math.isfinite(original):
        raise ValueError("expected an origin and 16 finite draws")
    mean = float(a.mean())
    rms = float(np.sqrt(np.mean(a*a)))
    return dict(original=original, mean=mean, rms=rms, sd=float(a.std(ddof=1)),
                min=float(a.min()), max=float(a.max()), positive=int(np.sum(a > 0)),
                negative=int(np.sum(a < 0)), mean_ratio=mean/original if original else None,
                rms_ratio=rms/abs(original) if original else None)


def score(records, expected):
    if set(records) != {str(i) for i in range(17)} or not math.isfinite(expected) or expected <= 0:
        raise ValueError("incomplete draws or invalid analytic power")
    def stats(group, key):
        return summary(group(records["0"])[key], [group(records[str(i)])[key] for i in range(1,17)])
    def verdict(hit):
        return "INCONCLUSIVE" if hit is None else ("HIT" if hit else "MISS")
    v = {k: stats(lambda row: row["values"], k) for k in records["0"]["values"]}
    spec = {band: {k: stats(lambda row: row["spectral"][band], k) for k in cols}
            for band, cols in records["0"]["spectral"].items()}
    err = spec["all"]["ni"]["mean"]/expected-1
    power = spec["long"]["ey"]["mean_ratio"]
    ratios = [v[q]["rms_ratio"] for q in ("ge","qe")]
    return dict(ion_power_relative_error=err, flux=v, spectral=spec, verdicts=dict(
        ion_power=verdict(abs(err) < .05),
        long_ey=verdict(None if power is None else power > 2),
        rms_flux=verdict(None if None in ratios else max(ratios) < .30)))
