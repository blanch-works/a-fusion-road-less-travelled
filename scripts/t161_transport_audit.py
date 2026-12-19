"""T-161. Recheck N09 claims with the T-157 histories. No new box runs."""
from pathlib import Path
import json
import numpy as np

import t157_saved_flux as base

KEYS = ["S2|d0.2|" + tag for tag in ("m64", "f32", "m256", "m512")]
FINE = "S2|d0.2|fine"


def regression(x, y):
    x, y = np.asarray(x), np.asarray(y)
    if np.ptp(x) == 0 or np.ptp(y) == 0:
        raise ValueError("degenerate fit")
    slope, intercept = np.polyfit(x, y, 1)
    sse = np.sum((y - (slope*x + intercept))**2)
    return dict(n=len(x), intercept=float(intercept), slope=float(slope),
                r2=float(1 - sse / np.sum((y - y.mean())**2)))


def cic_bounds(kb, power, nx, length, band):
    """Keep T-157 radial overlap weights. Bound S² within each bin, including bin edges.

    For m = |k| L/(2 pi), CIC S² = sinc(mx/nx)^4 sinc(my/nx)^4.
    Enumerate both signs by symmetry. Include both adjacent bins at a round-off tie.
    The resulting interval describes only the principal Fourier component of the gather.
    """
    kb, power = np.asarray(kb), np.asarray(power)
    if (len(kb) != len(power)+1 or not np.all(np.diff(kb) > 0)
            or not np.all(np.isfinite(power)) or np.any(power < 0)):
        raise ValueError("invalid radial spectrum")
    m = np.arange(nx//2 + 1)
    k = np.hypot(m[:, None], m) * (2*np.pi/length)
    s2 = np.outer(np.sinc(m/nx)**4, np.sinc(m/nx)**4)
    low, high = np.zeros_like(power, dtype=float), np.zeros_like(power, dtype=float)
    for j, p in enumerate(power):
        if p == 0:
            continue
        f = s2[(k >= kb[j]-1e-10) & (k <= kb[j+1]+1e-10) & (k > 0)]
        if not len(f):
            raise ValueError("power in empty bin")
        low[j], high[j] = p*f.min(), p*f.max()
    return [base.band_power(v, kb, band) for v in (low, high)]


def fit_thirds(thirds):
    x = [s["eps_half_sum_w2_over_ppc"] for s in thirds]
    return {key: regression(x, [s[key] for s in thirds]) for key in ("D", "tail_phi2")}


def analyse(root):
    rows, series = base.load(root)
    old = json.loads((root / "findings/t157_saved_flux.json").read_text(encoding="utf-8"))
    start, end = old["common_window"]
    records, fixed, aligned = {}, [], []
    for key in KEYS + [FINE]:
        r, z = rows[key], series[key]
        t = z["t"]
        peak = r["t_peak"]
        edges = peak + np.linspace(30, 130, 4)
        if (t[0] > edges[0] or t[-1] < edges[-1] or edges[0] < r["sat_window"][0]
                or edges[-1] > r["sat_window"][1]):
            raise ValueError(f"{key} peak window unsupported")
        def stats(a, b):
            selected = np.count_nonzero((t >= a) & (t <= b))
            if selected < 2 * base.N_BLOCKS:
                raise ValueError(f"{key} insufficient samples")
            return base.stats(z, r["ppc"], a, b)

        earlier = [stats(*w) for w in old["thirds"].values()]
        whole = stats(start, end)
        for k in ("D", "qe", "tail_phi2", "eps_half_sum_w2_over_ppc"):
            if not np.isclose(whole[k], old["runs"][key]["whole"][k], rtol=1e-10, atol=0):
                raise ValueError(f"{key} historical mismatch in {k}")
        later = [stats(a, b) for a, b in zip(edges[:-1], edges[1:])]
        result = stats(edges[0], edges[-1])
        sel = (t >= start) & (t <= end)
        bounds = cic_bounds(z["kb"], z["ks"][sel].mean(axis=0, dtype=float),
                            r["nx"], r["box_L"], np.array(base.TAIL_KRE)*np.sqrt(base.M_D))
        dt = 2*(end-start)/3
        # Explicit quadrature convention for the centre-to-centre proxy check.
        # Estimate mean flux between the two centres using 1:2:1 weights.
        gi, ge, qe = [np.average([v[k] for v in earlier], weights=[1, 2, 1]) for k in ("gi", "ge", "qe")]
        half_rate = [(earlier[2][k] - earlier[0][k])/(2*dt) for k in ("w2i_mean", "w2e_mean")]
        records[key] = dict(peak=peak, matched={k: result[k] for k in
                            ("D", "D_err", "qe", "qi", "Qe_over_Ge", "window")},
                            matched_D_thirds=[s["D"] for s in later],
                            saved_tail=whole["tail_phi2"], gathered_tail_bounds=bounds,
                            electron_quadratic_ratio=float(half_rate[1]/(r["d"]*(ge+r["kappa_b"]*qe))),
                            ion_quadratic_residual=float(half_rate[0]-r["d"]*gi))
        if key in KEYS:
            fixed.extend(earlier)
            aligned.extend(later)
    f, c = [records[k]["gathered_tail_bounds"] for k in (FINE, KEYS[1])]
    fit = fit_thirds(fixed[3:])
    by_proxy = sorted(fixed, key=lambda s: s["eps_half_sum_w2_over_ppc"])
    return dict(test="T-161", units=old["units"], runs=records,
                time_origin="own t_peak + [30,130] in ion cyclotron units",
                matched_D256_over_D128=records[KEYS[2]]["matched"]["D"]/records[KEYS[1]]["matched"]["D"],
                matched_D512_over_D256=records[KEYS[3]]["matched"]["D"]/records[KEYS[2]]["matched"]["D"],
                original_128_to_512=fit, original_all_four=fit_thirds(fixed),
                aligned_128_to_512=fit_thirds(aligned[3:]), aligned_all_four=fit_thirds(aligned),
                predicted_D64_last=fit["D"]["intercept"]+fit["D"]["slope"]*fixed[2]["eps_half_sum_w2_over_ppc"],
                energy_ratio_decreases_with_proxy=all(a["Qe_over_Ge"] > b["Qe_over_Ge"]
                                                      for a, b in zip(by_proxy, by_proxy[1:])),
                fine_over_coarse_bounds=[f[0]/c[1], f[1]/c[0]])


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    out = analyse(root)
    (root / "findings/t161_transport_audit.json").write_text(
        json.dumps(out, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print({k: v for k, v in out.items() if k != "runs"})
