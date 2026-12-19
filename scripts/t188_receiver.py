"""T-188 synthetic INTEREX receiver. Use launch.py --slot cpu."""
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad

ROOT = Path(__file__).resolve().parents[1]
EDGES = np.array([10., 20., 40., 65., 95., 145., 245.])
KY0 = 4*math.pi*math.sin(.005)/10.6e-6
MODELS = {"box":130., "tent":130., "wide":260.}


def receive(z, dt_us, shift_mhz=0.):
    """Power per signed spatial mode. Use analytic histories, no factor of two."""
    z = np.asarray(z, dtype=complex)
    if (z.ndim != 1 or not z.size or not np.isfinite(z).all()
            or not np.isfinite([dt_us,shift_mhz]).all() or dt_us <= 0
            or .5/dt_us <= EDGES[-1]+abs(shift_mhz)):
        raise ValueError("invalid signal or insufficient sampling bandwidth")
    frequency = np.abs(np.fft.fftfreq(z.size,dt_us) + shift_mhz)
    power = np.abs(np.fft.fft(z)/z.size)**2
    bins = np.searchsorted(EDGES, frequency, side="right")
    return np.bincount(bins, weights=power, minlength=8)[1:7]


def aperture(kx, ky, model):
    if model not in MODELS:
        raise ValueError("unknown response")
    x = np.abs(np.asarray(kx))/MODELS[model]
    y = np.abs(np.asarray(ky)-KY0)/1500.
    if not (np.isfinite(x).all() and np.isfinite(y).all()):
        raise ValueError("invalid wavenumber")
    if model == "box":
        return ((x<=1) & (y<=1)).astype(float)
    return np.maximum(0,1-x)*np.maximum(0,1-y)


def injection(n):
    t = np.arange(n)/n
    f = np.array([15., -30., 52., -80., 120., -195.])
    power = np.array([1., .64, .49, .36, .25, .16])
    z = np.sqrt(power) @ np.exp(2j*np.pi*f[:,None]*t)
    got = receive(z,1/n)
    scan = {str(i):receive(np.exp(2j*np.pi*i*t),1/n).tolist() for i in (8,9,9.5,10,10.5,11,12)}
    return dict(expected=power.tolist(), recovered=got.tolist(), edge_scan_mhz=scan,
                worst_relative_error=float(np.max(abs(got/power-1))))


def continuous(model):
    """Independent frequency selection by sign and continuous Gaussian integration."""
    def integrand(u):
        weight = 1 if model == "box" else 1-abs(u)/1500
        return weight*math.exp(-.5*((u-300)/900)**2)
    low = quad(integrand,-1500,0)[0]
    return low/(low+quad(integrand,0,1500)[0])


def integrate(model, n, x, y, area):
    # Modes are mutually incoherent. Sum powers, preserving the sign of each
    # temporal line until the k-dependent frequency shift has been applied.
    kx, ky = np.meshgrid(x,y)
    source = np.exp(-.5*((kx/350)**2+((ky-KY0-300)/900)**2))
    weights = (source*aperture(kx,ky,model)).sum(axis=1)*area
    t = np.arange(n)/n
    result = {}
    for key, f in (("positive",18),("negative",-18)):
        z = np.exp(2j*np.pi*f*t)
        channels = weights @ np.array([receive(z,1/n,8*k/KY0) for k in y])
        result[key] = channels.tolist()
    a,b = sum(result["positive"]),sum(result["negative"])
    result.update(weighted_power=float(weights.sum()),ratio=b/a if a>0 else None)
    return result


def lattice(model, n, cells):
    u = (np.arange(cells)+.5)*2/cells-1
    return integrate(model,n,MODELS[model]*u,KY0+1500*u,4*MODELS[model]*1500/cells**2)


def analyse():
    tones = {str(n):injection(n) for n in (1024,2048)}
    results = {}
    for model in MODELS:
        cases = {f"{n}_{s}":lattice(model,n,s) for n in (1024,2048) for s in (16,32)}
        ratio = lambda n,s: cases[f"{n}_{s}"]["ratio"]
        spacing = 1530.
        coarse = {str(offset):integrate(model,1024,spacing*(np.arange(-1,2)+offset),
                                        spacing*np.arange(2,6),spacing**2) for offset in (0.,.5)}
        results[model] = dict(
            cases=cases, coarse=coarse, exact_ratio=continuous(model),
            cadence=max(abs(ratio(2048,s)/ratio(1024,s)-1) for s in (16,32)),
            mesh=max(abs(ratio(n,32)/ratio(n,16)-1) for n in (1024,2048)),
            distinct=all(0 < c["ratio"] < 1-1e-10 for c in cases.values()))
    flags = dict(tones=all(v["worst_relative_error"]<.05 for v in tones.values()),
                 cadence=all(v["cadence"]<.1 for v in results.values()),
                 lattice=all(v["mesh"]<.1 for v in results.values()),
                 distinct=all(v["distinct"] for v in results.values()))
    return dict(test="T-188", design="findings/t188_interex_receiver.md", synthetic=True,
                ky0=KY0, edges_mhz=EDGES.tolist(), injections=tones, models=results,
                verdicts={k:"HIT" if v else "MISS" for k,v in flags.items()})


if __name__ == "__main__":
    from opentrap.runctl import PauseRequest
    if PauseRequest().requested():
        raise SystemExit(3)
    result = analyse()
    dst = ROOT/"findings/t188_receiver.json"
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(result,indent=1,allow_nan=False)+"\n",encoding="utf-8")
    tmp.replace(dst)
    print(result["verdicts"])
