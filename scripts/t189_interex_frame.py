"""5 mTorr, signed shifts of the T-158 line through the 10 MHz edge. CPU via launch.py."""
import hashlib
import json
import math

import numpy as np
from scipy.constants import e, m_e

import t158_channel_sensitivity as pole
import t188_receiver as rx


def interval(k, mhz):
    k, mhz = np.asarray(k,float), np.asarray(mhz,float)
    if (k.ndim != 1 or not k.size or mhz.shape != k.shape or np.any(k <= 0)
            or not np.isfinite([k,mhz]).all()):
        raise ValueError("require aligned finite frequencies and positive wavenumbers")
    factor = 2*math.pi*1e3/k  # velocity in km/s for a shift of 1 MHz
    lo, hi = (-10-mhz)*factor, (10-mhz)*factor
    return dict(low=float(lo.max()), high=float(hi.min()),
                low_k=float(k[lo.argmax()]), high_k=float(k[hi.argmin()]))


def scan(case, refs, n):
    p = pole.LayerParams(**{k:case[k] for k in ("drift","tau","beta_i","sigma","eta_e","eta_i")})
    om = e*case["B_T"]/(m_e*p.mass_ratio)
    k = np.linspace(rx.KY0-1500,rx.KY0+1500,n+1)
    if n%2 or abs(k[n//2]-refs["k_m_inv"])>1e-9 or case["B_T"] != .77:
        raise ValueError("unexpected centre or field")
    ve = p.k_ve(math.sqrt(2)*rx.KY0*pole.RHO_E)/p.omega_ci*om/rx.KY0/1000
    frames = dict(kernel=0., ExB=-ve, ion_rest=p.eta_i*ve)
    data = {}
    for f,name in enumerate(("straight","shifted_density")):
        x = k*pole.RHO_E
        roots = np.array([pole.follow(p,case["at_measured_unmagnetised"],u,f,16) for u in x])
        err = max(abs(pole.determinant(p,u,z,f)) for u,z in zip(x,roots))
        centre_error = abs(roots[n//2]-complex(refs[name]["wr"],refs[name]["gamma"]))
        if not (err < 1e-9 and centre_error < 1e-7 and np.isfinite(roots).all()):
            raise ValueError("pole check failed")
        freq = roots.real*om/(2*math.pi*1e6)
        def describe(v):
            lab = freq+k*v/(2*math.pi*1e3)
            return dict(centre=float(lab[n//2]),signed_range=[float(lab.min()),float(lab.max())],
                        growing_in_band=int(np.sum((roots.imag>0)&(abs(lab)>=10)&(abs(lab)<245))))
        data[name] = dict(interval=interval(k,freq),residual=float(err),centre_error=float(centre_error),
                          frames={key:describe(v) for key,v in frames.items()},
                          frequency_MHz=freq.tolist(),growth_omega_i=roots.imag.tolist())
    common = [max(v["interval"]["low"] for v in data.values()),
              min(v["interval"]["high"] for v in data.values())]
    return dict(k_m_inv=k.tolist(),omega_i=om,frames_km_s=frames,models=data,common_km_s=common)


def analyse(folder):
    a,b = [folder/p for p in ("t156_council14_kernel_checks.json","t158_channel_sensitivity.json")]
    case, = [r for r in json.loads(a.read_bytes())["part_a"]["cases"]
             if r["part"]=="A1" and r["fill"]=="5 mTorr" and r["eta_i"]==.32]
    refs = json.loads(b.read_bytes())["rows"]["optical"]
    coarse,fine = [scan(case,refs,n) for n in (64,128)]
    drift = max(abs(x-y) for x,y in zip(coarse["common_km_s"],fine["common_km_s"]))
    if not drift<.05:
        raise ValueError("unresolved interval")
    low,high = fine["common_km_s"]
    models = fine["models"].values()
    flags = dict(centres=all(abs(m["frames"]["kernel"]["centre"])<10 for m in models),
                 growing=all(m["frames"]["kernel"]["growing_in_band"]>0 for m in models),
                 common=low<high, ion_rest=not low<fine["frames_km_s"]["ion_rest"]<high)
    verdicts = {key:"HIT" if flag else "MISS" for key,flag in flags.items()}
    if low>=high:
        verdicts["ion_rest"]="INCONCLUSIVE"
    return dict(test="T-189", design="findings/t188_interex_receiver.md", verdicts=verdicts,
                inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (a,b)},
                drift_km_s=drift, coarse_km_s=coarse["common_km_s"], **fine)


if __name__ == "__main__":
    from opentrap.runctl import PauseRequest
    if PauseRequest().requested():
        raise SystemExit(3)
    out = analyse(pole.FINDINGS)
    path = pole.FINDINGS/"t189_interex_frame.json"
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(out,indent=1,allow_nan=False)+"\n",encoding="utf-8")
    tmp.replace(path)
    print(out["verdicts"],out["common_km_s"],out["frames_km_s"])
