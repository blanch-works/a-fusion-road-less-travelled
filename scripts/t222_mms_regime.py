"""T-222. Compatibility of a wave-selected MMS crossing with the T-215 slab.

Run via scripts/launch.py in the CPU slot. Requires cdflib 1.3.16, optionally
installed with pip --target logs/t222_lib. Fetch the pinned CDFs with --fetch.
The Figure 3 and 5 inputs are the T-212 and T-159 archives.
"""
import argparse
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import sys
from urllib.request import urlopen

import numpy as np
from scipy import constants as c
from scipy.io import loadmat
from opentrap.runctl import PauseRequest
import t159_graham_scale as scale
import t212_mms_flow as flow

ROOT = Path(__file__).resolve().parents[1]
API = "https://lasp.colorado.edu/mms/sdc/public/files/api/v1/download/science?file="
HASHES = {
    "mms1_fpi_brst_l2_dis-moms_20151206233734_v3.3.0.cdf": "6d9cf7863026ccc14dbd8ac13dc06916a5650dcc8dd4776c38af32bc5e14a86e",
    "mms1_fpi_brst_l2_des-moms_20151206233734_v3.3.0.cdf": "19745e9b7126e05b020bc5c7655092f05f8b30bfa7cc0ccc87f967900eba77bf",
    "mms2_fpi_brst_l2_dis-moms_20151206233734_v3.3.0.cdf": "b0dfd01ba9c6f9f52b9facd8ad4e62fbbb098a93287519d402896f1e8e198736",
    "mms2_fpi_brst_l2_des-moms_20151206233734_v3.3.0.cdf": "5742db332b3cd41355ad239e85fdbb9d01673bd4e6dfc109c2dc73fbd5f4ab88",
    "mms3_fpi_brst_l2_dis-moms_20151206233734_v3.3.0.cdf": "efb143b01f233afea6115fe2ece2a9ffa918cb776034310bdfe998cd422bea00",
    "mms3_fpi_brst_l2_des-moms_20151206233734_v3.3.0.cdf": "1209de1473dbf7745aab776a03ee6d926f927eada987247a8a3b1442e9b5954d",
    "mms4_fpi_brst_l2_dis-moms_20151206233734_v3.3.0.cdf": "eca60baf0cc90ab6c7339d45ea47273facd4a24c49a7fa58275463d6931302d3",
    "mms4_fpi_brst_l2_des-moms_20151206233734_v3.3.0.cdf": "1471966da3746f6c5e56707d50b5418299a1af53875b2e9eaf029bf499fb5dc2"
}
KEY = "2015-12-06T23:38:31Z"
TARGETS = ("d", "tau", "sigma", "beta_perp", "rho_km", "B_nT", "n_cm3", "Ti_eV", "Te_eV")


def regime(b, n, ti, te, length):
    """Quasineutral hydrogen. rho uses one thermal velocity component."""
    x = np.asarray([b, n, ti, te, length], dtype=float)
    if not np.all(np.isfinite(x) & (x > 0)):
        raise ValueError("positive finite values required")
    field = b * 1e-9
    density = n * 1e6
    rho = np.sqrt(c.m_p * ti * c.e) / (c.e * field) / 1000
    return dict(B_nT=b, n_cm3=n, Ti_eV=ti, Te_eV=te, rho_km=rho, d=rho/length,
                tau=te/ti, sigma=density*c.m_e/(c.epsilon_0*field**2),
                beta_perp=2*c.mu_0*density*c.e*(ti+te)/field**2)


def nearest(stream, at):
    times, duration, values, flags = stream
    i = int(np.argmin(abs(times-at)))
    offset = float(times[i]-at)
    if abs(offset) > duration/2 + 1e-6:
        raise ValueError("target outside accumulation")
    value, bits = float(values[i]), int(flags[i])
    if not 0 < value < 1e6 or bits < 0 or bits >= 2**32-1:
        raise ValueError("invalid FPI value")
    return value, {"offset_ms": offset*1000, "flags": bits, "row": i}


def temperature(root, sc, species, fetch):
    from cdflib import CDF
    name = f"mms{sc}_fpi_brst_l2_{species}-moms_20151206233734_v3.3.0.cdf"
    path = root/"logs"/"t222"/name
    if fetch and not path.exists():
        with urlopen(API+name, timeout=30) as response:
            raw = response.read(12000000)
        if sha256(raw).hexdigest() != HASHES[name]:
            raise ValueError(name)
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(raw)
    if sha256(path.read_bytes()).hexdigest() != HASHES[name]:
        raise ValueError(name)
    f = CDF(path)
    k = f"mms{sc}_{species}_tempperp_brst"
    duration = .15 if species == "dis" else .03
    epoch = f.varget("Epoch")
    temp = f.varget(k)
    flags = f.varget(k.replace("tempperp", "errorflags"))
    if (epoch.dtype != np.int64 or not np.all(np.diff(epoch) > 0)
            or not epoch.shape == temp.shape == flags.shape
            or f.varattsget(k)["UNITS"] != "eV" or f.varattsget("Epoch")["UNITS"] != "ns"
            or any(f.varattsget(key)["UNITS"] != "s" for key in ("Epoch_plus_var", "Epoch_minus_var"))
            or not np.isclose(f.varget("Epoch_plus_var"), duration) or f.varget("Epoch_minus_var") != 0):
        raise ValueError("unexpected timing or units")
    return (epoch-flow.EPOCH)*1e-9 + duration/2, duration, temp, flags


def analyse(root, fetch=False):
    from cdflib import cdfepoch
    raw = (root/"logs/t159_figure5.mat").read_bytes()
    if sha256(raw).hexdigest() != scale.SHA256:
        raise ValueError("Figure 5 changed")
    lengths = scale.summarise(loadmat(BytesIO(raw), simplify_cells=True)["Figure5data"])
    streams = flow.read(root/"logs/t212_figure3.mat")
    peak = flow.analyse(streams)
    for fn, report in [("t159_graham_scale", lengths), ("t212_mms_flow", peak)]:
        if json.loads(json.dumps(report, allow_nan=False)) != json.loads((root/"findings"/(fn+".json")).read_bytes()):
            raise ValueError(fn + " changed")
    if cdfepoch.compute_tt2000([2015,12,6,23,38,0,0,0,0]) != flow.EPOCH:
        raise ValueError("UTC epoch")
    length = lengths["Ln_km_by_utc"][KEY]
    t0 = peak["peak_s_past_233800"]
    fs = 1/np.median(np.diff(streams[0]["ne"][0]))
    sets = {key: [] for key in ("early", "peak", "late")}
    pause = PauseRequest()
    for sc, (data, delay) in enumerate(zip(streams, flow.DELAYS, strict=True), 1):
        if pause.requested():
            raise SystemExit(3)
        ions, ele = [temperature(root, sc, sp, fetch) for sp in ("dis", "des")]
        tn, n = data["ne"]
        tb, b = data["Bxyz"]
        for label, dt in zip(sets, (-.15, 0., .15), strict=True):
            t = t0 + delay + dt
            if not max(tn[0], tb[0]) <= t <= min(tn[-1], tb[-1]):
                raise ValueError("outside measurement interval")
            density = np.interp(t, tn, flow.split(n, fs, "lowpass"))
            field = np.linalg.norm([np.interp(t, tb, component) for component in b.T])
            ti, ion = nearest(ions, t)
            te, electron = nearest(ele, t)
            sets[label].append(dict(sc=sc, t_s=t, ion=ion, electron=electron,
                                    **regime(field, density, ti, te, length)))
    if not np.isclose(np.mean([row["n_cm3"] for row in sets["peak"]]), peak["background_cm3"],
                      rtol=1e-12, atol=0):
        raise ValueError("density alignment")
    med = {key: {v: np.median([r[v] for r in rows]) for v in TARGETS} for key, rows in sets.items()}
    p = med["peak"]
    checks = dict(d_above_025=p["d"] > .25, tau_below_half=p["tau"] < .5, sigma_above_645=p["sigma"] > 6.45)
    flagged = any(r[sp]["flags"] for r in sets["peak"] for sp in ("ion","electron"))
    return dict(test="T-222", status="PRELIMINARY", utc=KEY, peak_s=t0, Ln_km=length,
                cdf_url_prefix=API, files=HASHES, figure3=flow.SHA, figure5=scale.SHA256,
                samples=sets, medians=med, peak_flagged=flagged,
                verdicts={k: "HIT" if v else "MISS" for k,v in checks.items()},
                scope="One crossing. Fixed peak density length even at ±150 ms. Inspect flags. Proton convention.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--fetch", action="store_true")
    sys.path.append(str(ROOT/"logs/t222_lib"))
    result = analyse(ROOT, ap.parse_args().fetch)
    target = ROOT/"findings/t222_mms_regime.json"
    tmp = target.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    tmp.replace(target)
    print(result["verdicts"], result["medians"]["peak"], "flags", result["peak_flagged"])
