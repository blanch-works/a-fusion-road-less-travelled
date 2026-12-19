# Requires Graham2022 Figure3data.mat (not distributed).
"""Reconstruct one signed electron-flow observation from Graham et al. (2022).
Use the project's CPU launcher. This reader is specific to the pinned Figure 3
MAT file. No MATLAB objects are executed. The observable is the normal component
of the perpendicular electron covariance flow in their LMN basis.
"""
from pathlib import Path
import hashlib
import io
import json

import numpy as np
from scipy.io import loadmat
from scipy.signal import ellip, sosfiltfilt

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ("https://raw.githubusercontent.com/danbgraham/anomres/"
          "2ecd40aafe336b12782d9edf91c4835ad7421e01/data/Figure3data.mat")
SHA = "b1e2a53bfee2e69937bc57f35573927600e77002d167fb07c6c8e648ebbea54d"
NORMAL = np.array([.8617, -.4267, -.2746])
DELAYS = (0., .3055, .5375, .5298)
# CDF TT2000 ns at 2015-12-06T23:38:00 UTC (TT minus UTC = 68.184 s).
EPOCH = 502717148184000000


def read(path):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != SHA:
        raise ValueError("unexpected Figure 3 file")
    data = loadmat(io.BytesIO(raw), simplify_cells=True)
    buf = data["__function_workspace__"].tobytes()
    # Read just the first anonymous MAT v5 matrix. Give it a one-byte
    # name in its existing eight-byte slot to avoid SciPy's special handling.
    end = 16 + int.from_bytes(buf[12:16], "little")
    header = raw[:124] + buf[:4]
    payload = buf[8:48] + bytes([1, 0, 1, 0, 97, 0, 0, 0]) + buf[56:end]
    objects = loadmat(io.BytesIO(header + payload), simplify_cells=True)["a"]["MCOS"][0][-1]
    streams = []
    for i in range(4):
        row = {}
        # TSeries data and TT2000 time occupy consecutive entries in this file.
        for key, obj, pos, n, width in (("ne", 11, 57+9*i, 300, 1), ("ner", 43, 217+9*i, 1200, 1),
                                       ("Ver", 51, 253+11*i, 1200, 3), ("Bxyz", 59, 297+11*i, 1152, 3)):
            meta = data["Figure3data"][key+str(i+1)][0]
            a, ns = objects[pos:pos+2]
            if (meta[1] != "TSeries" or meta[-1][4] != obj+2*i or objects[pos+2][4] != obj+2*i+1
                    or a.shape != ((n,) if width == 1 else (n, 3)) or ns.shape != (n,)
                    or ns.dtype != np.int64 or not np.isfinite(a).all() or not (np.diff(ns) > 0).all()):
                raise ValueError(f"bad {key} spacecraft {i+1}")
            if width == 3 and not objects[pos+7].startswith(f"mms{i+1}_"):
                raise ValueError("wrong spacecraft")
            row[key] = ((ns-EPOCH)*1e-9, a.astype(float))
        if not np.array_equal(row["ner"][0], row["Ver"][0]):
            raise ValueError("unmatched electron clocks")
        streams.append(row)
    return streams


def perpendicular(v, b):
    b2 = np.sum(b*b, axis=1)
    if not np.all(b2 > 0):
        raise ValueError("zero field")
    return v - b*(np.sum(v*b, axis=1)/b2)[:, None]


def split(a, fs, kind):
    # IRFU irf_filt, fifth order as in calcVn.m. Double pass, no phase shift.
    return sosfiltfilt(ellip(5, .5, 60, 5., btype=kind, fs=fs, output="sos"), a, padlen=15)


def flow(rows, delays=DELAYS):
    if len(rows) != 4 or len(delays) != 4:
        raise ValueError("four spacecraft required")
    clock = rows[0]["ner"][0]
    fs = 1/np.median(np.diff(clock))
    slow = 1/np.median(np.diff(rows[0]["ne"][0]))
    products, densities = [], []
    for row, dt in zip(rows, delays):
        t, n = row["ner"]
        tb, b = row["Bxyz"]
        tn, ns = row["ne"]
        field = np.column_stack([np.interp(t, tb, q) for q in b.T])
        vn = perpendicular(row["Ver"][1], field) @ NORMAL
        product = split(n, fs, "highpass")*split(vn, fs, "highpass")
        for dest, ts, x in ((products, t, product), (densities, tn, split(ns, slow, "lowpass"))):
            dest.append(np.interp(clock+dt, ts, x, left=np.nan, right=np.nan))
    valid = np.isfinite(products).all(axis=0) & np.isfinite(densities).all(axis=0)
    times = clock[valid]
    if times[0] > 30.9 or times[-1] < 34.2 or np.max(np.diff(times)) > .009:
        raise ValueError("incomplete common coverage")
    background = np.mean(densities, axis=0)[valid]
    cov = split(np.mean(products, axis=0)[valid], fs, "lowpass")
    window = (times >= 30.9) & (times <= 34.2)
    if not (np.all(background[window] > 0) and np.all(np.isfinite(cov))):
        raise ValueError("invalid covariance or density")
    return times[window], cov[window]/background[window], background[window]


def analyse(rows):
    t, v, n = flow(rows)
    i = int(np.argmin(v))
    peak = float(v[i])
    error = abs(peak/(-20.5)-1)
    return dict(test="T-212", source=SOURCE, sha256=SHA, delays_s=DELAYS,
                normal_gse=NORMAL.tolist(), window_utc="2015-12-06 23:38:30.9 to 23:38:34.2",
                n_samples=len(t), peak_s_past_233800=float(t[i]), peak_km_s=peak,
                background_cm3=float(n[i]), target_km_s=-20.5, relative_error=error,
                verdict="HIT" if error <= .2 else "MISS",
                scope="One known event, author-processed electron moments. No heat flux or box prediction.")


if __name__ == "__main__":
    result = analyse(read(ROOT/"logs/t212_figure3.mat"))
    out = ROOT/"findings/t212_mms_flow.json"
    tmp = out.with_suffix(".tmp")
    tmp.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf8")
    tmp.replace(out)
    print(result)
