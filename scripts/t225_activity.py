"""Draw 2 only. Separate field level from measured flux per unit field energy."""
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from opentrap.runctl import PauseRequest

ROOT = Path(__file__).resolve().parents[1]


def measure(t, energy, flux, peak):
    if not (len(t) == len(energy) == len(flux) and np.all(np.diff(t) > 0)
            and np.all(np.isfinite([t, energy, flux])) and min(energy) > 0
            and 0 < peak == int(np.argmax(energy)) and t[-1] >= t[peak]+130):
        raise ValueError("invalid history or peak")
    low = int(np.argmin(energy[:peak]))
    def cross(y):
        if energy[low] >= y or energy[peak] < y:
            raise ValueError("threshold uncovered")
        j = low + np.flatnonzero(energy[low:peak+1] >= y)[0]
        return float(np.interp(math.log(y), np.log(energy[j-1:j+1]), t[j-1:j+1]))
    left, right = cross(1e-9), cross(1e-6)
    i = np.flatnonzero((t >= t[peak]+30) & (t <= t[peak]+130))
    i = i[:len(i)//8*8]
    if len(i) < 16:
        raise ValueError("insufficient samples")
    field, s = float(np.mean(energy[i])), float(np.mean(flux[i]))
    return dict(start=int(i[0]), count=len(i), first=left, last=right,
                amplitude_rise=math.log(1000)/(2*(right-left)), field=field, S=s, per_field=s/field)


def calculate(root):
    score = json.loads((root/"findings/t218_seed2.json").read_bytes())
    rows = {}
    for name, test in zip("HWJ", ("t210","t198","t214")):
        if PauseRequest().requested():
            raise SystemExit(3)
        folder = root/"logs"/test/"seed2"
        for key in ("series", "diagnostics"):
            path = folder/(key+".npz")
            if hashlib.sha256(path.read_bytes()).hexdigest() != score["runs"][name][key+"_sha256"]:
                raise ValueError("archive changed")
        with np.load(folder/"series.npz") as x, np.load(folder/"diagnostics.npz") as y:
            if not np.array_equal(x["step"], y["step"]):
                raise ValueError("grid mismatch")
            row = measure(x["t"], x["W"], x["qe"]+y["particle"],
                          score["primary"]["development"][name]["index_peak"])
        if not math.isclose(row["S"], score["primary"]["arms"][name]["energy"]["S_particle"],
                            rel_tol=1e-12):
            raise ValueError("flux mismatch")
        rows[name] = row
    ratio = {k: rows["J"][k]/rows["W"][k] for k in ("S","field","per_field","amplitude_rise")}
    if not math.isclose(ratio["S"], ratio["field"]*ratio["per_field"], rel_tol=1e-12):
        raise ArithmeticError("factorisation")
    return dict(test="T-225", status="PRELIMINARY", rows=rows, J_over_W=ratio,
                slower=ratio["amplitude_rise"] < 1, field_below_fifth=ratio["field"] < .2,
                scope="Electrostatic field energy, log-interpolated first crossings. Descriptive only.")


if __name__ == "__main__":
    data = calculate(ROOT)
    path = ROOT/"findings/t225_activity.json"
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n", encoding="utf8")
    tmp.replace(path)
    print(data)
