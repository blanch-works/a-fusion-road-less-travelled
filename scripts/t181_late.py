"""T-181. Test persistence on the 89 common samples after T-175's primary window.

CPU via scripts/launch.py, after t175_components.py in the matching mode.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import t175_components as comp

ROOT = Path(__file__).resolve().parents[1]
SLICES = {"primary": (488, 768), "late": (768, 857), "last32": (825, 857)}
TARGETS = ("D", "qe")


def windows(a):
    n = SLICES["late"][1]
    x = {}
    for k in comp.KEYS:
        v = np.asarray(a.get(k))
        if (v.ndim != 1 or v.size < n or v.shape != np.shape(a.get("t"))
                or v.dtype.kind not in "fiu" or not np.isfinite(v[:n]).all()):
            raise ValueError(f"missing, misaligned or invalid {k}")
        x[k] = v[:n].astype(float)
    if np.max(np.abs(x["t"] - np.arange(n)*87*comp.sc.DT)) > 1e-8:
        raise ValueError("off the T-175 clock")
    result = {}
    for name, (start, end) in SLICES.items():
        mean = {k: math.fsum(v[start:end])/(end-start) for k,v in x.items() if k != "t"}
        qe, ge, b, g = (mean[k] for k in ("qe","ge","qeb","geb"))
        result[name] = dict(D=(mean["gi"]+ge)/.4, ge=ge, qe=qe, qi=mean["qi"],
                            qe_minus_ge=qe-ge, qe_E=qe-b, qe_B=b,
                            reduced_E=(qe-b)-(ge-g), reduced_B=b-g)
    return result


def verdicts(primary, late):
    def score(passed):
        return "HIT" if passed else "MISS"
    i, b = primary["I"], primary["B"]
    return dict(
        ion_fades=("INCONCLUSIVE" if any(i[k] == 0 for k in TARGETS) else
                   score(all(abs(late["I"][k]) < .5*abs(i[k]) for k in TARGETS))),
        joint_persists=("INCONCLUSIVE" if any(b[k] <= 0 for k in TARGETS) else
                        score(all(late["B"][k] > .5*b[k] for k in TARGETS))),
        electron_larger=(score(all(late["E"][k] > late["I"][k] for k in TARGETS))
                         if "E" in late else None))


def analyse(root, ion_only):
    source = root/"findings"/("t175_ion_components.json" if ion_only else "t175_components.json")
    raw = source.read_bytes()
    fresh = comp.analyse(root,ion_only)
    if json.loads(raw) != fresh:
        raise ValueError("saved T-175 components differ from recomputation")
    means = {name: {} for name in SLICES}
    for lab, info in fresh["archives"].items():
        a, digest = comp.read_archive(root/info["path"])
        if digest != info["sha256"]:
            raise ValueError(f"{lab}: changed archive")
        w = windows(a)
        for k in comp.sc.QUANTS:
            if not comp.close(w["primary"][k],fresh["primary"]["means"][lab][k]["total"]):
                raise ValueError(f"{lab}: different primary {k}")
        for name in means:
            means[name][lab] = w[name]
    diffs = {name: {lab: {k: v-cells["A"][k] for k,v in row.items()}
                    for lab,row in cells.items() if lab != "A"} for name,cells in means.items()}
    ratios = {lab: {k: diffs["late"][lab][k]/v if v else None for k,v in row.items()}
              for lab,row in diffs["primary"].items()}
    return dict(test="T-181", interim_ion_only=ion_only, authority=source.name,
                authority_sha256=hashlib.sha256(raw).hexdigest(), archives=fresh["archives"],
                slices_stop_exclusive=SLICES, cadence_steps=87,
                means=means, differences_from_A=diffs, signed_late_over_primary=ratios,
                verdicts=verdicts(diffs["primary"],diffs["late"]),
                scope="One matched seed. Last 32 descriptive only. Partial overlap with earlier post-peak summaries.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ion-only",action="store_true")
    args = parser.parse_args()
    dst = ROOT/"findings"/("t181_ion_late.json" if args.ion_only else "t181_late.json")
    try:
        result = analyse(ROOT,args.ion_only)
        buf = json.dumps(result,allow_nan=False,indent=1)+"\n"
    except (OSError, KeyError, TypeError, ValueError, comp.Invalid) as exc:
        print("T-181 invalid inputs",exc)
        return 2
    tmp = dst.with_suffix(".json.tmp")
    tmp.write_text(buf,encoding="utf8")
    tmp.replace(dst)
    print(result["verdicts"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
