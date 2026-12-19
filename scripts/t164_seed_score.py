"""Score T-164 or, with --third, T-165 at matched post-peak and absolute times."""
import argparse
import json
from pathlib import Path
import numpy as np
import t157_saved_flux as base

KEY = "S2|d0.2|m256"


def decide(changes):
    largest = max(abs(changes[k]) for k in ("D", "qe"))
    if largest > .15 + 1e-12:
        return "ensemble first"
    if largest <= .10 + 1e-12:
        return "matched physical starts"
    return "third draw"


def measure(root, row, key, absolute):
    peak = row["t_peak"]
    lo, hi = row["sat_window"]
    with np.load(root / "logs" / "t145_series" / (base.safe_name(key)+".npz")) as z:
        t = z["t"]
        if not np.all(np.diff(t) > 0):
            raise ValueError("invalid chronology")
        out = {"peak": peak, "flags": row["flags"]}
        for name, window in (("post", [peak+30, peak+130]), ("absolute", absolute)):
            a, b = window
            if min(a-lo, hi-b, a-t[0], t[-1]-b) < -1e-8:
                if name == "post":
                    raise ValueError("missing primary age interval")
                out[name] = None
                continue
            result = base.stats(z, row["ppc"], a, b)
            out[name] = {k: result[k] for k in ("D", "D_err", "qe", "qe_err", "qi", "qi_err", "window")}
    return out


def score(root, *, third=False):
    def read(stem):
        return json.loads((root / "findings" / (stem+".json")).read_text(encoding="utf-8"))

    rows = read("t145_lhd_box")["rows"]
    keys = [KEY, KEY+"|seed2"]
    if third:
        keys.append(KEY+"|seed3")
    a = rows[KEY]
    if not a["complete"] or a["ppc"] != 256 or a["switches"].get("rng_seed", 1) != 1:
        raise ValueError("invalid seed 1")
    for seed, key in enumerate(keys[1:], 2):
        b = rows[key]
        for name in ("d", "tau", "beta", "sigma", "ppc", "nx", "box_L", "dt_lh", "k_cut_rho_e", "kref_key"):
            if a[name] != b[name]:
                raise ValueError("changed control: "+name)
        if not b["complete"] or b["switches"] != {**a["switches"], "rng_seed": seed}:
            raise ValueError("incomplete run or wrong settings: "+key)
    window = read("t157_saved_flux")["common_window"]
    runs = [measure(root, rows[k], k, window) for k in keys]
    reference = read("t161_transport_audit")["runs"][KEY]["matched"]
    for k in ("D", "qe", "qi"):
        if not np.isclose(reference[k], runs[0]["post"][k], atol=0, rtol=1e-10):
            raise ValueError("baseline mismatch: "+k)
    changes = {k: runs[1]["post"][k]/runs[0]["post"][k]-1 for k in ("D", "qe", "qi")}
    if third:
        previous = read("t164_seed_score")
        if previous["seed1"] != runs[0] or previous["seed2"] != runs[1]:
            raise ValueError("T-164 comparison changed")
        spans = {k: float(np.ptp([r["post"][k] for r in runs])) / abs(reference[k])
                 for k in ("D", "qe", "qi")}
        decision = ("ensemble first" if max(spans["D"], spans["qe"]) > .15 + 1e-12
                    else "matched physical starts")
        return dict(test="T-165", seed1=runs[0], seed2=runs[1], seed3=runs[2],
                    range_over_seed1=spans, decision=decision)
    return dict(test="T-164", seed1=runs[0], seed2=runs[1], relative_changes=changes,
                decision=decide(changes))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--third", action="store_true", help="score all three draws for T-165")
    args = parser.parse_args()
    home = Path(__file__).resolve().parents[1]
    encoded = json.dumps(score(home, third=args.third), allow_nan=False, indent=2)
    filename = "t165_seed_score.json" if args.third else "t164_seed_score.json"
    (home / "findings" / filename).write_text(encoded+"\n", encoding="utf-8")
    print(encoded)
