"""T-204. Response of two kinetic energy moments to the T-199 gradient, by electron count."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import t199_score as parent


def contrast(means):
    """Fractional changes at 256 (L to V) and 512 (H to W) electrons, from window means."""
    if not all(math.isfinite(means[k]) for k in "LVHW"):
        raise ValueError("non-finite moment")
    low = (means["V"] - means["L"]) / means["L"] if means["L"] > 0 else None
    high = (means["W"] - means["H"]) / means["H"] if means["H"] > 0 else None
    return dict(means=means, low=low, high=high,
                low_minus_high=None if low is None or high is None else low - high)


def moments(clock):
    if clock["comparison"] is None:
        return None
    data = clock["diagnostics"]
    qe = clock["comparison"]["qe"]["total"]
    report = {}
    for term in ("particle", "anchor"):
        ion = data[term]["mean"]
        report[term] = contrast(ion)
        report["qe_plus_" + term] = contrast({k: qe[k] + ion[k] for k in "LVHW"})
    return report


def forecasts(primary):
    def result(key, threshold):
        gap = primary[key]["low_minus_high"]
        return "INCONCLUSIVE" if gap is None else ("HIT" if gap > threshold else "MISS")
    return {"sum_gap_gt_005": result("qe_plus_particle", .05),
            "ion_change_lower_at_high": result("particle", 0.)}


def score(root, seed):
    raw = (root / "findings" / f"t199_seed{seed}.json").read_bytes()
    fresh = json.loads(json.dumps(parent.score(root, seed), allow_nan=False))
    if parent.agree(fresh, json.loads(raw)):
        raise ValueError("saved T-199 differs from reanalysis")
    primary = moments(fresh["primary"])
    return dict(test="T-204", seed=seed, parent_sha256=hashlib.sha256(raw).hexdigest(),
                labels=fresh["labels"], primary=primary, secondary=moments(fresh["secondary"]),
                secondary_reason=fresh["secondary"].get("reason"),
                forecasts=forecasts(primary) if seed == 2 else None,
                scope="Draw 1 exploratory. Draw 2 fixed clock scored. Each change uses its own flat "
                      "denominator. Energy moments include particle transport and omit field flux.")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--seed", required=True, choices=(1, 2), type=int)
    seed = ap.parse_args().seed
    root = Path(__file__).resolve().parents[1]
    out = score(root, seed)
    dest = root / "findings" / f"t204_seed{seed}.json"
    tmp = dest.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(dest)
    print(dest.name, out["primary"]["qe_plus_particle"], out["forecasts"])


if __name__ == "__main__":
    main()
