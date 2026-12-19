"""T-221. Invert T-217 for required deposited alpha energy at assumed transport."""
import hashlib
import json
import math
from pathlib import Path

import t217_allowance as budget

# Field in T maps to memo seconds and excluded radial width in m.
MEMO = {2.: (.578, .176), 2.5: (.462, .141), 3.: (.578, .118)}
OUT = Path(__file__).resolve().parents[1] / "findings/t221_deposition.json"


def invert(src, case, seconds, reserve):
    if (not math.isfinite(seconds) or seconds <= 0 or not 0 <= reserve < 1
            or case not in ("Q10", "ignition")):
        raise ValueError("invalid time, reserve or case")
    aux = src["fusion_W"]/10 if case == "Q10" else 0.
    alpha = src["fusion_W"] * budget.ALPHA
    required = src["thermal_J"] / seconds / (1 - reserve)
    fraction = (required + src["brems_W"] - aux) / alpha
    margin = alpha + aux - src["brems_W"] - required
    return dict(required_fraction=fraction, full_deposition_margin_W=margin,
                offered_s=seconds, reserve=reserve, required_nonradiative_W=required,
                fusion_W=src["fusion_W"], active_radius_m=src["a_m"])


def screen(row):
    field, a, length = row["B_T"], row["a_m"], row["L_m"]
    seconds, thickness = MEMO[field]
    smaller = budget.source(field, a-thickness, length, row["profile"])
    side_flux = row["thermal_J"] / (seconds*row["side_m2"])
    reduced_time = smaller["thermal_J"] / (side_flux*smaller["side_m2"])
    f = (a-thickness) / a
    for key in ("thermal_J", "fusion_W", "brems_W"):
        if not math.isclose(smaller[key]/row[key], f*f, rel_tol=1e-12):
            raise ValueError(key + " fails volume scaling")
    if not math.isclose(reduced_time/seconds, f, rel_tol=1e-12):
        raise ValueError("area scaling")
    case = row["case"]
    return dict(B_T=field, profile=row["profile"], case=case, excluded_width_m=thickness,
                memo_s=seconds, assumed_side_W_m2=side_flux,
                total=invert(row, case, seconds, 0.),
                side=invert(row, case, seconds, .2),
                reduced_side=invert(smaller, case, reduced_time, .2))


def calculate(path=budget.OUT):
    raw = path.read_bytes()
    original = json.loads(raw)
    if original["rows"] != budget.calculate(budget.PauseRequest().requested)["rows"]:
        raise ValueError("T-217 rows changed")
    rows = [screen(r) for r in original["rows"] if r["deposit"] == 1 and r["reserve"] == 0]
    if len(rows) != 18:
        raise ValueError("grid")
    cool = {r["B_T"]: r for r in rows if r["profile"] == "cool" and r["case"] == "Q10"}
    checks = dict(full_25_above_095=cool[2.5]["side"]["required_fraction"] > .95,
                  reduced_25_above_1=cool[2.5]["reduced_side"]["required_fraction"] > 1,
                  reduced_30_admits_070=cool[3.]["reduced_side"]["required_fraction"] <= .70)
    return dict(test="T-221", status="PRELIMINARY", t217_sha256=hashlib.sha256(raw).hexdigest(),
                rows=rows, verdicts={k: "HIT" if v else "MISS" for k,v in checks.items()},
                scope="Conditional thresholds, no alpha orbit prediction. Only side cases use the 20% reserve.")


if __name__ == "__main__":
    result = calculate()
    tmp = OUT.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf8")
    tmp.replace(OUT)
    print(result["verdicts"])
