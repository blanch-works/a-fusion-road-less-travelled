"""T-218. Fresh ion-gradient draw two, twice the duration of the matched controls."""
import json
from pathlib import Path
import t214_score as base


def score(root):
    root = Path(root)
    w, h, meta, plat, info, others = base.load_saved(root, 2)
    j = base.load_ion(root, 2, w, h, meta, plat, others, long_draw=True)
    out = base.compare_runs(2, w, h, j, info)
    prefix = base.t205.global_development({k: j["g"][k][:1001] for k in ("t", "W")}, j["steps"][:1001])
    full = out["primary"]["development"]["J"]
    out.update(test="T-218", what=__doc__, config_differs_J_vs_W_in=[*base.CHANGED, "t_end"],
               prefix_development=prefix, n_steps={"J": 174000, "W": 87000, "H": 87000},
               timing_forecast={"prediction": "J prefix uncovered and full record covered",
                                "verdict": "HIT" if not prefix["covered"] and full["covered"] else "MISS"},
               stop_and_review=not out["primary"]["forecasts"]["gate"]["passed"])
    out["labels"]["J"] = out["labels"]["J"].replace("new T-214 run", "T-218 using T-214 start")
    for key in base.TEXT:
        item = out["primary"]["forecasts"][key]
        item["text"] = item["text"].replace("T-214", "T-218")
    out["caveat"] += ". J has twice the time to attain a later maximum. The prefix is descriptive only."
    return out


def main(root=Path(__file__).resolve().parents[1]):
    try:
        result = score(root)
        data = json.dumps(result, indent=1, allow_nan=False)
    except (base.Invalid, ValueError, TypeError, KeyError, IndexError, AttributeError, OSError) as exc:
        print("T-218 refused", exc)
        return 2
    target = root/"findings/t218_seed2.json"
    tmp = target.with_suffix(".json.tmp")
    tmp.write_text(data+"\n", encoding="utf-8")
    tmp.replace(target)
    print(result["timing_forecast"], result["primary"]["forecasts"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
