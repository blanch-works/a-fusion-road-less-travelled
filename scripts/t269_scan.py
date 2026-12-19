# Requires Emmert1992 PDF, Fig. 2.12 (Inutake Fig. 3) (not distributed).
"""T-269. Inspect Inutake Fig. 3, then score only reviewed independent bounds.
The two horizontal scales describe the SAME points. No inferred points from
the theory lines. See notes/c17_ready.md for schema, scope and launcher.
"""
import argparse
from hashlib import sha256
import json
from math import exp
import site
from pathlib import Path
import sys

from c17_io import ROOT, positive, save, verified

PAPER = "papers/Emmert_1992_FPA92_11.pdf"
PDF = "161d15636bfaaae81c03c9122f4db39662f914411ef1f68e651f0f7d20b7d0d5"
AXIAL = "b9796e68843c956eb2f59a920e7879aa3f7f3e9c7caf26e35d23c70ec2d970a7"
EVIDENCE = ("axis_mapping", "parallel_temperature", "collision_inputs",
            "shared_analyser_errors", "flow_correction", "mirror_ratio", "censoring")
FIGURE = "Inutake 1985 Fig. 3 via FPA-92-11 Fig. 2.12"
REVIEW = dict(figure=FIGURE, pdf_sha256=PDF, page=None, anchor=None,
              evidence={k: None for k in EVIDENCE}, stop_reason=None, points=[])
Z = 0.5  # Cohen collision parameter for a single ion species


def prepare(root=ROOT):
    """Render the figure neighbourhood only. Never overwrite a filled sheet."""
    data = verified(root/PAPER, PDF)
    try:
        import pymupdf
    except ModuleNotFoundError as exc:
        if exc.name != "pymupdf" or sys.prefix == sys.base_prefix:
            raise
        for path in site.getsitepackages([sys.base_prefix]):
            if (Path(path) / "pymupdf").is_dir():
                sys.path.append(path)
        import pymupdf
    folder = root/"logs/t269"
    folder.mkdir(parents=True, exist_ok=True)
    with pymupdf.open(stream=data, filetype="pdf") as doc:
        if doc.page_count != 66:
            raise ValueError("wrong reproduction")
        for page in (26, 27, 28):
            doc[page-1].get_pixmap(matrix=pymupdf.Matrix(3, 3),
                                    alpha=False).save(str(folder/f"page{page}.png"))
    sheet = folder/"review.json"
    if not sheet.exists():
        with sheet.open("x", encoding="utf-8") as f:
            json.dump(REVIEW, f, indent=2)
    print("Inspect the figure and record sources or a stop in", sheet)


def interval(value, label, *, censored=False):
    if not isinstance(value, list) or len(value) != 2:
        raise ValueError(label)
    lo, hi = value
    positive(lo, label)
    if hi is None and censored:
        return lo, None
    if positive(hi, label) < lo:
        raise ValueError(label)
    return lo, hi


def described(value):
    return isinstance(value, str) and bool(value.strip())


def curve(x, ratio, clock, model, axial):
    # Common gain, species factor and a single reference scale cancel.
    if model == "direct":
        return axial.pastukhov_time(clock, Z, ratio, x)
    return clock*axial.G(Z*ratio)*exp(x)


def point_bounds(point, model, axial):
    """Conservative rectangular projection of the reviewed joint envelope.

    x exp(x)/I and exp(x) increase on x>=2. G increases with R.
    The flow interval multiplies the predicted time. Shared gain is profiled
    only once across ALL points. Residual systematics go in the intervals.
    """
    xl, xh = interval(point["x"], "x")
    rl, rh = interval(point["R"], "R")
    tl, th = interval(point["collision_relative"], "collision time")
    fl, fh = interval(point["flow_factor"], "flow factor")
    lo, hi = interval(point["tau_ms"], "lifetime", censored=True)
    if not (2 <= xl <= xh <= 4 and 2.5 <= rl <= rh <= 7.5):
        raise ValueError("outside predeclared x or R window")
    pred_lo = positive(curve(xl, rl, tl, model, axial)*fl, "time")
    pred_hi = positive(curve(xh, rh, th, model, axial)*fh, "time")
    if pred_lo > pred_hi:
        raise ValueError("nonmonotone time")
    return dict(id=point["id"], prediction=[pred_lo, pred_hi],
                scale=[lo/pred_hi, None if hi is None else hi/pred_lo])


def fit(points, anchor, model, axial):
    rows = [point_bounds(p, model, axial) for p in points]
    ref, = [r for r in rows if r["id"] == anchor]
    # Exact intersection in the outer envelope. Never pick a separate
    # normalisation per point. Lower time limits constrain it on one side.
    low = max(r["scale"][0] for r in rows)
    high = min(r["scale"][1] for r in rows if r["scale"][1] is not None)
    for row in rows:
        low_pred, high_pred = row["prediction"]
        row["relative_to_anchor"] = ([1., 1.] if row is ref else
                                     [low_pred/ref["prediction"][1],
                                      high_pred/ref["prediction"][0]])
    return dict(points=rows, common_scale_interval_ms=[low, high],
                excluded=low > high)


def assess(review, root=ROOT):
    verified(root/PAPER, PDF)
    if set(review) != set(REVIEW) or review["figure"] != FIGURE or review["pdf_sha256"] != PDF:
        raise ValueError("wrong source or schema")
    if review["page"] not in (26, 27, 28):
        raise ValueError("record the inspected PDF page")
    report = dict(test="T-269", status="PRELIMINARY", review=review)
    if review["stop_reason"] is not None:
        if not described(review["stop_reason"]):
            raise ValueError("blank stop reason")
        return dict(report, verdict="INCONCLUSIVE", reason=review["stop_reason"])
    evidence = review["evidence"]
    if set(evidence) != set(EVIDENCE) or not all(described(evidence[k]) for k in EVIDENCE):
        raise ValueError("document evidence or give an explicit stop_reason")
    points = review["points"]
    if not isinstance(points, list):
        raise ValueError("expected a list of points")
    seen, resolved = set(), []
    for p in points:
        if set(p) != {"id", "x", "R", "collision_relative", "flow_factor", "tau_ms"}:
            raise ValueError("point schema")
        if not described(p["id"]) or p["id"] in seen:
            raise ValueError("missing or repeated point ID")
        seen.add(p["id"])
        xl, xh = interval(p["x"], "x")
        if not 2 <= xl <= xh <= 4:
            raise ValueError("unusable x interval")
        if interval(p["tau_ms"], "time", censored=True)[1] is not None:
            resolved.append((xh, xl, p["id"]))
    # Require three non-overlapping, uncensored x intervals, including the
    # lowest-x reference. Extra overlapping observations can still constrain a fit.
    selected = []
    for xh, xl, name in sorted(resolved):
        if not selected or xl > selected[-1][0]:
            selected.append((xh, name))
    if len(selected) < 3:
        return dict(report, verdict="INCONCLUSIVE", reason="fewer than three resolved x values")
    if review["anchor"] != selected[0][1]:
        raise ValueError("anchor must be first resolved point by increasing upper x")
    verified(root/"scripts/estimate_stage3a_axial_potential.py", AXIAL)
    import estimate_stage3a_axial_potential as axial
    verified(Path(axial.__file__), AXIAL)
    results = {m: fit(points, review["anchor"], m, axial) for m in ("direct", "exp")}
    excluded = tuple(results[m]["excluded"] for m in ("direct", "exp"))
    verdict = {(True, False): "Reopen direct law. Only exponential unexcluded.",
               (False, True): "Retain direct law. Only direct unexcluded.",
               (False, False): "INCONCLUSIVE: both shapes unexcluded",
               (True, True): "INCONCLUSIVE: both excluded, check applicability"}[excluded]
    xmin = min(p["x"][0] for p in points)
    xmax = max(p["x"][1] for p in points)
    return dict(report, verdict=verdict, axial_sha256=AXIAL, models=results,
                x_outer_span=[xmin, xmax], resolved_count=len(selected),
                max_shape_separation=(xmax/xmin)*axial.I_cohen(xmin)/axial.I_cohen(xmax),
                interpretation="Necessary interval consistency only. No absolute validation.")


def unique_keys(pairs):
    result = {}
    for k, v in pairs:
        if k in result:
            raise ValueError("duplicate JSON key")
        result[k] = v
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--prepare", action="store_true")
    group.add_argument("--review-sha256")
    args = parser.parse_args()
    if args.prepare:
        prepare()
    else:
        data = verified(ROOT/"logs/t269/review.json", args.review_sha256.lower())
        result = assess(json.loads(data.decode("utf-8-sig"), object_pairs_hook=unique_keys))
        result["review_sha256"] = args.review_sha256.lower()
        save(ROOT/"findings/t269_scan.json", result, __file__)
