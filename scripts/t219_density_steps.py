"""T-219. Post-hoc density and electron gradient contrasts on the same A100, per draw.

Run through scripts/launch.py on the CPU slot. Read the three raw histories per
draw independently of the archived scorers, then require agreement with both.
"""
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import t210_score as parent
from opentrap.runctl import PauseRequest

ROOT = Path(__file__).resolve().parents[1]


def split(high, flat, mixed):
    """Path at equal temperature first, then at equal density gradient."""
    if not all(math.isfinite(x) and x > 0 for x in (high, flat, mixed)):
        raise ValueError("expected positive finite fluxes")
    a, b, total = flat/high, mixed/flat, mixed/high
    if not (math.isclose(a*b, total, rel_tol=1e-12) and
            math.isclose((flat-high)+(mixed-flat), mixed-high, abs_tol=1e-15, rel_tol=1e-12)):
        raise ValueError("path does not close")
    return dict(high=high, flat=flat, mixed=mixed, flat_over_high=a, mixed_over_flat=b,
                mixed_over_high=total, flat_minus_high=flat-high, mixed_minus_flat=mixed-flat,
                mixed_minus_high=mixed-high, density_log_slope=math.log(a)/math.log(.8))


def windows(t, w):
    peak = int(np.argmax(w))
    if not peak or math.log(w[peak]/min(w[:peak])) < 6 or t[peak]+130 > t[-1]:
        raise ValueError("growth or coverage")
    ix = [i for i, x in enumerate(t) if t[peak]+30 <= x <= t[peak]+130]
    if len(ix) < 16:
        raise ValueError("short window")
    return peak, dict(age=ix[:len(ix)//8*8], fixed=range(488, 768))


def require_close(x, y):
    if not math.isclose(x, y, rel_tol=1e-11, abs_tol=1e-16):
        raise ValueError(f"history vs score: {x} differs from {y}")


def read_arm(root, seed, test, references):
    folder = root/"logs"/f"t{test}"/f"seed{seed}"
    z = {}
    for name in ("series", "diagnostics"):
        path = folder/(name+".npz")
        with path.open("rb") as f:
            digest = hashlib.file_digest(f, "sha256").hexdigest()
            if any(digest != saved["runs"][lab][name+"_sha256"] for saved, lab in references):
                raise ValueError(f"T-{test} {name} hash")
            f.seek(0)
            with np.load(f, allow_pickle=False) as arrays:
                np.testing.assert_array_equal(arrays["step"], np.arange(1001)*87)
                keys = ("t", "W", "qe", "ge") if name == "series" else ("particle", "anchor")
                z.update({k: arrays[k] for k in keys})
    peak, spans = windows(z["t"], z["W"])
    report = {"peak": peak}
    for clock, ix in spans.items():
        means = {k: math.fsum(z[k][i] for i in ix)/len(ix) for k in ("qe", "ge", "particle", "anchor")}
        for saved, lab in references:
            key = ({"age": "secondary", "fixed": "primary"} if saved["test"] == "T-198"
                   else {"age": "primary", "fixed": "fixed"})[clock]
            table = saved[key]
            if clock == "age":
                require_close(table["development"][lab]["t_peak"], z["t"][peak])
                if table["windows"][lab]["n_samples_used"] != len(ix):
                    raise ValueError("window length")
            for k in ("qe", "ge"):
                require_close(means[k], table["comparison"][k]["total"][lab])
            for k in ("particle", "anchor"):
                require_close(means[k], table["diagnostics"][lab][k]["mean"])
        report[clock] = dict(means, S=means["qe"]+means["particle"],
                             S_anchor=means["qe"]+means["anchor"], span=[ix[0], ix[-1]])
    return report


def score(root, seed):
    # The T-210 chain revalidates the T-198, T-194 and earlier controls.
    fresh = json.loads(json.dumps(parent.score(root, seed), allow_nan=False))
    raw = (root/"findings"/f"t210_seed{seed}.json").read_bytes()
    if parent.t198.agree(fresh, json.loads(raw)):
        raise ValueError("saved T-210 differs from reanalysis")
    info = fresh["inputs"]["t198_saved_score"]
    data = (root/"findings"/f"t198_seed{seed}.json").read_bytes()
    if hashlib.sha256(data).hexdigest() != info["sha256"]:
        raise ValueError("T-198 hash")
    saved = json.loads(data)
    arms = dict(high=read_arm(root, seed, 210, [(fresh, "H")]),
                flat=read_arm(root, seed, 194, [(saved, "H")]),
                mixed=read_arm(root, seed, 198, [(saved, "W"), (fresh, "W")]))
    out = dict(seed=seed, arms=arms, t210_sha256=hashlib.sha256(raw).hexdigest(), t198_sha256=info["sha256"])
    for clock in ("age", "fixed"):
        out[clock] = {q: split(**{lab: r[clock][q] for lab, r in arms.items()})
                      for q in ("S", "S_anchor", "qe", "ge", "particle")}
    return out


if __name__ == "__main__":
    result = dict(test="T-219", status="PRELIMINARY", draws={},
                  design="Post hoc. High d=0.25 flat to d=0.20 flat, then eta_e=0.5 at d=0.20. "
                         "The intermediary has lower pressure slope. The two-point log slope is descriptive.")
    for seed in (1, 2):
        if PauseRequest().requested():
            raise SystemExit(3)
        row = score(ROOT, seed)
        result["draws"][str(seed)] = row
        print(seed, row["age"]["S"], row["fixed"]["S"], flush=True)
    path = ROOT/"findings/t219_density_steps.json"
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(result, allow_nan=False, indent=2)+"\n", encoding="utf-8")
    tmp.replace(path)
