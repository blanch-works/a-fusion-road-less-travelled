"""T-200 score: dense ion energy balance on the draw-1 gradient pair (notes/marker_qualification.md, T-200, frozen).

Reads only the four saved replay arms logs/t200/<tag>_r<r>/{state.json, series.npz}, their parent runs
logs/<t194|t198>/seed1/{run.json, series.npz, diagnostics.npz} and findings/t190_donors.json. Never opens a
checkpoint zip: the archive digest recorded in each header must agree across r for each tag (and differ between tags).

Checks (any failure raises, nothing written).
  state.json keys {header, series, first_error, max_abs_drift}; series SHA-256 as recorded. Header exactly
  {tag, refinement, archive, donor, config, driver, loader, run}; driver, loader and parent run.json hashes equal the
  current files; donor equals the passed T-190 seed1|m512 electron hash in all four arms. Parent series and
  diagnostics hashes equal run.json. Header config equals the parent config except dt_lh = 0.2/r, diag_every = 1 and
  t_end = n dt/r. Gradient replay starts 174 original steps earlier and ends at the same physical time.
  series.npz keys exactly SERIES + MOMENTS, n+1 finite samples, t = arange(n+1) * (run dt / r) exactly.
  First sample of every flux and ion term against its parent (abs error <= 1e-12 + 1e-5 max(|ref|, 1e-4)); drift on
  the original grid (stride 87 r) recomputed and equal to the saved values.

Scores on common absolute steps 56637..58377 inclusive (both arms, both r), trapezoids throughout.
  Balance (t187_ion_flux.balance) dense (stride 1) and sparse (stride 87 r) on every arm.
  dense_balance_lt_1pct[tag_r]: dense error < 0.01, four forecasts.
  sparse_balance_gt_5pct_fine[tag]: r = 2 sparse error > 0.05, two forecasts.
  particle_response_negative[r]: dense mean particle(gradient) - particle(flat) < 0, two forecasts.
  All component means and gradient-minus-flat responses (fluxes, electron energy qe, anchor guiding-centre moment),
  signed residual rates residual/T, and sum |dense residual rate| over both arms against |particle response|.
  Interpretation deferred if the response sign differs between r, any dense gate fails, or the summed residual
  rates reach |particle response| at either r. A pass supports only this diagnostic on this interval.

Output findings/t200_score.json, atomic. No arguments:
    pythonw scripts/launch.py --slot cpu --name "T-200 score" --expect-seconds 120 -- scripts/t200_score.py
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import trapezoid

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import t187_ion_flux as t187  # noqa: E402

DE = 87
FIRST, LAST = 56637, 58377
STEPS = {"t194_seed1": 56637, "t198_seed1": 56463}
FLAT, GRAD = "t194_seed1", "t198_seed1"
ETA_E = {FLAT: 0.0, GRAD: 0.5}
RS = (1, 2)
FLUX = ("gi", "ge", "qi", "qe", "geb", "qeb")
MOMENTS = ("particle", "anchor", "storage", "work", "source")
SERIES = ("t", "W", "gi", "ge", "qi", "qe", "w2i", "w2e", "phi", "geb", "qeb")
HEADER = {"tag", "refinement", "archive", "donor", "config", "driver", "loader", "run"}
CHANGED = {"dt_lh", "diag_every", "t_end"}


def need(ok, what):
    if not ok:
        raise ValueError(what)


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read(path):
    return json.loads(Path(path).read_bytes())


def npz(path):
    with np.load(path, allow_pickle=False) as z:
        return {k: z[k] for k in z.files}


def first_ok(err, ref0):
    return err <= 1e-12 + 1e-5 * max(1e-4, abs(ref0))


def parent(root, tag):
    path = root / "logs" / tag[:4] / "seed1"
    run = read(path / "run.json")
    need(sha(path / "series.npz") == run["series_sha256"], f"{tag} parent series hash")
    need(sha(path / "diagnostics.npz") == run["diagnostics_sha256"], f"{tag} parent diagnostics hash")
    s, d = npz(path / "series.npz"), npz(path / "diagnostics.npz")
    a, b = STEPS[tag] // DE, LAST // DE + 1
    ref = {k: np.asarray(s[k][a:b], dtype=float) for k in FLUX}
    ref.update({k: np.asarray(d[k][a:b], dtype=float) for k in MOMENTS})
    need(all(v.shape == (b - a,) and np.isfinite(v).all() for v in ref.values()), f"{tag} parent window")
    return run, sha(path / "run.json"), ref


def load_arm(root, tag, r, run, run_sha, ref, donor):
    name = f"{tag}_r{r}"
    path = root / "logs" / "t200" / name
    state = read(path / "state.json")
    need(isinstance(state, dict) and set(state) == {"header", "series", "first_error", "max_abs_drift"},
         f"{name} incomplete state")
    h = state["header"]
    need(set(h) == HEADER and h["tag"] == tag and h["refinement"] == r, f"{name} header")
    need(sha(path / "series.npz") == state["series"], f"{name} series hash")
    need(h["driver"] == sha(root / "scripts" / "t200_replay.py"), f"{name} driver hash")
    need(h["loader"] == sha(root / "scripts" / "t200_inputs.py"), f"{name} loader hash")
    need(h["run"] == run_sha, f"{name} parent run hash")
    need(h["donor"] == donor, f"{name} donor hash")
    need(isinstance(h["archive"], str) and len(h["archive"]) == 64, f"{name} archive digest")
    n = (LAST - STEPS[tag]) * r
    dt = run["dt"] / r
    c, base = h["config"], run["config"]
    need(set(c) == set(base) and {k: c[k] for k in c if k not in CHANGED} == {k: base[k] for k in base
         if k not in CHANGED}, f"{name} config differs from parent")
    need(c["eta_e"] == ETA_E[tag] and c["diag_every"] == 1 and math.isclose(c["dt_lh"], .2 / r, rel_tol=1e-15)
         and math.isclose(c["t_end"], n * dt, rel_tol=1e-12), f"{name} clock config")
    data = npz(path / "series.npz")
    need(set(data) == set(SERIES) | set(MOMENTS), f"{name} series keys")
    for k, v in data.items():
        need(v.shape == (n + 1,) and np.isfinite(v).all(), f"{name} series {k}")
    need(np.array_equal(data["t"], np.arange(n + 1) * dt), f"{name} steps")
    err = {k: float(abs(data[k][0] - v[0])) for k, v in ref.items()}
    need(all(first_ok(e, ref[k][0]) for k, e in err.items()), f"{name} first sample {err}")
    drift = {k: float(np.max(abs(data[k][::DE * r] - v))) for k, v in ref.items()}
    for key, mine in (("first_error", err), ("max_abs_drift", drift)):
        saved = state[key]
        need(set(saved) == set(mine) and all(math.isclose(saved[k], mine[k], rel_tol=1e-12, abs_tol=0)
                                             for k in mine), f"{name} saved {key}")
    return h, data, dt, err, drift


def window(data, tag, r, stride):
    off = (FIRST - STEPS[tag]) * r
    sl = slice(off, off + (LAST - FIRST) * r + 1, stride)
    return {k: np.asarray(v[sl], dtype=float) for k, v in data.items() if k != "t"}


def bal(w, dt):
    rows = [{k: float(w[k][i]) for k in t187.FIELDS} for i in range(len(w["particle"]))]
    b = t187.balance(rows, dt)
    span = dt * (len(rows) - 1)
    return dict(b, samples=len(rows), dt=dt, span=span, residual_rate=b["residual"] / span)


def means(w, dt):
    return {k: float(trapezoid(v, dx=dt) / (dt * (len(v) - 1))) for k, v in sorted(w.items())}


def score(root=ROOT):
    root = Path(root)
    donors = read(root / "findings" / "t190_donors.json")["settings"]["seed1|m512"]
    need(donors["passed"] is True, "T-190 donor did not pass")
    donor = donors["electrons_sha256"]
    parents = {tag: parent(root, tag) for tag in STEPS}
    need(parents[GRAD][0]["config"] == dict(parents[FLAT][0]["config"], eta_e=0.5), "parent configs")
    arms, out = {}, {}
    for r in RS:
        for tag in STEPS:
            arms[tag, r] = load_arm(root, tag, r, *parents[tag], donor)
        # load_arm checked each duration separately. Compare the common absolute endpoint.
        flat, grad = (arms[tag, r][0]["config"] for tag in (FLAT, GRAD))
        need(grad == dict(flat, eta_e=0.5, t_end=grad["t_end"]), f"r{r} arm configs")
        need(math.isclose(grad["t_end"] - flat["t_end"], (STEPS[FLAT] - STEPS[GRAD]) *
                          parents[FLAT][0]["dt"], rel_tol=1e-12), f"r{r} absolute endpoint")
    for tag in STEPS:
        need(arms[tag, 1][0]["archive"] == arms[tag, 2][0]["archive"], f"{tag} archive differs across r")
    need(arms[FLAT, 1][0]["archive"] != arms[GRAD, 1][0]["archive"], "both tags share one archive")

    for (tag, r), (h, data, dt, err, drift) in arms.items():
        dense, sparse = window(data, tag, r, 1), window(data, tag, r, DE * r)
        need(len(dense["particle"]) == (LAST - FIRST) * r + 1 and len(sparse["particle"]) == (LAST - FIRST) // DE + 1,
             "window length")
        out[f"{tag}_r{r}"] = dict(
            archive=h["archive"], series=sha(root / "logs" / "t200" / f"{tag}_r{r}" / "series.npz"),
            first_error=err, max_abs_drift=drift,
            dense=dict(balance=bal(dense, dt), means=means(dense, dt)),
            sparse=dict(balance=bal(sparse, DE * r * dt), means=means(sparse, DE * r * dt)))

    resp, forecasts, flags = {}, {}, []
    for tag, r in arms:
        e = out[f"{tag}_r{r}"]["dense"]["balance"]["error"]
        forecasts[f"dense_balance_lt_1pct_{tag}_r{r}"] = dict(value=e, threshold=0.01, hit=bool(e < 0.01))
    for tag in STEPS:
        e = out[f"{tag}_r2"]["sparse"]["balance"]["error"]
        forecasts[f"sparse_balance_gt_5pct_fine_{tag}"] = dict(value=e, threshold=0.05, hit=bool(e > 0.05))
    for r in RS:
        g, f = out[f"{GRAD}_r{r}"], out[f"{FLAT}_r{r}"]
        d = {k: g["dense"]["means"][k] - f["dense"]["means"][k] for k in g["dense"]["means"]}
        sp = {k: g["sparse"]["means"][k] - f["sparse"]["means"][k] for k in g["sparse"]["means"]}
        rates = {tag: out[f"{tag}_r{r}"]["dense"]["balance"]["residual_rate"] for tag in STEPS}
        summed = sum(abs(v) for v in rates.values())
        resp[f"r{r}"] = dict(dense=d, sparse=sp, electron_energy_qe=d["qe"], ion_guiding_centre_anchor=d["anchor"],
                             dense_residual_rates=rates, summed_abs_residual_rate=summed,
                             abs_particle_response=abs(d["particle"]),
                             residual_to_response=summed / abs(d["particle"]) if d["particle"] else None)
        forecasts[f"particle_response_negative_r{r}"] = dict(value=d["particle"], threshold=0.0,
                                                             hit=bool(d["particle"] < 0))
        if summed >= abs(d["particle"]):
            flags.append(f"summed dense residual rates reach the particle response at r={r}")
    if np.sign(resp["r1"]["dense"]["particle"]) != np.sign(resp["r2"]["dense"]["particle"]):
        flags.append("particle response sign changes between timesteps")
    if not all(v["hit"] for k, v in forecasts.items() if k.startswith("dense_balance")):
        flags.append("dense balance gate failed")
    return dict(test="T-200", status="PRELIMINARY", window=dict(first=FIRST, last=LAST, refinements=list(RS)),
                donor=donor, arms=out, responses=resp, forecasts=forecasts,
                interpretable=not flags, deferral_reasons=flags,
                scope="Short segment of one known pair; supports only this diagnostic on this interval.")


def main(root=ROOT):
    root = Path(root)
    result = score(root)
    path = root / "findings" / "t200_score.json"
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(result, indent=1, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(path)
    print("T-200 scored:", {k: v["hit"] for k, v in result["forecasts"].items()},
          "interpretable" if result["interpretable"] else result["deferral_reasons"], flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
