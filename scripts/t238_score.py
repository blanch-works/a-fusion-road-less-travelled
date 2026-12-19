"""T-238 one-shot coverage decision. Preserve the T-229 forecasts and original peak."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import t229_score as prev

ROOT = Path(__file__).resolve().parents[1]
PARENT = ROOT/"logs/t229/seed2"
OUT = ROOT/"logs/t238/seed2"
MIRROR = Path("<mirror>/Checkpoints/2026-12-13/t238_seed2")
STEPS = np.arange(1861)*87
LOCK = 1378


def require(ok, what):
    if not ok:
        raise ValueError(what)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def parent():
    saved = ROOT/"findings/t229_seed2.json"
    require(sha(saved) == "483639cd1505829572b5867efa080b997e6f27df7fb87816927b426855d5f801", "score")
    ctl = prev.load_controls(ROOT)
    split = prev.load_split(ROOT, ctl)
    report = read(saved)
    require(not prev.t198.agree(prev.compare_runs(split, ctl), report), "T-229 re-score")
    require(report["scheduling"]["branch"] == "continuation_review" and
            report["primary"]["development"]["split"]["index_peak"] == LOCK, "wrong parent")
    side = read(PARENT/"terminal.json")
    require(side["step"] == 130500 and side["sha256"] == sha(PARENT/"terminal.npz")
            == "0d53b120e796cf27453a4a376a0b98859708a6ac9ae0c6b1126804506b0f296c", "terminal")
    require(side["run_sha256"] == sha(PARENT/"run.json")
            == "b51f3f68eeba66b44662928c92b1fed5550fc50483913345087d6a1d22aa472f", "run")
    require(side["wrapper_sha256"] == sha(ROOT/"scripts/t229_checkpoint.py"), "wrapper")
    return ctl, report, read(PARENT/"run.json")


def same_prefix(old, new):
    with np.load(old, allow_pickle=False) as a, np.load(new, allow_pickle=False) as b:
        require(set(a.files) == set(b.files), "array keys")
        for key in a.files:
            x, y = a[key], b[key]
            z = y if key == "ky" else y[:len(x)]
            require(x.shape == z.shape and x.dtype == z.dtype and x.tobytes() == z.tobytes(),
                    f"{key} changed inside parent")


def metadata(base, m):
    expected = dict(base)
    end = m["dt"]*int(STEPS[-1])
    expected.update(test="T-238", n_steps=int(STEPS[-1]), n_samples=len(STEPS),
                    config=dict(base["config"], t_end=end),
                    config_changes=dict(base["config_changes"], t_end=end),
                    diagnostics_shapes={k:[len(STEPS), *v[1:]] for k,v in base["diagnostics_shapes"].items()},
                    sources={**base["sources"], **{k:sha(ROOT/k) for k in
                             ("scripts/t238_extend.py","scripts/t229_checkpoint.py","findings/t229_seed2.json")},
                             "parent/run.json":sha(PARENT/"run.json"),
                             "parent/terminal.npz":sha(PARENT/"terminal.npz")})
    for key in ("devices","calls","wall_seconds","series_sha256","diagnostics_sha256","paths"):
        expected[key] = m[key]
    require(expected == m and set(m["paths"]) == set(base["paths"]), "metadata or provenance")
    require(m["calls"] >= 1 and m["devices"] == ["cuda:0"]*m["calls"] and
            np.isfinite(m["wall_seconds"]) and m["wall_seconds"] > 0, "device or cost")
    state = read(OUT/"state.json")
    prev.check_state(state, m["matched_start"])
    for key in ("devices", "calls", "wall_seconds"):
        require(m[key] == state[key], "state "+key)
    for key in ("config","sources"):
        require(state["header"][key] == m[key], "header "+key)
    start = m["matched_start"]["arrays_sha256"]
    initial = f"start/initial-{start}.npz"
    require(sha(OUT/initial) == start, "start archive")
    for key in ("series.npz","diagnostics.npz","run.json","state.json",initial):
        require(sha(OUT/key) == sha(MIRROR/key), "mirror "+key)
    for key in ("series.npz", "diagnostics.npz"):
        same_prefix(PARENT/key, OUT/key)


def gated(arms, devs, peak):
    if peak != LOCK:
        # Report the locked-window means even if a higher peak disqualifies them.
        devs = {**devs, "split": dict(devs["split"], passed=False, reason="higher peak in extension")}
    return prev.forecasts(arms, devs)


def score(ctl, report, base):
    meta = read(OUT/"run.json")
    metadata(base, meta)
    raw = prev.sc.load_series(OUT/"series.npz", meta["series_sha256"], meta["series_keys"])
    g = prev.t209.check_series(raw, meta["dt"], "split", steps=STEPS)
    diag = prev.t209.load_diagnostics(OUT/"diagnostics.npz", meta, "split", steps=STEPS)
    split = dict(g=g, diag=diag, steps=STEPS)
    runs = dict(split=split, W=ctl["W"], J=ctl["J"])
    devs = {k: prev.t205.global_development(r["g"], r["steps"]) for k, r in runs.items()}
    global_peak = devs["split"]
    devs["split"] = prev.t209.development_at(g, STEPS, LOCK)
    sm, windows, indices = {}, {}, {}
    for k, r in runs.items():
        if not devs[k]["covered"]:
            continue
        a = {name:r["g"][name] for name in prev.comp.KEYS}
        win = devs[k]["window"]
        idx = indices[k] = prev.comp.post_index(a["t"], win, k)
        ref = prev.sc.post_stats(a, *win)
        require(ref is not None, "window")
        sm[k] = prev.t205.arm_means(a, idx, k, .2, prev.comp.block_avg, ref)
        windows[k] = dict(samples=[int(idx[0]),int(idx[-1])], n_samples_used=len(idx),
                          S_particle_blocks=prev.blocks(r,idx,"particle"), S_anchor_blocks=prev.blocks(r,idx,"anchor"))
    table = prev.clock_table(runs, sm, indices)
    fc = gated(table["arms"], devs, global_peak["index_peak"])
    primary = dict(development=devs, windows=windows, **table, forecasts=fc)
    for k in ("W","J"):
        require(not prev.t198.agree(primary["arms"][k],report["primary"]["arms"][k]), "control "+k)
    return prev.sc.t172.finite(dict(test="T-238", parent="T-229", seed=2, primary=primary,
        peak_lock=LOCK, full_record_peak=global_peak, fixed=report["fixed"],
        fixed_basis="Exact T-229 prefix. Descriptive only.", signs=prev.signs(primary),
        sources=meta["sources"], run_sha256=sha(OUT/"run.json"), mirror_verified=True,
        extension_wall_seconds=meta["wall_seconds"], series_sha256=meta["series_sha256"],
        diagnostics_sha256=meta["diagnostics_sha256"], band_checks=prev.t191.check_bands(g, diag, "split"),
        decision="Stop. No further coverage, seed or magnetic runs pending stability review."))


if __name__ == "__main__":
    require(sys.argv[1:] in ([], ["--preflight"]), "invalid flags")
    inputs = parent()
    if sys.argv[1:]:
        print("T-238 parent and controls passed")
    else:
        output = score(*inputs)
        dest = ROOT/"findings/t238_seed2.json"
        tmp = dest.with_suffix(".tmp")
        tmp.write_text(json.dumps(output, indent=1, allow_nan=False)+"\n", encoding="utf8")
        tmp.replace(dest)
        print(output["primary"]["forecasts"])
