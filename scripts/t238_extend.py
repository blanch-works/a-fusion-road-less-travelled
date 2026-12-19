"""One coverage extension from the immutable local T-229 terminal snapshot."""
from dataclasses import replace
import json
from pathlib import Path
import sys
import tempfile

import numpy as np

import t229_checkpoint as snapshot
from t229_checkpoint import driver, split, backup

STEP, END = 130500, 161820
RUN = "b51f3f68eeba66b44662928c92b1fed5550fc50483913345087d6a1d22aa472f"
TERMINAL = "0d53b120e796cf27453a4a376a0b98859708a6ac9ae0c6b1126804506b0f296c"
SCORE = "483639cd1505829572b5867efa080b997e6f27df7fb87816927b426855d5f801"
OUT = split.ROOT/"logs/t238/seed2"
ARCHIVE = snapshot.ARCHIVE.parent/"t238_seed2"
ARGS = split.ARGS[:-1] + [str(OUT)]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def inputs(deps):
    parent = split.OUT
    score = split.ROOT/"findings/t229_seed2.json"
    for path, sha in [(score,SCORE), (parent/"run.json",RUN), (parent/"terminal.npz",TERMINAL)]:
        require(driver.sha(path) == sha, str(path))
    read = lambda p: json.loads(p.read_bytes())
    report = read(score)
    require(report["scheduling"]["branch"] == "continuation_review"
            and report["primary"]["development"]["split"]["index_peak"] == 1378, "coverage gate")
    meta, state, side = [read(parent/f"{name}.json") for name in ("run", "state", "terminal")]
    require(side["step"] == STEP and side["sha256"] == TERMINAL and side["run_sha256"] == RUN
            and side["wrapper_sha256"] == driver.sha(Path(snapshot.__file__)), "terminal provenance")
    require(meta["complete"] and state["complete"] and meta["sources"] == deps["sources"]
            and meta["matched_start"] == state["matched_start"] and meta["matched_start"]["passed"]
            and meta["n_steps"] == STEP and meta["test"] == "T-229", "parent")
    for name in ("series", "diagnostics"):
        require(driver.sha(parent/f"{name}.npz") == meta[name+"_sha256"], name)
    with np.load(parent/"terminal.npz", allow_pickle=False) as z:
        require(z["step"].item() == STEP, "step")
        for key, d in (("ions", 6), ("ele", 3)):
            data = z[key]
            require(data.shape == (d, 512*96**2) and np.isfinite(data).all(), key)
    # Load the history only after checking the locally generated archive against its pinned SHA.
    with np.load(parent/"terminal.npz", allow_pickle=True) as z, np.load(parent/"series.npz") as series:
        hist = z["hist"].item()
        for key in ("t", "W", "qe", "ge", "qi"):
            require(np.array_equal(hist[key], series[key]), "history "+key)
        for key in ("modes", "db_modes"):
            modes = z[key].item()
            require(set(modes) == set(map(tuple, meta["config"]["track_modes"]))
                    and all(len(a) == 1501 for a in modes.values()), key)
    driver.load_prefix(parent/"diagnostics.npz", STEP)
    deps["sources"].update({"scripts/t238_extend.py": driver.sha(Path(__file__)),
                            "scripts/t229_checkpoint.py": side["wrapper_sha256"],
                            "parent/run.json": RUN, "parent/terminal.npz": TERMINAL,
                            "findings/t229_seed2.json": SCORE})
    cfg = dict(meta["config"], t_end=END*meta["dt"])
    header = dict(version=driver.VERSION, combo=meta["combo"], config=cfg, n_end=END,
                  diag_every=87, sources=deps["sources"])
    # Charge only extension calls. All physical samples continue to use the original clock.
    return dict(header=header, matched_start=meta["matched_start"], devices=[], calls=0, wall_seconds=0.,
                paused_sha256=TERMINAL, diagnostics_partial_sha256=meta["diagnostics_sha256"])


def stage(seed):
    if OUT.exists():
        local = json.loads((OUT/"state.json").read_bytes())
        require(local["header"] == seed["header"] and local["matched_start"] == seed["matched_start"]
                and not local.get("complete") and local.get("paused_sha256")
                and local.get("diagnostics_partial_sha256"), "no verified continuation")
        step = driver.snapshot_step(OUT/"working.npz")
        require(STEP <= step < END and (step > STEP or local["paused_sha256"] == TERMINAL), "resume step")
        return
    OUT.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=OUT.parent) as tmp:
        target = Path(tmp)/"seed2"
        initial = seed["matched_start"]["arrays_sha256"]
        key = f"start/initial-{initial}.npz"
        backup(split.OUT/key, target/key, initial)
        backup(split.OUT/"terminal.npz", target/"working.npz", TERMINAL)
        backup(split.OUT/"diagnostics.npz", target/"diagnostics.partial.npz", seed["diagnostics_partial_sha256"])
        driver.write_json(target/"state.json", seed)
        target.rename(OUT)


def main(argv):
    check = argv == ["--check"]
    require(check or not argv or argv == ARGS, "fixed continuation only")
    original = split.N, driver.N_END, driver.TEST, driver.__file__
    try:
        split.N = END
        deps = split.dependencies()
        if deps["pause"].requested():
            return 3
        seed = inputs(deps)
        cfg = replace(deps["cfg"], n_ion=512*96**2, n_ele=512*96**2, t_end=END*deps["cfg"].dt)
        require(json.loads(json.dumps(cfg.to_dict())) == seed["header"]["config"], "changed config")
        print("T-238 parent verified", STEP, END, TERMINAL, flush=True)
        if check:
            return 0
        stage(seed)
        require((OUT/"working.npz").is_file(), "no restart")
        driver.N_END, driver.TEST, driver.__file__ = END, "T-238", __file__
        code = driver.main(ARGS, deps=deps)
        if code == 0:
            initial = seed["matched_start"]["arrays_sha256"]
            for key in ("series.npz","diagnostics.npz","run.json","state.json",f"start/initial-{initial}.npz"):
                backup(OUT/key, ARCHIVE/key, driver.sha(OUT/key))
            print("T-238 D mirror verified", flush=True)
        return code
    finally:
        split.N, driver.N_END, driver.TEST, driver.__file__ = original


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
