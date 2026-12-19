"""T-209. One separate continuation from the pinned T-205 seed 1 checkpoint."""
import hashlib
import json
import platform
import shutil
import subprocess
import tempfile
import time
import zipfile
from dataclasses import replace
from functools import partial
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
STEP = 85869
END = 130500
PARENT = "d903ee9977a207201368d0d129a2ff1be6e5e9e8f84425cc5a91b06f8eb7ff21"
ARCHIVE = "1386f1fe77da60005fdd816cfb79734384db91e13fa0b7f54782d3ae67ce1d76"


def require(value, why):
    if not value:
        raise ValueError(why)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def assemble(folder, dest, paused):
    m = read(folder/"latest.json")
    require((m["tag"], m["step"], m["sha256"]) == ("t205_seed1", STEP, ARCHIVE), "checkpoint identity")
    with dest.open("xb") as out:
        for i, chunk in enumerate(m["chunks"]):
            if paused():
                raise InterruptedError("pause")
            name = f"part{i:05d}.bin"
            require(chunk["name"] == name, "chunk name")
            data = (folder/f"step{STEP:08d}"/name).read_bytes()
            require(len(data) == chunk["size"] and hashlib.sha256(data).hexdigest() == chunk["sha256"], "chunk")
            out.write(data)
    require(dest.stat().st_size == m["size"] and sha(dest) == ARCHIVE, "checkpoint digest")


def prepare(root, parent, record, cfg, sources, paused):
    out = root/"output"
    if out.exists():
        require((out/"state.json").exists(), "unverified output")
        return out  # driver independently checks the new header and both restart digests
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        temp = Path(tmp)
        pack = temp/"checkpoint.zip"
        assemble(parent/"checkpoints", pack, paused)
        target = temp/"branch"
        (target/"start").mkdir(parents=True)
        field = record["matched_start"]["arrays_sha256"]
        require(len(field) == 64 and all(a in "0123456789abcdef" for a in field), "field digest")
        initial = f"start/initial-{field}.npz"
        names = ["working.npz", "diagnostics.partial.npz", "state.json", initial]
        with zipfile.ZipFile(pack) as z:
            require(sorted(z.namelist()) == sorted(names), "members")
            for name in names:
                with z.open(name) as src, (target/name).open("xb") as dst:
                    shutil.copyfileobj(src, dst)
        state = read(target/"state.json")
        require(not state.get("complete") and state["matched_start"] == record["matched_start"], "parent start")
        require(state["header"] == read(parent/"output/state.json")["header"], "parent header")
        for k, expected in [(initial, field), ("working.npz", state["paused_sha256"]),
                            ("diagnostics.partial.npz", state["diagnostics_partial_sha256"])]:
            require(sha(target/k) == expected, k)
        with np.load(target/"working.npz", allow_pickle=False) as z:
            require(z["step"].item() == STEP, "step")
        with np.load(target/"diagnostics.partial.npz") as prefix, np.load(parent/"output/diagnostics.npz") as full:
            require(set(prefix.files) == set(full.files), "diagnostic keys")
            for key in prefix.files:
                require(np.array_equal(prefix[key], full[key][:STEP//87+1]), "prefix "+key)
        state["header"].update(n_end=END, config=cfg, sources=sources)
        (target/"state.json").write_text(json.dumps(state, allow_nan=False))
        if paused():
            raise InterruptedError("pause")
        target.rename(out)
    return out


def main():
    import t205_slope as slope
    flat = slope.flat
    driver = flat.driver
    pause = flat.PauseRequest()
    if pause.requested():
        return 3
    parent = ROOT.parent/"fusion_t205_seed1"
    ctrl = ROOT.parent/"fusion_t194_seed1"/"output"
    prior = parent/"output"
    require(sha(prior/"run.json") == PARENT, "parent record")
    record = read(prior/"run.json")
    ref = read(ROOT/"reference.json")
    base = slope.gradient_config(flat.B.BoxConfig(**ref["config"]))
    require(base.to_dict() == record["config"] and record["complete"] and base.rng_seed == 1, "parent config")
    for k in ("series", "diagnostics"):
        require(sha(prior/(k+".npz")) == record[k+"_sha256"], k)
    src = dict(record["sources"])
    for name, digest in src.items():
        path = ctrl/"run.json" if name == "control/run.json" else ROOT/name
        require(sha(path) == digest, "source "+name)
    src.update({"scripts/t209_extend.py": sha(Path(__file__)), "parent/run.json": PARENT,
                "parent/checkpoint.zip": ARCHIVE})
    hw = subprocess.check_output(["nvidia-smi","--query-gpu=name,driver_version",
                                  "--format=csv,noheader"], text=True,
                                 creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0)).strip()
    versions = dict(gpu=hw, python=platform.python_version(), numpy=np.__version__,
                    scipy=flat.scipy.__version__, warp=flat.wp.__version__)
    require(versions == read(prior/"platform.json")["versions"] and "40GB" in hw
            and flat.B.default_device().startswith("cuda"), "platform")
    cfg = replace(base, t_end=END*base.dt)
    try:
        out = prepare(ROOT, parent, record, cfg.to_dict(), src, pause.requested)
    except InterruptedError:
        return 3
    saver = flat.Periodic(ROOT, 1)
    saver.tag = "t209_seed1"
    class Extended(slope.Gradient):
        def __init__(self, extended, *args, **kwargs):
            require(extended.to_dict() == cfg.to_dict(), "extended config")
            super().__init__(base, *args, **kwargs)
            self.cfg = extended

    deps = dict(cfg=replace(cfg, n_ion=128*9216, n_ele=128*9216),
                run_box=saver.wrap(flat.B.run_box), pause=pause, lower_priority=flat.lower_priority,
                sources=src, config_check=record["config_check"],
                count_start=partial(Extended, reference=ref,
                    low=read(ctrl/"run.json")["matched_start"], low_dir=ctrl, checkpoints=saver))
    print("T-209 verified parent", PARENT, "step", STEP, "end", END, flush=True)
    started = time.monotonic()
    old = driver.N_END
    try:
        driver.N_END = END
        rc = driver.main(["--ions", "512", "--electrons", "512", "--seed", "1", "--out-dir", str(out)], deps=deps)
    finally:
        driver.N_END = old
    if not rc:
        driver.write_json(out/"platform.json", dict(test="T-209", elapsed=time.monotonic()-started,
                                                    versions=versions, sources=src))
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
