"""Periodic T-191-compatible restart points for the T-194 A100 adapter.

All samples are observed after the existing fetch. No extra solve or step.
The off-VM reader sees each generation only after the entire zip is available.
"""
from pathlib import Path
import hashlib
import json
import tempfile
import time
import zipfile

import numpy as np

import t191_counts as driver

CHUNK = 8 * 1024**2


def publish(folder, step, tag, files):
    folder.mkdir(exist_ok=True, parents=True)
    target = folder / f"step{step:08d}"
    with tempfile.TemporaryDirectory(dir=folder) as tmp:
        tmp = Path(tmp)
        archive = tmp/"archive.zip"
        with zipfile.ZipFile(archive, "w", allowZip64=True) as z:
            for name, path in files.items():
                z.write(path, name)
        parts = tmp/"parts"
        parts.mkdir()
        chunks = []
        digest = hashlib.sha256()
        with archive.open("rb") as stream:
            while data := stream.read(CHUNK):
                name = f"part{len(chunks):05d}.bin"
                (parts/name).write_bytes(data)
                chunks.append(dict(name=name, size=len(data), sha256=hashlib.sha256(data).hexdigest()))
                digest.update(data)
        manifest = dict(version=1, step=step, tag=tag, sha256=digest.hexdigest(),
                        size=archive.stat().st_size, chunks=chunks)
        parts.rename(target)
        driver.write_json(folder/"latest.json", manifest)
        print("T-195 checkpoint ready", tag, step, manifest["size"], manifest["sha256"], flush=True)


class Periodic:
    def __init__(self, root, seed, interval=600):
        self.root = Path(root)
        self.out = self.root/"output"
        self.tag = f"t194_seed{seed}"
        self.interval = interval
        self.started = time.monotonic()
        self.due = self.started + interval
        self.last = 0

    def attach(self, box, diagnostics):
        self.box = box
        self.diagnostics = diagnostics
        cfg = box.cfg
        self.modes = {tuple(k): [] for k in cfg.track_modes}
        self.db_modes = {tuple(k): [] for k in cfg.track_modes}
        self.prefix = {}
        self.state = json.loads((self.out/"state.json").read_text())
        if self.state.get("paused_sha256"):
            # The count driver checks the state and both digests before calling verify.
            source = self.out/"working.npz"
            if driver.sha(source) != self.state["paused_sha256"]:
                raise ValueError("bad prefix")
            with np.load(source, allow_pickle=True) as z:
                self.last = int(z["step"])
                self.modes = z["modes"].item()
                self.db_modes = z["db_modes"].item()
            self.prefix = driver.load_prefix(self.out/"diagnostics.partial.npz", self.last)
        fetch, fetch_db = box.fetch, box.fetch_db

        def collect(n):
            result = fetch(n)
            for (mx, my), track in self.modes.items():
                track.extend(map(complex, result[1][:n, my % cfg.ny, mx]))
            return result

        def collect_db(n):
            result = fetch_db(n)
            for (mx, my), track in self.db_modes.items():
                track.extend(map(complex, result[:n, my % cfg.ny, mx]))
            return result

        box.fetch, box.fetch_db = collect, collect_db

    def save(self, info):
        step = int(info["step"])
        cfg = self.box.cfg
        if step <= self.last or step >= cfg.n_steps or time.monotonic() < self.due:
            return
        if step % cfg.diag_every:
            raise ValueError("off-grid checkpoint")
        steps = np.arange(0, step+1, cfg.diag_every, dtype=np.int64)
        hist = info["hist"]
        if (not np.array_equal(hist["t"], steps*cfg.dt)
                or any(len(x) != len(steps) for rows in (hist, self.modes, self.db_modes) for x in rows.values())):
            raise ValueError("mismatched history at checkpoint")
        d = self.diagnostics()
        if self.prefix:
            d = {k: np.concatenate((self.prefix[k], a)) for k, a in d.items()}
        driver.check_diagnostics(d, len(steps), "checkpoint", like=self.prefix or None)
        state = json.loads((self.out/"state.json").read_text())
        record = state["matched_start"]
        if not record["passed"]:
            raise ValueError("initial check missing")
        initial = "start/initial-" + record["arrays_sha256"] + ".npz"
        if driver.sha(self.out/initial) != record["arrays_sha256"]:
            raise ValueError("initial fields altered")
        with tempfile.TemporaryDirectory(dir=self.root) as tmp:
            tmp = Path(tmp)
            work, part = tmp/"working.npz", tmp/"diagnostics.partial.npz"
            np.savez(work, **self.box.state(), step=step, hist=np.array(hist, dtype=object),
                     modes=np.array(self.modes, dtype=object), db_modes=np.array(self.db_modes, dtype=object))
            np.savez(part, step=steps, **d)
            state.update(paused_sha256=driver.sha(work), diagnostics_partial_sha256=driver.sha(part))
            state["calls"] += 1
            state["devices"].append(str(self.box.dev))
            state["wall_seconds"] += time.monotonic() - self.started
            driver.write_json(tmp/"state.json", state)
            publish(self.root/"checkpoints", step, self.tag, {
                "working.npz": work, "diagnostics.partial.npz": part, "state.json": tmp/"state.json",
                initial: self.out/initial})
        self.last = step
        self.due = time.monotonic() + self.interval

    def wrap(self, run_box):
        def run(cfg, *, progress, **kwargs):
            def observe(info):
                response = progress(info)
                if not response:
                    self.save(info)
                return response
            return run_box(cfg, progress=observe, **kwargs)
        return run
