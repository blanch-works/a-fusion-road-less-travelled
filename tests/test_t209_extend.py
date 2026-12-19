"""Exercise isolated continuation without accessing any live checkpoint."""
import hashlib
import json
from pathlib import Path
import zipfile

import numpy as np
import pytest


@pytest.fixture
def branch(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path/"home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    import t209_extend as ext
    parent = tmp_path/"parent"
    root = tmp_path/"target"
    root.mkdir()
    cp = parent/"checkpoints"
    out = parent/"output"
    out.mkdir(parents=True)
    step = 174
    parts = cp/f"step{step:08d}"
    parts.mkdir(parents=True)
    np.savez(out/"diagnostics.npz", step=np.arange(4)*87, particle=np.arange(4))
    partial = tmp_path/"diagnostics.partial.npz"
    np.savez(partial, step=np.arange(3)*87, particle=np.arange(3))
    work = tmp_path/"working.npz"
    np.savez(work, step=step, hist=np.array(dict(t=[0,1,2]), dtype=object))
    init = b"start"
    ms = dict(arrays_sha256=hashlib.sha256(init).hexdigest(), passed=True)
    state = dict(header=dict(n_end=261, config=dict(old=True)), matched_start=ms,
                 paused_sha256=ext.sha(work), diagnostics_partial_sha256=ext.sha(partial))
    (out/"state.json").write_text(json.dumps(dict(state, complete=True)))
    archive = parts/"part00000.bin"
    with zipfile.ZipFile(archive,"w") as z:
        z.write(partial, partial.name)
        z.write(work, work.name)
        z.writestr("state.json", json.dumps(state))
        z.writestr("start/initial-"+ms["arrays_sha256"]+".npz", init)
    digest = ext.sha(archive)
    manifest = dict(step=step, tag="t205_seed1", size=archive.stat().st_size, sha256=digest)
    manifest["chunks"] = [dict(name=archive.name,size=manifest["size"],sha256=digest)]
    (cp/"latest.json").write_text(json.dumps(manifest))
    monkeypatch.setattr(ext,"ARCHIVE",digest)
    monkeypatch.setattr(ext,"STEP",step)
    return ext, root, parent, dict(matched_start=ms), archive


@pytest.mark.parametrize("case", ["ok","paused","chunk","prefix","start","stray"])
def test_prepare(branch, case):
    ext, root, parent, record, archive = branch
    if case == "chunk":
        archive.write_bytes(b"broken")
    if case == "prefix":
        np.savez(parent/"output/diagnostics.npz", step=np.arange(4)*87, particle=np.arange(4)+1)
    if case == "start":
        record["matched_start"]["passed"] = False
    if case == "stray":
        (root/"output").mkdir()
    before = ext.sha(archive)
    def run():
        return ext.prepare(root, parent, record, {"new":1}, {"a":"b"}, lambda: case=="paused")
    if case == "ok":
        out = run()
        assert ext.read(out/"state.json")["header"] == dict(n_end=130500, config={"new":1}, sources={"a":"b"})
        assert run() == out
    else:
        with pytest.raises(InterruptedError if case=="paused" else ValueError):
            run()
        assert not (root/"output/state.json").exists()
    assert ext.sha(archive) == before
    assert ext.read(parent/"output/state.json")["header"]["n_end"] == 261
