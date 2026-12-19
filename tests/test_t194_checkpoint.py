"""T-195. Actual CPU box, with an uninterrupted reference and two restarts."""
import hashlib
import json
from pathlib import Path
import zipfile
import numpy as np
import pytest


def test_real_box_resume(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path/"home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    from opentrap import lhd_box2d as B
    import t194_checkpoint as cp
    from t191_diag import Recorder
    c = B.BoxConfig(d=.2, lx=.5, ly=.5, nx=16, ny=16, n_ion=1024, n_ele=512,
                    tau=1., beta=.3, sigma=.645, em=True, ion_grad_b=True, grid_fp32=True,
                    t_end=348*.2/np.sqrt(B.MASS_RATIO_D), dt_lh=.2, diag_every=87,
                    track_modes=((0,2),(1,-2)), seed_noise=.002)
    monkeypatch.setattr(cp,"CHUNK",16384)
    def run(root, monitor):
        out = root/"output"
        saver = cp.Periodic(root, 1, interval=0)
        def attach(box):
            rec = Recorder(box)
            if monitor:
                saver.attach(box, rec.diagnostics)
            holders.append(rec)
        holders = []
        go = saver.wrap(B.run_box) if monitor else B.run_box
        result = go(c, device="cpu", check_initial=attach, progress=lambda info: None,
                    progress_every_s=0, host_wait="spin", snapshot=out/"working.npz")
        assert result.complete
        return result, holders[0].diagnostics(), saver
    plain, diag, _ = run(tmp_path/"plain", False)
    root = tmp_path/"trial"
    out = root/"output"
    (out/"start").mkdir(parents=True)
    raw = b"synthetic initial fields"
    h = hashlib.sha256(raw).hexdigest()
    (out/f"start/initial-{h}.npz").write_bytes(raw)
    cp.driver.write_json(out/"state.json", dict(calls=0, devices=[], wall_seconds=0.,
                                                matched_start=dict(passed=True, arrays_sha256=h)))
    for attempt in range(3):
        result, rows, saver = run(root, True)
        for key in ("t","field_energy","phi_rms","q_i","q_e","gamma_i","gamma_e","w2_i","w2_e",
                    "ky_spectrum","k_spectrum","dn_rms","wmean_i","wmean_e"):
            np.testing.assert_array_equal(getattr(result,key),getattr(plain,key))
        for k in plain.modes:
            np.testing.assert_array_equal(result.modes[k],plain.modes[k])
            np.testing.assert_array_equal(saver.db_modes[k], db_ref[k] if attempt else saver.db_modes[k])
        if not attempt:
            db_ref = saver.db_modes
        for k,v in rows.items():
            full = np.concatenate([saver.prefix[k],v]) if attempt else v
            np.testing.assert_array_equal(full,diag[k])
        if attempt == 2:
            break
        checkpoint = root/"checkpoints"
        manifest = json.loads((checkpoint/"latest.json").read_text())
        assert manifest["step"] == 261 and len(manifest["chunks"]) > 1
        # Restore an earlier checkpoint from the first call, then the latest from the second.
        step = [87,261][attempt]
        archive = tmp_path/"resume.zip"
        parts = checkpoint/f"step{step:08d}"
        archive.write_bytes(b"".join(p.read_bytes() for p in sorted(parts.glob("part*.bin"))))
        if attempt:
            assert cp.driver.sha(archive) == manifest["sha256"]
        root = tmp_path/f"restored{attempt}"
        out = root/"output"
        with zipfile.ZipFile(archive) as z:
            z.extractall(out)
        state = json.loads((out/"state.json").read_text())
        assert state["calls"] == attempt+1
        assert state["paused_sha256"] == cp.driver.sha(out/"working.npz")
        assert state["diagnostics_partial_sha256"] == cp.driver.sha(out/"diagnostics.partial.npz")
        assert cp.driver.snapshot_step(out/"working.npz") == step
        cp.driver.load_prefix(out/"diagnostics.partial.npz",step)
