"""T-172. Exercise the real Warp snapshot boundary on a small deterministic CPU box."""
from dataclasses import replace

import numpy as np

from opentrap import lhd_box2d as B


def test_restart_and_change_cadence_preserve_trajectory(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    cfg = B.BoxConfig(d=.2, lx=.5, ly=.5, nx=16, ny=16, n_ion=512, n_ele=512,
                      tau=1., beta=.3, sigma=.645, em=True, ion_grad_b=True, grid_fp32=True,
                      t_end=174*.2/np.sqrt(B.MASS_RATIO_D), dt_lh=.2, diag_every=87,
                      modes=((0, 2),), track_modes=((0, 2),), seed_mode=(0, 2), seed_amp=.002)
    dense = replace(cfg, diag_every=1)
    ref = B.run_box(dense, device="cpu")
    snap = tmp_path / "transition.npz"
    first = B.run_box(cfg, device="cpu", snapshot=snap, host_wait="spin",
                      progress_every_s=0, progress=lambda info: info["step"] >= 87)
    assert not first.complete and first.steps_done == 87 and snap.is_file()
    # A console pause during the dense pass must replace the file opened at resume.
    paused = B.run_box(dense, device="cpu", snapshot=snap, host_wait="spin",
                       progress_every_s=0, progress=lambda info: info["step"] >= 100)
    assert not paused.complete and paused.steps_done == 100
    with np.load(snap, allow_pickle=False) as z:
        assert z["step"] == 100
    resumed = B.run_box(dense, device="cpu", snapshot=snap)
    assert not snap.exists()
    assert ref.complete and resumed.complete and resumed.steps_done == ref.steps_done == 174
    keep = np.r_[0, 87:175]
    for key in ("t", "field_energy", "phi_rms", "gamma_i", "gamma_e", "q_i", "q_e", "w2_i", "w2_e"):
        np.testing.assert_array_equal(getattr(resumed, key), getattr(ref, key)[keep], err_msg=key)
    for key in ("gamma_e_db", "q_e_db", "db_rms"):
        np.testing.assert_array_equal(resumed.extra[key], ref.extra[key][keep], err_msg=key)
    np.testing.assert_array_equal(resumed.modes[(0, 2)], ref.modes[(0, 2)][keep])
    np.testing.assert_array_equal(resumed.extra["db_modes"][(0, 2)], ref.extra["db_modes"][(0, 2)][keep])
