"""CPU-only reference, Warp CPU kernel checks and archive controls for T-384."""
import math
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
import t384_w7x_synchronised_orbits as t  # noqa: E402


def circle_radius(path):
    # x²+y² = 2 a x + 2 b y + (radius² - a² - b²).
    design = np.column_stack((2*path, np.ones(len(path))))
    a, b, c = np.linalg.lstsq(design, (path**2).sum(1), rcond=None)[0]
    return math.sqrt(c+a*a+b*b)


def scalar(B, xi, phase, h, sync):
    """Uniform B along signed x. Independent two-component Cayley rotation."""
    radius = t.wo.RHO0/B
    tau = h/(2*radius)
    co, si = (1-tau*tau)/(1+tau*tau), 2*tau/(1+tau*tau)
    vy0 = phase*math.sqrt(1-xi*xi)
    vy, vz = vy0, 0.
    y, z = 0., radius*vy
    centres = []
    err = speed = 0.
    for _ in range(4096):
        yn, zn = co*vy+si*vz, co*vz-si*vy
        y += h*((vy+yn)/2 if sync else yn)
        z += h*((vz+zn)/2 if sync else zn)
        vy, vz = yn, zn
        Y, Z = y+radius*vz, z-radius*vy
        centres.append([Y, Z])
        d = 0. if sync else h/2
        err = max(err, math.hypot(Y-d*(vy-vy0), Z-d*vz))
        speed = max(speed, abs(math.sqrt(xi*xi+vy*vy+vz*vz)-1))
    return np.asarray(centres), err, speed


@pytest.mark.parametrize("B", [5.86, -5.86])
@pytest.mark.parametrize("xi", [0., -.2, .2])
@pytest.mark.parametrize("phase", [1, -1])
def test_scalar_centre_ripple_and_conservation(B, xi, phase):
    for h in (.004, .002):
        old, err, speed = scalar(B, xi, phase, h, False)
        assert err < 1e-9 and speed < 1e-11
        assert abs(circle_radius(old)-h/2*math.sqrt(1-xi*xi)) < 1e-9
        new, err, speed = scalar(B, xi, phase, h, True)
        assert err < 1e-9 and speed < 1e-11
        assert np.linalg.norm(new, axis=1).max() < 1e-9


def uniform_device(monkeypatch, B=5.86, s=.5):
    # Rotate the scalar axes cyclically to put the uniform field along grid Z.
    monkeypatch.setenv("CUDA_VISIBLE_DEVICES", "-1")
    coef = np.zeros((11, 16, 16, 5))
    coef[..., 2:] = B, abs(B), s
    return t.wo.Device(coef, (0., .5, -4., .5, 8), 1., 1., device="cpu")


@pytest.mark.parametrize("B", [5.86, -5.86])
def test_actual_warp_pushers_in_constant_field_on_cpu(monkeypatch, B):
    D = uniform_device(monkeypatch, B)
    r = t.wo.RHO0/B
    rows = np.array([[4., sign*r, 0., sign, 0., 0.] for sign in (1., -1.)])
    _, snap, _, _, _ = t.wo.run_fog(D, rows.copy(), 4096, every=1, nsnap=4096)
    assert abs(circle_radius(snap[0, :, :2]-[4., 0.])-.002) < 1e-9
    for mm in t.STEPS_MM:
        state = t.to_device(D, *t.initial(rows))
        k = 0
        for n in (1, 127, 1021, 2947):
            t.launch_chunk(D, state, mm, k, n, 4096)
            k += n
            st, ev, status, error = (a.numpy() for a in state)
            centre = st[:, :2]+r*np.stack([st[:, 4], -st[:, 3]], axis=1)
            assert np.linalg.norm(centre-[4., 0.], axis=1).max() < 1e-9
            assert error.max() < 1e-11 and not ev.any()
            assert np.all(status == (2 if k == 4096 else 0))


@pytest.mark.parametrize("mm", t.STEPS_MM)
def test_cpu_crossing_times_survive_chunk_boundary(monkeypatch, mm):
    D = uniform_device(monkeypatch, s=1.1)
    state = t.to_device(D, *t.initial(np.array([[4., 0., 0., 1., 0., 0.]])))
    first = 16//mm+1
    t.launch_chunk(D, state, mm, 0, first, 64)
    assert state[2].numpy()[0] == 0
    np.testing.assert_allclose(state[1].numpy()[0, 1], .016)
    assert not state[1].numpy()[0, 0].any()
    t.launch_chunk(D, state, mm, first, 64-first, 64)
    np.testing.assert_allclose(state[1].numpy()[0, 0], .032)
    np.testing.assert_allclose(state[1].numpy()[0, 1], .016)
    assert state[2].numpy()[0] == 1


def test_off_grid_centre_is_failure_even_when_particle_on_grid(monkeypatch):
    D = uniform_device(monkeypatch)
    state = t.to_device(D, *t.initial(np.array([[.51, 0., 0., 0., -1., 0.]])))
    t.launch_chunk(D, state, 4, 0, 4, 4)
    assert state[2].numpy()[0] == 3 and not state[1].numpy().any()


def test_pause_resume_preserves_state_and_first_hits_on_cpu(monkeypatch, tmp_path):
    D = uniform_device(monkeypatch, s=1.01)
    monkeypatch.setattr(t, "LOGD", tmp_path/"local")
    monkeypatch.setattr(t, "BACKUP", tmp_path/"mirror")
    monkeypatch.setattr(t, "HORIZON", 8.04)
    rows = np.tile([4., 0., 0., 1., 0., 0.], (t.N, 1))
    progress = []
    reporter = SimpleNamespace(set_activity=progress.append)

    def stop_after_chunk():
        if progress:
            raise InterruptedError

    with pytest.raises(InterruptedError):
        t.run_stage(D, rows, "resume", 4, "test", stop_after_chunk, reporter)
    with np.load(t.LOGD/"resume.npz") as z:
        assert int(z["step"]) == 2000 and not z["status"].any()
        np.testing.assert_allclose(z["ev"][:, 0, 1], .032)
        np.testing.assert_allclose(z["ev"][:, 1, 1], .016)
    with pytest.raises(ValueError, match="stale"):
        t.run_stage(D, rows, "resume", 4, "changed", lambda: None, reporter)
    for key in ("resume", "whole"):
        _, info = t.run_stage(D, rows, key, 4, "test", lambda: None, reporter)
        assert info["reached_horizon"] == t.N and info["failed"] == 0
        assert (t.LOGD/(key+".npz")).read_bytes() == (t.BACKUP/(key+".npz")).read_bytes()
    with np.load(t.LOGD/"resume.npz") as a, np.load(t.LOGD/"whole.npz") as b:
        for name in ("rows", "ev", "status", "step", "err"):
            np.testing.assert_array_equal(a[name], b[name])


def test_horizon_and_halving_lookup():
    assert t.labels([0., 1., t.HORIZON, t.HORIZON+.001]).tolist() == [False, True, True, False]
    assert t.positions([99, 14, 8], [8, 99]).tolist() == [2, 0]
    with pytest.raises(ValueError):
        t.positions([8, 9], [7])
    with pytest.raises(ValueError):
        t.positions([8, 8], [8])


def test_original_deck_and_two_gc_lists(capsys):
    if not t.wo.ENS_NPZ.exists():
        pytest.skip("T-370 local archive required")
    deck = t.load_archive()
    assert len(deck["ids"]) == 256
    assert set(deck["gc"]) == {150, 300}
    assert t.manifest()["steps_mm"] == (4, 2)
    assert not np.allclose(deck["rows"]["psi"], deck["rows"]["psi_pi"])
    old = t.compare(deck["old"]["psi"], deck["gc"][300], deck["ids"])
    assert old["jaccard"] == pytest.approx(49/61) and not old["passed"]
    assert old["diff_ci95"][0] < 0 < old["diff_ci95"][1]
    change = t.compare(deck["gc"][300], deck["gc"][150], deck["ids"])
    with capsys.disabled():
        print("\nArchived 300 to 150 mm guiding-centre comparison", change)


def test_gate_keeps_both_conditions_and_accepts_exact_cut():
    idx = np.arange(100)
    a, b = idx < 18, (idx >= 1) & (idx < 20)
    assert t.compare(a, b, idx)["passed"] and t.compare(a, b, idx)["jaccard"] == .85
    one_sided = t.compare(idx < 100, idx < 90, idx)
    assert one_sided["jaccard"] == .9 and not one_sided["passed"]


def test_churn_overrides_stable_counts_and_phase_pi_stays_diagnostic():
    ids = np.arange(256)
    a = ids < 64
    deck = dict(ids=ids, shell=ids//128, old=dict(psi=a, psi_pi=~a), gc={300: a, 150: a})
    fo = {(p, h, ch): (a if p == "psi" else ~a).copy()
          for p in t.PHASES for h in t.STEPS_MM for ch in t.CHECKS_MM}
    assert t.score(deck, fo)["verdict"] == "stable pass"
    fo["psi", 2, 16][[0, 100]] ^= True
    assert t.score(deck, fo)["verdict"] == "unresolved"
    for h in t.STEPS_MM:
        for ch in t.CHECKS_MM:
            fo["psi", h, ch] = ~a
    assert t.score(deck, fo)["verdict"] == "stable miss"
