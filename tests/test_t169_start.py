"""Opt-in initialisation, production specs and failure gates for T-169."""
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def start(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    import t169_start
    return t169_start


def test_matched_specs(start):
    import t145_lhd_box as lab
    units = {k: s for k, st, s in lab.all_units(128) if st == "prod2"}
    base = units["S2|d0.2|m256"]
    expected = []
    for seed in (1, 2):
        for p in (128, 256):
            key = f"S2|d0.2|m{p}|fixed{seed}"
            expected.append(key)
            assert units[key] == {**base, "ppc": p, "matched_start": True,
                                  "switches": {**base["switches"], "rng_seed": seed}}
            assert units[key]["optional"]
    assert [k for k in units if units[k].get("matched_start")] == expected


def test_initial_field_gate(start, tmp_path):
    z = np.ones((96, 49), dtype=complex)
    a = dict(phi_hat=z, db_hat=z, ex=z.real, ey=z.real)
    assert max(start.compare(a, a, 1e-5).values()) == 0
    for key in a:
        with pytest.raises(ValueError, match="mismatch"):
            start.compare({**a, key: a[key] * 1.02}, a, .01)
    path = tmp_path / "fields.npz"
    np.savez(path, **a)
    with pytest.raises(ValueError, match="changed"):
        start.read_fields(path, "bad")


def test_prepare_preserves_state_and_requires_hash(start):
    from opentrap import lhd_box2d as b
    cfg = b.BoxConfig(d=.2, lx=3., ly=3., nx=16, ny=16, n_ion=256, n_ele=256,
                      t_end=.01, beta=.3, em=True, ion_grad_b=True, grid_fp32=True, seed_noise=.001)
    state = b.load_markers(cfg)
    expected = start.density.prescribed_weights(*state["ions"][:2], cfg.lx, cfg.ly,
                                                start.density.mode_recipe(), start.density.AMP)
    obj = start.MatchedStart.__new__(start.MatchedStart)
    obj.cfg, obj.pause = cfg, lambda: False
    obj.expected = dict(fingerprint_non_weight=start.density.fingerprint(state),
                        sha256=dict(ion_weights=start.fields.sha(expected)))
    obj.prepare(state)
    np.testing.assert_array_equal(state["ions"][4], expected)
    assert start.density.fingerprint(state) == obj.expected["fingerprint_non_weight"]
    state["phase"][0] += 1
    with pytest.raises(ValueError, match="marker state"):
        obj.prepare(state)


def test_run_box_hooks_precede_first_step(start):
    from opentrap import lhd_box2d as b
    cfg = b.BoxConfig(d=.2, lx=3., ly=3., nx=16, ny=16, n_ion=512, n_ele=512, t_end=.01,
                      beta=.3, em=True, ion_grad_b=True, grid_fp32=True, seed_noise=.001)
    class Checked(Exception):
        pass

    def inspect(box):
        np.testing.assert_allclose(box.ions0.numpy()[4], .001)
        assert np.linalg.norm(box.phi_hat.numpy()) > 0
        raise Checked()

    with pytest.raises(Checked):
        b.run_box(cfg, device="cpu", prepare_markers=lambda m: m["ions"][4].fill(.001),
                  check_initial=inspect)
