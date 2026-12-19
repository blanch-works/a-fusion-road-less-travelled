"""T-167 start audit: synthetic checks of the CIC reference, metrics, identity and config capture (no big loads)."""
import dataclasses
import importlib
import math
from pathlib import Path

import numpy as np
import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(SCRIPTS))
    return importlib.import_module("t167_start_audit")


def lattice(nx, ny, lx, ly, k=8):
    gx = (np.arange(nx * k) + 0.37) / (nx * k) * lx
    gy = (np.arange(ny * k) + 0.61) / (ny * k) * ly
    X, Y = np.meshgrid(gx, gy)
    return X.ravel(), Y.ravel()


def test_resume_restores_complex_modes_without_reloading(mod, tmp_path):
    from opentrap.runctl import JsonlCheckpoint
    path = tmp_path / "resume.jsonl"
    cp = JsonlCheckpoint(path, {"test": 167})
    z = np.array([1+2j, 3-4j, -.25+.125j])
    mod.checkpoint_setting(cp, "first", lambda: ({"ok": True}, {"prescribed": z}))
    restored = JsonlCheckpoint(path, {"test": 167})
    rec, modes = mod.checkpoint_setting(restored, "first", lambda: pytest.fail("repeated work"))
    assert rec == {"ok": True}
    np.testing.assert_array_equal(modes["prescribed"], z)
    with pytest.raises(ValueError, match="non-finite"):
        mod.checkpoint_setting(restored, "next", lambda: ({}, {"original": np.array([np.nan])}))
    assert "next" not in restored


def test_recipe(mod):
    mx, my, phi = mod.mode_recipe()
    assert len(mx) == 99 and (mx[0], my[0]) == (-4, 5) and (mx[1], my[1]) == (-3, 5) and (mx[-1], my[-1]) == (4, 15)
    rng = np.random.Generator(np.random.PCG64(167))
    assert np.array_equal(phi, [rng.uniform(0.0, 2 * math.pi) for _ in range(99)])
    assert mod.AMP == pytest.approx(1e-3 / math.sqrt(128 * 96 ** 2))


def test_asymmetric_single_mode_cic(mod):
    nx, ny, lx, ly = 16, 12, 3.0, 2.0
    x, y = lattice(nx, ny, lx, ly)
    rec = (np.array([-3]), np.array([2]), np.array([1.1]))
    w = mod.prescribed_weights(x, y, lx, ly, rec, 1e-3)
    rho = mod.cic_deposit(x, y, w, lx, ly, nx, ny, chunk=1000)
    assert rho.shape == (ny, nx)
    z, s = mod.spectrum(rho, len(x), rec, m_cut=5)
    err = mod.target_errors(z, mod.cic_target(rec, 1e-3, nx, ny))
    assert err["rel_l2"] < 5e-3 and err["max_phase_err"] < 5e-3 and s["leak_fraction"] < 1e-4
    swapped = (rec[1], rec[0], rec[2])                     # x,y layout: the transposed mode is empty
    assert abs(mod.spectrum(rho, len(x), swapped, m_cut=5)[0][0]) < 1e-3 * abs(z[0])
    conj = (-rec[0], -rec[1], rec[2])                      # conjugate partner
    assert mod.spectrum(rho, len(x), conj, m_cut=5)[0][0] == pytest.approx(np.conj(z[0]))
    # a second equal mode outside the recipe carries about half the retained power
    w2 = w + mod.prescribed_weights(x, y, lx, ly, (np.array([1]), np.array([3]), np.array([0.3])), 1e-3)
    leak = mod.spectrum(mod.cic_deposit(x, y, w2, lx, ly, nx, ny), len(x), rec, m_cut=5)[1]["leak_fraction"]
    assert 0.4 < leak < 0.6


def test_mass_closure_wrap_and_rescaling(mod):
    rng = np.random.default_rng(0)
    nx, ny, lx, ly = 10, 7, 2.5, 1.3
    x = np.r_[rng.uniform(0, lx, 5000), lx * (1 - 1e-15), 0.0]
    y = np.r_[rng.uniform(0, ly, 5000), ly * (1 - 1e-15), ly * 0.999999]
    w = rng.standard_normal(len(x))
    rho = mod.cic_deposit(x, y, w, lx, ly, nx, ny, chunk=777)
    assert mod.mass_closure(rho, w) < 1e-12
    rec = (np.array([1, -2]), np.array([1, 3]), np.zeros(2))
    z1 = mod.spectrum(rho, len(x), rec)[0]
    z2 = mod.spectrum(mod.cic_deposit(x, y, math.sqrt(2) * w, lx, ly, nx, ny), len(x), rec)[0]
    assert np.allclose(z2, math.sqrt(2) * z1, rtol=1e-12)
    assert mod.paired_mismatch(z1, z1) == 0 and mod.paired_mismatch(2 * z1, z1) == pytest.approx(1.0)


def test_marker_identity_fingerprint(mod):
    rng = np.random.default_rng(1)
    st = {"ions": rng.standard_normal((6, 50)), "ele": rng.standard_normal((3, 40)), "s": rng.random(40),
          "radius": rng.random(40), "nring": np.arange(40, dtype=np.int32), "phase": rng.random(40)}
    fp = mod.fingerprint(st)
    st["ions"][4] *= 3.0
    assert mod.fingerprint(st) == fp
    st["phase"][7] += 1e-12
    assert mod.fingerprint(st) != fp


def test_tiny_real_load(mod):
    from opentrap import lhd_box2d as B
    cfg = B.BoxConfig(d=0.2, lx=6.0, ly=6.0, nx=16, ny=16, n_ion=16 * 16 * 8, n_ele=16 * 16 * 8, t_end=1.0,
                      beta=0.3, sigma=0.645, em=True, ion_grad_b=True, grid_fp32=True, seed_noise=1e-3)
    rec_m = (np.array([-1, 0, 1, -1, 0, 1]), np.array([2, 2, 2, 3, 3, 3]), np.linspace(0, 5, 6))
    calls = []
    rec, z = mod.audit_state(cfg, 256, rec_m, 1e-3, B.load_markers, check=lambda: calls.append(1), chunk=500)
    assert rec["non_weight_state_identical"] and max(rec["mass_closure_rel"].values()) < 1e-12
    assert rec["rescale_factor"] == pytest.approx(math.sqrt(2)) and np.allclose(z["rescaled"], math.sqrt(2) * z["original"])
    assert rec["prescribed"]["rel_l2"] < 0.2 and mod._finite(rec) and len(calls) == 7
    again, _ = mod.audit_state(cfg, 256, rec_m, 1e-3, B.load_markers)
    assert again["fingerprint_non_weight"] == rec["fingerprint_non_weight"]
    seed2, _ = mod.audit_state(dataclasses.replace(cfg, rng_seed=2), 256, rec_m, 1e-3, B.load_markers)
    assert seed2["fingerprint_non_weight"] != rec["fingerprint_non_weight"]


def test_capture_prod_configs(mod):
    lab = importlib.import_module("t145_lhd_box")
    rows = Path(__file__).resolve().parents[1] / "findings" / "t145_lhd_box.json"
    got = {}
    for ppc, key in mod.KEYS.items():
        kref = mod.load_kref(rows, key)
        for seed in mod.SEEDS:
            got[(seed, ppc)] = mod.capture_config(lab, key, kref, seed)
    c1, c2 = dataclasses.asdict(got[(1, 128)][0]), dataclasses.asdict(got[(2, 128)][0])
    assert c1["rng_seed"] == 1 and c2 == {**c1, "rng_seed": 2}
    c256 = dataclasses.asdict(got[(1, 256)][0])
    assert c256 == {**c1, "n_ion": 256 * 96 ** 2, "n_ele": 256 * 96 ** 2} and got[(1, 256)][1] == 256
    with pytest.raises(ValueError):
        mod.load_kref(rows, "no such key")


def test_score_flags(mod):
    pre = {"rel_l2": 0.005, "max_phase_err": 0.01, "leak_fraction": 1e-4}
    recs = {(s, p): {"prescribed": dict(pre), "non_weight_state_identical": True, "mass_closure_rel": {"a": 0.0}}
            for s in mod.SEEDS for p in (128, 256)}
    z = np.array([1 + 1j, 2 - 1j])
    spec = {(s, p): {"original": z * (1 if p == 128 else 1j), "rescaled": z * (1 if p == 128 else 1j),
                     "prescribed": z} for s in mod.SEEDS for p in (128, 256)}
    paired, flags, worst = mod.score(recs, spec)
    assert flags["consider_dynamic_trial"] and paired["seed1"]["rescaled"] == pytest.approx(math.sqrt(2))
    recs[(2, 256)]["prescribed"]["max_phase_err"] = 0.03
    assert not mod.score(recs, spec)[1]["consider_dynamic_trial"]
