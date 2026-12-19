"""T-168 start fields: synthetic checks of the half-plane norms, reference deposit and solve, real-space fields,
scoring flags and the npz checkpoint (no marker loads, no production field call)."""
import importlib
import math
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
L = 3.191060780883806
PARAMS = {"lx": L, "ly": L, "nx": 96, "ny": 96, "tau": 1.0, "mass_ratio": 3670.48, "sigma": 0.645, "beta": 0.3}


@pytest.fixture
def mod(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(SCRIPTS))
    return importlib.import_module("t168_start_fields")


def full_mask(nx, ny, m_cut):
    mx = np.fft.fftfreq(nx, 1.0 / nx)
    my = np.fft.fftfreq(ny, 1.0 / ny)
    MX, MY = np.meshgrid(mx, my)
    m2 = MX ** 2 + MY ** 2
    return (m2 > 0) & (m2 <= m_cut ** 2) & (2 * np.abs(MX) != nx) & (2 * np.abs(MY) != ny)


def test_mask_edges_and_multiplicity(mod):
    mask, mult = mod.retained_mask(96, 96), mod.multiplicity(96, 96)
    assert mask.shape == mult.shape == (96, 49)
    assert not mask[0, 0]
    assert mask[0, 32] and not mask[0, 33] and mask[32, 0] and mask[-32, 0] and not mask[33, 0]
    assert mask[23, 22] and not mask[23, 23] and mask[-23, 22]        # 22^2 + 23^2 = 1013, 23^2 + 23^2 = 1058
    assert mult[5, 0] == 1 and mult[5, 1] == 2 and mult[-5, 0] == 1
    assert int(mult[mask].sum()) == int(full_mask(96, 96, 32).sum())
    small = mod.retained_mask(8, 8, m_cut=10)                        # every mode but 0 and the Nyquist lines
    assert not small[:, 4].any() and not small[4, :].any() and small[3, 3] and small[-3, 0]


def test_half_plane_norm_equals_full_plane_including_axis(mod):
    rng = np.random.default_rng(1)
    nx, ny, cut = 10, 12, 4.5
    f, g = rng.standard_normal((ny, nx)), rng.standard_normal((ny, nx))
    F, G = np.fft.fft2(f), np.fft.fft2(g)
    fm = full_mask(nx, ny, cut)
    want = math.sqrt(np.sum(np.abs(F[fm] - G[fm]) ** 2) / np.sum(np.abs(G[fm]) ** 2))
    got = mod.rel_l2(np.fft.rfft2(f), np.fft.rfft2(g), mod.retained_mask(nx, ny, cut), mod.multiplicity(nx, ny))
    assert got == pytest.approx(want, rel=1e-12)
    # energy only on the mx = 0 axis: both +my and -my stored, each counted once
    ax = np.zeros((ny, nx))
    ax += np.cos(2 * math.pi * 3 * np.arange(ny) / ny + 0.4)[:, None]
    A = np.fft.rfft2(ax)
    m, w = mod.retained_mask(nx, ny, cut), mod.multiplicity(nx, ny)
    assert np.sum(w[m] * np.abs(A[m]) ** 2) == pytest.approx(np.sum(np.abs(np.fft.fft2(ax)[fm]) ** 2), rel=1e-12)
    assert mod.rel_l2(A, A, m, w) == 0.0
    assert math.isnan(mod.rel_l2(A, np.zeros_like(A), m, w))


def test_reference_density_normalisation_and_conjugate_storage(mod):
    nx, ny, lx, ly = 16, 12, 2.0, 3.0
    jj, ii = np.meshgrid(np.arange(ny), np.arange(nx), indexing="ij")
    x, y = (ii.ravel() + 0.5) * lx / nx, (jj.ravel() + 0.5) * ly / ny        # cell centres: CIC spreads
    for mxm, mym, ph, a in ((-3, 5, 0.7, 1e-3), (0, 4, 2.1, 2e-3), (5, 0, -1.0, 5e-4)):
        w = 2 * a * np.cos(2 * math.pi * (mxm * x / lx + mym * y / ly) + ph)
        n_hat = mod.reference_density(x, y, w, lx, ly, nx, ny)
        # one marker per cell centre: the marker sum over N is exactly a exp(i ph) at k0, and a centred CIC cloud
        # splits evenly onto two nodes per axis, a factor cos(pi m / n) per axis (not the uniform-load sinc^2)
        cic = np.cos(math.pi * mxm / nx) * np.cos(math.pi * mym / ny)
        if mxm < 0:                      # stored as the conjugate partner at (-mx, -my)
            idx, want = ((-mym) % ny, -mxm), np.conj(a * np.exp(1j * ph)) * cic
        else:
            idx, want = (mym % ny, mxm), a * np.exp(1j * ph) * cic
        assert n_hat[idx] == pytest.approx(want, rel=1e-10, abs=1e-18)
        others = np.abs(n_hat).copy()
        others[idx] = 0.0
        if mxm == 0:
            others[(-mym) % ny, 0] = 0.0
        assert others.max() < 1e-15


def test_reference_solve_cramer_beta0_and_production_tables(mod):
    rng = np.random.default_rng(3)
    mask = mod.retained_mask(96, 96)
    n = np.where(mask, rng.standard_normal((96, 49)) + 1j * rng.standard_normal((96, 49)), 0) * 1e-6
    phi, db = mod.reference_solve(n, PARAMS, mask)
    MX, MY = mod.half_plane_modes(96, 96)
    k2 = (2 * math.pi / L) ** 2 * (MX ** 2 + MY ** 2)
    from scipy.special import ive
    re2 = 1 / 3670.48
    b = k2 * re2
    g = ive(0, b) - ive(1, b)
    D = k2 * re2 / 0.645 + 1 - ive(0, b)
    be = 0.15
    a, c = be * g / 2, 1 + be * g
    S = np.sinc(MX / 96) ** 2 * np.sinc(MY / 96) ** 2
    with np.errstate(divide="ignore", invalid="ignore"):
        rhs = n / S ** 2
        det = D * c + g * a
        np.testing.assert_allclose(phi[mask], (c * rhs / det)[mask], rtol=1e-12)
        np.testing.assert_allclose(db[mask], (a * rhs / det)[mask], rtol=1e-12)
    assert not phi[~mask].any() and not db[~mask].any()
    phi0, db0 = mod.reference_solve(n, {**PARAMS, "beta": 0.0}, mask)
    assert not db0.any()
    np.testing.assert_allclose(phi0[mask], n[mask] / S[mask] ** 2 / D[mask], rtol=1e-12)
    B = pytest.importorskip("opentrap.lhd_box2d")
    cfg = B.BoxConfig(d=0.2, lx=L, ly=L, nx=96, ny=96, n_ion=1, n_ele=1, t_end=1.0, tau=1.0, beta=0.3, sigma=0.645,
                      mass_ratio=3670.48, em=True)
    t = B.em_tables(cfg)
    assert np.array_equal(B.response_table(cfg) != 0.0, mask)
    np.testing.assert_allclose((t["gn"] * n)[mask], phi[mask], rtol=1e-12)
    np.testing.assert_allclose((t["hn"] * n)[mask], db[mask], rtol=1e-12)


def test_e_from_phi_single_asymmetric_mode(mod):
    nx, ny, lx, ly = 16, 12, 2.0, 3.0
    mx, my, amp, ph = 3, -2, 0.25, 0.9                  # real phi = 2 amp cos(kx x + ky y + ph), my < 0 stored
    X, Y = np.meshgrid(np.arange(nx) * lx / nx, np.arange(ny) * ly / ny)
    kx, ky = 2 * math.pi * mx / lx, 2 * math.pi * my / ly
    phi_hat = np.zeros((ny, nx // 2 + 1), dtype=complex)
    phi_hat[my % ny, mx] = amp * np.exp(1j * ph)
    th = kx * X + ky * Y + ph
    np.testing.assert_allclose(mod.real_field(phi_hat, nx, ny), 2 * amp * np.cos(th), atol=1e-13)
    ex, ey = mod.e_from_phi(phi_hat, lx, ly, nx, ny)
    np.testing.assert_allclose(ex, 2 * amp * kx * np.sin(th), atol=1e-12)
    np.testing.assert_allclose(ey, 2 * amp * ky * np.sin(th), atol=1e-12)
    assert mod.vec_rel_l2(ex, ey, ex, ey) == 0.0
    assert mod.vec_rel_l2(1.01 * ex, 1.01 * ey, ex, ey) == pytest.approx(0.01)
    w = np.array([[1.0, 2.0], [3.0, 4.0]])
    assert np.array_equal(mod.vec2_complex(w), np.array([1 + 2j, 3 + 4j]))


def good_record(**over):
    rec = {"fingerprint_matches_t167": True, "non_weight_state_identical": True, "device_weights_identical": True,
           "retained_mask_identical": True, "production_outside_mask_max_abs": 0.0, "electron_sources_zero": True,
           "electron_weights_zero": True,
           "rel_l2_vs_reference": {"density": 1e-7, "phi": 2e-7, "db": 3e-7},
           "real_space": {"e_vs_reference_phi": 1e-7, "e_vs_production_phi": 5e-8}}
    for k, v in over.items():
        if isinstance(v, dict):
            rec[k] = {**rec[k], **v}
        else:
            rec[k] = v
    return rec


@pytest.mark.parametrize("over, pair, flag", [
    ({}, {}, None),
    ({"fingerprint_matches_t167": False}, {}, "fingerprint_matches_t167_all"),
    ({"device_weights_identical": False}, {}, "non_weight_state_identical_all"),
    ({"production_outside_mask_max_abs": 1e-30}, {}, "retained_mask_identical_all"),
    ({"electron_sources_zero": False}, {}, "electron_sources_zero_all"),
    ({"rel_l2_vs_reference": {"density": 1e-5}}, {}, "density_rel_l2_lt_1e-5_all"),
    ({"rel_l2_vs_reference": {"phi": 2e-5}}, {}, "phi_rel_l2_lt_1e-5_all"),
    ({"rel_l2_vs_reference": {"db": 1.1e-5}}, {}, "db_rel_l2_lt_1e-5_all"),
    ({}, {"phi": 0.01}, "matched_phi_lt_1pct_each_seed"),
    ({}, {"db": 0.02}, "matched_db_lt_1pct_each_seed"),
    ({}, {"e": 0.5}, "matched_e_lt_1pct_each_seed"),
])
def test_score_threshold_flags(mod, over, pair, flag):
    records = {"seed1|m128": good_record(), "seed2|m256": good_record(**over)}
    pairs = {"seed1": {"phi": 1e-3, "db": 1e-3, "e": 1e-3}, "seed2": {"phi": 2e-3, "db": 2e-3, "e": 2e-3, **pair}}
    flags, worst = mod.score(records, pairs)
    failed = [k for k, v in flags.items() if not v]
    if flag is None:
        assert failed == []
    else:
        assert failed == [flag, "all_predictions_pass"]
    assert worst["matched_e"] == max(p["e"] for p in pairs.values())
    assert mod.score(records, {})[0]["matched_phi_lt_1pct_each_seed"] is False


def test_audit_setting_plumbing_with_reference_as_production(mod):
    nx = ny = 16
    n = 4 * nx * ny
    cfg = SimpleNamespace(lx=2.0, ly=2.0, nx=nx, ny=ny, n_ion=n, rng_seed=1, tau=1.0, mass_ratio=3670.48,
                          sigma=0.645, beta=0.3)
    rng = np.random.default_rng(5)

    def load(c):
        ions = np.vstack([rng.uniform(0, 2, (2, n)), rng.standard_normal((2, n)), rng.standard_normal((1, n)),
                          np.zeros((1, n))])
        return {"ions": ions, "ele": np.vstack([rng.uniform(0, 2, (2, n)), np.zeros((1, n))]),
                "s": np.ones(n), "radius": np.ones(n), "nring": np.full(n, 4, np.int32), "phase": np.zeros(n)}

    def fields(c, markers):
        w = markers["ions"][4]
        n_hat = mod.reference_density(markers["ions"][0], markers["ions"][1], w, c.lx, c.ly, nx, ny)
        mask = mod.retained_mask(nx, ny)
        phi, db = mod.reference_solve(n_hat, mod.solve_params(c), mask)
        ex, ey = mod.e_from_phi(phi, c.lx, c.ly, nx, ny)
        z = np.zeros_like(phi)
        arr = {"ni_hat": np.where(mask, n_hat, 0), "ne_hat": z, "pe_hat": z, "phi_hat": phi, "db_hat": db,
               "ex": ex, "ey": ey, "db_real": mod.real_field(db, nx, ny)}
        info = {"keep": mask, "n_kept": int(mask.sum()), "n_stripes": 4, "device_weights": w.copy(),
                "electron_sources_max_abs": {"src_e": 0.0, "src_pa": 0.0, "src_pc": 0.0, "src_ps": 0.0}}
        return arr, info

    recipe = (np.array([1, -2]), np.array([3, 4]), np.array([0.2, 1.3]))
    rec, keep = mod.audit_setting(cfg, recipe, 1e-3, load, fields, expected_fp="nope")
    assert rec["fingerprint_matches_t167"] is False and rec["non_weight_state_identical"]
    assert rec["retained_mask_identical"] and rec["electron_sources_zero"] and rec["device_weights_identical"]
    assert max(rec["rel_l2_vs_reference"].values()) == 0.0
    assert rec["real_space"]["e_vs_reference_phi"] == 0.0 and rec["real_space"]["db_vs_reference"] == 0.0
    assert set(keep) == {"phi_hat", "db_hat", "ex", "ey"}
    assert len(rec["sha256"]["ion_weights"]) == 64

    def corrupt_velocity(c, markers):
        markers["ions"][2, 0] += 1
        return fields(c, markers)

    rec, _ = mod.audit_setting(cfg, recipe, 1e-3, load, corrupt_velocity, expected_fp="nope")
    assert not rec["non_weight_state_identical"]


def test_checkpoint_npz_roundtrip_and_tamper(mod, tmp_path):
    from opentrap.runctl import JsonlCheckpoint
    cp = JsonlCheckpoint(tmp_path / "cp.jsonl", {"test": 168})
    arrays = {"phi_hat": np.array([[1 + 2j, -3j]]), "ex": np.arange(4.0).reshape(2, 2)}
    rec, got = mod.checkpoint_setting(cp, "seed1|m128", lambda: ({"ok": 1.0}, arrays), tmp_path / "npz")
    assert rec == {"ok": 1.0} and (tmp_path / "npz" / "seed1_m128.npz").exists()
    again = JsonlCheckpoint(tmp_path / "cp.jsonl", {"test": 168})
    rec2, got2 = mod.checkpoint_setting(again, "seed1|m128", lambda: pytest.fail("recomputed"), tmp_path / "npz")
    for k in arrays:
        np.testing.assert_array_equal(got2[k], arrays[k])
    (tmp_path / "npz" / "seed1_m128.npz").write_bytes(b"x")
    with pytest.raises(ValueError, match="altered"):
        mod.checkpoint_setting(again, "seed1|m128", lambda: pytest.fail("recomputed"), tmp_path / "npz")
    with pytest.raises(ValueError, match="non-finite"):
        mod.checkpoint_setting(again, "b", lambda: ({}, {"ex": np.array([np.nan])}), tmp_path / "npz")
    assert "b" not in again
