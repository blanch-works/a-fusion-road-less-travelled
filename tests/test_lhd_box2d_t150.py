"""T-150 box speed-up (opentrap.lhd_box2d): the double-precision path stays bit for bit (gate 1), on the CPU device.

The reference arrays in tests/data/t150_gate1 were written by scripts/t150_box_profile.py --gate1 save at commit 880d8ca
(before any T-150 edit): every recorded diagnostic array of run_box and the final marker arrays after 50 steps, for
five small boxes (stage-1 nonlinear, stage-2 em + ion grad-B nonlinear, linear single mode, k_cut_abs, zero_ky0).
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pytest
import warp as wp

from opentrap import lhd_box2d as B

ROOT = Path(__file__).resolve().parents[1]
REF = Path(__file__).resolve().parent / "data" / "t150_gate1"


@pytest.fixture(autouse=True)
def _tmp_home(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))


def _profile_script():
    spec = importlib.util.spec_from_file_location("t150_box_profile", ROOT / "scripts" / "t150_box_profile.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@wp.kernel
def _wrap_many(js: wp.array(dtype=wp.int32), n: int, out: wp.array(dtype=wp.int32)):
    i = wp.tid()
    out[i] = B._wrap_index(js[i], n)


def test_wrap_index_is_python_modulo_far_outside_the_box():
    B._ensure_warp_init()
    for n in (1, 2, 7, 16, 96, 208):
        js = np.arange(-6 * n - 3, 6 * n + 4, dtype=np.int32)
        out = wp.zeros(js.size, dtype=wp.int32, device="cpu")
        wp.launch(_wrap_many, dim=js.size, inputs=[wp.array(js, dtype=wp.int32, device="cpu"), n, out], device="cpu")
        assert np.array_equal(out.numpy(), js % n), n


def _small_stage2(**kw):
    import math
    m = B.MASS_RATIO_D
    k = 0.65 * math.sqrt(m)
    L = 2 * 2 * math.pi / k
    base = dict(d=0.3, lx=L, ly=L, nx=16, ny=16, n_ion=4096, n_ele=4096, t_end=10 * 0.2 / math.sqrt(m), tau=1.0,
                beta=0.3, sigma=0.645, mass_ratio=m, seed_noise=1e-2, seed_mode=(0, 2), seed_amp=0.05, diag_every=5,
                em=True, ion_grad_b=True)
    base.update(kw)
    return B.BoxConfig(**base)


def test_grid_fp32_is_refused_on_the_stage1_path():
    B._ensure_warp_init()
    cfg = _small_stage2(em=False, ion_grad_b=False, grid_fp32=True)
    with pytest.raises(ValueError, match="grid_fp32"):
        B._Device(cfg, "cpu", B.load_markers(cfg))


@pytest.mark.parametrize("em", [True, False])
def test_grid_fp32_fields_match_double(em):
    """One field solve from identical markers: the single-precision grid path agrees with the double one to
    single-precision rounding (gate 2a, small box, CPU)."""
    B._ensure_warp_init()
    out = {}
    for f32 in (False, True):
        cfg = _small_stage2(em=em, grid_fp32=f32)
        box = B._Device(cfg, "cpu", B.load_markers(cfg))
        box.field_from(box.ionss, box.eles)
        out[f32] = box.fields_numpy()
    for name, a, b in zip(("ex", "ey", "db"), out[False], out[True]):
        rms = float(np.sqrt(np.mean(a * a)))
        if not em and name == "db":
            assert rms == 0.0 and not np.any(b)
            continue
        assert rms > 0.0
        assert float(np.max(np.abs(b - a))) < 1e-5 * rms, name


def test_grid_fp32_run_tracks_double_over_a_few_steps():
    """Ten steps, em + ion grad-B, nonlinear amplitude: markers stay within single-precision drift of double."""
    B._ensure_warp_init()
    st = {}
    for f32 in (False, True):
        cfg = _small_stage2(grid_fp32=f32)
        box = B._Device(cfg, "cpu", B.load_markers(cfg))
        for _ in range(cfg.n_steps):
            box.step()
        st[f32] = box.state()
    for k in ("ions", "ele"):
        a, b = st[False][k], st[True][k]
        scale = np.maximum(np.max(np.abs(a), axis=1, keepdims=True), 1e-30)
        assert np.max(np.abs(b - a) / scale) < 1e-5, k


def test_n_stripes_changes_only_the_summation_order():
    B._ensure_warp_init()
    fl = {}
    for ns in (16, 5):
        cfg = _small_stage2(n_stripes=ns)
        box = B._Device(cfg, "cpu", B.load_markers(cfg))
        box.field_from(box.ionss, box.eles)
        fl[ns] = box.fields_numpy()
    for a, b in zip(fl[16], fl[5]):
        assert np.allclose(a, b, rtol=0.0, atol=1e-12 * np.max(np.abs(a)))


@pytest.mark.parametrize("case", ["i_stage1_nl", "ii_stage2_em_igb_nl", "iii_linear_mode", "iv_k_cut_abs",
                                  "v_zero_ky0_stage1"])
def test_gate1_double_precision_path_is_bit_for_bit(case):
    B._ensure_warp_init()
    prof = _profile_script()
    cfg = prof.gate1_cases(B)[case]
    got = prof.gate1_arrays(B, cfg)
    ref = np.load(REF / f"ref_{case}.npz")
    assert sorted(ref.files) == sorted(got), (sorted(ref.files), sorted(got))
    bad = [k for k in ref.files if not np.array_equal(ref[k], got[k])]
    assert not bad, bad


def test_ripple_diag_leaves_the_dynamics_alone_and_closes_poisson():
    """T-153 density ripple (ripple_diag): every other recorded array is bit for bit the same with it on, and the
    electron particle density it builds closes Poisson exactly, (n_i - n_e) = k^2 lambda_De^2 e phi / T_e per mode."""
    B._ensure_warp_init()
    tm = ((0, 2), (1, 1), (1, -1))
    res = {}
    for on in (False, True):
        res[on] = B.run_box(_small_stage2(track_modes=tm, ripple_diag=on), device="cpu")
    a, b = res[False].summary_arrays(), res[True].summary_arrays()
    assert sorted(a) == sorted(b)
    assert all(np.array_equal(a[k], b[k]) for k in a)
    for m in tm:
        assert np.array_equal(res[False].modes[m], res[True].modes[m])
    assert "ripple" not in res[False].extra
    rp = res[True].extra["ripple"]
    n_t = len(res[True].t)
    for k in ("rne", "rnew", "rni", "rniw", "rneg"):
        assert rp[k].shape == (n_t,) and np.all(np.isfinite(rp[k])) and np.all(rp[k] >= 0.0)
    assert np.all(rp["rnew"] <= rp["rne"] * (1 + 1e-12)) and np.all(rp["rniw"] <= rp["rni"] * (1 + 1e-12))
    # spectra sum to the totals (Parseval over the kept modes)
    assert np.allclose(rp["kse"].sum(axis=1), rp["rne"] ** 2, rtol=1e-5)
    assert np.allclose(rp["ksi"].sum(axis=1), rp["rni"] ** 2, rtol=1e-5)
    assert np.allclose(rp["kysi"].sum(axis=1), rp["rni"] ** 2, rtol=1e-5)
    tau = res[True].config["tau"] if isinstance(res[True].config, dict) else 1.0
    for j, m in enumerate(tm):
        phi = res[True].modes[m]
        lhs = rp["nmi"][:, j] - rp["nme"][:, j]
        rhs = rp["k2lambda2_modes"][j] * rp["shape_modes"][j] * phi / tau
        scale = np.max(np.abs(rp["nmi"][:, j]))
        assert scale > 0.0
        assert np.max(np.abs(lhs - rhs)) < 1e-9 * scale, m
    # the ion density total matches the box's own dn_rms
    assert np.allclose(rp["rni"], res[True].dn_rms, rtol=1e-12)
