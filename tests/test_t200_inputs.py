"""Synthetic tests for scripts/t200_inputs.py (small marker count, temporary OPENTRAP_HOME, no solver or GPU)."""
from __future__ import annotations

import hashlib, importlib.util, io, json, zipfile
from pathlib import Path

import numpy as np
import pytest

_PATH = Path(__file__).resolve().parents[1] / "scripts" / "t200_inputs.py"
N = 4
CHUNK = 4096


@pytest.fixture
def t2(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    spec = importlib.util.spec_from_file_location("t200_inputs", _PATH)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    monkeypatch.setattr(mod, "MARKERS", N)
    return mod


def _npz_bytes(**arrays):
    buf = io.BytesIO()
    np.savez(buf, **arrays)
    return buf.getvalue()


def _sha(b):
    return hashlib.sha256(b).hexdigest()


def build(root, folder, tag, t2, *, eta_e=None, edit_prefix=None, edit_state=None, ions=None, step=None,
          bad_series=False):
    step = t2.STEPS[tag] if step is None else step
    n_all, n = t2.N_END // t2.DE + 1, t2.STEPS[tag] // t2.DE + 1
    rng = np.random.default_rng(0)
    done = {k: rng.standard_normal((n_all, 3)) for k in t2.MOMENTS}
    done["ni"] = done["ni"] + 1j
    logs = root / "logs" / tag[:4] / "seed1"
    (logs / "start").mkdir(parents=True)
    initial = _npz_bytes(phi=np.zeros(3))
    arrays = _sha(initial)
    (logs / "start" / f"initial-{arrays}.npz").write_bytes(initial)
    series = _npz_bytes(step=np.arange(0, t2.N_END + 1, t2.DE), W=np.ones(n_all))
    diag = _npz_bytes(step=np.arange(0, t2.N_END + 1, t2.DE), **done)
    (logs / "series.npz").write_bytes(series)
    (logs / "diagnostics.npz").write_bytes(diag)
    ms = {"passed": True, "seed": 1, "ion_ppc": 512, "electron_ppc": 512, "experiment": "T-" + tag[1:4],
          "arrays_sha256": arrays, "ions_sha256": "a" * 64}
    config = {"rng_seed": 1, "n_ion": N, "n_ele": N, "eta_i": 0.0,
              "eta_e": t2.ETA_E[tag] if eta_e is None else eta_e}
    run = {"complete": True, "n_steps": t2.N_END, "diag_every": t2.DE, "n_samples": n_all, "seed": 1,
           "ion_ppc": 512, "electron_ppc": 512, "config": config, "matched_start": ms,
           "series_sha256": _sha(series + (b"x" if bad_series else b"")), "diagnostics_sha256": _sha(diag)}
    (logs / "run.json").write_text(json.dumps(run))
    (logs / "state.json").write_text(json.dumps({"complete": True, "matched_start": ms}))
    prefix = {k: v[:n].copy() for k, v in done.items()}
    if edit_prefix:
        edit_prefix(prefix)
    part = _npz_bytes(step=np.arange(0, t2.STEPS[tag] + 1, t2.DE), **prefix)
    ions = rng.standard_normal((6, N)) if ions is None else ions
    ele = rng.standard_normal((3, N))
    work = _npz_bytes(step=np.int64(step), ions=ions, ele=ele, hist=np.array({"t": [1]}, dtype=object))
    state = {"header": {"config": config}, "matched_start": dict(ms), "paused_sha256": _sha(work),
             "diagnostics_partial_sha256": _sha(part)}
    if edit_state:
        edit_state(state)
    zbuf = io.BytesIO()
    with zipfile.ZipFile(zbuf, "w") as z:
        z.writestr("working.npz", work)
        z.writestr("diagnostics.partial.npz", part)
        z.writestr("state.json", json.dumps(state))
        z.writestr(f"start/initial-{arrays}.npz", initial)
    payload = zbuf.getvalue()
    chunks = [{"name": f"part{i:05d}.bin", "size": len(b), "sha256": _sha(b)}
              for i, b in enumerate(payload[j:j + CHUNK] for j in range(0, len(payload), CHUNK))]
    d = folder / tag
    d.mkdir(parents=True)
    stem = f"step{t2.STEPS[tag]:08d}"
    (d / f"{stem}.zip").write_bytes(payload)
    (d / f"{stem}.json").write_text(json.dumps({"version": 1, "step": t2.STEPS[tag], "tag": tag,
                                                "sha256": _sha(payload), "size": len(payload), "chunks": chunks}))
    return ions, ele, _sha(payload)


@pytest.mark.parametrize("tag", ["t194_seed1", "t198_seed1"])
def test_loads_matched_checkpoint(t2, tmp_path, tag):
    ions, ele, digest = build(tmp_path / "repo", tmp_path / "ck", tag, t2)
    run, i, e, dg = t2.load(tmp_path / "repo", tmp_path / "ck", tag)
    assert dg == digest and run["config"]["eta_e"] == t2.ETA_E[tag]
    assert np.array_equal(i, ions) and np.array_equal(e, ele)


def _flip(path, at):
    b = bytearray(path.read_bytes())
    b[at] ^= 1
    path.write_bytes(bytes(b))


def _bad_ions():
    a = np.zeros((6, N))
    a[0, 0] = np.nan
    return a


@pytest.mark.parametrize("kw", [
    dict(eta_e=0.25),
    dict(bad_series=True),
    dict(step=56550),
    dict(ions=_bad_ions()),
    dict(ions=np.zeros((5, N))),
    dict(edit_prefix=lambda p: p["work"].__setitem__((10, 0), 0.0)),
    dict(edit_prefix=lambda p: p.pop("source")),
    dict(edit_state=lambda s: s["matched_start"].__setitem__("ions_sha256", "b" * 64)),
    dict(edit_state=lambda s: s.__setitem__("paused_sha256", "0" * 64)),
])
def test_rejects_bad_data(t2, tmp_path, kw):
    build(tmp_path / "repo", tmp_path / "ck", "t194_seed1", t2, **kw)
    with pytest.raises(ValueError):
        t2.load(tmp_path / "repo", tmp_path / "ck", "t194_seed1")


def test_rejects_tampered_zip_and_unknown_tag(t2, tmp_path):
    build(tmp_path / "repo", tmp_path / "ck", "t198_seed1", t2)
    with pytest.raises(ValueError):
        t2.load(tmp_path / "repo", tmp_path / "ck", "t198_seed2")
    _flip(tmp_path / "ck" / "t198_seed1" / "step00056463.zip", 100)
    with pytest.raises(ValueError, match="hash"):
        t2.load(tmp_path / "repo", tmp_path / "ck", "t198_seed1")
