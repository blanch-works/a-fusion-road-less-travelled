"""T-194 paired A100 starts and archive boundaries. No simulation."""
import hashlib
import json
from pathlib import Path
from dataclasses import replace
import zipfile
import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def bridge(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path/"home"))
    monkeypatch.syspath_prepend(str(ROOT/"scripts"))
    monkeypatch.syspath_prepend(str(ROOT/"src"))
    import t194_bridge as b
    return b


@pytest.mark.parametrize("seed", [1, 2])
def test_control(bridge, seed):
    b = bridge
    saved = json.loads((ROOT/"findings/t190_donors.json").read_text())
    row = saved["configs"][str(seed)]
    cfg = b.B.BoxConfig(**row)
    cfg = replace(cfg, t_end=87000*cfg.dt)
    ref = dict(config=cfg.to_dict())
    src = {"src/opentrap/lhd_box2d.py": "a", "scripts/t191_diag.py": "b", "scripts/t191_counts.py": "c"}
    ms = dict(passed=True, experiment="T-193", seed=seed)
    low = dict(config=dict(cfg.to_dict(), n_ele=256*9216), seed=seed, complete=True,
               combo=f"seed{seed}_i512_e256", matched_start=ms, sources=src)
    b.validate_control(ref, low, cfg, src)
    for change in [dict(complete=False), dict(seed=3-seed), dict(matched_start=dict(ms, passed=False)),
                   dict(config=dict(low["config"], d=.4)), dict(config=cfg.to_dict()),
                   dict(sources={k:"x" for k in src})]:
        with pytest.raises(ValueError):
            b.validate_control(ref, dict(low, **change), cfg, src)


def test_hashes(bridge):
    b = bridge
    local = dict(ions_sha256="local i", electrons_sha256="local e", weights="w", ions="i",
                 ele="e", s="s", radius="r", nring="n", phase="p")
    ref = dict(hashes=local, weights_sha256="local w")
    low = dict(ions_sha256="cloud i", weights_sha256="cloud w", electrons_sha256="low e")
    h = dict(local, ions_sha256="cloud i", electrons_sha256="high e")
    matches = b.check_markers(h, "cloud w", ref, low)
    assert {k for k,v in matches.items() if not v} == {"ions_sha256","electrons_sha256"}
    for k in local:
        bad = dict(h)
        bad[k] = "low e" if k == "electrons_sha256" else "wrong"
        with pytest.raises(ValueError):
            b.check_markers(bad, "cloud w", ref, low)
    with pytest.raises(ValueError):
        b.check_markers(h, "altered w", ref, low)
    with pytest.raises(ValueError):
        b.check_markers({}, "cloud w", ref, low)


@pytest.mark.parametrize("err", [9e-6, 1e-5])
def test_field_boundary(bridge, err, monkeypatch):
    b = bridge
    def fake(self, box):
        self.record = dict(t169_relative=dict(phi=0., db=0., e=err))
    monkeypatch.setattr(b.CountStart, "verify", fake)
    start = object.__new__(b.High)
    start.matches = {}
    from types import SimpleNamespace
    start.checkpoints = SimpleNamespace(attach=lambda *_: None)
    if err < 1e-5:
        start.verify(None)
        assert start.record["gpu_vs_low"]["e"] == err and "t169_relative" not in start.record
    else:
        with pytest.raises(ValueError):
            start.verify(None)


@pytest.mark.parametrize("seed", [1,2])
def test_archive(bridge, seed):
    b = bridge
    import t194_bundle as bundle
    p = ROOT/f"logs/t194_seed{seed}_bundle.zip"
    if not p.exists():
        pytest.skip("requires prepared input archive")
    with zipfile.ZipFile(p) as z:
        assert z.testzip() is None
        ref = json.loads(z.read("reference.json"))
        assert set(z.namelist()) == {"cpu.npz", "reference.json", "src/opentrap/__init__.py",
                                     "scripts/t194_checkpoint.py"} | {
            f"{folder}/{name.replace('t193_bridge', 't194_bridge')}.py"
            for folder,names in bundle.pack.FILES.items() for name in names.split()}
        for name in z.namelist():
            if name.endswith(".py") and "__init__" not in name:
                assert z.read(name) == (ROOT/name).read_bytes()
        cfg = b.B.BoxConfig(**ref["config"])
        assert cfg.n_steps == 87000 and cfg.rng_seed == seed
        assert cfg.n_ion == cfg.n_ele == 512*9216
        assert ref["local_cpu"] == hashlib.sha256(z.read("cpu.npz")).hexdigest()
        high = json.loads((ROOT/"findings/t190_donors.json").read_text())["settings"][f"seed{seed}|m512"]
        for k in ("ions_sha256", "electrons_sha256"):
            assert ref["hashes"][k] == high[k]
