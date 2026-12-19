"""T-291 masks, streams, sealing and path sharing across mask lists. GPU slot only; no campaign records."""
from pathlib import Path
import math
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def mod():
    import os
    import sys
    import tempfile
    os.environ["OPENTRAP_HOME"] = tempfile.mkdtemp()
    sys.path.insert(0, str(ROOT/"scripts"))
    import t291_alpha_masks
    return t291_alpha_masks


def test_masks_and_regression_mask(mod):
    ta = mod.ta
    old = [mk for mk in ta.MASKS if mk["name"] == "x6_Rp0.83"][0]
    reg = [mk for mk in mod.MASKS if mk["name"] == mod.REG][0]
    assert (reg["chi"], reg["rt"], reg["rp"]) == (old["chi"], old["rt"], old["rp"]) == (12., 5., .83)
    for j, mk in enumerate(mod.MASKS):
        assert -1 <= mk["parent"] < j
        assert mod.CHOKE/mod.FIELD[mk["name"]] == pytest.approx(mk["rt"])
    # Exact nesting on a dense random sample (host FP64): each mask inside every listed superset.
    V = np.random.default_rng(5).normal(size=(300000, 3))*5
    L = ta.lost_host(V, mod.MASKS)
    idx = {mk["name"]: j for j, mk in enumerate(mod.MASKS)}
    for sub, sups in mod.SUPERSETS.items():
        for sup in sups:
            assert not np.any(L[:, idx[sub]] & ~L[:, idx[sup]])
    for j, mk in enumerate(mod.MASKS):
        if mk["parent"] >= 0:
            assert not np.any(L[:, j] & ~L[:, mk["parent"]])


def test_prompt_is_the_throat_cone(mod):
    y = mod.ta.E_MONO/mod.ta.T_KEV
    for mk in mod.MASKS:
        p = float(mod.ta.prompt_probability(y, mk["chi"], mk["rt"], mk["rp"]))
        assert p == pytest.approx(1-math.sqrt(1-1/mk["rt"]), rel=1e-14)


def test_streams(mod):
    for b in range(4):
        assert mod.stream("gate", b) == mod.ta.stream_of("open", b) == 2_760_000+b
        assert mod.stream("prod", b) == 2_910_000+b
    with pytest.raises(ValueError):
        mod.stream("prod", 4)
    assert len(mod.keys()) == len(set(mod.keys())) == 24


def test_sealed_and_identity(mod):
    assert mod.sealed()["passed"]
    assert isinstance(mod.compute_identity(), str)


def test_mask_gate(mod):
    g, ok = mod.gate_masks()
    assert ok and g["random_mismatches_off_ties"] == 0 and g["nesting_violations"] == 0


def test_path_sharing_across_mask_lists(mod):
    """The regression mask's records do not depend on which other masks share the path."""
    ta = mod.ta
    s = ta.stream_of("open", 0)
    U0, y0, _ = ta.SOURCES["mono3520"](s, 4096)
    outs = []
    for masks, name in ((ta.MASKS, "x6_Rp0.83"), (mod.MASKS, mod.REG)):
        prompt = ta.lost_host(U0, masks)
        out = ta.run_paths(U0, prompt.astype(np.int32), s, 256, ta.HORIZON, lambda: None, masks=masks)
        j = [mk["name"] for mk in masks].index(name)
        outs.append({k: out[k][:, j] for k in ("status", "step", "ystop", "resid")} |
                    {"snap": out["snap"][:, 4*j:4*j+4]})
    for k in outs[0]:
        assert np.array_equal(outs[0][k], outs[1][k]), k
    assert np.all(outs[0]["status"] != 0)
