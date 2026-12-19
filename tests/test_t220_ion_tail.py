"""T-220 synthetic spans and saved result integrity in a temporary lab."""
import json

import numpy as np
import pytest

from test_t218_ion import make, mod


def test_windows(mod, tmp_path):
    import t220_ion_tail as tail

    make(mod, tmp_path, peak=990)
    assert tail.t218_score.main(tmp_path) == 0
    result = tail.analyse(tmp_path)
    assert result["age"]["samples_inclusive"] == [1095, 1438]
    assert result["tail"]["samples_inclusive"] == [1657, 2000]
    source = tmp_path / "logs/t214/seed2"
    with np.load(source / "series.npz") as s, np.load(source / "diagnostics.npz") as d:
        for ion in ("particle", "anchor"):
            blocks = (s["qe"][-344:] + d[ion][-344:]).reshape(8, 43).mean(axis=1)
            np.testing.assert_allclose([b["S_" + ion] for b in result["tail"]["blocks"]], blocks)
    saved = tmp_path / "findings/t218_seed2.json"
    changed = json.loads(saved.read_bytes())
    changed["primary"]["arms"]["W"]["energy"]["S_particle"] *= 2
    saved.write_text(json.dumps(changed))
    with pytest.raises(ValueError, match="T-218 changed"):
        tail.analyse(tmp_path)


def test_overlap(mod, tmp_path):
    import t220_ion_tail as tail

    make(mod, tmp_path, peak=1300)
    assert tail.t218_score.main(tmp_path) == 0
    with pytest.raises(ValueError, match="overlap"):
        tail.analyse(tmp_path)


def test_block_edges(mod):
    import t220_ion_tail as tail

    a = {"t": np.arange(345), "v": np.zeros(345)}
    a["v"][[0, 1, 43, 44, 344]] = [99, 1, 2, 4, 8]
    summary = tail.window(a, 1)
    assert summary["means"]["v"] == pytest.approx(15/344)
    np.testing.assert_allclose([b["v"]*43 for b in summary["blocks"]], [3, 4, 0, 0, 0, 0, 0, 8])
    with pytest.raises(ValueError, match="incomplete"):
        tail.window(a, 2)
