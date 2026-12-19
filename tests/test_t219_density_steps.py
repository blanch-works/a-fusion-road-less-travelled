"""T-219. Synthetic same-device path and two-clock checks in a temporary lab."""
import numpy as np
import pytest

from test_t210_score import build, mod


def test_orientation_and_units(mod):
    import t219_density_steps as ds
    row = ds.split(100, 64, 72)
    assert row["flat_over_high"] == .64
    assert row["mixed_over_flat"] == 1.125
    assert row["mixed_over_high"] == .72
    assert row["density_log_slope"] == pytest.approx(2)
    assert row["flat_minus_high"] == -36 and row["mixed_minus_flat"] == 8
    for invalid in [0, -1, np.inf, np.nan]:
        with pytest.raises(ValueError):
            ds.split(100, invalid, 72)


def test_age_gates_and_ties(mod):
    import t219_density_steps as ds
    t, w = np.arange(1001)*.3, np.ones(1001)
    w[100] = w[105] = 2000.
    peak, span = ds.windows(t, w)
    assert peak == 100 and span["age"] == list(range(200, 528))
    assert list(span["fixed"]) == list(range(488, 768))
    w[900] = 3000.
    with pytest.raises(ValueError):
        ds.windows(t, w)
    with pytest.raises(ValueError):
        ds.windows(t, w**.1)


def test_archive_chain(mod, tmp_path):
    import t219_density_steps as ds
    build(mod, tmp_path, seed=2)
    assert mod.main(["--root", str(tmp_path), "--seed", "2"]) == 0
    report = ds.score(tmp_path, 2)
    for clock in ("fixed", "age"):
        assert report[clock]["qe"]["mixed_over_high"] == pytest.approx(.7)
        assert report[clock]["qe"]["mixed_over_flat"] == pytest.approx(1.3)
    saved = tmp_path/"findings/t210_seed2.json"
    saved.write_text("{}")
    with pytest.raises(ValueError, match="saved T-210"):
        ds.score(tmp_path, 2)
