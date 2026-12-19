"""T-159. Units, signs and missing event pairs."""
import numpy as np
import pytest

from scripts.t159_graham_scale import lengths_km, summarise


def test_velocity_units_and_sign():
    np.testing.assert_allclose(lengths_km([1e9, 1e9], [-20, 20]), [50, -50])
    with pytest.raises(ValueError):
        lengths_km([1e9], [0])


def test_missing_diffusion_keeps_time_alignment():
    table = summarise({"datetime": np.array(["A", "B", "C"]), "Dperp": np.array([1e9, np.nan, 2e9]),
                       "VNanom": np.array([-20, -35, -20])})
    assert table["count"] == 3 and table["finite_pairs"] == 2
    assert table["unpaired_utc"] == ["B"]
    assert table["Ln_km_by_utc"] == {"A": 50., "C": 100.}
    assert table["Ln_km_min_q1_median_q3_max"][2] == 75.
