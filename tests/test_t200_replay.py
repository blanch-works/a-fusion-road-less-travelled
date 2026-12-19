import numpy as np
import pytest


def test_restore_and_clocks(tmp_path, monkeypatch):
    from pathlib import Path
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    import t200_replay as d
    ref = {k: np.array([v]) for k,v in zip(d.FLUX+d.MOMENTS, np.linspace(-.02,.02,11))}
    for key in ref:
        altered = {k:v.copy() for k,v in ref.items()}
        altered[key][0] += 1e-10
        d.compare_start(altered,ref)
        for bad in [1e-4, np.nan, np.inf]:
            altered[key][0] = bad
            with pytest.raises(ValueError):
                d.compare_start(altered,ref)
    for tag,r in d.ARMS:
        i = d.STEPS[tag]
        grid = np.arange((d.LAST-i)*r+1)/r+i
        np.testing.assert_array_equal(grid[(d.FIRST-i)*r::87*r], np.arange(56637,58378,87))
