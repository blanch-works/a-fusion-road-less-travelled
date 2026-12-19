"""Analytic checks of the matched-age omissions."""
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def summarize(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    from t209_blocks import summaries
    return summaries


def test_blocks(summarize):
    # Unequal fluxes distinguish a ratio of means from an average of ratios.
    g = np.arange(344, dtype=float) + 1
    q, p, a = 3*g+5, 2*g, -g
    z = summarize(q, g, p, a)
    for j in range(9):
        keep = np.arange(344)//43 != j-1
        assert z["qe_plus_particle"][j] == pytest.approx(np.mean((q+p)[keep]))
        assert z["qe_plus_anchor"][j] == pytest.approx(np.mean((q+a)[keep]))
        assert z["qe_minus_ge_over_ge"][j] == pytest.approx(sum((q-g)[keep])/sum(g[keep]))


def test_bad_window(summarize):
    a = np.ones(344)
    for b in (a[:-1], a*np.nan, np.r_[np.ones(43), np.zeros(301)]):
        with pytest.raises(ValueError):
            summarize(a, b, a, a)
