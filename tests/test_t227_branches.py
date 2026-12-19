from pathlib import Path
import pytest


def test_branch_choice(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    import t227_branches as m
    def sample(d, ee, ei, length, mode):
        return dict(m=mode, k=mode, roots=[dict(gamma=.001, selected=True),
                    dict(gamma=.01+.01*ee+(.09 if mode == 48 else 0), selected=False)])
    monkeypatch.setattr(m.lattice, "sample", sample)
    monkeypatch.setattr(m, "check", lambda *args: True)
    out = m.calculate()
    assert out["results"]["J"]["strip"]["peak"]["m"] == 48
    assert out["results"]["J"]["strip"]["max_through_32"] == .01
    assert out["forecasts"] == dict(small=False,strip=False,split=True)


def test_independent_root(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    import t227_branches as m
    root = dict(frame=-1.4257413215599797,gamma=.012679903311538628)
    assert m.check(0., .5, 6.62679700366597, root)["shift"] < 1e-5
    with pytest.raises(ArithmeticError):
        m.check(0., .5, 6.62679700366597, dict(root, gamma=.013))
