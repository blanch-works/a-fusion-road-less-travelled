from pathlib import Path
import numpy as np
import pytest


@pytest.fixture
def m(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    import t212_mms_flow
    return t212_mms_flow


def test_geometry(m):
    b = np.array([[0., 4., 3.]])
    np.testing.assert_allclose(m.perpendicular(b*3, b), 0., atol=1e-13)
    v = np.array([[7., 3., -4.]])
    np.testing.assert_allclose(m.perpendicular(v+b, b), v)
    with pytest.raises(ValueError):
        m.perpendicular(v, b*0)


@pytest.mark.parametrize("sign", [-1, 1])
def test_delay_and_sign(m, sign):
    rows = []
    t = 27+np.arange(1200)*.0075
    for delay in m.DELAYS:
        phase = t-delay
        dn = np.cos(2*np.pi*14*phase)*np.exp(-((phase-32)/.45)**2)
        v = np.zeros((len(t), 3))
        v[:, 0] = sign*100*dn
        b = np.zeros_like(v)
        b[:, 1] = 1
        rows.append(dict(ner=(t, 10+dn), ne=(t[::4], np.full(300, 10.)),
                         Ver=(t, v), Bxyz=(t, b)))
    clock, y, n = m.flow(rows)
    np.testing.assert_allclose(n, 10., atol=1e-9)
    peak = np.argmax(abs(y))
    assert abs(clock[peak]-32) < .04 and 3.0 < sign*y[peak] < 4.6
    assert abs(y[peak]) > np.max(abs(m.flow(rows, [0]*4)[1]))
    with pytest.raises(ValueError):
        m.flow(rows[:-1])


def test_hash(m, tmp_path):
    p = tmp_path/"fake"
    p.write_bytes(b"bad archive")
    with pytest.raises(ValueError):
        m.read(p)
