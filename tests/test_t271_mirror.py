"""No production writes. Run the GPU smoke separately under the GPU launcher."""
from pathlib import Path
import numpy as np
import pytest


@pytest.fixture
def model(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path/"home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    import t271_mirror
    return t271_mirror


def test_cone_and_equilibrium(model):
    from scipy.integrate import quad
    for r in (2.5,5.,7.5):
        x = 113/30
        expected = quad(lambda u: 2*np.exp(-u*u)*(1-np.exp((x-u*u)/(r-1)))/np.sqrt(np.pi),
                        np.sqrt(x), np.inf)[0]
        assert model.initial_loss(r,x) == pytest.approx(expected, abs=1e-10)
    case = model.CASES["design_T"]
    K, v, loss = model.operator(case, (36,48,5.,8), closed=True)
    assert loss == pytest.approx(0.)
    np.testing.assert_allclose(K@v, 0., atol=1e-10)
    assert (K-K.T).nnz == 0
    K, v, loss = model.operator(case, model.MESH[0])
    assert abs(loss-model.initial_loss(*case[1:])) < .0003
    assert v @ (K@v) > 0


def test_transport_coefficients(model):
    from t271_paths import coefficients, RES
    from opentrap import minority_ql as q
    import estimate_stage3a_axial_potential as a
    for sp, m in model.MASS.items():
        i = np.array([2,64,512,1024,1750,4096])
        u = i/RES
        c,b = model.diffusion(u,sp)
        table = coefficients(sp)[i]
        np.testing.assert_allclose(table[:,1:].T, [c,b], rtol=2e-6)
        drift = 0.
        for mb in model.MASS.values():
            psi = q.chandrasekhar(u**2*mb/m)[0]
            drift += .5*(1+m/mb)*psi/u**3
        np.testing.assert_allclose(table[:,0], drift, rtol=2e-6)
        drag = sum(m/mb for mb in model.MASS.values())/2
        assert model.cohen(*model.CASES["design_"+sp]) == pytest.approx(
            a.pastukhov_time(1/drag, .5/drag, 5., 113/30))


def test_lifetime_and_budget(model):
    for tau in (50.,400.):
        assert model.lifetime(np.exp(-np.array(model.TIMES)/tau)) == pytest.approx(tau)
    with pytest.raises(ValueError):
        model.lifetime([1.,.9,.95,.8])
    cases = model.sensitivity()
    for k in cases["1.0"]:
        assert cases["0.6"][k] < cases["1.0"][k] < cases["1.4"][k]


def test_seal_and_gate(model, tmp_path):
    import c17_batches as io
    from t272_modes import compare
    p = tmp_path/"unit.json"
    io.commit(p,b"a")
    io.commit(p,b"a")
    with pytest.raises(ValueError):
        io.commit(p,b"b")
    rows = [dict(m=m,roots=[dict(gamma=.5)]) for m in range(1,5)]
    rows.append(dict(m=21,roots=[dict(gamma=1.)]))
    assert compare(rows)["competitive"]
    rows[-1]["roots"][0]["gamma"] = 1.01
    assert not compare(rows)["competitive"]
