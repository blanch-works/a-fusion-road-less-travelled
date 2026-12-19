"""GPU slot only. Tiny Warp compile and distribution test, no campaign records."""
from pathlib import Path
import numpy as np


def test_killed_paths(tmp_path, monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME",str(tmp_path/"home"))
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"))
    import t271_paths as paths
    import t271_mirror as model
    paths.verify_rng("cuda:0")
    for sp in model.MASS:
        case = (sp, 5., 2.)
        hit, v = paths.sample(*case, 256, 190, lambda:None, duration=1)
        assert abs((hit==0).mean()-model.initial_loss(*case[1:])) < .003
        assert np.any(hit>0) and np.any(hit<0)
        energy = v[:,2]**2-4*(v[:,0]**2+v[:,1]**2)
        assert np.all(energy[hit>=0] >= 2-2e-5)
        assert np.all(energy[hit<0] < 2+2e-5)
