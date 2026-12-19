"""Matched controls and the actual two-stream marker load, in miniature."""
from dataclasses import replace
import json
import pytest
from test_t198_gradient import cfg, g


@pytest.fixture
def v(g):
    import t199_gradient
    return t199_gradient


@pytest.mark.parametrize("seed", (1, 2))
def test_load(v, cfg, seed):
    control = replace(cfg, rng_seed=seed)
    low, high, c = v.configs(control)
    assert c.to_dict() == dict(low.to_dict(), eta_e=.5)
    assert c.to_dict() == dict(high.to_dict(), n_ele=256*9216)
    assert c.kappa_b == high.kappa_b == .1875
    low, high, c = [replace(x, n_ion=512, n_ele=n) for x, n in ((low,256),(high,512),(c,256))]
    f = v.warm.fields
    a = v.flat.donor.load(low, lambda: None)
    b = v.flat.B.load_markers(high)
    u = b["ions"]
    r = v.warm.recipe
    u[4] = r.prescribed_weights(u[0], u[1], c.lx, c.ly, r.mode_recipe(), r.AMP, lambda: None)
    def data(m):
        return dict(ions_sha256=f.sha(m["ions"]), electrons_sha256=v.warm.donor.electron_sha(m),
                    weights_sha256=f.sha(m["ions"][4]))
    l, h = data(a), data(b)
    h["reference_ions_sha256"] = l["ions_sha256"]
    obj = v.Gradient.__new__(v.Gradient)
    obj.cfg, obj.original_cfg, obj.low, obj.high_start = c, low, l, h
    obj.pause = lambda: False
    markers = v.flat.B.load_markers(c)
    obj.prepare(markers)
    assert obj.original == l["ions_sha256"]
    assert obj.error < 1e-12
    assert obj.high["ions_sha256"] == h["ions_sha256"]
    assert obj.expected_e == l["electrons_sha256"] != h["electrons_sha256"]
    for rec in (l, h):
        for key in rec:
            old = rec[key]
            rec[key] = "0"*64 if key != "electrons_sha256" else l["electrons_sha256"]
            if rec is l and key == "electrons_sha256":
                rec[key] = h["electrons_sha256"]
            with pytest.raises(ValueError):
                v.check_load(markers, low, l, h)
            rec[key] = old
    markers["ele"][2,0] = .1
    with pytest.raises(ValueError):
        v.check_load(markers, low, l, h)


@pytest.mark.parametrize("which", [0, 1])
def test_control_integrity(v, cfg, tmp_path, which):
    test = ("T-193", "T-198")[which]
    c = v.configs(cfg)[which]
    files = {k:k for k in ("src/opentrap/lhd_box2d.py", "scripts/t191_diag.py", "scripts/t191_counts.py")}
    ms = dict(ion_ppc=512, electron_ppc=c.n_ele//9216, seed=1, passed=True, experiment=test)
    m = dict(config=c.to_dict(), sources=files, matched_start=ms, seed=1, complete=True)
    for key in ("diagnostics", "series"):
        p = tmp_path/f"{key}.npz"
        p.write_bytes(key.encode())
        m[key+"_sha256"] = v.sha(p)
    (tmp_path/"platform.json").write_text(json.dumps(dict(test=test, versions={}, sources=files)))
    (tmp_path/"run.json").write_text(json.dumps(m))
    assert v.control(tmp_path, test, c, {}, files) == ms
    for tag, params, versions, src in [(test, c, {"bad": 1}, files), ("bad", c, {}, files),
                                       (test, replace(c, d=.13), {}, files),
                                       (test, c, {}, dict(files, **{"scripts/t191_diag.py":"wrong"}))]:
        with pytest.raises(ValueError):
            v.control(tmp_path, tag, params, versions, src)
    (tmp_path/"diagnostics.npz").write_bytes(b"tampered")
    with pytest.raises(ValueError):
        v.control(tmp_path, test, c, {}, files)
