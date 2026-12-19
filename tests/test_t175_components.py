"""T-175 components supplement: synthetic records only (no real outputs, temporary OPENTRAP_HOME)."""
import importlib
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
MAG = {"A": (.1, .2), "B": (.3, .5), "I": (.15, .25), "E": (.2, .4)}      # (geb, qeb)


@pytest.fixture
def env(monkeypatch, tmp_path):
    monkeypatch.setenv("OPENTRAP_HOME", str(tmp_path / "home"))
    monkeypatch.syspath_prepend(str(HERE.parent / "scripts"))
    monkeypatch.syspath_prepend(str(HERE))
    comp = importlib.import_module("t175_components")
    sp = importlib.import_module("test_t175_species_score")
    return comp, comp.sc, sp


def control_path(sp, root, lab):
    return root / "logs" / "t145_series" / (sp.KEYS[lab].replace("|", "_") + ".npz")


def set_control(sp, root, lab, fn):
    p = control_path(sp, root, lab)
    with np.load(p) as f:
        z = {k: np.asarray(f[k]) for k in f.files}
    fn(z)
    np.savez(p, **z)


def add_mag(lab):
    def f(z):
        n = len(z["t"])
        z["geb"], z["qeb"] = np.full(n, MAG[lab][0]), np.full(n, MAG[lab][1])
    return f


def make(env, root, *, with_e=True, ramp=False, score=True, ion_only=False):
    comp, sc, sp = env
    sp.build_refs(sc, root)
    for lab in ("A", "B"):
        set_control(sp, root, lab, add_mag(lab))
    drift = {"keys": {}, "series_sha256": {}, "means": {}}
    for lab, name in sp.NAMES.items():
        drift["keys"][name] = sp.KEYS[lab]
        drift["series_sha256"][name] = hashlib.sha256(control_path(sp, root, lab).read_bytes()).hexdigest()
        drift["means"][name] = {q: {"magnetic": v} for q,v in zip(("ge","qe"),MAG[lab])}
    (root / "findings" / "t176_drift_split.json").write_text(json.dumps(drift))

    def mut(lab):
        def f(z):
            add_mag(lab)(z)
            if ramp and lab == "I":
                for j in range(8):
                    z["qe"][488 + 35 * j: 488 + 35 * (j + 1)] += .01 * j
        return f
    sp.write_run(sc, root, "I", 1.3, series_mut=mut("I"))
    if with_e:
        sp.write_run(sc, root, "E", 1.1, series_mut=mut("E"))
    if score:
        assert sc.main(["--root", str(root)] + (["--ion-only"] if ion_only else [])) == 0


def written(root):
    f = root / "findings"
    return [(f / n).exists() for n in ("t175_components.json", "t175_ion_components.json")]


def load(root, name="t175_components.json"):
    return json.loads((root / "findings" / name).read_text())


def test_signs_parts_and_closure(env, tmp_path):
    comp = env[0]
    make(env, tmp_path)
    assert comp.main(["--root", str(tmp_path)]) == 0
    assert written(tmp_path) == [True, False]
    out = load(tmp_path)
    p = out["primary"]
    m = p["means"]
    assert list(m["A"]) == ["D", "ge", "qe", "qi", "qe_minus_ge"]
    assert m["A"]["D"]["total"] == pytest.approx(3.75) and m["I"]["D"]["total"] == pytest.approx(4.875)
    assert m["B"]["qe"] == pytest.approx({"electric": 1.5, "magnetic": .5, "total": 2.0})
    assert m["E"]["ge"] == pytest.approx({"electric": .35, "magnetic": .2, "total": .55})
    assert m["I"]["qe_minus_ge"] == pytest.approx({"electric": .55, "magnetic": .1, "total": .65})
    c = p["contrasts"]
    assert c["qe"]["total"] == pytest.approx(dict(I_minus_A=.3, B_minus_A=1., E_minus_A=.1, B_minus_E=.9, B_minus_I=.7,
                                                  B_minus_I_minus_E_plus_A=.6, ion_equal_order_average=.6,
                                                  electron_equal_order_average=.4))
    assert c["qe"]["magnetic"] == pytest.approx(dict(I_minus_A=.05, B_minus_A=.3, E_minus_A=.2, B_minus_E=.1,
                                                     B_minus_I=.25, B_minus_I_minus_E_plus_A=.05,
                                                     ion_equal_order_average=.075, electron_equal_order_average=.225))
    assert c["qe_minus_ge"]["magnetic"]["I_minus_A"] == pytest.approx(0, abs=1e-14)
    assert c["qe_minus_ge"]["magnetic"]["B_minus_A"] == pytest.approx(.1)
    assert c["D"]["total"]["E_minus_A"] == pytest.approx(.375) and c["D"]["total"]["B_minus_I"] == pytest.approx(2.625)
    for q in ("ge", "qe", "qe_minus_ge"):
        for name, v in c[q]["total"].items():
            assert c[q]["electric"][name] + c[q]["magnetic"][name] == pytest.approx(v, abs=1e-12)
        for lab in "ABIE":
            assert p["closure_abs_residual"][lab][q] <= 1e-12
    s = out["secondary"]
    assert s["contrasts"]["qe"]["total"]["I_minus_A"] == pytest.approx(.3)
    assert all(w["n_samples_used"] % 8 == 0 for w in s["windows"].values())
    assert s["score_original_reference_mismatch"] is None
    assert out["saved_score"]["path"] == "findings/t175_species_score.json"
    assert out["archives"]["A"]["path"].startswith("logs/t145_series/")


def test_contrast_formula_independent(env):
    comp = env[0]
    m = {lab: {q: {"total": v} for q in comp.ORDER} for lab, v in (("A", 1.), ("B", 4.), ("I", 3.), ("E", 0.))}
    c = comp.contrasts(m, ("I", "E"))["qe"]["total"]
    assert c == dict(I_minus_A=2., B_minus_A=3., E_minus_A=-1., B_minus_E=4., B_minus_I=1.,
                     B_minus_I_minus_E_plus_A=2., ion_equal_order_average=3., electron_equal_order_average=0.)
    assert set(comp.contrasts(m, ("I",))["D"]["total"]) == {"I_minus_A", "B_minus_A"}


def test_dropped_span_sensitivity(env, tmp_path):
    comp = env[0]
    make(env, tmp_path, ramp=True)
    assert comp.main(["--root", str(tmp_path)]) == 0
    p = load(tmp_path)["primary"]
    assert p["contrasts"]["qe"]["total"]["I_minus_A"] == pytest.approx(.335)
    s = p["window_sensitivity"]["contrasts"]
    assert set(s) == {"D", "qe", "qe_minus_ge"}
    r = s["qe"]["I_minus_A"]
    assert (r["min"], r["max"]) == pytest.approx((.33, .34))
    assert r["by_dropped_span"] == pytest.approx([.3 + .01 * (28 - j) / 7 for j in range(8)])
    assert s["qe_minus_ge"]["I_minus_A"]["max"] == pytest.approx(.15 + .04)
    d = s["D"]["I_minus_A"]
    assert d["min"] == pytest.approx(d["max"]) == pytest.approx(1.125)
    assert s["qe"]["B_minus_A"]["min"] == pytest.approx(1.0)


def test_ion_only_mode(env, tmp_path):
    comp = env[0]
    make(env, tmp_path, with_e=False, ion_only=True)
    assert comp.main(["--root", str(tmp_path)]) == 2
    assert written(tmp_path) == [False, False]
    assert comp.main(["--root", str(tmp_path), "--ion-only"]) == 0
    assert written(tmp_path) == [False, True]
    out = load(tmp_path, "t175_ion_components.json")
    assert out["interim_ion_only"] is True and set(out["primary"]["means"]) == {"A", "B", "I"}
    assert set(out["primary"]["contrasts"]["qe"]["electric"]) == {"I_minus_A", "B_minus_A"}
    assert out["saved_score"]["path"] == "findings/t175_ion_only.json"


def test_needs_saved_score(env, tmp_path):
    comp = env[0]
    make(env, tmp_path, score=False)
    assert comp.main(["--root", str(tmp_path)]) == 2
    assert comp.main(["--root", str(tmp_path), "--ion-only"]) == 2
    assert written(tmp_path) == [False, False]


def test_ion_only_score_does_not_serve_default(env, tmp_path):
    comp = env[0]
    make(env, tmp_path, ion_only=True)
    assert comp.main(["--root", str(tmp_path)]) == 2
    assert comp.main(["--root", str(tmp_path), "--ion-only"]) == 0


def _bump(path, factor=1 + 1e-9):
    def f(j):
        *head, last = path
        for k in head:
            j = j[k]
        j[last] = j[last] * factor if isinstance(j[last], float) else factor
    return f


@pytest.mark.parametrize("mut", [
    _bump(["primary", "means", "I", "qe"]),
    _bump(["primary", "means", "A", "D"]),
    _bump(["secondary", "posts", "E", "qe_minus_ge"]),
    _bump(["secondary", "original_reference_checks", "B", "recomputed_post", "qi"]),
    _bump(["runs", "I", "series_sha256"], "0" * 64),
    _bump(["interim_ion_only"], True),
])
def test_saved_score_mismatch_refused(env, tmp_path, mut):
    comp = env[0]
    make(env, tmp_path)
    p = tmp_path / "findings" / "t175_species_score.json"
    j = json.loads(p.read_text())
    mut(j)
    p.write_text(json.dumps(j))
    assert comp.main(["--root", str(tmp_path)]) == 2
    assert written(tmp_path) == [False, False]


def _nan_at(i, key="geb"):
    def f(z):
        z[key] = z[key].astype(float)
        z[key][i] = np.nan
    return f


@pytest.mark.parametrize("lab, fn", [
    ("A", lambda z: z.pop("geb")),
    ("B", lambda z: z.pop("qeb")),
    ("A", _nan_at(600)),                  # in the primary span
    ("B", lambda z: z["qeb"].__setitem__(slice(488, 490), [.4, .6])),  # same mean, wrong archive
    ("B", _nan_at(790, "qeb")),           # in the post window only
    ("A", lambda z: z.__setitem__("geb", z["geb"][:-1])),
    ("B", lambda z: z.__setitem__("qeb", np.full((len(z["t"]), 2), .5))),
])
def test_control_magnetic_inputs_refused(env, tmp_path, lab, fn):
    comp = env[0]
    _, _, sp = env
    make(env, tmp_path)
    set_control(sp, tmp_path, lab, fn)
    assert comp.main(["--root", str(tmp_path)]) == 2
    assert written(tmp_path) == [False, False]


@pytest.mark.parametrize("key", ["ge", "qi", "t", "geb"])
@pytest.mark.parametrize("lab", ["A", "I"])
def test_raw_input_mismatch_refused(env, tmp_path, monkeypatch, key, lab):
    comp = env[0]
    make(env, tmp_path)
    orig = comp.read_archive
    target = "t145_series" if lab == "A" else "i256_e128"

    def perturbed(path):
        a, d = orig(path)
        if target in str(path):
            a[key] = a[key] + 1e-9
        return a, d
    monkeypatch.setattr(comp, "read_archive", perturbed)
    assert comp.main(["--root", str(tmp_path)]) == 2
    assert written(tmp_path) == [False, False]


def test_t175_series_replaced_refused(env, tmp_path):
    comp = env[0]
    make(env, tmp_path)
    d = tmp_path / "logs" / "t175" / "i256_e128"
    with np.load(d / "series.npz") as f:
        z = {k: np.asarray(f[k]) for k in f.files}
    z["geb"] = z["geb"] * 2
    np.savez(d / "series.npz", **z)
    assert comp.main(["--root", str(tmp_path)]) == 2
    assert written(tmp_path) == [False, False]


def test_cell_means_reject_nonfinite_and_close(env):
    comp = env[0]
    n = 40
    rng = np.random.default_rng(0)
    a = {k: rng.normal(size=n) for k in comp.KEYS}
    m, r = comp.cell_means(a, np.arange(n), "X")
    for q in ("ge", "qe", "qe_minus_ge"):
        assert m[q]["electric"] + m[q]["magnetic"] == pytest.approx(m[q]["total"], abs=1e-14)
    assert m["qe_minus_ge"]["total"] == pytest.approx(m["qe"]["total"] - m["ge"]["total"], abs=1e-14)
    assert m["D"]["total"] == pytest.approx(np.mean(a["gi"] + a["ge"]) / .4)
    a["qeb"][3] = np.inf
    with pytest.raises(comp.Invalid):
        comp.cell_means(a, np.arange(n), "X")
    m2, _ = comp.cell_means(a, np.arange(4, n), "X")
    assert np.isfinite(m2["qe"]["magnetic"])
