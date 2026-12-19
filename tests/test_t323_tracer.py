"""T-323 per-particle tracer: the push-kernel rewrite on every T-293-derived source, and the lim columns."""
import importlib
import re
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
HOST_MARK = "# ---------------------------------------------------------------- host driver\n"


@pytest.fixture(scope="module")
def t():
    sys.path.insert(0, str(ROOT/"scripts"))
    return importlib.import_module("t323_tracer")


def sources():
    sys.path.insert(0, str(ROOT/"scripts"))
    t9 = importlib.import_module("t309_resonance")
    t14 = importlib.import_module("t314_return_transport")
    import json
    pl = json.loads(t14.PLAN.read_bytes())
    band = (pl["band"]["lam_lo"], pl["band"]["lam_hi"])
    return {"sealed": (ROOT/"scripts/t293_orbits.py").read_text(encoding="utf-8"),
            "t309_log": t9.patched_source("log"), "t309_r4": t9.patched_source("r4"),
            "t314_old": t14.patched_source("old", "linear"), "t314_new_r4": t14.patched_source("new", "r4", band)}


def push_body(src):
    h = src.index("def push(")
    b = src.index("    i = wp.tid()\n", h)
    return src[b:src.index(HOST_MARK, b)]


@pytest.mark.parametrize("name", ["sealed", "t309_log", "t309_r4", "t314_old", "t314_new_r4"])
def test_rewrite(t, name):
    src = sources()[name]
    new = t.per_particle(src)
    body = push_body(new)
    for tok in ("dt", "nu_pk", "fac", "stream"):
        assert not re.search(rf"\b{tok}\b", body), tok
    assert body.count("philox(pidx, j*pfac+qq, pstream, 0)") == 1
    assert body.count("        if j >= pjmax:\n            break\n") == 1
    for c, v in ((4, "pdt"), (5, "pnu"), (6, "pstream"), (7, "pidx"), (8, "pjmax"), (9, "pfac")):
        assert re.search(rf"\b{v} = (int\()?lim\[i, {c}\]", body)
    # outside the push body the source is unchanged, and the body differs only by the renames and insertions
    h = src.index("def push(")
    assert new[:src.index("    i = wp.tid()\n", h)] == src[:src.index("    i = wp.tid()\n", h)]
    assert new[new.index(HOST_MARK):] == src[src.index(HOST_MARK):]
    old = push_body(src)
    back = re.sub(r"\bpdt\b", "dt", body)
    back = re.sub(r"\bpnu\b", "nu_pk", back)
    back = re.sub(r"\bpfac\b", "fac", back).replace("philox(pidx, j*fac+qq, pstream, 0)", "philox(i, j*fac+qq, stream, 0)")
    back = back.replace("        if j >= pjmax:\n            break\n", "")
    back = re.sub(r"    (dt|nu_pk|pstream|pidx|pjmax|fac) = (int\()?lim\[i, \d\]\)?\n", "", back)
    assert back == old
    compile(new, name, "exec")


def test_rewrite_refuses_twice(t):
    once = t.per_particle(sources()["sealed"])
    with pytest.raises(ValueError):
        t.per_particle(once)


def test_lim_columns(t):
    L1 = np.arange(12.).reshape(3, 4)
    L2 = -np.arange(8.).reshape(2, 4)
    X = t.lim_columns([L1, L2], [1e-7, 2e-7], [40., 30.], [2933200, 2933201], [100, 70], [1, 2])
    assert X.shape == (5, t.LIM_COLS)
    assert np.array_equal(X[:3, :4], L1) and np.array_equal(X[3:, :4], L2)
    assert list(X[:, t.COL["pidx"]]) == [0, 1, 2, 0, 1]
    assert list(X[:, t.COL["stream"]]) == [2933200]*3+[2933201]*2
    assert list(X[:, t.COL["jmax"]]) == [100]*3+[70]*2
    assert list(X[:, t.COL["fac"]]) == [1]*3+[2]*2
    assert X[0, t.COL["dt"]] == 1e-7 and X[4, t.COL["nu"]] == 30.
    with pytest.raises(ValueError):
        t.lim_columns([L1], [1e-7], [40.], [2933200.5], [100], [1])
