"""Replay-root switch (scripts/replay_roots.py): CPU only, imports no driver (most load Warp at import time).

Module-level paths are read from the driver sources with a small static evaluator, so nothing here can start a kernel.
"""
import ast
import hashlib
import json
import sys
from pathlib import Path, PurePath

import pytest

SCRIPTS = Path(__file__).resolve().parents[1]/"scripts"
sys.path.insert(0, str(SCRIPTS))
import replay_roots as RR  # noqa: E402

# Driver sources at 845598a, before this switch: the runner must leave every one byte-identical, since sealed checks
# (t297 against T-291, t304 code identity, t298's prefix check) hash these bytes.
HEAD = {
    "t291_alpha_masks": "24235ed4459ca826d0d81f8b9f04fc6a894e89030fc6f0c6aee62a0425c3ac28",
    "t276_alpha": "d890d2f91f66f5886dc2620e0f13d8835141674c634e3da87e65e8e246807747",
    "t276_score": "210582826fcac11e7803a3153214534ebda877eceeef53dc85b1fbf4565c71b3",
    "t331_hill_spin": "8fdf7c617bb60461f871de924365862d9c9a74b9e11a0f68f65774d85306bae8",
    "t311_alpha_dwell": "7a9a37640bc35bc1ccc1c4f6576f1cbcd01b3338a761e6d29b00b71f9a204a71",
    "t311_score": "a0c698065c42cab5fe0534b32d936a3de64b6b04b214df4f1dfcf7233d831819",
    "t308_selective": "64d9dd49335f53e9238964525d64caf5e93bf37edd234cf12d48f146b53cf269",
    "t308_score": "38af14412940c5d3951e6635f7661049d8e0a4705dedf364ef847eee2efec536",
    "t322_charge": "6db056c218970ecf9145b48c359ef42778afed25f38098320bf67f27e7941d71",
    "t322_score": "e03ae662b20f9e7819826cfa9f8d82d8a817e03154e3fab8b0ae2ae201aa8d09",
    "t314_return_transport": "24d4aaaee1d07fc3f9c1f9d0abfab6faa58fb042f9cd9d73de8b767c44c080d6",
    "t314_score": "f02cdea925cb2df49fbbfa3581807a3003b7bb4b4ba04463d9e49f16fe99bd91",
    "t347_straight_throat": "7c4731e4b5d8f661594777e199991d1c76f604f97897a8518943c8879c5745dd",
    "t287_electrons": "fac1d2bd74672ed68c53c0440fe0884e4a02e58df9c81f3b27c3f995e6dd2904",
    "t287_score": "ebbbb47327bc42ee281917fa0739ebe154fa1f4d8c62b838991e71894c205263",
    "t298_pump_profile": "6405cfb45a8f28b891f2e8c4ccc2891a6bb49bc4d6030341ea689bcd012b8564",
    "t298_gates": "1dcc395dbc2dc049df955e1346071bdb666b24e9b6885015ce14a6e24b30c9ff",
    "t298_score": "8bc2cf358d0a88ac07dbff37210e5df9e547f2182f15695fa9c6a12a707abcf9",
    "t344_ash_sieve": "104cb65038fe9b2ecfcb8347ebd9e7acebaef8e025586d4be6995614aeda2182",
    "t309_resonance": "da647c653c7480d09915377ac826e019de4703cd9cc648e146e5faaae4d84f1c",
    "t323_tracer": "fcb9f3801ed7a1931a892bdd4c45d704ea55ab359d8f000bec8c4c71542a7562",
}
MODULES = sorted({n for _, names in RR.JOBS.values() for n in names})
# Fixed references to other tests' archives that must stay where they are (manifest, per job).
FIXED = {("t291_alpha_masks", "T276"): "findings/t276_alpha.json", ("t291_alpha_masks", "T276_UNITS"): "logs/t276/units",
         ("t311_alpha_dwell", "CALIB"): "logs/t307/calib", ("t308_selective", "T304_UNITS"): "logs/t304/units",
         ("t322_charge", "T304_UNITS"): "logs/t304/units", ("t314_return_transport", "T312"):
         "findings/t312_return_geometry.json", ("t276_score", "T275"): "findings/t275_closure.json",
         ("t287_score", "T283"): "findings/t283_budget.json"}


def _ev(n, env):
    if isinstance(n, ast.Constant) and isinstance(n.value, str):
        return n.value
    if isinstance(n, ast.Name):
        return env.get(n.id)
    if isinstance(n, ast.Attribute) and n.attr == "ROOT":               # t14.ROOT, C.ROOT
        return RR.ROOT
    if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Div):
        a, b = _ev(n.left, env), _ev(n.right, env)
        return a/b if isinstance(a, PurePath) and isinstance(b, str) else None
    if isinstance(n, ast.Call) and getattr(n.func, "id", None) == "Path" and len(n.args) == 1:
        a = _ev(n.args[0], env)
        return Path(a) if isinstance(a, str) else None
    if isinstance(n, (ast.List, ast.Tuple, ast.Set)):
        return [_ev(e, env) for e in n.elts]
    return None


def consts(name):
    """Module-level paths and strings of a driver, as its import would bind them (ROOT and MIRROR as imported)."""
    env = {"ROOT": RR.ROOT, "MIRROR": RR.MIRROR}
    found = dict(env)
    for node in ast.parse((SCRIPTS/f"{name}.py").read_text(encoding="utf-8")).body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            v = _ev(node.value, env)
            if v is not None:
                env[node.targets[0].id] = found[node.targets[0].id] = v
    return found


@pytest.fixture
def tagged(monkeypatch):
    monkeypatch.setenv(RR.ENV, "prgtest")
    return "prgtest"


@pytest.mark.parametrize("name", sorted(HEAD))
def test_drivers_untouched(name):
    assert hashlib.sha256((SCRIPTS/f"{name}.py").read_bytes()).hexdigest() == HEAD[name]


def test_every_job_module_is_pinned():
    assert set(MODULES) == set(HEAD)


def test_unset_is_identity(monkeypatch):
    monkeypatch.delenv(RR.ENV, raising=False)
    for name in MODULES:
        for v in consts(name).values():
            if isinstance(v, PurePath):
                assert RR.out(v) is v and RR.archived(v) is v
    for stem, (_, names) in RR.JOBS.items():
        for n in names:
            assert RR.plan(stem, n, consts(n)) == {}
    with pytest.raises(SystemExit, match="set OPENTRAP_REPLAY_TAG"):
        RR.run(["t291_alpha_masks", "run"])


def _archived_root(p):
    p = Path(p)
    if p.parent == RR.ROOT/"findings":
        return True
    for base in (RR.ROOT/"logs", RR.MIRROR):
        try:
            rel = p.relative_to(base)
        except ValueError:
            continue
        return bool(rel.parts) and rel.parts[0].startswith("t") and rel.parts[0][1:].isdigit()
    return False


@pytest.mark.parametrize("stem", sorted(RR.JOBS))
def test_tagged_writes_leave_archives(stem, tagged):
    tests, names = RR.JOBS[stem]
    moved = 0
    for n in names:
        c = consts(n)
        new = RR.plan(stem, n, c)
        for k, v in new.items():
            assert not _archived_root(v), (n, k, v)
            assert tagged in Path(v).parts
            assert Path(RR.archived(v)) == Path(c[k]) or Path(v).parent.name == "results" or k == "MIRROR"
        for k, v in c.items():                                    # nothing under an own root is left behind
            if isinstance(v, PurePath) and RR.owner(v, tests):
                assert k in new, (n, k, v)
            if (n, k) in FIXED:
                assert k not in new and Path(v) == RR.ROOT/FIXED[n, k]
        moved += len(new)
    assert moved


def test_specific_targets(tagged):
    r, m = RR.ROOT, RR.MIRROR
    p = RR.plan("t291_alpha_masks", "t291_alpha_masks", consts("t291_alpha_masks"))
    assert p == {"CACHE": r/"logs"/tagged/"t291", "BACKUP": m/tagged/"t291",
                 "OUT": r/"logs"/tagged/"t291/results/t291_alpha_masks.json"}
    p = RR.plan("t322_charge", "t322_charge", consts("t322_charge"))
    assert p["T308_UNITS"] == r/"logs"/tagged/"t308/units" and "T304_UNITS" not in p
    assert RR.plan("t322_charge", "t322_score", consts("t322_score"))["MD"] == r/"logs"/tagged/"t322/results/t322_charge.md"
    assert RR.plan("t298_score", "t298_score", consts("t298_score"))["MIRROR"] == m/tagged
    assert RR.plan("t331_hill_spin", "t331_hill_spin", consts("t331_hill_spin"))["MIRROR"] == m/tagged/"t331"
    p = RR.plan("t311_alpha_dwell", "t311_alpha_dwell", consts("t311_alpha_dwell"))
    assert p["THRESH"] == r/"logs"/tagged/"t311/thresholds.json" and "CALIB" not in p
    assert RR.plan("t314_return_transport", "t309_resonance", consts("t309_resonance"))["CACHE"] == r/"logs"/tagged/"t309"
    assert RR.plan("t344_ash_sieve", "t323_tracer", consts("t323_tracer"))["CACHE"] == r/"logs"/tagged/"t323"
    assert RR.plan("t291_alpha_masks", "x", {"ta_GATES": r/"logs/t276/gates.json"}) == {}


def test_plan_refuses_unmovable_containers(tagged):
    with pytest.raises(SystemExit, match="cannot move"):
        RR.plan("t291_alpha_masks", "x", {"PATHS": [RR.ROOT/"logs/t291/units"]})
    with pytest.raises(SystemExit, match="cannot move"):
        RR.plan("t291_alpha_masks", "x", {"REL": "logs/t291/gate_masks.json"})
    assert RR.plan("t291_alpha_masks", "x", {"REL": "logs/t2910/x", "N": 3, "__doc__": "writes logs/t291/units"}) == {}


def test_claim_refuses_foreign_sources(tagged, tmp_path, monkeypatch):
    monkeypatch.setattr(RR, "ROOT", tmp_path/"repo")
    monkeypatch.setattr(RR, "MIRROR", tmp_path/"mirror")
    src = tmp_path/"drv.py"
    src.write_text("a = 1\n", encoding="utf-8")
    RR.claim("t291", [src], "drv")
    stamp = tmp_path/"repo/logs"/tagged/"t291/replay_source_drv.json"
    assert json.loads(stamp.read_bytes())["writer"] == "drv"
    assert (tmp_path/"mirror"/tagged/"t291/replay_source_drv.json").is_file()
    RR.claim("t291", [src], "drv")                                 # resuming its own run is allowed
    src.write_text("a = 2\n", encoding="utf-8")
    with pytest.raises(SystemExit, match="fresh OPENTRAP_REPLAY_TAG"):
        RR.claim("t291", [src], "drv")


def test_run_refusals(tagged):
    with pytest.raises(SystemExit, match="must be one of"):
        RR.run(["t309_resonance", "run"])
    with pytest.raises(SystemExit, match="unmovable"):
        RR.run(["t322_charge", "smoke"])


def test_resume_goes_through_runner(tagged):
    class Rep:
        def __init__(self, title, *, resume_argv=None):
            self.resume_argv = resume_argv
    script = str(SCRIPTS/"t291_alpha_masks.py")
    RR.guard_resume(Rep, tagged, script)
    RR.guard_resume(Rep, tagged, script)                           # idempotent
    r = Rep("x", resume_argv=["py.exe", "-X", "utf8", script, "run"])
    assert r.resume_argv == ["py.exe", "-X", "utf8", str(RR.HERE), "--tag", tagged, "t291_alpha_masks", "run"]
    assert Rep("x", resume_argv=["py.exe", "other.py"]).resume_argv is None
    assert Rep("x").resume_argv is None
