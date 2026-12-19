"""Replay-root switch for the publication GPU replays (notes/publication/gpu_replay_manifest.md, ranks 2-6, 8-12).

The archived drivers are not edited: several sealed checks hash their bytes (t297 against T-291, t304 code identity,
t298's prefix check), so a single changed line would change recorded identities.  Instead this runner imports the
driver as a module, repoints the write constants of that job's own modules, and calls its main():

    set OPENTRAP_REPLAY_TAG=prg01      (or pass --tag prg01; the runner refuses to start without a tag)
    pythonw scripts/launch.py ... -- scripts/replay_roots.py t291_alpha_masks run

With the tag set (functions are the identity when it is unset):
  logs/tNNN/...                          -> logs/<tag>/tNNN/...
  <mirror>/tNNN/... -> <mirror>/<tag>/tNNN/...
  findings/tNNN_<name>                   -> logs/<tag>/tNNN/results/tNNN_<name>
Only module-level paths under the job's own tests move (JOBS); fixed references to other tests' archives stay put.
claim() refuses a replay root that an earlier run of the same writer with other sources left behind.
"""
import hashlib
import importlib
import json
import os
import re
import sys
from pathlib import Path, PurePath

ENV = "OPENTRAP_REPLAY_TAG"
HERE = Path(__file__).resolve()
ROOT = HERE.parents[1]
from c17_batches import MIRROR

# driver -> (own tests whose roots move, modules to repoint).  t309/t323 appear only for their generated kernel caches.
_J276, _J311 = (("t276",), ("t276_alpha", "t276_score")), (("t311",), ("t311_alpha_dwell", "t311_score"))
_J308 = (("t308", "t322"), ("t308_selective", "t308_score", "t322_charge", "t322_score"))
_J314 = (("t314", "t309"), ("t314_return_transport", "t314_score", "t309_resonance"))
_J298 = (("t298",), ("t298_pump_profile", "t298_gates", "t298_score"))
JOBS = {"t291_alpha_masks": (("t291",), ("t291_alpha_masks",)),
        "t276_alpha": _J276, "t276_score": _J276,
        "t331_hill_spin": (("t331",), ("t331_hill_spin",)),
        "t311_alpha_dwell": _J311, "t311_score": _J311,
        "t308_selective": _J308, "t322_charge": _J308,
        "t314_return_transport": _J314, "t314_score": _J314,
        "t347_straight_throat": (("t347", "t309", "t323"), ("t347_straight_throat", "t309_resonance", "t323_tracer")),
        "t287_electrons": (("t287",), ("t287_electrons", "t287_score")),
        "t298_pump_profile": _J298, "t298_score": _J298,
        "t344_ash_sieve": (("t344", "t309", "t323"), ("t344_ash_sieve", "t309_resonance", "t323_tracer"))}
# t298_score builds its mirror copy inline as MIRROR/"t298" (line 180): repoint its mirror root as well.
ROOT_MIRRORS = {"t298_score"}
# Archived inputs that a driver would otherwise regenerate in place (t307_alpha_band.py:284-296): block instead.
REQUIRES = {s: ("logs/t307/births/b0_n65536.npz", "logs/t307/births/b1_n65536.npz")
            for s in ("t311_alpha_dwell", "t347_straight_throat")}
# Modes that write an inline literal path the runner cannot move (t322_charge.py:1660).
BLOCKED = {"t322_charge": {"smoke"}}


def tag():
    t = os.environ.get(ENV, "").strip()
    if t and not re.fullmatch(r"[A-Za-z0-9_-]+", t):
        raise SystemExit(f"{ENV}={t!r}: letters, digits, '-' and '_' only")
    return t


def out(path, test=None):
    """Replay location of a path the caller writes; the path itself when no tag is set."""
    t = tag()
    if not t:
        return path
    p = Path(path)
    for base, new in ((ROOT/"logs", ROOT/"logs"/t), (MIRROR, MIRROR/t)):
        try:
            rel = p.relative_to(base)
        except ValueError:
            continue
        if rel.parts and rel.parts[0] == t:
            return p
        return new/rel
    try:
        p.relative_to(ROOT/"findings")
    except ValueError:
        raise SystemExit(f"replay_roots: no replay rule for {p}")
    if not test:
        raise SystemExit(f"replay_roots: {p} needs its test id")
    return ROOT/"logs"/t/test/"results"/p.name


def archived(path):
    """Inverse of out() for logs and mirror paths."""
    t = tag()
    if not t:
        return path
    p = Path(path)
    for base in (ROOT/"logs", MIRROR):
        try:
            return base/p.relative_to(base/t)
        except ValueError:
            continue
    return p


def owner(path, tests):
    """The own test whose write root holds this path (logs/tNNN, mirror tNNN, findings/tNNN_*), else None."""
    p = Path(path)
    for base in (ROOT/"logs", MIRROR):
        try:
            rel = p.relative_to(base)
        except ValueError:
            continue
        return rel.parts[0] if rel.parts and rel.parts[0] in tests else None
    if p.parent == ROOT/"findings" and p.name.split("_")[0] in tests:
        return p.name.split("_")[0]
    return None


def plan(stem, name, consts):
    """{attribute: replay path} for one module's module-level values; {} without a tag.  Refuses containers or
    strings that hold an own write root, since those cannot be repointed safely."""
    t = tag()
    if not t:
        return {}
    tests, new = JOBS[stem][0], {}
    for k, v in consts.items():
        if k.startswith("__"):                                     # __doc__ names the roots in prose
            continue
        if isinstance(v, PurePath):
            if name in ROOT_MIRRORS and k == "MIRROR" and Path(v) == MIRROR:
                new[k] = MIRROR/t
            elif owner(v, tests):
                new[k] = out(Path(v), owner(v, tests))
            continue
        items = v.values() if isinstance(v, dict) else v if isinstance(v, (list, tuple, set, frozenset)) else [v]
        for x in items:
            hit = (isinstance(x, PurePath) and owner(x, tests)) or (isinstance(x, str) and any(
                re.search(rf"(logs|c17)[/\\]{s}([/\\]|$)|findings[/\\]{s}_", x) for s in tests))
            if hit:
                raise SystemExit(f"replay_roots: {name}.{k} holds an own write root the runner cannot move: {x}")
    return new


def claim(test, files, writer):
    """Stamp this writer's source hash on the test's replay roots; refuse if an earlier run of the same writer with
    other sources left one (resuming its own interrupted units is allowed).  No-op without a tag."""
    t = tag()
    if not t:
        return
    h = hashlib.sha256()
    for f in sorted({Path(f).resolve() for f in files}):
        h.update(f.name.encode()+b"\0"+f.read_bytes())
    stamp = dict(tag=t, test=test, writer=writer, sha256=h.hexdigest())
    roots = [ROOT/"logs"/t/test]+([MIRROR/t/test] if Path(MIRROR.anchor).is_dir() else [])
    name = f"replay_source_{writer}.json"
    for root in roots:
        if (root/name).exists():
            old = json.loads((root/name).read_bytes())
            if old.get("sha256") != stamp["sha256"]:
                raise SystemExit(f"replay_roots: {root} holds a {writer} run with sources {old.get('sha256', '')[:16]},"
                                 f" not {stamp['sha256'][:16]}: use a fresh {ENV} instead of resuming it")
    for root in roots:
        root.mkdir(parents=True, exist_ok=True)
        (root/name).write_text(json.dumps(stamp, indent=1), encoding="utf-8")


def guard_resume(cls, t, script):
    """Route RunReporter resume commands through this runner with the tag: a console resume restores only PYTHONPATH
    and OPENTRAP_HOME, so a bare driver resume would fall back to the archived roots.  Unmatched: not resumable."""
    init = cls.__init__
    if getattr(init, "_replay", False):
        return

    def wrapped(self, *a, resume_argv=None, **k):
        if resume_argv:
            argv = [str(x) for x in resume_argv]
            i = argv.index(str(script)) if str(script) in argv else None
            resume_argv = None if i is None else argv[:i]+[str(HERE), "--tag", t, Path(script).stem]+argv[i+1:]
        init(self, *a, resume_argv=resume_argv, **k)
    wrapped._replay = True
    cls.__init__ = wrapped


def run(argv):
    if argv[:1] == ["--tag"]:
        os.environ[ENV], argv = argv[1], argv[2:]
    t = tag()
    if not t:
        raise SystemExit(f"replay_roots: set {ENV} (or --tag); without it run the driver directly")
    if not argv or argv[0] not in JOBS:
        raise SystemExit(f"replay_roots: driver must be one of {sorted(JOBS)}")
    stem, args = argv[0], argv[1:]
    if BLOCKED.get(stem, set()) & set(args):
        raise SystemExit(f"replay_roots: {stem} {sorted(BLOCKED[stem] & set(args))} writes an unmovable path")
    missing = [f for f in REQUIRES.get(stem, ()) if not (ROOT/f).is_file()]
    if missing:
        raise SystemExit(f"replay_roots: archived inputs missing, the driver would regenerate them in place: {missing}")
    script = (HERE.parent/f"{stem}.py").resolve()
    sys.argv = [str(script), *args]
    tests, names = JOBS[stem]
    mods = {n: importlib.import_module(n) for n in names}
    for n, mod in mods.items():
        for k, v in plan(stem, n, dict(vars(mod))).items():
            setattr(mod, k, v)
    for test in tests:
        claim(test, [m.__file__ for m in mods.values()], stem)
        (ROOT/"logs"/t/test/"results").mkdir(parents=True, exist_ok=True)
    from opentrap import runctl
    guard_resume(runctl.RunReporter, t, script)
    return mods[stem].main()


if __name__ == "__main__":
    raise SystemExit(run(sys.argv[1:]))
