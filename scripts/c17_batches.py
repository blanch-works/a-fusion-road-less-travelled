"""Single-worker Rule W jobs. Commit each finished unit to both disks."""
from hashlib import sha256
import json
from pathlib import Path
import sys
from time import monotonic

ROOT = Path(__file__).resolve().parents[1]
MIRROR = Path("D:/Fusion Lab/Checkpoints/c17")


def digest(data):
    return sha256(data).hexdigest()


def encode(row):
    return (json.dumps(row, sort_keys=True, allow_nan=False, indent=1)+"\n").encode()


def commit(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.exists():
        tmp = path.with_suffix(".part")
        tmp.write_bytes(data)
        tmp.rename(path)
    if path.read_bytes() != data:
        raise ValueError(f"changed record {path}")


def sources(paths):
    return {str(p.relative_to(ROOT).as_posix()): digest(p.read_bytes())
            for p in [Path(__file__).resolve(), *paths]}


def checked(row):
    for p, value in row["sources"].items():
        if digest((ROOT/p).read_bytes()) != value:
            raise ValueError(f"changed input {p}")
    return row


def campaign(name, keys, paths, solve, summarise, gpu=False, pilot_units=None):
    from opentrap.runctl import PauseRequest, RunReporter, Phase, lower_priority
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    cache = ROOT/"logs"/name
    backup = MIRROR/name
    out = ROOT/"findings"/(name+".json")
    if out.exists() or not MIRROR.anchor or not Path(MIRROR.anchor).is_dir():
        raise RuntimeError("already scored or D unavailable")
    # Keep the full campaign manifest for reuse. Give the pilot its own console card and report.
    hdr = dict(name=name, keys=keys, sources=sources(paths))
    if len(set(keys)) != len(keys):
        raise ValueError("duplicate keys")
    if pilot_units is not None:
        if not 0 < pilot_units < len(keys):
            raise ValueError("invalid pilot length")
        keys = keys[:pilot_units]
        name += "_pilot"
        out = out.with_name(name+".json")
        if out.exists():
            raise FileExistsError(out)
    rep = RunReporter(title=name, kind="generic", uses_gpu=gpu, artifacts={"score":out},
                      resume_argv=[sys.executable, "-X", "utf8", str(Path(sys.argv[0]).resolve()), *sys.argv[1:]],
                      run_key=f"{name}:{cache}", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=keys, weights_quality="prior")])
    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    try:
        check()
        for base in (cache, backup):
            commit(base/"manifest.json", encode(hdr))
        rows, seconds = {}, {}
        for key in keys:
            check()
            file = key+".json"
            path = cache/file
            if path.exists():
                data = path.read_bytes()
                r = json.loads(data)
                if r["key"] != key or r["manifest"] != digest(encode(hdr)):
                    raise ValueError(key)
                commit(backup/file, data)
                rep.unit_done("Units", key, already=True)
            else:
                rep.unit_started("Units", key)
                rep.set_activity(key)
                t0 = monotonic()
                r = dict(key=key, manifest=digest(encode(hdr)), values=solve(key, check),
                         seconds=monotonic()-t0)
                data = encode(r)
                commit(path, data)
                commit(backup/file, data)
                print(key, round(r["seconds"], 3), flush=True)
                rep.unit_done("Units", key)
            rows[key] = r["values"]
            seconds[key] = r["seconds"]
        check()
        report = dict(checked(hdr), name=name, keys=keys, rows=rows, seconds=seconds,
                      summary=summarise(rows))
        if pilot_units is not None:
            report["summary"]["remaining_seconds_upper_estimate"] = (
                1.25*sum(seconds.values())*(len(hdr["keys"])/pilot_units-1)+30)
        data = encode(report)
        commit(backup/out.name, data)
        commit(out, data)
    except InterruptedError:
        rep.close(state="paused", message="Resume at first unfinished unit")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message="Results and D readback complete")
    return 0
