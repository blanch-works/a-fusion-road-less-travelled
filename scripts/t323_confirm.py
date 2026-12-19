"""T-323 confirmation pass: the first throughput pass of t323_tracer.py gave merged block-32/64 rates 4x below the
second pass while binned and merged block-256 were stable, so the layouts are re-timed alternately on the same
T-312 setup (t323_tracer.throughput, unchanged). Writes logs/t323/units/throughput_confirm.json and its mirror and
adds the pass to findings/t323_tracer.json."""
import json
import sys
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
import t323_tracer as t23  # noqa: E402
from c17_batches import digest, encode  # noqa: E402

LAYOUTS = [("binned", 32), ("merged", 32), ("merged", 256), ("binned", 32), ("merged", 32), ("merged", 64),
           ("binned", 32), ("merged", 32)]


def main():
    import warp as wp
    from opentrap.runctl import PauseRequest, Phase, RunReporter, lower_priority
    lower_priority()
    pause = PauseRequest()
    if pause.requested():
        return 3
    wp.init()
    rep = RunReporter(title="t323_confirm", kind="generic", uses_gpu=True,
                      resume_argv=[sys.executable, "-X", "utf8", str(Path(__file__).resolve())],
                      run_key=f"t323_confirm:{t23.CACHE}", workers=1, workers_max=1)
    rep.plan([Phase("Units", keys=["throughput_confirm"], weights_quality="prior")])

    def check():
        if pause.requested() or rep.control().pause:
            raise InterruptedError
    try:
        rep.unit_started("Units", "throughput_confirm")
        val = t23.throughput(2e-3, LAYOUTS, check, lambda row: print(json.dumps(row), flush=True))
    except InterruptedError:
        rep.close(state="paused", message="rerun from the start (one unit)")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    active = sum(r["active_s"] for r in val["runs"])
    print(json.dumps({"throughput_confirm": val}, default=float), flush=True)
    data = encode(json.loads(json.dumps(dict(active=active, value=val), default=float)))
    for d in (t23.CACHE/"units", t23.BACKUP/"units"):
        d.mkdir(parents=True, exist_ok=True)
        (d/"throughput_confirm.json").write_bytes(data)
    doc = json.loads(t23.OUT.read_bytes())
    doc["throughput_confirm"] = val
    doc["gpu_seconds_active"] += active
    data = encode(json.loads(json.dumps(doc, default=float)))
    for p in (t23.OUT, t23.BACKUP/t23.OUT.name):
        p.write_bytes(data)
    if digest((t23.BACKUP/t23.OUT.name).read_bytes()) != digest(data):
        raise ValueError("mirror readback")
    rep.unit_done("Units", "throughput_confirm")
    rep.close(state="finished", message=f"{active:.0f} active GPU s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
