"""T-200. Replay the two verified draw-1 states with dense diagnostics. GPU, self-reporting."""
from dataclasses import replace
import argparse
import json
from pathlib import Path
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from opentrap import lhd_box2d as B
from opentrap.runctl import Phase, RunReporter, PauseRequest, lower_priority
from t172_dense_run import check_history, sha, write_json, snapshot_step, Paused
from t175_start import electron_sha
from t191_diag import Recorder, MOMENTS
from t200_inputs import load, STEPS

FIRST, LAST = 56637, 58377
TAGS = tuple(STEPS)
FLUX = ("gi", "ge", "qi", "qe", "geb", "qeb")
ARMS = [(tag, r) for r in (1, 2) for tag in TAGS]
OUT = ROOT / "logs/t200"


def read(p):
    return json.loads(p.read_bytes())


def reference(tag, run):
    flat = read(ROOT / "logs/t194/seed1/run.json")
    a, b = flat["matched_start"], run["matched_start"]
    donor = read(ROOT / "findings/t190_donors.json")["settings"]["seed1|m512"]
    if (not donor["passed"] or a["electrons_sha256"] != b["electrons_sha256"]
            or not all(a["hash_checks"][k] for k in ("ele", "s", "radius", "phase", "nring"))
            or run["config"] != dict(flat["config"], eta_e=0.5 if tag == TAGS[1] else 0.0)):
        raise ValueError("unmatched configurations or rings")
    for key in ("src/opentrap/lhd_box2d.py", "scripts/t191_diag.py"):
        if sha(ROOT / key) != run["sources"][key]:
            raise ValueError("production source changed: " + key)
    path = ROOT / "logs" / tag[:4] / "seed1"
    ref = {}
    for filename, cols in (("series", FLUX), ("diagnostics", MOMENTS)):
        with np.load(path / (filename+".npz"), allow_pickle=False) as z:
            ref.update({k: z[k][STEPS[tag]//87:LAST//87+1] for k in cols})
    return donor["electrons_sha256"], ref


def compare_start(data, ref):
    err = {k: float(abs(data[k][0] - v[0])) for k, v in ref.items()}
    if not all(x <= 1e-12+1e-5*max(1e-4, abs(ref[k][0])) for k, x in err.items()):
        raise ValueError(f"checkpoint comparison failed: {err}")
    return err


def arm(tag, r, folder, rep, stop):
    name = f"{tag}_r{r}"
    path = OUT / name
    path.mkdir(exist_ok=True)
    state, work, part, series = [path / s for s in ("state.json", "working.npz", "partial.npz", "series.npz")]
    run, ions, ele, digest = load(ROOT, folder, tag)
    donor, ref = reference(tag, run)
    if np.any(ions[4] >= 1) or np.any(ele[2] >= 1):
        raise ValueError("weight outside domain")
    cfg = B.BoxConfig(**run["config"])
    n = (LAST - STEPS[tag])*r
    cfg = replace(cfg, track_modes=tuple(map(tuple, cfg.track_modes)), dt_lh=.2/r,
                  diag_every=1, t_end=n*(cfg.dt/r))
    if cfg.n_steps != n or cfg.dt != run["dt"]/r or cfg.tau != 1 or cfg.n_ele != cfg.n_ion:
        raise ValueError("clock")
    header = dict(tag=tag, refinement=r, archive=digest, donor=donor, config=cfg.to_dict(),
                  driver=sha(Path(__file__)), loader=sha(ROOT / "scripts/t200_inputs.py"),
                  run=sha(ROOT / "logs" / tag[:4] / "seed1/run.json"))
    prefix = {}
    if state.exists():
        saved = read(state)
        if saved["header"] != header:
            raise ValueError("changed inputs")
        if "series" in saved:
            if sha(series) != saved["series"]:
                raise ValueError("changed output")
            return
        if sha(work) != saved["working"] or sha(part) != saved["partial"]:
            raise ValueError("changed checkpoint")
        with np.load(part, allow_pickle=False) as z:
            prefix = {k:z[k] for k in MOMENTS}
        if any(v.shape != (snapshot_step(work)+1,) for v in prefix.values()):
            raise ValueError("wrong prefix")
    elif work.exists() or part.exists() or series.exists():
        raise ValueError("orphaned files")

    def prepare(m):
        if electron_sha(m) != donor:
            raise ValueError("local constant ring donor changed")
        m.update(ions=ions, ele=ele)
        if stop():
            raise Paused

    recorders = []
    def attach(box):
        if not str(box.dev).startswith("cuda"):
            raise ValueError("requires CUDA")
        rec = Recorder(box)
        raw = box.diagnose()[0]
        one = rec.rows.pop()
        one.update({k:[raw[i]/cfg.n_ion] for k,i in zip(FLUX, (2,8,3,9,12,13))})
        print(name, "first sample absolute errors", compare_start(one, ref), flush=True)
        recorders.append(rec)

    def progress(info):
        rep.set_activity(f"{name} step {info['step']} of {n}")
        return stop()

    res = B.run_box(cfg, snapshot=work, progress=progress, progress_every_s=5,
                    prepare_markers=prepare, check_initial=attach)
    diag = recorders[0].diagnostics()
    moments = {k:np.concatenate((prefix.get(k, []), diag[k])) for k in MOMENTS}
    if any(v.shape != (res.steps_done+1,) or not np.isfinite(v).all() for v in moments.values()):
        raise ValueError("invalid dense samples")
    tmp = path / "tmp.npz"
    if not res.complete:
        if snapshot_step(work) != res.steps_done:
            raise ValueError("snapshot clock")
        np.savez(tmp, **moments)
        tmp.replace(part)
        write_json(state, dict(header=header, working=sha(work), partial=sha(part)))
        raise Paused

    if res.steps_done != n or not str(res.extra["device"]).startswith("cuda"):
        raise ValueError("incomplete GPU run")
    data = check_history(res, np.arange(n+1), cfg.dt, name)
    data.update(moments)
    err = compare_start(data, ref)
    drift = {k:float(np.max(abs(data[k][::87*r]-v))) for k,v in ref.items()}
    np.savez(tmp, **data)
    tmp.replace(series)
    write_json(state, dict(header=header, series=sha(series), first_error=err, max_abs_drift=drift))
    print(name, "saved", sha(series), flush=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--folder", type=Path, required=True)
    args = p.parse_args()
    lower_priority("idle")
    pause = PauseRequest()
    if pause.requested():
        return 3
    OUT.mkdir(exist_ok=True)
    rep = RunReporter(title="T-200 dense ion energy balance", kind="generic", uses_gpu=True,
                      run_key=f"t200:{OUT}", workers=1, workers_max=1,
                      resume_argv=[sys.executable, str(Path(__file__).resolve()), *sys.argv[1:]])
    keys = [f"{tag}_r{r}" for tag,r in ARMS]
    rep.plan([Phase("Replays", keys=keys, weights=[1,1.1,2,2.2], weights_quality="prior")])
    def stop():
        return pause.requested() or rep.control().pause
    try:
        for (tag,r), key in zip(ARMS, keys):
            if stop():
                raise Paused
            rep.unit_started("Replays", key)
            rep.set_activity("Checking " + key)
            arm(tag, r, args.folder, rep, stop)
            rep.unit_done("Replays", key)
    except Paused:
        rep.close(state="paused", message="T-200 paused")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    rep.close(state="finished", message="Four dense histories saved")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
