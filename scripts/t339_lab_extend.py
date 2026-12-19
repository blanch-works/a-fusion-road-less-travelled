"""T-339 rows 5-6: continue the packed lab launch from its checkpoint (chair, 2026-12-15: cap raised from 120 to
150 GPU minutes for this launch). t339_collisional.py is deliberately unchanged so that its identity matches the
checkpoint; this script only supplies a new wall limit for the continuation, then scores and records as run_lab does.

Usage (Rule W launcher, GPU slot, detached, self-reporting): t339_lab_extend.py --wall SECONDS
"""
import argparse
import json
import sys
from pathlib import Path
from time import monotonic

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import warp as wp  # noqa: E402
import t339_collisional as tc  # noqa: E402
import t339_qh_control as Q  # noqa: E402
from t271_paths import verify_rng  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--wall", type=float, required=True)
    a = ap.parse_args()
    ck = tc.CACHE/"lab.ckpt.npz"
    with np.load(ck) as d:                    # closed at once: Windows refuses the checkpoint replace otherwise
        ident = str(d["ident"])
    if ident != tc.identity():
        raise RuntimeError("checkpoint identity does not match t339_collisional.py; refusing to continue")
    pause, rep, check = tc.reporter("t339_lab_extend", ["lab"])
    if pause.requested():
        return 3
    wp.init()
    verify_rng("cuda:0")
    t_all = monotonic()
    try:
        rep.unit_started("Units", "lab")
        dk = tc.deck("alpha", 16, 3)
        var = [(dl, te/30., sm, R) for dl, te, sm, R in tc.LAB_VARIANTS]
        b = tc.AlphaBatch("lab", dk, var, Q.E_LAB, 1., 1.)
        res = tc.run_batch(b, "lab", 10**9, check, rep, wall=a.wall)
        out = tc.score_lab(res, b, dk)
        out.update(ident=tc.identity(), steps=b.steps, continuation_seconds=monotonic()-t_all,
                   alive_at_end=b.alive(), extended_by=tc.digest(Path(__file__).read_bytes()))
        doc = tc.load_stage()
        doc["lab"] = out
        tc.save_stage(doc)
        rep.unit_done("Units", "lab")
    except InterruptedError:
        rep.close(state="paused", message="checkpoint saved")
        return 3
    except Exception as exc:
        rep.close(state="failed", message=str(exc))
        raise
    print(json.dumps(Q.slim(out["row5"])), json.dumps(out["brackets"]), flush=True)
    rep.close(state="finished", message=f"lab continued; {out['alive_at_end']} alive at end")
    return 0


if __name__ == "__main__":
    sys.exit(main())
