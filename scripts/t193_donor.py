"""T-193: reproduce the local T-191 arrays. Hash every element after fixed quantisation too."""
from pathlib import Path
import sys, json, dataclasses, argparse
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from opentrap import lhd_box2d as B
from opentrap.runctl import PauseRequest, lower_priority
import t167_start_audit as recipe
import t168_start_fields as fields
import t175_start as donor

def load(c,check):
    # Draw each species at equal counts to retain the production RNG history.
    check()
    m=B.load_markers(dataclasses.replace(c,n_ion=c.n_ele))
    check()
    u=B.load_markers(dataclasses.replace(c,n_ele=c.n_ion))["ions"]
    u[4]=recipe.prescribed_weights(u[0],u[1],c.lx,c.ly,recipe.mode_recipe(),recipe.AMP,check)
    m["ions"]=u
    return m

def hashes(m):
    out=dict(ions_sha256=fields.sha(m["ions"]),electrons_sha256=donor.electron_sha(m))
    for key in ("ions",*donor.ELECTRON):
        a=m[key]
        step=1e-13 if key=="ions" else 1e-8
        if key=="ions":
            out["weights"]=fields.sha(np.rint(a[4]/step).astype(np.int64))
            a=a[[0,1,2,3,5]]
        out[key]=fields.sha(np.rint(a*1e8).astype(np.int64))
    return out

if __name__=="__main__":
    lower_priority("idle")
    pause=PauseRequest()
    def check():
        if pause.requested(): raise SystemExit(3)
    p=argparse.ArgumentParser()
    p.add_argument("--seed",type=int,choices=(1,2),default=1)
    seed=p.parse_args().seed
    ref=json.loads((ROOT/f"logs/t191/seed{seed}_i512_e256/state.json").read_text())
    cfg=B.BoxConfig(**ref["header"]["config"])
    if cfg.rng_seed!=seed or not ref["matched_start"]["passed"]:
        raise ValueError("local start not verified")
    m=load(cfg,check)
    h=hashes(m)
    for k in ("ions_sha256","electrons_sha256"):
        if h[k]!=ref["matched_start"][k]: raise ValueError(k)
    dest=ROOT/("logs/t193_donor.json" if seed==1 else "logs/t193_donor2.json")
    dest.write_text(json.dumps(dict(config=cfg.to_dict(),hashes=h),indent=1))
    print("Exact T-191 ions and electron rings matched",flush=True)
