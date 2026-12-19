"""Colab-only T-193 platform repeat. Run under scripts/launch.py in a dedicated work directory."""
from pathlib import Path
import dataclasses, json, time, sys, platform, subprocess
import numpy as np
import scipy
import warp as wp
import t193_donor as donor
import t191_counts as driver
from t191_start import CountStart
from t169_start import read_fields
from opentrap import lhd_box2d as B
from opentrap.runctl import lower_priority, PauseRequest

ROOT=Path(__file__).resolve().parents[1]


class Repeat(CountStart):
    def __init__(self,cfg,out,pause):
        self.cfg,self.out,self.pause,self.paused=cfg,out,pause,driver.Paused
        self.e=256
        self.record=None
        self.recorder=None
        self.ref=read_fields(ROOT/"initial.npz",RECORD["local_gpu"])
        self.cpu=read_fields(ROOT/"cpu.npz",RECORD["local_cpu"])

    def prepare(self,markers):
        if self.cfg.to_dict()!=RECORD["config"]:
            raise ValueError("unexpected T-191 config")
        markers.clear()
        markers.update(donor.load(self.cfg,self.check))
        h=donor.hashes(markers)
        exact={k:h[k]==v for k,v in RECORD["hashes"].items()}
        print("Marker hashes",exact,flush=True)
        if not all(v for k,v in exact.items() if not k.endswith("_sha256")):
            raise ValueError("cross-platform start differs beyond quantisation")
        self.expected_e=h["electrons_sha256"]
        self.high=dict(ions_sha256=h["ions_sha256"],weights_sha256=donor.fields.sha(markers["ions"][4]))
        self.matches=exact

    def verify(self,box):
        super().verify(box)
        self.record["gpu_vs_local"]=self.record.pop("t169_relative")
        if max(self.record["gpu_vs_local"].values())>=1e-5:
            raise ValueError("field disagreement vs local GPU")
        self.record.update(hash_checks=self.matches,experiment="T-193")


def main():
    global RECORD
    start=time.monotonic()
    RECORD=json.loads((ROOT/"reference.json").read_text())
    hw=subprocess.check_output(["nvidia-smi","--query-gpu=name,driver_version","--format=csv,noheader"],text=True)
    versions=dict(gpu=hw.strip(),python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,warp=wp.__version__)
    print(versions,flush=True)
    if "A100" not in hw or not B.default_device().startswith("cuda"):
        raise RuntimeError("expected A100")
    c=B.BoxConfig(**RECORD["config"])
    if (c.nx,c.ny,c.d,c.n_ion,c.n_ele,c.diag_every,c.n_steps)!=(96,96,.2,512*9216,256*9216,87,87000) or c.rng_seed not in (1,2):
        raise ValueError("wrong reference")
    src={str(p.relative_to(ROOT)):driver.sha(p) for folder in ("src","scripts") for p in (ROOT/folder).rglob("*.py")}
    src["reference.json"]=driver.sha(ROOT/"reference.json")
    deps=dict(cfg=dataclasses.replace(c,n_ion=128*9216,n_ele=128*9216),run_box=B.run_box,
              count_start=Repeat,pause=PauseRequest(),lower_priority=lower_priority,
              sources=src,config_check=dict(identical=True,reference=f"T-191 seed{c.rng_seed} local"))
    out=ROOT/"output"
    rc=driver.main(["--ions","512","--electrons","256","--seed",str(c.rng_seed),"--out-dir",str(out)],deps=deps)
    if not rc:
        info=dict(test="T-193",elapsed=time.monotonic()-start,versions=versions,sources=src)
        (out/"platform.json").write_text(json.dumps(info,indent=1))
        print("T-193 completed",info["elapsed"],flush=True)
    return rc


if __name__=="__main__":
    sys.exit(main())
