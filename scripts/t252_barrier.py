"""T-252. One changed RF-off case. 1.5 m effective barrier with 10 ms pump."""
from hashlib import sha256
import json
from math import isclose
from pathlib import Path
from types import SimpleNamespace
import sys

import t243_budget as b
import t251_short_mirror as short

door = b.door
OUT = short.DATA/"t252_barrier.json"
SETTINGS = dict(L_bs=(1.5,), taus=(.01,), nA=20000, nB=1000, workers=1)


def evaluate(row, budget, limit):
    for p in row["pops"].values():
        if (max(p["closure_dev"],p["max_rel_dW_rf_off"])>1e-8 or
                p["n_trapped_outside_strip"] or not isclose(1,sum(p[key] for key in (
                "P_lost_plug","P_pumped","P_returned","P_still_trapped_at_horizon")),abs_tol=1e-8)):
            raise ValueError("particle closure or strip failure")
    eligible = row["converged"] and row["trapped_over_passing"]<=1
    out = dict(eligible=eligible, scenarios={})
    for name,rate in short.rates(row,50).items():
        d = {s["route"]:s for s in short.paths(budget,30,short.N,short.N/rate)}
        v = short.POWER/budget["full"]["fusion_W_m3"]
        residual = {k:r["partial70"]["remaining_W_m3"]*v-short.DRIVE-limit["classical_W"] for k,r in d.items()}
        for k,W in residual.items():
            if (W>0) != (rate<limit["max_rate_s_inv"][k]):
                raise ValueError("threshold mismatch")
        out["scenarios"][name] = dict(rate_s_inv=rate,residual_W=residual,balances=d)
    out["verdict"]=("INCONCLUSIVE" if not eligible else
                    "PASS" if out["scenarios"]["upper"]["residual_W"]["end"]>0 else "MISS")
    return out


def main():
    if OUT.exists():
        raise FileExistsError(OUT)
    files = [short.DATA/s for s in ("t243_budget.json","t251_short_mirror.json")]
    budget, parent = [json.loads(p.read_bytes()) for p in files]
    limit, = [r for r in parent["cases"] if r["length_m"]==50]
    sources = {p.name:sha256(p.read_bytes()).hexdigest() for p in files+
               [Path(__file__),Path(door.__file__),Path(short.__file__),Path(b.__file__)]}
    if sources["t243_budget.json"]!=parent["inputs"]["t243_budget.json"]:
        raise ValueError("budget mismatch")
    case=b.case(30)
    tag="T252 "+sources["check_stage3a_door.py"][:12]
    phases=[(tag,case.order,dict(SETTINGS,sens=()),"T")]
    original=door.__file__
    try:
        door.__file__=__file__
        run=door._ERun(SimpleNamespace(workers=1,smoke=False,fresh=False),"Edfuel",OUT,
                       "T-252 short mirror barrier",phases)
    finally:
        door.__file__=original
    try:
        st,tp,fp=door.iterate_E(case=case,units=run.case(tag),**SETTINGS,log=lambda m:print(m,flush=True))
        row,=door.case_rows_E(st,tp,fp,L_cs=(50.,),case=case)
        score=evaluate(row,budget["30"],limit)
        data=dict(test="T-252",sources=sources,settings=SETTINGS,case=case.meta(),raw=row,score=score)
        tmp=OUT.with_suffix(".tmp")
        tmp.write_text(json.dumps(door.clean(data),indent=1,allow_nan=False)+"\n",encoding="utf8")
        tmp.replace(OUT)
        print(row["trapped_over_passing"],score["verdict"],flush=True)
    except door._Paused as stop:
        run.close("paused",str(stop))
        return 3
    except BaseException as exc:
        run.close("failed",str(exc))
        raise
    run.finish("T-252 saved")
    return 0


if __name__=="__main__":
    if sys.argv[1:] not in ([],["--part","Edfuel","--out-dfuel",str(OUT),"--workers","1"]):
        raise ValueError("fixed case only")
    raise SystemExit(main())
