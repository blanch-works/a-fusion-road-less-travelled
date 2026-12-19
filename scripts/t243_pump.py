"""T-243. Reuse part E, RF off, one CPU worker. CLI has no options."""
import hashlib
import json
from pathlib import Path
from types import SimpleNamespace
import sys

import t243_budget as b

door = b.door
OUT = b.ROOT/"findings/t243_pump.json"
LENGTHS = (30.,100.,300.)
SETTINGS = dict(L_bs=(6.,),taus=(.01,.03,.1,.3),nA=20000,nB=1000,workers=1)


def score(row,budget):
    dr=row["drain"]
    for p in row["pops"].values():
        if p["closure_dev"] > 1e-8 or p["max_rel_dW_rf_off"] > 1e-8:
            raise ValueError("population closure")
    good = row["converged"] and row["trapped_over_passing"] <= 1
    def nt(key):
        rate=sum(.5/dr[sp][key] for sp in ("D","T") if dr[sp][key] is not None)
        return b.N/rate if rate else None
    n_tau = nt("tau_drain_s")
    lower = nt("tau_drain_lower95_s")
    return dict(eligible=good,n_tau=n_tau,upper_rate_n_tau=lower,
                full_cost_fraction=budget["full"]["required_n_tau"]/n_tau if n_tau else None,
                partial70_cost_fraction=budget["partial70"]["required_n_tau"]/n_tau if n_tau else None,
                upper_rate_cost_fraction=budget["full"]["required_n_tau"]/lower if lower else None)


def main():
    if OUT.exists():
        raise FileExistsError(OUT)
    path=b.ROOT/"findings/t243_budget.json"
    budgets=json.loads(path.read_bytes())
    if b.screen()!=budgets:
        raise ValueError("preflight mismatch")
    sources={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
             [Path(__file__),Path(b.__file__),Path(door.__file__),path]}
    # Use the parent's population checkpoints and point its console resume back
    # at this exact fixed driver. Pin both files in the case keys.
    tags={t:f"DT {t} keV {sources['check_stage3a_door.py'][:12]}" for t in b.TEMPS}
    phases=[(tags[t],b.case(t).order,dict(SETTINGS,sens=()),"T") for t in b.TEMPS]
    original=door.__file__
    try:
        door.__file__=__file__
        run=door._ERun(SimpleNamespace(workers=1,smoke=False,fresh=False),"Edfuel",OUT,
                       "T-243 D-T pumped thermal barrier",phases)
    finally:
        door.__file__=original
    try:
        result=dict(test="T-243",sources=sources,settings=SETTINGS,temperatures={})
        for t in b.TEMPS:
            case=b.case(t)
            print("Temperature",t,flush=True)
            st,tp,fp=door.iterate_E(case=case,units=run.case(tags[t]),**SETTINGS,
                                    log=lambda msg: print(msg,flush=True))
            rows=door.case_rows_E(st,tp,fp,L_cs=LENGTHS,case=case)
            for r in rows:
                r["screen"]=score(r,budgets[str(t)])
                print(t,r["L_C"],r["tau_pump_s"],r["trapped_over_passing"],r["screen"],flush=True)
            result["temperatures"][str(t)]=dict(case=case.meta(),rows=rows)
        tmp=OUT.with_suffix(".tmp")
        tmp.write_text(json.dumps(door.clean(result),indent=1,allow_nan=False)+"\n",encoding="utf8")
        tmp.replace(OUT)
    except door._Paused as stop:
        run.close("paused",str(stop))
        return 3
    except BaseException as exc:
        run.close("failed",str(exc))
        raise
    run.finish("T-243 saved")
    return 0


if __name__ == "__main__":
    if sys.argv[1:] not in ([],["--part","Edfuel","--out-dfuel",str(OUT),"--workers","1"]):
        raise ValueError("fixed T-243 grid only")
    raise SystemExit(main())
