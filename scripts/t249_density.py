"""T-249. Two lower-density 30 keV cases only, same 10 ms pump and single worker."""
import hashlib
import math
import json
from pathlib import Path
from types import SimpleNamespace
import sys

import t243_budget as b
import t244_charge as c
import t245_size as sizing

door = b.door
OUT = b.ROOT/"findings/t249_density.json"
SETTINGS = dict(L_bs=(6.,), taus=(.01,), nA=20000, nB=1000, workers=1)
DENSITIES = (1e20,5e19)


def reprice(n, row, ref):
    # Constant Coulomb logarithm, temperatures and mix fix both direct n*tau values.
    d = dict(ref["direct_only"])
    for key in ("tau_D_s","tau_T_s"):
        d[key] *= b.N/n
    for key in ("ion_W_m3","electron_W_m3"):
        d[key] *= (n/b.N)**2
    budgets = dict(full=b.budget(30,n), partial70=b.budget(30,n,.7), direct_only=d)
    geom = sizing.cylinder(3e9,300,budgets["full"]["fusion_W_m3"],0)
    volume = 3e9/budgets["full"]["fusion_W_m3"]
    scenarios = []
    for kind, prob in (("nominal","P_pumped"),("upper","P_pumped_upper95")):
        drain = sum(.5*row["drain"][sp]["nu_entry_per_s"]*row["pops"][sp][prob] for sp in b.SPECIES)
        nt = n/drain
        end, = [p for p in c.paths(budgets,30,n,nt) if p["route"]=="end"]
        for dep in ("full","partial70"):
            free = end[dep]["remaining_W_m3"]*volume
            scale = 2*math.pi*300*n*30*door.KEV
            scenarios.append(dict(rate=kind, n_tau=nt, deposition=dep, x=end["electron_x"],
                                  share=end[dep]["share"], remaining_W=free,
                                  chi_before=free/scale, chi_after40=(free-40e6)/scale))
    return dict(eligible=bool(row["converged"] and row["trapped_over_passing"]<=1),
                geometry=geom, budgets=budgets, results=scenarios)


def main():
    if OUT.exists():
        raise FileExistsError(OUT)
    p = b.ROOT/"findings/t243_budget.json"
    ref = json.loads(p.read_bytes())["30"]
    sources = {x.name: hashlib.sha256(x.read_bytes()).hexdigest() for x in
               [Path(__file__),Path(door.__file__),Path(b.__file__),Path(c.__file__),Path(sizing.__file__),p]}
    cases = {n:b.case(30)._replace(n_central=n) for n in DENSITIES}
    tags = {n:f"DT30 {n:g} {sources['check_stage3a_door.py'][:12]}" for n in DENSITIES}
    phases = [(tags[n],cases[n].order,dict(SETTINGS,sens=()),"T") for n in DENSITIES]
    original = door.__file__
    try:
        door.__file__=__file__
        run=door._ERun(SimpleNamespace(workers=1,smoke=False,fresh=False),"Edfuel",OUT,
                       "T-249 density lever",phases)
    finally:
        door.__file__=original
    data=dict(test="T-249", settings=SETTINGS, sources=sources, rows=[])
    try:
        for n,case in cases.items():
            st,tp,fp=door.iterate_E(case=case,units=run.case(tags[n]),**SETTINGS,
                                    log=lambda msg: print(n,msg,flush=True))
            row, = door.case_rows_E(st,tp,fp,L_cs=(300.,),case=case)
            for pop in row["pops"].values():
                if max(pop["closure_dev"],pop["max_rel_dW_rf_off"])>1.e-8:
                    raise ValueError("population closure")
            result=reprice(n,row,ref)
            print(n,row["trapped_over_passing"],result["eligible"],result["results"][-1],flush=True)
            data["rows"].append(dict(case=case.meta(), raw=row, score=result))
        tmp=OUT.with_suffix(".tmp")
        tmp.write_text(json.dumps(door.clean(data),indent=1,allow_nan=False)+"\n",encoding="utf8")
        tmp.replace(OUT)
    except door._Paused as stop:
        run.close("paused",str(stop))
        return 3
    except BaseException as exc:
        run.close("failed",str(exc))
        raise
    run.finish("T-249 saved")
    return 0


if __name__ == "__main__":
    if sys.argv[1:] not in ([],["--part","Edfuel","--out-dfuel",str(OUT),"--workers","1"]):
        raise ValueError("fixed grid only")
    raise SystemExit(main())
