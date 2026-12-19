"""T-265. Final RF-off sensitivity. 3 m effective barrier with 10 ms pump."""
from hashlib import sha256
import json
from math import isclose
from pathlib import Path
from types import SimpleNamespace
import sys

from math import pi, sqrt
import t252_barrier as prior
import t253_requirements as req
import t259_drift as drift
import t244_charge
from t246_field import KT, N, transport
import t243_budget as b
import t251_short_mirror as short

door = b.door
OUT = short.DATA/"t265_longer.json"
SETTINGS = dict(L_bs=(3.,), taus=(.01,), nA=20000, nB=1000, workers=1)


def price(row, budget, limit):
    score = prior.evaluate(row, budget, limit)
    if not score['eligible']:
        return score
    alpha = short.POWER*3.5/17.6
    factor = 2*pi*50*10*N*KT
    classical = transport(limit['radius_m'], 5., 0.)['ion_classical']
    drift.check(classical*factor, limit['classical_W'])
    for key, popkey in [('nominal', 'P_pumped'), ('upper', 'P_pumped_upper95')]:
        t = score['scenarios'][key]
        ref = req.requirements(t['rate_s_inv'], budget, limit, t['residual_W'])
        t['requirements'] = ref
        base = t['residual_W']['end']
        amps = ref['total_pumped_A']
        v = short.POWER/budget['full']['fusion_W_m3']
        current = minimum = 0.
        for sp, p in row['pops'].items():
            mass = prior.b.case(30).meta()['species'][sp]['A_u']*drift.U
            entry = v*N*.5*drift.E*sqrt(8*KT/(pi*mass))/(2*5*50)
            current += entry*p[popkey]
            minimum += entry*p[popkey]*30000*drift.coldest(p[popkey])
        drift.check(current, amps)
        t['cold_limit_eV'] = minimum/amps
        t['limits'] = {}
        for tag, margin in [('thermal',base),('cold',base+45000*amps-minimum)]:
            required = .70-margin/alpha
            caps = {}
            for label, frac in [('70pct',.70), ('intact',ref['prompt_intact_at_edge']),
                                ('reflected',ref['prompt_intact_at_wall']), ('full',1.)]:
                left = margin + alpha*(frac-.70)
                raw = left + limit['classical_W']
                caps[label] = dict(deposition=frac, after_classical_W=left,
                                   total_radial_W=raw, chi_signed_m2_s=raw/factor)
            t['limits'][tag] = dict(required=required, cases=caps)
        drift.check(t['limits']['thermal']['required'], ref['end_required_deposition'])
    return score


def main():
    if OUT.exists():
        raise FileExistsError(OUT)
    files = [short.DATA/s for s in ("t243_budget.json","t251_short_mirror.json")]
    budget, parent = [json.loads(p.read_bytes()) for p in files]
    limit, = [r for r in parent["cases"] if r["length_m"]==50]
    sources = {p.name:sha256(p.read_bytes()).hexdigest() for p in files+
               [Path(__file__),Path(door.__file__),Path(short.__file__),Path(b.__file__),
                Path(prior.__file__),Path(req.__file__),Path(drift.__file__),Path(t244_charge.__file__),
                Path(transport.__code__.co_filename),prior.OUT]}
    if sources["t243_budget.json"]!=parent["inputs"]["t243_budget.json"]:
        raise ValueError("budget mismatch")
    previous = json.loads(prior.OUT.read_bytes())
    if any(sources[k] != val for k,val in previous['sources'].items()):
        raise ValueError('T-252 sources changed')
    case=b.case(30)
    if case.meta()!=previous['case'] or any(list(v) != previous['settings'][k] if isinstance(v,tuple)
            else v != previous['settings'][k] for k,v in SETTINGS.items() if k!='L_bs'):
        raise ValueError('parent mismatch')
    tag="T265 "+sources["check_stage3a_door.py"][:12]
    phases=[(tag,case.order,dict(SETTINGS,sens=()),"T")]
    original=door.__file__
    try:
        door.__file__=__file__
        run=door._ERun(SimpleNamespace(workers=1,smoke=False,fresh=False),"Edfuel",OUT,
                       "T-265 3 m effective barrier",phases)
    finally:
        door.__file__=original
    try:
        st,tp,fp=door.iterate_E(case=case,units=run.case(tag),**SETTINGS,log=lambda m:print(m,flush=True))
        row,=door.case_rows_E(st,tp,fp,L_cs=(50.,),case=case)
        score=price(row,budget["30"],limit)
        data=dict(test="T-265",sources=sources,settings=SETTINGS,case=case.meta(),raw=row,score=score)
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
    run.finish("T-265 saved")
    return 0


if __name__=="__main__":
    if sys.argv[1:] not in ([],["--part","Edfuel","--out-dfuel",str(OUT),"--workers","1"]):
        raise ValueError("fixed case only")
    raise SystemExit(main())
