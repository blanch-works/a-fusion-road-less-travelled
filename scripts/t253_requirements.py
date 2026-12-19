"""Invert the T-252 electron balance at fixed ion rates and compare limiting orbit geometries."""
from math import sqrt, acos, sin, isclose
from hashlib import sha256
from pathlib import Path
import json
from scipy.integrate import quad
from scipy.optimize import brentq
from t244_charge import barrier
from t246_field import MA, EA, E, N, KT
from t251_short_mirror import DATA, POWER, DRIVE


def requirements(rate, b, cell, saved):
    d = b["direct_only"]
    direct = .5/d["tau_D_s"]+.5/d["tau_T_s"]
    volume = POWER/b["full"]["fusion_W_m3"]
    inventory = volume*N
    current = inventory*rate*E
    def margin(local):
        escaped = direct+(1-local)*rate
        x = barrier(d["electron_x"],(1-local)*rate/direct)
        heat = inventory*KT*(direct*(1+113/30)+1.5*rate*(1+local)+escaped*(1+x))
        return cell["heat_W"]-DRIVE-cell["classical_W"]-heat
    for f,route in ((0.,"end"),(1.,"paired")):
        if not isclose(margin(f),saved[route],abs_tol=.01):
            raise ArithmeticError("endpoint failed")
    threshold = 0. if margin(0)>=0 else brentq(margin,0,1) if margin(1)>=0 else None
    required = .70-margin(0)/(POWER*3.5/17.6)
    a=cell["radius_m"]
    rho=sqrt(2*MA*EA)/(2*E*5.)
    mu=sqrt(1-(1-2*E*d["phi_ion_kV"]*1000/EA)/5)
    if a+2*rho>cell["wall_radius_3MW_m"]:
        raise ValueError("wall intersects gyro-circle")
    intact=quad(lambda angle: sin(angle)*(1-rho*sin(angle)/a)**2, acos(mu), acos(0.))[0]
    if not 0<intact<mu<1:
        raise ArithmeticError("angular integral")
    return dict(total_pumped_A=current, local_fraction_at_70=threshold,
                local_A_both_ends=None if threshold is None else threshold*current,
                end_required_deposition=required, prompt_intact_at_edge=intact,
                prompt_intact_at_wall=mu, core_return_fraction_optimistic=max(0,required-intact)/(mu-intact))


def main():
    paths = [DATA/name for name in ("t243_budget.json","t251_short_mirror.json","t252_barrier.json")]
    b,p,s = (json.loads(x.read_bytes()) for x in paths)
    sha={x.name:sha256(x.read_bytes()).hexdigest() for x in paths+[Path(__file__)]}
    if not s["score"]["eligible"] or any(s["sources"][x.name]!=sha[x.name] for x in paths[:2]):
        raise ValueError("source eligibility")
    cell, = [c for c in p["cases"] if c["length_m"]==50]
    rows={k:requirements(z["rate_s_inv"],b["30"],cell,z["residual_W"])
          for k,z in s["score"]["scenarios"].items()}
    print(rows)
    dest=DATA/"t253_requirements.json"
    tmp=dest.with_suffix(".tmp")
    tmp.write_text(json.dumps(dict(test="T-253",sources=sha,rows=rows),indent=1,allow_nan=False)+"\n",encoding="utf8")
    tmp.replace(dest)


if __name__=="__main__":
    main()
