"""D–T central-cell thresholds, and direct escape without the pumped loss channel."""
import json
from pathlib import Path
from types import SimpleNamespace

import zero_d_advanced_fuels as fuel
import estimate_stage3a_axial_potential as axial
import check_stage3a_door as door

ROOT = Path(__file__).resolve().parents[1]
N = 2e20
TEMPS = (15,20,30)
SPECIES = {"D":(1,2.013553), "T":(1,3.015501)}


def case(t):
    if t not in TEMPS:
        raise ValueError("outside preset")
    return door.dfuel_case(f"DT{t}",{"D":.5,"T":.5},t,N)._replace(species=SPECIES)


def budget(t, density=N, deposition=1.):
    if t <= 0 or density <= 0 or not 0 <= deposition <= 1:
        raise ValueError("invalid budget")
    fusion = density**2/4*fuel.bosch_hale_sv("DT",t)*1e-6*17.6*fuel.MEV
    brem = fuel.brems_W_m3(density,1.,t)
    available = fusion*(.1+deposition*3.5/17.6)-brem
    if available <= 0:
        raise ValueError("no positive budget")
    return dict(fusion_W_m3=fusion, brem_W_m3=brem, available_W_m3=available,
                required_n_tau=3*t*fuel.KEV*density**2/available)


def direct(t):
    c=case(t)
    def species(mass,density):
        return SimpleNamespace(mass=mass, density=density, T_J=c.T, Z=1.)
    d,tr = [species(m*door.AMU,N/2) for _,m in SPECIES.values()]
    electron=species(axial.mq.M_E,N)
    x=c.phi_p*door.E/c.T
    s=axial.plug_state((d,tr,electron),x,R=door.B_T/door.B0)
    rate=.5/s["tau_p_s"]+.5/s["tau_B_s"]
    ion=N*rate*(x+1)*c.T
    e=N*rate*(s["electron_barrier_over_T_e"]+1)*c.T
    return dict(tau_D_s=s["tau_p_s"],tau_T_s=s["tau_B_s"],n_tau=N/rate,
                phi_ion_kV=x*t, electron_x=s["electron_barrier_over_T_e"],
                electron_kV=s["electron_barrier_keV"], ion_W_m3=ion, electron_W_m3=e,
                required_n_tau=N*N*c.T*(x+2+s["electron_barrier_over_T_e"])/budget(t)["available_W_m3"],
                loss_over_budget=(ion+e)/budget(t)["available_W_m3"])


def screen():
    return {str(t):dict(full=budget(t),partial70=budget(t,deposition=.7),direct_only=direct(t))
            for t in TEMPS}


if __name__ == "__main__":
    data=screen()
    print(data,flush=True)
    dest=ROOT/"findings/t243_budget.json"
    tmp=dest.with_suffix(".tmp")
    tmp.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf8")
    tmp.replace(dest)
