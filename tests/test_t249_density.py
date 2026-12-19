"""Independent checks using the saved pump probabilities and thermal balance."""
import json
from pathlib import Path
import math
import pytest

ARCHIVE = Path(__file__).resolve().parents[1]/"findings"


@pytest.mark.parametrize("i,n", [(0,1e20),(1,5e19)])
def test_density(i,n):
    sample = json.loads((ARCHIVE/"t249_density.json").read_bytes())["rows"][i]
    ref = json.loads((ARCHIVE/"t243_budget.json").read_bytes())["30"]
    r = sample["raw"]
    s = sample["score"]
    assert sample["case"]["n_central_m3"] == n
    assert r["converged"] and r["f_trapped"] < r["f_pass"] and s["eligible"]
    kT = 30000*1.602176634e-19
    rate = (n/2e20)*sum(.5/ref["direct_only"][k] for k in ("tau_D_s","tau_T_s"))
    a = s["geometry"]["radius_m"]
    volume=math.pi*a*a*300
    assert volume*(n/2e20)**2*ref["full"]["fusion_W_m3"] == pytest.approx(3e9)
    assert len(s["results"])==4
    for x in s["results"]:
        pkey="P_pumped" if x["rate"]=="nominal" else "P_pumped_upper95"
        pump=0
        for species,mass in (("D",2.013553),("T",3.015501)):
            p=r["pops"][species]
            assert sum(p[key] for key in ("P_pumped","P_lost_plug","P_returned","P_still_trapped_at_horizon"))==pytest.approx(1,abs=1e-12)
            pump+=math.sqrt(kT/(2*math.pi*mass*1.6605390666e-27))*p[pkey]/1500
        assert n/pump == pytest.approx(x["n_tau"])
        used = n*kT*((1+113/30)*rate+1.5*pump+(1+x["x"])*(rate+pump))
        free = ref[x["deposition"]]["available_W_m3"]*(n/2e20)**2-used
        assert x["remaining_W"]==pytest.approx(free*volume)
        assert x["chi_before"]==pytest.approx(free*a*a/(2*n*kT))
        assert x["chi_after40"]==pytest.approx((free-4e7/volume)*a*a/(2*n*kT))


def test_length_bound():
    rows=json.loads((ARCHIVE/"t248_bound.json").read_bytes())["rows"]
    assert len(rows)==12
    for r in rows:
        assert r["chi_max_a"] < .5
        assert r["chi_max_a"]*r["length_m"]/r["fusion_GW"]==pytest.approx(
            48.27039391 if r["deposition"]=="full" else 38.39316499)
