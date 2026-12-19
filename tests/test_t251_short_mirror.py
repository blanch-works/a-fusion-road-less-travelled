"""Check the rescaling using the parent pitch kernel, plus independent power accounting."""
import importlib
import json
import math
from pathlib import Path
import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def model(tmp_path,monkeypatch):
    monkeypatch.setenv("OPENTRAP_HOME",str(tmp_path))
    monkeypatch.syspath_prepend(str(ROOT/"scripts"))
    return importlib.import_module("t252_barrier")


@pytest.mark.parametrize("n",[1.e20,5.e19])
@pytest.mark.parametrize("sp",["D","T"])
def test_invariant(model,n,sp):
    door = model.door
    ref=model.b.case(30)
    old=ref._replace(n_central=n)
    ratio=n/ref.n_central
    # RF off. The length argument enters here as L_rf + LB_EXTRA.
    for energy,pitch in [(0.5,.99),(2.,.2),(6.,.8)]:
        W=energy*ref.T
        mu=pitch*W/door.B_T
        def variance(c,length):
            return door.sigma2_pass(sp,W,mu,3.,length-door.LB_EXTRA,.1,case=c)
        assert variance(ref,6*ratio)==pytest.approx(variance(old,6),rel=1e-12,abs=0.)
    def time(c,L):
        return door.t_pass_mean(sp,3.,L,case=c,nW=80,ny=40)
    assert time(old,6)/.01==pytest.approx(time(ref,6*ratio)/(.01*ratio),rel=1e-12)


def read(name):
    return json.loads((ROOT/"findings"/name).read_bytes())


def test_endpoints():
    cases=read("t251_short_mirror.json")["cases"]
    budget=read("t243_budget.json")["30"]
    d=budget["direct_only"]
    v=3.e9/budget["full"]["fusion_W_m3"]
    for case in cases:
        L=case["length_m"]
        assert case["neutron_W_m2"]*case["radius_m"]==pytest.approx(3.e6*case["wall_radius_3MW_m"])
        remaining=case["heat_W"]-v*(d["electron_W_m3"]+d["ion_W_m3"])-4.e7-case["classical_W"]
        for row in case["rows"]:
            assert row["paired"]["residual_W"]==pytest.approx(remaining-3*2e20*30000*1.602176634e-19*v*row["pump_s_inv"])
            assert row["end"]["residual_W"] < row["paired"]["residual_W"]
            assert row["L_b_m"]/row["pump_time_s"]==pytest.approx(600.)
            assert row["L_b_m"]*2e20==pytest.approx(row["parent_density"]*6)
        assert case["classical_W"]/L==pytest.approx(26482980/300,rel=1e-6)


def test_saved_barrier():
    data=read("t252_barrier.json")
    r=data["raw"]
    assert (r["L_C"],r["L_b"],r["tau_pump_s"])==(50.,1.5,.01)
    for label,k in [("nominal","tau_drain_s"),("upper","tau_drain_lower95_s")]:
        z=data["score"]["scenarios"][label]
        assert z["rate_s_inv"]==pytest.approx(sum(.5/v[k] for v in r["drain"].values()))
        end=z["balances"]["end"]
        def current(x):
            return (math.exp(-x)+.5*math.sqrt(math.pi/x)*math.erfc(math.sqrt(x)))/x
        d=read("t243_budget.json")["30"]["direct_only"]
        rate=.5/d["tau_D_s"]+.5/d["tau_T_s"]
        assert current(end["electron_x"])/current(d["electron_x"])==pytest.approx(1+z["rate_s_inv"]/rate)
    assert data["score"]["eligible"]==(r["converged"] and r["trapped_over_passing"]<=1)


def test_partial_current(model):
    q=importlib.import_module("t253_requirements")
    data=read("t253_requirements.json")["rows"]
    raw=read("t252_barrier.json")["score"]["scenarios"]
    b=read("t243_budget.json")["30"]
    cell,=[x for x in read("t251_short_mirror.json")["cases"] if x["length_m"]==50]
    for name,z in data.items():
        req=z["end_required_deposition"]
        assert (0.7-req)*3.e9*3.5/17.6==pytest.approx(raw[name]["residual_W"]["end"])
        u=z["prompt_intact_at_wall"]
        k=math.sqrt(2*q.MA*q.EA)/(2*q.E*5*cell["radius_m"])
        analytic=u-k*(math.asin(u)+u*math.sqrt(1-u*u))+k*k*(u-u**3/3)
        assert z["prompt_intact_at_edge"]==pytest.approx(analytic)
    z=data["upper"]
    f=z["local_fraction_at_70"]
    direct=b["direct_only"]
    d=.5/direct["tau_D_s"]+.5/direct["tau_T_s"]
    r=raw["upper"]["rate_s_inv"]
    x=q.barrier(direct["electron_x"],r*(1-f)/d)
    volume=3.e9/b["full"]["fusion_W_m3"]
    ion=raw["upper"]["balances"]["end"]["ion_W_m3"]*volume
    local=z["local_A_both_ends"]*45000
    electron=(d*q.N*volume*q.E+z["total_pumped_A"]-z["local_A_both_ends"])*30000*(1+x)
    assert ion+local+electron+4.e7+cell["classical_W"]==pytest.approx(cell["heat_W"],rel=1.e-10)
