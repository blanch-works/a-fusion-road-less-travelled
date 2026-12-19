"""T-246. Ratio-preserving scaling of T-243 through T-245. No orbit integration."""
from math import asin, sqrt, pi, isclose
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/"findings"
E, MU0, EPS0 = 1.602176634e-19, 1.25663706127e-6, 8.8541878128e-12
N, KT = 2e20, 30000*E
MI = (2.013553+3.015501)*.5*1.66053906660e-27
MA, EA = 6.64465734e-27, 3.5e6*E


def retained(a, field, plug_V):
    # At the throat, parallel energy = E[1 - R(1 - mu^2)] - q phi.
    u = sqrt(1 - (1-2*E*plug_V/EA)/5)
    rho = sqrt(2*MA*EA)/(2*E*field)
    k = rho/a
    if not 0 < k < .5 or not 0 < u <= 1 or a+2*rho > 1:
        raise ValueError("outside geometry")
    keep = u - k*(asin(u)+u*sqrt(1-u*u)) + k*k*(u-u**3/3)
    return dict(rho_m=rho, a_over_rho=1/k, edge_births=1-(1-2*k)**2,
                intact=keep, in_1m_wall=u)


def transport(a, field, area_budget):
    v = sqrt(KT/MI)
    omega = E*field/MI
    rho = v/omega
    ti = 12*pi**1.5*EPS0**2*sqrt(MI)*KT**1.5/(N*E**4*20)
    classical = 2*rho*rho/ti
    gb = rho*rho*v/a
    bohm = KT/(16*E*field)
    # Ion-equivalent, q = n chi kT / L_T, assign all loss allowance to ions.
    limit = area_budget*a/(N*KT)
    return dict(chi_limit_a=limit, chi_limit_tenth=limit/10,
                ion_classical=classical, gyro_Bohm=gb, Bohm=bohm,
                ratio_to_gB=limit/gb, classical_W_m2=N*KT*classical/a,
                gB_W_m2=N*KT*gb/a, ion_tau_s=ti, ion_mfp_m=v*ti, rho_i_m=rho)


def main():
    paths = [DATA/name for name in ("t243_pump.json","t244_charge.json","t245_size.json")]
    raw, charge, size = [json.loads(p.read_bytes()) for p in paths]
    hashes = {p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in paths+[Path(__file__)]}
    if (hashes[paths[0].name] != charge["sources"][paths[0].name] or
            hashes[paths[1].name] != size["sources"][paths[1].name]):
        raise ValueError("inputs changed")
    case = raw["temperatures"]["30"]["case"]
    if not isclose(case["phi_p_V"],113000) or case["n_central_m3"] != N:
        raise ValueError("case changed")
    req = max(r["alpha_required"] for r in charge["rows"] if r["keV"]==30 and r["length_m"]==300)
    rows = []
    for s in size["rows"]:
        if not s["both_routes_positive"]:
            continue
        if (s["keV"],s["length_m"]) != (30,300):
            raise ValueError("unexpected survivor")
        a = s["radius_m"]
        for b in (4.,5.,10.):
            beta = 4*MU0*N*KT/(b*b+4*MU0*N*KT)
            alpha = retained(a,b,case["phi_p_V"])
            tr = transport(a,b,s["residual_W_m2"])
            # Geometric plug-only ceiling on the immediate-absorption model.
            for label, fraction in [("edge",alpha["intact"]),("wall",alpha["in_1m_wall"])]:
                alpha[label+"_positive_margin"] = fraction>req
            row = dict(fusion_GW=s["fusion_GW"], a_m=a, B_plasma_T=b, B_throat_T=5*b,
                       B_barrier_T=.3*b, beta_vac=beta, alpha_required=req, alpha=alpha, transport=tr)
            print(s["fusion_GW"], b, *(round(x,6) for x in (beta,alpha["a_over_rho"],alpha["edge_births"],
                  alpha["intact"],alpha["in_1m_wall"],req,tr["chi_limit_a"],tr["ion_classical"],
                  tr["gyro_Bohm"],tr["Bohm"],tr["ratio_to_gB"])))
            rows.append(row)
    if len(rows)!=6:
        raise ValueError("missing geometry")
    out = DATA/"t246_field.json"
    tmp = out.with_suffix(".tmp")
    tmp.write_text(json.dumps(dict(test="T-246",sources=hashes,rows=rows),indent=1,allow_nan=False)+"\n",encoding="utf8")
    tmp.replace(out)


if __name__ == "__main__":
    main()
