"""T-245 geometry sensitivity. Uniform isotropic births. No alpha heating inferred."""
from math import asin, isclose, pi, sqrt
from pathlib import Path
import hashlib
import json
from scipy.integrate import quad


def geometry(radius, length, t, vacuum):
    # The inherited 10 T is a plasma field. Separately reinterpret 10 T as vacuum.
    p = 2*2e20*t*1.602176634e-16
    b2 = 2*1.25663706127e-6*p
    b = sqrt(100-b2) if vacuum else 10.
    beta = b2/(b*b+b2)
    rho = sqrt(2*6.64465734e-27*3500*1.602176634e-16)/(2*1.602176634e-19*b)
    u = sqrt(1-b/50)  # largest |cos pitch| retained by a purely magnetic throat
    k = rho/radius
    if not 0 < k < .5 or 2*rho >= 1-radius:
        raise ValueError("outside specified wall / radius range")
    # Circle of allowed guiding centres lies inside the displaced birth disk.
    intact = u-k*(u*sqrt(1-u*u)+asin(u))+k*k*(u-u**3/3)
    numeric = quad(lambda mu: (1-k*sqrt(1-mu**2))**2,0,u)[0]
    if not isclose(numeric,intact,rel_tol=1e-12):
        raise ArithmeticError("pitch average")
    edge = 1-(1-2*k)**2
    return dict(beta_vac=beta,B_plasma_T=b,rho_perp_m=rho,a_over_rho=1/k,
                within_two_rho=edge,flag=edge>.30 or 1/k<=5,
                magnetic_cone_fraction=1-u, inside_plasma_and_outside_cone=intact,
                inside_1m_wall_and_outside_cone= u, wall_area_m2=2*pi*length)


def main():
    path = Path(__file__).resolve().parents[1]/"findings/t245_size.json"
    rows = []
    for row in json.loads(path.read_bytes())["rows"]:
        a, length, t = row["radius_m"], row["length_m"], row["keV"]
        r = dict(keV=t, length_m=length, GW=row["fusion_GW"], radius_m=a,
                 neutron_1m_wall_W_m2=row["neutron_W_m2"]*a,
                 nominal=geometry(a,length,t,False), depressed=geometry(a,length,t,True))
        rows.append(r)
        g = r["depressed"]
        print(t,length,r["GW"],*[round(g[k],5) for k in ("B_plasma_T","a_over_rho","within_two_rho",
              "inside_plasma_and_outside_cone","inside_1m_wall_and_outside_cone")],r["neutron_1m_wall_W_m2"])
    out = path.with_name("t245_gyro.json")
    tmp = out.with_suffix(".tmp")
    tmp.write_text(json.dumps(dict(test="T-245",size_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                        rows=rows),indent=1,allow_nan=False)+"\n",encoding="utf8")
    tmp.replace(out)


if __name__ == "__main__":
    main()
