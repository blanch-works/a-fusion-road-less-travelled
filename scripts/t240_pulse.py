"""T-240. NIAC Fig. 7 axial endpoint and Eq. 4 dwell, SI. Rule W CPU."""
import json
from pathlib import Path
from math import pi, sqrt, isclose, log
import zero_d_advanced_fuels as fuel

ROOT = Path(__file__).resolve().parents[1]
EF = 17.6 * fuel.MEV
N, TSUM = 1.4e25, 15.
R, LENGTH, SPEED, LINER = .0088, .035, 2500., 560000.
DWELL = 2*R/SPEED


def burn(n, ti, tsum, seconds):
    """Flat thermal state, equal fuel, no refuelling. Per initial fuel ion."""
    if not (n > 0 and seconds > 0 and 0 < ti <= tsum and fuel.bh_valid("DT", ti)):
        raise ValueError("bad pulse")
    sv = fuel.bosch_hale_sv("DT", ti)*1e-6
    # dn_i/dt = -n_i^2 <sv>/2. The frozen-density estimate ignores depletion.
    x = n * seconds * sv/2
    burned = x/(1+x)
    thermal = 1.5*tsum*fuel.KEV
    goal = 2*10*thermal/EF
    if goal >= 1:
        raise ValueError("insufficient fuel")
    required = 2*goal/(1-goal)/(sv*n)
    return dict(Ti_keV=ti, Te_keV=tsum-ti, sv_m3_s=sv, fraction_burned=burned,
                Q_fill=burned*EF/(2*thermal), Q_undepleted=x*EF/(2*thermal),
                Q10_time_s=required, dwell_multiple=required/seconds,
                Q10_n_t_s_m3=n*required, maximum_growth_rate_for_100x_s=log(100)/required)


def screen():
    # Geometry affects total fusion energy and liner gain, not gain per thermal fill.
    rows = [burn(N,t,TSUM,DWELL) for t in (7.5, 15.)]
    for row in rows:
        if not isclose(burn(N,row["Ti_keV"],TSUM,row["Q10_time_s"])["Q_fill"],10,rel_tol=1e-12):
            raise ValueError("inverse burn check")
        row["geometry"] = {}
        for name, factor in (("uniform_ellipsoid",2/3),("uniform_cylinder",1.)):
            initial = N*pi*R**2*LENGTH*factor
            thermal = initial*1.5*TSUM*fuel.KEV
            fusion = row["fraction_burned"]*initial*EF/2
            row["geometry"][name] = dict(thermal_J=thermal, fusion_J=fusion,
                                          gain_over_liner=fusion/LINER)
    return dict(test="T-240", n_m3=N, radius_m=R, length_m=LENGTH, velocity_m_s=SPEED,
                inferred_speed_m_s=sqrt(2*LINER/.18), liner_J=LINER, dwell_s=DWELL,
                rows=rows, flat20=burn(1e24,20.,40.,315e-6),
                forecasts=dict(both_below_10=all(r["Q_fill"]<10 for r in rows),
                               equal_needs_over_five=rows[0]["dwell_multiple"]>5),
                scope="NIAC Phase I Eq 4 and Fig 7. Peak plateau only. 15 keV ion limit is formal. "
                      "No ramp, alpha feedback, stability, electrical efficiency or recovery inferred.")


if __name__ == "__main__":
    data = screen()
    out = ROOT/"findings/t240_pulse.json"
    tmp = out.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2,allow_nan=False)+"\n",encoding="utf8")
    tmp.replace(out)
    for r in data["rows"]:
        print(r)
