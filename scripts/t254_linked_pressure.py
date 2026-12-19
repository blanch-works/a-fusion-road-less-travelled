"""T-254. Equal-volume-per-flux screen only. No magnetic equilibrium is solved."""
from fractions import Fraction
from hashlib import sha256
import json
from math import isclose, pi, prod, sqrt
from pathlib import Path

from scipy.constants import e, mu_0
from scipy.integrate import quad

ROOT = Path(__file__).resolve().parents[1]


def profile(m, shift_beta):
    # At fixed composition and temperature, fusion density scales as p squared.
    # Integrate (1-s²)^(2m) for uniform volume weight on flux s in [0,1].
    moment = prod(Fraction(2*j, 2*j+1) for j in range(1, 2*m+1))
    numeric = quad(lambda s: (1-s*s)**(2*m), 0, 1)[0]
    if abs(float(moment)-numeric) > 1e-13:
        raise ArithmeticError("profile quadrature failed")
    multiplier = 1/sqrt(float(moment))
    peak = 2 * 2e20 * (30000*e) * multiplier
    b_min = sqrt(2*mu_0*peak/shift_beta)
    field_rows = []
    for B in (5., 6.25):
        beta = 2*mu_0*peak/B**2
        # Inverse check at fixed field and fixed 3 GW target: V scales as 1/p².
        v_ratio = (beta/shift_beta)**2
        if not isclose(v_ratio, (b_min/B)**4, rel_tol=1e-12):
            raise ArithmeticError("field inversion failed")
        field_rows.append(dict(mid_T=B, max_axis_T=4*B, beta=beta,
                               below_shift_reference=beta < shift_beta,
                               volume_at_shift_over_reference=v_ratio))
    return dict(m=m, moment_exact=str(moment), moment_quad=numeric,
                peak_over_uniform=multiplier, peak_Pa=peak, shift_beta=shift_beta,
                mid_T_at_shift=b_min, max_axis_T_at_shift=4*b_min, fields=field_rows)


def main():
    data = ROOT/'findings'
    paths = [data/'t243_budget.json', data/'t251_short_mirror.json',
             ROOT/'papers/Qiu_2026_Novel_Linked_Mirror_2610.33529.pdf', Path(__file__)]
    ref, = [r for r in json.loads(paths[1].read_text())['cases'] if r['length_m']==50]
    volume = pi*ref['radius_m']**2*ref['length_m']
    power = volume*json.loads(paths[0].read_text())['30']['full']['fusion_W_m3']
    if not isclose(power, 3e9, rel_tol=1e-10):
        raise ValueError("T-251 reference differs")
    doc = dict(test="T-254", reference_m3=volume, reference_W=power,
               sources={p.name:sha256(p.read_bytes()).hexdigest() for p in paths},
               assumption="R=4, isothermal 30 keV pure 50:50 DT, constant dV/ds. "
                          "Shift reference from Qiu et al. section II, Fig. 9. "
                          "Screen only, no stability or heating inference.",
               rows=[profile(1,.25),profile(3,.15)])
    out = data/'t254_linked_pressure.json'
    temp = out.with_suffix('.tmp')
    temp.write_text(json.dumps(doc,indent=2)+'\n',encoding='utf8')
    temp.replace(out)
    for r in doc['rows']:
        print(r)


if __name__ == '__main__':
    main()
