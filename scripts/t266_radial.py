"""Transfer sensitivity only. No measured heat coefficient is inferred.

CPU seconds under Rule W. Pratt & Horton 2006, p. 042513-3, Tables I-II,
Eqs. (3), (5) and (6). Use a common effective D-T mass when scaling.
"""
from hashlib import sha256
import json
from math import isclose, pi, sqrt
from pathlib import Path

from scipy.constants import e, m_e, mu_0, atomic_mass

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'findings'
PAPER = ROOT / 'papers/Pratt_Horton_2006_PoP13_042513.pdf'
PARENT = DATA / 't249_density.json'
MI = (2.013553 + 3.015501)*atomic_mass/2


def check(value, ref):
    if not isclose(value, ref, rel_tol=1.e-10, abs_tol=1.e-12):
        raise ValueError((value, ref))


def etg(n, ev, b, length):
    # Use thermal pressure n kTe and sound radius sqrt(mi kTe)/(e B).
    beta_e = 2*mu_0*n*e*ev/b**2
    rho_s = sqrt(MI*e*ev)/(e*b)
    coefficient = m_e/(MI*beta_e)*rho_s/length*ev/b
    check(coefficient, m_e*sqrt(e*ev/MI)/(2*mu_0*n*e**2*length))
    return coefficient


def main():
    hashes = {p.name: sha256(p.read_bytes()).hexdigest() for p in (Path(__file__), PARENT, PAPER)}
    if (hashes[PARENT.name] != '777a154af93c55a35f03c4050d6fad456de8a55542cc0adc77b7f326d4fb0bfc'
            or hashes[PAPER.name] != '43381b7716a784324f3be9a6dbf9ff20fe126d1e502aaba855680f746e82e3ba'):
        raise ValueError('inputs changed')
    n, ev, b, L = 5e19, 30000., 5., 300.
    row, = [x for x in json.loads(PARENT.read_bytes())['rows'] if x['case']['n_central_m3'] == n]
    if not row['score']['eligible'] or row['case']['T_fuel_keV'] != ev/1000:
        raise ValueError('parent point')
    g = row['score']['geometry']
    a, area = g['radius_m'], g['area_m2']
    check(area, 2*pi*a*L)
    # Two literal readings of the FR column. Keep their rounded input
    # audit separate from a rescaling that uses consistent SI quantities.
    literal = .06*m_e/(MI*.27)*.013/1.5*2.e4
    table = .24
    base = etg(1.e20, 60000., 3., 1.5)
    rows = []
    for frac in (1., .1):
        lt = frac*a
        k = etg(n, ev, b, lt)
        check(k, etg(n, ev, 2*b, lt))
        coeff = .06*k
        scaled = table*k/base
        check(scaled, table*(1.e20/n)*sqrt(ev/60000.)*1.5/lt)
        unit = area*n*e*ev/lt
        limits = {}
        for q in row['score']['results']:
            if q['deposition'] != 'partial70':
                continue
            available = q['remaining_W']-40.e6
            chi = available/unit
            check(chi, frac*q['chi_after40'])
            limits[q['rate']] = dict(W=available, W_m2=available/area,
                                     chi_sum=chi, max_c_electron_only=chi/k,
                                     remainder_literal_W=available-unit*coeff,
                                     remainder_table_W=available-unit*scaled)
        if set(limits) != {'nominal', 'upper'}:
            raise ValueError('rates')
        rows.append(dict(L_over_a=frac, limits=limits, literal_chi_e=coeff,
                         table_chi_e=scaled, literal_W=unit*coeff, table_W=unit*scaled))
    for key in ('literal_W','table_W'):
        check(rows[1][key], 100*rows[0][key])
    report = dict(test='T-266', sources=hashes, radius_m=a, length_m=L, area_m2=area,
                  n_m3=n, T_eV=ev, B_T=b, beta_e=2*mu_0*n*e*ev/b**2,
                  paper_FR=dict(eq3_rounded=literal, eq3_SI=.06*base, table_II=table,
                                implied_c_SI=table/base), rows=rows,
                  scope='electron-only extrapolation versus the whole radial allowance')
    out = DATA/'t266_radial.json'
    with out.open('x', encoding='utf8') as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write('\n')
    print(report)


if __name__ == '__main__':
    main()
