"""T-263. One-way pitch diffusion in the inherited mirror flare, RF off.

CPU, seconds. Full entering flux, collisionless streaming background as
in part E. First order in scattering, no inference about the pump drain.
"""
import hashlib
import json
from math import acosh, cosh, exp, log, pi, sqrt, tanh
from pathlib import Path

import numpy as np
from scipy.integrate import quad

import check_stage3a_door as door

ROOT = Path(__file__).resolve().parents[1]


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def check(ok, message):
    if not ok:
        raise ValueError(message)


def local_ratio(b, phi, w, y):
    # b = B/Bt. W, phi in keV and kV. Factor out n/n_flat and Bb/B.
    k, kb = w - phi, w + 30
    return kb/k * np.sqrt((1-y*w*b/k)/(1-y*w*.06/kb))


def raw(b, phi, w, y):
    # Independent pitch derivative by centred differences. Drop common
    # constants and use v in units where K=v^2. Scatterer density = b.
    k = w - phi
    v = np.sqrt(k)
    angle = np.arcsin(np.sqrt(y*w*b/k))
    h = 1.e-5
    dy = (np.sin(angle+h)**2 - np.sin(angle-h)**2)*k/(2*h*w*b)
    return dy**2 * b / v**3 / (v*np.cos(angle))


def main():
    parent = ROOT/'findings/t252_barrier.json'
    data = json.loads(parent.read_bytes())
    model = Path(door.__file__)
    check(sha(model) == data['sources'][model.name], 'part E source')
    r, c = data['raw'], data['case']
    used = r['f_scat_equiv_used']
    check(r['converged'] and r['L_b'] == 1.5 and r['L_rf_equiv'] == -6.5
          and c['T_fuel_keV'] == 30 and c['phi_b_V'] == -30000
          and c['phi_p_V'] == 113000 and c['central_mix_by_number'] == {'D': .5, 'T': .5}
          and all(p['f_scat'] == used for p in r['pops'].values()), 'parent')
    width, lo, hi = door.W_T, .5, 7.5
    plug = door.COIL_Z0 + r['L_rf_equiv'] + 6
    check((width, door.W_P, plug, door.B_T, r['B_b']) == (1.5, 1., 8.5, 50., 3.), 'field')
    # Bound rising plug term at right endpoint against throat depression
    # at left in each subinterval, in kV. Clip the tiny positive tail
    # upstream of lo to zero to match part E entry at zero potential.
    for a, b in [(lo, 6.5), (6.5, hi)]:
        check(143*(1+tanh(b-plug))/2 < 30*tanh(a/width)**2, 'potential sign')
    # Gamma/n = sqrt(T/2 pi m)/5 in the cell. Multiply by B/B0
    # and 1/sqrt(2*(<W>+T)/m) for a lower bound on n_out/n.
    # Evaluate the coefficient at B=Bb, since B/Bb cancels in dy^2.
    fmin = .3/(5*sqrt(12*pi))
    analytic = width*log(cosh(hi/width)/cosh(lo/width))
    length = analytic*fmin/used
    cap = r['L_b']*used/fmin
    limit = width*acosh(cosh(lo/width)*exp(cap/width))
    check(abs(quad(lambda z: tanh(z/width), lo, hi)[0]-analytic) < 1.e-12, 'integral')
    check(abs(width*log(cosh(limit/width)/cosh(lo/width))-cap) < 1.e-12, 'limit')
    # Independently integrate the entering flux distribution for the
    # flattest, fastest case, bounding parallel speed by total speed.
    integral = .3/(5*sqrt(4*pi))*quad(lambda x: x*exp(-x)/sqrt(x+1), 0, np.inf)[0]
    check(fmin < integral < r['f_pass'], 'outgoing normalisation')
    grids = []
    for n in (128, 256, 512):
        z = np.linspace(lo, hi, n+1)
        field, _, pot, _ = door.profiles(z, r['B_b'], r['L_rf_equiv'])
        b, phi = field/door.B_T, pot/10000
        check(np.all((phi <= 0) & (phi >= -30)), 'potential')
        lower = np.sqrt((1-b)/.94)
        check(np.max(abs(lower-np.tanh(z/width))) < 1.e-13, 'shape')
        error = 0.
        for w in (1., 30., 60., 150., 300.):
            for y in (.01, .5, .99, 1.):
                numeric = raw(b, phi, w, y)/raw(.06, -30., w, y)
                ratio = local_ratio(b, phi, w, y)
                error = max(error, float(np.max(abs(numeric/ratio-1))))
                check(np.all(ratio >= lower), 'pointwise bound')
        check(error < 1.e-7, 'pitch derivative')
        grids.append(dict(intervals=n, max_relative_error=error,
                          integral_m=float(np.trapezoid(lower, z))))
    errors = [abs(g['integral_m']-analytic) for g in grids]
    check(errors[2] < 1.1e-5 and errors[0] > 3*errors[1] > 9*errors[2], 'convergence')
    report = dict(test='T-263', sources={p.name: sha(p) for p in (parent, model, Path(__file__))},
                  z_m=[lo, hi], plug_centre_m=plug, used_density_fraction=used,
                  jensen_density_at_Bb=fmin, speed_only_quadrature=integral,
                  weighted_width_m=analytic, max_weighted_width_m=cap,
                  latest_end_from_lo_m=limit, equivalent_length_floor_m=length,
                  flat_m=r['L_b'], exceeds=length > r['L_b'], checks=grids)
    out = ROOT/'findings/t263_flare.json'
    out.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n', encoding='utf8')
    print(report)


if __name__ == '__main__':
    main()
