"""T-264: necessary condition on same-sense coaxial vacuum loops. CPU seconds."""
from hashlib import sha256
import json
from math import acosh, cosh, exp, isclose, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import gammainc, gamma


def check(ok, why):
    if not ok:
        raise ValueError(why)


def main():
    folder = Path(__file__).resolve().parents[1]/'findings'
    prior = folder/'t263_flare.json'
    source = folder/'t252_barrier.json'
    prev = json.loads(prior.read_bytes())
    check(prev['sources'][source.name] == sha256(source.read_bytes()).hexdigest(), 'parent')
    case = json.loads(source.read_bytes())
    d = case['raw']['f_scat_equiv_used']
    limit = case['raw']['L_b']
    turn = case['case']['phi_p_V']/30000
    check(turn == 113/30 and d == prev['used_density_fraction'] and limit == 1.5, 'settings')
    # Normalised axial loop kernel f(x)=(1+x^2)^(-3/2).
    # 12/5 - f''/f = (3/5)(2 x^2 - 3)^2 / (1+x^2)^2.
    c = sqrt(12/5)
    b = .06
    end = acosh(1/b)/c
    def weight(u):
        return sqrt(max(0, (1-b*cosh(c*u))/(1-b)))
    width = quad(weight, 0., end, epsabs=1.e-12, epsrel=1.e-12)[0]
    # Remove endpoint square root with u=end*(1-t^2).
    grids = []
    for n in (512, 1024, 2048):
        t = np.linspace(0, 1, n+1)
        g = 2*end*t*np.sqrt(np.maximum(0, (1-b*np.cosh(c*end*(1-t*t)))/(1-b)))
        grids.append(float(np.trapezoid(g, t)))
    check(abs(grids[-1]-width) < 1.e-6 and abs(grids[0]-width) < 2.e-6, 'width')
    # Test upper curvature ratio at its maximum and off it by finite differences.
    x = np.r_[np.linspace(-10, 10, 401), sqrt(1.5)]
    def loop(u):
        return (1+u*u)**-1.5
    h = .0002
    ratio = (loop(x+h)+loop(x-h)-2*loop(x))/(h*h*loop(x))
    check(abs(ratio.max()-c*c) < 1.e-6 and
          np.max(abs(ratio-3*(4*x*x-1)/(1+x*x)**2)) < 1.e-6, 'curvature')
    # Integral of x exp(-x)/sqrt(x+1), x = W/T. Shift x+1 for
    # independent incomplete gamma check. Charge no trapped scatterers.
    def density(upper):
        norm = .3/(5*sqrt(4*pi))
        num = quad(lambda x: x*exp(-x)/sqrt(x+1), 0., upper, epsabs=1.e-12)[0]
        def part(k):
            return gamma(k)*(gammainc(k, 1+upper)-gammainc(k, 1))
        check(isclose(num, exp(1)*(part(1.5)-part(.5)), rel_tol=1.e-11), 'flux')
        return num*norm
    outgoing = density(float('inf'))
    returning = density(turn)
    check(isclose(outgoing, prev['speed_only_quadrature'], rel_tol=1.e-10), 'outgoing')
    rmax = limit*d/(outgoing+returning)/width
    r = 1.45
    rep = dict(test='T-264', sources={p.name: sha256(p.read_bytes()).hexdigest()
                                     for p in (prior, source, Path(__file__))},
               f_out=outgoing, f_return=returning, f_used=d,
               length_per_radius=end, weighted_per_radius=width, grids=grids,
               radius_m=r, minimum_flare_m=r*end, minimum_weighted_m=r*width,
               equivalent_m=r*width*(outgoing+returning)/d, required_m=limit,
               maximum_min_radius_m=rmax, outgoing_only_radius_m=limit*d/(width*outgoing),
               required_return_fraction=max(0., (limit*d/(width*r)-outgoing)/returning),
               excluded=r > rmax)
    (folder/'t264_coils.json').write_text(json.dumps(rep, indent=2, allow_nan=False)+'\n', encoding='utf8')
    print(rep)


if __name__ == '__main__':
    main()
