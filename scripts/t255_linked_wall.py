"""T-255. Scaled circular first wall, using the T-254 volume and Qiu's axis."""
from hashlib import sha256
import json
from math import isclose, pi, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STRAIGHT, BEND, MID, XI = 4.8, 1.2, 0.2, 0.41
LENGTH = 2 * (STRAIGHT + pi * BEND)


def envelope(volume, neutron_mw, f, load):
    # First-order A(l) = A_mid B_min/B(l). Endpoints bound the mean.
    scale = (volume / (pi * MID**2 * LENGTH * f)) ** (1/3)
    straight, bend, mid = scale * STRAIGHT, scale * BEND, scale * MID
    axis = 2 * (straight + pi * bend)
    # Max first-order ellipse at the weakest field. These need not coincide.
    major = mid * sqrt((1 + XI) / (1 - XI))
    area = neutron_mw / load
    wall_for_load = area / (2 * pi * axis)
    wall = max(major, wall_for_load)
    # If we vary bend alone, d > r_wall and 2 pi d (2 straight + 2 pi d) > area.
    # This is a zero-build geometric infimum at fixed straight and plasma envelope.
    turn = (sqrt(straight**2 + area) - straight) / (2 * pi)
    checks = [(axis * pi * mid**2 * f, volume),
              (4*pi*turn*straight + (2*pi*turn)**2, area),
              (neutron_mw / (2*pi*wall_for_load*axis), load)]
    if any(not isclose(x, y, rel_tol=1e-12) for x, y in checks):
        raise ArithmeticError("volume or area closure")
    return dict(mean_Bmin_over_B=f, load_MW_m2=load, scale=scale,
                straight_m=straight, bend_m=bend, axis_loop_m=axis,
                midpoint_radius_m=mid, first_order_major_bound_m=major,
                radius_for_load_m=wall_for_load, zero_gap_wall_m=wall,
                radial_space_m=bend-wall, minimum_bend_infimum_m=max(major, turn),
                wall_outer_length_m=straight+2*(bend+wall), wall_outer_width_m=2*(bend+wall))


def main():
    src = ROOT/'findings/t254_linked_pressure.json'
    ref = json.loads(src.read_text(encoding='utf8'))
    paper = ROOT/'papers/Qiu_2026_Novel_Linked_Mirror_2610.33529.pdf'
    files = [src, paper, Path(__file__)]
    digests = {p.name: sha256(p.read_bytes()).hexdigest() for p in files}
    if (ref['test'] != 'T-254' or ref['sources'][paper.name] != digests[paper.name]
            or not isclose(ref['reference_W'], 3e9, rel_tol=1e-10)):
        raise ValueError('changed reference')
    neutron = ref['reference_W'] * 1e-6 * 14.1/17.6
    rows = [envelope(ref['reference_m3'], neutron, f, q)
            for q in (2, 3) for f in (.25, 1.)]
    # Each slack bound shrinks as f grows. Plasma radius and bend both
    # scale as f^(-1/3), whereas the load-limited radius grows as f^(1/3).
    for low, high in (rows[:2], rows[2:]):
        if not low['radial_space_m'] > high['radial_space_m']:
            raise ArithmeticError('wrong endpoint order')
    result = dict(test='T-255', sources=digests, neutron_MW=neutron,
                  volume_m3=ref['reference_m3'], rows=rows,
                  assumptions='First order, circular swept tube, global mean, no build or axis shift.')
    out = ROOT/'findings/t255_linked_wall.json'
    tmp = out.with_suffix('.tmp')
    tmp.write_text(json.dumps(result, indent=2)+'\n', encoding='utf8')
    tmp.replace(out)
    for row in rows:
        print({k: round(v, 3) for k, v in row.items()})


if __name__ == '__main__':
    main()
