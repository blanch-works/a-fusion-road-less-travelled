"""Count and locate *all* zeros of an analytic function inside a rectangle (argument principle).

Seeded root finders (Muller, Newton) only return the roots their seeds happen to fall towards.
For an inventory of unstable modes that is not good enough: a missed branch is a silent error.
For a function ``f`` analytic inside a rectangle with no zero on its boundary,

    N = (1 / 2 pi) * (change of arg f around the boundary, counter-clockwise)

is exactly the number of zeros inside.  ``find_zeros_in_box`` evaluates that winding number with
adaptive sampling, bisects the rectangle until every piece holds one zero, and polishes each.
The result says whether the inventory is complete (number of roots found == winding number).

Sampling rule that must be respected by the caller
--------------------------------------------------
Adaptive refinement is triggered by a visible jump in phase or modulus between neighbouring
samples.  A zero just inside an edge combined with a pole-like structure just outside it produces
a full ``2 pi`` turn over a length comparable to their distance from the edge; if the *initial*
spacing is much coarser than that, the turn is invisible.  So ``h_init`` along each edge must be
no larger than the distance from that edge to the nearest singular structure outside the box
(for a dispersion relation searched at ``Im omega >= gamma_lo``: ``h_init <~ gamma_lo`` on the
bottom edge).

That rule matters for the *outer* boundary only.  Interior cut lines are sampled more coarsely
(spacing growing with the height above the bottom edge), because a miscount on a cut line cannot
produce a false "complete": the inventory is declared complete only if as many distinct zeros
were actually located (each polished and lying inside its own leaf box) as the outer winding
number says there are.  A bad cut shows up as a zero that cannot be found, i.e. as a warning.

All evaluation points lie on a dyadic lattice of the root rectangle and are memoised, so the
expensive bottom edge is evaluated once however deep the bisection goes.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import cmath
import math
from typing import Callable

import numpy as np

_LATTICE_BITS = 44          # dyadic lattice 2^44 per side: bisection depth is never the limit
_LATTICE = 1 << _LATTICE_BITS


@dataclass
class ZeroSearchResult:
    """Outcome of ``find_zeros_in_box``."""

    roots: list[complex]
    n_expected: int                 # winding number of the whole rectangle
    complete: bool                  # len(roots) == n_expected and every edge was resolved
    n_evals: int
    warnings: list[str] = field(default_factory=list)


class _Lattice:
    """Memoised evaluation of ``f`` on the dyadic lattice of the root rectangle."""

    def __init__(self, f: Callable[[complex], complex], re_lo: float, re_hi: float, im_lo: float, im_hi: float):
        self.f = f
        self.re_lo, self.im_lo = re_lo, im_lo
        self.w, self.h = re_hi - re_lo, im_hi - im_lo
        self.cache: dict[tuple[int, int], complex] = {}
        # (lattice height, lattice step): vertical lines start with this finer step below that height
        self.v_fine: tuple[int, int] | None = None

    def point(self, ix: int, iy: int) -> complex:
        return complex(self.re_lo + self.w * (ix / _LATTICE), self.im_lo + self.h * (iy / _LATTICE))

    def __call__(self, ix: int, iy: int) -> complex:
        key = (ix, iy)
        val = self.cache.get(key)
        if val is None:
            val = complex(self.f(self.point(ix, iy)))
            self.cache[key] = val
        return val


def _sample_edge(
    lat: _Lattice,
    a: tuple[int, int],
    b: tuple[int, int],
    step: int,
    max_dphi: float,
    max_dlog: float,
    min_step: int,
    max_points: int = 2_000_000,
) -> tuple[list[tuple[int, int]], list[complex], bool]:
    """Adaptive samples of ``f`` along the axis-parallel lattice segment ``a -> b``.

    ``step`` is the initial lattice spacing (a power of two).  Returns the points, the values and
    whether every interval ended up resolved (phase and log-modulus steps below the limits).
    """
    horizontal = a[1] == b[1]
    lo, hi = (a[0], b[0]) if horizontal else (a[1], b[1])
    sign = 1 if hi >= lo else -1
    lo_s, hi_s = min(lo, hi), max(lo, hi)
    # initial coordinates: the end points plus every multiple of `step` strictly between them
    first = (lo_s // step + 1) * step
    coords = [lo_s] + list(range(first, hi_s, step)) + [hi_s]
    if not horizontal and lat.v_fine is not None:
        y_lim, fine = lat.v_fine
        if fine < step and lo_s < y_lim:
            coords += list(range((lo_s // fine + 1) * fine, min(hi_s, y_lim + fine), fine))
    coords = sorted(set(coords))

    def ev(c: int) -> complex:
        return lat(c, a[1]) if horizontal else lat(a[0], c)

    vals = [ev(c) for c in coords]
    resolved = True
    while True:
        new_coords: list[int] = []
        for j in range(len(coords) - 1):
            v0, v1 = vals[j], vals[j + 1]
            gap = coords[j + 1] - coords[j]
            if v0 == 0 or v1 == 0 or not (cmath.isfinite(v0) and cmath.isfinite(v1)):
                bad = True
            else:
                ratio = v1 / v0
                bad = abs(cmath.phase(ratio)) > max_dphi or abs(math.log(abs(ratio))) > max_dlog
            if bad:
                if gap >= 2 * min_step and gap % 2 == 0:
                    new_coords.append(coords[j] + gap // 2)
                else:
                    resolved = False
        if not new_coords:
            break
        merged = sorted(set(coords) | set(new_coords))
        new_vals = {c: ev(c) for c in new_coords}
        old = dict(zip(coords, vals))
        coords = merged
        vals = [old[c] if c in old else new_vals[c] for c in coords]
        if len(coords) > max_points:
            resolved = False
            break
    if sign < 0:
        coords, vals = coords[::-1], vals[::-1]
    pts = [(c, a[1]) if horizontal else (a[0], c) for c in coords]
    return pts, vals, resolved


def _box_winding(
    lat: _Lattice,
    x0: int,
    x1: int,
    y0: int,
    y1: int,
    h_step: Callable[[int], int],
    side_step: int,
    tol: tuple[float, float, int],
) -> tuple[int, bool, complex]:
    """Winding number of the lattice box, whether all edges were resolved, and the first moment.

    The first moment ``(1 / 2 pi i) * contour integral of z d(log f)`` equals the sum of the zeros
    inside; for a box holding one zero it is the zero itself (to the accuracy of the sampling).
    """
    max_dphi, max_dlog, min_step = tol
    edges = (
        ((x0, y0), (x1, y0), h_step(y0)),
        ((x1, y0), (x1, y1), side_step),
        ((x1, y1), (x0, y1), h_step(y1)),
        ((x0, y1), (x0, y0), side_step),
    )
    total = 0.0
    moment = 0j
    all_resolved = True
    for a, b, step in edges:
        pts, vals, ok = _sample_edge(lat, a, b, step, max_dphi, max_dlog, min_step)
        all_resolved &= ok
        for j in range(len(vals) - 1):
            if vals[j] == 0 or vals[j + 1] == 0:
                all_resolved = False
                continue
            dlog = cmath.log(vals[j + 1] / vals[j])
            total += dlog.imag
            z_mid = 0.5 * (lat.point(*pts[j]) + lat.point(*pts[j + 1]))
            moment += z_mid * dlog
    turns = total / (2.0 * math.pi)
    n = int(round(turns))
    if abs(turns - n) > 0.02:
        all_resolved = False
    return n, all_resolved, moment / (2j * math.pi)


def polish_zero(f: Callable[[complex], complex], z0: complex, scale: float, max_iter: int = 40) -> tuple[complex, bool]:
    """Muller iteration from ``z0``; ``scale`` is a length over which ``f`` varies appreciably."""
    h = 0.05 * scale
    p0, p1, p2 = z0 - h, z0 + 1j * h, z0
    f0, f1, f2 = f(p0), f(p1), f(p2)
    for _ in range(max_iter):
        h1, h2 = p1 - p0, p2 - p1
        if h1 == 0 or h2 == 0 or h1 + h2 == 0:
            break
        d1, d2 = (f1 - f0) / h1, (f2 - f1) / h2
        a = (d2 - d1) / (h2 + h1)
        b = a * h2 + d2
        rad = cmath.sqrt(b * b - 4.0 * a * f2)
        den = b + rad if abs(b + rad) >= abs(b - rad) else b - rad
        if den == 0:
            break
        step = -2.0 * f2 / den
        if not cmath.isfinite(step):
            break
        if abs(step) > scale:
            step *= scale / abs(step)
        p0, f0, p1, f1 = p1, f1, p2, f2
        p2 = p2 + step
        f2 = f(p2)
        if not cmath.isfinite(f2):
            return p2, False
        if abs(step) < 1e-13 * max(abs(p2), scale):
            return p2, True
    return p2, abs(f2) < 1e-9 * max(abs(f0), abs(f1), 1e-300)


def find_zeros_in_box(
    f: Callable[[complex], complex],
    re_lo: float,
    re_hi: float,
    im_lo: float,
    im_hi: float,
    *,
    h_bottom: float,
    h_slope: float = 0.25,
    h_side: float | None = None,
    max_dphi: float = 0.5,
    max_dlog: float = 1.5,
    min_box_frac: float = 1e-7,
    h_side_below: tuple[float, float] | None = None,
) -> ZeroSearchResult:
    """All zeros of the analytic function ``f`` in ``[re_lo, re_hi] x [im_lo, im_hi]``.

    ``h_bottom`` is the initial sample spacing along the bottom edge (see the module docstring for
    how small it must be).  A horizontal line at height ``y`` above the bottom edge starts with
    spacing ``h_bottom + h_slope * y`` (structures on or below the bottom edge are at least ``y``
    away from it); vertical lines start with ``h_side`` (default ``(im_hi - im_lo) / 16``).  All
    lines are then refined wherever phase or modulus jump between neighbours.

    ``h_side_below = (im_level, spacing)`` starts vertical lines with ``spacing`` below ``Im z = im_level``.
    It is needed where ``f`` oscillates along the imaginary direction with a known period: the refinement
    test compares neighbouring samples only, so an initial spacing close to a whole number of periods
    hides whole phase turns (found in T-151: the continued grad-B term below the real axis).
    """
    if not (re_hi > re_lo and im_hi > im_lo):
        raise ValueError("find_zeros_in_box: empty rectangle")
    lat = _Lattice(f, re_lo, re_hi, im_lo, im_hi)
    width, height = re_hi - re_lo, im_hi - im_lo

    def to_step(h: float, extent: float) -> int:
        frac = min(1.0, max(h / extent, 2.0 ** (-_LATTICE_BITS + 8)))
        return 1 << int(math.floor(math.log2(frac * _LATTICE)))

    def h_step(iy: int) -> int:
        return to_step(h_bottom + h_slope * height * (iy / _LATTICE), width)

    side_step = to_step(h_side if h_side is not None else height / 16.0, height)
    min_step = max(1, to_step(min_box_frac * min(width, height), max(width, height)) >> 6)
    tol = (max_dphi, max_dlog, min_step)
    if h_side_below is not None and h_side_below[0] > im_lo and h_side_below[1] > 0.0:
        iy = min(_LATTICE, int(math.ceil((h_side_below[0] - im_lo) / height * _LATTICE)))
        lat.v_fine = (iy, to_step(h_side_below[1], height))

    warnings: list[str] = []
    n_total, ok_total, _ = _box_winding(lat, 0, _LATTICE, 0, _LATTICE, h_step, side_step, tol)
    if not ok_total:
        warnings.append("outer boundary not resolved (a zero or a singular structure sits on or next to it)")
    roots: list[complex] = []
    scale = math.hypot(width, height)

    def recurse(x0: int, x1: int, y0: int, y1: int, n_here: int, depth: int) -> None:
        if n_here <= 0:
            return
        bw = width * (x1 - x0) / _LATTICE
        bh = height * (y1 - y0) / _LATTICE
        if n_here == 1:
            _, _, z_guess = _box_winding(lat, x0, x1, y0, y1, h_step, side_step, tol)
            z, ok = polish_zero(f, z_guess, max(bw, bh))
            inside = (
                lat.point(x0, y0).real - 1e-9 * scale <= z.real <= lat.point(x1, y1).real + 1e-9 * scale
                and lat.point(x0, y0).imag - 1e-9 * scale <= z.imag <= lat.point(x1, y1).imag + 1e-9 * scale
            )
            if ok and inside:
                roots.append(z)
                return
        if max(bw / width, bh / height) < min_box_frac or depth > 60:
            warnings.append(
                f"{n_here} zero(s) not separated in box centred {lat.point((x0 + x1) // 2, (y0 + y1) // 2):.6g} "
                f"({bw:.2e} x {bh:.2e})"
            )
            return
        # Split the relatively longer side; if the cut runs through a zero, try nearby cuts.
        split_x = (bw / width) >= (bh / height)
        lo, hi = (x0, x1) if split_x else (y0, y1)
        for num in (8, 7, 9, 6, 10, 5, 11):
            cut = lo + ((hi - lo) * num) // 16
            if cut <= lo or cut >= hi:
                continue
            if split_x:
                n_a, ok_a, _ = _box_winding(lat, x0, cut, y0, y1, h_step, side_step, tol)
                n_b, ok_b, _ = _box_winding(lat, cut, x1, y0, y1, h_step, side_step, tol)
            else:
                n_a, ok_a, _ = _box_winding(lat, x0, x1, y0, cut, h_step, side_step, tol)
                n_b, ok_b, _ = _box_winding(lat, x0, x1, cut, y1, h_step, side_step, tol)
            if ok_a and ok_b and n_a + n_b == n_here and n_a >= 0 and n_b >= 0:
                if split_x:
                    recurse(x0, cut, y0, y1, n_a, depth + 1)
                    recurse(cut, x1, y0, y1, n_b, depth + 1)
                else:
                    recurse(x0, x1, y0, cut, n_a, depth + 1)
                    recurse(x0, x1, cut, y1, n_b, depth + 1)
                return
        warnings.append(
            f"could not find a clean cut for {n_here} zero(s) in box centred "
            f"{lat.point((x0 + x1) // 2, (y0 + y1) // 2):.6g}"
        )

    if n_total > 0:
        recurse(0, _LATTICE, 0, _LATTICE, n_total, 0)
    elif n_total < 0:
        warnings.append(f"negative winding number {n_total}: the function has a pole inside the box")

    roots.sort(key=lambda z: (z.real, z.imag))
    return ZeroSearchResult(
        roots=roots,
        n_expected=n_total,
        complete=bool(ok_total and len(roots) == n_total and n_total >= 0 and not warnings),
        n_evals=len(lat.cache),
        warnings=warnings,
    )
