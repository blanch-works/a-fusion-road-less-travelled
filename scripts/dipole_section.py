"""Whole-vessel dipole cutaway, based on the three-quarter proof.

Horizontal dimensions in metres from Simpson et al., preprint p. 16
Fig. 13 (Reactor A). Journal pp. 2, 8 and 9, Figs. 1 and 9 and §2.2.7
show the top magnet and rising dock. The dock's raised centre and seat
are schematic. Only the floating magnet contributes to the field here.
"""
from functools import lru_cache

import numpy as np
from scipy.special import ellipe, ellipk

if __package__:
    from .catalogue_sections import Section, node, points
else:
    from catalogue_sections import Section, node, points

SCALE = 272 / 25.88
RING = (7.05 + 4.08) / 2
WIRE = (7.05 - 4.08) / 2
WALL = 20.59
X, Y = 480, 245
LEVELS = (20.25, 17.6, 15.2, 13.1, 11.2, 9.5)
VIEW = np.sqrt(1-(31/(RING*SCALE))**2)


def psi(r, z):
    """R A_phi for one circular filament, omitting the common current factor.

    The elliptic functions take parameter m = k squared. Use the analytic
    axis limit since the expression subtracts two nearly equal numbers.
    """
    m = 4*RING*r / ((RING+r)**2 + z*z)
    return np.sqrt(RING*r/np.maximum(m, 1e-18))*((2-m)*ellipk(m)-2*ellipe(m))


@lru_cache(maxsize=None)
def surface(radius):
    """Invert psi on rays from the filament. Radius is the outer equatorial intercept."""
    t = np.linspace(0, 2*np.pi, 321)
    u, v = np.cos(t), np.sin(t)
    level = psi(radius, 0.)
    lo = np.zeros_like(t)
    hi = np.minimum(2*WALL, RING/np.maximum(-u, .001))
    for _ in range(45):
        d = .5*(lo+hi)
        high = psi(np.maximum(RING+d*u, 0), d*v) > level
        lo, hi = np.where(high, d, lo), np.where(high, hi, d)
    r, z = RING+d*u, d*v
    assert np.max(abs(psi(r, z)/level-1)) < 1e-9
    assert min(r) > 0 and max(r) <= WALL+1e-7
    return np.array([r, z]).T


def xy(p, side, view):
    return np.array([X+side*SCALE*p[:, 0], Y-SCALE*view*p[:, 1]]).T


def head(layer, p, direction, size, colour):
    t = direction/np.linalg.norm(direction)
    n = np.array([-t[1], t[0]])
    base = p-size*t
    node(layer, "polygon", points=points([p, base+.42*size*n, base+.16*size*t,
                                         base-.42*size*n]), fill=colour)


def projected_band(radius, view, *, compact=False):
    """Envelope of the projected circles swept out by a flux surface."""
    r, z = surface(radius)[:161].T
    x = radius*np.sin(np.linspace(0, np.pi/2, 21 if compact else 145))
    reach = r[:, None]**2-x**2
    base = np.sqrt((1-view**2)*np.maximum(0, reach))
    outer = np.max(np.where(reach >= -1e-9, base+view*z[:, None], 0), axis=0)
    inner = np.min(base-view*z[:, None], axis=0)

    def perimeter(w, h, reverse=False):
        u = np.r_[-w[:0:-1], w]
        v = np.r_[h[:0:-1], h]
        if reverse:
            v = -v
        xy = zip(X+SCALE*np.r_[u, u[::-1]], Y+SCALE*np.r_[v, -v[::-1]])
        # Only the soft background bands use whole pixels in production.
        data = " ".join(f"{a:.0f},{b:.0f}" for a, b in xy) if compact else points(xy)
        return "M"+data+"Z"

    outline = perimeter(x, outer)
    if inner[0] > 0:
        stop = np.argmax(inner <= 0)
        outline += perimeter(x[:stop+1], np.maximum(0, inner[:stop+1]), True)
    return outline


def field(c):
    # The projected glow fills nested surfaces. Shade the meridional lobes
    # a little more strongly so that the hole and the two sides read at 250 px.
    for r in np.linspace(20.0, 7.65, 19):
        node(c.g, "path", d=projected_band(r, VIEW, compact=True), fill="blue",
             opacity=round(.012+.035*(20-r)/12.35, 4))
    for sign in (-1, 1):
        for r in np.linspace(18.9, 8.4, 7):
            p = xy(surface(r)[::5], sign, VIEW)
            node(c.g, "path", d="M"+points(p)+"Z", fill="blue", opacity=.049)

    # The solid torus and the raised seat occlude one continuous area.
    # Leave a few pixels of clearance and keep the centre of the bore quiet.
    clip = node(node(c.g, "defs"), "clipPath", id="field-window")
    node(clip, "path", fill="ink", d="M250 120H710V345H250Z "
         "M400 245V264A80 48 0 0 0 560 264V245A80 52 0 0 0 400 245Z")
    for sign in (-1, 1):
        for i, r in enumerate(LEVELS):
            p = xy(surface(r), sign, VIEW)
            # Extra contours and direction marks belong to the explanatory layer.
            layer = c.labels if i in (1, 3) else c.g
            node(layer, "path", d="M"+points(p[::4])+"Z", clip_path="url(#field-window)",
                 stroke="muted", stroke_width=1.65, fill="none", opacity=.85)
            if i == 1:
                k = 28 if sign == -1 else -29
                head(c.labels, p[k], p[k-1]-p[k+1], 11, "muted")


def vessel(c):
    c.line("M208 119A272 93 0 0 1 752 119V422A272 93 0 0 1 208 422Z",
           "ink", 2.3, fill="panel")
    c.line("M264 119A216 72 0 0 1 696 119V422A216 72 0 0 1 264 422Z",
           "muted", 1.8, fill="paper")
    for x in (208, 696):
        c.line(f"M{x} 119h56M{x} 422h56", "ink", 2.1)
    for a, b in ((272, 93), (216, 72)):
        c.line(f"M{X-a} 422a{a} {b} 0 0 0 {2*a} 0", "ink", 2)
    c.line("M264 422A216 72 0 0 1 388 357M572 357A216 72 0 0 1 696 422", "muted", 1.5, .36)


def torus(c, y, a, b, tube, lift=False):
    # Offset the elliptical centreline along its normal by the section radius.
    t = np.linspace(0, 2*np.pi, 81)
    centre = np.array([X+a*np.cos(t), y+b*np.sin(t)]).T
    n = np.array([b*np.cos(t), a*np.sin(t)]).T
    n /= np.linalg.norm(n, axis=1)[:, None]

    def edge(r):
        p = centre+r*n
        return "M"+points(p if r >= 0 else p[::-1])+"Z"

    path = edge(tube)+edge(-tube)
    c.line(path, "ink", 2, fill="paper")
    node(c.g, "path", d=path, fill="ink", opacity=.6 if lift else .84)
    c.line(edge(.25*tube), "panel", 1.7, .8)


def dock(c):
    # Circular seat, raised hub and sloping shoulder from the radial
    # section in Fig. 9(h). The lift mechanism itself is unspecified.
    c.line("M406 425v13a74 39 0 0 0 148 0v-13Z", "ink", 2, fill="panel")
    node(c.g, "ellipse", cx=480, cy=425, rx=74, ry=39, stroke="ink",
         stroke_width=2, fill="paper")
    node(c.g, "ellipse", cx=480, cy=425, rx=59, ry=31, stroke="muted",
         stroke_width=1.6, fill="panel")
    c.line("M435 425a45 24 0 0 0 90 0l-15 -11H450Z", "muted", 1.7, fill="panel")
    node(c.g, "ellipse", cx=480, cy=414, rx=30, ry=16, stroke="ink",
         stroke_width=1.7, fill="panel")
    # Only the visible front arcs of the raised seat survive the cut.
    for a, b in [(74, 39), (59, 31)]:
        c.line(f"M{480-a} 264a{a} {b} 0 0 0 {2*a} 0", "muted", 1.7, stroke_dasharray="7 5")
    c.line("M480 315V375", "orange", 3.5)
    for y, sign in [(315, -1), (375, 1)]:
        head(c.g, np.array([480., y]), np.array([0., sign]), 15, "orange")


def label(c, left, y, words, target, via=None, accent=False):
    start = (194 if left else 766, y)
    line = points([start, *([via] if via else []), target])
    node(c.labels, "path", d="M"+line, fill="none", stroke="paper", stroke_width=3.5)
    node(c.labels, "polyline", points=line, fill="none", stroke="muted", stroke_width=1.6)
    node(c.labels, "circle", cx=target[0], cy=target[1], r=3, fill="ink")
    lines = words.split("/")
    x = 99 if left else 860
    base = y+12-21*(len(lines)-1)
    text = node(c.labels, "text", x=x, y=base, font_size=37, fill="orange" if accent else "ink")
    text.text = lines[0]
    for i, word in enumerate(lines[1:], 1):
        node(text, "tspan", x=x, y=base+42*i).text = word


def drawing():
    c = Section("Levitated dipole", "A lifting magnet holds the ring inside the vessel. "
                "The cooling dock rises to the floating ring between runs.")
    vessel(c)
    field(c)
    dock(c)
    torus(c, 78, 41, 18, 7, True)
    torus(c, Y, RING*SCALE, 31, WIRE*SCALE)
    label(c, True, 100, "Lifting/magnet", (439, 78), (325, 85))
    label(c, True, 215, "Hot/plasma", (385, 226))
    label(c, True, 460, "Cooling/dock", (418, 445))
    label(c, False, 85, "Vacuum/vessel", (743, 95))
    label(c, False, 221, "Floating/ring/magnet", (551, 245), (653, 245))
    label(c, False, 391, "Dock/rises to/cool", (480, 345), (652, 345), True)
    return c
