"""Scratch handbook illustrations. Use scripts/launch.py on the CPU slot.

The shapes illustrate 01:4,11,19–24 and 09:4,13,21–23. Winding counts,
radii, wall clearances and the transverse display scales are illustrative.
Only B traces vacuum fields. The DRAKON axis in every view is T-312's.
No production assets are read or written apart from reading the palette.
"""
from __future__ import annotations

import math
import re
import subprocess
import tempfile
from functools import lru_cache
from pathlib import Path

import matplotlib
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy.integrate import cumulative_trapezoid
from scipy.special import ellipe, ellipk

import t312_return_geometry as bend

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "build/figure_preview/trials"
CSS = (ROOT / "site_src/site.css").read_text(encoding="utf-8")
DARK = CSS.split("@media (prefers-color-scheme: dark)")[1].split("}")[0]
PALETTE = dict(re.findall(r"--(\w+):\s*(#[\da-fA-F]{6});", DARK))
PAPER, INK, GREY, BLUE, ORANGE, RULE, PANEL = (
    PALETTE[k] for k in ("paper", "ink", "muted", "blue", "orange", "rule", "panel"))
SS = 4
PI = np.pi
W, H = 960, 540
FONT = Path(matplotlib.get_data_path()) / "fonts/ttf/DejaVuSans.ttf"


def mix(a, b, t):
    def rgb(s):
        return np.array([int(s[j:j+2], 16) for j in (1, 3, 5)])
    return "#%02x%02x%02x" % tuple(np.rint(rgb(a)*(1-t)+rgb(b)*t).astype(int))


def unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def perpendicular(path):
    tangent = unit(np.gradient(path, axis=0))
    return np.column_stack((-tangent[:, 1], tangent[:, 0]))


def strip(plus, minus):
    return np.vstack((plus, minus[::-1]))


class Drawing:
    def __init__(self, style):
        self.style = style
        self.image = Image.new("RGB", (W*SS, H*SS), PAPER)
        self.d = ImageDraw.Draw(self.image)
        self.labels = []
        self.fine = 1.6 if style == "D" else 1.5
        self.bold = self.fine if style == "D" else 2.5

    @staticmethod
    def xy(p):
        return np.rint(np.asarray(p)*SS).astype(int).ravel().tolist()

    def line(self, p, color=INK, w=None):
        self.d.line(self.xy(p), color, width=round(SS*(w or self.fine)))

    def area(self, p, color):
        self.d.polygon(self.xy(p), color)

    def border(self, p, color=INK, width=None):
        self.line(np.vstack((p, p[0])), color, width)

    def chain(self, p):
        lengths = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]
        for a in np.arange(0, lengths[-1], 42):
            for lo, hi in ((0, 26), (32, 36)):
                s = np.linspace(a+lo, a+hi, 14)
                self.line(np.array([np.interp(s, lengths, x) for x in p.T]).T, GREY)

    def arrow(self, p, color=ORANGE):
        p = np.asarray(p)
        self.line(p, color, self.bold)
        t = unit(p[-1]-p[-2])
        n = np.array([-t[1], t[0]])
        self.line([p[-1]-18*t-7*n, p[-1], p[-1]-18*t+7*n], color, self.bold)

    def coil(self, centre, tangent, length, height):
        t = unit(np.asarray(tangent))
        n = np.array([-t[1], t[0]])
        def point(x, y):
            return centre + x*t+y*n
        a, b = length/2, height/2
        corners = np.array([point(x, y) for x, y in [(-a,-b), (a,-b), (a,b), (-a,b)]])
        if self.style == "A":
            self.area(corners, PANEL)
            for k in np.arange(-a-b+4, a+b, 7):
                lo, hi = max(-a, k-b), min(a, k+b)
                self.line([point(lo, k-lo), point(hi, k-hi)], GREY)
        elif self.style == "B":
            self.area(corners, GREY)
        self.border(corners, INK, self.bold)

    def note(self, x, y, text, target, elbow=None):
        self.labels.append((x, y, text, target, elbow))

    def finish(self, name):
        stem = name+"_"+self.style
        def save(size, path):
            self.image.resize(size, Image.Resampling.LANCZOS).save(OUT / path)
        save((250, 141), stem+"_card.png")
        font = ImageFont.truetype(str(FONT), SS*34)
        for x, y, text, target, elbow in self.labels:
            start = (x, y+(27 if y < H/2 else -27))
            self.line([start, *([elbow] if elbow else []), target], GREY)
            if self.style != "D":
                self.d.ellipse(self.xy([np.subtract(target, 3), np.add(target, 3)]), INK)
            at = self.xy([x, y])
            box = self.d.textbbox(at, text, font=font, anchor="mm")
            assert box[0] >= SS*6 and box[2] < SS*954, (name, text, box)
            self.d.text(at, text, fill=INK, font=font, anchor="mm")
        save((W, H), stem+".png")


# Generic tandem solenoid. Distances here are drawing units. Choose the
# throat current so that the two on-axis samples have a 20:1 ratio (01:21).
Z = np.r_[-417, -272, np.arange(-192, 193, 48), 272, 417]
RAD = np.where(abs(Z) == 272, 48., np.where(abs(Z) == 417, 89., 134.))
THROAT = (abs(Z) == 272).astype(float)
BASE = np.where(THROAT, 0., np.where(abs(Z) == 417, 2.4, 1.))
KERNEL = RAD**2 / ((np.array([[272], [0]])-Z)**2+RAD**2)**1.5
DIF = KERNEL[0]-20*KERNEL[1]
CURRENT = BASE - THROAT*(DIF@BASE)/(DIF@THROAT)


def flux(z, r):
    """Poloidal flux / mu0, from the circular-loop vector potential."""
    q = np.asarray(r)[..., None]
    m = 4*RAD*q / ((q+RAD)**2+(np.asarray(z)[..., None]-Z)**2)
    return (np.sqrt(RAD*q / m)*((2-m)*ellipk(m)-2*ellipe(m))) @ CURRENT


@lru_cache(None)
def tandem_flux():
    z = np.linspace(-442, 442, 885)
    target = flux(0, 87.)
    levels = np.arange(1, 13)[:, None]*target/9
    low = np.zeros((len(levels), len(z)))
    high = np.broadcast_to(np.interp(abs(z), [0, 195, 272, 360, 442],
                                     [118, 118, 45, 85, 85]), low.shape)
    limit = flux(z, high)[0]/target
    print("limiting flux", limit.min(), "at", z[limit.argmin()])
    levels *= min(1, limit.min()*.72)
    assert (flux(z, high) > levels).all()
    for _ in range(33):
        r = .5*(low+high)
        inside = flux(z, r) < levels
        low = np.where(inside, r, low)
        high = np.where(inside, high, r)
    error = abs(flux(z, r)/levels-1).max()
    assert error < 1e-7 and np.allclose(r, r[:, ::-1])
    print("tandem relative flux error", error,
          "throat and midplane field ratio", np.divide(*(KERNEL@CURRENT)))
    return z, r


def loop_field(p, centres, axes, radii, currents):
    """Sum tilted loops, in common units. See t373_linked_mirror_search:1414."""
    displacement = p[:, None, :]-centres
    z = np.einsum("ijk,jk->ij", displacement, axes)
    rho = displacement-z[..., None]*axes
    r = np.maximum(1e-10, np.linalg.norm(rho, axis=2))
    alpha, beta = (radii-r)**2+z*z, (radii+r)**2+z*z
    m = 1-alpha/beta
    k, e = ellipk(m), ellipe(m)
    scale = currents / (alpha*np.sqrt(beta))
    bz = scale*((radii**2-r*r-z*z)*e+alpha*k)
    br = scale*z*((radii**2+r*r+z*z)*e-alpha*k)/(r*r)
    return bz@axes + np.einsum("ij,ijk->ik", br, rho)


G = bend.geometry()
HALF = bend.TOTAL/2
MID = bend.LB+bend.L_STRAIGHT/2
SOUTH = unit(G["D"])
EAST = bend.E3
FRONT = np.cross(EAST, SOUTH)


def axis(s):
    return bend.frame(s)[0].T


def drakon_windings():
    # Place equal-pitch turns within each section. Ampere-turn weights
    # approximate the assigned axial field times the local pitch.
    pos, pitch = [], []
    for seg in G["segs"]:
        count = {"leg": 17, "arc": 9}.get(seg["kind"], 3)
        step = seg["L"]/count
        pos.extend(seg["s0"]+(np.arange(count)+.5)*step)
        pitch.extend([step]*count)
    s = np.array(pos)
    b = bend.axis(s)["b"]
    c, t, *_ = bend.frame(s)
    return s, (c.T, t.T, 8.4/b**.32, b*pitch)


@lru_cache(None)
def drakon_flux():
    """Advect a flux tube from the midplane through one circuit.

    Integrate dX/ds = (1-kappa.X) B_perp/B_parallel in the transported
    normal frame. The cross-sections need not close on themselves.
    """
    _, coils = drakon_windings()
    steps = 880
    ds = bend.TOTAL/steps
    s = np.linspace(MID, MID+bend.TOTAL, 2*steps+1)
    c, t, u, v = (a.T for a in bend.frame(s))
    basis = np.stack((u, v), axis=1)
    fields = bend.axis(s)
    kappa = np.stack([fields["k1"], fields["k2"]], axis=1)
    angle = np.arange(16)*2*PI/16 + np.arctan2(SOUTH@v[0], SOUTH@u[0]) - PI/2
    directions = np.stack([np.cos(angle), np.sin(angle)], axis=1)
    r = np.linspace(0, 4.6, 70)
    paths = c[0]+(r[:, None, None]*directions@basis[0]).reshape(-1, 3)
    normal = (loop_field(paths, *coils)@t[0]).reshape(-1, 16).mean(axis=1)
    enclosed = cumulative_trapezoid(normal*r, r, initial=0)
    radii = np.interp(np.arange(1, 6)/5*enclosed[-1], enclosed, r)
    x = np.vstack((directions*radii[-1], (radii[:-1, None, None]*directions[[4, 12]]).reshape(-1, 2)))
    def rhs(i, q):
        b = loop_field(c[i]+q@basis[i], *coils)
        parallel = b@t[i]
        assert parallel.min() > 0
        return ((1-q@kappa[i])/parallel)[:, None]*(b@basis[i].T)
    bundle = []
    for i in range(0, 2*steps, 2):
        bundle.append(c[i]+x@basis[i])
        x = x+ds*rhs(i+1, x+ds/2*rhs(i, x))
    bundle.append(c[-1]+x@basis[-1])
    bundle = np.array(bundle)
    departure = np.linalg.norm(bundle[-1]-bundle[0], axis=1)
    count = len(coils[0])
    i = np.argmin(np.linalg.norm(c[::2, None]-coils[0], axis=2), axis=0)
    delta = bundle[i]-coils[0].reshape(count, 1, 3)
    radial = np.linalg.norm(np.cross(delta, coils[1][:, None]), axis=2)
    clearance = (coils[2]-radial.max(axis=1)).min()
    assert clearance > ds
    print("DRAKON one-circuit point displacement (m)", departure.min(), departure.max(),
          "initial radii", radii, "min sampled radial clearance (m)", clearance)
    return s[::2], bundle, coils


# Section drawings and projections.


def radius(z):
    """Symmetric drawing profile for the central cell and separated end cells."""
    return 84-66*np.exp(-((abs(z)-274)/63)**2)-31*np.exp(-((abs(z)-439)/48)**2)


def coords(z, r):
    return np.column_stack((480+z, 270+r))


def tandem_section(style):
    c = Drawing(style)
    z, surfaces = tandem_flux()
    computed = style == "B"
    r = surfaces[8] if computed else radius(z)
    c.area(strip(coords(z, r), coords(z, -r)), mix(PAPER, BLUE, .22))
    for side in (-1, 1):
        # Show denser plasma beyond each throat, still inside the same surface.
        m = (z*side >= 331) & (z*side <= 392)
        plug = r[m]*np.sqrt(1-((z[m]*side-361.5)/30.5)**2)
        c.area(strip(coords(z[m], plug), coords(z[m], -plug)), mix(PAPER, BLUE, .48))
    if not computed:
        c.chain(coords(z, 0*z))
    for s in (-1, 1):
        if computed:
            for i, contour in enumerate(surfaces):
                col = BLUE if i == 8 else (GREY if i < 8 else mix(PAPER, GREY, .57))
                c.line(coords(z, s*contour), col, c.bold if i == 8 else 1.25)
        else:
            for delta in (14, 21):
                c.line(coords(z, s*(r+delta)), INK, c.bold if delta == 21 else c.fine)
            for fraction in (.46, .91):
                c.line(coords(z, s*r*fraction), mix(PAPER, GREY, .64))
        for centre, rad in zip(Z, RAD):
            w, h = (36, 71) if rad == 48 else (24, 35)
            # The filament in B lies at the centre of the section.
            y = rad if computed else (88 if rad == 48 else max(rad, 125))
            if computed and rad == 48:
                w, h = 30, 36
            c.coil(np.array([480+centre, 270+s*y]), (1, 0), w, h)
    c.arrow(coords(np.arange(201, 62, -1), np.full(139, 8)))
    c.note(142, 52, "End plug", (117, 267))
    c.note(486, 52, "Magnet coils", (480, 134))
    c.note(808, 52, "Throat", (752, 254), (798, 205))
    c.note(257, 485, "Hot fuel", (320, 301), (312, 429))
    c.note(687, 485, "Returning ion", (600, 287), (600, 429))
    c.finish("tandem")


def project_basis(yaw=0., pitch=0., roll=0.):
    horizontal = math.cos(yaw)*EAST+math.sin(yaw)*FRONT
    depth = np.cross(horizontal, SOUTH)
    vertical = math.cos(pitch)*SOUTH+math.sin(pitch)*depth
    return np.column_stack((math.cos(roll)*horizontal-math.sin(roll)*vertical,
                            math.sin(roll)*horizontal+math.cos(roll)*vertical,
                            np.cross(horizontal, vertical)))


def projection(matrix, scale):
    def project(p):
        return (p-G["P2"]*.5)@matrix*scale + [480, 270, 0]
    return project


def drakon_section(style):
    c = Drawing(style)
    project = projection(project_basis(), 3.92)
    if style == "A":
        s = np.linspace(0, bend.TOTAL, 2101)
        p = project(axis(s))[:, :2]
        n = perpendicular(p)
        rad = (17/np.sqrt(bend.axis(s)["b"]))[:, None]
        c.area(strip(p+rad*n, p-rad*n), mix(PAPER, BLUE, .23))
        c.chain(p)
        for sign in (-1, 1):
            for a in (6, 11):
                c.line(p+sign*n*(rad+a), INK, c.bold if a == 11 else c.fine)
            c.line(p+sign*n*rad*.81, GREY)
        # Section at selected stations along the winding pack.
        stations = np.r_[np.arange(3)*bend.LA+bend.LA/2,
                         bend.LB+np.linspace(14, bend.L_STRAIGHT-14, 9)]
        stations = np.r_[stations, stations+HALF]
        for pos in stations:
            i = np.argmin(abs(s-pos))
            for side in (-1, 1):
                c.coil(p[i]+n[i]*side*(rad[i]+23), p[i+1]-p[i-1], 20, 13)
    else:
        s, bundle, coils = drakon_flux()
        projected = project(bundle)[:, :, :2]
        p = project(axis(s))[:, :2]
        n = perpendicular(p)
        cross = np.einsum("ijk,ik->ij", projected[:, :16]-p[:, None], n)
        envelope = [p+n*extreme(cross, axis=1)[:, None] for extreme in (np.max, np.min)]
        c.area(strip(*envelope), mix(PAPER, BLUE, .25))
        for boundary in envelope:
            c.line(boundary, BLUE)
        for contour in projected[:, 16:].transpose(1, 0, 2):
            c.line(contour, mix(PAPER, GREY, .79), 1)
        for centre, tangent, r in zip(*coils[:3]):
            pt = project(centre)[:2]
            direction = tangent@project_basis()[:, :2]
            normal = unit(np.array([-direction[1], direction[0]]))
            for side in (-1, 1):
                c.coil(pt+normal*side*r*3.92, direction, 4 if r < 7 else 12, 5)
    start = MID+HALF
    track = project(axis(start+np.linspace(-27, 17, 80)))[:, :2]
    if style == "B":
        # Use a traced line for the directional mark, not the design axis.
        track = projected[(s > start-27) & (s < start+17), 16]
    c.arrow(track)
    c.note(258, 46, "Straight leg", (292, 145), (292, 90))
    c.note(693, 46, "Magnet coils", (631, 105) if style == "A" else (618, 112))
    c.note(151, 488, "Return bend", (89, 367), (116, 428))
    guide = 592 if style == "A" else 601
    c.note(687, 488, "Plasma" if style == "A" else "Field lines", (guide, 393), (guide, 449))
    c.finish("drakon")


def render_sections():
    for style in "AB":
        tandem_section(style)
        drakon_section(style)
    blueprint_tandem()
    blueprint_drakon()


def wire_ring(c, centre, u, v, r, project):
    for start, colour in ((0, GREY), (PI, INK)):
        a = np.linspace(start, start+PI, 65)[:, None]
        ring = centre+r*(u*np.cos(a)+v*np.sin(a))
        c.line(project(ring)[:, :2], colour)


def blueprint_tandem():
    c = Drawing("D")
    matrix = project_basis(.36, 0, -.098)
    def project(p):
        return p@matrix*.955+[480, 270, 0]
    z = np.linspace(-445, 445, 721)
    r = radius(z)
    def trace(angle, fraction):
        offset = math.cos(angle)*SOUTH+math.sin(angle)*FRONT
        return project(z[:, None]*EAST + (r*fraction)[:, None]*offset)[:, :2]
    c.area(strip(trace(0, 1), trace(PI, 1)), mix(PAPER, BLUE, .16))
    for a in np.arange(8)*PI/4:
        c.line(trace(a, 1.), BLUE)
    for z0 in [-415, -272, -172, -109, 109, 172, 272, 415]:
        rad = 77 if abs(z0) == 272 else 119
        for d in (-8, 8):
            wire_ring(c, (z0+d)*EAST, SOUTH, FRONT, rad, project)
        for sign in (-1, 1):
            c.line(project((z0+np.array([[-8], [8]]))*EAST+sign*rad*SOUTH)[:, :2])
    for side in (-1, 1):
        local = np.linspace(322, 395, 70)
        core = (radius(local)*.81*np.sqrt(1-((local-358.5)/36.5)**2))[:, None]
        upper = project(side*local[:, None]*EAST+core*SOUTH)[:, :2]
        lower = project(side*local[:, None]*EAST-core*SOUTH)[:, :2]
        c.area(strip(upper, lower), mix(PAPER, BLUE, .40))
        for sign in (-1, 1):
            c.line(project(side*local[:, None]*EAST+sign*core*SOUTH)[:, :2], BLUE)
    c.arrow(project(np.linspace(49, -49, 60)[:, None]*EAST)[:, :2])
    c.note(196, 56, "Magnet", project(-172*EAST-119*SOUTH)[:2])
    c.note(709, 56, "Narrow throat", project(272*EAST-19*SOUTH)[:2])
    c.note(197, 488, "Dense plug", project(-355*EAST+27*SOUTH)[:2])
    c.note(603, 488, "Fuel column", project(42*EAST+84*SOUTH)[:2], (533, 390))
    c.finish("tandem")


def blueprint_drakon():
    c = Drawing("D")
    project = projection(project_basis(.38, .08, -.088), 4.02)
    s = np.linspace(0, bend.TOTAL, 1801)
    cc, _, u, v = (q.T for q in bend.frame(s))
    p = project(cc)[:, :2]
    n = perpendicular(p)
    r = (4.6/np.sqrt(bend.axis(s)["b"]))[:, None]
    c.area(strip(p+4*r*n, p-4*r*n), mix(PAPER, BLUE, .20))
    for a in np.arange(6)*PI/3:
        c.line(project(cc+r*(math.cos(a)*u+math.sin(a)*v))[:, :2], BLUE)
    for half in (0, HALF):
        for pos in np.r_[np.arange(3)*bend.LA+bend.LA/2,
                         bend.LB+np.array([13, 38, 61, 121, 144, 169])]:
            for d in (-1.65, 1.65):
                i = np.argmin(abs(s-(pos+d+half)))
                wire_ring(c, cc[i], u[i], v[i], 6.4 if pos < bend.LB else 9.8, project)
    c.arrow(project(axis(MID+HALF+np.linspace(-20, 20, 50)))[:, :2])
    c.note(209, 52, "Straight leg", project(axis(MID+HALF-47))[0, :2])
    c.note(714, 43, "Magnet", project(axis(MID+HALF+53))[0, :2]-[0, 35])
    c.note(219, 489, "Return bend", project(axis(HALF+19))[0, :2])
    c.note(715, 482, "Fuel path", project(axis(MID-43))[0, :2])
    c.finish("drakon")


# Axonometric cutaways.


class Cutaway:
    """Orthographic painter. Tile both parameters before sorting by camera depth."""
    def __init__(self, matrix, project):
        self.project = project
        self.view = matrix[:, 2]
        self.up = -matrix[:, 1]
        self.light = unit(matrix@np.array([-.5, -.83, .55]))
        self.faces = []

    def patch(self, xyz, normals, paints):
        # Rows follow the tube, columns follow the circumference.
        vertices = self.project(xyz)
        quads = np.stack((vertices[:-1, :-1], vertices[1:, :-1],
                          vertices[1:, 1:], vertices[:-1, 1:]), axis=-2)
        lit = (normals@self.light > .12).ravel()
        for face, bright in zip(quads.reshape(-1, 4, 3), lit, strict=True):
            self.faces.append((float(face[:, 2].mean()), face[:, :2], paints[int(bright)]))

    def tube(self, centre, u, v, radius, colours):
        # Follow the illumination boundary instead of stepping across fixed
        # meridians at each bend. Both shades meet on a smooth generator.
        lu, lv = u@self.light, v@self.light
        phase = np.unwrap(np.arctan2(lv, lu))
        half = np.arccos(np.minimum(1, .12/np.hypot(lu, lv)))
        w = np.linspace(-1, 1, 29)[None, :]
        a = (phase[:, None]+np.hstack((half[:, None]*w,
             PI+(PI-half[:, None])*w[:, 1:])))[:, :, None]
        n = np.cos(a)*u[:, None]+np.sin(a)*v[:, None]
        xyz = centre[:, None]+radius[:, None, None]*n
        self.patch(xyz, (n[:-1, :-1]+n[1:, 1:])*.5, colours)

    def ring(self, centre, t, inner, outer, width, cut=True):
        # The missing quadrant faces up and towards the viewer. Choose the
        # meridian from the camera so the opening follows a curved tube.
        forward = unit(self.view-t*(t@self.view))
        high = np.cross(t, forward)
        if high@self.up < 0:
            high = -high
        a = np.linspace(PI/2 if cut else 0, 2*PI, 65)
        radial = np.cos(a[:, None])*forward+np.sin(a[:, None])*high
        normal = unit(radial[1:]+radial[:-1])
        metal = (mix(PAPER, GREY, .38), mix(PAPER, GREY, .79))
        cap = (mix(PAPER, GREY, .55), mix(PAPER, GREY, .93))
        lining = (mix(PAPER, GREY, .22), mix(PAPER, GREY, .43))
        sections = np.linspace(-width/2, width/2, 5)[:, None, None]*t
        rr = np.linspace(inner, outer, 5)[:, None, None]
        shape = (4, len(a)-1, 3)
        for sign in (-1, 1):
            end = centre+sign*width/2*t
            self.patch(end+rr*radial, np.broadcast_to(t*sign, shape), cap)
            r = outer if sign > 0 else inner
            self.patch(centre+sections+r*radial, np.broadcast_to(sign*normal, shape),
                       metal if sign > 0 else lining)
        if cut:
            for direction in (high, forward):
                xyz = centre+sections+rr.transpose(1, 0, 2)*direction
                self.patch(xyz, np.broadcast_to(self.view, (4, 4, 3)), (INK, INK))

    def paint(self, c):
        for _, xy, paint in sorted(self.faces, key=lambda face: face[0]):
            c.area(xy, paint)


PLASMA = (mix(PAPER, BLUE, .36), mix(PAPER, BLUE, .73))


def tandem_cutaway():
    c = Drawing("C")
    m = project_basis(.61, -.07, -.178)
    def project(p):
        return p@m*1.06+[480, 270, 0]
    view = Cutaway(m, project)
    z = np.linspace(-447, 447, 451)
    for lo, hi in ((-447, -397), (-397, -326), (-326, 326), (326, 397), (397, 447)):
        section = np.r_[lo, z[(z > lo) & (z < hi)], hi]
        location = section[:, None]*EAST
        taper = np.sqrt(1-np.clip((abs(section)-408)/39, 0, 1)**2)
        view.tube(location, np.broadcast_to(SOUTH, location.shape),
                  np.broadcast_to(FRONT, location.shape), radius(section)*.89*taper,
                  PLASMA if abs(lo+hi) != 723 else (mix(PAPER, BLUE, .84), BLUE))
    for side in (-1, 1):
        for pos in (133, 182, 232, 274, 406):
            ri = {274: 42, 232: 73, 406: 91}.get(pos, 98)
            thick = 54 if pos == 274 else 28
            view.ring(side*pos*EAST, EAST, ri, ri+thick, 33 if pos == 274 else 24)
    view.paint(c)
    c.arrow(project(np.linspace(48, -77, 60)[:, None]*EAST+FRONT*72+SOUTH*25)[:, :2])
    def on(z, dy, dz=0):
        return project(z*EAST+dy*SOUTH+dz*FRONT)[:2]
    c.note(189, 50, "Cut coil", on(-182, -113))
    c.note(498, 50, "Hot fuel", on(18, -48, 49))
    c.note(801, 49, "End plug", on(365, -20, 54))
    c.note(259, 491, "Throat", on(-274, 0, 17))
    c.note(594, 491, "Returning ion", on(-25, 38, 63), (542, 380))
    c.finish("tandem")


def drakon_cutaway():
    c = Drawing("C")
    m = project_basis(.89, -.23, -.41)
    project = projection(m, 4.27)
    scene = Cutaway(m, project)
    s = np.linspace(0, bend.TOTAL, 1121)
    centre, _, u, v = (q.T for q in bend.frame(s))
    scene.tube(centre, u, v, 5.05/np.sqrt(bend.axis(s)["b"]), PLASMA)
    # Move the two outer packs off their apex. Viewed edge-on, both would
    # hide their bores. Repeat the same stations on the point-reflected end.
    turns = (np.arange(3)+[.28, .50, .72])*bend.LA
    for half in (0, HALF):
        for pos in np.r_[turns,
                         bend.LB+np.array([12, 32, 50, 132, 150, 170])]:
            loc, tangent, *_ = bend.frame(pos+half)
            arc = pos < bend.LB
            ri = 3.75 if arc else 6.4
            scene.ring(loc[:, 0], tangent[:, 0], ri, ri+(3.5 if arc else 2.5),
                       4.2 if arc else 4., cut=not arc)
    scene.paint(c)
    along = axis(MID+HALF+np.linspace(-22, 22, 60))
    forward = unit(scene.view-EAST*(scene.view@EAST))
    c.arrow(project(along+4.7*forward+1.9*unit(np.cross(forward, EAST)))[:, :2])
    def on(pos):
        return project(axis(pos))[0, :2]
    c.note(318, 45, "Straight leg", on(MID+HALF-28))
    c.note(818, 54, "Bend coil", on(turns[0]))
    c.note(146, 476, "Return bend", on(HALF+32), (158, 362))
    c.note(609, 493, "Fuel", on(MID-12))
    c.finish("drakon")


def neon_trials():
    """Rasterise supplied comparisons without rewriting the sources."""
    inkscape = Path("C:/Program Files/Inkscape/inkscape.com")
    results = []
    for path in sorted(OUT.glob("neon_*.svg")):
        png = path.with_suffix(".png")
        # This Inkscape predates SVG 2. Give its reader the SVG 1.1 spelling
        # of local references in a temporary file, leaving the original alone.
        data = path.read_text(encoding="utf-8")
        with tempfile.TemporaryDirectory(dir=OUT) as folder:
            source = path
            if ' href="#' in data:
                if "xmlns:xlink=" not in data:
                    data = data.replace("<svg ", '<svg xmlns:xlink="http://www.w3.org/1999/xlink" ', 1)
                source = Path(folder) / path.name
                source.write_text(data.replace(' href="#', ' xlink:href="#'), encoding="utf-8")
            subprocess.run([str(inkscape), "-z", "-f", str(source), "-e", str(png), "-w", "960"],
                           check=True, creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
        results.append(png)
    return results


def sheet(card, extras):
    width = 250 if card else 480
    height = round(width*9/16)
    suffix = "_card" if card else ""
    entries = [(f"{name.title()}   /   {letter}", OUT / f"{name}_{letter}{suffix}.png")
               for letter in "ABCD" for name in ("tandem", "drakon")]
    for file in sorted(extras, key=lambda p: ("tandem" not in p.name, p.name)):
        if ("card" in file.stem) == card:
            name = file.stem[5:].replace("_card", "").replace("_", " ").title()
            entries.append((name+"   /   N", file))
    cols = 4 if card else 2
    dx, dy = width+12, height+43
    grid = Image.new("RGB", (dx*cols+12, dy*math.ceil(len(entries)/cols)+12), PANEL)
    draw = ImageDraw.Draw(grid)
    font = ImageFont.truetype(str(FONT), 14 if card else 17)
    for i, (label, file) in enumerate(entries):
        x, y = 12+dx*(i%cols), 12+dy*(i//cols)
        with Image.open(file) as picture:
            picture = picture.convert("RGBA")
            picture.thumbnail((width, height), Image.Resampling.LANCZOS)
            grid.paste(picture, (x+(width-picture.width)//2, y+(height-picture.height)//2), picture)
        draw.text((x+width/2, y+height+15), label, font=font, fill=GREY, anchor="mm")
    grid.save(OUT / ("trials_cards_dark.png" if card else "trials_dark.png"))


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    render_sections()
    tandem_cutaway()
    drakon_cutaway()
    comparisons = neon_trials()
    sheet(False, comparisons)
    sheet(True, comparisons)
    print("Wrote 8 trials and", len(comparisons), "supplied comparisons")
