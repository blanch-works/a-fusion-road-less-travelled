"""Website schematics. Run via scripts/launch.py on the CPU slot.

--catalogue-only limits the build to approach and problem pictures. With
--proof PATH_TO_INKSCAPE their review sheets go under build/figure_preview.
The original dossier proofs stay under logs/. Normal builds need no CLI.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import subprocess
import xml.etree.ElementTree as ET
from copy import deepcopy
from io import StringIO
from pathlib import Path

import numpy as np

if __package__:
    from . import catalogue_sections
    from . import build_site as site, make_report_figures as report, t292_geometry as axis_model
else:
    import catalogue_sections
    import build_site as site
    import make_report_figures as report
    import t292_geometry as axis_model


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "site_src" / "pictures"
SCRATCH = ROOT / "logs" / "pictures-pilot"
DRAFT = ROOT / report.REPORT / "dossiers"
WIDTH, HEIGHT = 960, 540
CURRENT = "ink"


def stroke_weights():
    # The report specifies widths on the plotted artists, not in rcParams.
    with report.mpl.rc_context(report.STYLE):
        field, energy = report.end_cell(report.table("end_cell")).axes
        return (field.lines[0].get_linewidth(), max(line.get_linewidth() for line in field.lines),
                max(line.get_linewidth() for line in energy.lines))


FINE, HEAVY, NORMAL = stroke_weights()
FONT = report.STYLE["font.family"] + ", sans-serif"


def themes():
    css = (ROOT / "site_src" / "site.css").read_text(encoding="utf-8")
    _, dark = re.findall(r":root\s*\{([^}]+)\}", css.split("@media print")[0])
    colours = dict(re.findall(r"--(\w+):\s*(#[\da-fA-F]{6});", dark))
    return (report.mpl.colors.to_hex(report.STYLE["figure.facecolor"]), report.INK, report.ORANGE), (
        colours["paper"], colours["ink"], colours["orange"])


LIGHT, DARK = themes()
THEMES = {".svg": LIGHT, ".dark.svg": DARK}


def element(parent, tag, **attributes):
    return ET.SubElement(parent, tag, {k.replace("_", "-"): str(v) for k, v in attributes.items()})


def points(xy):
    return " ".join(f"{x:.2f},{y:.2f}" for x, y in xy)


def line(group, xy, weight=NORMAL, opacity=1, **attrs):
    return element(group, "polyline", points=points(xy), stroke=CURRENT, fill="none",
                   stroke_width=weight, opacity=opacity, **attrs)


def field_line(group, xy, closed=False):
    element(group, "polygon" if closed else "polyline", points=points(xy), stroke=CURRENT,
            fill="none", stroke_width=FINE * 1.7, opacity=".76")


def plasma(group, path):
    element(group, "path", d=path, fill=CURRENT, fill_opacity=".11")


def coil(group, x, y, r):
    """Hatch a section through a winding without prescribing a current direction."""
    element(group, "circle", cx=x, cy=y, r=r, stroke=CURRENT, fill="none", stroke_width=HEAVY)
    for offset in range(-int(r // 7), int(r // 7) + 1):
        mid = offset * 7 / math.sqrt(2)
        delta = math.sqrt(r*r/2 - mid*mid)
        line(group, [(x+mid-delta, y+mid+delta), (x+mid+delta, y+mid-delta)], FINE*1.6)


def arrow(group, path, tip, direction):
    element(group, "path", d=path, stroke=CURRENT, stroke_width=NORMAL, fill="none")
    x, y = tip
    dx, dy = direction
    wings = [(x - 13*dx + side*6*dy, y - 13*dy - side*6*dx) for side in (-1, 1)]
    element(group, "polygon", points=points([tip, *wings]), fill=CURRENT)


def text(group, x, y, words, size=21, bold=False):
    node = element(group, "text", x=x, y=y, text_anchor="middle", fill=CURRENT,
                   font_size=size, font_weight="bold" if bold else "normal")
    for i, row in enumerate(words.split("\n")):
        element(node, "tspan", x=x, y=y + i*(size + 6)).text = row


class Picture:
    def __init__(self, number, title, description, prose):
        self.dossier, = DRAFT.glob(f"{number}_*.md")
        self.slug = site.slug(self.dossier.stem)
        self.root = ET.Element("svg", xmlns=site.SVG_NS, width=str(WIDTH), height=str(HEIGHT),
                               viewBox=f"0 0 {WIDTH} {HEIGHT}")
        self.root.set("font-family", FONT)
        self.root.set("stroke-linecap", "round")
        self.root.set("stroke-linejoin", "round")
        element(self.root, "title").text = title
        element(self.root, "desc").text = description
        element(self.root, "rect", id="paper", width=WIDTH, height=HEIGHT)
        self.ink = element(self.root, "g", id="machine")
        self.stop = element(self.root, "g", id="stop")
        self.prose = prose
        self.alt = description
        self.labels = []
        self.caption_sources = ()
        self.data = None

    def label(self, x, y, words, pin, leader=(), **style):
        if leader:
            line(self.ink, leader, FINE * 1.6)
            element(self.ink, "circle", cx=leader[-1][0], cy=leader[-1][1], r=3, fill=CURRENT)
        text(self.ink, x, y, words, **style)
        self.labels.append((words, pin))

    def callout(self, words, pin, leader, y=479, *, x=WIDTH // 2, size=22):
        x0, y0 = leader[0]
        element(self.stop, "circle", cx=x0, cy=y0, r=10, fill="none", stroke=CURRENT,
                stroke_width=HEAVY)
        line(self.stop, leader, HEAVY)
        text(self.stop, x, y, words, size=size, bold=True)
        self.labels.append((words, pin))

    def caption(self):
        sources = [n for _, n in self.labels] + list(self.caption_sources)
        pins = [f"[{self.dossier.relative_to(ROOT).as_posix()}:{n}]" for n in sources]
        caption = self.prose if self.data else self.prose + " Schematic, not to scale."
        return "\n".join((caption, self.alt, *dict.fromkeys(pins)))

    def svg(self, theme):
        root = deepcopy(self.root)
        root.find("rect").set("fill", theme[0])
        for group, colour in zip(root.findall("g"), theme[1:], strict=True):
            for node in group.iter():
                for key in ("stroke", "fill"):
                    if node.get(key) == CURRENT:
                        node.set(key, colour)
        ET.indent(root)
        return ET.tostring(root, encoding="utf-8")


def axis_samples():
    """Sample by arclength, including the exact joins and both leg midpoints."""
    geometry = axis_model.geometry()
    segments = geometry["segs"]
    s = np.concatenate([np.linspace(seg["s0"], seg["s0"] + seg["L"],
                                    2 * math.ceil(seg["L"]) + 1)[:-1] for seg in segments])
    s = np.append(s, geometry["total"])
    axis = axis_model.axis(s)
    xyz = axis_model.frame(s)[0].T
    names = np.array([segments[i]["name"] for i in axis["seg"]])
    b = axis_model.BL * axis["b"]
    data = StringIO()
    writer = csv.writer(data, delimiter="\t", lineterminator="\n")
    writer.writerow(["s_m", "x_m", "y_m", "z_m", "field_T", "segment"])
    for dist, pos, field, name in zip(s, xyz, b, names, strict=True):
        writer.writerow([dist, *pos, field, name])
    return xyz, names, b, data.getvalue()


def figure_eight():
    picture = Picture("08", "Figure-eight mirror in plan",
                      "Opposite end bends join two straight legs that cross at different heights.",
                      "The thin line shows the 5 T legs and the thick line the high-field "
                      "20 T connectors. The question of fast "
                      "helium retention concerns a separate version with stronger straight throats.")
    xyz, names, field, picture.data = axis_samples()
    xy = xyz[:, :2] * [842 / np.ptp(xyz[:, 0]), -842 / np.ptp(xyz[:, 0])] + [480, 239]
    # Break the lower leg only at the overpass. Both axes use the same scale.
    under = np.flatnonzero((names == "leg_lo") & (abs(xy[:, 0] - 480) < 27))
    for track in (xy[:under[0]], xy[under[-1]+1:]):
        line(picture.ink, track, HEAVY * 5, .12)
        line(picture.ink, track, HEAVY)
    for end in ("L", "R"):
        connector = np.isin(names, ["S_" + end + "1", "arc_" + end, "S_" + end + "2"])
        line(picture.ink, xy[connector], HEAVY * 2)

    def at(name, fraction):
        piece = xy[names == name]
        return tuple(piece[round(fraction * (len(piece)-1))])

    picture.label(175, 80, f"Connectors · {field.max():g} T", 5,
                  [(175, 99), (125, 143), at("arc_L", .10)], bold=True)
    picture.label(726, 80, f"100 m legs at {field.min():g} T", 5,
                  [(726, 99), (682, 143), at("leg_hi_b", .66)], bold=True)
    picture.label(480, 156, "5.00 m apart vertically", 33, [(480, 170), (480, 226)])
    picture.label(191, 375, "Opposite end bends", 4,
                  [(191, 349), (124, 328), at("arc_L", .88)])
    picture.label(638, 375, "Guarded version · fast helium retention", "15–17,37")
    picture.callout("In the direct calculation of 8,192 alphas, 697 were born trapped.\n"
                    "By 38 ms on the 0.10 m step, 694 of those 697 had hit the wall.", 17,
                    [at("ramp_R2", .45), (864, 347), (864, 427), (480, 427), (480, 449)])
    return picture


def hill_surface(level):
    """Level sets of r²(r² + z² − 1) with r, z normalised by radius and half-length.

    See scripts/t231_equilibrium.py:5–13. Negative levels have two radial branches.
    The positive levels are shown only as a schematic continuation outside.
    """
    if level < 0:
        z = math.sqrt(1 - 2*math.sqrt(-level)) * np.sin(np.linspace(-np.pi/2, np.pi/2, 91))
    else:
        z = np.linspace(-1.28, 1.28, 135)
    mid = (1 - z*z)/2
    offset = np.sqrt(np.maximum(0, mid*mid + level))
    r = np.sqrt(mid + offset)
    if level < 0:
        r = np.r_[r, np.sqrt(mid - offset)[::-1]]
        z = np.r_[z, z[::-1]]
    return np.column_stack((z, r))


def hill():
    picture = Picture("13", "Static field-reversed plasma in side view",
                      "Nested field lines close inside a long ellipsoid. Outside, lines lead out "
                      "towards the ends. Arrows show the axis tilting.",
                      "Tightening the orbits enough to retain helium heating took the design "
                      "beyond the evidence for tilt control.")
    g = picture.ink
    radius, half_length = 1, 5
    a, c = radius * 68, half_length * 68
    cx, cy = 480, 254
    element(g, "ellipse", cx=cx, cy=cy, rx=c, ry=a, fill=CURRENT, fill_opacity=".11",
            stroke=CURRENT, stroke_width=HEAVY)
    for sign in (1, -1):
        for level in (-.19, -.09, -.025, .13, .52, 1.24):
            field_line(g, hill_surface(level) * [c, sign*a] + [cx, cy], closed=level < 0)
        for x in range(200, 761, 80):
            coil(g, x, cy + sign*118, 10)
    line(g, [(cx-c, cy), (cx+c, cy)], FINE, .7, stroke_dasharray="8 5")
    picture.label(165, 66, "Coils", 74, [(165, 79), (200, 119)])
    picture.label(480, 66, "Closed field lines", "11–13", [(480, 79), (480, 219)], bold=True)
    picture.label(783, 66, "Lines leading out", 21, [(783, 79), (866, 141), (866, 201)])
    picture.label(127, 353, "Separatrix", 21, [(127, 329), (164, 279)])
    picture.label(480, 412, "Radius 1 m · half-length 5 m", 4)
    arrow(g, "M841 249 Q841 238 836 226", (836, 226), (-.32, -.95))
    arrow(g, "M841 259 Q841 270 836 282", (836, 282), (-.32, .95))
    picture.label(881, 247, "Tilt", 15, size=19)
    picture.callout("By the time the reference design retained enough alpha heating,\n"
                    "it had outgrown the evidence that it could resist tilting.", 15,
                    [(cx+c, cy), (929, 254), (929, 432), (480, 432), (480, 448)])
    return picture


def dipole():
    picture = Picture("26", "Cross-section of a levitated dipole",
                      "A floating ring above a cross-section showing the plasma and magnetic field "
                      "around the two cut faces of that same ring.",
                      "The magnet stores heat in flight and docks for cooling. The space available "
                      "for the installed heat stores remains an open question.")
    g = picture.ink
    for sign in (-1, 1):
        # The two cut faces belong to the same torus. Qualitative flux loops
        # widen towards the outside and crowd together towards the centre.
        def loop(size):
            x, y = 480 + sign*175, 235
            inner = x - sign*size*.80
            outer = x + sign*size*1.31
            high, low = y - size*1.30, y + size*1.30
            return (f"M{inner},{y} C{inner},{high} {outer},{high} {outer},{y} "
                    f"C{outer},{low} {inner},{low} {inner},{y}Z")

        plasma(g, loop(161))
        for size in (64, 91, 125, 161):
            element(g, "path", d=loop(size), stroke=CURRENT, stroke_width=FINE*1.7,
                    opacity=".76", fill="none")
        coil(g, 480 + sign*175, 235, 42)
    picture.label(153, 48, "Plasma", 4, [(153, 60), (153, 108), (203, 149)], bold=True)
    picture.label(480, 48, "Levitated ring magnet", 4, bold=True)
    # Oblique view of the whole ring directly above its two cut faces.
    for rx, ry in [(89, 30), (66, 14)]:
        element(g, "ellipse", cx=480, cy=98, rx=rx, ry=ry, fill="none",
                stroke=CURRENT, stroke_width=HEAVY)
    element(g, "path", d="M391 98 V109 A89 30 0 0 0 569 109 V98", fill="none",
            stroke=CURRENT, stroke_width=HEAVY)
    for x, side in [(305, -1), (655, 1)]:
        line(g, [(480 + side*78, 98), (x, 193)], FINE*1.6, stroke_dasharray="5 4")
    picture.label(808, 48, "Magnetic field", 29, [(808, 61), (864, 126), (836, 183)])
    picture.label(480, 332, "Heat stored\nin flight", 11,
                  [(408, 323), (386, 323), (333, 263)])
    picture.label(480, 396, "Docks for cooling", 11,
                  [(384, 389), (305, 389), (305, 277)])
    picture.callout("The minimum thermal-storage volumes fit inside the gross envelope\n"
                    "limits, leaving the installed space and the power accounting open.", 11,
                    [(655, 267), (655, 420), (480, 420), (480, 442)], y=474)
    return picture


def particle(group, x, y, r):
    element(group, "circle", cx=x, cy=y, r=r, fill=CURRENT, fill_opacity=".12",
            stroke=CURRENT, stroke_width=NORMAL)


def muon_cycle():
    picture = Picture("35", "Muon cycling in cold fuel",
                      "After fusion a muon can return directly or stick to helium. An arrow shows "
                      "how a collision can free it. The decay clock runs throughout.",
                      "A negative muon can bring deuterium and tritium close enough to fuse "
                      "and repeat the process if it comes free.")
    g = picture.ink
    # A small solid dot follows the muon. Open circles represent nuclei.
    def muon(x, y):
        element(g, "circle", cx=x, cy=y, r=8, fill=CURRENT)

    particle(g, 115, 151, 24)
    particle(g, 185, 151, 24)
    muon(150, 151)
    picture.label(150, 97, "Negative muon", 11, [(150, 108), (150, 137)])
    picture.label(150, 207, "Deuterium and tritium", 11, bold=True)
    arrow(g, "M228 151 H386", (386, 151), (1, 0))
    particle(g, 419, 151, 24)
    particle(g, 459, 151, 24)
    muon(439, 130)
    picture.label(439, 207, "Fusion", 13, bold=True)
    arrow(g, "M503 151 H681", (681, 151), (1, 0))
    muon(708, 151)
    picture.label(734, 207, "Muon comes free", 11, bold=True)
    arrow(g, "M708 128 V72 Q708 36 672 36 H186 Q150 36 150 72", (150, 72), (0, 1))
    arrow(g, "M503 166 C571 182 527 330 637 330", (637, 330), (1, 0))
    particle(g, 682, 330, 28)
    muon(710, 330)
    picture.label(682, 399, "Muon attached to helium", 13, bold=True)
    arrow(g, "M735 330 H857 Q907 330 907 280 V201 Q907 151 857 151 H735",
          (735, 151), (-1, 0))
    picture.label(787, 254, "A collision can\nstrip it loose", 13, size=19)
    element(g, "circle", cx=107, cy=335, r=38, stroke=CURRENT, stroke_width=HEAVY, fill="none")
    line(g, [(107, 306), (107, 335), (126, 346)])
    picture.label(311, 324, "The clock runs throughout", 15, bold=True)
    picture.label(311, 360, "Mean life of about 2.2 µs", 19)
    picture.callout("Permanent sticking and radioactive decay are the local limits.", 49,
                    [(710, 330), (710, 360), (869, 360), (869, 449), (480, 449), (480, 465)], y=502)
    return picture


def oval(g, x, y, rx, ry, shade=.11, weight=HEAVY, **style):
    element(g, "ellipse", cx=x, cy=y, rx=rx, ry=ry, fill=CURRENT, fill_opacity=shade,
            stroke=CURRENT, stroke_width=weight, **style)


def path(g, d, weight=NORMAL, **style):
    element(g, "path", d=d, fill="none", stroke=CURRENT, stroke_width=weight, **style)


def vector(g, x, y, u, v):
    length = math.hypot(u-x, v-y)
    arrow(g, f"M{x} {y} L{u} {v}", (u, v), ((u-x)/length, (v-y)/length))


def mark(pic, words, pin, start, *bends, size=22):
    """Route a leader to the centred caption without obscuring its text."""
    pic.callout(words, pin, [start, *bends, (480, 424), (480, 448)],
                y=479 if "\n" in words else 492, size=size)


def tube(g, x1, x2, y, radius):
    plasma(g, f"M{x1} {y-radius} H{x2} V{y+radius} H{x1}Z")
    for side in (-1, 1):
        line(g, [(x1, y+side*radius), (x2, y+side*radius)])


def plug(g, x, y, r=60):
    oval(g, x, y, r*.58, r, .2)
    for f in (.25, .5, .75):
        oval(g, x, y, r*.58*f, r*f, .08, FINE)


def plain_tandem():
    pic = Picture("01", "Plain tandem mirror",
                  "A long tube of fuel and helium ends in two dense plasma plugs.",
                  "Electric hills at both ends hold the fuel. They also trap cooled helium.")
    g = pic.ink
    tube(g, 113, 847, 220, 78)
    for x in (113, 847):
        plug(g, x, 220, 93)
        pic.label(x, 76, "Dense plug", 4, [(x, 90), (x, 126)])
    pic.label(480, 84, "Straight central cell", 4, bold=True)
    arrow(g, "M290 196 H687 Q746 196 746 220 T687 244 H290", (290, 244), (-1, 0))
    arrow(g, "M328 244 H257 Q210 244 210 220 Q210 196 257 196 H397", (397, 196), (1, 0))
    for x in (338, 551, 645):
        particle(g, x, 196, 9)
    for x in (394, 480, 566):
        element(g, "circle", cx=x, cy=269, r=10, fill=CURRENT)
    pic.label(480, 166, "D–T fuel", 11)
    pic.label(480, 366, "Cooled helium", 11, [(480, 337), (480, 269)])
    mark(pic, "Because each helium nucleus carries twice the charge of a fuel ion,\n"
              "those electric hills trap cooled helium until it crowds out the fuel.", 11, (847, 269), (847, 424))
    return pic


def pumped_end():
    pic = Picture("02", "Magnetic field and electric potential along one end",
                  "The throat comes first, then a dip and a separate electric peak. "
                  "The marked slope lies between the dip and the peak.",
                  "The reference curves from Figure E show the pumped end up to the outer mirror. "
                  "The beam left too much positive charge on the inner slope.")
    rows = report.table("end_cell")
    rows = rows[:next(i for i, r in enumerate(rows) if r["label"] == "Outer mirror")+1]
    keys = ("z_m", "field_T", "potential_kV")
    pic.data = "\t".join(keys) + "\n" + "".join(
        "\t".join(r[k] for k in keys) + "\n" for r in rows)
    z, b, v = np.array([[float(r[k]) for k in keys] for r in rows]).T
    x = 100 + 760*z/z[-1]
    top = 184 - b*4.1
    bottom = 302 - v*.47
    g = pic.ink
    for index in (0, b.argmin(), v.argmax()):
        line(g, [(x[index], 69), (x[index], 397)], FINE, .55, stroke_dasharray="5 5")
    line(g, zip(x, top), HEAVY)
    line(g, zip(x, bottom), HEAVY)
    line(g, [(100, 302), (860, 302)], FINE, .5)
    pic.label(110, 50, "Throat", 4, bold=True)
    pic.label(460, 50, "Dip", 5, bold=True)
    pic.label(634, 50, "Electric peak", 4, bold=True)
    pic.label(310, 115, "Magnetic field", "4–5")
    pic.label(223, 267, "Electric potential", 11)
    pic.label(836, 118, "Outer mirror", 70)
    i = np.flatnonzero((x > x[b.argmin()]) & (v >= .4*v.max()))[0]
    mark(pic, "Supplying enough beam to hold up the electric peak\n"
              "put too much positive charge on its inner slope.", 19,
         (x[i], bottom[i]), (x[i], 424))
    return pic


def split_ridge():
    pic = Picture("03", "Magnetic ridge and local electron pocket",
                  "A magnetic ridge precedes the plug peak. A small well beside the ridge "
                  "holds electrons.",
                  "Trapped electrons could supply the missing negative charge. "
                  "The cost of keeping them there changed with grid refinement.")
    g = pic.ink
    # Only the ridge field is specified for this variant. Show station order,
    # without assigning a field height or axial distance to the electric peak.
    tube(g, 74, 874, 226, 100)
    for sign in (-1, 1):
        y = 226 + sign*76
        path(g, f"M74 {y} H180 C270 {y} 295 {226+sign*32} 350 {226+sign*32} "
             f"S430 {y} 517 {y} H874")
    plug(g, 766, 226, 87)
    oval(g, 520, 226, 87, 37, .1, FINE, stroke_dasharray="7 5")
    for x in (470, 520, 570):
        element(g, "circle", cx=x, cy=226, r=7, fill=CURRENT)
    pic.label(304, 69, "Magnetic ridge · 12 T", "4–5", [(304, 85), (350, 194)], bold=True)
    pic.label(766, 69, "Plug peak", 4, [(766, 86), (766, 140)], bold=True)
    pic.label(262, 379, "Local electron pocket", "6,17", [(387, 371), (451, 249)])
    pic.caption_sources = (17,)
    mark(pic, "The replacement cost crossed the 120 MW limit\n"
              "as we refined the grid.", 11, (520, 263), (520, 424))
    return pic


def helium_exits():
    pic = Picture("04", "Brief opening and gradual refill",
                  "Helium and fuel escape at both ends. The plugs then refill and the "
                  "electron heater replaces lost heating.",
                  "The purge cleared helium. The power limit was exceeded in the adverse case "
                  "with gradual refill.")
    g = pic.ink
    for y in (112, 303):
        tube(g, 184, 776, y, 49)
    for x, sign in ((184, -1), (776, 1)):
        for y in (94, 130):
            vector(g, x-sign*115, y, x+sign*110, y)
        plug(g, x, 303, 53)
    pic.label(480, 41, "Both ends open briefly", 11, bold=True)
    pic.label(480, 100, "Helium ash", 11)
    pic.label(480, 137, "Fuel", 17)
    vector(g, 316, 174, 316, 236)
    pic.label(480, 215, "Gradual refill", 17, bold=True)
    pic.label(480, 311, "Electron heater", 17, bold=True)
    pic.label(798, 391, "Electric plug", 4, [(798, 367), (785, 351)])
    mark(pic, "We closed the plain tandem mirror because gradual refill\n"
              "pushed the adverse case over the plant's power limit.", 11, (480, 330))
    return pic


def end_conversion():
    pic = Picture("05", "Direct collection of escaping fuel",
                  "Fuel ions travel through an expanding gap to a biased collector. "
                  "Current leaves the collector.",
                  "In case S the fuel stream alone supplies the collector. "
                  "The electricity target depends on the steam output forgone.")
    g = pic.ink
    for sign in (-1, 1):
        path(g, f"M62 {215+sign*38} H204 C376 {215+sign*38} 458 {215+sign*121} 661 {215+sign*121}")
    for dy in (-27, 0, 27):
        arrow(g, f"M130 {215+dy} H202 C390 {215+dy} 442 {215+dy*3} 641 {215+dy*3}",
              (641, 215+dy*3), (1, 0))
    element(g, "rect", x=660, y=88, width=26, height=253, fill=CURRENT)
    vector(g, 687, 215, 890, 215)
    pic.label(165, 120, "Escaping fuel ions", "13,27", bold=True)
    pic.label(400, 350, "Retarding gap", 21, [(400, 326), (400, 272)])
    pic.label(673, 60, "Biased collector", 5, bold=True)
    pic.label(799, 185, "Current", 13)
    mark(pic, "For Case S, collecting fuel requires at least 47.1% or 63.9%\n"
              "conversion efficiency depending on how we charge lost steam output.", 11, (673, 340), (673, 424))
    return pic


def blanket():
    pic = Picture("06", "Neutron blanket and possible products",
                  "Neutrons cross from the plasma into a surrounding blanket. "
                  "Arrows show possible outputs of heat and tritium.",
                  "The blanket could supply different products. Letting helium escape "
                  "also cost fuel that had to be replaced and heated.")
    g = pic.ink
    oval(g, 347, 218, 182, 182, .06)
    oval(g, 347, 218, 122, 122, .13)
    for angle in np.arange(0, 360, 45):
        c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
        vector(g, 347+c*64, 218+s*58, 347+c*164, 218+s*164)
    pic.label(347, 225, "Plasma", 13, bold=True)
    pic.label(110, 85, "Blanket", 13, [(110, 101), (205, 156)])
    pic.label(659, 74, "Neutrons", "11–13", [(659, 89), (560, 89), (450, 115)])
    for name, y in (("Process heat", 171), ("Tritium", 267)):
        vector(g, 530, y, 659, y)
        pic.label(770, y+7, name, 13, bold=True)
    mark(pic, "None of the four original blanket products survived once\n"
              "we lowered the electric barrier to let helium ash out.", 11, (491, 320), (553, 394))
    return pic


def anchors():
    pic = Picture("07", "Restoring a displaced plasma column",
                  "A cross-section shows the column slipping sideways. A return arrow points "
                  "towards its original centre. The labels name alternative restraints.",
                  "A mirror can hold ions along the field while the whole column slips sideways. "
                  "An anchor must push the column back.")
    g = pic.ink
    oval(g, 463, 222, 168, 168, .02)
    oval(g, 463, 222, 101, 101, 0, FINE*2, stroke_dasharray="7 5")
    oval(g, 530, 222, 101, 101, .16)
    vector(g, 463, 177, 530, 177)
    vector(g, 530, 270, 463, 270)
    pic.label(193, 151, "Sideways slip", 13, [(193, 165), (249, 177), (463, 177)])
    pic.label(185, 316, "Restoring force", 11, [(185, 290), (258, 270), (463, 270)])
    pic.label(500, 231, "Plasma", 11, bold=True)
    pic.label(778, 102, "Proposed anchors", 13, bold=True)
    pic.label(778, 162, "Standing wave", 15)
    pic.label(778, 222, "Conducting wall", 37)
    pic.label(778, 282, "Beam pressure", 41)
    mark(pic, "Including electron motion flipped the wave force from restoring\n"
              "to destabilising in all 106 rising-wave cases tested.", 11, (593, 301), (690, 372), (690, 424))
    return pic


def compensated():
    pic = Picture("09", "Straight legs and compensated returns",
                  "Two straight legs are joined by opposing bends. Arrows distinguish a "
                  "sideways displacement from current along the tube.",
                  "The bends were meant to cancel accumulated current before the next straight. "
                  "The plan shows the connections schematically. The arcs turn in different planes.")
    g = pic.ink
    d = "M236 112 H724 A117 117 0 0 1 724 346 H236 A117 117 0 0 1 236 112Z"
    path(g, d, 42, opacity=.12)
    path(g, d)
    arrow(g, "M724 112 A117 117 0 0 1 841 229", (841, 229), (0, 1))
    vector(g, 118, 229, 42, 229)
    pic.label(480, 60, "Straight legs", 4, bold=True)
    pic.label(480, 213, "High-field half-turns", 5, [(346, 207), (233, 207), (136, 168)])
    pic.label(276, 284, "Sideways drift", 13)
    pic.label(681, 275, "Current along the tube", 13, [(681, 246), (681, 199), (806, 145)])
    mark(pic, "Shortening the arcs brought the centreline back into tolerance,\n"
              "but particles trapped inside single arcs broke the current balance.", 11,
         (806, 312), (806, 424))
    return pic


def annulus():
    pic = Picture("10", "Rotating annulus and narrow exit",
                  "The end view shows a hollow spinning ring. In side view the rotating fuel "
                  "narrows towards a neck and a collector takes both ash and fuel.",
                  "Fuel lost with the helium must be replaced from a stationary supply "
                  "and brought up to speed.")
    g = pic.ink
    scale = 53
    ri, ro = scale*2.50, scale*2.992
    cx, cy = 215, 224
    oval(g, cx, cy, (ri+ro)/2, (ri+ro)/2, 0, ro-ri, stroke_opacity=".24")
    for radius in (ri, ro):
        oval(g, cx, cy, radius, radius, 0, NORMAL)
    arrow(g, "M141 128 A121 121 0 0 1 324 171", (324, 171), (.44, .9))
    pic.label(cx, 40, "Rotating plasma", 4, bold=True)
    pic.label(cx, 210, "Inner radius", 5)
    pic.label(cx, 240, "2.50 m", 5)
    pic.label(cx, 417, "Outer radius 2.992 m", 5)
    for sign in (-1, 1):
        region = element(g, "g", transform=f"translate(460 220) scale(1 {sign})")
        d = "M0 88 H145 C227 88 245 34 318 34 H359 V57 H318 C245 57 227 116 145 116 H0Z"
        plasma(region, d)
        path(region, d)
    pic.label(530, 48, "Stationary feed", 4)
    vector(g, 530, 61, 530, 108)
    pic.label(779, 133, "Neck", 5, [(779, 145), (779, 163)])
    line(g, [(863, 142), (863, 298)], HEAVY*3)
    for y in (174, 266):
        vector(g, 793, y, 853, y)
    pic.label(633, 229, "Hollow centre", 13)
    pic.label(760, 375, "Helium collector", 15, [(760, 348), (863, 298)])
    mark(pic, "The helium collector swept up so much fuel that spinning up\n"
              "the replacement fuel took more power than the machine could afford.", 11,
         (863, 266), (903, 266), (903, 424))
    return pic


def mirror_train():
    pic = Picture("11", "Dilute train of magnetic throats",
                  "A series of narrow throats lines the escape path. One arrow turns between "
                  "throats and another passes through the entire train.",
                  "Collisions must turn ions between throats. In the dilute train the escaping "
                  "ions had too little distance to scatter.")
    g = pic.ink
    x = np.linspace(78, 838, 241)
    r = 41 + 48*np.sin(np.pi*(x-78)/152)**2
    plasma(g, "M" + points(zip(x, 219-r)) + " L" + points(zip(x[::-1], (219+r)[::-1])) + "Z")
    for sign in (-1, 1):
        line(g, zip(x, 219+sign*r))
    vector(g, 55, 204, 920, 204)
    arrow(g, "M242 243 L314 242 L279 279", (279, 279), (-.69, .72))
    pic.label(358, 65, "Repeated magnetic throats", 4, [(358, 84), (382, 178)], bold=True)
    pic.label(785, 79, "Escaping ions", 13, [(785, 92), (873, 160), (873, 204)])
    pic.label(294, 367, "A collision can turn an ion", 13, [(294, 339), (314, 242)])
    pic.caption_sources = (13,)
    mark(pic, "The dilute chain of mirrors gave escaping ions\n"
              "too little distance to scatter.", 11, (838, 204), (838, 424))
    return pic


def long_ellipse():
    pic = Picture("14", "Elongated Hill plasma and shaped windings",
                  "A long plasma narrows towards both tips. Shaped windings follow its surface.",
                  "Length is compressed relative to radius. The radial scale matches the static "
                  "Hill picture. Stretching the plasma reduced the margin for helium heating.")
    g = pic.ink
    # Short end of the passing length range, least elongated passing shape.
    # E = half-length / equatorial radius (dossier 14, lines 5, 21, 33, 56).
    radius = 68 * 39.4 / (2*23)
    oval(g, 480, 234, 394, radius)
    for sign in (-1, 1):
        z = np.sin(np.linspace(-np.pi/2, np.pi/2, 161))
        line(g, zip(480+406*z, 234+sign*(radius+12)*np.sqrt(1-z*z)), FINE*1.5)
        for t in np.linspace(-.97, .97, 25):
            coil(g, 480+406*t, 234+sign*(radius+12)*math.sqrt(1-t*t), 5)
    pic.label(480, 55, "Candidate lengths 39.4–43.9 m", 5, bold=True)
    pic.label(267, 121, "Shaped windings", 4, [(267, 133), (277, 173)])
    pic.label(480, 242, "Hill plasma", 4, bold=True)
    pic.label(739, 358, "Tip", 15, [(739, 328), (874, 234)])
    mark(pic, "At elongation 23, even a favourable unchecked extrapolation\n"
              "of heat confinement fell short.", 11, (480, 292))
    return pic


def necklace():
    pic = Picture("15", "Neighbouring plasma rings in a solenoid",
                  "Small closed plasmas share a long solenoid. An arrow shows the proposed "
                  "transfer of helium energy between neighbouring rings.",
                  "Even giving the chain credit for all the escaping helium heat left "
                  "a confinement shortfall in the preliminary estimate.")
    g = pic.ink
    for sign in (-1, 1):
        for x in range(83, 900, 33):
            coil(g, x, 222+sign*118, 10)
    for x in range(144, 833, 168):
        oval(g, x, 222, 70, 79)
        for sign in (-1, 1):
            oval(g, x, 222+sign*37, 46, 22, 0, FINE*1.6)
    arrow(g, "M322 204 Q396 127 465 201", (465, 201), (.69, .72))
    pic.label(480, 61, "Common solenoid", 4, bold=True)
    pic.label(260, 398, "Small plasma rings", 11, [(264, 374), (264, 317), (159, 289)])
    pic.label(672, 398, "Possible heat transfer", 13, [(660, 374), (660, 318), (450, 186)])
    mark(pic, "Even when we credited the chain with every joule of helium energy,\n"
              "each small ring still needed 0.20 s of heat confinement.", 11, (480, 301))
    return pic


def pulsed_frc():
    pic = Picture("16", "Merger, compression and possible electrical return",
                  "Two magnetised rings approach, merge and are squeezed. An arrow points "
                  "back from the expanding plasma towards the drive bank.",
                  "Merger heating fell short and the equal-temperature D–T pulse yielded "
                  "less energy than its initial thermal fill. The separate pulsed "
                  "compression comparison needs a time history to "
                  "establish how much energy is returned to the bank.")
    g = pic.ink
    for x, label, pin in ((161, "Form two rings", "11,21"), (480, "Drive together", 13),
                          (796, "Merge and squeeze", 13)):
        pic.label(x, 71, label, pin, bold=True)
    for x in (103, 219, 436, 524):
        oval(g, x, 197, 35, 70)
        oval(g, x, 197, 14, 41, 0, FINE*2)
    for x in (320, 641):
        line(g, [(x, 46), (x, 289)], FINE, .4)
    vector(g, 336, 197, 396, 197)
    vector(g, 624, 197, 564, 197)
    plug(g, 796, 197, 48)
    vector(g, 796, 105, 796, 142)
    vector(g, 796, 289, 796, 252)
    arrow(g, "M837 232 Q913 365 749 365 H248", (248, 365), (-1, 0))
    pic.label(156, 372, "Drive bank", 49, bold=True)
    pic.label(480, 335, "Electrical return on expansion?", 13)
    mark(pic, "Establishing the electrical return from a pulse still\n"
         "requires the history of that pulse.", 17, (480, 365))
    return pic


def tormac():
    pic = Picture("17", "Tormac core and open skin",
                  "A closed core is surrounded by a thin open skin. Plasma can escape "
                  "through two magnetic cusps.",
                  "The core replenishes the boundary. The heat lost with escaping particles "
                  "depends on what comes back.")
    g = pic.ink
    oval(g, 480, 226, 228, 144, .08)
    oval(g, 480, 226, 210, 129, .09)
    for f in (.48, .72, .89):
        oval(g, 480, 226, 210*f, 129*f, 0, FINE*1.6)
    for sign in (-1, 1):
        for side in (-1, 1):
            path(g, f"M480 {226+sign*144} Q{480+side*165} {226+sign*144} "
                 f"{480+side*227} {226+sign*52} Q{480+side*258} 226 {480+side*346} {226+sign*70}")
        vector(g, 480+sign*225, 226, 480+sign*369, 226)
    pic.label(480, 233, "Closed core", 4, bold=True)
    pic.label(480, 47, "Thin open skin", 11, [(480, 58), (480, 88)])
    for x, tip in ((150, 228), (810, 732)):
        pic.label(x, 117, "Magnetic cusp", 4, [(x, 129), (tip, 202)])
    mark(pic, "In our preliminary estimate, slow replenishment cost twice the heat\n"
              "allowance if every incident pair escaped with its share of core heat.", 11, (480, 363))
    return pic


def cylinder():
    pic = Picture("18", "Heat loss through the side of a cylinder",
                  "A plasma cylinder lies inside a finite shell. Field lines run along "
                  "its length and heat leaves through its curved surface.",
                  "The shell takes up some of the fuel volume. The calculation sets a target "
                  "for insulation.")
    g = pic.ink
    for r, thick in ((115, HEAVY), (81, FINE*2)):
        tube(g, 201, 753, 230, r)
        oval(g, 753, 230, r*.4, r, .06, thick)
        path(g, f"M201 {230-r} A{r*.4} {r} 0 0 0 201 {230+r}", thick)
    for y in [184, 276]:
        vector(g, 100, y, 879, y)
    for x in (366, 495, 624):
        vector(g, x, 166, x, 67)
    pic.label(495, 41, "Heat through the side", 11, bold=True)
    pic.label(480, 238, "D–T fuel", "11,13", bold=True)
    pic.label(130, 99, "Axial field", 49, [(130, 111), (130, 184)])
    pic.label(775, 400, "Outer shell", 4, [(775, 377), (777, 313)])
    pic.caption_sources = (17,)
    mark(pic, "The result remains conditional on actual heat transport.", 11, (480, 345))
    return pic


def slab():
    pic = Picture("19", "A patch of the magnetic boundary",
                  "Pressure falls across a slab perpendicular to the magnetic field. "
                  "Waves carry energy out across the patch.",
                  "Changing how density and temperature shared the pressure drop changed "
                  "the energy flow. The study credited no assured saving.")
    g = pic.ink
    element(g, "rect", x=116, y=95, width=728, height=268, fill=CURRENT,
            fill_opacity=.045, stroke=CURRENT, stroke_width=NORMAL)
    for x in (158, 320, 640, 802):
        for y in (134, 324):
            oval(g, x, y, 13, 13, 0, FINE*2)
            element(g, "circle", cx=x, cy=y, r=4, fill=CURRENT)
    vector(g, 361, 136, 605, 136)
    x = np.linspace(169, 773, 260)
    line(g, zip(x, 230 + 22*np.sin((x-169)*np.pi/52)), NORMAL)
    vector(g, 613, 288, 765, 288)
    pic.label(480, 56, "Pressure falls across the patch", 11, bold=True)
    pic.label(480, 191, "Waves", 11)
    pic.label(474, 295, "Outward energy flow", 13, bold=True)
    pic.label(202, 411, "Field out of the page", 4, [(202, 386), (158, 338)])
    mark(pic, "However, the calculated flow still shifted with the number\n"
              "of simulated particles, and the patch excluded longer waves.", 11, (767, 288), (767, 424))
    return pic


def polarised_fuel():
    pic = Picture("20", "Polarised deuterium and tritium",
                  "Parallel arrows indicate fuel spins. Arrows across the field show "
                  "the preferred direction of fast helium after fusion.",
                  "Aligning fuel spins changes both the fusion rate and the direction of "
                  "the products. Circulating fuel also needs its alignment restored.")
    g = pic.ink
    vector(g, 112, 64, 873, 64)
    pic.label(480, 41, "Magnetic field", 19)
    for x, name in [(172, "Deuterium"), (385, "Tritium")]:
        particle(g, x, 223, 46)
        vector(g, x-30, 223, x+30, 223)
        pic.label(x, 310, name, 11)
    pic.label(274, 133, "Parallel spins", 19, bold=True)
    vector(g, 470, 223, 607, 223)
    pic.label(539, 193, "Fusion", 11)
    particle(g, 689, 223, 32)
    for s in (-1, 1):
        vector(g, 689, 223+s*38, 689, 223+s*119)
    pic.label(827, 214, "More fast helium\nacross the field", 11, bold=True, size=18)
    vector(g, 83, 370, 172, 370)
    line(g, [(172, 370), (385, 370)])
    for x in (172, 385):
        vector(g, x, 370, x, 323)
    pic.label(110, 353, "Supply", 11)
    mark(pic, "We parked steady operation because the supply fell short.", 11,
         (260, 370), (260, 424))
    return pic


def centre_post():
    pic = Picture("21", "Plasma centre post and EXTRAP pinch",
                  "On the left a current flows through the centre of a ring. On the right "
                  "an end view shows a narrow pinch held by external rods.",
                  "The force-free centre post at 13.1 MA and 20 V cost 17 times its power "
                  "allowance. Rod loading and length constrained the separate pinch.")
    g = pic.ink
    line(g, [(480, 52), (480, 392)], FINE, .4)
    pic.label(248, 53, "Plasma centre post", 11, bold=True)
    pic.label(714, 53, "EXTRAP pinch", 4, bold=True)
    for x in (155, 341):
        oval(g, x, 224, 64, 95)
        oval(g, x, 224, 36, 62, 0, FINE*1.7)
    element(g, "rect", x=232, y=104, width=32, height=240, fill=CURRENT, fill_opacity=.22)
    vector(g, 248, 346, 248, 90)
    pic.label(248, 389, "Axial current", 11)
    oval(g, 714, 222, 57, 57, .18)
    for x, y in ((714, 109), (714, 335), (601, 222), (827, 222)):
        coil(g, x, y, 18)
    pic.label(714, 230, "Fuel", 11)
    pic.label(834, 363, "External rods", 4, [(834, 339), (827, 240)])
    mark(pic, "In our scan, the straight pinch did not meet\n"
              "the rod-loading and length limits together.", 11, (714, 335), (714, 424))
    return pic


def liquid_liner():
    pic = Picture("22", "Liquid sleeve around magnetised gas",
                  "An annular sleeve moves towards the centre of a circular gas column.",
                  "The liquid sleeve compressed the gas and its magnetic field. The gas "
                  "expanded too early to repay the energy of the stroke.")
    g = pic.ink
    element(g, "circle", cx=480, cy=220, r=145, fill="none", stroke=CURRENT,
            stroke_opacity=.23, stroke_width=60)
    for r in (115, 175):
        oval(g, 480, 220, r, r, 0)
    oval(g, 480, 220, 110, 110, .07, FINE)
    for a in (np.arange(8)+.5)*math.pi/4:
        dx, dy = math.cos(a), math.sin(a)
        vector(g, 480+166*dx, 220+166*dy, 480+126*dx, 220+126*dy)
    pic.label(480, 214, "Gas and its\nmagnetic field", 11, bold=True)
    pic.label(180, 155, "Liquid sleeve", 11, [(258, 149), (306, 149), (346, 177)])
    pic.label(773, 291, "Compression", 19, [(700, 285), (660, 285), (622, 242)])
    mark(pic, "We closed the liquid-liner cycle because the fuel expands\n"
              "too quickly to repay the energy put into the stroke.", 11, (480, 335))
    return pic


def theta_pinch():
    pic = Picture("23", "Theta pinch between moving pistons",
                  "Two pistons move apart at the ends of a hot column. Narrow strips "
                  "on their inner faces show the ice coating.",
                  "Magnetic pressure supported the sides of the column. Heat reaching the "
                  "ends stripped the frozen coating from the piston faces.")
    g = pic.ink
    tube(g, 239, 721, 215, 72)
    for x, s in [(239, -1), (721, 1)]:
        for offset, width, shade in [(0, 12, .05), (12, 58, .28)]:
            u = x + s*offset
            element(g, "rect", x=min(u, u+s*width), y=113, width=width, height=204,
                    fill=CURRENT, fill_opacity=shade, stroke=CURRENT, stroke_width=HEAVY)
        vector(g, x+s*83, 215, x+s*161, 215)
        vector(g, 480, 215+132*s, 480, 215+79*s)
        pic.label(x+s*41, 81, "Moving piston", 11, [(x+s*41, 92), (x+s*41, 113)])
    pic.label(480, 66, "Magnetic pressure", 19)
    pic.label(480, 222, "Hot column", 11, bold=True)
    pic.label(323, 369, "Ice face", 11, [(286, 350), (233, 306)])
    mark(pic, "In our calculations, a heavy piston survived the mechanical stroke,\n"
              "but a frozen-fuel coating on its face vanished almost at once.", 11, (727, 280), (727, 424))
    return pic


def pinch_pair():
    pic = Picture("24", "Reversed-field pinch and spheromak",
                  "Opposing arrows follow the pinch ring. A separate liquid shell "
                  "surrounds a spheromak.",
                  "The pinch missed its gain target within model uncertainty, leaving "
                  "cycle feasibility open. Heat "
                  "escaped too quickly from the spheromak for a cheap burn.")
    g = pic.ink
    line(g, [(480, 42), (480, 509)], FINE, .4)
    pic.label(240, 56, "Reversed-field pinch", 4, bold=True)
    pic.label(720, 56, "Spheromak", 4, bold=True)
    element(g, "ellipse", cx=240, cy=223, rx=151, ry=94, stroke=CURRENT,
            stroke_width=78, stroke_opacity=.12, fill="none")
    for r in (-39, 39):
        oval(g, 240, 223, 151+r, 94+r, 0)
    arrow(g, "M89 223 A151 94 0 1 1 240 317", (240, 317), (-1, 0))
    arrow(g, "M418 223 A178 121 0 1 0 240 344", (240, 344), (1, 0))
    pic.label(240, 217, "Field\nreversal", 4)
    for r in (143, 121):
        oval(g, 720, 223, r, r, .04)
    for x in (667, 773):
        oval(g, x, 223, 46, 87, .14)
        oval(g, x, 223, 27, 62, 0, NORMAL)
    pic.label(720, 406, "Liquid-metal shell", "4,23", [(799, 384), (776, 344)])
    pic.callout("The pinch missed its gain target\n"
                "by a sliver smaller than our uncertainty.", 11, [(311, 306), (311, 428), (240, 428), (240, 446)], x=240, size=18)
    pic.callout("The spheromak failed its\n"
                "heated-cycle calculation.", 11, [(844, 270), (905, 320), (905, 435), (720, 435), (720, 446)],
                x=720, size=18)
    return pic


def jet_target():
    pic = Picture("25", "A quarter turn across the jet target shell",
                  "Two views of nested spherical surfaces show the polar axis turning "
                  "from vertical to horizontal across the shell.",
                  "The prescribed twist turned the poles through a quarter turn across "
                  "the outer third of the spherical jet target. Heat could still escape "
                  "across the rest of the surface.")
    g = pic.ink
    pic.label(480, 43, "Spherical jet target", 4, bold=True)
    for x, tilt in [(219, 0), (741, 90)]:
        surface = element(g, "g", transform=f"rotate({tilt} {x} 230)")
        oval(surface, x, 230, 136, 136, .09)
        for dy in (-109, -78, -40, 0, 40, 78, 109):
            radius = math.sqrt(136**2-dy**2)
            oval(surface, x, 230+dy, radius*.98, radius*.15, 0, FINE*1.6)
        line(surface, [(x, 72), (x, 388)], HEAVY)
        for y in (94, 366):
            element(surface, "circle", cx=x, cy=y, r=6, fill=CURRENT)
    arrow(g, "M435 219 A90 90 0 0 1 525 129", (525, 129), (1, 0))
    pic.label(480, 266, "Quarter turn", 19, bold=True)
    pic.label(480, 295, "across the outer third", 19, size=18)
    pic.label(113, 86, "Pole", 11, [(145, 80), (219, 94)])
    pic.label(154, 407, "Closed field lines", 19, [(147, 386), (164, 337)])
    mark(pic, "We rotated the polar axis through the shell, yet too much heat\n"
              "still crossed the rest of the shell to cut thermal conductance in half.", 11, (741, 366), (741, 424))
    return pic


def stellarator():
    pic = Picture("27", "Following particles in a stellarator",
                  "Two illustrative paths in a twisted ring show one particle staying "
                  "inside and another escaping.",
                  "The analytic field passed both checks. In the scaled coil field, "
                  "similar escape counts concealed changes in which particles escaped. "
                  "The ring and paths are generic illustrations.")
    g = pic.ink
    t = np.linspace(0, 2*math.pi, 181)
    def orbit(offset):
        return np.column_stack((446+(307+offset*np.cos(3*t))*np.cos(t),
                                226+(115+offset*np.cos(3*t))*np.sin(t)+offset*np.sin(3*t)))
    for offset in (-46, -23, 0, 23, 46):
        line(g, orbit(offset), FINE*1.7, .4)
    line(g, orbit(13), HEAVY)
    particle(g, *orbit(13)[103], 7)
    escape = orbit(-12)[45:89][::-1]
    escape = np.vstack((escape, [[535, 365], [640, 355], [742, 330], [853, 341]]))
    line(g, escape[:-1], HEAVY, stroke_dasharray="9 6")
    vector(g, *escape[-2], *escape[-1])
    pic.label(449, 34, "Stellarator", 11, bold=True)
    pic.label(444, 233, "Confined particle", 11, [(344, 221), tuple(orbit(13)[103])])
    pic.label(811, 388, "Prompt escape", 11, [(811, 367), (836, 340)])
    mark(pic, "In a scaled field our two methods produced similar loss counts, but\n"
              "halving the integration step changed which individual particles escaped.", 11, (724, 335), (724, 424), size=19)
    return pic


def open_mirror():
    pic = Picture("28", "Proposed heating paths in an open mirror",
                  "Fast helium drives waves. Equal arrows point towards direct fuel "
                  "heating and towards radiating electrons.",
                  "The arrows show possible paths without assigning shares. The predicted "
                  "division of heating changed with particle count, so we withdrew it.")
    g = pic.ink
    for s in (-1, 1):
        path(g, f"M42 {224+144*s} Q95 {224+56*s} 151 {224+78*s} "
             f"C390 {224+185*s} 570 {224+185*s} 809 {224+78*s} "
             f"Q865 {224+56*s} 918 {224+144*s}", NORMAL)
    pic.label(480, 41, "Open magnetic mirror", 4, bold=True)
    pic.label(194, 231, "Fast helium", 11)
    vector(g, 264, 224, 338, 224)
    t = np.linspace(0, 4*math.pi, 73)
    line(g, zip(350+8*t, 224+16*np.sin(t)))
    pic.label(400, 274, "Waves", 11, bold=True)
    for s in (-1, 1):
        vector(g, 480, 224, 564, 224+s*69)
    pic.label(659, 145, "Direct fuel\nheating", 11, bold=True)
    pic.label(659, 282, "Radiating\nelectrons", 11, bold=True)
    mark(pic, "We closed the plant route with helium removal\n"
              "and useful power delivery still unresolved.", 11, (480, 224))
    return pic


def many_pass():
    pic = Picture("29", "Repeated crossings in a magnetic mirror",
                  "An alpha supplies energy to a wave. A fuel ion bounces back and "
                  "forth across the wave in the mirror.",
                  "Later crossings could undo earlier gains. For the beat-wave fuel "
                  "receiver, the preliminary open-cone balance with one beat coupling "
                  "and the proton edge contribution omitted gave an ion-to-electron "
                  "power ratio of 0.2 against a target of 27.")
    g = pic.ink
    pic.label(480, 42, "Magnetic mirror", 4, bold=True)
    for s in (-1, 1):
        path(g, f"M45 {233+124*s} Q100 {233+27*s} 185 {233+75*s} "
             f"C315 {233+165*s} 645 {233+165*s} 775 {233+75*s} "
             f"Q860 {233+27*s} 915 {233+124*s}", HEAVY)
    path(g, "M310 188 H756 A23 23 0 0 1 756 234 H204 A23 23 0 0 0 204 280 H636")
    vector(g, 606, 188, 667, 188)
    vector(g, 385, 234, 324, 234)
    vector(g, 600, 280, 649, 280)
    particle(g, 310, 188, 11)
    pic.label(310, 158, "Fuel ion", 11)
    t = np.linspace(0, 6*math.pi, 100)
    line(g, zip(480+16*np.sin(t), 162+7.5*t), HEAVY)
    pic.label(481, 340, "Wave", 19, bold=True)
    particle(g, 565, 133, 12)
    vector(g, 548, 135, 493, 157)
    pic.label(633, 160, "Fast alpha", 19)
    pic.label(766, 393, "Beat-wave fuel receiver", 76, [(766, 363), (649, 280)])
    mark(pic, "We closed this plant route because too little power\n"
              "reached the fuel and helium removal remained unresolved.", 11, (649, 280), (567, 332), (567, 424))
    return pic


def cold_door():
    pic = Picture("30", "A proposed outlet for cooled helium",
                  "The proposed helium path goes through a throat into the pump. "
                  "A second path shows fuel scattered towards the same pump.",
                  "The radio-frequency coil was meant to steer cooled helium into the "
                  "pump and leave fuel behind. Collisions alone scattered fuel into it.")
    g = pic.ink
    for s in (-1, 1):
        path(g, f"M75 {215+s*135} C325 {215+s*135} 325 {215+s*59} 425 {215+s*59} "
             f"S600 {215+s*136} 845 {215+s*136}", HEAVY)
        coil(g, 547, 215+s*109, 18)
    pic.label(228, 47, "Tandem mirror", 4, bold=True)
    pic.label(425, 117, "Throat", 21, [(425, 128), (425, 156)])
    pic.label(611, 54, "Radio-frequency coil", 11, [(601, 65), (551, 88)])
    pic.label(760, 145, "Pumped barrier", 4)
    pic.label(180, 168, "Cooled helium", 11)
    vector(g, 107, 191, 724, 191)
    pic.label(784, 209, "Pump", 11, bold=True)
    pic.label(161, 279, "Fuel", 11)
    arrow(g, "M109 234 H267 Q340 234 340 260 Q340 299 242 299",
          (242, 299), (-1, 0))
    line(g, [(267, 234), (543, 234), (694, 217)], NORMAL, stroke_dasharray="8 7")
    vector(g, 694, 217, 725, 214)
    pic.label(622, 280, "Scattered fuel", 11, [(622, 254), (610, 227)])
    mark(pic, "We closed this route because we had neither a selective helium\n"
              "outlet nor a demonstrated receiver for the wave power.", 11, (739, 204), (739, 424))
    return pic


def selective_plug():
    pic = Picture("31", "A shallow plug and a proposed tritium outlet",
                  "A fuel path doubles back at an electric barrier. A dashed tritium "
                  "path passes through towards the outlet.",
                  "The proposed wave would steer tritium towards the outlet. The pump "
                  "test measured fuel lifetime and left tritium selection open.")
    g = pic.ink
    pic.label(480, 45, "Shallow plugged mirror", 4, bold=True)
    tube(g, 80, 861, 222, 111)
    plug(g, 576, 222, 108)
    pic.label(576, 87, "Electric barrier", 13, [(576, 95), (576, 114)])
    pic.label(226, 154, "Fuel", 13)
    arrow(g, "M130 176 H458 C530 176 530 229 458 229 H130", (130, 229), (-1, 0))
    vector(g, 332, 176, 396, 176)
    pic.label(226, 274, "Tritium", 13)
    line(g, [(130, 298), (754, 298)], NORMAL, stroke_dasharray="10 7")
    vector(g, 754, 298, 853, 298)
    pic.label(803, 274, "Outlet", 13)
    t = np.linspace(0, 4*math.pi, 64)
    line(g, zip(351+8*t, 296+13*np.sin(t)), HEAVY)
    pic.label(402, 382, "Proposed wave", 27, [(402, 354), (402, 309)])
    pic.label(739, 177, "Trapped particles", "11,19")
    for x, y in [(692, 220), (721, 203), (739, 230), (768, 212), (792, 232)]:
        particle(g, x, y, 6)
    mark(pic, "In our calculations, the mirror passed the looser pump-only lifetime\n"
              "test but missed the tighter limit on trapped particles.", 11, (739, 230), (739, 424))
    return pic


def catalysed_dd():
    pic = Picture("32", "The two branches of the catalysed deuterium cycle",
                  "One deuterium branch makes helium-3 and a neutron, the other tritium "
                  "and a proton. The diagram follows both bred fuels into further burns.",
                  "Full catalysis credits the burn of both bred fuels. The lab compared "
                  "burning the tritium with storing it for decay or sending it elsewhere. "
                  "The cycle choice remained open.")
    g = pic.ink
    pic.label(480, 65, "Deuterium + deuterium", "3,19", bold=True)
    line(g, [(480, 86), (480, 115), (258, 115)])
    line(g, [(480, 115), (702, 115)])
    for x, fuel, product, burn in [(258, "Helium-3", "Neutron", "Helium burn"),
                                   (702, "Tritium", "Proton", "D–T burn")]:
        vector(g, x, 115, x, 166)
        oval(g, x, 213, 94, 39)
        pic.label(x, 221, fuel, "11,19", bold=True)
        s = 1 if x > 480 else -1
        line(g, [(x, 135), (x+178*s, 135)])
        vector(g, x+178*s, 135, x+178*s, 183)
        pic.label(x+178*s, 221, product, 19)
        vector(g, x, 255, x, 315)
        pic.label(x, 351, burn, "19,33", bold=True)
    pic.label(702, 391, "Neutron", 19)
    mark(pic, "Storing tritium returns only 25% of its helium-3 flow after five years,\n"
              "whereas burning it sends 38% of fusion power into neutrons.", 11, (702, 287), (575, 287), (575, 424), size=19)
    return pic


def bubble():
    pic = Picture("33", "Open diamagnetic bubble",
                  "Field lines skirt the core and crowd into the boundary. Ions can "
                  "escape through either mirror end.",
                  "The field at the edge turned ions back. Even with orderly orbits "
                  "the open bubble lost ions through the ends too quickly.")
    g = pic.ink
    plasma(g, "M161 220 C185 60 775 60 799 220 C775 380 185 380 161 220Z")
    for s in (-1, 1):
        for j in range(5):
            path(g, f"M38 {220+s*(110+9*j)} Q100 {220+s*(12+5*j)} 194 {220+s*(65+6*j)} "
                 f"C300 {220+s*(153+6*j)} 660 {220+s*(153+6*j)} 766 {220+s*(65+6*j)} "
                 f"Q860 {220+s*(12+5*j)} 922 {220+s*(110+9*j)}", FINE*1.8)
    pic.label(480, 49, "Magnetic field at the edge", 11, [(480, 61), (480, 78)])
    pic.label(480, 229, "Field-free core", 4, bold=True)
    for x, end in ((272, 57), (688, 903)):
        particle(g, x, 220, 9)
        s = 1 if end > x else -1
        vector(g, x+13*s, 220, end, 220)
        pic.label(x+87*s, 386, "Open end", 11, [(x+87*s, 355), (x+123*s, 245)])
    mark(pic, "We found that even if every ion followed an orderly orbit,\n"
              "the open-ended bubble still leaked ions too fast.", 11, (856, 220), (926, 286), (926, 424))
    return pic


def fuel_survey():
    pic = Picture("34", "Five alternative fuel pairs",
                  "Five rows link fuel pairs to the products or reaction channels "
                  "identified in the survey. The boron row is marked.",
                  "Low rates or competing reactions limited the lithium choices. Pure "
                  "helium faced a fuel supply problem. The rows show selected products "
                  "and channels for each pair.")
    g = pic.ink
    rows = [
        ("Proton–⁶Li", "Helium fuel and an alpha particle", "23,33"),
        ("Proton–⁷Li", "Charged branch and neutron channel", "24,45"),
        ("³He–³He", "An alpha and a pair of protons", "25,37"),
        ("D–⁶Li", "Alpha particles or competing neutron channels", "26,41"),
        ("Proton–boron", "Spent helium", "11,27"),
    ]
    for i, (pair, products, pin) in enumerate(rows):
        y = 72+i*76
        oval(g, 168, y, 117, 30)
        vector(g, 303, y, 376, y)
        # Keep the two halves of each reaction together in the accessible text.
        pic.label(168, y+7, pair+"\n"+products, pin, size=20)
        first, second = g[-1]
        first.set("font-weight", "bold")
        second.set("x", "658")
        second.set("y", str(y+7))
    mark(pic, "Proton–boron retained conditional heat-balance solutions,\n"
              "but radiation losses and power delivery remain unresolved.", 11, (338, 376), (338, 424))
    return pic


FILAMENT_SHA = "e71f8a1d7998ea93fa821bb010f5884ce01b26ecfff4afd15405ea3eca5b4c1e"
TRACE_SHA = "84d58ab08db23e2806f22c09b1e67969098771a7a3ebd1f218e2110930977f70"
PROJECTION_SHA = "45a6fc91344901b00f5b5bb626d14066d33290b0eed60d406081c3f11dbbd5bf"
AXIS_TRACE = ROOT / "logs/t397/trace0.npz"


def linked_axis(scales, trace):
    """Project the T-397 fixed-point trace, not the centroid of the moving frame.

    scripts/t397_linked_mirror_alphas.py:120–170 stores one half-turn from
    -pi/2 to pi/2 as (R, z, Bphi, |B|). The second half is the pi rotation
    of the first. Keep every fourth section, omitting the duplicate end.
    """
    if not trace.exists():
        # A clean checkout has the frozen projection but no local run scratch.
        frozen = (OUT / "12-linked-mirrors.tsv").read_bytes()
        if hashlib.sha256(frozen).hexdigest() != PROJECTION_SHA:
            raise ValueError("unexpected frozen T-397 projection")
        rows = csv.DictReader(StringIO(frozen.decode("ascii")), delimiter="\t")
        return np.array([(float(r["x_m"]), float(r["y_m"])) for r in rows
                         if r["path"] == "axis"])[:-1]
    if hashlib.sha256(trace.read_bytes()).hexdigest() != TRACE_SHA:
        raise ValueError("unexpected T-397 magnetic axis trace")
    with np.load(trace, allow_pickle=False) as z:
        data = z["data"][:, 0]
    if data.shape != (2049, 4) or not np.allclose(
            data[0, :2], data[-1, :2], rtol=0, atol=2e-9):
        raise ValueError("T-397 half-period does not close")
    radius = data[:-1:4, 0] * scales["L"]
    phi = (np.arange(len(radius))/len(radius) - .5) * np.pi
    half = radius[:, None] * np.column_stack((np.cos(phi), np.sin(phi)))
    return np.vstack([half, -half]).round(10)


def linked_projection(trace=AXIS_TRACE):
    """Return the plan paths in metres at the alpha-test scale, including closure."""
    folder = ROOT / "findings"
    data = (folder / "t396_trial303_filaments.csv").read_bytes()
    run = json.loads((folder / "t397_linked_mirror_alphas.json").read_bytes())
    wires = run["winding"]["rows"]["wires"]
    if hashlib.sha256(data).hexdigest() != FILAMENT_SHA or wires["sha256"] != FILAMENT_SHA:
        raise ValueError("unexpected compact winding file")
    rows = np.loadtxt(StringIO(data.decode("ascii")), delimiter=",", skiprows=1)
    if not np.array_equal(rows[:, 0], np.repeat(np.arange(56), 64)):
        raise ValueError("unexpected coil sequence")
    coils = rows[:, 1:4].reshape(56, 64, 3)
    if not np.allclose(rows[:, 4:7].reshape(coils.shape), np.roll(coils, -1, axis=1),
                       rtol=0, atol=1e-12):
        raise ValueError("open filament")
    # T-397 includes the traced-volume correction in the length ratio to T-396.
    paths = {}
    for i, xy in enumerate(coils[:, :, :2] * wires["length_ratio"]):
        if np.ptp(xy[:, 0]) == 0:
            # All 64 edges project onto the same line at a straight station.
            xy = xy[[xy[:, 1].argmin(), xy[:, 1].argmax()]]
        else:
            xy = np.vstack([xy, xy[0]])
        paths[str(i)] = xy.round(10)
    axis = linked_axis(run["scales"], trace)
    paths["axis"] = np.vstack([axis, axis[0]])
    table = StringIO()
    writer = csv.writer(table, delimiter="\t", lineterminator="\n")
    writer.writerow(("path", "vertex", "x_m", "y_m"))
    for name, xy in paths.items():
        for i, (x, y) in enumerate(xy):
            writer.writerow((name, i, f"{x:.10f}", f"{y:.10f}"))
    return paths, table.getvalue()


def linked_mirrors():
    pic = Picture("12", "Linked mirrors in plan",
                  "The thick line follows the closed magnetic axis through two parallel "
                  "bottles and their bends. Fine lines show the coils.",
                  "Plotted from the lab's coil file in plan view, with vertical height "
                  "(z) projected away. We confirmed a vacuum well in one coil set with "
                  "separate code. This test covers one of our coil sets at one size. "
                  "Of the 854 that left by 600 circuits, 612 crossed the edge in a "
                  "straight. The exit locations alone cannot tell us where the drift accumulated.")
    pic.caption_sources = (6, 17, 39, 58)
    paths, pic.data = linked_projection()
    all_xy = np.vstack(list(paths.values()))
    scale = min(862/np.ptp(all_xy[:, 0]), 340/np.ptp(all_xy[:, 1]))
    screen = {k: xy * [scale, -scale] + [480, 228] for k, xy in paths.items()}
    for i in range(56):
        line(pic.ink, screen[str(i)], NORMAL, .55)
    axis = screen["axis"]
    line(pic.ink, axis, HEAVY * 1.4)
    pic.label(480, 41, "Straight magnetic bottles", "4,11,13", bold=True)
    pic.label(480, 189, "Magnetic axis", 72, [(480, 164), tuple(axis[512])])
    pic.label(216, 235, "Bends", 13, [(169, 228), tuple(axis[768])])
    pic.label(628, 257, "Coil set", "17,25", [(628, 274), tuple(screen["24"][1])])
    mark(pic, "At 1.5 times the compact size, 58.3% of 2,048 simulated fusion alphas\n"
              "stayed inside for 6.56 ms without collisions, against the 90% required.", 11, tuple(axis[0]), size=21)
    return pic


BATCHES = {"pilot": (figure_eight, hill, dipole, muon_cycle)}
BATCHES["12"] = (linked_mirrors,)
BATCHES["05"] = (many_pass, cold_door, selective_plug, catalysed_dd, bubble, fuel_survey)
BATCHES["04"] = (liquid_liner, theta_pinch, pinch_pair, jet_target, stellarator, open_mirror)
BATCHES["03"] = (pulsed_frc, tormac, cylinder, slab, polarised_fuel, centre_post)
BATCHES["02"] = (anchors, compensated, annulus, mirror_train, long_ellipse, necklace)
BATCHES["01"] = (plain_tandem, pumped_end, split_ridge, helium_exits, end_conversion, blanket)
PICTURES = tuple(draw for batch in BATCHES.values() for draw in batch)
REUSE = {"36": "Figure C"}


# Catalogue illustrations are composed at a nominal display width of 250 px.
# Each path represents a physical part or a motion. Keep the full figure separate.
CARD_OUT = ROOT / "build/figure_preview"
CARD_THEMES = (".card.svg", ".card.dark.svg")


def card_palettes():
    css = (ROOT / "site_src/site.css").read_text(encoding="utf-8")
    blocks = re.findall(r":root\s*\{([^}]+)\}", css.split("@media print")[0])
    return dict(zip(CARD_THEMES, [dict(re.findall(r"--(\w+):\s*(#[\da-fA-F]{6});", b))
                                  for b in blocks], strict=True))


CATALOGUE = catalogue_sections.SECTIONS


def build_catalogue(output=OUT, drawings=None):
    output.mkdir(parents=True, exist_ok=True)
    palettes = card_palettes()
    for slug, draw in (CATALOGUE if drawings is None else drawings).items():
        drawing = draw()
        for suffix, palette in palettes.items():
            for explained in (False, True):
                ext = suffix.replace(".card", "") if explained else suffix
                data = drawing.svg(palette, explained)
                (output / (slug+ext)).write_bytes(data)


def catalogue_proof(output, executable):
    """Render the actual SVGs and keep each cell at its nominal display width."""
    from PIL import Image
    import textwrap

    names, families = {}, {}
    source = (ROOT / "site_src/catalogue.md").read_text(encoding="utf-8")
    for block in re.split(r"(?m)^@", source):
        if block.startswith(("approach ", "problem ")):
            slug = block.splitlines()[0].split()[1]
            names[slug] = re.search(r"(?m)^name: (.+)", block)[1]
            family = re.search(r"(?m)^family: ([a-z0-9-]+)$", block)
            families[slug] = family[1] if family else "problems"
    keys = [key for key in names if key in CATALOGUE]
    if set(keys) != set(CATALOGUE) or not keys:
        raise ValueError("check catalogue slugs before proofing")
    ET.register_namespace("", site.SVG_NS)
    for suffix, colours in card_palettes().items():
        for width, cols, kind in [(250, 4, "cards"), (340, 4, "explained")]:
            folder = CARD_OUT / kind
            folder.mkdir(parents=True, exist_ok=True)
            cols = min(cols, len(keys))
            height = math.ceil(width*HEIGHT/WIDTH)
            step, pitch = width+20, height+62
            w, h = cols*step, math.ceil(len(keys)/cols)*pitch
            sheet = ET.Element("svg", width=str(w), height=str(h))
            element(sheet, "rect", width=w, height=h, fill=colours["panel"])
            cells = []
            ext = suffix if kind == "cards" else suffix.replace(".card", "")
            for i, slug in enumerate(keys):
                x, y = i%cols*step+10, i//cols*pitch+10
                panel = ET.parse(output / (slug+ext)).getroot()
                panel.attrib.update(x=str(x), y=str(y), width=str(width), height=str(height))
                for node in panel.iter():
                    node.attrib.pop("id", None)
                sheet.append(panel)
                cells.append((x, y, slug))
                for j, row in enumerate(textwrap.wrap(names[slug], width//8)):
                    element(sheet, "text", x=x+width/2, y=y+height+20+j*16,
                            font_family=FONT, font_size=13, text_anchor="middle",
                            fill=colours["ink"]).text = row
            stem = kind + ("_dark" if ".dark" in suffix else "_light")
            path = CARD_OUT / (stem+".svg")
            path.write_bytes(ET.tostring(sheet, encoding="utf-8"))
            png = path.with_suffix(".png")
            subprocess.run([executable, "-z", "-f", str(path), "-e", str(png), "-w", str(w)],
                           check=True, creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
            with Image.open(png) as grid:
                groups = {}
                for x, y, slug in cells:
                    grid.crop((x, y, x+width, y+height)).save(folder / (slug+ext[:-4]+".png"))
                    groups.setdefault(families[slug], []).append((x-10, y-10))
                # Reuse the rendered cells, including their catalogue names, at 1:1.
                for family, origins in groups.items():
                    n = min(cols, len(origins))
                    size = n*step, math.ceil(len(origins)/n)*pitch
                    subset = Image.new(grid.mode, size, colours["panel"])
                    for i, (x, y) in enumerate(origins):
                        cell = grid.crop((x, y, x+step, y+pitch))
                        subset.paste(cell, (i%n*step, i//n*pitch))
                    subset.save(CARD_OUT / f"{stem}_{family}.png")
            print(stem, len(keys), width, "px")


def build(output=OUT, drawings=PICTURES):
    output.mkdir(parents=True, exist_ok=True)
    names = []
    for draw in drawings:
        picture = draw()
        names.append(picture.slug)
        base = output / picture.slug
        base.with_suffix(".txt").write_text(picture.caption() + "\n", encoding="utf-8", newline="\n")
        if picture.data:
            base.with_suffix(".tsv").write_bytes(picture.data.encode())
            print("TSV SHA-256", hashlib.sha256(picture.data.encode()).hexdigest())
        for suffix, theme in THEMES.items():
            svg = picture.svg(theme)
            base.with_suffix(suffix).write_bytes(svg)
            print(picture.slug + suffix, len(svg), "bytes")
    return names


def proof(output, batch, executable):
    """Stack the actual SVG pair in scratch for a single proof per concept."""
    SCRATCH.mkdir(parents=True, exist_ok=True)
    ET.register_namespace("", site.SVG_NS)
    def raster(svg, name, width):
        path = SCRATCH / (name + ".svg")
        path.write_bytes(ET.tostring(svg, encoding="utf-8"))
        subprocess.run([executable, "-z", "-f", str(path), "-e", str(path.with_suffix(".png")),
                        "-w", str(width)], check=True,
                       creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))

    drawings = BATCHES[batch]
    sheet = ET.Element("svg", width=str(2*WIDTH), height=str(math.ceil(len(drawings)/2)*600))
    labels = {}
    for j, draw in enumerate(drawings):
        picture = draw()
        name = picture.slug
        labels[name] = picture.labels
        proof_svg = ET.Element("svg", width=str(WIDTH), height=str(2*HEIGHT))
        for i, suffix in enumerate(THEMES):
            root = ET.parse(output / (name + suffix)).getroot()
            root.set("y", str(i * HEIGHT))
            for node in root.findall("*[@id]"):
                node.set("id", node.get("id") + str(i))
            proof_svg.append(root)
        raster(proof_svg, name, WIDTH)
        x, y = j % 2 * WIDTH, j // 2 * 600
        element(sheet, "rect", x=x, y=y, width=WIDTH, height=60, fill=report.INK)
        element(sheet, "text", x=x+30, y=y+40, font_family=FONT, font_size=28,
                fill=LIGHT[0]).text = name
        panel = proof_svg[0]
        panel.set("x", str(x))
        panel.set("y", str(y+60))
        for node in panel.findall("*[@id]"):
            node.set("id", name + node.get("id"))
        sheet.append(panel)
    raster(sheet, "batch-" + batch, 1440)
    (SCRATCH / f"batch-{batch}.json").write_text(json.dumps(labels, ensure_ascii=False),
                                                 encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=OUT)
    parser.add_argument("--proof", type=Path)
    parser.add_argument("--batch", choices=BATCHES)
    parser.add_argument("--catalogue-only", action="store_true")
    parser.add_argument("--sections-only", action="store_true")
    parser.add_argument("--section-batch", type=int, choices=catalogue_sections.BATCHES)
    args = parser.parse_args()
    if args.sections_only:
        drawings = catalogue_sections.BATCHES.get(args.section_batch, CATALOGUE)
        build_catalogue(args.output, drawings)
        if args.proof:
            for batch in catalogue_sections.BATCHES:
                if args.section_batch in (None, batch):
                    catalogue_sections.proofs(args.output, args.proof, batch)
        raise SystemExit
    if not args.catalogue_only:
        build(args.output, BATCHES[args.batch] if args.batch else PICTURES)
        if args.proof:
            for batch in ([args.batch] if args.batch else BATCHES):
                proof(args.output, batch, args.proof)
    if not args.batch:
        build_catalogue(args.output)
        if args.proof:
            catalogue_proof(args.output, args.proof)
