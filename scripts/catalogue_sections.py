"""Catalogue sections. Build with make_concept_pictures.py --sections-only.

The tandem geometry follows the house reference, neon_tandem.svg. The SVG
reader accepts basic shapes, so hatching and tints use explicit strokes and
superimposed translucent shapes. No scratch file is a production input.
"""
from __future__ import annotations

from copy import deepcopy
import math
import os
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET

import numpy as np

NS = "http://www.w3.org/2000/svg"


def node(parent, tag, **attrs):
    return ET.SubElement(parent, tag, {k.replace("_", "-"): str(v) for k, v in attrs.items()})


def points(p):
    return " ".join(f"{x:.1f},{y:.1f}" for x, y in p)


class Section:
    def __init__(self, title, description):
        self.root = ET.Element("svg", xmlns=NS, width="960", height="540", viewBox="0 0 960 540")
        node(self.root, "title").text = title
        node(self.root, "desc").text = description
        node(self.root, "rect", id="paper", width=960, height=540, fill="paper")
        self.g = node(self.root, "g", fill="none")
        self.labels = ET.Element("g", {"id": "labels", "font-family": "DejaVu Sans, sans-serif",
                                       "font-weight": "400", "text-anchor": "middle"})

    def svg(self, palette, explained=False):
        root = deepcopy(self.root)
        if explained:
            root.append(deepcopy(self.labels))
        for part in root.iter():
            for key in ("stroke", "fill"):
                token = part.get(key)
                if token and token != "none":
                    part.set(key, palette[token])
        ET.indent(root)
        return ET.tostring(root, encoding="utf-8")

    def line(self, d, paint="muted", width=1.6, opacity=1, **attrs):
        node(self.g, "path", d=d, stroke=paint, stroke_width=width, opacity=opacity, **attrs)

    def label(self, x, y, words, end, start=None):
        start = x if start is None else start
        leader = [(start, y+(17 if y < 270 else -40)), end]
        node(self.labels, "polyline", points=points(leader), stroke="muted",
             stroke_width=1.6, fill="none")
        node(self.labels, "circle", cx=end[0], cy=end[1], r=3, fill="ink")
        node(self.labels, "text", x=x, y=y, font_size=37, fill="ink").text = words

    def motion(self, d, x, y, angle):
        # The arrow ends on the path. The head projects backwards along its tangent.
        a = math.radians(angle)
        t = np.array([math.cos(a), math.sin(a)])
        n = np.array([-t[1], t[0]])
        end = np.array([x, y])
        self.line(d, "orange", 3.5)
        node(self.g, "polygon", points=points([end, end-19*t+8*n, end-15*t, end-19*t-8*n]),
             fill="orange")

    def hatch(self, x, y, w, h, angle=0, reverse=False):
        # Local box coordinates keep all strokes inside the section.
        group = node(self.g, "g", transform=f"translate({x:.1f} {y:.1f}) rotate({angle:.2f})")
        node(group, "rect", x=-w/2, y=-h/2, width=w, height=h, fill="panel",
             stroke="ink", stroke_width=2.4)
        a, b = w/2-1, h/2-1
        strokes = []
        for k in np.arange(-a-b+4, a+b, 8):
            lo, hi = max(-a, k-b), min(a, k+b)
            sign = -1 if reverse else 1
            strokes.append("M"+points([(lo, sign*(k-lo)), (hi, sign*(k-hi))]))
        node(group, "path", d=" ".join(strokes), stroke="muted", stroke_width=1.3, opacity=.55)

    def magnets(self, x, gap, w, h, ghost=11):
        if ghost:
            self.line(f"M{x} {270-gap} a{ghost} {gap} 0 0 1 0 {2*gap}", "muted", 1.4, .36)
        for sign in (-1, 1):
            self.hatch(x, 270+sign*(gap+h/2), w, h, reverse=h > 60)

    def cloud(self, x, y, a, b, strength=.035):
        for f in np.linspace(1, .04, 28):
            node(self.g, "ellipse", cx=x, cy=y, rx=round(a*f, 2), ry=round(b*f, 2),
                 fill="blue", opacity=strength)

    def tube(self, edge):
        # edge(x) is an upper or lower half of the same closed section.
        for f in np.linspace(1, .045, 20):
            node(self.g, "path", d=edge(f)+" "+edge(-f, True)+"Z", fill="blue", opacity=.022)
        for sign in (-1, 1):
            for radius, paint, weight, alpha in [(1.28, "muted", 1.8, .8),
                                                (1, "blue", 1.6, .78), (.55, "muted", 1.4, .5)]:
                self.line(edge(radius*sign), paint, weight, alpha)

    def plug(self, x, a=44, b=38):
        self.cloud(x, 270, a, b)
        node(self.g, "ellipse", cx=x, cy=270, rx=a*.72, ry=b*.72, stroke="blue",
             stroke_width=1.4, stroke_dasharray="5 4", opacity=.8)


def envelope(stations):
    """Piecewise cubics with horizontal tangents at the plug and throat extrema."""
    def edge(f, reverse=False):
        p = stations[::-1] if reverse else stations
        y = lambda r: 270-round(f*r, 1)
        parts = [("L" if reverse else "M")+f"{p[0][0]} {y(p[0][1])}"]
        for (x, r), (xx, rr) in zip(p, p[1:]):
            if r == rr:
                parts.append(f"H{xx}")
            else:
                dx = round(.43*(xx-x))
                parts.append(f"C{x+dx} {y(r)} {xx-dx} {y(rr)} {xx} {y(rr)}")
        return " ".join(parts)
    return edge


def tandem():
    c = Section("Tandem mirror", "Two particle beams feed dense end plugs. "
                "A fuel ion passes a magnetic pinch and turns back inside the right plug.")
    c.line("M38 270H922", "muted", 1.2, .47, stroke_dasharray="16 6 2 6")
    left = [(42, 32), (86, 18), (148, 44), (234, 17), (306, 48)]
    c.tube(envelope(left+[(960-x, r) for x, r in reversed(left)]))
    for x in (148, 812):
        c.plug(x)
    for x in (306, 374, 442, 518, 586, 654):
        c.magnets(x, 76, 24, 26)
    for x in (86, 874):
        c.magnets(x, 44, 28, 52)
    for x in (234, 726):
        c.magnets(x, 38, 44, 76, 9)
    for direction in (1, -1):
        transform = "translate(0 0)" if direction == 1 else "translate(960 0) scale(-1 1)"
        c.line("M126 134L148 262", "green", 17, .16, transform=transform)
        c.line("M126 134L148 262 M131 196L138 205L142 194", "green", 2.3, transform=transform)
        c.line("M120 135L142 262 M132 133L154 262", "green", 1.4, .67, transform=transform)
        c.line("M114 137L139 131L136 118L111 124Z", "ink", 2, fill="panel", transform=transform)
    c.motion("M384 259H668C696 259 706 263 726 263S774 261 796 261 "
             "C813 261 813 279 796 279C774 279 756 277 726 277S696 281 668 281H464",
             464, 281, 180)
    c.label(151, 65, "Particle beam", (126, 122), 126)
    c.label(442, 65, "Ring magnets", (442, 168))
    c.label(744, 65, "Pinch magnet", (726, 156), 726)
    c.label(148, 497, "Electric plug", (148, 296))
    c.label(408, 497, "Hot fuel", (408, 303))
    c.label(697, 497, "Fuel turns back", (620, 284), 620)
    return c


def drakon():
    # T-312 supplies the reference semicircles and their moving frame.
    if __package__:
        from . import t312_return_geometry as bend
    else:
        import t312_return_geometry as bend
    c = Section("Compensated bends", "Projected section through two straight legs. "
                "A particle travels around three successive half-turns into the other leg.")
    g = bend.geometry()
    basis = np.column_stack([bend.E3, g["D"]/np.linalg.norm(g["D"])])
    def xy(s):
        return (bend.frame(s)[0].T-g["P2"]/2)@basis*3.92+[480, 270]
    s = np.concatenate([np.linspace(seg["s0"], seg["s0"]+seg["L"],
                                    29 if seg["kind"] == "arc" else 11, endpoint=False)
                        for seg in g["segs"]])
    p = xy(s)
    tangent = xy(s+.01)-xy(s-.01)
    n = np.column_stack((-tangent[:, 1], tangent[:, 0]))/np.linalg.norm(tangent, axis=1)[:, None]
    radius = (17/np.sqrt(bend.axis(s)["b"]))[:, None]
    for sign in (1, -1):
        edge = p+sign*n*radius
        for gap in (6, 11):
            c.line("M"+points(edge+sign*n*gap)+"Z", "ink", 1.5 if gap == 6 else 2.3)
        c.line("M"+points(edge)+"Z", "blue", 1.5)
    for width in (17, 12, 7):
        c.line("M"+points(p)+"Z", "blue", width, .09)
    c.line("M"+points(p)+"Z", "muted", 1.3, .85, stroke_dasharray="18 5 3 5")
    stations = np.r_[(np.arange(3)+.5)*bend.LA, bend.LB+np.linspace(14, bend.L_STRAIGHT-14, 9)]
    for t in np.r_[stations, stations+bend.TOTAL/2]:
        a, b, d = xy([t-.05, t, t+.05])
        angle = math.atan2(*(d-a)[::-1])
        normal = np.array([-math.sin(angle), math.cos(angle)])
        r = 17/math.sqrt(bend.axis([t])["b"][0])
        for side in (-1, 1):
            in_bend = r < 14
            centre = b+normal*side*(r+(20 if in_bend else 23))
            c.hatch(*centre, 16 if in_bend else 21, 10 if in_bend else 15, math.degrees(angle))
    loop = xy(np.r_[-74, np.linspace(0, bend.LB, 100), bend.LB+80])
    c.motion("M"+points(loop), *loop[-1], 180)
    c.label(247, 60, "Straight leg", (291, 146), 291)
    c.label(674, 60, "Ring magnets", (631, 105), 631)
    c.label(164, 510, "Return bend", (82, 347), 82)
    c.label(657, 510, "Fuel path", (668, 397), 668)
    return c


def reversed_field():
    c = Section("Field-reversed configuration", "Field lines close inside a long plasma "
                "and pass around it outside. The centre is free of hardware.")
    c.cloud(480, 270, 337, 115, .017)
    node(c.g, "ellipse", cx=480, cy=270, rx=337, ry=115, fill="blue", fill_opacity=.1,
         stroke="blue", stroke_width=1.9)
    for x in range(200, 761, 80):
        c.magnets(x, 150, 34, 27, 13)
    for sign in (-1, 1):
        # Hill flux r²(r² + z² − 1). The outer levels are a schematic continuation.
        for level in (.13, .46, -.034, -.104, -.18):
            if level < 0:
                z = np.sqrt(1-2*np.sqrt(-level))*np.sin(np.linspace(-np.pi/2, np.pi/2, 54))
            else:
                z = np.linspace(-1.3, 1.3, 94)
            mid = (1-z*z)/2
            delta = np.sqrt(np.maximum(0, mid*mid+level))
            r = np.sqrt(mid+delta)
            if level < 0:
                z, r = np.r_[z, z[::-1]], np.r_[r, np.sqrt(mid-delta)[::-1]]
            curve = np.column_stack((480+337*z, 270+sign*115*r))
            c.line("M"+points(curve), "muted" if level > 0 else "blue", 1.9, .84)
            if sign < 0 and level == .13:
                outside = curve[6]
            if sign > 0 and level == -.104:
                inside = curve[42]
            if sign < 0 and level == -.104:
                track = curve[15:81]
                c.motion("M"+points(track), *track[-1], 180)
    c.label(165, 60, "Open field", outside, outside[0])
    c.label(572, 60, "Ring magnets", (600, 94), 600)
    c.label(283, 516, "Hot plasma", (320, 275), 320)
    c.label(674, 516, "Closed loops", inside, inside[0])
    return c


def oval(c, x, y, a, b, colour="blue", w=1.8, **attrs):
    node(c.g, "ellipse", cx=x, cy=y, rx=a, ry=b, stroke=colour, stroke_width=w, **attrs)


def dipole():
    if __package__:
        from .dipole_section import drawing
    else:
        from dipole_section import drawing
    return drawing()


def ash():
    c = Section("Helium ash", "Fresh fuel and cooled helium share one magnetic tube. "
                "A doubly charged helium ion turns back at the same plug as the fuel.")
    c.tube(envelope([(45, 108), (442, 108), (650, 28), (777, 68), (886, 28), (922, 33)]))
    c.plug(777, 63, 55)
    for x in (102, 227, 352, 477):
        c.magnets(x, 148, 34, 31, 16)
    c.magnets(650, 52, 52, 88)
    c.magnets(886, 54, 35, 63)
    # One or two charge marks identify the ions, without a numerical legend.
    def ion(x, y, helium):
        r = 17 if helium else 12
        paint = "orange" if helium else "green"
        node(c.g, "circle", cx=x, cy=y, r=r, fill="paper", stroke=paint, stroke_width=2.4)
        for dx in ((-6, 6) if helium else (0,)):
            c.line(f"M{x+dx-4} {y}h8M{x+dx} {y-4}v8", paint, 2)
    for xy in [(98, 218), (205, 284), (156, 338), (277, 212), (327, 329), (451, 339)]:
        ion(*xy, False)
    for xy in [(146, 262), (220, 343), (269, 263), (361, 212), (433, 202), (501, 226),
               (392, 351), (494, 320), (320, 274), (196, 210)]:
        ion(*xy, True)
    c.motion("M362 254H482C557 254 593 259 650 259S720 250 746 250 "
             "C783 250 783 290 746 290C720 290 700 281 650 281S557 298 478 298H350",
             350, 298, 180)
    ion(561, 257, True)
    c.label(127, 59, "Fresh fuel", (98, 206), 61)
    c.label(396, 59, "Ring magnets", (352, 91), 352)
    c.label(690, 59, "Double charge", (561, 240), 561)
    c.label(213, 511, "Helium ash", (220, 360), 161)
    c.label(765, 511, "Electric plug", (777, 310), 777)
    return c


SECTIONS = {
    "tandem-mirror": tandem,
    "compensated-bend-mirror": drakon,
    "field-reversed-configuration": reversed_field,
    "levitated-dipole": dipole,
    "helium-ash": ash,
}


BATCHES = {1: SECTIONS.copy()}


def centrifugal():
    c = Section("Centrifugal mirror", "A hollow tube of fuel spins around its empty bore and narrows towards a collector.")
    c.tube(envelope([(225, 108), (467, 108), (728, 24), (849, 24)]))
    for s in (-1, 1):
        c.line(f"M225 {270+s*66}H467 C595 {270+s*66} 630 {270+s*12} 728 {270+s*12}H849", "blue")
    for x in (330, 430):
        c.magnets(x, 147, 31, 29)
    c.magnets(728, 49, 53, 93)
    c.hatch(867, 270, 32, 145)
    oval(c, 225, 270, 91, 108, fill="panel")
    for r in range(55, 91, 3):
        oval(c, 225, 270, r, r*1.19, w=3, opacity=.34)
    oval(c, 225, 270, 55, 66, fill="paper")
    c.motion("M152 270A73 88 0 1 1 225 358", 225, 358, 180)
    c.label(177, 61, "Spinning fuel", (219, 181), 219)
    c.label(694, 61, "Neck magnet", (728, 128), 728)
    c.label(175, 506, "Empty centre", (188, 280), 127)
    c.label(820, 506, "Collector", (867, 341), 867)
    return c


def multiple():
    c = Section("Multiple mirror", "An ion turns back between successive magnetic constrictions.")
    left = [(40, 52), (92, 23), (159, 72), (226, 23), (293, 72), (360, 23)]
    c.tube(envelope(left+[(480, 104)]+[(960-x, r) for x, r in reversed(left)]))
    for x in (92, 226, 360, 600, 734, 868):
        c.magnets(x, 45, 37, 74)
    c.motion("M402 258H597L669 230Q715 240 709 264L663 308L607 284H468", 468, 284, 180)
    c.label(226, 62, "Ring magnets", (226, 151))
    c.label(687, 62, "Bouncing ion", (669, 230), 669)
    c.label(244, 507, "Narrow throat", (226, 293), 182)
    c.label(535, 507, "Hot fuel", (494, 328), 494)
    return c


def conduit(c, edge):
    # Trace the two sides of each tube as parallel arcs about its centreline.
    for r, paint, w in [(28, "ink", 2), (22, "muted", 1.5), (17, "blue", 1.5)]:
        for sign in (-1, 1):
            c.line(edge(sign*r), paint, w)
    for w in (17, 11, 6):
        c.line(edge(0), "blue", w, .15, stroke_linecap="butt")


def winding(c, x, y, angle, a=12, b=40):
    oval(c, x, y, a, b, "muted", opacity=.48, transform=f"rotate({angle} {x} {y})")
    for s in (-1, 1):
        t = math.radians(angle)
        c.hatch(x-s*b*math.sin(t), y+s*b*math.cos(t), 22, 13, angle)


def eight():
    c = Section("Figure-eight mirror", "One straight tube passes over the other. The end bends return escaping fuel to the opposite leg.")
    # Two tangents to equal circles. The upper leg masks the lower one.
    r, offset = 104, 292
    a = math.asin(r/offset)

    def outline(k):
        l, h = r+k, r-k
        left, right = 480-offset+l*math.sin(a), 480+offset-h*math.sin(a)
        ly, ry = l*math.cos(a), h*math.cos(a)
        return (f"M{left} {270-ly}L{right} {270+ry} A{h} {h} 0 1 0 {right} {270-ry}"
                f"L{left} {270+ly} A{l} {l} 0 1 1 {left} {270-ly}Z")

    conduit(c, outline)
    dy = 110*math.tan(a)

    def bridge(k):
        y = 270+k/math.cos(a)
        return f"M370 {y+dy}L590 {y-dy}"

    node(c.g, "path", d=bridge(36)+f"L590 {270-dy-36/math.cos(a)}L370 {270+dy-36/math.cos(a)}Z", fill="paper")
    conduit(c, bridge)
    right = 480+offset-r*math.sin(a)
    upper, lower = 270-r*math.cos(a), 270+r*math.cos(a)
    for sign in (-1, 1):
        for side in (-1, 1):
            winding(c, 480+side*184, 270+sign*184*math.tan(a), side*sign*math.degrees(a))
        winding(c, 480+sign*(offset+r), 270, 90)
    c.motion(f"M589 {270+109*math.tan(a)}L{right} {lower} A104 104 0 1 0 {right} {upper}L589 {270-109*math.tan(a)}",
             589, 270-109*math.tan(a), 180-math.degrees(a))
    c.label(252, 56, "Ring magnets", (310, 163), 310)
    c.label(774, 56, "Return path", (772, 166), 772)
    c.label(171, 508, "Opposite bend", (188, 374), 188)
    c.label(520, 508, "Upper leg", (480, 270), 480)
    return c


def linked():
    c = Section("Linked mirrors", "Round magnets line the two straights. Twisting oval magnets steer fuel through the bends.")
    def outline(k):
        r = 110+k
        return f"M225 {270-r}H735A{r} {r} 0 0 1 735 {270+r}H225A{r} {r} 0 0 1 225 {270-r}Z"

    conduit(c, outline)
    for y in (160, 380):
        for x in (283, 369, 591, 677):
            winding(c, x, y, 0, 18)
    for side in (-1, 1):
        for sign in (-1, 1):
            x, y = 480+side*333, 270+sign*78
            winding(c, x, y, -sign*side*61, 16, 59)
            c.line("M-13 -34 A16 59 0 0 1 13 -34 M13 34 A16 59 0 0 1 -13 34", "ink", 2,
                   transform=f"translate({x} {y}) rotate({-sign*side*61})")
    c.motion("M460 160H735A110 110 0 0 1 735 380H428", 428, 380, 180)
    c.label(254, 58, "Round magnets", (283, 114), 283)
    c.label(739, 58, "Twisted coils", (864, 163), 864)
    c.label(291, 512, "Straight leg", (326, 380), 326)
    c.label(698, 512, "Return path", (725, 383), 725)
    return c


def bubble():
    c = Section("Diamagnetic mirror", "The hot core pushes field lines into a narrow shell. Both ends remain open.")
    edge = envelope([(47, 19), (157, 19), (340, 104), (620, 104), (803, 19), (913, 19)])
    c.cloud(480, 270, 308, 104, .019)
    node(c.g, "path", d=edge(1)+" "+edge(-1, True)+"Z", fill="blue", opacity=.13)
    for s in (-1, 1):
        for i in range(5):
            outline = envelope([(47, 19+i*8), (157, 19+i*8), (340, 104+i*8),
                                (620, 104+i*8), (803, 19+i*8), (913, 19+i*8)])
            c.line(outline(s), "muted" if i else "blue", 1.8)
    for x in (144, 816):
        c.magnets(x, 65, 46, 73)
    for x in (362, 598):
        c.magnets(x, 146, 34, 26, 0)
    c.motion("M480 260V164", 480, 164, -90)
    c.label(164, 58, "End magnets", (144, 132), 144)
    c.label(595, 58, "Magnetic shell", (539, 144), 539)
    c.label(365, 512, "Field-free core", (436, 307), 436)
    c.label(830, 512, "Exit", (875, 284), 875)
    return c


def boron():
    c = Section("Proton–boron mirror", "A fast helium nucleus excites waves in the fuel inside an open mirror.")
    c.tube(envelope([(46, 46), (157, 23), (368, 96), (592, 96), (803, 23), (914, 46)]))
    for x in (157, 803):
        c.magnets(x, 50, 46, 82)
    for x in (355, 475, 595):
        c.magnets(x, 138, 39, 31)
    oval(c, 304, 270, 18, 18, "orange", 2.4, fill="panel")
    for x in (298, 310):
        c.line(f"M{x-4} 270h8M{x} 266v8", "orange", 2)
    x = np.linspace(322, 692, 241)
    y = 270-51*np.sin((x-322)*6*np.pi/370)*np.sin((x-322)*np.pi/370)
    c.motion("M"+points(zip(x, y))+"H754", 754, 270, 0)
    c.label(190, 60, "Fast helium", (304, 252), 304)
    c.label(675, 60, "Pinch magnet", (803, 138), 803)
    c.label(267, 506, "Proton–boron fuel", (269, 296), 269)
    c.label(672, 506, "Plasma waves", (534, 318), 534)
    return c


def merging():
    c = Section("Merging plasma rings", "Two magnetised rings race into a central gap, where they merge before compression.")
    for x in (247, 713):
        c.cloud(x, 270, 157, 89, .022)
        oval(c, x, 270, 157, 89)
        for sign in (-1, 1):
            for a in (74, 115):
                oval(c, x, 270+sign*44, a, a*.26)
    for x in (345, 480, 615):
        c.magnets(x, 125, 50, 35)
    for y in (164, 376):
        c.line(f"M63 {y}H897")
    c.motion("M272 270H463", 463, 270, 0)
    c.motion("M688 270H497", 497, 270, 180)
    c.label(190, 56, "Incoming ring", (198, 186), 198)
    c.label(615, 56, "Magnets", (615, 111))
    c.label(480, 511, "Merge zone", (480, 287), 547)
    return c


def tormac():
    c = Section("Tormac", "The open magnetic skin around a closed core leads out through two cusps.")
    c.cloud(480, 270, 250, 123, .022)
    for a in (130, 194, 250):
        oval(c, 480, 270, a, a*.49)
    for sign in (-1, 1):
        for i in range(3):
            a, b, y = 270+sign*(94+i*24), 270+sign*(16+i*14), 270+sign*(138+i*14)
            d = f"M50 {a} Q149 {b} 201 {b} C273 {b} 235 {y} 480 {y} S687 {b} 759 {b} Q811 {b} 910 {a}"
            c.line(d, "muted", 1.8)
            if i == 1 and sign == -1:
                c.motion(f"M480 {y} C725 {y} 687 {b} 759 {b} Q811 {b} 910 {a}", 910, a, -42)
    c.label(177, 56, "Magnetic skin", (328, 147), 300)
    c.label(763, 56, "Leak", (810, 228), 810)
    c.label(182, 517, "Cusp", (201, 286), 201)
    c.label(626, 517, "Closed core", (573, 301), 573)
    return c


BATCH2 = {
    "centrifugal-mirror": centrifugal,
    "multiple-mirror": multiple,
    "figure-eight-mirror": eight,
    "linked-mirrors": linked,
    "diamagnetic-mirror": bubble,
    "proton-boron-mirror": boron,
    "pulsed-merging-frc": merging,
    "tormac": tormac,
}
SECTIONS.update(BATCH2)
BATCHES[2]=BATCH2


def ring(c, x, y, a, b, thickness):
    """Projected annulus with a clear bore and increasing central tint."""
    for s in (-1, 1):
        oval(c, x, y, a+s*thickness, b+s*thickness)
    for delta in range(-thickness+2, thickness, 3):
        oval(c, x, y, a+delta, b+delta, w=3.2, opacity=round(.08+.38*(1-abs(delta)/thickness), 3))


def rfp():
    c = Section("Reversed-field pinch", "The field runs in opposite directions at the core and near the wall of a plasma ring.")
    ring(c, 480, 270, 307, 103, 47)
    for r in (54, 62):
        oval(c, 480, 270, 307+r, 103+r, "ink", 1.8)
    for r in (0, 33, -28):
        oval(c, 480, 270, 307+r, 103+r, "muted")
    c.motion("M245 203.7A307 103 0 0 1 715 203.7", 715, 203.7, 22)
    c.motion("M740 182.4A340 136 0 0 0 220 182.4", 220, 182.4, 155)
    c.label(248, 59, "Edge field", (277, 161), 277)
    c.label(707, 59, "Core field", (669, 189), 669)
    c.label(237, 509, "Wall", (241, 391), 241)
    c.label(696, 509, "Plasma ring", (659, 353), 659)
    return c


def spheromak():
    c = Section("Spheromak", "A plasma gun forms a compact magnetic ring inside a shell of liquid metal.")
    for a, b in [(287, 163), (260, 139)]:
        oval(c, 548, 270, a, b, "ink", 2.4, fill="muted" if a == 287 else "paper",
             fill_opacity=.36 if a == 287 else 1)
    ring(c, 548, 270, 185, 70, 39)
    oval(c, 548, 270, 185, 70, "muted")
    c.motion("M363 270A185 70 0 1 1 548 340", 548, 340, 180)
    c.line("M90 242H192L235 252H298V288H235L192 298H90Z", "ink", 2.4, fill="panel")
    c.line("M90 262H298M90 278H298", "blue", 2)
    c.label(150, 62, "Plasma gun", (144, 242), 144)
    c.label(668, 62, "Metal shell", (663, 133), 663)
    c.label(276, 510, "Plasma ring", (388, 301), 252)
    c.label(721, 510, "Internal field", (652, 328), 652)
    return c


def post():
    c = Section("Plasma centre post", "A current runs down a plasma column through a ring of burning fuel.")
    for x in (281, 679):
        c.cloud(x, 270, 147, 110)
        for r in (65, 110, 147):
            oval(c, x, 270, r, r*.75)
    for y in (190, 270, 350):
        c.line(f"M140 {y}a340 54 0 0 1 680 0", "muted", 1.6, .6, stroke_dasharray="8 6")
    for half in range(36, 0, -3):
        node(c.g, "rect", x=480-half, y=102, width=2*half, height=336, fill="blue", opacity=.07)
    c.line("M444 102V438M516 102V438", "blue", 2)
    for y in (190, 270, 350):
        c.line(f"M140 {y}a340 54 0 0 0 680 0", "muted", 1.7)
    c.motion("M480 119V418", 480, 418, 90)
    c.label(229, 60, "Burning ring", (281, 205), 281)
    c.label(684, 60, "Plasma post", (514, 117), 605)
    c.label(285, 506, "Wrapping field", (317, 397), 317)
    c.label(649, 506, "Current", (480, 418), 597)
    return c


def axial(c, left, right, radius):
    c.tube(envelope([(left, radius), (right, radius)]))


def squeeze(c, x, a, b):
    for sign in (-1, 1):
        c.motion(f"M{x} {270+sign*a}V{270+sign*b}", x, 270+sign*b, -90*sign)


def extrap():
    c = Section("EXTRAP", "External rods steady a thin column of plasma pinched by its current.")
    axial(c, 120, 840, 33)
    for y in (143, 397):
        c.hatch(480, y, 763, 28)
    for x in (224, 326, 634, 736):
        oval(c, x, 270, 23, 86, "muted")
    squeeze(c, 480, 100, 38)
    c.line("M172 270H781", "green", 2.6, stroke_dasharray="16 6")
    c.label(206, 60, "External rods", (218, 130), 218)
    c.label(713, 60, "Pinching field", (736, 184), 827)
    c.label(241, 506, "Axial current", (272, 270), 272)
    c.label(700, 506, "Pinched plasma", (682, 298), 682)
    return c


def theta():
    c = Section("Theta pinch", "The magnetic field presses in from the sides. Moving pistons cap the ends of the hot column.")
    axial(c, 197, 763, 79)
    for x in (280, 377, 583, 680):
        c.magnets(x, 120, 39, 42)
    for sign in (-1, 1):
        c.hatch(480+sign*338, 270, 78, 234)
        c.line(f"M{480+sign*291} 154V386", "green", 14, .6)
    squeeze(c, 480, 153, 65)
    c.label(196, 56, "Moving piston", (140, 153), 140)
    c.label(724, 56, "Ring magnets", (680, 110), 680)
    c.label(185, 510, "Frozen face", (189, 382), 189)
    c.label(649, 510, "Hot plasma", (531, 324), 531)
    return c


def shear():
    c = Section("Sheared-flow pinch", "Plasma flows at different speeds in layers along a column carrying electric current.")
    axial(c, 117, 843, 91)
    for x in (177, 780):
        oval(c, x, 270, 37, 150, "muted")
    for y in (208, 249, 291, 332):
        c.line(f"M117 {y}H843", "blue", 1.4, .7)
    for y, end in [(228, 419), (270, 716), (312, 419)]:
        c.motion(f"M259 {y}H{end}", end, y, 0)
    c.label(211, 58, "Pinching field", (177, 120), 177)
    c.label(678, 58, "Plasma layers", (658, 207), 658)
    c.label(293, 510, "Slower flow", (333, 312), 333)
    c.label(685, 510, "Faster flow", (629, 270), 629)
    return c


def liner():
    c = Section("Magnetised liner", "A laser preheats the fuel and a metal cylinder closes on the fuel and its magnetic field.")
    axial(c, 208, 752, 76)
    for y in (148, 392):
        c.hatch(480, y, 545, 43)
    squeeze(c, 480, 97, 42)
    c.line("M64 259L480 268V272L64 281Z", "green", 1.6, fill="green", fill_opacity=.42)
    c.label(258, 58, "Metal liner", (270, 126), 270)
    c.label(726, 58, "Trapped field", (703, 194), 703)
    c.label(173, 506, "Laser preheat", (122, 277), 122)
    c.label(649, 506, "Fuel", (653, 320), 653)
    return c


def jets():
    c = Section("Plasma jets and polar losses", "Jets converge on a fuel target. A separate section shows the poles of a related spherical shell.")
    for k in range(8):
        a = k*np.pi/4
        u = np.array([np.cos(a), np.sin(a)])
        v = np.array([-u[1], u[0]])
        p = np.array([242, 270])
        corners = [p+d*u+b*v for d, b in [(175, -27), (99, -14), (99, 14), (175, 27)]]
        c.line("M"+points(corners)+"Z", "blue", 1.5, fill="blue", fill_opacity=.19)
    for r in (82, 91):
        oval(c, 242, 270, r, r)
    for sign in (-1, 1):
        c.motion(f"M{242+sign*167} 270H{242+sign*73}", 242+sign*73, 270, 90+sign*90)
    c.cloud(242, 270, 56, 56)
    oval(c, 242, 270, 56, 56)
    c.line("M469 94V446", "muted", 1.4, .52, stroke_dasharray="8 8")
    c.cloud(702, 270, 145, 145)
    for r in (128, 144):
        oval(c, 702, 270, r, r)
    for z in (-120, -90, -45, 0, 45, 90, 120):
        a = math.sqrt(144**2-z**2)
        oval(c, 702, 270+z, a, a*.14, "muted")
    for y in (126, 414):
        oval(c, 702, y, 13, 6, "orange", 2, fill="paper")
    c.label(229, 57, "Plasma jets", (242, 108), 242)
    c.label(709, 57, "Magnetic pole", (702, 126), 702)
    c.label(222, 511, "Fuel core", (242, 299), 242)
    c.label(710, 511, "Weak spot", (702, 414), 702)
    return c


def stellarator():
    c = Section("Stellarator", "External coils shape a twisted magnetic ring. One path remains inside and another drifts out.")
    def trace(t, r=0):
        return np.column_stack((480+(313+r)*np.cos(t), 270+(105+r)*np.sin(t)+18*np.sin(4*t)*np.sin(t)**2))

    t = np.linspace(0, 2*np.pi, 139)
    for r in (-35, -24, 24, 35):
        c.line("M"+points(trace(t, r)), "blue" if abs(r) == 24 else "muted")
    for w in (17, 11, 6):
        c.line("M"+points(trace(t)), "blue", w, .16)
    for angle in (0, 48, 117, 141, 180, 225, 255, 287, 321):
        b = math.radians(angle)
        x, y = trace(np.array([b]))[0]
        slope = 105*math.cos(b)+72*math.cos(4*b)*math.sin(b)**2+18*math.sin(4*b)*math.sin(2*b)
        tangent = math.atan2(slope, -313*math.sin(b))
        angle_on_page = math.degrees(tangent)+12*math.sin(3*b)
        winding(c, round(x), round(y), angle_on_page, 14, 52)
        if angle == 255:
            magnet = (x+52*math.sin(math.radians(angle_on_page)),
                      y-52*math.cos(math.radians(angle_on_page)))
    t = np.linspace(np.pi, 2*np.pi, 131)
    xy = trace(t, 13*np.sin(10*t))
    c.motion("M"+points(xy), 793, 270, 39)
    confined = xy[87]
    t = np.linspace(.25, np.pi/2, 81)
    xy = trace(t, 75*(t/t[-1])**5)
    c.motion("M"+points(xy), 480, 450, 142)
    c.label(263, 57, "External coils", magnet, 370)
    c.label(712, 57, "Confined orbit", confined, 631)
    c.label(200, 513, "Field region", (244, 335), 244)
    c.label(708, 513, "Escaping orbit", (480, 450), 584)
    return c


def nucleus(c, x, y, r, paint="blue"):
    oval(c, x, y, r, r, paint, 2.4, fill="panel")
    oval(c, x, y, r*.83, r*.83, paint, 1.4, fill=paint, fill_opacity=.26)


def spin():
    c = Section("Spin alignment", "Two fuel nuclei have matching spin directions. Fusion favours helium emission across the field.")
    for y in (159, 212, 270, 328, 381):
        c.line(f"M66 {y}H894")
    for x in (129, 831):
        c.magnets(x, 130, 49, 42)
    for x in (324, 636):
        nucleus(c, x, 270, 48)
        c.motion(f"M{x-32} 270H{x+32}", x+32, 270, 0)
    nucleus(c, 480, 270, 19, "green")
    c.line("M377 270H458M502 270H583", "green", 2.6, stroke_dasharray="8 5")
    c.motion("M480 247V156", 480, 156, -90)
    nucleus(c, 480, 125, 26, "orange")
    c.label(192, 55, "Ring magnets", (129, 99), 129)
    c.label(671, 55, "Fast helium", (492, 103), 573)
    c.label(273, 509, "Aligned spins", (324, 270), 324)
    c.label(688, 509, "Fusion", (480, 286), 637)
    return c


BATCH3 = {
    "reversed-field-pinch": rfp,
    "spheromak": spheromak,
    "plasma-centre-post": post,
    "extrap-pinch": extrap,
    "theta-pinch": theta,
    "sheared-flow-z-pinch": shear,
    "magnetised-liners-and-maglif": liner,
    "plasma-jet-targets": jets,
    "stellarator": stellarator,
    "spin-polarised-fuel": spin,
}
SECTIONS.update(BATCH3)
BATCHES[3]=BATCH3


def charge(c, x, y, sign=1, r=16, colour="orange"):
    oval(c, x, y, r, r, colour, 2.2, fill="paper")
    if sign:
        c.line(f"M{x-7} {y}h14", colour, 2.4)
    if sign > 0:
        c.line(f"M{x} {y-7}v14", colour, 2.4)


def cycles(c, d, x, y, angle):
    """Small open direction mark on a secondary material flow."""
    c.line(d, "green", 2.4)
    c.line("M-12 -6L0 0L-12 6", "green", 2.4, transform=f"translate({x} {y}) rotate({angle})")


def dd():
    c = Section("Deuterium cycles", "Deuterium breeds helium-3 and tritium. Tritium can return to burn, go to storage for decay or leave as a product.")
    c.cloud(205, 265, 137, 99)
    oval(c, 205, 265, 137, 99)
    for x, y in ((157, 257), (208, 284), (235, 236)):
        nucleus(c, x, y, 18)
    cycles(c, "M297 194Q344 132 440 132", 440, 132, 0)
    nucleus(c, 466, 132, 24, "green")
    c.motion("M466 159C466 228 399 238 340 238", 340, 238, 180)
    cycles(c, "M341 284H524", 524, 284, 0)
    nucleus(c, 553, 284, 26)
    cycles(c, "M553 313V392H366Q309 392 286 347", 286, 347, -117)
    cycles(c, "M583 284H877", 877, 284, 0)
    cycles(c, "M577 265L693 163", 693, 163, -41)
    c.line("M694 98H842V163H694Z", "ink", 2.4, fill="panel")
    for x in (732, 768, 804):
        nucleus(c, x, 130, 13, "green")
    cycles(c, "M694 132H495", 495, 132, 180)
    c.label(158, 58, "Deuterium", (178, 198), 178)
    c.label(464, 58, "Helium-3", (466, 108), 466)
    c.label(767, 58, "Decay store", (767, 98))
    c.label(235, 507, "Burn now", (341, 388), 283)
    c.label(595, 507, "Tritium", (571, 302), 598)
    c.label(796, 507, "Export", (855, 284), 855)
    return c


def alternatives():
    c = Section("Fuel pairs", "Two proton and lithium pairs, deuterium and lithium, helium-3 with itself and protons with boron. A neutron and charged helium illustrate different products.")
    # Distinguish the two lithium isotopes with six and seven constituents.
    def cluster(x, y, count):
        if count < 4:
            coords = [(0, 0)] if count == 1 else [(-10, 0), (10, 0)] if count == 2 else [(0, -11), (-11, 8), (11, 8)]
        else:
            coords = [(24*math.cos(t), 24*math.sin(t)) for t in np.arange(6)*math.pi/3]
            if count == 7:
                coords += [(0, 0)]
            if count == 11:
                coords = [(34*math.cos(t), 34*math.sin(t)) for t in np.arange(8)*math.pi/4]+[(0, -11), (-11, 8), (11, 8)]
        for dx, dy in coords:
            nucleus(c, round(x+dx), round(y+dy), 11)

    for x, y, a, b in [(104, 154, 1, 6), (270, 154, 1, 7), (205, 387, 2, 6),
                        (491, 154, 3, 3), (778, 154, 1, 11)]:
        cluster(x-41, y, a)
        cluster(x+41, y, b)
        c.line(f"M{x-16} {y}h11m-5 -5l5 5 -5 5", "muted", 1.7)
    c.line("M337 180L416 258M280 365L416 278", "muted", 2, stroke_dasharray="7 6")
    charge(c, 430, 270, 0, 16, "muted")
    c.line("M618 90V448", "muted", 1.5, .6)
    c.motion("M778 214V331", 778, 331, 90)
    for x, y in ((729, 378), (778, 358), (827, 378)):
        oval(c, x, y, 21, 21, "orange", 2.4, fill="paper")
        for dx in (-8, 8):
            c.line(f"M{x+dx-5} {y}h10M{x+dx} {y-5}v10", "orange", 2.2)
    c.label(184, 55, "Proton–lithium", (144, 129), 144)
    c.label(480, 55, "Helium-3 pair", (450, 132), 450)
    c.label(784, 55, "Proton–boron", (819, 109), 819)
    c.label(193, 514, "Deuterium–lithium", (244, 413), 244)
    c.label(485, 514, "Neutron", (430, 286), 430)
    c.label(782, 514, "Charged helium", (823, 395), 823)
    return c


def muon():
    c = Section("Muon cycle", "A negative muon brings cold nuclei together. It can return to a new pair or remain attached to helium.")
    c.cloud(277, 254, 194, 136, .012)
    for x in (228, 326):
        nucleus(c, x, 255, 43)
    charge(c, 277, 223, -1, 15, "green")
    cycles(c, "M376 255H528", 528, 255, 0)
    nucleus(c, 588, 255, 54, "orange")
    c.motion("M588 196V181Q588 116 517 116H350Q277 116 277 202", 277, 202, 90)
    charge(c, 454, 116, -1, 15, "green")
    cycles(c, "M637 280Q684 334 744 334", 744, 334, 0)
    nucleus(c, 802, 334, 52, "orange")
    charge(c, 772, 291, -1, 15, "green")
    oval(c, 807, 159, 53, 53, "muted", 2.4)
    c.line("M807 120V159L836 175", "ink", 2.4)
    c.label(233, 56, "Cold fuel", (228, 213), 228)
    c.label(486, 56, "Free muon", (454, 101), 454)
    c.label(795, 56, "Decay clock", (807, 106), 807)
    c.label(193, 502, "Muon", (277, 238), 277)
    c.label(472, 502, "Fusion", (564, 301), 501)
    c.label(782, 502, "Stuck to helium", (772, 305), 772)
    return c


def balance():
    c = Section("Charge balance", "Positive beam ions linger at their turn. An ion and an electron leave through the narrow end.")
    c.tube(envelope([(54, 113), (439, 113), (690, 37), (897, 84)]))
    for x in (138, 311):
        c.magnets(x, 150, 44, 31)
    c.magnets(690, 60, 57, 101)
    c.motion("M140 214H385Q480 214 480 270T385 326H140", 140, 326, 180)
    for x, y in ((401, 216), (438, 227), (471, 247), (478, 280), (454, 308), (417, 321)):
        charge(c, x, y, r=13)
    for sign in (-1, 1):
        y = 270+sign*17
        c.motion(f"M539 {y}H875", 875, y, 0)
        charge(c, 801, y, -sign, 14, "orange" if sign < 0 else "green")
    c.label(193, 60, "Ring magnets", (138, 89), 138)
    c.label(490, 60, "Ion pile-up", (438, 214), 438)
    c.label(795, 60, "Escaping ion", (801, 239), 801)
    c.label(277, 503, "Turning beam", (245, 326), 245)
    c.label(749, 503, "Electron", (801, 301), 801)
    return c


def anchor():
    c = Section("Sideways stability", "Viewed end on, the plasma slips towards the wall. The anchor pushes it back.")
    for r in (163, 171, 185):
        oval(c, 480, 270, r, r, "ink", 2)
    for angle in np.arange(0, 360, 3):
        a = math.radians(angle)
        c.line("M"+points([(480+r*math.cos(t), 270+r*math.sin(t)) for r, t in
                           [(171, a), (185, a+.05)]]), "muted", 1.3)
    c.cloud(549, 270, 87, 87)
    oval(c, 549, 270, 87, 87)
    oval(c, 480, 270, 87, 87, "muted", stroke_dasharray="7 6")
    c.line("M465 270H495M480 255V285", "muted")
    c.motion("M480 243H551", 551, 243, 0)
    c.motion("M596 299H482", 482, 299, 180)
    c.label(170, 60, "End magnet", (344, 151), 215)
    c.label(462, 60, "Wall", (480, 107), 480)
    c.label(732, 60, "Shifted plasma", (569, 186), 732)
    c.label(196, 506, "Target centre", (480, 270), 215)
    c.label(741, 506, "Anchor push", (571, 299), 745)
    return c


def heat():
    c = Section("Cross-field heat", "At the edge of the hot gas, waves carry heat across the magnetic field.")
    for i in range(33):
        node(c.g, "rect", x=91, y=122, width=457-12*i, height=296, fill="blue", opacity=.017)
    for x in (387, 445, 503, 561, 619, 677):
        c.line(f"M{x} 99V441", "muted", 1.7)
    y = np.linspace(122, 418, 113)
    for i in (-1, 0, 1):
        x = 544+22*i+37*np.sin((y-122)*6*np.pi/296)
        c.line("M"+points(zip(x, y)), "blue", 2.1)
    c.motion("M214 270H862", 862, 270, 0)
    c.label(202, 59, "Hot core", (201, 167))
    c.label(672, 59, "Magnetic field", (677, 120), 677)
    c.label(317, 510, "Boundary waves", (485, 394), 440)
    c.label(759, 510, "Heat loss", (797, 270), 797)
    return c


def scatter():
    c = Section("Loss in a bend", "A collision diverts a particle from the return path into the wall of the bend.")
    def arc(k):
        r = 105+k
        return f"M112 {270-r}H638A{r} {r} 0 0 1 638 {270+r}H112"
    conduit(c, arc)
    for y in (165, 375):
        for x in (216, 374, 533):
            winding(c, x, y, 0, 16, 46)
    c.line(arc(0), "green", 2.1, stroke_dasharray="9 6")
    c.motion("M139 165H638A105 105 0 0 1 722 207L760 217", 760, 217, 15)
    nucleus(c, 722, 207, 10, "orange")
    c.label(240, 56, "Ring magnets", (216, 113), 216)
    c.label(588, 56, "Collision", (722, 207), 656)
    c.label(849, 56, "Wall hit", (760, 217), 849)
    c.label(350, 513, "Return path", (465, 375), 465)
    return c


def rebound():
    c = Section("Liner rebound", "The compressed fuel expands again as the liquid sleeve rebounds.")
    c.cloud(480, 270, 126, 126, .042)
    for r in (68, 96, 126):
        oval(c, 480, 270, r, r)
    for r in (144, 184):
        oval(c, 480, 270, r, r, "ink", 2.4)
    for r in range(148, 183, 4):
        oval(c, 480, 270, r, r, "muted", 3.5, opacity=.48)
    for s in (-1, 1):
        c.motion(f"M{480+s*191} 270H{480+s*349}", 480+s*349, 270, 90-s*90)
    c.label(224, 57, "Compressed fuel", (436, 188), 263)
    c.label(728, 57, "Liquid liner", (575, 137), 682)
    c.label(652, 508, "Rebound", (736, 270), 736)
    return c


def supply():
    c = Section("Restoring spin alignment", "Aligned fuel enters a magnetic chamber. Unburnt fuel returns to have its spins lined up again.")
    c.tube(envelope([(309, 73), (818, 73)]))
    for x in (386, 729):
        c.magnets(x, 103, 40, 39)
    c.line("M77 197H235V343H77Z", "ink", 2.4, fill="panel")
    for y in (245, 270, 295):
        cycles(c, f"M106 {y}H203", 203, y, 0)
    cycles(c, "M235 270H331", 331, 270, 0)
    for x, y, angle in [(427, 241, 0), (427, 299, 0), (519, 241, 0),
                        (519, 299, 0), (644, 241, -61), (644, 299, 128)]:
        nucleus(c, x, y, 25)
        a = math.radians(angle)
        t = np.array([math.cos(a), math.sin(a)])*17
        xy = np.array([x, y])
        cycles(c, "M"+points([xy-t, xy+t]), *(xy+t), angle)
    c.line("M582 180V360", "muted", 2, stroke_dasharray="7 5")
    c.motion("M781 270H814Q868 270 868 330V379Q868 442 806 442H214Q156 442 156 385V348", 156, 348, -90)
    c.label(172, 56, "Spin alignment", (156, 197), 156)
    c.label(491, 56, "Aligned fuel", (519, 216), 519)
    c.label(788, 56, "Magnets", (729, 128), 729)
    c.label(261, 511, "Unburnt fuel", (261, 442))
    c.label(636, 511, "Field reversal", (582, 350), 582)
    return c


def products():
    c = Section("Two routes to useful power", "A neutron reaches the blanket. A charged particle follows the widening field towards a collector.")
    c.tube(envelope([(79, 68), (411, 68), (558, 29), (862, 120)]))
    for y in (142, 398):
        c.hatch(266, y, 376, 55)
    c.magnets(558, 52, 50, 103)
    c.hatch(875, 270, 23, 283, reverse=True)
    c.motion("M201 263L337 173", 337, 173, -33)
    charge(c, 276, 213, 0, 12, "muted")
    c.motion("M324 289Q390 289 461 286T558 282C694 282 725 330 860 330", 860, 330, 0)
    charge(c, 708, 304, 1, 13)
    c.label(219, 57, "Neutron blanket", (262, 115), 262)
    c.label(581, 57, "Magnet", (558, 115), 558)
    c.label(822, 57, "Collector", (875, 129), 875)
    c.label(226, 511, "Burning core", (217, 299), 217)
    c.label(731, 511, "Escaping ion", (708, 317), 708)
    return c


BATCH4 = {
    "d3he-and-catalysed-dd": dd,
    "alternative-fuels": alternatives,
    "muon-catalysed-fusion": muon,
    "charge-and-current-cost": balance,
    "holding-the-plasma-steady": anchor,
    "heat-crossing-the-field": heat,
    "particles-escaping-through-bends": scatter,
    "short-pulses-and-wall-survival": rebound,
    "spin-polarised-fuel-supply": supply,
    "exhaust-recovery-and-plant-products": products,
}
SECTIONS.update(BATCH4)
BATCHES[4]=BATCH4


def proofs(output, executable, batch):
    """Rasterise the shipped variants at both review widths, without resampling."""
    from PIL import Image

    folder = Path(__file__).resolve().parents[1] / f"build/figure_preview/batch{batch}"
    folder.mkdir(parents=True, exist_ok=True)
    ET.register_namespace("", NS)
    slugs = list(BATCHES[batch])
    for theme in ("dark", "light"):
        for width in (340, 760):
            height = math.ceil(width*9/16)
            sheet = ET.Element("svg", xmlns=NS, width=str(width*2), height=str(height*len(slugs)))
            cells = []
            for row, slug in enumerate(slugs):
                for col, form in enumerate(("", ".card")):
                    stem = slug+form+(".dark" if theme == "dark" else "")
                    drawing = ET.parse(output / (stem+".svg")).getroot()
                    for item in drawing.iter():
                        item.tag = item.tag.removeprefix("{"+NS+"}")
                        item.attrib.pop("id", None)
                    x, y = col*width, row*height
                    drawing.attrib.update(x=str(x), y=str(y), width=str(width), height=str(height))
                    sheet.append(drawing)
                    cells.append((stem, x, y))
            svg = folder / f"{theme}-{width}.svg"
            svg.write_bytes(ET.tostring(sheet, encoding="utf-8"))
            png = svg.with_suffix(".png")
            subprocess.run([executable, "-z", "-f", str(svg), "-e", str(png), "-w", str(width*2)],
                           check=True, creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
            with Image.open(png) as grid:
                assert grid.size == (width*2, len(slugs)*height)
                for stem, x, y in cells:
                    grid.crop((x, y, x+width, y+height)).save(folder / f"{stem}.{width}.png")
                if theme == "dark":
                    x = width if width == 340 else 0
                    name = f"batch{batch}_cards_dark" if x else f"batch{batch}_dark"
                    cols = 3 if x else 2
                    tile = (250, 141) if x else (width, height)
                    w, h = tile
                    board = Image.new("RGB", (cols*(w+10), math.ceil(len(slugs)/cols)*(h+10)), grid.getpixel((1, 1)))
                    for i, slug in enumerate(slugs):
                        image = grid.crop((x, i*height, x+width, (i+1)*height))
                        if x:
                            image = image.resize(tile, Image.Resampling.LANCZOS)
                        board.paste(image, ((i%cols)*(w+10)+5, (i//cols)*(h+10)+5))
                    board.save(folder / (name+".png"))
