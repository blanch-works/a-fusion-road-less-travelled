"""Proofs of a levitated dipole. Launch on the CPU slot, passing Inkscape as the argument.

Reactor A radial build, Simpson et al., 2026 preprint p. 16 Fig. 13,
journal p. 15 Table 5. Levitation and cooling: journal Figs. 1 and 9,
section 2.2.7. The cradle rises to service the still-levitated ring.
Only the horizontal proportions are specified. The single filament is
placed at the centre of an idealised circular section of the core magnet.
"""
from __future__ import annotations

import argparse
from pathlib import Path
import subprocess

import numpy as np
from PIL import Image, ImageDraw, ImageFont

from catalogue_sections import Section, node, points
from dipole_section import RING, SCALE, WALL, WIRE, X, Y, projected_band, surface, xy
from make_concept_pictures import OUT as PICTURES, card_palettes

OUT = Path(__file__).resolve().parents[1] / "build/figure_preview/dipole2"
LEVELS = (20.35, 17.75, 15.4, 13.35, 11.65, 10.2, 9.05, 8.05)


def fill(c, d, colour, **style):
    node(c.g, "path", d=d, fill=colour, **style)


def ellipse(c, x, y, a, b, paint="ink", width=2, **style):
    node(c.g, "ellipse", cx=x, cy=y, rx=a, ry=b, stroke=paint, stroke_width=width, **style)


def head(c, p, direction, size, colour):
    t = direction/np.linalg.norm(direction)
    n = np.array([-t[1], t[0]])
    base = p-size*t
    node(c.g, "polygon", points=points([p, base+.42*size*n, base+.16*size*t,
                                         base-.42*size*n]), fill=colour)


def final_proofs(exe):
    """Rasterise the installed source files directly, including the simpler card."""
    for theme, suffix in (("dark", ".dark"), ("light", "")):
        for form, width in (("", 760), ("", 340), (".card", 250)):
            svg = PICTURES / f"levitated-dipole{form}{suffix}.svg"
            name = f"card_{theme}" if form else f"{theme}_{width}"
            png = OUT / f"dipole2_final_{name}.png"
            subprocess.run([exe, "-z", "-f", str(svg), "-e", str(png), "-w", str(width)],
                           check=True, creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))


def field(c, view, card):
    # Each opacity increment fills a region between two flux surfaces. Its
    # inner boundary clears the shield. This glow is qualitative.
    levels = LEVELS[::2]+(LEVELS[-1],) if card else LEVELS
    radii = np.linspace(WALL, 7.6, 49)
    inner = surface(7.12)
    previous = np.full(len(inner), np.inf)
    for r in sorted(set(radii) | set(levels) | {7.12}, reverse=True):
        p = surface(r)
        distance = np.hypot(p[:, 0]-RING, p[:, 1])
        assert np.all(previous > distance), "flux surfaces must be strictly nested"
        previous = distance
        assert np.max(abs(p[:, 1]))*SCALE < 160
    if view < 1:
        for r in radii:
            fill(c, projected_band(r, view), "blue", fill_rule="evenodd",
                 opacity=round(.003+.015*(1-r/WALL), 4))
    for side in (-1, 1):
        boundary = "M"+points(xy(inner, side, view))+"Z"
        for r in radii:
            contour = "M"+points(xy(surface(r), side, view))+"Z"
            fill(c, contour+boundary, "blue", fill_rule="evenodd",
                 opacity=round((.004+.029*(1-r/WALL))*(1 if view == 1 else .4), 4))
        for i, r in enumerate(levels):
            p = xy(surface(r), side, view)
            c.line("M"+points(p)+"Z", "muted", 2.1 if card else 1.42, .78)
            if not card and i == 1:
                k = 28 if side == -1 else -29
                head(c, p[k], p[k-1]-p[k+1], 11, "muted")


def vessel(c, angled):
    # Front half removed in the axonometric version.
    if angled:
        c.line("M208 119A272 93 0 0 1 752 119V422A272 93 0 0 1 208 422Z",
               "ink", 2.3, fill="panel")
        c.line("M264 119A216 72 0 0 1 696 119V422A216 72 0 0 1 264 422Z",
               "muted", 1.8, fill="paper")
        for x in (208, 696):
            c.line(f"M{x} 119h56M{x} 422h56", "ink", 2.1)
        for a, b in ((272, 93), (216, 72)):
            c.line(f"M{X-a} 422a{a} {b} 0 0 0 {2*a} 0", "ink", 2)
        c.line("M264 422A216 72 0 0 1 398 355.4M562 355.4A216 72 0 0 1 696 422", "muted", 1.5, .36)
    else:
        for a, b, radius, colour, face in [(272, 238, 158, "ink", "panel"),
                                            (264, 230, 150, "muted", "panel"),
                                            (WALL*SCALE+5, 199, 119, "muted", "paper"),
                                            (WALL*SCALE, 194, 114, "ink", "paper")]:
            node(c.g, "rect", x=X-a, y=270-b, width=2*a, height=2*b, rx=radius,
                 stroke=colour, stroke_width=2.2 if colour == "ink" else 1.4, fill=face)


def torus(c, y, a, b, tube, lift=False):
    # Swept circular section. The projected contour is an offset of the
    # projected centreline along its local normal.
    t = np.linspace(0, 2*np.pi, 201)
    centre = np.array([X+a*np.cos(t), y+b*np.sin(t)]).T
    n = np.array([b*np.cos(t), a*np.sin(t)]).T
    n /= np.linalg.norm(n, axis=1)[:, None]

    def edge(r):
        return "M"+points(centre+r*n)+"Z"

    path = edge(tube)+edge(-tube)
    fill(c, path, "paper", fill_rule="evenodd")
    fill(c, path, "ink", fill_rule="evenodd", opacity=.6 if lift else .84)
    c.line(path, "ink", 2)
    c.line(edge(.25*tube), "panel", 1.7, .8)


def hardware(c, angled):
    if angled:
        torus(c, 78, 41, 18, 7, True)
        torus(c, Y, RING*SCALE, 31, WIRE*SCALE)
    else:
        for s in (-1, 1):
            c.hatch(X+s*41, 93, 20, 26)
            x = X+s*SCALE*RING
            ellipse(c, x, Y, WIRE*SCALE, WIRE*SCALE, fill="ink")
            ellipse(c, x, Y, 11.6, 11.6, "panel", 1.5, opacity=.75)


def cradle(c, y, ghost, angled):
    # The cradle appears in the same two positions in all views. There
    # is no assumed lift mechanism or connection through the vessel wall.
    if angled:
        d = f"M377 {y}l36 -23h134l36 23 -36 23H413Z"
        if ghost:
            c.line(d, "paper", 5.5)
        c.line(d, "muted" if ghost else "ink", 2.1,
               **({"stroke_dasharray": "8 6"} if ghost else {"fill": "panel"}))
        if not ghost:
            c.line(f"M377 {y}v12l36 23h134l36 -23v-12M413 {y+23}v12M547 {y+23}v12",
                   "ink", 2.2)
    else:
        d = f"M390 {y-10}h9v10h162v-10h9v26H390Z"
        if ghost:
            c.line(d, "paper", 5.5)
        c.line(d, "muted" if ghost else "ink", 2.4,
               **({"stroke_dasharray": "7 5"} if ghost else {"fill": "panel"}))


def movement(c, top, base, up_only=False):
    x = X
    c.line(f"M{x} {top}V{base}", "paper", 7)
    c.line(f"M{x} {top}V{base}", "orange", 3.5)
    head(c, np.array([x, top]), np.array([0., -1]), 19, "orange")
    if not up_only:
        head(c, np.array([x, base]), np.array([0., 1]), 19, "orange")


def scene(c, mode, angled=False, card=False):
    vessel(c, angled)
    if mode != "cooling":
        field(c, .87 if angled else 1, card)
    high, low = (274, 419) if angled else (Y+WIRE*SCALE+1, 448)
    if mode != "running":
        cradle(c, high, mode != "cooling", angled)
    if mode != "cooling":
        cradle(c, low, False, angled)
    else:
        cradle(c, low, True, angled)
    if mode != "running":
        movement(c, high+(39 if angled else 30), low-(34 if angled else 12), mode == "cooling")
    hardware(c, angled)


def label(c, left, y, words, target, via=None, accent=False):
    start = (193 if left else 767, y)
    d = "M"+points([start, *([via] if via else []), target])
    c.line(d, "paper", 4.7)
    c.line(d, "muted", 1.65)
    node(c.g, "circle", cx=target[0], cy=target[1], r=3.4, fill="ink")
    lines = words.split("/")
    for i, line in enumerate(lines):
        node(c.g, "text", x=180 if left else 780, y=y+12+41*(i-(len(lines)-1)/2),
             text_anchor="end" if left else "start", fill="orange" if accent else "ink",
             font_size=36, font_family="DejaVu Sans, sans-serif").text = line


def drawing(variant):
    c = Section("Levitated dipole", "A top magnet holds a ring clear of the floor. Between runs the cooling dock rises to the ring.")
    if variant == "C":
        root = c.g
        for i, (mode, caption, detail) in enumerate([("running", "Running", "Ring floats free"),
                                                    ("cooling", "Cooling", "Dock rises to ring")]):
            cx = 242+476*i
            c.g = node(root, "g", transform=f"translate({cx} 268) scale(.765) translate(-480 -270)")
            scene(c, mode)
            for y, words in [(56, caption), (512, detail)]:
                node(root, "text", x=cx, y=y, text_anchor="middle", fill="ink", font_size=39 if y==56 else 36,
                     font_family="DejaVu Sans, sans-serif").text = words
        c.g = root
        c.line("M480 32V508", "muted", 1.4, .35)
    else:
        oblique = variant == "B"
        scene(c, "both", oblique, variant == "A_card")
        if not variant.endswith("_card"):
            label(c, True, 100, "Lifting/magnet", (439, 78 if oblique else 93), (325, 96 if not oblique else 85))
            label(c, True, 215, "Hot/plasma", (395, 226))
            label(c, True, 467 if oblique else 427, "Cooling/dock", (398, 431 if oblique else 454))
            label(c, False, 85, "Vacuum/vessel", (743, 95) if oblique else (709, 79))
            label(c, False, 221, "Floating/ring/magnet", (552, 245), (653, 245))
            label(c, False, 391, "Dock/rises to/cool", (480, 337 if oblique else 370), (652, 365 if oblique else 370), True)
    return c


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("inkscape")
    parser.add_argument("--final", action="store_true", help="render installed dipole instead of trials")
    args = parser.parse_args()
    exe = args.inkscape
    OUT.mkdir(exist_ok=True, parents=True)
    if args.final:
        return final_proofs(exe)
    for suffix, palette in card_palettes().items():
        theme = "dark" if "dark" in suffix else "light"
        for variant in ("A", "B", "C", "A_card"):
            stem = f"dipole2_{variant}_{theme}"
            svg = OUT / (stem+".svg")
            svg.write_bytes(drawing(variant).svg(palette))
            for width in ([250] if variant == "A_card" else [760, 340]):
                filename = stem if variant == "A_card" else stem+f"_{width}"
                png = OUT / (filename+".png")
                subprocess.run([exe, "-z", "-f", str(svg), "-e", str(png), "-w", str(width)],
                               check=True, creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
        if theme == "dark":
            sheet = Image.new("RGB", (3*780, 488), palette["paper"])
            pen = ImageDraw.Draw(sheet)
            for i, name in enumerate("ABC"):
                with Image.open(OUT/f"dipole2_{name}_dark_760.png") as proof:
                    sheet.paste(proof, (10+i*780, 8))
                pen.text((390+i*780, 460), name, anchor="mm", fill=palette["ink"], font=ImageFont.load_default(22))
            sheet.save(OUT/"dipole2_options_dark.png")
    print("Checked surface nesting and flux residuals. Wrote dipole proofs.")


if __name__ == "__main__":
    main()
