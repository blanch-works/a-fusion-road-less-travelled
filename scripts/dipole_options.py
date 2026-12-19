"""Three dipole review options. This writes proofs only, never catalogue assets."""
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET

import numpy as np
from PIL import Image, ImageDraw, ImageFont

from catalogue_sections import Section, node, points, NS
from make_concept_pictures import card_palettes

DEST = Path(__file__).resolve().parents[1] / "build/figure_preview"
R, S, H = 214, .46, 214
C = np.sqrt(1-S*S)


def project(t, r, z):
    return np.stack(np.broadcast_arrays(480+r*np.cos(t), H+r*S*np.sin(t)-C*z), axis=-1)


def path(xy):
    return "M"+points(xy)+"Z"


def torus(c, arc, radius, colour, alpha=1, solid=False):
    # The visible interval around each meridian is bounded by the two normals
    # perpendicular to the viewing direction. Sweep bands from rim to rim.
    a = np.arctan2(S, C*np.sin(arc))

    def strip(offset):
        return project(arc, R+radius*np.cos(a+offset), radius*np.sin(a+offset))

    def band(lo, hi, paint, opacity):
        d = path(np.vstack((strip(lo), strip(hi)[::-1])))
        node(c.g, "path", d=d, fill=paint, opacity=opacity)

    half = np.pi/2
    band(-half, half, colour, alpha)
    if solid:
        for low, high, opacity in [(-half, -.58, .16), (-.58, .46, .48), (.46, half, .28)]:
            band(low, high, "ink", opacity)
        for k in [-half, -.58, .46, half]:
            c.line("M"+points(strip(k)), "ink", 2 if abs(k) == half else 1.3, .9)


def section_face(c, theta=None):
    a = np.linspace(0, 2*np.pi, 121)

    def outline(radius, dz=0):
        r, z = R+radius*np.cos(a), radius*np.sin(a)+dz
        if theta is None:
            return path(np.column_stack((480+r, H-z)))
        return path(project(theta, r, z))

    c.line(outline(43), "ink", 2.6, fill="paper")
    c.line(outline(36), "muted", 1.5, fill="panel")
    for sign in (-1, 1):
        c.line(outline(14, sign*16), "green", 2, fill="green", fill_opacity=.42)


def option(mode):
    c = Section("Floating ring magnet", "Hot plasma wraps around a ring that lowers to cool.")
    a = np.linspace(0, 2*np.pi, 145)
    flat = mode == "section"
    cut = mode == "slice"
    if flat:
        for sign in (-1, 1):
            x = 480+sign*R
            c.cloud(x, H, 202, 127, .024)
            for w, h in [(187, 119), (143, 95), (95, 69)]:
                # Plain closed field loops, with the inner branch in the bore.
                c.line(path(np.column_stack((x+sign*w*np.cos(a), H+h*np.sin(a)))),
                       "blue", 2, .85)
        section_face(c, np.pi)
        section_face(c)
    else:
        for rad in range(78, 42, -4):
            torus(c, a, rad, "blue", .036)
        # Two meridional planes. The near loops have the brighter stroke.
        # The solid torus hides the inward limbs where they go behind it.
        def loops(theta):
            for w, h in [(154, 99), (117, 82), (83, 64)]:
                xy = project(theta, R+w*np.cos(a), h*np.sin(a))
                c.line(path(xy), "blue", 1.9, .84 if np.sin(theta) >= 0 else .57,
                       fill="blue", fill_opacity=.04)

        for deg in (208, 332, 28, 152):
            loops(np.deg2rad(deg))
        arc = np.deg2rad(np.linspace(131, 409, 180)) if cut else a
        torus(c, arc, 43, "panel", solid=True)
        if cut:
            for theta in arc[[0, -1]]:
                section_face(c, theta)

    # A common, detached landing surface. No invented lift mechanism.
    c.line("M240 408V435H720V408L699 408V420H261V408Z", "ink", 2.4, fill="panel")
    c.motion("M480 364V412" if not flat else "M480 294V412", 480, 412, 90)
    c.label(176, 48, "Hot plasma", (180, 155) if flat else (221, 144))
    c.label(720, 48, "Floating magnet", (694, 171) if flat else (592, 129), 671)
    c.label(163, 510, "Heat stores", (266, 230) if flat else
            ((340, 274) if cut else (333, 300)), 90)
    c.label(630, 510, "Docks to cool", (480, 427), 529)
    return c


def main():
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("inkscape")
    exe = parser.parse_args().inkscape
    out = DEST / "batch2"
    out.mkdir(exist_ok=True, parents=True)
    for suffix, palette in card_palettes().items():
        theme = "dark" if "dark" in suffix else "light"
        names = ["current", "section", "slice", "whole"]
        sheet = ET.Element("svg", xmlns=NS, width="3840", height="540")
        for i, mode in enumerate(names):
            if i:
                data = option(mode).svg(palette, True)
            else:
                data = (DEST.parents[1] / "site_src/pictures" /
                        ("levitated-dipole"+suffix.replace(".card", ""))).read_bytes()
            (out / f"dipole_{mode}_{theme}.svg").write_bytes(data)
            g = node(sheet, "g", transform=f"translate({i*960} 0)")
            for item in ET.fromstring(data):
                for sub in item.iter():
                    sub.tag = sub.tag.removeprefix("{"+NS+"}")
                    sub.attrib.pop("id", None)
                g.append(item)
        svg = out / f"dipole_options_{theme}.svg"
        svg.write_bytes(ET.tostring(sheet, encoding="utf-8"))
        for w in (340, 760):
            png = out / f"dipole_{theme}_{w}.png"
            subprocess.run([exe, "-z", "-f", str(svg), "-e", str(png), "-w", str(w*4)],
                           check=True, creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
            with Image.open(png) as row:
                for i, mode in enumerate(names):
                    row.crop((i*w, 0, (i+1)*w, row.height)).save(out / f"dipole_{mode}_{theme}_{w}.png")
                if theme == "dark" and w == 340:
                    board = Image.new("RGB", (w*4, row.height+38), palette["paper"])
                    board.paste(row, (0, 0))
                    pen = ImageDraw.Draw(board)
                    for i, label in enumerate(["Current", "1   Side section", "2   Cut-away", "3   Whole ring"]):
                        pen.text((w*(i+.5), row.height+17), label, fill=palette["ink"],
                                 anchor="mm", font=ImageFont.load_default(16))
                    board.save(DEST / "dipole_options_dark.png")


if __name__ == "__main__":
    main()
