"""Checks for the website pictures. No site or export build required."""
import csv
import hashlib
import json
import re
from html import escape
import xml.etree.ElementTree as ET

import numpy as np
import pytest
from matplotlib.font_manager import FontProperties
from matplotlib.textpath import TextPath
from matplotlib.transforms import Bbox

from scripts import build_site as site
from scripts import make_concept_pictures as pictures
from scripts import site_privacy, t231_equilibrium, t292_geometry


def test_build(tmp_path):
    slugs = pictures.build(tmp_path)
    assert len(slugs) == len(set(slugs)) == len(pictures.PICTURES)
    assert sorted(s[:2] for s in slugs) == [f"{i:02d}" for i in range(1, 36)]
    assert pictures.REUSE == {"36": "Figure C"}
    expected = {slug + suffix for slug in slugs for suffix in (".txt", ".svg", ".dark.svg")}
    expected.add("08-figure-eight.tsv")
    expected.add("02-sloshing-pumped-tandem.tsv")
    expected.add("12-linked-mirrors.tsv")
    files = {p.name: p.read_bytes() for p in tmp_path.iterdir()}
    assert files.keys() == expected
    for name, data in files.items():
        assert data == (pictures.OUT / name).read_bytes(), name
    # Generic site rules, independent of any private deployment configuration.
    site_privacy.scan(files, site_privacy.rules(tmp_path))


def test_catalogue_variants(tmp_path):
    # Keep this test independent of the site desk's catalogue parser.
    drawings = pictures.CATALOGUE
    assert drawings
    first, second = tmp_path / "a", tmp_path / "b"
    for dest in (first, second):
        pictures.build_catalogue(dest, drawings)
    files = {f.name: f.read_bytes() for f in first.iterdir()}
    assert files == {f.name: f.read_bytes() for f in second.iterdir()}
    assert len(files) == 4 * len(drawings)
    site_privacy.scan(files, site_privacy.rules(tmp_path))
    for name, data in files.items():
        assert data == (pictures.OUT / name).read_bytes(), name
    for slug in drawings:
        section = slug in pictures.catalogue_sections.SECTIONS
        normalised = []
        for ext, palette in pictures.card_palettes().items():
            card = files[slug+ext]
            full = files[slug+ext.replace(".card", "")]
            for data in (card, full):
                assert len(data) < 60000 and site.clean_svg(data) == data
                root = ET.fromstring(data)
                assert root.get("viewBox") == "0 0 960 540"
                assert root.findtext("{*}title") and root.findtext("{*}desc")
                assert root.find("{*}rect[@id='paper']").get("fill") == palette["paper"]
                for node in root.iter():
                    weight = float(node.get("stroke-width", 1.6 if section else 8))
                    if not section:
                        assert weight >= 8
                    elif weight > 3.5:
                        # Translucent plasma, beam and heat-store fills.
                        assert node.get("stroke") in (palette["green"], palette["blue"])
                        assert weight <= 17 and float(node.get("opacity", 1)) <= .6
                    else:
                        assert weight >= 1.2
            for key, value in palette.items():
                full = full.replace(value.encode(), key.encode())
            normalised.append(full)
            plain = ET.fromstring(card)
            assert not plain.findall(".//{*}text")
            assert len(plain.findall(f".//{{*}}polygon[@fill='{palette['orange']}']")) <= 3
            labels = root.find("{*}g[@id='labels']")
            check_labels(labels, slug, section)
            root.remove(labels)
            ET.indent(root)
            assert ET.tostring(root) == ET.tostring(plain), slug
        assert normalised[0] == normalised[1], slug


@pytest.mark.parametrize("slug", pictures.CATALOGUE)
def test_section_parts(slug):
    drawing = pictures.CATALOGUE[slug]()
    names = " ".join(n.text for n in drawing.labels.findall("text")).lower()
    if drawing.g.findall(".//rect[@stroke='ink']"):
        assert "magnet" in names or "coil" in names or any(
            part in names for part in ("rod", "piston", "wall", "shell", "collector", "liner"))
    assert any("blue" in (n.get("fill"), n.get("stroke")) for n in drawing.g.iter())
    assert drawing.labels.get("font-weight") == "400"


def test_dipole_contours():
    from scripts import dipole_section as dipole

    # All contours are sampled on the same rays from the filament.
    last = np.inf
    for radius in dipole.LEVELS:
        r, z = dipole.surface(radius).T
        np.testing.assert_allclose(dipole.psi(r, z), dipole.psi(radius, 0), rtol=1e-9)
        distance = np.hypot(r-dipole.RING, z)
        assert np.all(distance < last)
        last = distance

    for explained, levels in [(False, 4), (True, 6)]:
        data = dipole.drawing().svg(pictures.card_palettes()[".card.dark.svg"], explained)
        root = ET.fromstring(data)
        contours = root.findall(".//{*}path[@clip-path='url(#field-window)']")
        assert len(contours) == 2*levels
        assert root.find(".//{*}clipPath[@id='field-window']") is not None


def check_labels(labels, slug, section=False):
    font = FontProperties(family="DejaVu Sans", weight="normal" if section else "bold")
    boxes, segments = [], []
    for node in labels.findall("{*}text"):
        size = float(node.get("font-size"))
        if section:
            assert size*340/960 >= 13
        else:
            assert TextPath((0, 0), "H", size=size, prop=font).get_extents().height >= .04*960
        lines = [node, *node.findall("{*}tspan")]
        assert 1 <= sum(len(line.text.split()) for line in lines) <= (4 if slug == "levitated-dipole" else 3)
        parts = []
        for line in lines:
            x, y = float(line.get("x")), float(line.get("y"))
            bounds = TextPath((0, 0), line.text, size=size, prop=font).get_extents()
            part = Bbox.from_extents(x-bounds.width/2, y-bounds.y1, x+bounds.width/2, y-bounds.y0)
            assert not any(part.overlaps(b) for b in parts), slug
            parts.append(part)
        box = Bbox.union(parts)
        assert box.x0 >= 8 and box.y0 >= 5 and box.x1 <= 952 and box.y1 <= 535, (slug, node.text, box)
        gap = 10 if section else 14
        assert not any(box.padded(gap).overlaps(b.padded(gap)) for b in boxes), (slug, node.text)
        boxes.append(box)
    assert 1 <= len(boxes) <= 6
    for line in labels.findall("{*}polyline"):
        xy = np.fromstring(line.get("points").replace(",", " "), sep=" ").reshape(-1, 2)
        leader = pictures.report.mpl.path.Path(xy)
        assert not any(leader.intersects_bbox(b, filled=False) for b in boxes), slug
        assert not any(leader.intersects_path(p, filled=False) for p in segments), slug
        segments.append(leader)


class PictureReader(site.Site):
    """Exercise the catalogue reader on local pictures in place of the export."""
    def __init__(self):
        self.files = {}
        self.pictures = "real"
        self.words = json.loads((site.ASSETS / "strings.json").read_text(encoding="utf-8"))

    def read(self, path):
        assert path.startswith("site_src/pictures/")
        return (pictures.ROOT / path).read_bytes()


@pytest.mark.parametrize("draw", pictures.PICTURES)
def test_picture_reader(draw):
    pic = draw()
    caption = pic.caption().splitlines()[0]
    item = site.Entry("approach", "no-catalogue-picture", 1,
                      {"pages": [pic.slug], "caption": caption, "name": pic.alt}, {}, {})
    page = site.Page(item.path, "approach", "", "", [], set())
    reader = PictureReader()
    html = reader.picture(page, item)
    assert "<picture>" in html and "prefers-color-scheme: dark" in html
    assert f'alt="{escape(caption)}"' in html
    assert f"<figcaption>{escape(caption)}</figcaption>" in html
    for suffix in pictures.THEMES:
        name = pic.slug + suffix
        assert reader.files["images/" + name] == (pictures.OUT / name).read_bytes()
    if not pic.data:
        assert caption.endswith("Schematic, not to scale.")


@pytest.mark.parametrize("slug", pictures.CATALOGUE)
def test_catalogue_reader(slug):
    values = {"pages": [], "name": slug, "caption": "Fuel & magnets"}
    entry = site.Entry("approach", slug, 1, values, {}, {})
    reader = PictureReader()
    for card in (True, False):
        page = site.Page(entry.path, "approach", "", "", [], set())
        html = reader.picture(page, entry, card=card)
        assert "<picture>" in html and "prefers-color-scheme: dark" in html
        assert ("<figcaption>" in html) == (not card)
        for suffix in pictures.THEMES:
            name = slug + (".card" if card else "") + suffix
            assert name in html and "site_src/pictures/" + name in page.sources
            assert reader.files["images/" + name] == (pictures.OUT / name).read_bytes()


def luminance(colour):
    rgb = np.array([int(colour[i:i+2], 16) / 255 for i in (1, 3, 5)])
    linear = np.where(rgb <= .04045, rgb / 12.92, ((rgb + .055) / 1.055)**2.4)
    return linear @ [.2126, .7152, .0722]


@pytest.mark.parametrize("draw", pictures.PICTURES)
def test_safe_theme_pair(draw):
    pic = draw()
    normalised = []
    for suffix, palette in pictures.THEMES.items():
        data = (pictures.OUT / (pic.slug + suffix)).read_bytes()
        assert len(data) < 60000
        assert site.clean_svg(data) == data
        svg = ET.fromstring(data)
        assert svg.get("viewBox") == "0 0 960 540"
        assert (svg.get("width"), svg.get("height")) == ("960", "540")
        assert svg.findtext("{*}title") and svg.findtext("{*}desc")
        assert not any({"style", "color", "href"} & node.attrib.keys() for node in svg.iter())
        assert len(svg.findall(".//{*}g[@id='machine']/{*}text")) <= 8
        count = 2 if pic.slug.startswith("24-") else 1
        assert len(svg.findall(".//{*}g[@id='stop']/{*}text")) == count
        assert svg.find(".//{*}g[@id='stop']/{*}polyline") is not None
        assert set(re.findall(r"#[0-9A-Fa-f]{6}", data.decode())) == set(palette)
        for colour, light in zip(palette, pictures.LIGHT, strict=True):
            data = data.replace(colour.encode(), light.encode())
        normalised.append(data)
        for colour in palette[1:]:
            lo, hi = sorted(map(luminance, [palette[0], colour]))
            assert (hi + .05) / (lo + .05) >= 4.5
    assert normalised[0] == normalised[1]


@pytest.mark.parametrize("draw", pictures.PICTURES)
def test_label_sources(draw):
    pic = draw()
    chapter = pic.dossier.read_text(encoding="utf-8").splitlines()
    svg = ET.fromstring(pic.svg(pictures.LIGHT))
    captions = pic.caption().splitlines()[2:]
    for node, (words, pin) in zip(svg.iterfind(".//{*}text"), pic.labels, strict=True):
        assert "\n".join(t.text for t in node) == words
        assert f"[{pictures.report.REPORT}/dossiers/{pic.dossier.name}:{pin}]" in captions
        lines = []
        for span in str(pin).split(","):
            start, _, end = span.partition("–")
            lines.extend(chapter[int(start)-1:int(end or start)])
        source = " ".join(lines)
        for value in re.findall(r"\d+(?:\.\d+)?(?: (?:µs|m|T)|%)?", words):
            assert value in source
    count = len(svg.findall(".//{*}g[@id='stop']/{*}text"))
    for stop, stop_line in pic.labels[-count:]:
        check_callout(chapter, stop, stop_line)


def check_callout(chapter, stop, stop_line):
    assert stop.endswith(".") and len(stop.splitlines()) <= 2
    headings = [s for s in chapter[:stop_line] if s.startswith("## ")]
    assert headings[-1] in {"## In plain words", "## What stopped it"}
    original = re.sub(r" ?\[[^]]+\]", "", chapter[stop_line-1])
    tokens = iter(re.findall(r"\w+|[^\w\s]", original))
    for word in re.findall(r"\w+|[^\w\s]", stop):
        assert word in tokens, (stop_line, word)


def test_receiver_case_stays_with_the_many_pass_picture():
    mirror = pictures.open_mirror()
    assert "we withdrew it" in mirror.prose
    assert not re.search(r"\d", mirror.prose + "".join(label for label, _ in mirror.labels))
    receiver = pictures.many_pass()
    assert ("Beat-wave fuel receiver", 76) in receiver.labels
    for phrase in ("preliminary open-cone balance", "one beat coupling",
                   "proton edge contribution omitted", "0.2 against a target of 27"):
        assert phrase in receiver.prose


def test_end_cell_data():
    with (pictures.OUT / "02-sloshing-pumped-tandem.tsv").open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    source = pictures.report.table("end_cell")
    assert source[len(rows)-1]["label"] == "Outer mirror"
    assert all(row == {k: source[i][k] for k in row} for i, row in enumerate(rows))


def test_axis_data():
    with (pictures.OUT / "08-figure-eight.tsv").open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    s = np.array([float(row["s_m"]) for row in rows])
    assert s[0] == 0 and s[-1] == t292_geometry.geometry()["total"]
    assert np.all(np.diff(s) > 0)
    xyz = np.array([[float(r[key]) for key in ("x_m", "y_m", "z_m")] for r in rows])
    np.testing.assert_allclose(xyz, t292_geometry.frame(s)[0].T, atol=1e-12)
    np.testing.assert_allclose(xyz[0], xyz[-1], atol=1e-12)
    axis = t292_geometry.axis(s)
    values = [float(r["field_T"]) for r in rows]
    np.testing.assert_allclose(values, t292_geometry.BL * axis["b"])
    assert min(values) == 5 and max(values) == 20
    assert np.ptp(xyz[np.linalg.norm(xyz[:, :2], axis=1) < 1e-8, 2]) == pytest.approx(5)
    assert [r["segment"] for r in rows] == [
        t292_geometry.geometry()["segs"][i]["name"] for i in axis["seg"]]


def test_linked_windings_and_axis(tmp_path):
    paths, table = pictures.linked_projection()
    assert hashlib.sha256(table.encode()).hexdigest() == pictures.PROJECTION_SHA
    assert pictures.linked_projection(tmp_path / "no-scratch.npz")[1] == table
    folder = pictures.ROOT / "findings"
    raw = np.loadtxt(folder / "t396_trial303_filaments.csv", delimiter=",", skiprows=1)
    run = json.loads((folder / "t397_linked_mirror_alphas.json").read_bytes())
    ratio = run["scales"]["L"] / run["winding"]["rows"]["wires"]["k"]
    assert raw.shape == (3584, 8) and len(paths) == 57
    for i in range(56):
        xy = raw[raw[:, 0] == i, 1:3] * ratio
        plotted = paths[str(i)]
        assert len(xy) == 64
        if i < 32:
            assert np.ptp(xy[:, 0]) == 0
            np.testing.assert_allclose(plotted, [xy.min(axis=0), xy.max(axis=0)], atol=1e-10)
        else:
            np.testing.assert_allclose(plotted, np.vstack([xy, xy[0]]), atol=1e-10)
    axis = paths["axis"]
    assert axis.shape == (1025, 2)
    np.testing.assert_array_equal(axis[0], axis[-1])
    np.testing.assert_allclose(axis[512:-1], -axis[:512], atol=1e-10)
    if pictures.AXIS_TRACE.exists():
        with np.load(pictures.AXIS_TRACE, allow_pickle=False) as trace:
            data = trace["data"][:, 0, :]
        assert np.linalg.norm(data[0, :2]-data[-1, :2]) == pytest.approx(run["scales"]["closure"])
        assert data[:, 3].max() == pytest.approx(run["scales"]["Bmax"])
        np.testing.assert_allclose(np.linalg.norm(axis[:512], axis=1),
                                   data[:-1:4, 0]*run["scales"]["L"], atol=1e-10)
    pic = pictures.linked_mirrors()
    svg = ET.fromstring(pic.svg(pictures.LIGHT))
    strokes = svg.findall(".//{*}g[@id='machine']/{*}polyline")
    scale = 340 / np.ptp(np.vstack(list(paths.values()))[:, 1])
    for stroke, path in zip(strokes[:57], paths.values(), strict=True):
        vertices = np.fromstring(stroke.get("points").replace(",", " "), sep=" ").reshape(-1, 2)
        np.testing.assert_allclose(vertices, path*[scale, -scale]+[480, 228], atol=.0051)
    marker = svg.find(".//{*}g[@id='stop']/{*}circle")
    assert float(marker.get("cx")) == pytest.approx(480)
    assert float(marker.get("cy")) == pytest.approx(228-axis[0, 1]*scale)
    for pin in (6, 11, 17, 39, 58, 72):
        assert f"12_linked_mirrors.md:{pin}]" in pic.caption()
    assert "without collisions" in pic.labels[-1][0]
    assert "one size" in pic.prose and "projected away" in pic.prose


def test_hill_contours():
    svg = ET.fromstring(pictures.hill().svg(pictures.LIGHT))
    boundary = svg.find(".//{*}ellipse")
    assert float(boundary.get("rx")) / float(boundary.get("ry")) == 5
    for level in (-.19, -.09, -.025, .13, .52, 1.24):
        z, r = pictures.hill_surface(level).T
        xyz = np.column_stack((r, np.zeros_like(r), 5*z))
        np.testing.assert_allclose(t231_equilibrium.flux(xyz, B0=2), level, atol=1e-12)
        assert np.all((r*r + z*z < 1) == (level < 0))
