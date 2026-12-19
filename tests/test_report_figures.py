"""Source traceability and repeatable publication graphics."""
import re
import xml.etree.ElementTree as ET
from collections import Counter
from decimal import Decimal
from functools import lru_cache

import numpy as np
import pytest
from matplotlib.colors import to_rgb
from matplotlib.backends.backend_agg import FigureCanvasAgg

from scripts import make_report_figures as report


@lru_cache(None)
def line_count(path):
    with path.open(encoding="utf-8") as f:
        return sum(1 for _ in f)


def test_sources():
    root = report.ROOT.parents[1]
    assert {p.stem for p in (report.ROOT / "data").glob("*.tsv")} == set(report.FIGURES)
    for name in report.FIGURES:
        rows = report.table(name)
        assert rows
        for row in rows:
            assert row["label"] and row["note"] and row["pins"]
            for pin in row["pins"].split():
                match = re.fullmatch(r"\[([^:\]]+):(\d+)(?:–(\d+))?\]", pin)
                assert match, pin
                path, start, end = match.groups()
                assert 1 <= int(start) <= int(end or start) <= line_count(root / path), pin


def test_gap_ratios():
    previous = Decimal("Infinity")
    for row in report.table("gap_scoreboard"):
        low = Decimal(row["value"])
        assert 0 < low <= previous
        previous = low
        if row["high"]:
            assert low < Decimal(row["high"])
        for value, formula in [("value", "calculation"), ("high", "high_calculation")]:
            if row[formula]:
                need, offer = map(Decimal, row[formula].split("/"))
                shown = Decimal(row[value])
                assert need / offer == shown, row
                label = report.gap_label(row[value], row[formula])
                assert Decimal(label.replace(",", "")) == round(shown, 2 - shown.adjusted())


def test_survey_coverage():
    rows = report.table("concept_map")
    assert len(rows) == len({r["entry"] for r in rows}) == 61
    assert Counter(r["verdict"] for r in rows) == {
        "Closed": 5, "Touched": 27, "Untouched": 21, "Excluded": 5, "Dropped": 3,
    }
    landscape = (report.ROOT.parent / "dossiers" / "36_landscape.md").read_text(encoding="utf-8")
    for row in rows:
        assert 1 <= len(row["stopper"].split()) <= 6
        assert row["family"] and row["tile"]
        heading = f'#### {row["entry"]} · {row["label"]} · '
        card = landscape.split(heading, 1)[1].split("\n##", 1)[0]
        assert f'**{row["verdict"]}.**' in card


def test_dossier_headers():
    rows = report.table("dossier_map")
    assert [r["dossier"] for r in rows] == [f"{i:02}" for i in range(1, 37)]
    families = [
        ("Tandem mirrors and their ends", 7),
        ("Other mirror layouts", 5),
        ("Plasma rings and cusps", 5),
        ("Heat loss and fuel preparation", 3),
        ("Pinches, liners and shells", 5),
        ("Checks on published machines", 2),
        ("Proton–boron mirror and helium outlets", 3),
        ("Advanced fuels and the bubble", 5),
        ("The survey", 1),
    ]
    assert [r["family"] for r in rows] == [name for name, size in families for _ in range(size)]
    assert rows[2]["label"] == "Split plug and electron rings"
    captions = (report.ROOT / "captions.md").read_text(encoding="utf-8")
    assert rows[10]["status"] in captions
    dossiers = report.ROOT.parent / "dossiers"
    for row in rows:
        assert row["tile_status"] == ("Mixed" if row["dossier"] == "11" else row["status"])
        assert 1 <= len(row["stopper"].split()) <= 6
        path, = dossiers.glob(f'{row["dossier"]}_*.md')
        lines = path.read_text(encoding="utf-8").splitlines()
        header = re.sub(r"\[\^\d+\]", "", lines[6])
        status = re.fullmatch(r"> \*\*Status[^*]*\*\* · (.+?)(?: \[.*\])?", header)
        assert status and status[1] == row["status"], path
        assert lines[10] and lines[8] == "## In plain words"
        for pin in ("1–7", "11"):
            assert f"[{report.REPORT}/dossiers/{path.name}:{pin}]" in row["pins"]


def test_dossier_map_readability():
    with report.mpl.rc_context(report.STYLE):
        rows = report.table("dossier_map")
        fig = report.dossier_map(rows)
        canvas = FigureCanvasAgg(fig)
        canvas.draw()
        renderer = canvas.get_renderer()
        cards = [a.get_window_extent(renderer) for a in fig.artists if a.get_alpha() == 0.055]
        assert len(cards) == 36
        boxes = []
        for text in fig.texts:
            assert text.get_fontsize() >= 12  # 9 pt at a display width of 880 pixels
            box = text.get_window_extent(renderer)
            assert not any(box.overlaps(other) for other in boxes), text.get_text()
            boxes.append(box)
        assert len({round(card.x0) for card in cards}) == 3
        cards.sort(key=lambda card: (-round(card.y1), card.x0))
        for card, row in zip(cards, rows, strict=True):
            inside = [b for b in boxes if card.overlaps(b)]
            words = [t.get_text() for t, b in zip(fig.texts, boxes) if card.overlaps(b)]
            assert words[0].split()[0] == row["dossier"]
            assert words[1] == row["tile_status"]
            assert len(inside) == 3
            for b in inside:
                assert card.contains(b.x0, b.y0) and card.contains(b.x1, b.y1)


def test_purge_comparisons():
    series = {}
    for row in report.table("pulsed_purge"):
        assert row["unit"] == "MW"
        series.setdefault(row["series"], []).append(row)
    ceiling, = series["Limit"]
    for a, b in [("Lossless carry-over", "Instantaneous metering"), ("Clean", "Adverse")]:
        assert len(series[a]) == 5
        assert [r["label"] for r in series[a]] == [r["label"] for r in series[b]]
    for key, expected in [("Lossless carry-over", [False, False, True, True, True]),
                          ("Instantaneous metering", [True] * 5)]:
        assert [Decimal(r["value"]) > Decimal(ceiling["value"]) for r in series[key]] == expected
    for key in ("Clean", "Adverse"):
        assert [r["label"] for r in series[key] if Decimal(r["value"]) < 0] == ["Beam change"]


def test_end_cell_profile():
    from scripts import t298_geometry as geometry

    rows = report.table("end_cell")
    profile = geometry.profile("M")
    marks = {r["label"]: r for r in rows if r["kind"] == "mark"}
    assert list(marks) == ["Choke", "Field minimum", "Electric peak", "Outer mirror", "Expander end"]
    np.testing.assert_allclose(
        [float(r["z_m"]) for r in marks.values()],
        [0, profile.z_b, profile.z_p, profile.z_O, profile.z_O + geometry.E_EXP],
        rtol=1e-14,
    )
    z = np.array([float(r["z_m"]) for r in rows])
    assert (np.diff(z) > 0).all()
    field = np.array([float(r["field_T"]) for r in rows])
    volts = np.array([float(r["potential_kV"]) for r in rows])
    np.testing.assert_allclose(field, profile.r(z) * geometry.B0_REF, rtol=1e-13)
    np.testing.assert_allclose(volts, profile.phi(z) * geometry.T_KEV, rtol=1e-13)
    np.testing.assert_array_equal([float(r["helium_keV"]) for r in rows], 2 * volts)
    assert z[field.argmax()] == 0 and z[volts.argmax()] == profile.z_p
    assert field[volts.argmax()] < field[0]
    with report.mpl.rc_context(report.STYLE):
        fig = report.end_cell(rows)
        FigureCanvasAgg(fig).draw()
        for text in fig.findobj(report.mpl.text.Text):
            if text.get_visible() and text.get_text():
                assert text.get_fontsize() >= 12
                for value in re.findall(r"-?\d+(?:\.\d+)?", text.get_text().replace("−", "-")):
                    assert any(value in row.values() for row in rows), value


def test_workflow_sources():
    chapter = (report.ROOT.parent / "method.md").read_text(encoding="utf-8").splitlines()
    definitions = {m[1]: m[2] for line in chapter if (m := re.fullmatch(r"\[\^(\d+)\]: (.+)", line))}
    rows = report.table("workflow")
    steps = [r for r in rows if r["part"] == "step"]
    assert len(steps) == 6
    for row in rows:
        lines = []
        for pin in row["pins"].split():
            match = re.fullmatch(rf"\[{report.REPORT}/method.md:(\d+)\]", pin)
            assert match
            lines.append(chapter[int(match[1]) - 1])
        source = " ".join(lines)
        notes = " ".join(definitions[i] for i in re.findall(r"\[\^(\d+)\]", source))
        source = re.sub(r"\[\^\d+\]", "", source)
        for quote in row["note"].split(" … "):
            if report.REPORT == "report":
                quote = re.sub(r" ?\[[^]]+:\d+[^]]*\]", "", quote)
            assert quote in source, row
        for pin in row["chapter_pins"].split():
            if report.REPORT != "report":
                assert pin in source
            match = re.fullmatch(r"\[([^:\]]+):([\d,–]+)\]", pin)
            assert match
            for span in match[2].split(","):
                start, _, end = span.partition("–")
                if report.REPORT == "report":
                    label = f"lines {span}" if end else f"line {span}"
                    assert f"[{match[1]}, {label}]" in notes
                length = line_count(report.ROOT.parents[1] / match[1])
                assert 1 <= int(start) <= int(end or start) <= length
        # A line number in a citation cannot stand in for a reported count.
        source = re.sub(r"\[[^\]]+\]", "", source)
        if row["unit"]:
            assert row["value"] and row["chapter_pins"]
        if row["part"] == "reviews":
            assert row["value"].split("|") == [s.strip() for s in source.split("|")[2:-1]]
        if row["part"] == "step":
            assert len((row["label"] + " " + row["detail"]).replace("|", " ").split()) <= 8
        for key in ("label", "detail", "value"):
            for word in re.findall(r"[a-zA-Z]+(?:-[a-zA-Z]+)?|\d+(?:,\d{3})*", row[key]):
                assert re.search(rf"\b{word}\b", source, re.I), (word, source)
        if row["part"] == "calibration":
            assert row["value"] == source.split("|")[2].strip()
        if row["part"] == "draft" and len(lines) == 2:
            headers, values = [line.lower().split("|") for line in lines]
            index = [h.strip() for h in headers].index(row["label"].replace("|", " "))
            assert row["value"] == values[index].strip()


def test_workflow_readability():
    rows = report.table("workflow")
    with report.mpl.rc_context(report.STYLE):
        fig = report.workflow(rows)
        canvas = FigureCanvasAgg(fig)
        canvas.draw()
        renderer = canvas.get_renderer()
        boxes = []
        for text in fig.texts:
            assert text.get_fontsize() >= 12
            box = text.get_window_extent(renderer)
            assert fig.bbox.contains(box.x0, box.y0) and fig.bbox.contains(box.x1, box.y1)
            assert not any(box.overlaps(other) for other in boxes), text.get_text()
            boxes.append(box)
        numbers = r"\b\d+(?:,\d{3})*\b"
        expected = Counter(re.findall(numbers, " ".join(r["value"] for r in rows)))
        shown = Counter(re.findall(numbers, " ".join(t.get_text() for t in fig.texts)))
        assert expected == shown


def test_repeatable_build(tmp_path):
    outputs = [tmp_path / name for name in ("first", "second")]
    for directory in outputs:
        directory.mkdir()
        report.build(directory)
        assert (directory / "data/end_cell.tsv").read_bytes() == (
            report.ROOT / "data/end_cell.tsv"
        ).read_bytes()
    for name in report.FIGURES:
        for ext in ("svg", "png", "dark.svg"):
            filename = f"{name}.{ext}"
            first, second = [(directory / filename).read_bytes() for directory in outputs]
            assert first and first == second, filename
            assert first == (report.ROOT / filename).read_bytes(), filename


def paint(el):
    return dict(pair.split(": ", 1) for pair in el.get("style", "").split("; ") if pair)


def test_dark_paper_matches_stylesheet():
    css = (report.PROJECT / "site_src/site.css").read_text(encoding="utf-8")
    dark = css.split("@media (prefers-color-scheme: dark)")[1].split("}")[0]
    paper = re.search(r"--paper:\s*(#[\da-fA-F]+);", dark)[1].lower()
    assert report.dark_theme().paper.lower() == paper
    for stem in report.FIGURES:
        svg = ET.parse(report.ROOT / f"{stem}.dark.svg")
        assert paint(svg.find(".//{*}g[@id='patch_1']/{*}path")).get("fill", "#000000") == paper, stem
    for path in (report.PROJECT / "site_src/pictures").glob("*.dark.svg"):
        assert ET.parse(path).find(".//{*}rect[@id='paper']").get("fill").lower() == paper, path


def luminance(rgb):
    return sum(w*(v/12.92 if v <= .04045 else ((v+.055)/1.055)**2.4)
               for v, w in zip(rgb, (.2126, .7152, .0722)))


def ratio(a, b):
    low, high = sorted([luminance(a), luminance(b)])
    return (high+.05)/(low+.05)


def bounds(el):
    xy = re.findall(r"[ML] ([-\d.]+) ([-\d.]+)", el.get("d", ""))
    assert len(xy) == 4
    x, y = zip(*[(float(u), float(v)) for u, v in xy])
    return min(x), min(y), max(x), max(y)


@pytest.mark.parametrize("name", report.FIGURES)
def test_dark_svg_contrast_and_labels(name):
    # Matplotlib embeds the source string as a comment next to its glyph group.
    parser = ET.XMLParser(target=ET.TreeBuilder(insert_comments=True))
    root = ET.parse(report.ROOT / f"{name}.dark.svg", parser).getroot()
    light = ET.parse(report.ROOT / f"{name}.svg").getroot()
    for key in ("width", "height", "viewBox"):
        assert root.get(key) == light.get(key)
    paper = paint(root.find(".//{*}g[@id='patch_1']/{*}path")).get("fill", "#000000")
    bg = np.array(to_rgb(paper))
    panels, bars, marks, texts, words = [], [], [], [], []
    for el in root.iter():
        style = paint(el)
        if not style:
            continue
        alpha = float(style.get("opacity", 1))
        fill, stroke = style.get("fill"), style.get("stroke")
        if el.tag.endswith("}g"):
            # Text is measured below, including inverse labels on the purge bars.
            assert fill and el.get("transform")
            continue
        if fill and fill != "none" and fill != paper:
            rgb = np.array(to_rgb(fill))
            if alpha < 1:
                assert name in {"workflow", "end_cell", "concept_map", "dossier_map"}
                panels.append((bounds(el), bg + alpha*(rgb-bg), fill))
            else:
                marks.append(ratio(rgb, bg))
                if stroke == paper:
                    bars.append((bounds(el), rgb, fill))
        if stroke and stroke != "none" and stroke != paper:
            opacity = alpha * float(style.get("stroke-opacity", 1))
            rgb = np.array(to_rgb(stroke))
            marks.append(ratio(bg + opacity*(rgb-bg), bg))
    for group in root.findall(".//{*}g"):
        if not group.get("id", "").startswith("text_"):
            continue
        for comment, glyphs in zip(group, list(group)[1:]):
            if comment.tag is not ET.Comment:
                continue
            assert glyphs.find("{*}use") is not None
            fill = paint(glyphs).get("fill", "#000000")
            x, y = map(float, re.search(r"translate\(([-\d.]+) ([-\d.]+)\)",
                                        glyphs.get("transform")).groups())
            words.append((comment.text.strip(), x, y, fill))
            surface = bg
            for (left, top, right, bottom), colour, _ in panels + bars:
                if left <= x <= right and top <= y <= bottom:
                    surface = colour
            texts.append(ratio(to_rgb(fill), surface))
    assert len(texts) >= len([g for g in root.findall(".//{*}g")
                              if g.get("id", "").startswith("text_")])
    assert min(texts) >= 4.5 and min(marks) >= 3
    print(name, f"text {min(texts):.3f} marks {min(marks):.3f}")
    if name in {"concept_map", "dossier_map"}:
        key = "verdict" if name == "concept_map" else "tile_status"
        colours = {}
        for row, (rect, _, colour) in zip(report.table(name), panels, strict=True):
            status = row[key]
            x0, y0, x1, y1 = rect
            assert [c for label, x, y, c in words if label == status
                    and x0 < x < x1 and y0 < y < y1] == [colour]
            assert colours.setdefault(status, colour) == colour
        assert len(set(colours.values())) == len(colours)
        print(sorted((round(luminance(to_rgb(c)), 4), s) for s, c in colours.items()))
