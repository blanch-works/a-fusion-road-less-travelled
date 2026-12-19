"""Rebuild the report figures from their pinned tables."""
from __future__ import annotations

import argparse
import csv
import re
import textwrap
from dataclasses import dataclass
from decimal import Decimal
from io import StringIO
from math import ceil
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.figure import Figure
from matplotlib.patches import FancyArrowPatch, Rectangle
from matplotlib.ticker import MultipleLocator, NullLocator, StrMethodFormatter


PROJECT = Path(__file__).resolve().parents[1]
REPORT = "report" if (PROJECT / "report/figures").is_dir() else "publication_draft"
ROOT = PROJECT / REPORT / "figures"
WIDTH = 880  # layout points, also the intended display width in pixels
INK, BLUE, ORANGE, GREEN = "#303841", "#176497", "#B3480C", "#177667"
STYLE = {
    "font.family": "DejaVu Sans", "font.size": 13, "text.color": INK,
    "axes.edgecolor": INK, "axes.labelcolor": INK,
    "xtick.color": INK, "ytick.color": INK, "axes.spines.top": False,
    "axes.spines.right": False, "svg.hashsalt": "fusion-report",
    "svg.fonttype": "path", "figure.facecolor": "white",
}


@dataclass(frozen=True)
class Theme:
    paper: str = "white"
    ink: str = INK
    blue: str = BLUE
    orange: str = ORANGE
    green: str = GREEN
    preliminary: str = "#596571"
    beam: str = "#717B85"
    mixed: str = INK
    dropped: str = GREEN
    tile_alpha: float = .055
    audit_alpha: float = .045
    flank_alpha: float = .085
    min_line_alpha: float = 0


LIGHT = Theme()


def dark_theme():
    css = (PROJECT / "site_src/site.css").read_text(encoding="utf-8")
    _, block = re.findall(r":root\s*\{([^}]+)\}", css.split("@media print")[0])
    c = dict(re.findall(r"--(\w+):\s*(#[\da-fA-F]{6});", block))
    # A second neutral for the fifth bar and the sixth dossier status.
    muted, rule, panel = (np.array(mpl.colors.to_rgb(c[k])) for k in ("muted", "rule", "panel"))
    grey = mpl.colors.to_hex(.7*muted + .3*rule)
    # Match the average brightness of the site's panels with a wash of ink.
    paper, ink = (np.array(mpl.colors.to_rgb(c[k])) for k in ("paper", "ink"))
    wash = round(float((panel-paper).mean() / (ink-paper).mean()), 3)
    return Theme(c["paper"], c["ink"], c["blue"], c["orange"], c["green"],
                 preliminary=c["muted"], beam=grey, mixed=grey, dropped=c["muted"],
                 tile_alpha=.085, audit_alpha=wash, flank_alpha=.12, min_line_alpha=.42)


def table(name, root=ROOT):
    with (root / "data" / f"{name}.tsv").open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def canvas(height):
    return Figure(figsize=(WIDTH / 72, height / 72), dpi=72)


def box(fig, x, y, width, height):
    """Coordinates in points from the top left."""
    h = fig.get_figheight() * 72
    return [x / WIDTH, 1 - (y + height) / h, width / WIDTH, height / h]


def label(fig, x, y, s, **kwargs):
    fig.text(*box(fig, x, y, 0, 0)[:2], s, va="center", **kwargs)


def heading(fig, title, subtitle):
    label(fig, 16, 26, title, fontsize=23, weight="bold")
    label(fig, 16, 56, subtitle, fontsize=14)


def number(value):
    """Retain the source's trailing zeroes."""
    whole, dot, fraction = value.partition(".")
    return f"{int(whole):,}{dot}{fraction}".replace("-", "−")


def gap_label(value, calculation):
    """Round calculated factors only. Keep the precision of quoted values."""
    if not calculation:
        return number(value)
    ratio = Decimal(value)
    rounded = ratio.quantize(Decimal(1).scaleb(ratio.adjusted() - 2))
    return f"{rounded:,f}"


def gap_scoreboard(rows, theme=LIGHT):
    factors = [r for r in rows if r["unit"] == "×"]
    misses = [r for r in rows if r["unit"] == "%"]
    step = 30
    bottom = 137 + len(factors) * step
    fig = canvas(bottom + 142)
    heading(fig, "How many times short?",
            "Requirement divided by what was available. Each step along the top scale multiplies by ten.")
    label(fig, 16, 88, "Project cases", weight="bold", color=theme.blue)
    label(fig, 151, 88, "◆  Published point requires", weight="bold", color=theme.orange)
    label(fig, 864, 88, "●  Single value      ▬  Range      ≥  At least", ha="right")
    label(fig, 16, bottom + 58, "Misses of under 10%", fontsize=17, weight="bold")
    label(fig, 350, bottom + 58, "Percentage below target on a linear scale")
    for group, top, log in [(factors, 137, True), (misses, bottom + 80, False)]:
        ax = fig.add_axes(box(fig, 350, top, 365, step * len(group)))
        if log:
            ax.set_xscale("log")
            ax.set_xlim(1, 250000)
            ticks = [10**i for i in range(6)]
            ax.set_xticks(ticks, [f"{x:,}" for x in ticks])
            ax.xaxis.set_minor_locator(NullLocator())
            ax.tick_params(labeltop=True)
        else:
            ax.set_xlim(0, 10)
            ax.set_xticks(range(0, 11, 2), [f"{x}%" for x in range(0, 11, 2)])
        ax.set_ylim(len(group) - 0.5, -0.5)
        ax.set_yticks([])
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=6)
        ax.grid(axis="x", color=theme.ink, alpha=max(theme.min_line_alpha, 0.18))
        for i, r in enumerate(group):
            colour = theme.blue if r["comparison"] == "project" else theme.orange
            y = top + (i + 0.5) * step
            if r["comparison"] == "published":
                label(fig, 6, y, "◆", color=colour)
            label(fig, 22, y, r["label"], color=colour, weight="bold")
            value = float(r["value"])
            display = gap_label(r["value"], r["calculation"])
            if r["high"]:
                ax.plot([value, float(r["high"])], [i, i], color=colour,
                        linewidth=8, solid_capstyle="butt")
                display += "–" + gap_label(r["high"], r["high_calculation"])
            else:
                ax.plot(value, i, "o", ms=9, color=colour)
            label(fig, 864, y, r["qualifier"] + display + r["unit"], ha="right", weight="bold")
    return fig


def by_family(rows):
    groups = {}
    for r in rows:
        groups.setdefault(r["family"], []).append(r)
    return groups


def tile(fig, theme, x, y, width, height, colour):
    for w, opacity in [(width, theme.tile_alpha), (3, 1)]:
        left, base, dx, dy = box(fig, x, y, w, height)
        fig.add_artist(Rectangle((left, base), dx, dy, transform=fig.transFigure,
                                 color=colour, alpha=opacity, linewidth=0))


def concept_map(rows, theme=LIGHT):
    colours = {"Closed": theme.orange, "Touched": theme.blue, "Untouched": theme.ink,
               "Excluded": theme.green, "Dropped": theme.dropped}
    groups = by_family(rows)
    columns, pitch, step = 4, 214, 70
    height = 103 + sum(37 + step * ceil(len(group) / columns) for group in groups.values())
    fig = canvas(height)
    heading(fig, f"The {len(rows)} survey entries",
            "These labels record what the survey covered at the time. See Figure D for the dossier verdicts.")
    label(fig, 16, 79, "Numbers point to related dossiers. A dash means none was listed. Closed includes parked variants.")
    top = 96
    for family, group in groups.items():
        label(fig, 16, top + 16, family, fontsize=17, weight="bold")
        top += 37
        for index, row in enumerate(group):
            line, col = divmod(index, columns)
            x, y = 16 + col * pitch, top + line * step
            status = row["verdict"]
            colour = colours[status]
            width = pitch - 8
            tile(fig, theme, x, y, width, step - 7, colour)
            name = textwrap.fill(row["tile"], width=25, break_on_hyphens=False)
            label(fig, x + 11, y + 21, name)
            label(fig, x + 11, y + 50, status, color=colour, weight="bold")
            label(fig, x + width - 9, y + 50, row["dossier"] or "—", ha="right")
        top += step * ceil(len(group) / columns)
    return fig


def dossier_map(rows, theme=LIGHT):
    """Read the chair's groups in table order, three dossiers across."""
    colours = {"Closed": theme.orange, "Parked": theme.blue, "Open": theme.green, "Conditional": theme.ink,
               "Preliminary": theme.preliminary, "Mixed": theme.mixed}
    groups = by_family(rows)
    columns, step = 3, 93
    pitch = (WIDTH - 24) / columns
    height = 104 + sum(37 + step * ceil(len(group) / columns) for group in groups.values())
    fig = canvas(height)
    heading(fig, f"Where the {len(rows)} dossiers stand",
            "Each tile gives the dossier number, its verdict and one problem or open question.")
    label(fig, 16, 79, "A verdict can cover several variants. The problem shown may apply to just one of them.")
    top = 94
    for family, group in groups.items():
        label(fig, 16, top + 16, family, fontsize=17, weight="bold")
        top += 37
        for index, row in enumerate(group):
            line, col = divmod(index, columns)
            x, y = 16 + col * pitch, top + line * step
            status = row["tile_status"]
            colour = colours[status]
            tile(fig, theme, x, y, pitch - 8, 86, colour)
            title = f'{row["dossier"]}   {row["label"]}'
            label(fig, x + 11, y + 15, title, weight="bold")
            label(fig, x + 11, y + 36, status, color=colour, weight="bold")
            problem = row["stopper"]
            if len(problem) > 34:
                # Balance both lines so the last word needn't sit on its own.
                mid = min((i for i, c in enumerate(problem) if c == " "),
                          key=lambda i: abs(i - len(problem) / 2))
                problem = problem[:mid] + "\n" + problem[mid + 1:]
            label(fig, x + 11, y + 63, problem)
        top += step * ceil(len(group) / columns)
    return fig


def power_grid(fig, series, theme):
    """Keep the two estimates apart from the three calculated grids."""
    label(fig, 16, 96, "a   Adverse cycle-average input (MW)", weight="bold", fontsize=17)
    label(fig, 447, 96, "●  Lossless carry-over", color=theme.blue, weight="bold")
    label(fig, 644, 96, "■  Instantaneous metering", color=theme.orange, weight="bold")
    ax = fig.add_axes(box(fig, 77, 129, 781, 262))
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=8)
    ax.yaxis.set_major_locator(MultipleLocator(10))
    ax.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    ax.grid(axis="y", color=theme.ink, alpha=max(theme.min_line_alpha, 0.12))
    ax.set_xlim(-0.5, 4.5)
    ax.margins(y=0.19)
    ax.axvline(2.5, color=theme.ink, lw=1, alpha=max(theme.min_line_alpha, 0.32))
    limit, = series["Limit"]
    ceiling = float(limit["value"])
    for key, colour, marker in [
        ("Lossless carry-over", theme.blue, "o"),
        ("Instantaneous metering", theme.orange, "s"),
    ]:
        rows = series[key]
        values = [float(r["value"]) for r in rows]
        ax.plot(range(3), values[:3], marker=marker, ms=8, lw=2.5, color=colour)
        ax.plot([3, 4], values[3:], marker, ms=8, markeredgewidth=2,
                markerfacecolor=theme.paper, color=colour)
        for i, row in enumerate(rows):
            dy = 16 if values[i] >= ceiling else -17
            ax.annotate(number(row["value"]), (i, values[i]), (0, dy),
                        textcoords="offset points", color=colour, weight="bold",
                        ha="center", va="center")
    ticks = [r["label"] for r in series["Lossless carry-over"]]
    ax.set_xticks(range(len(ticks)), ticks)
    ax.text(1, -0.17, "Calculated grids", transform=ax.get_xaxis_transform(),
            weight="bold", ha="center")
    ax.text(3.5, -0.17, "Extrapolated limits", transform=ax.get_xaxis_transform(),
            weight="bold", ha="center")
    ax.axhline(ceiling, color=theme.ink, ls="--", lw=1.65, zorder=1)
    ax.annotate(f'{limit["label"]}  {number(limit["value"])} MW', (-0.48, ceiling),
                (0, 7), textcoords="offset points", weight="bold")


def purge_changes(fig, series, theme):
    label(fig, 16, 485, "b   What the purge adds to steady operation (MW)", weight="bold", fontsize=17)
    label(fig, 16, 513, "Finest grid with lossless carry-over. Both cases include the same allowance for stabilisation.")
    ax = fig.add_axes(box(fig, 106, 539, 750, 100))
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=8)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color=theme.ink, alpha=max(theme.min_line_alpha, 0.15))
    ax.axvline(0, color=theme.ink, lw=1)
    ax.xaxis.set_major_locator(MultipleLocator(100))
    ax.margins(x=0.03, y=0.12)
    cases = ["Clean", "Adverse"]
    ax.set_yticks([1, 0], cases, weight="bold")
    colours = [theme.blue, theme.green, theme.ink, theme.orange, theme.beam]
    direct = ["Extra electron heating", "Refill", "Ions", "", ""]
    # Each column in the key follows its segment from left to right.
    for index, case in enumerate(cases):
        left = 0
        for row, colour, name in zip(series[case], colours, direct, strict=True):
            value = float(row["value"])
            ax.barh(1 - index, value, left=left if value > 0 else 0, height=0.64,
                    color=colour, edgecolor=theme.paper, linewidth=1)
            if name:
                ax.text(left + value / 2, 1 - index, name, color=theme.paper, weight="bold",
                        ha="center", va="center")
            if value > 0:
                left += value
    for i, case in enumerate(cases):
        label(fig, 16, 722 + 26 * i, case, weight="bold")
    for j, x in zip([4, 0, 1, 2, 3], [158, 345, 523, 655, 794], strict=True):
        label(fig, x, 693, series["Clean"][j]["label"], ha="center",
              color=colours[j], weight="bold")
        for i, case in enumerate(cases):
            label(fig, x, 722 + 26 * i, number(series[case][j]["value"]), ha="center")


def pulsed_purge(rows, theme=LIGHT):
    series = {}
    for row in rows:
        series.setdefault(row["series"], []).append(row)
    fig = canvas(773)
    heading(fig, "The two-end helium purge",
            "With gradual refill, both adverse estimates exceeded the power budget on the finest grid.")
    power_grid(fig, series, theme)
    purge_changes(fig, series, theme)
    return fig


def sample_end_cell(output):
    """Sample the actual M faces, then the analytic continuation to the wall."""
    if __package__:
        from . import t298_geometry as geometry
    else:
        import t298_geometry as geometry

    profile = geometry.profile("M")
    faces = geometry.full_geometry("M").z
    extension = np.linspace(profile.z_O, profile.z_O + geometry.E_EXP, 129)
    z = np.concatenate((faces, extension[1:]))
    field = geometry.B0_REF * profile.r(z)
    potential = geometry.T_KEV * profile.phi(z)
    stations = {
        z[0]: ("Choke", "205–210", "Strongest field"),
        profile.z_b: ("Field minimum", "81–83", "Potential dip"),
        profile.z_p: ("Electric peak", "85–87", "On the field rise"),
        profile.z_O: ("Outer mirror", "89–91", "Second field peak"),
        z[-1]: ("Expander end", "44", "At the wall"),
    }
    directory = output / "data"
    directory.mkdir(exist_ok=True)
    with (directory / "end_cell.tsv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["label", "kind", "z_m", "field_T", "potential_kV", "helium_keV",
                         "z_tick", "field_tick", "energy_tick", "helium_tick", "reference_T",
                         "pins", "note"])
        for pos, b, v in zip(z, field, potential, strict=True):
            name, source, note = stations.get(pos, ("Profile", "", "Sample along the axis."))
            pins = ("[scripts/t298_geometry.py:4–6] [scripts/t298_geometry.py:22–33] "
                    f"[scripts/t298_geometry.py:93–130] [{REPORT}/killers.md:104]")
            if source:
                table = ("report/audit/evidence_for_release.md:325–332" if REPORT == "report"
                         else "notes/t289_end_cell_profile.md:18–25")
                pins += f" [scripts/t298_geometry.py:{source}] [{table}]"
            elif pos > profile.z_O:
                pins += " [scripts/t298_geometry.py:44]"
            else:
                pins += " [scripts/t298_geometry.py:200–213]"
            distance = f"{pos:.2f}".rstrip("0").rstrip(".") if source or pos in extension[::32] else ""
            b_tick = f"{b:.2f}".rstrip("0").rstrip(".") if source else ""
            v_tick = str(round(float(v))) if source else ""
            he_tick = str(round(float(2 * v))) if source else ""
            writer.writerow([name, "mark" if source else "sample", pos, b, v, 2 * v,
                             distance, b_tick, v_tick, he_tick, f"{geometry.B0_REF:g}", pins, note])


def end_cell(rows, theme=LIGHT):
    marks = [r for r in rows if r["kind"] == "mark"]
    choke, dip, peak, mirror, wall = marks
    z = [float(r["z_m"]) for r in rows]
    fig = canvas(700)
    heading(fig, "Along the axis of a pumped mirror end",
            f'The {choke["reference_T"]} T reference profile, from the magnetic throat through the expander.')
    field = fig.add_axes(box(fig, 72, 167, 780, 166))
    energy = fig.add_axes(box(fig, 72, 402, 780, 221), sharex=field)
    for ax in (field, energy):
        ax.set_xlim(z[0], z[-1])
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=8)
        ax.axvspan(z[0], float(peak["z_m"]), color=theme.blue, alpha=theme.flank_alpha, lw=0)
        for station in marks:
            ax.axvline(float(station["z_m"]), lw=0.9, color=theme.ink, alpha=0.48, clip_on=False)
        ax.grid(axis="y", color=theme.ink, alpha=max(theme.min_line_alpha, 0.12))
    # Staggered leaders keep the closely spaced features at their true positions.
    for station, x, align in zip(marks, [0, .21, .40, .61, 1],
                                 ["left", "center", "center", "center", "right"], strict=True):
        pos = float(station["z_m"])
        field.annotate("", (pos, 1), (x, 1.17), xycoords=field.get_xaxis_transform(),
                       textcoords="axes fraction", annotation_clip=False,
                       arrowprops=dict(arrowstyle="-", color=theme.ink, lw=0.85, alpha=0.65,
                                       shrinkA=0, shrinkB=0))
        field.text(x, 1.37, station["label"], ha=align, weight="bold", transform=field.transAxes)
        field.text(x, 1.23, station["note"], ha=align, transform=field.transAxes)
    field.plot(z, [float(r["field_T"]) for r in rows], color=theme.blue, lw=2.6)
    field.set_ylim(bottom=0)
    field.tick_params(labelbottom=False)
    field.set_yticks([0, *[float(r["field_T"]) for r in (mirror, choke)]],
                     [choke["energy_tick"], mirror["field_tick"], choke["field_tick"]])
    field.text(.43, .78, "Magnetic field (T)", transform=field.transAxes,
               color=theme.blue, weight="bold", fontsize=16)
    for r, offset in [(dip, (0, 20)), (peak, (10, 40)), (wall, (-32, 17))]:
        xy = float(r["z_m"]), float(r["field_T"])
        field.plot(*xy, "o", ms=5, color=theme.blue, clip_on=False)
        field.annotate(r["field_tick"] + " T", xy, offset, textcoords="offset points",
                       ha="center", color=theme.blue, weight="bold")
    label(fig, 72, 365, "Inner flank", color=theme.blue, weight="bold")
    field.annotate("", (z[0], -.095), (float(peak["z_m"]), -.095),
                   xycoords=field.get_xaxis_transform(), annotation_clip=False,
                   arrowprops=dict(arrowstyle="|-|", color=theme.blue, shrinkA=0, shrinkB=0))
    energy.axhline(0, lw=1, color=theme.ink, alpha=.7)
    energy.plot(z, [float(r["potential_kV"]) for r in rows], color=theme.green, lw=2.5)
    energy.plot(z, [float(r["helium_keV"]) for r in rows], color=theme.orange, lw=2.2, ls="--")
    energy.set_yticks([float(r["potential_kV"]) for r in (mirror, choke, peak)]
                      + [float(r["helium_keV"]) for r in (mirror, peak)],
                      [number(r["energy_tick"]) for r in (mirror, choke, peak)]
                      + [number(r["helium_tick"]) for r in (mirror, peak)])
    ticks = [r for r in rows if r["z_tick"]]
    energy.set_xticks([float(r["z_m"]) for r in ticks], [r["z_tick"] for r in ticks])
    energy.set_xlabel("Distance along the axis from the choke (m)", labelpad=13, weight="bold")
    for y, colour, style, name in [
        (.82, theme.green, "-", "Potential (kV) · fuel ion potential energy (keV)"),
        (.66, theme.orange, "--", "Doubly charged helium potential energy (keV)"),
    ]:
        energy.plot([.36, .43], [y, y], style, color=colour, lw=2.5, transform=energy.transAxes)
        energy.text(.45, y, name, va="center", color=colour, weight="bold",
                    transform=energy.transAxes, fontsize=14)
    return fig


def workflow(rows, theme=LIGHT):
    parts = {}
    for row in rows:
        parts.setdefault(row["part"], []).append(row)

    def wrap(row, key="label"):
        return row[key].replace("|", "\n")

    def rectangle(x, y, width, height, **style):
        left, base, dx, dy = box(fig, x, y, width, height)
        fig.add_artist(Rectangle((left, base), dx, dy, transform=fig.transFigure, **style))

    fig = canvas(734)
    heading(fig, *(wrap(r) for r in parts["heading"]))
    width, gap = 126, 18
    for i, step in enumerate(parts["step"]):
        left = 16 + i * (width + gap)
        colour = theme.green if i == len(parts["step"]) - 1 else theme.blue
        rectangle(left, 82, width, 124, edgecolor=colour, facecolor=theme.paper, linewidth=1.3)
        if i:
            fig.add_artist(FancyArrowPatch(
                box(fig, left - gap + 1, 144, 0, 0)[:2], box(fig, left - 1, 144, 0, 0)[:2],
                transform=fig.transFigure, arrowstyle="-|>", mutation_scale=12,
                shrinkA=0, shrinkB=0, lw=1.2, color=theme.ink,
            ))
        label(fig, left + width / 2, 109, wrap(step), color=colour,
              ha="center", weight="bold", fontsize=14)
        label(fig, left + width / 2, 164, wrap(step, "detail"), ha="center")
    label(fig, 16, 226, wrap(parts["exempt"][0]))
    audits, dependencies, review, draft, calibration, hits = map(wrap, parts["section"])
    label(fig, 16, 266, audits, weight="bold", fontsize=19)
    for x, w, title in [(16, 246, dependencies), (274, 332, review), (618, 246, draft)]:
        rectangle(x, 289, w, 330, facecolor=theme.ink, alpha=theme.audit_alpha, lw=0)
        label(fig, x + w / 2, 318, title, ha="center", weight="bold", fontsize=15)

    for group, x, offset, colours in [
        ("dependencies", 16, 59, (theme.blue, theme.blue, theme.orange, theme.green)),
        ("draft", 618, 77, (theme.blue, theme.orange, theme.orange, theme.orange)),
    ]:
        for i, (row, colour) in enumerate(zip(parts[group], colours, strict=True)):
            y = 382 + i * 64
            label(fig, x + offset, y, row["value"], fontsize=18, weight="bold",
                  ha="right", color=colour)
            label(fig, x + offset + 10, y, wrap(row))

    # Keep the two review populations separate, including the printed dash.
    header = parts["reviews"][0]
    for column, x in zip(parts["reviews"], [287, 470, 557], strict=True):
        align = "left" if column == header else "center"
        label(fig, x, 373, wrap(column), ha=align, weight="bold", fontsize=12.5)
        for i, item in enumerate(column["value"].split("|")):
            label(fig, x, 415 + 24 * i, item, ha=align, color=theme.orange if i == 3 else theme.ink,
                  weight="bold" if i in (0, 3) else "normal")
    tests, changes = parts["followup"]
    label(fig, 440, 574, tests["value"] + " " + wrap(tests), ha="center")
    label(fig, 440, 598, changes["value"] + " " + wrap(changes),
          color=theme.orange, weight="bold", fontsize=15, ha="center")

    label(fig, 16, 655, calibration, fontsize=17, weight="bold")
    label(fig, 16, 684, hits, weight="bold", color=theme.blue)
    for row, x in zip(parts["calibration"], [412, 720], strict=True):
        label(fig, x, 655, wrap(row), weight="bold", ha="center", fontsize=14)
        label(fig, x, 684, row["value"], color=theme.blue, weight="bold", ha="center", fontsize=18)
    label(fig, 16, 717, wrap(parts["sample"][0]))
    return fig


FIGURES = {
    "gap_scoreboard": gap_scoreboard,
    "concept_map": concept_map,
    "pulsed_purge": pulsed_purge,
    "dossier_map": dossier_map,
    "end_cell": end_cell,
    "workflow": workflow,
}


def render(output, theme, suffix, preview=None):
    style = dict(STYLE)
    for key in ("text.color", "axes.edgecolor", "axes.labelcolor", "xtick.color", "ytick.color"):
        style[key] = theme.ink
    style["figure.facecolor"] = style["axes.facecolor"] = theme.paper
    with mpl.rc_context(style):
        for name, draw in FIGURES.items():
            fig = draw(table(name, output if name == "end_cell" else ROOT), theme)
            svg = StringIO()
            fig.savefig(svg, format="svg", metadata={"Date": None})
            # Matplotlib leaves spaces in paths. Match the repository's LF checkouts.
            lines = (line.rstrip() for line in svg.getvalue().splitlines())
            (output / f"{name}{suffix}.svg").write_text(
                "\n".join(lines) + "\n", encoding="utf-8", newline="\n"
            )
            if not suffix:
                fig.savefig(output / f"{name}.png", dpi=1800 * 72 / WIDTH)
            elif preview:
                preview.mkdir(parents=True, exist_ok=True)
                fig.savefig(preview / f"{name}{suffix}.png", dpi=72)


def build(output=ROOT, *, dark_only=False, preview=None):
    if not dark_only:
        sample_end_cell(output)
        render(output, LIGHT, "")
    render(output, dark_theme(), ".dark", preview)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dark-only", action="store_true", help="Use the pinned tables without rewriting light files")
    parser.add_argument("--with-concepts", action="store_true", help="Refresh the site's dark concept SVGs too")
    parser.add_argument("--preview", action="store_true", help="Render dark PNGs for local review")
    args = parser.parse_args()
    build(dark_only=args.dark_only, preview=PROJECT / "build/figure_preview" if args.preview else None)
    if args.with_concepts:
        if __package__:
            from . import make_concept_pictures as concepts
        else:
            import make_concept_pictures as concepts
        for draw in concepts.PICTURES:
            pic = draw()
            target = concepts.OUT / (pic.slug + ".dark.svg")
            data = pic.svg(concepts.DARK)
            if not target.exists() or target.read_bytes() != data:
                target.write_bytes(data)
