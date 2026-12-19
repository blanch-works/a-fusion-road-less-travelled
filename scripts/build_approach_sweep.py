"""Build the fusion-approach landscape sweep workbook (sweep/fusion_approach_sweep.xlsx).

The data live in sweep/approaches_mcf_icf.json and sweep/approaches_crosscut.json
(one record per approach), sweep/top_picks.json and sweep/papers.json (reference
list with download status). This script only lays
them out: scores are live formulas, weights are editable on the Scoring sheet.

    .venv\\Scripts\\python.exe scripts\\build_approach_sweep.py
"""

from __future__ import annotations

import json
from pathlib import Path

from openpyxl import Workbook
from openpyxl.formatting.rule import ColorScaleRule
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.datavalidation import DataValidation
from openpyxl.worksheet.table import Table, TableStyleInfo

ROOT = Path(__file__).resolve().parents[1]
SWEEP = ROOT / "sweep"

# (key, header, width, wrap)
COLUMNS = [
    ("id", "ID", 7, False),
    ("name", "Approach", 30, True),
    ("family", "Family", 16, True),
    ("status", "Project status", 15, True),
    (None, "Opportunity (0-10)", 12, False),  # formula
    (None, "Rank", 7, False),  # formula
    ("scope", "Scope for discovery (1-5)", 11, False),
    ("payoff", "Payoff if it works (1-5)", 11, False),
    ("cred", "Physics credibility (1-5)", 11, False),
    ("fit", "PC compute fit (1-5)", 11, False),
    ("align", "Tool alignment (1-5)", 11, False),
    ("excite", "Excitement (1-5)", 11, False),
    ("depth", "Research depth", 16, True),
    ("first_project", "First PC project (falsifiable)", 60, True),
    ("notes", "Research notes", 70, True),
    ("best", "Best result to date", 40, True),
    ("fuel", "Fuel", 12, True),
    ("players", "Players & funding (2026)", 45, True),
    ("sidelined", "Why sidelined / not mainstream", 45, True),
    ("still_valid", "Is that reason still valid?", 45, True),
    ("bottleneck", "Key bottleneck", 40, True),
    ("modules", "opentrap modules reused", 30, True),
    ("refs", "Key references", 55, True),
    ("papers", "Papers on disk", 30, True),
]

SCORE_KEYS = ["scope", "payoff", "cred", "fit", "align", "excite"]
SCORE_LABELS = {
    "scope": "Scope for discovery",
    "payoff": "Payoff if it works",
    "cred": "Physics credibility",
    "fit": "PC compute fit",
    "align": "Tool alignment",
    "excite": "Excitement",
}
DEFAULT_WEIGHTS = {
    "scope": 0.25,
    "payoff": 0.20,
    "cred": 0.15,
    "fit": 0.15,
    "align": 0.15,
    "excite": 0.10,
}
SCALES = {
    "scope": "5 = thin literature, obvious open questions, few groups; 3 = active niche with a few teams; 1 = saturated, large funded teams own every reduced-model question.",
    "payoff": "5 = would change which fusion concepts are viable (e.g. makes an aneutronic or compact route work); 3 = a real improvement to one concept; 1 = academic interest only.",
    "cred": "5 = established physics, only engineering/parameters uncertain; 3 = plausible but unproven mechanism; 1 = contradicts well-tested physics or rests on unreplicated claims.",
    "fit": "5 = the decisive question is answerable with reduced models on one RTX 4060 Ti in days; 3 = partly, the decisive physics needs 2D/3D but useful bounds are reachable; 1 = needs 3D kinetic/MHD or experiment; a PC cannot move it.",
    "align": "5 = reuses opentrap kernels almost directly (dispersion, test particles, many-pass orbits, mirror Fokker-Planck, 1D PIC); 3 = same skills, new physics module; 1 = unrelated toolchain (radiation-hydro, neutronics, materials, CFD).",
    "excite": "Fable/Opus gut feel for how interesting the open problem is and how likely a small team finds something people did not expect. Subjective by design.",
}

HEADER_FILL = PatternFill("solid", start_color="E8EAF0")
TITLE_FONT = Font(bold=True, size=14)
BOLD = Font(bold=True)
WRAP_TOP = Alignment(wrap_text=True, vertical="top")
TOP = Alignment(vertical="top")
CENTER_TOP = Alignment(horizontal="center", vertical="top")


def load(name: str):
    return json.loads((SWEEP / name).read_text(encoding="utf-8"))


def build_scoring(wb: Workbook) -> dict[str, str]:
    ws = wb.create_sheet("Scoring")
    ws["A1"] = "How the opportunity score works"
    ws["A1"].font = TITLE_FONT
    ws["A2"] = (
        "Opportunity = 2 × product of (score ^ weight) over the six criteria: a weighted geometric mean "
        "on 1-5, stretched to 0-10. A 1 on any heavily weighted criterion drags the whole score down "
        "(as in the 2026-12-05 council's gated geometric mean). Edit the weights in column B; they "
        "should sum to 1. All 1-5 scores are judgement calls by the orchestrator on 2026-12-07."
    )
    ws["A2"].alignment = WRAP_TOP
    ws.merge_cells("A2:C2")
    ws.row_dimensions[2].height = 75
    ws.append([])
    ws.append(["Criterion", "Weight", "What the 1-5 scale means"])
    hdr = ws.max_row
    for c in range(1, 4):
        ws.cell(hdr, c).font = BOLD
        ws.cell(hdr, c).fill = HEADER_FILL
    refs = {}
    for key in SCORE_KEYS:
        ws.append([SCORE_LABELS[key], DEFAULT_WEIGHTS[key], SCALES[key]])
        r = ws.max_row
        refs[key] = f"Scoring!$B${r}"
        ws.cell(r, 3).alignment = WRAP_TOP
        ws.cell(r, 1).alignment = TOP
        ws.cell(r, 2).alignment = TOP
        ws.cell(r, 2).number_format = "0.00"
    ws.append(["Sum of weights", f"=SUM(B{hdr + 1}:B{ws.max_row})", ""])
    ws.cell(ws.max_row, 1).font = BOLD
    ws.cell(ws.max_row, 2).number_format = "0.00"
    ws.append([])
    ws.append(["Project status values", "", ""])
    ws.cell(ws.max_row, 1).font = BOLD
    for s, d in [
        ("Active", "Current main line of work (F-001)."),
        ("Covered", "Scored by the 2026-12-05 council and built on, or a direct part of the active line."),
        ("Council-scored", "Scored by the 2026-12-05 council, not pursued yet."),
        ("Retired", "Retired by the council or by our own results."),
        ("New", "Added by this sweep (2026-12-07)."),
    ]:
        ws.append([s, "", d])
        ws.cell(ws.max_row, 3).alignment = WRAP_TOP
    ws.column_dimensions["A"].width = 24
    ws.column_dimensions["B"].width = 10
    ws.column_dimensions["C"].width = 110
    return refs


def build_approaches(wb: Workbook, rows: list[dict], wref: dict[str, str]) -> None:
    ws = wb.active
    ws.title = "Approaches"
    ws.append([h for _, h, _, _ in COLUMNS])
    for c in range(1, len(COLUMNS) + 1):
        cell = ws.cell(1, c)
        cell.font = BOLD
        cell.fill = HEADER_FILL
        cell.alignment = Alignment(wrap_text=True, vertical="bottom")
    ws.row_dimensions[1].height = 48
    col_of = {key: get_column_letter(i + 1) for i, (key, *_rest) in enumerate(COLUMNS) if key}
    score_col = get_column_letter(5)
    rank_col = get_column_letter(6)
    n = len(rows)
    last = n + 1
    for i, rec in enumerate(rows):
        r = i + 2
        for j, (key, _h, _w, wrap) in enumerate(COLUMNS):
            c = j + 1
            if key is None:
                continue
            v = rec.get(key, "")
            if isinstance(v, list):
                v = "\n".join(v)
            cell = ws.cell(r, c, v)
            cell.alignment = WRAP_TOP if wrap else (CENTER_TOP if key in SCORE_KEYS else TOP)
        prod = "*".join(f"POWER({col_of[k]}{r},{wref[k]})" for k in SCORE_KEYS)
        ws[f"{score_col}{r}"] = f"=ROUND(2*{prod},1)"
        ws[f"{score_col}{r}"].number_format = "0.0"
        ws[f"{score_col}{r}"].alignment = CENTER_TOP
        ws[f"{score_col}{r}"].font = BOLD
        ws[f"{rank_col}{r}"] = f"=RANK({score_col}{r},${score_col}$2:${score_col}${last})"
        ws[f"{rank_col}{r}"].alignment = CENTER_TOP
    for j, (_k, _h, w, _wrap) in enumerate(COLUMNS):
        ws.column_dimensions[get_column_letter(j + 1)].width = w
    ref = f"A1:{get_column_letter(len(COLUMNS))}{last}"
    tab = Table(displayName="Approaches", ref=ref)
    tab.tableStyleInfo = TableStyleInfo(name="TableStyleLight1", showRowStripes=False)
    ws.add_table(tab)
    ws.freeze_panes = "C2"
    # score colour scales
    ws.conditional_formatting.add(
        f"{score_col}2:{score_col}{last}",
        ColorScaleRule(start_type="min", start_color="FFFFFF", end_type="max", end_color="63BE7B"),
    )
    first_s, last_s = col_of["scope"], col_of["excite"]
    ws.conditional_formatting.add(
        f"{first_s}2:{last_s}{last}",
        ColorScaleRule(start_type="num", start_value=1, start_color="F8CBAD",
                       mid_type="num", mid_value=3, mid_color="FFFFFF",
                       end_type="num", end_value=5, end_color="A9D08E"),
    )
    dv = DataValidation(type="whole", operator="between", formula1="1", formula2="5", allow_blank=False)
    dv.error = "Scores are whole numbers 1-5"
    ws.add_data_validation(dv)
    dv.add(f"{first_s}2:{last_s}{last}")


def build_picks(wb: Workbook, picks: list[dict]) -> None:
    ws = wb.create_sheet("Top picks")
    ws["A1"] = "Where a one-PC lab has the best chance of finding something new (orchestrator's reading, 2026-12-07)"
    ws["A1"].font = TITLE_FONT
    hdr = ["Pick", "ID", "Approach", "Why now", "First project and kill criterion", "Cost on this PC", "Reuses"]
    ws.append([])
    ws.append(hdr)
    for c in range(1, len(hdr) + 1):
        ws.cell(3, c).font = BOLD
        ws.cell(3, c).fill = HEADER_FILL
    for p in picks:
        ws.append([p["pick"], p["id"], p["name"], p["why"], p["project"], p["cost"], p["reuses"]])
        for c in range(1, len(hdr) + 1):
            ws.cell(ws.max_row, c).alignment = WRAP_TOP
    for col, w in zip("ABCDEFG", [6, 7, 28, 60, 70, 22, 26]):
        ws.column_dimensions[col].width = w
    ws.freeze_panes = "A4"


def build_papers(wb: Workbook, papers: list[dict]) -> None:
    ws = wb.create_sheet("Papers")
    hdr = ["Approach IDs", "Reference", "Link / ID", "Access", "Status", "Local file"]
    ws.append(hdr)
    for c in range(1, len(hdr) + 1):
        ws.cell(1, c).font = BOLD
        ws.cell(1, c).fill = HEADER_FILL
    for p in papers:
        ws.append([p["ids"], p["ref"], p["link"], p["access"], p["status"], p.get("file", "")])
        for c in range(1, len(hdr) + 1):
            ws.cell(ws.max_row, c).alignment = WRAP_TOP
    for col, w in zip("ABCDEF", [12, 70, 40, 11, 18, 50]):
        ws.column_dimensions[col].width = w
    tab = Table(displayName="Papers", ref=f"A1:F{ws.max_row}")
    tab.tableStyleInfo = TableStyleInfo(name="TableStyleLight1", showRowStripes=False)
    ws.add_table(tab)
    ws.freeze_panes = "A2"


def main() -> None:
    rows = load("approaches_mcf_icf.json") + load("approaches_crosscut.json")
    picks = load("top_picks.json")
    papers = load("papers.json")
    ids = [r["id"] for r in rows]
    assert len(ids) == len(set(ids)), "duplicate approach IDs"
    for r in rows:
        for k in SCORE_KEYS:
            assert isinstance(r[k], int) and 1 <= r[k] <= 5, (r["id"], k, r[k])
    wb = Workbook()
    wref = build_scoring(wb)
    build_approaches(wb, rows, wref)
    build_picks(wb, picks)
    build_papers(wb, papers)
    wb.move_sheet("Scoring", offset=2)  # order: Approaches, Top picks, Papers, Scoring
    out = SWEEP / "fusion_approach_sweep.xlsx"
    wb.save(out)
    print(f"wrote {out} ({len(rows)} approaches, {len(picks)} picks, {len(papers)} papers)")


if __name__ == "__main__":
    main()
