"""Offline HTML edition of the public report. See site_src/README.md."""
from __future__ import annotations

import argparse
import csv
import datetime
import hashlib
import io
import json
import posixpath
import re
import tempfile
import textwrap
import time
import xml.etree.ElementTree as ET
from collections import Counter
from dataclasses import dataclass, field
from html import escape, unescape
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import urlsplit

if __package__:
    from . import site_privacy
else:
    import site_privacy

ROOT = Path(__file__).resolve().parents[1]
ASSETS = ROOT / "site_src"
MARK = re.compile(r"\[\^([1-9]\d*)\]")
IMAGE = re.compile(r"!\[([^\[\]!\x00-\x1f]+)\]\(((?:\.\./)?figures/[\w-]+\.svg)\)")
CAPTION = re.compile(r"\*\*Figure [A-F] · [^*]+\.\*\*(?: .+)?")
TOKEN = re.compile(
    r"(?P<strong>\*\*[^*\n]+\*\*)|(?P<em>\*[^*\n]+\*)|(?P<code>\x60[^\x60]+\x60)"
    r"|(?P<note>\[\^[1-9]\d*\])|(?P<link>\[[^\[\]]+\]\([^\s()]+\))"
    r"|(?P<cite>\[(?!\^)[^\[\]]+\](?!\(|\[(?!\^)))|(?P<symbol>\bS\*(?!\*))"
    r"|(?P<bad>!\[|[*\x60\\\[\]]|~~|(?<!\w)_[^_]+_(?!\w)|<[a-zA-Z/!]|[\x00-\x1f])"
)


def inline(value, where, text=escape, link=None, note=None):
    """Tokenise first. No substitutions over HTML, nested links or raw HTML."""
    parts = []
    start = 0
    for match in TOKEN.finditer(value):
        parts.append(text(value[start:match.start()]))
        kind, raw = match.lastgroup, match[0]
        if kind == "bad":
            raise ValueError(f"{where}: unsupported inline construct {value[match.start():][:24]!r}")
        if kind in ("strong", "em", "code"):
            n = 2 if kind == "strong" else 1
            inner = raw[n:-n]
            content = escape(inner) if kind == "code" else inline(inner, where, text, link, note)
            parts.append(f"<{kind}>{content}</{kind}>")
        elif kind == "link":
            label, target = raw[1:-1].split("](", 1)
            if not re.fullmatch(r"(?:#[\w-]+|[\w./-]+(?:\?plain=1)?(?:#[\w-]+)?|https://[^\s<>\"']+)", target):
                raise ValueError(f"{where}: invalid link {target}")
            parts.append(link(label, target) if link else escape(label))
        elif kind == "note":
            parts.append(note(raw[2:-1]) if note else "")
        else:
            parts.append(escape(raw))
        start = match.end()
    parts.append(text(value[start:]))
    return "".join(parts)


@dataclass(frozen=True)
class Block:
    kind: str
    line: int
    value: str | list


@dataclass
class Chapter:
    path: str
    blocks: list[Block]
    notes: dict[str, Block]

    @property
    def title(self):
        return self.blocks[0].value

    def where(self, block):
        return f"{self.path}:{block.line}"


def parse(path, source):
    rows = source.splitlines()
    blocks, notes, uses = [], {}, set()

    def check(s, line):
        if not s.strip():
            raise ValueError(f"{path}:{line}: empty text")
        if "!" in s:
            raise ValueError(f"{path}:{line}: unsupported exclamation mark or inline image")
        inline(s, f"{path}:{line}")
        uses.update(MARK.findall(s))
        return s

    i = 0
    while i < len(rows):
        line = i + 1
        row = rows[i].rstrip()
        i += 1
        if not row:
            continue
        definition = re.fullmatch(r"\[\^([1-9]\d*)\]: (.+)", row)
        if definition:
            key, value = definition.groups()
            if key in notes or not re.fullmatch(
                r"\[[^\]]+\]\([^)]+\?plain=1#L\d+(?:-L\d+)?\)"
                r"(?:, \[[^\]]+\]\([^)]+\?plain=1#L\d+(?:-L\d+)?\))*", value
            ):
                raise ValueError(f"{path}:{line}: malformed or duplicate footnote")
            notes[key] = Block("note", line, check(value, line))
            continue
        if notes:
            raise ValueError(f"{path}:{line}: text after footnotes")
        heading = re.fullmatch(r"(#{1,4}) (.+)", row)
        if heading:
            kind = f"h{len(heading[1])}"
            value = check(heading[2], line)
        elif row.startswith("!"):
            image = IMAGE.fullmatch(row)
            if not image or not image[1].strip():
                raise ValueError(f"{path}:{line}: invalid figure syntax")
            src = posixpath.normpath(posixpath.join(posixpath.dirname(path), image[2]))
            if posixpath.dirname(src) != "report/figures":
                raise ValueError(f"{path}:{line}: figure outside report/figures")
            if i+1 >= len(rows) or rows[i].strip() or not CAPTION.fullmatch(rows[i+1].rstrip()):
                raise ValueError(f"{path}:{line}: expected a blank line and figure caption")
            kind = "figure"
            value = [src, image[1], check(rows[i+1].rstrip(), i+2)]
            i += 2
        elif row.startswith("|"):
            kind, value = "table", []
            while True:
                if not row.endswith("|"):
                    raise ValueError(f"{path}:{i}: open table row")
                cells = [cell.strip() for cell in row[1:-1].split("|")]
                if value and len(cells) != len(value[0]):
                    raise ValueError(f"{path}:{i}: ragged table")
                if i == line + 1:
                    if not all(re.fullmatch(r":?-+:?", c) for c in cells):
                        raise ValueError(f"{path}:{i}: missing table rule")
                else:
                    value.append([check(c, i) for c in cells])
                if i == len(rows) or not rows[i].startswith("|"):
                    break
                row = rows[i].rstrip()
                i += 1
            if len(value) < 2:
                raise ValueError(f"{path}:{line}: incomplete table")
        elif row.startswith("> "):
            if row.startswith("> >"):
                raise ValueError(f"{path}:{line}: nested quote")
            fact = re.fullmatch(r"> \*\*([^*]+)\*\* · (.+?)(?:\\|<br>)?", row)
            if fact:
                kind, value = "fact", [check(s, line) for s in fact.groups()]
            else:
                kind, value = "blockquote", check(row[2:], line)
        elif row.startswith("- "):
            kind, value = "li", check(row[2:], line)
        else:
            if re.match(r"(?:\s|[#>+!=]|-{2,}|(?:\d+[.)])\s|:::|\*\s|___)", row):
                raise ValueError(f"{path}:{line}: unsupported block {row[:28]!r}")
            kind, value = "p", check(row, line)
        blocks.append(Block(kind, line, value))
    if not blocks or blocks[0].kind != "h1":
        raise ValueError(f"{path}:1: missing title")
    for block in blocks[1:]:
        if block.kind == "h1":
            raise ValueError(f"{path}:{block.line}: second title")
    if uses != set(notes):
        raise ValueError(f"{path}:1: unresolved or unused footnotes {sorted(uses ^ set(notes))}")
    return Chapter(path, blocks, notes)


def render_blocks(blocks, fmt, heading, figure=None):
    result = []
    listing = False
    for b in blocks:
        if listing and b.kind != "li":
            result.append("</ul>")
            listing = False
        if b.kind.startswith("h"):
            result.append(heading(b))
        elif b.kind == "figure" and figure is not None:
            result.append(figure(b))
        elif b.kind == "table":
            result.append('<div class="scroll" tabindex="0"><table><thead>')
            for i, row in enumerate(b.value):
                if i == 1:
                    result.append("</thead><tbody>")
                tag = "td" if i else "th"
                result.append("<tr>" + "".join(f"<{tag}>{fmt(b, s)}</{tag}>" for s in row) + "</tr>")
            result.append("</tbody></table></div>")
        elif b.kind in ("p", "li", "blockquote"):
            if b.kind == "li" and not listing:
                result.append("<ul>")
                listing = True
            result.append(f"<{b.kind}>{fmt(b, b.value)}</{b.kind}>")
        else:
            raise ValueError(f"unexpected {b.kind} on line {b.line}")
    if listing:
        result.append("</ul>")
    return "\n".join(result)


DIRECTIONS = ("Design", "Variant cards", "What was tested", "What stopped it",
              "What would reopen it", "Corrections along the way", "Trace")
FACTS = ("Fuel", "Geometry", "Operating point", "Last decision")
SURVEY = ("Scope", "Survey date", "Scoring", "Remit")


def dossier(doc, survey=False):
    blocks = doc.blocks
    expected = SURVEY if survey else FACTS
    for i, name in enumerate((*expected, "Status"), 1):
        b = blocks[min(i, len(blocks)-1)]
        if b.kind != "fact" or (b.value[0] != name and not (
                name == "Status" and b.value[0].startswith("Status of "))):
            raise ValueError(f"{doc.where(b)}: expected {name}")
    sections = {}
    for i, b in enumerate(blocks[6:], 6):
        if i == 6 and (b.kind != "h2" or b.value != "In plain words"):
            raise ValueError(f"{doc.where(b)}: expected In plain words")
        if b.kind == "fact":
            raise ValueError(f"{doc.where(b)}: extra header fact")
        if b.kind == "h2":
            name = MARK.sub("", b.value)
            if name in sections or name not in (*DIRECTIONS, "In plain words"):
                raise ValueError(f"{doc.where(b)}: unexpected section {name}")
            sections[name] = i
            if i+1 == len(blocks) or blocks[i+1].kind == "h2":
                raise ValueError(f"{doc.where(b)}: empty section")
    for name in ("In plain words", *DIRECTIONS):
        if name not in sections:
            raise ValueError(f"{doc.where(blocks[-1])}: missing {name}")
    if blocks[7].kind != "p" or len(sections) < 3:
        raise ValueError(f"{doc.where(blocks[7])}: expected lead and detail")
    return list(sections.values())[1]


def slug(s):
    return re.sub("[^a-z0-9]+", "-", s.lower()).strip("-")


def plain(value):
    return unescape(re.sub("<[^>]+>", "", inline(value, "plain text")))


def relative(page, dest):
    path, sep, fragment = dest.partition("#")
    return posixpath.relpath(path or "index.html", posixpath.dirname(page)) + sep + fragment


def anchor(href, label, extra=""):
    rel = ' rel="noopener noreferrer"' if href.startswith("https://") else ""
    return f'<a href="{escape(href)}"{rel}{extra}>{escape(label)}</a>'


TEST_ID = re.compile(r"\bT-\d+[a-z]?\b")
CHAPTER_NUMBER = r"(?:0[1-9]|[12]\d|3[0-6])"
INTERNAL = re.compile(
    r"\b(?:D\d+|R\d+|H-\d+|C\d+)[a-z]?\b|"
    r"(?i:\b(?:dossiers?\s*\d+|kill\s+rounds?|chair)\b)|"
    rf"(?i:\b{CHAPTER_NUMBER}_[\w-]+\.md\b)|"
    # A numbered title needs a title after the separator. Ratios and ranges are data.
    rf"(?m:^\s*{CHAPTER_NUMBER}\s*[·:–—-]\s+(?=[A-Za-z]))"
)


@dataclass
class Page:
    path: str
    kind: str
    title: str
    lead: str
    parents: list
    sources: set
    body: str = ""
    figure: str = "concept_map"
    citations: dict = field(default_factory=dict)
    copy_text: set = field(default_factory=set)

    def link(self, dest, label):
        return anchor(relative(self.path, dest), label)


class Renderer:
    def __init__(self, site, page, doc):
        self.site, self.page, self.doc = site, page, doc
        page.sources.add(doc.path)
        self.ids = set()
        self.level = 1

    def link(self, label, target):
        if target.startswith("#"):
            return self.page.link(self.site.routes[self.doc.path] + target, label)
        if target.startswith("https://"):
            parsed = urlsplit(target)
            if parsed.username or not (parsed.hostname in {
                    "doi.org", "arxiv.org", "creativecommons.org", "spdx.org", "opensource.org"}
                    or (self.site.repo and target.startswith(self.site.repo))):
                raise ValueError(f"{self.doc.path}: unexpected external reference")
            self.site.external.add(target)
            return anchor(target, label)
        path, sep, suffix = target.partition("?")
        path, hashmark, fragment = path.partition("#")
        dest = posixpath.normpath(posixpath.join(posixpath.dirname(self.doc.path), path))
        if dest.startswith(("../", "/")) or "\\" in dest:
            raise ValueError(f"{self.doc.path}: unsafe reference {dest}")
        if sep and not self.site.repo:
            if not (self.site.root / dest).is_file():
                self.site.missing.add(dest)
            return escape(label)
        if not (self.site.root / dest).is_file():
            raise ValueError(f"{self.doc.path}: invalid reference {dest}")
        if not sep and dest in self.site.routes:
            suffix = "" if dest == "report/killers.md" else hashmark + fragment
            return self.page.link(self.site.routes[dest] + suffix, label)
        if self.site.repo:
            ref = file_prefix(self.site.repo) + dest + sep + suffix + hashmark + fragment
            self.site.external.add(ref)
            return anchor(ref, label)
        return escape(label)

    def note(self, number):
        """Check exported evidence even where internal pins are invisible."""
        b = self.doc.notes[number]
        links = []
        for match in TOKEN.finditer(b.value):
            if match.lastgroup == "link":
                _, target = match[0][1:-1].split("](", 1)
                link = self.link(number, target)
                if link.startswith("<a "):
                    links.append(link)
        return "<sup>" + " ".join(links) + "</sup>" if links else ""

    def fmt(self, b, value):
        return inline(value, self.doc.where(b), escape, self.link, self.note)

    def heading(self, b, shift):
        level = min(int(b.kind[1]) + shift, self.level + 1, 6)
        key = slug(plain(b.value))
        if not key or key in self.ids:
            key = f"{key}-s{b.line}"
        self.ids.add(key)
        name = inline(b.value, self.doc.where(b), escape, self.link, self.note)
        if INTERNAL.search(plain(b.value)) or TEST_ID.search(plain(b.value)):
            return f'<p id="{key}"><strong>{name}</strong></p>'
        self.level = level
        return f'<h{level} id="{key}">{name}</h{level}>'

    def figure(self, block):
        src, alt, caption = block.value
        self.page.figure = Path(src).stem
        return self.site.image(self.page, src, alt, self.fmt(block, caption))

    def blocks(self, blocks, shift=0):
        return render_blocks(blocks, self.fmt, lambda b: self.heading(b, shift), self.figure)


CAPTIONS = "report/figures/captions.md"
FIGURES = {"A": "gap_scoreboard", "C": "concept_map", "D": "dossier_map", "F": "workflow"}
NAV = ("home", "approaches", "problems", "method", "code")
DARK = "screen and (prefers-color-scheme: dark)"
PIN = re.compile(r"\[\s*(?:T-\d+[a-z]?,\s*)?([\w./-]+):\s*"
                 r"(\d+(?:\s*[-–]\s*\d+)?(?:\s*,\s*\d+(?:\s*[-–]\s*\d+)?)*)\s*\]", re.ASCII)


CATALOGUE = ASSETS / "catalogue.md"
REFERENCES = "notes/publication/references.csv"
NO_PAGE = "none: "
REQUIRED = {
    "home": {"title", "top", "method"},
    "family": {"name", "gloss"},
    "approach": {"family", "name", "aka", "gloss", "pages", "picture", "picture_brief"},
    "problem": {"name", "gloss", "pages", "picture", "picture_brief"},
    "industry": {"row"},
    "retired": {"pages"},
}
COPY_FIELDS = {"gloss", "card", "how", "found", "detail", "change", "scope"}
MODES = {"shortfall", "open", "check"}
PICTURE_MODES = ("placeholder", "real")
APPROVED = "site_src/pictures/approved.txt"
FACTUAL = {"top", "method", "row", "caption", "picture_note", *COPY_FIELDS}
STUDY_KEYS = {"card", "how", "found", "detail", "change", "status", "caption",
              "picture_note", "mode", "related", "scope", "facts", "test"}
TAG = re.compile(r"\[([^\[\]]+)\]")


# Repository-relative paths, optionally pointing to a heading or a line range.
TEST_PATH = re.compile(r"(?:[\w-][\w.-]*/)*[\w-][\w.-]*(?:\?plain=1)?(?:#[\w-]+)?")
REPORT_ANCHOR = re.compile(r"(?:report/(?:index\.html)?)?(#[\w-]+)")


@dataclass
class TestSentence:
    label: str
    target: str
    sentence: str
    pins: list


@dataclass
class Entry:
    kind: str
    slug: str
    line: int
    values: dict
    lines: dict
    pins: dict
    tests: list[TestSentence] = field(default_factory=list)

    @property
    def path(self):
        section = "approaches" if self.kind == "approach" else "problems"
        return f"{section}/{self.slug}/index.html"


def catalogue(path, source, chapters, pictures, read, preview=False, faults=None):
    """Reject syntax errors everywhere. Only unfinished preview copy may have content faults."""
    entries, references = {}, {}
    rows = []
    current = None
    lines = source.splitlines()
    complete = set()
    block = None
    for n, text in enumerate(lines, 1):
        if text.startswith("@"):
            block = n
        elif re.fullmatch(r"status:\s*complete\s*", text):
            complete.add(block)

    def warn(entry, key, message, line):
        row = (line, entry.slug or entry.kind, key, message)
        if faults is None:
            print(f"WARNING {path}:{line}: {row[1]} {key}: {message}")
        else:
            faults.append(row)

    def fault(entry, key, message, line=None):
        line = line or entry.lines.get(key, entry.line)
        if not preview or entry.line in complete:
            raise ValueError(f"{path}:{line}: {message}")
        warn(entry, key, message, line)

    def check_copy(entry, key, text, line):
        for pattern in (INTERNAL, TEST_ID):
            for match in pattern.finditer(text):
                warn(entry, key, f"internal label {match[0].strip()}", line)

    def check(ok, line, message):
        require(ok, f"{path}:{line}: {message}")

    def resolve(raw, line):
        if raw.startswith("publication_draft/"):
            pin = "[" + raw + "]"
            check(PIN.fullmatch(pin), line, "malformed pin")
            try:
                name, numbers = PIN.fullmatch(pin).groups()
                dest = name.replace("publication_draft/", "report/", 1)
                check(".." not in dest.split("/") and dest.endswith(".md"), line, "invalid chapter")
                body = read(dest).decode().splitlines()
            except (ValueError, KeyError, OSError) as exc:
                raise ValueError(f"{path}:{line}: unresolved pin {pin}") from exc
            limit = next((i for i, text in enumerate(body) if re.match(r"^\[\^\d+\]: ", text)), len(body))
            for part in numbers.split(","):
                fields = re.split("[-–]", part)
                start, end = int(fields[0]), int(fields[-1])
                check(1 <= start <= end <= limit and any(s.strip() for s in body[start-1:end])
                      and all("[line withheld:" not in s for s in body[start-1:end]), line, f"unresolved {pin}")
            return dest, numbers
        if not references:
            try:
                data = read(REFERENCES).decode("utf-8-sig")
                references.update((r["key"], r["title"]) for r in csv.DictReader(io.StringIO(data)))
            except (OSError, KeyError, UnicodeError) as exc:
                raise ValueError(f"{path}:{line}: missing bibliography") from exc
        check(references.get(raw), line, f"unknown reference {raw}")
        return REFERENCES, raw

    def pinned(value, line, key):
        pins = []
        for match in TAG.finditer(value):
            try:
                pins.append(resolve(match[1], line))
            except ValueError as exc:
                fault(current, key, str(exc).removeprefix(f"{path}:{line}: "), line)
        if not TAG.search(value):
            fault(current, key, f"missing pin on {key}", line)
        value = re.sub(r"\s*\[[^\[\]]+\]", "", value).strip()
        check("[" not in value and "]" not in value, line, "malformed pins")
        return value, pins

    notes = unsourced = False
    for n, s in enumerate(lines, 1):
        if s.rstrip() == "@notes":
            notes = True
            continue
        if notes and not s.startswith("@"):
            continue
        if s.startswith("@"):
            notes = unsourced = False
        if current and current.kind == "industry" and s.rstrip() == "unsourced:":
            unsourced = True
            continue
        if unsourced and re.fullmatch(r"[^:|]+\s*\|\s*[a-z0-9-]+\s*", s):
            continue
        if not s.strip():
            continue
        if s.startswith("@"):
            m = re.fullmatch(r"@([a-z]+)(?: ([a-z0-9]+(?:-[a-z0-9]+)*))?", s.rstrip())
            check(m and m[1] in REQUIRED, n, "unknown block")
            kind, key = m.groups()
            check(bool(key) == (kind in {"family", "approach", "problem"}), n, "invalid block slug")
            check((kind, key) not in entries, n, "duplicate block")
            current = entries[kind, key] = Entry(kind, key, n, {}, {}, {})
            continue
        key, sep, value = s.partition(":")
        if current and current.kind == "home" and sep and re.fullmatch(r"(title|top|method)(?:[2-9]|\d{2,})", key):
            continue
        check(current and sep and (key in REQUIRED[current.kind] or
              (current.kind in {"approach", "problem"} and key in STUDY_KEYS)),
              n, f"unknown key {key}")
        check(key == "row" or key not in current.values, n, f"duplicate {key}")
        value = value.strip()
        pins = []
        if key == "test":
            fields = [v.strip() for v in value.split("|")]
            check(len(fields) == 3 and all(fields), n, "expected test label, link path and sentence")
            label, paths, sentence = fields
            targets = paths.split()
            check(all(TEST_PATH.fullmatch(t) or REPORT_ANCHOR.fullmatch(t) for t in targets),
                  n, "invalid test link")
            check(not INTERNAL.search(label) and not re.search(r"[<>\[\]¶]", label), n, "invalid test label")
            sentence, pins = pinned(sentence, n, key)
            check(pins, n, "test needs a resolved pin")
            check(sentence and "¶" not in sentence, n, "invalid test sentence")
            check_copy(current, f"test {label}", sentence, n)
            current.tests.append(TestSentence(label, targets[0], sentence, pins))
            continue
        if key in FACTUAL or (key in {"aka", "name", "title"} and "[" in value):
            if key == "row":
                fields = [v.strip() for v in value.split("|")]
                if len(fields) == 3:
                    fields.append("")
                if len(fields) != 4 or not all(fields[:3]):
                    fault(current, key, "expected four industry fields", n)
                    continue
                if len(fields[2].split()) > 12:
                    fault(current, key, "industry clause exceeds 12 words", n)
                value = fields[-1]
            value, pins = pinned(value, n, key)
            if key == "row":
                check(not value, n, "expected industry pins")
                key = f"row{len(rows)}"
                rows.append((n, *fields[:3], pins))
                value = fields[2]
            if key not in {"how", "found", "card", "detail", "method", "change"}:
                check("¶" not in value, n, f"unexpected paragraph split in {key}")
            if key == "top" and len(value.split()) > 60:
                fault(current, key, "top too long (limit 60 words)", n)
        elif key == "facts":
            facts = []
            for row in value.split(" ¶ "):
                label, sep, data = row.partition("|")
                if not sep or not label.strip() or "|" in data:
                    fault(current, key, "invalid fact", n)
                    continue
                data, evidence = pinned(data.strip(), n, key)
                if not data:
                    fault(current, key, "empty fact", n)
                    continue
                facts.append((label.strip(), data))
                pins.extend(evidence)
            if not 4 <= len(facts) <= 6:
                fault(current, key, "expected four to six facts", n)
            value = facts
        elif key == "mode":
            if value not in MODES:
                fault(current, key, "unknown mode", n)
                value = "shortfall"
        elif key == "related":
            value = [v.strip() for v in value.split(",")] if value else []
        if not value and key not in {"aka", "related"} and not (key == "pages" and current.kind == "problem"):
            fault(current, key, f"empty {key}", n)
        if key == "status":
            check(value == "complete", n, "expected complete")
        if current.kind in {"approach", "problem"} and key in COPY_FIELDS:
            check_copy(current, key, value, n)
        elif key == "facts":
            for label, cell in value:
                check(not INTERNAL.search(label) and not TEST_ID.search(label), n, "internal fact label")
                check_copy(current, key, cell, n)
        elif key not in {"picture_brief", "family", "picture", "status", "mode", "pages", "related"}:
            check(not INTERNAL.search(value) and not TEST_ID.search(value), n, f"internal label in {key}")
        current.values[key], current.lines[key], current.pins[key] = value, n, pins

    for kind in ("home", "family", "approach", "problem", "industry"):
        check(any(e.kind == kind for e in entries.values()), len(lines)+1, f"missing @{kind}")
    claimed, retired = set(), set()
    for e in entries.values():
        missing = REQUIRED[e.kind] - e.values.keys()
        if e.kind == "industry" and rows:
            missing.discard("row")
        if e.kind in {"approach", "problem"}:
            required = {"mode", "how", "card", "caption"}
            if "status" in e.values:
                required.update(("found", "detail", "facts", "change"))
            if e.values.get("mode") == "check":
                required.add("scope")
            missing.update(required - e.values.keys())
        if missing:
            message = "missing " + ", ".join(sorted(missing))
            if "mode" in missing and preview and e.line not in complete:
                message += ", using shortfall"
            fault(e, ", ".join(sorted(missing)), message)
            for key in missing:
                if key not in {"card", "how", "caption", "facts"}:
                    e.values[key] = "shortfall" if key == "mode" else ""
                    e.pins[key] = []
        if e.kind == "approach" and e.values["family"] and ("family", e.values["family"]) not in entries:
            fault(e, "family", "unknown family " + e.values["family"])
        if "pages" in e.values:
            pages = [v.strip() for v in e.values["pages"].split(",")] if e.values["pages"] else []
            e.values["pages"] = []
            for name in pages:
                if name not in chapters:
                    fault(e, "pages", f"unknown page {name}")
                elif name in e.values["pages"]:
                    fault(e, "pages", f"duplicate page {name}")
                else:
                    (retired if e.kind == "retired" else claimed).add(name)
                    e.values["pages"].append(name)
        if e.kind in {"approach", "problem"}:
            if e.values.get("family") == "validation" and "mode" in e.lines and e.values["mode"] != "check":
                fault(e, "mode", "validation requires check mode")
            for key in list(e.values.get("related", [])):
                if ("problem", key) not in entries:
                    fault(e, "related", f"unknown problem {key}")
                    e.values["related"].remove(key)
            if e.values["picture"] and e.values["picture"] != e.slug:
                fault(e, "picture", "picture must match slug")
            pages = e.values["pages"]
            if pictures is not None and e.slug not in pictures and not (pages and pages[0] in pictures):
                fault(e, "picture", "missing picture")
    for n, org, key, _, _ in rows:
        check(not INTERNAL.search(org) and not TEST_ID.search(org), n, "internal organisation label")
        if key.startswith(NO_PAGE):
            label = key.removeprefix(NO_PAGE).strip()
            check(label and not re.search(r"[<>\[\]|¶]|://", label), n, "expected a plain approach name")
            check(not INTERNAL.search(label) and not TEST_ID.search(label), n, "internal approach label")
        elif ("approach", key) not in entries:
            fault(entries["industry", None], "row", f"unknown industry approach {key}", n)
    rows = [row for row in rows if row[2].startswith(NO_PAGE) or ("approach", row[2]) in entries]
    rows.sort(key=lambda row: row[2].startswith(NO_PAGE))
    if retired & claimed:
        fault(entries["retired", None], "pages", "retired page also claimed")
    unseen = set(chapters) - claimed - retired
    if unseen:
        fault(entries["home", None], "pages", f"unclaimed pages {sorted(unseen)}", len(lines)+1)
    return entries, rows, references


def sections(blocks, kind="h2"):
    indices = [i for i, b in enumerate(blocks) if b.kind == kind]
    return [blocks[i:j] for i, j in zip(indices, indices[1:] + [len(blocks)])]


def address(name):
    if name.endswith("index.html"):
        return name
    return name + "/index.html" if name and name != "home" else "index.html"


RECORD = "records/LAB_RECORD.md"


class Site:
    def __init__(self, root, repo="", content=CATALOGUE, preview=False, pictures=None):
        self.pictures = pictures or ("placeholder" if preview else "real")
        require(self.pictures in PICTURE_MODES, "invalid picture mode")
        self.faults = []
        self.root, self.repo = root, repo
        self.external = {repo} if repo else set()
        self.missing = set()
        self.pages, self.files, self.inputs = {}, {}, {}
        if self.pictures == "placeholder":
            self.approved = set(self.read(APPROVED).decode("utf-8-sig").splitlines())
            for name in sorted(self.approved):
                require(re.fullmatch(r"[a-z0-9]+(?:-[a-z0-9]+)*", name),
                        f"{APPROVED}: invalid slug {name!r}")
                for suffix in (".svg", ".dark.svg", ".card.svg", ".card.dark.svg"):
                    require((ASSETS / "pictures" / (name + suffix)).is_file(),
                            f"missing approved picture {name}{suffix}")
        self.words = json.loads(self.read("site_src/strings.json"))
        self.routes = {"report/overview.md": address("report"), "report/method.md": address("method"),
                       "report/killers.md": address("problems")}
        self.docs = {}
        for path in sorted((root / "report/dossiers").glob("*.md")):
            doc = self.chapter(path.relative_to(root).as_posix())
            dossier(doc, path.name.startswith("36_"))
            self.docs[slug(path.stem)] = doc
        require(len(self.docs) == 36, "expected 36 chapters")
        self.content = "site_src/catalogue.md" if content == CATALOGUE else "catalogue/" + content.name
        self.inputs[self.content] = content.read_bytes()
        available = None
        if self.pictures == "real":
            available = {p.stem for p in (ASSETS / "pictures").glob("*.svg") if "." not in p.stem}
        self.entries, self.rows, self.references = catalogue(
            self.content, self.inputs[self.content].decode("utf-8-sig"), self.docs, available,
            self.read, preview, self.faults)
        for entry in self.entries.values():
            if entry.kind in {"approach", "problem"}:
                for name in entry.values["pages"]:
                    self.routes.setdefault(self.docs[name].path, entry.path)
        self.records = {}
        if repo:
            for n, line in enumerate(self.read(RECORD).decode().splitlines(), 1):
                match = re.match(r"^\|\s*(T-\d+[a-z]?)\s*\|", line)
                if match:
                    self.records[match[1]] = n

    def group(self, kind):
        return [e for e in self.entries.values() if e.kind == kind]

    def reference(self, path, label, fragment=""):
        url = file_prefix(self.repo) + path + fragment
        self.external.add(url)
        return anchor(url, label)

    def read(self, path):
        if path not in self.inputs:
            base, name = (ASSETS, path[9:]) if path.startswith("site_src/") else (self.root, path)
            source = base / name
            require(source.resolve().is_relative_to(base.resolve()), "source outside input")
            self.inputs[path] = source.read_bytes()
        return self.inputs[path]

    def chapter(self, path):
        doc = parse(path, self.read(path).decode("utf-8"))
        for block in doc.blocks:
            if block.kind == "figure":
                src = self.root / block.value[0]
                if not src.is_file() or src.resolve().parent != self.root.resolve() / "report/figures":
                    raise ValueError(f"{doc.where(block)}: missing or unsafe figure {block.value[0]}")
        return doc

    def page(self, name, kind, title, lead, parents=()):
        path = name if name.endswith("index.html") else address(name)
        if path in self.pages:
            raise ValueError(f"duplicate route {path}")
        title = title or self.words["report_name"]
        page = Page(path, kind, title, lead or title, list(parents), {"site_src/strings.json", self.content})
        self.pages[path] = page
        return page

    def picture(self, page, entry, card=False):
        caption = entry.values.get("caption", "")
        panel = f'<figure class="placeholder"><figcaption>{escape(caption)}</figcaption></figure>'
        if self.pictures == "placeholder":
            page.sources.add(APPROVED)
            if entry.slug not in self.approved:
                return panel
        directory = ASSETS / "pictures"
        name = entry.slug
        if card and (directory / (name + ".card.svg")).is_file():
            name += ".card"
        elif not (directory / (name + ".svg")).is_file():
            if not entry.values["pages"]:
                return panel
            name = entry.values["pages"][0]
            if not (directory / (name + ".svg")).is_file():
                return panel
        dark = (directory / (name + ".dark.svg")).is_file()
        legend = "" if card else escape(caption)
        if not card and entry.values.get("picture_note"):
            note = copy_field(page, entry, "picture_note")
            legend += f"<div><em>{escape(note)}</em></div>"
        return self.image(page, "site_src/pictures/" + name + ".svg", caption or entry.values["name"],
                          legend, dark)

    def image(self, page, src, alt, caption, dark=False):
        name = "images/" + Path(src).name.replace("_", "-")
        plot = src.startswith("report/figures/")
        page.sources.add(src)
        if name not in self.files:
            self.files[name] = clean_svg(self.read(src), plot=plot)
        box = ET.fromstring(self.files[name]).attrib["viewBox"].split()
        w, h = (round(float(dim)) for dim in box[2:])
        url = relative(page.path, name)
        size = f'width="{w}" height="{h}"'
        image = f'<img {size} loading="lazy" src="{url}" alt="{escape(alt)}">'
        if dark or plot:
            variant = src.removesuffix(".svg") + ".dark.svg"
            page.sources.add(variant)
            path = name.removesuffix(".svg") + ".dark.svg"
            if path not in self.files:
                try:
                    data = self.read(variant)
                except FileNotFoundError as exc:
                    raise ValueError(f"missing dark image {variant}") from exc
                self.files[path] = clean_svg(data, plot=plot)
            require(ET.fromstring(self.files[path]).attrib["viewBox"].split() == box,
                    f"{variant}: mismatched dark viewBox")
            image = (f'<picture><source media="{DARK}" srcset="{relative(page.path, path)}" '
                     f'{size}>{image}</picture>')
        if plot:
            image = f'<a href="{url}">{image}</a>'
        if caption:
            image += f"<figcaption>{caption}</figcaption>"
        return f"<figure>{image}</figure>"


def paragraphs(value):
    return "".join(f"<p>{escape(s)}</p>" for s in value.split(" ¶ "))


def collect(page, pins):
    for pin in pins:
        page.sources.add(pin[0])
        page.citations.setdefault(pin, None)


def copy_field(page, entry, key):
    collect(page, entry.pins[key])
    value = entry.values[key]
    # Only exact text in its intended element on this page can use the warning rule.
    if entry.kind in {"approach", "problem"}:
        if key == "facts":
            page.copy_text.update(("td", cell) for _, cell in value)
        elif key in COPY_FIELDS:
            tag = "td" if page.kind == "approaches" else "p"
            page.copy_text.update((tag, part) for part in value.split(" ¶ "))
    return value


def source_index(site, page):
    """Show papers by key. Private file and line pointers never become visible labels."""
    items, numbers = {}, {}
    for path, key in page.citations:
        if path == REFERENCES:
            label = f"<strong>{escape(key)}</strong> {escape(site.references[key])}"
        elif site.repo:
            targets = []
            for part in key.split(","):
                bounds = re.split("[-–]", part)
                fragment = "?plain=1#L" + "-L".join(v.strip() for v in bounds)
                targets.append(site.reference(path, site.words["source"], fragment))
            label = " ".join(targets)
        elif page.kind in {"approach", "problem"}:
            continue
        else:
            route = site.routes.get(path, address("report"))
            label = escape(site.words["overview"]) if route == address("report") else page.link(route, site.pages[route].title)
        numbers[path, key] = items.setdefault(label, len(items) + 1)
    return items, numbers


def source_list(site, page):
    items, _ = source_index(site, page)
    body = "".join(f'<li id="source-{n}">{label}</li>' for label, n in items.items())
    return f'<ol class="notes">{body}</ol>' if body else ""


def industry(site, page, approach=None):
    rows = []
    selected = [row for row in site.rows if not approach or row[2] == approach.slug]
    for *_, pins in selected:
        collect(page, pins)
    if not selected:
        return ""
    if approach:
        names = "".join(f"<span>{escape(org)}</span>" for org in dict.fromkeys(row[1] for row in selected))
        return f'<div class="industry"><strong>{escape(site.words["industry"])}</strong> {names}</div>'

    _, numbers = source_index(site, page)
    uncovered = False
    for _, org, key, clause, pins in selected:
        if key.startswith(NO_PAGE):
            if not uncovered:
                if rows:
                    rows.append("</tbody><tbody>")
                rows.append(f'<tr><th colspan="3">{escape(site.words["uncovered"])}</th></tr>')
                uncovered = True
            label = escape(key.removeprefix(NO_PAGE).strip())
        else:
            entry = site.entries["approach", key]
            label = page.link(entry.path, entry.values["name"])
        ids = dict.fromkeys(numbers[pin] for pin in pins)
        refs = " ".join(f'<a href="#source-{n}">{n}</a>' for n in ids)
        note = f"<sup>{refs}</sup>" if refs else ""
        rows.append(f'<tr><th>{escape(org)}</th><td>{label}</td><td>{escape(clause)}{note}</td></tr>')
    heading = f'<h2 id="builders">{escape(site.words["builders"])}</h2>'
    titles = "".join(f"<th>{escape(site.words[k])}</th>" for k in ("organisation", "approach", "work"))
    return (heading + '<div class="scroll" tabindex="0"><table><thead><tr>' + titles +
            "</tr></thead><tbody>" + "".join(rows) + "</tbody></table></div>")


def cards(site, page, entries, level=3):
    items = []
    for e in entries:
        image = site.picture(page, e, card=True)
        collect(page, e.pins.get("caption", []))
        gloss = copy_field(page, e, "gloss")
        card = paragraphs(copy_field(page, e, "card")) if "card" in e.values else ""
        items.append(f'<article>{image}<h{level}>{page.link(e.path, e.values["name"])}</h{level}>'
                     f'<p class="gloss">{escape(gloss)}</p>{card}</article>')
    return '<div class="cards">' + "".join(items) + "</div>"


def grids(site, page):
    families = sorted(site.group("family"), key=lambda e: e.slug == "validation")
    jumps = "".join(anchor("#family-" + e.slug, e.values["name"]) for e in families)
    if site.rows:
        jumps += anchor("#builders", site.words["builders"])
    jumps += anchor("#problems", site.words["problems"])
    page.body += f'<nav class="jump" aria-label="{escape(site.words["jump"])}">{jumps}</nav>'
    for family in families:
        group = [e for e in site.group("approach") if e.values["family"] == family.slug]
        page.body += f'<h2 id="family-{family.slug}">{escape(family.values["name"])}</h2>'
        page.body += paragraphs(copy_field(page, family, "gloss")) + cards(site, page, group)


def approach_table(site, page):
    # TODO: add the surveyed-only rows and reviewed coverage tags for all 61 entries.
    headers = "".join(f"<th>{escape(site.words[key])}</th>" for key in ("family", "approach", "gloss"))
    rows = []
    for family in site.group("family"):
        for entry in site.group("approach"):
            if entry.values["family"] == family.slug:
                link = page.link(entry.path, entry.values["name"])
                gloss = copy_field(page, entry, "gloss")
                rows.append(f'<tr><td>{escape(family.values["name"])}</td><th>{link}</th><td>{escape(gloss)}</td></tr>')
    return ('<div class="scroll" tabindex="0"><table><thead><tr>' + headers +
            "</tr></thead><tbody>" + "".join(rows) + "</tbody></table></div>")


def test_rows(doc):
    section, = [s for s in sections(doc.blocks) if plain(s[0].value) == "What was tested"]
    for b in section:
        if b.kind != "table" or not b.value[0][0].startswith("Test"):
            continue
        headers = b.value[0]
        require(headers[1] in {"Question", "Question and control", "Check"} and "Result" in headers,
                f"{doc.where(b)}: unexpected test table")
        for row in b.value[1:]:
            label, question = map(plain, row[:2])
            result = plain(row[headers.index("Result")])
            # A proposal can have a decision label instead of a test number.
            label = re.sub(r"^D\d+ ", "", label)
            if result == "Parked before execution.":
                result = plain(row[headers.index("Basis")])
            result = re.sub(r"^H-\d+ [^:]+: ", "", result)
            yield label, question, result


def test_label(site, page, doc, label):
    if not site.repo:
        return escape(label)

    def link(m):
        token = m[0]
        if token in site.records:
            page.sources.add(RECORD)
            return site.reference(RECORD, token, f"?plain=1#L{site.records[token]}")
        return site.reference(doc.path, token, "#what-was-tested")

    return TEST_ID.sub(link, escape(label))


def sentence_row(site, page, row):
    collect(page, row.pins)
    page.copy_text.add(("span", row.sentence))
    target = row.target
    if target.startswith("publication_draft/"):
        target = "report/" + target.removeprefix("publication_draft/")
    local = REPORT_ANCHOR.fullmatch(target)
    if local:
        label = page.link(address("report") + local[1], row.label)
    elif site.repo:
        path = re.split(r"[?#]", target, 1)[0]
        require((site.root / path).is_file(), f"missing test link {path}")
        if target == RECORD and row.label in site.records:
            page.sources.add(RECORD)
            target += f"?plain=1#L{site.records[row.label]}"
        label = site.reference(target, row.label)
    else:
        label = escape(row.label)
    return f"<li><strong>{label}</strong> <span>{escape(row.sentence)}</span></li>"


def study(site, e):
    section = e.path.split("/")[0]
    page = site.page(e.path, e.kind, e.values["name"], e.values["gloss"], [(section, site.words[section])])
    mode = e.values["mode"]
    page.body = '<div class="intro">' + paragraphs(copy_field(page, e, "gloss"))
    if e.values.get("aka"):
        aliases = copy_field(page, e, "aka")
        page.body += f'<p class="aka"><span>{escape(site.words["aka"])}</span> {escape(aliases)}</p>'
    if mode == "check":
        page.body += f'<p class="scope">{escape(copy_field(page, e, "scope"))}</p>'
    collect(page, e.pins.get("caption", []))
    page.body += site.picture(page, e) + "</div>"
    if "how" in e.values:
        page.body += f'<h2>{escape(site.words["how"])}</h2>' + paragraphs(copy_field(page, e, "how"))
    page.body += industry(site, page, e)
    for key in ("found", "detail", "change"):
        if key not in e.values and not (key == "detail" and "facts" in e.values):
            continue
        label = f"{mode}_{key}" if key in {"found", "change"} else key
        page.body += f"<h2>{escape(site.words[label])}</h2>"
        prose = paragraphs(copy_field(page, e, key)) if key in e.values else ""
        if key == "detail" and "facts" in e.values:
            facts = copy_field(page, e, "facts")
            rows = "".join(f"<tr><th>{escape(k)}</th><td>{escape(v)}</td></tr>" for k, v in facts)
            page.body += (f'<div class="detail"><table><tbody>{rows}</tbody></table>'
                          f'<div>{prose}</div></div>')
        else:
            page.body += prose
    if e.values.get("related"):
        items = [site.entries["problem", key] for key in e.values["related"]]
        links = "".join(page.link(item.path, item.values["name"]) for item in items)
        page.body += f'<h2>{escape(site.words["related"])}</h2><div class="strip">{links}</div>'
    tests = [sentence_row(site, page, row) for row in e.tests]
    links = []
    for name in e.values["pages"]:
        doc = site.docs[name]
        page.sources.add(doc.path)
        if site.repo:
            links.append(site.reference(doc.path, site.words["chapter"]))
        if e.tests:
            continue
        for label, question, result in test_rows(doc):
            title = test_label(site, page, doc, label)
            cross = re.fullmatch(r"See dossier (\d+)\.", result)
            if cross:
                target, = [d for key, d in site.docs.items() if key.startswith(cross[1] + "-")]
                route = site.routes.get(target.path, address("report"))
                name = next((item.values["name"] for item in site.entries.values()
                             if item.kind in {"approach", "problem"} and item.path == route), site.words["read"])
                outcome = page.link(route, name)
            else:
                outcome = escape(result)
            tests.append(f"<li><strong>{title}</strong> <span>{escape(question)}</span> "
                         f"<span>{outcome}</span></li>")
    body = '<ul class="tests">' + "".join(tests) + "</ul>" if tests else ""
    body += source_list(site, page) + "".join(f"<p>{link}</p>" for link in links)
    if body:
        page.body += f'<section class="tests"><h2>{escape(site.words["tests"])}</h2>{body}</section>'


def code_page(site):
    doc = site.chapter("README.md")
    parts = {s[0].value: s for s in sections(doc.blocks)}
    rerun, = [s for name, s in parts.items() if name.startswith("Reproduce a result")]
    page = site.page("code", "code", site.words["code"], rerun[0].value)
    r = Renderer(site, page, doc)
    repo = anchor(site.repo, site.words["repository"]) if site.repo else escape(site.words["stub"])
    page.body = f'<p>{repo}</p><p>{page.link(address("report"), site.words["read"])}</p>'
    instructions, = [b for b in rerun if b.kind == "p" and "repository root" in b.value]
    commands = [b for b in rerun if b.kind == "li" and "python " in b.value]
    require(len(commands) == 2 and "reproduce.py" in commands[1].value, "README.md: missing rerun example")
    page.body += f'<section class="rerun"><h2>{escape(rerun[0].value)}</h2>'
    page.body += r.blocks([instructions, *commands]) + "</section>"
    for name in ("Licences", "How to cite"):
        page.body += r.blocks(parts[name])


def render(site):
    w = site.words
    home = site.entries["home", None]
    for e in site.group("approach") + site.group("problem"):
        study(site, e)

    doc = site.chapter("report/overview.md")
    report = site.page("report", "report", doc.title, plain(doc.blocks[1].value))
    report.body = Renderer(site, report, doc).blocks(doc.blocks[1:])

    doc = site.chapter("report/method.md")
    method = site.page("method", "method", w["method"], home.values["method"])
    method.body = paragraphs(copy_field(method, home, "method"))
    method.body += f'<section class="chapter"><h2>{escape(doc.title)}</h2>'
    method.body += Renderer(site, method, doc).blocks(doc.blocks[1:]) + "</section>"
    code_page(site)

    problems = site.page("problems", "problems", w["problems"], site.group("problem")[0].values["gloss"])
    for item in site.group("problem"):
        problems.body += f'<h2>{problems.link(item.path, item.values["name"])}</h2>'
        problems.body += paragraphs(copy_field(problems, item, "gloss"))
        if "card" in item.values:
            problems.body += paragraphs(copy_field(problems, item, "card"))
    doc = site.chapter("report/killers.md")
    chart, = [b for b in doc.blocks if b.kind == "figure" and b.value[0].endswith("/gap_scoreboard.svg")]
    src, alt, caption = chart.value
    problems.figure = Path(src).stem
    # The caption's parenthetical test identifier belongs with the sources.
    chart_tests = TEST_ID.findall(caption)
    caption = re.sub(r" \(T-\d+\)", "", caption)
    problems.body += site.image(problems, src, alt, Renderer(site, problems, doc).fmt(chart, caption))

    approaches = site.page("approaches", "approaches", w["approaches"], home.values["top"])
    approaches.body = approach_table(site, approaches)
    front = site.page("home", "home", home.values["title"], home.values["top"])
    front.body = paragraphs(copy_field(front, home, "top"))
    grids(site, front)
    front.body += industry(site, front)
    front.body += f'<h2 id="problems">{front.link(problems.path, problems.title)}</h2><div class="problems">'
    for item in site.group("problem"):
        front.body += f'<article><h3>{front.link(item.path, item.values["name"])}</h3>'
        front.body += paragraphs(copy_field(front, item, "gloss"))
        if "card" in item.values:
            front.body += paragraphs(copy_field(front, item, "card"))
        front.body += "</article>"
    front.body += f'</div><h2>{front.link(method.path, method.title)}</h2>'
    front.body += paragraphs(copy_field(front, home, "method"))
    front.body += f'<p class="read">{front.link(report.path, w["read"])}</p>'
    for page in (front, approaches, problems, method):
        sources = source_list(site, page)
        if page is problems and chart_tests:
            ids = " ".join(test_label(site, page, doc, label) for label in chart_tests)
            sources += f"<p>{ids}</p>"
        if sources:
            page.body += f'<section class="sources"><h2>{escape(w["sources"])}</h2>{sources}</section>'


SVG_NS = "http://www.w3.org/2000/svg"
XLINK = "http://www.w3.org/1999/xlink"
PRESENTATION = {"fill", "stroke", "opacity", "stroke-linecap", "stroke-linejoin",
                "stroke-width", "stroke-dasharray", "stroke-dashoffset", "fill-opacity",
                "stroke-opacity", "font-family", "font-size", "font-weight", "text-anchor"}
SVG_ATTR = PRESENTATION | {"viewBox", "width", "height", "version", "d", "id", "transform",
                           "x", "y", "cx", "cy", "r", "rx", "ry", "points", "x1", "x2", "y1", "y2",
                           "clip-path", "href", f"{{{XLINK}}}href"}


def clean_svg(data, *, plot=False):
    """Keep paths and internal glyph references. Convert plotting styles to SVG attributes."""
    if b"<!ENTITY" in data or b"<?xml-stylesheet" in data:
        raise ValueError("unsafe SVG prologue")
    root = ET.fromstring(data)
    if root.tag != f"{{{SVG_NS}}}svg":
        raise ValueError("invalid SVG root")
    for child in list(root):
        if child.tag == f"{{{SVG_NS}}}metadata":
            root.remove(child)
    ids, refs = set(), set()
    for el in root.iter():
        for child in list(el):
            if (plot and child.tag == f"{{{SVG_NS}}}style" and
                    child.text == "*{stroke-linejoin: round; stroke-linecap: butt}"):
                root.set("stroke-linejoin", "round")
                root.set("stroke-linecap", "butt")
                el.remove(child)
        if el.tag.removeprefix(f"{{{SVG_NS}}}") not in {
                "svg", "defs", "g", "path", "clipPath", "rect", "use", "circle", "ellipse",
                "line", "polyline", "polygon", "text", "tspan", "title", "desc"}:
            raise ValueError(f"unsupported SVG element {el.tag}")
        if "style" in el.attrib:
            require(plot, "inline SVG styles are forbidden")
            for pair in el.attrib.pop("style").split(";"):
                key, _, val = pair.strip().partition(":")
                if key not in PRESENTATION:
                    raise ValueError(f"unsupported SVG style {key}")
                el.set(key, val.strip())
        for key, val in el.attrib.items():
            if key not in SVG_ATTR or (key.endswith("href") and not re.fullmatch(r"#[\w.-]+", val)):
                raise ValueError(f"unsafe SVG attribute {key}")
            if key == "id":
                require(val not in ids, "duplicate SVG id")
                ids.add(val)
            if key.endswith("href"):
                refs.add(val[1:])
            if val.startswith("url(#"):
                refs.add(val[5:-1])
            if key in PRESENTATION or key == "clip-path":
                if not re.fullmatch(r"(?:[ #\w.,%+-]+|url\(#[\w.-]+\))", val):
                    raise ValueError(f"unsafe SVG paint {key}")
    require(refs <= ids, "missing SVG reference")
    ET.register_namespace("", SVG_NS)
    ET.register_namespace("xlink", XLINK)
    return ET.tostring(root, encoding="utf-8")


def breadcrumbs(site, page):
    return ([] if page.kind == "home" else [("home", site.words["home"])]) + page.parents + [
        (page.path, page.title)]


def layout(site, page, head, preview):
    words = {k: escape(v) for k, v in site.words.items()}
    nav = []
    for name in NAV:
        extra = ' aria-current="page"' if page.path == address(name) else ""
        label = site.words[name]
        nav.append(anchor(relative(page.path, address(name)), label, extra))
    page.sources.update(("site_src/site.css", "site_src/page.html"))
    template = site.read("site_src/page.html").decode()
    flag = f'<p class="preview">{words["preview"]}</p>' if preview else ""
    return template.format(head=head, css=relative(page.path, "site.css"), nav="\n".join(nav),
                           width="wide" if page.kind in {"home", "approaches", "problems"} else "reading",
                           flag=flag, title=escape(page.title), body=page.body,
                           **words).encode()


BASE = "https://example.org/fusion/"
SITEMAP = "http://www.sitemaps.org/schemas/sitemap/0.9"
DENY = (
    "accelerometer ambient-light-sensor attribution-reporting autoplay battery bluetooth "
    "browsing-topics camera clipboard-read clipboard-write compute-pressure display-capture "
    "encrypted-media fullscreen gamepad geolocation gyroscope hid identity-credentials-get "
    "idle-detection local-fonts magnetometer microphone midi otp-credentials payment "
    "picture-in-picture private-state-token-issuance private-state-token-redemption "
    "publickey-credentials-create publickey-credentials-get screen-wake-lock serial "
    "speaker-selection storage-access usb web-share window-management xr-spatial-tracking"
)
HEADERS = {
    "Content-Security-Policy": "default-src 'self'; script-src 'none'; style-src 'self'; "
                               "img-src 'self'; object-src 'none'; base-uri 'none'; "
                               "form-action 'none'; frame-ancestors 'none'; connect-src 'none'",
    "X-Content-Type-Options": "nosniff",
    "Referrer-Policy": "no-referrer",
    "Permissions-Policy": ", ".join(f"{feature}=()" for feature in DENY.split()),
}


def absolute(value):
    if not re.fullmatch(r"https://[a-zA-Z0-9.-]+(?::\d+)?(?:/[\w./~-]*)?", value):
        raise ValueError("expected an absolute HTTPS URL without credentials, query or fragment")
    if ".." in value.split("/") or not urlsplit(value).hostname:
        raise ValueError("invalid URL")
    return value.rstrip("/") + "/"


def file_prefix(repo):
    """Accept either a GitHub repository root or an explicit browsing prefix."""
    parsed = urlsplit(repo)
    if parsed.hostname == "github.com" and len(parsed.path.strip("/").split("/")) == 2:
        return repo.rstrip("/") + "/blob/main/"
    return repo


def description(lead):
    sentence = re.split(r"(?<=[.!?])\s+", lead.strip(), maxsplit=1)[0]
    return textwrap.shorten(sentence, width=159, placeholder="…", break_on_hyphens=False)


def canonical(base, path):
    return base + path.removesuffix("index.html")


def social(page):
    return "images/" + page.figure.replace("_", "-") + ".png"


def page_title(site, page):
    if page.kind == "home" or page.title == site.words["report_name"]:
        return page.title
    return page.title + site.words["title_separator"] + site.words["report_name"]


def metadata(site, page, base, date):
    title = page_title(site, page)
    url = canonical(base, page.path)
    short = description(page.lead)
    image = base + social(page)
    trail = []
    for i, (name, label) in enumerate(breadcrumbs(site, page), 1):
        path = name if name.endswith("index.html") else address(name)
        trail.append({"@type": "ListItem", "position": i, "name": label, "item": canonical(base, path)})
    article = {"@context": "https://schema.org", "@type": "TechArticle", "headline": page.title,
               "description": short, "dateModified": date, "url": url, "image": image}
    crumbs = {"@context": "https://schema.org", "@type": "BreadcrumbList", "itemListElement": trail}
    data = json.dumps([article, crumbs], ensure_ascii=False, separators=(",", ":")).replace("<", "\\u003c")
    tags = [f"<title>{escape(title)}</title>", f'<link rel="canonical" href="{escape(url)}">']
    for key, value in (("description", short), ("og:type", "article"), ("og:title", title),
                       ("og:description", short), ("og:url", url), ("og:image", image),
                       ("twitter:card", "summary_large_image"), ("twitter:title", title),
                       ("twitter:description", short), ("twitter:image", image)):
        attr = "property" if key.startswith("og:") else "name"
        tags.append(f'<meta {attr}="{key}" content="{escape(value)}">')
    tags.append(f'<script type="application/ld+json">{data}</script>')
    return "\n".join(tags)


def publish_files(site, base, date, preview):
    if preview and urlsplit(base).hostname != "example.org":
        raise ValueError("preview requires example.org")
    files = site.files
    files["site.css"] = site.read("site_src/site.css")
    rows = []
    for path, page in site.pages.items():
        png = f"report/figures/{page.figure}.png"
        page.sources.add(png)
        files[social(page)] = site.read(png)
        files[path] = layout(site, page, metadata(site, page, base, date), preview)
        rows.append(f"<url><loc>{escape(canonical(base, path))}</loc><lastmod>{date}</lastmod></url>")
    files["sitemap.xml"] = (f'<?xml version="1.0" encoding="UTF-8"?>\n<urlset xmlns="{SITEMAP}">\n'
                            + "\n".join(sorted(rows)) + "\n</urlset>\n").encode()
    files["robots.txt"] = f"Sitemap: {base}sitemap.xml\n".encode()
    files["_headers"] = ("/*\n" + "".join(f"  {k}: {v}\n" for k, v in HEADERS.items())).encode()
    files[".htaccess"] = ("<IfModule mod_headers.c>\n" + "".join(
        f'  Header always set {k} "{v}"\n' for k, v in HEADERS.items()) + "</IfModule>\n").encode()
    return files


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def manifest(site, preview):
    sources = {path: sha(data) for path, data in site.inputs.items()}
    pages = {path: dict(kind=p.kind, sha256=sha(site.files[path]),
                        sources={src: sources[src] for src in sorted(p.sources)})
             for path, p in site.pages.items()}
    result = {"input": "preview" if preview else "public_export", "pages": pages,
              "assets": {k: sha(v) for k, v in site.files.items() if k not in site.pages
                         and k != "site_manifest.json"}}
    if preview:
        result["preview"] = {**preview, "unresolved_labels": sorted(site.missing),
                             "catalogue_faults": sorted(site.faults), "pictures": site.pictures}
        if site.root == ROOT / "build/site_input":
            result["input_directory"] = "build/site_input/"
    return (json.dumps(result, indent=2, sort_keys=True) + "\n").encode()


def source_text(path, data):
    """Independent visible-text comparison. Remove only export markup and note numbers."""
    if path == "site_src/strings.json":
        return "\n".join(json.loads(data).values())
    if path == "site_src/catalogue.md" or path.startswith("catalogue/"):
        value = re.sub(r"[ \t]*\[[^\[\]\n]+\]", "", data.decode("utf-8-sig"))
        return "\n".join(" ".join(line.split()) for line in value.splitlines())
    if path == REFERENCES:
        return "\n".join(r["key"] + "\n" + " ".join(r["title"].split())
                         for r in csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))
    if not path.endswith((".md", ".txt", ".tsv")):
        return ""
    s = data.decode().replace("[publication_draft/", "[report/")
    if path == "report/killers.md":
        s += "\n" + re.sub(r" \(T-\d+\)", "", s)
    if path.endswith(".md"):
        s = re.sub(r"\[([^\[\]]+)\]\([^\s()]+\)", r"\1", s)
        s = re.sub(r"\[\^\d+\]", "", s)
        s = re.sub(r"(?m)^#{1,4} ", "", s)
        s = re.sub(r"(?<!\w)\*([^*\n]+)\*(?!\w)", r"\1", s.replace("**", "").replace(chr(96), ""))
    return "\n".join(" ".join(line.split()) for line in s.splitlines())


class Inspect(HTMLParser):
    """Walk the delivered document, including its head, independent of templates."""
    tags = set(("html head meta title link script body header main footer nav h1 h2 h3 h4 h5 h6 "
                "p a article span sup strong em code blockquote figure figcaption img div ul ol li "
                "table thead tbody th td tr dl dt dd section picture source").split())
    groups = set("title h1 h2 h3 h4 h5 h6 p li td th dt dd blockquote".split())

    def __init__(self, path):
        super().__init__()
        self.path, self.stack, self.ids = path, [], set()
        self.links, self.attributes, self.visible = [], [], []
        self.headings, self.meta, self.data, self.canon = [], {}, [], []
        self.group, self.buffer = "", []
        self.title = ""
        self.variant = None
        self.first_paragraph = None
        self.images = set()
        self.public, self.tests, self.body_text = [], [], []
        self.visitor = []
        self.in_tests = False

    def check(self, ok, msg):
        require(ok, f"{self.path}:{self.getpos()[0]}: {msg}")

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        self.check(tag not in {"details", "summary"}, "collapsible content")
        if tag == "section":
            self.in_tests = a.get("class") == "tests"
        self.check(tag in self.tags and len(a) == len(attrs), f"unsafe or duplicate markup {tag}")
        for k, v in attrs:
            if (tag, k, v) == ("th", "colspan", "3"):
                continue
            self.check(k in {"id", "class", "lang", "charset", "content", "property", "name", "href",
                             "src", "aria-current", "aria-label", "rel", "type", "width", "height",
                             "loading", "title", "alt", "tabindex", "value", "media", "srcset"} and v is not None,
                       f"unexpected attribute {k}")
            if k in ("alt", "title", "aria-label"):
                self.attributes.append(v)
                if "section" not in self.stack and self.path != "report/index.html":
                    self.public.append((None, v))
            if k in ("href", "src", "srcset"):
                self.check((tag, k) in {("a", "href"), ("img", "src"), ("link", "href"),
                                       ("source", "srcset")}, "unsafe URL")
            if k == "id":
                self.check(v and v not in self.ids, f"duplicate id {v}")
                self.ids.add(v)
        if tag == "script":
            self.check(a == {"type": "application/ld+json"}, "executable script")
        elif tag == "meta":
            self.check("http-equiv" not in a, "redirect")
            key = a.get("name", a.get("property"))
            if key:
                self.check(key not in self.meta, "duplicate meta")
                self.meta[key] = a["content"]
        elif tag == "link":
            if a["rel"] == "canonical":
                self.canon.append(a["href"])
            else:
                self.check(a["rel"] == "stylesheet" and a["href"] == relative(self.path, "site.css"),
                           "unexpected stylesheet")
                self.links.append(a["href"])
        elif tag == "source":
            self.check(self.stack[-1:] == ["picture"] and self.variant is None and
                       a["media"] == DARK and a["srcset"].endswith(".dark.svg"), "invalid dark image")
            self.variant = (a["srcset"], a["width"], a["height"])
            self.links.append(a["srcset"])
        elif tag == "img":
            self.check(a.get("src") not in self.images or "article" in self.stack, "duplicate image on page")
            self.images.add(a.get("src"))
            self.check(a.get("alt") and a.get("loading") == "lazy" and int(a["width"]) > 0
                       and int(a["height"]) > 0 and a["src"].endswith(".svg"), "image metadata")
            self.links.append(a["src"])
            if self.stack[-1:] == ["picture"]:
                self.check(self.variant == (a["src"][:-4] + ".dark.svg", a["width"], a["height"]),
                           "mismatched image variants")
                self.variant = None
        elif tag == "a":
            self.check("a" not in self.stack, "nested link")
            if a["href"].startswith("https://"):
                self.check(a.get("rel") == "noopener noreferrer", "unsafe external link")
            self.links.append(a["href"])
        if re.fullmatch("h[1-6]", tag):
            self.headings.append(int(tag[1]))
        if tag in self.groups and not (tag == "li" and a.get("id", "").startswith("source-")):
            self.group, self.buffer = tag, []
        if tag not in ("img", "link", "meta", "source"):
            self.stack.append(tag)

    def handle_endtag(self, tag):
        if tag == "section":
            self.in_tests = False
        if tag == "picture":
            self.check(self.variant is None, "missing image fallback")
        self.check(self.stack and self.stack.pop() == tag, f"unbalanced {tag}")
        if tag == self.group:
            s = "".join(self.buffer)
            if tag == "p" and self.first_paragraph is None:
                self.first_paragraph = s
            if tag == "title":
                self.title = s
            else:
                self.visible.append(s)
            self.group = ""

    def handle_data(self, data):
        if not {"head", "title", "script"}.intersection(self.stack) and data.strip():
            self.body_text.append(data)
            if self.in_tests:
                self.tests.append((self.stack[-1], data))
            elif "section" not in self.stack:
                self.visitor.append(data)
            if ("section" not in self.stack and "sup" not in self.stack and self.path != "report/index.html" or
                    "nav" in self.stack or "article" in self.stack or
                    self.group in {"h1", "h2", "h3", "h4", "h5", "h6"}):
                self.public.append((self.stack[-1], data))
        if self.stack and self.stack[-1] == "script":
            self.data.append(json.loads(data))
        elif "sup" in self.stack:
            self.check(data.isdigit() or not data.strip(), "unexpected note label")
        elif self.group:
            if self.group == "li" and "ul" in self.stack and self.in_tests:
                if data.strip():
                    self.visible.append(data)
            elif self.group == "p" and "span" in self.stack:
                self.visible.append(data)
            else:
                self.buffer.append(data)
        elif data.strip():
            self.visible.append(data)


def links_and_text(site, reports):
    corpus = {path: source_text(path, data) for path, data in site.inputs.items()}
    wording = set(site.words.values())
    for entry in getattr(site, "entries", {}).values():
        for key, value in entry.values.items():
            if key == "facts":
                wording.update(cell for row in value for cell in row)
            elif key not in {"pages", "picture_brief", "picture", "status", "family", "related", "mode"}:
                wording.update(value.split(" ¶ "))
    for _, org, key, _, _ in getattr(site, "rows", []):
        wording.add(org)
        if key.startswith(NO_PAGE):
            wording.add(key.removeprefix(NO_PAGE).strip())
    for path, report in reports.items():
        page = site.pages[path]
        for href in report.links:
            if href in site.external and href.startswith("https://"):
                continue
            require(re.fullmatch(r"[\w./-]*(?:#[\w-]+)?", href) and not href.startswith("/"),
                    f"{path}: invalid link {href}")
            name, sep, key = href.partition("#")
            target = posixpath.normpath(posixpath.join(posixpath.dirname(path), name)) if name else path
            require(target in site.files, f"{path}: missing {target}")
            if sep:
                require(target in reports and key in reports[target].ids, f"{path}: missing anchor {href}")
        source = "\n".join(corpus[p] for p in sorted(page.sources))
        visible = " ".join(report.body_text).casefold()
        names = {site.words["report_name"], site.pages["index.html"].title}
        require(all(visible.count(name.casefold()) <= 1 for name in names),
                f"{path}: repeated site name")
        if page.kind in {"home", "approaches", "approach", "problem"} and hasattr(site, "entries"):
            for value in report.visitor:
                require(value.strip() in wording or value.isdigit(), f"{path}: unreviewed text {value[:80]}")
        for tag, value in report.public:
            require((tag, value) in page.copy_text or not (INTERNAL.search(value) or TEST_ID.search(value)),
                    f"{path}: internal label {value[:100]}")
        for tag, value in report.tests:
            require((tag, value) in page.copy_text or not INTERNAL.search(value),
                    f"{path}: internal test wording {value[:100]}")
        if page.kind == "home" and hasattr(site, "entries"):
            top = site.entries["home", None].values["top"]
            require(report.first_paragraph == top, f"{path}: unexpected top text")
        for text in report.visible + report.attributes + [page.title]:
            text = " ".join(text.split())
            require(text in source, f"{path}: unsourced text {text[:95]!r}")


def crawl(site, base, date):
    root = ET.fromstring(site.files["sitemap.xml"])
    locs = [node.text for node in root.iter(f"{{{SITEMAP}}}loc")]
    require(sorted(locs) == sorted(canonical(base, p) for p in site.pages), "sitemap coverage")
    reports = {}
    for path, page in site.pages.items():
        data = site.files[path]
        report = reports[path] = Inspect(path)
        report.feed(data.decode())
        report.close()
        levels = report.headings
        require(not report.stack and levels[:1] == [1] and levels.count(1) == 1 and
                all(b <= a+1 for a, b in zip(levels, levels[1:])), f"{path}: heading order")
        require(report.title == page_title(site, page) and page.title and report.canon == [canonical(base, path)]
                and 0 < len(description(page.lead)) < 160 and len(report.data) == 1,
                f"{path}: invalid crawl metadata")
        expected = Inspect(path)
        expected.feed(metadata(site, page, base, date))
        require(report.data == expected.data and report.meta.get("description") == description(page.lead)
                and all(report.meta.get(k) == v for k, v in expected.meta.items())
                and social(page) in site.files, f"{path}: inconsistent metadata")
    links_and_text(site, reports)


def contrast(css):
    def luminance(hexcode):
        channels = [int(hexcode[i:i+2], 16)/255 for i in (0, 2, 4)]
        linear = [c/12.92 if c <= .04045 else ((c+.055)/1.055)**2.4 for c in channels]
        return sum(a*b for a, b in zip(linear, (.2126, .7152, .0722)))
    themes = re.findall(r":root\s*\{([^}]+)\}", css.split("@media print")[0])
    require(len(themes) == 2 and "prefers-color-scheme: dark" in css, "missing theme")
    minima = []
    for theme in themes:
        values = {k: luminance(v) for k, v in re.findall(r"--(\w+):\s*#([a-f0-9]{6});", theme)}
        pairs = [(values[a], values[b]) for a in ("ink", "muted", "orange", "green", "blue")
                 for b in ("paper", "panel")]
        minima.append(min((max(a, b)+.05)/(min(a, b)+.05) for a, b in pairs))
    require(min(minima) >= 4.5, f"contrast below AA {minima}")
    return minima


def limits(files):
    css = files["site.css"]
    require(len(css) < 20_000 and not re.search(rb"@import|url\s*\(|\\|@font-face", css, re.I),
            "unsafe or oversized stylesheet")
    for name, data in files.items():
        if name.endswith(".html"):
            require(len(css)+len(data) < 150_000, f"{name}: HTML and CSS exceed budget")
        require(not name.endswith(".js"), "unexpected script")


def verify(site, base, date, preview, patterns):
    files = site.files
    limits(files)
    crawl(site, base, date)
    for path, data in files.items():
        if path.endswith(".svg"):
            require(clean_svg(data) == data, f"{path}: unsafe SVG")
            if path.startswith("images/") and path.replace(".dark.svg", ".svg") not in {
                    "images/" + stem.replace("_", "-") + ".svg" for stem in FIGURES.values()}:
                require(len(data) < 60_000, f"{path}: schematic exceeds 60 KB")
    site_privacy.scan(files, patterns)
    require(files["site_manifest.json"] == manifest(site, preview), "source or output hash mismatch")
    return contrast(files["site.css"].decode())


def provenance(root, base):
    marker = root / "PREVIEW.json"
    if marker.is_file():
        print("PREVIEW INPUT, not the gated export")
        require(urlsplit(base).hostname == "example.org", "preview requires example.org")
        info = json.loads(marker.read_bytes())
        require(re.fullmatch("[a-f0-9]{40}", info["commit"]), "invalid preview commit")
        for name, digest in info["hashes"].items():
            require((name.startswith("report/") or name in {"README.md", REFERENCES}) and re.fullmatch(r"[\w./-]+", name)
                    and ".." not in name.split("/") and sha((root / name).read_bytes()) == digest,
                    f"preview source mismatch {name}")
        return info
    require(root.name != "site_input", "missing preview provenance")
    return None


def assemble(root, base, date, repo, preview, content=CATALOGUE, pictures=None):
    site = Site(root, repo, content, bool(preview), pictures)
    render(site)
    publish_files(site, base, date, preview)
    if preview:
        for path, data in site.inputs.items():
            if path.startswith("report/") or path in {"README.md", REFERENCES}:
                require(preview["hashes"].get(path) == sha(data), f"unrecorded preview source {path}")
    else:
        require(not site.missing, f"missing release references {sorted(site.missing)}")
    site.files["site_manifest.json"] = manifest(site, preview)
    return site


def identical(first, second):
    require(first == second, "non-identical rebuild")


def retry_locked(operation, *args, **kwargs):
    """Allow short-lived file locks to clear without waiting indefinitely."""
    for delay in (0.05, 0.1, 0.2):
        try:
            return operation(*args, **kwargs)
        except PermissionError:
            time.sleep(delay)
    return operation(*args, **kwargs)


def output_files(root):
    """List real files only, propagating unreadable directories and rejecting links."""
    pending = [root]
    paths = set()
    while pending:
        for path in pending.pop().iterdir():
            name = path.relative_to(root).as_posix()
            require(not path.is_symlink() and not path.is_junction(), f"unsafe output path {name}")
            if path.is_dir():
                pending.append(path)
            else:
                require(path.is_file(), f"unsafe output file {name}")
                paths.add(name)
    return paths


def install_in_place(out, new, files, existing):
    """Replace individual files atomically. Keep the old bytes until verification."""
    print("Install fallback: output directory locked, installing files in place")
    changed = {}
    failed = set()
    # Leave unchanged files alone and publish the manifest last.
    for name in sorted(existing | files.keys(), key=lambda n: (n == "site_manifest.json", n)):
        target = out / name
        try:
            previous = retry_locked(target.read_bytes) if name in existing else None
            if name in files:
                if previous == files[name]:
                    continue
                target.parent.mkdir(parents=True, exist_ok=True)
                retry_locked((new / name).replace, target)
            else:
                retry_locked(target.unlink)
            changed[name] = previous
        except OSError:
            failed.add(name)

    try:
        installed = output_files(out)
        failed.update(installed ^ files.keys())
        for name in installed & files.keys():
            try:
                if retry_locked((out / name).read_bytes) != files[name]:
                    failed.add(name)
            except OSError:
                failed.add(name)
        require(not failed, "install mismatch or locked files: " + ", ".join(sorted(failed)))
    except BaseException as exc:
        for name, previous in reversed(changed.items()):
            try:
                if previous is None:
                    retry_locked((out / name).unlink, missing_ok=True)
                else:
                    backup = new / name
                    backup.parent.mkdir(parents=True, exist_ok=True)
                    backup.write_bytes(previous)
                    retry_locked(backup.replace, out / name)
            except OSError:
                exc.add_note(f"could not restore {name}")
        raise


def install(out, files):
    """Only replace a previous generator-owned tree. Preserve it on any failed check."""
    out.parent.mkdir(parents=True, exist_ok=True)
    require(not out.is_symlink() and not out.is_junction(), "unsafe output directory")
    existing = output_files(out) if out.exists() else set()
    if out.exists() and any(out.iterdir()):
        marker = out / "site_manifest.json"
        require(marker.name in existing, "refusing to replace an unrelated output folder")
        old = json.loads(retry_locked(marker.read_bytes))
        known = set(old["pages"]) | set(old["assets"]) | {marker.name}
        require(existing <= known, f"unknown output files: {sorted(existing - known)}")
    with tempfile.TemporaryDirectory(dir=out.parent, prefix=".site-") as tmp:
        new, old = Path(tmp) / "next", Path(tmp) / "previous"
        for path, data in files.items():
            target = new / path
            require(target.resolve().is_relative_to(new.resolve()), "unsafe output path")
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(data)
            require(target.read_bytes() == data, f"write failed {path}")
        if out.exists():
            try:
                out.rename(old)
            except PermissionError:
                return install_in_place(out, new, files, existing)
        try:
            new.rename(out)
        except OSError:
            if old.exists():
                old.rename(out)
            raise


def build(root, base, date, repo, out, content=CATALOGUE, pictures=None):
    date = datetime.date.fromisoformat(date).isoformat()
    base = absolute(base)
    repo = absolute(repo) if repo else ""
    preview = provenance(root, base)
    patterns = site_privacy.rules(ROOT)
    print("Privacy scan", "generic plus local terms" if "local" in patterns else "generic only")
    site = assemble(root, base, date, repo, preview, content, pictures)
    for line, block, key, message in sorted(site.faults):
        print(f"WARNING {site.content}:{line}: {block} {key}: {message}")
    ratios = verify(site, base, date, preview, patterns)
    second = assemble(root, base, date, repo, preview, content, pictures)
    identical(site.files, second.files)
    install(out, site.files)
    print("Pages", len(site.pages), dict(Counter(p.kind for p in site.pages.values())))
    if site.missing:
        print("Preview only: unresolved evidence paths omitted", len(site.missing))
    print("Catalogue", site.content, "top words", len(site.pages["index.html"].lead.split()))
    print("PASS 10 site name 11 visitor labels 12 opening length 13 no collapsible content 14 test sentences")
    print("Files", len(site.files), "bytes", sum(map(len, site.files.values())))
    largest = max(site.pages, key=lambda p: len(site.files[p]))
    css = len(site.files["site.css"])
    print("Largest", largest, len(site.files[largest]), "CSS", css, "combined", len(site.files[largest])+css)
    print("Minimum contrast", *[round(n, 2) for n in ratios])
    print("PASS 1 hashes 2 links 3 source text 4 privacy 5 resources 6 budgets 7 crawl 8 rebuild 9 contrast")
    print("Manifest SHA-256", sha(site.files["site_manifest.json"]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=ROOT / "build/public_export")
    parser.add_argument("--pictures", choices=PICTURE_MODES)
    parser.add_argument("--content", type=Path, default=CATALOGUE)
    parser.add_argument("--base-url", default=BASE)
    parser.add_argument("--repo-url", default="")
    parser.add_argument("--date", required=True, help="ISO report revision date")
    args = parser.parse_args()
    build(args.input.resolve(), args.base_url, args.date, args.repo_url, ROOT / "build/site",
          args.content.resolve(), args.pictures)


if __name__ == "__main__":
    main()
