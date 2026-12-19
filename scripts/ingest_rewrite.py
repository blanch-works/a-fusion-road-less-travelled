"""Install or check approved page files against the existing pinned catalogue."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path
import re
import tempfile

CATALOGUE = Path(__file__).resolve().parents[1] / "site_src/catalogue.md"
FIELDS = {"gloss", "card", "scope", "facts", "how", "found", "detail", "change"}
KEY = re.compile(r"^(gloss|card|scope|facts|how|found|detail|change|test T\d+):[ \t]*", re.M)
PIN = re.compile(r"\[[^\[\]\n]+\]")
BREAK = " ¶ "


def read_pages(folder):
    pages = {}
    for directory in [folder, *(folder / str(i) for i in range(1, 6))]:
        for path in sorted(directory.glob("*.md")):
            slug = path.stem
            text = path.read_text(encoding="utf-8-sig")
            parts = KEY.split(text)
            if slug in pages or not re.search(r"^Page:\s*" + re.escape(slug) + r"\s*$", parts[0], re.M):
                raise ValueError(f"{path}: duplicate or mismatched page")
            fields = pages[slug] = {}
            for key, raw in zip(parts[1::2], parts[2::2]):
                paragraphs = re.split(r"\n[ \t]*\n+", raw.strip())
                value = BREAK.join(" ".join(p.split()) for p in paragraphs)
                if key in fields or not value or any(c in raw for c in "[]¶"):
                    raise ValueError(f"{path}: duplicate, empty or ambiguous {key}")
                fields[key] = value
            missing = FIELDS - {"scope"} - fields.keys()
            if missing:
                raise ValueError(f"{path}: missing {sorted(missing)}")
    if not pages:
        raise ValueError("no page files")
    return pages


def slots(lines):
    """Index just the editable values, retaining each test's original label and links."""
    result = {}
    slug = None
    for i, line in enumerate(lines):
        if line.startswith("@"):
            kind, _, name = line.strip().partition(" ")
            slug = name if kind in {"@approach", "@problem"} else None
            if slug:
                if slug in result:
                    raise ValueError(f"duplicate catalogue page {slug}")
                result[slug] = {}
        key, _, value = line.partition(":")
        if not slug or key not in FIELDS | {"test"}:
            continue
        if key == "test":
            label, _, value = value.split("|", 2)
            key += " " + label.strip()
        if key in result[slug]:
            raise ValueError(f"{slug}: duplicate {key}")
        result[slug][key] = (i, value.strip())
    return result


def unpin(value):
    return re.sub(r"\s*\[[^\[\]\n]+\]", "", value).strip()


def pinned(value, previous):
    pins = list(dict.fromkeys(PIN.findall(previous)))
    if not pins:
        raise ValueError("missing original pins")
    return " ".join([value, *pins])


def fact_values(rows):
    values = []
    for row in rows:
        if row.count("|") != 1:
            raise ValueError("expected fact label and value")
        label, value = row.split("|")
        if not label.strip() or not unpin(value):
            raise ValueError("empty fact label or value")
        values.append(unpin(value))
    return values


def transform(source, pages):
    lines = source.splitlines(keepends=True)
    locations = slots(lines)
    if locations.keys() != pages.keys():
        raise ValueError(f"page mismatch: {sorted(locations.keys() ^ pages.keys())}")
    changes = []
    for slug, fields in locations.items():
        if fields.keys() != pages[slug].keys():
            raise ValueError(f"{slug}: field mismatch {sorted(fields.keys() ^ pages[slug].keys())}")
        for key, (idx, old) in fields.items():
            new = pages[slug][key]
            if key == "facts":
                before, after = old.split(BREAK), new.split(BREAK)
                left, right = fact_values(before), fact_values(after)
                if len(left) != len(right):
                    print(f"Row count {slug}: {len(left)} -> {len(right)}")
                for i in range(max(len(left), len(right))):
                    a = left[i] if i < len(left) else ""
                    b = right[i] if i < len(right) else ""
                    if a != b:
                        changes.append((slug, i + 1, a, b))
                replacement = BREAK.join(pinned(row, before[i] if len(before) == len(after) else old)
                                         for i, row in enumerate(after))
            else:
                replacement = pinned(new, old)
            prefix, _, ending = lines[idx].rpartition(old)
            lines[idx] = prefix + replacement + ending
    return "".join(lines), changes


def check(source, pages):
    actual = {slug: {k: unpin(v) for k, (_, v) in fields.items()}
              for slug, fields in slots(source.splitlines()).items()}
    differences = [(slug, key) for slug in sorted(pages.keys() | actual.keys())
                   for key in sorted(pages.get(slug, {}).keys() | actual.get(slug, {}).keys())
                   if pages.get(slug, {}).get(key) != actual.get(slug, {}).get(key)]
    if differences:
        raise ValueError(f"copy differences: {differences}")
    total = sum(map(len, actual.values()))
    tests = sum(key.startswith("test ") for fields in actual.values() for key in fields)
    print(f"Exact copy: {len(actual)} pages, {total - tests} fields, {tests} tests, 0 differences")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--check", action="store_true", help="compare the catalogue without writing")
    parser.add_argument("--fact-diff", type=Path, help="write changed values to a new TSV on import")
    args = parser.parse_args()
    pages = read_pages(args.folder)
    original = CATALOGUE.read_bytes()
    if args.check:
        check(original.decode(), pages)
        return
    updated, changes = transform(original.decode(), pages)
    check(updated, pages)
    print("Changed fact values:", len(changes))
    if args.fact_diff:
        with args.fact_diff.open("x", encoding="utf-8", newline="") as out:
            writer = csv.writer(out, delimiter="\t", lineterminator="\n")
            writer.writerow(["Page", "Row", "Old value", "New value"])
            writer.writerows(changes)
    if updated.encode() != original:
        with tempfile.TemporaryDirectory(dir=CATALOGUE.parent) as work:
            staged = Path(work) / CATALOGUE.name
            staged.write_bytes(updated.encode())
            if CATALOGUE.read_bytes() != original:
                raise ValueError("catalogue changed during import")
            staged.replace(CATALOGUE)


if __name__ == "__main__":
    main()
