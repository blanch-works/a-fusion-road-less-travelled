"""Offline tests for the private page importer."""
import pytest

from scripts import ingest_rewrite as ingest


ORIGINAL = """@home
title: Keep this
@approach coil
name: Coil
gloss: Old [One] [Two] [One].
card: Old [One]
facts: First | 1 [One] ¶ Second | 2 [Two]
how: Old [One]
found: Old [One]
detail: Old [One]
change: Old [One]
test: T2 | a.md b.md | Old [Two]
test: T1 | a.md | Old [One]
@notes
how: Editorial
"""

SOURCE = """# Heading

Page: coil
Facts behind it (ignore): 5

gloss: New   text—unchanged!
card: First line
continues here.

Next paragraph.
facts: A | 1

B | 3
how: New
found: New
detail: New
change: New
test T1: One.
test T2: Two.
"""


@pytest.fixture
def pages(tmp_path):
    group = tmp_path / "1"
    group.mkdir()
    (group / "coil.md").write_text(SOURCE, encoding="utf8")
    (group / "coil.md.old").touch()
    (group / "Old").mkdir()
    (group / "Old/coil.md").touch()
    return ingest.read_pages(tmp_path)


def test_rewrite_preserves_order_and_provenance(pages):
    updated, changes = ingest.transform(ORIGINAL, pages)
    assert changes == [("coil", 2, "2", "3")]
    assert "gloss: New text—unchanged! [One] [Two]\n" in updated
    assert "card: First line continues here. ¶ Next paragraph. [One]\n" in updated
    assert "facts: A | 1 [One] ¶ B | 3 [Two]\n" in updated
    assert "test: T2 | a.md b.md | Two. [Two]\ntest: T1 | a.md | One. [One]\n" in updated
    assert updated.startswith("@home\ntitle: Keep this\n@approach coil\nname: Coil\n")
    assert updated.endswith("@notes\nhow: Editorial\n")
    ingest.check(updated, pages)
    assert ingest.transform(updated, pages) == (updated, [])
    with pytest.raises(ValueError, match="copy differences"):
        ingest.check(updated.replace("Two.", "Two!"), pages)


@pytest.mark.parametrize("facts", ["New | 4", "A | 1 ¶ B | 2 ¶ C | 3"])
def test_changed_row_count_uses_pin_union(pages, facts):
    pages["coil"]["facts"] = facts
    updated, _ = ingest.transform(ORIGINAL, pages)
    assert "facts: " + " ¶ ".join(row + " [One] [Two]" for row in facts.split(" ¶ ")) in updated
    ingest.check(updated, pages)


def test_refuse_mismatched_page_or_test(pages):
    with pytest.raises(ValueError, match="page mismatch"):
        ingest.transform(ORIGINAL.replace("@approach coil", "@problem other"), pages)
    del pages["coil"]["test T1"]
    with pytest.raises(ValueError, match="field mismatch"):
        ingest.transform(ORIGINAL, pages)
