"""Offline site checks, run via the workstation launcher."""
import pytest

from scripts import build_site as site, site_privacy


SAMPLE = """@home
title: Sample
top: Start here. [publication_draft/a.md:1]
method: A calculation. [Key]
@family rings
name: Rings
gloss: A group. [Key]
@approach coil
family: rings
name: Coil
aka:
gloss: A loop. [Key]
card: It worked. [publication_draft/a.md:1]
pages: a
picture: coil
picture_brief: Draw a loop
caption: A copper ring. [Key]
how: Current flows. [Key]
mode: shortfall
@problem loss
name: Loss
gloss: A loss. [Key]
card: Too hot. [Key]
pages: b
picture: loss
picture_brief: Draw heat
caption: Escaping heat. [Key]
how: Heat escapes. [Key]
mode: open
@retired
pages: c
@industry
row: Example | coil | Making coils. | [Key]
"""


def sample_catalogue(source, preview=False):
    files = {"report/a.md": b"# Example", site.REFERENCES: b"key,title\nKey,Example paper"}
    return site.catalogue("sample.md", source, set("abc"), {"coil", "loss"}, files.__getitem__, preview)


def test_industry_grouping_links_and_sources():
    plain = "row: Other | none: heat & light | Builds a lamp | [Key]\n"
    data = SAMPLE.replace("@industry\n", "@industry\n" + plain)
    data += "row: Second | coil | Winding coils | [Key]\n" + plain.replace("Other", "Third")
    edition = site.Site.__new__(site.Site)
    edition.entries, edition.rows, edition.references = sample_catalogue(data)
    edition.repo = ""
    edition.words = site.json.loads((site.ASSETS / "strings.json").read_bytes())
    page = site.Page("index.html", "home", "Title", "Lead", [], set())
    html = site.industry(edition, page)
    heading = "Approaches this archive does not cover"
    assert html.count(heading) == 1 and "none:" not in html
    linked, other = html.split(heading)
    assert linked.index("Example") < linked.index("Second")
    assert linked.count('<a href="approaches/coil/index.html">Coil</a>') == 2
    assert other.index("Other") < other.index("Third")
    assert other.count("<td>heat &amp; light</td>") == 2
    assert html.count('href="#source-1"') == 4
    assert site.source_list(edition, page).count('id="source-1"') == 1
    item = edition.entries["approach", "coil"]
    names = site.industry(edition, page, item)
    assert "Example" in names and "Other" not in names
    edition.rows = edition.rows[:2]
    assert heading not in site.industry(edition, page)


@pytest.mark.parametrize("label", ["none:", "none: D42", "none: <b>light</b>", "none: [Key]"])
def test_industry_rejects_invalid_plain_names(label):
    with pytest.raises(ValueError, match="sample.md:33:"):
        sample_catalogue(SAMPLE.replace("| coil |", f"| {label} |"))


def test_industry_requires_short_clause_and_source_for_unlinked_rows():
    data = SAMPLE.replace("| coil |", "| none: heat |")
    with pytest.raises(ValueError, match="12 words"):
        sample_catalogue(data.replace("Making coils.", "word " * 13))
    with pytest.raises(ValueError, match="sample.md:33:"):
        sample_catalogue(data.replace("Making coils. | [Key]", "Making coils. |"))


def test_industry_heading_keeps_attribute_restrictions():
    site.Inspect("test").feed('<th colspan="3">Group</th>')
    for tag in ('<td colspan="3">', '<th colspan="4">'):
        with pytest.raises(ValueError, match="unexpected attribute"):
            site.Inspect("test").feed(tag)


def test_dimensionless_ratio_and_measurements_in_facts():
    row = "Required ion-to-electron power ratio | 27 [publication_draft/dossiers/29_many_pass_alpha_channel.md:76]"
    facts = row + " ¶ Field | 10 T [Key] ¶ Time | 28 s [Key] ¶ Range | 13–17 cm [Key]"
    source = SAMPLE.replace("aka:", "aka:\nfacts: " + facts)
    files = {"report/a.md": b"# Example", site.REFERENCES: b"key,title\nKey,Example paper",
             "report/dossiers/29_many_pass_alpha_channel.md": b"\n" * 75 + b"Required ratio"}
    entries, _, _ = site.catalogue("sample.md", source, set("abc"), None, files.__getitem__)
    item = entries["approach", "coil"]
    assert item.values["facts"][0] == ("Required ion-to-electron power ratio", "27")
    assert item.pins["facts"][0] == ("report/dossiers/29_many_pass_alpha_channel.md", "76")


def test_catalogue():
    entries, rows, refs = sample_catalogue(SAMPLE)
    coil = entries["approach", "coil"]
    assert coil.values["card"] == "It worked."
    assert coil.pins["card"] == [("report/a.md", "1")]
    assert coil.path == "approaches/coil/index.html"
    assert rows[0][1:4] == ("Example", "coil", "Making coils.")
    assert refs == {"Key": "Example paper"}


@pytest.mark.parametrize("old,new,line", [
    ("@home", "@wrong", 1), ("title:", "other:", 2), ("aka:\n", "", 8),
    ("family: rings", "family: absent", 9), ("pages: a", "pages: z", 14),
    ("picture: coil", "picture: missing", 15), ("A loop. [Key]", "A loop.", 12),
    ("Start here. [publication_draft/a.md:1]", "Start here. [publication_draft/a.md:2]", 3),
    ("[Key]", "[Missing]", 4), ("@retired\npages: c\n", "", 32),
    ("| coil |", "| wrong |", 33), ("pages: c", "pages: a", 31),
    ("aka:", "name: duplicate", 11), ("Escaping heat.", "T-270", 27),
])
def test_catalogue_errors(old, new, line):
    with pytest.raises(ValueError, match=f"sample.md:{line}:"):
        sample_catalogue(SAMPLE.replace(old, new))


@pytest.mark.parametrize("old,new,error", [
    ("mode: open", "mode: blocked", "unknown mode"),
    ("mode: open", "mode: check", "missing scope"),
    ("mode: open", "", "missing mode"),
    ("aka:", "aka:\nrelated: absent", "unknown problem"),
    ("aka:", "aka:\nfacts: A | B [Key]", "four to six"),
    ("aka:", "aka:\nfacts: A | B", "missing pin"),
    ("Start here.", "word " * 61, "top too long"),
])
def test_modes_and_limits(old, new, error):
    with pytest.raises(ValueError, match=error):
        sample_catalogue(SAMPLE.replace(old, new))


def test_preview_default_and_sentence_pins(capsys):
    source = SAMPLE.replace("mode: open", "").replace("Start here.", "Start here")
    entries, _, _ = sample_catalogue(source.replace("a.md:1]", "a.md:1]."), True)
    assert entries["problem", "loss"].values["mode"] == "shortfall"
    assert entries["home", None].values["top"] == "Start here."
    assert "missing mode" in capsys.readouterr().out


def test_editorial_material_never_enters_catalogue():
    source = SAMPLE.replace("title: Sample", "title: Sample\ntitle2: Spare\ntop3: Draft")
    source += "unsourced:\nUnverified | coil\n\n@notes\nFree-form: Draft\n"
    parsed = sample_catalogue(source)
    assert parsed[0]["home", None].values["title"] == "Sample"
    assert "Spare" not in repr(parsed) and "Unverified" not in repr(parsed) and "Draft" not in repr(parsed)
    for typo in ["titlex: Spare", "titlz2: Spare", "@bad", "stray: Draft"]:
        with pytest.raises(ValueError, match="unknown"):
            sample_catalogue(source.replace("title2: Spare", typo), True)
    with pytest.raises(ValueError, match="unknown"):
        sample_catalogue(source.replace("Unverified | coil", "unknown: Name | coil"), True)


def test_preview_collects_content_faults_and_checks_complete_blocks(capsys):
    source = SAMPLE.replace("aka:", "aka: Winding [Key]").replace("Current flows. [Key]", "One [Key]. Two [Missing].")
    entries, _, _ = sample_catalogue(source, True)
    coil = entries["approach", "coil"]
    assert coil.values["aka"] == "Winding" and coil.values["how"] == "One. Two."
    assert coil.pins["how"] == [(site.REFERENCES, "Key")]
    assert "unknown reference Missing" in capsys.readouterr().out
    with pytest.raises(ValueError, match="unknown reference Missing"):
        sample_catalogue(source.replace("mode: shortfall", "mode: shortfall\nstatus: complete"), True)
    with pytest.raises(ValueError, match="unknown reference Missing"):
        sample_catalogue(source)


def test_partial_preview_omits_missing_destinations(capsys):
    source = SAMPLE.replace("pages: a", "pages: a, unknown\nrelated: bad, loss")
    entries, rows, _ = sample_catalogue(source.replace("| coil |", "| wrong |"), True)
    assert entries["approach", "coil"].values["pages"] == ["a"]
    assert entries["approach", "coil"].values["related"] == ["loss"]
    assert rows == [] and "unknown page" in capsys.readouterr().out


def test_preview_warning_rows_retain_line_and_block():
    faults = []
    files = {"report/a.md": b"# Example", site.REFERENCES: b"key,title\nKey,Example paper"}
    source = SAMPLE.replace("A loss. [Key]", "A loss.").replace("Making coils. | [Key]", "Making coils.")
    _, rows, _ = site.catalogue("sample.md", source, set("abc"), None, files.__getitem__, True, faults)
    assert [row[:3] for row in faults] == [(22, "loss", "gloss"), (33, "industry", "row")]
    assert rows[0][-1] == []
    with pytest.raises(ValueError, match="missing pin"):
        sample_catalogue(source.replace("mode: open", "mode: open\nstatus:complete"), True)


def test_repository_file_links(tmp_path):
    from types import SimpleNamespace

    (tmp_path / "sample.md").write_text("example", encoding="utf-8")
    root = "https://github.com/example/project/"
    for repo, prefix in [(root, root + "blob/main/"), (root + "blob/v1/", root + "blob/v1/"),
                         ("https://example.org/files/", "https://example.org/files/")]:
        edition = SimpleNamespace(root=tmp_path, repo=repo, external=set())
        renderer = site.Renderer(edition, SimpleNamespace(sources=set()), SimpleNamespace(path="a.md"))
        link = renderer.link("test", "sample.md?plain=1#L1-L2")
        expected = prefix + "sample.md?plain=1#L1-L2"
        assert expected in link and edition.external == {expected}


@pytest.mark.parametrize("field", ["card: Too hot. [Key]", "caption: Escaping heat. [Key]", "how: Heat escapes. [Key]"])
def test_incomplete_preview_warns_and_release_refuses(field, capsys):
    data = SAMPLE.replace(field + "\n", "")
    sample_catalogue(data, True)
    assert "WARNING sample.md:20" in capsys.readouterr().out
    with pytest.raises(ValueError, match="missing"):
        sample_catalogue(data)


def test_complete_entry_and_fallback():
    complete = SAMPLE.replace("aka:", "aka:\nstatus: complete")
    with pytest.raises(ValueError, match="missing change, detail, facts, found"):
        sample_catalogue(complete)
    complete = complete.replace("aka:", "aka:\nfacts: " + " ¶ ".join(f"Row {i} | Test [Key]" for i in range(4)))
    complete = complete.replace("aka:", "aka:\nfound: Hot. [Key]\ndetail: One. ¶ Two. [Key]\nchange: Cool. [Key]")
    sample_catalogue(complete)
    assert site.paragraphs("One. ¶ Two.") == "<p>One.</p><p>Two.</p>"
    with pytest.raises(ValueError, match="picture_brief"):
        sample_catalogue(SAMPLE.replace("picture_brief: Draw heat\n", ""))
    with pytest.raises(ValueError, match="missing picture"):
        sample_catalogue(SAMPLE.replace("loss", "missing").replace("gmissing", "gloss"))


@pytest.mark.parametrize("mode,found,change", [
    ("shortfall", "What gets in the way", "What would change this"),
    ("open", "What we found", "What would settle this"),
    ("check", "What the check found", "Remaining unknowns"),
])
def test_study_template(mode, found, change):
    data = SAMPLE.replace("aka:", "aka: Winding\nrelated: loss\nfound: Hot. [Key]\n"
                          "detail: One. ¶ Two. [Key]\nchange: Cool. [Key]\nfacts: " +
                          " ¶ ".join(f"Row {i} | Test [Key]" for i in range(4)))
    data = data.replace("mode: shortfall", "mode: " + mode + ("\nscope: Verify. [Key]" if mode == "check" else ""))
    edition = site.Site.__new__(site.Site)
    edition.entries, edition.rows, edition.references = sample_catalogue(data)
    edition.content, edition.repo, edition.pages = "sample.md", "", {}
    edition.words = site.json.loads((site.ASSETS / "strings.json").read_bytes())
    edition.docs = {"a": site.parse("a.md", "# A\n## What was tested\nExample.")}
    edition.picture = lambda p, e: "<figure>Example</figure>"
    item = edition.entries["approach", "coil"]
    site.study(edition, item)
    html = edition.pages[item.path].body
    labels = ["A loop.", "Also known as", "Winding", "<figure>", "What it is", "Who is working on it", found, "In more detail",
              "<table>", "<p>One.</p><p>Two.</p>", change, "Related common problems",
              "Tests and sources", "Example paper"]
    assert [html.index(label) for label in labels] == sorted(html.index(label) for label in labels)
    assert "<details" not in html and "Draw a loop" not in html
    assert ("Verify." in html) == (mode == "check")


@pytest.mark.parametrize("kind,slug", [("approach", "coil"), ("problem", "loss")])
@pytest.mark.parametrize("repo", ["", "https://example.org/files/"])
def test_written_tests_replace_tables_and_keep_sources(tmp_path, kind, slug, repo):
    key = "picture: " + slug
    data = SAMPLE.replace(key, key + """
test: T-42 | records/LAB_RECORD.md | The coil held. [Paper]
test: Heat check | report/a.md#what-was-tested | Heat & light escaped. [publication_draft/a.md:1]
test: Second check | findings/run.md?plain=1#L3 findings/run.md?plain=1#L7 | The loss doubled. [Key]
test: Comparison | report/#comparison | The control stayed cold. [Key]""")
    files = {"report/a.md": b"# Example", site.REFERENCES: b"key,title\nKey,Example paper\nPaper,Test paper"}
    edition = site.Site.__new__(site.Site)
    edition.entries, edition.rows, edition.references = site.catalogue(
        "sample.md", data, set("abc"), None, files.__getitem__)
    edition.content, edition.repo, edition.pages = "sample.md", repo, {}
    edition.root, edition.external, edition.records = tmp_path, set(), {"T-42": 17}
    for path in (site.RECORD, "report/a.md", "findings/run.md"):
        (tmp_path / path).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / path).touch()
    edition.words = site.json.loads((site.ASSETS / "strings.json").read_bytes())
    edition.docs = {name: site.parse(f"report/{name}.md", """# Trap
## What was tested
|Test|Question|Result|
|---|---|---|
|T-42|Raw question?|Raw result.|""") for name in "ab"}
    edition.picture = lambda p, e: ""
    item = edition.entries[kind, slug]
    site.study(edition, item)
    html = edition.pages[item.path].body.split("Tests and sources")[1]
    assert "Raw question" not in html and "Raw result" not in html
    expected = ["The coil held.", "Heat &amp; light escaped.", "The loss doubled.",
                "The control stayed cold.", "Test paper"]
    assert [html.index(t) for t in expected] == sorted(html.index(t) for t in expected)
    assert 'href="../../report/index.html#comparison"' in html
    assert "findings/run.md?plain=1#L7" not in html
    if repo:
        for target in ("records/LAB_RECORD.md?plain=1#L17", "report/a.md#what-was-tested",
                       "findings/run.md?plain=1#L3", edition.docs[item.values["pages"][0]].path):
            assert f'href="{repo}{target}"' in html
        assert html.index("Test paper") < html.index(edition.words["chapter"])
    else:
        assert "records/" not in html and "findings/" not in html and "what-was-tested" not in html
    other = next(e for e in edition.entries.values() if e.kind in {"approach", "problem"} and e != item)
    site.study(edition, other)
    original = edition.pages[other.path].body
    assert "Raw question?" in original and "Raw result." in original and "Test paper" not in original


@pytest.mark.parametrize("preview", [False, True])
def test_long_sentences_still_need_pins(preview):
    def load(row):
        return sample_catalogue(SAMPLE.replace("pages: a", "pages: a\ntest: " + row), preview)

    prefix = "Check | report/a.md#what-was-tested | "
    load(prefix + "word " * 65 + "[Key] [publication_draft/a.md:1]")
    for invalid in ("Unpinned.", "[Key]", "Unknown. [Missing]"):
        with pytest.raises(ValueError, match="sample.md:15:"):
            load(prefix + invalid)


@pytest.mark.parametrize("row", ["Missing fields", " | report/a.md | Example. [Key]",
                                 "Test | | Example. [Key]", "T-1 | ../a.md | Example. [Key]",
                                 "T-1 | https://example.org/ | Example. [Key]",
                                 "T-1 | a.md ../b.md | Example. [Key]",
                                 "T-1 | a.md#bad? | Example. [Key]", "D57 | a.md | Example. [Key]"])
def test_invalid_written_tests(row):
    with pytest.raises(ValueError, match="sample.md:15:"):
        sample_catalogue(SAMPLE.replace("pages: a", "pages: a\ntest: " + row))


def test_long_copy_and_card_paragraphs(capsys):
    long = "word " * 1501 + "end."
    data = SAMPLE.replace("A loop.", "The dossier is parked.").replace("It worked.", "First. ¶ Second.")
    data = data.replace("Too hot.", "word " * 84 + "end.")
    data = data.replace("Current flows.", "First. ¶ " + long)
    data = data.replace("mode: shortfall", "mode: shortfall\nfound: One. ¶ Two. [Key]\ndetail: " + long + " [Key]")
    edition = site.Site.__new__(site.Site)
    edition.entries, edition.rows, edition.references = sample_catalogue(data)
    assert "WARNING" not in capsys.readouterr().out
    edition.content, edition.repo, edition.pages = "sample.md", "", {}
    edition.words = site.json.loads((site.ASSETS / "strings.json").read_bytes())
    edition.docs = {"a": site.parse("a.md", "# A\n## What was tested\nExample.")}
    edition.picture = lambda *args, **kwargs: "<figure>Example</figure>"
    item = edition.entries["approach", "coil"]
    home = site.Page("index.html", "home", "Title", "Lead", [], set())
    assert "<p>First.</p><p>Second.</p>" in site.cards(edition, home, [item])
    site.study(edition, item)
    html = edition.pages[item.path].body
    assert f"<p>First.</p><p>{long}</p>" in html
    assert "<p>One.</p><p>Two.</p>" in html
    assert html.count(long) == 2


@pytest.mark.parametrize("preview", [False, True])
def test_identifiers_warn_only_in_page_copy(preview, capsys):
    data = SAMPLE.replace("Current flows.", "Test T-270.").replace("pages: a", "pages: a\ntest: T1 | a.md | D3. [Key]")
    entries, _, _ = sample_catalogue(data, preview)
    assert entries["approach", "coil"].tests[0].sentence == "D3."
    out = capsys.readouterr().out
    assert "coil how: internal label T-270" in out and "coil test T1: internal label D3" in out
    for field in ("Coil", "A copper ring.", "A group.", "Start here."):
        with pytest.raises(ValueError, match="internal label"):
            sample_catalogue(SAMPLE.replace(field, "T-270"), preview)


def test_blocks_and_escaping():
    doc = site.parse("sample", """# Title
> **Fuel** · Mix[^1]<br>

## Section
A & B < 7 and S*/E, *one* **two** `three` [Text2020].
- item
|a|b|
|---|---|
|1|2|
[^1]: [report/x.md, line 3](x.md?plain=1#L3)
""")
    assert doc.blocks[1].value == ["Fuel", "Mix[^1]"]
    html = site.render_blocks(doc.blocks[2:], lambda b, s: site.inline(s, doc.where(b)),
                              lambda b: f"<h2>{b.value}</h2>")
    assert "A &amp; B &lt; 7 and S*/E" in html
    assert "<em>one</em> <strong>two</strong> <code>three</code>" in html
    assert "<ul>\n<li>item</li>\n</ul>" in html
    assert "<td>1</td><td>2</td>" in html


@pytest.mark.parametrize("syntax", [
    "##### unknown", "###", "   indented", "> > nested", "![a](b)", "<script>",
    "1. list", "**bad", "~~strike~~", "[x](javascript:bad)", "[^1]", "```",
    "|a|b|\n|-|-|\n|a|", "|a|\n|b|", "# again", "[^2]: invalid",
])
def test_unknown_is_located(syntax):
    with pytest.raises(ValueError, match=r"sample:\d+:"):
        site.parse("sample", "# Title\n" + syntax)


def test_available_export():
    report = site.ROOT / "build/site_input/report"
    if not (report.parent / "PREVIEW.json").is_file() or "commit" not in site.json.loads(
            (report.parent / "PREVIEW.json").read_bytes()):
        pytest.skip("no refreshed local preview")
    chapters = [report / f"{stem}.md" for stem in ("overview", "method", "killers")]
    chapters.extend(sorted((report / "dossiers").glob("*.md")))
    assert len(chapters) == 39
    for path in chapters:
        site.parse(path.relative_to(report.parent).as_posix(), path.read_text(encoding="utf-8"))


def test_chapter_image_with_own_notes_and_missing_file(tmp_path):
    path = "report/dossiers/sample.md"
    chapter = tmp_path / path
    chapter.parent.mkdir(parents=True)
    chapter.write_text("""# Title

![A & B](../figures/test.svg)

**Figure E · Two coils.** A caption with a source.[^1]

Next paragraph.
[^1]: [report/dossiers/sample.md, line 1](sample.md?plain=1#L1)
""", encoding="utf8")
    edition = site.Site.__new__(site.Site)
    edition.root, edition.files, edition.inputs = tmp_path, {}, {}
    edition.repo, edition.missing = "", set()
    with pytest.raises(ValueError, match=r"report/dossiers/sample.md:3: .*test.svg"):
        edition.chapter(path)
    svg = tmp_path / "report/figures/test.svg"
    svg.parent.mkdir()
    svg.write_text(f'<svg xmlns="{site.SVG_NS}" viewBox="0 0 60 40"/>', encoding="utf8")
    doc = edition.chapter(path)
    assert [b.kind for b in doc.blocks] == ["h1", "figure", "p"]
    page = site.Page("concepts/sample/index.html", "concept", "Title", "", [], set())
    with pytest.raises(ValueError, match=r"report/figures/test.dark.svg"):
        site.Renderer(edition, page, doc).blocks(doc.blocks[1:])
    svg.with_suffix(".dark.svg").write_bytes(svg.read_bytes())
    renderer = site.Renderer(edition, page, doc)
    html = renderer.blocks(doc.blocks[1:])
    assert '<picture><source media="screen and (prefers-color-scheme: dark)"' in html
    assert 'srcset="../../images/test.dark.svg"' in html
    assert 'width="60" height="40" loading="lazy" src="../../images/test.svg" alt="A &amp; B"' in html
    assert '<figcaption><strong>Figure E · Two coils.</strong> A caption with a source.' in html
    assert "</figcaption></figure>\n<p>Next paragraph.</p>" in html
    assert "<sup>" not in html and "line 1" not in html
    assert "report/figures/test.svg" in page.sources
    assert "report/figures/test.dark.svg" in page.sources


@pytest.mark.parametrize("image", [
    "![a](https://example.org/figures/test.svg)", "![a](figures/test.png)",
    "![a](../figures/test.svg)", "![a](figures/../test.svg)", "![a](figures/test.svg#part)",
    "Inline ![a](figures/test.svg)", "![a](figures/test.svg) after", "No images!",
])
def test_reject_nonchapter_images(image):
    with pytest.raises(ValueError, match=r"report/overview.md:3:"):
        site.parse("report/overview.md", f"# Intro\n\n{image}\n\n**Figure D · Map.** Text.")


def test_figure_needs_caption_and_cannot_repeat():
    with pytest.raises(ValueError, match="caption"):
        site.parse("report/overview.md", "# Intro\n\n![a](figures/test.svg)\n\nBody.")
    image = '<img src="images/map.svg" width="1" height="1" alt="Map" loading="lazy">'
    with pytest.raises(ValueError, match="duplicate image"):
        site.Inspect("index.html").feed(image * 2)


def test_unheaded_test_rows_and_gaps():
    for header in ("", "|a|b|c|d|e|f|\n|-|-|-|-|-|-|\n"):
        with pytest.raises(ValueError, match=r"sample:\d+:"):
            site.parse("sample", "# Title\n" + header + "|T-1|q|m|r|b|s|\n\n|T-2|q|m|r|b|s|")


def test_dossier_validates_order_and_named_sections():
    source = "# Title\n" + "".join(f"> **{s}** · data\n" for s in (*site.FACTS, "Status"))
    source += "## In plain words\nLead\n"
    source += "".join(f"## {name}\ncontent\n" for name in site.DIRECTIONS)
    assert site.dossier(site.parse("sample", source)) == 8
    for before, after, line in [("Fuel", "Missing", 2), ("In plain words", "Other", 7),
                                ("Design", "Wrong", 9)]:
        with pytest.raises(ValueError, match=f"sample:{line}:"):
            site.dossier(site.parse("sample", source.replace(before, after)))


def test_disk_and_external_links():
    assert site.relative("concepts/one/index.html", "method/index.html#a") == "../../method/index.html#a"
    assert 'rel="noopener noreferrer"' in site.anchor("https://example.org/", "a&b")
    assert "a&amp;b" in site.anchor("index.html", "a&b")


def test_svg_subset():
    def svg(value):
        return site.clean_svg(f'<svg xmlns="{site.SVG_NS}">{value}</svg>'.encode())

    assert b'fill="#fff"' in svg('<path fill="#fff"/>')
    for bad in ('<script/>', '<path onclick="x"/>', '<use href="https://example.org/"/>',
                '<rect fill="url(https://example.org/paint)"/>', '<foreignObject/>',
                '<g color="#fff"/>', '<path style="fill: #fff"/>', '<style>*{fill:red}</style>'):
        with pytest.raises(ValueError):
            svg(bad)


def test_ordinary_words_never_link_to_glossary():
    words = "Neon slush, fold, stops, drag, thermal reservoir, repeat, tiles and batch."
    doc = site.parse("text", "# Heading\n" + words)
    page = site.Page("index.html", "home", "", "", [], set())
    assert site.Renderer(None, page, doc).blocks(doc.blocks[1:]) == f"<p>{words}</p>"


def test_preview_guard_and_description():
    with pytest.raises(ValueError, match="preview"):
        site.publish_files(None, "https://example.net/", "2026-12-16", True)
    for url in ("http://example.org", "https://example.org/../", "https://example.org/?query"):
        with pytest.raises(ValueError):
            site.absolute(url)
    assert site.description("A 1.2 MW gap. Next.") == "A 1.2 MW gap."
    assert len(site.description("word " * 50)) < 160


@pytest.fixture
def small():
    """One-page fixture with an independent source and no checkout/export dependency."""
    from types import SimpleNamespace

    words = site.json.loads((site.ASSETS / "strings.json").read_bytes())
    path = "index.html"
    page = site.Page(path, "home", "Title", "A finding.", [],
                     {"report/overview.md", "site_src/strings.json"})
    inputs = {"report/overview.md": b"# Title\nA **finding**.",
              "site_src/strings.json": site.json.dumps(words).encode()}
    edition = SimpleNamespace(words=words, pages={path: page}, files={}, inputs=inputs, external=set())
    head = site.metadata(edition, page, site.BASE, "2026-12-16")
    edition.files[path] = (head + '<h1 id="lead">Title</h1><p>A <a href="#lead">finding</a>.</p>').encode()
    edition.files["sitemap.xml"] = (
        f'<urlset xmlns="{site.SITEMAP}"><url><loc>{site.BASE}</loc></url></urlset>').encode()
    edition.files[site.social(page)] = b"image"
    edition.files["site.css"] = (site.ASSETS / "site.css").read_bytes()
    edition.files["site_manifest.json"] = site.manifest(edition, None)
    return edition


def test_source_and_output_hashes(small):
    row = site.json.loads(small.files["site_manifest.json"])["pages"]["index.html"]
    assert row["sources"]["report/overview.md"] == site.sha(b"# Title\nA **finding**.")
    assert row["sha256"] == site.sha(small.files["index.html"])
    small.inputs["report/overview.md"] += b"\n"
    assert site.manifest(small, None) != small.files["site_manifest.json"]


@pytest.mark.parametrize("old,new,reason", [
    (b"#lead", b"#absent", "anchor"),
    (b"#lead", b"missing/index.html", "missing"),
    (b"#lead", b"https://example.org/", "external"),
    (b"finding</a>", b"claim</a>", "unsourced"),
    (b"</p>", b"</p><p>Invented sentence.</p>", "unsourced"),
    (b"<p>", b'<p style="color:red">', "attribute"),
    (b"<p>", b'<p onclick="x">', "attribute"),
    (b"<p>", b"<script>run()</script><p>", "script"),
    (b"<p>", b'<img src="http://example.org/image.svg"><p>', "image"),
    (b"<p>", b'<img src="https://example.org/image.svg" width="1" height="1" '
             b'loading="lazy" alt="Title"><p>', "invalid link"),
    (b"canonical", b"missing", "stylesheet"),
    (b"<title>Title</title>", b"", "metadata"),
    (b"TechArticle", b"Wrong", "metadata"),
    (b"<p>", b"<h3>Title</h3><p>", "heading"),
])
def test_crawl_faults(small, old, new, reason):
    site.crawl(small, site.BASE, "2026-12-16")
    small.files["index.html"] = small.files["index.html"].replace(old, new)
    with pytest.raises(ValueError, match=reason):
        site.crawl(small, site.BASE, "2026-12-16")


def test_sitemap_exactly_once(small):
    duplicate = f"<url><loc>{site.BASE}</loc></url></urlset>".encode()
    small.files["sitemap.xml"] = small.files["sitemap.xml"].replace(b"</urlset>", duplicate)
    with pytest.raises(ValueError, match="coverage"):
        site.crawl(small, site.BASE, "2026-12-16")


def test_ship_safe_privacy_checks(tmp_path):
    patterns = site_privacy.rules(tmp_path)
    assert "local" not in patterns
    for unsafe in (b"Bearer " + b"x"*32, b"sk-" + b"a"*24, b"X:" + b"/sample",
                   b"abc" + b"@" + b"example.org", b"abc&#64;example.org", b"/home" + b"/test/file"):
        with pytest.raises(ValueError, match="privacy rule"):
            site_privacy.scan({"index.html": unsafe}, patterns)
    (tmp_path / "build").mkdir()
    (tmp_path / "build/site_private_terms.txt").write_text("fictitious.term\n", encoding="utf8")
    patterns = site_privacy.rules(tmp_path)
    site_privacy.scan({"index.html": b"fictitious term"}, patterns)
    with pytest.raises(ValueError, match="privacy rule local"):
        site_privacy.scan({"index.html": b"Fictitious%2Eterm"}, patterns)


def test_png_rejects_unknown_and_damaged_chunks():
    import zlib

    def chunk(kind, data=b""):
        return len(data).to_bytes(4, "big") + kind + data + zlib.crc32(kind + data).to_bytes(4, "big")

    prefix = bytes.fromhex("89504e470d0a1a0a") + chunk(b"IHDR")
    end = chunk(b"IDAT") + chunk(b"IEND")
    assert site_privacy.png_text(prefix + chunk(b"tEXt", b"test") + end) == "test"
    for image in (prefix + chunk(b"iTXt") + end, prefix + end[:-1], prefix + end + b"trailing"):
        with pytest.raises(ValueError, match="PNG"):
            site_privacy.png_text(image)


def test_weight_resources_and_contrast(small):
    files = small.files
    site.limits(files)
    css = files["site.css"]
    assert min(site.contrast(css.decode())) >= 4.5
    for colour in ("#303841", "#e5ebef"):
        with pytest.raises(ValueError, match="contrast"):
            site.contrast(css.decode().replace(colour, "#888888"))
    for bad in (b"x"*20_000, b"@import 'a'", b"div{background:url(a)}"):
        with pytest.raises(ValueError, match="stylesheet"):
            site.limits({**files, "site.css": bad})
    with pytest.raises(ValueError, match="budget"):
        site.limits({**files, "index.html": b"x"*(150_000-len(css))})
    with pytest.raises(ValueError, match="script"):
        site.limits({**files, "file.js": b"anything"})


@pytest.fixture
def locked_site(small, tmp_path, monkeypatch):
    out = tmp_path / "site"
    site.install(out, small.files)
    rename = site.Path.rename

    def locked(path, dest):
        if path == out:
            raise PermissionError("directory held open")
        return rename(path, dest)

    monkeypatch.setattr(site.Path, "rename", locked)
    monkeypatch.setattr(site.time, "sleep", lambda seconds: None)
    del small.files["sitemap.xml"]
    small.files["index.html"] = b"updated"
    small.files["sub/page.html"] = b"added"
    small.files["site_manifest.json"] = site.manifest(small, None)
    return out


def test_locked_install_retries_and_verifies(locked_site, small, monkeypatch, capsys):
    replace = site.Path.replace
    writes = []

    def busy_once(path, dest):
        writes.append(dest.name)
        if dest.name == "index.html" and writes.count(dest.name) == 1:
            raise PermissionError("busy")
        return replace(path, dest)

    monkeypatch.setattr(site.Path, "replace", busy_once)
    site.install(locked_site, small.files)
    assert writes == ["index.html", "index.html", "page.html", "site_manifest.json"]
    assert capsys.readouterr().out.count("Install fallback") == 1
    assert {name: (locked_site / name).read_bytes() for name in site.output_files(locked_site)} == small.files


@pytest.mark.parametrize("fault", ["locked", "corrupt"])
def test_locked_install_reports_and_restores(locked_site, small, monkeypatch, fault):
    before = {name: (locked_site / name).read_bytes() for name in site.output_files(locked_site)}
    replace = site.Path.replace
    attempts = []

    def broken(path, dest):
        attempts.append(dest.name)
        if dest.name == "index.html":
            if fault == "locked":
                raise PermissionError("busy")
            if attempts.count(dest.name) == 1:
                path.write_bytes(b"bad")
        return replace(path, dest)

    monkeypatch.setattr(site.Path, "replace", broken)
    with pytest.raises(ValueError, match=r"install mismatch.*index\.html"):
        site.install(locked_site, small.files)
    assert "page.html" in attempts
    if fault == "locked":
        assert attempts.count("index.html") == 4
    assert {name: (locked_site / name).read_bytes() for name in site.output_files(locked_site)} == before


def test_rebuild_and_install(small, tmp_path):
    out = tmp_path / "site"
    site.install(out, small.files)
    site.install(out, small.files)
    site.identical(small.files, {p.relative_to(out).as_posix(): p.read_bytes()
                                 for p in out.rglob("*") if p.is_file()})
    with pytest.raises(ValueError, match="identical"):
        site.identical(small.files, {**small.files, "file": b""})
    (out / "extra").write_bytes(b"keep")
    with pytest.raises(ValueError, match="unknown"):
        site.install(out, small.files)
    assert (out / "extra").read_bytes() == b"keep"


@pytest.mark.parametrize("value", ["27", "27 T", "13–17 cm", "10-12 keV", "27:1"])
def test_numeric_fact_cells_pass_visitor_gate(small, value):
    small.inputs["report/overview.md"] += f"\nRatio\n{value}".encode()
    small.files["index.html"] += f"<table><tr><th>Ratio</th><td>{value}</td></tr></table>".encode()
    site.crawl(small, site.BASE, "2026-12-16")


@pytest.mark.parametrize("bad", ["T-12", "D28", "H-12", "R12", "C18", "05 · Trap",
                                  "Dossier 27", "See dossier27", "29_many_pass_alpha_channel.md",
                                  "kill rounds", "Chair"])
def test_visitor_labels(small, bad):
    small.files["index.html"] += f"<p>{bad}</p>".encode()
    with pytest.raises(ValueError, match="internal"):
        site.crawl(small, site.BASE, "2026-12-16")


def test_copy_warning_is_bound_to_the_rendered_element(small):
    page = small.pages["index.html"]
    page.copy_text.add(("p", "Test T-270."))
    small.inputs["report/overview.md"] += b"\nTest T-270."
    small.files["index.html"] += b"<p>Test T-270.</p>"
    site.crawl(small, site.BASE, "2026-12-16")
    small.files["index.html"] += b"<h2>Test T-270.</h2>"
    with pytest.raises(ValueError, match="internal label"):
        site.crawl(small, site.BASE, "2026-12-16")


def test_visitor_limits(small):
    original = small.files["index.html"]
    for content, reason in [
        ("<p>A Fusion Road Less Travelled</p>" * 2, "repeated"),
        ('<section class="tests"><p>H-28</p></section>', "internal test"),
        ("<details><h2>Chair</h2></details>", "collapsible"),
        ("<summary>Hidden</summary>", "collapsible"),
    ]:
        small.files["index.html"] = original + content.encode()
        with pytest.raises(ValueError, match=reason):
            site.crawl(small, site.BASE, "2026-12-16")


def test_local_render_twice():
    root = site.ROOT / "build/site_input"
    content = site.CATALOGUE
    if not (root / "PREVIEW.json").exists() or not content.exists():
        pytest.skip("local catalogue preview unavailable")
    preview = site.provenance(root, site.BASE)
    args = (root, site.BASE, "2026-12-16", "", preview, content)
    edition = site.assemble(*args)
    site.verify(edition, args[1], args[2], preview, site_privacy.rules(site.ROOT))
    site.identical(edition.files, site.assemble(*args).files)
    assert set(edition.pages) == {site.address(n) for n in (*site.NAV, "report")} | {
        e.path for e in edition.group("approach") + edition.group("problem")}
    home = edition.files["index.html"].decode()
    assert home.count("<h1>") == 1
    approaches = edition.group("approach")
    assert home.count('class="placeholder"') == sum(e.slug not in edition.approved for e in approaches)
    for item in approaches:
        assert (f"{item.slug}.card.dark.svg" in home) == (item.slug in edition.approved)
    assert all(any(path.endswith("/" + slug + suffix) for slug in edition.approved
                   for suffix in (".svg", ".dark.svg", ".card.svg", ".card.dark.svg"))
               for path in edition.inputs if path.startswith("site_src/pictures/") and path != site.APPROVED)
    assert "dossier-map.svg" not in home and "crumbs" not in home
    assert home.count("<article>") == len(edition.group("approach")) + len(edition.group("problem"))
    assert "<img" not in edition.pages["approaches/index.html"].body
    assert "<table>" in edition.pages["approaches/index.html"].body
    assert home.index('id="builders"') < home.index('id="problems"') < home.rindex("How it was done")
    assert 'href="#problems"' in home
    assert "gap-scoreboard.svg" in edition.pages["problems/index.html"].body
    assert "dossier-map.svg" in edition.pages["report/index.html"].body
    assert "workflow.svg" in edition.pages["method/index.html"].body
    for path, page in edition.pages.items():
        html = edition.files[path].decode()
        report = site.Inspect(path)
        report.feed(html)
        assert report.title == report.meta["og:title"] == report.meta["twitter:title"]
        assert report.meta["og:image"] == report.meta["twitter:image"] == site.BASE + site.social(page)
        assert "glossary/index.html" not in html
        assert html.count("Private preview") == 1 and "Private preview" in html.split("<footer>")[1]
        assert html.split("<header>")[1].split("</header>")[0].count("<a ") == 5
        if page.kind in {"approach", "problem"}:
            assert "What it is" in page.body
            assert all(x not in page.body for x in ("Last decision", "Trace</", "In plain words", "Picture sources"))
            for tag, value in report.public:
                if site.TEST_ID.search(value):
                    assert tag in {"p", "td"} and (tag, value) in page.copy_text
            slug = path.split("/")[1]
            assert html.count('class="placeholder"') == int(slug not in edition.approved)
            assert (f"{slug}.dark.svg" in html) == (slug in edition.approved)
        assert "<details" not in html and "<summary" not in html
    linked = site.assemble(root, site.BASE, args[2], "https://example.org/code/", preview, content)
    site.verify(linked, args[1], args[2], preview, site_privacy.rules(site.ROOT))
    assert any("/records/LAB_RECORD.md?plain=1#L" in p.body for p in linked.pages.values())


def test_release_references_are_opt_in_and_confined(tmp_path):
    from types import SimpleNamespace
    repo = "https://example.org/source/tag/"
    edition = SimpleNamespace(repo="", root=tmp_path, missing=set(), external=set(), routes={})
    doc = site.parse("report/overview.md", "# Chapter")
    page = site.Page("index.html", "home", doc.title, "Lead", [], set())
    renderer = site.Renderer(edition, page, doc)
    label, ref = "proof.md, line 1", "../proof.md?plain=1#L1"
    assert renderer.link(label, ref) == label
    assert edition.missing == {"proof.md"}
    edition.repo = repo
    with pytest.raises(ValueError, match="invalid reference"):
        renderer.link(label, ref)
    (tmp_path / "proof.md").write_text("Evidence", encoding="utf8")
    assert renderer.link(label, ref) == site.anchor(repo + "proof.md?plain=1#L1", label)
    with pytest.raises(ValueError, match="unsafe reference"):
        renderer.link(label, "../../proof.md")
    with pytest.raises(ValueError, match="unexpected external"):
        renderer.link(label, "https://example.org/unrelated")


def test_preview_checks_bibliography_hash(tmp_path):
    path = tmp_path / site.REFERENCES
    path.parent.mkdir(parents=True)
    path.write_bytes(b"key,title")
    record = dict(commit="a"*40, hashes={site.REFERENCES: site.sha(path.read_bytes())})
    (tmp_path / "PREVIEW.json").write_text(site.json.dumps(record), encoding="utf8")
    assert site.provenance(tmp_path, site.BASE) == record
    path.write_bytes(b"changed")
    with pytest.raises(ValueError, match="source mismatch"):
        site.provenance(tmp_path, site.BASE)


def test_preview_hash_check_and_missing_marker(tmp_path):
    root = tmp_path / "site_input"
    root.mkdir()
    with pytest.raises(ValueError, match="missing preview"):
        site.provenance(root, site.BASE)
    (root / "report").mkdir()
    (root / "report/page.md").write_bytes(b"modified")
    record = dict(commit="a"*40, hashes={"report/page.md": site.sha(b"original")})
    (root / "PREVIEW.json").write_text(site.json.dumps(record), encoding="utf8")
    with pytest.raises(ValueError, match="source mismatch"):
        site.provenance(root, site.BASE)
    with pytest.raises(ValueError, match="preview requires"):
        site.provenance(root, "https://example.net/report/")


def test_test_rows_ignore_other_sections_and_tables():
    doc = site.parse("a.md", """# Trap
## What was tested
|Test|Question and control|Result|Basis|Standing|
|---|---|---|---|---|
|T-42|Can it hold?|Yes.|Model|Verified|

|Requirement|Ratio|
|---|---|
|No|1|
## Trace
Hidden text.""")
    assert list(site.test_rows(doc)) == [("T-42", "Can it hold?", "Yes.")]


@pytest.mark.parametrize("kind,slug", [("approach", "coil"), ("problem", "loss")])
def test_approved_picture_and_note(tmp_path, monkeypatch, kind, slug):
    key = "picture: " + slug
    source = SAMPLE.replace(key, key + "\npicture_note: Bend & return. [publication_draft/a.md:1]")
    item = sample_catalogue(source)[0][kind, slug]
    with pytest.raises(ValueError, match="pin"):
        sample_catalogue(source.replace("Bend & return. [publication_draft/a.md:1]", "Bend & return."))
    edition = site.Site.__new__(site.Site)
    edition.root = tmp_path
    edition.inputs, edition.files, edition.pages = {}, {}, {}
    edition.content, edition.pictures, edition.approved = "sample.md", "placeholder", set()
    monkeypatch.setattr(site, "ASSETS", tmp_path)
    directory = tmp_path / "pictures"
    directory.mkdir()
    page = edition.page(item.path, kind, "A", "Lead")
    assert 'class="placeholder"' in edition.picture(page, item)
    assert not edition.files
    edition.approved.add(slug)
    for suffix in (".svg", ".dark.svg", ".card.svg", ".card.dark.svg"):
        (directory / (slug + suffix)).write_text(
            f'<svg xmlns="{site.SVG_NS}" viewBox="0 0 960 540"/>', encoding="utf8")
    card = edition.picture(page, item, card=True)
    assert slug + ".card.dark.svg" in card and "<em>" not in card
    assert "report/a.md" not in page.sources
    html = edition.picture(page, item)
    assert slug + ".dark.svg" in html and site.APPROVED in page.sources
    assert "report/a.md" in page.sources
    assert item.values["caption"] + "<div><em>Bend &amp; return.</em></div></figcaption>" in html


def test_light_print_and_dark_picture(tmp_path, monkeypatch):
    edition = site.Site.__new__(site.Site)
    edition.root = tmp_path
    edition.inputs, edition.files, edition.pages = {}, {}, {}
    edition.content = "sample.md"
    edition.pictures = "real"
    monkeypatch.setattr(site, "ASSETS", tmp_path)
    directory = tmp_path / "pictures"
    directory.mkdir()
    item = sample_catalogue(SAMPLE)[0]["approach", "coil"]
    page = edition.page(item.path, "approach", "A", "Lead")
    svg = f'<svg xmlns="{site.SVG_NS}" viewBox="0 0 960 540"><path fill="#fff"/></svg>'
    (directory / "a.svg").write_text(svg, encoding="utf8")
    light = edition.picture(page, item)
    assert "<picture>" not in light and 'alt="A copper ring."' in light
    assert "<figcaption>A copper ring.</figcaption>" in light
    assert "<details>" not in light and "Draw a loop" not in light
    (directory / "coil.card.svg").write_text(svg, encoding="utf8")
    (directory / "coil.card.dark.svg").write_text(svg, encoding="utf8")
    card = edition.picture(page, item, card=True)
    assert "coil.card.svg" in card and "coil.card.dark.svg" in card and "figcaption" not in card
    dark = directory / "a.dark.svg"
    dark.write_text(svg.replace("#fff", "#000"), encoding="utf8")
    body = edition.picture(page, item)
    assert '<picture><source media="screen and (prefers-color-scheme: dark)"' in body
    assert body.count('width="960" height="540"') == 2
    assert "site_src/pictures/a.dark.svg" in page.sources
    assert b"#000" in edition.files["images/a.dark.svg"]
    report = site.Inspect(page.path)
    report.feed(body)
    assert report.links == ["../../images/a.dark.svg", "../../images/a.svg"]
    with pytest.raises(ValueError, match="unsafe URL"):
        report.feed('<img srcset="https://example.org/remote.svg">')
    with pytest.raises(ValueError, match="mismatched"):
        site.Inspect(page.path).feed(body.replace('height="540"', 'height="500"', 1))
    dark.write_text(svg.replace("540", "500"), encoding="utf8")
    edition.files.clear()
    edition.inputs.clear()
    with pytest.raises(ValueError, match="viewBox"):
        edition.picture(page, item)
