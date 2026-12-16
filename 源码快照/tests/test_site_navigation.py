"""Regression gates for the single ThetaVerse site navigation taxonomy."""

from __future__ import annotations

import importlib.util
import json
import posixpath
import re
from html import escape
from pathlib import Path
from types import ModuleType

import pytest

REPO = Path(__file__).resolve().parents[1]
DOCS = REPO / "docs"
TUTORIALS = REPO / "tutorials" / "docs"
WEBSITE = REPO / "website"


def _load_module(name: str, path: Path) -> ModuleType:
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _source_for_docname(docname: str) -> Path:
    base = DOCS / docname
    for suffix in (".md", ".rst", ".ipynb"):
        candidate = Path(str(base) + suffix)
        if candidate.is_file():
            return candidate
    raise AssertionError(f"missing navigation target docs/{docname}")


def _root_toctree_entries(text: str) -> list[str]:
    entries: list[str] = []
    in_toctree = False
    hidden = False
    for line in text.splitlines():
        if line.strip() == "```{toctree}":
            in_toctree = True
            hidden = False
            continue
        if not in_toctree:
            continue
        if line.strip() == "```":
            in_toctree = False
            continue
        if line.startswith(":"):
            hidden = hidden or line.strip() == ":hidden:"
            continue
        if hidden and line.strip():
            entries.append(line.strip())
    return entries


NAV_ITEMS: tuple = _load_module("thetaverse_site_navigation", DOCS / "_navigation.py").NAV_ITEMS
EXPECTED_LABELS = (
    "Overview",
    "Getting started",
    "Tutorials",
    "How-to guides",
    "API reference",
    "Development",
)


def test_navigation_has_one_small_taxonomy() -> None:
    labels = tuple(item["label"] for item in NAV_ITEMS)
    docnames = tuple(item["docname"] for item in NAV_ITEMS)
    prefixes = [prefix for item in NAV_ITEMS for prefix in item["match_prefixes"]]
    expected_pages = {
        "install": "Getting started",
        "troubleshooting/index": "Getting started",
        "ecosystem/index": "How-to guides",
        "api/reference": "API reference",
        "tutorials/mag/00-start-here": "Tutorials",
        "changelog/index": "Development",
        "design/ThetaVerse_Framework_Complete_Plan_CN": "Development",
    }
    assert labels == EXPECTED_LABELS
    assert len(labels) <= 7
    assert len(set(docnames)) == len(docnames)
    assert len(prefixes) == len(set(prefixes))
    assert all(item.get("description") for item in NAV_ITEMS)
    for pagename, expected_label in expected_pages.items():
        matches = [
            item["label"]
            for item in NAV_ITEMS
            if any(
                pagename == prefix or pagename.startswith(f"{prefix}/")
                for prefix in item["match_prefixes"]
            )
        ]
        assert matches == [expected_label]


def test_navigation_targets_exist_and_do_not_duplicate_pages() -> None:
    sources = [_source_for_docname(item["docname"]) for item in NAV_ITEMS]
    assert len(set(sources)) == len(sources)


def test_docs_root_toctree_matches_section_map_without_overview_loop() -> None:
    entries = _root_toctree_entries((DOCS / "index.md").read_text(encoding="utf-8"))
    assert entries == [item["docname"] for item in NAV_ITEMS if item["docname"] != "index"]


def test_all_shell_templates_share_the_navigation_context() -> None:
    # Docs templates resolve the current section from the shared prefix map.
    for path in (
        DOCS / "_templates" / "components" / "navbar-nav.html",
        DOCS / "_templates" / "sbt-sidebar-nav.html",
    ):
        text = path.read_text(encoding="utf-8")
        assert "{% for item in thetaverse_nav %}" in text, path
        assert "match_prefixes" in text, path
        assert "aria-current" in text, path
        assert "{% if is_current %}" in text, path
    # Advanced templates keep the same labels/order but bind current to Tutorials,
    # so advanced pagenames never collide with the docs Overview prefix.
    for path in (
        TUTORIALS / "_templates" / "components" / "navbar-nav.html",
        TUTORIALS / "_templates" / "sbt-sidebar-nav.html",
    ):
        text = path.read_text(encoding="utf-8")
        assert "{% for item in thetaverse_nav %}" in text, path
        assert "is_current = item.docname == 'tutorials/index'" in text, path
        assert "aria-current" in text, path
    for path in (DOCS / "conf.py", TUTORIALS / "conf.py"):
        text = path.read_text(encoding="utf-8")
        assert "from _navigation import NAV_ITEMS" in text, path
        assert '"thetaverse_nav": NAV_ITEMS' in text, path


def test_tutorials_site_keeps_the_section_names() -> None:
    template = (TUTORIALS / "_templates" / "components" / "navbar-nav.html").read_text(
        encoding="utf-8"
    )
    sidebar = (TUTORIALS / "_templates" / "sbt-sidebar-nav.html").read_text(encoding="utf-8")
    assert "Start" not in template
    assert "How-to</a>" not in template
    assert "Help" not in template
    assert "Advanced" not in template
    # Inside the advanced collection the Tutorials item is the collection landing,
    # so the highlighted link points at the current index instead of jumping away.
    for path_text in (template, sidebar):
        assert "{% if item.docname == 'tutorials/index' %}" in path_text
        assert "pathto('index')" in path_text
        assert "docs/{{ item.docname }}.html" in path_text


HOMEPAGE_TRACKS: tuple = _load_module(
    "thetaverse_site_tracks", DOCS / "_navigation.py"
).HOMEPAGE_TRACKS
TRACK_LABELS = tuple(track["label"] for track in HOMEPAGE_TRACKS)
CASE_FIXTURE = REPO / "tutorials" / "data" / "public-mag-cazyme"


def test_homepage_tracks_are_research_first_and_resolve_to_real_pages() -> None:
    assert TRACK_LABELS[0] == "MAG report to bundle"
    assert "Archived public MAG case" in TRACK_LABELS
    assert len(HOMEPAGE_TRACKS) <= 7
    assert len({track["docname"] for track in HOMEPAGE_TRACKS}) == len(HOMEPAGE_TRACKS)
    for track in HOMEPAGE_TRACKS:
        _source_for_docname(track["docname"])
        assert track["description"]


def test_landing_uses_generated_navigation_from_one_source() -> None:
    build = _load_module("thetaverse_website_build", WEBSITE / "build.py")
    source = (WEBSITE / "src" / "index.html").read_text(encoding="utf-8")
    assert "{{NAV_ITEMS}}" in source
    assert "{{NAV_ROWS}}" in source
    assert "Project development" not in source
    assert "Tutorials by workflow" not in source
    assert "Site sections" not in source

    rendered = build.render_navigation(source)
    sidebar = re.findall(r"<nav class=\"sidebar-nav\"[^>]*>(.*?)</nav>", rendered, re.S)[0]
    anchors = re.findall(r"<a href=\"([^\"]+)\"[^>]*>([^<]+)</a>", sidebar)
    rows = re.findall(r"<td><a href=\"([^\"]+)\">([^<]+)</a></td><td>([^<]+)</td>", rendered)
    assert [label for _, label in anchors] == list(EXPECTED_LABELS)
    assert [target for target, _ in anchors] == [
        "./",
        "docs/get_started/index.html",
        "docs/tutorials/index.html",
        "docs/usage/index.html",
        "docs/api/index.html",
        "docs/developer/index.html",
    ]
    assert [label for _, label, _ in rows] == list(TRACK_LABELS)
    for _, _, description in rows:
        assert description.strip()
    assert "{{NAV_ITEMS}}" not in rendered
    assert "{{NAV_ROWS}}" not in rendered
    # a single browse table, no second table, no invented section headings
    assert rendered.count("<table>") == 1
    assert rendered.count("framework-figure") == 1
    assert rendered.count("<h2") == 0
    # MAG-first is back on the first screen: two entries at most, lead action present
    actions = re.findall(r'<nav class="overview-actions"[^>]*>(.*?)</nav>', rendered, re.S)
    assert len(actions) == 1
    action_links = re.findall(r'<a[^>]*href="([^"]+)"[^>]*>([^<]+)</a>', actions[0])
    assert 1 <= len(action_links) <= 2
    assert any("Start the MAG tutorial" in text for _, text in action_links)


def test_landing_case_numbers_are_verified_not_hardcoded() -> None:
    build = _load_module("thetaverse_website_build", WEBSITE / "build.py")
    source = (WEBSITE / "src" / "index.html").read_text(encoding="utf-8")
    rendered = build.render_navigation(source)
    record = json.loads((CASE_FIXTURE / "source.json").read_text(encoding="utf-8"))
    counts = record["archived_counts"]
    case_row = re.search(
        r"<td><a href=\"[^\"]*05-public-mag-case\.html\">Archived public MAG case</a>"
        r"</td><td>([^<]+)</td>",
        rendered,
    )
    assert case_row, "the archived-case track must carry a numeric summary row"
    summary = case_row.group(1)
    assert str(counts["passing_domains"]) in summary
    assert str(counts["cazyme_genes"]) in summary
    assert str(counts["cazyme_families"]) in summary
    assert record["assembly_accession"] in summary
    assert record["study_doi"] in summary
    # The same numbers come straight from archived_case_summary. The landing
    # writes the cell through html.escape, so the comparison is against the
    # escaped form; this keeps the lock correct even if a DOI or accession ever
    # grows an HTML-significant character instead of silently matching by luck.
    assert summary == escape(build.archived_case_summary(CASE_FIXTURE))


def test_advanced_tutorial_toctree_is_capped_at_two_levels() -> None:
    text = (TUTORIALS / "index.md").read_text(encoding="utf-8")
    assert re.search(r"```{toctree}\n:maxdepth: 2\n:hidden:", text)


@pytest.fixture(name="evidence_dir")
def _evidence_dir(tmp_path: Path) -> Path:
    out = tmp_path / "evidence"
    out.mkdir()
    return out


def test_delivery_verification_script_reads_repo_without_side_effects(
    evidence_dir: Path,
) -> None:
    # Exercises the pure readers of the delivery script; the isolated Sphinx runs
    # live in tempdirs by design and are not launched here.
    script = _load_module(
        "build_delivery_verification",
        DOCS / "_scripts" / "build_delivery_verification.py",
    )
    case = script.archived_case(evidence_dir)
    assert case["fixture_sha256_verified"] is True
    assert case["mag_status"] == "not_assessed"
    assert case["data_license_status"] == "unresolved"
    assert case["redistribution_status"] == "not_cleared"
    locked = script.locked_hashes(evidence_dir)
    assert locked["all_match"] is True
    notebooks = script.notebook_inventory(evidence_dir)
    assert notebooks["total"] == 57
    assert notebooks["problem_notebooks"] == []
    # the script writes only into the caller's evidence directory
    assert (evidence_dir / "archived-case.json").is_file()
    # and never drops evidence artefacts back into the repository
    assert not list((DOCS / "_scripts").glob("*.json"))


def test_built_site_navigation_stays_within_budget() -> None:
    root = WEBSITE / "dist"
    if not (root / "index.html").is_file():
        pytest.skip("build website/dist before running the built-site navigation gate")
    audit = _load_module("audit_site_navigation", DOCS / "_scripts" / "audit_site_navigation.py")
    result = audit.audit(root, list(EXPECTED_LABELS))
    assert result["orphaned_pages"] == []
    assert result["max_sidebar_links"] <= 6
    assert result["max_top_level_links"] == 6
    assert result["issues"] == []
    assert list(result["navigation_sequences"]) == [" > ".join(EXPECTED_LABELS)]


# These read the rendered markup, not the template text, so a future theme bump
# or a re-added prefix loop that produces a double highlight fails here too.
_PRIMARY_NAV = re.compile(r'<nav aria-label="Primary navigation">(.*?)</nav>', re.S)
_SIDEBAR_NAV = re.compile(r'<nav class="bd-links[^"]*"[^>]*>(.*?)</nav>', re.S)
_CURRENT_ITEM = re.compile(
    r'<a\b[^>]*href="([^"]+)"[^>]*aria-current="page"[^>]*>\s*([^<]+?)\s*</a>'
)


def _current_items(page: Path, nav_pattern: re.Pattern) -> list[list[tuple[str, str]]]:
    """One list of (href, label) per matching nav block, including a mobile drawer copy."""
    text = page.read_text(encoding="utf-8")
    return [
        [(href, label) for href, label in _CURRENT_ITEM.findall(block)]
        for block in nav_pattern.findall(text)
    ]


def test_built_site_advanced_highlight_is_unique_and_well_targeted() -> None:
    root = WEBSITE / "dist"
    if not (root / "index.html").is_file():
        pytest.skip("build website/dist before running the built-site navigation gate")
    for rel in (
        "tutorials/index.html",
        "tutorials/ThetaData/index.html",
        "tutorials/Metagenome-Workflows/CAZymes/index.html",
    ):
        for nav_pattern in (_PRIMARY_NAV, _SIDEBAR_NAV):
            sections = _current_items(root / rel, nav_pattern)
            assert sections, f"no navigation block found in {rel}"
            for items in sections:
                assert len(items) == 1, (rel, items)
                href, label = items[0]
                assert label == "Tutorials", (rel, label)
                # Self-point on the collection landing, point up to index.html deeper.
                assert href == "#" or href.endswith("index.html"), (rel, href)


def test_built_site_docs_highlight_is_unique_and_well_targeted() -> None:
    root = WEBSITE / "dist"
    if not (root / "index.html").is_file():
        pytest.skip("build website/dist before running the built-site navigation gate")
    cases = {
        "docs/index.html": "Overview",
        "docs/install.html": "Getting started",
        "docs/tutorials/mag/00-start-here.html": "Tutorials",
        "docs/usage/objects.html": "How-to guides",
        "docs/api/diversity.html": "API reference",
        "docs/developer/index.html": "Development",
    }
    for rel, expected in cases.items():
        for nav_pattern in (_PRIMARY_NAV, _SIDEBAR_NAV):
            sections = _current_items(root / rel, nav_pattern)
            assert sections, f"no navigation block found in {rel}"
            for items in sections:
                assert len(items) == 1, (rel, items)
                assert items[0][1] == expected, (rel, items[0][1])


# The sidebar shows six sections only, so a section landing is the one index of
# its own pages. A child that only the hidden toctree reaches can be found by
# nothing but previous/next paging.
SECTION_LANDINGS = (
    "get_started/index.md",
    "tutorials/index.md",
    "usage/index.md",
    "api/index.md",
    "developer/index.md",
)
_TOCTREE_BLOCK = re.compile(r"^```\{toctree\}[ \t]*\n.*?^```", re.S | re.M)


def _toctree_blocks(text: str) -> list[tuple[list[str], bool]]:
    """Every toctree directive of a page as (entries, hidden)."""
    blocks: list[tuple[list[str], bool]] = []
    for match in _TOCTREE_BLOCK.finditer(text):
        entries: list[str] = []
        hidden = False
        for line in match.group(0).splitlines()[1:]:
            stripped = line.strip()
            if stripped.startswith(":"):
                hidden = hidden or stripped == ":hidden:"
            elif stripped and stripped != "```":
                entries.append(stripped)
        blocks.append((entries, hidden))
    return blocks


def _target(entry: str) -> str:
    if entry.endswith(">") and "<" in entry:
        return entry[entry.rindex("<") + 1:-1].strip()
    return entry


def _hidden_children(docname: str) -> list[str]:
    text = (DOCS / docname).read_text(encoding="utf-8")
    return [_target(entry) for entries, hidden in _toctree_blocks(text) if hidden for entry in entries]


def test_section_landings_link_every_hidden_toctree_child() -> None:
    for docname in SECTION_LANDINGS:
        text = (DOCS / docname).read_text(encoding="utf-8")
        children = _hidden_children(docname)
        assert children, docname
        body = _TOCTREE_BLOCK.sub("", text)
        missing = [
            child
            for child in children
            if not any(token in body for token in (f"`{child}`", f"({child})", f"({child}.md)", f"<{child}>"))
        ]
        assert not missing, f"{docname} hides these pages from its own body: {missing}"


def test_built_section_landings_link_every_child() -> None:
    root = WEBSITE / "dist" / "docs"
    if not (root / "index.html").is_file():
        pytest.skip("build website/dist before running the built-site landing gate")
    for docname in SECTION_LANDINGS:
        page = (root / docname).with_suffix(".html").read_text(encoding="utf-8")
        # Only the on-screen article counts: the sidebar, the print-only table of
        # contents and the footer all carry links that a reader cannot use here.
        start = page.find('class="bd-article"')
        assert start > 0, f"no article marker in built {docname}"
        end = page.find("prev-next-footer", start)
        if end < 0:  # tolerate a theme rename without widening what the gate proves
            end = page.find("<footer", start)
        assert end > start, f"no article end marker in built {docname}"
        article = page[start:end]
        missing = [
            child
            for child in _hidden_children(docname)
            if f'href="{posixpath.normpath(child + ".html")}"' not in article
        ]
        assert not missing, f"built {docname} does not link {missing}"


def _slug(title: str) -> str:
    return re.sub(r"[^a-z0-9]+", "-", title.lower()).strip("-")


def test_hero_pages_keep_one_visible_title() -> None:
    # A hero page carries two H1 elements: the document title that navigation
    # and search use, and the statement in the hero. Exactly one is visible, and
    # the hidden one is picked by the title's section id, so a renamed title
    # would silently show both.
    css = (DOCS / "_static" / "custom.css").read_text(encoding="utf-8")
    hidden_ids = set(re.findall(r"section#([a-z0-9-]+) > h1", css))
    hero_pages = []
    for path in sorted(DOCS.rglob("*.md")):
        text = path.read_text(encoding="utf-8")
        if "tv-page-hero" in text or 'class="tv-hero"' in text:
            hero_pages.append((path, text))
    assert len(hero_pages) >= 6
    for path, text in hero_pages:
        title = re.search(r"^# (.+)$", text, re.M).group(1).strip()
        assert _slug(title) in hidden_ids, path
        hero = re.search(r'<(div|section) class="tv-(?:page-)?hero"[^>]*>(.*?)</\1>', text, re.S)
        assert hero, path
        assert hero.group(2).count("<h1") == 1, path


def test_api_index_lists_each_module_once_in_role_groups() -> None:
    text = (DOCS / "api" / "index.md").read_text(encoding="utf-8")
    assert "| Group | Module | Role |" not in text
    modules = [
        re.search(r"`([^`]+)`", row).group(1)
        for row in re.findall(r"^\| (\{doc\}`[^`]+`) \| .+ \|$", text, re.M)
    ]
    assert modules
    listed = [_target(entry) for entries, _ in _toctree_blocks(text) for entry in entries]
    assert sorted(modules) == sorted(listed)
    assert len(set(modules)) == len(modules)
    assert re.findall(r"^## (.+)$", text, re.M)[:4] == [
        "Data and core",
        "Analysis",
        "Figures and execution",
        "Focused aliases and extensions",
    ]


def test_development_landing_groups_its_records_in_cards() -> None:
    css = (DOCS / "_static" / "custom.css").read_text(encoding="utf-8")
    assert ".tv-grid--two {" in css
    assert ".tv-card ul:last-child {" in css
    text = (DOCS / "developer" / "index.md").read_text(encoding="utf-8")
    assert '<div class="tv-grid tv-grid--two">' in text
    assert text.count('<div class="tv-card">') == 5
    # A Markdown heading inside a raw card becomes a Sphinx section, and the
    # card markup then interleaves with the section markup. Titles stay raw.
    assert not re.search(r'<div class="tv-card">\n\n#{1,6} ', text)
