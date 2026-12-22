"""Tests for the documentation site.

Documentation rots silently: a renamed function leaves a tutorial that still
reads plausibly and no longer works. These tests make the docs fail loudly
instead.

Seven properties are pinned:

1. the Sphinx plumbing is wired up: ``.readthedocs.yaml`` builds
   ``docs/conf.py`` and installs the package with the docs extra, pyproject
   declares that extra, and the build's artefact directories are git-ignored;
2. every public name in a namespace's ``__all__`` appears on its API page, and
   every module page opens onto generated pages for its functions and classes,
   so a newly exported function cannot be silently undocumented;
3. every Markdown page that holds Python is published as the executed notebook
   beside it, the notebook's cells equal the Markdown, every code cell carries
   output and no cell holds an error;
4. committed notebooks are valid, executed and free of template or causal
   wording; the MAG notebooks are also re-executed and compared in CI;
5. the navigation tree reaches every published page exactly once, with the
   repository-root tutorial collection staged into the documentation tree;
6. the website build stages that collection, renders committed outputs in one
   strict Sphinx run and never executes a notebook;
7. the strict documentation build succeeds, so no warning ships.
"""

from __future__ import annotations

import ast
import hashlib
import importlib
import importlib.util
import inspect
import json
import os
import posixpath
import re
import runpy
import shutil
import subprocess
import sys
import tempfile
from html.parser import HTMLParser
from pathlib import Path
from typing import ClassVar

import pytest
import yaml

REPO = Path(__file__).resolve().parents[1]
DOCS = REPO / "docs"
CONF_PY = DOCS / "conf.py"
#: The repository-root tutorial collection and where the website build stages it.
COLLECTION = REPO / "tutorials" / "docs"
STAGED_ROOT = Path("tutorials") / "advanced"
BUILD_SCRIPT = REPO / "website" / "build.py"
NOTEBOOK_PAGES = DOCS / "_scripts" / "notebook_pages.py"


class _HTMLNode:
    def __init__(self, tag: str, attrs: dict[str, str], parent: _HTMLNode | None = None):
        self.tag = tag
        self.attrs = attrs
        self.parent = parent
        self.children: list[_HTMLNode | str] = []


class _HTMLTreeParser(HTMLParser):
    _VOID_TAGS: ClassVar[set[str]] = {
        "area",
        "base",
        "br",
        "col",
        "embed",
        "hr",
        "img",
        "input",
        "link",
        "meta",
        "param",
        "source",
        "track",
        "wbr",
    }

    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.root = _HTMLNode("document", {})
        self._stack = [self.root]

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        node = _HTMLNode(tag, {key: value or "" for key, value in attrs}, self._stack[-1])
        self._stack[-1].children.append(node)
        if tag not in self._VOID_TAGS:
            self._stack.append(node)

    def handle_startendtag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        self.handle_starttag(tag, attrs)
        if tag not in self._VOID_TAGS:
            self.handle_endtag(tag)

    def handle_endtag(self, tag: str) -> None:
        for index in range(len(self._stack) - 1, 0, -1):
            if self._stack[index].tag == tag:
                del self._stack[index:]
                return

    def handle_data(self, data: str) -> None:
        self._stack[-1].children.append(data)


def _iter_html_nodes(node: _HTMLNode):
    yield node
    for child in node.children:
        if isinstance(child, _HTMLNode):
            yield from _iter_html_nodes(child)


def _html_has_class(node: _HTMLNode, class_name: str) -> bool:
    return class_name in node.attrs.get("class", "").split()


def _html_text(node: _HTMLNode) -> str:
    parts: list[str] = []
    for child in node.children:
        if isinstance(child, str):
            parts.append(child)
        else:
            parts.append(_html_text(child))
    return "".join(parts)


#: Namespaces that get an API page, and the module they document.
API_NAMESPACES = (
    "external",
    "workflows",
    "capabilities",
    "io",
    "pp",
    "pl",
    "taxonomy",
    "arg",
    "plasmid",
    "strain",
    "enzyme",
    "catalogue",
    "mag",
    "phylogeny",
    "network",
    "longitudinal",
    "ml",
    "integrate",
    "diversity",
    "ordination",
    "differential",
    "core",
    "datasets",
    "data",
)

#: Prose outside the documentation tree whose Python block must keep running.
EXECUTABLE_PAGES = ("../README.md",)


def _python_blocks(page: Path) -> list[str]:
    """Return the executable Python blocks of a Markdown page, in order."""
    lines = page.read_text(encoding="utf-8").splitlines()
    blocks: list[str] = []
    index = 0
    while index < len(lines):
        line = lines[index].strip()
        if line.startswith("```python"):
            body: list[str] = []
            index += 1
            while index < len(lines) and not lines[index].strip().startswith("```"):
                body.append(lines[index])
                index += 1
            blocks.append("\n".join(body))
        index += 1
    return blocks


#: An autosummary entry line, e.g. ``   thetaverse.io.read_abundance_table``.
#: Deeper dotted names (``thetaverse.pl.downstream.plot_ordination``) document
#: members of a listed submodule and are deliberately not matched.
_API_ENTRY = re.compile(r"^\s+thetaverse\.(\w+)\.(\w+)$", re.MULTILINE)

_EXTERNAL_TARGET = re.compile(r"[a-z][a-z0-9+.-]*://", re.IGNORECASE)

# --------------------------------------------------------------------------
# Page helpers
# --------------------------------------------------------------------------


def _page_text(path: Path) -> str:
    """Prose of one page: the Markdown file or the markdown cells of a notebook."""
    if path.suffix == ".md":
        return path.read_text(encoding="utf-8")
    notebook = json.loads(path.read_text(encoding="utf-8"))
    return "\n\n".join(
        "".join(cell.get("source", []))
        for cell in notebook.get("cells", [])
        if cell.get("cell_type") == "markdown"
    )


def _page_source(path: Path) -> str:
    """Every cell of a notebook, code cells included."""
    notebook = json.loads(path.read_text(encoding="utf-8"))
    return "\n\n".join("".join(cell.get("source", [])) for cell in notebook.get("cells", []))


def _stylesheet_classes(text: str) -> set[str]:
    """ThetaVerse style classes that a stylesheet selects."""
    return set(re.findall(r"\.(tv-[a-z0-9_-]+)", text))


def _style_classes(text: str) -> set[str]:
    """ThetaVerse style classes that a page, a notebook or a template uses."""
    return set(re.findall(r"tv-[a-z0-9]+(?:-[a-z0-9]+)*(?:__[a-z0-9]+)?(?:--[a-z0-9]+)?", text))


def _classes_used_by_pages() -> set[str]:
    """ThetaVerse style classes used by a page, a notebook or a template."""
    used: set[str] = set()
    for path in DOCS.rglob("*"):
        if path.suffix not in {".md", ".ipynb", ".html"}:
            continue
        if any(
            part in {"_build", "jupyter_execute", "_runs", "adr", "data"} for part in path.parts
        ):
            continue
        used |= _style_classes(path.read_text(encoding="utf-8", errors="replace"))
    return used


def _published_pages(root: Path, skip_prefixes: tuple[str, ...]) -> dict[str, Path]:
    """Document name -> source file for every page of the build under ``root``.

    Working folders, generated pages and the Markdown companions of executed
    pages are not pages of the build.
    """
    pages: dict[str, Path] = {}
    for path in sorted(root.rglob("*")):
        if path.suffix not in {".md", ".ipynb"}:
            continue
        relative = path.relative_to(root)
        if any(
            part.startswith("_") or part in {"data", "output", "reference"}
            for part in relative.parts
        ):
            continue
        if relative.as_posix().startswith(skip_prefixes):
            continue
        if path.suffix == ".md" and path.with_suffix(".ipynb").is_file():
            continue
        pages[relative.with_suffix("").as_posix()] = path
    return pages


def _toctree_blocks(text: str, staged: bool = False) -> list[list[str]]:
    """Entries of the toctrees of one page, in page order, staged blocks on request."""
    blocks: list[list[str]] = []
    entries: list[str] | None = None
    closing = ""
    for line in text.splitlines():
        stripped = line.strip()
        if entries is None:
            if stripped == "```{toctree}":
                entries, closing = [], "```"
            elif staged and stripped == "<!-- thetaverse:staged":
                entries, closing = [], "-->"
            continue
        if stripped == closing:
            blocks.append(entries)
            entries = None
        elif stripped and not stripped.startswith(":"):
            entries.append(stripped)
    return blocks


def _entry_target(entry: str) -> str:
    if entry.endswith(">") and "<" in entry:
        return entry[entry.rindex("<") + 1 : -1].strip()
    return entry.strip()


def _assert_navigation_tree(pages: dict[str, Path], staged: bool = False) -> None:
    """Every page is reached once from the home page; sub-index pages hold level four."""
    depth = {"index": 0}
    listed_by: dict[str, str] = {}
    queue = ["index"]
    while queue:
        current = queue.pop(0)
        for entries in _toctree_blocks(_page_text(pages[current]), staged):
            for entry in entries:
                target = _entry_target(entry)
                if _EXTERNAL_TARGET.match(target):
                    continue
                docname = posixpath.normpath(posixpath.join(posixpath.dirname(current), target))
                assert docname in pages, (
                    f"{current} lists {docname}, which is not a page of this build"
                )
                assert docname not in depth, f"{docname} is listed in more than one toctree"
                depth[docname] = depth[current] + 1
                listed_by[docname] = current
                queue.append(docname)
    missing = sorted(set(pages) - depth.keys() - {"404"})
    assert not missing, f"pages missing from the navigation tree: {missing}"
    deepest = max(depth, key=depth.get)
    assert max(depth.values()) <= 4, (
        f"{deepest} sits at level {max(depth.values())}; the sidebar shows three levels "
        "and one further level under a sub-index page"
    )
    below_sidebar = [name for name, level in depth.items() if level == 4]
    stray = [name for name in below_sidebar if posixpath.basename(listed_by[name]) != "index"]
    assert not stray, f"level-four pages must hang under a sub-index page: {stray}"


def _notebook_pages_module() -> dict:
    return runpy.run_path(str(NOTEBOOK_PAGES))


def _sphinx_calls(tree: ast.AST) -> list[list[str]]:
    """Constant arguments of every ``subprocess.run([...])`` call that runs Sphinx."""
    calls: list[list[str]] = []
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call) or not isinstance(node.func, ast.Attribute):
            continue
        if node.func.attr != "run" or not node.args or not isinstance(node.args[0], ast.List):
            continue
        values = [item.value for item in node.args[0].elts if isinstance(item, ast.Constant)]
        if "sphinx" in values:
            calls.append(values)
    return calls


# --------------------------------------------------------------------------
# Sphinx / Read the Docs plumbing
# --------------------------------------------------------------------------


def test_readthedocs_config_is_valid_and_installs_the_package() -> None:
    """.readthedocs.yaml is valid and installs ThetaVerse plus the docs extra.

    autodoc imports the package to read its docstrings, so a config that
    installs only the documentation dependencies produces a site with an empty
    API reference — and does so without failing the build.
    """
    config_path = REPO / ".readthedocs.yaml"
    assert config_path.is_file(), ".readthedocs.yaml is missing"

    config = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    assert config["version"] == 2
    assert config["sphinx"]["configuration"] == "docs/conf.py"
    assert config["sphinx"]["fail_on_warning"] is True

    installs = config["python"]["install"]
    requirements = [entry["requirements"] for entry in installs if "requirements" in entry]
    assert len(requirements) == 1
    requirements_path = REPO / requirements[0]
    lines = requirements_path.read_text(encoding="utf-8").splitlines()
    constraints = [line.split(maxsplit=1)[1] for line in lines if line.startswith("-c ")]
    assert len(constraints) == 1
    assert (requirements_path.parent / constraints[0]).resolve() == (
        REPO / "constraints/python312-stable.txt"
    )
    assert ".[full,docs]" in lines


def test_readthedocs_skips_external_inventories(monkeypatch: pytest.MonkeyPatch) -> None:
    """A third-party inventory outage must not break the strict hosted build."""
    pytest.importorskip("sphinx", reason="the docs extra is not installed")
    monkeypatch.delenv("THETAVERSE_DOCS_OFFLINE", raising=False)
    monkeypatch.delenv("READTHEDOCS", raising=False)
    assert "scipy" in runpy.run_path(str(CONF_PY))["intersphinx_mapping"]

    monkeypatch.setenv("READTHEDOCS", "True")
    assert runpy.run_path(str(CONF_PY))["intersphinx_mapping"] == {}


def test_docs_extra_is_declared_in_pyproject() -> None:
    """pyproject declares a docs extra covering the Sphinx toolchain."""
    text = (REPO / "pyproject.toml").read_text(encoding="utf-8")
    assert "\ndocs = [" in text, "pyproject.toml has no [docs] extra"
    docs_block = text.split("\ndocs = [", 1)[1].split("]", 1)[0]
    for package in ("sphinx", "myst-nb", "sphinx-book-theme", "nbmake"):
        assert package in docs_block, f"the docs extra does not require {package}"


def test_conf_py_exists_and_loads() -> None:
    """docs/conf.py exists and executes as plain Python.

    conf.py runs at every docs build; a syntax or import error in it would
    otherwise surface only on Read the Docs.
    """
    assert CONF_PY.is_file(), "docs/conf.py is missing"
    pytest.importorskip("sphinx", reason="the docs extra is not installed")
    namespace = runpy.run_path(str(CONF_PY))
    assert namespace["master_doc"] == "index"
    assert namespace["nb_execution_mode"] == "off"


def test_working_documents_are_excluded_from_the_build() -> None:
    """Internal working documents stay in the repo and off the published site.

    The ADR tree is kept for traceability; conf.py must keep excluding it so
    the decisions do not ship as orphan pages.
    """
    pytest.importorskip("sphinx", reason="the docs extra is not installed")
    namespace = runpy.run_path(str(CONF_PY))
    excluded = namespace["exclude_patterns"]
    assert "adr" in excluded or "adr/**" in excluded
    assert "tutorials/data" in excluded


def test_site_shell_templates_exist_and_are_labelled() -> None:
    """Navigation lives in the primary sidebar and the footer stays accessible.

    The header carries no navigation templates and no search button, because
    the search field is the second sidebar item. Sphinx renders the lockup from
    ``html_logo`` as the first sidebar item, the home row stays in the tree and
    the sidebar shows three levels of the tree.
    """
    templates = DOCS / "_templates"
    stale = sorted(path.name for path in (templates / "components").glob("navbar-*.html"))
    assert not stale, f"header navigation templates are no longer rendered: {stale}"
    pytest.importorskip("sphinx", reason="the docs extra is not installed")
    namespace = runpy.run_path(str(CONF_PY))
    assert namespace["html_logo"] == "_static/thetaverse-reference-lockup.png"
    assert (DOCS / namespace["html_logo"]).is_file()
    theme_options = namespace["html_theme_options"]
    for slot in ("navbar_start", "navbar_center", "navbar_end"):
        assert slot not in theme_options
    assert theme_options["navbar_persistent"] == []
    assert theme_options["home_page_in_toc"] is True
    assert theme_options["show_navbar_depth"] == 1
    assert theme_options["max_navbar_depth"] == 3
    footer = templates / "sections" / "footer.html"
    assert footer.is_file(), "custom footer template is missing"
    footer_text = footer.read_text(encoding="utf-8")
    assert footer_text.startswith('<div class="tv-footer">')
    assert "<footer" not in footer_text
    for heading in ("Learn", "Reference", "Project", "Community"):
        assert re.search(rf"<h2[^>]*>{heading}</h2>", footer_text)
    css = (DOCS / "_static" / "custom.css").read_text(encoding="utf-8")
    assert 'html[data-theme="light"]' in css
    assert 'html[data-theme="dark"]' in css
    assert (
        "--pst-color-accent: var(--pst-color-primary)" in css
        or "--pst-color-accent: var(--tv-accent)" in css
    )
    assert "--tv-code-string" in css
    assert ".highlight .s" in css
    assert 'html[data-theme="dark"] .navbar-brand img' in css
    assert "--pst-color-surface: var(--tv-raised)" in css
    assert "filter: none" in css
    assert ".search-button__kbd-shortcut .kbd-shortcut__modifier" in css
    assert "background: var(--tv-raised)" in css
    # The theme paints card bodies and inverse chips with this token, so it must
    # stay a surface colour in both themes; the text colour gives cards dark
    # bodies under dark headings.
    assert css.count("--pst-color-on-background: var(--tv-raised)") == 2
    assert "--pst-color-on-background: var(--tv-main)" not in css
    # The title bar of an admonition spans its box, not the reading measure of a
    # paragraph.
    assert ".bd-article .admonition-title" in css
    # The brand is shown in the sidebar and stays in view while the tree scrolls.
    assert ".sidebar-primary-items__start > .sidebar-primary-item:first-child" not in css
    assert ".bd-sidebar-primary .navbar-brand" in css
    assert ".sidebar-primary-item:has(> .navbar-brand)" in css
    # With no search button in the header, the sidebar field must stay visible
    # at every width, including the narrow-screen drawer.
    assert ".bd-sidebar-primary .search-button-field," in css
    assert not (REPO / "tutorials" / "website" / "src").exists()


def test_editorial_layout_contracts() -> None:
    """The stylesheet styles the theme layout, the footer and nothing retired.

    The pages of the site use the navigation, cards, admonitions and notebook
    output of the theme itself. Style rules for page components that no longer
    exist would be dead weight, so every ThetaVerse class of the stylesheet must
    be used by a page, a notebook or a template.
    """
    css = (DOCS / "_static" / "custom.css").read_text(encoding="utf-8")
    assert ".skip-link:focus-within" in css
    assert ".cell_output .output.text_html" in css
    assert ".toctree-wrapper.compound:not(:has(*))" in css
    assert ".bd-footer-content" in css
    assert "min-width: 36rem" in css
    assert ".bd-content .table-wrapper th" in css
    assert "letter-spacing: normal" in css
    assert "--tv-fs-lg: 1.125rem" in css
    assert ".bd-content table p" in css
    assert "html body .bd-main .bd-content .bd-article-container" in css
    assert "--tv-muted: #54494c" in css
    assert ".bd-sidebar-primary .bd-links li > a" in css
    # The opening heading of a page belongs to its title, not to a new section.
    assert ".bd-article h1 + section > h2" in css
    assert "font-weight: 650" not in css
    assert "font-weight: 680" not in css
    assert "font-weight: 750" not in css
    assert ".bd-links li.tv-context" not in css
    unused = sorted(_stylesheet_classes(css) - _classes_used_by_pages())
    assert not unused, f"custom.css styles classes that no page uses: {unused}"
    # Every page shows its title; no page title is hidden by a style rule.
    assert not re.search(r"section#[\w-]+ > h1\s*\{[^}]*display:\s*none", css, re.S)
    tutorial_css = (REPO / "tutorials" / "docs" / "_static" / "custom.css").read_text(
        encoding="utf-8"
    )
    assert "html body .bd-main .bd-content .bd-article-container" in tutorial_css
    assert '@import url("shared.css")' in tutorial_css
    tutorial_conf = (REPO / "tutorials" / "docs" / "conf.py").read_text(encoding="utf-8")
    assert '("custom.css", "shared.css")' in tutorial_conf
    home = (DOCS / "index.md").read_text(encoding="utf-8")
    assert home.startswith("# ThetaVerse Documentation\n")
    # The cards are colon-fenced inside a backtick-fenced grid: equal fences
    # next to each other let the parser read the later cards as plain text.
    assert home.count(":::{grid-item-card}") == 6
    assert "```{grid-item-card}" not in home and "```{card-header}" not in home
    assert "```{figure} _static/thetaverse-framework.png" in home
    for relative in (
        "tutorials/getting-started/index.md",
        "tutorials/data-objects/index.md",
        "tutorials/community-statistics/index.md",
        "tutorials/annotation-genomes/index.md",
        "tutorials/models-extensions/index.md",
        "tutorials/visualization/index.md",
        "tutorials/published-cohorts/index.md",
    ):
        text = (DOCS / relative).read_text(encoding="utf-8")
        assert text.count("\n") < 40, (
            f"{relative} is a category page: a title, a sentence, one list"
        )
        assert "```{toctree}" in text, f"{relative} lists no tutorials"


def test_framework_figure_is_the_repository_figure() -> None:
    """The home page shows the framework figure of the repository unmodified."""
    figure = DOCS / "_static" / "thetaverse-framework.png"
    source = REPO / "fig" / "thetaverse-framework.png"
    assert figure.is_file() and source.is_file()
    assert (
        hashlib.sha256(figure.read_bytes()).digest() == hashlib.sha256(source.read_bytes()).digest()
    )
    caption = " ".join((DOCS / "index.md").read_text(encoding="utf-8").split())
    assert "not experimental results or performance claims" in caption


def test_required_framework_image_is_unchanged() -> None:
    """The figure required for the project keeps its delivered bytes, unmodified."""
    expected = "c792c8afe227110e4e344b3ab5381092cc145b3aff1c4d06fbf78fd3eb0be269"
    for relative in (
        "fig/thetaverse-framework.png",
        "docs/_static/thetaverse-framework.png",
    ):
        assert hashlib.sha256((REPO / relative).read_bytes()).hexdigest() == expected


def test_article_typography_follows_the_reading_scale() -> None:
    """Body text sits on the base size while headings carry a clear step.

    The pages are read, not skimmed for size: the body holds the base size with
    normal tracking, each heading level steps down a clear ratio, section rhythm
    comes from spacing rather than a rule cut into the body, and code and the
    child-page lists stay one notch below the prose so they read as supporting.
    """
    css = (DOCS / "_static" / "custom.css").read_text(encoding="utf-8")
    # The base text is the reading size, without raised tracking.
    assert "font-size: var(--tv-fs-base);\n  letter-spacing: normal;" in css
    assert (
        ".bd-article p,\n.bd-article li {\n  max-width: var(--tv-reading);\n"
        "  font-size: var(--tv-fs-base);\n}"
    ) in css
    # One clear step down the heading scale.
    assert "font-size: 2.5rem;" in css
    assert "font-size: 2rem;" in css
    assert "font-size: 1.75rem;" in css
    assert "font-size: 1.5rem;" in css
    assert "--tv-tracking: -0.02em" in css
    # The oversized clamp title and the rule line above every section are gone.
    assert "clamp(2.25rem, 3.8vw, 3rem)" not in css
    assert "clamp(1.7rem, 2.8vw, 2.1rem)" not in css
    assert "border-top: 1px solid var(--tv-line);\n  font-size: clamp" not in css
    # Code and the child-page lists read as supporting material.
    assert "font-size: 0.875em;" in css
    assert "font-size: 0.875rem;" in css
    assert "font-size: 1.05rem;" in css
    # The reading measure and the notebook code-cell polish.
    assert "--tv-reading: 85ch" in css
    assert "--mystnb-source-margin-color: var(--tv-accent);" in css
    assert ".bd-article .cell_input {" in css
    assert "border-left-color: var(--tv-accent);" in css
    assert (
        "article.bd-article div.highlight > pre,\n"
        "article.bd-article .cell_input pre,\n"
        "article.bd-article .cell_output pre {\n  line-height: 1.5;\n}"
    ) in css


def test_website_build_renders_committed_outputs_in_one_sphinx_run() -> None:
    """One Sphinx subprocess builds the site, with notebook execution off."""
    tree = ast.parse(BUILD_SCRIPT.read_text(encoding="utf-8"))
    sphinx_calls = _sphinx_calls(tree)
    assert len(sphinx_calls) == 1
    assert "nb_execution_mode=off" in sphinx_calls[0]
    assert "-W" in sphinx_calls[0]
    for node in ast.walk(tree):
        if (
            isinstance(node, ast.Call)
            and isinstance(node.func, ast.Attribute)
            and node.func.attr == "run"
        ):
            assert any(
                keyword.arg == "shell" and getattr(keyword.value, "value", None) is False
                for keyword in node.keywords
            ), "subprocess.run must pass shell=False"


def test_website_build_stages_the_collection() -> None:
    """Staging redirects home links and turns staged blocks into toctrees."""
    build = runpy.run_path(str(BUILD_SCRIPT))
    redirect = build["redirect_home_links"]
    page = b"see [all](../index.md) and [guide](../../index.md)"
    assert redirect(page, 1, ".md") == b"see [all](../../index.md) and [guide](../../index.md)"
    assert redirect(page, 2, ".md") == b"see [all](../index.md) and [guide](../../../index.md)"
    notebook = {"cells": [{"cell_type": "markdown", "source": ["back [home](../index.md)\n"]}]}
    staged = json.loads(redirect(json.dumps(notebook).encode(), 1, ".ipynb"))
    assert staged["cells"][0]["source"] == "back [home](../../index.md)\n"
    with tempfile.TemporaryDirectory(prefix="tv-stage-") as temporary:
        staging = Path(temporary)
        page_path = staging / "page.md"
        page_path.write_text(
            "# Page\n\n<!-- thetaverse:staged\n:maxdepth: 1\n../advanced/Group/index\n-->\n",
            encoding="utf-8",
        )
        assert build["expand_staged_blocks"](staging) == 1
        text = page_path.read_text(encoding="utf-8")
        assert text == "# Page\n\n```{toctree}\n:maxdepth: 1\n\n../advanced/Group/index\n```\n"


def test_website_build_leaves_local_build_output_behind() -> None:
    """Scratch folders and the reference pages of a local build are not staged."""
    build = runpy.run_path(str(BUILD_SCRIPT))
    not_staged = build["_not_staged"]
    assert not_staged(DOCS / "api", ["reference", "arg.md", "__pycache__"]) == {
        "reference",
        "__pycache__",
    }
    assert not_staged(DOCS / "usage", ["reference", "coverage.md", "Thumbs.db"]) == {"Thumbs.db"}
    assert not_staged(DOCS / "tutorials", ["data", "index.md", "_runs", ".mimosa"]) == {
        "_runs",
        ".mimosa",
    }


def test_website_build_removes_output_folders_with_long_paths(tmp_path: Path) -> None:
    """The previous site is deleted even where its paths exceed the Windows limit."""
    build = runpy.run_path(str(BUILD_SCRIPT))
    site = tmp_path / "site"
    # The functions read the website folder from their module globals.
    remove_tree = build["remove_tree"]
    remove_tree.__globals__["WEBSITE"] = site
    folder = site / "dist.previous"
    deep = folder
    name = "count-bgc-regions-and-product-labels.ipynb"
    while len(str(deep / name)) < 300:
        deep = deep / "Metagenome-Workflows"
    created = Path(build["_extended"](deep))
    created.mkdir(parents=True)
    (created / name).write_text("{}", encoding="utf-8")
    remove_tree(folder)
    assert not folder.exists()


@pytest.mark.parametrize(
    "notebook",
    sorted((DOCS / "tutorials" / "mag").glob("*.ipynb")),
    ids=lambda path: path.name,
)
def test_mag_notebook_outputs_have_no_empty_table_headers(notebook: Path) -> None:
    """Rendered DataFrame tables must not expose empty header cells."""
    payload = json.loads(notebook.read_text(encoding="utf-8"))
    for cell in payload.get("cells", []):
        for output in cell.get("outputs", []):
            for value in output.get("data", {}).values():
                if isinstance(value, list):
                    value = "".join(value)
                if isinstance(value, str):
                    assert not re.search(r"<th>\s*</th>", value, re.I), notebook.name


def test_mag_checker_normalizes_stream_chunks_and_tagged_json() -> None:
    """Canonical comparison must not depend on IPython stream segmentation."""
    nbformat = pytest.importorskip("nbformat")
    module = runpy.run_path(str(DOCS / "_scripts" / "check_mag_notebook_outputs.py"))
    notebook = nbformat.v4.new_notebook(
        cells=[
            nbformat.v4.new_code_cell(
                outputs=[
                    nbformat.v4.new_output("stream", name="stdout", text="copri"),
                    nbformat.v4.new_output("stream", name="stdout", text="\n"),
                ]
            )
        ]
    )
    assert module["_canonical_cells"](notebook) == [[("stream", "stdout", "copri\n")]]
    tagged = {
        "$theta": "mapping",
        "items": [["created", "2026-12-07T00:00:00+00:00"], ["value", "kept"]],
    }
    normalized = module["_normalize_json"](tagged)
    assert normalized["items"] == [["created", "<created>"], ["value", "kept"]]


def test_tutorial_collection_build_matches_the_site_policy() -> None:
    """The standalone collection build renders committed outputs and no companions."""
    namespace = runpy.run_path(str(COLLECTION / "conf.py"))
    assert namespace["nb_execution_mode"] == "off"
    assert namespace["html_logo"] == "_static/thetaverse-reference-lockup.png"
    assert (COLLECTION / namespace["html_logo"]).is_file()
    for slot in ("navbar_start", "navbar_center", "navbar_end"):
        assert slot not in namespace["html_theme_options"]
    assert namespace["html_theme_options"]["navbar_persistent"] == []


def test_scrollable_code_blocks_are_keyboard_focusable() -> None:
    """The progressive enhancement keeps wide code blocks keyboard accessible."""
    script = (DOCS / "_static" / "site.js").read_text(encoding="utf-8")
    assert 'document.querySelectorAll(".bd-content pre")' in script
    assert ".cell_output .output.text_html, .nboutput .output_area.rendered_html" in script
    assert ".pst-scrollable-table-container" in script
    assert "element.scrollWidth <= element.clientWidth" in script
    assert 'window.addEventListener("resize"' in script
    assert "MutationObserver" in script
    assert 'setAttribute("tabindex", "0")' in script
    assert "nextRegionLabel" in script


def test_site_shell_targets_resolve() -> None:
    """Every local pathto target in the site shell must exist."""
    templates = (
        (DOCS, DOCS / "_templates" / "sections" / "footer.html"),
        (
            REPO / "tutorials" / "docs",
            REPO / "tutorials" / "docs" / "_templates" / "sections" / "footer.html",
        ),
    )
    for base_dir, template in templates:
        text = template.read_text(encoding="utf-8")
        for target in re.findall(r"pathto\('([^']+)'", text):
            base = base_dir / target
            candidates = (
                base,
                Path(str(base) + ".md"),
                Path(str(base) + ".rst"),
                Path(str(base) + ".ipynb"),
            )
            assert any(candidate.exists() for candidate in candidates), (
                f"{template.relative_to(REPO)} points to missing target {target}"
            )


# --------------------------------------------------------------------------
# the navigation tree
# --------------------------------------------------------------------------


def _staged_pages() -> dict[str, Path]:
    """Collection pages under their staged names, as the website build places them."""
    pages: dict[str, Path] = {}
    for docname, path in _published_pages(COLLECTION, ()).items():
        if docname == "index":
            continue
        pages[(STAGED_ROOT / docname).as_posix()] = path
    return pages


def test_navigation_tree_reaches_every_page_once() -> None:
    """The documentation build alone lists each of its pages once."""
    _assert_navigation_tree(_published_pages(DOCS, ("adr/", "api/reference/")))


def test_tutorial_collection_tree_reaches_every_page_once() -> None:
    """The collection lists each of its pages once in its standalone build."""
    _assert_navigation_tree(_published_pages(COLLECTION, ()))


def test_staged_website_tree_reaches_every_page_once() -> None:
    """With the collection staged in and the staged blocks expanded, the tree is whole.

    The skipped sets mirror ``exclude_patterns`` in ``docs/conf.py``: working
    documents that stay in the repository and the autosummary stubs, which are
    reached from their module page. The 404 page is served for unknown
    addresses, not listed.
    """
    pages = {**_published_pages(DOCS, ("adr/", "api/reference/")), **_staged_pages()}
    _assert_navigation_tree(pages, staged=True)
    home = _toctree_blocks(_page_text(DOCS / "index.md"))
    labels = [_entry_target(entry) for entries in home for entry in entries]
    assert labels[:4] == [
        "install",
        "example-dataset",
        "usage/capability-matrix",
        "tutorials/index",
    ]
    assert "api/index" in labels and "changelog/index" in labels and "developer/index" in labels
    assert "community/index" in labels
    assert "https://github.com/PKU-EMBL/ThetaVerse" in labels
    tutorials = _toctree_blocks(_page_text(DOCS / "tutorials" / "index.md"), staged=True)
    categories = [_entry_target(entry) for entries in tutorials for entry in entries]
    assert categories == [
        "getting-started/index",
        "data-objects/index",
        "community-statistics/index",
        "mag/index",
        "advanced/Metagenome-Workflows/index",
        "annotation-genomes/index",
        "models-extensions/index",
        "visualization/index",
        "published-cohorts/index",
        "task-map",
    ]


#: Namespace pages whose names are documented on another reference page, and
#: the evidence of that on the page.
SHARED_REFERENCE = {"catalogue": ".. autofunction::", "data": "{doc}`core`"}


def test_every_api_module_page_opens_onto_generated_pages() -> None:
    """Each module page of the API reference lists function and class pages below it."""
    for namespace in API_NAMESPACES:
        path = DOCS / "api" / f"{namespace}.md"
        text = (
            path.read_text(encoding="utf-8")
            if path.is_file()
            else _page_source(path.with_suffix(".ipynb"))
        )
        if namespace in SHARED_REFERENCE:
            assert SHARED_REFERENCE[namespace] in text, (
                f"docs/api/{namespace} neither lists generated pages nor names the "
                "reference page that documents its names"
            )
            continue
        assert f":toctree: reference/{namespace}" in text, (
            f"docs/api/{namespace} lists no generated pages; add ':toctree: reference/{namespace}'"
        )


def test_notebook_autosummary_directives_name_their_pages(tmp_path: Path) -> None:
    """The reference pages of a notebook's directives are collected from its cells.

    Sphinx finds autosummary directives by scanning source files line by line,
    so a directive stored inside the JSON of a notebook is invisible to it. The
    extension collects the same entries from the cells of the notebook; the
    strict build below checks that the pages are written.
    """
    pytest.importorskip("sphinx", reason="the docs extra is not installed")
    module = runpy.run_path(str(DOCS / "_scripts" / "notebook_autosummary.py"))
    notebook = tmp_path / "api" / "sample.ipynb"
    notebook.parent.mkdir()
    notebook.write_text(
        json.dumps(
            {
                "cells": [
                    {
                        "cell_type": "code",
                        "source": [
                            "```{eval-rst}\n",
                            ".. autosummary::\n",
                            "   :toctree: reference/sample\n",
                            "   :nosignatures:\n",
                            "\n",
                            "   thetaverse.io.read_abundance_table\n",
                            "```\n",
                        ],
                    },
                    {
                        "cell_type": "markdown",
                        "source": [
                            ":::{eval-rst}\n",
                            ".. autosummary::\n",
                            "\n",
                            "   thetaverse.io.read_abundance_table\n",
                            ":::\n",
                        ],
                    },
                    {"cell_type": "code", "source": ["print('no directive here')\n"]},
                ]
            }
        ),
        encoding="utf-8",
    )
    entries = module["notebook_entries"](notebook)
    assert [(entry.name, entry.path) for entry in entries] == [
        ("thetaverse.io.read_abundance_table", str(tmp_path / "api" / "reference" / "sample")),
        ("thetaverse.io.read_abundance_table", None),
    ]


def test_local_link_checker_accepts_titled_toctree_entries() -> None:
    """The CI link checker resolves every doc role, toctree entry and link."""
    completed = subprocess.run(
        [sys.executable, str(DOCS / "_scripts" / "check_local_links.py")],
        cwd=REPO,
        env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1"},
        capture_output=True,
        text=True,
        timeout=300,
        check=False,
    )
    assert completed.returncode == 0, completed.stdout[-2000:] + completed.stderr[-2000:]


def test_local_link_checker_resolves_raw_anchors(tmp_path: Path) -> None:
    """A raw anchor passes MyST unchecked, so the link checker resolves it.

    A link to a page of the tutorial collection resolves at the place where the
    website build stages the collection. A link written for the former two-site
    layout names a folder that no build has. An anchor inside a fenced example
    is documentation, not a link.
    """
    script = DOCS / "_scripts" / "check_local_links.py"
    copied = tmp_path / "docs" / "_scripts" / script.name
    copied.parent.mkdir(parents=True)
    shutil.copy(script, copied)
    page = tmp_path / "tutorials" / "docs" / "MuThetaData" / "case.ipynb"
    page.parent.mkdir(parents=True)
    page.write_text(json.dumps({"cells": []}), encoding="utf-8")
    runbook = tmp_path / "docs" / "tutorials" / "mag" / "runbook.md"
    runbook.parent.mkdir(parents=True)
    runbook.write_text(
        '<a href="../advanced/MuThetaData/case.html">staged</a>\n'
        '<a href="../../../tutorials/MuThetaData/case.html">former layout</a>\n'
        "[guide](../advanced/MuThetaData/case)\n"
        '```html\n<a href="missing.html">example</a>\n```\n',
        encoding="utf-8",
    )
    completed = subprocess.run(
        [sys.executable, str(copied)],
        cwd=tmp_path,
        env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1"},
        capture_output=True,
        text=True,
        timeout=300,
        check=False,
    )
    assert completed.returncode == 1, completed.stdout + completed.stderr
    assert completed.stdout.splitlines() == [
        "Missing local documentation targets:",
        "tutorials/mag/runbook.md -> ../../../tutorials/MuThetaData/case.html",
    ]


def test_homepage_claims_are_bounded() -> None:
    """The home page must not overstate provenance or repository visibility."""
    text = " ".join((DOCS / "index.md").read_text(encoding="utf-8").split())
    assert "every result stays connected" not in text
    assert "Built in the open" not in text
    assert "preliminary" in text
    assert "remain open" in text
    assert "not experimental results or performance claims" in text


def test_current_entry_pages_report_frozen_thetaspec() -> None:
    """Current documentation entry pages must not contradict the frozen schema."""
    for relative in ("index.md", "usage/objects.md"):
        text = (DOCS / relative).read_text(encoding="utf-8")
        assert "1.0-draft.1" not in text, f"docs/{relative} still reports draft.1"
        assert "ThetaSpec is currently a draft" not in text, (
            f"docs/{relative} still calls ThetaSpec a draft"
        )


def test_release_version_references_are_aligned() -> None:
    """Source, citation, changelog and home page must name one release."""
    version_text = (REPO / "src" / "thetaverse" / "_version.py").read_text(encoding="utf-8")
    version = re.search(r'__version__ = "([^"]+)"', version_text).group(1)
    citation = (REPO / "CITATION.cff").read_text(encoding="utf-8")
    changelog = (DOCS / "changelog" / "index.md").read_text(encoding="utf-8")
    home = (DOCS / "index.md").read_text(encoding="utf-8")
    assert re.search(rf"^version: {re.escape(version)}$", citation, re.M)
    assert re.search(
        rf"^## {re.escape(version)} \((?:unreleased|\d{{4}}-\d{{2}}-\d{{2}})\)$",
        changelog,
        re.M,
    )
    assert version in home and "preliminary" in home.lower()
    assert "## dev (preliminary)" in changelog


def test_api_index_lists_every_public_namespace() -> None:
    """The API index must mention every public submodule, including aliases."""
    import thetaverse as tv

    page = (DOCS / "api" / "index.md").read_text(encoding="utf-8")
    namespaces = [
        name for name in tv.__all__ if importlib.util.find_spec(f"thetaverse.{name}") is not None
    ]
    missing = [
        name for name in namespaces if f"`{name}`" not in page and f"{{doc}}`{name}`" not in page
    ]
    assert not missing, f"docs/api/index.md omits public namespaces: {missing}"


def test_focused_alias_exports_are_documented() -> None:
    """Focused public aliases must be covered by their canonical API pages."""
    alias_pages = {
        "taxon": ("taxonomy",),
        "function": ("enzyme",),
        "cazyme": ("catalogue", "enzyme"),
        "mge": ("catalogue", "plasmid"),
        "vf": ("arg", "catalogue"),
        "bgc": ("catalogue",),
        "defense": ("catalogue",),
        "metadata": ("catalogue",),
        "stats": ("diversity", "ordination", "integrate", "differential"),
        "plotting": ("pl",),
        "workflow": ("workflows",),
    }
    for alias, pages in alias_pages.items():
        module = importlib.import_module(f"thetaverse.{alias}")
        text = "\n".join(_page_text(DOCS / "api" / f"{page}.md") for page in pages)
        missing = [
            name
            for name in getattr(module, "__all__", [])
            if not name.startswith("_")
            if f"thetaverse.{alias}.{name}" not in text
            and not any(f"thetaverse.{page}.{name}" in text for page in pages)
        ]
        assert not missing, f"thetaverse.{alias} exports {missing} without canonical API coverage"


def test_no_build_artifacts_in_source_tree() -> None:
    """Local docs builds must never become committable.

    A build inside the source tree is legitimate; committing its output is
    not. The guard rail is .gitignore covering both the HTML output and the
    notebook execution artefacts.
    """
    gitignore = (REPO / ".gitignore").read_text(encoding="utf-8")
    for entry in ("docs/_build/", "docs/jupyter_execute/", "_runs/"):
        assert entry in gitignore, f".gitignore does not ignore {entry}"


# --------------------------------------------------------------------------
# API reference completeness
# --------------------------------------------------------------------------


@pytest.mark.parametrize("namespace", API_NAMESPACES)
def test_api_page_exists_for_every_namespace(namespace: str) -> None:
    """Each public namespace has an API reference page."""
    assert (DOCS / "api" / f"{namespace}.md").is_file()


@pytest.mark.parametrize("namespace", API_NAMESPACES)
def test_api_page_documents_every_public_name(namespace: str) -> None:
    """Everything in a namespace's __all__ is listed on its API page.

    This is what stops a newly exported function from being silently
    undocumented.
    """
    module = importlib.import_module(f"thetaverse.{namespace}")
    exported = [n for n in getattr(module, "__all__", []) if not n.startswith("_")]
    page = (DOCS / "api" / f"{namespace}.md").read_text(encoding="utf-8")

    missing = [name for name in exported if f"thetaverse.{namespace}.{name}" not in page]
    assert not missing, (
        f"thetaverse.{namespace} exports {missing} but docs/api/{namespace}.md "
        "does not list them. Regenerate the API pages."
    )


@pytest.mark.parametrize("namespace", API_NAMESPACES)
def test_api_page_lists_nothing_that_is_not_exported(namespace: str) -> None:
    """The API page does not promise names the namespace does not export."""
    module = importlib.import_module(f"thetaverse.{namespace}")
    exported = {n for n in getattr(module, "__all__", []) if not n.startswith("_")}
    page = (DOCS / "api" / f"{namespace}.md").read_text(encoding="utf-8")

    listed = {name for ns, name in _API_ENTRY.findall(page) if ns == namespace}
    stale = sorted(listed - exported)
    assert not stale, (
        f"docs/api/{namespace}.md lists {stale}, which thetaverse.{namespace} no longer exports."
    )


# --------------------------------------------------------------------------
# pages that hold code are executed notebooks
# --------------------------------------------------------------------------


def test_markdown_pages_with_python_are_executed_notebooks() -> None:
    """Every Markdown page with a top-level Python fence is published as a notebook.

    The notebook beside the Markdown file is the published page: Sphinx renders
    its committed outputs and excludes the Markdown companion. A page that
    carries code without a notebook would publish code without results.
    """
    module = _notebook_pages_module()
    companions = {page.as_posix() for page in module["companion_pages"](REPO)}
    assert len(companions) >= 40
    for root in (DOCS, COLLECTION):
        for path in sorted(root.rglob("*.md")):
            relative = path.relative_to(root)
            if any(part.startswith("_") or part == "data" for part in relative.parts):
                continue
            if not module["python_fence_counts"](path.read_text(encoding="utf-8"))[0]:
                continue
            assert path.with_suffix(".ipynb").is_file(), f"{path} holds Python but has no notebook"
            if root is DOCS and relative.parts[:2] == ("tutorials", "ecosystem"):
                continue  # hand-written notebooks with their own companions
            assert path.relative_to(REPO).as_posix() in companions


def test_markdown_companions_are_excluded_from_both_builds() -> None:
    """A companion would be a second document with the name of its notebook."""
    pytest.importorskip("sphinx", reason="the docs extra is not installed")
    for conf in (CONF_PY, COLLECTION / "conf.py"):
        excluded = set(runpy.run_path(str(conf))["exclude_patterns"])
        for path in conf.parent.rglob("*.md"):
            if path.with_suffix(".ipynb").is_file() and "data" not in path.parts:
                assert path.relative_to(conf.parent).as_posix() in excluded, (
                    f"{path.relative_to(REPO)} is a companion but not excluded"
                )


def test_stored_notebooks_match_their_companions() -> None:
    """Every stored notebook holds its companion's cells, real outputs and no error."""
    completed = subprocess.run(
        [sys.executable, str(NOTEBOOK_PAGES), "check", "--repo", str(REPO)],
        cwd=REPO,
        env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1"},
        capture_output=True,
        text=True,
        timeout=300,
        check=False,
    )
    assert completed.returncode == 0, completed.stdout[-3000:] + completed.stderr[-2000:]


def test_notebook_pages_reject_long_sandboxes_and_outside_folders() -> None:
    """The sync guard rails refuse unsafe working folders."""
    module = _notebook_pages_module()
    confined = module["_confined"]
    with tempfile.TemporaryDirectory(prefix="tv-guard-") as temporary:
        root = Path(temporary).resolve()
        inside = root / "a"
        inside.mkdir()
        assert confined(inside, root) == inside.resolve()
        with pytest.raises(SystemExit):
            confined(root, root)
        with pytest.raises(SystemExit):
            confined(root.parent, root)


def test_stored_outputs_never_name_folders_of_the_machine() -> None:
    """Outputs replace the folders of the machine that ran a page.

    A warning on stderr names the file that raised it and a traceback names
    the folder of the kernel. The sync command replaces them by placeholders,
    and the check command fails on a stored notebook that still names one.
    """
    module = _notebook_pages_module()
    home = str(Path.home().resolve())
    temp = str(Path(tempfile.gettempdir()).resolve())
    notebook = {
        "cells": [
            {
                "cell_type": "code",
                "outputs": [
                    {
                        "output_type": "stream",
                        "name": "stderr",
                        "text": [f"{home}\\src\\x.py:1: UserWarning: tight layout\n"],
                    },
                    {
                        "output_type": "stream",
                        "name": "stdout",
                        "text": f"written to {temp}/ipykernel_1/out.tsv\n",
                    },
                ],
            }
        ]
    }
    assert module["local_path_hits"](notebook, REPO)
    assert module["sanitise_outputs"](notebook, REPO) == []
    first = notebook["cells"][0]["outputs"][0]["text"]
    text = ("".join(first) if isinstance(first, list) else first) + notebook["cells"][0]["outputs"][
        1
    ]["text"]
    assert "<local-path>" in text and "<temporary-directory>" in text
    assert home not in text and temp not in text


def test_kernel_guard_pins_the_package_to_the_checkout() -> None:
    """The temporary first cell fails a run that imports another checkout."""
    module = _notebook_pages_module()
    source = module["package_source"](REPO)
    assert source == (REPO / "src").resolve()
    guard = module["_kernel_guard"](source)
    assert "package.samefile(" in guard
    assert module["_kernel_guard"](None) == ""


@pytest.mark.slow
@pytest.mark.parametrize("relative", EXECUTABLE_PAGES)
def test_documentation_examples_run(relative: str, tmp_path: Path) -> None:
    """Every Python block of the page executes without raising in a fresh interpreter."""
    blocks = _python_blocks(DOCS / relative)
    assert blocks, f"docs/{relative} has no runnable Python block"
    script_path = tmp_path / "example.py"
    script_path.write_text("\n\n".join(blocks), encoding="utf-8")
    completed = subprocess.run(
        [sys.executable, str(script_path)],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=600,
        check=False,
    )
    assert completed.returncode == 0, (
        f"docs/{relative} examples failed:\n--- stderr ---\n{completed.stderr[-3000:]}"
    )


def test_tutorial_data_verifier_runs() -> None:
    """The shipped fixture verifier uses the same public readers as tutorials."""
    completed = subprocess.run(
        [sys.executable, str(DOCS / "_scripts" / "verify_tutorial_data.py")],
        cwd=DOCS / "tutorials",
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        timeout=120,
        check=False,
    )
    assert completed.returncode == 0, (
        f"Tutorial data verification failed:\n{completed.stdout}\n{completed.stderr}"
    )


# --------------------------------------------------------------------------
# notebook hygiene
# --------------------------------------------------------------------------

_NOTEBOOKS = sorted(
    path
    for root in (DOCS, REPO / "tutorials" / "docs")
    for path in root.rglob("*.ipynb")
    if not any(part.startswith("_") or part == "data" for part in path.parts)
)


@pytest.mark.parametrize("notebook", _NOTEBOOKS, ids=lambda p: p.relative_to(REPO).as_posix())
def test_committed_notebooks_follow_their_output_policy(notebook: Path) -> None:
    """Every notebook carries fresh, readable execution outputs.

    The site renders with notebook execution disabled, so committed outputs are
    part of the tutorial deliverable. CI still re-executes every notebook and
    the MAG canonical checker compares committed outputs with a fresh run.
    """
    nbformat = pytest.importorskip("nbformat", reason="nbformat is not installed")

    size_kb = notebook.stat().st_size / 1024
    assert size_kb < 8192, f"{notebook} is {size_kb:.0f} KB; keep notebooks small"

    nb = nbformat.read(notebook, as_version=nbformat.NO_CONVERT)
    assert nb.nbformat == 4, f"{notebook} is nbformat v{nb.nbformat}, not v4"

    code_cells = [cell for cell in nb.cells if cell.cell_type == "code"]
    assert code_cells, f"{notebook} has no code cells"
    for cell in code_cells:
        assert cell.execution_count is not None, f"{notebook} has an unexecuted cell"
        assert all(output.get("output_type") != "error" for output in cell.outputs), (
            f"{notebook} contains an error output"
        )
    assert any(cell.outputs for cell in code_cells), f"{notebook} has no visible outputs"


@pytest.mark.parametrize("notebook", _NOTEBOOKS, ids=lambda p: p.relative_to(REPO).as_posix())
def test_site_notebooks_avoid_template_prefixes(notebook: Path) -> None:
    """Task notebooks should not inherit generic tutorial-template headings."""
    text = notebook.read_text(encoding="utf-8")
    forbidden = re.compile(
        r"^## (?:Learning objectives|Common errors|Next steps)\s*$", re.MULTILINE
    )
    assert forbidden.search(text) is None, f"{notebook} uses a generic tutorial-template heading"


@pytest.mark.parametrize("notebook", _NOTEBOOKS, ids=lambda p: p.relative_to(REPO).as_posix())
def test_site_notebooks_avoid_unqualified_causal_claims(notebook: Path) -> None:
    """Correlation and model outputs must not be written as causal proof."""
    text = notebook.read_text(encoding="utf-8")
    forbidden = (
        "mechanistic insight lives",
        "likely contributing that function",
        "suggests that species is the community's primary",
        "keystone taxa** — their removal",
        "drive the prediction",
        "drive the group difference",
        "drive the separation",
    )
    found = [phrase for phrase in forbidden if phrase in text]
    assert not found, f"{notebook} contains unqualified causal wording: {found}"


def test_mag_tutorial_fixture_manifest_matches() -> None:
    """The synthetic MAG fixture manifest stays bound to the shipped bytes."""
    data = DOCS / "tutorials" / "data" / "mag"
    manifest = json.loads((data / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["status"] == "synthetic_teaching_data"
    records = {**manifest["files"], **manifest["dbcan"]}
    for relative, record in records.items():
        path = data / relative
        assert path.is_file(), f"missing MAG fixture {relative}"
        assert hashlib.sha256(path.read_bytes()).hexdigest() == record["sha256"]


def test_root_tutorial_fixture_manifest_matches() -> None:
    """Root task fixtures are checksum-bound and explicitly synthetic."""
    data = REPO / "tutorials" / "data" / "metagenome-workflows"
    manifest = json.loads((data / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["status"] == "synthetic_teaching_data"
    for relative, expected in manifest["files"].items():
        path = data / relative
        assert path.is_file(), f"missing root tutorial fixture {relative}"
        assert hashlib.sha256(path.read_bytes()).hexdigest() == expected


def test_mag_notebook_output_comparison_is_wired() -> None:
    """CI re-executes the MAG notebooks and compares their committed outputs."""
    script = DOCS / "_scripts" / "check_mag_notebook_outputs.py"
    assert script.is_file()
    workflow = (REPO / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
    assert "check_mag_notebook_outputs.py --kernel thetaverse-ci" in workflow
    assert "website/build.py" in workflow
    assert (
        "docs/usage docs/api docs/get_started docs/install.ipynb docs/troubleshooting" in workflow
    )


# --------------------------------------------------------------------------
# the site builds
# --------------------------------------------------------------------------


@pytest.mark.slow
def test_sphinx_builds_in_strict_mode() -> None:
    """``sphinx-build -W --keep-going`` succeeds, so no warning ships.

    Warnings-as-errors turns a broken cross-reference or malformed API page
    into a test failure. Notebook execution is a separate explicit check;
    this build matches CI. Skipped when the docs extra is not
    installed, which keeps the suite green for someone working on the library
    rather than the documentation. The sources are copied next to the output
    in a short temporary folder: a deep checkout with a cache folder in another
    branch of the file system gives image paths beyond the Windows limit of
    260 characters. Generated reference pages of a former local build are not
    copied; the build writes its own.
    """
    pytest.importorskip("sphinx", reason="the docs extra is not installed")
    pytest.importorskip("myst_nb", reason="myst-nb is not installed")
    pytest.importorskip("sphinx_book_theme", reason="sphinx-book-theme is not installed")

    env = os.environ.copy()
    env["THETAVERSE_DOCS_OFFLINE"] = "1"
    with tempfile.TemporaryDirectory(prefix="tv-docs-") as temporary:
        root = Path(temporary)
        source = root / "source"
        shutil.copytree(
            DOCS,
            source,
            ignore=shutil.ignore_patterns(
                "_build",
                "jupyter_execute",
                "_runs",
                "reference",
                "__pycache__",
                ".ipynb_checkpoints",
            ),
        )
        completed = subprocess.run(
            [
                sys.executable,
                "-m",
                "sphinx",
                "-W",
                "--keep-going",
                "-D",
                "nb_execution_mode=off",
                "-b",
                "html",
                "-d",
                str(root / "doctrees"),
                str(source),
                str(root / "html"),
            ],
            cwd=REPO,
            env=env,
            capture_output=True,
            text=True,
            timeout=1800,
            check=False,
        )
        assert completed.returncode == 0, (
            "sphinx-build -W --keep-going failed:\n"
            f"--- stdout ---\n{completed.stdout[-2000:]}\n"
            f"--- stderr ---\n{completed.stderr[-3000:]}"
        )

        parser = _HTMLTreeParser()
        parser.feed((root / "html" / "index.html").read_text(encoding="utf-8"))
        nodes = list(_iter_html_nodes(parser.root))
        assert sum(_html_has_class(node, "bd-footer-content") for node in nodes) == 1
        assert sum(_html_has_class(node, "tv-footer") for node in nodes) == 1
        assert sum(_html_has_class(node, "sd-card") for node in nodes) == 6
        article = next(node for node in nodes if _html_has_class(node, "bd-article"))
        assert any(
            node.tag == "img" and "thetaverse-framework.png" in node.attrs.get("src", "")
            for node in _iter_html_nodes(article)
        )
        # The capabilities page is a notebook; its autosummary directive must
        # generate the same kind of pages as the directives of text sources.
        generated = root / "html" / "api" / "reference" / "capabilities"
        assert (generated / "thetaverse.capabilities.plan_tool.html").is_file(), (
            "the autosummary directive of the capabilities notebook generated no pages"
        )
        css = (DOCS / "_static" / "custom.css").read_text(encoding="utf-8")
        assert re.search(r"html body \.bd-footer-content\s*\{[^}]*display:\s*none", css, re.S)


# --------------------------------------------------------------------------
# the coverage inventory stays true
# --------------------------------------------------------------------------


def _public_names(module: object) -> list[str]:
    return [n for n in getattr(module, "__all__", []) if not n.startswith("_")]


def _public_functions(module: object) -> list[str]:
    return [n for n in _public_names(module) if inspect.isroutine(getattr(module, n, None))]


def _public_local_functions(module: object) -> list[str]:
    """Routines physically defined in the package (curated views excluded)."""
    curated = getattr(module, "_RE_EXPORTS", {})
    return [
        n
        for n in _public_names(module)
        if n not in curated and inspect.isroutine(getattr(module, n, None))
    ]


def _pl_function_count() -> int:
    """Public top-level functions across every ``pl`` submodule file."""
    package = REPO / "src" / "thetaverse" / "pl"
    total = 0
    for path in sorted(package.glob("*.py")):
        if path.name == "__init__.py":
            continue
        tree = ast.parse(path.read_text(encoding="utf-8"))
        total += sum(
            1
            for node in tree.body
            if isinstance(node, ast.FunctionDef) and not node.name.startswith("_")
        )
    return total


def _public_module_files(namespace: str) -> list[Path]:
    """Non-private, non-init module files of a subpackage."""
    package = REPO / "src" / "thetaverse" / namespace

    def is_public(path: Path) -> bool:
        return path.name != "__init__.py" and not path.name.startswith("_")

    return [p for p in sorted(package.glob("*.py")) if is_public(p)]


def _bold_numbers(text: str) -> set[int]:
    """Numbers the prose sets in bold, e.g. ``**44 readers**`` → ``44``."""
    return {int(n) for n in re.findall(r"\*\*(\d+)[^*]*\*\*", text)}


def test_coverage_summary_row_counts_stay_in_sync() -> None:
    """The coverage-page numbers are counted from the live codebase.

    ``usage/coverage.md`` states its inventory in bold numbers on the
    quick-glance cards. This test recomputes every one of them from the
    package itself, in both directions, so adding a reader without refreshing
    the page fails the suite instead of shipping a stale count.
    """
    page = (DOCS / "usage" / "coverage.md").read_text(encoding="utf-8")

    import thetaverse as tv

    truth = {
        len(_public_names(tv.io)),  # io names
        len(_public_functions(tv.pp)),  # pp functions
        len(_public_local_functions(tv.diversity)),  # diversity functions
        len(_public_local_functions(tv.ordination)),  # ordination functions
        len(_public_local_functions(tv.differential)),  # differential functions
        _pl_function_count(),  # pl functions
        len(_public_module_files("pl")),  # plotting submodules
    }

    quoted = _bold_numbers(page)
    phantom = quoted - truth
    assert not phantom, (
        f"usage/coverage.md quotes {sorted(phantom)} that the package no "
        "longer has. Refresh the quick-glance cards."
    )
    stale = truth - quoted
    assert not stale, (
        f"the package surface is now {sorted(stale)} but the coverage page "
        "still quotes the old counts. Refresh the quick-glance cards."
    )


def test_coverage_page_is_linked_from_the_feature_coverage_section() -> None:
    """The inventory stays reachable from the section that collects it."""
    section = (DOCS / "usage" / "capability-matrix.md").read_text(encoding="utf-8")
    assert re.search(r"^Reader and analysis coverage <coverage>$", section, re.MULTILINE)
    home = (DOCS / "index.md").read_text(encoding="utf-8")
    assert ":link: usage/capability-matrix" in home


def test_static_site_audit_detects_broken_pages_and_ignores_macros(
    tmp_path: Path,
) -> None:
    """The site auditor checks rendered pages, not theme macro templates."""
    audit = runpy.run_path(str(DOCS / "_scripts" / "audit_static_site.py"))["audit"]
    (tmp_path / "mark.png").write_bytes(b"png")
    (tmp_path / "index.html").write_text(
        '<html lang="en"><header><img src="mark.png" alt=""></header>'
        "<title>Valid</title><body>Valid</body></html>",
        encoding="utf-8",
    )
    (tmp_path / "webpack-macros.html").write_text(
        "<html>{{ pathto('missing') }}</html>", encoding="utf-8"
    )
    (tmp_path / "broken.html").write_text(
        '<html lang="en"><header><img src="mark.png" alt=""></header>'
        "<title>Broken</title><body><div id='x'></div><div id='x'></div>"
        "<img src='mark.png'><a href='missing.html'>Missing</a> θ</body></html>",
        encoding="utf-8",
    )
    (tmp_path / "sidebar-brand.html").write_text(
        '<html lang="en"><div id="pst-primary-sidebar">'
        '<a class="navbar-brand"><img src="mark.png" alt="ThetaVerse"></a></div>'
        "<main><p>Body</p></main><title>Sidebar</title></html>",
        encoding="utf-8",
    )
    (tmp_path / "no-brand.html").write_text(
        '<html lang="en"><title>No brand</title>'
        '<body><main><img src="mark.png" alt=""></main></body></html>',
        encoding="utf-8",
    )
    # Internal gates may be described in the developer guide, wherever the
    # guide sits, and nowhere else.
    gate = (
        '<html lang="en"><header><img src="mark.png" alt=""></header>'
        "<title>{}</title><body>Remaining owner gates</body></html>"
    )
    for folder in ("developer", "docs/developer"):
        (tmp_path / folder).mkdir(parents=True)
        (tmp_path / folder / "build.html").write_text(gate.format("Build"), encoding="utf-8")
    (tmp_path / "tutorial.html").write_text(gate.format("Tutorial"), encoding="utf-8")

    result = audit(tmp_path)

    assert result["html_pages"] == 7
    assert result["excluded_template_assets"] == ["webpack-macros.html"]
    checks = {(issue["page"], issue["check"]) for issue in result["issues"]}
    assert ("broken.html", "duplicate_id") in checks
    assert ("broken.html", "image_alt") in checks
    assert ("broken.html", "missing_asset_or_link") in checks
    assert ("no-brand.html", "brand_image") in checks
    assert ("sidebar-brand.html", "brand_image") not in checks
    assert [page for page, check in checks if check == "internal_governance_copy"] == [
        "tutorial.html"
    ]
    assert len(result["theta_text_occurrences"]) == 1
