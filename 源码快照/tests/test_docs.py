"""Tests for the documentation site.

Documentation rots silently: a renamed function leaves a tutorial that still
reads plausibly and no longer works. These tests make the docs fail loudly
instead.

Five properties are pinned:

1. the Sphinx plumbing is wired up: ``.readthedocs.yaml`` builds
   ``docs/conf.py`` and installs the package with the docs extra, pyproject
   declares that extra, and the build's artefact directories are git-ignored;
2. every public name in a namespace's ``__all__`` appears on its API page, so a
   newly exported function cannot be silently undocumented;
3. every CLI subcommand has a reference page listed in the CLI index;
4. every runnable Python block in the prose docs actually executes;
5. every tutorial notebook carries fresh execution outputs and is re-executed
   in the notebook CI jobs;

Point 4 is the one that catches real breakage. A block is excluded only by an
explicit ``<!-- docs-test: skip ... -->`` marker on the line before its fence,
which keeps the exclusions visible in the source rather than implicit.
"""

from __future__ import annotations

import ast
import hashlib
import importlib
import importlib.util
import inspect
import json
import os
import re
import runpy
import shutil
import subprocess
import sys
from html.parser import HTMLParser
from pathlib import Path
from typing import ClassVar

import pytest
import yaml

REPO = Path(__file__).resolve().parents[1]
DOCS = REPO / "docs"
CONF_PY = DOCS / "conf.py"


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
NAV_LABELS = (
    "Overview",
    "Getting started",
    "Tutorials",
    "How-to guides",
    "API reference",
    "Development",
)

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

#: Prose pages whose Python blocks are executed.
EXECUTABLE_PAGES = (
    "../README.md",
    "api/diversity.md",
    "api/taxonomy.md",
    "api/integrate.md",
    "usage/execution.md",
    "get_started/introduction.md",
    "usage/quickstart.md",
    "usage/objects.md",
    "usage/applications/index.md",
    "usage/applications/taxonomy.md",
    "usage/applications/function.md",
    "usage/applications/genomes.md",
    "usage/applications/community.md",
    "usage/recipes/downstream.md",
    "usage/recipes/annotation.md",
    "usage/recipes/multi-cohort.md",
    "usage/recipes/comparison.md",
    "usage/recipes/export-r.md",
)

_SKIP_MARKER = re.compile(r"<!--\s*docs-test:\s*skip.*?-->", re.IGNORECASE)

#: An autosummary entry line, e.g. ``   thetaverse.io.read_abundance_table``.
#: Deeper dotted names (``thetaverse.pl.downstream.plot_ordination``) document
#: members of a listed submodule and are deliberately not matched.
_API_ENTRY = re.compile(r"^\s+thetaverse\.(\w+)\.(\w+)$", re.MULTILINE)


def _python_blocks(page: Path) -> list[str]:
    """Return the executable Python blocks of a Markdown page, in order."""
    lines = page.read_text(encoding="utf-8").splitlines()
    blocks: list[str] = []
    index = 0
    while index < len(lines):
        line = lines[index].strip()
        if line.startswith("```python"):
            # A skip marker sits on the nearest preceding non-blank line.
            preceding = index - 1
            while preceding >= 0 and not lines[preceding].strip():
                preceding -= 1
            skipped = preceding >= 0 and _SKIP_MARKER.search(lines[preceding]) is not None

            body: list[str] = []
            index += 1
            while index < len(lines) and not lines[index].strip().startswith("```"):
                body.append(lines[index])
                index += 1
            if not skipped:
                blocks.append("\n".join(body))
        index += 1
    return blocks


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

    installs = config["python"]["install"]
    paths = [entry for entry in installs if entry.get("path") == "."]
    assert paths, ".readthedocs.yaml must pip-install the package itself"
    assert "docs" in paths[0].get("extra_requirements", []), (
        ".readthedocs.yaml must install the [docs] extra"
    )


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


def test_working_documents_are_excluded_from_the_build() -> None:
    """Internal working documents stay in the repo and off the published site.

    The ADR tree is kept for traceability; conf.py must keep excluding it so
    the decisions do not ship as orphan pages.
    """
    pytest.importorskip("sphinx", reason="the docs extra is not installed")
    namespace = runpy.run_path(str(CONF_PY))
    excluded = namespace["exclude_patterns"]
    assert "adr" in excluded or "adr/**" in excluded


def test_site_shell_templates_exist_and_are_labelled() -> None:
    """The custom navigation and footer must remain present and accessible."""
    templates = DOCS / "_templates"
    nav = templates / "components" / "navbar-nav.html"
    footer = templates / "sections" / "footer.html"
    assert nav.is_file(), "custom navbar template is missing"
    assert footer.is_file(), "custom footer template is missing"
    assert 'aria-label="Primary navigation"' in nav.read_text(encoding="utf-8")
    logo = (templates / "components" / "navbar-logo.html").read_text(encoding="utf-8")
    assert 'aria-label="ThetaVerse home navigation"' in logo
    footer_text = footer.read_text(encoding="utf-8")
    assert footer_text.startswith('<div class="tv-footer">')
    assert "<footer" not in footer_text
    for heading in ("Learn", "Reference", "Project", "Community"):
        assert re.search(rf"<h2[^>]*>{heading}</h2>", footer_text)
    css = (DOCS / "_static" / "custom.css").read_text(encoding="utf-8")
    assert "section#thetaverse > h1" in css
    assert "section#tutorials > h1" in css
    assert 'html[data-theme="light"]' in css
    assert 'html[data-theme="dark"]' in css
    assert (
        "--pst-color-accent: var(--pst-color-primary)" in css
        or "--pst-color-accent: var(--tv-accent)" in css
    )
    assert "--tv-code-string" in css
    assert ".highlight .s" in css
    assert 'html[data-theme="dark"] .tv-nav-brand img' in css
    assert "--pst-color-surface: var(--tv-raised)" in css
    assert "filter: none" in css
    assert ".search-button__kbd-shortcut .kbd-shortcut__modifier" in css
    assert "background: var(--tv-raised)" in css
    assert ".sidebar-primary-items__start > .sidebar-primary-item:first-child" in css
    website_css = (REPO / "website" / "src" / "assets" / "site.css").read_text(encoding="utf-8")
    assert 'html[data-theme="dark"] .brand-logo' in website_css
    assert not (REPO / "tutorials" / "website" / "src").exists()


def test_editorial_layout_contracts() -> None:
    css = (DOCS / "_static" / "custom.css").read_text(encoding="utf-8")
    assert "grid-template-columns: repeat(4, minmax(0, 1fr))" in css
    assert ".tv-card--path > div" in css
    assert ".skip-link:focus-within" in css
    assert ".cell_output .output.text_html" in css
    assert ".toctree-wrapper.compound:not(:has(*))" in css
    assert ".bd-footer-content" in css
    assert re.search(r"\.tv-flow\s*\{\s*grid-template-columns: repeat\(2, minmax\(0, 1fr\)\);", css)
    assert "section#how-to-guides > h1" in css
    assert "min-width: 36rem" in css
    assert ".bd-content .table-wrapper th" in css
    assert "section#api-reference .table-wrapper table" in css
    assert "letter-spacing: normal" in css
    assert "--tv-fs-lg: 1.125rem" in css
    assert ".bd-content table p" in css
    assert "html body .bd-main .bd-content .bd-article-container" in css
    assert "--tv-muted: #54494c" in css
    assert ".bd-sidebar-primary .bd-links li > a" in css
    assert "font-weight: 650" not in css
    assert "font-weight: 680" not in css
    assert "font-weight: 750" not in css
    tutorial_css = (REPO / "tutorials" / "docs" / "_static" / "custom.css").read_text(
        encoding="utf-8"
    )
    assert "html body .bd-main .bd-content .bd-article-container" in tutorial_css
    assert '@import url("shared.css")' in tutorial_css
    tutorial_conf = (REPO / "tutorials" / "docs" / "conf.py").read_text(encoding="utf-8")
    assert '("custom.css", "shared.css")' in tutorial_conf
    assert '("site.js", "site.js")' in tutorial_conf
    how_to = (DOCS / "usage" / "index.md").read_text(encoding="utf-8")
    assert 'class="tv-page-hero"' in how_to
    docs_home = (DOCS / "index.md").read_text(encoding="utf-8")
    assert "Analysis tracks and entry points" in docs_home
    assert docs_home.count('class="tv-hub-card"') == 6
    assert "MAG report to bundle" in docs_home
    assert "python -m pip install" in docs_home
    assert "not L4 or public-data" in docs_home
    assert "wastewater main case remain open" in docs_home
    tutorials = (DOCS / "tutorials" / "index.md").read_text(encoding="utf-8")
    assert "| If you… | Open |" in tutorials
    assert "| Step | Decision and output |" in tutorials
    assert "| Object or result | Tutorials |" in tutorials
    assert "<table>" not in tutorials
    environment_check = tutorials.split("Environment check: only when setup fails", 1)[1].split(
        "````", 1
    )[0]
    assert ":open:" not in environment_check
    homepage = (REPO / "website" / "src" / "index.html").read_text(encoding="utf-8")
    website_css = (REPO / "website" / "src" / "assets" / "site.css").read_text(encoding="utf-8")
    assert homepage.index("dataset.theme =") < homepage.index("assets/site.css")
    assert 'stored === "light"' in homepage
    assert 'class="docs-shell"' in homepage
    assert 'class="sidebar"' in homepage
    assert '<main id="main"' in homepage
    assert "assets/thetaverse-framework.png" in homepage
    assert 'action="tutorials/search.html"' in homepage
    assert 'rel="canonical"' in homepage
    assert 'property="og:title"' in homepage
    assert "sidebar-width: 280px" in website_css
    assert "margin-left: var(--tv-sidebar-width)" in website_css
    assert "font-size: 15.5px" in website_css
    assert "font-size: 33.325px" in website_css
    assert "font-size: 22.94px" in website_css
    assert "border: 0.8px solid" in website_css
    assert "grid-template-columns: repeat(2, minmax(0, 1fr))" in website_css
    assert "@media (max-width: 900px)" in website_css


def test_required_framework_image_is_unchanged() -> None:
    expected = "c792c8afe227110e4e344b3ab5381092cc145b3aff1c4d06fbf78fd3eb0be269"
    for relative in (
        "fig/thetaverse-framework.png",
        "website/src/assets/thetaverse-framework.png",
        "docs/_static/thetaverse-framework.png",
    ):
        assert hashlib.sha256((REPO / relative).read_bytes()).hexdigest() == expected


def test_website_build_disables_notebook_execution() -> None:
    """Both Sphinx subprocesses must use the same committed-output policy."""
    tree = ast.parse((REPO / "website" / "build.py").read_text(encoding="utf-8"))
    sphinx_calls: list[list[str]] = []
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call) or not isinstance(node.func, ast.Attribute):
            continue
        if node.func.attr != "run" or not node.args or not isinstance(node.args[0], ast.List):
            continue
        values = [item.value for item in node.args[0].elts if isinstance(item, ast.Constant)]
        if "sphinx" in values:
            sphinx_calls.append(values)
    assert len(sphinx_calls) == 2
    assert all("nb_execution_mode=off" in values for values in sphinx_calls)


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


def test_advanced_navigation_uses_shared_section_map() -> None:
    template = (
        REPO / "tutorials" / "docs" / "_templates" / "components" / "navbar-nav.html"
    ).read_text(encoding="utf-8")
    assert "{% for item in thetaverse_nav %}" in template
    assert '{% if is_current %} aria-current="page"{% endif %}' in template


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
        DOCS / "_templates" / "components" / "navbar-nav.html",
        DOCS / "_templates" / "components" / "navbar-logo.html",
        DOCS / "_templates" / "components" / "navbar-install.html",
        DOCS / "_templates" / "sections" / "footer.html",
    )
    for template in templates:
        text = template.read_text(encoding="utf-8")
        for target in re.findall(r"pathto\('([^']+)'\)", text):
            base = DOCS / target
            candidates = (
                base,
                Path(str(base) + ".md"),
                Path(str(base) + ".rst"),
                Path(str(base) + ".ipynb"),
            )
            assert any(candidate.exists() for candidate in candidates), (
                f"{template.relative_to(DOCS)} points to missing target {target}"
            )


def test_homepage_claims_are_bounded() -> None:
    """The landing page must not overstate provenance or repository visibility."""
    text = (DOCS / "index.md").read_text(encoding="utf-8")
    assert "every result stays connected" not in text
    assert "Built in the open" not in text
    assert "evidence boundaries visible" in text
    assert "Developed with explicit limits" in text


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
    assert (
        f"{version} release target" in home.lower() or f"{version} current release" in home.lower()
    ) or "dev preliminary" in home.lower()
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
        text = "\n".join(
            (DOCS / "api" / f"{page}.md").read_text(encoding="utf-8") for page in pages
        )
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
    for entry in ("docs/_build/", "docs/jupyter_execute/"):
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
# the prose actually runs
# --------------------------------------------------------------------------


def test_executable_pages_are_all_present() -> None:
    """The pages this module claims to execute exist."""
    for relative in EXECUTABLE_PAGES:
        assert (DOCS / relative).is_file(), f"docs/{relative} is missing"


@pytest.mark.parametrize("relative", EXECUTABLE_PAGES)
def test_page_has_runnable_blocks(relative: str) -> None:
    """Each executable page really does contain Python to run."""
    assert _python_blocks(DOCS / relative), f"docs/{relative} has no runnable Python block"


@pytest.mark.slow
@pytest.mark.parametrize("relative", EXECUTABLE_PAGES)
def test_documentation_examples_run(relative: str, tmp_path: Path) -> None:
    """Every non-skipped Python block on the page executes without raising.

    Blocks are concatenated in document order and run as one script, because a
    tutorial builds state across its blocks. The script runs in a subprocess
    with a fresh interpreter and a temporary working directory, so an example
    that writes files cannot touch the repository or leak state into another
    test.
    """
    if relative == "usage/recipes/downstream.md":
        pytest.importorskip("skbio.stats.composition", reason="recipe requires [composition]")
    blocks = _python_blocks(DOCS / relative)
    script = "\n\n".join(blocks)

    # matplotlib must not try to open a window on a headless machine.
    preamble = "import matplotlib\nmatplotlib.use('Agg')\n"
    script_path = tmp_path / "example.py"
    script_path.write_text(preamble + script, encoding="utf-8")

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
    p
    for root in (DOCS / "tutorials", REPO / "tutorials" / "docs")
    for p in root.rglob("*.ipynb")
    if ".ipynb_checkpoints" not in p.parts
)


@pytest.mark.parametrize("notebook", _NOTEBOOKS, ids=lambda p: p.relative_to(REPO).as_posix())
def test_committed_notebooks_follow_their_output_policy(notebook: Path) -> None:
    """Every tutorial notebook carries fresh, readable execution outputs.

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


# --------------------------------------------------------------------------
# the site builds
# --------------------------------------------------------------------------


@pytest.mark.slow
def test_sphinx_builds_in_strict_mode(tmp_path: Path) -> None:
    """``sphinx-build -W --keep-going`` succeeds, so no warning ships.

    Warnings-as-errors turns a broken cross-reference or malformed API page
    into a test failure. Notebook execution is a separate explicit check;
    this build matches CI. Skipped when the docs extra is not
    installed, which keeps the suite green for someone working on the library
    rather than the documentation.
    """
    pytest.importorskip("sphinx", reason="the docs extra is not installed")
    pytest.importorskip("myst_nb", reason="myst-nb is not installed")
    pytest.importorskip("sphinx_book_theme", reason="sphinx-book-theme is not installed")

    if shutil.which(sys.executable) is None:  # pragma: no cover - defensive
        pytest.skip("no interpreter to invoke")

    env = os.environ.copy()
    env["THETAVERSE_DOCS_OFFLINE"] = "1"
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
            "docs",
            str(tmp_path / "html"),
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
    parser.feed((tmp_path / "html" / "index.html").read_text(encoding="utf-8"))
    nodes = list(_iter_html_nodes(parser.root))
    nav_audit = runpy.run_path(str(DOCS / "_scripts" / "audit_site_navigation.py"))
    page_nav = nav_audit["page_nav"]
    for page_name in ("index.html", "api/diversity.html"):
        nav = page_nav(tmp_path / "html" / page_name, tmp_path / "html")
        assert nav["labels"] == list(NAV_LABELS)
        assert nav["links"] <= 6
        assert nav["api_reference_links"] == 0
        assert nav["duplicates"] == 0
    api_module_html = (tmp_path / "html" / "api" / "diversity.html").read_text(encoding="utf-8")
    assert "thetaverse.diversity.alpha_diversity" in api_module_html
    assert "reference/diversity/thetaverse.diversity.alpha_diversity.html" in api_module_html
    assert (
        tmp_path
        / "html"
        / "api"
        / "reference"
        / "diversity"
        / "thetaverse.diversity.alpha_diversity.html"
    ).is_file()
    assert sum(_html_has_class(node, "bd-footer-content") for node in nodes) == 1
    assert sum(_html_has_class(node, "tv-footer") for node in nodes) == 1
    empty_wrappers = [
        node
        for node in nodes
        if _html_has_class(node, "toctree-wrapper")
        and _html_has_class(node, "compound")
        and not any(isinstance(child, _HTMLNode) for child in node.children)
        and not _html_text(node).strip()
    ]
    assert empty_wrappers
    css = (DOCS / "_static" / "custom.css").read_text(encoding="utf-8")
    assert re.search(r"html body \.bd-footer-content\s*\{[^}]*display:\s*none", css, re.S)
    assert re.search(
        r"\.toctree-wrapper\.compound:not\(:has\(\*\)\)\s*\{[^}]*display:\s*none",
        css,
        re.S,
    )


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


def test_coverage_page_is_linked_from_the_user_guide() -> None:
    """The inventory stays reachable: index routes and toctree list it."""
    index = (DOCS / "usage" / "index.md").read_text(encoding="utf-8")
    assert "{doc}`coverage`" in index
    assert re.search(r"^coverage$", index, re.MULTILINE)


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

    result = audit(tmp_path)

    assert result["html_pages"] == 2
    assert result["excluded_template_assets"] == ["webpack-macros.html"]
    checks = {(issue["page"], issue["check"]) for issue in result["issues"]}
    assert ("broken.html", "duplicate_id") in checks
    assert ("broken.html", "image_alt") in checks
    assert ("broken.html", "missing_asset_or_link") in checks
    assert len(result["theta_text_occurrences"]) == 1
