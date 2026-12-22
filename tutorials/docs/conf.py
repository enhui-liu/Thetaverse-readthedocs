import shutil
from pathlib import Path

project = "ThetaVerse Tutorials"
author = "ThetaVerse developers"
copyright = "2026, ThetaVerse developers"
language = "en"
extensions = ["myst_nb"]
root_doc = "index"
html_theme = "sphinx_book_theme"
html_title = "ThetaVerse Tutorials — dev"
html_favicon = "_static/favicon.png"
# The lockup sits at the top of the primary sidebar and the header carries no
# navigation. This standalone build shows the collection's own tree only; the
# published site stages the collection into the documentation tree.
html_logo = "_static/thetaverse-reference-lockup.png"
html_sidebars = {
    "**": [
        "navbar-logo.html",
        "icon-links.html",
        "search-button-field.html",
        "sbt-sidebar-nav.html",
    ]
}
templates_path = ["_templates"]
html_css_files = ["custom.css"]
html_theme_options = {
    "repository_url": "https://github.com/PKU-EMBL/ThetaVerse",
    "repository_branch": "dev",
    "path_to_docs": "tutorials/docs",
    "use_repository_button": False,
    "use_edit_page_button": False,
    "use_issues_button": False,
    # The search field sits in the sidebar, so the theme's header copy is off.
    "navbar_persistent": [],
    "home_page_in_toc": True,
    "show_navbar_depth": 1,
    "show_toc_level": 2,
    "sidebar_includehidden": False,
    "navigation_with_keys": True,
}
myst_heading_anchors = 2
# Every notebook is committed with the outputs of a fresh-kernel run, and the
# published site renders those outputs only. A standalone build of this
# collection follows the same policy; re-execution is a separate CI gate.
nb_execution_mode = "off"
nb_execution_timeout = 600
nb_execution_raise_on_error = True
nb_merge_streams = True
nb_output_stderr = "remove"


def _markdown_companions(source_root: Path) -> list[str]:
    """Markdown files that share their stem with an executed notebook.

    A page that holds code is written as Markdown and published as the executed
    notebook beside it; the Markdown companion would create a duplicate document
    name.
    """
    return [
        path.relative_to(source_root).as_posix()
        for path in sorted(source_root.rglob("*.md"))
        if path.with_suffix(".ipynb").is_file()
    ]


exclude_patterns = ["**/.ipynb_checkpoints/**", "**/_runs/**"]
exclude_patterns += _markdown_companions(Path(__file__).resolve().parent)
html_static_path = ["_static"]
html_js_files = ["site.js"]


def _copy_shared_static(app, exception):
    """Keep standalone tutorial builds on the main documentation design system."""
    if exception is not None:
        return
    source = Path(__file__).resolve().parents[2] / "docs" / "_static"
    target = Path(app.outdir) / "_static"
    for source_name, target_name in (("custom.css", "shared.css"), ("site.js", "site.js")):
        shutil.copy2(source / source_name, target / target_name)


def setup(app):
    app.connect("build-finished", _copy_shared_static)
