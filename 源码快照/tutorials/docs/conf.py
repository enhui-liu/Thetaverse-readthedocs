import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "docs"))
from _navigation import NAV_ITEMS

project = "ThetaVerse Tutorials"
author = "ThetaVerse developers"
copyright = "2026, ThetaVerse developers"
language = "en"
extensions = ["myst_nb"]
root_doc = "index"
html_theme = "sphinx_book_theme"
html_title = "ThetaVerse Tutorials — dev"
html_favicon = "_static/favicon.png"
templates_path = ["_templates"]
html_css_files = ["custom.css"]
html_context = {
    "thetaverse_nav": NAV_ITEMS,
    "thetaverse_nav_prefix": True,
}
html_theme_options = {
    "repository_url": "https://github.com/PKU-EMBL/ThetaVerse",
    "repository_branch": "dev",
    "path_to_docs": "tutorials/docs",
    "use_repository_button": False,
    "use_edit_page_button": False,
    "use_issues_button": False,
    "navbar_start": ["components/navbar-logo.html"],
    "navbar_center": ["components/navbar-nav.html"],
    "navbar_end": ["components/navbar-install.html", "theme-switcher", "navbar-icon-links"],
    "home_page_in_toc": True,
    "show_navbar_depth": 1,
    "show_toc_level": 2,
    "sidebar_includehidden": False,
    "navigation_with_keys": True,
}
nb_execution_mode = "auto"
nb_execution_timeout = 600
nb_execution_raise_on_error = True
myst_heading_anchors = 2
html_domain_indices = False
exclude_patterns = ["**/.ipynb_checkpoints/**", "data/**"]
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
