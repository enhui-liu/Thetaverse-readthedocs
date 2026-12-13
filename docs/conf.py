import importlib.util
from pathlib import Path

project = "ThetaVerse Tutorials"
copyright = "2026 EMBL Lab, PKU"
language = "en"
extensions = ["myst_nb"]
root_doc = "index"
html_theme = "alabaster"
html_show_sourcelink = False
nb_execution_mode = "cache" if importlib.util.find_spec("thetaverse") is not None else "off"
nb_execution_cache_path = str(Path(__file__).resolve().parent.parent / ".jupyter_cache")
nb_execution_timeout = 600
nb_execution_raise_on_error = True
myst_heading_anchors = 2
exclude_patterns = [
    "**/.ipynb_checkpoints/**",
    "Plotting/index.md",
    "Metagenome-Workflows/Assembly-and-MAGs/assembly-and-binning.md",
]
templates_path = ["_templates"]
html_static_path = ["_static"]
html_css_files = ["tutorials.css"]
html_favicon = "_static/thetaverse-logo.png"
html_sidebars = {"**": ["navigation.html"]}
html_theme_options = {
    "page_width": "100%",
    "sidebar_width": "280px",
    "fixed_sidebar": True,
    "body_text": "#262324",
    "link": "#651616",
    "link_hover": "#8C2323",
    "sidebar_text": "#4B4244",
    "sidebar_link": "#3D3335",
    "sidebar_link_underscore": "transparent",
    "code_bg": "#F7F1F1",
    "code_text": "#581414",
    "code_hover": "#EFE5E5",
    "anchor": "#D8C6C6",
    "anchor_hover_bg": "#F4EAEA",
    "anchor_hover_fg": "#651616",
    "font_family": "'Inter', -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, 'Helvetica Neue', Arial, sans-serif",
    "head_font_family": "'Source Serif 4', Georgia, 'Times New Roman', serif",
    "code_font_family": "'JetBrains Mono', 'SFMono-Regular', Menlo, Monaco, Consolas, monospace",
    "font_size": "15.5px",
    "show_powered_by": False,
}
