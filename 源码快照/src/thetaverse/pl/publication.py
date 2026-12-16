"""Publication-ready plotting section.

This module exposes the shared theme and export contract used by every static
ThetaVerse plot.
"""

from ._palette import (
    PALETTES,
    PHYLUM_COLORS,
    get_palette,
    list_palettes,
    palplot,
    phylum_colors,
)
from ._theme import (
    PlotTheme,
    apply_axes_style,
    get_theme,
    resolve_colors,
    save_figure,
    set_theme,
    style,
    theme_context,
)

__all__ = [
    "PlotTheme",
    "get_theme",
    "set_theme",
    "theme_context",
    "style",
    "resolve_colors",
    "apply_axes_style",
    "save_figure",
    "PALETTES",
    "PHYLUM_COLORS",
    "get_palette",
    "list_palettes",
    "palplot",
    "phylum_colors",
]
