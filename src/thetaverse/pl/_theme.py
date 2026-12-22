"""Shared plotting themes and publication helpers.

The plotting namespace deliberately keeps heavy imports lazy.  A theme is a
small, serialisable description of visual semantics (colours, typography and
output defaults); renderers apply it only when matplotlib is available.  The
    same theme can therefore be reused by static plots, reports and the
    optional interactive backend without making the core package depend on a
    plotting stack.
"""

from __future__ import annotations

from collections.abc import Iterator, Mapping, Sequence
from contextlib import contextmanager
from dataclasses import dataclass, replace
from os import PathLike
from pathlib import Path

from ._palette import SC as _SC_CATEGORICAL
from ._palette import TOL as _TOL_CATEGORICAL

__all__ = [
    "PlotTheme",
    "THEMES",
    "get_theme",
    "set_theme",
    "theme_context",
    "style",
    "resolve_colors",
    "apply_axes_style",
    "save_figure",
]


@dataclass(frozen=True)
class PlotTheme:
    """A lightweight visual theme shared by every ThetaVerse plot.

    ``categorical`` is colour-blind Okabe–Ito on the publication themes.
    ``notebook`` / ``nature`` use longer qualitative families for many-taxon
    figures.  Keeping colours as hex strings makes a theme safe to persist in
    JSON/YAML and usable by non-matplotlib backends later.
    """

    name: str
    categorical: tuple[str, ...]
    sequential: str = "viridis"
    # Keep defaults in Matplotlib's built-in namespace so reports work even
    # when seaborn is not installed.
    diverging: str = "coolwarm"
    font_family: str = "DejaVu Sans"
    base_font_size: float = 10.0
    dpi: int = 300
    grid: bool = False
    axes_facecolor: str = "white"


_DEFAULT_CATEGORICAL = (
    "#0072B2",  # blue
    "#D55E00",  # vermillion
    "#009E73",  # bluish green
    "#CC79A7",  # reddish purple
    "#E69F00",  # orange
    "#56B4E9",  # sky blue
    "#F0E442",  # yellow
    "#000000",  # black
)

_PUBLICATION = PlotTheme(
    name="publication",
    categorical=_DEFAULT_CATEGORICAL,
    sequential="viridis",
    diverging="coolwarm",
    font_family="DejaVu Sans",
    base_font_size=10.0,
    dpi=300,
)

_PRESENTATION = replace(
    _PUBLICATION,
    name="presentation",
    base_font_size=12.0,
    dpi=180,
    grid=True,
)

_COLORBLIND = replace(
    _PUBLICATION,
    name="colorblind",
    categorical=_DEFAULT_CATEGORICAL,
)

# Longer qualitative family for notebooks / many-taxon composition. Publication
# and colorblind stay on Okabe–Ito so gallery contrast evidence is unchanged.
_NOTEBOOK = replace(
    _PUBLICATION,
    name="notebook",
    categorical=_SC_CATEGORICAL,
    base_font_size=11.0,
    dpi=150,
    grid=True,
)

_NATURE = replace(
    _PUBLICATION,
    name="nature",
    categorical=_TOL_CATEGORICAL,
    sequential="YlGnBu",
    diverging="RdBu",
)

THEMES: Mapping[str, PlotTheme] = {
    "publication": _PUBLICATION,
    "default": _PUBLICATION,
    "presentation": _PRESENTATION,
    "colorblind": _COLORBLIND,
    "notebook": _NOTEBOOK,
    "nature": _NATURE,
}

_ACTIVE_THEME = "publication"


def get_theme(theme: str | PlotTheme | None = None) -> PlotTheme:
    """Return a named theme, the active theme, or a supplied theme object."""
    if theme is None:
        return THEMES[_ACTIVE_THEME]
    if isinstance(theme, PlotTheme):
        return theme
    try:
        return THEMES[str(theme).lower()]
    except KeyError as exc:
        available = ", ".join(sorted(THEMES))
        raise ValueError(f"Unknown theme {theme!r}; choose from {available}") from exc


def set_theme(theme: str | PlotTheme = "publication") -> PlotTheme:
    """Set and return the process-wide active theme.

    Plot functions also accept ``theme=`` or can be wrapped in
    :func:`theme_context` when global state is undesirable.
    """
    global _ACTIVE_THEME, THEMES
    resolved = get_theme(theme)
    if isinstance(theme, PlotTheme):
        # Registering an object by name makes subsequent ``get_theme`` calls
        # deterministic while retaining a concise public API.
        THEMES = {**THEMES, resolved.name: resolved}
    _ACTIVE_THEME = resolved.name
    return resolved


@contextmanager
def theme_context(theme: str | PlotTheme) -> Iterator[PlotTheme]:
    """Temporarily activate a theme and restore the previous one on exit."""
    global _ACTIVE_THEME
    previous = _ACTIVE_THEME
    resolved = set_theme(theme)
    try:
        yield resolved
    finally:
        _ACTIVE_THEME = previous


def style(theme: str | PlotTheme | None = "notebook") -> PlotTheme:
    """Apply a theme to matplotlib rcParams.

    ``theme=None`` reapplies the active theme. Requires ``thetaverse[plot]``.
    Publication defaults are unchanged until this helper is called.
    """
    from ..core.lazy import require

    resolved = get_theme() if theme is None else set_theme(theme)
    mpl = require("matplotlib", purpose="to apply a plotting style")
    mpl.rcParams.update(
        {
            "font.family": resolved.font_family,
            "font.size": resolved.base_font_size,
            "axes.titlesize": resolved.base_font_size + 1,
            "axes.labelsize": resolved.base_font_size,
            "figure.dpi": resolved.dpi,
            "savefig.dpi": resolved.dpi,
            "axes.facecolor": resolved.axes_facecolor,
            "axes.grid": resolved.grid,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    return resolved


def resolve_colors(
    values: Sequence[object],
    *,
    palette: str | Sequence[str] | Mapping[object, str] | None = None,
    theme: str | PlotTheme | None = None,
) -> list[str]:
    """Resolve one deterministic colour per value.

    A mapping is honoured exactly; a sequence cycles; a matplotlib/seaborn
    palette name is sampled lazily.  Missing categories never fail a plot.
    """
    resolved_theme = get_theme(theme)
    unique = list(dict.fromkeys(value for value in values if value is not None))
    if isinstance(palette, Mapping):
        return [
            str(palette.get(value, resolved_theme.categorical[i % len(resolved_theme.categorical)]))
            for i, value in enumerate(values)
        ]
    if isinstance(palette, str):
        try:
            from ._palette import get_palette

            colours = list(get_palette(palette, n=max(len(unique), 1)))
        except ValueError:
            try:
                import seaborn as sns

                colours = list(sns.color_palette(palette, n_colors=max(len(unique), 1)).as_hex())
            except Exception:
                colours = list(resolved_theme.categorical)
    elif palette is None:
        colours = list(resolved_theme.categorical)
    else:
        colours = [str(value) for value in palette]
    if not colours:
        colours = list(resolved_theme.categorical)
    lookup = {value: colours[i % len(colours)] for i, value in enumerate(unique)}
    return [lookup.get(value, colours[i % len(colours)]) for i, value in enumerate(values)]


def apply_axes_style(ax, *, theme: str | PlotTheme | None = None) -> None:
    """Apply consistent, publication-safe styling to a matplotlib axes."""
    resolved = get_theme(theme)
    ax.set_facecolor(resolved.axes_facecolor)
    ax.tick_params(direction="out", width=0.8, length=3.5, labelsize=resolved.base_font_size - 1)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_linewidth(0.8)
    if resolved.grid:
        ax.grid(True, axis="y", linewidth=0.5, alpha=0.25)
    else:
        ax.grid(False)


def save_figure(
    fig,
    path: str | PathLike[str],
    *,
    dpi: int | None = None,
    transparent: bool = False,
) -> Path:
    """Save a figure in a validated publication-friendly format."""
    destination = Path(path).expanduser()
    allowed = {".png", ".pdf", ".svg", ".jpg", ".jpeg", ".webp"}
    if destination.suffix.lower() not in allowed:
        raise ValueError(f"Figure output must use one of {sorted(allowed)}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    kwargs = {"bbox_inches": "tight", "transparent": transparent}
    suffix = destination.suffix.lower()
    if suffix in {".png", ".jpg", ".jpeg", ".webp"}:
        kwargs["dpi"] = dpi or get_theme().dpi
    fig.savefig(destination, **kwargs)
    return destination
