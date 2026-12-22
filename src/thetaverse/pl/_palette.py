"""Named palettes for microbial composition and group plots.

Publication figures keep the colour-blind Okabe–Ito defaults. These longer
qualitative families exist for notebooks and many-taxon stacked bars. Sources
are public scientific palettes: Okabe–Ito, Paul Tol, and Matplotlib
``tab20`` / ``tab20b``.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

__all__ = [
    "PALETTES",
    "PHYLUM_COLORS",
    "get_palette",
    "list_palettes",
    "palplot",
    "phylum_colors",
]

# Okabe–Ito (Wong 2011); also the publication-theme categorical default.
OKABE: tuple[str, ...] = (
    "#0072B2",
    "#D55E00",
    "#009E73",
    "#CC79A7",
    "#E69F00",
    "#56B4E9",
    "#F0E442",
    "#000000",
)

# Matplotlib tab20 then tab20b — enough distinct hues for a typical top-N bar.
SC: tuple[str, ...] = (
    "#1f77b4",
    "#ff7f0e",
    "#2ca02c",
    "#d62728",
    "#9467bd",
    "#8c564b",
    "#e377c2",
    "#7f7f7f",
    "#bcbd22",
    "#17becf",
    "#aec7e8",
    "#ffbb78",
    "#98df8a",
    "#ff9896",
    "#c5b0d5",
    "#c49c94",
    "#f7b6d2",
    "#c7c7c7",
    "#dbdb8d",
    "#9edae5",
    "#393b79",
    "#637939",
    "#8c6d31",
    "#843c39",
    "#7b4173",
    "#3182bd",
    "#e6550d",
    "#31a354",
)

# Paul Tol bright / muted (SRON, free for scientific figures).
TOL: tuple[str, ...] = (
    "#4477AA",
    "#EE6677",
    "#228833",
    "#CCBB44",
    "#66CCEE",
    "#AA3377",
    "#BBBBBB",
    "#CC6677",
    "#332288",
    "#117733",
    "#88CCEE",
    "#DDCC77",
)

RED: tuple[str, ...] = (
    "#F4C2C2",
    "#E07A7A",
    "#CB3E35",
    "#A22E2A",
    "#6B1C18",
    "#D3396D",
    "#8B0000",
    "#C23B22",
)

GREEN: tuple[str, ...] = (
    "#C5E1C5",
    "#8FC155",
    "#56AB56",
    "#2D5C33",
    "#6E944A",
    "#1B4332",
    "#95D5B2",
    "#40916C",
)

ORANGE: tuple[str, ...] = (
    "#F6D55C",
    "#EDB732",
    "#D48F3E",
    "#AC8A3E",
    "#7D7237",
    "#E76F51",
    "#F4A261",
    "#BC6C25",
)

BLUE: tuple[str, ...] = (
    "#1F577B",
    "#279AD7",
    "#78C2ED",
    "#01A0A7",
    "#4C78A8",
    "#3E8CB1",
    "#265B58",
    "#4CC9F0",
)

PURPLE: tuple[str, ...] = (
    "#5E4D9A",
    "#823D86",
    "#A56BA7",
    "#C5A6CC",
    "#7B4173",
    "#9467BD",
    "#6A4C93",
    "#C77DFF",
)

# Distinct colours for common GTDB / NCBI phylum labels. Unknown names fall
# back to ``sc`` via :func:`phylum_colors`.
PHYLUM_COLORS: Mapping[str, str] = {
    "Bacillota": "#0072B2",
    "Firmicutes": "#0072B2",
    "Bacteroidota": "#D55E00",
    "Bacteroidetes": "#D55E00",
    "Pseudomonadota": "#009E73",
    "Proteobacteria": "#009E73",
    "Actinomycetota": "#CC79A7",
    "Actinobacteria": "#CC79A7",
    "Campylobacterota": "#E69F00",
    "Verrucomicrobiota": "#56B4E9",
    "Fusobacteriota": "#F0E442",
    "Cyanobacteriota": "#332288",
    "Spirochaetota": "#AA3377",
    "Desulfobacterota": "#117733",
    "Thermodesulfobacteriota": "#88CCEE",
    "Planctomycetota": "#CCBB44",
    "Chloroflexota": "#EE6677",
    "Acidobacteriota": "#8c564b",
    "Unclassified": "#BDBDBD",
    "Other": "#BDBDBD",
}

PALETTE_56: tuple[str, ...] = SC + TOL + RED[:8] + GREEN[:8]

PALETTES: Mapping[str, tuple[str, ...]] = {
    "okabe": OKABE,
    "colorblind": OKABE,
    "sc": SC,
    "palette_28": SC,
    "palette_56": PALETTE_56,
    "tol": TOL,
    "nature": TOL,
    "red": RED,
    "green": GREEN,
    "orange": ORANGE,
    "blue": BLUE,
    "purple": PURPLE,
    "phylum": tuple(dict.fromkeys(PHYLUM_COLORS.values())),
}


def list_palettes() -> tuple[str, ...]:
    """Return the names accepted by :func:`get_palette`."""
    return tuple(PALETTES)


def get_palette(name: str, n: int | None = None) -> tuple[str, ...]:
    """Return a named palette, optionally cycled to length ``n``.

    Parameters
    ----------
    name
        Key in :data:`PALETTES` (``sc``, ``okabe``, ``tol``, hue families, …).
    n
        If given, cycle the palette to this many colours. Must be ≥ 1.
    """
    try:
        colours = PALETTES[str(name).lower()]
    except KeyError as exc:
        available = ", ".join(list_palettes())
        raise ValueError(f"Unknown palette {name!r}; choose from {available}") from exc
    if n is None:
        return colours
    if isinstance(n, bool) or not isinstance(n, int) or n < 1:
        raise ValueError("n must be a positive integer")
    return tuple(colours[index % len(colours)] for index in range(n))


def phylum_colors(names: Sequence[object]) -> list[str]:
    """Map phylum labels to stable colours, falling back to :data:`SC`.

    Known GTDB/NCBI synonyms share a colour. ``Other`` / ``Unclassified`` are
    grey. Unknown labels cycle the ``sc`` palette in first-seen order so a
    stacked bar stays deterministic without claiming a taxonomy colour standard.
    """
    fallback: dict[str, str] = {}
    resolved: list[str] = []
    for raw in names:
        label = "Unclassified" if raw is None else str(raw)
        if label in PHYLUM_COLORS:
            resolved.append(PHYLUM_COLORS[label])
            continue
        if label not in fallback:
            fallback[label] = SC[len(fallback) % len(SC)]
        resolved.append(fallback[label])
    return resolved


def palplot(
    palette: str | Sequence[str],
    *,
    n: int | None = None,
    ax: Any = None,
):
    """Preview a named or explicit palette as a one-row colour strip.

    Requires ``thetaverse[plot]``. Named palettes are resolved by
    :func:`get_palette`; a sequence of hex strings is drawn as-is.
    """
    from ..core.lazy import require

    matplotlib = require("matplotlib", purpose="to preview palettes")
    if "matplotlib.pyplot" not in __import__("sys").modules:
        matplotlib.use("Agg")
    plt = require("matplotlib.pyplot", purpose="to preview palettes")

    if isinstance(palette, str):
        colours = list(get_palette(palette, n=n))
        title = palette
    else:
        colours = [str(item) for item in palette]
        if n is not None:
            if n < 1:
                raise ValueError("n must be a positive integer")
            colours = [colours[index % len(colours)] for index in range(n)]
        title = f"{len(colours)} colours"
    if not colours:
        raise ValueError("palette is empty")

    if ax is None:
        fig, ax = plt.subplots(figsize=(max(4.0, 0.42 * len(colours)), 0.9))
    else:
        fig = ax.figure
    from matplotlib.patches import Rectangle

    for index, colour in enumerate(colours):
        ax.add_patch(
            Rectangle((index, 0.0), 1.0, 1.0, facecolor=colour, edgecolor="white", linewidth=0.4)
        )
    ax.set_xlim(0, len(colours))
    ax.set_ylim(0, 1)
    ax.set_yticks([])
    ax.set_xticks([])
    ax.set_title(title, fontsize=9)
    for side in ("top", "right", "left", "bottom"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    return ax
