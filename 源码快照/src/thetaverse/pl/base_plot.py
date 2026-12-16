"""Base plotting theme, palettes and helpers for tree and figure styling.

Central place to keep color palettes, theme constants, and helpers used
by visualization modules (e.g. tree drawing). This file intentionally
avoids heavy imports at module import time; functions perform local
imports when required.
"""

from __future__ import annotations

# Phylum-level palette tuned toward muted / pastel publication styling.
TAXONOMY_COLORS: dict[str, str] = {
    "proteobacteria": "#8DA0CB",
    "pseudomonadota": "#8DA0CB",
    "bacteroidota": "#F2B97F",
    "bacteroidetes": "#F2B97F",
    "firmicutes": "#9BC995",
    "firmicutes_a": "#9BC995",
    "firmicutes_b": "#9BC995",
    "bacillota": "#9BC995",
    "actinobacteriota": "#D8A6B1",
    "actinomycetota": "#D8A6B1",
    "cyanobacteriota": "#9BCBC5",
    "verrucomicrobiota": "#C1AED6",
    "planctomycetota": "#C8B39E",
    "desulfobacterota": "#A8B6CC",
    "chloroflexota": "#C7C98D",
    "acidobacteriota": "#C9A2B8",
}

# Sampled palettes for continuous mapping
VIRIDIS_PALETTE: list[str] = [
    "#440154",
    "#482878",
    "#3E4A89",
    "#31688E",
    "#26828E",
    "#1F9E89",
    "#35B779",
    "#6DCD59",
    "#B4DE2C",
    "#FDE725",
]

MAGMA_PALETTE: list[str] = [
    "#000004",
    "#1B0C41",
    "#4A0C6B",
    "#781C6D",
    "#A52C60",
    "#CF4446",
    "#ED6925",
    "#FB9A06",
    "#F7D13D",
    "#FCFDBF",
]

ANI_BLUE_PALETTE: list[str] = [
    "#DCEAF7",
    "#B9D3EE",
    "#8CB9E1",
    "#5E9FD3",
    "#3B82C4",
    "#1F5EA8",
    "#123E7A",
]

ANI_DIVERGING_PALETTE: list[str] = [
    "#2166AC",
    "#67A9CF",
    "#D1E5F0",
    "#F7F7F7",
    "#FDDBC7",
    "#EF8A62",
    "#B2182B",
]


# Identity palette: high-contrast colors used to uniquely mark study bins
IDENTITY_COLORS: list[str] = [
    "#FF6F00",  # vivid orange
    "#D32F2F",  # deep red
    "#E64A19",  # strong orange
    "#F57C00",  # amber
    "#C2185B",  # magenta
    "#7B1FA2",  # purple
    "#1976D2",  # strong blue
    "#00796B",  # teal
    "#388E3C",  # green
    "#AFB42B",  # lime
    "#5D4037",  # brown
    "#455A64",  # slate
    "#000000",  # black
]


def sample_palette(palette: list[str], value: float, vmin: float = 0.0, vmax: float = 1.0) -> str:
    """Sample `palette` (list of hex colors) at a normalized value.

    Linear interpolation between palette entries is used. Returns a hex
    color string.
    """
    try:
        v = float(value)
    except Exception:
        return palette[0] if palette else "#000000"
    if vmax <= vmin:
        return palette[-1]
    t = (v - vmin) / (vmax - vmin)
    t = max(0.0, min(1.0, t))
    n = len(palette)
    if n == 0:
        return "#000000"
    pos = t * (n - 1)
    i = int(pos)
    j = min(n - 1, i + 1)
    if i == j:
        return palette[i]
    frac = pos - i

    def hex_to_rgb(h: str):
        h = h.lstrip("#")
        return tuple(int(h[k : k + 2], 16) for k in (0, 2, 4))

    def rgb_to_hex(rgb):
        return "#{:02x}{:02x}{:02x}".format(*tuple(int(max(0, min(255, round(x)))) for x in rgb))

    c1 = hex_to_rgb(palette[i])
    c2 = hex_to_rgb(palette[j])
    interp = tuple(c1[k] + (c2[k] - c1[k]) * frac for k in range(3))
    return rgb_to_hex(interp)


def phylum_to_color(phylum: str) -> str:
    """Map a (possibly empty) phylum name to a color from the taxonomy palette."""
    if not phylum:
        return "#d9d9d9"
    key = phylum.lower()
    for k, v in TAXONOMY_COLORS.items():
        if key.startswith(k):
            return v
    return "#d9d9d9"


def lighten_color(color: str, factor: float = 0.5) -> str:
    """Return a lighter version of ``color`` by mixing with white.

    ``factor`` in [0,1]: 0 -> original color, 1 -> white.
    """
    color = color.lstrip("#")
    if len(color) != 6:
        return color if color.startswith("#") else f"#{color}"
    r = int(color[0:2], 16)
    g = int(color[2:4], 16)
    b = int(color[4:6], 16)
    r = int(r + (255 - r) * factor)
    g = int(g + (255 - g) * factor)
    b = int(b + (255 - b) * factor)
    return f"#{r:02x}{g:02x}{b:02x}"


def make_tree_style(
    circular: bool = False, arc_start: float = -180, arc_span: float = 360
) -> object:
    """Create and return an ete3.TreeStyle configured with our defaults.

    Import of ete3 happens inside the function so this module can be
    imported in environments where ete3 may be unavailable until render
    time.
    """
    try:
        from ete3 import TreeStyle  # type: ignore
    except Exception:
        raise

    ts = TreeStyle()
    ts.show_leaf_name = False
    ts.show_scale = True
    if circular:
        ts.mode = "c"
        ts.arc_start = arc_start
        ts.arc_span = arc_span
        try:
            # Use a closed circle by default (no root opening)
            ts.root_opening_factor = 0
            ts.min_leaf_separation = 6
            ts.node_spacing = 10
        except Exception:
            pass
    else:
        try:
            ts.branch_vertical_margin = 8
            ts.node_spacing = 10
        except Exception:
            pass

    # default margins (consistent across tree plots)
    ts.margin_top = 30
    ts.margin_bottom = 30
    ts.margin_left = 30
    ts.margin_right = 30

    try:
        ts.draw_guiding_lines = True
        ts.guiding_lines_type = 2
        ts.guiding_lines_color = "#eeeeee"
        ts.draw_aligned_faces_as_table = True
    except Exception:
        pass

    return ts
