"""Specialized visualization helpers (only Sankey implemented).

This module provides a single `sankey_plot` function for drawing
Sankey diagrams from a DataFrame of flows.
"""

from __future__ import annotations

from typing import Any

import pandas as pd


def sankey_plot(
    flows: pd.DataFrame,
    source_col: str,
    target_col: str,
    value_col: str,
    out_file: str | None = None,
) -> Any:
    """Draw a simple Sankey diagram from `flows`.

    Parameters
    ----------
    flows : pandas.DataFrame
        DataFrame with columns for `source_col`, `target_col`, `value_col`.
    source_col : str
        Name of the source column.
    target_col : str
        Name of the target column.
    value_col : str
        Name of the numeric value column.
    out_file : str, optional
        Path to save the figure (PNG/SVG supported).

    Notes
    -----
    This uses matplotlib's `Sankey` for a lightweight rendering. For
    complex Sankey diagrams consider using `plotly` or `holoviews`.
    """
    try:
        import matplotlib.pyplot as plt
        from matplotlib.sankey import Sankey
    except Exception as exc:
        raise RuntimeError("sankey_plot requires matplotlib with Sankey support") from exc

    if value_col not in flows.columns:
        raise ValueError(f"value_col '{value_col}' not found in flows DataFrame")

    fig = plt.figure(figsize=(10, 5))
    ax = fig.add_subplot(1, 1, 1)
    sankey = Sankey(ax=ax, unit=None)

    # Group flows by (source, target) and sum values to simplify diagram
    grouped = flows.groupby([source_col, target_col])[value_col].sum().reset_index()

    # Add each grouped flow as a pair of flows (out, in).
    # Note: matplotlib Sankey is limited; this loop attempts to add
    # simple two-legged flows. For many nodes, the result may be cluttered.
    for _, r in grouped.iterrows():
        try:
            val = float(r[value_col])
        except Exception:
            continue
        # Add a flow and its counterpart to represent transfer
        sankey.add(
            flows=[val, -val], labels=[str(r[source_col]), str(r[target_col])], orientations=[0, 0]
        )

    sankey.finish()
    if out_file:
        fig.savefig(out_file, bbox_inches="tight")
        plt.close(fig)
    return fig


__all__ = ["sankey_plot"]
