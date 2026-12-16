"""Common, reusable plotting functions: bar, heatmap, stacked, cluster.

Functions are thin wrappers around seaborn/matplotlib and expect tidy
or matrix-like DataFrames. Local imports keep module import-time light.
"""

from __future__ import annotations

import contextlib
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

import pandas as pd

PUBREADY_BAR_COLORS = [
    "#1b9e77",
    "#d95f02",
    "#7570b3",
    "#e7298a",
    "#66a61e",
    "#e6ab02",
    "#a6761d",
    "#666666",
    "#1f78b4",
    "#b2df8a",
]

BAR_COLOR_PALETTE_DICT = {f"Bin{i}": color for i, color in enumerate(PUBREADY_BAR_COLORS, start=1)}

JOURNAL_COLUMN_WIDTHS = {
    "single": 88 / 25.4,
    "double": 180 / 25.4,
}


def _resolve_bar_palette(
    values: Sequence[Any],
    palette_dict: Mapping[Any, str] | None = None,
    palette: Sequence[str] | None = None,
) -> list[str]:
    color_dict = dict(BAR_COLOR_PALETTE_DICT)
    if palette_dict:
        color_dict.update(dict(palette_dict))

    color_cycle = list(palette or PUBREADY_BAR_COLORS)
    if not color_cycle:
        color_cycle = list(PUBREADY_BAR_COLORS)

    resolved: list[str] = []
    for idx, value in enumerate(values):
        resolved.append(color_dict.get(value, color_cycle[idx % len(color_cycle)]))
    return resolved


def _resolve_figsize(figsize, width_preset: str | None):
    if width_preset is None:
        return figsize

    width = JOURNAL_COLUMN_WIDTHS.get(width_preset.lower())
    if width is None:
        raise ValueError("width_preset must be 'single' or 'double'")

    aspect = figsize[1] / figsize[0] if figsize[0] else 0.6
    return (width, width * aspect)


def _standard_error_interval(values) -> tuple[float, float]:
    try:
        import numpy as np
    except Exception as exc:
        raise RuntimeError("standard error bars require numpy") from exc

    arr = np.asarray(list(values), dtype=float)
    arr = arr[~np.isnan(arr)]
    if arr.size == 0:
        return (0.0, 0.0)
    mean = float(arr.mean())
    if arr.size == 1:
        return (mean, mean)
    se = float(arr.std(ddof=1) / np.sqrt(arr.size))
    return (mean - se, mean + se)


def _format_bar_label(value: float, value_format: str | None = None) -> str:
    if value_format:
        return value_format.format(value)
    if abs(value - round(value)) < 1e-8:
        return f"{value:.0f}"
    return f"{value:.2f}"


def _annotate_bar_values(ax, value_format: str | None = None, padding: float = 3.0) -> None:
    for container in ax.containers:
        labels = []
        for bar in container:
            height = bar.get_height()
            labels.append(_format_bar_label(height, value_format) if pd.notna(height) else "")
        ax.bar_label(container, labels=labels, padding=padding, fontsize=9)


def _add_significance_annotations(
    ax, categories: Sequence[Any], annotations: Sequence[Mapping[str, Any]]
) -> None:
    if not annotations:
        return

    positions = {category: idx for idx, category in enumerate(categories)}
    current_ymax = ax.get_ylim()[1]
    step = max(current_ymax * 0.05, 0.1)

    for idx, annotation in enumerate(annotations):
        x1 = annotation.get("x1")
        x2 = annotation.get("x2")
        label = annotation.get("label", "ns")
        if x1 is None or x2 is None:
            continue

        left = positions.get(x1, x1 if isinstance(x1, int) else None)
        right = positions.get(x2, x2 if isinstance(x2, int) else None)
        if left is None or right is None:
            continue

        y = float(annotation.get("y", current_ymax + step * (idx + 1)))
        h = float(annotation.get("h", step * 0.35))
        ax.plot(
            [left, left, right, right],
            [y, y + h, y + h, y],
            color="black",
            linewidth=1.0,
            clip_on=False,
        )
        ax.text((left + right) / 2, y + h, str(label), ha="center", va="bottom", fontsize=10)

    ax.set_ylim(top=max(ax.get_ylim()[1], current_ymax + step * (len(annotations) + 2)))


def _save_publication_figure(fig, out_file: str, dpi: int = 300) -> None:
    suffix = Path(out_file).suffix.lower()
    if suffix not in {".pdf", ".svg", ".png"}:
        raise ValueError("out_file must end with .pdf, .svg, or .png")

    save_kwargs: dict[str, Any] = {"bbox_inches": "tight"}
    if suffix == ".png":
        save_kwargs["dpi"] = dpi
    fig.savefig(out_file, **save_kwargs)


def _coerce_numeric_matrix(counts: pd.DataFrame) -> pd.DataFrame:
    numeric = counts.apply(pd.to_numeric, errors="coerce").fillna(0)
    return numeric.astype(float)


def _resolve_annotation_frame(
    annotations: Any | None,
    labels: pd.Index,
) -> pd.DataFrame | None:
    if annotations is None:
        return None
    if isinstance(annotations, pd.DataFrame):
        frame = annotations.copy()
    elif isinstance(annotations, pd.Series):
        frame = annotations.to_frame()
    elif isinstance(annotations, Mapping):
        frame = pd.Series(dict(annotations)).to_frame(name="annotation")
    else:
        raise TypeError("annotations must be a pandas Series, DataFrame, or mapping")

    aligned = frame.reindex(labels)
    if aligned.columns.empty:
        aligned.columns = ["annotation"]
    return aligned


def _auto_category_palette(values: Sequence[Any]) -> dict[Any, str]:
    try:
        import seaborn as sns
    except Exception as exc:
        raise RuntimeError("annotation color generation requires seaborn") from exc

    unique_values = [
        value for value in pd.unique(pd.Series(values, dtype="object")) if pd.notna(value)
    ]
    if not unique_values:
        return {}

    colors = sns.color_palette("Set2", n_colors=max(len(unique_values), 3)).as_hex()
    return {value: colors[idx % len(colors)] for idx, value in enumerate(unique_values)}


def _annotation_to_colors(
    annotations: Any | None,
    labels: pd.Index,
    palette_dict: Mapping[Any, str] | None = None,
    taxonomy_colors: bool = False,
) -> pd.DataFrame | None:
    frame = _resolve_annotation_frame(annotations, labels)
    if frame is None:
        return None

    palette_lookup = dict(palette_dict or {})
    if taxonomy_colors:
        from thetaverse.pl.base_plot import phylum_to_color

    color_columns = {}
    for column in frame.columns:
        values = frame[column]
        if taxonomy_colors:
            color_columns[column] = values.apply(
                lambda value: phylum_to_color(str(value)) if pd.notna(value) else "#e0e0e0"
            )
            continue

        auto_palette = _auto_category_palette(values.tolist())
        merged_palette = {**auto_palette, **palette_lookup}
        color_columns[column] = (
            values.astype(object)
            .map(merged_palette)
            .where(values.notna(), "#e0e0e0")
            .fillna("#e0e0e0")
        )

    return pd.DataFrame(color_columns, index=frame.index)


def _resolve_heatmap_cmap(cmap: str, zero_color: str = "#f5f5f5"):
    try:
        import matplotlib.pyplot as plt
    except Exception as exc:
        raise RuntimeError("heatmap plotting requires matplotlib") from exc

    cmap_obj = plt.get_cmap(cmap).copy()
    cmap_obj.set_bad(zero_color)
    return cmap_obj


def _style_dendrogram(ax, color: str, linewidth: float) -> None:
    for collection in getattr(ax, "collections", []):
        with contextlib.suppress(Exception):
            collection.set_color(color)
        with contextlib.suppress(Exception):
            collection.set_linewidth(linewidth)
        with contextlib.suppress(Exception):
            collection.set_alpha(0.8)
    for line in getattr(ax, "lines", []):
        line.set_color(color)
        line.set_linewidth(linewidth)
        line.set_alpha(0.8)
    ax.set_facecolor("white")
    ax.tick_params(left=False, bottom=False, labelleft=False, labelbottom=False)
    for spine in ax.spines.values():
        spine.set_visible(False)


def _build_stacked_palette(
    columns: Sequence[Any],
    palette_dict: Mapping[Any, str] | None = None,
    palette: Sequence[str] | None = None,
    others_label: str = "Others",
) -> list[str]:
    try:
        import seaborn as sns
    except Exception as exc:
        raise RuntimeError("stacked plotting requires seaborn") from exc

    resolved_columns = list(columns)
    main_columns = [column for column in resolved_columns if column != others_label]
    color_dict = dict(palette_dict or {})

    if palette is None:
        base_colors = sns.color_palette("Blues", n_colors=max(len(main_columns) + 2, 3)).as_hex()[
            2:
        ]
    else:
        base_colors = list(palette)

    colors: list[str] = []
    for idx, column in enumerate(main_columns):
        colors.append(color_dict.get(column, base_colors[idx % len(base_colors)]))

    if others_label in resolved_columns:
        colors.append(color_dict.get(others_label, "#D9D9D9"))

    return colors


def _resolve_clustermap_clustering(
    metric: str | None,
    method: str | None,
    presence_absence: bool,
) -> tuple[str, str]:
    resolved_metric = metric or ("jaccard" if presence_absence else "braycurtis")
    resolved_method = method or ("complete" if resolved_metric != "euclidean" else "ward")
    if resolved_method == "ward" and resolved_metric != "euclidean":
        raise ValueError(
            "Ward linkage requires metric='euclidean'; use method='complete' for braycurtis/jaccard"
        )
    return resolved_metric, resolved_method


def _should_log_transform(counts: pd.DataFrame, log_transform: bool | None) -> bool:
    if log_transform is not None:
        return bool(log_transform)
    positive_values = counts.where(counts > 0).stack()
    if positive_values.empty:
        return False
    max_value = float(positive_values.max())
    min_value = float(positive_values.min())
    if min_value <= 0:
        return max_value >= 1000
    return max_value >= 1000 and (max_value / min_value) >= 100


def plot_bar(
    df: pd.DataFrame,
    x: str,
    y: str,
    out_file: str | None = None,
    figsize=(8, 4),
    palette_dict: Mapping[Any, str] | None = None,
    palette: Sequence[str] | None = None,
    width_preset: str = "single",
    errorbar: Any | None = None,
    estimator: Any = "mean",
    show_values: bool = False,
    show_legend: bool = True,
    value_format: str | None = None,
    significance_annotations: Sequence[Mapping[str, Any]] | None = None,
    dpi: int = 300,
    xtick_rotation: float | None = None,
    **kwargs,
):
    try:
        import matplotlib.pyplot as plt
        import seaborn as sns
    except Exception as exc:
        raise RuntimeError("plot_bar requires matplotlib and seaborn") from exc

    categories = df[x].drop_duplicates().tolist()
    resolved_figsize = _resolve_figsize(figsize, width_preset)
    resolved_palette = _resolve_bar_palette(categories, palette_dict=palette_dict, palette=palette)
    barplot_errorbar = _standard_error_interval if errorbar == "se" else errorbar
    if xtick_rotation is None:
        max_label_len = max((len(str(label)) for label in categories), default=0)
        xtick_rotation = 45 if len(categories) > 6 or max_label_len > 10 else 0

    from matplotlib import RcParams

    rc_params = RcParams(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.linewidth": 1.2,
            "xtick.direction": "out",
            "ytick.direction": "out",
            "xtick.major.width": 1.1,
            "ytick.major.width": 1.1,
            "xtick.major.size": 4,
            "ytick.major.size": 4,
            "axes.grid": False,
            "figure.dpi": dpi,
            "savefig.dpi": dpi,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )

    with plt.rc_context(rc=rc_params):
        sns.set_theme(style="white", context="paper")
        fig, ax = plt.subplots(figsize=resolved_figsize)
        barplot_kwargs = dict(kwargs)
        if "hue" not in barplot_kwargs:
            barplot_kwargs["hue"] = x
            barplot_kwargs.setdefault("hue_order", categories)
            barplot_kwargs.setdefault("dodge", False)
            barplot_kwargs.setdefault("legend", show_legend)
        sns.barplot(
            data=df,
            x=x,
            y=y,
            ax=ax,
            order=categories,
            palette=resolved_palette,
            estimator=estimator,
            errorbar=barplot_errorbar,
            **barplot_kwargs,
        )
        ax.set_xlabel(x)
        ax.set_ylabel(y)
        ax.grid(False)
        ax.tick_params(axis="both", which="both", direction="out", width=1.1, length=4)
        for side in ("left", "bottom"):
            ax.spines[side].set_linewidth(1.2)
        sns.despine(ax=ax, top=True, right=True)
        plt.setp(
            ax.get_xticklabels(),
            rotation=xtick_rotation,
            ha="right" if xtick_rotation else "center",
        )

        if show_values:
            _annotate_bar_values(ax, value_format=value_format)

        if significance_annotations:
            _add_significance_annotations(ax, categories, significance_annotations)

        if show_legend:
            try:
                import matplotlib.patches as mpatches

                handles, labels = ax.get_legend_handles_labels()
                if not handles:
                    handles = [
                        mpatches.Patch(color=resolved_palette[i], label=str(cat))
                        for i, cat in enumerate(categories)
                    ]
                    labels = [str(cat) for cat in categories]
                ax.legend(
                    handles=handles,
                    labels=labels,
                    title=str(x),
                    bbox_to_anchor=(1.05, 1),
                    loc="upper left",
                    borderaxespad=0.0,
                )
            except Exception:
                pass
        else:
            legend = ax.get_legend()
            if legend is not None:
                legend.remove()

    if out_file:
        _save_publication_figure(fig, out_file, dpi=dpi)
        plt.close(fig)
    return fig


def plot_heatmap(
    counts: pd.DataFrame,
    out_file: str | None = None,
    figsize=(8, 6),
    cmap="RdBu_r",
    width_preset: str = "double",
    z_score: int | None = 0,
    presence_absence: bool = False,
    robust: bool = True,
    zero_color: str = "#EEEEEE",
    row_annotations: Any | None = None,
    row_palette_dict: Mapping[Any, str] | None = None,
    col_annotations: Any | None = None,
    col_palette_dict: Mapping[Any, str] | None = None,
    row_cluster: bool = True,
    col_cluster: bool = True,
    metric: str | None = None,
    method: str | None = None,
    log_transform: bool | None = None,
    cbar_label: str | None = None,
    mask_zeros: bool = True,
    dendrogram_color: str = "#9e9e9e",
    dendrogram_linewidth: float = 0.8,
    dpi: int = 300,
    xtick_rotation: float = 90,
    ytick_rotation: float = 0,
):
    try:
        import matplotlib as mpl
        import seaborn as sns
    except Exception as exc:
        raise RuntimeError("plot_heatmap requires matplotlib and seaborn") from exc

    raw_counts = _coerce_numeric_matrix(counts)
    apply_log_transform = (not presence_absence) and _should_log_transform(
        raw_counts, log_transform
    )
    if apply_log_transform:
        try:
            import numpy as np
        except Exception as exc:
            raise RuntimeError("log-transformed heatmaps require numpy") from exc
        working_counts = raw_counts.apply(lambda column: np.log1p(column))
    else:
        working_counts = raw_counts.copy()

    display_data = (raw_counts > 0).astype(float) if presence_absence else working_counts
    heatmap_z_score = None if presence_absence else z_score
    zero_mask = raw_counts.eq(0) if mask_zeros else None
    resolved_figsize = _resolve_figsize(figsize, width_preset)
    resolved_cmap = _resolve_heatmap_cmap(cmap, zero_color=zero_color)
    resolved_metric, resolved_method = _resolve_clustermap_clustering(
        metric, method, presence_absence
    )
    row_colors = _annotation_to_colors(
        row_annotations,
        raw_counts.index,
        palette_dict=row_palette_dict,
        taxonomy_colors=True,
    )
    col_colors = _annotation_to_colors(
        col_annotations,
        raw_counts.columns,
        palette_dict=col_palette_dict,
        taxonomy_colors=False,
    )

    from matplotlib import RcParams

    rc_params = RcParams(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "figure.dpi": dpi,
            "savefig.dpi": dpi,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )

    with mpl.rc_context(rc=rc_params):
        sns.set_theme(style="white", context="paper")
        # center on 0 when using z-score so 0 maps to the neutral color (white)
        center = 0 if (heatmap_z_score == 0 or not presence_absence) else None
        cg = sns.clustermap(
            display_data,
            figsize=resolved_figsize,
            cmap=resolved_cmap,
            center=center,
            mask=zero_mask,
            row_cluster=row_cluster,
            col_cluster=col_cluster,
            z_score=heatmap_z_score,
            metric=resolved_metric,
            method=resolved_method,
            robust=robust,
            row_colors=row_colors,
            col_colors=col_colors,
            cbar_kws={
                "label": cbar_label
                or (
                    "Presence / Absence"
                    if presence_absence
                    else (
                        "Row Z-score"
                        if heatmap_z_score == 0
                        else ("log1p(Count)" if apply_log_transform else "Count")
                    )
                )
            },
            xticklabels=True,
            yticklabels=True,
            dendrogram_ratio=(0.1, 0.1),
            colors_ratio=(0.02, 0.03),
        )

        cg.ax_heatmap.set_xlabel("Features")
        cg.ax_heatmap.set_ylabel("Bins")
        cg.ax_heatmap.set_facecolor("white")
        cg.ax_heatmap.tick_params(axis="x", rotation=xtick_rotation, labelsize=8)
        cg.ax_heatmap.tick_params(axis="y", rotation=ytick_rotation, labelsize=8)
        for spine in cg.ax_heatmap.spines.values():
            spine.set_visible(False)

        _style_dendrogram(cg.ax_row_dendrogram, dendrogram_color, dendrogram_linewidth)
        _style_dendrogram(cg.ax_col_dendrogram, dendrogram_color, dendrogram_linewidth)

        if getattr(cg, "ax_row_colors", None) is not None:
            cg.ax_row_colors.set_facecolor("white")
            cg.ax_row_colors.tick_params(
                left=False, bottom=False, labelleft=False, labelbottom=False
            )
        if getattr(cg, "ax_col_colors", None) is not None:
            cg.ax_col_colors.set_facecolor("white")
            cg.ax_col_colors.tick_params(
                left=False, bottom=False, labelleft=False, labelbottom=False
            )

    if out_file:
        _save_publication_figure(cg.fig, out_file, dpi=dpi)
        try:
            import matplotlib.pyplot as plt

            plt.close(cg.fig)
        except Exception:
            pass
    return cg


def plot_stacked(
    counts: pd.DataFrame,
    out_file: str | None = None,
    figsize=(10, 6),
    normalize: str | None = "fraction",
    width_preset: str = "double",
    top_n: int = 8,
    others_label: str = "Others",
    drop_zero_rows: bool = True,
    drop_zero_columns: bool = True,
    palette_dict: Mapping[Any, str] | None = None,
    palette: Sequence[str] | None = None,
    show_legend: bool = True,
    dpi: int = 300,
):
    try:
        import matplotlib.pyplot as plt
        from matplotlib.ticker import PercentFormatter
    except Exception as exc:
        raise RuntimeError("plot_stacked requires matplotlib") from exc

    df = _coerce_numeric_matrix(counts)
    if drop_zero_rows:
        df = df.loc[df.sum(axis=1) > 0]
    if drop_zero_columns:
        df = df.loc[:, df.sum(axis=0) > 0]
    if df.empty:
        raise ValueError("plot_stacked received no non-zero rows or columns to plot")

    column_totals = df.sum(axis=0).sort_values(ascending=False)
    if top_n > 0 and len(column_totals) > top_n:
        keep_columns = column_totals.index[:top_n].tolist()
        other_columns = column_totals.index[top_n:].tolist()
        df = df.loc[:, keep_columns].copy()
        df[others_label] = (
            counts.loc[df.index, other_columns]
            .apply(pd.to_numeric, errors="coerce")
            .fillna(0)
            .sum(axis=1)
        )
    else:
        keep_columns = column_totals.index.tolist()
        df = df.loc[:, keep_columns].copy()

    ordered_columns = df.sum(axis=0).sort_values(ascending=False).index.tolist()
    if others_label in ordered_columns:
        ordered_columns = [column for column in ordered_columns if column != others_label] + [
            others_label
        ]
    df = df.loc[:, ordered_columns]

    if normalize == "fraction":
        row_sums = df.sum(axis=1)
        df = df.loc[row_sums > 0]
        row_sums = df.sum(axis=1)
        df = df.div(row_sums, axis=0)

    resolved_figsize = _resolve_figsize(figsize, width_preset)
    resolved_colors = _build_stacked_palette(
        df.columns.tolist(), palette_dict=palette_dict, palette=palette, others_label=others_label
    )
    from matplotlib import RcParams

    rc_params = RcParams(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.linewidth": 1.2,
            "xtick.direction": "out",
            "ytick.direction": "out",
            "xtick.major.width": 1.1,
            "ytick.major.width": 1.1,
            "xtick.major.size": 4,
            "ytick.major.size": 4,
            "axes.grid": False,
            "figure.dpi": dpi,
            "savefig.dpi": dpi,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )

    with plt.rc_context(rc=rc_params):
        fig, ax = plt.subplots(figsize=resolved_figsize)
        df.plot(
            kind="bar",
            stacked=True,
            ax=ax,
            legend=False,
            color=resolved_colors,
            linewidth=0.5,
            edgecolor="white",
            width=0.8,
        )
        ax.grid(False)
        ax.tick_params(axis="both", which="both", direction="out", width=1.1, length=4)
        ax.set_xlabel(df.index.name or "Bin")
        if normalize == "fraction":
            ax.set_ylim(0, 1)
            ax.yaxis.set_major_formatter(PercentFormatter(xmax=1.0, decimals=0))
            ax.set_ylabel("Relative Abundance (%)")
        else:
            ax.set_ylabel("Count")
        for side in ("left", "bottom"):
            ax.spines[side].set_linewidth(1.2)
        try:
            import seaborn as sns

            sns.despine(ax=ax, top=True, right=True)
        except Exception:
            pass

        if show_legend:
            handles, labels = ax.get_legend_handles_labels()
            if not handles:
                import matplotlib.patches as mpatches

                handles = [
                    mpatches.Patch(color=resolved_colors[idx], label=str(label))
                    for idx, label in enumerate(df.columns)
                ]
                labels = [str(label) for label in df.columns]
            ax.legend(
                handles,
                labels,
                loc="upper left",
                bbox_to_anchor=(1.05, 1),
                frameon=False,
                borderaxespad=0.0,
                title="Category",
            )

    if out_file:
        _save_publication_figure(fig, out_file, dpi=dpi)
        plt.close(fig)
    return fig


def plot_clustermap(
    counts: pd.DataFrame,
    out_file: str | None = None,
    figsize=(10, 10),
    cmap="RdBu_r",
    **kwargs,
):
    return plot_heatmap(counts, out_file=out_file, figsize=figsize, cmap=cmap, **kwargs)
