"""Plots for the downstream analysis results.

Matplotlib is imported inside each function rather than at module scope, so
that importing this module — or the whole ``thetaverse.pl`` namespace — costs
nothing until a figure is actually drawn.

Every function accepts ``ax`` to draw into an existing axes, and ``save`` to
write the figure straight to a file. The first argument is dual-accept: pass a
:class:`~thetaverse.core.ThetaData` or an AnnData (when
``thetaverse[scverse]`` is installed), matching ``pp`` / ``tl``.
"""

from __future__ import annotations

import os
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any, Literal

import numpy as np
import pandas as pd

from ..core import keys as K
from ..core._bridge import ThetaDataLike, accepts_anndata
from ..core.exceptions import ValidationError
from ..core.lazy import require
from ..core.logging import get_logger
from ._theme import PlotTheme, apply_axes_style, get_theme, resolve_colors

__all__ = [
    "plot_alpha_diversity",
    "plot_beta_group_significance",
    "plot_beta_rarefaction",
    "plot_core_metrics",
    "plot_core_metrics_phylogenetic",
    "plot_ordination",
    "plot_ordination_biplot",
    "plot_pca_variance_ratio",
    "plot_pca_loadings",
    "plot_volcano",
    "plot_ancom",
    "plot_ancombc",
    "plot_structural_zeros",
    "plot_dirmult_ttest",
    "plot_dirmult_lme",
    "plot_hurdle_components",
    "plot_cooccurrence_network",
    "plot_ranked_features",
    "plot_abundance_bar",
    "plot_distance_heatmap",
    "plot_rarefaction",
]

_logger = get_logger("pl")


def _pyplot():
    """Import ``matplotlib.pyplot`` with a non-interactive backend."""
    matplotlib = require("matplotlib", purpose="to render plots")
    # Force Agg before pyplot is first imported, so plotting works over SSH and
    # in containers with no display.
    if "matplotlib.pyplot" not in __import__("sys").modules:
        matplotlib.use("Agg")
    return require("matplotlib.pyplot", purpose="to render plots")


def _finish(
    fig,
    ax,
    save: str | os.PathLike[str] | None,
    dpi: int,
    tight: bool = True,
    theme: str | PlotTheme | None = None,
):
    """Apply layout, optionally save, and return the axes."""
    if theme is not None:
        axes = ax.flat if isinstance(ax, np.ndarray) else (ax,)
        for axis in axes:
            apply_axes_style(axis, theme=theme)
    if tight:
        fig.tight_layout()
    if save is not None:
        destination = Path(save).expanduser()
        destination.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(destination, dpi=dpi, bbox_inches="tight")
        _logger.info("wrote %s", destination)
    return ax


def _ordination_component_indices(
    components: Any,
    *,
    available: int,
) -> tuple[int, ...]:
    """Validate the shared 2D/3D ordination component selection contract."""
    if not isinstance(components, (tuple, list)) or len(components) not in {2, 3}:
        raise ValidationError(
            "components must contain exactly two or three zero-based integer indices"
        )
    if any(
        isinstance(index, (bool, np.bool_))
        or not isinstance(index, (int, np.integer))
        or int(index) < 0
        for index in components
    ):
        raise ValidationError(
            "components must contain exactly two or three zero-based integer indices"
        )
    selected = tuple(int(index) for index in components)
    if len(set(selected)) != len(selected):
        raise ValidationError("components must select distinct ordination axes")
    if max(selected) >= available:
        raise ValidationError(
            f"ordination has {available} component(s); cannot plot components {selected}"
        )
    return selected


def _ordination_group_geometry(
    points: np.ndarray,
    *,
    ellipse: str,
    level: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float] | None:
    """Return centroid/eigendecomposition/radius for a valid group envelope."""
    dimensions = points.shape[1]
    if len(points) < dimensions + 1:
        return None
    covariance = np.cov(points, rowvar=False)
    if covariance.shape != (dimensions, dimensions) or not np.isfinite(covariance).all():
        return None
    eigenvalues, eigenvectors = np.linalg.eigh(covariance)
    if np.any(eigenvalues <= 0.0):
        return None
    order = np.argsort(eigenvalues)[::-1]
    eigenvalues = eigenvalues[order]
    eigenvectors = eigenvectors[:, order]
    if ellipse == "sd":
        radius = 1.0
    else:
        from scipy.stats import chi2

        radius = float(np.sqrt(chi2.ppf(level, df=dimensions)))
    return points.mean(axis=0), eigenvalues, eigenvectors, radius


def _ordination_biplot_vectors(
    tdata: ThetaDataLike,
    *,
    key: str,
    biplot_key: str,
    components: Any,
    top_n: int,
    label_key: str | None,
    arrow_scale: float | None,
) -> tuple[pd.DataFrame, tuple[int, ...], float]:
    """Select and scale feature vectors identically for both plot backends."""
    if key not in tdata.obsm:
        raise KeyError(f"No ordination coordinates in obsm[{key!r}]")
    if biplot_key not in tdata.varm:
        raise KeyError(
            f"No feature projection in varm[{biplot_key!r}]. Run ordination.pcoa_biplot first."
        )
    coordinates = tdata.obsm[key]
    if not isinstance(coordinates, pd.DataFrame) or coordinates.shape[1] == 0:
        raise ValidationError(f"obsm[{key!r}] must be a non-empty DataFrame")
    selected = _ordination_component_indices(components, available=coordinates.shape[1])
    component_names = [coordinates.columns[index] for index in selected]
    scores = tdata.varm[biplot_key]
    if not isinstance(scores, pd.DataFrame):
        raise ValidationError(f"varm[{biplot_key!r}] must be a DataFrame")
    if not scores.index.equals(tdata.var_names):
        raise ValidationError(
            f"varm[{biplot_key!r}] feature labels must match tdata.var_names exactly"
        )
    missing = [name for name in component_names if name not in scores.columns]
    if missing:
        raise ValidationError(
            f"varm[{biplot_key!r}] is missing selected component column(s): {missing}"
        )
    if (
        isinstance(top_n, (bool, np.bool_))
        or not isinstance(top_n, (int, np.integer))
        or int(top_n) < 1
    ):
        raise ValidationError("top_n must be a positive integer")
    if arrow_scale is not None:
        if isinstance(arrow_scale, (bool, np.bool_)) or not isinstance(
            arrow_scale, (int, float, np.integer, np.floating)
        ):
            raise ValidationError("arrow_scale must be a positive finite number or None")
        arrow_scale = float(arrow_scale)
        if not np.isfinite(arrow_scale) or arrow_scale <= 0.0:
            raise ValidationError("arrow_scale must be a positive finite number or None")

    try:
        vector_values = scores.loc[:, component_names].to_numpy(dtype=float, copy=True)
        sample_values = coordinates.iloc[:, list(selected)].to_numpy(dtype=float, copy=False)
    except (TypeError, ValueError) as exc:
        raise ValidationError("ordination coordinates and biplot scores must be numeric") from exc
    finite = np.isfinite(vector_values).all(axis=1)
    norms = np.linalg.norm(vector_values, axis=1)
    usable = finite & (norms > 0.0)
    if not usable.any():
        raise ValidationError(
            f"varm[{biplot_key!r}] has no finite non-zero vectors for {component_names}"
        )
    table = pd.DataFrame(
        vector_values[usable],
        index=scores.index[usable],
        columns=[str(name) for name in component_names],
    )
    table["score_norm"] = norms[usable]
    table["feature_id"] = table.index.astype(str)
    table = table.sort_values(
        ["score_norm", "feature_id"], ascending=[False, True], kind="stable"
    ).head(int(top_n))
    if label_key is None:
        table["label"] = table["feature_id"]
    else:
        if not isinstance(label_key, str) or not label_key.strip():
            raise ValidationError("label_key must be a non-empty string or None")
        if label_key not in tdata.var.columns:
            raise KeyError(f"label_key {label_key!r} is not in tdata.var")
        labels = tdata.var.loc[table.index, label_key]
        table["label"] = labels.where(labels.notna(), table["feature_id"]).astype(str)

    if not np.isfinite(sample_values).all():
        raise ValidationError(f"obsm[{key!r}] must contain finite coordinates")
    if arrow_scale is None:
        sample_radius = float(np.linalg.norm(sample_values, axis=1).max(initial=0.0))
        feature_radius = float(table["score_norm"].max())
        if sample_radius <= 0.0 or feature_radius <= 0.0:
            raise ValidationError(
                "automatic biplot scaling needs non-zero sample and feature vectors"
            )
        resolved_scale = 0.75 * sample_radius / feature_radius
    else:
        resolved_scale = arrow_scale
    table.loc[:, [str(name) for name in component_names]] *= resolved_scale
    return table, selected, float(resolved_scale)


@accepts_anndata
def plot_alpha_diversity(
    tdata: ThetaDataLike,
    *,
    metric: str | list[str] | None = None,
    group_key: str | None = None,
    key: str = K.ALPHA_DIVERSITY,
    significance_key: str | None = K.ALPHA_GROUP_SIGNIFICANCE,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int = 200,
    palette: list[str] | None = None,
    theme: str | PlotTheme | None = None,
):
    """Plot alpha diversity, as a box plot by group or a bar per sample.

    Parameters
    ----------
    tdata
        :class:`~thetaverse.core.ThetaData` or AnnData carrying an
        alpha-diversity table in ``uns[key]``. Run
        :func:`~thetaverse.diversity.alpha_diversity` first.
    metric
        Which metric(s) to draw. Defaults to every column in the table.
    group_key
        Column in ``obs`` to group samples by. Without it, each sample gets its
        own bar.
    key
        Key in ``tdata.uns`` holding the table.
    significance_key
        Optional ``uns`` key written by
        :func:`~thetaverse.diversity.alpha_group_significance`. When its metric and
        grouping match the plot, the global test and p-value are added to the
        title. Pass ``None`` to suppress the annotation.
    ax
        Existing axes to draw into. Only honoured for a single metric.
    save
        Path to write the figure to.
    dpi
        Resolution for the saved figure.
    palette
        Colours cycled across groups.

    Returns
    -------
    matplotlib axes, or an array of them when several metrics are drawn.

    Raises
    ------
    KeyError
        If no alpha-diversity table is present.
    """
    plt = _pyplot()

    if key not in tdata.uns:
        raise KeyError(
            f"No alpha-diversity table in uns[{key!r}]. Run diversity.alpha_diversity first."
        )
    table = tdata.uns[key]
    if not isinstance(table, pd.DataFrame):  # pragma: no cover - defensive
        raise ValidationError(f"uns[{key!r}] is not a DataFrame")

    metrics = [metric] if isinstance(metric, str) else list(metric or table.columns)
    missing = [m for m in metrics if m not in table.columns]
    if missing:
        raise KeyError(f"Metric(s) {missing} not in uns[{key!r}]. Available: {list(table.columns)}")

    significance: pd.DataFrame | None = None
    if significance_key is not None and significance_key in tdata.uns:
        candidate = tdata.uns[significance_key]
        if not isinstance(candidate, pd.DataFrame):
            raise ValidationError(f"uns[{significance_key!r}] is not a DataFrame")
        required = {"comparison", "metric", "group_key", "method", "pvalue"}
        if not required <= set(candidate.columns):
            missing_columns = sorted(required - set(candidate.columns))
            raise ValidationError(
                f"uns[{significance_key!r}] is missing columns: {missing_columns}"
            )
        significance = candidate

    if ax is not None and len(metrics) == 1:
        fig = ax.figure
        axes = [ax]
    else:
        fig, created = plt.subplots(1, len(metrics), figsize=(4.5 * len(metrics), 4.2))
        axes = list(np.atleast_1d(created))

    colours = palette or list(get_theme(theme).categorical)

    for axis, name in zip(axes, metrics):
        values = table[name]
        if group_key and group_key in tdata.obs.columns:
            groups = tdata.obs.loc[values.index, group_key]
            levels = list(groups.dropna().unique())
            data = [values[groups == lvl].dropna().to_numpy() for lvl in levels]
            boxes = axis.boxplot(
                data, patch_artist=True, widths=0.6, tick_labels=[str(lvl) for lvl in levels]
            )
            for patch, colour in zip(boxes["boxes"], colours * len(levels)):
                patch.set_facecolor(colour)
                patch.set_alpha(0.65)
            for median in boxes["medians"]:
                median.set_color("black")
            # Overlay the individual samples: a box plot of six points hides
            # more than it shows.
            for position, group_values in enumerate(data, start=1):
                jitter = np.random.default_rng(0).normal(0, 0.05, size=len(group_values))
                axis.plot(
                    position + jitter, group_values, "o", color="black", markersize=3, alpha=0.6
                )
            axis.set_xlabel(group_key)
        else:
            axis.bar(range(len(values)), values.to_numpy(), color=colours[0])
            axis.set_xticks(range(len(values)))
            axis.set_xticklabels([str(i) for i in values.index], rotation=90, fontsize=7)
            axis.set_xlabel("sample")
        axis.set_ylabel(name)
        title = f"{name.capitalize()} diversity"
        if significance is not None and group_key is not None:
            match = significance[
                (significance["comparison"] == "global")
                & (significance["metric"] == name)
                & (significance["group_key"] == group_key)
            ]
            if not match.empty:
                row = match.iloc[0]
                title += f"\n{row['method']} p={float(row['pvalue']):.3g}"
        axis.set_title(title)
        axis.spines[["top", "right"]].set_visible(False)

    result = axes[0] if len(axes) == 1 else np.array(axes)
    _finish(fig, result, save, dpi, theme=theme)
    return result


@accepts_anndata
def plot_alpha_group_significance(
    tdata: ThetaDataLike,
    *,
    key: str = K.ALPHA_GROUP_SIGNIFICANCE,
    alpha: float = 0.05,
    order: str = "qvalue",
    max_pairs: int | None = 20,
    show_global: bool = True,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int = 200,
    palette: list[str] | None = None,
    theme: str | PlotTheme | None = None,
):
    """Plot global and pairwise alpha-diversity group-significance evidence.

    The visualizer consumes the tidy table written by
    :func:`~thetaverse.diversity.alpha_group_significance`. Global and pairwise
    effects can use different estimands (for example ``eta_squared`` and
    ``rank_biserial``); when that happens the effect name is retained in each
    y-axis label and the x-axis explicitly says that scales are row-specific.
    Statistical evidence is encoded by line style, marker shape/fill and a
    printed q-value so interpretation does not depend on colour alone.

    Parameters
    ----------
    tdata
        ``ThetaData`` or AnnData carrying the tidy result in ``uns[key]``.
    key
        Result key written by :func:`~thetaverse.diversity.alpha_group_significance`.
    alpha
        Corrected significance threshold used only for presentation markers.
    order
        Pairwise ordering: ``"qvalue"``, ``"effect"`` or ``"input"``.
    max_pairs
        Maximum pairwise rows to display. ``None`` keeps all comparisons.
    show_global
        Include the global result above the pairwise comparisons.
    ax
        Existing matplotlib axes, or ``None`` to create one.
    save, dpi
        Optional output path and resolution.
    palette
        Optional colours for positive and negative effects. The active theme
        supplies colours when omitted.

    Returns
    -------
    matplotlib.axes.Axes
        The rendered evidence plot.
    """
    plt = _pyplot()
    if key not in tdata.uns:
        raise KeyError(
            f"No alpha-group significance table in uns[{key!r}]. "
            "Run diversity.alpha_group_significance first."
        )
    table = tdata.uns[key]
    if not isinstance(table, pd.DataFrame):
        raise ValidationError(f"uns[{key!r}] is not a DataFrame")
    required = {
        "comparison",
        "group_a",
        "group_b",
        "method",
        "effect_size",
        "effect_size_name",
        "pvalue",
        "qvalue",
    }
    missing = sorted(required - set(table.columns))
    if missing:
        raise ValidationError(f"uns[{key!r}] is missing columns: {missing}")
    if isinstance(alpha, bool) or not isinstance(alpha, (int, float)):
        raise ValidationError("alpha must be a finite number in (0, 1]")
    alpha_value = float(alpha)
    if not np.isfinite(alpha_value) or not 0 < alpha_value <= 1:
        raise ValidationError("alpha must be a finite number in (0, 1]")
    if order not in {"qvalue", "effect", "input"}:
        raise ValidationError("order must be 'qvalue', 'effect' or 'input'")
    if max_pairs is not None and (
        isinstance(max_pairs, bool)
        or not isinstance(max_pairs, (int, np.integer))
        or int(max_pairs) < 1
    ):
        raise ValidationError("max_pairs must be an integer >= 1 or None")
    if max_pairs is not None:
        max_pairs = int(max_pairs)

    frame = table.copy()
    comparisons = frame["comparison"].astype(str)
    unknown = sorted(set(comparisons) - {"global", "pairwise"})
    if unknown:
        raise ValidationError(f"comparison contains unsupported values: {unknown}")
    methods = frame["method"].dropna().astype(str).unique().tolist()
    if not methods:
        raise ValidationError("alpha-group significance plot requires method labels")
    for column in ("effect_size", "pvalue", "qvalue"):
        frame[column] = pd.to_numeric(frame[column], errors="coerce")
    if not np.isfinite(frame["effect_size"].to_numpy(dtype=float)).all():
        raise ValidationError("effect_size must contain finite values")
    for column in ("pvalue", "qvalue"):
        values = frame[column].to_numpy(dtype=float)
        finite = np.isfinite(values)
        if ((values[finite] < 0) | (values[finite] > 1)).any():
            raise ValidationError(f"{column} must contain values between zero and one")

    global_rows = frame[comparisons == "global"]
    if len(global_rows) > 1:
        raise ValidationError("alpha-group significance table contains multiple global rows")
    pairwise = frame[comparisons == "pairwise"].copy()
    if pairwise[["group_a", "group_b"]].isna().any(axis=None):
        raise ValidationError("pairwise rows require both group_a and group_b labels")
    if order == "qvalue":
        pairwise = pairwise.assign(_missing_q=pairwise["qvalue"].isna()).sort_values(
            ["_missing_q", "qvalue", "effect_size"],
            ascending=[True, True, False],
            kind="stable",
        )
    elif order == "effect":
        pairwise = pairwise.assign(_abs_effect=pairwise["effect_size"].abs()).sort_values(
            ["_abs_effect", "qvalue"], ascending=[False, True], kind="stable"
        )
    if max_pairs is not None:
        pairwise = pairwise.head(max_pairs)

    selected: list[pd.DataFrame] = []
    if show_global and not global_rows.empty:
        selected.append(global_rows)
    if not pairwise.empty:
        selected.append(pairwise)
    if not selected:
        raise ValidationError("no global or pairwise alpha-group comparisons remain to plot")
    plotted = pd.concat(selected, axis=0)
    effect_names = plotted["effect_size_name"].dropna().astype(str).unique().tolist()
    mixed_effect_scales = len(effect_names) > 1
    labels = []
    for row in plotted.itertuples():
        label = "global" if str(row.comparison) == "global" else f"{row.group_a} vs {row.group_b}"
        if mixed_effect_scales:
            label += f" [{row.effect_size_name}]"
        labels.append(label)

    if ax is None:
        height = max(3.4, 1.6 + 0.52 * len(plotted))
        fig, ax = plt.subplots(figsize=(7.2, height))
    else:
        fig = ax.figure
    effects = plotted["effect_size"].to_numpy(dtype=float)
    qvalues = plotted["qvalue"].to_numpy(dtype=float)
    significant = np.isfinite(qvalues) & (qvalues < alpha_value)
    positions = np.arange(len(plotted), dtype=float)
    colours = list(palette or get_theme(theme).categorical)
    if not colours:
        raise ValidationError("palette must contain at least one colour")
    positive = colours[0]
    negative = colours[1 % len(colours)]

    for position, effect, is_significant, comparison, qvalue in zip(
        positions,
        effects,
        significant,
        plotted["comparison"].astype(str),
        qvalues,
        strict=True,
    ):
        colour = positive if effect >= 0 else negative
        ax.hlines(
            position,
            min(0.0, effect),
            max(0.0, effect),
            color=colour,
            linewidth=2.2 if is_significant else 1.4,
            linestyle="-" if is_significant else ":",
            alpha=0.9,
            zorder=2,
        )
        marker = "s" if comparison == "global" else ("o" if is_significant else "D")
        ax.scatter(
            [effect],
            [position],
            s=68 if comparison == "global" else 48,
            marker=marker,
            facecolor=colour if is_significant or comparison == "global" else "white",
            edgecolor=colour,
            linewidth=1.3,
            zorder=3,
        )
        q_label = "q=NA" if not np.isfinite(qvalue) else f"q={qvalue:.3g}"
        ax.annotate(
            q_label,
            (effect, position),
            xytext=(6 if effect >= 0 else -6, 0),
            textcoords="offset points",
            ha="left" if effect >= 0 else "right",
            va="center",
            fontsize=8,
        )

    ax.axvline(0.0, color="0.35", linewidth=0.9, linestyle="--", zorder=1)
    ax.set_yticks(positions)
    ax.set_yticklabels(labels)
    ax.invert_yaxis()
    ax.set_xlabel(effect_names[0] if len(effect_names) == 1 else "effect size (row-specific scale)")
    metric_names = plotted.get("metric", pd.Series(dtype=object)).dropna().astype(str).unique()
    metric_label = metric_names[0] if len(metric_names) == 1 else "alpha diversity"
    title = f"Alpha-group significance · {metric_label}"
    if show_global and not global_rows.empty:
        global_row = global_rows.iloc[0]
        global_p = float(global_row["pvalue"])
        p_label = "NA" if not np.isfinite(global_p) else f"{global_p:.3g}"
        title += f"\nglobal {global_row['method']!s} p={p_label}; filled markers q<{alpha_value:g}"
    else:
        title += f"\nfilled markers q<{alpha_value:g}"
    ax.set_title(title)
    ax.spines[["top", "right"]].set_visible(False)
    _finish(fig, ax, save, dpi, theme=theme)
    return ax


@accepts_anndata
def plot_beta_group_significance(
    tdata: ThetaDataLike,
    *,
    key: str = K.BETA_GROUP_SIGNIFICANCE,
    alpha: float = 0.05,
    order: str = "qvalue",
    max_pairs: int | None = 20,
    show_global: bool = True,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int = 200,
    palette: list[str] | None = None,
    theme: str | PlotTheme | None = None,
):
    """Plot global and pairwise beta-diversity group-significance evidence.

    The visualizer consumes the tidy table written by
    :func:`~thetaverse.diversity.beta_group_significance`. Effect direction is encoded
    by horizontal position, statistical evidence by marker fill and shape, and
    every displayed row retains a numeric q-value label. This keeps the plot
    interpretable without relying on colour alone.

    Parameters
    ----------
    tdata
        ``ThetaData`` or AnnData carrying the tidy result in ``uns[key]``.
    key
        Result key written by :func:`~thetaverse.diversity.beta_group_significance`.
    alpha
        Corrected significance threshold used only for presentation markers.
    order
        Pairwise ordering: ``"qvalue"``, ``"effect"`` or ``"input"``.
    max_pairs
        Maximum pairwise rows to display. ``None`` keeps all comparisons.
    show_global
        Include the global result above the pairwise comparisons.
    ax
        Existing matplotlib axes, or ``None`` to create one.
    save, dpi
        Optional output path and resolution.
    palette
        Optional colours for positive and negative effects. The first colour
        is used for non-negative effects and the second for negative effects;
        the active theme supplies both when omitted.

    Returns
    -------
    matplotlib.axes.Axes
        The rendered evidence plot.
    """
    plt = _pyplot()
    if key not in tdata.uns:
        raise KeyError(
            f"No beta-group significance table in uns[{key!r}]. "
            "Run diversity.beta_group_significance first."
        )
    table = tdata.uns[key]
    if not isinstance(table, pd.DataFrame):
        raise ValidationError(f"uns[{key!r}] is not a DataFrame")
    required = {
        "comparison",
        "group_a",
        "group_b",
        "method",
        "effect_size",
        "effect_size_name",
        "pvalue",
        "qvalue",
    }
    missing = sorted(required - set(table.columns))
    if missing:
        raise ValidationError(f"uns[{key!r}] is missing columns: {missing}")
    if isinstance(alpha, bool) or not isinstance(alpha, (int, float)):
        raise ValidationError("alpha must be a finite number in (0, 1]")
    alpha_value = float(alpha)
    if not np.isfinite(alpha_value) or not 0 < alpha_value <= 1:
        raise ValidationError("alpha must be a finite number in (0, 1]")
    if order not in {"qvalue", "effect", "input"}:
        raise ValidationError("order must be 'qvalue', 'effect' or 'input'")
    if max_pairs is not None and (
        isinstance(max_pairs, bool)
        or not isinstance(max_pairs, (int, np.integer))
        or int(max_pairs) < 1
    ):
        raise ValidationError("max_pairs must be an integer >= 1 or None")
    if max_pairs is not None:
        max_pairs = int(max_pairs)

    frame = table.copy()
    comparisons = frame["comparison"].astype(str)
    unknown = sorted(set(comparisons) - {"global", "pairwise"})
    if unknown:
        raise ValidationError(f"comparison contains unsupported values: {unknown}")
    methods = frame["method"].dropna().astype(str).unique().tolist()
    if len(methods) != 1:
        raise ValidationError("beta-group significance plot requires exactly one method")
    for column in ("effect_size", "pvalue", "qvalue"):
        frame[column] = pd.to_numeric(frame[column], errors="coerce")
    if not np.isfinite(frame["effect_size"].to_numpy(dtype=float)).all():
        raise ValidationError("effect_size must contain finite values")
    for column in ("pvalue", "qvalue"):
        values = frame[column].to_numpy(dtype=float)
        finite = np.isfinite(values)
        if ((values[finite] < 0) | (values[finite] > 1)).any():
            raise ValidationError(f"{column} must contain values between zero and one")

    global_rows = frame[comparisons == "global"]
    if len(global_rows) > 1:
        raise ValidationError("beta-group significance table contains multiple global rows")
    pairwise = frame[comparisons == "pairwise"].copy()
    if pairwise[["group_a", "group_b"]].isna().any(axis=None):
        raise ValidationError("pairwise rows require both group_a and group_b labels")
    if order == "qvalue":
        pairwise = pairwise.assign(_missing_q=pairwise["qvalue"].isna()).sort_values(
            ["_missing_q", "qvalue", "effect_size"],
            ascending=[True, True, False],
            kind="stable",
        )
    elif order == "effect":
        pairwise = pairwise.assign(_abs_effect=pairwise["effect_size"].abs()).sort_values(
            ["_abs_effect", "qvalue"], ascending=[False, True], kind="stable"
        )
    if max_pairs is not None:
        pairwise = pairwise.head(max_pairs)

    selected: list[pd.DataFrame] = []
    if show_global and not global_rows.empty:
        selected.append(global_rows)
    if not pairwise.empty:
        selected.append(pairwise)
    if not selected:
        raise ValidationError("no global or pairwise beta-group comparisons remain to plot")
    plotted = pd.concat(selected, axis=0)
    labels = [
        "global" if str(row.comparison) == "global" else f"{row.group_a} vs {row.group_b}"
        for row in plotted.itertuples()
    ]

    if ax is None:
        height = max(3.4, 1.6 + 0.52 * len(plotted))
        fig, ax = plt.subplots(figsize=(7.2, height))
    else:
        fig = ax.figure
    effects = plotted["effect_size"].to_numpy(dtype=float)
    qvalues = plotted["qvalue"].to_numpy(dtype=float)
    significant = np.isfinite(qvalues) & (qvalues < alpha_value)
    positions = np.arange(len(plotted), dtype=float)
    colours = list(palette or get_theme(theme).categorical)
    if not colours:
        raise ValidationError("palette must contain at least one colour")
    positive = colours[0]
    negative = colours[1 % len(colours)]

    for position, effect, is_significant, comparison, qvalue in zip(
        positions,
        effects,
        significant,
        plotted["comparison"].astype(str),
        qvalues,
        strict=True,
    ):
        colour = positive if effect >= 0 else negative
        ax.hlines(
            position,
            min(0.0, effect),
            max(0.0, effect),
            color=colour,
            linewidth=2.2 if is_significant else 1.4,
            linestyle="-" if is_significant else ":",
            alpha=0.9,
            zorder=2,
        )
        marker = "s" if comparison == "global" else ("o" if is_significant else "D")
        ax.scatter(
            [effect],
            [position],
            s=68 if comparison == "global" else 48,
            marker=marker,
            facecolor=colour if is_significant or comparison == "global" else "white",
            edgecolor=colour,
            linewidth=1.3,
            zorder=3,
        )
        q_label = "q=NA" if not np.isfinite(qvalue) else f"q={qvalue:.3g}"
        ax.annotate(
            q_label,
            (effect, position),
            xytext=(6 if effect >= 0 else -6, 0),
            textcoords="offset points",
            ha="left" if effect >= 0 else "right",
            va="center",
            fontsize=8,
        )

    ax.axvline(0.0, color="0.35", linewidth=0.9, linestyle="--", zorder=1)
    ax.set_yticks(positions)
    ax.set_yticklabels(labels)
    ax.invert_yaxis()
    effect_names = plotted["effect_size_name"].dropna().astype(str).unique().tolist()
    ax.set_xlabel(effect_names[0] if len(effect_names) == 1 else "effect size")
    method = methods[0].upper()
    title = f"Beta-group significance · {method}"
    if "tested_term" in plotted.columns:
        terms = plotted["tested_term"].dropna().astype(str).unique().tolist()
        if len(terms) == 1:
            title += f" · {terms[0]}"
    if show_global and not global_rows.empty:
        global_p = float(global_rows.iloc[0]["pvalue"])
        p_label = "NA" if not np.isfinite(global_p) else f"{global_p:.3g}"
        title += f"\nglobal p={p_label}; filled markers q<{alpha_value:g}"
    else:
        title += f"\nfilled markers q<{alpha_value:g}"
    ax.set_title(title)
    ax.spines[["top", "right"]].set_visible(False)
    _finish(fig, ax, save, dpi, theme=theme)
    return ax


@accepts_anndata
def plot_core_metrics(
    tdata: ThetaDataLike,
    *,
    key: str = K.CORE_METRICS,
    alpha_metrics: str | list[str] | None = None,
    beta_metrics: str | list[str] | None = None,
    group_key: str | None = None,
    color: str | None = None,
    components: tuple[int, int] = (0, 1),
    max_columns: int = 3,
    point_size: float = 60.0,
    label_samples: bool = False,
    palette: list[str] | None = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int = 200,
    theme: str | PlotTheme | None = None,
):
    """Render a multi-panel overview of a :func:`thetaverse.diversity.core_metrics` run.

    The plot is driven by the JSON-friendly manifest stored in
    ``uns[key]``. One panel is drawn for each selected alpha metric and one
    PCoA panel for each selected beta distance, so the figure remains aligned
    with the exact analysis keys rather than guessing which results happen to
    be present. Alpha panels use grouped box plots when ``group_key`` is
    supplied; ordinations use ``color`` (or the same ``group_key`` by
    default). The returned NumPy array of axes can be further styled or
    embedded in a report, and ``save`` writes the complete grid once.

    Parameters
    ----------
    tdata
        ``ThetaData`` or AnnData returned by ``diversity.core_metrics``.
    key
        Manifest key in ``tdata.uns``.
    alpha_metrics, beta_metrics
        Optional subset of manifest selections. Defaults to every metric
        recorded by the analysis.
    group_key
        Optional sample metadata column used for alpha box plots.
    color
        Optional metadata column used to colour PCoA panels. Defaults to
        ``group_key`` when omitted.
    components
        Zero-based PCoA axes to draw.
    max_columns
        Number of panels per row.
    point_size, label_samples, palette, save, dpi, theme
        Styling and export controls shared with the single-panel plotters.

    Returns
    -------
    numpy.ndarray
        Two-dimensional array of matplotlib axes, including hidden unused
        slots when the panel count does not fill the final row.

    Raises
    ------
    KeyError
        If the manifest or one of its declared result keys is missing.
    ValidationError
        If the manifest, metric subset or layout parameters are malformed.
    """
    if key not in tdata.uns:
        raise KeyError(
            f"No core-metrics manifest in uns[{key!r}]. Run diversity.core_metrics first."
        )
    manifest = tdata.uns[key]
    if not isinstance(manifest, Mapping):
        raise ValidationError(f"uns[{key!r}] must be a mapping produced by diversity.core_metrics")

    def selection(value: str | list[str] | None, field: str) -> list[str]:
        stored = manifest.get(field, ())
        selected = (
            [value]
            if isinstance(value, str)
            else list(value)
            if value is not None
            else list(stored)
        )
        if not selected or any(not isinstance(item, str) or not item.strip() for item in selected):
            raise ValidationError(f"{field} must contain at least one non-empty metric name")
        if len(set(selected)) != len(selected):
            raise ValidationError(f"{field} must not contain duplicate metrics")
        missing = [item for item in selected if item not in stored]
        if missing:
            raise KeyError(f"Metric(s) {missing} are not present in uns[{key!r}]")
        return selected

    alpha = selection(alpha_metrics, "alpha_metrics")
    beta = selection(beta_metrics, "beta_metrics")
    alpha_key = manifest.get("alpha_key")
    distance_keys = manifest.get("distance_keys")
    ordination_keys = manifest.get("ordination_keys")
    if (
        not isinstance(alpha_key, str)
        or not isinstance(distance_keys, Mapping)
        or not isinstance(ordination_keys, Mapping)
    ):
        raise ValidationError(
            f"uns[{key!r}] is missing the alpha_key, distance_keys or ordination_keys manifest fields"
        )
    if alpha_key not in tdata.uns:
        raise KeyError(f"Manifest points to missing alpha table uns[{alpha_key!r}]")
    if not isinstance(components, (tuple, list)) or len(components) != 2:
        raise ValidationError("components must contain exactly two non-negative integer indices")
    if any(
        isinstance(index, bool) or not isinstance(index, (int, np.integer)) or index < 0
        for index in components
    ):
        raise ValidationError("components must contain exactly two non-negative integer indices")
    components = (int(components[0]), int(components[1]))
    if (
        isinstance(max_columns, bool)
        or not isinstance(max_columns, (int, np.integer))
        or max_columns < 1
    ):
        raise ValidationError("max_columns must be a positive integer")
    max_columns = int(max_columns)

    panels = len(alpha) + len(beta)
    if panels == 0:  # selection() currently prevents this; keep the contract explicit.
        raise ValidationError("core-metrics overview needs at least one panel")
    plt = _pyplot()
    rows = int(np.ceil(panels / max_columns))
    columns = min(max_columns, panels)
    fig, grid = plt.subplots(rows, columns, figsize=(5.0 * columns, 4.4 * rows), squeeze=False)
    axes = grid.ravel()

    for axis, metric in zip(axes, alpha):
        plot_alpha_diversity(
            tdata,
            metric=metric,
            group_key=group_key,
            key=alpha_key,
            significance_key=None,
            ax=axis,
            palette=palette,
            theme=None,
        )
    colour_key = color or group_key
    for axis, metric in zip(axes[len(alpha) :], beta):
        distance_key = ordination_keys.get(metric)
        if not isinstance(distance_key, str) or distance_key not in tdata.obsm:
            raise KeyError(f"Manifest points to missing PCoA embedding for beta metric {metric!r}")
        plot_ordination(
            tdata,
            key=distance_key,
            components=components,
            color=colour_key,
            significance_key=None,
            ax=axis,
            palette=palette,
            point_size=point_size,
            label_samples=label_samples,
            theme=None,
        )
        axis.set_title(f"PCoA · {metric}")
    for axis in axes[panels:]:
        axis.set_visible(False)
    _finish(fig, grid, save, dpi, theme=theme)
    return grid


@accepts_anndata
def plot_core_metrics_phylogenetic(
    tdata: ThetaDataLike,
    *,
    key: str = K.CORE_METRICS_PHYLOGENETIC,
    alpha_metrics: str | list[str] | None = None,
    beta_metrics: str | list[str] | None = None,
    group_key: str | None = None,
    color: str | None = None,
    components: tuple[int, int] = (0, 1),
    max_columns: int = 3,
    point_size: float = 60.0,
    label_samples: bool = False,
    palette: list[str] | None = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int = 200,
    theme: str | PlotTheme | None = None,
):
    """Render the tree-aware core-metrics overview.

    This is an explicit alias for :func:`plot_core_metrics` with the
    phylogenetic manifest as its default. Keeping a named section makes the
    tree-aware workflow discoverable in the visualizer registry while preserving
    the same manifest-driven panel contract.
    """
    return plot_core_metrics(
        tdata,
        key=key,
        alpha_metrics=alpha_metrics,
        beta_metrics=beta_metrics,
        group_key=group_key,
        color=color,
        components=components,
        max_columns=max_columns,
        point_size=point_size,
        label_samples=label_samples,
        palette=palette,
        save=save,
        dpi=dpi,
        theme=theme,
    )


def _shortest_label(name: object) -> str:
    """Reduce a lineage-style feature name to its last rank for plot labels."""
    text = str(name)
    for separator in (";", "|"):
        if text.count(separator) >= 2:
            tail = text.split(separator)[-1].strip()
            if tail:
                return tail
    return text


def _separate_overlaps(ax: Any, texts: list[Any]) -> None:
    """Push apart labels that still overlap after adjustText.

    Works in display space via real renderer extents, nudging the lower label
    of a colliding pair upward in data coordinates until no pair overlaps.
    """
    figure = ax.figure
    inverse = ax.transData.inverted()
    for _ in range(10):
        figure.canvas.draw()
        renderer = figure.canvas.get_renderer()
        boxes = [artist.get_window_extent(renderer) for artist in texts]
        moved = False
        for a in range(len(texts)):
            for b in range(len(texts)):
                if a == b or not boxes[a].overlaps(boxes[b]):
                    continue
                push = boxes[a].y1 - boxes[b].y0 + 2.0
                low = inverse.transform((0.0, 0.0))
                high = inverse.transform((0.0, push))
                x0, y0 = texts[b].get_position()
                texts[b].set_position((x0, y0 + (high[1] - low[1])))
                moved = True
                break
            if moved:
                break
        if not moved:
            return


def _annotate_scatter_labels(
    ax: Any,
    labels: Sequence[str],
    xs: Any,
    ys: Any,
    *,
    fontsize: float,
    alpha: float,
) -> None:
    """Annotate scatter points without piling labels into one band.

    Uses adjustText when installed; otherwise staggers the vertical offset so
    tied points (equal q-values, clustered samples) do not overprint.
    """
    try:
        from adjustText import adjust_text
    except ImportError:
        adjust_text = None
    if adjust_text is not None:
        texts = [
            ax.annotate(label, (float(x), float(y)), fontsize=fontsize, alpha=alpha)
            for label, x, y in zip(labels, xs, ys, strict=True)
        ]
        try:
            adjust_text(
                texts,
                x=[float(v) for v in xs],
                y=[float(v) for v in ys],
                ax=ax,
                expand=(1.3, 1.6),
                force_text=(0.6, 0.9),
            )
        except Exception:
            for artist in texts:
                artist.remove()
        else:
            _separate_overlaps(ax, texts)
            return
    for index, (label, x, y) in enumerate(zip(labels, xs, ys, strict=True)):
        ax.annotate(
            label,
            (float(x), float(y)),
            fontsize=fontsize,
            alpha=alpha,
            xytext=((4 if index % 2 == 0 else -4), 3 + 11 * (index // 2)),
            textcoords="offset points",
            ha="left" if index % 2 == 0 else "right",
        )


@accepts_anndata
def plot_ordination(
    tdata: ThetaDataLike,
    *,
    key: str = K.PCOA,
    components: tuple[int, ...] = (0, 1),
    color: str | None = None,
    significance_key: str | None = K.BETA_GROUP_SIGNIFICANCE,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int = 200,
    palette: list[str] | None = None,
    point_size: float = 60.0,
    label_samples: bool = False,
    ellipse: Literal["none", "sd", "confidence"] = "none",
    ellipse_level: float = 0.95,
    show_centroids: bool = False,
    theme: str | PlotTheme | None = None,
):
    """Scatter samples in ordination space.

    Parameters
    ----------
    tdata
        :class:`~thetaverse.core.ThetaData` or AnnData carrying coordinates in
        ``obsm[key]``. Run :func:`~thetaverse.ordination.pcoa`,
        :func:`~thetaverse.ordination.pca`, :func:`~thetaverse.ordination.spectral_embedding`
        or :func:`~thetaverse.ordination.umap` first.
    key
        Key in ``tdata.obsm``.
    components
        Zero-based indices of two or three axes to plot. Three components
        create an interactive-style 3D projection in matplotlib.
    color
        Column in ``obs`` to colour points by. Categorical values get a
        discrete legend; numeric values get a colour bar.
    significance_key
        Optional ``uns`` key written by :func:`~thetaverse.diversity.beta_group_significance`.
        When its global row matches ``color``, the test and p-value are added
        to the title. Pass ``None`` to suppress the annotation.
    ax
        Existing axes to draw into.
    save, dpi
        Output path and resolution.
    palette
        Colours cycled across categories.
    point_size
        Marker area.
    label_samples
        Annotate each point with its sample name.
    ellipse
        Optional group spread overlay. ``"sd"`` draws one bivariate standard
        deviation ellipse/ellipsoid; ``"confidence"`` draws a normal-theory
        envelope at ``ellipse_level``. ``"none"`` (the default) adds no
        overlay.
    ellipse_level
        Probability level for a ``"confidence"`` ellipse. This is a visual
        normal-theory guide, not a permutation or bootstrap confidence test.
    show_centroids
        Mark each categorical group's arithmetic centroid with an ``X``.

    Returns
    -------
    matplotlib axes.

    Notes
    -----
    Axis labels include the proportion of variance explained when
    ``uns[f"{key}_variance"]`` is available, which the ``tl`` functions store.
    """
    plt = _pyplot()

    if ellipse not in {"none", "sd", "confidence"}:
        raise ValidationError("ellipse must be 'none', 'sd' or 'confidence'")
    if isinstance(ellipse_level, bool) or not isinstance(
        ellipse_level, (int, float, np.integer, np.floating)
    ):
        raise ValidationError("ellipse_level must be a finite number in (0, 1)")
    ellipse_level = float(ellipse_level)
    if not np.isfinite(ellipse_level) or not 0.0 < ellipse_level < 1.0:
        raise ValidationError("ellipse_level must be a finite number in (0, 1)")
    if not isinstance(show_centroids, (bool, np.bool_)):
        raise ValidationError("show_centroids must be a boolean")
    show_centroids = bool(show_centroids)

    if key not in tdata.obsm:
        raise KeyError(
            f"No ordination {key!r} in obsm. Run ordination.pcoa, ordination.pca, "
            "ordination.spectral_embedding or ordination.umap first. "
            f"Available: {sorted(tdata.obsm)}"
        )
    coordinates = tdata.obsm[key]
    selected = _ordination_component_indices(components, available=coordinates.shape[1])
    x_index, y_index = selected[:2]
    z_index = selected[2] if len(selected) == 3 else None
    x = coordinates.iloc[:, x_index]
    y = coordinates.iloc[:, y_index]
    z = coordinates.iloc[:, z_index] if z_index is not None else None

    if ax is None:
        if z_index is None:
            fig, ax = plt.subplots(figsize=(6.0, 5.2))
        else:
            fig = plt.figure(figsize=(7.2, 6.2))
            ax = fig.add_subplot(111, projection="3d")
    else:
        fig = ax.figure
        is_3d_axis = hasattr(ax, "zaxis")
        if (z_index is not None) != is_3d_axis:
            expected = "3D" if z_index is not None else "2D"
            raise ValidationError(f"components require a {expected} matplotlib axes")

    significance: pd.DataFrame | None = None
    if significance_key is not None and significance_key in tdata.uns:
        candidate = tdata.uns[significance_key]
        if not isinstance(candidate, pd.DataFrame):
            raise ValidationError(f"uns[{significance_key!r}] is not a DataFrame")
        required = {"comparison", "group_key", "method", "pvalue"}
        if not required <= set(candidate.columns):
            missing = sorted(required - set(candidate.columns))
            raise ValidationError(f"uns[{significance_key!r}] is missing columns: {missing}")
        significance = candidate

    categorical_values: pd.Series | None = None
    categorical_colours: list[str] = []
    if color is not None and color not in tdata.obs.columns:
        raise KeyError(f"color {color!r} is not in tdata.obs")
    if color is not None:
        values = tdata.obs.loc[coordinates.index, color]
        if pd.api.types.is_numeric_dtype(values):
            if ellipse != "none" or show_centroids:
                raise ValidationError(
                    "ellipse and show_centroids require a categorical color column"
                )
            scatter_args = (x, y) if z is None else (x, y, z)
            scatter = ax.scatter(
                *scatter_args,
                c=values,
                s=point_size,
                cmap="viridis",
                edgecolor="white",
            )
            fig.colorbar(scatter, ax=ax, label=color, shrink=0.74 if z is not None else 1.0)
        else:
            categorical_values = values
            categorical_colours = palette or list(get_theme(theme).categorical)
            markers = ("o", "s", "^", "D", "P", "X", "v", "<", ">")
            for i, level in enumerate(values.dropna().unique()):
                mask = (values == level).to_numpy()
                scatter_args = (x[mask], y[mask]) if z is None else (x[mask], y[mask], z[mask])
                ax.scatter(
                    *scatter_args,
                    s=point_size,
                    color=categorical_colours[i % len(categorical_colours)],
                    marker=markers[i % len(markers)],
                    label=str(level),
                    edgecolor="white",
                    alpha=0.85,
                )
            ax.legend(title=color, frameon=False, loc="best")
    else:
        if ellipse != "none" or show_centroids:
            raise ValidationError(
                "ellipse and show_centroids require color to name a categorical obs column"
            )
        scatter_args = (x, y) if z is None else (x, y, z)
        ax.scatter(
            *scatter_args,
            s=point_size,
            color="#4C78A8",
            edgecolor="white",
            alpha=0.85,
        )

    if categorical_values is not None and (ellipse != "none" or show_centroids):
        # Draw overlays after points so their outlines remain visible.  The
        # covariance calculation is explicit and bounded to finite points;
        # rank-deficient groups cannot support an ellipse/ellipsoid and are
        # reported rather than silently rendered as a lower-dimensional line.
        valid_ellipse_count = 0
        levels = list(categorical_values.dropna().unique())
        for i, level in enumerate(levels):
            mask = (categorical_values == level).to_numpy()
            coordinate_columns = [
                np.asarray(x[mask], dtype=float),
                np.asarray(y[mask], dtype=float),
            ]
            if z is not None:
                coordinate_columns.append(np.asarray(z[mask], dtype=float))
            points = np.column_stack(coordinate_columns)
            finite = np.isfinite(points).all(axis=1)
            points = points[finite]
            colour = categorical_colours[i % len(categorical_colours)]
            if len(points) and show_centroids:
                centroid = points.mean(axis=0)
                centroid_args = tuple(centroid[:2]) if z is None else tuple(centroid)
                ax.scatter(
                    *centroid_args,
                    marker="X",
                    s=max(point_size * 1.15, 45.0),
                    color=colour,
                    edgecolor="black",
                    linewidth=0.7,
                    zorder=4,
                )
            if ellipse == "none":
                continue
            geometry = _ordination_group_geometry(
                points,
                ellipse=ellipse,
                level=ellipse_level,
            )
            if geometry is None:
                continue
            centroid, eigenvalues, eigenvectors, radius = geometry
            if z is None:
                from matplotlib.patches import Ellipse

                angle = float(np.degrees(np.arctan2(eigenvectors[1, 0], eigenvectors[0, 0])))
                patch = Ellipse(
                    xy=(float(centroid[0]), float(centroid[1])),
                    width=float(2.0 * radius * np.sqrt(eigenvalues[0])),
                    height=float(2.0 * radius * np.sqrt(eigenvalues[1])),
                    angle=angle,
                    facecolor=colour,
                    edgecolor=colour,
                    alpha=0.14,
                    linewidth=1.4,
                    linestyle="--" if ellipse == "confidence" else "-",
                    zorder=1,
                )
                ax.add_patch(patch)
            else:
                longitude, latitude = np.mgrid[0.0 : 2.0 * np.pi : 37j, 0.0 : np.pi : 19j]
                unit = np.stack(
                    [
                        np.cos(longitude) * np.sin(latitude),
                        np.sin(longitude) * np.sin(latitude),
                        np.cos(latitude),
                    ],
                    axis=-1,
                )
                transform = eigenvectors @ np.diag(radius * np.sqrt(eigenvalues))
                surface = unit @ transform.T + centroid
                ax.plot_wireframe(
                    surface[..., 0],
                    surface[..., 1],
                    surface[..., 2],
                    rstride=3,
                    cstride=3,
                    color=colour,
                    linewidth=0.55,
                    alpha=0.32,
                )
            valid_ellipse_count += 1
        if ellipse != "none" and valid_ellipse_count == 0:
            minimum = "four" if z is not None else "three"
            shape = "non-coplanar" if z is not None else "non-collinear"
            raise ValidationError(
                f"ellipse requires at least one categorical group with {minimum} finite, "
                f"{shape} samples"
            )

    if label_samples:
        if z is None:
            _annotate_scatter_labels(
                ax,
                [str(name) for name in coordinates.index],
                x,
                y,
                fontsize=6,
                alpha=0.7,
            )
        else:
            for name, xi, yi, zi in zip(coordinates.index, x, y, z, strict=True):
                ax.text(xi, yi, zi, str(name), fontsize=6, alpha=0.7)

    variance = tdata.uns.get(f"{key}_variance")

    def axis_label(index: int) -> str:
        name = str(coordinates.columns[index])
        if isinstance(variance, pd.Series) and index < len(variance):
            return f"{name} ({variance.iloc[index]:.1%})"
        return name

    ax.set_xlabel(axis_label(x_index))
    ax.set_ylabel(axis_label(y_index))
    if z_index is not None:
        ax.set_zlabel(axis_label(z_index))
    # These acronyms are capitalised a specific way; .upper() would render
    # "pcoa" as "PCOA".
    title = {"pcoa": "PCoA", "pca": "PCA", "umap": "UMAP", "spectral": "Spectral"}.get(
        key.lower(), key
    )
    if ellipse != "none":
        shape_name = "ellipsoids" if z is not None else "ellipses"
        title += f"\n{ellipse} group {shape_name}"
    elif show_centroids:
        title += "\nwith group centroids"
    if significance is not None and color is not None:
        match = significance[
            (significance["comparison"] == "global") & (significance["group_key"] == color)
        ]
        if not match.empty:
            row = match.iloc[0]
            title += f"\n{row['method']} p={float(row['pvalue']):.3g}"
    ax.set_title(title)
    if z is None:
        ax.axhline(0, color="grey", linewidth=0.6, linestyle=":", zorder=0)
        ax.axvline(0, color="grey", linewidth=0.6, linestyle=":", zorder=0)
        ax.spines[["top", "right"]].set_visible(False)
    else:
        ax.view_init(elev=22.0, azim=-56.0)

    _finish(fig, ax, save, dpi, theme=theme)
    return ax


@accepts_anndata
def plot_ordination_biplot(
    tdata: ThetaDataLike,
    *,
    key: str = K.PCOA,
    biplot_key: str = K.PCOA_BIPLOT,
    components: tuple[int, ...] = (0, 1),
    color: str | None = None,
    top_n: int = 10,
    label_key: str | None = None,
    arrow_scale: float | None = None,
    significance_key: str | None = K.BETA_GROUP_SIGNIFICANCE,
    ellipse: Literal["none", "sd", "confidence"] = "none",
    ellipse_level: float = 0.95,
    show_centroids: bool = False,
    point_size: float = 60.0,
    label_samples: bool = False,
    palette: list[str] | None = None,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int = 200,
    theme: str | PlotTheme | None = None,
):
    """Overlay selected feature projections on a stored PCoA ordination.

    The arrows consume ``varm[biplot_key]`` written by
    :func:`thetaverse.ordination.pcoa_biplot`; this renderer never substitutes PCA
    loadings or computes correlations during plotting. Features are ranked by
    vector norm in the selected two- or three-component subspace, then scaled
    together so direction and relative length are retained.

    Parameters
    ----------
    tdata
        ThetaData or AnnData with PCoA sample coordinates and feature scores.
    key, biplot_key
        Keys in ``obsm`` and ``varm`` respectively.
    components
        Two or three distinct zero-based axes, matching :func:`plot_ordination`.
    color
        Optional sample annotation used for colour and marker shapes.
    top_n
        Number of strongest feature vectors to show.
    label_key
        Optional ``var`` annotation used instead of feature IDs for labels.
    arrow_scale
        Common positive vector multiplier. ``None`` fits the longest selected
        vector to 75% of the largest sample radius.
    significance_key, ellipse, ellipse_level, show_centroids
        Optional sample-group evidence and geometry passed to
        :func:`plot_ordination`.
    point_size, label_samples, palette, ax, save, dpi, theme
        Shared ordination styling and export controls.

    Returns
    -------
    matplotlib.axes.Axes
        A 2D or 3D ordination axes with labelled feature vectors.

    Notes
    -----
    Arrow direction is a descriptive projection of the relative-frequency
    feature table. It is not a differential-abundance effect or causal vector.
    """
    vectors, selected, resolved_scale = _ordination_biplot_vectors(
        tdata,
        key=key,
        biplot_key=biplot_key,
        components=components,
        top_n=top_n,
        label_key=label_key,
        arrow_scale=arrow_scale,
    )
    ax = plot_ordination(
        tdata,
        key=key,
        components=selected,
        color=color,
        significance_key=significance_key,
        ax=ax,
        save=None,
        dpi=dpi,
        palette=palette,
        point_size=point_size,
        label_samples=label_samples,
        ellipse=ellipse,
        ellipse_level=ellipse_level,
        show_centroids=show_centroids,
        theme=theme,
    )
    fig = ax.figure
    component_names = [str(tdata.obsm[key].columns[index]) for index in selected]
    arrow_colour = get_theme(theme).categorical[-1]
    is_3d = len(selected) == 3
    for _, row in vectors.iterrows():
        values = [float(row[name]) for name in component_names]
        label = str(row["label"])
        if is_3d:
            ax.quiver(
                0.0,
                0.0,
                0.0,
                values[0],
                values[1],
                values[2],
                color=arrow_colour,
                linewidth=1.15,
                arrow_length_ratio=0.10,
                alpha=0.86,
            )
            ax.text(
                values[0],
                values[1],
                values[2],
                label,
                fontsize=7,
                color=arrow_colour,
            )
        else:
            ax.annotate(
                "",
                xy=(values[0], values[1]),
                xytext=(0.0, 0.0),
                textcoords="data",
                arrowprops={
                    "arrowstyle": "-|>",
                    "color": arrow_colour,
                    "linewidth": 1.15,
                    "alpha": 0.86,
                },
            )
            ax.text(
                values[0],
                values[1],
                label,
                fontsize=7,
                color=arrow_colour,
                ha="left" if values[0] >= 0 else "right",
                va="bottom" if values[1] >= 0 else "top",
            )
    ax.set_title(
        f"{ax.get_title()}\nfeature biplot · top {len(vectors)} · scale {resolved_scale:.3g}"
    )
    _finish(fig, ax, save, dpi, theme=theme)
    return ax


@accepts_anndata
def plot_pca_variance_ratio(
    tdata: ThetaDataLike,
    *,
    key: str = K.PCA,
    n_pcs: int | None = None,
    log: bool = False,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int = 200,
    theme: str | PlotTheme | None = None,
):
    """Plot per-component and cumulative variance explained.

    This section is backed by the explicit variance series persisted by
    :func:`thetaverse.ordination.pca` (and by the PCoA implementation). Bars expose
    the contribution of each retained component while the cumulative line makes
    the dimensionality choice auditable. Zero-variance components remain visible
    rather than being silently dropped.

    Parameters
    ----------
    tdata
        ``ThetaData`` or AnnData carrying ``uns[f"{key}_variance"]``.
    key
        Ordination key whose variance series should be plotted.
    n_pcs
        Number of leading components to show. Defaults to every stored value.
    log
        Use a logarithmic scale for the per-component axis. The cumulative
        axis remains linear so it is still directly interpretable.
    ax, save, dpi, theme
        Existing axes, output path, resolution and shared plot theme.

    Returns
    -------
    matplotlib axes

    Raises
    ------
    KeyError
        If no variance series is stored for ``key``.
    ValidationError
        If the series is malformed or ``n_pcs`` is not a positive integer.
    """
    if isinstance(log, (np.bool_, bool)) is False:
        raise ValidationError("log must be a boolean")
    if n_pcs is not None:
        if isinstance(n_pcs, bool) or not isinstance(n_pcs, (int, np.integer)) or n_pcs < 1:
            raise ValidationError("n_pcs must be a positive integer or None")
        n_pcs = int(n_pcs)

    variance_key = f"{key}_variance"
    if variance_key not in tdata.uns:
        raise KeyError(
            f"No variance series in uns[{variance_key!r}]. Run ordination.pca or ordination.pcoa first."
        )
    stored = tdata.uns[variance_key]
    if isinstance(stored, pd.Series):
        series = stored.copy()
    elif isinstance(stored, (list, tuple, np.ndarray)):
        series = pd.Series(stored, index=[f"PC{i + 1}" for i in range(len(stored))])
    else:
        raise ValidationError(f"uns[{variance_key!r}] must be a pandas Series or numeric sequence")
    if series.empty:
        raise ValidationError(f"uns[{variance_key!r}] must contain at least one component")
    values = pd.to_numeric(series, errors="coerce")
    if not np.isfinite(values.to_numpy(dtype=float)).all():
        raise ValidationError(f"uns[{variance_key!r}] must contain finite numeric values")
    if (values < 0).any() or (values > 1 + 1e-12).any():
        raise ValidationError(f"uns[{variance_key!r}] values must be in [0, 1]")
    if n_pcs is not None:
        if n_pcs > len(values):
            raise ValidationError(
                f"n_pcs={n_pcs} exceeds the {len(values)} stored component(s) in {variance_key!r}"
            )
        values = values.iloc[:n_pcs]

    plt = _pyplot()
    resolved_theme = get_theme(theme)
    if ax is None:
        fig, ax = plt.subplots(figsize=(7.0, 4.6))
    else:
        fig = ax.figure
    positions = np.arange(len(values), dtype=float)
    percentages = values.to_numpy(dtype=float) * 100.0
    cumulative = np.cumsum(percentages)
    bar = ax.bar(
        positions,
        percentages,
        width=0.72,
        color=resolved_theme.categorical[0],
        alpha=0.82,
        edgecolor="white",
        label="individual variance",
    )
    ax.set_xticks(positions, labels=[str(label) for label in values.index])
    ax.set_xlabel("principal component")
    ax.set_ylabel("variance explained (%)")
    if log:
        positive = percentages[percentages > 0]
        if len(positive):
            ax.set_yscale("log")
            ax.set_ylim(bottom=max(float(positive.min()) * 0.5, 1e-6))
    ax2 = ax.twinx()
    ax2.plot(
        positions,
        cumulative,
        color=resolved_theme.categorical[1],
        marker="D",
        markersize=5,
        linewidth=1.8,
        label="cumulative variance",
    )
    ax2.set_ylabel("cumulative variance explained (%)")
    ax2.set_ylim(0.0, max(100.0, float(cumulative[-1]) * 1.08))
    ax2.grid(False)
    handles = [bar, ax2.lines[0]]
    ax.legend(handles, ["individual variance", "cumulative variance"], frameon=False, loc="best")
    title = {"pca": "PCA variance explained", "pcoa": "PCoA variance explained"}.get(
        str(key).lower(), f"{key} variance explained"
    )
    ax.set_title(title)
    ax.spines[["top", "right"]].set_visible(False)
    _finish(fig, ax, save, dpi, theme=theme)
    return ax


@accepts_anndata
def plot_pca_loadings(
    tdata: ThetaDataLike,
    *,
    key: str = K.PCA,
    component: int | str = 0,
    n_top: int = 20,
    label_key: str | None = None,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int = 200,
    theme: str | PlotTheme | None = None,
):
    """Plot the strongest feature loadings for one PCA component.

    The renderer consumes the feature-aligned ``varm[f"{key}_loadings"]``
    table written by :func:`thetaverse.ordination.pca`.  Features are ranked by the
    absolute loading while bar direction retains the sign, making the plot a
    compact, auditable explanation of which taxa/functions drive a component.
    Missing rows are allowed for highly-variable PCA (features excluded from
    the decomposition) and are omitted explicitly rather than imputed.

    Parameters
    ----------
    tdata
        ``ThetaData`` or AnnData carrying PCA loadings in ``varm``.
    key
        Ordination key used by :func:`thetaverse.ordination.pca`.
    component
        Component column name (for example ``"PC1"``) or zero-based integer
        position.
    n_top
        Number of features to display, ranked by absolute loading.
    label_key
        Optional column in ``var`` used for display labels (feature IDs remain
        the aligned index and are shown when the annotation is missing).
    ax, save, dpi, theme
        Existing axes, output path, resolution and shared plot theme.

    Returns
    -------
    matplotlib.axes.Axes

    Raises
    ------
    KeyError
        If the loading table, component or requested label annotation is absent.
    ValidationError
        If the loading table is malformed or ``n_top`` is invalid.
    """
    plt = _pyplot()
    resolved_theme = get_theme(theme)
    if isinstance(n_top, bool) or not isinstance(n_top, (int, np.integer)) or int(n_top) < 1:
        raise ValidationError("n_top must be a positive integer")
    n_top = int(n_top)
    if not isinstance(key, str) or not key.strip():
        raise ValidationError("key must be a non-empty string")
    loading_key = f"{key}_loadings"
    if loading_key not in tdata.varm:
        raise KeyError(f"No feature loadings in varm[{loading_key!r}]. Run ordination.pca first.")
    stored = tdata.varm[loading_key]
    if isinstance(stored, pd.DataFrame):
        loadings = stored.copy()
    else:
        converter = getattr(stored, "to_frame", None)
        loadings = converter() if callable(converter) else pd.DataFrame(stored)
    if not isinstance(loadings, pd.DataFrame) or loadings.ndim != 2:
        raise ValidationError(f"varm[{loading_key!r}] must be a 2-dimensional table")
    if len(loadings.index) != tdata.n_vars or not loadings.index.equals(tdata.var_names):
        raise ValidationError(
            f"varm[{loading_key!r}] feature labels must match tdata.var_names exactly"
        )
    if loadings.shape[1] == 0:
        raise ValidationError(f"varm[{loading_key!r}] has no component columns")
    if isinstance(component, bool):
        raise ValidationError("component must be a non-negative integer or component name")
    if isinstance(component, str):
        if component not in loadings.columns:
            raise KeyError(
                f"Component {component!r} not in varm[{loading_key!r}]. "
                f"Available: {[str(value) for value in loadings.columns]}"
            )
        component_name = component
    elif isinstance(component, (int, np.integer)):
        position = int(component)
        if position < 0 or position >= loadings.shape[1]:
            raise ValidationError(
                f"component index {position} is outside the {loadings.shape[1]} stored component(s)"
            )
        component_name = loadings.columns[position]
    else:
        raise ValidationError("component must be a non-negative integer or component name")
    try:
        values = pd.to_numeric(loadings[component_name], errors="raise").astype(float)
    except (TypeError, ValueError) as exc:
        raise ValidationError(f"varm[{loading_key!r}] component values must be numeric") from exc
    finite = np.isfinite(values.to_numpy(dtype=float))
    if not finite.any():
        raise ValidationError(
            f"varm[{loading_key!r}] component {component_name!r} has no finite values"
        )
    table = pd.DataFrame({"loading": values.loc[finite]}, index=loadings.index[finite])
    if label_key is None:
        table["label"] = table.index.astype(str)
    else:
        if not isinstance(label_key, str) or not label_key.strip():
            raise ValidationError("label_key must be a non-empty string or None")
        if label_key not in tdata.var.columns:
            raise KeyError(f"label_key {label_key!r} is not in tdata.var")
        labels = tdata.var.loc[table.index, label_key]
        table["label"] = labels.where(labels.notna(), table.index).astype(str).to_numpy()
    table["absolute"] = table["loading"].abs()
    table["feature_order"] = table.index.astype(str)
    table = table.sort_values(
        ["absolute", "feature_order"], ascending=[False, True], kind="stable"
    ).head(n_top)
    if table.empty:
        raise ValidationError("No finite feature loadings remain to plot")
    table = table.sort_values(["absolute", "feature_order"], ascending=[True, False], kind="stable")

    if ax is None:
        fig, ax = plt.subplots(figsize=(8.0, max(4.2, 0.34 * len(table) + 2.0)))
    else:
        fig = ax.figure
    positive_colour = resolved_theme.categorical[0]
    negative_colour = resolved_theme.categorical[1 % len(resolved_theme.categorical)]
    bar_colours = [positive_colour if value >= 0 else negative_colour for value in table["loading"]]
    positions = np.arange(len(table), dtype=float)
    bars = ax.barh(
        positions,
        table["loading"].to_numpy(dtype=float),
        color=bar_colours,
        edgecolor="black",
        linewidth=0.35,
    )
    ax.axvline(0.0, color="#555555", linewidth=0.8)
    span = max(float(table["loading"].abs().max()), 1e-12)
    for bar, value in zip(bars, table["loading"].to_numpy(dtype=float), strict=True):
        offset = 0.018 * span if value >= 0 else -0.018 * span
        ax.text(
            value + offset,
            bar.get_y() + bar.get_height() / 2,
            f"{value:.3g}",
            va="center",
            ha="left" if value >= 0 else "right",
            fontsize=7,
        )
    ax.set_yticks(positions, labels=table["label"].tolist())
    ax.set_xlabel(f"loading ({component_name})")
    ax.set_ylabel("feature")
    ax.set_title(f"Top {len(table)} PCA loadings — {component_name}")
    from matplotlib.lines import Line2D

    ax.legend(
        [
            Line2D([0], [0], color=positive_colour, linewidth=6),
            Line2D([0], [0], color=negative_colour, linewidth=6),
        ],
        ["positive loading", "negative loading"],
        frameon=False,
        loc="best",
    )
    ax.spines[["top", "right"]].set_visible(False)
    _finish(fig, ax, save, dpi, theme=theme)
    return ax


@accepts_anndata
def plot_umap(
    tdata: ThetaDataLike,
    *,
    components: tuple[int, int] = (0, 1),
    color: str | None = None,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int = 200,
    palette: list[str] | None = None,
    point_size: float = 60.0,
    label_samples: bool = False,
    theme: str | PlotTheme | None = None,
):
    """Scatter the coordinates produced by :func:`~thetaverse.ordination.umap`.

    This is a convenience spelling for
    ``plot_ordination(tdata, key="umap", ...)``; it keeps the generic ordination
    renderer and its accessibility conventions in one place.
    """
    return plot_ordination(
        tdata,
        key=K.UMAP,
        components=components,
        color=color,
        ax=ax,
        save=save,
        dpi=dpi,
        palette=palette,
        point_size=point_size,
        label_samples=label_samples,
        theme=theme,
    )


@accepts_anndata
def plot_volcano(
    tdata: ThetaDataLike,
    *,
    key: str = K.DIFFERENTIAL_ABUNDANCE,
    alpha: float = 0.05,
    lfc_threshold: float = 1.0,
    label_top: int = 10,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int = 200,
    theme: str | PlotTheme | None = None,
):
    """Volcano plot of differential-abundance results.

    Plots log2 fold change against ``-log10(q)``, so features that are both
    strongly and reliably shifted sit in the upper corners.

    Parameters
    ----------
    tdata
        :class:`~thetaverse.core.ThetaData` or AnnData carrying the result
        table in ``uns[key]``. Run
        :func:`~thetaverse.differential.differential_abundance` or
        :func:`~thetaverse.ml.rank_features_groups` first.
    key
        Key in ``tdata.uns``.
    alpha
        FDR threshold, drawn as a horizontal guide.
    lfc_threshold
        Fold-change magnitude drawn as vertical guides.
    label_top
        Annotate this many of the most significant features.
    ax, save, dpi
        Axes to draw into, output path, and resolution.

    Returns
    -------
    matplotlib axes.
    """
    plt = _pyplot()

    if key not in tdata.uns:
        raise KeyError(
            f"No differential-abundance table in uns[{key!r}]. Run differential.differential_abundance "
            "or ml.rank_features_groups first."
        )
    table = tdata.uns[key]
    required = {"log2_fold_change", "qvalue", "feature"}
    if not required.issubset(table.columns):
        raise ValidationError(
            f"uns[{key!r}] is missing column(s) {sorted(required - set(table.columns))}. "
            "A volcano plot needs a two-group comparison, not a Kruskal-Wallis result."
        )

    frame = table.dropna(subset=["qvalue", "log2_fold_change"]).copy()
    frame["neg_log10_q"] = -np.log10(frame["qvalue"].clip(lower=1e-300))

    if ax is None:
        fig, ax = plt.subplots(figsize=(6.4, 5.4))
    else:
        fig = ax.figure

    significant = (frame["qvalue"] < alpha) & (frame["log2_fold_change"].abs() >= lfc_threshold)
    ax.scatter(
        frame.loc[~significant, "log2_fold_change"],
        frame.loc[~significant, "neg_log10_q"],
        s=18,
        color="#BAB0AC",
        alpha=0.6,
        label="not significant",
    )
    up = significant & (frame["log2_fold_change"] > 0)
    down = significant & (frame["log2_fold_change"] < 0)
    ax.scatter(
        frame.loc[up, "log2_fold_change"],
        frame.loc[up, "neg_log10_q"],
        s=26,
        color="#E45756",
        alpha=0.85,
        label="enriched",
    )
    ax.scatter(
        frame.loc[down, "log2_fold_change"],
        frame.loc[down, "neg_log10_q"],
        s=26,
        color="#4C78A8",
        alpha=0.85,
        label="depleted",
    )

    ax.axhline(-np.log10(alpha), color="grey", linestyle="--", linewidth=0.8)
    for threshold in (-lfc_threshold, lfc_threshold):
        ax.axvline(threshold, color="grey", linestyle="--", linewidth=0.8)

    if label_top > 0:
        top = frame.nsmallest(label_top, "qvalue")
        _annotate_scatter_labels(
            ax,
            [_shortest_label(row["feature"]) for _, row in top.iterrows()],
            top["log2_fold_change"].to_numpy(),
            top["neg_log10_q"].to_numpy(),
            fontsize=7,
            alpha=0.9,
        )

    ax.set_xlabel("log2 fold change")
    ax.set_ylabel("-log10(FDR q-value)")
    ax.set_title(f"Differential abundance ({int(significant.sum())} significant)")
    ax.legend(frameon=False, fontsize=8, loc="best")
    ax.spines[["top", "right"]].set_visible(False)

    _finish(fig, ax, save, dpi, theme=theme)
    return ax


@accepts_anndata
def plot_ancom(
    tdata: ThetaDataLike,
    *,
    key: str = K.ANCOM,
    top_n: int = 20,
    alpha: float = 0.05,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int = 200,
    theme: str | PlotTheme | None = None,
):
    """Plot the largest ANCOM W-statistics with explicit significance marks.

    ``W`` is the number of pairwise log-ratios for which a feature differs
    after within-feature correction. Bars use both colour and hatch so the
    significant/non-significant distinction remains readable without relying
    on colour alone. Run :func:`~thetaverse.differential.ancom` before rendering.
    """
    plt = _pyplot()
    if isinstance(top_n, bool) or not isinstance(top_n, int) or top_n < 1:
        raise ValidationError("top_n must be a positive integer")
    if isinstance(alpha, bool) or not isinstance(alpha, (int, float)):
        raise ValidationError("alpha must be a finite number in (0, 1]")
    alpha_value = float(alpha)
    if not np.isfinite(alpha_value) or not 0 < alpha_value <= 1:
        raise ValidationError("alpha must be a finite number in (0, 1]")
    if key not in tdata.uns:
        raise KeyError(f"No ANCOM table in uns[{key!r}]. Run differential.ancom first.")
    table = tdata.uns[key]
    if not isinstance(table, pd.DataFrame):
        raise ValidationError(f"uns[{key!r}] is {type(table).__name__}, expected a DataFrame")
    required = {"feature", "W"}
    if not required.issubset(table.columns):
        raise ValidationError(
            f"uns[{key!r}] is missing column(s) {sorted(required - set(table.columns))}; "
            "expected an ANCOM result table"
        )
    frame = table.copy()
    significance_column = "significant" if "significant" in frame.columns else "Signif"
    if significance_column not in frame.columns:
        raise ValidationError(f"uns[{key!r}] must contain 'significant' or 'Signif'")
    frame["W"] = pd.to_numeric(frame["W"], errors="coerce")
    frame = (
        frame.dropna(subset=["W"])
        .sort_values(["W", "feature"], ascending=[False, True], kind="stable")
        .head(top_n)
    )
    if frame.empty:
        raise ValidationError("ANCOM result has no finite W-statistics to plot")
    frame = frame.iloc[::-1]
    if ax is None:
        fig, ax = plt.subplots(figsize=(7.2, max(3.2, 0.30 * len(frame) + 1.6)))
    else:
        fig = ax.figure
    significant = frame[significance_column].astype(bool).to_numpy()
    colors = np.where(significant, "#4C78A8", "#BAB0AC")
    bars = ax.barh(frame["feature"].astype(str), frame["W"], color=colors, alpha=0.88)
    for bar, is_significant in zip(bars, significant, strict=True):
        if is_significant:
            bar.set_hatch("//")
            bar.set_edgecolor("#1F3A5F")
            bar.set_linewidth(0.7)
    ax.set_xlabel("ANCOM W statistic (# significant log-ratios)")
    ax.set_ylabel("Feature")
    ax.set_title(f"ANCOM differential abundance ({int(significant.sum())} significant shown)")
    from matplotlib.patches import Patch

    ax.legend(
        handles=[
            Patch(
                facecolor="#4C78A8",
                edgecolor="#1F3A5F",
                hatch="//",
                label=f"significant (α ≤ {alpha_value:g})",
            ),
            Patch(facecolor="#BAB0AC", label="not significant"),
        ],
        frameon=False,
        fontsize=8,
        loc="best",
    )
    ax.spines[["top", "right"]].set_visible(False)
    _finish(fig, ax, save, dpi, theme=theme)
    return ax


@accepts_anndata
def plot_ancombc(
    tdata: ThetaDataLike,
    *,
    key: str = K.ANCOMBC,
    term: str | None = None,
    top_n: int = 30,
    alpha: float = 0.05,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int = 200,
    theme: str | PlotTheme | None = None,
):
    """Plot ANCOM-BC effect sizes and corrected evidence.

    Points show the bias-corrected log2 fold change against ``-log10(q)``.
    Formula terms use both colour and marker shape; a black edge marks rows
    passing ``alpha`` so significance remains readable in grayscale. Run
    :func:`~thetaverse.differential.ancombc` before rendering.
    """
    plt = _pyplot()
    if isinstance(top_n, bool) or not isinstance(top_n, int) or top_n < 1:
        raise ValidationError("top_n must be a positive integer")
    if isinstance(alpha, bool) or not isinstance(alpha, (int, float)):
        raise ValidationError("alpha must be a finite number in (0, 1]")
    alpha_value = float(alpha)
    if not np.isfinite(alpha_value) or not 0 < alpha_value <= 1:
        raise ValidationError("alpha must be a finite number in (0, 1]")
    if key not in tdata.uns:
        raise KeyError(f"No ANCOM-BC table in uns[{key!r}]. Run differential.ancombc first.")
    table = tdata.uns[key]
    if not isinstance(table, pd.DataFrame):
        raise ValidationError(f"uns[{key!r}] is {type(table).__name__}, expected a DataFrame")
    required = {"feature", "covariate", "log2_fold_change", "qvalue"}
    if not required.issubset(table.columns):
        raise ValidationError(
            f"uns[{key!r}] is missing column(s) {sorted(required - set(table.columns))}; "
            "expected a normalized ANCOM-BC result table"
        )
    frame = table.copy()
    if term is not None:
        if not isinstance(term, str) or not term.strip():
            raise ValidationError("term must be a non-empty covariate name or None")
        frame = frame.loc[frame["covariate"].astype(str) == term].copy()
    frame["log2_fold_change"] = pd.to_numeric(frame["log2_fold_change"], errors="coerce")
    frame["qvalue"] = pd.to_numeric(frame["qvalue"], errors="coerce")
    frame = frame.dropna(subset=["log2_fold_change", "qvalue"])
    if frame.empty:
        raise ValidationError("ANCOM-BC result has no finite effect/q-value rows to plot")
    frame["neg_log10_q"] = -np.log10(frame["qvalue"].clip(lower=1e-300))
    frame = frame.sort_values(
        ["qvalue", "log2_fold_change", "feature"],
        ascending=[True, False, True],
        kind="stable",
    ).head(top_n)
    if ax is None:
        fig, ax = plt.subplots(figsize=(7.0, 5.4))
    else:
        fig = ax.figure
    colours = list(get_theme(theme).categorical)
    markers = ("o", "s", "^", "D", "P", "X", "v", "<", ">")
    levels = list(dict.fromkeys(frame["covariate"].astype(str)))
    significant_column = "significant" if "significant" in frame.columns else "Signif"
    if significant_column in frame.columns:
        significant = frame[significant_column].astype(bool).to_numpy()
    else:
        significant = frame["qvalue"].to_numpy() <= alpha_value
    for index, level in enumerate(levels):
        subset = frame[frame["covariate"].astype(str) == level]
        mask = subset.index.isin(frame.index[significant])
        ax.scatter(
            subset["log2_fold_change"],
            subset["neg_log10_q"],
            s=np.where(mask, 46.0, 28.0),
            color=colours[index % len(colours)],
            marker=markers[index % len(markers)],
            edgecolor=np.where(mask, "black", "white"),
            linewidth=np.where(mask, 0.9, 0.35),
            alpha=0.88,
            label=level,
        )
    top = frame.nsmallest(min(8, top_n), "qvalue")
    for _, row in top.iterrows():
        ax.annotate(
            str(row["feature"]),
            (row["log2_fold_change"], row["neg_log10_q"]),
            fontsize=7,
            xytext=(4, 3),
            textcoords="offset points",
        )
    ax.axhline(-np.log10(alpha_value), color="grey", linestyle="--", linewidth=0.8)
    ax.axvline(0.0, color="grey", linestyle=":", linewidth=0.8)
    ax.set_xlabel("ANCOM-BC log2 fold change")
    ax.set_ylabel("-log10(FDR q-value)")
    ax.set_title(f"ANCOM-BC ({int(significant.sum())} significant rows shown)")
    if len(levels) > 1 or term is None:
        ax.legend(title="formula term", frameon=False, fontsize=8, loc="best")
    ax.spines[["top", "right"]].set_visible(False)
    _finish(fig, ax, save, dpi, theme=theme)
    return ax


@accepts_anndata
def plot_structural_zeros(
    tdata: ThetaDataLike,
    *,
    key: str = K.STRUCTURAL_ZEROS,
    top_n: int = 30,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int = 200,
    theme: str | PlotTheme | None = None,
):
    """Plot feature-by-group structural-zero calls as an annotated heatmap.

    Rows with at least one structural-zero call are shown first; when no calls
    exist, the first ``top_n`` features remain visible so a negative diagnostic
    is not mistaken for a missing result. Cells are labelled ``SZ``/``—`` in
    addition to the colour scale.
    """
    plt = _pyplot()
    if isinstance(top_n, bool) or not isinstance(top_n, int) or top_n < 1:
        raise ValidationError("top_n must be a positive integer")
    if key not in tdata.uns:
        raise KeyError(
            f"No structural-zero table in uns[{key!r}]. Run differential.structural_zeros first."
        )
    table = tdata.uns[key]
    if not isinstance(table, pd.DataFrame):
        raise ValidationError(f"uns[{key!r}] is {type(table).__name__}, expected a DataFrame")
    if table.empty:
        raise ValidationError("structural-zero result is empty")
    frame = table.copy().astype(bool)
    flagged = frame.loc[frame.any(axis=1)]
    frame = (flagged if not flagged.empty else frame).head(top_n)
    if ax is None:
        fig, ax = plt.subplots(
            figsize=(max(4.5, 0.85 * frame.shape[1] + 2.5), max(3.2, 0.28 * len(frame) + 1.8))
        )
    else:
        fig = ax.figure
    from matplotlib.colors import ListedColormap

    ax.imshow(
        frame.to_numpy(dtype=int),
        aspect="auto",
        interpolation="nearest",
        cmap=ListedColormap(["#F2F2F2", "#B2182B"]),
        vmin=0,
        vmax=1,
    )
    ax.set_xticks(
        range(frame.shape[1]), [str(column) for column in frame.columns], rotation=45, ha="right"
    )
    ax.set_yticks(range(frame.shape[0]), [str(index) for index in frame.index])
    for row_index in range(frame.shape[0]):
        for column_index in range(frame.shape[1]):
            ax.text(
                column_index,
                row_index,
                "SZ" if bool(frame.iat[row_index, column_index]) else "—",
                ha="center",
                va="center",
                fontsize=7,
                color="black",
            )
    ax.set_xlabel("Sample group")
    ax.set_ylabel("Feature")
    suffix = "structural-zero calls" if not flagged.empty else "no structural-zero calls"
    ax.set_title(f"Structural zeros ({suffix})")
    ax.spines[["top", "right"]].set_visible(False)
    _finish(fig, ax, save, dpi, theme=theme)
    return ax


@accepts_anndata
def plot_dirmult_ttest(
    tdata: ThetaDataLike,
    *,
    key: str = K.DIRMULT_TTEST,
    top_n: int = 30,
    alpha: float = 0.05,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int = 200,
    theme: str | PlotTheme | None = None,
):
    """Plot Dirichlet-multinomial log2 fold changes with posterior intervals."""
    plt = _pyplot()
    if isinstance(top_n, bool) or not isinstance(top_n, int) or top_n < 1:
        raise ValidationError("top_n must be a positive integer")
    if isinstance(alpha, bool) or not isinstance(alpha, (int, float)):
        raise ValidationError("alpha must be a finite number in (0, 1]")
    alpha_value = float(alpha)
    if not np.isfinite(alpha_value) or not 0 < alpha_value <= 1:
        raise ValidationError("alpha must be a finite number in (0, 1]")
    if key not in tdata.uns:
        raise KeyError(
            f"No Dirichlet-multinomial table in uns[{key!r}]. Run differential.dirmult_ttest first."
        )
    table = tdata.uns[key]
    if not isinstance(table, pd.DataFrame):
        raise ValidationError(f"uns[{key!r}] is {type(table).__name__}, expected a DataFrame")
    required = {"feature", "log2_fold_change", "ci_low", "ci_high", "qvalue"}
    if not required.issubset(table.columns):
        raise ValidationError(
            f"uns[{key!r}] is missing columns: {sorted(required - set(table.columns))}"
        )
    frame = table.copy()
    for column in ("log2_fold_change", "ci_low", "ci_high", "qvalue"):
        frame[column] = pd.to_numeric(frame[column], errors="coerce")
    frame = (
        frame.dropna(subset=["log2_fold_change", "qvalue"])
        .sort_values(
            ["qvalue", "log2_fold_change", "feature"], ascending=[True, False, True], kind="stable"
        )
        .head(top_n)
    )
    if frame.empty:
        raise ValidationError("Dirichlet-multinomial result has no finite effect rows to plot")
    if ax is None:
        fig, ax = plt.subplots(figsize=(7.2, max(3.2, 0.30 * len(frame) + 1.8)))
    else:
        fig = ax.figure
    significant_column = "significant" if "significant" in frame.columns else "Signif"
    significant = (
        frame[significant_column].fillna(False).astype(bool)
        if significant_column in frame
        else frame["qvalue"] <= alpha_value
    )
    y_positions = np.arange(len(frame))
    for position, (_, row) in enumerate(frame.iterrows()):
        effect = float(row["log2_fold_change"])
        colour = "#C44E52" if effect >= 0 else "#4C78A8"
        is_significant = bool(significant.iloc[position])
        low, high = row["ci_low"], row["ci_high"]
        if np.isfinite(low) and np.isfinite(high) and high >= low:
            ax.plot([low, high], [position, position], color=colour, linewidth=1.2, alpha=0.85)
        ax.scatter(
            effect,
            position,
            s=42,
            color=colour if is_significant else "white",
            edgecolor=colour,
            linewidth=1.0,
            zorder=3,
        )
    ax.axvline(0.0, color="grey", linestyle=":", linewidth=0.8)
    ax.set_yticks(y_positions, frame["feature"].astype(str))
    ax.invert_yaxis()
    ax.set_xlabel("Dirichlet-multinomial CLR log2 fold change")
    ax.set_ylabel("Feature")
    ax.set_title(f"Dirichlet-multinomial test ({int(significant.sum())} significant shown)")
    from matplotlib.lines import Line2D

    ax.legend(
        handles=[
            Line2D(
                [0],
                [0],
                marker="o",
                color="none",
                markerfacecolor="#777777",
                markeredgecolor="#777777",
                label=f"significant (q ≤ {alpha_value:g})",
            ),
            Line2D(
                [0],
                [0],
                marker="o",
                color="none",
                markerfacecolor="white",
                markeredgecolor="#777777",
                label="not significant",
            ),
        ],
        frameon=False,
        fontsize=8,
        loc="best",
    )
    ax.spines[["top", "right"]].set_visible(False)
    _finish(fig, ax, save, dpi, theme=theme)
    return ax


@accepts_anndata
def plot_dirmult_lme(
    tdata: ThetaDataLike,
    *,
    key: str = K.DIRMULT_LME,
    term: str | None = None,
    top_n: int = 30,
    alpha: float = 0.05,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int = 200,
    theme: str | PlotTheme | None = None,
):
    """Plot mixed-effects Dirichlet-multinomial effects and intervals.

    Each point is one feature/covariate effect from ``longitudinal.dirmult_lme``.
    Covariates are shown with redundant marker shapes and significant effects
    are filled while non-significant effects remain open.
    """
    plt = _pyplot()
    if isinstance(top_n, bool) or not isinstance(top_n, int) or top_n < 1:
        raise ValidationError("top_n must be a positive integer")
    if isinstance(alpha, bool) or not isinstance(alpha, (int, float)):
        raise ValidationError("alpha must be a finite number in (0, 1]")
    alpha_value = float(alpha)
    if not np.isfinite(alpha_value) or not 0 < alpha_value <= 1:
        raise ValidationError("alpha must be a finite number in (0, 1]")
    if key not in tdata.uns:
        raise KeyError(
            f"No Dirichlet-multinomial LME table in uns[{key!r}]. Run longitudinal.dirmult_lme first."
        )
    table = tdata.uns[key]
    if not isinstance(table, pd.DataFrame):
        raise ValidationError(f"uns[{key!r}] is {type(table).__name__}, expected a DataFrame")
    required = {"feature", "covariate", "log2_fold_change", "ci_low", "ci_high", "qvalue"}
    if not required.issubset(table.columns):
        raise ValidationError(
            f"uns[{key!r}] is missing columns: {sorted(required - set(table.columns))}"
        )
    frame = table.copy()
    if term is not None:
        if not isinstance(term, str) or not term.strip():
            raise ValidationError("term must be a non-empty covariate name or None")
        frame = frame.loc[frame["covariate"].astype(str) == term].copy()
    for column in ("log2_fold_change", "ci_low", "ci_high", "qvalue"):
        frame[column] = pd.to_numeric(frame[column], errors="coerce")
    frame = frame.dropna(subset=["log2_fold_change", "qvalue"])
    frame = frame.sort_values(
        ["qvalue", "log2_fold_change", "feature", "covariate"],
        ascending=[True, False, True, True],
        kind="stable",
    ).head(top_n)
    if frame.empty:
        raise ValidationError("Dirichlet-multinomial LME result has no finite effect rows to plot")
    if ax is None:
        fig, ax = plt.subplots(figsize=(7.4, max(3.2, 0.30 * len(frame) + 1.8)))
    else:
        fig = ax.figure
    significant_column = "significant" if "significant" in frame.columns else "Signif"
    if significant_column in frame.columns:
        significant = frame[significant_column].fillna(False).astype(bool).to_numpy()
    else:
        significant = frame["qvalue"].to_numpy() <= alpha_value
    levels = list(dict.fromkeys(frame["covariate"].astype(str)))
    colours = list(get_theme(theme).categorical)
    markers = ("o", "s", "^", "D", "P", "X", "v", "<", ">")
    y_positions = np.arange(len(frame))
    for position, (_, row) in enumerate(frame.iterrows()):
        level = str(row["covariate"])
        level_index = levels.index(level)
        colour = colours[level_index % len(colours)]
        low = float(row["ci_low"]) if np.isfinite(row["ci_low"]) else np.nan
        high = float(row["ci_high"]) if np.isfinite(row["ci_high"]) else np.nan
        if np.isfinite(low) and np.isfinite(high) and high >= low:
            ax.plot([low, high], [position, position], color=colour, linewidth=1.2, alpha=0.85)
        ax.scatter(
            float(row["log2_fold_change"]),
            position,
            s=46 if significant[position] else 30,
            color=colour if significant[position] else "white",
            edgecolor=colour,
            marker=markers[level_index % len(markers)],
            linewidth=1.0,
            zorder=3,
        )
    labels = [f"{row['feature']} · {row['covariate']}" for _, row in frame.iterrows()]
    ax.axvline(0.0, color="grey", linestyle=":", linewidth=0.8)
    ax.set_yticks(y_positions, labels)
    ax.invert_yaxis()
    ax.set_xlabel("Dirichlet-multinomial LME CLR log2 fold change")
    ax.set_ylabel("Feature · covariate")
    ax.set_title(f"Dirichlet-multinomial LME ({int(significant.sum())} significant shown)")
    from matplotlib.lines import Line2D

    handles = [
        Line2D(
            [0],
            [0],
            marker=markers[index % len(markers)],
            color="none",
            markerfacecolor=colours[index % len(colours)],
            markeredgecolor=colours[index % len(colours)],
            label=level,
        )
        for index, level in enumerate(levels)
    ]
    if handles:
        ax.legend(handles=handles, title="covariate", frameon=False, fontsize=8, loc="best")
    ax.spines[["top", "right"]].set_visible(False)
    _finish(fig, ax, save, dpi, theme=theme)
    return ax


@accepts_anndata
def plot_hurdle_components(
    tdata: ThetaDataLike,
    *,
    key: str = K.DIFFERENTIAL_ABUNDANCE,
    alpha: float = 0.05,
    top_n: int = 20,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int = 200,
    theme: str | PlotTheme | None = None,
):
    """Plot the two evidence components of a hurdle differential screen.

    A hurdle screen separates detection (presence/absence) from abundance
    among detected samples.  This view keeps both coefficients visible rather
    than collapsing them into a single fold change: the left panel shows the
    presence log-odds coefficient and the right panel shows the conditional
    positive-count log effect.  Features are ordered by the combined FDR and
    marker shape identifies features passing ``alpha``.  Rows whose component
    fit was not ``"ok"`` are excluded from the plotted evidence and counted in
    the figure title.

    Parameters
    ----------
    tdata
        :class:`~thetaverse.core.ThetaData` or AnnData carrying the result
        table in ``uns[key]``. Run
        :func:`~thetaverse.differential.differential_abundance` with
        ``method="hurdle_glm"`` first.
    key
        Key in ``tdata.uns`` holding the hurdle result table.
    alpha
        FDR threshold used for filled-circle versus ``X`` marker shapes.
    top_n
        Maximum number of auditable, successfully fitted features to show.
    ax
        Optional iterable of exactly two matplotlib axes. A single axes is
        rejected because the two components must remain separate.
    save, dpi, theme
        Output path, resolution and shared ThetaVerse theme.

    Returns
    -------
    numpy.ndarray
        One-dimensional array containing the presence and positive-count axes.

    Raises
    ------
    KeyError
        If no result table is present at ``uns[key]``.
    ValidationError
        If the table is not a hurdle result, has duplicate features, or the
        plotting parameters are invalid.
    """
    plt = _pyplot()

    if key not in tdata.uns:
        raise KeyError(
            f"No differential-abundance table in uns[{key!r}]. Run differential.differential_abundance "
            "with method='hurdle_glm' first."
        )
    table = tdata.uns[key]
    required = {
        "feature",
        "qvalue",
        "presence_coefficient",
        "presence_pvalue",
        "positive_coefficient",
        "positive_pvalue",
        "fit_status",
    }
    if not isinstance(table, pd.DataFrame):
        raise ValidationError(f"uns[{key!r}] is not a DataFrame")
    missing = sorted(required - set(table.columns))
    if missing:
        raise ValidationError(
            f"uns[{key!r}] is missing column(s) {missing}; expected a hurdle_glm result table"
        )
    if table["feature"].duplicated().any():
        raise ValidationError("hurdle result table must contain one row per unique feature")
    if isinstance(alpha, bool):
        raise ValidationError("alpha must be a finite number in the interval (0, 1]")
    try:
        alpha_value = float(alpha)
    except (TypeError, ValueError) as exc:
        raise ValidationError("alpha must be a finite number in the interval (0, 1]") from exc
    if not np.isfinite(alpha_value) or not 0.0 < alpha_value <= 1.0:
        raise ValidationError("alpha must be a finite number in the interval (0, 1]")
    if isinstance(top_n, bool) or not isinstance(top_n, int) or top_n < 1:
        raise ValidationError("top_n must be a positive integer")

    frame = table.loc[:, sorted(required)].copy()
    frame["feature"] = frame["feature"].astype(str)
    numeric = [
        "qvalue",
        "presence_coefficient",
        "presence_pvalue",
        "positive_coefficient",
        "positive_pvalue",
    ]
    for column in numeric:
        frame[column] = pd.to_numeric(frame[column], errors="coerce")
        finite = frame[column].dropna()
        if (
            not finite.empty
            and (column.endswith("pvalue") or column == "qvalue")
            and ((finite < 0) | (finite > 1)).any()
        ):
            raise ValidationError(f"{column} values must lie in [0, 1]")
    frame["fit_status"] = frame["fit_status"].astype(str)
    valid = frame.loc[
        (frame["fit_status"] == "ok")
        & np.isfinite(frame["qvalue"])
        & np.isfinite(frame["presence_coefficient"])
        & np.isfinite(frame["presence_pvalue"])
        & np.isfinite(frame["positive_coefficient"])
        & np.isfinite(frame["positive_pvalue"])
    ].copy()
    if valid.empty:
        raise ValidationError(
            "hurdle result table has no finite features with fit_status='ok' to plot"
        )
    valid["component_pvalue"] = valid[["presence_pvalue", "positive_pvalue"]].min(axis=1)
    valid = valid.sort_values(
        ["qvalue", "component_pvalue", "feature"], kind="stable", na_position="last"
    ).head(top_n)
    if valid.empty:  # pragma: no cover - guarded by the preceding check
        raise ValidationError("no hurdle features remain after top_n filtering")

    if ax is None:
        fig, created = plt.subplots(
            1,
            2,
            figsize=(12.0, max(4.5, 0.34 * len(valid) + 2.4)),
            sharey=True,
        )
        axes = np.asarray(created, dtype=object).reshape(-1)
    else:
        axes = np.asarray(ax, dtype=object).reshape(-1)
        if axes.size != 2 or any(not hasattr(axis, "figure") for axis in axes):
            raise ValidationError("ax must be an iterable containing exactly two matplotlib axes")
        if axes[0].figure is not axes[1].figure:
            raise ValidationError("both hurdle component axes must belong to the same figure")
        fig = axes[0].figure

    labels = valid["feature"].tolist()
    positions = np.arange(len(valid), dtype=float)
    significant = valid["qvalue"].to_numpy(dtype=float) < alpha_value
    colours = np.where(
        valid["presence_coefficient"].to_numpy(dtype=float) >= 0.0,
        "#D55E00",  # enriched / increased detection
        "#0072B2",  # depleted / decreased detection
    )
    colour_positive = np.where(
        valid["positive_coefficient"].to_numpy(dtype=float) >= 0.0,
        "#D55E00",
        "#0072B2",
    )
    panel_data = (
        ("presence_coefficient", "presence log-odds (group B vs A)", "presence_pvalue", colours),
        (
            "positive_coefficient",
            "positive-count log effect (group B vs A)",
            "positive_pvalue",
            colour_positive,
        ),
    )
    for axis, (coefficient, xlabel, pvalue, panel_colours) in zip(axes, panel_data, strict=True):
        values = valid[coefficient].to_numpy(dtype=float)
        for index, (x_value, colour, is_significant) in enumerate(
            zip(values, panel_colours, significant, strict=True)
        ):
            axis.scatter(
                [x_value],
                [positions[index]],
                s=42 if is_significant else 38,
                color=colour,
                marker="o" if is_significant else "X",
                edgecolor="black",
                linewidth=0.45,
                zorder=3,
            )
            p_value = float(valid.iloc[index][pvalue])
            span = max(float(np.ptp(values)), 1.0)
            offset = 0.018 * span if x_value >= 0.0 else -0.018 * span
            axis.text(
                x_value + offset,
                positions[index],
                f"p={p_value:.2g}",
                va="center",
                ha="left" if x_value >= 0.0 else "right",
                fontsize=7,
            )
        axis.axvline(0.0, color="#555555", linewidth=0.8)
        axis.set_xlabel(xlabel)
        axis.set_yticks(positions)
        axis.set_yticklabels(labels)
        axis.invert_yaxis()
        axis.spines[["top", "right"]].set_visible(False)

    axes[0].set_ylabel("feature")
    omitted_non_ok = int((frame["fit_status"] != "ok").sum())
    omitted_invalid = int((frame["fit_status"] == "ok").sum() - valid.shape[0])
    title = (
        f"Hurdle components ({len(valid)}/{int((frame['fit_status'] == 'ok').sum())} valid shown)"
    )
    if omitted_non_ok or omitted_invalid:
        title += f"; {omitted_non_ok + omitted_invalid} omitted"
    fig.suptitle(title)

    from matplotlib.lines import Line2D

    axes[1].legend(
        handles=[
            Line2D(
                [0],
                [0],
                marker="o",
                color="none",
                markerfacecolor="#555555",
                markeredgecolor="black",
                label=f"q < {alpha_value:g}",
            ),
            Line2D(
                [0],
                [0],
                marker="X",
                color="none",
                markerfacecolor="#555555",
                markeredgecolor="black",
                label=f"q ≥ {alpha_value:g}",
            ),
            Line2D(
                [0],
                [0],
                marker="o",
                color="#D55E00",
                markerfacecolor="#D55E00",
                label="positive effect",
            ),
            Line2D(
                [0],
                [0],
                marker="o",
                color="#0072B2",
                markerfacecolor="#0072B2",
                label="negative effect",
            ),
        ],
        frameon=False,
        fontsize=8,
        loc="best",
    )
    _finish(fig, axes, save, dpi, theme=theme)
    return axes


@accepts_anndata
def plot_cooccurrence_network(
    tdata: ThetaDataLike,
    *,
    key: str = K.COOCCURRENCE_NETWORK,
    top_n: int | None = None,
    label_top: int = 25,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int = 200,
    theme: str | PlotTheme | None = None,
):
    """Plot a stored co-occurrence network with Zi/Pi role shapes.

    Run :func:`thetaverse.network.cooccurrence_network_tdata` first. Edge colour
    and line style encode positive versus negative Spearman associations;
    node marker shape encodes the auditable ``Peripheral``, ``Connector``,
    ``Module Hub`` and ``Network Hub`` roles, while node size follows degree.
    The circular layout is deterministic and does not require NetworkX.
    """
    plt = _pyplot()
    if key not in tdata.uns:
        raise KeyError(
            f"No co-occurrence result in uns[{key!r}]. Run network.cooccurrence_network_tdata first."
        )
    result = tdata.uns[key]
    if not isinstance(result, dict):
        raise ValidationError(f"uns[{key!r}] is not a result mapping")
    if top_n is not None and (isinstance(top_n, bool) or not isinstance(top_n, int) or top_n < 1):
        raise ValidationError("top_n must be a positive integer or None")
    if isinstance(label_top, bool) or not isinstance(label_top, int) or label_top < 0:
        raise ValidationError("label_top must be a non-negative integer")

    edges = result.get("edges")
    roles = result.get("roles")
    if not isinstance(edges, pd.DataFrame) or not isinstance(roles, pd.DataFrame):
        raise ValidationError(f"uns[{key!r}] must contain DataFrame values under edges and roles")
    edge_columns = {"source", "target", "weight", "sign"}
    role_columns = {"node", "role", "module"}
    if not edge_columns <= set(edges.columns):
        raise ValidationError(
            f"uns[{key!r}]['edges'] is missing columns {sorted(edge_columns - set(edges.columns))}"
        )
    if not role_columns <= set(roles.columns):
        raise ValidationError(
            f"uns[{key!r}]['roles'] is missing columns {sorted(role_columns - set(roles.columns))}"
        )

    node_frame = roles.loc[:, ["node", "role", "module"]].copy()
    node_frame["node"] = node_frame["node"].astype(str)
    if node_frame["node"].duplicated().any():
        raise ValidationError(f"uns[{key!r}]['roles'] must contain one row per node")
    edge_frame = edges.loc[:, ["source", "target", "weight", "sign"]].copy()
    edge_frame["source"] = edge_frame["source"].astype(str)
    edge_frame["target"] = edge_frame["target"].astype(str)
    edge_frame["weight"] = pd.to_numeric(edge_frame["weight"], errors="coerce")
    if edge_frame["weight"].notna().any() and not np.isfinite(edge_frame["weight"].dropna()).all():
        raise ValidationError("network edge weights must be finite")

    degree = pd.concat([edge_frame["source"], edge_frame["target"]]).value_counts()
    node_frame["degree"] = node_frame["node"].map(degree).fillna(0).astype(int)
    node_frame = node_frame.sort_values(["degree", "node"], ascending=[False, True], kind="stable")
    if top_n is not None:
        node_frame = node_frame.head(top_n)
    visible = set(node_frame["node"])
    edge_frame = edge_frame.loc[
        edge_frame["source"].isin(visible) & edge_frame["target"].isin(visible)
    ].copy()

    if ax is None:
        fig, axis = plt.subplots(figsize=(7.2, 6.4))
    else:
        axis = ax
        fig = axis.figure

    labels = node_frame["node"].tolist()
    n_nodes = len(labels)
    angles = np.linspace(0.0, 2.0 * np.pi, n_nodes, endpoint=False) if n_nodes else np.array([])
    positions = {
        label: (float(np.cos(angle)), float(np.sin(angle)))
        for label, angle in zip(labels, angles, strict=True)
    }

    edge_colours = {"+": "#4C78A8", "-": "#E45756"}
    for _, row in edge_frame.iterrows():
        source, target = str(row["source"]), str(row["target"])
        weight = float(row["weight"])
        sign = str(row["sign"])
        axis.plot(
            [positions[source][0], positions[target][0]],
            [positions[source][1], positions[target][1]],
            color=edge_colours.get(sign, "#7F7F7F"),
            linestyle="-" if sign == "+" else "--",
            linewidth=0.7 + 2.5 * min(abs(weight), 1.0),
            alpha=0.55,
            zorder=1,
        )

    role_markers = {
        "Peripheral": "o",
        "Connector": "s",
        "Module Hub": "D",
        "Network Hub": "*",
    }
    module_values = pd.to_numeric(node_frame["module"], errors="coerce").fillna(0).astype(int)
    palette = list(get_theme(theme).categorical)
    for role, marker in role_markers.items():
        subset = node_frame.loc[node_frame["role"].astype(str) == role]
        if subset.empty:
            continue
        colours = [
            palette[int(module) % len(palette)] for module in module_values.loc[subset.index]
        ]
        axis.scatter(
            [positions[label][0] for label in subset["node"]],
            [positions[label][1] for label in subset["node"]],
            s=45.0 + 28.0 * subset["degree"].to_numpy(dtype=float),
            c=colours,
            marker=marker,
            edgecolors="black",
            linewidths=0.6,
            alpha=0.9,
            label=role,
            zorder=2,
        )

    if label_top:
        for _, row in node_frame.head(label_top).iterrows():
            x, y = positions[str(row["node"])]
            axis.annotate(
                str(row["node"]), (x, y), xytext=(5, 4), textcoords="offset points", fontsize=7
            )

    from matplotlib.lines import Line2D

    role_handles, role_labels = axis.get_legend_handles_labels()
    edge_handles = [
        Line2D(
            [0], [0], color=edge_colours["+"], linestyle="-", linewidth=2, label="positive edge"
        ),
        Line2D(
            [0], [0], color=edge_colours["-"], linestyle="--", linewidth=2, label="negative edge"
        ),
    ]
    axis.legend(
        [*role_handles, *edge_handles],
        [*role_labels, "positive edge", "negative edge"],
        frameon=False,
        fontsize=8,
        loc="upper left",
        bbox_to_anchor=(1.01, 1.0),
    )
    axis.set_title(f"Co-occurrence network ({len(labels)} nodes, {len(edge_frame)} edges)")
    axis.set_xlim(-1.25, 1.25)
    axis.set_ylim(-1.25, 1.25)
    axis.set_aspect("equal")
    axis.axis("off")
    _finish(fig, axis, save, dpi, theme=theme)
    return axis


@accepts_anndata
def plot_ranked_features(
    tdata: ThetaDataLike,
    *,
    key: str = K.RANK_FEATURES_GROUPS,
    group: str | None = None,
    top_n: int = 10,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int = 200,
    palette: list[str] | None = None,
    theme: str | PlotTheme | None = None,
):
    """Plot top per-group features from :func:`thetaverse.ml.rank_features_groups`.

    Bars are ordered by signed ranking score, so enriched features appear first
    for each group. When ``group`` is omitted, each bar label includes its group
    and the colour/hatch combination redundantly encodes group identity. FDR is
    printed next to every bar when available, keeping the figure interpretable
    without relying on colour alone.
    """
    plt = _pyplot()
    if key not in tdata.uns:
        raise KeyError(
            f"No ranked-feature table in uns[{key!r}]. Run ml.rank_features_groups first."
        )
    table = tdata.uns[key]
    required = {"group", "feature", "score", "qvalue"}
    if not isinstance(table, pd.DataFrame) or not required.issubset(table.columns):
        missing = (
            sorted(required - set(table.columns))
            if isinstance(table, pd.DataFrame)
            else sorted(required)
        )
        raise ValidationError(
            f"uns[{key!r}] is missing column(s) {missing}; expected a rank_features_groups table"
        )
    if isinstance(top_n, bool) or not isinstance(top_n, int) or top_n < 1:
        raise ValidationError("top_n must be a positive integer")

    frame = table.copy()
    frame["group"] = frame["group"].astype(str)
    frame["score"] = pd.to_numeric(frame["score"], errors="coerce")
    frame["qvalue"] = pd.to_numeric(frame["qvalue"], errors="coerce")
    if group is not None:
        if group not in set(frame["group"]):
            raise ValidationError(f"Unknown ranked-feature group {group!r}")
        frame = frame.loc[frame["group"] == group].copy()
    frame = frame.dropna(subset=["score"])
    if frame.empty:
        raise ValidationError("Ranked-feature table has no finite scores to plot")

    selected_groups = list(dict.fromkeys(frame["group"].tolist()))
    plotted_parts = []
    for level in selected_groups:
        part = frame.loc[frame["group"] == level].sort_values(
            ["score", "qvalue"], ascending=[False, True], kind="stable", na_position="last"
        )
        plotted_parts.append(part.head(top_n))
    plotted = pd.concat(plotted_parts, ignore_index=True)
    if plotted.empty:
        raise ValidationError("No ranked features remain after top_n filtering")

    labels = plotted["feature"].astype(str)
    if group is None and len(selected_groups) > 1:
        labels = labels + " (" + plotted["group"] + ")"
    positions = np.arange(len(plotted))
    if ax is None:
        fig, ax = plt.subplots(figsize=(8.0, max(4.2, 0.34 * len(plotted) + 2.0)))
    else:
        fig = ax.figure
    colours = palette or list(get_theme(theme).categorical)
    hatches = ("", "///", "\\\\", "xx", "..", "++", "oo", "--")
    colour_map = {
        level: colours[index % len(colours)] for index, level in enumerate(selected_groups)
    }
    bars = ax.barh(
        positions,
        plotted["score"].to_numpy(dtype=float),
        color=[colour_map[level] for level in plotted["group"]],
        edgecolor="black",
        linewidth=0.35,
        hatch=[hatches[selected_groups.index(level) % len(hatches)] for level in plotted["group"]],
    )
    ax.axvline(0.0, color="#555555", linewidth=0.8)
    score_values = plotted["score"].to_numpy(dtype=float)
    span = max(float(np.ptp(score_values)), 1.0)
    for bar, (_, row) in zip(bars, plotted.iterrows(), strict=True):
        qvalue = row["qvalue"]
        if pd.notna(qvalue):
            offset = 0.015 * span if float(bar.get_width()) >= 0 else -0.015 * span
            ha = "left" if float(bar.get_width()) >= 0 else "right"
            ax.text(
                float(bar.get_width()) + offset,
                bar.get_y() + bar.get_height() / 2,
                f"q={float(qvalue):.2g}",
                va="center",
                ha=ha,
                fontsize=7,
            )
    ax.set_yticks(positions)
    ax.set_yticklabels(labels.tolist())
    ax.invert_yaxis()
    ax.set_xlabel("signed ranking score")
    ax.set_ylabel(
        "feature" if group is not None or len(selected_groups) == 1 else "feature (group)"
    )
    title = f"Top {top_n} ranked features"
    if group is not None:
        title += f" — {group}"
    ax.set_title(title)
    if len(selected_groups) > 1 and group is None:
        handles = [
            plt.Rectangle(
                (0, 0),
                1,
                1,
                facecolor=colour_map[level],
                hatch=hatches[index % len(hatches)],
                edgecolor="black",
            )
            for index, level in enumerate(selected_groups)
        ]
        ax.legend(handles, selected_groups, title="group", frameon=False, fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    _finish(fig, ax, save, dpi, theme=theme)
    return ax


@accepts_anndata
def plot_abundance_bar(
    tdata: ThetaDataLike,
    *,
    top_n: int = 15,
    layer: str | None = None,
    group_key: str | None = None,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int = 200,
    palette: str | Sequence[str] | Mapping[object, str] | None = None,
    theme: str | PlotTheme | None = None,
):
    """Stacked bar chart of the most abundant features per sample.

    Parameters
    ----------
    tdata
        :class:`~thetaverse.core.ThetaData` or AnnData to plot.
    top_n
        Number of features to show individually; the rest are pooled into
        ``"Other"`` so each bar still sums to the sample total.
    layer
        Matrix to plot. Defaults to ``X``.
    group_key
        Column in ``obs`` to sort samples by, so groups appear contiguously.
    ax, save, dpi, palette
        Axes, output path, resolution, and colour cycle. Named palettes such as
        ``\"sc\"`` are resolved through :func:`resolve_colors`.

    Returns
    -------
    matplotlib axes.
    """
    plt = _pyplot()

    matrix = tdata.get_matrix(layer)
    values = matrix.to_numpy(dtype=float)
    if not values.size or not np.isfinite(values).all():
        raise ValidationError("A stacked bar chart needs a nonempty finite abundance matrix")
    if values.min() < 0:
        raise ValidationError(
            "A stacked bar chart needs non-negative abundances; this matrix holds negative "
            "values. Plot the 'relative' or 'counts' layer instead of CLR values."
        )

    ranked = matrix.sum(axis=0).sort_values(ascending=False)
    top_features = ranked.head(top_n).index.tolist()
    plotted = matrix[top_features].copy()
    remainder = matrix.drop(columns=top_features)
    if remainder.shape[1] > 0:
        plotted["Other"] = remainder.sum(axis=1)

    if group_key and group_key in tdata.obs.columns:
        order = tdata.obs.loc[plotted.index, group_key].sort_values(kind="stable").index
        plotted = plotted.loc[order]

    if ax is None:
        fig, ax = plt.subplots(figsize=(max(6.0, 0.32 * len(plotted) + 3.0), 5.0))
    else:
        fig = ax.figure

    colours = resolve_colors(plotted.columns, palette=palette, theme=theme)
    hatches = ("", "///", "\\\\", "xx", "..", "++", "oo", "--")
    bottom = np.zeros(len(plotted))
    positions = np.arange(len(plotted))
    for index, feature in enumerate(plotted.columns):
        values = plotted[feature].to_numpy(dtype=float)
        colour = "#D3D3D3" if feature == "Other" else colours[index % len(colours)]
        ax.bar(
            positions,
            values,
            bottom=bottom,
            label=str(feature),
            color=colour,
            hatch=hatches[index % len(hatches)],
            edgecolor="white",
            linewidth=0.35,
            width=0.85,
        )
        bottom += values

    ax.set_xticks(positions)
    ax.set_xticklabels([str(i) for i in plotted.index], rotation=90, fontsize=7)
    contract = (
        tdata.uns.get("thetaspec_measurement", {})
        if layer is None
        else tdata.uns.get("layer_measurements", {}).get(layer, {})
    )
    ax.set_xlabel("sample" if tdata.entity_type in (None, "Sample") else tdata.entity_type)
    ax.set_ylabel(contract.get("unit") or "abundance")
    ax.set_title(f"Top {top_n} features")
    ax.legend(
        bbox_to_anchor=(1.02, 1),
        loc="upper left",
        frameon=False,
        fontsize=7,
        title="feature",
    )
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_xlim(-0.6, len(plotted) - 0.4)

    _finish(fig, ax, save, dpi, theme=theme)
    return ax


@accepts_anndata
def plot_distance_heatmap(
    tdata: ThetaDataLike,
    *,
    key: str = K.BRAYCURTIS,
    group_key: str | None = None,
    cmap: str = "viridis",
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int = 200,
    theme: str | PlotTheme | None = None,
):
    """Heatmap of a sample-by-sample distance matrix.

    Parameters
    ----------
    tdata
        :class:`~thetaverse.core.ThetaData` or AnnData carrying the matrix in
        ``obsp[key]``.
    key
        Key in ``tdata.obsp``.
    group_key
        Column in ``obs`` to sort samples by, which makes within-group blocks
        visible along the diagonal.
    cmap, ax, save, dpi
        Colour map, axes, output path, and resolution.

    Returns
    -------
    matplotlib axes.
    """
    plt = _pyplot()

    if key not in tdata.obsp:
        raise KeyError(
            f"No distance matrix {key!r} in obsp. Run diversity.beta_diversity first. "
            f"Available: {sorted(tdata.obsp)}"
        )
    distances = tdata.obsp[key]

    if group_key and group_key in tdata.obs.columns:
        order = tdata.obs.loc[distances.index, group_key].sort_values(kind="stable").index
        distances = distances.loc[order, order]

    if ax is None:
        size = max(5.0, 0.28 * len(distances) + 2.5)
        fig, ax = plt.subplots(figsize=(size, size * 0.9))
    else:
        fig = ax.figure

    image = ax.imshow(distances.to_numpy(), cmap=cmap, aspect="auto")
    fig.colorbar(image, ax=ax, label=f"{key} distance")

    ax.set_xticks(range(len(distances)))
    ax.set_yticks(range(len(distances)))
    ax.set_xticklabels([str(i) for i in distances.index], rotation=90, fontsize=6)
    ax.set_yticklabels([str(i) for i in distances.index], fontsize=6)
    ax.set_title(f"{key} distances")

    _finish(fig, ax, save, dpi, theme=theme)
    return ax


def _rarefaction_plot_data(
    tdata: ThetaDataLike,
    *,
    key: str,
    metric: str | None,
    group_key: str | None,
    summary: Literal["sample", "group"],
    error: Literal["none", "sd", "confidence"],
) -> tuple[pd.DataFrame, str, float]:
    """Validate and shape one stored rarefaction result for both backends."""
    if summary not in {"sample", "group"}:
        raise ValidationError("summary must be 'sample' or 'group'")
    if error not in {"none", "sd", "confidence"}:
        raise ValidationError("error must be 'none', 'sd' or 'confidence'")
    if key not in tdata.uns:
        raise KeyError(
            f"No rarefaction table in uns[{key!r}]. Run diversity.rarefaction_curve first."
        )
    table = tdata.uns[key]
    if not isinstance(table, pd.DataFrame):
        raise ValidationError(f"uns[{key!r}] is not a DataFrame")
    required = {"sample", "depth", "metric", "value"}
    missing = sorted(required - set(table.columns))
    if missing:
        raise ValidationError(f"uns[{key!r}] missing columns {missing}")
    if table.empty:
        raise ValidationError(f"uns[{key!r}] has no rarefaction rows")
    metric_levels = list(dict.fromkeys(table["metric"].astype(str).tolist()))
    if metric is None:
        if len(metric_levels) != 1:
            raise ValidationError(
                "metric is required when the rarefaction result contains multiple metrics; "
                f"choose from {metric_levels}"
            )
        metric_name = metric_levels[0]
    else:
        metric_name = str(metric).strip()
        if not metric_name:
            raise ValidationError("metric must be a non-empty string or None")
        aliases = {"observed_features": "observed", "pielou_e": "pielou"}
        metric_name = aliases.get(metric_name, metric_name)
        if metric_name not in metric_levels:
            raise KeyError(
                f"Metric {metric_name!r} not in uns[{key!r}]. Available: {metric_levels}"
            )
    selected = table.loc[table["metric"].astype(str) == metric_name].copy()
    if selected.duplicated(["sample", "depth"]).any():
        raise ValidationError(f"uns[{key!r}] must have one summary row per sample/depth/metric")
    try:
        selected["depth"] = pd.to_numeric(selected["depth"], errors="raise").astype(float)
        selected["value"] = pd.to_numeric(selected["value"], errors="raise").astype(float)
    except (TypeError, ValueError) as exc:
        raise ValidationError(f"uns[{key!r}] depth and value must be numeric") from exc
    if (
        not np.isfinite(selected[["depth", "value"]].to_numpy(dtype=float)).all()
        or (selected["depth"] <= 0).any()
        or (selected["value"] < 0).any()
    ):
        raise ValidationError(
            f"uns[{key!r}] depth/value must be finite, with positive depths and non-negative values"
        )
    known_samples = pd.Index(tdata.obs_names)
    sample_index = pd.Index(selected["sample"])
    if sample_index.hasnans or not sample_index.isin(known_samples).all():
        raise ValidationError(f"uns[{key!r}] sample IDs must belong to tdata.obs_names")

    confidence_level = 0.95
    metadata = tdata.uns.get(f"{key}_metadata")
    if isinstance(metadata, Mapping) and "confidence_level" in metadata:
        try:
            confidence_level = float(metadata["confidence_level"])
        except (TypeError, ValueError) as exc:
            raise ValidationError(
                f"uns[{key!r}_metadata]['confidence_level'] must be numeric"
            ) from exc
        if not np.isfinite(confidence_level) or not 0.0 < confidence_level < 1.0:
            raise ValidationError(f"uns[{key!r}_metadata]['confidence_level'] must be in (0, 1)")

    groups: pd.Series | None = None
    if group_key is not None:
        if group_key not in tdata.obs.columns:
            raise KeyError(f"group_key {group_key!r} is not in tdata.obs")
        groups = tdata.obs.reindex(known_samples)[group_key]
        selected["group"] = selected["sample"].map(groups.to_dict())
        if selected["group"].isna().any():
            raise ValidationError(f"group_key {group_key!r} has missing values for plotted samples")
        selected["group"] = selected["group"].astype(str)
    elif summary == "group":
        raise ValidationError("summary='group' requires group_key")

    if summary == "sample":
        shaped = selected.loc[:, ["sample", "depth", "value"]].copy()
        shaped["series"] = shaped["sample"].astype(str)
        shaped["group"] = selected["group"].to_numpy() if groups is not None else shaped["series"]
        if error == "sd":
            if "value_sd" not in selected.columns:
                raise ValidationError(
                    f"uns[{key!r}] lacks value_sd; rerun diversity.rarefaction_curve"
                )
            sd = pd.to_numeric(selected["value_sd"], errors="coerce").to_numpy(dtype=float)
            if not np.isfinite(sd).all() or (sd < 0).any():
                raise ValidationError(f"uns[{key!r}] value_sd must be finite and non-negative")
            shaped["lower"] = shaped["value"].to_numpy(dtype=float) - sd
            shaped["upper"] = shaped["value"].to_numpy(dtype=float) + sd
        elif error == "confidence":
            interval_columns = ["value_ci_lower", "value_ci_upper"]
            if any(column not in selected.columns for column in interval_columns):
                raise ValidationError(
                    f"uns[{key!r}] lacks empirical interval columns; rerun diversity.rarefaction_curve"
                )
            intervals = selected[interval_columns].apply(pd.to_numeric, errors="coerce")
            if not np.isfinite(intervals.to_numpy(dtype=float)).all():
                raise ValidationError(f"uns[{key!r}] empirical intervals must be finite")
            shaped["lower"] = intervals["value_ci_lower"].to_numpy(dtype=float)
            shaped["upper"] = intervals["value_ci_upper"].to_numpy(dtype=float)
        else:
            shaped["lower"] = np.nan
            shaped["upper"] = np.nan
        shaped["n_samples"] = 1
    else:
        assert groups is not None
        tail = (1.0 - confidence_level) / 2.0
        grouped_rows: list[dict[str, Any]] = []
        for (group, depth), subset in selected.groupby(["group", "depth"], sort=False):
            values = subset["value"].to_numpy(dtype=float)
            centre = float(values.mean())
            lower = upper = np.nan
            if error == "sd":
                spread = float(values.std(ddof=0))
                lower, upper = centre - spread, centre + spread
            elif error == "confidence":
                lower = float(np.quantile(values, tail))
                upper = float(np.quantile(values, 1.0 - tail))
            grouped_rows.append(
                {
                    "sample": None,
                    "depth": float(depth),
                    "value": centre,
                    "series": str(group),
                    "group": str(group),
                    "lower": lower,
                    "upper": upper,
                    "n_samples": len(values),
                }
            )
        shaped = pd.DataFrame(grouped_rows)
    shaped = shaped.sort_values(["series", "depth"], kind="stable").reset_index(drop=True)
    return shaped, metric_name, confidence_level


def _beta_rarefaction_plot_data(
    tdata: ThetaDataLike,
    *,
    key: str,
    components: Any,
    color: str | None,
    error: Literal["none", "sd", "confidence"],
    max_clusters: int | None,
) -> dict[str, Any]:
    """Validate and shape one beta-rarefaction result for both backends."""
    if error not in {"none", "sd", "confidence"}:
        raise ValidationError("error must be 'none', 'sd' or 'confidence'")
    if max_clusters is not None and (
        isinstance(max_clusters, (bool, np.bool_))
        or not isinstance(max_clusters, (int, np.integer))
        or int(max_clusters) <= 0
    ):
        raise ValidationError("max_clusters must be a positive integer or None")
    if key not in tdata.uns:
        raise KeyError(f"No beta-rarefaction manifest in uns[{key!r}]")
    manifest = tdata.uns[key]
    if not isinstance(manifest, Mapping) or manifest.get("method") != "beta_rarefaction":
        raise ValidationError(f"uns[{key!r}] is not a beta-rarefaction manifest")
    required_manifest = {
        "metric",
        "sampling_depth",
        "iterations",
        "confidence_level",
        "clustering_method",
        "correlation_method",
        "coordinates_key",
        "correlations_key",
        "uncertainty_key",
        "variance_iterations_key",
        "cluster_support_key",
        "retained_samples",
        "reference_trial",
        "support_trials",
    }
    missing_manifest = sorted(required_manifest - set(manifest))
    if missing_manifest:
        raise ValidationError(f"uns[{key!r}] is missing manifest fields {missing_manifest}")
    coordinates_key = str(manifest["coordinates_key"])
    if coordinates_key not in tdata.obsm:
        raise KeyError(f"No mean beta-rarefaction coordinates in obsm[{coordinates_key!r}]")
    coordinates = tdata.obsm[coordinates_key]
    if not isinstance(coordinates, pd.DataFrame):
        raise ValidationError(f"obsm[{coordinates_key!r}] must be a DataFrame")
    try:
        coordinate_values = coordinates.apply(pd.to_numeric, errors="raise").astype(float)
    except (TypeError, ValueError) as exc:
        raise ValidationError(f"obsm[{coordinates_key!r}] must contain numeric values") from exc
    if coordinate_values.empty or not np.isfinite(coordinate_values.to_numpy()).all():
        raise ValidationError(f"obsm[{coordinates_key!r}] must contain finite values")
    retained_samples = [str(value) for value in manifest["retained_samples"]]
    if coordinate_values.index.astype(str).tolist() != retained_samples:
        raise ValidationError(
            f"obsm[{coordinates_key!r}] sample IDs must match the manifest exactly"
        )
    selected = _ordination_component_indices(components, available=coordinate_values.shape[1])
    if len(selected) != 2:
        raise ValidationError("beta-rarefaction stability panels require exactly two components")
    component_names = [str(coordinate_values.columns[index]) for index in selected]

    uncertainty_key = str(manifest["uncertainty_key"])
    uncertainty = tdata.uns.get(uncertainty_key)
    if not isinstance(uncertainty, pd.DataFrame):
        raise ValidationError(f"uns[{uncertainty_key!r}] must be a DataFrame")
    if not uncertainty.index.equals(coordinate_values.index):
        raise ValidationError(
            f"uns[{uncertainty_key!r}] must align exactly to mean coordinate sample IDs"
        )
    required_uncertainty = {f"{component}_mean" for component in component_names} | {
        f"{component}_{suffix}"
        for component in component_names
        for suffix in ("sd", "ci_lower", "ci_upper")
    }
    missing_uncertainty = sorted(required_uncertainty - set(uncertainty.columns))
    if missing_uncertainty:
        raise ValidationError(f"uns[{uncertainty_key!r}] is missing columns {missing_uncertainty}")
    numeric_uncertainty = uncertainty.loc[:, sorted(required_uncertainty)].apply(
        pd.to_numeric, errors="coerce"
    )
    if not np.isfinite(numeric_uncertainty.to_numpy(dtype=float)).all():
        raise ValidationError(f"uns[{uncertainty_key!r}] must contain finite values")
    for component in component_names:
        means = uncertainty[f"{component}_mean"].to_numpy(dtype=float)
        coordinates_for_component = coordinate_values[component].to_numpy(dtype=float)
        lower = uncertainty[f"{component}_ci_lower"].to_numpy(dtype=float)
        upper = uncertainty[f"{component}_ci_upper"].to_numpy(dtype=float)
        spread = uncertainty[f"{component}_sd"].to_numpy(dtype=float)
        if not np.allclose(means, coordinates_for_component, rtol=1e-10, atol=1e-12):
            raise ValidationError(
                f"uns[{uncertainty_key!r}] means must match obsm[{coordinates_key!r}]"
            )
        if (spread < 0).any() or (lower > upper).any():
            raise ValidationError(
                f"uns[{uncertainty_key!r}] must contain non-negative SD and ordered intervals"
            )
    samples = pd.DataFrame(
        {
            "sample": coordinate_values.index.astype(str),
            "x": coordinate_values.iloc[:, selected[0]].to_numpy(dtype=float),
            "y": coordinate_values.iloc[:, selected[1]].to_numpy(dtype=float),
        },
        index=coordinate_values.index,
    )
    if error == "sd":
        for axis, component in zip(("x", "y"), component_names, strict=True):
            spread = uncertainty[f"{component}_sd"].to_numpy(dtype=float)
            if (spread < 0).any():
                raise ValidationError(f"uns[{uncertainty_key!r}] SD values must be non-negative")
            samples[f"{axis}_minus"] = spread
            samples[f"{axis}_plus"] = spread
    elif error == "confidence":
        for axis, component in zip(("x", "y"), component_names, strict=True):
            centre = samples[axis].to_numpy(dtype=float)
            lower = uncertainty[f"{component}_ci_lower"].to_numpy(dtype=float)
            upper = uncertainty[f"{component}_ci_upper"].to_numpy(dtype=float)
            minus = centre - lower
            plus = upper - centre
            samples[f"{axis}_minus"] = np.maximum(minus, 0.0)
            samples[f"{axis}_plus"] = np.maximum(plus, 0.0)
    else:
        for axis in ("x", "y"):
            samples[f"{axis}_minus"] = 0.0
            samples[f"{axis}_plus"] = 0.0
    if color is not None:
        if color not in tdata.obs.columns:
            raise KeyError(f"color {color!r} is not in tdata.obs")
        values = tdata.obs.reindex(coordinate_values.index)[color]
        if values.isna().any():
            raise ValidationError(f"color {color!r} has missing values for retained samples")
        samples[color] = values.to_numpy()

    correlations_key = str(manifest["correlations_key"])
    correlations = tdata.uns.get(correlations_key)
    if not isinstance(correlations, pd.DataFrame):
        raise ValidationError(f"uns[{correlations_key!r}] must be a DataFrame")
    if not correlations.index.equals(correlations.columns):
        raise ValidationError(f"uns[{correlations_key!r}] must have matching trial labels")
    try:
        correlations = correlations.apply(pd.to_numeric, errors="raise").astype(float)
    except (TypeError, ValueError) as exc:
        raise ValidationError(f"uns[{correlations_key!r}] must contain numeric values") from exc
    correlation_values = correlations.to_numpy(dtype=float)
    expected_trials = [f"trial_{index + 1}" for index in range(int(manifest["iterations"]))]
    finite = np.isfinite(correlation_values)
    if (
        correlations.empty
        or correlations.index.astype(str).tolist() != expected_trials
        or correlations.columns.astype(str).tolist() != expected_trials
        or not np.allclose(correlation_values, correlation_values.T, equal_nan=True)
        or (finite & ((correlation_values < -1.0) | (correlation_values > 1.0))).any()
        or not np.allclose(np.diag(correlation_values), 1.0)
    ):
        raise ValidationError(
            f"uns[{correlations_key!r}] must be a symmetric correlation matrix in [-1, 1]"
        )

    support_key = str(manifest["cluster_support_key"])
    support = tdata.uns.get(support_key)
    if not isinstance(support, pd.DataFrame):
        raise ValidationError(f"uns[{support_key!r}] must be a DataFrame")
    required_support = {
        "cluster_id",
        "members",
        "member_count",
        "support",
        "method",
        "reference_trial",
        "support_trials",
    }
    missing_support = sorted(required_support - set(support.columns))
    if missing_support:
        raise ValidationError(f"uns[{support_key!r}] is missing columns {missing_support}")
    support = support.copy()
    if not support.empty:
        support["support"] = pd.to_numeric(support["support"], errors="coerce")
        support["member_count"] = pd.to_numeric(support["member_count"], errors="coerce")
        if (
            not np.isfinite(support[["support", "member_count"]].to_numpy()).all()
            or not support["support"].between(0, 1).all()
            or (support["member_count"] < 2).any()
            or not support["method"].astype(str).eq(str(manifest["clustering_method"])).all()
            or not pd.to_numeric(support["reference_trial"], errors="coerce")
            .eq(int(manifest["reference_trial"]))
            .all()
            or not pd.to_numeric(support["support_trials"], errors="coerce")
            .eq(int(manifest["support_trials"]))
            .all()
        ):
            raise ValidationError(
                f"uns[{support_key!r}] support must be finite in [0, 1] with valid sizes"
            )
        support["label"] = (
            support["members"]
            .astype(str)
            .map(lambda value: value if len(value) <= 42 else f"{value[:39]}...")
        )
        support = support.sort_values(["support", "member_count", "members"], kind="stable")
        if max_clusters is not None:
            support = support.head(int(max_clusters))

    variance_key = str(manifest["variance_iterations_key"])
    variance = tdata.uns.get(variance_key)
    if not isinstance(variance, pd.DataFrame):
        raise ValidationError(f"uns[{variance_key!r}] must be a DataFrame")
    if any(component not in variance.columns for component in component_names):
        raise ValidationError(f"uns[{variance_key!r}] lacks selected component variance columns")
    variance_values = variance[component_names].apply(pd.to_numeric, errors="coerce")
    iterations = pd.to_numeric(variance.get("iteration"), errors="coerce")
    expected_iteration_numbers = np.arange(1, int(manifest["iterations"]) + 1)
    if (
        not np.isfinite(variance_values.to_numpy(dtype=float)).all()
        or (variance_values.to_numpy(dtype=float) < 0).any()
        or len(variance) != len(expected_iteration_numbers)
        or iterations is None
        or not np.array_equal(iterations.to_numpy(), expected_iteration_numbers)
    ):
        raise ValidationError(f"uns[{variance_key!r}] must contain finite selected variances")
    mean_variance = variance_values.mean(axis=0)
    return {
        "samples": samples,
        "correlations": correlations,
        "support": support,
        "components": component_names,
        "variance": mean_variance,
        "manifest": dict(manifest),
    }


@accepts_anndata
def plot_beta_rarefaction(
    tdata: ThetaDataLike,
    *,
    key: str = K.BETA_RAREFACTION,
    components: tuple[int, int] = (0, 1),
    color: str | None = None,
    error: Literal["none", "sd", "confidence"] = "confidence",
    max_clusters: int | None = 20,
    label_samples: bool = True,
    palette: list[str] | None = None,
    axes: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int = 200,
    theme: str | PlotTheme | None = None,
):
    """Plot jackknifed PCoA, trial correlations and cluster support.

    All panels read persisted :func:`~thetaverse.diversity.beta_rarefaction` evidence.
    The first panel shows Procrustes-aligned mean PCoA coordinates with
    component-wise repeated-trial uncertainty. The second is the trial
    distance-correlation matrix; undefined constant-distance correlations
    remain visibly masked. The third reports support for the first trial's
    internal UPGMA clades or neighbor-joining splits.
    """
    plt = _pyplot()
    plotted = _beta_rarefaction_plot_data(
        tdata,
        key=key,
        components=components,
        color=color,
        error=error,
        max_clusters=max_clusters,
    )
    if axes is None:
        fig, axes = plt.subplots(1, 3, figsize=(16.2, 4.8))
    else:
        axes = np.asarray(axes, dtype=object).ravel()
        if len(axes) != 3:
            raise ValidationError("axes must contain exactly three matplotlib axes")
        fig = axes[0].figure
        if any(axis.figure is not fig for axis in axes):
            raise ValidationError("all supplied axes must belong to one figure")
    sample_ax, correlation_ax, support_ax = axes
    samples = plotted["samples"]
    resolved_theme = get_theme(theme)
    colours = palette or list(resolved_theme.categorical)
    markers = ("o", "s", "^", "D", "P", "X", "v", "<", ">")
    if color is None:
        levels = samples["sample"].tolist()
        group_values = samples["sample"]
    else:
        group_values = samples[color]
        levels = list(dict.fromkeys(group_values.astype(str).tolist()))
    colour_map = {level: colours[index % len(colours)] for index, level in enumerate(levels)}
    legend_seen: set[str] = set()
    for _, row in samples.iterrows():
        level = str(row[color]) if color is not None else str(row["sample"])
        level_index = levels.index(level)
        legend_label = level if color is not None and level not in legend_seen else None
        sample_ax.errorbar(
            float(row["x"]),
            float(row["y"]),
            xerr=np.array([[float(row["x_minus"])], [float(row["x_plus"])]]),
            yerr=np.array([[float(row["y_minus"])], [float(row["y_plus"])]]),
            fmt=markers[level_index % len(markers)],
            color=colour_map[level],
            ecolor=colour_map[level],
            elinewidth=1.0,
            capsize=2.5,
            markeredgecolor="white",
            markeredgewidth=0.7,
            markersize=7,
            alpha=0.88,
            label=legend_label,
        )
        legend_seen.add(level)
        if label_samples:
            sample_ax.annotate(
                str(row["sample"]),
                (float(row["x"]), float(row["y"])),
                xytext=(4, 4),
                textcoords="offset points",
                fontsize=7,
            )
    if color is not None:
        handles, labels = sample_ax.get_legend_handles_labels()
        unique = dict(zip(labels, handles))
        sample_ax.legend(unique.values(), unique.keys(), title=color, frameon=False, fontsize=7)
    component_names = plotted["components"]
    variance = plotted["variance"]
    sample_ax.set_xlabel(f"{component_names[0]} (mean {float(variance.iloc[0]):.1%})")
    sample_ax.set_ylabel(f"{component_names[1]} (mean {float(variance.iloc[1]):.1%})")
    sample_ax.axhline(0.0, color="#777777", linewidth=0.6, alpha=0.5)
    sample_ax.axvline(0.0, color="#777777", linewidth=0.6, alpha=0.5)
    sample_ax.set_title(f"Jackknifed PCoA · {error} uncertainty")

    correlation_values = np.ma.masked_invalid(plotted["correlations"].to_numpy(dtype=float))
    cmap = plt.get_cmap(resolved_theme.diverging).with_extremes(bad="#D9D9D9")
    image = correlation_ax.imshow(correlation_values, vmin=-1.0, vmax=1.0, cmap=cmap)
    trial_labels = plotted["correlations"].index.astype(str).tolist()
    correlation_ax.set_xticks(range(len(trial_labels)), trial_labels, rotation=90, fontsize=6)
    correlation_ax.set_yticks(range(len(trial_labels)), trial_labels, fontsize=6)
    if len(trial_labels) <= 12:
        for row in range(len(trial_labels)):
            for column in range(len(trial_labels)):
                value = plotted["correlations"].iat[row, column]
                correlation_ax.text(
                    column,
                    row,
                    "NA" if not np.isfinite(value) else f"{value:.2f}",
                    ha="center",
                    va="center",
                    fontsize=6,
                    color="black",
                )
    fig.colorbar(image, ax=correlation_ax, fraction=0.046, pad=0.04, label="correlation")
    correlation_ax.set_title(
        f"Trial distance correlation · {plotted['manifest']['correlation_method']}"
    )

    support = plotted["support"]
    if support.empty:
        support_ax.text(0.5, 0.5, "No internal split", ha="center", va="center")
        support_ax.set_xticks([])
        support_ax.set_yticks([])
    else:
        positions = np.arange(len(support))
        support_values = support["support"].to_numpy(dtype=float)
        support_ax.barh(
            positions,
            support_values,
            color=plt.get_cmap(resolved_theme.sequential)(support_values),
            edgecolor="white",
            linewidth=0.6,
        )
        support_ax.set_yticks(positions, support["label"].astype(str), fontsize=7)
        support_ax.set_xlim(0.0, 1.0)
        support_ax.axvline(0.5, color="#777777", linestyle=":", linewidth=0.8)
        for position, value in zip(positions, support_values, strict=True):
            support_ax.text(
                min(value + 0.02, 0.98), position, f"{value:.0%}", va="center", fontsize=7
            )
        support_ax.invert_yaxis()
        support_ax.set_xlabel("support across non-reference trials")
    support_ax.set_title(
        f"{str(plotted['manifest']['clustering_method']).upper()} base-tree support"
    )
    manifest = plotted["manifest"]
    fig.suptitle(
        f"Beta rarefaction · {manifest['metric']} · depth {manifest['sampling_depth']} · "
        f"{manifest['iterations']} trials",
        y=1.02,
    )
    _finish(fig, axes, save, dpi, theme=theme)
    return axes


@accepts_anndata
def plot_rarefaction(
    tdata: ThetaDataLike,
    *,
    key: str = K.RAREFACTION,
    metric: str | None = None,
    group_key: str | None = None,
    summary: Literal["sample", "group"] = "sample",
    error: Literal["none", "sd", "confidence"] = "none",
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int = 200,
    palette: list[str] | None = None,
    theme: str | PlotTheme | None = None,
):
    """Plot rarefaction curves stored by :func:`~thetaverse.diversity.rarefaction_curve`.

    Parameters
    ----------
    tdata
        Assay with a long-form table in ``uns[key]`` (columns ``sample``,
        ``depth``, ``value``).
    metric
        Metric to display. Required when the stored analysis contains more
        than one metric.
    group_key
        Colour and line-style curves by an ``obs`` column when provided.
    summary
        Draw every sample (historical default) or one group mean curve.
    error
        ``"sd"`` or the stored empirical ``"confidence"`` interval. Group
        intervals summarize sample-level curve values; sample intervals
        summarize repeated rarefaction draws.
    """
    plt = _pyplot()
    table, metric_name, confidence_level = _rarefaction_plot_data(
        tdata,
        key=key,
        metric=metric,
        group_key=group_key,
        summary=summary,
        error=error,
    )

    if ax is None:
        fig, ax = plt.subplots(figsize=(6.5, 4.5))
    else:
        fig = ax.figure

    colours = palette or list(get_theme(theme).categorical)
    line_styles = ("-", "--", "-.", ":")

    if group_key:
        levels = list(dict.fromkeys(table["group"].tolist()))
        colour_map = {lvl: colours[i % len(colours)] for i, lvl in enumerate(levels)}
        for series, sub in table.groupby("series", sort=False):
            lvl = str(sub["group"].iloc[0])
            index = levels.index(lvl)
            ax.plot(
                sub["depth"],
                sub["value"],
                color=colour_map[lvl],
                linestyle=line_styles[index % len(line_styles)],
                marker=("o", "s", "^", "D")[index % 4] if summary == "group" else None,
                markersize=4.5,
                alpha=0.9 if summary == "group" else 0.72,
                linewidth=2.0 if summary == "group" else 1.1,
                label=lvl
                if summary == "group"
                or series == table.loc[table["group"] == lvl, "series"].iloc[0]
                else None,
            )
            if error != "none":
                ax.fill_between(
                    sub["depth"].to_numpy(dtype=float),
                    sub["lower"].to_numpy(dtype=float),
                    sub["upper"].to_numpy(dtype=float),
                    color=colour_map[lvl],
                    alpha=0.14,
                    linewidth=0,
                )
        handles, labels = ax.get_legend_handles_labels()
        by_label = dict(zip(labels, handles))
        if by_label:
            ax.legend(by_label.values(), by_label.keys(), title=group_key, frameon=False)
    else:
        for i, (series, sub) in enumerate(table.groupby("series", sort=False)):
            ax.plot(
                sub["depth"],
                sub["value"],
                color=colours[i % len(colours)],
                linestyle=line_styles[i % len(line_styles)],
                alpha=0.8,
                linewidth=1.2,
                label=str(series) if tdata.n_obs <= 12 else None,
            )
            if error != "none":
                ax.fill_between(
                    sub["depth"].to_numpy(dtype=float),
                    sub["lower"].to_numpy(dtype=float),
                    sub["upper"].to_numpy(dtype=float),
                    color=colours[i % len(colours)],
                    alpha=0.12,
                    linewidth=0,
                )
        if tdata.n_obs <= 12:
            ax.legend(frameon=False, fontsize=7, loc="best")

    ax.set_xlabel("sequencing depth")
    ax.set_ylabel(metric_name)
    title = "Alpha rarefaction"
    if summary == "group":
        title += " · group mean"
    if error == "confidence":
        title += f" · {confidence_level:.0%} interval"
    elif error == "sd":
        title += " · ±1 SD"
    ax.set_title(title)
    ax.spines[["top", "right"]].set_visible(False)
    _finish(fig, ax, save, dpi, theme=theme)
    return ax
