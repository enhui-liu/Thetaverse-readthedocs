"""High-level, analysis-aware visualisations.

These functions are the task-oriented layer above the small plotting
primitives in :mod:`thetaverse.pl.common`.  They deliberately accept a
``ThetaData`` (or an AnnData through :func:`accepts_anndata`), use the same
layer and annotation semantics as ``pp``/``tl``, and return a regular
matplotlib ``Axes`` so they compose naturally in notebooks and reports.
"""

from __future__ import annotations

import os
from collections.abc import Mapping, Sequence
from typing import TYPE_CHECKING, Any, Literal

import numpy as np
import pandas as pd

from ..core import keys as K
from ..core._bridge import ThetaDataLike, accepts_anndata
from ..core.exceptions import ValidationError
from ..core.lazy import require
from ._theme import PlotTheme, apply_axes_style, get_theme, resolve_colors, save_figure

if TYPE_CHECKING:  # pragma: no cover - import-time only for type checkers
    from ..longitudinal._generalized_mixed import (
        GeneralizedMixedEffectsResult,
        GeneralizedMixedEffectsScreenResult,
    )
    from ..longitudinal._longitudinal import (
        LinearMixedEffectsResult,
        TimeVaryingExposureResult,
    )
    from ..longitudinal._nonlinear_mixed import NonlinearMixedEffectsResult

__all__ = [
    "plot_composition",
    "plot_sample_proportion",
    "plot_taxa_barplot",
    "plot_feature_dotplot",
    "plot_feature_heatmap",
    "plot_feature_scores",
    "plot_classifier_coefficients",
    "plot_classifier_permutation_importance",
    "plot_functional_profile",
    "plot_enrichment_dotplot",
    "plot_association_summary",
    "plot_qc_summary",
    "plot_cross_cohort_performance",
    "plot_mag_quality",
    "plot_mimag_quality",
    "plot_longitudinal_volatility",
    "plot_longitudinal_effects",
]


def _pyplot():
    """Load matplotlib lazily and select a headless backend when appropriate."""
    matplotlib = require("matplotlib", purpose="to render plots")
    if "matplotlib.pyplot" not in __import__("sys").modules:
        matplotlib.use("Agg")
    return require("matplotlib.pyplot", purpose="to render plots")


def _finish(fig, ax, save: str | os.PathLike[str] | None, dpi: int, theme=None):
    apply_axes_style(ax, theme=theme)
    fig.tight_layout()
    if save is not None:
        save_figure(fig, save, dpi=dpi)
    return ax


def _matrix(tdata: ThetaDataLike, layer: str | None) -> pd.DataFrame:
    matrix = tdata.get_matrix(layer).apply(pd.to_numeric, errors="coerce")
    if matrix.empty:
        raise ValidationError("Cannot draw a plot from an empty feature matrix")
    if not np.isfinite(matrix.to_numpy(dtype=float)).all():
        raise ValidationError(
            "The plotting matrix contains missing, non-numeric or non-finite measurements; "
            "select an explicitly measured matrix before plotting, rather than replacing missing values with zero"
        )
    return matrix.astype(float)


CompositionLayout = Literal["group", "sample"]


def _resolve_layout(layout: str | None) -> str:
    name = "group" if layout is None else str(layout).strip().lower()
    if name not in {"group", "sample"}:
        raise ValidationError("layout must be 'group' or 'sample'")
    return name


def _feature_colours(
    columns: Sequence[object],
    *,
    palette: str | Sequence[str] | Mapping[object, str] | None,
    theme: Any,
    other_label: str,
) -> list[str]:
    """Resolve stacked-bar colours, greying ``other_label``."""
    if isinstance(palette, str) and palette.strip().lower() == "phylum":
        from ._palette import phylum_colors

        colours = phylum_colors(columns)
    else:
        colours = resolve_colors(columns, palette=palette, theme=theme)
    other_name = str(other_label)
    return [
        "#BDBDBD" if str(column) == other_name else colours[index]
        for index, column in enumerate(columns)
    ]


def _samples_by_group(
    plotted: pd.DataFrame,
    tdata: ThetaDataLike,
    group_key: str,
) -> tuple[pd.DataFrame, pd.Series]:
    """Keep per-sample rows, ordered by ``group_key``."""
    if group_key not in tdata.obs.columns:
        raise KeyError(f"group_key {group_key!r} is not in tdata.obs")
    groups = tdata.obs.reindex(plotted.index)[group_key]
    valid = groups.notna()
    if not valid.any():
        raise ValidationError(f"group_key {group_key!r} has no non-missing values")
    plotted = plotted.loc[valid]
    groups = groups.loc[valid]
    order = groups.sort_values(kind="stable").index
    return plotted.loc[order], groups.loc[order]


def _composition_frame(
    tdata: ThetaDataLike,
    *,
    top_n: int,
    layer: str | None,
    group_key: str | None,
    normalize: bool,
    other_label: str,
    layout: str = "group",
) -> tuple[pd.DataFrame, pd.Series | None]:
    """Rank features, pool Other, then aggregate or keep samples."""
    resolved_layout = _resolve_layout(layout)
    if resolved_layout == "sample" and group_key is None:
        raise ValidationError("layout='sample' requires group_key to order bars by group")
    matrix = _matrix(tdata, layer)
    if matrix.to_numpy().min() < 0:
        raise ValidationError(
            "plot_composition needs non-negative abundances; choose counts or relative, "
            "not a CLR layer"
        )
    if (
        isinstance(top_n, (bool, np.bool_))
        or not isinstance(top_n, (int, np.integer))
        or int(top_n) < 1
    ):
        raise ValidationError("top_n must be a positive integer")

    totals = matrix.sum(axis=0).sort_values(ascending=False)
    selected = totals.head(int(top_n)).index.tolist()
    plotted = matrix.loc[:, selected].copy()
    remainder = matrix.drop(columns=selected)
    if not remainder.empty:
        plotted[other_label] = remainder.sum(axis=1)
    if normalize:
        row_totals = plotted.sum(axis=1).replace(0, np.nan)
        plotted = plotted.div(row_totals, axis=0).fillna(0.0)

    sample_groups: pd.Series | None = None
    if group_key is not None:
        if resolved_layout == "sample":
            plotted, sample_groups = _samples_by_group(plotted, tdata, group_key)
        else:
            if group_key not in tdata.obs.columns:
                raise KeyError(f"group_key {group_key!r} is not in tdata.obs")
            groups = tdata.obs.loc[plotted.index, group_key]
            if groups.notna().sum() == 0:
                raise ValidationError(f"group_key {group_key!r} has no non-missing values")
            plotted = (
                plotted.assign(__group=groups).groupby("__group", sort=False, observed=True).mean()
            )
    return plotted, sample_groups


def _draw_stacked_composition(
    ax: Any,
    plotted: pd.DataFrame,
    *,
    colours: Sequence[str],
    other_label: str,
    groups: pd.Series | None = None,
    theme: Any = None,
) -> np.ndarray:
    """Draw stacked bars with hatch, optional group separators and tick colours."""
    hatches = ("", "///", "\\\\", "xx", "..", "++", "oo", "--")
    bottom = np.zeros(len(plotted), dtype=float)
    x = np.arange(len(plotted))
    for index, feature in enumerate(plotted.columns):
        values = plotted[feature].to_numpy(dtype=float)
        colour = "#BDBDBD" if str(feature) == other_label else colours[index]
        ax.bar(
            x,
            values,
            bottom=bottom,
            width=0.86,
            color=colour,
            hatch=hatches[index % len(hatches)],
            edgecolor="white",
            linewidth=0.35,
            label=str(feature),
        )
        bottom += values
    ax.set_xticks(x)
    ax.set_xticklabels([str(label) for label in plotted.index], rotation=45, ha="right")
    if groups is not None and len(groups):
        labels = groups.astype(str)
        group_colours = resolve_colors(labels.tolist(), theme=theme)
        for tick, colour in zip(ax.get_xticklabels(), group_colours, strict=True):
            tick.set_color(colour)
        previous = None
        for position, value in enumerate(labels.tolist()):
            if previous is not None and value != previous:
                ax.axvline(position - 0.5, color="#9e9e9e", linewidth=0.7, linestyle="--", zorder=0)
            previous = value
    return bottom


def plot_cross_cohort_performance(
    result: Mapping[str, Any] | pd.DataFrame,
    *,
    cohort: str = "held_out_cohort",
    score: str = "score",
    baseline: str = "baseline",
    target: float | None = 0.70,
    show_counts: bool = True,
    theme: str | PlotTheme | None = None,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int | None = None,
):
    """Plot honest held-out classification performance as a lollipop chart.

    ``result`` may be the dictionary returned by
    :func:`thetaverse.ml.cross_cohort_classify`, its ``folds`` DataFrame, or a
    result from :func:`thetaverse.ml.predefined_split_classify`. Every held-out
    cohort remains visible in the multi-cohort form; a predefined result shows
    its declared train-to-test boundary. Baseline and target remain separate
    from the observed score.
    """
    plt = _pyplot()
    resolved_theme = get_theme(theme)
    scoring = "score"
    predefined = False
    if isinstance(result, Mapping):
        scoring = str(result.get("scoring", scoring))
        table = result.get("folds")
        if table is None and {
            "split_key",
            "train_value",
            "test_value",
            score,
            baseline,
        } <= set(result):
            predefined = True
            table = pd.DataFrame(
                {
                    cohort: [f"{result['train_value']} → {result['test_value']}"],
                    score: [result[score]],
                    baseline: [result[baseline]],
                    "n_test": [result.get("n_test")],
                }
            )
    else:
        table = result
    if not isinstance(table, pd.DataFrame):
        raise ValidationError(
            "cross-cohort performance needs a folds DataFrame or classification result"
        )
    missing = [column for column in (cohort, score, baseline) if column not in table]
    if missing:
        raise ValidationError(f"Cross-cohort folds table is missing column(s) {missing}")
    if target is not None and not 0 <= target <= 1:
        raise ValidationError("target must be between zero and one or None")

    plotted = table.copy()
    plotted[cohort] = plotted[cohort].astype(str)
    if plotted.empty or plotted[cohort].duplicated().any():
        raise ValidationError("Cross-cohort folds must contain unique held-out cohorts")
    for column in (score, baseline):
        plotted[column] = pd.to_numeric(plotted[column], errors="coerce")
    values = plotted[[score, baseline]].to_numpy(dtype=float)
    if not np.all(np.isfinite(values)) or np.any(values < 0) or np.any(values > 1):
        raise ValidationError("Cross-cohort scores and baselines must be finite in [0, 1]")

    if ax is None:
        fig, ax = plt.subplots(figsize=(8.0, max(4.4, 0.58 * len(plotted) + 2.0)))
    else:
        fig = ax.figure
    positions = np.arange(len(plotted), dtype=float)
    score_values = plotted[score].to_numpy(dtype=float)
    baseline_values = plotted[baseline].to_numpy(dtype=float)
    colours = resolve_colors(["at or above target", "below target"], theme=resolved_theme)
    labelled_high = False
    labelled_low = False
    for index, (position, observed, chance) in enumerate(
        zip(positions, score_values, baseline_values)
    ):
        met_target = target is None or observed >= target
        point_label = None
        if met_target and not labelled_high:
            point_label = "at or above target"
            labelled_high = True
        elif not met_target and not labelled_low:
            point_label = "below target"
            labelled_low = True
        ax.hlines(position, chance, observed, color="#767676", linewidth=2.0, zorder=1)
        ax.scatter(
            [observed],
            [position],
            s=90,
            marker="o" if met_target else "X",
            color=colours[0] if met_target else colours[1],
            edgecolor="black",
            linewidth=0.6,
            zorder=3,
            label=point_label,
        )
        annotation = f"{observed:.3f}"
        if show_counts and "n_test" in plotted:
            count = pd.to_numeric(pd.Series([plotted.iloc[index]["n_test"]]), errors="coerce").iloc[
                0
            ]
            if pd.notna(count):
                annotation += f"  n={int(count)}"
        ax.text(min(observed + 0.018, 0.98), position, annotation, va="center", fontsize=9)

    macro_mean = float(score_values.mean())
    minimum_index = int(np.argmin(score_values))
    ax.axvline(
        float(np.mean(baseline_values)),
        color="#555555",
        linestyle="--",
        linewidth=1.2,
        label="baseline",
    )
    if target is not None:
        ax.axvline(
            target,
            color="#8C510A",
            linestyle=":",
            linewidth=1.6,
            label=f"target {target:.2f}",
        )
    ax.axvline(
        macro_mean,
        color="#111111",
        linestyle="-.",
        linewidth=1.4,
        label=f"macro mean {macro_mean:.3f}",
    )
    ax.scatter(
        [score_values[minimum_index]],
        [positions[minimum_index]],
        s=190,
        facecolors="none",
        edgecolors="#111111",
        linewidths=1.3,
        zorder=4,
        label=f"minimum {score_values[minimum_index]:.3f}",
    )
    ax.set_yticks(positions)
    ax.set_yticklabels(plotted[cohort].tolist())
    ax.invert_yaxis()
    ax.set_xlim(0, 1.02)
    ax.set_xlabel(f"Held-out {scoring.replace('_', ' ')}")
    ax.set_ylabel("declared split" if predefined else "held-out cohort")
    ax.set_title(
        "Predefined train/test performance" if predefined else "Leave-one-cohort-out performance"
    )
    ax.legend(frameon=False, loc="lower right", fontsize=8)
    return _finish(fig, ax, save, dpi or resolved_theme.dpi, resolved_theme)


def plot_mag_quality(
    quality: pd.DataFrame | str | os.PathLike[str],
    *,
    genome: str = "genome",
    completeness: str = "completeness",
    contamination: str = "contamination",
    genome_size: str | None = None,
    high_completeness: float = 90.0,
    high_contamination: float = 5.0,
    medium_completeness: float = 50.0,
    medium_contamination: float = 10.0,
    label_top: int = 0,
    theme: str | PlotTheme | None = None,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int | None = None,
):
    """Plot an auditable marker-based MAG quality screen.

    Every genome remains visible. Completeness and contamination define
    explicit high/medium screening regions; colour and marker shape encode the
    resulting tier redundantly, and marker area represents genome size when it
    is available. This is intentionally labelled a *screen*: completeness and
    contamination alone cannot establish the full MIMAG quality standard.
    """
    if label_top < 0:
        raise ValidationError("label_top cannot be negative")
    from ..mag._mag import summarize_mag_quality, summarize_mimag_quality

    mimag = isinstance(quality, pd.DataFrame) and "mimag_quality_tier" in quality.columns
    if mimag:
        summary = summarize_mimag_quality(
            quality,
            genome_col=genome,
            completeness_col=completeness,
            contamination_col=contamination,
            genome_size_col=genome_size,
            rrna_5s_col="rrna_5s_present",
            rrna_16s_col="rrna_16s_present",
            rrna_23s_col="rrna_23s_present",
            trna_count_col="trna_count",
            strain_heterogeneity_col="strain_heterogeneity",
            high_completeness=high_completeness,
            high_contamination=high_contamination,
            medium_completeness=medium_completeness,
            medium_contamination=medium_contamination,
        )
    else:
        summary = summarize_mag_quality(
            quality,
            genome_col=genome,
            completeness_col=completeness,
            contamination_col=contamination,
            genome_size_col=genome_size,
            high_completeness=high_completeness,
            high_contamination=high_contamination,
            medium_completeness=medium_completeness,
            medium_contamination=medium_contamination,
        )
    plt = _pyplot()
    resolved_theme = get_theme(theme)
    if ax is None:
        fig, ax = plt.subplots(figsize=(8.0, 6.5))
    else:
        fig = ax.figure

    medium_region = plt.Rectangle(
        (float(medium_completeness), 0.0),
        100.0 - float(medium_completeness),
        float(medium_contamination),
        facecolor="#E69F00",
        edgecolor="none",
        alpha=0.09,
        label=(
            f"medium screen: ≥{medium_completeness:g}% complete, "
            f"≤{medium_contamination:g}% contamination"
        ),
        zorder=0,
    )
    high_region = plt.Rectangle(
        (float(high_completeness), 0.0),
        100.0 - float(high_completeness),
        float(high_contamination),
        facecolor="#009E73",
        edgecolor="none",
        alpha=0.16,
        label=(
            f"high screen: ≥{high_completeness:g}% complete, ≤{high_contamination:g}% contamination"
        ),
        zorder=0,
    )
    ax.add_patch(medium_region)
    ax.add_patch(high_region)
    ax.axvline(float(medium_completeness), color="#9A6700", linestyle=":", linewidth=1.0)
    ax.axhline(float(medium_contamination), color="#9A6700", linestyle=":", linewidth=1.0)
    ax.axvline(float(high_completeness), color="#006B4F", linestyle="--", linewidth=1.1)
    ax.axhline(float(high_contamination), color="#006B4F", linestyle="--", linewidth=1.1)

    sizes = pd.to_numeric(summary["genome_size"], errors="coerce").to_numpy(dtype=float)
    observed_size = np.isfinite(sizes) & (sizes > 0)
    marker_sizes = np.full(len(summary), 100.0, dtype=float)
    if observed_size.any():
        logged = np.log10(sizes[observed_size])
        span = float(np.ptp(logged))
        marker_sizes[observed_size] = (
            70.0 + 280.0 * (logged - float(np.min(logged))) / span if span > 0 else 150.0
        )
    summary = summary.assign(_marker_size=marker_sizes)

    tier_order = (
        ("high-quality-evidence", "medium-screen", "low-screen")
        if mimag
        else ("high-screen", "medium-screen", "low-screen")
    )
    tier_colours = dict(
        zip(tier_order, resolve_colors(tier_order, theme=resolved_theme), strict=True)
    )
    tier_markers = (
        {"high-quality-evidence": "o", "medium-screen": "D", "low-screen": "X"}
        if mimag
        else {"high-screen": "o", "medium-screen": "D", "low-screen": "X"}
    )
    tier_field = "mimag_quality_tier" if mimag else "quality_tier"
    for tier in tier_order:
        group = summary.loc[summary[tier_field] == tier]
        if group.empty:
            continue
        ax.scatter(
            group["completeness"],
            group["contamination"],
            s=group["_marker_size"],
            color=tier_colours[tier],
            marker=tier_markers[tier],
            edgecolor="white",
            linewidth=0.8,
            alpha=0.86,
            label=f"{tier} (n={len(group)})",
            zorder=2,
        )

    if label_top:
        for _, row in summary.nsmallest(min(label_top, len(summary)), "quality_score").iterrows():
            label = str(row["genome"])
            if len(label) > 34:
                label = f"{label[:15]}…{label[-15:]}"
            ax.annotate(
                label,
                (float(row["completeness"]), float(row["contamination"])),
                xytext=(5, 5),
                textcoords="offset points",
                fontsize=8,
                alpha=0.92,
            )

    contamination_max = max(
        12.0,
        float(medium_contamination) + 2.0,
        float(summary["contamination"].max()) * 1.08,
    )
    ax.set_xlim(-2.0, 102.0)
    ax.set_ylim(-0.5, min(102.0, contamination_max))
    ax.set_xlabel("Completeness (%) ↑")
    ax.set_ylabel("Contamination (%) ↓")
    ax.set_title("MAG MIMAG marker-evidence screen" if mimag else "MAG marker-quality screen")
    ax.text(
        0.01,
        0.99,
        (
            "MIMAG-inspired marker evidence — not complete certification"
            if mimag
            else "Marker screen only — full genome standards require additional evidence"
        ),
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=8,
        color="#444444",
    )
    ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=8)
    return _finish(fig, ax, save, dpi or resolved_theme.dpi, resolved_theme)


def plot_mimag_quality(
    quality: pd.DataFrame | str | os.PathLike[str],
    *,
    genome: str = "genome",
    completeness: str = "completeness",
    contamination: str = "contamination",
    genome_size: str | None = None,
    rrna_5s_col: str | None = None,
    rrna_16s_col: str | None = None,
    rrna_23s_col: str | None = None,
    trna_count_col: str | None = None,
    strain_heterogeneity_col: str | None = None,
    high_completeness: float = 90.0,
    high_contamination: float = 5.0,
    medium_completeness: float = 50.0,
    medium_contamination: float = 10.0,
    max_strain_heterogeneity: float = 10.0,
    min_trna_count: int = 18,
    label_top: int = 0,
    theme: str | PlotTheme | None = None,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int | None = None,
):
    """Plot explicit MIMAG marker evidence without implying certification.

    This convenience wrapper runs :func:`thetaverse.mag.summarize_mimag_quality`
    and delegates to :func:`plot_mag_quality`, which uses the resulting
    evidence tiers and states the non-certification boundary on the figure.
    """
    from ..mag._mag import summarize_mimag_quality

    summary = summarize_mimag_quality(
        quality,
        genome_col=genome,
        completeness_col=completeness,
        contamination_col=contamination,
        genome_size_col=genome_size,
        rrna_5s_col=rrna_5s_col,
        rrna_16s_col=rrna_16s_col,
        rrna_23s_col=rrna_23s_col,
        trna_count_col=trna_count_col,
        strain_heterogeneity_col=strain_heterogeneity_col,
        high_completeness=high_completeness,
        high_contamination=high_contamination,
        medium_completeness=medium_completeness,
        medium_contamination=medium_contamination,
        max_strain_heterogeneity=max_strain_heterogeneity,
        min_trna_count=min_trna_count,
    )
    return plot_mag_quality(
        summary,
        genome="genome",
        completeness="completeness",
        contamination="contamination",
        genome_size="genome_size",
        high_completeness=high_completeness,
        high_contamination=high_contamination,
        medium_completeness=medium_completeness,
        medium_contamination=medium_contamination,
        label_top=label_top,
        theme=theme,
        ax=ax,
        save=save,
        dpi=dpi,
    )


@accepts_anndata
def plot_longitudinal_volatility(
    tdata: ThetaDataLike,
    *,
    subject: str,
    time: str,
    metric: str | None = None,
    feature: str | None = None,
    layer: str | None = None,
    group: str | None = None,
    aggregate: Literal["mean", "median"] = "mean",
    uncertainty: Literal["sem", "iqr"] | None = "sem",
    show_individuals: bool = True,
    palette: str | Sequence[str] | Mapping[object, str] | None = None,
    theme: str | PlotTheme | None = None,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int | None = None,
):
    """Plot repeated measurements with subject paths and group summaries.

    Exactly one numeric ``obs`` ``metric`` or matrix ``feature`` is required.
    Thin lines retain every subject trajectory; the stronger group line shows
    a mean or median at each observed state. SEM or IQR bands are optional and
    remain absent where fewer observations make them undefined. Duplicate
    subject/state samples and time-varying group labels fail explicitly.
    """
    if aggregate not in {"mean", "median"}:
        raise ValidationError("aggregate must be 'mean' or 'median'")
    if uncertainty not in {None, "sem", "iqr"}:
        raise ValidationError("uncertainty must be 'sem', 'iqr' or None")
    if not isinstance(show_individuals, bool):
        raise ValidationError("show_individuals must be boolean")
    from ..longitudinal._longitudinal import _longitudinal_observations

    observations, value_label, _source = _longitudinal_observations(
        tdata,
        subject=subject,
        time=time,
        metric=metric,
        feature=feature,
        layer=layer,
        group=group,
    )
    plotted = observations.copy()
    if "group" not in plotted:
        plotted["group"] = "all samples"
    levels = list(dict.fromkeys(plotted["group"]))
    resolved_theme = get_theme(theme)
    colours = resolve_colors(levels, palette=palette, theme=resolved_theme)
    colour_by_group = dict(zip(levels, colours))
    markers = ("o", "s", "D", "^", "v", "P", "X")
    lines = ("-", "--", "-.", ":")
    marker_by_group = {level: markers[index % len(markers)] for index, level in enumerate(levels)}
    line_by_group = {level: lines[index % len(lines)] for index, level in enumerate(levels)}

    plt = _pyplot()
    if ax is None:
        fig, ax = plt.subplots(figsize=(8.8, 5.3))
    else:
        fig = ax.figure
    if show_individuals:
        for _subject_id, block in plotted.groupby("subject", sort=False):
            level = str(block["group"].iloc[0])
            ax.plot(
                block["time"],
                block["value"],
                color=colour_by_group[level],
                linewidth=0.9,
                alpha=0.24,
                zorder=1,
            )

    for level in levels:
        block = plotted.loc[plotted["group"] == level]
        grouped = block.groupby("time", sort=True)["value"]
        center = grouped.mean() if aggregate == "mean" else grouped.median()
        lower: pd.Series | None = None
        upper: pd.Series | None = None
        if uncertainty == "sem":
            spread = grouped.std(ddof=1).div(np.sqrt(grouped.count()))
            lower, upper = center - spread, center + spread
        elif uncertainty == "iqr":
            lower, upper = grouped.quantile(0.25), grouped.quantile(0.75)
        if lower is not None and upper is not None:
            finite = np.isfinite(lower.to_numpy(dtype=float)) & np.isfinite(
                upper.to_numpy(dtype=float)
            )
            if finite.any():
                states = center.index.to_numpy(dtype=float)
                ax.fill_between(
                    states,
                    lower.to_numpy(dtype=float),
                    upper.to_numpy(dtype=float),
                    where=finite,
                    color=colour_by_group[level],
                    alpha=0.14,
                    linewidth=0,
                    zorder=2,
                )
        n_subjects = int(block["subject"].nunique())
        ax.plot(
            center.index.to_numpy(dtype=float),
            center.to_numpy(dtype=float),
            color=colour_by_group[level],
            marker=marker_by_group[level],
            linestyle=line_by_group[level],
            linewidth=2.3,
            markersize=6.5,
            markeredgecolor="white",
            markeredgewidth=0.7,
            label=f"{level} (n={n_subjects})",
            zorder=4,
        )

    ax.set_xlabel(str(time))
    ax.set_ylabel(value_label)
    ax.set_title("Longitudinal volatility")
    ax.grid(color="#D5D8DC", linewidth=0.7, alpha=0.7)
    ax.legend(frameon=False, fontsize=8, loc="best")
    return _finish(fig, ax, save, dpi or resolved_theme.dpi, resolved_theme)


def _longitudinal_coefficients(
    result: (
        LinearMixedEffectsResult
        | TimeVaryingExposureResult
        | GeneralizedMixedEffectsResult
        | GeneralizedMixedEffectsScreenResult
        | NonlinearMixedEffectsResult
        | Mapping[str, Any]
        | ThetaDataLike
    ),
    *,
    key: str,
) -> tuple[pd.DataFrame, Mapping[str, Any]]:
    from ..longitudinal._generalized_mixed import (
        GeneralizedMixedEffectsResult,
        GeneralizedMixedEffectsScreenResult,
    )
    from ..longitudinal._longitudinal import (
        LinearMixedEffectsResult,
        TimeVaryingExposureResult,
    )
    from ..longitudinal._nonlinear_mixed import NonlinearMixedEffectsResult

    payload: Any = result
    if isinstance(
        result,
        (
            LinearMixedEffectsResult,
            TimeVaryingExposureResult,
            GeneralizedMixedEffectsResult,
            GeneralizedMixedEffectsScreenResult,
            NonlinearMixedEffectsResult,
        ),
    ):
        return result.coefficients.copy(deep=True), result.diagnostics
    if hasattr(result, "uns") and not isinstance(result, Mapping):
        if key not in result.uns:
            raise ValidationError(
                f"No mixed-effects result at uns[{key!r}]; "
                "run longitudinal.linear_mixed_effects first"
            )
        payload = result.uns[key]
    if not isinstance(payload, Mapping):
        raise ValidationError(
            "longitudinal effects plot requires a mixed-effects result, result mapping, "
            "ThetaData, or AnnData"
        )
    coefficients = payload.get("coefficients")
    diagnostics = payload.get("diagnostics", {})
    if not isinstance(coefficients, pd.DataFrame):
        raise ValidationError("mixed-effects result lacks a coefficients DataFrame")
    if not isinstance(diagnostics, Mapping):
        raise ValidationError("mixed-effects diagnostics must be a mapping")
    return coefficients.copy(deep=True), diagnostics


def plot_longitudinal_effects(
    result: (
        LinearMixedEffectsResult
        | TimeVaryingExposureResult
        | GeneralizedMixedEffectsResult
        | GeneralizedMixedEffectsScreenResult
        | NonlinearMixedEffectsResult
        | Mapping[str, Any]
        | ThetaDataLike
    ),
    *,
    key: str = K.LONGITUDINAL_MIXED_EFFECTS,
    include_intercept: bool = False,
    order: Literal["model", "estimate", "significance"] = "model",
    significance: float = 0.05,
    show_pvalues: bool = True,
    max_terms: int | None = None,
    theme: str | PlotTheme | None = None,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int | None = None,
):
    """Draw a confidence-interval forest plot for longitudinal fixed effects.

    The input may be the returned linear, time-varying exposure or generalized mixed-effects result,
    its serialisable mapping, or a ThetaData/AnnData containing the result in
    ``uns[key]``. Filled circles mark effects below ``significance`` and open
    diamonds mark the remaining terms, so statistical status is not encoded by
    colour alone. ``max_terms`` is opt-in; by default no model term is hidden.
    """
    if not isinstance(include_intercept, bool):
        raise ValidationError("include_intercept must be boolean")
    if order not in {"model", "estimate", "significance"}:
        raise ValidationError("order must be 'model', 'estimate', or 'significance'")
    if isinstance(significance, bool) or not np.isfinite(float(significance)):
        raise ValidationError("significance must be finite and strictly between zero and one")
    threshold = float(significance)
    if not 0 < threshold < 1:
        raise ValidationError("significance must be finite and strictly between zero and one")
    if not isinstance(show_pvalues, bool):
        raise ValidationError("show_pvalues must be boolean")
    if max_terms is not None and (
        isinstance(max_terms, bool) or not isinstance(max_terms, int) or max_terms < 1
    ):
        raise ValidationError("max_terms must be a positive integer or None")

    table, diagnostics = _longitudinal_coefficients(result, key=str(key))
    required = {"estimate", "std_error", "p_value", "ci_lower", "ci_upper"}
    if missing := sorted(required - set(table.columns)):
        raise ValidationError(f"mixed-effects coefficients are missing columns {missing}")
    numeric = table.loc[:, sorted(required)].apply(pd.to_numeric, errors="coerce")
    if not np.isfinite(numeric.to_numpy(dtype=float)).all():
        raise ValidationError("mixed-effects coefficients must contain finite numeric values")
    table.loc[:, numeric.columns] = numeric
    if ((table["p_value"] < 0) | (table["p_value"] > 1)).any():
        raise ValidationError("mixed-effects p-values must be between zero and one")
    if (table["ci_lower"] > table["estimate"]).any() or (
        table["ci_upper"] < table["estimate"]
    ).any():
        raise ValidationError("each confidence interval must contain its point estimate")
    if not include_intercept:
        table = table.drop(index="Intercept", errors="ignore")
    if table.empty:
        raise ValidationError("no fixed-effect terms remain to plot")
    table = table.assign(_model_order=np.arange(table.shape[0]))
    if order == "estimate":
        table = table.sort_values(["estimate", "_model_order"], kind="stable")
    elif order == "significance":
        table = table.sort_values(["p_value", "_model_order"], kind="stable")
    if max_terms is not None and table.shape[0] > max_terms:
        if order == "model":
            selected = table.nsmallest(max_terms, "p_value").index
            table = table.loc[table.index.isin(selected)]
        else:
            table = table.iloc[:max_terms]

    resolved_theme = get_theme(theme)
    plt = _pyplot()
    if ax is None:
        height = max(3.8, 0.48 * table.shape[0] + 1.8)
        fig, ax = plt.subplots(figsize=(9.2, height))
    else:
        fig = ax.figure
    positions = np.arange(table.shape[0], dtype=float)
    estimate_values = table["estimate"].to_numpy(dtype=float)
    lower = table["ci_lower"].to_numpy(dtype=float)
    upper = table["ci_upper"].to_numpy(dtype=float)
    significant = table["p_value"].to_numpy(dtype=float) < threshold
    ax.hlines(positions, lower, upper, color="#566573", linewidth=1.5, zorder=2)
    ax.scatter(
        estimate_values[~significant],
        positions[~significant],
        s=46,
        marker="D",
        facecolors="white",
        edgecolors="#566573",
        linewidths=1.4,
        label=f"p ≥ {threshold:g}",
        zorder=4,
    )
    ax.scatter(
        estimate_values[significant],
        positions[significant],
        s=54,
        marker="o",
        color=resolved_theme.categorical[0],
        edgecolors="white",
        linewidths=0.7,
        label=f"p < {threshold:g}",
        zorder=5,
    )
    ax.axvline(0.0, color="#7F8C8D", linewidth=1.0, linestyle="--", zorder=1)
    if show_pvalues:
        span = max(float(np.max(upper) - np.min(lower)), 1e-9)
        for position, high, pvalue in zip(positions, upper, table["p_value"].to_numpy()):
            label = "p<0.001" if pvalue < 0.001 else f"p={pvalue:.3f}"
            ax.text(high + 0.018 * span, position, label, va="center", fontsize=8)
        ax.set_xlim(
            float(np.min(lower) - 0.04 * span),
            float(np.max(upper) + 0.22 * span),
        )
    ax.set_yticks(positions, labels=[str(term) for term in table.index])
    ax.invert_yaxis()
    ax.set_xlabel("fixed-effect estimate with confidence interval")
    ax.set_ylabel("model term")
    title = "Longitudinal mixed-effects model"
    if diagnostics.get("n_observations") and diagnostics.get("n_subjects"):
        title += (
            f" — n={int(diagnostics['n_observations'])}, subjects={int(diagnostics['n_subjects'])}"
        )
    ax.set_title(title)
    ax.grid(axis="x", color="#D5D8DC", linewidth=0.7, alpha=0.7)
    ax.legend(frameon=False, fontsize=8, loc="best")
    return _finish(fig, ax, save, dpi or resolved_theme.dpi, resolved_theme)


@accepts_anndata
def plot_composition(
    tdata: ThetaDataLike,
    *,
    top_n: int = 12,
    layer: str | None = None,
    group_key: str | None = None,
    normalize: bool = True,
    other_label: str = "Other",
    layout: CompositionLayout = "group",
    palette: str | Sequence[str] | Mapping[object, str] | None = None,
    theme: str | PlotTheme | None = None,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int | None = None,
):
    """Plot top-feature composition, optionally aggregated by sample group.

    This is the recommended high-level composition plot for a study.  Features
    are ranked globally, the remainder is pooled into ``other_label``, and a
    group key produces one mean composition per group instead of a crowded bar
    for every sample.  Negative values (for example a CLR layer) are rejected
    because stacked composition has no meaningful interpretation for them.
    Pass ``palette=\"sc\"`` (28 hues) or ``theme=\"notebook\"`` for many-taxon
    bars; the publication theme stays on colour-blind Okabe–Ito.

    ``layout=\"sample\"`` keeps one
    stacked bar per sample, ordered by ``group_key``, with group separators.
    Default ``layout=\"group\"`` is unchanged so publication hashes stay put.
    """
    plt = _pyplot()
    resolved_theme = get_theme(theme)
    resolved_layout = _resolve_layout(layout)
    plotted, sample_groups = _composition_frame(
        tdata,
        top_n=top_n,
        layer=layer,
        group_key=group_key,
        normalize=normalize,
        other_label=other_label,
        layout=resolved_layout,
    )

    if ax is None:
        width = max(6.0, 0.36 * len(plotted) + 2.4)
        fig, ax = plt.subplots(figsize=(width, 5.2))
    else:
        fig = ax.figure

    colours = _feature_colours(
        plotted.columns, palette=palette, theme=resolved_theme, other_label=other_label
    )
    bottom = _draw_stacked_composition(
        ax,
        plotted,
        colours=colours,
        other_label=other_label,
        groups=sample_groups,
        theme=resolved_theme,
    )
    sample_layout = resolved_layout == "sample"
    ax.set_xlabel("sample" if sample_layout or group_key is None else group_key)
    ax.set_ylabel("relative abundance" if normalize else "abundance")
    if sample_layout:
        ax.set_title(f"Community composition by {group_key}")
    elif group_key:
        ax.set_title("Community composition")
    else:
        ax.set_title(f"Top {top_n} features")
    ax.set_ylim(0, 1 if normalize else max(float(bottom.max()), 1.0) * 1.05)
    ax.legend(
        title="feature", bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False, fontsize=8
    )
    return _finish(fig, ax, save, dpi or resolved_theme.dpi, resolved_theme)


@accepts_anndata
def plot_sample_proportion(
    tdata: ThetaDataLike,
    *,
    group_key: str,
    top_n: int = 12,
    layer: str | None = None,
    normalize: bool = True,
    other_label: str = "Other",
    palette: str | Sequence[str] | Mapping[object, str] | None = None,
    theme: str | PlotTheme | None = None,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int | None = None,
):
    """Per-sample stacked composition ordered by group.

    Requires ``group_key``. This is ``plot_composition(..., layout=\"sample\")``
    so the ranked Top-N / Other contract stays shared with the grouped mean bars.
    """
    if not isinstance(group_key, str) or not group_key.strip():
        raise ValidationError("plot_sample_proportion requires a non-empty group_key")
    return plot_composition(
        tdata,
        top_n=top_n,
        layer=layer,
        group_key=group_key,
        normalize=normalize,
        other_label=other_label,
        layout="sample",
        palette=palette,
        theme=theme,
        ax=ax,
        save=save,
        dpi=dpi,
    )


def _taxa_barplot_data(
    tdata: ThetaDataLike,
    *,
    rank: str,
    taxonomy_key: str,
    top_n: int,
    layer: str | None,
    group_key: str | None,
    normalize: bool,
    other_label: str,
    layout: str = "group",
) -> tuple[pd.DataFrame, str, pd.Series | None]:
    """Prepare one taxonomy-collapsed table for static or interactive rendering."""
    resolved_layout = _resolve_layout(layout)
    if resolved_layout == "sample" and group_key is None:
        raise ValidationError("layout='sample' requires group_key to order bars by group")
    matrix = _matrix(tdata, layer)
    if matrix.empty or matrix.shape[1] == 0:
        raise ValidationError("plot_taxa_barplot needs at least one sample and feature")
    if (matrix.to_numpy(dtype=float) < 0.0).any():
        raise ValidationError(
            "plot_taxa_barplot needs non-negative abundances; choose counts or relative, "
            "not a CLR layer"
        )
    if (
        isinstance(top_n, (bool, np.bool_))
        or not isinstance(top_n, (int, np.integer))
        or int(top_n) < 1
    ):
        raise ValidationError("top_n must be a positive integer")
    if not isinstance(normalize, (bool, np.bool_)):
        raise ValidationError("normalize must be a boolean")
    rank_name = str(rank).strip()
    taxonomy_name = str(taxonomy_key).strip()
    if not rank_name:
        raise ValidationError("rank must be a non-empty string")
    if not taxonomy_name:
        raise ValidationError("taxonomy_key must be a non-empty string")
    if not isinstance(other_label, str) or not other_label.strip():
        raise ValidationError("other_label must be a non-empty string")
    other_label = other_label.strip()

    from ..taxonomy._taxonomy import TAXONOMIC_RANKS, split_taxonomy

    annotations = tdata.var.reindex(matrix.columns)
    if rank_name in annotations.columns:
        labels = annotations[rank_name]
    elif taxonomy_name in annotations.columns:
        lineage = annotations[taxonomy_name]
        labels = split_taxonomy(lineage)[rank_name] if rank_name in TAXONOMIC_RANKS else lineage
    else:
        raise ValidationError(
            f"No taxonomy rank {rank_name!r} or lineage column {taxonomy_name!r} in tdata.var. "
            f"Available: {list(annotations.columns)}"
        )
    labels = labels.astype("string").fillna("Unclassified").astype(str).str.strip()
    labels = labels.mask(labels.eq("") | labels.str.casefold().eq("nan"), "Unclassified")

    # Transpose before grouping so this remains compatible with pandas versions
    # that deprecate DataFrame.groupby(axis=1).
    collapsed = matrix.T.groupby(labels, sort=False, observed=True).sum().T
    if collapsed.empty or collapsed.shape[1] == 0:
        raise ValidationError("No taxonomic groups remain after aggregation")
    totals = collapsed.sum(axis=0).sort_values(ascending=False, kind="stable")
    selected = totals.head(int(top_n)).index.tolist()
    plotted = collapsed.loc[:, selected].copy()
    remainder = collapsed.drop(columns=selected)
    if not remainder.empty:
        remainder_total = remainder.sum(axis=1)
        if other_label in plotted.columns:
            plotted[other_label] = plotted[other_label] + remainder_total
        else:
            plotted[other_label] = remainder_total
    if normalize:
        row_totals = plotted.sum(axis=1).replace(0.0, np.nan)
        plotted = plotted.div(row_totals, axis=0).fillna(0.0)

    sample_groups: pd.Series | None = None
    if group_key is not None:
        if resolved_layout == "sample":
            plotted, sample_groups = _samples_by_group(plotted, tdata, group_key)
        else:
            if group_key not in tdata.obs.columns:
                raise KeyError(f"group_key {group_key!r} is not in tdata.obs")
            groups = tdata.obs.reindex(plotted.index)[group_key]
            if groups.notna().sum() == 0:
                raise ValidationError(f"group_key {group_key!r} has no non-missing values")
            plotted = (
                plotted.assign(__group=groups)
                .dropna(subset=["__group"])
                .groupby("__group", sort=False, observed=True)
                .mean()
            )
    return plotted, rank_name, sample_groups


@accepts_anndata
def plot_taxa_barplot(
    tdata: ThetaDataLike,
    *,
    rank: str = "phylum",
    taxonomy_key: str = "taxonomy",
    top_n: int = 12,
    layer: str | None = None,
    group_key: str | None = None,
    normalize: bool = True,
    other_label: str = "Other",
    layout: CompositionLayout = "group",
    palette: str | Sequence[str] | Mapping[object, str] | None = None,
    theme: str | PlotTheme | None = None,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int | None = None,
):
    """Plot a taxonomic composition bar plot.

    Features are collapsed at an explicit taxonomic rank before ranking the
    most abundant taxa.  The remainder is pooled into ``other_label`` and,
    when ``group_key`` is supplied, samples are replaced by group means.  A
    rank column in ``tdata.var`` is preferred; otherwise ``taxonomy_key`` is
    parsed as a semicolon/pipe-delimited lineage using :func:`split_taxonomy`.
    This makes the figure an honest taxonomy-level summary rather than a
    feature-name bar plot with an implied taxonomy.

    Parameters
    ----------
    rank
        Taxonomic rank to display (for example ``"phylum"`` or ``"genus"``).
        It may also be any feature annotation column for custom classifications.
    taxonomy_key
        Lineage column used when ``rank`` is not already present in ``var``.
    top_n
        Number of taxon groups shown individually; the remainder is ``Other``.
    layer
        Matrix layer to plot; counts or relative abundance are recommended.
    group_key
        Optional sample metadata column. Grouped plots show one mean bar per
        group while retaining the first-seen group order.
    layout
        ``\"group\"`` (default) mean-aggregates when ``group_key`` is set.
        ``\"sample\"`` keeps one bar per sample, ordered by group.
    normalize
        Scale each bar to one (relative abundance) after taxon aggregation.
    palette
        Named palette (``sc``, ``okabe``, ``phylum``, …), a colour sequence, or
        a mapping. ``palette=\"phylum\"`` uses :func:`phylum_colors`.
    """
    plt = _pyplot()
    resolved_theme = get_theme(theme)
    plotted, rank_name, sample_groups = _taxa_barplot_data(
        tdata,
        rank=rank,
        taxonomy_key=taxonomy_key,
        top_n=top_n,
        layer=layer,
        group_key=group_key,
        normalize=normalize,
        other_label=other_label,
        layout=layout,
    )

    if ax is None:
        fig, ax = plt.subplots(figsize=(max(6.5, 0.5 * len(plotted) + 2.5), 5.2))
    else:
        fig = ax.figure
    other_name = other_label.strip()
    colours = _feature_colours(
        plotted.columns, palette=palette, theme=resolved_theme, other_label=other_name
    )
    bottom = _draw_stacked_composition(
        ax,
        plotted,
        colours=colours,
        other_label=other_name,
        groups=sample_groups,
        theme=resolved_theme,
    )
    sample_layout = _resolve_layout(layout) == "sample"
    ax.set_xlabel("sample" if sample_layout or group_key is None else group_key)
    ax.set_ylabel("relative abundance" if normalize else "abundance")
    ax.set_title(f"Taxonomic composition at {rank_name}")
    ax.set_ylim(0.0, 1.0 if normalize else max(float(bottom.max()), 1.0) * 1.05)
    ax.legend(
        title=rank_name,
        bbox_to_anchor=(1.02, 1),
        loc="upper left",
        frameon=False,
        fontsize=8,
    )
    return _finish(fig, ax, save, dpi or resolved_theme.dpi, resolved_theme)


@accepts_anndata
def plot_feature_dotplot(
    tdata: ThetaDataLike,
    *,
    group_key: str,
    top_n: int = 20,
    layer: str | None = None,
    features: Sequence[str] | None = None,
    cmap: str | None = None,
    palette: str | Sequence[str] | None = None,
    theme: str | PlotTheme | None = None,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int | None = None,
):
    """Draw a feature dot plot.

    Dot size encodes the fraction of samples in a group where a feature is
    detected; colour encodes the group mean abundance.  This exposes both
    prevalence and magnitude, which a bar chart alone hides.
    """
    plt = _pyplot()
    resolved_theme = get_theme(theme)
    matrix = _matrix(tdata, layer)
    if matrix.to_numpy().min() < 0:
        raise ValidationError("plot_feature_dotplot needs non-negative abundances")
    if group_key not in tdata.obs.columns:
        raise KeyError(f"group_key {group_key!r} is not in tdata.obs")
    if top_n < 1:
        raise ValidationError("top_n must be at least 1")

    groups = tdata.obs.loc[matrix.index, group_key]
    valid = groups.notna()
    if not valid.any():
        raise ValidationError(f"group_key {group_key!r} has no non-missing values")
    matrix = matrix.loc[valid]
    groups = groups.loc[valid]
    levels = list(pd.unique(groups))
    means = matrix.assign(__group=groups).groupby("__group", sort=False, observed=True).mean()
    fractions = (
        matrix.gt(0)
        .astype(float)
        .assign(__group=groups)
        .groupby("__group", sort=False, observed=True)
        .mean()
    )
    if features is None:
        selected = means.mean(axis=0).sort_values(ascending=False).head(top_n).index.tolist()
    else:
        selected = [str(feature) for feature in features]
        missing = [feature for feature in selected if feature not in matrix.columns]
        if missing:
            raise KeyError(f"Feature(s) {missing} not in the plotting matrix")
    means = means.loc[:, selected]
    fractions = fractions.loc[:, selected]

    if ax is None:
        fig, ax = plt.subplots(figsize=(max(7.0, 0.42 * len(selected) + 2.5), 4.6))
    else:
        fig = ax.figure

    colour_values = np.log1p(means.to_numpy(dtype=float))
    x_positions = np.arange(len(selected))
    y_positions = np.arange(len(levels))
    xx, yy = np.meshgrid(x_positions, y_positions)
    cmap_name = cmap or resolved_theme.sequential
    scatter = ax.scatter(
        xx.ravel(),
        yy.ravel(),
        s=(fractions.to_numpy(dtype=float) * 500.0 + 8.0).ravel(),
        c=colour_values.ravel(),
        cmap=cmap_name,
        vmin=float(colour_values.min(initial=0.0)),
        vmax=float(colour_values.max(initial=1.0)),
        edgecolors="white",
        linewidths=0.4,
    )
    ax.set_xticks(x_positions)
    ax.set_xticklabels([str(feature) for feature in selected], rotation=60, ha="right")
    ax.set_yticks(y_positions)
    ax.set_yticklabels([str(level) for level in levels])
    ax.set_xlabel("feature")
    ax.set_ylabel(group_key)
    ax.set_title("Feature prevalence and abundance")
    colorbar = fig.colorbar(scatter, ax=ax, pad=0.02)
    colorbar.set_label("log1p mean abundance")
    # A compact size key makes the fraction encoding discoverable without
    # requiring a second plotting package.
    handles = [
        ax.scatter(
            [], [], s=size * 500 + 8, color="#777777", edgecolors="white", label=f"{size:.0%}"
        )
        for size in (0.25, 0.5, 1.0)
    ]
    ax.legend(
        handles=handles,
        title="detected",
        frameon=False,
        bbox_to_anchor=(1.12, 0.25),
        loc="lower left",
    )
    return _finish(fig, ax, save, dpi or resolved_theme.dpi, resolved_theme)


@accepts_anndata
def plot_feature_heatmap(
    tdata: ThetaDataLike,
    *,
    top_n: int = 30,
    layer: str | None = None,
    features: Sequence[str] | None = None,
    group_key: str | None = None,
    transform: str = "log1p",
    cmap: str | None = None,
    theme: str | PlotTheme | None = None,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int | None = None,
):
    """Draw an analysis-aware sample-by-feature heatmap.

    Features are selected by variance unless ``features`` is supplied.  The
    optional ``group_key`` orders samples contiguously, making treatment and
    batch structure visible without depending on seaborn's clustering API.
    ``transform`` can be ``"log1p"``, ``"zscore"`` or ``"none"``.
    """
    plt = _pyplot()
    resolved_theme = get_theme(theme)
    matrix = _matrix(tdata, layer)
    if top_n < 1:
        raise ValidationError("top_n must be at least 1")
    if transform not in {"log1p", "zscore", "none"}:
        raise ValueError("transform must be one of 'log1p', 'zscore' or 'none'")
    if features is None:
        selected = matrix.var(axis=0).sort_values(ascending=False).head(top_n).index.tolist()
    else:
        selected = [str(feature) for feature in features]
        missing = [feature for feature in selected if feature not in matrix.columns]
        if missing:
            raise KeyError(f"Feature(s) {missing} not in the plotting matrix")
    if not selected:
        raise ValidationError("No features available for the heatmap")
    values = matrix.loc[:, selected].copy()
    if group_key is not None:
        if group_key not in tdata.obs.columns:
            raise KeyError(f"group_key {group_key!r} is not in tdata.obs")
        if tdata.obs[group_key].notna().sum() == 0:
            raise ValidationError(f"group_key {group_key!r} has no non-missing values")
        order = tdata.obs.loc[values.index, group_key].sort_values(kind="stable").index
        values = values.loc[order]
    if transform == "log1p":
        if values.to_numpy().min() < 0:
            raise ValidationError("log1p heatmaps need non-negative abundances")
        values = np.log1p(values)
    elif transform == "zscore":
        scale = values.std(axis=0).replace(0, np.nan)
        values = values.subtract(values.mean(axis=0), axis=1).divide(scale, axis=1).fillna(0.0)

    if ax is None:
        fig, ax = plt.subplots(
            figsize=(max(6.5, 0.34 * len(selected) + 2.8), max(4.8, 0.16 * len(values) + 2.2))
        )
    else:
        fig = ax.figure
    image = ax.imshow(
        values.to_numpy(dtype=float), aspect="auto", cmap=cmap or resolved_theme.sequential
    )
    fig.colorbar(image, ax=ax, pad=0.02, label=transform)
    ax.set_xticks(
        np.arange(len(selected)),
        labels=[str(feature) for feature in selected],
        rotation=60,
        ha="right",
    )
    ax.set_yticks(np.arange(len(values)), labels=[str(sample) for sample in values.index])
    ax.set_xlabel("feature")
    ax.set_ylabel("sample")
    ax.set_title("Feature abundance heatmap")
    return _finish(fig, ax, save, dpi or resolved_theme.dpi, resolved_theme)


@accepts_anndata
def plot_feature_scores(
    tdata: ThetaDataLike,
    *,
    key: str = K.FEATURE_SCORES,
    group_key: str | None = None,
    score_names: Sequence[str] | None = None,
    show_points: bool = True,
    palette: str | Sequence[str] | Mapping[object, str] | None = None,
    theme: str | PlotTheme | None = None,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int | None = None,
):
    """Plot transparent feature-set scores as grouped distributions.

    The input is the sample-indexed table written by
    :func:`thetaverse.ml.score_features`.  Each score set is shown as a box
    (or a single-sample interval when appropriate), with deterministic sample
    points overlaid.  Supplying ``group_key`` creates side-by-side boxes for
    each observed group; colour, marker shape and hatch pattern all encode the
    group so the comparison remains interpretable in greyscale.  A horizontal
    zero line makes target-minus-control direction explicit.

    Parameters
    ----------
    tdata
        :class:`~thetaverse.core.ThetaData` or AnnData carrying a score table
        in ``uns[key]``.
    key
        ``uns`` key containing the sample-indexed score table.
    group_key
        Optional metadata column used for side-by-side group distributions.
    score_names
        Score columns to display.  Defaults to all columns in stored order.
    show_points
        Overlay every sample as a deterministic jittered point.
    palette, theme, ax, save, dpi
        Standard publication and rendering controls.

    Returns
    -------
    matplotlib.axes.Axes
        The rendered axes.

    Raises
    ------
    ValidationError
        If the score table is absent, misaligned, non-numeric or empty.
    """
    plt = _pyplot()
    resolved_theme = get_theme(theme)
    if key not in tdata.uns:
        raise KeyError(f"No feature-score table in uns[{key!r}]. Run ml.score_features first.")
    table = tdata.uns[key]
    if not isinstance(table, pd.DataFrame):
        raise ValidationError(f"uns[{key!r}] is {type(table).__name__}, expected a DataFrame")
    if table.empty or table.shape[1] == 0:
        raise ValidationError(f"uns[{key!r}] has no score columns to plot")
    if not table.index.is_unique:
        raise ValidationError(f"uns[{key!r}] must have a unique sample index")

    obs_index = pd.Index(tdata.obs_names)
    if not table.index.equals(obs_index):
        if not table.index.isin(obs_index).all() or not obs_index.isin(table.index).all():
            raise ValidationError(f"uns[{key!r}] sample index must match tdata.obs_names exactly")
        table = table.reindex(obs_index)

    if score_names is None:
        selected = [str(name) for name in table.columns]
    else:
        selected = [str(name) for name in score_names]
        if not selected:
            raise ValidationError("score_names must contain at least one score column")
        if len(set(selected)) != len(selected):
            raise ValidationError("score_names must not contain duplicates")
    missing = [name for name in selected if name not in table.columns]
    if missing:
        raise KeyError(f"Score column(s) {missing} not in uns[{key!r}]")
    scores = table.loc[:, selected].apply(pd.to_numeric, errors="coerce")
    if scores.isna().any().any() or not np.isfinite(scores.to_numpy(dtype=float)).all():
        raise ValidationError(f"uns[{key!r}] contains non-finite score values")

    if group_key is None:
        levels = ["all samples"]
        groups = pd.Series(levels[0], index=scores.index, dtype="object")
    else:
        if group_key not in tdata.obs.columns:
            raise KeyError(f"group_key {group_key!r} is not in tdata.obs")
        groups = tdata.obs.loc[scores.index, group_key]
        valid = groups.notna()
        if not valid.any():
            raise ValidationError(f"group_key {group_key!r} has no non-missing values")
        scores = scores.loc[valid]
        groups = groups.loc[valid]
        levels = list(pd.unique(groups))
    if scores.empty:
        raise ValidationError("No finite score observations remain to plot")

    if ax is None:
        fig, ax = plt.subplots(figsize=(max(5.6, 1.15 * len(selected) + 1.8), 4.8))
    else:
        fig = ax.figure

    colours = resolve_colors(levels, palette=palette, theme=resolved_theme)
    markers = ("o", "s", "^", "D", "P", "X", "v", "<", ">")
    hatches = ("", "//", "\\\\", "..", "xx", "++", "oo", "--", "||")
    n_groups = len(levels)
    if n_groups == 1:
        offsets = np.array([0.0])
        box_width = 0.58
    else:
        spread = min(0.68, 0.78 / n_groups)
        offsets = np.linspace(-spread, spread, n_groups)
        box_width = min(0.18, 0.72 / n_groups)

    centres = np.arange(len(selected), dtype=float)
    legend_handles = []
    from matplotlib.lines import Line2D

    for group_index, level in enumerate(levels):
        legend_handles.append(
            Line2D(
                [0],
                [0],
                color=colours[group_index],
                marker=markers[group_index % len(markers)],
                linestyle="-",
                linewidth=1.5,
                markerfacecolor=colours[group_index],
                markeredgecolor="#333333",
                label=str(level),
            )
        )

    for score_index, name in enumerate(selected):
        for group_index, level in enumerate(levels):
            mask = groups == level
            values = scores.loc[mask, name].to_numpy(dtype=float)
            if values.size == 0:
                continue
            position = centres[score_index] + offsets[group_index]
            box = ax.boxplot(
                [values],
                positions=[position],
                widths=box_width,
                patch_artist=True,
                showfliers=False,
                manage_ticks=False,
            )
            patch = box["boxes"][0]
            patch.set_facecolor(colours[group_index])
            patch.set_alpha(0.55)
            patch.set_hatch(hatches[group_index % len(hatches)])
            patch.set_edgecolor("#333333")
            patch.set_linewidth(0.8)
            for artist in (*box["whiskers"], *box["caps"], *box["medians"]):
                artist.set_color("#333333")
                artist.set_linewidth(0.8)
            if show_points:
                # A modulo pattern avoids random state while preventing all
                # observations from occluding one another at the same x.
                jitter = ((np.arange(values.size) % 9) - 4) * min(box_width * 0.10, 0.025)
                ax.scatter(
                    np.full(values.size, position) + jitter,
                    values,
                    s=22,
                    marker=markers[group_index % len(markers)],
                    facecolor=colours[group_index],
                    edgecolor="#333333",
                    linewidth=0.35,
                    alpha=0.82,
                    zorder=3,
                )

    ax.axhline(0.0, color="#4D4D4D", linestyle="--", linewidth=0.9, zorder=1)
    ax.set_xticks(centres, labels=[str(name) for name in selected], rotation=35, ha="right")
    ax.set_xlabel("feature-set score")
    has_controls = False
    metadata = tdata.uns.get(f"{key}_metadata")
    if isinstance(metadata, Mapping):
        sets = metadata.get("score_sets", {})
        if isinstance(sets, Mapping):
            for value in sets.values():
                if not isinstance(value, Mapping):
                    continue
                try:
                    has_controls = float(value.get("n_control_features", 0)) > 0
                except (TypeError, ValueError):
                    continue
                if has_controls:
                    break
    ax.set_ylabel("score (target − control)" if has_controls else "score (target mean)")
    ax.set_title("Feature-set scores" + (f" by {group_key}" if group_key else ""))
    if group_key is not None and len(legend_handles) > 1:
        ax.legend(handles=legend_handles, title=group_key, frameon=False, loc="best", fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    return _finish(fig, ax, save, dpi or resolved_theme.dpi, resolved_theme)


@accepts_anndata
def plot_classifier_coefficients(
    tdata: ThetaDataLike,
    *,
    model_key: str = K.CLASSIFIER_MODEL,
    class_name: str | None = None,
    top_n: int = 20,
    show_values: bool = True,
    theme: str | PlotTheme | None = None,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int | None = None,
):
    """Plot feature effects from a verified portable classifier artifact.

    The model must be the JSON-safe artifact produced by
    :func:`thetaverse.ml.fit_classifier`.  Its SHA-256 ``model_id`` and
    coefficient/tree dimensions are checked before drawing. Logistic models
    show signed coefficients; RandomForest and GradientBoosting models show non-negative
    mean-decrease-in-impurity importances; linear SVMs show mean absolute
    pairwise coefficients. These are model-scale effects, not
    causal effects or differential-abundance estimates.

    Parameters
    ----------
    tdata
        ``ThetaData`` or AnnData carrying the model mapping in ``uns``.
    model_key
        Key containing the portable classifier artifact.
    class_name
        Class to plot for a multiclass Logistic model. Binary models always
        use the stored positive class; tree-ensemble importances are global.
    top_n
        Number of largest absolute effects or importances to display.
    show_values
        Annotate bars with effect or importance values.
    theme, ax, save, dpi
        Shared theme, existing axes, output path and output resolution.

    Returns
    -------
    matplotlib axes.

    Raises
    ------
    KeyError
        If ``model_key`` is absent.
    ValidationError
        If the artifact is not a verified portable classifier model.
    """
    if isinstance(top_n, bool) or not isinstance(top_n, (int, np.integer)) or top_n < 1:
        raise ValidationError("top_n must be a positive integer")
    if not isinstance(show_values, (bool, np.bool_)):
        raise ValidationError("show_values must be a boolean")
    if model_key not in tdata.uns:
        raise KeyError(f"No classifier model in uns[{model_key!r}]. Run ml.fit_classifier first.")
    artifact = tdata.uns[model_key]
    if not isinstance(artifact, Mapping):
        raise ValidationError("classifier model must be a mapping artifact")
    from ..ml._classifier import _verified_artifact

    artifact = _verified_artifact(artifact)

    classes_raw = artifact.get("classes")
    selected_raw = artifact.get("selected_features")
    if (
        not isinstance(classes_raw, Sequence)
        or isinstance(classes_raw, (str, bytes))
        or len(classes_raw) < 2
        or not isinstance(selected_raw, Sequence)
        or isinstance(selected_raw, (str, bytes))
        or not selected_raw
    ):
        raise ValidationError("Classifier model classes or selected_features are malformed")
    classes = [str(value) for value in classes_raw]
    features = [str(value) for value in selected_raw]
    if len(set(classes)) != len(classes) or any(not value for value in classes):
        raise ValidationError("Classifier model classes must be unique and non-empty")
    if len(set(features)) != len(features) or any(not value for value in features):
        raise ValidationError("Classifier model selected_features must be unique and non-empty")
    method = str(artifact.get("method"))
    if method == "svm" and artifact.get("kernel") != "linear":
        kernel = str(artifact.get("kernel", "nonlinear")).lower()
        label = "RBF" if kernel == "rbf" else kernel.capitalize()
        raise ValidationError(
            f"{label} SVM artifacts do not expose signed feature coefficients; "
            "use a linear SVM or a permutation-based importance analysis"
        )
    if method in {"random_forest", "gradient_boosting", "svm"}:
        if class_name is not None:
            raise ValidationError(f"class_name is not used for {method} feature importances")
        try:
            effects = np.asarray(artifact["feature_importances"], dtype=float)
        except (KeyError, TypeError, ValueError) as exc:
            raise ValidationError(f"{method} feature_importances are malformed") from exc
        if (
            effects.shape != (len(features),)
            or not np.isfinite(effects).all()
            or np.any(effects < 0)
        ):
            raise ValidationError(f"{method} feature_importances do not match features")
        labels = np.asarray(features, dtype=object)
        class_label = (
            f"{method.replace('_', ' ').title()} mean absolute coefficient"
            if method == "svm"
            else f"{method.replace('_', ' ').title()} mean decrease in impurity"
        )
        multiclass_labels = False
    else:
        try:
            coefficients = np.asarray(artifact["coef"], dtype=float)
        except (KeyError, TypeError, ValueError) as exc:
            raise ValidationError("Classifier coefficient state is malformed") from exc
        if not np.isfinite(coefficients).all():
            raise ValidationError("Classifier coefficients must be finite")
    if method == "logistic" and len(classes) == 2:
        if coefficients.shape != (1, len(features)):
            raise ValidationError("Binary classifier coefficient dimensions do not match features")
        positive = str(artifact.get("positive_class"))
        if positive != classes[1]:
            raise ValidationError("Classifier positive_class does not match classes")
        if class_name is not None and str(class_name) != positive:
            raise ValidationError(
                f"Binary classifier class_name must be {positive!r}, got {class_name!r}"
            )
        effects = coefficients[0]
        labels = np.asarray(features, dtype=object)
        class_label = f"positive class: {positive}"
        multiclass_labels = False
    elif method == "logistic":
        if coefficients.shape != (len(classes), len(features)):
            raise ValidationError(
                "Multiclass classifier coefficient dimensions do not match classes"
            )
        if class_name is not None:
            selected_class = str(class_name)
            if selected_class not in classes:
                raise ValidationError(
                    f"class_name {selected_class!r} is absent; available classes: {classes!r}"
                )
            effects = coefficients[classes.index(selected_class)]
            labels = np.asarray(features, dtype=object)
            class_label = f"class: {selected_class}"
            multiclass_labels = False
        else:
            absolute = np.abs(coefficients)
            winning = np.argmax(absolute, axis=0)
            effects = coefficients[winning, np.arange(len(features))]
            labels = np.asarray(
                [f"{feature} [{classes[index]}]" for feature, index in zip(features, winning)],
                dtype=object,
            )
            class_label = "largest class-specific effect"
            multiclass_labels = True

    order = np.argsort(-np.abs(effects), kind="stable")[: int(top_n)]
    if order.size == 0:
        raise ValidationError("Classifier model has no coefficients to plot")
    plotted_effects = effects[order]
    plotted_labels = labels[order]

    plt = _pyplot()
    resolved_theme = get_theme(theme)
    if ax is None:
        fig, ax = plt.subplots(figsize=(8.6, max(4.2, 0.34 * len(order) + 2.3)))
    else:
        fig = ax.figure
    positions = np.arange(len(order), dtype=float)
    positive_colour = resolved_theme.categorical[0]
    negative_colour = resolved_theme.categorical[1]
    colours = [positive_colour if value >= 0 else negative_colour for value in plotted_effects]
    hatches = ["" if value >= 0 else "//" for value in plotted_effects]
    bars = ax.barh(
        positions,
        plotted_effects,
        color=colours,
        edgecolor="white",
        linewidth=0.4,
    )
    for patch, hatch in zip(bars.patches, hatches, strict=True):
        patch.set_hatch(hatch)
    ax.set_yticks(positions, labels=[str(label) for label in plotted_labels])
    ax.invert_yaxis()
    if method in {"random_forest", "gradient_boosting"}:
        ax.set_xlabel(
            f"{method.replace('_', ' ').title()} feature importance (mean decrease in impurity)"
        )
    elif method == "svm":
        ax.set_xlabel("Linear SVM feature importance (mean absolute coefficient)")
    else:
        ax.set_xlabel(
            "logistic coefficient"
            + (" (standardised feature scale)" if artifact.get("scale") else "")
        )
    ax.set_ylabel("feature" if not multiclass_labels else "feature [class]")
    if method == "logistic":
        ax.axvline(0.0, color="#4D4D4D", linestyle="--", linewidth=0.9, zorder=0)
    if show_values:
        span = max(float(np.max(np.abs(plotted_effects))), 1e-9)
        for position, value in zip(positions, plotted_effects):
            offset = 0.02 * span if value >= 0 else -0.02 * span
            ax.text(
                value + offset,
                position,
                f"{value:+.3g}",
                va="center",
                ha="left" if value >= 0 else "right",
                fontsize=8,
            )
    from matplotlib.patches import Patch

    if method == "logistic":
        ax.legend(
            handles=[
                Patch(facecolor=positive_colour, label="positive contribution"),
                Patch(facecolor=negative_colour, hatch="//", label="negative contribution"),
            ],
            frameon=False,
            loc="best",
        )
    ax.set_title(f"Classifier feature effects: {class_label}")
    ax.spines[["top", "right"]].set_visible(False)
    return _finish(fig, ax, save, dpi or resolved_theme.dpi, resolved_theme)


@accepts_anndata
def plot_classifier_permutation_importance(
    tdata: ThetaDataLike,
    *,
    key: str = K.CLASSIFIER_PERMUTATION_IMPORTANCE,
    top_n: int = 20,
    show_values: bool = True,
    theme: str | PlotTheme | None = None,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int | None = None,
):
    """Plot model-agnostic classifier importance from permutation scores.

    The input table is produced by
    :func:`thetaverse.ml.classifier_permutation_importance`.  Bars show the
    mean decrease in the declared prediction score and whiskers show the
    across-repeat standard deviation.  Positive values indicate that
    shuffling a feature harmed prediction; negative values are retained and
    signal that shuffling improved the observed score.
    """
    if isinstance(top_n, bool) or not isinstance(top_n, (int, np.integer)) or top_n < 1:
        raise ValidationError("top_n must be a positive integer")
    if not isinstance(show_values, (bool, np.bool_)):
        raise ValidationError("show_values must be a boolean")
    if key not in tdata.uns:
        raise KeyError(
            f"No permutation importance table in uns[{key!r}]. "
            "Run ml.classifier_permutation_importance first."
        )
    table = tdata.uns[key]
    if not isinstance(table, pd.DataFrame):
        raise ValidationError("classifier permutation importance must be a pandas DataFrame")
    required = {"feature", "importance_mean", "importance_std", "baseline_score", "scoring"}
    missing = sorted(required - set(table.columns))
    if missing:
        raise ValidationError(
            "Permutation importance table is missing required columns: " + ", ".join(missing)
        )
    if table.empty:
        raise ValidationError("Cannot draw permutation importance from an empty table")
    means = pd.to_numeric(table["importance_mean"], errors="coerce").to_numpy(dtype=float)
    deviations = pd.to_numeric(table["importance_std"], errors="coerce").to_numpy(dtype=float)
    if not np.isfinite(means).all() or not np.isfinite(deviations).all() or np.any(deviations < 0):
        raise ValidationError("Permutation importance means and standard deviations must be finite")
    labels = table["feature"].astype(str).to_numpy()
    if len(set(labels)) != len(labels) or any(not value for value in labels):
        raise ValidationError("Permutation importance feature names must be unique and non-empty")
    scoring_values = table["scoring"].astype(str).unique().tolist()
    if len(scoring_values) != 1 or scoring_values[0] not in {"accuracy", "balanced_accuracy"}:
        raise ValidationError(
            "Permutation importance scoring must be accuracy or balanced_accuracy"
        )
    order = np.argsort(-means, kind="stable")[: int(top_n)]
    if order.size == 0:
        raise ValidationError("Permutation importance table has no rows to plot")

    plt = _pyplot()
    resolved_theme = get_theme(theme)
    if ax is None:
        fig, ax = plt.subplots(figsize=(8.6, max(4.2, 0.34 * len(order) + 2.3)))
    else:
        fig = ax.figure
    positions = np.arange(len(order), dtype=float)
    plotted_means = means[order]
    plotted_deviations = deviations[order]
    ax.barh(
        positions,
        plotted_means,
        xerr=plotted_deviations,
        color=resolved_theme.categorical[0],
        edgecolor="white",
        linewidth=0.4,
        error_kw={"ecolor": "#4D4D4D", "elinewidth": 0.8, "capsize": 2.5},
    )
    ax.set_yticks(positions, labels=[str(labels[index]) for index in order])
    ax.invert_yaxis()
    ax.axvline(0.0, color="#4D4D4D", linestyle="--", linewidth=0.9, zorder=0)
    ax.set_xlabel(f"mean decrease in {scoring_values[0]}")
    ax.set_ylabel("feature")
    baseline = float(pd.to_numeric(table["baseline_score"], errors="coerce").iloc[0])
    if not np.isfinite(baseline):
        raise ValidationError("Permutation importance baseline_score must be finite")
    repeats = table["n_repeats"].iloc[0] if "n_repeats" in table.columns else None
    title = f"Classifier permutation importance ({scoring_values[0]})"
    if repeats is not None:
        title += f", n={int(repeats)} repeats"
    ax.set_title(title)
    if show_values:
        span = max(float(np.max(np.abs(plotted_means + plotted_deviations))), 1e-9)
        for position, value in zip(positions, plotted_means, strict=True):
            offset = 0.02 * span if value >= 0 else -0.02 * span
            ax.text(
                value + offset,
                position,
                f"{value:+.3g}",
                va="center",
                ha="left" if value >= 0 else "right",
                fontsize=8,
            )
    ax.text(
        0.99,
        0.01,
        f"baseline={baseline:.3f}",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=8,
        color="#4D4D4D",
    )
    ax.spines[["top", "right"]].set_visible(False)
    return _finish(fig, ax, save, dpi or resolved_theme.dpi, resolved_theme)


@accepts_anndata
def plot_functional_profile(
    tdata: ThetaDataLike,
    *,
    top_n: int = 20,
    group_key: str | None = None,
    layer: str | None = None,
    normalize: bool = True,
    sort: Literal["mean", "variance", "alphabetical"] = "mean",
    show_source_counts: bool = True,
    cmap: str | None = None,
    theme: str | PlotTheme | None = None,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int | None = None,
):
    """Plot a pathway/module profile with auditable source-feature labels.

    The function is intended for the output of
    :func:`thetaverse.enzyme.functional_profile`.  It displays group means when
    ``group_key`` is supplied, otherwise one row per sample.  Pathways are
    selected by mean abundance, variance or alphabetical order and the x-axis
    labels optionally include the number of source genes/orthologs recorded in
    ``tdata.var["n_source_features"]``.

    Parameters
    ----------
    tdata
        A pathway/functional ``ThetaData`` (or AnnData) with a non-negative
        abundance matrix.
    top_n
        Maximum number of pathways to display.
    group_key
        Optional sample metadata column. Group means are shown in stable first
        appearance order and missing group labels are excluded.
    layer
        Matrix layer to plot; ``None`` uses ``X``.
    normalize
        Convert each sample to relative abundance before plotting. This keeps
        library-size differences from dominating pathway comparisons.
    sort
        Pathway ordering criterion: mean abundance, variance, or alphabetical.
    show_source_counts
        Add ``(n=<count>)`` to labels when source-feature metadata is present.
    """
    plt = _pyplot()
    resolved_theme = get_theme(theme)
    if getattr(tdata, "assay_type", None) != "pathway" and "n_source_features" not in tdata.var:
        raise ValidationError(
            "plot_functional_profile requires a pathway assay or var['n_source_features']; "
            "run enzyme.functional_profile first"
        )
    if isinstance(top_n, bool) or not isinstance(top_n, (int, np.integer)) or top_n < 1:
        raise ValidationError("top_n must be a positive integer")
    if sort not in {"mean", "variance", "alphabetical"}:
        raise ValidationError("sort must be 'mean', 'variance' or 'alphabetical'")

    matrix = _matrix(tdata, layer)
    values = matrix.to_numpy(dtype=float)
    if (values < 0).any():
        raise ValidationError("plot_functional_profile needs non-negative abundances")
    if normalize:
        totals = matrix.sum(axis=1)
        matrix = matrix.div(totals.replace(0.0, np.nan), axis=0).fillna(0.0)

    if sort == "mean":
        ranking = matrix.mean(axis=0).sort_values(ascending=False, kind="stable")
    elif sort == "variance":
        ranking = matrix.var(axis=0).sort_values(ascending=False, kind="stable")
    else:
        ranking = pd.Series(0.0, index=sorted(matrix.columns.astype(str)))
    selected = ranking.head(int(top_n)).index.tolist()
    if not selected:
        raise ValidationError("No pathways available for the functional profile plot")
    matrix = matrix.loc[:, selected]

    y_label = "sample"
    if group_key is not None:
        if group_key not in tdata.obs.columns:
            raise KeyError(f"group_key {group_key!r} is not in tdata.obs")
        groups = tdata.obs.loc[matrix.index, group_key]
        valid = groups.notna()
        if not valid.any():
            raise ValidationError(f"group_key {group_key!r} has no non-missing values")
        matrix = (
            matrix.loc[valid]
            .assign(__group=groups.loc[valid])
            .groupby("__group", sort=False, observed=True)
            .mean()
        )
        y_label = group_key

    if ax is None:
        fig, ax = plt.subplots(
            figsize=(max(7.0, 0.42 * len(selected) + 2.6), max(4.8, 0.30 * len(matrix) + 2.2))
        )
    else:
        fig = ax.figure
    image = ax.imshow(
        matrix.to_numpy(dtype=float),
        aspect="auto",
        cmap=cmap or resolved_theme.sequential,
    )
    fig.colorbar(
        image,
        ax=ax,
        pad=0.02,
        label="mean relative abundance" if normalize else "mean abundance",
    )
    labels = [str(feature) for feature in selected]
    if show_source_counts and "n_source_features" in tdata.var.columns:
        counts = pd.to_numeric(tdata.var.loc[selected, "n_source_features"], errors="coerce")
        labels = [
            f"{label}\n(n={int(count)})" if np.isfinite(count) else label
            for label, count in zip(labels, counts, strict=True)
        ]
    ax.set_xticks(np.arange(len(selected)), labels=labels, rotation=60, ha="right")
    ax.set_yticks(np.arange(len(matrix)), labels=[str(sample) for sample in matrix.index])
    ax.set_xlabel("pathway / functional category")
    ax.set_ylabel(y_label)
    ax.set_title("Functional pathway profile" + (" by group" if group_key else ""))
    return _finish(fig, ax, save, dpi or resolved_theme.dpi, resolved_theme)


def plot_enrichment_dotplot(
    table: pd.DataFrame,
    *,
    term: str = "term",
    effect: str = "effect",
    pvalue: str = "pvalue",
    size: str | None = None,
    top_n: int = 20,
    cmap: str | None = None,
    theme: str | PlotTheme | None = None,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int | None = None,
):
    """Plot ranked functional enrichment terms as an effect-size dot plot.

    The input is deliberately long-form so KEGG, GO, COG, ARG and CAZyme
    enrichment tables can share one renderer.  Dot colour is ``-log10(p)``;
    size is an optional count column or a stable default based on significance.
    """
    plt = _pyplot()
    resolved_theme = get_theme(theme)
    if not isinstance(table, pd.DataFrame):
        raise TypeError("table must be a pandas DataFrame")
    required = {term, effect, pvalue}
    missing = required - set(table.columns)
    if missing:
        raise ValidationError(f"enrichment table is missing columns {sorted(missing)}")
    if top_n < 1:
        raise ValidationError("top_n must be at least 1")
    frame = table[
        [term, effect, pvalue] + ([size] if size and size in table.columns else [])
    ].copy()
    frame[effect] = pd.to_numeric(frame[effect], errors="coerce")
    frame[pvalue] = pd.to_numeric(frame[pvalue], errors="coerce")
    frame = frame.replace([np.inf, -np.inf], np.nan).dropna(subset=[term, effect, pvalue])
    frame = frame[frame[pvalue] > 0].sort_values(pvalue).head(top_n).iloc[::-1]
    if frame.empty:
        raise ValidationError("enrichment table has no finite positive p-values")
    significance = -np.log10(frame[pvalue].clip(lower=1e-300))
    if size and size in frame.columns:
        sizes = pd.to_numeric(frame[size], errors="coerce").fillna(1.0).clip(lower=0)
        marker_sizes = 35.0 + 18.0 * np.sqrt(sizes)
    else:
        marker_sizes = 35.0 + 22.0 * significance
    if ax is None:
        fig, ax = plt.subplots(figsize=(7.2, max(4.0, 0.30 * len(frame) + 1.8)))
    else:
        fig = ax.figure
    image = ax.scatter(
        frame[effect],
        np.arange(len(frame)),
        c=significance,
        s=marker_sizes,
        cmap=cmap or resolved_theme.sequential,
        edgecolors="white",
        linewidths=0.5,
    )
    fig.colorbar(image, ax=ax, pad=0.02, label="-log10(p-value)")
    ax.axvline(0, color="grey", linestyle=":", linewidth=0.8)
    ax.set_yticks(np.arange(len(frame)), labels=[str(value) for value in frame[term]])
    ax.set_xlabel(effect)
    ax.set_ylabel(term)
    ax.set_title("Functional enrichment")
    return _finish(fig, ax, save, dpi or resolved_theme.dpi, resolved_theme)


def plot_association_summary(
    table: pd.DataFrame,
    *,
    left: str = "left",
    right: str = "right",
    value: str = "statistic",
    pvalue: str = "pvalue",
    test: str = "test",
    cmap: str | None = None,
    theme: str | PlotTheme | None = None,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int | None = None,
):
    """Visualise cross-assay Mantel/Procrustes results as a labelled matrix.

    ``integrate.correlate_tdata`` stores exactly this long-form table in
    ``MuThetaData.uns['assay_association']``.  Multiple tests are averaged per
    assay pair, while the cell annotation reports the strongest available
    significance level.
    """
    plt = _pyplot()
    resolved_theme = get_theme(theme)
    if not isinstance(table, pd.DataFrame):
        raise TypeError("table must be a pandas DataFrame")
    required = {left, right, value}
    missing = required - set(table.columns)
    if missing:
        raise ValidationError(f"association table is missing columns {sorted(missing)}")
    frame = table.copy()
    frame[value] = pd.to_numeric(frame[value], errors="coerce")
    frame = frame.dropna(subset=[value])
    if frame.empty:
        raise ValidationError("association table has no finite statistics")
    labels = list(dict.fromkeys([*frame[left].astype(str), *frame[right].astype(str)]))
    frame = frame.assign(_left=frame[left].astype(str), _right=frame[right].astype(str))
    matrix = frame.pivot_table(
        index="_left", columns="_right", values=value, aggfunc="mean"
    ).reindex(index=labels, columns=labels)
    significance = None
    if pvalue in frame.columns:
        pvalues = pd.to_numeric(frame[pvalue], errors="coerce")
        significance = (
            frame.assign(_pvalue=pvalues)
            .pivot_table(index="_left", columns="_right", values="_pvalue", aggfunc="min")
            .reindex(index=labels, columns=labels)
        )
    if ax is None:
        fig, ax = plt.subplots(
            figsize=(max(4.8, 0.55 * len(labels) + 2.4), max(4.2, 0.55 * len(labels) + 2.0))
        )
    else:
        fig = ax.figure
    image = ax.imshow(
        matrix.to_numpy(dtype=float), cmap=cmap or resolved_theme.diverging, aspect="equal"
    )
    fig.colorbar(image, ax=ax, label=value)
    ax.set_xticks(np.arange(len(labels)), labels=labels, rotation=60, ha="right")
    ax.set_yticks(np.arange(len(labels)), labels=labels)
    for i in range(len(labels)):
        for j in range(len(labels)):
            cell = matrix.iloc[i, j]
            if pd.notna(cell):
                label = f"{cell:.2f}"
                if significance is not None:
                    p_val = significance.iloc[i, j]
                    if pd.notna(p_val):
                        stars = (
                            "***"
                            if p_val < 0.001
                            else "**"
                            if p_val < 0.01
                            else "*"
                            if p_val < 0.05
                            else ""
                        )
                        label += stars
                ax.text(j, i, label, ha="center", va="center", fontsize=8)
    ax.set_title("Cross-assay association")
    return _finish(fig, ax, save, dpi or resolved_theme.dpi, resolved_theme)


@accepts_anndata
def plot_qc_summary(
    tdata: ThetaDataLike,
    *,
    layer: str | None = None,
    group_key: str | None = None,
    theme: str | PlotTheme | None = None,
    ax: Any = None,
    save: str | os.PathLike[str] | None = None,
    dpi: int | None = None,
):
    """Summarise per-sample library size and detected-feature counts."""
    plt = _pyplot()
    resolved_theme = get_theme(theme)
    matrix = _matrix(tdata, layer)
    if matrix.to_numpy().min() < 0:
        raise ValidationError("plot_qc_summary needs non-negative abundances")
    summary = pd.DataFrame(
        {
            "library_size": matrix.sum(axis=1),
            "detected_features": matrix.gt(0).sum(axis=1),
        }
    )
    if group_key is not None:
        if group_key not in tdata.obs.columns:
            raise KeyError(f"group_key {group_key!r} is not in tdata.obs")
        summary[group_key] = tdata.obs.loc[summary.index, group_key]
        if summary[group_key].notna().sum() == 0:
            raise ValidationError(f"group_key {group_key!r} has no non-missing values")
    if ax is None:
        fig, axes = plt.subplots(1, 2, figsize=(10.0, 4.2))
    else:
        fig = ax.figure
        axes = [ax]
    if len(axes) == 1:
        axes[0].scatter(
            summary["library_size"],
            summary["detected_features"],
            color=resolved_theme.categorical[0],
            alpha=0.8,
        )
        axes[0].set_xlabel("library size")
        axes[0].set_ylabel("detected features")
        axes[0].set_title("Sample QC")
    else:
        colours = (
            resolve_colors(summary[group_key].tolist(), palette=None, theme=resolved_theme)
            if group_key
            else [resolved_theme.categorical[0]] * len(summary)
        )
        axes[0].scatter(
            summary["library_size"],
            summary["detected_features"],
            c=colours,
            alpha=0.8,
            edgecolors="white",
        )
        axes[0].set_xlabel("library size")
        axes[0].set_ylabel("detected features")
        axes[0].set_title("Library size vs detected features")
        if group_key is not None:
            levels = pd.unique(summary[group_key])
            axes[1].boxplot(
                [summary.loc[summary[group_key] == level, "library_size"] for level in levels],
                patch_artist=True,
                tick_labels=[str(level) for level in levels],
            )
            axes[1].set_xlabel(group_key)
            axes[1].set_ylabel("library size")
            axes[1].set_title("Library size by group")
        else:
            axes[1].hist(
                summary["library_size"],
                bins=min(20, max(5, len(summary) // 2)),
                color=resolved_theme.categorical[0],
                alpha=0.8,
            )
            axes[1].set_xlabel("library size")
            axes[1].set_ylabel("samples")
            axes[1].set_title("Library-size distribution")
    for axis in axes:
        apply_axes_style(axis, theme=resolved_theme)
    fig.tight_layout()
    if save is not None:
        save_figure(fig, save, dpi=dpi or resolved_theme.dpi)
    return axes[0] if len(axes) == 1 else np.asarray(axes)
