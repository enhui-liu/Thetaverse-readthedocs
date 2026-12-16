"""Interactive Plotly renderers for analysis-aware ThetaVerse figures.

The stable plotting API remains matplotlib-first.  This module provides a
real optional backend for the most common ecology and differential-analysis
sections without importing Plotly during ``import thetaverse`` or
``import thetaverse.pl``.  The same :class:`~thetaverse.pl.PlotSpec` can
therefore be rendered as a notebook widget, a self-contained HTML document or
an image through Kaleido.
"""

from __future__ import annotations

import math
import os
from collections.abc import Callable, Mapping, Sequence
from pathlib import Path
from typing import Any, Literal

import numpy as np
import pandas as pd

from ..core import keys as K
from ..core._bridge import ThetaDataLike, coerce_tdata
from ..core.exceptions import ValidationError
from ..core.lazy import require
from ..core.logging import get_logger
from ._theme import PlotTheme, get_theme, resolve_colors

__all__ = ["SUPPORTED_KINDS", "render", "write_figure"]

SUPPORTED_KINDS: tuple[str, ...] = (
    "alpha_diversity",
    "alpha_group_significance",
    "beta_group_significance",
    "core_metrics",
    "core_metrics_phylogenetic",
    "ordination",
    "ordination_biplot",
    "pca_loadings",
    "composition",
    "sample_proportion",
    "taxa_barplot",
    "feature_scores",
    "classifier_permutation_importance",
    "functional_profile",
    "enrichment_dotplot",
    "qc_summary",
    "volcano",
    "abundance_bar",
    "distance_heatmap",
    "rarefaction",
    "beta_rarefaction",
)

_logger = get_logger("pl.interactive")


def _modules() -> tuple[Any, Any]:
    """Import Plotly lazily and return graph_objects and express."""
    require("plotly", purpose="to render interactive ThetaVerse plots")
    graph_objects = require(
        "plotly.graph_objects", purpose="to render interactive ThetaVerse plots"
    )
    express = require("plotly.express", purpose="to render interactive ThetaVerse plots")
    return graph_objects, express


def _as_frame(matrix: Any) -> pd.DataFrame:
    """Materialise a labelled plotting matrix at the explicit renderer boundary."""
    if isinstance(matrix, pd.DataFrame):
        return matrix.copy()
    converter = getattr(matrix, "to_frame", None)
    if callable(converter):
        result = converter()
        if isinstance(result, pd.DataFrame):
            return result
    try:
        result = pd.DataFrame(matrix)
    except Exception as exc:  # pragma: no cover - defensive third-party object
        raise ValidationError("Interactive plotting needs a labelled 2D matrix") from exc
    return result


def _numeric_frame(value: Any, *, context: str) -> pd.DataFrame:
    if not isinstance(value, pd.DataFrame):
        raise ValidationError(f"{context} is {type(value).__name__}, expected a DataFrame")
    try:
        frame = value.apply(pd.to_numeric, errors="raise").astype(float)
    except (TypeError, ValueError) as exc:
        raise ValidationError(f"{context} must contain numeric values") from exc
    if frame.empty or not np.isfinite(frame.to_numpy(dtype=float)).all():
        raise ValidationError(f"{context} must contain finite numeric values")
    return frame


def _validate_probability(value: float, *, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float, np.integer, np.floating)):
        raise ValidationError(f"{name} must be a finite number in (0, 1]")
    result = float(value)
    if not np.isfinite(result) or not 0 < result <= 1:
        raise ValidationError(f"{name} must be a finite number in (0, 1]")
    return result


def _palette(
    values: Sequence[object],
    palette: str | Sequence[str] | Mapping[object, str] | None,
    theme: str | PlotTheme | None,
) -> tuple[list[str], dict[str, str]]:
    labels = list(dict.fromkeys(str(value) for value in values))
    if isinstance(palette, str) and palette.strip().lower() == "phylum":
        from ._palette import phylum_colors

        colours = phylum_colors(labels)
    else:
        colours = resolve_colors(labels, palette=palette, theme=theme)
    return colours, dict(zip(labels, colours, strict=True))


def _style(fig: Any, *, theme: str | PlotTheme | None = None) -> Any:
    resolved = get_theme(theme)
    fig.update_layout(
        template="plotly_white",
        paper_bgcolor=resolved.axes_facecolor,
        plot_bgcolor=resolved.axes_facecolor,
        font={"family": resolved.font_family, "size": resolved.base_font_size + 1},
        hoverlabel={"font": {"family": resolved.font_family}},
        legend={"title": {"font": {"size": resolved.base_font_size}}},
        margin={"l": 70, "r": 40, "t": 80, "b": 65},
    )
    fig.update_xaxes(showgrid=False, zeroline=False)
    fig.update_yaxes(showgrid=resolved.grid, gridcolor="rgba(128,128,128,0.20)")
    return fig


def write_figure(fig: Any, path: str | os.PathLike[str]) -> Path:
    """Write one Plotly figure as self-contained HTML, JSON or a static image.

    HTML embeds Plotly.js so the file remains interactive without a network
    connection.  Raster/vector image formats use the optional Kaleido engine.
    """
    destination = Path(path).expanduser()
    suffix = destination.suffix.lower()
    allowed = {".html", ".htm", ".json", ".png", ".jpg", ".jpeg", ".webp", ".svg", ".pdf"}
    if suffix not in allowed:
        raise ValidationError(
            "Interactive figure output must use self-contained HTML, JSON or a "
            f"Kaleido image format; choose from {sorted(allowed)}"
        )
    destination.parent.mkdir(parents=True, exist_ok=True)
    if suffix in {".html", ".htm"}:
        fig.write_html(str(destination), include_plotlyjs=True, full_html=True)
    elif suffix == ".json":
        fig.write_json(str(destination), pretty=True)
    else:
        require("kaleido", purpose="to export a Plotly figure as an image")
        try:
            fig.write_image(str(destination))
        except Exception as exc:  # pragma: no cover - backend/version dependent
            raise ValidationError(f"Kaleido could not export {suffix} output: {exc}") from exc
    _logger.info("wrote %s", destination)
    return destination


def _finish(fig: Any, *, save: str | os.PathLike[str] | None, theme: Any) -> Any:
    _style(fig, theme=theme)
    if save is not None:
        write_figure(fig, save)
    return fig


def _global_annotation(
    tdata: Any,
    *,
    key: str | None,
    group_key: str | None,
    metric: str | None = None,
) -> str | None:
    if key is None or group_key is None or key not in tdata.uns:
        return None
    table = tdata.uns[key]
    if not isinstance(table, pd.DataFrame):
        raise ValidationError(f"uns[{key!r}] is not a DataFrame")
    required = {"comparison", "group_key", "method", "pvalue"}
    if metric is not None:
        required.add("metric")
    missing = sorted(required - set(table.columns))
    if missing:
        raise ValidationError(f"uns[{key!r}] is missing columns: {missing}")
    mask = (table["comparison"] == "global") & (table["group_key"] == group_key)
    if metric is not None:
        mask &= table["metric"] == metric
    matched = table.loc[mask]
    if matched.empty:
        return None
    row = matched.iloc[0]
    try:
        pvalue = float(row["pvalue"])
    except (TypeError, ValueError) as exc:
        raise ValidationError(f"uns[{key!r}] global pvalue must be numeric") from exc
    if np.isnan(pvalue):
        return f"{row['method']} p=not computed"
    if not np.isfinite(pvalue) or not 0 <= pvalue <= 1:
        raise ValidationError(f"uns[{key!r}] global pvalue must be finite in [0, 1]")
    return f"{row['method']} p={pvalue:.3g}"


def _alpha_diversity(
    tdata: Any,
    *,
    metric: str | Sequence[str] | None = None,
    group_key: str | None = None,
    key: str = K.ALPHA_DIVERSITY,
    significance_key: str | None = K.ALPHA_GROUP_SIGNIFICANCE,
    palette: str | Sequence[str] | Mapping[object, str] | None = None,
    theme: str | PlotTheme | None = None,
    save: str | os.PathLike[str] | None = None,
) -> Any:
    _, px = _modules()
    if key not in tdata.uns:
        raise KeyError(
            f"No alpha-diversity table in uns[{key!r}]. Run diversity.alpha_diversity first."
        )
    table = _numeric_frame(tdata.uns[key], context=f"uns[{key!r}]")
    metrics = [metric] if isinstance(metric, str) else list(metric or table.columns)
    if not metrics:
        raise ValidationError("metric must select at least one alpha-diversity column")
    metrics = [str(item) for item in metrics]
    missing = [name for name in metrics if name not in table.columns]
    if missing:
        raise KeyError(f"Metric(s) {missing} not in uns[{key!r}]. Available: {list(table.columns)}")
    selected = table.loc[:, metrics]
    if not selected.index.is_unique:
        raise ValidationError(f"uns[{key!r}] must have unique sample IDs")
    if not selected.index.isin(tdata.obs_names).all():
        raise ValidationError(f"uns[{key!r}] sample IDs must belong to tdata.obs_names")
    wide = selected.copy()
    wide.insert(0, "sample", wide.index.astype(str))
    long = wide.melt(id_vars="sample", var_name="metric", value_name="value")
    title = "Alpha diversity"
    if len(metrics) == 1:
        annotation = _global_annotation(
            tdata,
            key=significance_key,
            group_key=group_key,
            metric=metrics[0],
        )
        title = f"{metrics[0].capitalize()} diversity"
        if annotation:
            title += f" · {annotation}"
    if group_key is not None:
        if group_key not in tdata.obs.columns:
            raise KeyError(f"group_key {group_key!r} is not in tdata.obs")
        groups = tdata.obs.reindex(selected.index)[group_key]
        valid_samples = groups.dropna().index
        if len(valid_samples) == 0:
            raise ValidationError(f"group_key {group_key!r} has no non-missing values")
        group_lookup = groups.astype("string").to_dict()
        long["group"] = long["sample"].map(
            {str(sample): str(group_lookup[sample]) for sample in valid_samples}
        )
        long = long.dropna(subset=["group"])
        levels = list(dict.fromkeys(long["group"].tolist()))
        colours, colour_map = _palette(levels, palette, theme)
        fig = px.box(
            long,
            x="group",
            y="value",
            color="group",
            facet_col="metric" if len(metrics) > 1 else None,
            points="all",
            hover_name="sample",
            category_orders={"group": levels, "metric": metrics},
            color_discrete_sequence=colours,
            color_discrete_map=colour_map,
            labels={"group": group_key, "value": "diversity"},
            title=title,
        )
    else:
        colours, _ = _palette(metrics, palette, theme)
        fig = px.bar(
            long,
            x="sample",
            y="value",
            color="metric",
            facet_col="metric" if len(metrics) > 1 else None,
            category_orders={"metric": metrics},
            color_discrete_sequence=colours,
            title=title,
        )
    if len(metrics) > 1:
        fig.update_yaxes(matches=None)
        fig.for_each_annotation(lambda item: item.update(text=item.text.split("=")[-1]))
    fig.update_layout(boxmode="group", showlegend=group_key is not None)
    return _finish(fig, save=save, theme=theme)


def _core_metrics(
    tdata: Any,
    *,
    key: str = K.CORE_METRICS,
    alpha_metrics: str | Sequence[str] | None = None,
    beta_metrics: str | Sequence[str] | None = None,
    group_key: str | None = None,
    color: str | None = None,
    components: Sequence[int] = (0, 1),
    point_size: float = 60.0,
    palette: str | Sequence[str] | Mapping[object, str] | None = None,
    theme: str | PlotTheme | None = None,
    save: str | os.PathLike[str] | None = None,
) -> Any:
    """Render a manifest-driven alpha/ordination overview in Plotly.

    The static and interactive sections intentionally consume the same
    manifest fields.  This avoids recomputing metrics or silently selecting a
    different distance when a saved ``PlotSpec`` is replayed.
    """
    go, _ = _modules()
    if key not in tdata.uns:
        raise KeyError(f"No core-metrics manifest in uns[{key!r}]")
    manifest = tdata.uns[key]
    if not isinstance(manifest, Mapping):
        raise ValidationError(f"uns[{key!r}] must be a mapping produced by diversity.core_metrics")

    def selection(value: str | Sequence[str] | None, field: str) -> list[str]:
        stored = manifest.get(field, ())
        if not isinstance(stored, Sequence) or isinstance(stored, (str, bytes)):
            raise ValidationError(f"uns[{key!r}] field {field!r} must be a sequence")
        selected = (
            [value]
            if isinstance(value, str)
            else [str(item) for item in value]
            if value is not None
            else [str(item) for item in stored]
        )
        if not selected or len(set(selected)) != len(selected):
            raise ValidationError(f"{field} must contain unique metric names")
        missing = [item for item in selected if item not in stored]
        if missing:
            raise KeyError(f"Metric(s) {missing} are not present in uns[{key!r}]")
        return selected

    alpha = selection(alpha_metrics, "alpha_metrics")
    beta = selection(beta_metrics, "beta_metrics")
    alpha_key = manifest.get("alpha_key")
    ordination_keys = manifest.get("ordination_keys")
    if not isinstance(alpha_key, str) or not isinstance(ordination_keys, Mapping):
        raise ValidationError(
            f"uns[{key!r}] is missing the alpha_key or ordination_keys manifest fields"
        )
    if alpha_key not in tdata.uns:
        raise KeyError(f"Manifest points to missing alpha table uns[{alpha_key!r}]")
    if (
        not isinstance(components, Sequence)
        or isinstance(components, (str, bytes))
        or len(components) != 2
    ):
        raise ValidationError("components must contain exactly two non-negative integer indices")
    if any(
        isinstance(item, bool) or not isinstance(item, (int, np.integer)) or int(item) < 0
        for item in components
    ):
        raise ValidationError("components must contain exactly two non-negative integer indices")
    components = tuple(int(item) for item in components)
    if isinstance(point_size, bool) or not isinstance(
        point_size, (int, float, np.integer, np.floating)
    ):
        raise ValidationError("point_size must be a positive finite number")
    point_size = float(point_size)
    if not np.isfinite(point_size) or point_size <= 0:
        raise ValidationError("point_size must be a positive finite number")

    panels = len(alpha) + len(beta)
    if panels == 0:
        raise ValidationError("core-metrics overview needs at least one panel")
    from plotly.subplots import make_subplots

    fig = make_subplots(
        rows=1,
        cols=panels,
        subplot_titles=[*alpha, *[f"{metric} PCoA" for metric in beta]],
        horizontal_spacing=0.08 if panels > 1 else 0.0,
    )
    alpha_table = _numeric_frame(tdata.uns[alpha_key], context=f"uns[{alpha_key!r}]")
    if not alpha_table.index.is_unique or not alpha_table.index.isin(tdata.obs_names).all():
        raise ValidationError(f"uns[{alpha_key!r}] sample IDs must belong to tdata.obs_names")
    group_column = color or group_key
    if group_column is not None and group_column not in tdata.obs.columns:
        raise KeyError(f"group_key {group_column!r} is not in tdata.obs")

    for column, metric in enumerate(alpha, start=1):
        values = alpha_table[metric].reindex(tdata.obs_names)
        if group_column is None:
            fig.add_trace(
                go.Bar(
                    x=values.index.astype(str),
                    y=values.to_numpy(dtype=float),
                    name=metric,
                    marker_color=_palette([metric], palette, theme)[1].get(metric),
                    showlegend=False,
                    hovertemplate="sample=%{x}<br>value=%{y:.4g}<extra></extra>",
                ),
                row=1,
                col=column,
            )
        else:
            groups = tdata.obs.reindex(values.index)[group_column]
            levels = list(dict.fromkeys(groups.dropna().astype(str).tolist()))
            _, colour_map = _palette(levels, palette, theme)
            for level in levels:
                mask = groups.astype("string") == level
                subset = values.loc[mask.fillna(False).to_numpy()]
                fig.add_trace(
                    go.Box(
                        x=[level] * len(subset),
                        y=subset.to_numpy(dtype=float),
                        name=level,
                        legendgroup=level,
                        showlegend=column == 1,
                        marker_color=colour_map[level],
                        boxpoints="all",
                        customdata=np.asarray(subset.index.astype(str))[:, None],
                        hovertemplate="group=%{x}<br>sample=%{customdata[0]}<br>value=%{y:.4g}<extra></extra>",
                    ),
                    row=1,
                    col=column,
                )
        fig.update_yaxes(title_text=metric, row=1, col=column)

    for offset, metric in enumerate(beta, start=len(alpha) + 1):
        embedding_key = ordination_keys.get(metric)
        if not isinstance(embedding_key, str) or embedding_key not in tdata.obsm:
            raise KeyError(f"Manifest points to missing PCoA embedding for beta metric {metric!r}")
        coordinates = _numeric_frame(tdata.obsm[embedding_key], context=f"obsm[{embedding_key!r}]")
        if max(components) >= coordinates.shape[1]:
            raise ValidationError(
                f"components {components} exceed {coordinates.shape[1]} coordinates for {metric!r}"
            )
        frame = coordinates.iloc[:, list(components)].copy()
        frame.columns = ["x", "y"]
        group_column = color or group_key
        if group_column is None:
            fig.add_trace(
                go.Scatter(
                    x=frame["x"],
                    y=frame["y"],
                    mode="markers",
                    name=metric,
                    showlegend=False,
                    marker={
                        "size": point_size,
                        "color": "#4C78A8",
                        "line": {"width": 0.6, "color": "#333333"},
                    },
                    customdata=np.asarray(frame.index.astype(str))[:, None],
                    hovertemplate="sample=%{customdata[0]}<br>PCo1=%{x:.4g}<br>PCo2=%{y:.4g}<extra></extra>",
                ),
                row=1,
                col=offset,
            )
        else:
            groups = tdata.obs.reindex(frame.index)[group_column]
            levels = list(dict.fromkeys(groups.dropna().astype(str).tolist()))
            _, colour_map = _palette(levels, palette, theme)
            for level in levels:
                mask = groups.astype("string") == level
                subset = frame.loc[mask.fillna(False).to_numpy()]
                fig.add_trace(
                    go.Scatter(
                        x=subset["x"],
                        y=subset["y"],
                        mode="markers",
                        name=level,
                        legendgroup=level,
                        showlegend=offset == len(alpha) + 1,
                        marker={
                            "size": point_size,
                            "color": colour_map[level],
                            "line": {"width": 0.6, "color": "#333333"},
                        },
                        customdata=np.asarray(subset.index.astype(str))[:, None],
                        hovertemplate="group="
                        + level
                        + "<br>sample=%{customdata[0]}<br>PCo1=%{x:.4g}<br>PCo2=%{y:.4g}<extra></extra>",
                    ),
                    row=1,
                    col=offset,
                )
        fig.update_xaxes(title_text="PCo1", row=1, col=offset)
        fig.update_yaxes(
            title_text="PCo2",
            row=1,
            col=offset,
            scaleanchor=f"x{offset if offset > 1 else ''}",
            scaleratio=1,
        )

    fig.update_layout(
        title=(
            "Phylogenetic core metrics" if key == K.CORE_METRICS_PHYLOGENETIC else "Core metrics"
        ),
        height=500,
        width=max(620, 390 * panels),
        boxmode="group",
        showlegend=group_column is not None,
    )
    return _finish(fig, save=save, theme=theme)


def _core_metrics_phylogenetic(
    tdata: Any,
    *,
    key: str = K.CORE_METRICS_PHYLOGENETIC,
    **params: Any,
) -> Any:
    """Render the tree-aware overview with its dedicated default key."""
    return _core_metrics(tdata, key=key, **params)


def _ordination(
    tdata: Any,
    *,
    key: str = K.PCOA,
    components: Sequence[int] = (0, 1),
    color: str | None = None,
    significance_key: str | None = K.BETA_GROUP_SIGNIFICANCE,
    palette: str | Sequence[str] | Mapping[object, str] | None = None,
    point_size: float = 60.0,
    label_samples: bool = False,
    ellipse: str = "none",
    ellipse_level: float = 0.95,
    show_centroids: bool = False,
    theme: str | PlotTheme | None = None,
    save: str | os.PathLike[str] | None = None,
) -> Any:
    go, px = _modules()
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
            f"ordination.spectral_embedding or ordination.umap first. Available: {sorted(tdata.obsm)}"
        )
    coordinates = _numeric_frame(tdata.obsm[key], context=f"obsm[{key!r}]")
    from .downstream import _ordination_component_indices, _ordination_group_geometry

    selected = _ordination_component_indices(components, available=coordinates.shape[1])
    x_index, y_index = selected[:2]
    z_index = selected[2] if len(selected) == 3 else None
    if isinstance(point_size, bool) or not isinstance(point_size, (int, float)):
        raise ValidationError("point_size must be a positive finite number")
    point_size_value = float(point_size)
    if not np.isfinite(point_size_value) or point_size_value <= 0:
        raise ValidationError("point_size must be a positive finite number")

    frame = pd.DataFrame(
        {
            "sample": coordinates.index.astype(str),
            "x": coordinates.iloc[:, x_index].to_numpy(dtype=float),
            "y": coordinates.iloc[:, y_index].to_numpy(dtype=float),
            **(
                {"z": coordinates.iloc[:, z_index].to_numpy(dtype=float)}
                if z_index is not None
                else {}
            ),
        },
        index=coordinates.index,
    )
    title = {"pcoa": "PCoA", "pca": "PCA", "umap": "UMAP", "spectral": "Spectral"}.get(
        key.lower(), key
    )
    annotation = _global_annotation(tdata, key=significance_key, group_key=color)
    if annotation:
        title += f" · {annotation}"

    plot_kwargs: dict[str, Any] = {
        "data_frame": frame,
        "x": "x",
        "y": "y",
        **({"z": "z"} if z_index is not None else {}),
        "hover_name": "sample",
        "text": "sample" if label_samples else None,
        "title": title,
    }
    categorical_values: pd.Series | None = None
    colour_map: dict[str, str] = {}
    if color is not None:
        if color not in tdata.obs.columns:
            raise KeyError(f"color {color!r} is not in tdata.obs")
        values = tdata.obs.reindex(coordinates.index)[color]
        valid = values.notna()
        if not valid.any():
            raise ValidationError(f"color {color!r} has no non-missing values")
        frame = frame.loc[valid].copy()
        values = values.loc[valid]
        frame[color] = values.to_numpy()
        plot_kwargs["data_frame"] = frame
        plot_kwargs["color"] = color
        if pd.api.types.is_numeric_dtype(values):
            if ellipse != "none" or show_centroids:
                raise ValidationError(
                    "ellipse and show_centroids require a categorical color column"
                )
            plot_kwargs["color_continuous_scale"] = get_theme(theme).sequential
        else:
            frame[color] = frame[color].astype(str)
            levels = list(dict.fromkeys(frame[color].tolist()))
            categorical_values = frame[color].copy()
            colours, colour_map = _palette(levels, palette, theme)
            plot_kwargs.update(
                symbol=color,
                category_orders={color: levels},
                color_discrete_sequence=colours,
                color_discrete_map=colour_map,
            )
    elif ellipse != "none" or show_centroids:
        raise ValidationError(
            "ellipse and show_centroids require color to name a categorical obs column"
        )
    fig = px.scatter(**plot_kwargs) if z_index is None else px.scatter_3d(**plot_kwargs)
    marker_size = max(7.0, math.sqrt(point_size_value) * 1.5)
    fig.update_traces(
        marker={"size": marker_size, "line": {"color": "white", "width": 0.8}, "opacity": 0.88},
        textposition="top center",
    )
    if categorical_values is not None and (ellipse != "none" or show_centroids):
        valid_ellipse_count = 0
        for level in dict.fromkeys(categorical_values.tolist()):
            mask = categorical_values.to_numpy() == level
            coordinate_columns = ["x", "y"] + (["z"] if z_index is not None else [])
            points = frame.loc[mask, coordinate_columns].to_numpy(dtype=float)
            finite = np.isfinite(points).all(axis=1)
            points = points[finite]
            colour = colour_map[str(level)]
            if len(points) and show_centroids:
                centroid = points.mean(axis=0)
                centroid_trace = (
                    go.Scatter(
                        x=[float(centroid[0])],
                        y=[float(centroid[1])],
                        mode="markers",
                        marker={"symbol": "x", "size": 12, "color": colour},
                        name=f"{level} centroid",
                        legendgroup=str(level),
                        showlegend=False,
                        hoverinfo="skip",
                    )
                    if z_index is None
                    else go.Scatter3d(
                        x=[float(centroid[0])],
                        y=[float(centroid[1])],
                        z=[float(centroid[2])],
                        mode="markers",
                        marker={"symbol": "x", "size": 7, "color": colour},
                        name=f"{level} centroid",
                        legendgroup=str(level),
                        showlegend=False,
                        hoverinfo="skip",
                    )
                )
                fig.add_trace(centroid_trace)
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
            if z_index is None:
                angles = np.linspace(0.0, 2.0 * np.pi, 80)
                ellipse_points = (
                    centroid[None, :]
                    + (
                        np.cos(angles)[:, None]
                        * (radius * np.sqrt(eigenvalues[0]))
                        * eigenvectors[:, 0][None, :]
                    )
                    + (
                        np.sin(angles)[:, None]
                        * (radius * np.sqrt(eigenvalues[1]))
                        * eigenvectors[:, 1][None, :]
                    )
                )
                fig.add_trace(
                    go.Scatter(
                        x=ellipse_points[:, 0],
                        y=ellipse_points[:, 1],
                        mode="lines",
                        line={
                            "color": colour,
                            "width": 1.4,
                            "dash": "dash" if ellipse == "confidence" else "solid",
                        },
                        name=f"{level} {ellipse} ellipse",
                        legendgroup=str(level),
                        showlegend=False,
                        hoverinfo="skip",
                    )
                )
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
                fig.add_trace(
                    go.Surface(
                        x=surface[..., 0],
                        y=surface[..., 1],
                        z=surface[..., 2],
                        surfacecolor=np.zeros(surface.shape[:2], dtype=float),
                        colorscale=[[0.0, colour], [1.0, colour]],
                        cmin=0.0,
                        cmax=1.0,
                        opacity=0.18,
                        showscale=False,
                        name=f"{level} {ellipse} ellipsoid",
                        legendgroup=str(level),
                        showlegend=False,
                        hoverinfo="skip",
                    )
                )
            valid_ellipse_count += 1
        if ellipse != "none" and valid_ellipse_count == 0:
            minimum = "four" if z_index is not None else "three"
            shape = "non-coplanar" if z_index is not None else "non-collinear"
            raise ValidationError(
                f"ellipse requires at least one categorical group with {minimum} finite, "
                f"{shape} samples"
            )
        if ellipse != "none":
            shape_name = "ellipsoids" if z_index is not None else "ellipses"
            fig.update_layout(title=f"{title}<br>{ellipse} group {shape_name}")
        elif show_centroids:
            fig.update_layout(title=f"{title}<br>with group centroids")
    variance = tdata.uns.get(f"{key}_variance")

    def axis_label(index: int) -> str:
        name = str(coordinates.columns[index])
        if isinstance(variance, pd.Series) and index < len(variance):
            value = float(variance.iloc[index])
            if np.isfinite(value):
                return f"{name} ({value:.1%})"
        return name

    if z_index is None:
        fig.update_xaxes(title=axis_label(x_index), zeroline=True, zerolinecolor="#999999")
        fig.update_yaxes(title=axis_label(y_index), zeroline=True, zerolinecolor="#999999")
    else:
        fig.update_layout(
            scene={
                "xaxis": {"title": axis_label(x_index), "zeroline": True},
                "yaxis": {"title": axis_label(y_index), "zeroline": True},
                "zaxis": {"title": axis_label(z_index), "zeroline": True},
                "aspectmode": "data",
            }
        )
    return _finish(fig, save=save, theme=theme)


def _ordination_biplot(
    tdata: Any,
    *,
    key: str = K.PCOA,
    biplot_key: str = K.PCOA_BIPLOT,
    components: Sequence[int] = (0, 1),
    color: str | None = None,
    top_n: int = 10,
    label_key: str | None = None,
    arrow_scale: float | None = None,
    significance_key: str | None = K.BETA_GROUP_SIGNIFICANCE,
    ellipse: str = "none",
    ellipse_level: float = 0.95,
    show_centroids: bool = False,
    point_size: float = 60.0,
    label_samples: bool = False,
    palette: str | Sequence[str] | Mapping[object, str] | None = None,
    theme: str | PlotTheme | None = None,
    save: str | os.PathLike[str] | None = None,
) -> Any:
    """Render an interactive feature biplot."""
    go, _ = _modules()
    from .downstream import _ordination_biplot_vectors

    vectors, selected, resolved_scale = _ordination_biplot_vectors(
        tdata,
        key=key,
        biplot_key=biplot_key,
        components=components,
        top_n=top_n,
        label_key=label_key,
        arrow_scale=arrow_scale,
    )
    figure = _ordination(
        tdata,
        key=key,
        components=selected,
        color=color,
        significance_key=significance_key,
        palette=palette,
        point_size=point_size,
        label_samples=label_samples,
        ellipse=ellipse,
        ellipse_level=ellipse_level,
        show_centroids=show_centroids,
        theme=theme,
        save=None,
    )
    component_names = [str(tdata.obsm[key].columns[index]) for index in selected]
    arrow_colour = get_theme(theme).categorical[-1]
    is_3d = len(selected) == 3
    for feature, row in vectors.iterrows():
        values = [float(row[name]) for name in component_names]
        label = str(row["label"])
        customdata = [
            [str(feature), float(row["score_norm"]), resolved_scale],
            [str(feature), float(row["score_norm"]), resolved_scale],
        ]
        hovertemplate = (
            "feature=%{customdata[0]}<br>projected norm=%{customdata[1]:.4g}"
            "<br>arrow scale=%{customdata[2]:.4g}<extra></extra>"
        )
        if is_3d:
            trace = go.Scatter3d(
                x=[0.0, values[0]],
                y=[0.0, values[1]],
                z=[0.0, values[2]],
                mode="lines+markers+text",
                line={"color": arrow_colour, "width": 4},
                marker={"color": arrow_colour, "size": [0, 5], "symbol": ["circle", "diamond"]},
                text=["", label],
                textposition="top center",
                customdata=customdata,
                hovertemplate=hovertemplate,
                name=label,
                showlegend=False,
            )
        else:
            trace = go.Scatter(
                x=[0.0, values[0]],
                y=[0.0, values[1]],
                mode="lines+markers+text",
                line={"color": arrow_colour, "width": 1.6},
                marker={
                    "color": arrow_colour,
                    "size": [0, 9],
                    "symbol": ["circle", "triangle-up"],
                },
                text=["", label],
                textposition="top center",
                customdata=customdata,
                hovertemplate=hovertemplate,
                name=label,
                showlegend=False,
            )
        figure.add_trace(trace)
    base_title = figure.layout.title.text or str(key)
    figure.update_layout(
        title=f"{base_title}<br>feature biplot · top {len(vectors)} · scale {resolved_scale:.3g}"
    )
    return _finish(figure, save=save, theme=theme)


def _significance(
    tdata: Any,
    *,
    key: str,
    alpha: float,
    order: str,
    max_pairs: int | None,
    show_global: bool,
    title_prefix: str,
    metric_column: str,
    palette: str | Sequence[str] | Mapping[object, str] | None,
    theme: str | PlotTheme | None,
    save: str | os.PathLike[str] | None,
) -> Any:
    go, _ = _modules()
    alpha_value = _validate_probability(alpha, name="alpha")
    if key not in tdata.uns:
        raise KeyError(f"No group-significance table in uns[{key!r}]")
    table = tdata.uns[key]
    if not isinstance(table, pd.DataFrame):
        raise ValidationError(f"uns[{key!r}] is {type(table).__name__}, expected a DataFrame")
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
    plotted = table.copy()
    if plotted.empty:
        raise ValidationError(f"uns[{key!r}] has no rows to plot")
    if not plotted["comparison"].isin(["global", "pairwise"]).all():
        raise ValidationError(f"uns[{key!r}] comparison must be 'global' or 'pairwise'")
    for column in ("effect_size", "pvalue", "qvalue"):
        numeric = pd.to_numeric(plotted[column], errors="coerce")
        invalid = numeric.isna() & plotted[column].notna()
        if invalid.any() or np.isinf(numeric.to_numpy()).any():
            raise ValidationError(f"uns[{key!r}] contains invalid {column} values")
        plotted[column] = numeric
    if not np.isfinite(plotted["effect_size"].to_numpy()).all():
        raise ValidationError(f"uns[{key!r}] must contain finite effect sizes")
    if (
        not plotted["pvalue"].dropna().between(0, 1).all()
        or not plotted["qvalue"].dropna().between(0, 1).all()
    ):
        raise ValidationError(f"uns[{key!r}] pvalue/qvalue must be in [0, 1]")
    pairwise = plotted.loc[plotted["comparison"] == "pairwise"].copy()
    global_rows = plotted.loc[plotted["comparison"] == "global"].copy()
    if pairwise[["group_a", "group_b"]].isna().any(axis=None):
        raise ValidationError(f"uns[{key!r}] pairwise rows require group_a and group_b")
    if order not in {"qvalue", "effect", "input"}:
        raise ValidationError("order must be 'qvalue', 'effect' or 'input'")
    if order == "qvalue":
        pairwise = pairwise.sort_values(["qvalue", "pvalue"], kind="stable")
    elif order == "effect":
        pairwise = pairwise.assign(__abs=pairwise["effect_size"].abs()).sort_values(
            ["__abs", "qvalue"], ascending=[False, True], kind="stable"
        )
    if max_pairs is not None:
        if isinstance(max_pairs, bool) or not isinstance(max_pairs, (int, np.integer)):
            raise ValidationError("max_pairs must be a non-negative integer or None")
        if int(max_pairs) < 0:
            raise ValidationError("max_pairs must be a non-negative integer or None")
        pairwise = pairwise.head(int(max_pairs))
    plotted = pd.concat([global_rows if show_global else global_rows.iloc[0:0], pairwise])
    if plotted.empty:
        raise ValidationError("No group-significance rows remain after filtering")

    effect_names = plotted["effect_size_name"].astype(str).unique().tolist()
    mixed_scales = len(effect_names) > 1
    labels: list[str] = []
    for _, row in plotted.iterrows():
        if row["comparison"] == "global":
            label = f"global · {row['method']}"
        else:
            label = f"{row['group_a']} vs {row['group_b']} · {row['method']}"
        if mixed_scales:
            label += f" [{row['effect_size_name']}]"
        labels.append(label)
    plotted = plotted.assign(__label=labels)
    levels = ["global", "significant", "not significant"]
    colours, colour_map = _palette(levels, palette, theme)
    colour_map.setdefault("global", colours[0])
    figure = go.Figure()
    legend_seen: set[str] = set()
    for _, row in plotted.iterrows():
        is_global = row["comparison"] == "global"
        significant = bool(np.isfinite(row["qvalue"]) and float(row["qvalue"]) < alpha_value)
        state = "global" if is_global else ("significant" if significant else "not significant")
        symbol = "square" if is_global else ("circle" if significant else "diamond-open")
        dash = "dash" if is_global else ("solid" if significant else "dot")
        label = str(row["__label"])
        effect = float(row["effect_size"])
        qvalue = float(row["qvalue"])
        pvalue = float(row["pvalue"])
        figure.add_trace(
            go.Scatter(
                x=[0.0, effect],
                y=[label, label],
                mode="lines",
                line={"color": colour_map[state], "width": 2.2, "dash": dash},
                hoverinfo="skip",
                showlegend=False,
            )
        )
        figure.add_trace(
            go.Scatter(
                x=[effect],
                y=[label],
                mode="markers+text",
                marker={
                    "symbol": symbol,
                    "size": 12,
                    "color": colour_map[state],
                    "line": {"color": "#222222", "width": 0.8},
                },
                text=[f"q={qvalue:.3g}" if np.isfinite(qvalue) else "q=not computed"],
                textposition="middle right" if effect >= 0 else "middle left",
                customdata=[[pvalue, qvalue, str(row["method"]), str(row["effect_size_name"])]],
                hovertemplate=(
                    "%{y}<br>effect=%{x:.4g}<br>p=%{customdata[0]:.4g}"
                    "<br>q=%{customdata[1]:.4g}<br>method=%{customdata[2]}"
                    "<br>scale=%{customdata[3]}<extra></extra>"
                ),
                name=state,
                legendgroup=state,
                showlegend=state not in legend_seen,
            )
        )
        legend_seen.add(state)
    title = title_prefix
    if metric_column in plotted.columns:
        metrics = plotted[metric_column].dropna().astype(str).unique()
        if len(metrics) == 1:
            title += f" · {metrics[0]}"
    if show_global and not global_rows.empty:
        row = global_rows.iloc[0]
        title += (
            f" · global {row['method']} p={float(row['pvalue']):.3g}"
            if np.isfinite(row["pvalue"])
            else f" · global {row['method']} p=not computed"
        )
    x_title = effect_names[0] if not mixed_scales else "effect size (row-specific scale)"
    figure.update_layout(
        title=title,
        xaxis_title=x_title,
        yaxis_title="comparison",
        height=max(420, 78 * len(plotted) + 170),
        hovermode="closest",
        legend_title_text="evidence",
    )
    figure.update_yaxes(categoryorder="array", categoryarray=labels[::-1])
    figure.add_vline(x=0.0, line_color="#666666", line_dash="dot", line_width=1)
    return _finish(figure, save=save, theme=theme)


def _alpha_group_significance(
    tdata: Any,
    *,
    key: str = K.ALPHA_GROUP_SIGNIFICANCE,
    alpha: float = 0.05,
    order: str = "qvalue",
    max_pairs: int | None = 20,
    show_global: bool = True,
    palette: str | Sequence[str] | Mapping[object, str] | None = None,
    theme: str | PlotTheme | None = None,
    save: str | os.PathLike[str] | None = None,
) -> Any:
    return _significance(
        tdata,
        key=key,
        alpha=alpha,
        order=order,
        max_pairs=max_pairs,
        show_global=show_global,
        title_prefix="Alpha-group significance",
        metric_column="metric",
        palette=palette,
        theme=theme,
        save=save,
    )


def _beta_group_significance(
    tdata: Any,
    *,
    key: str = K.BETA_GROUP_SIGNIFICANCE,
    alpha: float = 0.05,
    order: str = "qvalue",
    max_pairs: int | None = 20,
    show_global: bool = True,
    palette: str | Sequence[str] | Mapping[object, str] | None = None,
    theme: str | PlotTheme | None = None,
    save: str | os.PathLike[str] | None = None,
) -> Any:
    return _significance(
        tdata,
        key=key,
        alpha=alpha,
        order=order,
        max_pairs=max_pairs,
        show_global=show_global,
        title_prefix="Beta-group significance",
        metric_column="distance_key",
        palette=palette,
        theme=theme,
        save=save,
    )


def _composition_data(
    tdata: Any,
    *,
    top_n: int,
    layer: str | None,
    group_key: str | None,
    normalize: bool,
    other_label: str,
    aggregate_groups: bool,
) -> pd.DataFrame:
    if isinstance(top_n, bool) or not isinstance(top_n, (int, np.integer)) or int(top_n) < 1:
        raise ValidationError("top_n must be an integer >= 1")
    matrix = _as_frame(tdata.get_matrix(layer))
    try:
        matrix = matrix.apply(pd.to_numeric, errors="raise").astype(float)
    except (TypeError, ValueError) as exc:
        raise ValidationError("Composition plotting needs a numeric matrix") from exc
    values = matrix.to_numpy(dtype=float)
    if values.size == 0 or not np.isfinite(values).all() or (values < 0).any():
        raise ValidationError("Composition plotting needs a finite non-negative matrix")
    selected = matrix.sum(axis=0).sort_values(ascending=False).head(int(top_n)).index.tolist()
    plotted = matrix.loc[:, selected].copy()
    remainder = matrix.drop(columns=selected)
    if remainder.shape[1] > 0:
        plotted[other_label] = remainder.sum(axis=1)
    if normalize:
        totals = plotted.sum(axis=1).replace(0, np.nan)
        plotted = plotted.div(totals, axis=0).fillna(0.0)
    if group_key is not None:
        if group_key not in tdata.obs.columns:
            raise KeyError(f"group_key {group_key!r} is not in tdata.obs")
        groups = tdata.obs.reindex(plotted.index)[group_key]
        if not groups.notna().any():
            raise ValidationError(f"group_key {group_key!r} has no non-missing values")
        if aggregate_groups:
            plotted = (
                plotted.assign(__group=groups)
                .dropna(subset=["__group"])
                .groupby("__group", sort=False, observed=True)
                .mean()
            )
        else:
            order = groups.sort_values(kind="stable", na_position="last").index
            plotted = plotted.loc[order]
    return plotted


def _add_group_separators(figure: Any, groups: pd.Series | None) -> None:
    if groups is None or groups.empty:
        return
    previous = None
    for position, value in enumerate(groups.astype(str).tolist()):
        if previous is not None and value != previous:
            figure.add_vline(
                x=position - 0.5,
                line_dash="dash",
                line_color="#9e9e9e",
                line_width=0.7,
            )
        previous = value


def _stacked_bar(
    tdata: Any,
    *,
    top_n: int,
    layer: str | None,
    group_key: str | None,
    normalize: bool,
    other_label: str,
    aggregate_groups: bool,
    title: str,
    palette: str | Sequence[str] | Mapping[object, str] | None,
    theme: str | PlotTheme | None,
    save: str | os.PathLike[str] | None,
) -> Any:
    go, _ = _modules()
    plotted = _composition_data(
        tdata,
        top_n=top_n,
        layer=layer,
        group_key=group_key,
        normalize=normalize,
        other_label=other_label,
        aggregate_groups=aggregate_groups,
    )
    _, colour_map = _palette([str(column) for column in plotted.columns], palette, theme)
    figure = go.Figure()
    for feature in plotted.columns:
        colour = "#BDBDBD" if str(feature) == other_label else colour_map[str(feature)]
        figure.add_trace(
            go.Bar(
                x=plotted.index.astype(str),
                y=plotted[feature].to_numpy(dtype=float),
                name=str(feature),
                marker={"color": colour, "line": {"color": "white", "width": 0.4}},
                hovertemplate=(
                    f"%{{x}}<br>feature={feature}<br>"
                    + ("relative abundance" if normalize else "abundance")
                    + "=%{y:.4g}<extra></extra>"
                ),
            )
        )
    figure.update_layout(
        barmode="stack",
        title=title,
        xaxis_title=group_key if aggregate_groups and group_key else "sample",
        yaxis_title="relative abundance" if normalize else "abundance",
        legend_title_text="feature",
        hovermode="x unified",
    )
    if normalize:
        figure.update_yaxes(range=[0, 1])
    return _finish(figure, save=save, theme=theme)


def _composition(
    tdata: Any,
    *,
    top_n: int = 12,
    layer: str | None = None,
    group_key: str | None = None,
    normalize: bool = True,
    other_label: str = "Other",
    layout: str = "group",
    palette: str | Sequence[str] | Mapping[object, str] | None = None,
    theme: str | PlotTheme | None = None,
    save: str | os.PathLike[str] | None = None,
) -> Any:
    from .advanced import _composition_frame, _resolve_layout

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
    go, _ = _modules()
    _, colour_map = _palette([str(column) for column in plotted.columns], palette, theme)
    figure = go.Figure()
    for feature in plotted.columns:
        colour = "#BDBDBD" if str(feature) == other_label else colour_map[str(feature)]
        figure.add_trace(
            go.Bar(
                x=plotted.index.astype(str),
                y=plotted[feature].to_numpy(dtype=float),
                name=str(feature),
                marker={"color": colour, "line": {"color": "white", "width": 0.4}},
                hovertemplate=(
                    f"%{{x}}<br>feature={feature}<br>"
                    + ("relative abundance" if normalize else "abundance")
                    + "=%{y:.4g}<extra></extra>"
                ),
            )
        )
    sample_layout = resolved_layout == "sample"
    if sample_layout:
        title = f"Community composition by {group_key}"
    elif group_key:
        title = "Community composition"
    else:
        title = f"Top {top_n} features"
    figure.update_layout(
        barmode="stack",
        title=title,
        xaxis_title="sample" if sample_layout or group_key is None else group_key,
        yaxis_title="relative abundance" if normalize else "abundance",
        legend_title_text="feature",
        hovermode="x unified",
    )
    if normalize:
        figure.update_yaxes(range=[0, 1])
    _add_group_separators(figure, sample_groups)
    return _finish(figure, save=save, theme=theme)


def _sample_proportion(
    tdata: Any,
    *,
    group_key: str,
    top_n: int = 12,
    layer: str | None = None,
    normalize: bool = True,
    other_label: str = "Other",
    palette: str | Sequence[str] | Mapping[object, str] | None = None,
    theme: str | PlotTheme | None = None,
    save: str | os.PathLike[str] | None = None,
) -> Any:
    return _composition(
        tdata,
        top_n=top_n,
        layer=layer,
        group_key=group_key,
        normalize=normalize,
        other_label=other_label,
        layout="sample",
        palette=palette,
        theme=theme,
        save=save,
    )


def _taxa_barplot(
    tdata: Any,
    *,
    rank: str = "phylum",
    taxonomy_key: str = "taxonomy",
    top_n: int = 12,
    layer: str | None = None,
    group_key: str | None = None,
    normalize: bool = True,
    other_label: str = "Other",
    layout: str = "group",
    palette: str | Sequence[str] | Mapping[object, str] | None = None,
    theme: str | PlotTheme | None = None,
    save: str | os.PathLike[str] | None = None,
) -> Any:
    """Render the taxonomy-collapsed composition contract with Plotly."""
    go, _ = _modules()
    # Share the scientific selection boundary with the matplotlib renderer so
    # a PlotSpec cannot silently collapse a different set of taxa by backend.
    from .advanced import _taxa_barplot_data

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
    labels = [str(column) for column in plotted.columns]
    _, colour_map = _palette(labels, palette, theme)
    other_name = other_label.strip()
    figure = go.Figure()
    for taxon in plotted.columns:
        taxon_name = str(taxon)
        colour = "#BDBDBD" if taxon_name == other_name else colour_map[taxon_name]
        figure.add_trace(
            go.Bar(
                x=plotted.index.astype(str),
                y=plotted[taxon].to_numpy(dtype=float),
                name=taxon_name,
                marker={"color": colour, "line": {"color": "white", "width": 0.4}},
                customdata=np.repeat(rank_name, len(plotted)),
                hovertemplate=(
                    "%{x}<br>rank=%{customdata}<br>taxon="
                    + taxon_name
                    + ("<br>relative abundance=%{y:.4g}" if normalize else "<br>abundance=%{y:.4g}")
                    + "<extra></extra>"
                ),
            )
        )
    figure.update_layout(
        barmode="stack",
        title=f"Taxonomic composition at {rank_name}",
        xaxis_title="sample"
        if str(layout).strip().lower() == "sample" or group_key is None
        else group_key,
        yaxis_title="relative abundance" if normalize else "abundance",
        legend_title_text=rank_name,
        hovermode="x unified",
    )
    if normalize:
        figure.update_yaxes(range=[0, 1])
    _add_group_separators(figure, sample_groups)
    return _finish(figure, save=save, theme=theme)


def _abundance_bar(
    tdata: Any,
    *,
    top_n: int = 15,
    layer: str | None = None,
    group_key: str | None = None,
    palette: str | Sequence[str] | Mapping[object, str] | None = None,
    theme: str | PlotTheme | None = None,
    save: str | os.PathLike[str] | None = None,
) -> Any:
    return _stacked_bar(
        tdata,
        top_n=top_n,
        layer=layer,
        group_key=group_key,
        normalize=False,
        other_label="Other",
        aggregate_groups=False,
        title=f"Top {top_n} features",
        palette=palette,
        theme=theme,
        save=save,
    )


def _distance_heatmap(
    tdata: Any,
    *,
    key: str = K.BRAYCURTIS,
    group_key: str | None = None,
    cmap: str = "viridis",
    theme: str | PlotTheme | None = None,
    save: str | os.PathLike[str] | None = None,
) -> Any:
    go, _ = _modules()
    if key not in tdata.obsp:
        raise KeyError(
            f"No distance matrix {key!r} in obsp. Run diversity.beta_diversity first. "
            f"Available: {sorted(tdata.obsp)}"
        )
    distances = _numeric_frame(tdata.obsp[key], context=f"obsp[{key!r}]")
    if distances.shape[0] != distances.shape[1] or not distances.index.equals(distances.columns):
        raise ValidationError(f"obsp[{key!r}] must be square with matching sample IDs")
    groups: pd.Series | None = None
    if group_key is not None:
        if group_key not in tdata.obs.columns:
            raise KeyError(f"group_key {group_key!r} is not in tdata.obs")
        groups = tdata.obs.reindex(distances.index)[group_key]
        order = groups.sort_values(kind="stable", na_position="last").index
        distances = distances.loc[order, order]
        groups = groups.loc[order]
    figure = go.Figure(
        data=go.Heatmap(
            z=distances.to_numpy(dtype=float),
            x=distances.columns.astype(str),
            y=distances.index.astype(str),
            colorscale=cmap,
            colorbar={"title": f"{key}<br>distance"},
            hovertemplate="row=%{y}<br>column=%{x}<br>distance=%{z:.4g}<extra></extra>",
        )
    )
    if groups is not None:
        levels = groups.astype("string")
        boundaries = np.flatnonzero(levels.to_numpy()[1:] != levels.to_numpy()[:-1]) + 0.5
        for boundary in boundaries:
            figure.add_hline(y=boundary, line_color="white", line_width=1.5)
            figure.add_vline(x=boundary, line_color="white", line_width=1.5)
    figure.update_layout(
        title=f"{key} distances",
        xaxis_title="sample",
        yaxis_title="sample",
        height=max(520, 28 * len(distances) + 220),
    )
    figure.update_yaxes(autorange="reversed", scaleanchor="x", scaleratio=1)
    return _finish(figure, save=save, theme=theme)


def _volcano(
    tdata: Any,
    *,
    key: str = K.DIFFERENTIAL_ABUNDANCE,
    alpha: float = 0.05,
    lfc_threshold: float = 1.0,
    label_top: int = 10,
    theme: str | PlotTheme | None = None,
    save: str | os.PathLike[str] | None = None,
) -> Any:
    go, _ = _modules()
    alpha_value = _validate_probability(alpha, name="alpha")
    if isinstance(lfc_threshold, bool) or not isinstance(
        lfc_threshold, (int, float, np.integer, np.floating)
    ):
        raise ValidationError("lfc_threshold must be a finite non-negative number")
    threshold = float(lfc_threshold)
    if not np.isfinite(threshold) or threshold < 0:
        raise ValidationError("lfc_threshold must be a finite non-negative number")
    if isinstance(label_top, bool) or not isinstance(label_top, (int, np.integer)) or label_top < 0:
        raise ValidationError("label_top must be a non-negative integer")
    if key not in tdata.uns:
        raise KeyError(f"No differential-abundance table in uns[{key!r}]")
    table = tdata.uns[key]
    if not isinstance(table, pd.DataFrame):
        raise ValidationError(f"uns[{key!r}] is not a DataFrame")
    required = {"log2_fold_change", "qvalue", "feature"}
    missing = sorted(required - set(table.columns))
    if missing:
        raise ValidationError(
            f"uns[{key!r}] is missing column(s) {missing}. A volcano plot needs a two-group result."
        )
    frame = table.loc[:, list(required)].copy()
    frame["log2_fold_change"] = pd.to_numeric(frame["log2_fold_change"], errors="coerce")
    frame["qvalue"] = pd.to_numeric(frame["qvalue"], errors="coerce")
    frame = frame.dropna(subset=["qvalue", "log2_fold_change"])
    if frame.empty or not np.isfinite(frame[["qvalue", "log2_fold_change"]].to_numpy()).all():
        raise ValidationError(f"uns[{key!r}] has no finite volcano coordinates")
    if not frame["qvalue"].between(0, 1).all():
        raise ValidationError(f"uns[{key!r}] qvalue must be in [0, 1]")
    frame["neg_log10_q"] = -np.log10(frame["qvalue"].clip(lower=1e-300))
    significant = (frame["qvalue"] < alpha_value) & (frame["log2_fold_change"].abs() >= threshold)
    frame["status"] = np.where(
        significant & (frame["log2_fold_change"] > 0),
        "enriched",
        np.where(significant & (frame["log2_fold_change"] < 0), "depleted", "not significant"),
    )
    colours = {"enriched": "#D55E00", "depleted": "#0072B2", "not significant": "#A6A6A6"}
    symbols = {
        "enriched": "triangle-up",
        "depleted": "triangle-down",
        "not significant": "circle-open",
    }
    figure = go.Figure()
    for status in ("not significant", "enriched", "depleted"):
        subset = frame.loc[frame["status"] == status]
        if subset.empty:
            continue
        figure.add_trace(
            go.Scattergl(
                x=subset["log2_fold_change"],
                y=subset["neg_log10_q"],
                mode="markers",
                name=status,
                text=subset["feature"].astype(str),
                customdata=np.column_stack([subset["qvalue"]]),
                marker={
                    "color": colours[status],
                    "symbol": symbols[status],
                    "size": 9,
                    "opacity": 0.82,
                },
                hovertemplate=(
                    "feature=%{text}<br>log2 fold change=%{x:.4g}"
                    "<br>-log10(q)=%{y:.4g}<br>q=%{customdata[0]:.4g}<extra></extra>"
                ),
            )
        )
    if int(label_top) > 0:
        top = frame.nsmallest(int(label_top), "qvalue")
        figure.add_trace(
            go.Scatter(
                x=top["log2_fold_change"],
                y=top["neg_log10_q"],
                mode="text",
                text=top["feature"].astype(str),
                textposition="top center",
                showlegend=False,
                hoverinfo="skip",
            )
        )
    figure.add_hline(y=-math.log10(alpha_value), line_color="#666666", line_dash="dash")
    figure.add_vline(x=-threshold, line_color="#666666", line_dash="dash")
    figure.add_vline(x=threshold, line_color="#666666", line_dash="dash")
    figure.update_layout(
        title=f"Differential abundance ({int(significant.sum())} significant)",
        xaxis_title="log2 fold change",
        yaxis_title="-log10(FDR q-value)",
        legend_title_text="evidence",
    )
    return _finish(figure, save=save, theme=theme)


def _classifier_permutation_importance(
    tdata: Any,
    *,
    key: str = K.CLASSIFIER_PERMUTATION_IMPORTANCE,
    top_n: int = 20,
    show_values: bool = True,
    theme: str | PlotTheme | None = None,
    save: str | os.PathLike[str] | None = None,
    **_: Any,
) -> Any:
    """Render portable classifier permutation importance as an interactive bar chart."""
    go, _ = _modules()
    if isinstance(top_n, bool) or not isinstance(top_n, (int, np.integer)) or int(top_n) < 1:
        raise ValidationError("top_n must be an integer >= 1")
    if not isinstance(show_values, (bool, np.bool_)):
        raise ValidationError("show_values must be a boolean")
    if key not in tdata.uns:
        raise KeyError(f"No permutation importance table in uns[{key!r}]")
    table = tdata.uns[key]
    if not isinstance(table, pd.DataFrame):
        raise ValidationError("classifier permutation importance must be a pandas DataFrame")
    required = {"feature", "importance_mean", "importance_std", "baseline_score", "scoring"}
    missing = sorted(required - set(table.columns))
    if missing:
        raise ValidationError("Permutation importance table is missing: " + ", ".join(missing))
    means = pd.to_numeric(table["importance_mean"], errors="coerce").to_numpy(dtype=float)
    deviations = pd.to_numeric(table["importance_std"], errors="coerce").to_numpy(dtype=float)
    if not np.isfinite(means).all() or not np.isfinite(deviations).all() or np.any(deviations < 0):
        raise ValidationError("Permutation importance values must be finite with non-negative SD")
    scoring = table["scoring"].astype(str).unique().tolist()
    if len(scoring) != 1 or scoring[0] not in {"accuracy", "balanced_accuracy"}:
        raise ValidationError("Permutation importance scoring is unsupported")
    labels = table["feature"].astype(str).to_numpy()
    order = np.argsort(-means, kind="stable")[: int(top_n)]
    figure = go.Figure(
        go.Bar(
            x=means[order],
            y=labels[order],
            orientation="h",
            marker={
                "color": get_theme(theme).categorical[0],
                "line": {"color": "white", "width": 0.5},
            },
            error_x={"type": "data", "array": deviations[order], "visible": True},
            text=[f"{value:+.3g}" for value in means[order]] if show_values else None,
            textposition="outside" if show_values else None,
            customdata=deviations[order],
            hovertemplate=(
                "feature=%{y}<br>importance=%{x:.4g}<br>repeat SD=%{customdata:.4g}<extra></extra>"
            ),
            showlegend=False,
        )
    )
    baseline = float(pd.to_numeric(table["baseline_score"], errors="coerce").iloc[0])
    if not np.isfinite(baseline):
        raise ValidationError("Permutation importance baseline_score must be finite")
    figure.update_layout(
        title=f"Classifier permutation importance ({scoring[0]}) · baseline={baseline:.3f}",
        xaxis_title=f"mean decrease in {scoring[0]}",
        yaxis_title="feature",
        showlegend=False,
    )
    figure.update_xaxes(zeroline=True, zerolinecolor="#4D4D4D", zerolinewidth=1)
    figure.update_yaxes(autorange="reversed")
    return _finish(figure, save=save, theme=theme)


def _feature_scores(
    tdata: Any,
    *,
    key: str = K.FEATURE_SCORES,
    group_key: str | None = None,
    score_names: Sequence[str] | None = None,
    show_points: bool = True,
    palette: str | Sequence[str] | Mapping[object, str] | None = None,
    theme: str | PlotTheme | None = None,
    save: str | os.PathLike[str] | None = None,
) -> Any:
    go, _ = _modules()
    if key not in tdata.uns:
        raise KeyError(f"No feature-score table in uns[{key!r}]. Run ml.score_features first.")
    table = _numeric_frame(tdata.uns[key], context=f"uns[{key!r}]")
    if not table.index.is_unique or set(table.index) != set(tdata.obs_names):
        raise ValidationError(f"uns[{key!r}] sample index must match tdata.obs_names exactly")
    table = table.reindex(tdata.obs_names)
    selected = [str(name) for name in (score_names if score_names is not None else table.columns)]
    if not selected or len(selected) != len(set(selected)):
        raise ValidationError("score_names must contain unique score columns")
    missing = [name for name in selected if name not in table.columns]
    if missing:
        raise KeyError(f"Score column(s) {missing} not in uns[{key!r}]")
    if group_key is None:
        groups = pd.Series("all samples", index=table.index)
        levels = ["all samples"]
    else:
        if group_key not in tdata.obs.columns:
            raise KeyError(f"group_key {group_key!r} is not in tdata.obs")
        groups = tdata.obs.reindex(table.index)[group_key]
        valid = groups.notna()
        table = table.loc[valid]
        groups = groups.loc[valid].astype(str)
        levels = list(dict.fromkeys(groups.tolist()))
        if not levels:
            raise ValidationError(f"group_key {group_key!r} has no non-missing values")
    _, colour_map = _palette(levels, palette, theme)
    markers = ("circle", "square", "triangle-up", "diamond", "cross", "x", "triangle-down")
    figure = go.Figure()
    for group_index, level in enumerate(levels):
        subset = table.loc[groups == level]
        for score_index, score_name in enumerate(selected):
            figure.add_trace(
                go.Box(
                    x=[score_name] * len(subset),
                    y=subset[score_name].to_numpy(dtype=float),
                    name=str(level),
                    legendgroup=str(level),
                    offsetgroup=str(level),
                    showlegend=score_index == 0,
                    boxpoints="all" if show_points else False,
                    jitter=0.28,
                    pointpos=0,
                    marker={
                        "color": colour_map[str(level)],
                        "symbol": markers[group_index % len(markers)],
                        "size": 7,
                        "line": {"color": "#333333", "width": 0.5},
                    },
                    line={"color": colour_map[str(level)]},
                    customdata=np.asarray(subset.index.astype(str))[:, None],
                    hovertemplate=(
                        "sample=%{customdata[0]}<br>score=%{x}<br>value=%{y:.4g}<extra></extra>"
                    ),
                )
            )
    figure.add_hline(y=0.0, line_color="#666666", line_dash="dash")
    figure.update_layout(
        title="Feature-set scores" + (f" by {group_key}" if group_key else ""),
        xaxis_title="feature-set score",
        yaxis_title="score",
        boxmode="group",
        legend_title_text=group_key or "samples",
    )
    return _finish(figure, save=save, theme=theme)


def _pca_loadings(
    tdata: Any,
    *,
    key: str = K.PCA,
    component: int | str = 0,
    n_top: int = 20,
    label_key: str | None = None,
    theme: str | PlotTheme | None = None,
    save: str | os.PathLike[str] | None = None,
) -> Any:
    """Render ranked feature loadings as an interactive signed bar chart."""
    go, _ = _modules()
    if isinstance(n_top, bool) or not isinstance(n_top, (int, np.integer)) or int(n_top) < 1:
        raise ValidationError("n_top must be a positive integer")
    if not isinstance(key, str) or not key.strip():
        raise ValidationError("key must be a non-empty string")
    loading_key = f"{key}_loadings"
    if loading_key not in tdata.varm:
        raise KeyError(f"No feature loadings in varm[{loading_key!r}]. Run ordination.pca first.")
    stored = tdata.varm[loading_key]
    loadings = _as_frame(stored)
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
    frame = pd.DataFrame({"loading": values.loc[finite]}, index=loadings.index[finite])
    if label_key is None:
        frame["label"] = frame.index.astype(str)
    else:
        if not isinstance(label_key, str) or not label_key.strip():
            raise ValidationError("label_key must be a non-empty string or None")
        if label_key not in tdata.var.columns:
            raise KeyError(f"label_key {label_key!r} is not in tdata.var")
        labels = tdata.var.loc[frame.index, label_key]
        frame["label"] = labels.where(labels.notna(), frame.index).astype(str).to_numpy()
    frame["absolute"] = frame["loading"].abs()
    frame["feature_order"] = frame.index.astype(str)
    frame = frame.sort_values(
        ["absolute", "feature_order"], ascending=[False, True], kind="stable"
    ).head(int(n_top))
    if frame.empty:
        raise ValidationError("No finite feature loadings remain to plot")
    frame = frame.sort_values(["absolute", "feature_order"], ascending=[True, False], kind="stable")
    colours = get_theme(theme).categorical
    positive_colour = colours[0]
    negative_colour = colours[1 % len(colours)]
    figure = go.Figure(
        go.Bar(
            x=frame["loading"].to_numpy(dtype=float),
            y=frame["label"].tolist(),
            orientation="h",
            marker={
                "color": [
                    positive_colour if value >= 0 else negative_colour for value in frame["loading"]
                ],
                "line": {"color": "#333333", "width": 0.45},
            },
            customdata=np.column_stack(
                [frame.index.astype(str), frame["absolute"].to_numpy(dtype=float)]
            ),
            hovertemplate=(
                "feature=%{customdata[0]}<br>loading=%{x:.4g}"
                "<br>|loading|=%{customdata[1]:.4g}<extra></extra>"
            ),
            name=str(component_name),
        )
    )
    figure.add_vline(x=0.0, line_color="#666666", line_width=1.0)
    figure.update_layout(
        title=f"Top {len(frame)} PCA loadings — {component_name}",
        xaxis_title=f"loading ({component_name})",
        yaxis_title="feature",
        showlegend=False,
        height=max(440, 30 * len(frame) + 180),
    )
    return _finish(figure, save=save, theme=theme)


def _functional_profile(
    tdata: Any,
    *,
    top_n: int = 20,
    group_key: str | None = None,
    layer: str | None = None,
    normalize: bool = True,
    sort: str = "mean",
    show_source_counts: bool = True,
    cmap: str | None = None,
    theme: str | PlotTheme | None = None,
    save: str | os.PathLike[str] | None = None,
) -> Any:
    """Render an auditable pathway/functional profile as an interactive heatmap."""
    go, _ = _modules()
    if getattr(tdata, "assay_type", None) != "pathway" and "n_source_features" not in tdata.var:
        raise ValidationError(
            "functional_profile requires a pathway assay or var['n_source_features']; "
            "run enzyme.functional_profile first"
        )
    if isinstance(top_n, bool) or not isinstance(top_n, (int, np.integer)) or int(top_n) < 1:
        raise ValidationError("top_n must be a positive integer")
    if sort not in {"mean", "variance", "alphabetical"}:
        raise ValidationError("sort must be 'mean', 'variance' or 'alphabetical'")
    matrix = _as_frame(tdata.get_matrix(layer))
    try:
        matrix = matrix.apply(pd.to_numeric, errors="raise").astype(float)
    except (TypeError, ValueError) as exc:
        raise ValidationError("functional_profile needs a numeric abundance matrix") from exc
    values = matrix.to_numpy(dtype=float)
    if values.size == 0 or not np.isfinite(values).all() or (values < 0).any():
        raise ValidationError("functional_profile needs finite non-negative abundances")
    if normalize:
        totals = matrix.sum(axis=1)
        matrix = matrix.div(totals.replace(0.0, np.nan), axis=0).fillna(0.0)
    if sort == "mean":
        ranking = matrix.mean(axis=0).sort_values(ascending=False, kind="stable")
        selected = ranking.head(int(top_n)).index.tolist()
    elif sort == "variance":
        ranking = matrix.var(axis=0).sort_values(ascending=False, kind="stable")
        selected = ranking.head(int(top_n)).index.tolist()
    else:
        selected = sorted(matrix.columns.tolist(), key=str)[: int(top_n)]
    if not selected:
        raise ValidationError("No pathways available for the functional profile plot")
    matrix = matrix.loc[:, selected]
    y_label = "sample"
    if group_key is not None:
        if group_key not in tdata.obs.columns:
            raise KeyError(f"group_key {group_key!r} is not in tdata.obs")
        groups = tdata.obs.reindex(matrix.index)[group_key]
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
    labels = [str(feature) for feature in selected]
    if show_source_counts and "n_source_features" in tdata.var.columns:
        source_counts = pd.to_numeric(
            tdata.var.reindex(selected)["n_source_features"], errors="coerce"
        )
        labels = [
            f"{label} (n={int(count)})" if np.isfinite(count) else label
            for label, count in zip(labels, source_counts, strict=True)
        ]
    figure = go.Figure(
        data=go.Heatmap(
            z=matrix.to_numpy(dtype=float),
            x=labels,
            y=matrix.index.astype(str),
            colorscale=cmap or get_theme(theme).sequential,
            colorbar={"title": "relative abundance" if normalize else "abundance"},
            customdata=np.broadcast_to(
                np.asarray(matrix.columns.astype(str))[None, :], matrix.shape
            ),
            hovertemplate=(
                "group/sample=%{y}<br>pathway=%{customdata}<br>value=%{z:.4g}<extra></extra>"
            ),
        )
    )
    figure.update_layout(
        title="Functional pathway profile" + (f" by {group_key}" if group_key else ""),
        xaxis_title="pathway / functional category",
        yaxis_title=y_label,
        height=max(480, 28 * len(matrix) + 220),
    )
    return _finish(figure, save=save, theme=theme)


def _enrichment_dotplot(
    table: Any,
    *,
    term: str = "term",
    effect: str = "effect",
    pvalue: str = "pvalue",
    size: str | None = None,
    top_n: int = 20,
    cmap: str | None = None,
    theme: str | PlotTheme | None = None,
    save: str | os.PathLike[str] | None = None,
) -> Any:
    """Render a long-form functional enrichment table as an interactive dot plot."""
    go, _ = _modules()
    if not isinstance(table, pd.DataFrame):
        raise ValidationError(f"enrichment table is {type(table).__name__}, expected a DataFrame")
    if isinstance(top_n, bool) or not isinstance(top_n, (int, np.integer)) or int(top_n) < 1:
        raise ValidationError("top_n must be a positive integer")
    required = {term, effect, pvalue}
    missing = sorted(required - set(table.columns))
    if missing:
        raise ValidationError(f"enrichment table is missing columns {missing}")
    columns = [term, effect, pvalue]
    if size is not None and size in table.columns:
        columns.append(size)
    frame = table.loc[:, columns].copy()
    frame[effect] = pd.to_numeric(frame[effect], errors="coerce")
    frame[pvalue] = pd.to_numeric(frame[pvalue], errors="coerce")
    frame = frame.dropna(subset=[term, effect, pvalue])
    frame = frame.loc[np.isfinite(frame[[effect, pvalue]].to_numpy()).all(axis=1)]
    frame = frame.loc[frame[pvalue] > 0].sort_values(pvalue, kind="stable").head(int(top_n))
    if frame.empty:
        raise ValidationError("enrichment table has no finite positive p-values")
    frame = frame.iloc[::-1].copy()
    significance = -np.log10(frame[pvalue].clip(lower=1e-300))
    if size is not None and size in frame.columns:
        values = pd.to_numeric(frame[size], errors="coerce").fillna(1.0).clip(lower=0)
        marker_sizes = 16.0 + 6.0 * np.sqrt(values.to_numpy(dtype=float))
    else:
        marker_sizes = 16.0 + 7.0 * significance.to_numpy(dtype=float)
    customdata = np.column_stack(
        [frame[pvalue].to_numpy(dtype=float), significance.to_numpy(dtype=float)]
    )
    figure = go.Figure(
        data=go.Scatter(
            x=frame[effect].to_numpy(dtype=float),
            y=frame[term].astype(str).to_numpy(),
            mode="markers",
            marker={
                "size": marker_sizes,
                "color": significance.to_numpy(dtype=float),
                "colorscale": cmap or get_theme(theme).sequential,
                "showscale": True,
                "colorbar": {"title": "-log10(p-value)"},
                "line": {"color": "white", "width": 0.8},
                "opacity": 0.9,
            },
            customdata=customdata,
            hovertemplate=(
                "term=%{y}<br>effect=%{x:.4g}<br>p=%{customdata[0]:.4g}"
                "<br>-log10(p)=%{customdata[1]:.4g}<extra></extra>"
            ),
            showlegend=False,
        )
    )
    figure.add_vline(x=0.0, line_color="#666666", line_dash="dot", line_width=1)
    figure.update_layout(
        title="Functional enrichment",
        xaxis_title=effect,
        yaxis_title=term,
        height=max(420, 34 * len(frame) + 180),
    )
    return _finish(figure, save=save, theme=theme)


def _qc_summary(
    tdata: Any,
    *,
    layer: str | None = None,
    group_key: str | None = None,
    theme: str | PlotTheme | None = None,
    save: str | os.PathLike[str] | None = None,
) -> Any:
    """Render library size versus detected features with redundant group encodings."""
    _, px = _modules()
    matrix = _as_frame(tdata.get_matrix(layer))
    try:
        matrix = matrix.apply(pd.to_numeric, errors="raise").astype(float)
    except (TypeError, ValueError) as exc:
        raise ValidationError("qc_summary needs a numeric abundance matrix") from exc
    values = matrix.to_numpy(dtype=float)
    if values.size == 0 or not np.isfinite(values).all() or (values < 0).any():
        raise ValidationError("qc_summary needs finite non-negative abundances")
    summary = pd.DataFrame(
        {
            "sample": matrix.index.astype(str),
            "library_size": matrix.sum(axis=1).to_numpy(dtype=float),
            "detected_features": matrix.gt(0).sum(axis=1).to_numpy(dtype=int),
        },
        index=matrix.index,
    )
    if group_key is not None:
        if group_key not in tdata.obs.columns:
            raise KeyError(f"group_key {group_key!r} is not in tdata.obs")
        groups = tdata.obs.reindex(matrix.index)[group_key]
        valid = groups.notna()
        if not valid.any():
            raise ValidationError(f"group_key {group_key!r} has no non-missing values")
        summary = summary.loc[valid].copy()
        summary[group_key] = groups.loc[valid].astype(str).to_numpy()
    kwargs: dict[str, Any] = {
        "data_frame": summary,
        "x": "library_size",
        "y": "detected_features",
        "hover_name": "sample",
        "title": "Sample QC",
        "labels": {"library_size": "library size", "detected_features": "detected features"},
    }
    if group_key is not None:
        levels = list(dict.fromkeys(summary[group_key].tolist()))
        colours, colour_map = _palette(levels, None, theme)
        kwargs.update(
            color=group_key,
            symbol=group_key,
            category_orders={group_key: levels},
            color_discrete_sequence=colours,
            color_discrete_map=colour_map,
        )
    figure = px.scatter(**kwargs)
    figure.update_traces(
        marker={"size": 11, "line": {"color": "white", "width": 0.8}, "opacity": 0.88},
        hovertemplate=(
            "sample=%{hovertext}<br>library size=%{x:.4g}<br>detected features=%{y}<extra></extra>"
        ),
    )
    figure.update_layout(
        title="Sample QC" + (f" by {group_key}" if group_key else ""),
        xaxis_title="library size",
        yaxis_title="detected features",
    )
    return _finish(figure, save=save, theme=theme)


def _rarefaction(
    tdata: Any,
    *,
    key: str = K.RAREFACTION,
    metric: str | None = None,
    group_key: str | None = None,
    summary: Literal["sample", "group"] = "sample",
    error: Literal["none", "sd", "confidence"] = "none",
    palette: str | Sequence[str] | Mapping[object, str] | None = None,
    theme: str | PlotTheme | None = None,
    save: str | os.PathLike[str] | None = None,
) -> Any:
    """Render sample or group alpha-rarefaction curves with Plotly."""
    go, _ = _modules()
    from .downstream import _rarefaction_plot_data

    table, metric_name, confidence_level = _rarefaction_plot_data(
        tdata,
        key=key,
        metric=metric,
        group_key=group_key,
        summary=summary,
        error=error,
    )
    levels = list(dict.fromkeys(table["group"].astype(str).tolist()))
    _, colour_map = _palette(levels, palette, theme)
    dashes = ("solid", "dash", "dashdot", "dot")
    symbols = ("circle", "square", "triangle-up", "diamond")
    first_series = {
        level: table.loc[table["group"].astype(str) == level, "series"].iloc[0] for level in levels
    }
    figure = go.Figure()
    for series, subset in table.groupby("series", sort=False):
        group = str(subset["group"].iloc[0])
        index = levels.index(group)
        x = subset["depth"].to_numpy(dtype=float)
        y = subset["value"].to_numpy(dtype=float)
        if error != "none":
            lower = subset["lower"].to_numpy(dtype=float)
            upper = subset["upper"].to_numpy(dtype=float)
            figure.add_trace(
                go.Scatter(
                    x=np.concatenate([x, x[::-1]]),
                    y=np.concatenate([upper, lower[::-1]]),
                    mode="lines",
                    line={"width": 0, "color": colour_map[group]},
                    fill="toself",
                    fillcolor=colour_map[group],
                    opacity=0.14,
                    hoverinfo="skip",
                    legendgroup=group,
                    showlegend=False,
                    name=f"{series} {error}",
                )
            )
        show_legend = summary == "group" or series == first_series[group]
        display_name = group if group_key is not None else str(series)
        custom = np.column_stack(
            [
                np.repeat(str(series), len(subset)),
                subset["n_samples"].to_numpy(dtype=int).astype(str),
            ]
        )
        figure.add_trace(
            go.Scatter(
                x=x,
                y=y,
                mode="lines+markers" if summary == "group" else "lines",
                line={
                    "color": colour_map[group],
                    "width": 2.4 if summary == "group" else 1.5,
                    "dash": dashes[index % len(dashes)],
                },
                marker={
                    "color": colour_map[group],
                    "size": 7,
                    "symbol": symbols[index % len(symbols)],
                },
                opacity=0.95 if summary == "group" else 0.76,
                name=display_name,
                legendgroup=group,
                showlegend=show_legend,
                customdata=custom,
                hovertemplate=(
                    "series=%{customdata[0]}<br>depth=%{x:g}<br>"
                    f"{metric_name}=%{{y:.5g}}<br>n samples=%{{customdata[1]}}"
                    "<extra></extra>"
                ),
            )
        )
    title = "Alpha rarefaction"
    if summary == "group":
        title += " · group mean"
    if error == "confidence":
        title += f" · {confidence_level:.0%} interval"
    elif error == "sd":
        title += " · ±1 SD"
    figure.update_layout(
        title=title,
        xaxis_title="sequencing depth",
        yaxis_title=metric_name,
        legend_title_text=group_key or "sample",
        hovermode="closest",
    )
    return _finish(figure, save=save, theme=theme)


def _beta_rarefaction(
    tdata: Any,
    *,
    key: str = K.BETA_RAREFACTION,
    components: tuple[int, int] = (0, 1),
    color: str | None = None,
    error: Literal["none", "sd", "confidence"] = "confidence",
    max_clusters: int | None = 20,
    label_samples: bool = True,
    palette: str | Sequence[str] | Mapping[object, str] | None = None,
    theme: str | PlotTheme | None = None,
    save: str | os.PathLike[str] | None = None,
) -> Any:
    """Render beta-rarefaction stability evidence as three linked panels."""
    go, _ = _modules()
    subplots = require("plotly.subplots", purpose="to render interactive beta-rarefaction panels")
    from .downstream import _beta_rarefaction_plot_data

    plotted = _beta_rarefaction_plot_data(
        tdata,
        key=key,
        components=components,
        color=color,
        error=error,
        max_clusters=max_clusters,
    )
    samples = plotted["samples"]
    manifest = plotted["manifest"]
    figure = subplots.make_subplots(
        rows=1,
        cols=3,
        column_widths=(0.37, 0.31, 0.32),
        horizontal_spacing=0.09,
        subplot_titles=(
            f"Jackknifed PCoA · {error} uncertainty",
            f"Trial distance correlation · {manifest['correlation_method']}",
            f"{str(manifest['clustering_method']).upper()} base-tree support",
        ),
    )
    if color is None:
        group_series = pd.Series("samples", index=samples.index)
    else:
        group_series = samples[color].astype(str)
    levels = list(dict.fromkeys(group_series.tolist()))
    _, colour_map = _palette(levels, palette, theme)
    symbols = ("circle", "square", "triangle-up", "diamond", "cross", "x")
    for index, level in enumerate(levels):
        subset = samples.loc[group_series == level]
        custom = np.column_stack(
            [
                subset["sample"].astype(str).to_numpy(),
                subset["x_minus"].to_numpy(dtype=float),
                subset["x_plus"].to_numpy(dtype=float),
                subset["y_minus"].to_numpy(dtype=float),
                subset["y_plus"].to_numpy(dtype=float),
            ]
        )
        figure.add_trace(
            go.Scatter(
                x=subset["x"],
                y=subset["y"],
                mode="markers+text" if label_samples else "markers",
                text=subset["sample"] if label_samples else None,
                textposition="top right",
                marker={
                    "color": colour_map[level],
                    "symbol": symbols[index % len(symbols)],
                    "size": 10,
                    "line": {"color": "white", "width": 0.8},
                    "opacity": 0.88,
                },
                error_x={
                    "type": "data",
                    "symmetric": False,
                    "array": subset["x_plus"],
                    "arrayminus": subset["x_minus"],
                    "visible": error != "none",
                    "color": colour_map[level],
                    "thickness": 1,
                },
                error_y={
                    "type": "data",
                    "symmetric": False,
                    "array": subset["y_plus"],
                    "arrayminus": subset["y_minus"],
                    "visible": error != "none",
                    "color": colour_map[level],
                    "thickness": 1,
                },
                name=level,
                legendgroup=level,
                showlegend=color is not None,
                customdata=custom,
                hovertemplate=(
                    "sample=%{customdata[0]}<br>x=%{x:.5g}<br>y=%{y:.5g}"
                    "<br>x uncertainty=-%{customdata[1]:.3g}/+%{customdata[2]:.3g}"
                    "<br>y uncertainty=-%{customdata[3]:.3g}/+%{customdata[4]:.3g}"
                    "<extra></extra>"
                ),
            ),
            row=1,
            col=1,
        )
    component_names = plotted["components"]
    variance = plotted["variance"]
    figure.update_xaxes(
        title_text=f"{component_names[0]} (mean {float(variance.iloc[0]):.1%})",
        zeroline=True,
        zerolinecolor="#999999",
        row=1,
        col=1,
    )
    figure.update_yaxes(
        title_text=f"{component_names[1]} (mean {float(variance.iloc[1]):.1%})",
        zeroline=True,
        zerolinecolor="#999999",
        row=1,
        col=1,
    )

    correlations = plotted["correlations"]
    trial_labels = correlations.index.astype(str).tolist()
    figure.add_trace(
        go.Heatmap(
            z=correlations.to_numpy(dtype=float),
            x=trial_labels,
            y=trial_labels,
            zmin=-1.0,
            zmax=1.0,
            colorscale=((0.0, "#3B4CC0"), (0.5, "#F7F7F7"), (1.0, "#B40426")),
            colorbar={"title": "correlation", "len": 0.72, "x": 0.67},
            hovertemplate="trial x=%{x}<br>trial y=%{y}<br>correlation=%{z:.4g}<extra></extra>",
            name="trial correlation",
            showscale=True,
        ),
        row=1,
        col=2,
    )
    figure.update_xaxes(tickangle=-90, title_text="trial", row=1, col=2)
    figure.update_yaxes(title_text="trial", autorange="reversed", row=1, col=2)

    support = plotted["support"]
    if support.empty:
        figure.add_annotation(
            text="No internal split",
            x=0.5,
            y=0.5,
            xref="x3 domain",
            yref="y3 domain",
            showarrow=False,
        )
    else:
        support_values = support["support"].to_numpy(dtype=float)
        figure.add_trace(
            go.Bar(
                x=support_values,
                y=support["label"].astype(str),
                orientation="h",
                marker={
                    "color": support_values,
                    "colorscale": "Viridis",
                    "cmin": 0.0,
                    "cmax": 1.0,
                    "showscale": False,
                    "line": {"color": "white", "width": 0.6},
                },
                text=[f"{value:.0%}" for value in support_values],
                textposition="outside",
                customdata=np.column_stack(
                    [support["members"].astype(str), support["member_count"].astype(int)]
                ),
                hovertemplate=(
                    "members=%{customdata[0]}<br>member count=%{customdata[1]}"
                    "<br>support=%{x:.2%}<extra></extra>"
                ),
                showlegend=False,
                name="cluster support",
            ),
            row=1,
            col=3,
        )
    figure.update_xaxes(
        title_text="support across non-reference trials", range=(0.0, 1.08), row=1, col=3
    )
    figure.update_yaxes(autorange="reversed", row=1, col=3)
    figure.update_layout(
        title=(
            f"Beta rarefaction · {manifest['metric']} · depth "
            f"{manifest['sampling_depth']} · {manifest['iterations']} trials"
        ),
        height=560,
        legend_title_text=color,
    )
    return _finish(figure, save=save, theme=theme)


_RENDERERS: dict[str, Callable[..., Any]] = {
    "alpha_diversity": _alpha_diversity,
    "alpha_group_significance": _alpha_group_significance,
    "beta_group_significance": _beta_group_significance,
    "core_metrics": _core_metrics,
    "core_metrics_phylogenetic": _core_metrics_phylogenetic,
    "ordination": _ordination,
    "ordination_biplot": _ordination_biplot,
    "pca_loadings": _pca_loadings,
    "composition": _composition,
    "sample_proportion": _sample_proportion,
    "taxa_barplot": _taxa_barplot,
    "feature_scores": _feature_scores,
    "classifier_permutation_importance": _classifier_permutation_importance,
    "functional_profile": _functional_profile,
    "enrichment_dotplot": _enrichment_dotplot,
    "qc_summary": _qc_summary,
    "volcano": _volcano,
    "abundance_bar": _abundance_bar,
    "distance_heatmap": _distance_heatmap,
    "rarefaction": _rarefaction,
    "beta_rarefaction": _beta_rarefaction,
}


def render(tdata: ThetaDataLike, kind: str, /, **params: Any) -> Any:
    """Render a supported PlotSpec kind with Plotly.

    Parameters mirror the corresponding matplotlib functions. ``ax`` and
    ``dpi`` are ignored deliberately so a saved backend-neutral PlotSpec can
    be replayed interactively; scientific selections such as result keys,
    metrics, thresholds and grouping columns are preserved.
    """
    kind_name = str(kind).strip()
    if kind_name not in _RENDERERS:
        raise ValidationError(
            f"Plotly backend does not yet support {kind_name!r}; "
            f"choose from {list(SUPPORTED_KINDS)}"
        )
    target = tdata if kind_name == "enrichment_dotplot" else coerce_tdata(tdata)
    clean_params = dict(params)
    clean_params.pop("ax", None)
    clean_params.pop("axes", None)
    clean_params.pop("dpi", None)
    return _RENDERERS[kind_name](target, **clean_params)
