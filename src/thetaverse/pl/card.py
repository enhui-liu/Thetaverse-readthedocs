"""CARD-specific adapters built on top of generic viz plotting helpers."""

from __future__ import annotations

from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

from . import common

try:
    import seaborn as sns
except Exception:
    sns = None


FALLBACK_NPG = [
    "#E64B35",
    "#4DBBD5",
    "#00A087",
    "#3C5488",
    "#F39B7F",
    "#8491B4",
    "#91D1C2",
    "#DC0000",
    "#7E6148",
    "#B09C85",
]


def _warn(message: str) -> None:
    import sys

    print(f"[card] warning: {message}", file=sys.stderr)


def load_card_counts(path: str | Path) -> pd.DataFrame:
    counts = pd.read_csv(path, sep="\t", index_col=0)
    counts.index.name = counts.index.name or "sample"
    return counts.apply(pd.to_numeric, errors="coerce").fillna(0)


def get_npg_palette(n: int) -> list[str]:
    import subprocess

    try:
        r_expr = (
            "options(width=200);"
            "suppressMessages(library(ggsci));"
            f"cols <- ggsci::pal_npg('npg')({max(n, 1)});"
            "cat(paste(cols, collapse='\\n'))"
        )
        result = subprocess.run(
            ["Rscript", "-e", r_expr], capture_output=True, text=True, check=True
        )
        colors = [line.strip() for line in result.stdout.splitlines() if line.strip()]
        if len(colors) >= n:
            return colors[:n]
        if colors:
            return [colors[idx % len(colors)] for idx in range(n)]
    except Exception:
        pass
    return [FALLBACK_NPG[idx % len(FALLBACK_NPG)] for idx in range(n)]


def _fallback_stacked(counts: pd.DataFrame, out_file: str | Path, ylabel: str) -> Path | None:
    try:
        import matplotlib.pyplot as plt
    except Exception:
        return None

    numeric = counts.apply(pd.to_numeric, errors="coerce").fillna(0).sort_index()
    if numeric.empty:
        return None

    fig, ax = plt.subplots(figsize=(10, 6))
    numeric.plot(kind="bar", stacked=True, width=0.8, ax=ax)
    ax.set_ylabel(ylabel)
    ax.set_xlabel(numeric.index.name or "Sample")
    ax.legend(title="Category", bbox_to_anchor=(1.02, 1), loc="upper left")
    plt.tight_layout()

    output_path = Path(out_file)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, format="svg", dpi=150, bbox_inches="tight")
    plt.close(fig)
    return output_path


def _fallback_heatmap(
    counts: pd.DataFrame, out_file: str | Path, cmap: str = "YlOrRd"
) -> Path | None:
    try:
        import matplotlib.pyplot as plt
    except Exception:
        return None

    data = counts.apply(pd.to_numeric, errors="coerce").fillna(0)
    if data.empty:
        return None
    row_sums = data.sum(axis=1).replace(0, np.nan)
    data = data.div(row_sums, axis=0).fillna(0) * 100

    fig, ax = plt.subplots(figsize=(10, 8))
    if sns is not None:
        sns.heatmap(data, cmap=cmap, robust=True, ax=ax)
    else:
        image = ax.imshow(data.values, aspect="auto", cmap=cmap)
        ax.set_xticks(range(len(data.columns)))
        ax.set_xticklabels(data.columns, rotation=90)
        ax.set_yticks(range(len(data.index)))
        ax.set_yticklabels(data.index)
        fig.colorbar(image, ax=ax)
    ax.set_xlabel("Category")
    ax.set_ylabel(data.index.name or "Sample")
    ax.set_title("CARD class heatmap (percent per-sample)")
    plt.tight_layout()

    output_path = Path(out_file)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, format="svg", dpi=150, bbox_inches="tight")
    plt.close(fig)
    return output_path


def plot_mechanism_bubble(mech_counts: dict[str, Counter], out_svg: Path) -> Path | None:
    if not mech_counts:
        _warn("No mechanism data to plot")
        return None
    try:
        import matplotlib.pyplot as plt
        from matplotlib.colors import ListedColormap, Normalize
    except Exception as exc:
        _warn(f"matplotlib unavailable for mechanism bubble plot: {exc}")
        return None

    all_mechanisms: set[str] = set()
    for counts in mech_counts.values():
        all_mechanisms.update(counts.keys())
    if not all_mechanisms:
        _warn("No mechanisms found in CARD data")
        return None

    bins = list(mech_counts.keys())
    mechanisms = sorted(
        all_mechanisms,
        key=lambda name: -sum(mech_counts[bin_name].get(name, 0) for bin_name in bins),
    )
    matrix = pd.DataFrame(0, index=mechanisms, columns=bins)
    for bin_name in bins:
        for mechanism, value in mech_counts[bin_name].items():
            matrix.at[mechanism, bin_name] = value

    fig_width = max(8, min(24, int(len(bins) * 0.6)))
    fig_height = max(6, int(len(mechanisms) * 0.25) + 4)
    fig, ax = plt.subplots(figsize=(fig_width, fig_height))
    xs: list[int] = []
    ys: list[int] = []
    values: list[int] = []
    for x_idx, bin_name in enumerate(bins):
        for y_idx, mechanism in enumerate(mechanisms):
            value = int(matrix.at[mechanism, bin_name])
            if value <= 0:
                continue
            xs.append(x_idx)
            ys.append(y_idx)
            values.append(value)

    if not values:
        plt.close(fig)
        _warn("Mechanism bubble plot skipped because all counts are zero")
        return None

    max_value = max(values) if values else 1
    sizes = [max(20, int(300 * (value / max_value))) for value in values]
    cmap = ListedColormap(get_npg_palette(min(10, len(values))))
    norm = Normalize(vmin=min(values), vmax=max(values))
    scatter = ax.scatter(xs, ys, s=sizes, c=values, cmap=cmap, norm=norm, alpha=0.8, edgecolors="k")
    ax.set_xticks(list(range(len(bins))))
    ax.set_xticklabels(bins, rotation=45, ha="right")
    ax.set_yticks(list(range(len(mechanisms))))
    ax.set_yticklabels(mechanisms)
    ax.set_xlabel("Bin")
    ax.set_ylabel("Resistance mechanism")
    plt.colorbar(scatter, ax=ax, label="Counts")
    out_svg.parent.mkdir(parents=True, exist_ok=True)
    plt.tight_layout()
    plt.savefig(out_svg, format="svg", bbox_inches="tight")
    plt.close(fig)
    return out_svg


def plot_gene_stacked_and_richness(
    gene_counts: dict[str, Counter], out_prefix: Path, top_n: int = 20
) -> dict[str, Path]:
    outputs: dict[str, Path] = {}
    if not gene_counts:
        _warn("No gene data to plot")
        return outputs
    try:
        import matplotlib.pyplot as plt
    except Exception as exc:
        _warn(f"matplotlib unavailable for gene plots: {exc}")
        return outputs

    all_genes: set[str] = set()
    for counts in gene_counts.values():
        all_genes.update(counts.keys())
    if not all_genes:
        _warn("No genes found in CARD data")
        return outputs

    totals: Counter = Counter()
    for counts in gene_counts.values():
        totals.update(counts)
    most_common = [gene for gene, _ in totals.most_common(top_n)]
    bins = list(gene_counts.keys())
    columns = [*most_common, "Other"]
    matrix = pd.DataFrame(0, index=bins, columns=columns)
    for bin_name in bins:
        for gene, value in gene_counts[bin_name].items():
            if gene in most_common:
                matrix.at[bin_name, gene] = value
            else:
                matrix.at[bin_name, "Other"] += value

    fig_width = max(10, min(24, int(len(bins) * 0.6)))
    fig_abundance, ax_abundance = plt.subplots(figsize=(fig_width, 6))
    matrix.plot(
        kind="bar",
        stacked=True,
        ax=ax_abundance,
        width=0.8,
        color=get_npg_palette(len(matrix.columns)),
    )
    ax_abundance.set_ylabel("Gene hit counts")
    ax_abundance.set_xticklabels(bins, rotation=45, ha="right")
    ax_abundance.legend(loc="upper left", bbox_to_anchor=(1.02, 1), fontsize="small", frameon=False)
    plt.subplots_adjust(right=0.72)
    abundance_out = out_prefix.with_name(out_prefix.name + "_abundance.svg")
    abundance_out.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(abundance_out, format="svg", bbox_inches="tight")
    plt.close(fig_abundance)
    outputs["gene_abundance"] = abundance_out

    richness = {
        bin_name: len([gene for gene, value in gene_counts[bin_name].items() if value > 0])
        for bin_name in bins
    }
    fig_richness, ax_richness = plt.subplots(figsize=(fig_width, 4))
    ax_richness.bar(range(len(bins)), [richness[bin_name] for bin_name in bins], color="grey")
    ax_richness.set_xticks(range(len(bins)))
    ax_richness.set_xticklabels(bins, rotation=45, ha="right")
    ax_richness.set_ylabel("Unique genes")
    plt.tight_layout()
    richness_out = out_prefix.with_name(out_prefix.name + "_richness.svg")
    plt.savefig(richness_out, format="svg", bbox_inches="tight")
    plt.close(fig_richness)
    outputs["gene_richness"] = richness_out

    return outputs


def plot_sankey(matrix: pd.DataFrame, out_path: Path) -> Path | None:
    if matrix.empty:
        _warn("No data for Sankey diagram")
        return None
    try:
        import plotly.graph_objects as go
    except Exception as exc:
        _warn(f"plotly unavailable for Sankey diagram: {exc}")
        return None

    bins = list(matrix.index.astype(str))
    classes = list(matrix.columns.astype(str))
    labels = bins + classes
    source: list[int] = []
    target: list[int] = []
    value: list[int] = []
    for bin_idx, bin_name in enumerate(bins):
        for class_idx, class_name in enumerate(classes):
            count = int(matrix.at[bin_name, class_name])
            if count <= 0:
                continue
            source.append(bin_idx)
            target.append(len(bins) + class_idx)
            value.append(count)
    if not value:
        _warn("No Sankey links to draw because all counts are zero")
        return None

    figure = go.Figure(
        go.Sankey(
            node={"label": labels, "pad": 15, "thickness": 15},
            link={"source": source, "target": target, "value": value},
        )
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    if out_path.suffix.lower() in {".html", ".htm"}:
        figure.write_html(str(out_path))
        return out_path
    if out_path.suffix.lower() == ".png":
        try:
            figure.write_image(str(out_path))
            return out_path
        except Exception as exc:
            _warn(f"Failed to write Sankey PNG: {exc}")
            html_path = out_path.with_suffix(".html")
            figure.write_html(str(html_path))
            return html_path
    html_path = out_path.with_suffix(".html")
    figure.write_html(str(html_path))
    return html_path


def plot_card_summary(
    counts: pd.DataFrame,
    out_dir: str | Path,
    prefix: str = "card",
    top_n: int = 15,
    normalize: str = "fraction",
    heatmap_cmap: str = "YlOrRd",
    ylabel: str = "Resistance hit counts",
) -> dict[str, Path]:
    output_dir = Path(out_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    outputs: dict[str, Path] = {}

    numeric = counts.apply(pd.to_numeric, errors="coerce").fillna(0)
    if numeric.empty:
        return outputs

    outputs["stacked"] = output_dir / f"{prefix}_stacked.svg"
    try:
        common.plot_stacked(
            numeric, out_file=str(outputs["stacked"]), normalize=normalize, top_n=max(top_n, 1)
        )
    except Exception:
        fallback = _fallback_stacked(numeric, outputs["stacked"], ylabel=ylabel)
        if fallback is None:
            outputs.pop("stacked", None)

    outputs["heatmap"] = output_dir / f"{prefix}_heatmap_normalized.svg"
    try:
        common.plot_heatmap(
            numeric,
            out_file=str(outputs["heatmap"]),
            figsize=(10, 10),
            cmap=heatmap_cmap,
            log_transform=False,
            presence_absence=False,
            zero_color="#f8f8f8",
            z_score=None,
        )
    except Exception:
        fallback = _fallback_heatmap(numeric, outputs["heatmap"], cmap=heatmap_cmap)
        if fallback is None:
            outputs.pop("heatmap", None)

    outputs["clustermap"] = output_dir / f"{prefix}_clustermap_normalized.svg"
    try:
        common.plot_clustermap(
            numeric,
            out_file=str(outputs["clustermap"]),
            figsize=(10, 10),
            cmap=heatmap_cmap,
            log_transform=False,
            presence_absence=False,
            zero_color="#f8f8f8",
            z_score=None,
        )
    except Exception:
        fallback = _fallback_heatmap(numeric, outputs["clustermap"], cmap=heatmap_cmap)
        if fallback is None:
            outputs.pop("clustermap", None)

    return outputs


__all__ = [
    "load_card_counts",
    "get_npg_palette",
    "plot_mechanism_bubble",
    "plot_gene_stacked_and_richness",
    "plot_sankey",
    "plot_card_summary",
]
