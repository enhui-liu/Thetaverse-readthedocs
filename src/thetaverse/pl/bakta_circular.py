"""Create functional profile plots from Bakta annotation outputs.

The original implementation rendered term-level circular plots. This file now
standardizes Bakta feature annotations into broad biological categories and
renders clustered heatmaps that are easier to compare across bins.
"""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

CATEGORY_ORDER = [
    "Hypothetical / Unknown",
    "Translation / RNA machinery",
    "Transcription / RNA processing",
    "DNA replication / repair",
    "Cell division / chromosome partitioning",
    "Cell envelope / membrane biogenesis",
    "Transport systems",
    "Secretion / protein export",
    "Signal transduction / regulation",
    "Energy metabolism",
    "Carbohydrate metabolism",
    "Amino acid metabolism",
    "Lipid metabolism",
    "Nucleotide metabolism",
    "Cofactor / vitamin metabolism",
    "Stress response / detoxification",
    "Motility / chemotaxis",
    "Mobile elements / defense",
    "Secondary metabolism",
    "General metabolism / enzymes",
]

CATEGORY_RULES: list[tuple[str, tuple[str, ...]]] = [
    (
        "Transport systems",
        (
            "transporter",
            "permease",
            "symporter",
            "antiporter",
            "efflux",
            "porin",
            "channel protein",
            "mfs transporter",
            "abc transporter",
            "pts system",
        ),
    ),
    (
        "Cell envelope / membrane biogenesis",
        (
            "peptidoglycan",
            "cell wall",
            "lipopolysaccharide",
            "capsule",
            "outer membrane",
            "inner membrane",
            "membrane biogenesis",
            "surface layer",
            "pilus assembly",
            "flagellar basal body",
        ),
    ),
    (
        "Energy metabolism",
        (
            "atp synthase",
            "oxidase",
            "reductase",
            "dehydrogenase",
            "hydrogenase",
            "cytochrome",
            "respiratory",
            "electron transfer",
            "photosystem",
            "nitrate reductase",
            "nitrite reductase",
            "sulfite reductase",
            "methan",
            "ferredoxin",
        ),
    ),
    (
        "Carbohydrate metabolism",
        (
            "glycosidase",
            "glycol",
            "sugar",
            "carbohydrate",
            "amylase",
            "cellulase",
            "pectate",
            "phosphofructokinase",
            "aldolase",
            "glucos",
            "galact",
            "mannose",
        ),
    ),
    (
        "Amino acid metabolism",
        (
            "amino acid",
            "aminotransferase",
            "synthetase",
            "glutamate",
            "glutamine",
            "aspartate",
            "serine",
            "glycine",
            "arginine",
            "lysine",
            "methionine",
            "tryptophan",
            "branched-chain amino acid",
        ),
    ),
    (
        "Lipid metabolism",
        (
            "lipase",
            "lipid",
            "fatty acid",
            "acyl-",
            "acyl carrier",
            "phospholipid",
            "glycerol",
            "beta-oxidation",
            "sterol",
        ),
    ),
    (
        "Nucleotide metabolism",
        (
            "nucleotide",
            "purine",
            "pyrimidine",
            "adenylate",
            "guanylate",
            "thymidylate",
            "kinase",
            "nucleoside",
            "ribonucleotide",
            "deoxyribonucleotide",
        ),
    ),
    (
        "Cofactor / vitamin metabolism",
        (
            "cofactor",
            "vitamin",
            "biotin",
            "folate",
            "thiamine",
            "riboflavin",
            "cobalamin",
            "pyridoxal",
            "heme biosynthesis",
            "molybdopterin",
            "flavin",
        ),
    ),
    (
        "Translation / RNA machinery",
        (
            "ribosomal protein",
            "translation initiation",
            "translation elongation",
            "translation release",
            "aminoacyl-tRNA synthetase",
            "rrna methyltransferase",
            "trna",
            "rrna",
            "tmrna",
            "ribosome maturation",
        ),
    ),
    (
        "Transcription / RNA processing",
        (
            "rna polymerase",
            "sigma factor",
            "transcriptional regulator",
            "dna-binding response regulator",
            "transcription antitermination",
            "rna helicase",
            "rna ligase",
            "rna processing",
            "rnase",
        ),
    ),
    (
        "DNA replication / repair",
        (
            "dna polymerase",
            "dna repair",
            "reca",
            "helicase",
            "topoisomerase",
            "primase",
            "ligase",
            "endonuclease",
            "exonuclease",
            "mismatch repair",
            "recombination",
            "integrase",
        ),
    ),
    (
        "Cell division / chromosome partitioning",
        (
            "fts",
            "cell division",
            "septation",
            "chromosome partition",
            "parb",
            "condensin",
            "segregation",
            "z ring",
        ),
    ),
    (
        "Secretion / protein export",
        (
            "secretion system",
            "secretin",
            "sec translocase",
            "tat pathway",
            "protein export",
            "type i secretion",
            "type ii secretion",
            "type iii secretion",
            "type iv secretion",
            "type vi secretion",
        ),
    ),
    (
        "Signal transduction / regulation",
        (
            "sensor kinase",
            "histidine kinase",
            "response regulator",
            "two-component",
            "cyclic-di-gmp",
            "second messenger",
            "phosphatase",
            "transcriptional repressor",
            "transcriptional activator",
            "regulatory protein",
        ),
    ),
    (
        "Stress response / detoxification",
        (
            "stress",
            "heat shock",
            "cold shock",
            "chaperone",
            "superoxide dismutase",
            "catalase",
            "peroxidase",
            "detoxification",
            "multidrug resistance",
            "universal stress protein",
        ),
    ),
    (
        "Motility / chemotaxis",
        (
            "flagell",
            "chemotaxis",
            "methyl-accepting chemotaxis",
            "pilin",
            "twitching motility",
            "motility",
        ),
    ),
    (
        "Mobile elements / defense",
        (
            "transposase",
            "integron",
            "prophage",
            "phage",
            "crispr",
            "restriction-modification",
            "restriction endonuclease",
            "toxin-antitoxin",
            "abortive infection",
            "defense system",
        ),
    ),
    (
        "Secondary metabolism",
        (
            "polyketide",
            "nonribosomal peptide",
            "terpene",
            "bacteriocin",
            "secondary metabolite",
            "lantipeptide",
        ),
    ),
    (
        "General metabolism / enzymes",
        (
            "hydrolase",
            "isomerase",
            "transferase",
            "lyase",
            "oxidoreductase",
            "peptidase",
            "protease",
            "esterase",
            "aldolase",
            "phosphorylase",
        ),
    ),
]

MUTED_CLUSTER_COLORS = [
    "#5B8E7D",
    "#A65E58",
    "#6C8DAF",
    "#C4A35A",
    "#8C6D9C",
    "#8E8E8E",
]


def _find_annotation_col(df: pd.DataFrame) -> str | None:
    for cand in ["annotation", "product", "description", "function", "gene", "best_hit"]:
        for c in df.columns:
            if cand in str(c).lower():
                return c
    return None


def _find_column(df: pd.DataFrame, candidates: Sequence[str]) -> str | None:
    for candidate in candidates:
        for column in df.columns:
            if candidate.lower() in str(column).lower():
                return column
    return None


def _normalize_text(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, float) and np.isnan(value):
        return ""
    return str(value).strip().lower()


def map_to_standard_category(
    annotation: Any,
    feature_type: Any = None,
    hypothetical: Any = None,
    db_xrefs: Any = None,
    pfams: Any = None,
) -> str:
    feature_type_text = _normalize_text(feature_type)
    annotation_text = _normalize_text(annotation)

    if feature_type_text == "gap":
        return "Mobile elements / defense"

    if feature_type_text in {"trna", "rrna", "tmrna", "ncrna", "ncrna-region"}:
        return "Translation / RNA machinery"

    if hypothetical is True or "hypothetical protein" in annotation_text or not annotation_text:
        return "Hypothetical / Unknown"

    extra_tokens: list[str] = []
    if isinstance(db_xrefs, list):
        extra_tokens.extend(str(item) for item in db_xrefs)
    if isinstance(pfams, list):
        for item in pfams:
            if isinstance(item, dict):
                extra_tokens.extend(str(v) for v in item.values())
            else:
                extra_tokens.append(str(item))
    text = " ".join([annotation_text, " ".join(extra_tokens)]).lower()

    for category, keywords in CATEGORY_RULES:
        if any(keyword in text for keyword in keywords):
            return category

    if feature_type_text in {"cds", "sorf"}:
        return "General metabolism / enzymes"
    return "Hypothetical / Unknown"


def build_bakta_functional_profile(
    df: pd.DataFrame,
    group_col: str = "bin",
    annotation_col: str | None = None,
    top_n: int | None = None,
) -> pd.DataFrame:
    if df is None or df.empty:
        raise ValueError("Bakta DataFrame is empty")

    work = df.copy()
    if group_col not in work.columns:
        work[group_col] = work.index.astype(str)
    work[group_col] = work[group_col].astype(str)

    annotation_col = annotation_col or _find_annotation_col(work)
    if annotation_col is None:
        raise ValueError("No annotation-like column found in Bakta data")

    type_col = _find_column(work, ["type"])
    hypothetical_col = _find_column(work, ["hypothetical"])
    db_xref_col = _find_column(work, ["db_xrefs"])
    pfams_col = _find_column(work, ["pfams"])

    categories = []
    for _, row in work.iterrows():
        categories.append(
            map_to_standard_category(
                annotation=row.get(annotation_col),
                feature_type=row.get(type_col) if type_col else None,
                hypothetical=row.get(hypothetical_col) if hypothetical_col else None,
                db_xrefs=row.get(db_xref_col) if db_xref_col else None,
                pfams=row.get(pfams_col) if pfams_col else None,
            )
        )

    work["_category"] = categories
    counts = work.groupby([group_col, "_category"]).size().unstack(fill_value=0)

    ordered_columns = [category for category in CATEGORY_ORDER if category in counts.columns]
    extra_columns = [column for column in counts.columns if column not in ordered_columns]
    counts = counts.reindex(columns=ordered_columns + extra_columns, fill_value=0)

    if top_n is not None and counts.shape[1] > top_n:
        top_columns = counts.sum(axis=0).sort_values(ascending=False).head(top_n).index.tolist()
        counts = counts.loc[:, top_columns]

    return counts.sort_index()


def functional_profile_percentages(counts: pd.DataFrame) -> pd.DataFrame:
    if counts is None or counts.empty:
        raise ValueError("Functional profile counts are empty")
    totals = counts.sum(axis=1).replace(0, 1)
    return counts.div(totals, axis=0) * 100.0


def estimate_bakta_genome_metrics(df: pd.DataFrame, group_col: str = "bin") -> pd.DataFrame:
    if df is None or df.empty:
        return pd.DataFrame(columns=[group_col, "estimated_genome_size_bp", "gc_content"])

    work = df.copy()
    if group_col not in work.columns:
        work[group_col] = work.index.astype(str)
    work[group_col] = work[group_col].astype(str)

    stop_col = _find_column(work, ["stop", "end"])
    sequence_col = _find_column(work, ["sequence", "contig"])
    nt_col = _find_column(work, ["nt"])

    metrics = pd.DataFrame(
        index=pd.Index(sorted(work[group_col].dropna().unique()), name=group_col)
    )

    if stop_col is not None:
        if sequence_col is not None:
            genome_span = (
                work.assign(_sequence_key=work[sequence_col].fillna("unknown").astype(str))
                .groupby([group_col, "_sequence_key"])[stop_col]
                .max()
                .groupby(level=0)
                .sum()
            )
        else:
            genome_span = work.groupby(group_col)[stop_col].max()
        metrics["estimated_genome_size_bp"] = pd.to_numeric(genome_span, errors="coerce")
    else:
        metrics["estimated_genome_size_bp"] = np.nan

    def _gc_stats(series: pd.Series) -> float:
        gc_bases = 0
        total_bases = 0
        for value in series.dropna():
            seq = "".join(base for base in str(value).upper() if base in {"A", "C", "G", "T"})
            if not seq:
                continue
            total_bases += len(seq)
            gc_bases += seq.count("G") + seq.count("C")
        if total_bases == 0:
            return np.nan
        return gc_bases / total_bases * 100.0

    if nt_col is not None:
        metrics["gc_content"] = work.groupby(group_col)[nt_col].apply(_gc_stats)
    else:
        metrics["gc_content"] = np.nan

    return metrics.reset_index()


def _cluster_order(matrix: pd.DataFrame, axis: int) -> tuple[list[int], np.ndarray | None]:
    values = matrix.values if axis == 0 else matrix.values.T
    if values.shape[0] <= 1:
        return list(range(values.shape[0])), None

    try:
        from scipy.cluster.hierarchy import leaves_list, linkage
        from scipy.spatial.distance import pdist

        distance = pdist(values, metric="braycurtis")
        if len(distance) == 0 or not np.isfinite(distance).all() or np.allclose(distance, 0):
            return list(range(values.shape[0])), None
        linkage_matrix = linkage(distance, method="average")
        return leaves_list(linkage_matrix).tolist(), linkage_matrix
    except Exception:
        scores = values @ np.linspace(1.0, 2.0, values.shape[1])
        return np.argsort(scores).tolist(), None


def _cluster_colors(linkage_matrix: np.ndarray | None, n_items: int) -> list[str]:
    if linkage_matrix is None or n_items <= 1:
        return [MUTED_CLUSTER_COLORS[0]] * n_items

    try:
        from scipy.cluster.hierarchy import fcluster

        n_groups = min(len(MUTED_CLUSTER_COLORS), max(2, round(np.sqrt(n_items))))
        labels = fcluster(linkage_matrix, t=n_groups, criterion="maxclust")
        return [MUTED_CLUSTER_COLORS[(label - 1) % len(MUTED_CLUSTER_COLORS)] for label in labels]
    except Exception:
        return [MUTED_CLUSTER_COLORS[0]] * n_items


def _apply_axis_style(ax) -> None:
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.tick_params(length=0)
    ax.set_facecolor("#ffffff")


def plot_bakta_functional_heatmap(
    counts: pd.DataFrame,
    out_file: str | None = None,
    top_n: int = 20,
    figsize: tuple[float, float] = (13.0, 9.0),
    genome_metrics: pd.DataFrame | None = None,
):
    try:
        import matplotlib as mpl
        import matplotlib.pyplot as plt
        from matplotlib.colors import LinearSegmentedColormap, to_rgba
    except Exception as exc:
        raise RuntimeError("plot_bakta_functional_heatmap requires matplotlib") from exc

    if counts is None or counts.empty:
        raise ValueError("counts DataFrame is empty")

    mpl.rcParams["font.family"] = "sans-serif"
    mpl.rcParams["font.sans-serif"] = ["Arial", "Helvetica", "DejaVu Sans"]

    numeric_counts = counts.fillna(0).astype(float)
    if top_n and numeric_counts.shape[1] > top_n:
        top_columns = (
            numeric_counts.sum(axis=0).sort_values(ascending=False).head(top_n).index.tolist()
        )
        numeric_counts = numeric_counts.loc[:, top_columns]

    profile = functional_profile_percentages(numeric_counts)
    row_order, row_linkage = _cluster_order(profile, axis=0)
    col_order, col_linkage = _cluster_order(profile, axis=1)
    ordered = profile.iloc[row_order, col_order]

    row_colors = _cluster_colors(row_linkage, len(profile.index))
    row_colors = [row_colors[i] for i in row_order] if row_colors else []

    ordered_metrics = None
    if genome_metrics is not None and not genome_metrics.empty:
        metrics = genome_metrics.copy()
        metric_group_col = metrics.columns[0]
        metrics[metric_group_col] = metrics[metric_group_col].astype(str)
        metrics = metrics.set_index(metric_group_col)
        ordered_metrics = metrics.reindex(ordered.index)

    heatmap_cmap = LinearSegmentedColormap.from_list(
        "bakta_profile",
        ["#F5F5F0", "#D9E6DC", "#A7C4BC", "#6E9C91", "#3E6F67"],
    )

    fig = plt.figure(figsize=figsize, facecolor="#ffffff")
    grid = fig.add_gridspec(
        2,
        5,
        width_ratios=[1.2, 0.14, 4.9, 1.0, 1.0],
        height_ratios=[1.0, 4.8],
        wspace=0.05,
        hspace=0.05,
    )

    ax_col_dend = fig.add_subplot(grid[0, 2])
    ax_row_dend = fig.add_subplot(grid[1, 0])
    ax_row_colors = fig.add_subplot(grid[1, 1])
    ax_heatmap = fig.add_subplot(grid[1, 2])
    ax_size = fig.add_subplot(grid[1, 3])
    ax_gc = fig.add_subplot(grid[1, 4])

    _apply_axis_style(ax_col_dend)
    _apply_axis_style(ax_row_dend)
    _apply_axis_style(ax_row_colors)
    _apply_axis_style(ax_heatmap)
    _apply_axis_style(ax_size)
    _apply_axis_style(ax_gc)

    if col_linkage is not None:
        from scipy.cluster.hierarchy import dendrogram

        dendrogram(
            col_linkage,
            ax=ax_col_dend,
            no_labels=True,
            color_threshold=0,
            above_threshold_color="#8E8E8E",
            link_color_func=lambda _: "#8E8E8E",
        )
    ax_col_dend.set_xticks([])
    ax_col_dend.set_yticks([])

    if row_linkage is not None:
        from scipy.cluster.hierarchy import dendrogram

        dendrogram(
            row_linkage,
            ax=ax_row_dend,
            orientation="left",
            no_labels=True,
            color_threshold=0,
            above_threshold_color="#8E8E8E",
            link_color_func=lambda _: "#8E8E8E",
        )
    ax_row_dend.set_xticks([])
    ax_row_dend.set_yticks([])

    if row_colors:
        color_array = np.array([to_rgba(color) for color in row_colors]).reshape(
            len(row_colors), 1, 4
        )
        ax_row_colors.imshow(color_array, aspect="auto", interpolation="nearest")
    ax_row_colors.set_xticks([])
    ax_row_colors.set_yticks([])

    vmax = max(5.0, float(np.nanpercentile(ordered.values, 97))) if ordered.size else 5.0
    image = ax_heatmap.imshow(
        ordered.values,
        aspect="auto",
        interpolation="nearest",
        cmap=heatmap_cmap,
        vmin=0.0,
        vmax=vmax,
    )
    ax_heatmap.set_xticks(np.arange(len(ordered.columns)))
    ax_heatmap.set_xticklabels(ordered.columns, rotation=45, ha="right", fontsize=9)
    ax_heatmap.set_yticks(np.arange(len(ordered.index)))
    ax_heatmap.set_yticklabels(ordered.index, fontsize=9)
    ax_heatmap.set_xticks(np.arange(-0.5, len(ordered.columns), 1), minor=True)
    ax_heatmap.set_yticks(np.arange(-0.5, len(ordered.index), 1), minor=True)
    ax_heatmap.grid(which="minor", color="#ffffff", linewidth=1.2)
    ax_heatmap.tick_params(which="minor", bottom=False, left=False)

    for label, color in zip(ax_heatmap.get_yticklabels(), row_colors):
        label.set_color(color)
        label.set_fontweight("semibold")

    y_positions = np.arange(len(ordered.index))

    def _render_metric_axis(
        ax, values: pd.Series | None, title: str, color: str, transform=None
    ) -> None:
        if values is None or values.dropna().empty:
            ax.set_visible(False)
            return
        numeric = pd.to_numeric(values, errors="coerce")
        if transform is not None:
            numeric = transform(numeric)
        ax.barh(
            y_positions,
            numeric.fillna(0),
            color=color,
            edgecolor="#ffffff",
            linewidth=1.1,
            height=0.82,
        )
        ax.set_ylim(len(ordered.index) - 0.5, -0.5)
        ax.set_yticks([])
        ax.set_title(title, fontsize=9, pad=10)
        ax.tick_params(axis="x", labelsize=8)
        ax.grid(axis="x", color="#E6E6E6", linewidth=0.8)
        ax.set_axisbelow(True)

    size_series = None
    gc_series = None
    if ordered_metrics is not None:
        if "estimated_genome_size_bp" in ordered_metrics.columns:
            size_series = ordered_metrics["estimated_genome_size_bp"]
        elif "genome_length" in ordered_metrics.columns:
            size_series = ordered_metrics["genome_length"]
        if "gc_content" in ordered_metrics.columns:
            gc_series = ordered_metrics["gc_content"]

    _render_metric_axis(
        ax_size, size_series, "Genome size (Mb)", "#8FA7B3", lambda s: s / 1_000_000.0
    )
    _render_metric_axis(ax_gc, gc_series, "GC (%)", "#B8A06A")

    colorbar = fig.colorbar(image, ax=[ax_heatmap, ax_size, ax_gc], fraction=0.03, pad=0.02)
    colorbar.set_label("Functional category share (%)", fontsize=9)
    colorbar.ax.tick_params(labelsize=8)

    fig.suptitle("Bakta Functional Profile Heatmap", fontsize=14, fontweight="bold", y=0.97)
    fig.text(
        0.5,
        0.935,
        "Rule-based category mapping from Bakta products with hierarchical clustering across bins.",
        ha="center",
        fontsize=9,
        color="#5F6B6D",
    )
    fig.text(
        0.5,
        0.02,
        "Rows are clustered bins; columns are standardized biological functions. White cell borders add visual separation for publication-style readability.",
        ha="center",
        fontsize=8,
        color="#6D6D6D",
    )

    if out_file:
        fig.savefig(out_file, bbox_inches="tight", facecolor=fig.get_facecolor())
        plt.close(fig)
    return fig


def draw_bakta_circular(
    bakta_path: str, output_path: str, top_n: int = 12, figsize=(13, 9)
) -> None:
    p = Path(bakta_path)
    if not p.exists():
        raise FileNotFoundError(bakta_path)

    try:
        df = pd.read_csv(p, sep=None, engine="python", low_memory=False)
    except Exception:
        df = pd.read_csv(p, sep="\t", engine="python", low_memory=False)

    df.columns = [str(column).strip().lower().replace(" ", "_") for column in df.columns]
    ann_col = _find_annotation_col(df)
    if ann_col is None:
        text_cols = [column for column in df.columns if df[column].dtype == object]
        ann_col = text_cols[0] if text_cols else df.columns[0]

    group_col = _find_column(df, ["bin", "sample", "genome", "query"])
    if group_col is None:
        group_col = "bin"
        df[group_col] = p.stem

    counts = build_bakta_functional_profile(
        df, group_col=group_col, annotation_col=ann_col, top_n=top_n
    )
    genome_metrics = estimate_bakta_genome_metrics(df, group_col=group_col)
    plot_bakta_functional_heatmap(
        counts, out_file=output_path, top_n=top_n, figsize=figsize, genome_metrics=genome_metrics
    )


def plot_bakta_circular(
    counts: pd.DataFrame,
    out_file: str | None = None,
    top_n: int = 20,
    figsize=(13, 9),
    genome_metrics: pd.DataFrame | None = None,
):
    return plot_bakta_functional_heatmap(
        counts=counts,
        out_file=out_file,
        top_n=top_n,
        figsize=figsize,
        genome_metrics=genome_metrics,
    )


__all__ = [
    "CATEGORY_ORDER",
    "build_bakta_functional_profile",
    "draw_bakta_circular",
    "estimate_bakta_genome_metrics",
    "functional_profile_percentages",
    "map_to_standard_category",
    "plot_bakta_circular",
    "plot_bakta_functional_heatmap",
]
