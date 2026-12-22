"""Biology-specific helper logic used by viz modules (KEGG mapping, explode columns).

These helpers normalize annotation columns (e.g., KEGG lists) into
count matrices suitable for plotting.
"""

from __future__ import annotations

import re
from pathlib import Path

import pandas as pd


def _load_annotations(input_df_or_path):
    """Accept a DataFrame or path to TSV/CSV and return a DataFrame."""
    if isinstance(input_df_or_path, pd.DataFrame):
        return input_df_or_path.copy()
    p = Path(input_df_or_path)
    if not p.exists():
        raise FileNotFoundError(f"Annotations file not found: {input_df_or_path}")
    try:
        df = pd.read_csv(p, sep=None, engine="python")
    except Exception:
        df = pd.read_csv(p, sep="\t", engine="python")
    return df


def _plot_heatmap_matrix(
    mat: pd.DataFrame, out_file: str | None, figsize=(10, 8), cmap: str = "RdBu_r"
):
    try:
        import matplotlib.pyplot as plt
        import seaborn as sns
    except Exception as exc:
        raise RuntimeError("plotting requires matplotlib and seaborn") from exc

    fig, ax = plt.subplots(figsize=figsize)
    sns.heatmap(mat.fillna(0), ax=ax, cmap=cmap)
    if out_file:
        fig.savefig(out_file, bbox_inches="tight")
        plt.close(fig)
    return fig


def _plot_top_bar(series: pd.Series, out_file: str | None, figsize=(8, 5), xlabel: str = "count"):
    try:
        import matplotlib.pyplot as plt
        import seaborn as sns
    except Exception as exc:
        raise RuntimeError("plotting requires matplotlib and seaborn") from exc

    fig, ax = plt.subplots(figsize=figsize)
    sns.barplot(x=series.values, y=series.index, ax=ax)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("")
    if out_file:
        fig.savefig(out_file, bbox_inches="tight")
        plt.close(fig)
    return fig


def extract_list_column(df: pd.DataFrame, column_candidates: list[str]) -> str:
    """Find a KEGG-like column from candidates and return its canonical name."""
    cols = list(df.columns)
    for cand in column_candidates:
        for c in cols:
            if cand.lower() in str(c).lower():
                return c
    raise ValueError("No matching column found among candidates")


def summarize_kegg_column(
    df: pd.DataFrame, column_candidates: list[str], top_n: int | None = None
) -> pd.DataFrame:
    """Explode a KEGG-like column (semicolon-separated) and count per bin.

    Returns a DataFrame with bins as rows and KEGG terms as columns (counts).
    """
    col = extract_list_column(df, column_candidates)
    working = df[["bin", col]].dropna()
    # explode semi-colon separated lists
    rows = []
    missing_tokens = {"", "-", "nan", "none", "na", "n/a"}
    for _, r in working.iterrows():
        parts = [p.strip() for p in re.split(r"[;,]", str(r[col])) if p.strip()]
        for p in parts:
            if p.lower() in missing_tokens:
                continue
            rows.append((r["bin"], p))

    if not rows:
        return pd.DataFrame()

    exploded = pd.DataFrame(rows, columns=["bin", "term"])
    counts = exploded.groupby(["bin", "term"]).size().unstack(fill_value=0)
    if top_n:
        top = counts.sum(axis=0).sort_values(ascending=False).head(top_n).index
        counts = counts.loc[:, top]
    return counts


def plot_kegg_pathway_heatmap(
    annotations,
    output_file: str | None = None,
    top_n: int | None = 50,
    figsize=(10, 8),
    cmap: str = "RdBu_r",
    clustermap: bool = False,
):
    """Extract KEGG pathway column and plot heatmap (bins x pathways).

    `annotations` may be a DataFrame or a path to an emapper-like TSV.
    Returns the counts matrix (DataFrame).
    """
    df = _load_annotations(annotations)
    # try common KEGG pathway column names
    candidates = ["kegg_pathway", "kegg pathway", "pathway", "kegg_pathways"]
    col = extract_list_column(df, candidates)
    counts = summarize_kegg_column(df, [col], top_n=top_n)
    if counts.empty:
        return counts
    if clustermap:
        try:
            import seaborn as sns
        except Exception as exc:
            raise RuntimeError("clustermap requires seaborn") from exc
        cg = sns.clustermap(counts.fillna(0), figsize=figsize, cmap=cmap)
        if output_file:
            cg.fig.savefig(output_file, bbox_inches="tight")
        return counts
    else:
        _plot_heatmap_matrix(counts, output_file, figsize=figsize, cmap=cmap)
        return counts


def plot_kegg_ko_bar(
    annotations, output_file: str | None = None, top_n: int = 30, figsize=(8, 6)
) -> pd.DataFrame:
    """Plot top KEGG KO terms across all bins as a horizontal bar chart.

    Returns a Series of top terms (index=term, value=count).
    """
    df = _load_annotations(annotations)
    candidates = ["kegg_ko", "ko", "kegg ko", "kegg_orthology"]
    col = extract_list_column(df, candidates)
    counts = summarize_kegg_column(df, [col], top_n=None)
    if counts.empty:
        return pd.DataFrame()
    # sum across bins
    s = counts.sum(axis=0).sort_values(ascending=False).head(top_n)
    _plot_top_bar(s, output_file, figsize=figsize, xlabel="count")
    return s


def plot_kegg_module_heatmap(
    annotations,
    output_file: str | None = None,
    top_n: int | None = 50,
    figsize=(10, 8),
    cmap: str = "RdBu_r",
) -> pd.DataFrame:
    """Extract KEGG Module column and plot heatmap (bins x modules).

    Returns the counts matrix (DataFrame).
    """
    df = _load_annotations(annotations)
    candidates = ["kegg_module", "module", "kegg module", "kegg_module"]
    col = extract_list_column(df, candidates)
    counts = summarize_kegg_column(df, [col], top_n=top_n)
    if counts.empty:
        return counts
    _plot_heatmap_matrix(counts, output_file, figsize=figsize, cmap=cmap)
    return counts
