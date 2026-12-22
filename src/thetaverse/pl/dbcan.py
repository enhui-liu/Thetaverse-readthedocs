"""dbCAN downstream plotting and multivariate analysis helpers.

These helpers operate on dbCAN hit tables (``sample``/``family`` rows) such as
those parsed by :func:`thetaverse.enzyme.read_dbcan`, keeping plotting and optional
statistical summaries separate from parsing concerns.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

PLOT_SUFFIXES = {
    "stacked": "stacked.svg",
    "pcoa": "pcoa.svg",
    "pcoa_coords": "pcoa_coords.tsv",
    "nmds": "nmds.svg",
    "nmds_coords": "nmds_coords.tsv",
    "diff": "diff.tsv",
    "bubble": "bubble.svg",
    "bubble_table": "bubble_table.tsv",
}

CAZY_CLASS_ORDER = ["GH", "GT", "PL", "CE", "AA", "CBM"]


def _warn(message: str) -> None:
    import sys

    print(f"[dbcan] warning: {message}", file=sys.stderr)


def _bh_adjust(pvals: pd.Series | list[float]) -> pd.Series:
    try:
        import numpy as np
    except Exception as exc:
        raise RuntimeError("Benjamini-Hochberg adjustment requires numpy") from exc

    p = np.asarray(list(pvals), dtype=float)
    n = len(p)
    if n == 0:
        return pd.Series(dtype=float)
    order = np.argsort(p)
    ranks = np.empty(n, dtype=int)
    ranks[order] = np.arange(1, n + 1)
    q = p * n / ranks
    q = np.minimum.accumulate(q[::-1])[::-1]
    q[q > 1] = 1.0
    return pd.Series(q)


def differential_abundance(
    counts_df: pd.DataFrame, group_series: pd.Series, method: str = "mannwhitney"
) -> pd.DataFrame:
    try:
        import numpy as np
        from scipy import stats
    except Exception as exc:
        raise RuntimeError("Differential abundance analysis requires scipy and numpy") from exc

    if counts_df is None or counts_df.empty:
        return pd.DataFrame(columns=["family", "stat", "p", "q"]).set_index("family")

    aligned_groups = group_series.reindex(counts_df.index.astype(str)).dropna()
    if aligned_groups.empty:
        raise ValueError("No overlapping samples between family count matrix and group assignments")

    counts = counts_df.loc[aligned_groups.index].copy()
    results = []
    for family in counts.columns:
        grouped_values: dict[str, list[float]] = {}
        for sample, group in aligned_groups.items():
            grouped_values.setdefault(str(group), []).append(float(counts.at[sample, family]))

        if len(grouped_values) < 2:
            stat = np.nan
            pvalue = np.nan
        else:
            try:
                if method == "mannwhitney" and len(grouped_values) == 2:
                    left, right = list(grouped_values.values())
                    stat, pvalue = stats.mannwhitneyu(left, right, alternative="two-sided")
                else:
                    stat, pvalue = stats.kruskal(*list(grouped_values.values()))
            except Exception:
                stat = np.nan
                pvalue = np.nan
        results.append((family, stat, pvalue))

    diff_df = pd.DataFrame(results, columns=["family", "stat", "p"]).set_index("family")
    diff_df["q"] = _bh_adjust(diff_df["p"].fillna(1.0).tolist()).values
    return diff_df


def run_ordinations(
    counts_df: pd.DataFrame,
    out_dir: str | Path,
    prefix: str = "dbcan",
    distance: str = "braycurtis",
    groups: pd.Series | None = None,
    random_state: int = 42,
) -> dict[str, Path]:
    try:
        import matplotlib.pyplot as plt
        import seaborn as sns
        from scipy.spatial.distance import pdist, squareform
        from sklearn.manifold import MDS
    except Exception as exc:
        raise RuntimeError(
            "Ordination plotting requires scipy, scikit-learn, matplotlib, and seaborn"
        ) from exc

    if counts_df is None or counts_df.empty or counts_df.shape[0] < 2:
        return {}

    output_dir = Path(out_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    data = counts_df.copy().astype(float)
    row_sums = data.sum(axis=1).replace(0, 1)
    data = data.div(row_sums, axis=0)
    dist_vec = pdist(data.values, metric=distance)
    dist_mat = squareform(dist_vec)

    outputs: dict[str, Path] = {}
    aligned_groups = None if groups is None else groups.reindex(data.index.astype(str))

    from ..core.thetadata import ThetaData
    from ..ordination._ordination import pcoa

    carrier = ThetaData(data)
    carrier.obsp["dbcan_distance"] = pd.DataFrame(dist_mat, index=data.index, columns=data.index)
    axes = min(2, len(data) - 1)
    coordinates = pcoa(
        carrier,
        distance_key="dbcan_distance",
        n_components=axes,
        allow_degenerate=True,
        inplace=False,
    )
    pcoa_df = coordinates.rename(columns={"PCo1": "PCoA1", "PCo2": "PCoA2"})
    if "PCoA2" not in pcoa_df:
        pcoa_df["PCoA2"] = 0.0
    outputs["pcoa_coords"] = output_dir / f"{prefix}_{PLOT_SUFFIXES['pcoa_coords']}"
    pcoa_df.to_csv(outputs["pcoa_coords"], sep="\t")
    outputs["pcoa"] = output_dir / f"{prefix}_{PLOT_SUFFIXES['pcoa']}"
    fig, ax = plt.subplots(figsize=(6, 5))
    plot_pcoa = pcoa_df.reset_index().rename(columns={pcoa_df.index.name or "index": "sample"})
    if aligned_groups is not None:
        plot_pcoa["group"] = aligned_groups.reindex(pcoa_df.index).values
        sns.scatterplot(data=plot_pcoa, x="PCoA1", y="PCoA2", hue="group", s=80, ax=ax)
    else:
        sns.scatterplot(data=plot_pcoa, x="PCoA1", y="PCoA2", s=80, ax=ax)
    ax.set_title(f"PCoA ({distance})")
    fig.tight_layout()
    fig.savefig(outputs["pcoa"], bbox_inches="tight")
    plt.close(fig)

    nmds = MDS(
        n_components=2,
        dissimilarity="precomputed",
        metric=False,
        random_state=random_state,
        max_iter=300,
        n_init=4,
    )
    nmds_coords = nmds.fit_transform(dist_mat)
    nmds_df = pd.DataFrame(nmds_coords, index=data.index, columns=["NMDS1", "NMDS2"])
    outputs["nmds_coords"] = output_dir / f"{prefix}_{PLOT_SUFFIXES['nmds_coords']}"
    nmds_df.to_csv(outputs["nmds_coords"], sep="\t")
    outputs["nmds"] = output_dir / f"{prefix}_{PLOT_SUFFIXES['nmds']}"
    fig, ax = plt.subplots(figsize=(6, 5))
    plot_nmds = nmds_df.reset_index().rename(columns={nmds_df.index.name or "index": "sample"})
    if aligned_groups is not None:
        plot_nmds["group"] = aligned_groups.reindex(nmds_df.index).values
        sns.scatterplot(data=plot_nmds, x="NMDS1", y="NMDS2", hue="group", s=80, ax=ax)
    else:
        sns.scatterplot(data=plot_nmds, x="NMDS1", y="NMDS2", s=80, ax=ax)
    ax.set_title(f"NMDS ({distance})")
    fig.tight_layout()
    fig.savefig(outputs["nmds"], bbox_inches="tight")
    plt.close(fig)

    return outputs


def plot_cazy_bubble(
    counts_df: pd.DataFrame,
    out_dir: str | Path,
    prefix: str = "dbcan",
    top_n: int = 20,
    normalize: str = "fraction",
) -> dict[str, Path]:
    try:
        import matplotlib.pyplot as plt
        import seaborn as sns
    except Exception as exc:
        raise RuntimeError("Bubble plotting requires matplotlib and seaborn") from exc

    if counts_df is None or counts_df.empty:
        return {}

    output_dir = Path(out_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    plot_df = counts_df.copy().astype(float)
    if normalize == "fraction":
        plot_df = plot_df.div(plot_df.sum(axis=1).replace(0, 1), axis=0)

    totals = plot_df.sum(axis=0).sort_values(ascending=False)
    keep = totals.iloc[: max(top_n, 1)].index.tolist()
    plot_df = plot_df.loc[:, keep]

    melted = plot_df.reset_index().melt(
        id_vars=plot_df.index.name or "sample", var_name="family", value_name="abundance"
    )
    if melted.columns[0] != "sample":
        melted = melted.rename(columns={melted.columns[0]: "sample"})

    max_abundance = float(melted["abundance"].max()) if not melted.empty else 1.0
    if max_abundance <= 0:
        max_abundance = 1.0
    melted["size"] = melted["abundance"] / max_abundance * 300.0

    outputs = {
        "bubble": output_dir / f"{prefix}_{PLOT_SUFFIXES['bubble']}",
        "bubble_table": output_dir / f"{prefix}_{PLOT_SUFFIXES['bubble_table']}",
    }
    fig_width = max(6.0, len(plot_df.index) * 0.4)
    fig_height = max(6.0, len(keep) * 0.25)
    fig, ax = plt.subplots(figsize=(fig_width, fig_height))
    sns.scatterplot(
        data=melted,
        x="sample",
        y="family",
        size="size",
        sizes=(10, 800),
        hue="family",
        legend=False,
        alpha=0.7,
        ax=ax,
    )
    ax.set_xlabel("sample")
    ax.set_ylabel("CAZy family")
    ax.set_title("CAZy family bubble plot")
    ax.tick_params(axis="x", rotation=90)
    fig.tight_layout()
    fig.savefig(outputs["bubble"], bbox_inches="tight")
    plt.close(fig)
    plot_df.to_csv(outputs["bubble_table"], sep="\t")
    return outputs


def count_matrix(
    hits: pd.DataFrame, group_col: str = "sample", feature_col: str = "family"
) -> pd.DataFrame:
    if hits is None or hits.empty:
        return pd.DataFrame()
    if group_col not in hits.columns:
        raise ValueError(f"Group column not found: {group_col}")
    if feature_col not in hits.columns:
        raise ValueError(f"Feature column not found: {feature_col}")

    work = hits[[group_col, feature_col]].dropna().copy()
    work[group_col] = work[group_col].astype(str)
    work[feature_col] = work[feature_col].astype(str)
    matrix = work.groupby([group_col, feature_col]).size().unstack(fill_value=0)
    matrix.index.name = group_col
    matrix.columns.name = feature_col

    if feature_col == "class":
        ordered = [feature for feature in CAZY_CLASS_ORDER if feature in matrix.columns]
        ordered += [feature for feature in matrix.columns if feature not in ordered]
        matrix = matrix.loc[:, ordered]
    else:
        matrix = matrix.loc[:, matrix.sum(axis=0).sort_values(ascending=False).index]
    return matrix.astype(int)


def write_plot_files(
    hits: pd.DataFrame,
    out_dir: str | Path,
    prefix: str = "dbcan",
    group_col: str = "sample",
    top_n: int = 20,
    normalize: str = "fraction",
    group_series: pd.Series | None = None,
    distance: str = "braycurtis",
    diff_method: str = "mannwhitney",
    bubble: bool = False,
    bubble_top_n: int = 20,
) -> dict[str, Path]:
    from . import common

    output_dir = Path(out_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    family_counts = count_matrix(hits, group_col=group_col, feature_col="family")
    outputs: dict[str, Path] = {}

    if not family_counts.empty:
        outputs["stacked"] = output_dir / f"{prefix}_{PLOT_SUFFIXES['stacked']}"
        common.plot_stacked(
            family_counts,
            out_file=str(outputs["stacked"]),
            normalize=normalize,
            top_n=max(top_n, 1),
        )
        try:
            outputs.update(
                run_ordinations(
                    family_counts,
                    out_dir=output_dir,
                    prefix=prefix,
                    distance=distance,
                    groups=group_series,
                )
            )
        except Exception as exc:
            _warn(f"skipping ordination analysis: {exc}")
        if group_series is not None:
            try:
                diff_df = differential_abundance(family_counts, group_series, method=diff_method)
                outputs["diff"] = output_dir / f"{prefix}_{PLOT_SUFFIXES['diff']}"
                diff_df.to_csv(outputs["diff"], sep="\t")
            except Exception as exc:
                _warn(f"skipping differential abundance analysis: {exc}")
        if bubble:
            try:
                outputs.update(
                    plot_cazy_bubble(
                        family_counts,
                        out_dir=output_dir,
                        prefix=prefix,
                        top_n=bubble_top_n,
                        normalize=normalize,
                    )
                )
            except Exception as exc:
                _warn(f"skipping bubble plot: {exc}")

    return outputs


__all__ = [
    "PLOT_SUFFIXES",
    "CAZY_CLASS_ORDER",
    "count_matrix",
    "differential_abundance",
    "run_ordinations",
    "plot_cazy_bubble",
    "write_plot_files",
]
