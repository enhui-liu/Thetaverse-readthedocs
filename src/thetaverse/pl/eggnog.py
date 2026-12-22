"""eggNOG / emapper-specific adapters built on top of generic viz plotting helpers."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from . import common

try:
    import seaborn as sns
except Exception:
    sns = None


def load_eggnog_counts(path: str | Path) -> pd.DataFrame:
    counts = pd.read_csv(path, sep="\t", index_col=0)
    counts.index.name = counts.index.name or "sample"
    return counts.apply(pd.to_numeric, errors="coerce").fillna(0)


def _fallback_stacked(counts: pd.DataFrame, out_file: str | Path) -> Path | None:
    try:
        import matplotlib.pyplot as plt
    except Exception:
        return None

    numeric = counts.apply(pd.to_numeric, errors="coerce").fillna(0).sort_index()
    if numeric.empty:
        return None

    fig, ax = plt.subplots(figsize=(10, 6))
    numeric.plot(kind="bar", stacked=True, width=0.8, ax=ax)
    ax.set_ylabel("COG counts")
    ax.set_xlabel(numeric.index.name or "Sample")
    ax.legend(title="COG", bbox_to_anchor=(1.02, 1), loc="upper left")
    plt.tight_layout()

    output_path = Path(out_file)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, format="svg", dpi=150, bbox_inches="tight")
    plt.close(fig)
    return output_path


def _fallback_heatmap(
    counts: pd.DataFrame, out_file: str | Path, cmap: str = "PuBuGn"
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
    ax.set_xlabel("COG")
    ax.set_ylabel(data.index.name or "Sample")
    ax.set_title("eggNOG COG heatmap (percent per-sample)")
    plt.tight_layout()

    output_path = Path(out_file)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, format="svg", dpi=150, bbox_inches="tight")
    plt.close(fig)
    return output_path


def plot_eggnog_summary(
    counts: pd.DataFrame,
    out_dir: str | Path,
    prefix: str = "eggnog",
    top_n: int = 15,
    normalize: str = "fraction",
    heatmap_cmap: str = "PuBuGn",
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
            numeric,
            out_file=str(outputs["stacked"]),
            normalize=normalize,
            top_n=max(top_n, 1),
            others_label="Other",
        )
    except Exception:
        fallback = _fallback_stacked(numeric, outputs["stacked"])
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


__all__ = ["load_eggnog_counts", "plot_eggnog_summary"]
