"""VFDB-specific adapters built on top of the generic viz plotting helpers."""

from __future__ import annotations

import collections
import re
from pathlib import Path

import numpy as np
import pandas as pd

from . import common

try:
    import seaborn as sns
except Exception:
    sns = None


def parse_vfdb_header(header: str) -> tuple[str, str, str]:
    header_text = header.lstrip("> ").strip()
    seq_match = re.match(r"(\S+)", header_text)
    seqid = seq_match.group(1) if seq_match else header_text

    gene = ""
    gene_match = re.search(r"\(([^)]+)\)\s+([^\[]+)", header_text)
    if gene_match:
        gene = gene_match.group(1).strip()
    else:
        parts = header_text.split()
        gene = parts[1] if len(parts) > 1 else ""

    category = "Unknown"
    brackets = re.findall(r"\[(.*?)\]", header_text)
    if brackets:
        first = brackets[0]
        right = first.split(" - ", 1)[1] if " - " in first else first
        category = re.sub(r"\s*\(.*\)", "", right).strip()

    return seqid, gene, category


def load_vfdb_counts(path: str | Path) -> pd.DataFrame:
    counts = pd.read_csv(path, sep="\t", index_col=0)
    counts.index.name = counts.index.name or "sample"
    return counts.apply(pd.to_numeric, errors="coerce").fillna(0)


def parse_vfdb_fasta_lengths(vfdb_fasta: str | Path) -> dict[str, tuple[int, str]]:
    result: dict[str, tuple[int, str]] = {}
    fasta_path = Path(vfdb_fasta)
    if not fasta_path.exists():
        return result

    current_id = None
    current_header = None
    current_len = 0
    with fasta_path.open() as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith(">"):
                if current_id is not None:
                    result[current_id] = (current_len, current_header or current_id)
                current_header = line
                seqid, _gene, _category = parse_vfdb_header(line)
                current_id = seqid.split("|")[0]
                current_len = 0
            else:
                current_len += len(line.strip())
        if current_id is not None:
            result[current_id] = (current_len, current_header or current_id)
    return result


def collect_sseq_counts(raw_outdir: str | Path) -> dict[str, int]:
    counts: collections.Counter[str] = collections.Counter()
    raw_dir = Path(raw_outdir)
    if not raw_dir.exists():
        return {}
    for path in raw_dir.glob("*.vfdb.m8"):
        try:
            with path.open() as handle:
                for line in handle:
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) < 2:
                        continue
                    subject_id = parts[1]
                    normalized = subject_id.split("|")[0].lstrip(">")
                    counts[normalized] += 1
        except Exception:
            continue
    return dict(counts)


def plot_vfdb_structures(
    vfdb_fasta: str | Path,
    raw_outdir: str | Path,
    out_file: str | Path,
    top_n: int = 10,
    figsize: tuple[int, int] = (10, 6),
    cmap: str = "plasma",
) -> Path | None:
    try:
        import matplotlib.pyplot as plt
    except Exception:
        return None

    lengths = parse_vfdb_fasta_lengths(vfdb_fasta)
    counts = collect_sseq_counts(raw_outdir)
    if not counts:
        return None

    rows: list[tuple[str, int, int, str]] = []
    for subject_id, count in counts.items():
        if subject_id in lengths:
            length, header = lengths[subject_id]
        else:
            length, header = 0, subject_id
        rows.append((subject_id, length, count, header))
    if not rows:
        return None

    rows.sort(key=lambda item: item[2], reverse=True)
    top = rows[:top_n]
    lengths_list = [row[1] for row in top]
    counts_list = [row[2] for row in top]
    max_len = max(lengths_list) if lengths_list else 1
    normalized_lengths = [float(length) / max_len if max_len else 0.0 for length in lengths_list]
    cmap_obj = plt.get_cmap(cmap)
    max_count = max(counts_list) if counts_list else 1
    colors = [
        cmap_obj(0.2 + 0.8 * (count / max_count if max_count else 0)) for count in counts_list
    ]

    fig, ax = plt.subplots(figsize=figsize)
    y_positions = list(range(len(top)))
    for idx, (subject_id, length, count, _header) in enumerate(top):
        width = normalized_lengths[idx]
        ax.barh(y_positions[idx], width, height=0.6, color=colors[idx], align="center")
        ax.text(
            width + 0.02,
            y_positions[idx],
            f"{subject_id} ({length} aa)  hits={count}",
            va="center",
            fontsize=8,
        )

    ax.set_yticks(y_positions)
    ax.set_yticklabels([row[0] for row in top])
    ax.set_xlabel("Relative sequence length")
    ax.set_ylabel("Sequence ID")
    ax.set_title(f"Top {len(top)} VF sequences by hit count")
    ax.invert_yaxis()
    plt.tight_layout()

    output_path = Path(out_file)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, format="svg", dpi=150, bbox_inches="tight")
    plt.close(fig)
    return output_path


def _fallback_stacked(counts: pd.DataFrame, out_file: str | Path) -> Path | None:
    try:
        import matplotlib.pyplot as plt
    except Exception:
        return None

    numeric = counts.apply(pd.to_numeric, errors="coerce").fillna(0).sort_index()
    if numeric.empty:
        return None

    fig, ax = plt.subplots(figsize=(10, 6))
    numeric.plot(kind="bar", stacked=True, ax=ax)
    ax.set_ylabel("VF counts")
    ax.set_xlabel(numeric.index.name or "Sample")
    ax.legend(title="Category", bbox_to_anchor=(1.02, 1), loc="upper left")
    plt.tight_layout()

    output_path = Path(out_file)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, format="svg", dpi=150, bbox_inches="tight")
    plt.close(fig)
    return output_path


def _fallback_heatmap(
    counts: pd.DataFrame, out_file: str | Path, normalize: bool = True, cmap: str = "YlGnBu"
) -> Path | None:
    try:
        import matplotlib.pyplot as plt
    except Exception:
        return None

    data = counts.apply(pd.to_numeric, errors="coerce").fillna(0)
    if data.empty:
        return None
    if normalize:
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
    ax.set_title(
        "VF category heatmap (percent per-sample)" if normalize else "VF category heatmap (counts)"
    )
    plt.tight_layout()

    output_path = Path(out_file)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, format="svg", dpi=150, bbox_inches="tight")
    plt.close(fig)
    return output_path


def plot_vfdb_summary(
    counts: pd.DataFrame,
    out_dir: str | Path,
    prefix: str = "vfdb",
    top_n: int = 15,
    normalize: str = "fraction",
    heatmap_cmap: str = "YlGnBu",
    raw_outdir: str | Path | None = None,
    vfdb_fasta: str | Path | None = None,
    top_structures: int = 10,
) -> dict[str, Path]:
    output_dir = Path(out_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    outputs: dict[str, Path] = {}

    numeric = counts.apply(pd.to_numeric, errors="coerce").fillna(0)
    if not numeric.empty:
        outputs["stacked"] = output_dir / f"{prefix}_stacked.svg"
        try:
            common.plot_stacked(
                numeric, out_file=str(outputs["stacked"]), normalize=normalize, top_n=max(top_n, 1)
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
            fallback = _fallback_heatmap(
                numeric, outputs["heatmap"], normalize=True, cmap=heatmap_cmap
            )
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
            fallback = _fallback_heatmap(
                numeric, outputs["clustermap"], normalize=True, cmap=heatmap_cmap
            )
            if fallback is None:
                outputs.pop("clustermap", None)

    if raw_outdir is not None and vfdb_fasta is not None:
        structures = plot_vfdb_structures(
            vfdb_fasta, raw_outdir, output_dir / f"{prefix}_vf_structures.svg", top_n=top_structures
        )
        if structures is not None:
            outputs["structures"] = structures

    return outputs


__all__ = [
    "collect_sseq_counts",
    "load_vfdb_counts",
    "parse_vfdb_fasta_lengths",
    "parse_vfdb_header",
    "plot_vfdb_structures",
    "plot_vfdb_summary",
]
