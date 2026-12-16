"""Metagenome-assembled genomes — the task home for MAG readers and quality gates.

Everything a MAG workflow needs in one place: readers for Bakta annotations,
CheckM-style quality tables, bin assignments, ANI tables, CoverM abundances
and per-gene TPMs; quality filtering and MIMAG summaries; quantification
helpers (Salmon parsing, TPM aggregation, contig tagging, ANI hit screening);
and genome/quality plots.

The readers and tools named here live in this package's own submodules —
``._bakta`` and ``._profiling`` (CoverM) for annotation/coverage readers,
``._mags`` for post-MAG intermediate tables, ``._mag`` for quality gates and
genome helpers, ``._expression_summary`` for TPM roll-ups. Only the plotting
section remains a lazy view over :mod:`thetaverse.pl`, which stays the single
home of each plot function. The generic layers still apply around it:
``thetaverse.io`` (generic table machinery) → ``thetaverse.pp`` (filtering /
transforms) → the analysis task namespaces
(``thetaverse.diversity``, ``thetaverse.ordination``,
``thetaverse.differential``); this package holds the MAG-specific subset so a genomes
workflow reads top-to-bottom without browsing the full layers.
"""

from __future__ import annotations

import importlib
from typing import Any

from ._bakta import read_bakta
from ._expression_summary import (
    aggregate_tpm_by_key,
    parse_salmon_quant_sf,
    summarize_gene_tpm_matrix,
)
from ._fasta_bins import FastaBinExport, read_fasta_bins, read_fasta_bins_chunked, write_fasta_bins
from ._mag import (
    assign_shared_unique_genomes,
    filter_mags_by_quality,
    list_fasta,
    parse_bin_stats_ext,
    screen_ani_hits,
    summarize_mag_quality,
    summarize_mimag_quality,
    tag_contig_ids,
    write_path_list,
)
from ._mags import (
    read_ani_table,
    read_gene_tpm,
    read_mag_assignments,
    read_mag_quality,
    read_mimag_quality,
)
from ._profiling import read_coverm

_RE_EXPORTS: dict[str, str] = {
    # thetaverse.pl — genome and quality plots
    "bakta_circular": "pl",
    "mag_quality": "pl",
    "mimag_quality": "pl",
    "plot_mag_quality": "pl",
    "plot_mimag_quality": "pl",
}

__all__ = [
    "FastaBinExport",
    "aggregate_tpm_by_key",
    "assign_shared_unique_genomes",
    "bakta_circular",
    "filter_mags_by_quality",
    "list_fasta",
    "mag_quality",
    "mimag_quality",
    "parse_bin_stats_ext",
    "parse_salmon_quant_sf",
    "plot_mag_quality",
    "plot_mimag_quality",
    "read_ani_table",
    "read_bakta",
    "read_coverm",
    "read_fasta_bins",
    "read_fasta_bins_chunked",
    "read_gene_tpm",
    "read_mag_assignments",
    "read_mag_quality",
    "read_mimag_quality",
    "screen_ani_hits",
    "summarize_gene_tpm_matrix",
    "summarize_mag_quality",
    "summarize_mimag_quality",
    "tag_contig_ids",
    "write_fasta_bins",
    "write_path_list",
]


def __getattr__(name: str) -> Any:
    """Resolve curated plotting names from :mod:`thetaverse.pl` on first access (:pep:`562`)."""
    if name in _RE_EXPORTS:
        source = importlib.import_module(f"thetaverse.{_RE_EXPORTS[name]}")
        value = getattr(source, name)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted(__all__)
