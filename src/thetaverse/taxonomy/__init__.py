"""Taxonomic profiling — the task home for taxonomy readers and rank machinery.

Everything a taxonomy workflow needs in one place: readers for taxonomic
profilers and classifiers (MetaPhlAn, GTDB-Tk, CAMI profiles, the NCBI
taxonomy database), rank collapsing and lineage splitting, phylogenetic tree
handling, and taxa barplots.

The profiler readers, the NCBI taxonomy database, and the rank machinery
(:data:`TAXONOMIC_RANKS`, :func:`split_taxonomy`,
:func:`collapse_abundance_by_taxonomy`) are defined in this package's own
submodules, as is generic feature collapsing (:func:`collapse_features` in
:mod:`thetaverse.taxonomy._collapse`). A few cross-layer names remain curated
lazy views: tree handling from :mod:`thetaverse.phylogeny`, and the plotting
functions from :mod:`thetaverse.pl`. The canonical path stays ``thetaverse.io`` (read tool
outputs) → ``thetaverse.pp`` (filtering / transforms) → the analysis task
namespaces (``thetaverse.diversity``, ``thetaverse.ordination``,
``thetaverse.differential``) → ``thetaverse.pl``
(plotting); this section collects the taxonomy-relevant subset so a profiling
workflow reads top-to-bottom without browsing the full layers.
"""

from __future__ import annotations

import importlib
from typing import Any

from ..core._bridge import accepts_anndata
from ._cami import read_cami_profile
from ._collapse import collapse_features as _collapse_features
from ._gtdbtk import read_gtdbtk
from ._metaphlan import read_metaphlan
from ._ncbi_taxonomy import NcbiTaxonomy, read_ncbi_taxonomy
from ._taxonomy import TAXONOMIC_RANKS, collapse_abundance_by_taxonomy, split_taxonomy

collapse_features = accepts_anndata(_collapse_features)

_RE_EXPORTS: dict[str, str] = {
    # thetaverse.phylogeny — phylogenetic tree handling
    "align_tree_tips": "phylogeny",
    "load_tree": "phylogeny",
    # thetaverse.pl — taxa barplots and GTDB subtrees
    "gtdb_subtree": "pl",
    "plot_taxa_barplot": "pl",
    "taxa_barplot": "pl",
}

__all__ = [
    "NcbiTaxonomy",
    "TAXONOMIC_RANKS",
    "align_tree_tips",
    "collapse_abundance_by_taxonomy",
    "collapse_features",
    "gtdb_subtree",
    "load_tree",
    "plot_taxa_barplot",
    "read_cami_profile",
    "read_gtdbtk",
    "read_metaphlan",
    "read_ncbi_taxonomy",
    "split_taxonomy",
    "taxa_barplot",
]


def __getattr__(name: str) -> Any:
    """Resolve curated cross-layer names from their source layer on first access (:pep:`562`)."""
    if name in _RE_EXPORTS:
        source = importlib.import_module(f"thetaverse.{_RE_EXPORTS[name]}")
        value = getattr(source, name)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted(__all__)
