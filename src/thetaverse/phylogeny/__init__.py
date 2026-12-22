"""Phylogenetics & evolution — task home for tree-centred workflows.

Everything a tree-centred workflow needs in one place: Newick readers and
writers (including iTOL colour-strip annotation for colouring tips by
group), tree loading and tip alignment against a feature table,
phylogenetic diversity metrics (Faith's PD, UniFrac, and the phylogenetic
core-metrics bundle), and GTDB subtree plots.

This package is the physical home of the tree I/O helpers
(:mod:`thetaverse.phylogeny._tree`) and the phylogeny-aware diversity tools
(:mod:`thetaverse.phylogeny._phylo`); they may draw on the generic grammar
layers (``thetaverse.pp`` rarefaction, ``thetaverse.diversity`` and
ordination) underneath. Only the plotting view stays curated: the GTDB
subtree plot is re-exported lazily from ``thetaverse.pl`` so the namespace
reads top-to-bottom without importing matplotlib eagerly.
"""

from __future__ import annotations

import importlib
from typing import Any

from ..core._bridge import accepts_anndata
from ._phylo import align_tree_tips, load_tree
from ._phylo import core_metrics_phylogenetic as _core_metrics_phylogenetic
from ._phylo import faith_pd as _faith_pd
from ._phylo import unifrac as _unifrac
from ._tree import read_newick, write_itol_annotation, write_newick

core_metrics_phylogenetic = accepts_anndata(_core_metrics_phylogenetic)
faith_pd = accepts_anndata(_faith_pd)
unifrac = accepts_anndata(_unifrac)

_RE_EXPORTS: dict[str, str] = {
    # thetaverse.pl — GTDB subtree plots
    "gtdb_subtree": "pl",
}

__all__ = [
    "align_tree_tips",
    "core_metrics_phylogenetic",
    "faith_pd",
    "gtdb_subtree",
    "load_tree",
    "read_newick",
    "unifrac",
    "write_itol_annotation",
    "write_newick",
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
