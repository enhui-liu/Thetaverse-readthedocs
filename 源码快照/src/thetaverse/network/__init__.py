"""Co-occurrence & association networks — the task home for network tools, with curated views over ordination/pl.

Everything a network workflow needs in one place: correlation matrices and
co-occurrence network construction on feature tables, per-node topology
metrics (within-/among-module connectivity, Zi-Pi), neighbour graphs and
spectral embeddings, clustering, and network plots.

The network construction and topology functions live here physically
(:mod:`thetaverse.network._network`); neighbour graphs, embeddings and
clustering live in the ``thetaverse.ordination`` task package and are
re-exported
lazily, as are the network plots from ``thetaverse.pl``. The canonical path
stays ``thetaverse.io`` (read tool outputs) → ``thetaverse.pp`` (filtering /
transforms) → the analysis task namespaces
(``thetaverse.diversity``, ``thetaverse.ordination``,
``thetaverse.differential``) → ``thetaverse.pl`` (plotting); this package owns the
network-specific tools and collects the network-relevant generics so a
co-occurrence workflow reads top-to-bottom without browsing the full layers.
"""

from __future__ import annotations

import importlib
from typing import Any

from ..core._bridge import accepts_anndata
from ._network import (
    build_correlation_edges,
    calculate_zi_pi,
    spearman_correlation_matrix,
)
from ._network import (
    cooccurrence_network as _cooccurrence_network,
)
from ._network import (
    cooccurrence_network_tdata as _cooccurrence_network_tdata,
)

cooccurrence_network = accepts_anndata(_cooccurrence_network)
cooccurrence_network_tdata = accepts_anndata(_cooccurrence_network_tdata)

_RE_EXPORTS: dict[str, str] = {
    # thetaverse.ordination — neighbour graphs, embeddings, clustering
    "cluster": "ordination",
    "CLUSTER_METHODS": "ordination",
    "neighbors": "ordination",
    "spectral_embedding": "ordination",
    # thetaverse.pl — network plots
    # pl also has a cooccurrence_network submodule; the tool function wins, and
    # the plot side stays reachable via plot_cooccurrence_network.
    "plot_cooccurrence_network": "pl",
}

__all__ = [
    "CLUSTER_METHODS",
    "build_correlation_edges",
    "calculate_zi_pi",
    "cluster",
    "cooccurrence_network",
    "cooccurrence_network_tdata",
    "neighbors",
    "plot_cooccurrence_network",
    "spearman_correlation_matrix",
    "spectral_embedding",
]


def __getattr__(name: str) -> Any:
    """Resolve curated names from their source layer on first access (:pep:`562`)."""
    if name in _RE_EXPORTS:
        source = importlib.import_module(f"thetaverse.{_RE_EXPORTS[name]}")
        value = getattr(source, name)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted(__all__)
