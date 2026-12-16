"""Ordination & embeddings — the task home for ordination, embeddings and sample-graph clustering.

Everything an ordination workflow needs in one place: classical ordination
(PCA, PCoA, NMDS and PCoA biplots), nonlinear and spectral embeddings (UMAP,
spectral embedding), neighbour graphs built from explicit sample-distance
matrices, and auditable graph clustering.

The tools are defined in this package's own submodules and accept AnnData on
the single-assay entry points (via
:func:`~thetaverse.core._bridge.accepts_anndata`). The curated plotting views
come from :mod:`thetaverse.pl` and are re-exported lazily, so importing this
package stays light and matplotlib-free until a plot is requested.
"""

from __future__ import annotations

import importlib
from typing import Any

from ..core._bridge import accepts_anndata
from ._cluster import CLUSTER_METHODS
from ._cluster import cluster as _cluster
from ._embedding import spectral_embedding as _spectral_embedding
from ._neighbors import neighbors as _neighbors
from ._ordination import nmds as _nmds
from ._ordination import pca as _pca
from ._ordination import pcoa as _pcoa
from ._ordination import pcoa_biplot as _pcoa_biplot
from ._umap import umap as _umap

pcoa = accepts_anndata(_pcoa)
pcoa_biplot = accepts_anndata(_pcoa_biplot)
pca = accepts_anndata(_pca)
nmds = accepts_anndata(_nmds)
umap = accepts_anndata(_umap)
neighbors = accepts_anndata(_neighbors)
spectral_embedding = accepts_anndata(_spectral_embedding)
cluster = accepts_anndata(_cluster)

_RE_EXPORTS: dict[str, str] = {
    # thetaverse.pl — curated ordination plots
    # pl also has a "umap" plot alias; the ordination tool umap wins here, and
    # the plot side stays reachable via plot_umap.
    "ordination": "pl",
    "ordination_biplot": "pl",
    "pca_loadings": "pl",
    "pca_variance_ratio": "pl",
    "plot_ordination": "pl",
    "plot_ordination_biplot": "pl",
    "plot_pca_loadings": "pl",
    "plot_pca_variance_ratio": "pl",
    "plot_umap": "pl",
}

__all__ = [
    "CLUSTER_METHODS",
    "cluster",
    "neighbors",
    "nmds",
    "ordination",
    "ordination_biplot",
    "pca",
    "pca_loadings",
    "pca_variance_ratio",
    "pcoa",
    "pcoa_biplot",
    "plot_ordination",
    "plot_ordination_biplot",
    "plot_pca_loadings",
    "plot_pca_variance_ratio",
    "plot_umap",
    "spectral_embedding",
    "umap",
]


def __getattr__(name: str) -> Any:
    """Resolve curated plotting views from their source layer on first access (:pep:`562`)."""
    if name in _RE_EXPORTS:
        source = importlib.import_module(f"thetaverse.{_RE_EXPORTS[name]}")
        value = getattr(source, name)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted(__all__)
