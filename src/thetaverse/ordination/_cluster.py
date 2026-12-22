"""Auditable graph clustering for sample-level metagenomic profiles.

The public function keeps the graph boundary explicit. ``connected_components``
is a dependency-free structural baseline; ``louvain`` and ``leiden`` are real
optional weighted community backends. Their distinct algorithm names and
parameters are preserved in result metadata.
"""

from __future__ import annotations

from typing import Any, Literal

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.csgraph import connected_components

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.lazy import require
from ..core.rng import resolve_seed
from ..core.thetadata import ThetaData
from ._embedding import _graph_values

__all__ = ["cluster", "CLUSTER_METHODS"]

CLUSTER_METHODS: tuple[str, ...] = ("connected_components", "louvain", "leiden")
ClusterMethod = Literal["connected_components", "louvain", "leiden"]


def _ordered_labels(communities: list[set[int]], n_samples: int) -> np.ndarray:
    """Sort communities by their first sample and return contiguous labels."""
    ordered = sorted((sorted(int(member) for member in group) for group in communities), key=min)
    labels = np.empty(n_samples, dtype=int)
    for cluster_id, members in enumerate(ordered):
        labels[members] = cluster_id
    return labels


def _louvain_labels(
    graph: Any,
    *,
    resolution: float,
    seed: int | None,
) -> np.ndarray:
    """Run NetworkX Louvain and canonicalise community IDs."""
    nx = require("networkx", purpose="to run Louvain graph clustering")
    # A self-loop expresses a graph-construction choice, but it is not evidence
    # that a sample forms a community by itself. Remove it before community
    # optimisation while leaving the original graph untouched on tdata.
    graph = graph.copy().tocsr()
    graph.setdiag(0.0)
    graph.eliminate_zeros()
    network = nx.from_scipy_sparse_array(graph, edge_attribute="weight")
    if network.number_of_edges() == 0:
        return _ordered_labels([{index} for index in range(graph.shape[0])], graph.shape[0])
    communities = nx.community.louvain_communities(
        network,
        weight="weight",
        resolution=resolution,
        seed=seed,
    )
    return _ordered_labels(
        [{int(member) for member in group} for group in communities], graph.shape[0]
    )


def _leiden_labels(
    graph: Any,
    *,
    resolution: float,
    seed: int | None,
    n_iterations: int,
) -> np.ndarray:
    """Run the weighted Leiden implementation from ``leidenalg``."""
    igraph = require("igraph", purpose="to build a Leiden graph")
    leidenalg = require("leidenalg", purpose="to run Leiden graph clustering")
    graph = graph.copy().tocsr()
    graph.setdiag(0.0)
    graph.eliminate_zeros()
    upper = sparse.triu(graph, k=1).tocoo()
    edges = list(zip(upper.row.tolist(), upper.col.tolist(), strict=True))
    if not edges:
        return _ordered_labels([{index} for index in range(graph.shape[0])], graph.shape[0])
    network = igraph.Graph(n=graph.shape[0], edges=edges, directed=False)
    network.es["weight"] = upper.data.tolist()
    partition = leidenalg.find_partition(
        network,
        leidenalg.RBConfigurationVertexPartition,
        weights="weight",
        resolution_parameter=resolution,
        n_iterations=n_iterations,
        seed=seed,
    )
    communities = [{int(member) for member in group} for group in partition]
    return _ordered_labels(communities, graph.shape[0])


def cluster(
    tdata: ThetaData,
    *,
    connectivity_key: str = K.NEIGHBORS_CONNECTIVITIES,
    method: ClusterMethod = "connected_components",
    resolution: float = 1.0,
    seed: int | None = None,
    n_iterations: int = 2,
    key_added: str = K.CLUSTER,
    inplace: bool = True,
) -> pd.Series:
    """Assign samples to communities in an explicit connectivity graph.

    Parameters
    ----------
    tdata
        Assay carrying a symmetric, non-negative graph in ``obsp``. Use
        :func:`ordination.neighbors` to create the standard graph.
    connectivity_key
        Key in ``obsp`` containing sample connectivities.
    method
        ``"connected_components"`` is a dependency-free structural baseline.
        ``"louvain"`` uses NetworkX's weighted Louvain implementation and
        requires the optional ``thetaverse[graph]`` extra. ``"leiden"`` uses
        the weighted ``leidenalg`` implementation and requires
        ``thetaverse[leiden]``.
    resolution
        Positive community-resolution parameter for Louvain or Leiden. It is
        recorded for the structural baseline as well so a saved plan remains
        self-describing.
    seed
        Random seed for Louvain or Leiden; ``None`` follows
        ``settings.random_state``.
    n_iterations
        Leiden iterations. Positive values run a fixed number of refinement
        rounds; ``-1`` asks the backend to iterate until stable. Ignored by
        the structural and Louvain methods.
    key_added
        Column written to ``obs`` and metadata key written to ``uns``.
    inplace
        Store labels, metadata and provenance on ``tdata``.

    Returns
    -------
    pandas.Series
        Ordered categorical labels indexed by sample. Labels are contiguous
        strings (``"0"``, ``"1"`` ...) sorted by the first sample in each
        community, making outputs stable across backend community ordering.

    Raises
    ------
    KeyError
        If ``connectivity_key`` is absent.
    MissingDependencyError
        If an optional method is requested without its declared dependency.
    ValidationError
        If graph values or clustering parameters are invalid.

    Notes
    -----
    Louvain and Leiden are provided as distinct real optional backends. For a
    graph with no inter-sample edges, every sample is a singleton under any
    method.
    """
    if method not in CLUSTER_METHODS:
        raise ValidationError(
            f"Unknown clustering method {method!r}; available: {list(CLUSTER_METHODS)}"
        )
    if not isinstance(resolution, (int, float, np.integer, np.floating)) or isinstance(
        resolution, bool
    ):
        raise ValidationError("resolution must be a positive finite number")
    resolution = float(resolution)
    if not np.isfinite(resolution) or resolution <= 0.0:
        raise ValidationError("resolution must be a positive finite number")
    if seed is not None and (not isinstance(seed, (int, np.integer)) or isinstance(seed, bool)):
        raise ValidationError("seed must be an integer or None")
    if not isinstance(n_iterations, (int, np.integer)) or isinstance(n_iterations, bool):
        raise ValidationError("n_iterations must be an integer")
    n_iterations = int(n_iterations)
    if n_iterations == 0 or n_iterations < -1:
        raise ValidationError("n_iterations must be positive or -1")
    if not isinstance(inplace, bool):
        raise TypeError("inplace must be a boolean")
    if tdata.n_obs < 1:
        raise ValidationError("Graph clustering needs at least 1 sample")
    if connectivity_key not in tdata.obsp:
        raise KeyError(
            f"No connectivity graph {connectivity_key!r} in obsp. Run ordination.neighbors first. "
            f"Available: {sorted(tdata.obsp)}"
        )

    graph = _graph_values(tdata.obsp[connectivity_key], tdata)
    if method == "connected_components":
        _, component_labels = connected_components(graph, directed=False)
        labels = _ordered_labels(
            [
                set(np.flatnonzero(component_labels == component))
                for component in np.unique(component_labels)
            ],
            tdata.n_obs,
        )
        resolved_seed = None
    elif method == "louvain":
        resolved_seed = resolve_seed(None if seed is None else int(seed))
        labels = _louvain_labels(graph, resolution=resolution, seed=resolved_seed)
    else:
        resolved_seed = resolve_seed(None if seed is None else int(seed))
        labels = _leiden_labels(
            graph,
            resolution=resolution,
            seed=resolved_seed,
            n_iterations=n_iterations,
        )

    categories = [str(index) for index in range(int(labels.max()) + 1)]
    result = pd.Series(
        pd.Categorical([str(label) for label in labels], categories=categories, ordered=True),
        index=tdata.obs_names,
        name=key_added,
    )
    if inplace:
        tdata.obs[key_added] = result
        tdata.uns[key_added] = {
            "connectivity_key": connectivity_key,
            "method": method,
            "resolution": resolution,
            "seed": resolved_seed,
            "n_iterations": n_iterations,
            "n_clusters": len(categories),
            "cluster_sizes": {category: int((result == category).sum()) for category in categories},
        }
        tdata.record(
            "tl.cluster",
            connectivity_key=connectivity_key,
            method=method,
            resolution=resolution,
            seed=resolved_seed,
            n_iterations=n_iterations,
            key_added=key_added,
            n_clusters=len(categories),
        )
    return result
