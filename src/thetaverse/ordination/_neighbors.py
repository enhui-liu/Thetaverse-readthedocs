"""Sample-neighbour graphs for downstream metagenomic analysis.

The graph is deliberately built from an explicit sample distance matrix.  This
keeps the geometry chosen by the analyst (Bray--Curtis, Aitchison, UniFrac,
etc.) separate from the graph construction and avoids silently applying a
Euclidean approximation to compositional data.  The resulting matrices are
stored as symmetric CSR when the parent is :class:`SparseThetaData` and as
labelled DataFrames for the regular dense container.
"""

from __future__ import annotations

from typing import Any, Literal

import numpy as np
import pandas as pd
from scipy import sparse

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.thetadata import SparseThetaData, ThetaData

__all__ = ["neighbors"]

NeighborWeight = Literal["binary", "gaussian", "inverse"]


def _distance_values(distance: Any, tdata: ThetaData) -> np.ndarray:
    """Return a validated dense sample-distance array.

    Distances are already sample-by-sample, so materialising this matrix is an
    explicit ``O(n_obs²)`` boundary.  Feature tables can remain CSR throughout
    (``diversity.beta_diversity`` computes the matrix from sparse rows); graph outputs
    themselves are kept sparse below.
    """
    expected = tdata.obs_names
    if isinstance(distance, pd.DataFrame):
        if not distance.index.equals(expected) or not distance.columns.equals(expected):
            raise ValidationError("Distance matrix labels must match tdata.obs_names in both axes")
        values = distance.to_numpy(dtype=float)
    elif hasattr(distance, "to_scipy"):
        matrix = distance.to_scipy(copy=False)
        if not sparse.issparse(matrix):
            values = np.asarray(matrix, dtype=float)
        else:
            values = matrix.toarray().astype(float, copy=False)
        index = getattr(distance, "index", None)
        columns = getattr(distance, "columns", None)
        if index is not None and not pd.Index(index).equals(expected):
            raise ValidationError("Distance matrix row labels must match tdata.obs_names")
        if columns is not None and not pd.Index(columns).equals(expected):
            raise ValidationError("Distance matrix column labels must match tdata.obs_names")
    else:
        values = np.asarray(distance, dtype=float)

    if values.ndim != 2 or values.shape != (tdata.n_obs, tdata.n_obs):
        raise ValidationError(
            f"Distance matrix must be square with shape ({tdata.n_obs}, {tdata.n_obs}), "
            f"got {values.shape}"
        )
    if not np.isfinite(values).all():
        raise ValidationError("Distance matrix contains non-finite values")
    if (values < -1e-12).any():
        raise ValidationError("Distance matrix contains negative values")
    values = np.maximum(values, 0.0)
    if not np.allclose(values, values.T, rtol=1e-8, atol=1e-12):
        raise ValidationError("Distance matrix must be symmetric")
    values = (values + values.T) / 2.0
    np.fill_diagonal(values, 0.0)
    return values


def _as_aligned_matrix(tdata: ThetaData, matrix: sparse.csr_matrix) -> Any:
    """Convert a CSR graph to the parent's aligned matrix representation."""
    if isinstance(tdata, SparseThetaData):
        return matrix
    return pd.DataFrame(matrix.toarray(), index=tdata.obs_names, columns=tdata.obs_names)


def neighbors(
    tdata: ThetaData,
    *,
    distance_key: str = K.BRAYCURTIS,
    n_neighbors: int = 15,
    key_added: str = K.NEIGHBORS,
    method: NeighborWeight = "gaussian",
    include_self: bool = False,
    inplace: bool = True,
) -> Any:
    """Build a symmetric sample-neighbour graph from stored distances.

    For each sample, the ``n_neighbors`` closest other samples are selected
    using a stable index-order tie break.  Directed selections are merged with
    their transpose, so an edge is retained when either endpoint selects the
    other.  ``method`` controls the connectivity weight: ``"binary"`` gives
    one, ``"gaussian"`` uses a local bandwidth equal to the furthest selected
    neighbour, and ``"inverse"`` uses ``1 / (1 + distance)``.  The selected
    edge distances and connectivities are written to ``obsp`` under
    ``<key_added>_distances`` and ``<key_added>_connectivities``.

    Parameters
    ----------
    tdata
        Assay carrying a square distance matrix in ``obsp[distance_key]``.
    distance_key
        Existing sample-distance key. Run :func:`diversity.beta_diversity` or
        :func:`thetaverse.phylogeny.unifrac` first; no feature-space metric is guessed here.
    n_neighbors
        Number of neighbours selected per sample. If the default exceeds the
        number of available other samples it is clipped to ``n_obs - 1``;
        values below one are rejected.
    key_added
        Prefix for the two ``obsp`` matrices and metadata in ``uns``.
    method
        Connectivity weighting: ``"binary"``, ``"gaussian"`` or ``"inverse"``.
    include_self
        Include a unit self-loop in the graph. The default follows the usual
        neighbourhood-graph convention and excludes self-loops.
    inplace
        Store the graph and provenance on ``tdata``.

    Returns
    -------
    scipy.sparse.csr_matrix or pandas.DataFrame
        Connectivity matrix. Sparse assays return CSR; dense assays return a
        labelled DataFrame. With ``inplace=True`` this is the same object that
        was stored under ``obsp[f"{key_added}_connectivities"]`` (up to the
        sparse alignment wrapper).

    Raises
    ------
    KeyError
        If ``distance_key`` is absent.
    ValidationError
        If the distance matrix or graph parameters are invalid.
    """
    if not isinstance(n_neighbors, (int, np.integer)) or isinstance(n_neighbors, bool):
        raise ValidationError("n_neighbors must be an integer")
    if n_neighbors < 1:
        raise ValidationError(f"n_neighbors must be at least 1, got {n_neighbors}")
    if method not in {"binary", "gaussian", "inverse"}:
        raise ValidationError(
            f"Unknown neighbor weighting method {method!r}; use binary, gaussian or inverse"
        )
    if not isinstance(include_self, bool):
        raise TypeError("include_self must be a boolean")
    if tdata.n_obs < 2:
        raise ValidationError(f"A neighbour graph needs at least 2 samples, got {tdata.n_obs}")
    if distance_key not in tdata.obsp:
        raise KeyError(
            f"No distance matrix {distance_key!r} in obsp. Run diversity.beta_diversity first. "
            f"Available: {sorted(tdata.obsp)}"
        )

    values = _distance_values(tdata.obsp[distance_key], tdata)
    max_neighbors = tdata.n_obs if include_self else tdata.n_obs - 1
    effective_neighbors = min(int(n_neighbors), max_neighbors)
    if effective_neighbors < 1:  # pragma: no cover - guarded by n_obs >= 2
        raise ValidationError("No eligible neighbours remain after excluding self")

    rows: list[int] = []
    columns: list[int] = []
    edge_distances: list[float] = []
    edge_weights: list[float] = []
    for row in range(tdata.n_obs):
        order = np.argsort(values[row], kind="stable")
        if not include_self:
            order = order[order != row]
        selected = order[:effective_neighbors]
        sigma = float(values[row, selected[-1]]) if selected.size else 0.0
        for column in selected:
            distance = float(values[row, column])
            if method == "binary":
                weight = 1.0
            elif method == "inverse":
                weight = 1.0 / (1.0 + distance)
            elif sigma > 0.0:
                weight = float(np.exp(-0.5 * (distance / sigma) ** 2))
            else:
                weight = 1.0 if distance == 0.0 else 0.0
            rows.append(row)
            columns.append(int(column))
            edge_distances.append(distance)
            edge_weights.append(weight)

    shape = (tdata.n_obs, tdata.n_obs)
    directed_distances = sparse.csr_matrix(
        (edge_distances, (rows, columns)), shape=shape, dtype=float
    )
    directed_weights = sparse.csr_matrix((edge_weights, (rows, columns)), shape=shape, dtype=float)
    distance_graph = directed_distances.maximum(directed_distances.T).tocsr()
    connectivity_graph = directed_weights.maximum(directed_weights.T).tocsr()
    distance_graph.sum_duplicates()
    distance_graph.sort_indices()
    connectivity_graph.sum_duplicates()
    connectivity_graph.sort_indices()

    distance_name = f"{key_added}_distances"
    connectivity_name = f"{key_added}_connectivities"
    distance_result = _as_aligned_matrix(tdata, distance_graph)
    connectivity_result = _as_aligned_matrix(tdata, connectivity_graph)
    if inplace:
        tdata.obsp[distance_name] = distance_result
        tdata.obsp[connectivity_name] = connectivity_result
        tdata.uns[key_added] = {
            "connectivities_key": connectivity_name,
            "distances_key": distance_name,
            "distance_key": distance_key,
            "n_neighbors": effective_neighbors,
            "requested_n_neighbors": int(n_neighbors),
            "method": method,
            "include_self": include_self,
        }
        tdata.record(
            "tl.neighbors",
            distance_key=distance_key,
            n_neighbors=effective_neighbors,
            requested_n_neighbors=int(n_neighbors),
            key_added=key_added,
            method=method,
            include_self=include_self,
            edges=int(distance_graph.nnz),
        )
    return connectivity_result
