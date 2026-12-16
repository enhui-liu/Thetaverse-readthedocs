"""Graph-aware low-dimensional embeddings.

This module provides a small, dependency-light spectral embedding primitive.
It consumes the explicit sample graph produced by :func:`ordination.neighbors`, so a
plot can retain the analyst's selected Bray--Curtis/Aitchison/UniFrac geometry
without introducing a second hidden feature-space transformation.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.linalg import eigsh

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.thetadata import ThetaData

__all__ = ["spectral_embedding"]


def _graph_values(graph: Any, tdata: ThetaData) -> sparse.csr_matrix:
    """Coerce and validate one sample graph while retaining CSR storage."""
    expected = tdata.obs_names
    if isinstance(graph, pd.DataFrame):
        if not graph.index.equals(expected) or not graph.columns.equals(expected):
            raise ValidationError("Graph labels must match tdata.obs_names in both axes")
        values = sparse.csr_matrix(graph.to_numpy(dtype=float))
    elif hasattr(graph, "to_scipy"):
        values = sparse.csr_matrix(graph.to_scipy(copy=False), dtype=float)
        index = getattr(graph, "index", None)
        columns = getattr(graph, "columns", None)
        if index is not None and not pd.Index(index).equals(expected):
            raise ValidationError("Graph row labels must match tdata.obs_names")
        if columns is not None and not pd.Index(columns).equals(expected):
            raise ValidationError("Graph column labels must match tdata.obs_names")
    else:
        values = sparse.csr_matrix(np.asarray(graph, dtype=float))

    if values.shape != (tdata.n_obs, tdata.n_obs):
        raise ValidationError(
            f"Graph must be square with shape ({tdata.n_obs}, {tdata.n_obs}), got {values.shape}"
        )
    values.sum_duplicates()
    values.eliminate_zeros()
    if values.data.size and not np.isfinite(values.data).all():
        raise ValidationError("Graph contains NaN or infinite values")
    if values.data.size and float(values.data.min()) < -1e-12:
        raise ValidationError("Graph connectivities must be non-negative")
    if values.data.size:
        values.data = np.maximum(values.data, 0.0)
        values.eliminate_zeros()
    if (values - values.T).nnz:
        difference = (values - values.T).tocoo()
        reference = values.T.tocsr()
        reference_values = np.asarray(reference[difference.row, difference.col]).ravel()
        tolerance = 1e-10 + 1e-7 * np.abs(reference_values)
        if np.any(np.abs(difference.data) > tolerance):
            raise ValidationError("Graph connectivities must be symmetric")
    return values


def _fix_eigenvector_signs(vectors: np.ndarray) -> np.ndarray:
    """Make eigenvector signs deterministic across LAPACK/SciPy versions."""
    result = np.asarray(vectors, dtype=float).copy()
    for column in range(result.shape[1]):
        values = result[:, column]
        pivot = int(np.argmax(np.abs(values)))
        if values[pivot] < 0:
            result[:, column] *= -1.0
    return result


def spectral_embedding(
    tdata: ThetaData,
    *,
    connectivity_key: str = K.NEIGHBORS_CONNECTIVITIES,
    n_components: int = 2,
    key_added: str = K.SPECTRAL,
    normalized: bool = True,
    inplace: bool = True,
) -> pd.DataFrame:
    """Embed samples using the first non-trivial graph Laplacian eigenvectors.

    Parameters
    ----------
    tdata
        Assay carrying a symmetric non-negative sample graph in ``obsp``.
        :func:`ordination.neighbors` creates the default graph key.
    connectivity_key
        Key in ``obsp`` containing graph connectivities.
    n_components
        Number of non-trivial coordinates. Must be smaller than the number of
        samples.
    key_added
        Key in ``obsm`` for coordinates. Eigenvalues are stored under
        ``uns[f"{key_added}_eigenvalues"]`` and run parameters under
        ``uns[key_added]``.
    normalized
        Use the symmetric normalized Laplacian when true (the default), or the
        combinatorial Laplacian when false.
    inplace
        Store coordinates, metadata and provenance on ``tdata``.

    Returns
    -------
    pandas.DataFrame
        Sample-indexed coordinates with columns ``SP1 ... SP{n_components}``.

    Notes
    -----
    This is an explicit spectral embedding, not a claim of UMAP or Leiden
    equivalence.  Sparse graphs use ``scipy.sparse.linalg.eigsh`` whenever the
    requested problem is not effectively full rank; only the returned
    sample-by-component coordinates are dense.
    """
    if not isinstance(n_components, (int, np.integer)) or isinstance(n_components, bool):
        raise ValidationError("n_components must be an integer")
    if n_components < 1:
        raise ValidationError(f"n_components must be at least 1, got {n_components}")
    if n_components >= tdata.n_obs:
        raise ValidationError(
            f"n_components must be smaller than the number of samples ({tdata.n_obs}), "
            f"got {n_components}"
        )
    if not isinstance(normalized, bool):
        raise TypeError("normalized must be a boolean")
    if tdata.n_obs < 2:
        raise ValidationError("A graph embedding needs at least 2 samples")
    if connectivity_key not in tdata.obsp:
        raise KeyError(
            f"No connectivity graph {connectivity_key!r} in obsp. Run ordination.neighbors first. "
            f"Available: {sorted(tdata.obsp)}"
        )

    graph = _graph_values(tdata.obsp[connectivity_key], tdata)
    degree = np.asarray(graph.sum(axis=1)).ravel()
    if not np.isfinite(degree).all() or (degree < -1e-12).any():
        raise ValidationError("Graph degrees must be finite and non-negative")

    n_samples = tdata.n_obs
    if not graph.nnz or np.all(degree <= 1e-15):
        eigenvalues = np.zeros(n_components, dtype=float)
        coordinates = np.zeros((n_samples, n_components), dtype=float)
    else:
        if normalized:
            inverse_sqrt = np.zeros_like(degree, dtype=float)
            active = degree > 0.0
            inverse_sqrt[active] = 1.0 / np.sqrt(degree[active])
            normalizer = sparse.diags(inverse_sqrt, format="csr")
            laplacian = sparse.eye(n_samples, format="csr") - normalizer @ graph @ normalizer
        else:
            laplacian = sparse.diags(degree, format="csr") - graph

        # eigsh requires k < N; dense eigh is also more stable for a nearly
        # full-rank request and for tiny sample sets.
        # Dense eigendecomposition is deterministic for small graphs (and
        # avoids arbitrary bases in repeated zero-eigenvalue subspaces).
        full_rank = n_components + 1 >= n_samples or n_samples <= 64
        if full_rank:
            dense_laplacian = laplacian.toarray()
            all_values, all_vectors = np.linalg.eigh(dense_laplacian)
            order = np.argsort(all_values, kind="stable")
            all_values = all_values[order]
            all_vectors = all_vectors[:, order]
            eigenvalues = all_values[1 : n_components + 1]
            coordinates = all_vectors[:, 1 : n_components + 1]
        else:
            all_values, all_vectors = eigsh(
                laplacian,
                k=n_components + 1,
                which="SM",
                tol=1e-10,
                maxiter=max(1000, n_samples * 20),
                v0=np.arange(1.0, n_samples + 1.0),
            )
            order = np.argsort(all_values, kind="stable")
            all_values = all_values[order]
            all_vectors = all_vectors[:, order]
            eigenvalues = all_values[1 : n_components + 1]
            coordinates = all_vectors[:, 1 : n_components + 1]
        coordinates = _fix_eigenvector_signs(coordinates)

    columns = [f"SP{i + 1}" for i in range(n_components)]
    result = pd.DataFrame(coordinates, index=tdata.obs_names, columns=columns)
    if inplace:
        tdata.obsm[key_added] = result
        tdata.uns[f"{key_added}_eigenvalues"] = pd.Series(
            eigenvalues, index=columns, name="eigenvalue"
        )
        tdata.uns[key_added] = {
            "connectivity_key": connectivity_key,
            "n_components": int(n_components),
            "normalized": normalized,
            "n_isolated": int(np.count_nonzero(degree <= 1e-15)),
        }
        tdata.record(
            "tl.spectral_embedding",
            connectivity_key=connectivity_key,
            n_components=int(n_components),
            key_added=key_added,
            normalized=normalized,
            n_isolated=int(np.count_nonzero(degree <= 1e-15)),
        )
    return result
