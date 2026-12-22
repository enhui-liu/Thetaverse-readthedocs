"""Array-module kernels for optional CuPy acceleration.

The functions accept an ``xp`` array module (NumPy or CuPy) so CPU tests can
check numerical agreement without a GPU. Callers always receive NumPy arrays
so ``ThetaData`` stays host-side.
"""

from __future__ import annotations

from typing import Any

import numpy as np

__all__ = [
    "as_numpy",
    "shannon_rows",
    "simpson_rows",
    "observed_rows",
    "clr_rows",
    "braycurtis_pairwise",
    "pairwise_distance",
    "dense_pca",
]


def as_numpy(array: Any) -> np.ndarray:
    """Copy a CuPy (or NumPy) array back to host memory."""
    getter = getattr(array, "get", None)
    if callable(getter):
        return np.asarray(getter(), dtype=np.float64)
    return np.asarray(array, dtype=np.float64)


def _as_2d(matrix: Any, xp: Any) -> Any:
    values = xp.asarray(matrix, dtype=xp.float64)
    if values.ndim != 2:
        raise ValueError(f"expected a 2-D matrix, got shape {values.shape}")
    return values


def _proportions(values: Any, xp: Any) -> Any:
    totals = values.sum(axis=1, keepdims=True)
    zeros = xp.zeros_like(values)
    with np.errstate(invalid="ignore", divide="ignore"):
        return xp.where(totals > 0, values / totals, zeros)


def shannon_rows(matrix: Any, *, base: float | None = None, xp: Any) -> np.ndarray:
    """Shannon entropy per row on ``xp``, returned as NumPy."""
    proportions = _proportions(_as_2d(matrix, xp), xp)
    with np.errstate(divide="ignore", invalid="ignore"):
        terms = xp.where(proportions > 0, proportions * xp.log(proportions), 0.0)
    entropy = -terms.sum(axis=1)
    if base is not None:
        entropy = entropy / float(np.log(base))
    return as_numpy(entropy)


def simpson_rows(matrix: Any, *, inverse: bool = False, xp: Any) -> np.ndarray:
    proportions = _proportions(_as_2d(matrix, xp), xp)
    dominance = xp.square(proportions).sum(axis=1)
    if inverse:
        result = xp.where(dominance > 0, 1.0 / dominance, 0.0)
        return as_numpy(result)
    return as_numpy(1.0 - dominance)


def observed_rows(matrix: Any, *, detection: float = 0.0, xp: Any) -> np.ndarray:
    return as_numpy((_as_2d(matrix, xp) > float(detection)).sum(axis=1))


def clr_rows(matrix: Any, *, pseudocount: float, xp: Any) -> np.ndarray:
    values = _as_2d(matrix, xp)
    if float(pseudocount) < 0:
        raise ValueError("pseudocount must be non-negative")
    shifted = values + float(pseudocount)
    if bool(as_numpy(shifted <= 0).any()):
        raise ValueError("zeros remain after adding pseudocount")
    log_values = xp.log(shifted)
    return as_numpy(log_values - log_values.mean(axis=1, keepdims=True))


def braycurtis_pairwise(matrix: Any, *, xp: Any) -> np.ndarray:
    """Square Bray–Curtis distances; one GPU-friendly pass per sample."""
    values = _as_2d(matrix, xp)
    n_samples = int(values.shape[0])
    abs_row = xp.abs(values).sum(axis=1)
    out = xp.zeros((n_samples, n_samples), dtype=xp.float64)
    for index in range(n_samples):
        diff = xp.abs(values[index] - values).sum(axis=1)
        denom = abs_row[index] + abs_row
        with np.errstate(invalid="ignore", divide="ignore"):
            out[index] = xp.where(denom > 0, diff / denom, 0.0)
    # Numerical noise on the diagonal must stay exactly zero.
    xp.fill_diagonal(out, 0.0)
    return as_numpy(out)


def pairwise_distance(matrix: Any, *, metric: str, xp: Any) -> np.ndarray:
    """Square pairwise distances on ``xp``; host NumPy is returned.

    Metrics match SciPy ``pdist`` / ThetaVerse :data:`BETA_METRICS`: Euclidean
    and cosine use a Gram matrix; Jaccard, Canberra and Bray–Curtis use one
    vectorised pass per sample. Cosine of a zero vector is NaN off-diagonal
    (SciPy); the diagonal is always zero.
    """
    name = str(metric).strip().lower()
    if name == "braycurtis":
        return braycurtis_pairwise(matrix, xp=xp)
    values = _as_2d(matrix, xp)
    nan = getattr(xp, "nan", np.nan)
    if name == "aitchison":
        host = as_numpy(values)
        positive = host[host > 0]
        offset = float(positive.min() / 2.0) if positive.size else 1e-6
        logged = xp.log(values + offset)
        centred = logged - logged.mean(axis=1, keepdims=True)
        return pairwise_distance(centred, metric="euclidean", xp=xp)
    if name == "euclidean":
        grams = values @ values.T
        squared_norms = xp.diag(grams)
        dist2 = squared_norms[:, None] + squared_norms[None, :] - 2.0 * grams
        out = xp.sqrt(xp.maximum(dist2, 0.0))
        xp.fill_diagonal(out, 0.0)
        return as_numpy(out)
    if name == "cosine":
        grams = values @ values.T
        norms = xp.sqrt(xp.maximum(xp.diag(grams), 0.0))
        denom = norms[:, None] * norms[None, :]
        with np.errstate(invalid="ignore", divide="ignore"):
            similarity = xp.where(denom > 0, grams / denom, nan)
        out = 1.0 - similarity
        xp.fill_diagonal(out, 0.0)
        return as_numpy(out)
    if name == "jaccard":
        binary = (values > 0).astype(xp.float64)
        intersection = binary @ binary.T
        counts = binary.sum(axis=1)
        union = counts[:, None] + counts[None, :] - intersection
        with np.errstate(invalid="ignore", divide="ignore"):
            out = xp.where(union > 0, 1.0 - intersection / union, nan)
        xp.fill_diagonal(out, 0.0)
        return as_numpy(out)
    if name == "canberra":
        n_samples = int(values.shape[0])
        out = xp.zeros((n_samples, n_samples), dtype=xp.float64)
        abs_values = xp.abs(values)
        for index in range(n_samples):
            diff = xp.abs(values[index] - values)
            denom = abs_values[index] + abs_values
            with np.errstate(invalid="ignore", divide="ignore"):
                terms = xp.where(denom > 0, diff / denom, 0.0)
            out[index] = terms.sum(axis=1)
        xp.fill_diagonal(out, 0.0)
        return as_numpy(out)
    raise ValueError(f"Unknown beta-diversity metric {name!r}")


def dense_pca(
    values: np.ndarray,
    *,
    n_components: int,
    center: bool,
    xp: Any,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Dense SVD PCA on ``xp``. Returns host ``(coordinates, S, Vt, total_var)``."""
    matrix = _as_2d(values, xp)
    n_samples = int(matrix.shape[0])
    means = matrix.mean(axis=0) if center else xp.zeros(matrix.shape[1], dtype=xp.float64)
    centred = matrix - means
    u, singular_values, vt = xp.linalg.svd(centred, full_matrices=False)
    total_variance = float(np.square(as_numpy(singular_values)).sum()) / max(n_samples - 1, 1)
    host_u = as_numpy(u[:, :n_components])
    host_s = as_numpy(singular_values[:n_components])
    host_vt = as_numpy(vt[:n_components])
    # Orient each component by its largest-magnitude loading so GPU/CPU signs
    # can be compared after the same rule.
    for component in range(n_components):
        pivot = int(np.argmax(np.abs(host_vt[component])))
        if host_vt[component, pivot] < 0.0:
            host_u[:, component] *= -1.0
            host_vt[component] *= -1.0
    coordinates = host_u * host_s
    return coordinates, host_s, host_vt, total_variance
