"""Pure-Python / NumPy reference kernels for :mod:`thetaverse._accel`.

These are the correctness baseline. The Cython module
:mod:`thetaverse._accel._metrics` must match them numerically.
"""

from __future__ import annotations

import numpy as np

__all__ = [
    "shannon_rows",
    "simpson_rows",
    "observed_rows",
    "chao1_rows",
    "clr_rows",
    "multiplicative_replacement_rows",
    "braycurtis_pairwise",
]


def _as_c_double_2d(matrix) -> np.ndarray:
    arr = np.array(matrix, dtype=np.float64, copy=True, order="C")
    if arr.ndim != 2:
        raise ValueError(f"expected a 2-D matrix, got shape {arr.shape}")
    return arr


def _proportions(matrix: np.ndarray) -> np.ndarray:
    totals = matrix.sum(axis=1, keepdims=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.divide(
            matrix,
            totals,
            out=np.zeros_like(matrix, dtype=np.float64),
            where=totals > 0,
        )


def shannon_rows(matrix, *, base: float | None = None) -> np.ndarray:
    proportions = _proportions(_as_c_double_2d(matrix))
    with np.errstate(divide="ignore", invalid="ignore"):
        terms = np.where(proportions > 0, proportions * np.log(proportions), 0.0)
    entropy = -terms.sum(axis=1)
    if base is not None:
        entropy = entropy / np.log(base)
    return np.asarray(entropy, dtype=np.float64)


def simpson_rows(matrix, *, inverse: bool = False) -> np.ndarray:
    proportions = _proportions(_as_c_double_2d(matrix))
    dominance = np.square(proportions).sum(axis=1)
    if inverse:
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(dominance > 0, 1.0 / dominance, 0.0).astype(np.float64)
    return (1.0 - dominance).astype(np.float64)


def observed_rows(matrix, *, detection: float = 0.0) -> np.ndarray:
    return (_as_c_double_2d(matrix) > detection).sum(axis=1).astype(np.float64)


def chao1_rows(matrix) -> np.ndarray:
    counts = np.round(_as_c_double_2d(matrix))
    observed = (counts > 0).sum(axis=1).astype(np.float64)
    singletons = (counts == 1).sum(axis=1).astype(np.float64)
    doubletons = (counts == 2).sum(axis=1).astype(np.float64)
    with np.errstate(divide="ignore", invalid="ignore"):
        standard = observed + np.square(singletons) / (2.0 * doubletons)
        corrected = observed + singletons * (singletons - 1.0) / 2.0
    return np.where(doubletons > 0, standard, corrected).astype(np.float64)


def clr_rows(matrix, *, pseudocount: float) -> np.ndarray:
    values = _as_c_double_2d(matrix)
    if pseudocount < 0:
        raise ValueError("pseudocount must be non-negative")
    shifted = values + float(pseudocount)
    if (shifted <= 0).any():
        raise ValueError("zeros remain after adding pseudocount")
    log_values = np.log(shifted)
    return (log_values - log_values.mean(axis=1, keepdims=True)).astype(np.float64)


def multiplicative_replacement_rows(matrix, *, delta: float | None = None) -> np.ndarray:
    values = _as_c_double_2d(matrix).copy()
    n_rows, _ = values.shape
    for i in range(n_rows):
        row = values[i]
        total = float(row.sum())
        if total <= 0:
            raise ValueError(f"row {i} has non-positive total")
        zeros = row == 0
        n_zero = int(zeros.sum())
        if n_zero == 0:
            values[i] = row / total
            continue
        if delta is None:
            positive = row[~zeros]
            d = float(positive.min() * 0.5) if positive.size else total * 1e-6
            d = max(d, total * 1e-9)
        else:
            d = float(delta)
        c = 1.0 - n_zero * d / total
        if c <= 0:
            raise ValueError(f"delta={d} too large for row {i}")
        new_row = row.copy()
        new_row[~zeros] = row[~zeros] * c
        new_row[zeros] = d
        values[i] = new_row / new_row.sum()
    return values


def braycurtis_pairwise(matrix) -> np.ndarray:
    """Square Bray–Curtis distance matrix (samples × samples)."""
    values = _as_c_double_2d(matrix)
    n_samples = values.shape[0]
    abs_row = np.abs(values).sum(axis=1)
    out = np.zeros((n_samples, n_samples), dtype=np.float64)
    for index in range(n_samples):
        diff = np.abs(values[index] - values).sum(axis=1)
        denom = abs_row[index] + abs_row
        with np.errstate(invalid="ignore", divide="ignore"):
            out[index] = np.divide(
                diff, denom, out=np.zeros(n_samples, dtype=np.float64), where=denom > 0
            )
    np.fill_diagonal(out, 0.0)
    return out
