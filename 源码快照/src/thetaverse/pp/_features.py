"""Feature-selection primitives for abundance tables.

The implementation deliberately keeps the statistical contract small and
explicit: it computes per-feature moments on the selected matrix and marks
the most variable features. This is the useful, dependency-free core of a
highly-variable-feature step for metagenomic tables; downstream PCA/embedding
calls can consume the ``var['highly_variable']`` annotation or the returned
subset without knowing how the scores were produced.
"""

from __future__ import annotations

from typing import Literal

import numpy as np
import pandas as pd

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.thetadata import SparseThetaData, ThetaData

__all__ = ["highly_variable_features"]


Flavor = Literal["variance", "dispersion"]


def _bound(value: float | None, name: str) -> float | None:
    if value is None:
        return None
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.number)):
        raise ValidationError(f"{name} must be a finite number or None")
    result = float(value)
    if not np.isfinite(result):
        raise ValidationError(f"{name} must be a finite number or None")
    return result


def _validate_bounds(
    minimum: float | None, maximum: float | None, name: str
) -> tuple[float | None, float | None]:
    minimum = _bound(minimum, f"min_{name}")
    maximum = _bound(maximum, f"max_{name}")
    if minimum is not None and maximum is not None and minimum > maximum:
        raise ValidationError(f"min_{name} must be less than or equal to max_{name}")
    return minimum, maximum


def _moments(
    tdata: ThetaData,
    layer: str | None,
    chunk_size: int | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute column means and population variances without densifying CSR."""
    if tdata.n_obs == 0:
        raise ValidationError("highly_variable_features requires at least one sample")

    size = None if chunk_size is None else ThetaData._validate_chunk_size(chunk_size)
    if size is not None:
        means = np.empty(tdata.n_vars, dtype=float)
        variances = np.empty(tdata.n_vars, dtype=float)
        if isinstance(tdata, SparseThetaData):
            n_obs = float(tdata.n_obs)
            for block, start, end in tdata.chunked_vars(size, layer=layer):
                matrix = block.to_scipy()
                if matrix.data.size and not np.isfinite(matrix.data).all():
                    raise ValidationError("highly_variable_features requires finite matrix values")
                block_means = (
                    np.asarray(matrix.sum(axis=0)).ravel().astype(float, copy=False) / n_obs
                )
                second = (
                    np.asarray(matrix.multiply(matrix).sum(axis=0))
                    .ravel()
                    .astype(float, copy=False)
                )
                means[start:end] = block_means
                variances[start:end] = np.maximum(second / n_obs - block_means**2, 0.0)
            return means, variances

        for block, start, end in tdata.chunked_vars(size, layer=layer):
            try:
                values = block.to_numpy(dtype=float, copy=False)
            except (TypeError, ValueError) as exc:
                raise ValidationError("highly_variable_features requires a numeric matrix") from exc
            if not np.isfinite(values).all():
                raise ValidationError("highly_variable_features requires finite matrix values")
            means[start:end] = values.mean(axis=0)
            variances[start:end] = values.var(axis=0)
        return means, variances

    if isinstance(tdata, SparseThetaData):
        matrix = tdata.to_scipy(layer)
        if matrix.data.size and not np.isfinite(matrix.data).all():
            raise ValidationError("highly_variable_features requires finite matrix values")
        n_obs = float(tdata.n_obs)
        means = np.asarray(matrix.sum(axis=0)).ravel().astype(float, copy=False) / n_obs
        second = np.asarray(matrix.multiply(matrix).sum(axis=0)).ravel().astype(float, copy=False)
        variances = np.maximum(second / n_obs - means * means, 0.0)
        return means, variances

    try:
        values = tdata.get_matrix(layer).to_numpy(dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValidationError("highly_variable_features requires a numeric matrix") from exc
    if not np.isfinite(values).all():
        raise ValidationError("highly_variable_features requires finite matrix values")
    return values.mean(axis=0), values.var(axis=0)


def _normalise_dispersion(dispersions: np.ndarray, means: np.ndarray) -> np.ndarray:
    """Normalise dispersion within log-mean bins, as in common HVF workflows."""
    result = np.full(dispersions.shape, np.nan, dtype=float)
    finite = np.isfinite(dispersions) & np.isfinite(means) & (means > 0)
    if not finite.any():
        return result
    # Quantile bins avoid empty tails on small metagenomic tables.  A stable
    # rank fallback handles tied means where pandas.cut would have duplicate
    # edges.
    indices = np.flatnonzero(finite)
    order = indices[np.argsort(means[indices], kind="stable")]
    n_bins = min(20, max(1, int(np.sqrt(len(order)))))
    groups = np.array_split(order, n_bins)
    for group in groups:
        if len(group) == 0:
            continue
        values = dispersions[group]
        centre = float(np.mean(values))
        spread = float(np.std(values))
        result[group] = (values - centre) / spread if spread > 0 else 0.0
    return result


def highly_variable_features(
    tdata: ThetaData,
    *,
    layer: str | None = None,
    flavor: Flavor = "variance",
    n_top_features: int | None = 2000,
    min_mean: float | None = None,
    max_mean: float | None = None,
    min_variance: float | None = None,
    max_variance: float | None = None,
    min_dispersion: float | None = None,
    max_dispersion: float | None = None,
    chunk_size: int | None = None,
    subset: bool = False,
    key_added: str = K.HIGHLY_VARIABLE,
    copy: bool = True,
) -> ThetaData:
    """Annotate or subset features with high across-sample variability.

    ``flavor='variance'`` ranks features by population variance and works on
    count, relative-abundance, CLR, or other finite numeric layers.  The
    ``'dispersion'`` flavor ranks the coefficient of variation (variance /
    mean) and requires non-negative values; its normalized score is also
    reported for inspection.  ``n_top_features`` is applied after all supplied
    mean/variance/dispersion bounds, with stable feature-order tie breaking.

    Parameters
    ----------
    tdata
        Source :class:`~thetaverse.core.ThetaData` or AnnData.
    layer
        Matrix to score instead of ``X``.
    flavor
        Ranking score, either ``"variance"`` or ``"dispersion"``.
    n_top_features
        Number of eligible features to mark.  ``None`` marks every feature
        passing the bounds.  The default (2000) therefore keeps all features
        in tables smaller than 2000 columns.
    min_mean, max_mean, min_variance, max_variance
        Optional inclusive score bounds.
    min_dispersion, max_dispersion
        Optional inclusive bounds on raw variance/mean dispersion.
    chunk_size
        Optional maximum number of features processed per block.  This keeps
        dense backed and sparse feature-wise statistics bounded; ``None``
        uses the historical whole-matrix path.
    subset
        If true, return a feature-subsetted object containing only marked
        features.  The original object is never subsetted.
    key_added
        Column in ``var`` and key in ``uns`` for the result.
    copy
        Copy before annotating (default).  ``copy=False`` annotates ``tdata``
        in place when ``subset=False``.

    Returns
    -------
    ThetaData
        The annotated object, or a subset when ``subset=True``.  ``var`` gains
        ``highly_variable``, ``means``, ``variances``, ``dispersions`` and
        ``dispersions_norm`` columns; ``uns[key_added]`` stores the method and
        thresholds used.

    Raises
    ------
    ValidationError
        If the flavor, bounds, matrix, or selection parameters are invalid.
    """
    if flavor not in {"variance", "dispersion"}:
        raise ValidationError("flavor must be 'variance' or 'dispersion'")
    if isinstance(n_top_features, (bool, np.bool_)) or (
        n_top_features is not None
        and (not isinstance(n_top_features, (int, np.integer)) or int(n_top_features) <= 0)
    ):
        raise ValidationError("n_top_features must be a positive integer or None")
    if not isinstance(subset, (bool, np.bool_)):
        raise ValidationError("subset must be a boolean")
    if not isinstance(copy, (bool, np.bool_)):
        raise ValidationError("copy must be a boolean")
    if not isinstance(key_added, str) or not key_added.strip():
        raise ValidationError("key_added must be a non-empty string")

    min_mean, max_mean = _validate_bounds(min_mean, max_mean, "mean")
    min_variance, max_variance = _validate_bounds(min_variance, max_variance, "variance")
    min_dispersion, max_dispersion = _validate_bounds(min_dispersion, max_dispersion, "dispersion")
    size = None if chunk_size is None else ThetaData._validate_chunk_size(chunk_size)
    means, variances = _moments(tdata, layer, size)
    if flavor == "dispersion":
        if isinstance(tdata, SparseThetaData):
            if size is None:
                matrix = tdata.to_scipy(layer)
                has_negative = bool(matrix.data.size and float(matrix.data.min()) < 0)
            else:
                has_negative = False
                for block, _, _ in tdata.chunked_vars(size, layer=layer):
                    matrix = block.to_scipy()
                    if matrix.data.size and float(matrix.data.min()) < 0:
                        has_negative = True
                        break
        else:
            if size is None:
                has_negative = bool((tdata.get_matrix(layer).to_numpy(dtype=float) < 0).any())
            else:
                has_negative = False
                for block, _, _ in tdata.chunked_vars(size, layer=layer):
                    if bool((block.to_numpy(dtype=float, copy=False) < 0).any()):
                        has_negative = True
                        break
        if has_negative:
            raise ValidationError(
                "flavor='dispersion' requires non-negative values; use flavor='variance' "
                "for CLR or other signed data"
            )

    with np.errstate(divide="ignore", invalid="ignore"):
        dispersions = np.divide(
            variances,
            means,
            out=np.full_like(variances, np.nan, dtype=float),
            where=means > 0,
        )
    dispersions_norm = _normalise_dispersion(dispersions, means)
    score = variances if flavor == "variance" else dispersions

    eligible = np.isfinite(score)
    if min_mean is not None:
        eligible &= means >= min_mean
    if max_mean is not None:
        eligible &= means <= max_mean
    if min_variance is not None:
        eligible &= variances >= min_variance
    if max_variance is not None:
        eligible &= variances <= max_variance
    if min_dispersion is not None:
        eligible &= dispersions >= min_dispersion
    if max_dispersion is not None:
        eligible &= dispersions <= max_dispersion

    selected = np.zeros(tdata.n_vars, dtype=bool)
    candidates = np.flatnonzero(eligible)
    if n_top_features is None:
        selected[candidates] = True
    elif len(candidates):
        order = candidates[np.argsort(-score[candidates], kind="stable")]
        selected[order[: int(n_top_features)]] = True

    target = tdata.copy() if (copy or subset) else tdata
    stats = pd.DataFrame(
        {
            "highly_variable": selected,
            "means": means,
            "variances": variances,
            "dispersions": dispersions,
            "dispersions_norm": dispersions_norm,
        },
        index=target.var_names,
    )
    for column in stats:
        target.var[column] = stats[column].to_numpy()
    target.uns[key_added] = {
        "flavor": flavor,
        "layer": layer,
        "n_top_features": int(n_top_features) if n_top_features is not None else None,
        "n_selected": int(selected.sum()),
        "n_features": int(tdata.n_vars),
        "thresholds": {
            "min_mean": min_mean,
            "max_mean": max_mean,
            "min_variance": min_variance,
            "max_variance": max_variance,
            "min_dispersion": min_dispersion,
            "max_dispersion": max_dispersion,
        },
    }
    result = target.subset(var=target.var_names[selected]) if subset else target
    result.record(
        "pp.highly_variable_features",
        layer=layer,
        flavor=flavor,
        n_top_features=n_top_features,
        chunk_size=int(size) if size is not None else None,
        n_selected=int(selected.sum()),
        subset=bool(subset),
        key_added=key_added,
    )
    return result
