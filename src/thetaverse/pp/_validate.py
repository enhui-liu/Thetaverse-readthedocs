"""Data validation and quality reporting."""

from __future__ import annotations

import numpy as np
import pandas as pd

from ..core.exceptions import ValidationError
from ..core.logging import get_logger
from ..core.thetadata import SparseThetaData, ThetaData

__all__ = ["validate", "quality_report", "drop_empty"]

_logger = get_logger("pp")


def validate(
    tdata: ThetaData,
    *,
    allow_negative: bool = False,
    allow_nan: bool = False,
    require_counts: bool = False,
    min_samples: int = 1,
    min_features: int = 1,
) -> ThetaData:
    """Check a ThetaData is fit for downstream analysis and return it.

    Parameters
    ----------
    tdata
        The tdata to check.
    allow_negative
        Permit negative values. Required after a CLR or scaling transform.
    allow_nan
        Permit missing values.
    require_counts
        Require the matrix to hold whole numbers, as rarefaction and
        count-based tests do.
    min_samples, min_features
        Minimum acceptable dimensions.

    Returns
    -------
    ThetaData
        The same object, so this composes into a pipeline.

    Raises
    ------
    ValidationError
        On the first problem found.

    Examples
    --------
    >>> import pandas as pd
    >>> from thetaverse.core import ThetaData
    >>> from thetaverse.pp import validate
    >>> validate(ThetaData(pd.DataFrame([[1, 2]], index=["s1"], columns=["a", "b"]))).shape
    (1, 2)
    """
    tdata.validate(allow_negative=allow_negative, allow_nan=allow_nan)

    if tdata.n_obs < min_samples:
        raise ValidationError(
            f"Need at least {min_samples} sample(s), the ThetaData has {tdata.n_obs}"
        )
    if tdata.n_vars < min_features:
        raise ValidationError(
            f"Need at least {min_features} feature(s), the ThetaData has {tdata.n_vars}"
        )

    if require_counts:
        if isinstance(tdata, SparseThetaData):
            values = tdata.to_scipy().data
        else:
            values = tdata.X.to_numpy(dtype=float)
        finite_values = values[~np.isnan(values)]
        if not np.allclose(finite_values, np.round(finite_values)):
            raise ValidationError(
                "This step needs integer counts, but the matrix holds fractional values. "
                "Use the raw count layer instead of a normalised one."
            )
    return tdata


def quality_report(
    tdata: ThetaData,
    *,
    layer: str | None = None,
    chunk_size: int | None = None,
) -> pd.DataFrame:
    """Return a per-sample quality table.

    Parameters
    ----------
    tdata
        Source tdata.
    layer
        Layer to summarize instead of ``X``.
    chunk_size
        Optional maximum number of features read per block. Supplying a
        positive value bounds working memory for dense backed and native CSR
        tables; ``None`` retains the historical whole-matrix path.

    Returns
    -------
    pandas.DataFrame
        Indexed by sample, with columns ``total_abundance``,
        ``n_features_detected``, ``fraction_zero`` and ``max_feature_fraction``
        — the last being the share of the sample taken by its single most
        abundant feature, which flags a sample dominated by one organism.
    """
    size = None if chunk_size is None else ThetaData._validate_chunk_size(chunk_size)
    if size is not None:
        samples = tdata.obs_names
        total_values = np.zeros(tdata.n_obs, dtype=float)
        detected_values = np.zeros(tdata.n_obs, dtype=np.int64)
        zero_values = np.zeros(tdata.n_obs, dtype=np.int64)
        maximum_values = np.full(tdata.n_obs, np.nan, dtype=float)
        for block, start, end in tdata.chunked_vars(size, layer=layer):
            width = end - start
            if isinstance(tdata, SparseThetaData):
                matrix = block.to_scipy()
                total_values += np.asarray(matrix.sum(axis=1)).ravel()
                detected_values += np.asarray((matrix > 0).getnnz(axis=1)).ravel()
                nonzero = matrix.copy()
                nonzero.eliminate_zeros()
                zero_values += width - np.asarray(nonzero.getnnz(axis=1)).ravel()
                block_maxima = np.asarray(matrix.max(axis=1).toarray()).ravel()
            else:
                total_values += block.sum(axis=1).to_numpy(dtype=float, copy=False)
                detected_values += (block > 0).sum(axis=1).to_numpy(dtype=np.int64, copy=False)
                zero_values += (block == 0).sum(axis=1).to_numpy(dtype=np.int64, copy=False)
                block_maxima = block.max(axis=1).to_numpy(dtype=float, copy=False)
            # ``fmax`` follows pandas' skip-NaN maximum. Initial NaNs remain
            # NaN only when a sample has no finite value in any feature block.
            maximum_values = np.fmax(maximum_values, block_maxima)
        totals = pd.Series(total_values, index=samples)
        n_detected = pd.Series(detected_values, index=samples)
        n_zero = pd.Series(zero_values, index=samples)
        maxima = pd.Series(maximum_values, index=samples)
    elif isinstance(tdata, SparseThetaData):
        matrix = tdata.to_scipy(layer)
        samples = tdata.obs_names
        totals = pd.Series(np.asarray(matrix.sum(axis=1)).ravel(), index=samples)
        n_detected = pd.Series(
            np.asarray((matrix > 0).getnnz(axis=1)).ravel().astype(np.int64, copy=False),
            index=samples,
        )
        nonzero = matrix.copy()
        nonzero.eliminate_zeros()
        n_zero = pd.Series(tdata.n_vars - nonzero.getnnz(axis=1), index=samples)
        maxima = (
            pd.Series(np.asarray(matrix.max(axis=1).toarray()).ravel(), index=samples)
            if tdata.n_vars
            else pd.Series(np.nan, index=samples)
        )
    else:
        matrix = tdata.get_matrix(layer)
        totals = matrix.sum(axis=1)
        n_detected = (matrix > 0).sum(axis=1)
        n_zero = (matrix == 0).sum(axis=1)
        maxima = matrix.max(axis=1)
    safe_totals = totals.replace(0, np.nan)
    return pd.DataFrame(
        {
            "total_abundance": totals,
            "n_features_detected": n_detected,
            "fraction_zero": n_zero / max(tdata.n_vars, 1),
            "max_feature_fraction": maxima.div(safe_totals).fillna(0.0),
        }
    )


def drop_empty(
    tdata: ThetaData,
    *,
    layer: str | None = None,
    axis: str = "both",
    chunk_size: int | None = None,
) -> ThetaData:
    """Remove all-zero samples and/or features.

    Parameters
    ----------
    axis
        ``"obs"`` to drop empty samples, ``"var"`` to drop empty features, or
        ``"both"`` (default).
    chunk_size
        Optional maximum number of features read per block. Supplying a
        positive value accumulates row and column totals without requesting
        the complete wide matrix.

    Returns
    -------
    ThetaData
        A new ThetaData. If nothing was empty, an equivalent copy is returned.
    """
    if axis not in {"obs", "var", "both"}:
        raise ValidationError("axis must be 'obs', 'var' or 'both'")

    size = None if chunk_size is None else ThetaData._validate_chunk_size(chunk_size)
    if size is not None:
        obs_totals = np.zeros(tdata.n_obs, dtype=float)
        var_totals = np.zeros(tdata.n_vars, dtype=float)
        for block, start, end in tdata.chunked_vars(size, layer=layer):
            if isinstance(tdata, SparseThetaData):
                matrix = block.to_scipy()
                obs_totals += np.asarray(matrix.sum(axis=1)).ravel()
                var_totals[start:end] = np.asarray(matrix.sum(axis=0)).ravel()
            else:
                obs_totals += block.sum(axis=1).to_numpy(dtype=float, copy=False)
                var_totals[start:end] = block.sum(axis=0).to_numpy(dtype=float, copy=False)
        obs_keep = tdata.obs_names.tolist()
        var_keep = tdata.var_names.tolist()
        if axis in {"obs", "both"}:
            obs_keep = tdata.obs_names[obs_totals > 0].tolist()
        if axis in {"var", "both"}:
            var_keep = tdata.var_names[var_totals > 0].tolist()
    elif isinstance(tdata, SparseThetaData):
        matrix = tdata.to_scipy(layer)
        obs_keep = tdata.obs_names.tolist()
        var_keep = tdata.var_names.tolist()
        if axis in {"obs", "both"}:
            obs_keep = tdata.obs_names[np.asarray(matrix.sum(axis=1)).ravel() > 0].tolist()
        if axis in {"var", "both"}:
            var_keep = tdata.var_names[np.asarray(matrix.sum(axis=0)).ravel() > 0].tolist()
    else:
        matrix = tdata.get_matrix(layer)
        obs_keep = list(matrix.index)
        var_keep = list(matrix.columns)
        if axis in {"obs", "both"}:
            obs_keep = matrix.index[matrix.sum(axis=1) > 0].tolist()
        if axis in {"var", "both"}:
            var_keep = matrix.columns[matrix.sum(axis=0) > 0].tolist()

    if not obs_keep or not var_keep:
        raise ValidationError("Dropping empty rows/columns would leave nothing behind")

    dropped_obs = tdata.n_obs - len(obs_keep)
    dropped_var = tdata.n_vars - len(var_keep)
    result = tdata.subset(obs=obs_keep, var=var_keep)
    result.provenance = tdata.provenance.copy()
    result.record(
        "pp.drop_empty",
        axis=axis,
        layer=layer,
        chunk_size=int(size) if size is not None else None,
        notes=f"dropped {dropped_obs} sample(s) and {dropped_var} feature(s)",
    )
    return result
