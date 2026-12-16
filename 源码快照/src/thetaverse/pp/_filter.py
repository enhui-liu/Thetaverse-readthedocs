"""Filtering of features and samples."""

from __future__ import annotations

import numpy as np
import pandas as pd

from ..core.exceptions import ValidationError
from ..core.logging import get_logger
from ..core.thetadata import SparseThetaData, ThetaData

__all__ = [
    "filter_features",
    "filter_samples",
    "filter_obs",
    "filter_var",
    "prevalence",
    "feature_stats",
]

_logger = get_logger("pp")


def prevalence(
    tdata: ThetaData,
    *,
    layer: str | None = None,
    detection: float = 0.0,
    chunk_size: int | None = None,
) -> pd.Series:
    """Return the fraction of samples in which each feature is detected.

    Parameters
    ----------
    tdata
        Source tdata.
    layer
        Layer to measure instead of ``X``.
    detection
        A feature counts as present in a sample when its value is strictly
        greater than this threshold.
    chunk_size
        Optional maximum number of features processed per block.  Supplying
        this keeps feature-wise work bounded for dense backed and sparse
        tables; ``None`` retains the historical whole-matrix path.

    Returns
    -------
    pandas.Series
        Prevalence in ``[0, 1]``, indexed by feature name.
    """
    size = None if chunk_size is None else ThetaData._validate_chunk_size(chunk_size)
    if size is not None:
        detected = np.empty(tdata.n_vars, dtype=float)
        if isinstance(tdata, SparseThetaData):
            for block, start, end in tdata.chunked_vars(size, layer=layer):
                matrix = block.to_scipy()
                detected[start:end] = np.asarray((matrix > detection).getnnz(axis=0)).ravel()
        else:
            for block, start, end in tdata.chunked_vars(size, layer=layer):
                detected[start:end] = (
                    (block > detection).sum(axis=0).to_numpy(dtype=float, copy=False)
                )
        values = detected / tdata.n_obs if tdata.n_obs else np.zeros(tdata.n_vars)
        return pd.Series(values, index=tdata.var_names, name="prevalence")

    if isinstance(tdata, SparseThetaData):
        matrix = tdata.to_scipy(layer)
        if tdata.n_obs == 0:
            return pd.Series(0.0, index=tdata.var_names, name="prevalence")
        detected = np.asarray((matrix > detection).getnnz(axis=0)).ravel()
        return pd.Series(detected / tdata.n_obs, index=tdata.var_names, name="prevalence")
    matrix = tdata.get_matrix(layer)
    if tdata.n_obs == 0:
        return pd.Series(0.0, index=matrix.columns, name="prevalence")
    return (matrix > detection).sum(axis=0).div(tdata.n_obs).rename("prevalence")


def feature_stats(
    tdata: ThetaData,
    *,
    layer: str | None = None,
    detection: float = 0.0,
    chunk_size: int | None = None,
) -> pd.DataFrame:
    """Return per-feature summary statistics.

    Parameters
    ----------
    tdata
        Source tdata.
    layer
        Layer to summarize instead of ``X``.
    detection
        Values strictly greater than this threshold count as detected.
    chunk_size
        Optional maximum number of features processed per block. ``None``
        retains the whole-matrix path.

    Returns
    -------
    pandas.DataFrame
        Indexed by feature, with columns ``prevalence``, ``total_abundance``,
        ``mean_abundance``, ``max_abundance`` and ``n_detected``.
    """
    size = None if chunk_size is None else ThetaData._validate_chunk_size(chunk_size)
    if size is not None:
        detected = np.zeros(tdata.n_vars, dtype=np.int64)
        totals = np.zeros(tdata.n_vars, dtype=float)
        maxima = np.full(tdata.n_vars, -np.inf, dtype=float)
        if isinstance(tdata, SparseThetaData):
            for block, start, end in tdata.chunked_vars(size, layer=layer):
                matrix = block.to_scipy()
                detected[start:end] = np.asarray((matrix > detection).getnnz(axis=0)).ravel()
                totals[start:end] = np.asarray(matrix.sum(axis=0)).ravel()
                if tdata.n_obs:
                    maxima[start:end] = np.asarray(matrix.max(axis=0).toarray()).ravel()
        else:
            for block, start, end in tdata.chunked_vars(size, layer=layer):
                detected[start:end] = (
                    (block > detection).sum(axis=0).to_numpy(dtype=np.int64, copy=False)
                )
                totals[start:end] = block.sum(axis=0).to_numpy(dtype=float, copy=False)
                if tdata.n_obs:
                    maxima[start:end] = block.max(axis=0).to_numpy(dtype=float, copy=False)
        if not tdata.n_obs:
            maxima.fill(np.nan)
        return pd.DataFrame(
            {
                "prevalence": detected / tdata.n_obs if tdata.n_obs else 0.0,
                "n_detected": detected,
                "total_abundance": totals,
                "mean_abundance": totals / tdata.n_obs if tdata.n_obs else 0.0,
                "max_abundance": maxima,
            },
            index=tdata.var_names,
        )

    if isinstance(tdata, SparseThetaData):
        matrix = tdata.to_scipy(layer)
        detected = np.asarray((matrix > detection).getnnz(axis=0)).ravel()
        totals = np.asarray(matrix.sum(axis=0)).ravel()
        maxima = (
            np.asarray(matrix.max(axis=0).toarray()).ravel()
            if tdata.n_obs
            else np.full(tdata.n_vars, np.nan)
        )
        n_obs = tdata.n_obs
        return pd.DataFrame(
            {
                "prevalence": detected / n_obs if n_obs else 0.0,
                "n_detected": detected,
                "total_abundance": totals,
                "mean_abundance": totals / n_obs if n_obs else 0.0,
                "max_abundance": maxima,
            },
            index=tdata.var_names,
        )
    matrix = tdata.get_matrix(layer)
    detected = (matrix > detection).sum(axis=0)
    return pd.DataFrame(
        {
            "prevalence": detected.div(tdata.n_obs) if tdata.n_obs else 0.0,
            "n_detected": detected,
            "total_abundance": matrix.sum(axis=0),
            "mean_abundance": matrix.mean(axis=0),
            "max_abundance": matrix.max(axis=0),
        }
    )


def filter_features(
    tdata: ThetaData,
    *,
    min_prevalence: float | None = None,
    min_abundance: float | None = None,
    min_total_abundance: float | None = None,
    min_samples: int | None = None,
    detection: float = 0.0,
    layer: str | None = None,
    keep: list[str] | None = None,
    chunk_size: int | None = None,
    copy: bool = True,
) -> ThetaData:
    """Drop low-prevalence and low-abundance features.

    All supplied criteria must hold for a feature to be kept, except that
    anything named in ``keep`` is retained regardless.

    Parameters
    ----------
    tdata
        Source tdata.
    min_prevalence
        Minimum fraction of samples in which the feature must be detected,
        in ``[0, 1]``.
    min_abundance
        Minimum value the feature must reach in at least one sample.
    min_total_abundance
        Minimum summed abundance across all samples.
    min_samples
        Minimum absolute number of samples in which the feature must be
        detected. Applied alongside ``min_prevalence`` if both are given.
    detection
        Threshold above which a value counts as detected.
    layer
        Apply the thresholds to this layer instead of ``X``.
    keep
        Feature names to retain unconditionally.
    chunk_size
        Optional maximum number of features used for each QC block.  Set this
        for bounded-memory filtering of dense backed or sparse tables.
    copy
        Return a new ThetaData (default). ``False`` modifies nothing either — the
        result is always a new object; the flag exists for API symmetry with
        the transforms and is accepted for readability.

    Returns
    -------
    ThetaData
        The filtered tdata, with a provenance record describing the change.

    Raises
    ------
    ValidationError
        If ``min_prevalence`` is outside ``[0, 1]``.

    Examples
    --------
    >>> import pandas as pd
    >>> from thetaverse.core import ThetaData
    >>> from thetaverse.pp import filter_features
    >>> X = pd.DataFrame([[10, 0, 1], [8, 0, 0]], index=["s1", "s2"],
    ...                  columns=["common", "absent", "rare"])
    >>> filter_features(ThetaData(X), min_prevalence=0.75).var_names.tolist()
    ['common']
    """
    if min_prevalence is not None and not 0.0 <= min_prevalence <= 1.0:
        raise ValidationError(f"min_prevalence must be in [0, 1], got {min_prevalence}")

    size = None if chunk_size is None else ThetaData._validate_chunk_size(chunk_size)
    if size is not None:
        summary = feature_stats(tdata, layer=layer, detection=detection, chunk_size=size)
        mask = pd.Series(True, index=tdata.var_names)
        if min_prevalence is not None:
            mask &= summary["prevalence"] >= min_prevalence
        if min_samples is not None:
            mask &= summary["n_detected"] >= min_samples
        if min_abundance is not None:
            mask &= summary["max_abundance"] >= min_abundance
        if min_total_abundance is not None:
            mask &= summary["total_abundance"] >= min_total_abundance
    else:
        is_sparse = isinstance(tdata, SparseThetaData)
        if isinstance(tdata, SparseThetaData):
            sparse_matrix = tdata.to_scipy(layer)
            columns = tdata.var_names
            detected = np.asarray((sparse_matrix > detection).getnnz(axis=0)).ravel()
            totals = np.asarray(sparse_matrix.sum(axis=0)).ravel()
            maxima = (
                np.asarray(sparse_matrix.max(axis=0).toarray()).ravel()
                if tdata.n_obs
                else np.full(tdata.n_vars, np.nan)
            )
            mask = pd.Series(True, index=columns)
        else:
            matrix = tdata.get_matrix(layer)
            mask = pd.Series(True, index=matrix.columns)

        if min_prevalence is not None:
            mask &= prevalence(tdata, layer=layer, detection=detection) >= min_prevalence
        if min_samples is not None:
            mask &= (
                pd.Series(
                    detected if is_sparse else (matrix > detection).sum(axis=0).to_numpy(),
                    index=mask.index,
                )
                >= min_samples
            )
        if min_abundance is not None:
            mask &= (
                pd.Series(
                    maxima if is_sparse else matrix.max(axis=0).to_numpy(),
                    index=mask.index,
                )
                >= min_abundance
            )
        if min_total_abundance is not None:
            mask &= (
                pd.Series(
                    totals if is_sparse else matrix.sum(axis=0).to_numpy(),
                    index=mask.index,
                )
                >= min_total_abundance
            )

    if keep:
        protected = [f for f in keep if f in mask.index]
        mask.loc[protected] = True

    kept = mask[mask].index.tolist()
    if not kept:
        raise ValidationError(
            "Filtering removed every feature. Relax the thresholds: "
            f"min_prevalence={min_prevalence}, min_abundance={min_abundance}, "
            f"min_total_abundance={min_total_abundance}, min_samples={min_samples}"
        )

    dropped = tdata.n_vars - len(kept)
    result = tdata.subset(var=kept)
    result.provenance = tdata.provenance.copy()
    result.record(
        "pp.filter_features",
        min_prevalence=min_prevalence,
        min_abundance=min_abundance,
        min_total_abundance=min_total_abundance,
        min_samples=min_samples,
        detection=detection,
        layer=layer,
        chunk_size=int(size) if size is not None else None,
        notes=f"kept {len(kept)}/{tdata.n_vars} feature(s), dropped {dropped}",
    )
    _logger.info("filter_features: kept %d/%d feature(s)", len(kept), tdata.n_vars)
    return result


def filter_samples(
    tdata: ThetaData,
    *,
    min_depth: float | None = None,
    max_depth: float | None = None,
    min_features: int | None = None,
    detection: float = 0.0,
    layer: str | None = None,
    keep: list[str] | None = None,
    chunk_size: int | None = None,
    copy: bool = True,
) -> ThetaData:
    """Drop shallow or low-richness samples.

    Parameters
    ----------
    tdata
        Source tdata.
    min_depth, max_depth
        Bounds on a sample's total abundance (sequencing depth for counts).
    min_features
        Minimum number of distinct features detected in the sample.
    detection
        Threshold above which a value counts as detected.
    layer
        Apply the thresholds to this layer instead of ``X``.
    keep
        Sample names to retain unconditionally.
    chunk_size
        Optional maximum number of features read per QC block. Supplying a
        positive value bounds working memory for wide dense backed and native
        CSR tables; ``None`` retains the historical whole-matrix path.
    copy
        Accepted for API symmetry; the result is always a new object.

    Returns
    -------
    ThetaData

    Raises
    ------
    ValidationError
        If every sample would be removed.
    """
    size = None if chunk_size is None else ThetaData._validate_chunk_size(chunk_size)
    if size is not None:
        # ``chunked_vars`` traverses the feature axis while retaining every
        # sample row. Accumulate the two sample-wise sufficient statistics so
        # no full n_obs x n_vars matrix is requested for wide assays.
        samples = tdata.obs_names
        depth_values = np.zeros(tdata.n_obs, dtype=float)
        detected_values = np.zeros(tdata.n_obs, dtype=np.int64)
        for block, _start, _end in tdata.chunked_vars(size, layer=layer):
            if isinstance(tdata, SparseThetaData):
                matrix = block.to_scipy()
                depth_values += np.asarray(matrix.sum(axis=1)).ravel()
                detected_values += np.asarray((matrix > detection).getnnz(axis=1)).ravel()
            else:
                depth_values += block.sum(axis=1).to_numpy(dtype=float, copy=False)
                detected_values += (
                    (block > detection).sum(axis=1).to_numpy(dtype=np.int64, copy=False)
                )
        depth = pd.Series(depth_values, index=samples)
        detected = pd.Series(detected_values, index=samples)
        mask = pd.Series(True, index=samples)
    elif isinstance(tdata, SparseThetaData):
        sparse_matrix = tdata.to_scipy(layer)
        samples = tdata.obs_names
        depth = pd.Series(np.asarray(sparse_matrix.sum(axis=1)).ravel(), index=samples)
        detected = pd.Series(
            np.asarray((sparse_matrix > detection).getnnz(axis=1)).ravel(), index=samples
        )
        mask = pd.Series(True, index=samples)
    else:
        matrix = tdata.get_matrix(layer)
        depth = matrix.sum(axis=1)
        detected = (matrix > detection).sum(axis=1)
        mask = pd.Series(True, index=matrix.index)

    if min_depth is not None:
        mask &= depth >= min_depth
    if max_depth is not None:
        mask &= depth <= max_depth
    if min_features is not None:
        mask &= detected >= min_features

    if keep:
        protected = [s for s in keep if s in mask.index]
        mask.loc[protected] = True

    kept = mask[mask].index.tolist()
    if not kept:
        raise ValidationError(
            "Filtering removed every sample. Relax the thresholds: "
            f"min_depth={min_depth}, max_depth={max_depth}, min_features={min_features}"
        )

    dropped = tdata.n_obs - len(kept)
    result = tdata.subset(obs=kept)
    result.provenance = tdata.provenance.copy()
    result.record(
        "pp.filter_samples",
        min_depth=min_depth,
        max_depth=max_depth,
        min_features=min_features,
        detection=detection,
        layer=layer,
        chunk_size=int(size) if size is not None else None,
        notes=f"kept {len(kept)}/{tdata.n_obs} sample(s), dropped {dropped}",
    )
    _logger.info("filter_samples: kept %d/%d sample(s)", len(kept), tdata.n_obs)
    return result


def filter_obs(
    tdata: ThetaData,
    *,
    query: str | None = None,
    **equals: object,
) -> ThetaData:
    """Keep samples matching a pandas query or equality constraints on ``obs``.

    Parameters
    ----------
    query
        Passed to :meth:`pandas.DataFrame.query` on ``tdata.obs`` (e.g.
        ``"group == 'case' and depth > 1000"``).
    **equals
        Column equality filters, e.g. ``group="case"``. Combined with AND.

    Examples
    --------
    >>> filter_obs(tdata, group="case")                    # doctest: +SKIP
    >>> filter_obs(tdata, query="group == 'case'")         # doctest: +SKIP
    """
    if query is None and not equals:
        raise ValidationError("filter_obs needs query= and/or column equality kwargs")

    mask = pd.Series(True, index=tdata.obs_names)
    if equals:
        for column, value in equals.items():
            if column not in tdata.obs.columns:
                raise ValidationError(
                    f"No column {column!r} in obs. Available: {list(tdata.obs.columns)}"
                )
            mask &= tdata.obs[column] == value
    if query is not None:
        try:
            selected = tdata.obs.query(query)
        except Exception as exc:
            raise ValidationError(f"obs query failed: {exc}") from exc
        mask &= tdata.obs_names.isin(selected.index)

    kept = mask[mask].index.tolist()
    if not kept:
        raise ValidationError("filter_obs removed every sample")
    result = tdata.subset(obs=kept)
    result.provenance = tdata.provenance.copy()
    result.record(
        "pp.filter_obs",
        query=query,
        equals={k: str(v) for k, v in equals.items()},
        notes=f"kept {len(kept)}/{tdata.n_obs} sample(s)",
    )
    return result


def filter_var(
    tdata: ThetaData,
    *,
    query: str | None = None,
    **equals: object,
) -> ThetaData:
    """Keep features matching a query or equality constraints on ``var``.

    Symmetric to :func:`filter_obs` for the feature axis.
    """
    if query is None and not equals:
        raise ValidationError("filter_var needs query= and/or column equality kwargs")

    mask = pd.Series(True, index=tdata.var_names)
    if equals:
        for column, value in equals.items():
            if column not in tdata.var.columns:
                raise ValidationError(
                    f"No column {column!r} in var. Available: {list(tdata.var.columns)}"
                )
            mask &= tdata.var[column] == value
    if query is not None:
        try:
            selected = tdata.var.query(query)
        except Exception as exc:
            raise ValidationError(f"var query failed: {exc}") from exc
        mask &= tdata.var_names.isin(selected.index)

    kept = mask[mask].index.tolist()
    if not kept:
        raise ValidationError("filter_var removed every feature")
    result = tdata.subset(var=kept)
    result.provenance = tdata.provenance.copy()
    result.record(
        "pp.filter_var",
        query=query,
        equals={k: str(v) for k, v in equals.items()},
        notes=f"kept {len(kept)}/{tdata.n_vars} feature(s)",
    )
    return result
