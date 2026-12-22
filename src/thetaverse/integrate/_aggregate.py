"""Sample-axis aggregation for pseudobulk and metadata-defined groups."""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any, Literal

import numpy as np
import pandas as pd

from ..core.exceptions import ValidationError
from ..core.logging import get_logger
from ..core.thetadata import SparseThetaData, ThetaData

__all__ = ["aggregate_samples", "SAMPLE_AGGREGATION_METHODS"]

_logger = get_logger(__name__)

# Keep this intentionally small and explicit: sum is the count-preserving
# pseudobulk operation, while mean is useful for already-normalised scores.
SAMPLE_AGGREGATION_METHODS: tuple[str, ...] = ("sum", "mean")


def _normalise_group_keys(by: str | Sequence[str]) -> tuple[str, ...]:
    keys = (by.strip(),) if isinstance(by, str) else tuple(str(value).strip() for value in by)
    if not keys or any(not key for key in keys):
        raise ValidationError("by must contain at least one non-empty obs column name")
    if len(set(keys)) != len(keys):
        raise ValidationError("by must not contain duplicate obs column names")
    return keys


def _group_items(
    tdata: ThetaData,
    keys: tuple[str, ...],
) -> tuple[list[tuple[object, ...]], list[np.ndarray]]:
    """Return deterministic group labels and positional sample memberships."""
    missing = [key for key in keys if key not in tdata.obs.columns]
    if missing:
        raise ValidationError(
            f"No grouping column(s) {missing} in obs. Available: {list(tdata.obs.columns)}"
        )
    frame = tdata.obs.loc[:, list(keys)]
    if frame.isna().any().any():
        missing_rows = frame.index[frame.isna().any(axis=1)].astype(str).tolist()
        raise ValidationError(
            f"grouping columns {list(keys)} contain missing values for sample(s) "
            f"{missing_rows[:5]}; fill them before aggregation"
        )
    # sort=False avoids pandas comparing unlike Python object types; sorting
    # the resulting keys by their stable string representation gives the same
    # order across runs and pandas versions.
    grouped = frame.groupby(list(keys), sort=False, observed=True, dropna=False)
    raw_items = list(grouped.indices.items())

    def as_tuple(value: object) -> tuple[object, ...]:
        return (value,) if len(keys) == 1 else tuple(value)  # type: ignore[arg-type]

    raw_items.sort(key=lambda item: tuple(str(value) for value in as_tuple(item[0])))
    labels = [as_tuple(item[0]) for item in raw_items]
    positions = [np.asarray(item[1], dtype=int) for item in raw_items]
    if not labels:  # pragma: no cover - a validated ThetaData has samples
        raise ValidationError("no samples remain after grouping")
    return labels, positions


def _group_label(keys: tuple[str, ...], values: tuple[object, ...]) -> str:
    if len(keys) == 1:
        label = str(values[0]).strip()
    else:
        label = "|".join(f"{key}={value}" for key, value in zip(keys, values, strict=True))
    if not label:
        raise ValidationError("grouping produced an empty output sample name")
    return label


def aggregate_samples(
    tdata: ThetaData,
    *,
    by: str | Sequence[str],
    layer: str | None = None,
    agg: Literal["sum", "mean"] = "sum",
    min_group_size: int = 1,
    name: str | None = None,
) -> ThetaData:
    """Aggregate samples into pseudobulk groups defined by sample metadata.

    This is the sample-axis counterpart to :func:`collapse_features`. It is
    useful for biological replicates and donor-level pseudobulk models. The input
    is never mutated.

    Parameters
    ----------
    tdata
        Source :class:`~thetaverse.core.ThetaData` or
        :class:`~thetaverse.core.SparseThetaData`.
    by
        One or more columns in ``tdata.obs``. Multiple columns form a
        deterministic ``key=value|key=value`` output sample name.
    layer
        Matrix used for the output ``X``. ``None`` selects ``X``. Every source
        layer is aggregated and retained as a layer as well, so a raw
        ``counts`` layer remains available after grouping.
    agg
        ``"sum"`` preserves counts and is the default pseudobulk operation;
        ``"mean"`` is intended for already-normalised measurements.
    min_group_size
        Require at least this many source samples in every group. A small
        group raises instead of being silently discarded.
    name
        Optional name for the returned assay.

    Returns
    -------
    ThetaData or SparseThetaData
        A new object with one row per group. Grouping columns, constant
        metadata, ``n_samples`` and a comma-separated ``source_samples`` audit
        column are stored in ``obs``. The concrete sparse/dense class matches
        the input.

    Raises
    ------
    ValidationError
        If grouping columns are missing or incomplete, a group is too small,
        the selected matrix is non-numeric/non-finite, or output names collide.

    Examples
    --------
    >>> import pandas as pd
    >>> from thetaverse.core import ThetaData
    >>> from thetaverse.integrate import aggregate_samples
    >>> X = pd.DataFrame({"f": [1, 2, 8, 9]}, index=["s1", "s2", "s3", "s4"])
    >>> obs = pd.DataFrame({"donor": ["d1", "d1", "d2", "d2"]}, index=X.index)
    >>> grouped = aggregate_samples(ThetaData(X, obs=obs), by="donor")
    >>> grouped.X.loc["d1", "f"]
    3.0
    """
    if not isinstance(tdata, ThetaData):
        raise ValidationError(f"aggregate_samples requires ThetaData, got {type(tdata).__name__}")
    if agg not in SAMPLE_AGGREGATION_METHODS:
        raise ValidationError(f"agg must be one of {list(SAMPLE_AGGREGATION_METHODS)}, got {agg!r}")
    if (
        isinstance(min_group_size, bool)
        or not isinstance(min_group_size, int)
        or min_group_size < 1
    ):
        raise ValidationError("min_group_size must be a positive integer")

    keys = _normalise_group_keys(by)
    labels, positions = _group_items(tdata, keys)
    sizes = np.asarray([len(value) for value in positions], dtype=int)
    too_small = np.flatnonzero(sizes < min_group_size)
    if too_small.size:
        shown = [_group_label(keys, labels[index]) for index in too_small[:5]]
        raise ValidationError(
            f"every group needs at least {min_group_size} sample(s); too-small group(s): {shown}"
        )
    output_names = [_group_label(keys, values) for values in labels]
    if len(set(output_names)) != len(output_names):
        raise ValidationError(
            "grouping values produce duplicate output sample names; use explicit grouping columns"
        )
    output_index = pd.Index(output_names, name="sample")

    def aggregate_matrix(source_layer: str | None) -> Any:
        if isinstance(tdata, SparseThetaData):
            from scipy import sparse

            matrix = sparse.csr_matrix(tdata.to_scipy(source_layer), dtype=float)
            if matrix.data.size and not np.isfinite(matrix.data).all():
                raise ValidationError("aggregate_samples requires finite numeric matrix values")
            rows = np.repeat(np.arange(len(positions), dtype=int), sizes)
            columns = np.concatenate(positions)
            membership = sparse.csr_matrix(
                (np.ones(columns.size, dtype=float), (rows, columns)),
                shape=(len(positions), tdata.n_obs),
            )
            result = membership @ matrix
            if agg == "mean":
                result = result.multiply(1.0 / sizes.astype(float)[:, None])
            return result.tocsr()

        try:
            matrix = tdata.get_matrix(source_layer)
            values = matrix.to_numpy(dtype=float, copy=False)
        except (KeyError, TypeError, ValueError) as exc:
            raise ValidationError(
                f"aggregate_samples requires a numeric matrix for layer {source_layer!r}"
            ) from exc
        if not np.isfinite(values).all():
            raise ValidationError("aggregate_samples requires finite numeric matrix values")
        aggregated_rows: list[np.ndarray] = []
        for group_positions in positions:
            block = values[group_positions]
            aggregated_rows.append(block.sum(axis=0) if agg == "sum" else block.mean(axis=0))
        return pd.DataFrame(np.vstack(aggregated_rows), index=output_index, columns=tdata.var_names)

    selected = aggregate_matrix(layer)
    source_layers = list(tdata.layers)
    aggregated_layers = {layer_name: aggregate_matrix(layer_name) for layer_name in source_layers}

    # Keep only metadata that is unambiguous in every group. This avoids
    # inventing a representative age/batch while retaining useful constants;
    # partially retained columns would otherwise contain misleading NaNs.
    constant_columns = [
        str(column)
        for column in tdata.obs.columns
        if column not in keys
        and all(
            tdata.obs.iloc[group_positions][column].nunique(dropna=False) == 1
            for group_positions in positions
        )
    ]
    output_rows: list[dict[str, Any]] = []
    for group_positions in positions:
        source_obs = tdata.obs.iloc[group_positions]
        row: dict[str, Any] = {key: source_obs[key].iloc[0] for key in keys}
        for column in constant_columns:
            row[column] = source_obs[column].iloc[0]
        row["n_samples"] = len(group_positions)
        row["source_samples"] = ",".join(map(str, source_obs.index))
        output_rows.append(row)
    output_obs = pd.DataFrame(output_rows, index=output_index)
    output_obs.index.name = "sample"

    result_type = SparseThetaData if isinstance(tdata, SparseThetaData) else ThetaData
    result = result_type(
        selected,
        obs=output_obs,
        var=tdata.var.copy(),
        obs_names=output_index if isinstance(tdata, SparseThetaData) else None,
        var_names=tdata.var_names if isinstance(tdata, SparseThetaData) else None,
        layers=aggregated_layers,
        assay_type=tdata.assay_type,
        name=name or (f"{tdata.name} by {','.join(keys)}" if tdata.name else ",".join(keys)),
        provenance=tdata.provenance,
    )
    result.record(
        "tl.aggregate_samples",
        by=list(keys),
        agg=agg,
        layer=layer,
        min_group_size=min_group_size,
        n_groups=len(output_names),
        source_samples=tdata.n_obs,
        notes=f"{tdata.n_obs} sample(s) -> {result.n_obs} pseudobulk group(s)",
    )
    _logger.info(
        "aggregate_samples: %d sample(s) -> %d group(s) by %s",
        tdata.n_obs,
        result.n_obs,
        ", ".join(keys),
    )
    return result
