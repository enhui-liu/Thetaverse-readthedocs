"""Collapse features by taxonomic rank or any feature annotation."""

from __future__ import annotations

from typing import Literal

import numpy as np
import pandas as pd

from ..core.exceptions import ValidationError
from ..core.logging import get_logger
from ..core.spec import detached_value, set_measurement
from ..core.thetadata import SparseThetaData, ThetaData

__all__ = ["collapse_features"]

_logger = get_logger(__name__)


def collapse_features(
    tdata: ThetaData,
    *,
    by: str,
    layer: str | None = None,
    chunk_size: int | None = None,
    agg: Literal["sum", "mean", "max"] = "sum",
    lineage_key: str | None = None,
    min_group_size: int = 1,
    name: str | None = None,
) -> ThetaData:
    """Aggregate features that share an annotation value.

    Parameters
    ----------
    tdata
        Source tdata.
    by
        Column in ``tdata.var`` to group by. If it is a name from
        :data:`TAXONOMIC_RANKS` and no such column exists, the lineage column
        named by ``lineage_key`` is split with :func:`split_taxonomy` first.
    layer
        Matrix to aggregate. Defaults to ``X``.
    chunk_size
        Optional maximum number of features processed per block. ``None``
        retains the historical whole-matrix path; positive values keep dense
        and CSR aggregation bounded along the feature axis.
    agg
        How to combine features in a group. ``"sum"`` is correct for
        abundances; ``"mean"`` and ``"max"`` are available for scores.
    lineage_key
        Column in ``tdata.var`` holding lineage strings. Defaults to the first
        of ``"taxonomy"``, ``"lineage"``, ``"Taxon"``, ``"taxon"`` that is
        present.
    min_group_size
        Drop collapsed groups formed from fewer than this many features.
    name
        Name for the resulting tdata. Defaults to ``"<tdata name> by <by>"``.

    Returns
    -------
    ThetaData
        A new ThetaData whose features are the distinct values of ``by``. Its
        ``var`` carries ``n_collapsed`` (how many original features fed each
        group) plus any ancestor ranks that are constant within the group.

    Raises
    ------
    ValidationError
        If the grouping column cannot be found or derived.

    Notes
    -----
    Aggregation is not reversible, so the source tdata is left untouched and
    the result is a separate object. Register both on a
    :class:`~thetaverse.core.MuThetaData` to keep them together.
    """
    from ._taxonomy import TAXONOMIC_RANKS, split_taxonomy

    if agg not in {"sum", "mean", "max"}:
        raise ValidationError(f"agg must be 'sum', 'mean' or 'max', got {agg!r}")
    size = None if chunk_size is None else ThetaData._validate_chunk_size(chunk_size)

    var = tdata.var.copy()

    if by not in var.columns and by in TAXONOMIC_RANKS:
        key = lineage_key
        if key is None:
            for candidate in ("taxonomy", "lineage", "Taxon", "taxon"):
                if candidate in var.columns:
                    key = candidate
                    break
        if key is None:
            raise ValidationError(
                f"Cannot collapse by {by!r}: no such column in var, and no lineage column "
                f"to derive it from. Available var columns: {list(var.columns)}. "
                "Pass lineage_key to name one explicitly."
            )
        _logger.info("collapse_features: deriving ranks from var[%r]", key)
        var = pd.concat([var, split_taxonomy(var[key])], axis=1)

    if by not in var.columns:
        raise ValidationError(f"No column {by!r} in var. Available: {list(var.columns)}")

    if isinstance(tdata, SparseThetaData):
        from scipy import sparse

        feature_names = tdata.var_names
        groups = var.loc[feature_names, by].astype(str)
        group_names = sorted(groups.unique().tolist())
        group_codes = groups.map({label: i for i, label in enumerate(group_names)}).to_numpy(
            dtype=int
        )
        sizes = groups.value_counts().reindex(group_names).fillna(0).astype(int)
        membership = sparse.csr_matrix(
            (
                np.ones(len(group_codes), dtype=float),
                (np.arange(len(group_codes)), group_codes),
            ),
            shape=(len(group_codes), len(group_names)),
        )
        if size is None:
            sparse_matrix = tdata.to_scipy(layer)
            collapsed_sparse = sparse_matrix @ membership
            if agg == "mean" and group_names:
                collapsed_sparse = collapsed_sparse.multiply(1.0 / sizes.to_numpy(dtype=float))
            elif agg == "max":
                blocks = []
                for group_index in range(len(group_names)):
                    positions = np.flatnonzero(group_codes == group_index)
                    block = sparse_matrix[:, positions]
                    maxima = np.asarray(block.max(axis=1).toarray()).ravel()
                    blocks.append(sparse.csr_matrix(maxima.reshape(-1, 1)))
                collapsed_sparse = (
                    sparse.hstack(blocks, format="csr")
                    if blocks
                    else sparse.csr_matrix((tdata.n_obs, 0), dtype=float)
                )
        else:
            collapsed_sparse = sparse.csr_matrix((tdata.n_obs, len(group_names)), dtype=float)
            for block, start, end in tdata.chunked_vars(size, layer=layer):
                matrix = block.to_scipy()
                local_codes = group_codes[start:end]
                if agg in {"sum", "mean"}:
                    local_membership = sparse.csr_matrix(
                        (
                            np.ones(end - start, dtype=float),
                            (np.arange(end - start), local_codes),
                        ),
                        shape=(end - start, len(group_names)),
                    )
                    collapsed_sparse = collapsed_sparse + matrix @ local_membership
                else:
                    local_blocks = []
                    for group_index in range(len(group_names)):
                        positions = np.flatnonzero(local_codes == group_index)
                        if positions.size:
                            maxima = np.asarray(matrix[:, positions].max(axis=1).toarray()).ravel()
                        else:
                            maxima = np.zeros(tdata.n_obs, dtype=float)
                        local_blocks.append(sparse.csr_matrix(maxima.reshape(-1, 1)))
                    if local_blocks:
                        local_max = sparse.hstack(local_blocks, format="csr")
                        # Empty positions contribute zero; taking the sparse
                        # maximum keeps this path free of a full dense table.
                        collapsed_sparse = collapsed_sparse.maximum(local_max)
            if agg == "mean" and group_names:
                collapsed_sparse = collapsed_sparse.multiply(1.0 / sizes.to_numpy(dtype=float))
        collapsed_columns = pd.Index(group_names, name="feature")
    else:
        matrix = tdata.get_matrix(layer)
        feature_names = matrix.columns
        groups = var.loc[feature_names, by].astype(str)
        if size is None:
            collapsed = matrix.T.groupby(groups, sort=True).agg(agg).T
        else:
            group_names = sorted(groups.unique().tolist())
            group_codes = groups.map({label: i for i, label in enumerate(group_names)}).to_numpy(
                dtype=int
            )
            values = np.full(
                (tdata.n_obs, len(group_names)), -np.inf if agg == "max" else 0.0, dtype=float
            )
            for block, start, end in tdata.chunked_vars(size, layer=layer):
                block_values = block.to_numpy(dtype=float, copy=False)
                local_codes = group_codes[start:end]
                for group_index in range(len(group_names)):
                    positions = np.flatnonzero(local_codes == group_index)
                    if not positions.size:
                        continue
                    selected = block_values[:, positions]
                    if agg == "sum" or agg == "mean":
                        values[:, group_index] += selected.sum(axis=1)
                    else:
                        values[:, group_index] = np.maximum(
                            values[:, group_index], selected.max(axis=1)
                        )
            if agg == "mean" and group_names:
                values /= groups.value_counts().reindex(group_names).to_numpy(dtype=float)
            collapsed = pd.DataFrame(
                values,
                index=tdata.obs_names,
                columns=pd.Index(group_names, name=groups.name),
            )
            if agg == "max":
                collapsed = collapsed.replace(-np.inf, 0.0)
        sizes = groups.value_counts().reindex(collapsed.columns).fillna(0).astype(int)
        collapsed_columns = collapsed.columns

    if min_group_size > 1:
        keep = sizes[sizes >= min_group_size].index.tolist()
        if not keep:
            raise ValidationError(
                f"No group reaches min_group_size={min_group_size}; the largest has {sizes.max()}"
            )
        if isinstance(tdata, SparseThetaData):
            keep_positions = [collapsed_columns.get_loc(label) for label in keep]
            collapsed_sparse = collapsed_sparse[:, keep_positions]
            collapsed_columns = pd.Index(keep, name="feature")
        else:
            collapsed = collapsed[keep]
            collapsed_columns = collapsed.columns
        sizes = sizes[keep]
    else:
        sizes = sizes.reindex(collapsed_columns)

    # Carry across any annotation that is constant within each collapsed group.
    feature_var = var.loc[feature_names]
    grouped_var = feature_var.groupby(groups, sort=True)
    new_var = pd.DataFrame({"n_collapsed": sizes}, index=collapsed_columns)
    new_var.index.name = "feature"
    for column in var.columns:
        if column == by:
            continue
        unique_per_group = grouped_var[column].nunique()
        constant = unique_per_group.reindex(collapsed_columns) == 1
        if constant.all():
            first = grouped_var[column].first()
            new_var[column] = first.reindex(collapsed_columns)

    result_type = SparseThetaData if isinstance(tdata, SparseThetaData) else ThetaData
    result = result_type(
        collapsed_sparse if isinstance(tdata, SparseThetaData) else collapsed,
        obs=tdata.obs.copy(),
        var=new_var,
        obs_names=tdata.obs_names if isinstance(tdata, SparseThetaData) else None,
        var_names=collapsed_columns if isinstance(tdata, SparseThetaData) else None,
        assay_type=tdata.assay_type,
        name=name or (f"{tdata.name} by {by}" if tdata.name else by),
        provenance=tdata.provenance,
    )
    contract = (
        tdata.uns.get("thetaspec_measurement")
        if layer is None
        else tdata.uns.get("layer_measurements", {}).get(layer)
    )
    if tdata.entity_type is not None and contract is None:
        raise ValidationError("selected layer lacks explicit measurement semantics")
    if contract is not None:
        set_measurement(
            result,
            entity_type=contract["entity_type"],
            measurement_type=contract["measurement_type"] if agg == "sum" else f"feature_{agg}",
            unit=contract["unit"],
        )
    result.uns["feature_collapse"] = {
        "mapping": pd.DataFrame({"source_id": feature_names, "group": groups.to_numpy()}),
        "source_metadata": detached_value(tdata.uns),
        "source_layer": layer,
        "aggregation": agg,
    }
    result.record(
        "tl.collapse_features",
        by=by,
        agg=agg,
        layer=layer,
        min_group_size=min_group_size,
        chunk_size=int(size) if size is not None else None,
        notes=f"{tdata.n_vars} feature(s) -> {result.n_vars} group(s)",
    )
    _logger.info(
        "collapse_features: %d feature(s) -> %d %s group(s)", tdata.n_vars, result.n_vars, by
    )
    return result
