"""Explicit feature-to-function aggregation for metagenomic profiles.

Functional annotations are usually many-to-one (genes or KOs to pathways,
modules, COGs or CAZy families).  This module keeps that mapping explicit and
returns an ordinary :class:`~thetaverse.core.ThetaData`, so the collapsed
profile can immediately use the normal ``pp`` / ``pl`` layers and the analysis
task namespaces.
"""

from __future__ import annotations

import hashlib
import json
from collections.abc import Mapping
from typing import Any, Literal

import numpy as np
import pandas as pd

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.logging import get_logger
from ..core.thetadata import SparseThetaData, ThetaData

__all__ = ["functional_profile"]

_logger = get_logger(__name__)
FunctionalAggregation = Literal["sum", "mean", "max"]
UnmappedPolicy = Literal["error", "drop", "unassigned"]


def _mapping_table(
    mapping: Mapping[str, str] | pd.Series | pd.DataFrame,
    *,
    feature_col: str,
    category_col: str,
) -> pd.DataFrame:
    """Normalise a user mapping to unique ``feature``/``category`` columns."""
    if isinstance(mapping, pd.Series):
        table = mapping.rename(category_col).to_frame()
        table.index.name = feature_col
        table = table.reset_index()
    elif isinstance(mapping, pd.DataFrame):
        table = mapping.copy()
        if feature_col in table.columns:
            if category_col not in table.columns:
                raise ValidationError(
                    f"mapping DataFrame is missing category column {category_col!r}; "
                    f"available: {list(table.columns)}"
                )
            table = table.loc[:, [feature_col, category_col]]
        elif category_col in table.columns:
            # An indexed mapping is convenient for mapping files read with
            # index_col=0; make the implicit feature key explicit.
            table = table.loc[:, [category_col]].copy()
            table.insert(0, feature_col, table.index)
            table = table.reset_index(drop=True)
        else:
            raise ValidationError(
                f"mapping DataFrame needs {feature_col!r} and {category_col!r} columns "
                f"(or an index plus {category_col!r}); available: {list(table.columns)}"
            )
    elif isinstance(mapping, Mapping):
        table = pd.DataFrame(
            {
                feature_col: list(mapping.keys()),
                category_col: list(mapping.values()),
            }
        )
    else:
        raise TypeError(
            "mapping must be a Mapping, pandas Series, or DataFrame with one "
            f"feature column ({feature_col!r}) and one category column ({category_col!r})"
        )

    if table.empty:
        raise ValidationError("functional mapping cannot be empty")
    table = table.copy()
    if (
        not table[feature_col].map(pd.api.types.is_scalar).all()
        or not table[category_col].map(pd.api.types.is_scalar).all()
    ):
        raise ValidationError("functional mapping feature/category labels must be scalar values")
    if table[feature_col].isna().any() or table[category_col].isna().any():
        raise ValidationError("functional mapping cannot contain missing feature/category labels")
    table[feature_col] = table[feature_col].astype(str).str.strip()
    table[category_col] = table[category_col].astype(str).str.strip()
    if (table[feature_col] == "").any() or (table[category_col] == "").any():
        raise ValidationError("functional mapping cannot contain empty feature/category labels")
    duplicate = table[feature_col].duplicated(keep=False)
    if duplicate.any():
        values = table.loc[duplicate, feature_col].drop_duplicates().tolist()[:5]
        raise ValidationError(
            "each source feature must map to exactly one functional category; "
            f"duplicate mapping(s): {values}"
        )
    return table


def _functional_profile_chunked(
    tdata: ThetaData,
    mapping: Mapping[str, str] | pd.Series | pd.DataFrame,
    *,
    feature_col: str,
    category_col: str,
    layer: str | None,
    agg: FunctionalAggregation,
    unmapped: UnmappedPolicy,
    unassigned_name: str,
    min_features: int,
    key: str,
    inplace: bool,
    chunk_size: int,
) -> ThetaData:
    """Aggregate a functional mapping one feature block at a time."""
    source_features = [str(value).strip() for value in tdata.var_names]
    if not source_features or any(not value for value in source_features):
        raise ValidationError("functional profile source features must be non-empty labels")
    if len(source_features) != len(set(source_features)):
        raise ValidationError(
            "functional profile source feature labels must be unique after string conversion"
        )

    table = _mapping_table(mapping, feature_col=feature_col, category_col=category_col)
    canonical_mapping = table.sort_values([feature_col, category_col], kind="stable").to_dict(
        orient="records"
    )
    mapping_sha256 = hashlib.sha256(
        json.dumps(canonical_mapping, separators=(",", ":"), sort_keys=True).encode("utf-8")
    ).hexdigest()
    source_set = set(source_features)
    mapping_by_feature = table.set_index(feature_col)[category_col].to_dict()
    mapped_set = set(mapping_by_feature) & source_set
    unmapped_features = [feature for feature in source_features if feature not in mapped_set]
    if unmapped_features and unmapped == "error":
        raise ValidationError(
            f"{len(unmapped_features)} source feature(s) lack a functional mapping: "
            f"{unmapped_features[:5]}. Choose unmapped='drop' or 'unassigned' explicitly."
        )

    mapped_categories = [
        mapping_by_feature[feature] for feature in source_features if feature in mapped_set
    ]
    counts = (
        pd.Series(mapped_categories, dtype=str).value_counts(sort=False).sort_index().astype(int)
        if mapped_categories
        else pd.Series(dtype=int)
    )
    category_order = counts.index.tolist()
    if unmapped == "unassigned" and unmapped_features:
        if unassigned_name in category_order:
            raise ValidationError(
                f"unassigned_label {unassigned_name!r} collides with a mapped category"
            )
        category_order.append(unassigned_name)
        counts.loc[unassigned_name] = len(unmapped_features)

    arrays = {category: np.zeros(tdata.n_obs, dtype=float) for category in category_order}
    integer_input: bool | None = None
    for block, start, end in tdata.chunked_vars(chunk_size, layer=layer):
        if isinstance(tdata, SparseThetaData):
            values = block.to_scipy()
            block_is_integer = bool(np.issubdtype(values.dtype, np.integer))
            if values.data.size and not np.isfinite(values.data).all():
                raise ValidationError("functional profile matrix must contain only finite values")
            if values.data.size and (values.data < 0).any():
                raise ValidationError("functional profile matrix must be non-negative")
        else:
            block_is_integer = all(pd.api.types.is_integer_dtype(dtype) for dtype in block.dtypes)
            numeric = block.apply(pd.to_numeric, errors="coerce")
            values = numeric.to_numpy(dtype=float, copy=False)
            if not np.isfinite(values).all():
                raise ValidationError("functional profile matrix must contain only finite values")
            if (values < 0).any():
                raise ValidationError("functional profile matrix must be non-negative")
        integer_input = (
            block_is_integer if integer_input is None else integer_input and block_is_integer
        )

        local_features = source_features[start:end]
        local_categories = [mapping_by_feature.get(feature) for feature in local_features]
        if unmapped == "unassigned" and unmapped_features:
            local_categories = [
                category if category is not None else unassigned_name
                for category in local_categories
            ]
        for category in category_order:
            positions = np.asarray(
                [index for index, value in enumerate(local_categories) if value == category],
                dtype=int,
            )
            if not positions.size:
                continue
            if isinstance(values, np.ndarray):
                selected = values[:, positions]
                if category == unassigned_name and unmapped == "unassigned":
                    arrays[category] += selected.sum(axis=1)
                elif agg == "max":
                    arrays[category] = np.maximum(arrays[category], selected.max(axis=1))
                else:
                    arrays[category] += selected.sum(axis=1)
            else:
                selected = values[:, positions]
                sums = np.asarray(selected.sum(axis=1)).ravel()
                if category == unassigned_name and unmapped == "unassigned":
                    arrays[category] += sums
                elif agg == "max":
                    arrays[category] = np.maximum(
                        arrays[category], np.asarray(selected.max(axis=1).toarray()).ravel()
                    )
                else:
                    arrays[category] += sums

    if agg == "mean":
        for category in category_order:
            if category != unassigned_name or unmapped != "unassigned":
                arrays[category] /= float(counts.loc[category])

    source_labels: dict[str, str] = dict.fromkeys(category_order, "")
    for feature in source_features:
        category = mapping_by_feature.get(feature)
        if category is None and unmapped == "unassigned" and unmapped_features:
            category = unassigned_name
        if category in source_labels:
            source_labels[category] += f",{feature}" if source_labels[category] else feature

    if not category_order:
        raise ValidationError("functional mapping produced no mapped source features")
    keep_categories = counts.index[counts >= min_features].tolist()
    if not keep_categories:
        raise ValidationError(
            f"No functional category reaches min_features={min_features}; "
            f"largest category has {int(counts.max()) if not counts.empty else 0} source feature(s)"
        )
    collapsed = pd.DataFrame(
        {category: arrays[category] for category in keep_categories},
        index=tdata.obs_names,
    )
    if agg in {"sum", "max"} and integer_input:
        collapsed = collapsed.astype(int)
    collapsed.columns = pd.Index(keep_categories, name=category_col)
    counts = counts.reindex(keep_categories).astype(int)
    var = pd.DataFrame(
        {
            category_col: collapsed.columns.astype(str),
            "n_source_features": counts.to_numpy(dtype=int),
            "source_features": [source_labels[category] for category in keep_categories],
        },
        index=collapsed.columns.astype(str),
    )
    var.index.name = "feature"
    metadata: dict[str, Any] = {
        "category_column": category_col,
        "feature_column": feature_col,
        "layer": layer,
        "aggregation": agg,
        "unmapped_policy": unmapped,
        "unassigned_label": unassigned_name if unmapped == "unassigned" else None,
        "min_features": min_features,
        "chunk_size": chunk_size,
        "n_input_features": len(source_features),
        "n_mapping_rows": len(table),
        "mapping_sha256": mapping_sha256,
        "n_mapped_features": len(mapped_set),
        "n_unmapped_features": len(unmapped_features),
        "n_output_categories": len(keep_categories),
    }
    result = ThetaData(
        collapsed,
        obs=tdata.obs.copy(),
        var=var,
        assay_type="pathway",
        name=f"{tdata.name or 'tdata'} functional profile",
        provenance=tdata.provenance,
        uns={key: metadata},
    )
    result.record("tl.functional_profile", **metadata)
    if inplace:
        tdata.uns[f"{key}_assay"] = result
    return result


def functional_profile(
    tdata: ThetaData,
    mapping: Mapping[str, str] | pd.Series | pd.DataFrame,
    *,
    feature_col: str = "feature",
    category_col: str = "pathway",
    layer: str | None = None,
    agg: FunctionalAggregation = "sum",
    unmapped: UnmappedPolicy = "error",
    unassigned_label: str = "Unassigned",
    min_features: int = 1,
    chunk_size: int | None = None,
    key_added: str = K.FUNCTIONAL_PROFILE,
    inplace: bool = True,
) -> ThetaData:
    """Aggregate genes, KOs or families into an explicit functional profile.

    Parameters
    ----------
    tdata
        Samples-by-feature abundance table. The active matrix or ``layer``
        must be finite and non-negative.
    mapping
        A one-to-one mapping from source feature IDs to functional categories.
        It may be a Python mapping, a Series indexed by feature ID, or a
        DataFrame with ``feature_col`` and ``category_col`` columns. A source
        feature mapping to multiple categories is rejected because silently
        double-counting its abundance would be misleading.
    feature_col, category_col
        Mapping table column names. The output feature labels are categories.
    layer
        Matrix layer to aggregate; ``None`` uses ``X``.
    agg
        ``"sum"`` for abundance/pathway reconstruction, or ``"mean"`` /
        ``"max"`` for score-like annotations.
    unmapped
        How source features absent from the mapping are handled. ``"error"``
        (default) prevents silent loss; ``"drop"`` removes them explicitly;
        ``"unassigned"`` places their combined abundance in
        ``unassigned_label``.
    unassigned_label
        Category used by the ``"unassigned"`` policy.
    min_features
        Keep only categories containing at least this many mapped source
        features. Filtering is explicit and recorded in the output metadata.
    chunk_size
        Optional maximum number of source features processed per block. Set
        this for bounded-memory aggregation of wide dense or CSR assays.
    key_added
        Metadata key under which the transformation contract is stored in the
        returned object. With ``inplace=True``, the result is also attached to
        the source object under ``uns[key_added + "_assay"]``.
    inplace
        Attach the returned functional assay to the source object's ``uns``.

    Returns
    -------
    ThetaData
        Samples-by-category functional abundance profile with source-feature
        counts and labels in ``var``. It uses ``assay_type="pathway"`` and
        can be passed directly to relative-abundance, differential-abundance,
        ordination and plotting functions.

    Raises
    ------
    ValidationError
        If the mapping is ambiguous, values are non-finite/negative, a source
        feature is unmapped under ``"error"``, or no category survives.

    Examples
    --------
    >>> import pandas as pd
    >>> from thetaverse.core import ThetaData
    >>> from thetaverse.enzyme import functional_profile
    >>> counts = ThetaData(pd.DataFrame([[2, 3, 5]], columns=["g1", "g2", "g3"], index=["s1"]))
    >>> pathways = functional_profile(counts, {"g1": "carbon", "g2": "carbon", "g3": "nitrogen"}, inplace=False)
    >>> pathways.X.loc["s1", "carbon"]
    5
    """
    if not isinstance(tdata, ThetaData):
        raise ValidationError("functional_profile requires a ThetaData")
    if agg not in {"sum", "mean", "max"}:
        raise ValidationError("agg must be 'sum', 'mean' or 'max'")
    if unmapped not in {"error", "drop", "unassigned"}:
        raise ValidationError("unmapped must be 'error', 'drop' or 'unassigned'")
    if isinstance(min_features, bool):
        raise ValidationError("min_features must be a positive integer")
    try:
        integer_min_features = int(min_features)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValidationError("min_features must be a positive integer") from exc
    if integer_min_features != min_features or integer_min_features < 1:
        raise ValidationError("min_features must be a positive integer")
    min_features = integer_min_features
    key = str(key_added).strip()
    if not key:
        raise ValidationError("key_added cannot be empty")
    unassigned_name = str(unassigned_label).strip()
    if unmapped == "unassigned" and not unassigned_name:
        raise ValidationError("unassigned_label cannot be empty when unmapped='unassigned'")

    size = None if chunk_size is None else ThetaData._validate_chunk_size(chunk_size)
    if size is not None:
        return _functional_profile_chunked(
            tdata,
            mapping,
            feature_col=feature_col,
            category_col=category_col,
            layer=layer,
            agg=agg,
            unmapped=unmapped,
            unassigned_name=unassigned_name,
            min_features=min_features,
            key=key,
            inplace=inplace,
            chunk_size=size,
        )

    matrix = tdata.get_matrix(layer).copy()
    numeric = matrix.apply(pd.to_numeric, errors="coerce")
    values = numeric.to_numpy(dtype=float)
    if not np.isfinite(values).all():
        raise ValidationError("functional profile matrix must contain only finite values")
    if (values < 0).any():
        raise ValidationError("functional profile matrix must be non-negative")
    source_features = [str(value).strip() for value in matrix.columns]
    if not source_features or any(not value for value in source_features):
        raise ValidationError("functional profile source features must be non-empty labels")
    if len(source_features) != len(set(source_features)):
        raise ValidationError(
            "functional profile source feature labels must be unique after string conversion"
        )
    numeric.columns = source_features

    table = _mapping_table(mapping, feature_col=feature_col, category_col=category_col)
    canonical_mapping = table.sort_values([feature_col, category_col], kind="stable").to_dict(
        orient="records"
    )
    mapping_sha256 = hashlib.sha256(
        json.dumps(canonical_mapping, separators=(",", ":"), sort_keys=True).encode("utf-8")
    ).hexdigest()
    source_set = set(source_features)
    mapped_set = set(table[feature_col]) & source_set
    unmapped_features = [feature for feature in source_features if feature not in mapped_set]
    if unmapped_features and unmapped == "error":
        raise ValidationError(
            f"{len(unmapped_features)} source feature(s) lack a functional mapping: "
            f"{unmapped_features[:5]}. Choose unmapped='drop' or 'unassigned' explicitly."
        )
    if unmapped == "drop":
        kept = numeric.loc[:, [feature for feature in source_features if feature in mapped_set]]
        kept_categories = table.set_index(feature_col).loc[kept.columns, category_col]
    else:
        kept = numeric.loc[:, [feature for feature in source_features if feature in mapped_set]]
        kept_categories = table.set_index(feature_col).loc[kept.columns, category_col]

    groups = kept.T.groupby(kept_categories, sort=True, observed=True)
    collapsed = groups.agg(agg).T if not kept.empty else pd.DataFrame(index=numeric.index)
    counts = (
        kept_categories.value_counts(sort=False).sort_index()
        if not kept.empty
        else pd.Series(dtype=int)
    )
    source_labels = (
        kept_categories.groupby(kept_categories, sort=True, observed=True).agg(
            lambda values: ",".join(str(value) for value in values.index)
        )
        if not kept.empty
        else pd.Series(dtype=str)
    )

    if unmapped == "unassigned" and unmapped_features:
        if unassigned_name in collapsed.columns:
            raise ValidationError(
                f"unassigned_label {unassigned_name!r} collides with a mapped category"
            )
        unassigned_values = numeric.loc[:, unmapped_features].sum(axis=1)
        collapsed[unassigned_name] = unassigned_values
        counts.loc[unassigned_name] = len(unmapped_features)
        source_labels.loc[unassigned_name] = ",".join(unmapped_features)

    if collapsed.empty:
        raise ValidationError("functional mapping produced no mapped source features")
    keep_categories = counts.index[counts >= min_features].tolist()
    if not keep_categories:
        raise ValidationError(
            f"No functional category reaches min_features={min_features}; "
            f"largest category has {int(counts.max()) if not counts.empty else 0} source feature(s)"
        )
    collapsed = collapsed.loc[:, keep_categories]
    counts = counts.reindex(keep_categories).astype(int)
    source_labels = source_labels.reindex(keep_categories).fillna("").astype(str)

    var = pd.DataFrame(
        {
            category_col: collapsed.columns.astype(str),
            "n_source_features": counts.to_numpy(dtype=int),
            "source_features": source_labels.to_numpy(dtype=str),
        },
        index=collapsed.columns.astype(str),
    )
    var.index.name = "feature"
    metadata: dict[str, Any] = {
        "category_column": category_col,
        "feature_column": feature_col,
        "layer": layer,
        "aggregation": agg,
        "unmapped_policy": unmapped,
        "unassigned_label": unassigned_name if unmapped == "unassigned" else None,
        "min_features": min_features,
        "n_input_features": len(source_features),
        "n_mapping_rows": len(table),
        "mapping_sha256": mapping_sha256,
        "n_mapped_features": len(mapped_set),
        "n_unmapped_features": len(unmapped_features),
        "n_output_categories": len(keep_categories),
    }
    result = ThetaData(
        collapsed,
        obs=tdata.obs.copy(),
        var=var,
        assay_type="pathway",
        name=f"{tdata.name or 'tdata'} functional profile",
        provenance=tdata.provenance,
        uns={key: metadata},
    )
    result.record("tl.functional_profile", **metadata)
    if inplace:
        tdata.uns[f"{key}_assay"] = result
    _logger.info(
        "functional_profile: %d source feature(s) -> %d category(ies); %d unmapped",
        len(source_features),
        result.n_vars,
        len(unmapped_features),
    )
    return result
