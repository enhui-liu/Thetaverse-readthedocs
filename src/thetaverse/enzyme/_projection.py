"""Explicit sparse-capable many-to-many annotation projection."""

import hashlib

import numpy as np
import pandas as pd
from scipy import sparse

from ..core import SparseThetaData, ThetaData
from ..core.exceptions import ValidationError


def project_annotations(
    data: ThetaData,
    mapping: pd.DataFrame,
    *,
    input_unit: str,
    output_unit: str,
    source_col: str = "source_id",
    feature_col: str = "feature_id",
    weight_col: str = "weight",
    allocation: str = "weighted",
    unmapped: str = "error",
    layer: str | None = None,
    assay_type: str = "feature",
) -> ThetaData:
    """Compute A(observations × source entities) @ B(entities × annotations).

    ``weighted`` retains explicit nonnegative weights, including gene copies.
    ``fractional`` normalizes each source entity's weights to sum to one. Output
    units must be declared: MAG TPM × gene copies is not automatically gene TPM.
    One source may have many features; duplicate source/feature pairs are refused
    until the caller resolves evidence duplication or supplies an aggregate weight.

    Sparse input stays sparse. Source observations and their provenance are
    retained, while source-feature metadata/embeddings are not mislabelled as
    annotation features. This function does not infer physical carrier links.
    """
    if not all(isinstance(x, str) and x.strip() for x in (input_unit, output_unit)):
        raise ValidationError("declare nonempty input_unit and output_unit")
    if allocation not in {"weighted", "fractional"} or unmapped not in {"error", "drop"}:
        raise ValidationError("invalid annotation allocation or unmapped policy")
    required = [source_col, feature_col, weight_col]
    if (
        not isinstance(mapping, pd.DataFrame)
        or mapping.columns.has_duplicates
        or not set(required) <= set(mapping)
    ):
        raise ValidationError(f"mapping needs unique columns {required}")
    table = mapping[required].copy()
    if table.empty or table.isna().any().any():
        raise ValidationError("annotation mapping is empty or contains missing values")
    for col in (source_col, feature_col):
        table[col] = table[col].astype(str).str.strip()
        if table[col].eq("").any():
            raise ValidationError("annotation identifiers cannot be empty")
    if table.duplicated([source_col, feature_col]).any():
        raise ValidationError(
            "duplicate source/annotation pairs; resolve evidence before projection"
        )
    table[weight_col] = pd.to_numeric(table[weight_col], errors="coerce")
    values = table[weight_col].to_numpy(dtype=float)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValidationError("annotation weights must be finite and nonnegative")
    sources = pd.Index(data.var.index.astype(str))
    if sources.has_duplicates:
        raise ValidationError("source IDs are not unique after string conversion")
    if unknown := set(table[source_col]) - set(sources):
        raise ValidationError(f"mapping refers to unknown source entities: {sorted(unknown)[:10]}")
    mapped = set(table.loc[table[weight_col] > 0, source_col])
    absent = set(sources) - mapped
    if absent and unmapped == "error":
        raise ValidationError(f"unmapped source entities: {sorted(absent)[:10]}")
    declaration = (
        data.uns.get("thetaspec_measurement", data.uns.get("measurement", {}))
        if layer is None
        else data.uns.get("layer_measurements", {}).get(layer, {})
    )
    declared = declaration.get("unit")
    if declared is not None and declared != input_unit:
        raise ValidationError(f"input unit disagrees with source measurement: {declared!r}")
    original = table.copy()
    if allocation == "fractional":
        totals = table.groupby(source_col)[weight_col].transform("sum")
        if totals.eq(0).any():
            raise ValidationError("fractional allocation cannot normalize zero total weight")
        table[weight_col] /= totals
    features = pd.Index(sorted(table[feature_col].unique()), name="feature_id")
    weights = sparse.csr_matrix(
        (
            table[weight_col].to_numpy(),
            (sources.get_indexer(table[source_col]), features.get_indexer(table[feature_col])),
        ),
        shape=(len(sources), len(features)),
    )
    if isinstance(data, SparseThetaData):
        matrix = data.to_scipy(layer)
        observed = matrix.data
    else:
        matrix = (data.X if layer is None else data.layers[layer]).to_numpy(dtype=float)
        observed = matrix
    if not np.isfinite(observed).all() or (observed < 0).any():
        raise ValidationError("projection input must be finite and nonnegative")
    projected = matrix @ weights
    var = pd.DataFrame(index=features)
    result: SparseThetaData | ThetaData
    if sparse.issparse(projected):
        result = SparseThetaData(
            projected,
            obs=data.obs.copy(),
            var=var,
            obs_names=data.obs.index,
            var_names=features,
            assay_type=assay_type,
            provenance=data.provenance,
        )
    else:
        result = ThetaData(
            pd.DataFrame(projected, index=data.obs.index, columns=features),
            obs=data.obs.copy(),
            var=var,
            assay_type=assay_type,
            provenance=data.provenance,
        )
    mapping_hash = hashlib.sha256(
        pd.util.hash_pandas_object(original, index=True).values.tobytes()
    ).hexdigest()
    result.uns["measurement"] = {
        "kind": "weighted_annotation_projection",
        "unit": output_unit,
        "input_unit": input_unit,
        "allocation": allocation,
    }
    if data.entity_type is not None:
        from ..core.spec import set_measurement

        set_measurement(
            result,
            entity_type=data.entity_type,
            measurement_type="weighted_annotation_projection",
            unit=output_unit,
        )
    result.uns["annotation_projection"] = {
        "mapping": original,
        "mapping_sha256": mapping_hash,
        "source_col": source_col,
        "feature_col": feature_col,
        "weight_col": weight_col,
        "unmapped_sources": sorted(absent),
        "source_measurement": declaration.copy(),
        "mapping_metadata": mapping.attrs.copy(),
        "unmapped_mass": pd.Series(
            np.asarray(
                matrix[:, [i for i, source in enumerate(sources) if source in absent]].sum(axis=1)
            ).ravel(),
            index=data.obs.index,
            name="unmapped_mass",
        ),
        "unmapped_mass_unit": input_unit,
    }
    result.record(
        "function.project_annotations",
        input_unit=input_unit,
        output_unit=output_unit,
        allocation=allocation,
        unmapped=unmapped,
        mapping_sha256=mapping_hash,
        n_unmapped=len(absent),
        source_layer=layer,
    )
    return result
