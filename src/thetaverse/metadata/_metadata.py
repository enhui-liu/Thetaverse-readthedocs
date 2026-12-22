"""Contracts shared by public-resource importers and catalogue analyses."""

from __future__ import annotations

import re
from collections.abc import Mapping, Sequence

import numpy as np
import pandas as pd

from ..core.exceptions import ValidationError

GCMETA_COLUMNS = {
    "mag": "genome_id",
    "catalogue_group": "catalogue_group",
    "catalogue_name": "catalogue_name",
    "biosample": "biosample",
    "catalogue_otu_id": "catalogue_species_cluster",
    "catalogue_otu_status": "catalogue_cluster_status",
    "total_otu_id": "global_species_cluster",
    "total_otu_status": "global_cluster_status",
    "gtdb_taxonomy": "gtdb_taxonomy",
    "completeness": "completeness",
    "contamination": "contamination",
    "genome_size": "genome_size",
    "n50": "n50",
    "gc_content": "gc_content",
    "no_of_scaffolds": "n_scaffolds",
}


def _column_key(value: object) -> str:
    return re.sub(r"[^a-z0-9]+", "_", str(value).strip().lower()).strip("_")


def _identifiers(values: pd.Series, label: str) -> pd.Series:
    if values.isna().any():
        raise ValidationError(f"{label} contains missing identifiers")
    result = values.astype(str).str.strip()
    if result.eq("").any():
        raise ValidationError(f"{label} contains empty identifiers")
    return result


def normalize_gcmeta(
    metadata: pd.DataFrame, *, column_map: Mapping[str, str] | None = None
) -> pd.DataFrame:
    """Normalize documented gcMeta export headers without inventing values.

    Local ``Catalogue_OTU_id`` and global ``Total_OTU_id`` remain different
    columns. A repeated genome in different catalogues is valid here; the
    catalogue object validates its shared genome attributes separately.
    Unknown columns are retained. Percentage fields stay in their source units.
    """
    if not isinstance(metadata, pd.DataFrame) or metadata.columns.has_duplicates:
        raise ValidationError("metadata must be a DataFrame with unique columns")
    explicit = dict(column_map or {})
    unknown = set(explicit) - set(metadata.columns)
    if unknown:
        raise ValidationError(f"column_map names absent source columns: {sorted(unknown)}")
    rename = {
        col: explicit.get(col, GCMETA_COLUMNS.get(_column_key(col), col))
        for col in metadata.columns
    }
    if len(set(rename.values())) != len(rename):
        raise ValidationError("multiple metadata columns map to the same canonical column")
    result = metadata.rename(columns=rename).copy()
    required = {"genome_id", "catalogue_name"}
    if missing := required - set(result):
        raise ValidationError(f"gcMeta metadata is missing columns: {sorted(missing)}")
    for col in required:
        result[col] = _identifiers(result[col], col)
    for col in ("global_species_cluster", "catalogue_species_cluster", "biosample"):
        if col in result:
            result[col] = result[col].astype("string").str.strip().replace("", pd.NA)
    for col in ("completeness", "contamination", "genome_size", "n50", "n_scaffolds"):
        if col not in result:
            continue
        raw = result[col]
        values = pd.to_numeric(raw, errors="coerce")
        if (raw.notna() & raw.astype(str).str.strip().ne("") & values.isna()).any():
            raise ValidationError(f"{col} contains nonnumeric values")
        finite = values.dropna().to_numpy(dtype=float)
        if not np.isfinite(finite).all() or (finite < 0).any():
            raise ValidationError(f"{col} must contain finite nonnegative values")
        if col in {"completeness", "contamination"} and (finite > 100).any():
            raise ValidationError(f"{col} must be in percent, between 0 and 100")
        if col in {"genome_size", "n50", "n_scaffolds"} and (finite != np.floor(finite)).any():
            raise ValidationError(f"{col} must contain integer values")
        result[col] = values
    result.attrs["gcmeta_column_map"] = rename
    return result


def align_metadata(
    metadata: pd.DataFrame,
    ids: Sequence[str],
    *,
    id_column: str | None = None,
    mapping: Mapping[str, str] | None = None,
) -> pd.DataFrame:
    """Align actual observation IDs to metadata; unknown IDs fail, never zero-fill.

    ``mapping`` maps each analysis ID to a metadata ID. It must be injective
    over the requested observations; combining runs needs a separate policy.
    Extra metadata rows are allowed because assays can cover different subsets.
    """
    frame = metadata.copy()
    if id_column is not None:
        if id_column not in frame:
            raise ValidationError(f"missing metadata ID column {id_column!r}")
        frame = frame.set_index(id_column, drop=False)
    keys = _identifiers(pd.Series(frame.index), "metadata index")
    if keys.duplicated().any():
        raise ValidationError("metadata identifiers must be unique after string conversion")
    frame.index = keys.tolist()
    wanted = _identifiers(pd.Series(list(ids), dtype=object), "observation IDs").tolist()
    if len(wanted) != len(set(wanted)):
        raise ValidationError("observation IDs must be unique")
    mapped = [str(mapping.get(k, k)) if mapping is not None else k for k in wanted]
    if len(mapped) != len(set(mapped)):
        raise ValidationError("ID mapping is not injective; aggregate runs explicitly")
    if missing := set(mapped) - set(frame.index):
        raise ValidationError(f"observations missing from metadata: {sorted(missing)[:10]}")
    result = frame.loc[mapped].copy()
    result.index = pd.Index(wanted, name="observation_id")
    result.attrs["metadata_id_mapping"] = dict(zip(wanted, mapped))
    return result


def validate_environment(metadata: pd.DataFrame, *, units: Mapping[str, str]) -> pd.DataFrame:
    """Validate explicitly measured covariates and return their coverage summary.

    Recognized units are pH (``pH``), temperature (``degC``), salinity
    (``g/L`` or ``PSU``), and pressure (``MPa``). No conversions or label-based
    imputations are performed. Missing measurements remain missing.
    """
    supported = {"pH", "degC", "g/L", "PSU", "MPa"}
    rows = []
    for column, unit in units.items():
        if column not in metadata or unit not in supported:
            raise ValidationError(
                f"missing environmental column or unsupported unit: {column}/{unit}"
            )
        raw = metadata[column]
        numeric = pd.to_numeric(raw, errors="coerce")
        if (raw.notna() & numeric.isna()).any():
            raise ValidationError(f"environmental column {column!r} contains nonnumeric values")
        values = numeric.dropna().to_numpy(dtype=float)
        if not np.isfinite(values).all():
            raise ValidationError(f"{column} contains infinite values")
        if unit in {"g/L", "PSU", "MPa"} and (values < 0).any():
            raise ValidationError(f"{column} cannot be negative in {unit}")
        if unit == "degC" and (values < -273.15).any():
            raise ValidationError(f"{column} is below absolute zero")
        rows.append(
            {
                "column": column,
                "unit": unit,
                "measured": len(values),
                "missing": int(numeric.isna().sum()),
            }
        )
    return pd.DataFrame(rows, columns=["column", "unit", "measured", "missing"])
