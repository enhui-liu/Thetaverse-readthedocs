"""Frozen ThetaSpec 1.0 contracts with registered draft migrations."""

from __future__ import annotations

import copy
from dataclasses import asdict, dataclass, field
from typing import Any

import pandas as pd

from .exceptions import ValidationError

THETASPEC_VERSION = "1.0"
ENTITY_TYPES = frozenset(
    {
        "Sample",
        "Assembly",
        "Contig",
        "GeneLocus",
        "MAG",
        "TaxonConcept",
        "FunctionConcept",
        "ARGLocus",
        "ARGConcept",
        "MGERegion",
        "MGEType",
        "CAZymeLocus",
        "HostCandidate",
        "Catalogue",
    }
)
RELATION_STATUS = frozenset(
    {"observed", "imported_prediction", "inferred_membership", "mapped", "conflicting", "unknown"}
)
EVIDENCE_TYPES = frozenset(
    {
        "same_contig",
        "same_mag",
        "co_abundance",
        "external_host_prediction",
        "long_read",
        "hi_c",
        "coordinate_overlap",
        "binning",
        "sequence_annotation",
        "taxonomic_assignment",
        "imported_metadata",
    }
)


def identifier(value: Any, field_name: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ValidationError(f"{field_name} must be an explicit nonempty string")
    return value.strip()


@dataclass
class LossReport:
    """Machine-readable omissions/ambiguities; no missing value is a negative."""

    issues: list[dict[str, Any]] = field(default_factory=list)

    @property
    def blocking_issues(self):
        retained = {
            "retained_in_native_table",
            "preserved_in_project_table",
            "preserved_in_project_tables",
        }
        return [
            issue for issue in self.issues if issue.get("disposition", "unresolved") not in retained
        ]

    def add(self, field_name: str, reason: str, *, disposition="unresolved", **context):
        issue = {"field": field_name, "reason": reason, "disposition": disposition, **context}
        if issue not in self.issues:
            self.issues.append(issue)

    def to_dict(self):
        import copy

        return {"schema": "thetaverse.loss-report/v1", "issues": copy.deepcopy(self.issues)}

    @classmethod
    def from_dict(cls, payload):
        import copy

        return cls(copy.deepcopy((payload or {}).get("issues", [])))


@dataclass(frozen=True)
class Measurement:
    """Observation entity and measurement semantics; no implicit unit conversion."""

    entity_type: str
    measurement_type: str
    unit: str
    schema_version: str = THETASPEC_VERSION
    missing_value_semantics: str = "unmeasured_is_missing"

    def __post_init__(self):
        if self.entity_type not in ENTITY_TYPES:
            raise ValidationError(f"unknown observation entity_type {self.entity_type!r}")
        for key in ("measurement_type", "unit"):
            identifier(getattr(self, key), key)
        fixed_units = {
            "read_count": {"reads", "count", "counts", "read_count"},
            "gene_count": {"gene_copies", "copies", "count", "counts"},
            "relative_abundance": {"fraction", "percent"},
            "presence_absence": {"presence_absence", "presence", "boolean"},
            "log_ratio": {"dimensionless"},
        }
        if (
            self.measurement_type in fixed_units
            and self.unit not in fixed_units[self.measurement_type]
        ):
            raise ValidationError("measurement type and unit are incompatible")
        if self.schema_version != THETASPEC_VERSION:
            raise ValidationError(f"unsupported ThetaSpec schema {self.schema_version!r}")
        if self.missing_value_semantics != "unmeasured_is_missing":
            raise ValidationError("unmeasured data must remain missing, not negative")

    def to_dict(self):
        return asdict(self)


def set_measurement(
    data, *, entity_type=None, measurement_type=None, unit=None, schema_version=None
):
    """Declare all three required fields together; retain legacy undeclared data."""

    def record_migration(source, changes):
        history = data.uns.get("schema_migrations", [])
        if not isinstance(history, list):
            raise ValidationError(
                "schema_migrations metadata must be a list; no overwrite performed"
            )
        history = copy.deepcopy(history)
        history.append(
            {"source_schema": source, "target_schema": THETASPEC_VERSION, "changes": changes}
        )
        data.uns["schema_migrations"] = history

    previous = data.uns.get("thetaspec_measurement")
    if previous is not None and previous.get("schema_version") != THETASPEC_VERSION:
        from .migration import migrate_measurement

        data.uns["thetaspec_measurement"] = migrate_measurement(previous)
        record_migration(previous.get("schema_version"), ["compatible_draft_tag_update"])
    layers = data.uns.get("layer_measurements", {})
    if isinstance(layers, dict):
        for name, declaration in list(layers.items()):
            if not isinstance(declaration, dict) or declaration.get("schema_version") is None:
                continue
            if declaration.get("schema_version") != THETASPEC_VERSION:
                from .migration import migrate_measurement

                layers = copy.deepcopy(layers)
                layers[name] = migrate_measurement(declaration)
                data.uns["layer_measurements"] = layers
                record_migration(declaration.get("schema_version"), ["layer_measurements/" + name])
    from .migration import KNOWN_PREDECESSORS

    if schema_version in KNOWN_PREDECESSORS:
        from .migration import migrate_measurement

        record_migration(schema_version, ["explicit_legacy_declaration"])
        schema_version = migrate_measurement({"schema_version": schema_version})["schema_version"]
    values = (entity_type, measurement_type, unit)
    if all(v is None for v in values):
        if schema_version is not None:
            raise ValidationError("schema_version alone does not declare measurement semantics")
        return
    if any(v is None for v in values):
        raise ValidationError("declare entity_type, measurement_type and unit together")
    contract = Measurement(*values, schema_version=schema_version or THETASPEC_VERSION).to_dict()
    previous = data.uns.get("thetaspec_measurement")
    if previous is not None and previous != contract:
        raise ValidationError("measurement declaration conflicts with existing ThetaSpec semantics")
    data.uns["thetaspec_measurement"] = contract


def validate_measurement(data) -> LossReport:
    report = LossReport()
    declared = data.uns.get("thetaspec_measurement")
    if not declared:
        report.add("measurement", "legacy assay has no explicit entity/type/unit contract")
    else:
        Measurement(**declared)
        if declared.get("unit") == "unknown":
            report.add("unit", "reader measurement unit remains unknown")
    if "reader_contract" in data.uns:
        for issue in LossReport.from_dict(data.uns.get("loss_report")).issues:
            if issue not in report.issues:
                report.issues.append(issue)
    return report


def table(frame, required, label):
    if frame is None:
        return pd.DataFrame(columns=required)
    if not isinstance(frame, pd.DataFrame) or frame.columns.has_duplicates:
        raise ValidationError(f"{label} must be a DataFrame with unique columns")
    if missing := set(required) - set(frame):
        raise ValidationError(f"{label}: missing columns {sorted(missing)}")
    out = detached_frame(frame)
    for column in required:
        out[column] = out[column].map(lambda value, col=column: identifier(value, col))
    out = out.reset_index(drop=True)
    # One absence marker per optional object column. Serialization surfaces
    # None for missing cells while in-memory construction surfaces NaN, and a
    # strict frame comparison cannot tell them apart after a round trip.
    for position, dtype in enumerate(out.dtypes):
        if pd.api.types.is_object_dtype(dtype):
            out.isetitem(
                position,
                out.iloc[:, position].map(
                    lambda value: (
                        float("nan")
                        if value is None
                        or value is pd.NA
                        or (isinstance(value, float) and value != value)
                        else value
                    )
                ),
            )
    return out


def detached_frame(frame):
    """Detach nested unknown metadata too; pandas deep copy only copies arrays."""
    return detached_value(frame)


def detached_value(value, memo=None):
    """Recursive value copy including object cells inside nested pandas objects."""
    memo = {} if memo is None else memo
    if id(value) in memo:
        return memo[id(value)]
    if isinstance(value, pd.DataFrame):
        out = value.copy(deep=True)
        memo[id(value)] = out
        for position, dtype in enumerate(value.dtypes):
            if pd.api.types.is_object_dtype(dtype):
                out.isetitem(
                    position,
                    pd.Series(
                        [detached_value(v, memo) for v in value.iloc[:, position]],
                        index=value.index,
                        dtype=object,
                    ),
                )
        out.attrs = detached_value(value.attrs, memo)
        return out
    if isinstance(value, pd.Series):
        out = value.copy(deep=True)
        memo[id(value)] = out
        if pd.api.types.is_object_dtype(value.dtype):
            out.iloc[:] = [detached_value(v, memo) for v in value]
        out.attrs = detached_value(value.attrs, memo)
        return out
    if isinstance(value, dict):
        out = {}
        memo[id(value)] = out
        out.update((copy.deepcopy(k, memo), detached_value(v, memo)) for k, v in value.items())
        return out
    if isinstance(value, list):
        out = []
        memo[id(value)] = out
        out.extend(detached_value(v, memo) for v in value)
        return out
    if isinstance(value, tuple):
        return tuple(detached_value(v, memo) for v in value)
    return copy.deepcopy(value, memo)
