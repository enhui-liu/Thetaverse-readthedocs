"""Reader boundary contracts shared by legacy and native import paths."""

from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

from ..core.exceptions import ParserError
from ..core.spec import LossReport, set_measurement


def numeric_values(raw, *, source="input table", allow_missing=False):
    """Reject malformed, nonfinite or negative quantities without replacing them."""
    numeric = (
        raw.apply(pd.to_numeric, errors="coerce")
        if isinstance(raw, pd.DataFrame)
        else pd.to_numeric(raw, errors="coerce")
    )
    invalid = raw.notna() & numeric.isna()
    if np.asarray(invalid).any():
        raise ParserError(str(source), "non-numeric measurement value(s)")
    values = numeric.to_numpy(dtype=float)
    if np.isinf(values).any():
        raise ParserError(str(source), "measurement values must be finite")
    if not allow_missing and np.isnan(values).any():
        raise ParserError(str(source), "missing measurement value(s); zero must be explicit")
    if (values < 0).any():
        raise ParserError(str(source), "measurement values must be non-negative")
    return numeric.astype(float)


def observation_entity(column):
    """Infer only documented row labels; caller overrides remain authoritative."""
    return (
        "MAG"
        if str(column).strip().lower()
        in {"bin", "genome", "user_genome", "mag", "genome_id", "bin_id"}
        else "Sample"
    )


def stamp_assay(
    data,
    *,
    entity_type="Sample",
    measurement_type="reported_quantity",
    unit="unknown",
    tool=None,
    tool_version=None,
    database_version=None,
    sources=(),
):
    """Attach explicit semantics and report unknown metadata rather than inventing it.

    ``unknown`` is a sentinel, never an inferred biological unit. Callers must
    resolve the loss report before treating such measurements as comparable.
    """
    set_measurement(data, entity_type=entity_type, measurement_type=measurement_type, unit=unit)
    maximum = 100.0 if unit == "percent" else 1.0 if unit == "fraction" else None
    if maximum is not None:
        values = (
            data.X.to_scipy().data if hasattr(data.X, "to_scipy") else data.X.to_numpy(dtype=float)
        )
        if (values > maximum).any():
            raise ParserError("reader contract", f"values exceed the declared {unit} range")
    report = LossReport.from_dict(data.uns.get("loss_report"))
    supplied = {
        field
        for field, value in (
            ("unit", unit),
            ("tool_version", tool_version),
            ("database_version", database_version),
        )
        if value is not None and value != "unknown"
    }
    report.issues = [
        issue
        for issue in report.issues
        if not (
            issue.get("field") in supplied
            and issue.get("reason") == "not supplied by native output or caller; not inferred"
        )
    ]
    for field, value in (
        ("unit", unit),
        ("tool_version", tool_version),
        ("database_version", database_version),
    ):
        if value is None or value == "unknown":
            report.add(field, "not supplied by native output or caller; not inferred")
    records = []
    for source in sources:
        path = Path(source).expanduser()
        digest = hashlib.sha256()
        with path.open("rb") as handle:
            for block in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(block)
        records.append({"path": str(path.resolve()), "sha256": digest.hexdigest()})
    data.uns["reader_contract"] = {
        "tool": tool,
        "tool_version": tool_version,
        "database_version": database_version,
        "sources": records,
    }
    data.uns["loss_report"] = report.to_dict()
    return data
