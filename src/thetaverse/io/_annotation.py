"""Small, strict building blocks for genome-resolved evidence readers."""

from __future__ import annotations

import csv
import gzip
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

from ..core.exceptions import ValidationError


def read_evidence(path, required, *, sep="\t") -> pd.DataFrame:
    """Read a documented header; preserve identifiers such as the literal 'NA'."""
    opener = gzip.open if Path(path).suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
        first = next((line for line in handle if line.strip()), "")
    if not first:
        raise ValidationError(f"{path}: empty annotation table")
    delimiter = sep or csv.Sniffer().sniff(first, delimiters="\t,").delimiter
    header = next(csv.reader([first], delimiter=delimiter))
    if len(set(header)) != len(header):
        raise ValidationError(f"{path}: duplicate source columns")
    frame = pd.read_csv(path, sep=delimiter, dtype=str, keep_default_na=False, encoding="utf-8-sig")
    if frame.columns.has_duplicates or (set(required) - set(frame)):
        raise ValidationError(f"{path}: required unique columns are {sorted(required)}")
    for col in required:
        if frame[col].str.strip().eq("").any():
            raise ValidationError(f"{path}: empty {col!r}")
    return frame


def stamp(
    frame: pd.DataFrame,
    path,
    tool: str,
    tool_version=None,
    database_version=None,
    *,
    native=None,
    unmapped_fields=(),
):
    """Retain unknown versions as unknown and attach a bounded-memory fingerprint."""
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    frame["tool"] = tool
    frame["tool_version"] = tool_version
    frame["database_version"] = database_version
    frame.attrs["source"] = {
        "path": str(Path(path).resolve()),
        "sha256": digest.hexdigest(),
        "tool": tool,
        "tool_version": tool_version,
        "database_version": database_version,
    }
    from ..core.spec import LossReport

    report = LossReport()
    for field, value in [("tool_version", tool_version), ("database_version", database_version)]:
        if value is None:
            report.add(field, "not supplied by the native output/caller; not inferred")
    if native is not None:
        frame.attrs["native_table"] = native.to_dict(orient="split")
        for column in set(native.columns) - set(frame.columns):
            report.add(
                column,
                "native field is outside normalized evidence columns",
                disposition="retained_in_native_table",
            )
    for field in unmapped_fields:
        report.add(
            field,
            "not normalized by this reader",
            disposition="retained_as_external_reference",
            source=frame.attrs["source"],
        )
    frame.attrs["loss_report"] = report.to_dict()
    return frame


def genome_label(value: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ValidationError("supply the explicit genome_id for this single-genome output")
    return value.strip()


def numeric_coordinates(frame: pd.DataFrame, start="start", end="end", *, circular=False):
    for col in (start, end):
        values = pd.to_numeric(frame[col], errors="coerce")
        arr = values.to_numpy(dtype=float)
        if not np.isfinite(arr).all() or (arr < 0).any() or (arr != np.floor(arr)).any():
            raise ValidationError(f"{col} must contain finite nonnegative integer coordinates")
        frame[col] = values.astype("int64")
    bad = frame[start].eq(frame[end]) if circular else frame[start].ge(frame[end])
    if bad.any():
        raise ValidationError(
            "invalid coordinate interval; normalize inclusive one-base features explicitly"
        )
    return frame
