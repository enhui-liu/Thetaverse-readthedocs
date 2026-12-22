"""Reader for MetaPhlAn strain-level profiles.

This parser turns a MetaPhlAn relative-abundance profile (merged or single
sample) into a :class:`~thetaverse.core.ThetaData` object with
``assay_type="strain"``. No external binaries are required to *read* results.
The inStrain / StrainScan readers live in :mod:`thetaverse.strain`.
"""

from __future__ import annotations

import os
import re
from collections.abc import Iterator
from pathlib import Path

import numpy as np
import pandas as pd

from ..core.exceptions import ParserError, ValidationError
from ..core.ontology import normalize_assay_type
from ..core.thetadata import ThetaData
from ..io._contracts import numeric_values, stamp_assay
from ..io._shared import pick_column, resolve_tool_output

__all__ = [
    "read_metaphlan",
    "read_metaphlan_chunked",
]


def read_metaphlan(
    path: str | os.PathLike[str],
    *,
    assay_type: str = "strain",
    name: str | None = None,
    level: str | None = "t",
    sep: str = "\t",
    tool_version: str | None = None,
    database_version: str | None = None,
) -> ThetaData:
    """Read a MetaPhlAn relative-abundance profile (merged or single sample).

    Parameters
    ----------
    level
        Taxonomic level letter to keep (``k/p/c/o/f/g/s/t``). ``t__`` lines are
        strain/SGB level. ``None`` keeps every row.
    """
    file_path = Path(path).expanduser()
    if file_path.is_dir():
        file_path = resolve_tool_output(
            file_path,
            patterns=("*metaphlan*.tsv", "*profile*.tsv", "*_profile.txt"),
            label="MetaPhlAn",
        )
    blocks = list(
        read_metaphlan_chunked(
            file_path,
            chunksize=100_000,
            assay_type=assay_type,
            name=name,
            level=level,
            sep=sep,
            tool_version=tool_version,
            database_version=database_version,
        )
    )
    mat = pd.concat([block.X for block in blocks], axis=1)
    tdata = ThetaData(mat, assay_type=normalize_assay_type(assay_type), name=name or "metaphlan")
    stamp_assay(
        tdata,
        entity_type="Sample",
        measurement_type="relative_abundance",
        unit="percent",
        tool="MetaPhlAn",
        tool_version=tool_version,
        database_version=database_version,
        sources=[file_path],
    )
    tdata.record(
        "io.read_metaphlan",
        path=str(file_path),
        level=level,
        shape=list(tdata.shape),
    )
    return tdata


def read_metaphlan_chunked(
    path: str | os.PathLike[str],
    *,
    chunksize: int = 100_000,
    assay_type: str = "strain",
    name: str | None = None,
    level: str | None = "t",
    sep: str = "\t",
    tool_version: str | None = None,
    database_version: str | None = None,
) -> Iterator[ThetaData]:
    """Stream a MetaPhlAn profile as validated feature blocks.

    The input must be one merged or single-sample MetaPhlAn profile file. All
    sample columns are retained in every yielded block while rows are filtered
    by ``level`` and converted to a samples-by-clades ``ThetaData``. A
    directory is rejected because selecting one file from it would silently
    discard samples; use :func:`read_metaphlan` for directory discovery.

    Feature labels are checked across chunk boundaries and numeric values must
    be finite and non-negative. Empty level selections and malformed rows fail
    before a successful stream can be mistaken for a complete profile.
    """
    if isinstance(chunksize, bool) or not isinstance(chunksize, int) or chunksize <= 0:
        raise ValidationError("chunksize must be a positive integer")
    if level is not None and (not isinstance(level, str) or not level.strip()):
        raise ValidationError("level must be a non-empty string or None")
    source = Path(path).expanduser()
    if not source.exists():
        raise FileNotFoundError(f"MetaPhlAn profile not found: {source}")
    if not source.is_file():
        raise ValidationError(
            "read_metaphlan_chunked accepts one profile file; use read_metaphlan for a directory"
        )

    try:
        skip, columns = _profile_header(source, sep)
        reader = pd.read_csv(
            source,
            sep=sep,
            skiprows=skip,
            names=columns,
            dtype=str,
            keep_default_na=False,
            chunksize=chunksize,
        )
    except Exception as exc:
        raise ParserError(str(source), f"pandas could not stream it: {exc}") from exc

    seen_features: set[str] = set()
    yielded = False
    chunk_number = 0
    clade_col: str | None = None
    sample_cols: list[str] | None = None
    try:
        for frame in reader:
            chunk_number += 1
            if frame.empty:
                continue
            if clade_col is None:
                clade_col = pick_column(
                    frame,
                    ("clade_name", "clade", "taxonomy", "OTU", "Feature"),
                    required=True,
                    label="clade",
                )
                drop = [
                    c
                    for c in frame.columns
                    if re.search(r"tax_id|NCBI|additional_species", str(c), re.I)
                ]
                frame = frame.drop(columns=drop, errors="ignore")
                sample_cols = [str(c) for c in frame.columns if c != clade_col]
                if not sample_cols:
                    raise ParserError(str(source), "no sample abundance columns in MetaPhlAn file")
            elif clade_col not in frame:
                raise ParserError(str(source), "MetaPhlAn columns changed between chunks")

            assert clade_col is not None
            assert sample_cols is not None
            missing_samples = [column for column in sample_cols if column not in frame]
            if missing_samples:
                raise ParserError(
                    str(source),
                    f"MetaPhlAn sample columns changed between chunks: {missing_samples}",
                )
            data = frame[[clade_col, *sample_cols]]
            if level is not None:
                token = f"{level.strip()}__"
                data = data.loc[
                    data[clade_col].astype(str).str.split("|").str[-1].str.startswith(token)
                ]
            if data.empty:
                continue
            raw_labels = data[clade_col]
            if raw_labels.isna().any() or raw_labels.astype(str).str.strip().eq("").any():
                raise ParserError(str(source), "MetaPhlAn clade identifiers contain empty labels")
            labels = raw_labels.astype(str).str.strip()
            if labels.duplicated().any():
                duplicates = labels[labels.duplicated()].unique().tolist()[:5]
                raise ParserError(
                    str(source), f"duplicate MetaPhlAn clade identifiers: {duplicates}"
                )
            duplicate_features = sorted(set(labels).intersection(seen_features))
            if duplicate_features:
                raise ParserError(
                    str(source),
                    f"duplicate MetaPhlAn clade identifiers across chunks: {duplicate_features[:5]}",
                )
            seen_features.update(labels)

            raw_values = data[sample_cols]
            numeric = numeric_values(raw_values, source=source)
            invalid = raw_values.notna() & numeric.isna()
            if invalid.any().any():
                bad_columns = [str(column) for column in invalid.columns[invalid.any()]]
                raise ParserError(
                    str(source), f"non-numeric MetaPhlAn value(s) in {bad_columns[:5]}"
                )
            numeric = numeric.fillna(0.0)
            values = numeric.to_numpy(dtype=float, copy=False)
            if not np.isfinite(values).all():
                raise ParserError(str(source), "MetaPhlAn values must be finite")
            if (values < 0).any():
                raise ParserError(str(source), "MetaPhlAn values must be non-negative")
            matrix = numeric.T
            matrix.index = matrix.index.astype(str)
            matrix.columns = pd.Index(labels, name=str(clade_col))
            matrix.index.name = "sample"
            tdata = ThetaData(
                matrix,
                assay_type=normalize_assay_type(assay_type),
                name=name or "metaphlan",
            )
            stamp_assay(
                tdata,
                entity_type="Sample",
                measurement_type="relative_abundance",
                unit="percent",
                tool="MetaPhlAn",
                tool_version=tool_version,
                database_version=database_version,
                sources=[source],
            )
            tdata.record(
                "io.read_metaphlan_chunked",
                path=str(source),
                chunksize=chunksize,
                chunk=chunk_number,
                level=level,
                shape=list(tdata.shape),
            )
            yielded = True
            yield tdata
    except (ParserError, ValidationError):
        raise
    except (OSError, UnicodeError, ValueError, TypeError) as exc:
        raise ParserError(str(source), f"could not stream MetaPhlAn output: {exc}") from exc
    if not yielded:
        detail = f" at level {level!r}" if level is not None else ""
        raise ParserError(str(source), f"no MetaPhlAn rows remain after filtering{detail}")


def _profile_header(source, sep):
    """Recognize native commented clade headers as well as merged tables."""
    with source.open("r", encoding="utf-8-sig") as handle:
        for number, line in enumerate(handle):
            if not line.strip():
                continue
            header = line.lstrip("#").strip()
            if header.split(sep)[0].lower() in {
                "clade_name",
                "clade",
                "taxonomy",
                "otu",
                "feature",
            }:
                columns = header.split(sep)
                if len(set(columns)) != len(columns):
                    raise ParserError(str(source), "duplicate MetaPhlAn sample columns")
                columns = [source.stem if col == "relative_abundance" else col for col in columns]
                return number + 1, columns
            if not line.startswith("#"):
                raise ParserError(str(source), "expected MetaPhlAn clade header")
    raise ParserError(str(source), "no MetaPhlAn clade header")
