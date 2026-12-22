"""Strict readers for HUMAnN gene-family and pathway tables.

HUMAnN writes three closely related tab-separated formats: ``genefamilies``
contains gene-family abundances, while ``pathabundance`` and ``pathcoverage``
contain pathway-level values.  The first column is an identifier (``# Gene
Family`` or ``# Pathway``) and every remaining column is a sample.  This module
keeps that distinction explicit instead of treating every HUMAnN table as an
anonymous feature matrix.
"""

from __future__ import annotations

import os
from collections.abc import Iterator, Sequence
from pathlib import Path
from typing import Literal

import numpy as np
import pandas as pd

from ..core.exceptions import ParserError, ValidationError
from ..core.logging import get_logger
from ..core.thetadata import ThetaData
from ..io._contracts import numeric_values, stamp_assay
from ..io._shared import read_delimited

__all__ = ["read_humann", "read_humann_chunked"]

_logger = get_logger(__name__)

HumannTable = Literal["auto", "genefamilies", "pathabundance", "pathcoverage"]
SpecialPolicy = Literal["keep", "drop"]
StratifiedPolicy = Literal["all", "unstratified", "stratified"]

_TABLE_MARKERS: dict[str, tuple[str, ...]] = {
    "genefamilies": ("genefamilies", "gene_families", "gene-family"),
    "pathabundance": ("pathabundance", "path_abundance"),
    "pathcoverage": ("pathcoverage", "path_coverage"),
}
_SPECIAL_IDS = frozenset({"UNMAPPED", "UNINTEGRATED"})


def read_humann(
    path: str | os.PathLike[str],
    *,
    table: HumannTable = "auto",
    sample: str | None = None,
    samples: Sequence[str] | None = None,
    special: SpecialPolicy = "keep",
    stratified: StratifiedPolicy = "unstratified",
    assay_type: str | None = None,
    name: str | None = None,
    unit: str | None = None,
    tool_version: str | None = None,
    database_version: str | None = None,
) -> ThetaData:
    """Read a real HUMAnN table into a samples-by-features ``ThetaData``.

    Parameters
    ----------
    path
        A HUMAnN ``*_genefamilies.tsv``, ``*_pathabundance.tsv`` or
        ``*_pathcoverage.tsv`` file, or a directory containing per-sample
        files. ``.tsv.gz`` is read transparently.
    table
        Select the table kind explicitly, or infer it from the first-column
        header and filename. ``"auto"`` refuses a directory containing more
        than one kind, preventing a gene-family table from being mistaken for
        a pathway assay.
    sample
        Override the sample name for a single-column file. A merged table with
        multiple sample columns cannot be combined with this argument.
    samples
        Complete sample order. Samples absent from the files are represented
        by all-zero rows, preserving the distinction between screened and
        missing samples.
    special
        Keep (default) or explicitly drop HUMAnN's ``UNMAPPED`` and
        ``UNINTEGRATED`` rows. The choice and number dropped are recorded in
        provenance.
    stratified
        ``"unstratified"`` (default) keeps base features and avoids counting a
        feature again through organism-stratified rows. ``"stratified"`` keeps
        only rows containing ``|``; ``"all"`` keeps both forms.
    assay_type, name
        Metadata for the returned assay. The default assay is ``"gene"`` for
        gene families and ``"pathway"`` for pathway tables.
    unit
        Explicit abundance unit, such as RPK or CPM. Missing abundance units
        remain unknown and are reported; pathway coverage is a fraction.
    tool_version, database_version
        Caller-supplied source versions. Missing versions are reported rather
        than guessed from the current environment.

    Returns
    -------
    ThetaData
        Numeric, non-negative HUMAnN values with sample rows and feature
        columns. ``var`` includes ``is_special`` and ``is_stratified`` flags.

    Raises
    ------
    FileNotFoundError
        If the path or a directory search has no matching files.
    ParserError
        If headers, values, duplicate rows or feature labels are malformed.
    ValidationError
        If a policy or table kind is unknown.
    """
    _validate_options(table=table, special=special, stratified=stratified)
    source = Path(path).expanduser()
    files = _resolve_files(source, table)

    inferred = [_infer_table_kind(file) for file in files]
    kinds = {kind for kind in inferred if kind is not None}
    if table == "auto":
        if len(kinds) != 1:
            detail = ", ".join(
                f"{file.name}: {kind or 'unknown'}" for file, kind in zip(files, inferred)
            )
            raise ParserError(
                str(source), f"could not infer one HUMAnN table kind ({detail}); pass table="
            )
        kind = next(iter(kinds))
    else:
        kind = table
        mismatched = [
            file.name for file, detected in zip(files, inferred) if detected and detected != kind
        ]
        if mismatched:
            raise ParserError(
                str(source),
                f"table={kind!r} does not match HUMAnN file(s): {mismatched[:5]}",
            )

    frames: list[pd.DataFrame] = []
    dropped_special = 0
    dropped_stratified = 0
    for file in files:
        frame, file_special, file_stratified = _read_file(
            file,
            kind=kind,
            sample=sample,
            special=special,
            stratified=stratified,
        )
        dropped_special += file_special
        dropped_stratified += file_stratified
        if not frame.empty:
            frames.append(frame)

    if not frames:
        raise ParserError(str(source), "no HUMAnN feature rows remain after filtering")

    long = pd.concat(frames, ignore_index=True)
    duplicate = long.duplicated(["sample", "feature"], keep=False)
    if duplicate.any():
        examples = long.loc[duplicate, ["sample", "feature"]].drop_duplicates().head(5)
        pairs = [f"{row.sample!r}/{row.feature!r}" for row in examples.itertuples()]
        raise ParserError(str(source), f"duplicate sample/feature rows: {pairs}")

    feature_order = list(dict.fromkeys(long["feature"].astype(str)))
    matrix = long.pivot(index="sample", columns="feature", values="value").fillna(0.0)
    matrix = matrix.reindex(columns=feature_order)
    matrix = matrix.astype(float)
    matrix.index = matrix.index.astype(str)
    matrix.columns = matrix.columns.astype(str)
    matrix.index.name = "sample"
    matrix.columns.name = "feature"

    if samples is not None:
        wanted = [str(item) for item in samples]
        if len(set(wanted)) != len(wanted):
            raise ValidationError("samples contains duplicate sample names")
        matrix = matrix.reindex(wanted, fill_value=0.0)

    feature_labels = pd.Index(matrix.columns)
    bases = feature_labels.to_series(index=feature_labels).str.split("|", n=1).str[0]
    var = pd.DataFrame(
        {
            "is_special": bases.str.upper().isin(_SPECIAL_IDS).to_numpy(),
            "is_stratified": feature_labels.to_series(index=feature_labels)
            .str.contains("|", regex=False)
            .to_numpy(),
            "table": kind,
        },
        index=feature_labels,
    )

    resolved_assay = assay_type or ("gene" if kind == "genefamilies" else "pathway")
    resolved_name = (
        name
        or {
            "genefamilies": "HUMAnN gene families",
            "pathabundance": "HUMAnN pathway abundance",
            "pathcoverage": "HUMAnN pathway coverage",
        }[kind]
    )
    tdata = ThetaData(matrix, var=var, assay_type=resolved_assay, name=resolved_name)
    stamp_assay(
        tdata,
        measurement_type="pathway_coverage" if kind == "pathcoverage" else "abundance",
        unit=unit or ("fraction" if kind == "pathcoverage" else "unknown"),
        tool="HUMAnN",
        tool_version=tool_version,
        database_version=database_version,
        sources=files,
    )
    # Preserve the measurement's units without calling abundance values counts.
    tdata.layers["coverage" if kind == "pathcoverage" else "abundance"] = tdata.X.copy()
    tdata.record(
        "io.read_humann",
        inputs=[str(file) for file in files],
        table=kind,
        special=special,
        stratified=stratified,
        dropped_special=dropped_special,
        dropped_stratified=dropped_stratified,
        n_samples=tdata.n_obs,
        n_features=tdata.n_vars,
    )
    _logger.info(
        "humann %s: %d sample(s) x %d feature(s); dropped %d special and %d stratified row(s)",
        kind,
        tdata.n_obs,
        tdata.n_vars,
        dropped_special,
        dropped_stratified,
    )
    return tdata


def read_humann_chunked(
    path: str | os.PathLike[str],
    *,
    chunksize: int = 100_000,
    table: HumannTable = "auto",
    sample: str | None = None,
    samples: Sequence[str] | None = None,
    special: SpecialPolicy = "keep",
    stratified: StratifiedPolicy = "unstratified",
    assay_type: str | None = None,
    name: str | None = None,
    unit: str | None = None,
    tool_version: str | None = None,
    database_version: str | None = None,
) -> Iterator[ThetaData]:
    """Stream one merged HUMAnN table as feature-partitioned ``ThetaData`` blocks.

    This is the bounded-memory ingestion boundary for very large joined
    ``*_genefamilies.tsv``, ``*_pathabundance.tsv`` and ``*_pathcoverage.tsv``
    files. Each yielded object contains all sample rows and one disjoint block
    of feature columns; concatenate the blocks only when a complete matrix is
    actually needed. A directory of per-sample files is intentionally rejected
    because independently chunking those files cannot guarantee a shared
    feature axis without materialising a merge.

    The same validation and filtering policies as :func:`read_humann` apply.
    Feature labels are checked across chunk boundaries, so duplicate rows fail
    before a partial analysis can be mistaken for a complete assay.
    """
    _validate_options(table=table, special=special, stratified=stratified)
    if isinstance(chunksize, bool) or not isinstance(chunksize, int) or chunksize <= 0:
        raise ValidationError("chunksize must be a positive integer")
    source = Path(path).expanduser()
    if not source.exists():
        raise FileNotFoundError(f"humann: no such file or directory: {source}")
    if not source.is_file():
        raise ValidationError(
            "read_humann_chunked accepts one merged HUMAnN file; use read_humann for a directory"
        )

    detected = _infer_table_kind(source)
    if table == "auto":
        if detected is None:
            raise ParserError(
                str(source),
                "could not infer one HUMAnN table kind from this file; pass table=",
            )
        kind = detected
    else:
        kind = table
        if detected is not None and detected != kind:
            raise ParserError(
                str(source), f"table={kind!r} does not match HUMAnN file: {source.name}"
            )

    if samples is not None:
        wanted = [str(item) for item in samples]
        if len(set(wanted)) != len(wanted):
            raise ValidationError("samples contains duplicate sample names")
    else:
        wanted = None

    try:
        reader = pd.read_csv(source, sep="\t", chunksize=chunksize)
    except Exception as exc:
        raise ParserError(str(source), f"pandas could not stream it: {exc}") from exc

    seen_features: set[str] = set()
    yielded = False
    total_dropped_special = 0
    total_dropped_stratified = 0
    chunk_number = 0
    for table_frame in reader:
        chunk_number += 1
        long, dropped_special, dropped_stratified = _parse_frame(
            table_frame,
            path=source,
            kind=kind,
            sample=sample,
            special=special,
            stratified=stratified,
        )
        total_dropped_special += dropped_special
        total_dropped_stratified += dropped_stratified
        if long.empty:
            continue

        features = list(dict.fromkeys(long["feature"].astype(str)))
        duplicate_features = sorted(set(features).intersection(seen_features))
        if duplicate_features:
            raise ParserError(
                str(source),
                f"duplicate feature identifiers across chunks: {duplicate_features[:5]}",
            )
        seen_features.update(features)

        duplicate = long.duplicated(["sample", "feature"], keep=False)
        if duplicate.any():
            examples = long.loc[duplicate, ["sample", "feature"]].drop_duplicates().head(5)
            pairs = [f"{row.sample!r}/{row.feature!r}" for row in examples.itertuples()]
            raise ParserError(str(source), f"duplicate sample/feature rows: {pairs}")

        matrix = long.pivot(index="sample", columns="feature", values="value").fillna(0.0)
        matrix = matrix.reindex(columns=features).astype(float)
        matrix.index = matrix.index.astype(str)
        matrix.columns = matrix.columns.astype(str)
        matrix.index.name = "sample"
        matrix.columns.name = "feature"
        if wanted is not None:
            matrix = matrix.reindex(wanted, fill_value=0.0)

        feature_labels = pd.Index(matrix.columns)
        bases = feature_labels.to_series(index=feature_labels).str.split("|", n=1).str[0]
        var = pd.DataFrame(
            {
                "is_special": bases.str.upper().isin(_SPECIAL_IDS).to_numpy(),
                "is_stratified": feature_labels.to_series(index=feature_labels)
                .str.contains("|", regex=False)
                .to_numpy(),
                "table": kind,
            },
            index=feature_labels,
        )
        resolved_assay = assay_type or ("gene" if kind == "genefamilies" else "pathway")
        resolved_name = (
            name
            or {
                "genefamilies": "HUMAnN gene families",
                "pathabundance": "HUMAnN pathway abundance",
                "pathcoverage": "HUMAnN pathway coverage",
            }[kind]
        )
        tdata = ThetaData(matrix, var=var, assay_type=resolved_assay, name=resolved_name)
        stamp_assay(
            tdata,
            measurement_type="pathway_coverage" if kind == "pathcoverage" else "abundance",
            unit=unit or ("fraction" if kind == "pathcoverage" else "unknown"),
            tool="HUMAnN",
            tool_version=tool_version,
            database_version=database_version,
            sources=[source],
        )
        tdata.layers["coverage" if kind == "pathcoverage" else "abundance"] = tdata.X.copy()
        tdata.record(
            "io.read_humann_chunked",
            inputs=[str(source)],
            table=kind,
            chunk=chunk_number,
            chunksize=chunksize,
            special=special,
            stratified=stratified,
            dropped_special=dropped_special,
            dropped_stratified=dropped_stratified,
            n_samples=tdata.n_obs,
            n_features=tdata.n_vars,
        )
        yielded = True
        yield tdata

    if not yielded:
        raise ParserError(str(source), "no HUMAnN feature rows remain after filtering")
    _logger.info(
        "streamed HUMAnN %s from %s in %d chunk(s); dropped %d special and %d stratified row(s)",
        kind,
        source,
        chunk_number,
        total_dropped_special,
        total_dropped_stratified,
    )


def _validate_options(*, table: str, special: str, stratified: str) -> None:
    if table not in {"auto", *(_TABLE_MARKERS)}:
        raise ValidationError(
            f"table must be one of ['auto', {', '.join(_TABLE_MARKERS)}], got {table!r}"
        )
    if special not in {"keep", "drop"}:
        raise ValidationError(f"special must be 'keep' or 'drop', got {special!r}")
    if stratified not in {"all", "unstratified", "stratified"}:
        raise ValidationError(
            f"stratified must be 'all', 'unstratified' or 'stratified', got {stratified!r}"
        )


def _resolve_files(source: Path, table: str) -> list[Path]:
    if not source.exists():
        raise FileNotFoundError(f"humann: no such file or directory: {source}")
    if source.is_file():
        return [source]

    candidates = [
        file
        for file in source.rglob("*")
        if file.is_file()
        and (file.name.lower().endswith(".tsv") or file.name.lower().endswith(".tsv.gz"))
    ]
    if table != "auto":
        markers = _TABLE_MARKERS[table]
        candidates = [
            file for file in candidates if any(marker in file.name.lower() for marker in markers)
        ]
    else:
        candidates = [
            file
            for file in candidates
            if any(
                marker in file.name.lower()
                for markers in _TABLE_MARKERS.values()
                for marker in markers
            )
        ]
    if not candidates:
        expected = (
            ", ".join(_TABLE_MARKERS[table])
            if table != "auto"
            else "genefamilies/pathabundance/pathcoverage"
        )
        raise FileNotFoundError(f"humann: no {expected} TSV found under {source}")
    return sorted(candidates)


def _infer_table_kind(path: Path) -> str | None:
    lower = path.name.lower()
    for kind, markers in _TABLE_MARKERS.items():
        if any(marker in lower for marker in markers):
            return kind
    try:
        header = pd.read_csv(path, sep="\t", nrows=0).columns[0]
    except Exception:
        return None
    normalised = str(header).strip().lstrip("#").strip().lower()
    if normalised == "gene family" or "gene family" in normalised:
        return "genefamilies"
    if normalised == "pathway" or "pathway" in normalised:
        return None
    return None


def _read_file(
    path: Path,
    *,
    kind: str,
    sample: str | None,
    special: str,
    stratified: str,
) -> tuple[pd.DataFrame, int, int]:
    try:
        table = read_delimited(path)
    except ParserError:
        raise
    return _parse_frame(
        table,
        path=path,
        kind=kind,
        sample=sample,
        special=special,
        stratified=stratified,
    )


def _parse_frame(
    table: pd.DataFrame,
    *,
    path: Path,
    kind: str,
    sample: str | None,
    special: str,
    stratified: str,
) -> tuple[pd.DataFrame, int, int]:
    if table.shape[1] < 2:
        raise ParserError(
            str(path), "expected an identifier column and at least one sample/value column"
        )

    identifier = str(table.columns[0]).strip().lstrip("#").strip().lower()
    expected = "gene family" if kind == "genefamilies" else "pathway"
    # HUMAnN's own joined tables use ``# Pathway``/``# Gene Family``. The
    # bioBakery workflow's merged relab tables (and several historical exports)
    # use ``Sample`` for this first, feature-name column; the explicit table
    # argument makes that layout unambiguous.
    accepted_identifiers = {expected, "sample", "feature"}
    if not any(candidate in identifier for candidate in accepted_identifiers):
        raise ParserError(
            str(path), f"expected first column '# {expected.title()}', got {table.columns[0]!r}"
        )

    labels = table.iloc[:, 0]
    if labels.isna().any() or labels.astype(str).str.strip().eq("").any():
        raise ParserError(str(path), "feature identifiers contain missing or empty labels")
    labels = labels.astype(str).str.strip()
    if labels.duplicated().any():
        duplicates = labels[labels.duplicated()].unique().tolist()[:5]
        raise ParserError(str(path), f"duplicate feature identifiers: {duplicates}")

    special_mask = labels.str.split("|", n=1).str[0].str.upper().isin(_SPECIAL_IDS)
    stratified_mask = labels.str.contains("|", regex=False)
    keep = pd.Series(True, index=table.index)
    if special == "drop":
        keep &= ~special_mask
    if stratified == "unstratified":
        keep &= ~stratified_mask
    elif stratified == "stratified":
        keep &= stratified_mask
    dropped_special = int((special_mask & ~keep).sum()) if special == "drop" else 0
    dropped_stratified = int((stratified_mask & ~keep).sum()) if stratified != "all" else 0
    labels = labels[keep]

    value_columns = list(table.columns[1:])
    if sample is not None and len(value_columns) > 1:
        raise ValidationError("sample can only be used with a single-column HUMAnN file")
    rows: list[pd.DataFrame] = []
    for column in value_columns:
        values = table.loc[keep, column]
        numeric = pd.to_numeric(values, errors="coerce")
        invalid = values.notna() & values.astype(str).str.strip().ne("") & numeric.isna()
        if invalid.any():
            bad = values[invalid].astype(str).head(3).tolist()
            raise ParserError(str(path), f"non-numeric value(s) in column {column!r}: {bad}")
        numeric = numeric_values(values, source=path)
        if not np.isfinite(numeric.to_numpy()).all():
            raise ParserError(str(path), f"non-finite value(s) in column {column!r}")
        if (numeric < 0).any():
            raise ParserError(str(path), f"negative value(s) in column {column!r}")
        sample_id = str(sample) if sample is not None else str(column).strip()
        if not sample_id or sample_id.lower() in {"abundance", "coverage", "value", "values"}:
            sample_id = _sample_from_stem(path)
        rows.append(
            pd.DataFrame(
                {"sample": sample_id, "feature": labels.to_numpy(), "value": numeric.to_numpy()}
            )
        )

    return pd.concat(rows, ignore_index=True), dropped_special, dropped_stratified


def _sample_from_stem(path: Path) -> str:
    name = path.name
    stem = name[:-7] if name.lower().endswith(".tsv.gz") else path.stem
    for marker in sum(_TABLE_MARKERS.values(), ()):
        lowered = stem.lower()
        position = lowered.find(marker)
        if position >= 0:
            stem = stem[:position].rstrip("_-. ")
            break
    return stem or path.stem
