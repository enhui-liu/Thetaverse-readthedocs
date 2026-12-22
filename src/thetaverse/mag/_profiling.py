"""Readers for MAG coverage / abundance tables used after binning.

CoverM remains the MAG-coverage reader in this module. HUMAnN's functional
tables have their own strict reader in :mod:`thetaverse.enzyme._humann`; community
taxonomic profilers still use their dedicated readers where available.
"""

from __future__ import annotations

import os
from collections.abc import Iterator
from pathlib import Path

import numpy as np
import pandas as pd

from ..core.exceptions import ParserError, ValidationError
from ..core.logging import get_logger
from ..core.ontology import normalize_assay_type
from ..core.thetadata import ThetaData
from ..io._contracts import numeric_values, stamp_assay
from ..io._shared import long_to_tdata, pick_column, read_delimited, resolve_tool_output

__all__ = [
    "looks_like_coverm_metric_columns",
    "parse_coverm_wide_columns",
    "read_coverm",
    "read_coverm_chunked",
]

_logger = get_logger(__name__)

_SAMPLE_COLUMNS = ("sample", "sample_id", "Sample", "#SampleID", "sample_name")

# CoverM multi-metric wide columns look like:
#   "CnvSys01_clean_R1.fq.gz TPM"
#   "Sample1 Relative Abundance (%)"
#   "genome1.fa Covered Fraction"
_METHOD_ALIASES: dict[str, tuple[str, ...]] = {
    "tpm": ("TPM", "tpm"),
    "relative_abundance": (
        "Relative Abundance (%)",
        "Relative Abundance",
        "relative_abundance",
        "Relative_Abundance",
    ),
    "trimmed_mean": ("Trimmed Mean", "Mean", "trimmed_mean"),
    "covered_fraction": ("Covered Fraction", "covered_fraction"),
    "covered_bases": ("Covered Bases", "covered_bases"),
    "variance": ("Variance", "variance"),
    "rpkm": ("RPKM", "rpkm"),
}

# All known metric suffixes (any method) for multi-metric detection.
_ALL_METRIC_SUFFIXES: tuple[str, ...] = tuple(
    sorted(
        {alias for aliases in _METHOD_ALIASES.values() for alias in aliases},
        key=len,
        reverse=True,
    )
)


def looks_like_coverm_metric_columns(columns: list[str] | pd.Index) -> bool:
    """Return True if any column ends with a known CoverM metric label."""
    for col in columns:
        col_s = str(col)
        for alias in _ALL_METRIC_SUFFIXES:
            if col_s.endswith(alias) or col_s.lower().endswith(alias.lower()):
                # require a non-empty sample prefix so bare "TPM" is not enough
                prefix = col_s[: -len(alias)].rstrip(" _\t")
                if prefix:
                    return True
            parts = col_s.rsplit(None, 1)
            if (
                len(parts) == 2
                and parts[1].lower() in {a.lower() for a in _ALL_METRIC_SUFFIXES}
                and parts[0].strip()
            ):
                return True
    return False


def parse_coverm_wide_columns(
    columns: list[str] | pd.Index,
    *,
    method: str = "tpm",
) -> dict[str, str]:
    """Map wide CoverM column labels → sample ids for one metric.

    Parameters
    ----------
    columns
        Column names from a CoverM genome/contig wide table.
    method
        Metric key in :data:`_METHOD_ALIASES` (case-insensitive), e.g.
        ``"tpm"``, ``"relative_abundance"``.

    Returns
    -------
    dict
        ``{original_column: sample_id}`` for columns that match *method*.

    Notes
    -----
    Contract (stable for tests and callers):

    1. A metric token is the **last** whitespace-separated field of the column,
       or a known multi-word metric suffix such as ``Relative Abundance (%)``.
    2. The sample id is the column string with that metric suffix stripped and
       surrounding whitespace removed.
    3. Columns that do not match the requested method are omitted.
    """
    method_key = method.strip().lower().replace(" ", "_")
    aliases = _METHOD_ALIASES.get(method_key)
    if aliases is None:
        # treat method as literal suffix
        aliases = (method, method.replace("_", " "))

    # longest alias first so "Relative Abundance (%)" wins over "Abundance"
    sorted_aliases = sorted(aliases, key=len, reverse=True)
    mapping: dict[str, str] = {}
    for col in columns:
        col_s = str(col)
        matched = False
        for alias in sorted_aliases:
            # suffix match (case-sensitive first, then insensitive)
            if col_s.endswith(alias):
                sample = col_s[: -len(alias)].rstrip(" _\t")
                if sample:
                    mapping[col_s] = sample
                    matched = True
                    break
            if col_s.lower().endswith(alias.lower()):
                sample = col_s[: -len(alias)].rstrip(" _\t")
                if sample:
                    mapping[col_s] = sample
                    matched = True
                    break
        if matched:
            continue
        # also: "Sample TPM" split on last space when alias is single token
        parts = col_s.rsplit(None, 1)
        if len(parts) == 2 and parts[1].lower() in {a.lower() for a in aliases}:
            mapping[col_s] = parts[0].rstrip(" _\t")
    return mapping


def read_coverm(
    path: str | os.PathLike[str],
    *,
    assay_type: str = "coverage",
    name: str | None = None,
    sep: str = "\t",
    method: str | None = None,
    value_col: str | None = None,
    duplicate_policy: str | None = None,
) -> ThetaData:
    """Read a CoverM contig/genome coverage table (long or multi-metric wide).

    Parameters
    ----------
    path
        File or directory containing CoverM output.
    method
        Wide tables default to ``"tpm"`` when omitted. Long tables preserve the
        historical value-column priority and sum duplicate sample-feature rows
        when ``method`` is omitted. Pass an explicit method to select a metric
        column; explicit selection rejects duplicate rows unless
        ``duplicate_policy="sum"`` is requested.
    value_col
        Optional explicit long-table value column. It takes precedence over
        header-based selection.
    duplicate_policy
        ``"error"`` or ``"sum"`` for long tables. The default is ``"sum"`` in
        legacy mode and ``"error"`` when ``method`` is explicit.

    """
    file_path = Path(path).expanduser()
    if file_path.is_dir():
        file_path = resolve_tool_output(
            file_path,
            patterns=("*coverm*", "*coverage*.tsv", "*relative_abundance*", "*abundance*.tsv"),
            label="CoverM",
        )
    frame = read_delimited(file_path, sep=sep)
    sample_col = pick_column(frame, _SAMPLE_COLUMNS, required=False, label="sample")
    feature_col = pick_column(
        frame,
        ("Contig", "Genome", "contig", "genome", "bin", "Reference", "feature"),
        required=False,
        label="feature",
    )
    if sample_col and feature_col:
        explicit_value_col = value_col is not None
        if duplicate_policy not in {None, "error", "sum"}:
            raise ValidationError("duplicate_policy must be 'error' or 'sum'")
        resolved_duplicate_policy = duplicate_policy or ("error" if method is not None else "sum")
        metric_col = pick_column(
            frame, ("metric", "method", "Metric", "Method"), required=False, label="metric"
        )
        if metric_col is not None and method is not None:
            method_key = method.strip().lower().replace(" ", "_")
            aliases = _METHOD_ALIASES.get(method_key, (method, method.replace("_", " ")))
            allowed = {str(alias).strip().lower() for alias in aliases}
            metric_values = frame[metric_col].astype(str).str.strip().str.lower()
            frame = frame.loc[metric_values.isin(allowed)].copy()
            if frame.empty:
                raise ParserError(
                    str(file_path),
                    f"no long-format CoverM rows matched method={method!r}",
                )
        if value_col is not None:
            if value_col not in frame.columns:
                raise ParserError(str(file_path), f"explicit value column {value_col!r} not found")
        else:
            value_col = pick_column(
                frame,
                (
                    "Relative Abundance (%)",
                    "relative_abundance",
                    "Mean",
                    "Covered Fraction",
                    "RPKM",
                    "TPM",
                    "Reads per base",
                    "variance",
                    "length",
                    "value",
                ),
                required=False,
                label="value",
            )
        excluded = {sample_col, feature_col, metric_col}
        candidates = [column for column in frame.columns if column not in excluded]
        known_values = [
            column
            for column in candidates
            if str(column).strip().lower()
            in {
                "relative abundance (%)",
                "relative_abundance",
                "mean",
                "covered fraction",
                "rpkm",
                "tpm",
                "reads per base",
                "variance",
                "length",
                "value",
            }
        ]
        if value_col is None or (
            method is not None and len(known_values) > 1 and not explicit_value_col
        ):
            if method is not None and len(known_values) > 1:
                method_key = method.strip().lower().replace(" ", "_")
                aliases = _METHOD_ALIASES.get(method_key, (method, method.replace("_", " ")))
                allowed = {str(alias).strip().lower() for alias in aliases}
                matching = [
                    column for column in known_values if str(column).strip().lower() in allowed
                ]
                if len(matching) == 1:
                    value_col = matching[0]
                else:
                    raise ParserError(
                        str(file_path),
                        "long-format CoverM has multiple value metrics; select one with method or reshape the table",
                    )
            elif value_col is None:
                numeric = [column for column in candidates if column not in known_values]
                if method is None and numeric:
                    value_col = numeric[0]
                elif len(numeric) != 1:
                    raise ParserError(
                        str(file_path),
                        "long-format CoverM needs one unambiguous value column",
                    )
                else:
                    value_col = numeric[0]
        if (
            frame.duplicated([sample_col, feature_col]).any()
            and resolved_duplicate_policy == "error"
        ):
            raise ParserError(
                str(file_path),
                "long-format CoverM contains duplicate sample-feature rows; refusing to sum mixed records",
            )
        tdata = long_to_tdata(
            frame,
            sample_col=sample_col,
            feature_col=feature_col,
            value_col=value_col,
            aggfunc="sum" if resolved_duplicate_policy == "sum" else "first",
            assay_type=normalize_assay_type(assay_type),
            name=name or "coverm",
        )
    else:
        selected_method = method or "tpm"
        idx = feature_col or frame.columns[0]
        mat = frame.set_index(idx)
        data_cols = list(mat.columns)
        col_map = parse_coverm_wide_columns(data_cols, method=selected_method)
        if col_map:
            mat = mat.loc[:, list(col_map.keys())].rename(columns=col_map)
            if mat.columns.has_duplicates:
                raise ParserError(str(file_path), "ambiguous duplicate CoverM sample columns")
        elif looks_like_coverm_metric_columns(data_cols):
            # Multi-metric table but no column for the requested method — do not
            # treat "S1 Relative Abundance (%)" as a bare sample id.
            raise ParserError(
                str(file_path),
                f"no CoverM columns matched method={selected_method!r}; "
                f"table looks multi-metric. Have: {data_cols[:8]}…",
            )
        # else: plain wide matrix without metric suffixes (sample ids as columns)
        mat = numeric_values(mat, source=file_path).T
        mat.index = mat.index.astype(str)
        mat.columns = mat.columns.astype(str)
        if mat.shape[1] == 0:
            raise ParserError(
                str(file_path),
                f"no CoverM columns matched method={selected_method!r}; have {list(frame.columns)[:8]}…",
            )
        tdata = ThetaData(
            mat,
            assay_type=normalize_assay_type(assay_type),
            name=name or "coverm",
        )
    if sample_col and feature_col:
        metric = method if method is not None and metric_col is not None else str(value_col)
    else:
        metric = selected_method if col_map else "unknown"
    _stamp_coverm(tdata, metric, file_path)
    tdata.record(
        "io.read_coverm",
        path=str(file_path),
        shape=list(tdata.shape),
        method=method or ("legacy-priority" if sample_col and feature_col else selected_method),
    )
    return tdata


def read_coverm_chunked(
    path: str | os.PathLike[str],
    *,
    chunksize: int = 100_000,
    assay_type: str = "coverage",
    name: str | None = None,
    sep: str = "\t",
    method: str = "tpm",
) -> Iterator[ThetaData]:
    """Stream a wide CoverM table as validated feature blocks.

    CoverM genome/contig outputs can contain millions of feature rows. This
    reader keeps the sample axis in every yielded block while bounding the
    parsed feature rows to ``chunksize``. Multi-metric columns are reduced to
    the requested ``method`` using :func:`parse_coverm_wide_columns`; plain
    wide tables use their existing sample column names. Long tables and
    directories are rejected because chunk-local parsing cannot prove a shared
    feature axis for those layouts.

    Duplicate feature identifiers across chunks, non-numeric values, negative
    measurements and non-finite values fail before the affected block is
    yielded. The returned blocks are ordinary dense ``ThetaData`` objects;
    pass each block through the native sparse constructor when a CSR boundary
    is desired.
    """
    if isinstance(chunksize, bool) or not isinstance(chunksize, int) or chunksize <= 0:
        raise ValidationError("chunksize must be a positive integer")
    source = Path(path).expanduser()
    if not source.exists():
        raise FileNotFoundError(f"CoverM output not found: {source}")
    if not source.is_file():
        raise ValidationError(
            "read_coverm_chunked accepts one wide CoverM file; use read_coverm for a directory"
        )

    try:
        reader = pd.read_csv(source, sep=sep, chunksize=chunksize)
    except Exception as exc:
        raise ParserError(str(source), f"pandas could not stream it: {exc}") from exc

    seen_features: set[str] = set()
    yielded = False
    chunk_number = 0
    try:
        for chunk in reader:
            chunk_number += 1
            sample_col = pick_column(chunk, _SAMPLE_COLUMNS, required=False, label="sample")
            feature_col = pick_column(
                chunk,
                ("Contig", "Genome", "contig", "genome", "bin", "Reference", "feature"),
                required=False,
                label="feature",
            )
            if sample_col and feature_col:
                raise ValidationError(
                    "read_coverm_chunked only supports wide CoverM tables; "
                    "use read_coverm for long tables"
                )
            idx = feature_col or chunk.columns[0]
            data_columns = [column for column in chunk.columns if column != idx]
            col_map = parse_coverm_wide_columns(data_columns, method=method)
            if col_map:
                selected = list(col_map)
                sample_names = [col_map[column] for column in selected]
            elif looks_like_coverm_metric_columns(data_columns):
                raise ParserError(
                    str(source),
                    f"no CoverM columns matched method={method!r}; table looks multi-metric",
                )
            else:
                selected = data_columns
                sample_names = [str(column).strip() for column in selected]
            if not selected:
                raise ParserError(str(source), "no CoverM sample/value columns found")
            labels_raw = chunk[idx]
            if labels_raw.isna().any() or labels_raw.astype(str).str.strip().eq("").any():
                raise ParserError(str(source), "CoverM feature identifiers contain empty labels")
            labels = labels_raw.astype(str).str.strip()
            if labels.duplicated().any():
                duplicates = labels[labels.duplicated()].unique().tolist()[:5]
                raise ParserError(
                    str(source), f"duplicate CoverM feature identifiers: {duplicates}"
                )
            duplicate_features = sorted(set(labels).intersection(seen_features))
            if duplicate_features:
                raise ParserError(
                    str(source),
                    f"duplicate CoverM feature identifiers across chunks: {duplicate_features[:5]}",
                )
            seen_features.update(labels)

            raw_values = chunk[selected]
            numeric = numeric_values(raw_values, source=source)
            invalid = raw_values.notna() & numeric.isna()
            if invalid.any().any():
                bad_columns = [str(column) for column in invalid.columns[invalid.any()]]
                raise ParserError(str(source), f"non-numeric CoverM value(s) in {bad_columns[:5]}")
            numeric = numeric.fillna(0.0)
            values = numeric.to_numpy(dtype=float, copy=False)
            if not np.isfinite(values).all():
                raise ParserError(str(source), "CoverM values must be finite")
            if (values < 0).any():
                raise ParserError(str(source), "CoverM values must be non-negative")
            numeric.columns = pd.Index(sample_names)
            if numeric.columns.has_duplicates:
                raise ParserError(str(source), "ambiguous duplicate CoverM sample columns")
            matrix = numeric.T
            matrix.index = matrix.index.astype(str)
            matrix.columns = pd.Index(labels, name=str(idx))
            matrix.index.name = "sample"
            tdata = ThetaData(
                matrix,
                assay_type=normalize_assay_type(assay_type),
                name=name or "coverm",
            )
            _stamp_coverm(tdata, method if col_map else "unknown", source)
            tdata.record(
                "io.read_coverm_chunked",
                path=str(source),
                chunksize=chunksize,
                chunk=chunk_number,
                method=method,
                shape=list(tdata.shape),
            )
            yielded = True
            yield tdata
    except (ParserError, ValidationError):
        raise
    except (OSError, UnicodeError, ValueError, TypeError) as exc:
        raise ParserError(str(source), f"could not stream CoverM output: {exc}") from exc
    if not yielded:
        raise ParserError(str(source), "CoverM table is empty")


def _stamp_coverm(data, metric, source):
    key = str(metric).lower().replace(" ", "_")
    units = {
        "tpm": ("abundance", "TPM"),
        "rpkm": ("abundance", "RPKM"),
        "mean": ("coverage", "fold"),
        "covered_fraction": ("covered_fraction", "fraction"),
        "relative_abundance_(%)": ("relative_abundance", "percent"),
        "relative_abundance": ("relative_abundance", "percent"),
    }
    measurement, unit = units.get(key, ("reported_quantity", "unknown"))
    data.uns.pop("thetaspec_measurement", None)
    stamp_assay(data, measurement_type=measurement, unit=unit, tool="CoverM", sources=[source])
