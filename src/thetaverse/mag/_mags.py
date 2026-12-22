"""Readers for post-MAG intermediate tables (quality, ANI, assignments, TPM).

These normalize common pipeline dumps onto :mod:`thetaverse.io.schemas`
contracts so the analysis namespaces never depend on ad-hoc column names.
"""

from __future__ import annotations

import ast
import os
import warnings
from collections.abc import Iterator
from pathlib import Path

import numpy as np
import pandas as pd

from ..core.exceptions import ParserError, ValidationError
from ..core.logging import get_logger
from ..core.ontology import normalize_assay_type
from ..core.thetadata import ThetaData
from ..io._contracts import numeric_values, stamp_assay
from ..io._shared import pick_column, read_delimited, resolve_tool_output
from ..io.schemas import (
    ANI_COLUMNS,
    ASSIGNMENT_COLUMNS,
    GENE_TPM_INDEX,
    QUALITY_COLUMNS,
)

__all__ = [
    "read_ani_table",
    "read_ani_table_chunked",
    "read_gene_tpm",
    "read_gene_tpm_chunked",
    "read_mag_assignments",
    "read_mag_assignments_chunked",
    "read_mag_quality",
    "read_mag_quality_chunked",
    "read_mimag_quality",
]

_logger = get_logger(__name__)


def _as_path(path: str | os.PathLike[str]) -> Path:
    return Path(path).expanduser()


def _looks_like_checkm_bin_stats_ext(path: Path) -> bool:
    """CheckM storage ``bin_stats_ext.tsv``: ``name\\t{...python dict...}``."""
    try:
        with path.open(encoding="utf-8", errors="replace") as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                if "\t" not in line:
                    return False
                _, rest = line.split("\t", 1)
                return rest.lstrip().startswith("{")
    except OSError:
        return False
    return False


def _read_checkm_bin_stats_ext(path: Path, *, strict: bool = True) -> pd.DataFrame:
    """Parse CheckM ``bin_stats_ext.tsv`` into QUALITY_COLUMNS."""
    rows: list[dict[str, object]] = []
    text = path.read_text(encoding="utf-8", errors="replace")
    for line_number, line in enumerate(text.splitlines(), start=1):
        line = line.strip()
        if not line:
            continue
        if "\t" not in line:
            if strict:
                raise ParserError(str(path), f"malformed CheckM bin_stats_ext line {line_number}")
            continue
        name, dict_str = line.split("\t", 1)
        try:
            d = ast.literal_eval(dict_str)
        except (ValueError, SyntaxError) as exc:
            if strict:
                raise ParserError(
                    str(path), f"malformed CheckM bin_stats_ext line {line_number}"
                ) from exc
            continue
        if not isinstance(d, dict):
            if strict:
                raise ParserError(
                    str(path), f"CheckM bin_stats_ext line {line_number} is not a mapping"
                )
            continue
        try:
            rows.append(
                {
                    "genome": str(name),
                    "completeness": float(d.get("Completeness", float("nan"))),
                    "contamination": float(d.get("Contamination", float("nan"))),
                    "genome_size": float(d.get("Genome size", float("nan"))),
                }
            )
        except (TypeError, ValueError) as exc:
            if strict:
                raise ParserError(
                    str(path), f"non-numeric CheckM bin_stats_ext value on line {line_number}"
                ) from exc
            continue
    if not rows:
        raise ParserError(str(path), "empty or unparseable CheckM bin_stats_ext")
    return pd.DataFrame(rows).loc[:, list(QUALITY_COLUMNS)].reset_index(drop=True)


def _validate_quality_rows(
    source: Path,
    genomes: pd.Series,
    completeness: pd.Series,
    contamination: pd.Series,
    genome_size: pd.Series,
) -> None:
    """Apply one strict quality contract to whole-file and chunked readers."""
    if genomes.eq("").any() or genomes.str.lower().eq("nan").any():
        raise ParserError(str(source), "MAG quality contains an empty genome identifier")
    if genomes.duplicated().any():
        duplicates = genomes[genomes.duplicated()].unique().tolist()
        raise ParserError(
            str(source), f"duplicate MAG quality genome identifiers: {duplicates[:5]}"
        )
    for label, values in (
        ("completeness", completeness),
        ("contamination", contamination),
    ):
        raw = values
        numeric = pd.to_numeric(raw, errors="coerce")
        if numeric.isna().any():
            raise ParserError(str(source), f"MAG quality {label} must be numeric and non-missing")
        array = numeric.to_numpy(dtype=float, copy=False)
        if not np.isfinite(array).all() or (array < 0).any() or (array > 100).any():
            raise ParserError(str(source), f"MAG quality {label} must be finite and in [0, 100]")
    sizes = pd.to_numeric(genome_size, errors="coerce")
    invalid_size = genome_size.notna() & sizes.isna()
    if invalid_size.any():
        raise ParserError(str(source), "MAG quality genome_size must be numeric")
    present_sizes = sizes.dropna().to_numpy(dtype=float)
    if not np.isfinite(present_sizes).all() or (present_sizes < 0).any():
        raise ParserError(str(source), "MAG quality genome_size must be finite and non-negative")


def _optional_fraction(
    frame: pd.DataFrame,
    source: Path,
    standard: str,
    aliases: tuple[str, ...],
    *,
    strict: bool = True,
) -> pd.Series | None:
    """Read an optional explicit fraction without substituting another measurement."""
    column = pick_column(frame, aliases, required=False, label=standard)
    if column is None:
        return None
    raw = frame[column]
    numeric = pd.to_numeric(raw, errors="coerce")
    if strict and (raw.notna() & numeric.isna()).any():
        raise ParserError(str(source), f"ANI {standard} must be numeric")
    values = numeric.to_numpy(dtype=float, na_value=np.nan)
    if strict and (
        np.isinf(values).any() or (np.isfinite(values) & ((values < 0) | (values > 1))).any()
    ):
        raise ParserError(str(source), f"ANI {standard} must be a finite fraction in [0, 1]")
    return numeric.astype(float)


def _validate_ani_counts(frame: pd.DataFrame, source: Path) -> None:
    """Validate optional FastANI count fields without substituting AF."""
    numeric_columns: dict[str, pd.Series] = {}
    for column in ("matches", "fragments"):
        if column not in frame.columns:
            continue
        raw = frame[column]
        numeric = pd.to_numeric(raw, errors="coerce")
        if (raw.notna() & numeric.isna()).any():
            raise ParserError(str(source), f"ANI {column} must be numeric")
        values = numeric.to_numpy(dtype=float, na_value=np.nan)
        if np.isinf(values).any() or (np.isfinite(values) & (values < 0)).any():
            raise ParserError(str(source), f"ANI {column} must be finite and non-negative")
        if (np.isfinite(values) & ~np.isclose(values, np.round(values))).any():
            raise ParserError(str(source), f"ANI {column} must contain integer counts")
        numeric_columns[column] = numeric
    if {"matches", "fragments"} <= set(numeric_columns):
        matches = numeric_columns["matches"]
        fragments = numeric_columns["fragments"]
        comparable = matches.notna() & fragments.notna()
        if (comparable & (matches > fragments)).any():
            raise ParserError(str(source), "ANI matches must not exceed fragments")


def _add_optional_ani_fractions(
    out: pd.DataFrame, frame: pd.DataFrame, source: Path, *, strict: bool = True
) -> pd.DataFrame:
    """Preserve explicit AF and gene-fraction columns beside the canonical schema."""
    for standard, aliases in (
        ("af", ("af", "AF", "aligned_fraction", "aligned fraction")),
        ("gene_frac", ("gene_frac", "gene_fraction", "gene fraction", "Gene fraction")),
    ):
        values = _optional_fraction(frame, source, standard, aliases, strict=strict)
        if values is not None:
            out[standard] = values.to_numpy()
    return out


def read_mag_quality(
    path: str | os.PathLike[str],
    *,
    sep: str = "\t",
    strict: bool = True,
) -> pd.DataFrame:
    """Load MAG quality into columns :data:`~thetaverse.io.schemas.QUALITY_COLUMNS`.

    Accepts:

    * CheckM/CheckM2-style tables (``Completeness`` / ``Contamination``)
    * CheckM storage ``bin_stats_ext.tsv`` (``name\\t{dict}``)
    * already-normalized frames with ``genome`` / ``completeness`` / …

    ``strict=False`` is a deprecated compatibility mode that may retain or skip
    invalid rows. New workflows should keep the default strict validation.
    """
    if not strict:
        warnings.warn(
            "read_mag_quality(strict=False) is a deprecated compatibility mode; "
            "invalid rows may be retained or skipped. Use strict=True for new workflows.",
            FutureWarning,
            stacklevel=2,
        )
    file_path = _as_path(path)
    if file_path.is_dir():
        file_path = resolve_tool_output(
            file_path,
            patterns=(
                "*quality*.tsv",
                "*mag_quality*.tsv",
                "quality_report.tsv",
                "bin_stats_ext.tsv",
                "*mapping.tsv",
            ),
            label="MAG quality",
        )
    if _looks_like_checkm_bin_stats_ext(file_path):
        out = _read_checkm_bin_stats_ext(file_path, strict=strict)
        if strict:
            _validate_quality_rows(
                file_path,
                out["genome"],
                out["completeness"],
                out["contamination"],
                out["genome_size"],
            )
        return out

    frame = read_delimited(file_path, sep=sep)
    genome = pick_column(
        frame,
        (
            "genome",
            "Genome",
            "Name",
            "name",
            "Bin Id",
            "bin",
            "mag",
            "MAG_ID",
            "mag_id",
            "user_genome",
            "Original_Name",
            "original_name",
        ),
        required=True,
        label="genome",
    )
    comp = pick_column(
        frame,
        ("completeness", "Completeness", "comp"),
        required=True,
        label="completeness",
    )
    cont = pick_column(
        frame,
        ("contamination", "Contamination", "cont"),
        required=True,
        label="contamination",
    )
    size = pick_column(
        frame,
        ("genome_size", "Genome size", "Genome_Size", "size", "Size"),
        required=False,
        label="genome_size",
    )
    genomes = frame[genome].astype(str).str.strip()
    if strict:
        _validate_quality_rows(
            file_path,
            genomes,
            frame[comp],
            frame[cont],
            frame[size] if size is not None else pd.Series(pd.NA, index=frame.index),
        )
    out = pd.DataFrame(
        {
            "genome": genomes,
            "completeness": pd.to_numeric(frame[comp], errors="coerce"),
            "contamination": pd.to_numeric(frame[cont], errors="coerce"),
            "genome_size": (
                pd.to_numeric(frame[size], errors="coerce") if size is not None else pd.NA
            ),
        }
    )
    # keep contract order
    out = out.loc[:, list(QUALITY_COLUMNS)]
    return out.reset_index(drop=True)


def read_mimag_quality(
    path: str | os.PathLike[str],
    *,
    sep: str = "\t",
    rrna_5s_col: str | None = None,
    rrna_16s_col: str | None = None,
    rrna_23s_col: str | None = None,
    trna_count_col: str | None = None,
    strain_heterogeneity_col: str | None = None,
) -> pd.DataFrame:
    """Read canonical MAG quality plus explicit MIMAG marker columns.

    The canonical four-column contract of :func:`read_mag_quality` is unchanged.
    This marker-aware reader appends only marker columns that are present or
    explicitly named. Missing markers remain missing and are never inferred from
    completeness, contamination or another measurement.
    """
    file_path = _as_path(path)
    if file_path.is_dir():
        file_path = resolve_tool_output(
            file_path,
            patterns=(
                "*mimag*.tsv",
                "*quality*.tsv",
                "*mag_quality*.tsv",
                "quality_report.tsv",
                "bin_stats_ext.tsv",
                "*mapping.tsv",
            ),
            label="MIMAG quality",
        )
    if _looks_like_checkm_bin_stats_ext(file_path):
        raise ValidationError(
            "read_mimag_quality requires a tabular marker report; "
            "CheckM bin_stats_ext marker keys are not inferred"
        )
    out = read_mag_quality(file_path, sep=sep)
    frame = read_delimited(file_path, sep=sep)
    markers = (
        ("rrna_5s", rrna_5s_col, ("rrna_5s", "5s_rrna", "5s_rrna_gene", "5s_rRNA")),
        ("rrna_16s", rrna_16s_col, ("rrna_16s", "16s_rrna", "16s_rrna_gene", "16s_rRNA")),
        ("rrna_23s", rrna_23s_col, ("rrna_23s", "23s_rrna", "23s_rrna_gene", "23s_rRNA")),
        (
            "trna_count",
            trna_count_col,
            ("trna_count", "trna", "n_trna", "trnas", "tRNA_count", "tRNA"),
        ),
        (
            "strain_heterogeneity",
            strain_heterogeneity_col,
            (
                "strain_heterogeneity",
                "strain_heterogeneity_percent",
                "strain heterogeneity",
                "strain_heterogeneity_%",
            ),
        ),
    )
    for standard, explicit, aliases in markers:
        column: str | None
        if explicit is not None:
            if explicit not in frame.columns:
                raise ValidationError(
                    f"read_mimag_quality could not find explicit marker column {explicit!r}"
                )
            column = explicit
        else:
            column = pick_column(frame, aliases, required=False, label=standard)
        if column is not None:
            out[standard] = frame[column].to_numpy()
    return out


def read_mag_quality_chunked(
    path: str | os.PathLike[str],
    *,
    chunksize: int = 100_000,
    sep: str = "\t",
) -> Iterator[pd.DataFrame]:
    """Stream a headered CheckM/CheckM2 quality table in canonical blocks.

    ``bin_stats_ext.tsv`` (the Python-dict CheckM storage format) is rejected
    because it has no reliable tabular header; use :func:`read_mag_quality` for
    that format. Normalized rows are emitted as ``QUALITY_COLUMNS`` with
    finite, range-checked completeness/contamination and unique genome IDs.
    Validation is streaming rather than atomic: a valid prefix may be yielded
    before a later chunk fails. Callers that need all-or-nothing behavior must
    stage writes and discard them on error.
    """
    if isinstance(chunksize, bool) or not isinstance(chunksize, int) or chunksize <= 0:
        raise ValidationError("chunksize must be a positive integer")
    source = _as_path(path)
    if source.is_dir():
        source = resolve_tool_output(
            source,
            patterns=("*quality*.tsv", "*mag_quality*.tsv", "quality_report.tsv", "*mapping.tsv"),
            label="MAG quality",
        )
    if not source.exists():
        raise FileNotFoundError(f"MAG quality not found: {source}")
    if _looks_like_checkm_bin_stats_ext(source):
        raise ValidationError(
            "read_mag_quality_chunked does not support CheckM bin_stats_ext.tsv; use read_mag_quality"
        )
    try:
        reader = pd.read_csv(source, sep=sep, dtype=str, chunksize=chunksize)
    except Exception as exc:
        raise ParserError(str(source), f"pandas could not stream it: {exc}") from exc

    columns: tuple[str, str, str, str | None] | None = None
    seen: set[str] = set()
    yielded = False
    for chunk_number, frame in enumerate(reader, start=1):
        if frame.empty:
            continue
        if columns is None:
            columns = (
                pick_column(
                    frame,
                    (
                        "genome",
                        "Genome",
                        "Name",
                        "name",
                        "Bin Id",
                        "bin",
                        "mag",
                        "MAG_ID",
                        "mag_id",
                        "user_genome",
                        "Original_Name",
                        "original_name",
                    ),
                    required=True,
                    label="genome",
                ),
                pick_column(
                    frame,
                    ("completeness", "Completeness", "comp"),
                    required=True,
                    label="completeness",
                ),
                pick_column(
                    frame,
                    ("contamination", "Contamination", "cont"),
                    required=True,
                    label="contamination",
                ),
                pick_column(
                    frame,
                    ("genome_size", "Genome size", "Genome_Size", "size", "Size"),
                    required=False,
                    label="genome_size",
                ),
            )
        genome_col, comp_col, cont_col, size_col = columns
        required = [genome_col, comp_col, cont_col]
        if any(column not in frame.columns for column in required) or (
            size_col is not None and size_col not in frame.columns
        ):
            raise ParserError(str(source), "MAG quality columns changed between chunks")
        genomes = frame[genome_col].astype(str).str.strip()
        duplicates = sorted(set(genomes).intersection(seen))
        if duplicates:
            raise ParserError(
                str(source),
                f"duplicate MAG quality genome identifiers: {duplicates[:5]}",
            )
        _validate_quality_rows(
            source,
            genomes,
            frame[comp_col],
            frame[cont_col],
            frame[size_col] if size_col is not None else pd.Series(pd.NA, index=frame.index),
        )
        seen.update(genomes)
        completeness = pd.to_numeric(frame[comp_col], errors="coerce")
        contamination = pd.to_numeric(frame[cont_col], errors="coerce")
        sizes = (
            pd.to_numeric(frame[size_col], errors="coerce")
            if size_col is not None
            else pd.Series(pd.NA, index=frame.index)
        )
        result = pd.DataFrame(
            {
                "genome": genomes,
                "completeness": completeness,
                "contamination": contamination,
                "genome_size": sizes,
            }
        ).loc[:, list(QUALITY_COLUMNS)]
        result = result.reset_index(drop=True)
        result.attrs.update({"source": str(source), "chunk": chunk_number, "chunksize": chunksize})
        yielded = True
        yield result
    if not yielded:
        raise ParserError(str(source), "MAG quality table is empty")


def read_ani_table(
    path: str | os.PathLike[str],
    *,
    sep: str = "\t",
    include_fractions: bool = False,
    strict: bool = True,
) -> pd.DataFrame:
    """Load FastANI / pyfastani TSV into the canonical ANI schema.

    Headerless FastANI CLI output with exactly five columns is accepted.
    ``include_fractions=True`` preserves explicit ``af`` and ``gene_frac``
    columns beside the canonical schema. ``strict=False`` is a deprecated
    compatibility mode that retains invalid counts or fractions.
    """
    if not strict:
        warnings.warn(
            "read_ani_table(strict=False) is a deprecated compatibility mode; "
            "invalid counts or fractions may be retained. Use strict=True for new workflows.",
            FutureWarning,
            stacklevel=2,
        )
    file_path = _as_path(path)
    if file_path.is_dir():
        file_path = resolve_tool_output(
            file_path,
            patterns=("*ani*.tsv", "*fastani*", "*pyfastani*"),
            label="ANI table",
        )
    # try with header first
    try:
        frame = pd.read_csv(file_path, sep=sep)
    except Exception as exc:
        raise ParserError(str(file_path), f"could not read: {exc}") from exc

    # Headered tools vary in capitalisation (skani emits ``ANI``).  Only fall
    # back to the headerless FastANI layout when no case-insensitive ANI field
    # is present; otherwise the first data row would be mistaken for headers.
    has_ani_header = any(str(column).strip().lower() == "ani" for column in frame.columns)
    if not has_ani_header and frame.shape[1] >= 3:
        # headerless or wrong header
        raw = pd.read_csv(file_path, sep=sep, header=None)
        if raw.shape[1] > len(ANI_COLUMNS):
            raise ParserError(
                str(file_path),
                "headerless ANI table has more than five columns; add a header to preserve fractions",
            )
        cols = list(ANI_COLUMNS[: raw.shape[1]])
        raw.columns = cols + [f"extra{i}" for i in range(len(cols), raw.shape[1])]
        frame = raw.iloc[:, :5].copy()
        frame.columns = list(ANI_COLUMNS[: frame.shape[1]])

    rename = {}
    lower = {str(c).lower(): c for c in frame.columns}
    for std in ANI_COLUMNS:
        if std in frame.columns:
            continue
        if std.lower() in lower:
            rename[lower[std.lower()]] = std
    if rename:
        frame = frame.rename(columns=rename)

    # aliases
    if "query" not in frame.columns:
        q = pick_column(frame, ("Query", "q", "genome1"), required=False, label="query")
        if q:
            frame = frame.rename(columns={q: "query"})
    if "reference" not in frame.columns:
        r = pick_column(
            frame, ("Reference", "ref", "genome2", "target"), required=False, label="reference"
        )
        if r:
            frame = frame.rename(columns={r: "reference"})

    missing = [c for c in ("query", "reference", "ani") if c not in frame.columns]
    if missing:
        raise ParserError(str(file_path), f"missing ANI columns {missing}")

    out = pd.DataFrame(
        {
            "query": frame["query"].astype(str).str.strip(),
            "reference": frame["reference"].astype(str).str.strip(),
            "ani": pd.to_numeric(frame["ani"], errors="coerce"),
            "matches": (
                pd.to_numeric(frame["matches"], errors="coerce")
                if "matches" in frame.columns
                else pd.NA
            ),
            "fragments": (
                pd.to_numeric(frame["fragments"], errors="coerce")
                if "fragments" in frame.columns
                else pd.NA
            ),
        }
    )
    if (
        out["query"].eq("").any()
        or out["reference"].eq("").any()
        or out["query"].str.lower().eq("nan").any()
        or out["reference"].str.lower().eq("nan").any()
    ):
        raise ParserError(str(file_path), "ANI table contains an empty query/reference identifier")
    ani_values = out["ani"].to_numpy(dtype=float, na_value=np.nan)
    if strict and (
        not np.isfinite(ani_values).all() or (ani_values < 0).any() or (ani_values > 100).any()
    ):
        raise ParserError(str(file_path), "ANI values must be finite percentages in [0, 100]")
    if strict:
        _validate_ani_counts(frame, file_path)
    if include_fractions:
        out = _add_optional_ani_fractions(out, frame, file_path, strict=strict)
    return out.reset_index(drop=True)


def read_ani_table_chunked(
    path: str | os.PathLike[str],
    *,
    chunksize: int = 100_000,
    sep: str = "\t",
    include_fractions: bool = False,
) -> Iterator[pd.DataFrame]:
    """Stream FastANI/pyfastani/skani pairs in the canonical ANI schema."""
    if isinstance(chunksize, bool) or not isinstance(chunksize, int) or chunksize <= 0:
        raise ValidationError("chunksize must be a positive integer")
    source = _as_path(path)
    if source.is_dir():
        source = resolve_tool_output(
            source,
            patterns=("*ani*.tsv", "*fastani*", "*pyfastani*"),
            label="ANI table",
        )
    if not source.exists():
        raise FileNotFoundError(f"ANI table not found: {source}")
    try:
        header = pd.read_csv(source, sep=sep, nrows=0)
    except Exception as exc:
        raise ParserError(str(source), f"could not inspect ANI header: {exc}") from exc
    headered = any(str(column).strip().lower() == "ani" for column in header.columns)
    try:
        reader = pd.read_csv(
            source,
            sep=sep,
            dtype=str,
            chunksize=chunksize,
            header=0 if headered else None,
        )
    except Exception as exc:
        raise ParserError(str(source), f"could not stream ANI table: {exc}") from exc
    yielded = False
    for chunk_number, frame in enumerate(reader, start=1):
        if frame.empty:
            continue
        if not headered:
            if frame.shape[1] < 3:
                raise ParserError(str(source), "headerless ANI table needs at least three columns")
            if frame.shape[1] > len(ANI_COLUMNS):
                raise ParserError(
                    str(source),
                    "headerless ANI table has more than five columns; add a header to preserve fractions",
                )
            names = list(ANI_COLUMNS[: frame.shape[1]])
            if len(names) < frame.shape[1]:
                names.extend(f"extra{i}" for i in range(len(names), frame.shape[1]))
            frame = frame.copy()
            frame.columns = names
        lower = {str(column).strip().lower(): column for column in frame.columns}
        rename = {
            lower[standard.lower()]: standard
            for standard in ANI_COLUMNS
            if standard not in frame.columns and standard.lower() in lower
        }
        if rename:
            frame = frame.rename(columns=rename)
        if "query" not in frame.columns:
            query = pick_column(frame, ("Query", "q", "genome1"), required=False, label="query")
            if query is not None:
                frame = frame.rename(columns={query: "query"})
        if "reference" not in frame.columns:
            reference = pick_column(
                frame, ("Reference", "ref", "genome2", "target"), required=False, label="reference"
            )
            if reference is not None:
                frame = frame.rename(columns={reference: "reference"})
        missing = [
            column for column in ("query", "reference", "ani") if column not in frame.columns
        ]
        if missing:
            raise ParserError(str(source), f"missing ANI columns {missing}")
        query = frame["query"].astype(str).str.strip()
        reference = frame["reference"].astype(str).str.strip()
        if (
            query.eq("").any()
            or reference.eq("").any()
            or query.str.lower().eq("nan").any()
            or reference.str.lower().eq("nan").any()
        ):
            raise ParserError(str(source), "ANI table contains an empty query/reference identifier")
        ani = pd.to_numeric(frame["ani"], errors="coerce")
        if ani.isna().any():
            raise ParserError(str(source), "ANI values must be numeric")
        ani_values = ani.to_numpy(dtype=float, copy=False)
        if not np.isfinite(ani_values).all() or (ani_values < 0).any() or (ani_values > 100).any():
            raise ParserError(str(source), "ANI values must be finite percentages in [0, 100]")
        _validate_ani_counts(frame, source)
        result = pd.DataFrame(
            {
                "query": query,
                "reference": reference,
                "ani": ani,
                "matches": pd.to_numeric(frame["matches"], errors="coerce")
                if "matches" in frame.columns
                else pd.NA,
                "fragments": pd.to_numeric(frame["fragments"], errors="coerce")
                if "fragments" in frame.columns
                else pd.NA,
            }
        )
        if include_fractions:
            result = _add_optional_ani_fractions(result, frame, source)
        result = result.reset_index(drop=True)
        result.attrs.update({"source": str(source), "chunk": chunk_number, "chunksize": chunksize})
        yielded = True
        yield result
    if not yielded:
        raise ParserError(str(source), "ANI table is empty")


def read_mag_assignments(
    path: str | os.PathLike[str],
    *,
    sep: str = "\t",
) -> pd.DataFrame:
    """Load MAG→reactor/cohort assignment table."""
    file_path = _as_path(path)
    if file_path.is_dir():
        file_path = resolve_tool_output(
            file_path,
            patterns=("*assignment*.tsv", "mag_assignments.tsv", "*belong*.tsv"),
            label="MAG assignments",
        )
    frame = read_delimited(file_path, sep=sep)
    mag = pick_column(
        frame,
        ("mag_id", "MAG_ID", "genome", "Genome", "Name", "mag"),
        required=True,
        label="mag_id",
    )
    reactors = pick_column(
        frame,
        ("reactors", "Reactors", "reactor", "Reactor", "group", "groups"),
        required=True,
        label="reactors",
    )
    count = pick_column(
        frame,
        ("count", "Count", "n_reactors", "n"),
        required=False,
        label="count",
    )
    reactors_s = frame[reactors].astype(str)
    if count is not None:
        counts = pd.to_numeric(frame[count], errors="coerce")
    else:
        counts = reactors_s.map(
            lambda s: 0 if s in {"", "none", "nan", "None"} else len([x for x in s.split(",") if x])
        )
    out = pd.DataFrame(
        {
            "mag_id": frame[mag].astype(str),
            "reactors": reactors_s,
            "count": counts.astype("Int64"),
        }
    )
    return out.loc[:, list(ASSIGNMENT_COLUMNS)].reset_index(drop=True)


def read_mag_assignments_chunked(
    path: str | os.PathLike[str],
    *,
    chunksize: int = 100_000,
    sep: str = "\t",
) -> Iterator[pd.DataFrame]:
    """Stream MAG-to-reactor/cohort assignments in canonical row blocks."""
    if isinstance(chunksize, bool) or not isinstance(chunksize, int) or chunksize <= 0:
        raise ValidationError("chunksize must be a positive integer")
    source = _as_path(path)
    if source.is_dir():
        source = resolve_tool_output(
            source,
            patterns=("*assignment*.tsv", "mag_assignments.tsv", "*belong*.tsv"),
            label="MAG assignments",
        )
    if not source.exists():
        raise FileNotFoundError(f"MAG assignments not found: {source}")
    try:
        reader = pd.read_csv(source, sep=sep, dtype=str, chunksize=chunksize)
    except Exception as exc:
        raise ParserError(str(source), f"pandas could not stream it: {exc}") from exc
    columns: tuple[str, str, str | None] | None = None
    seen: set[str] = set()
    yielded = False
    for chunk_number, frame in enumerate(reader, start=1):
        if frame.empty:
            continue
        if columns is None:
            columns = (
                pick_column(
                    frame,
                    ("mag_id", "MAG_ID", "genome", "Genome", "Name", "mag"),
                    required=True,
                    label="mag_id",
                ),
                pick_column(
                    frame,
                    ("reactors", "Reactors", "reactor", "Reactor", "group", "groups"),
                    required=True,
                    label="reactors",
                ),
                pick_column(
                    frame, ("count", "Count", "n_reactors", "n"), required=False, label="count"
                ),
            )
        mag_col, reactors_col, count_col = columns
        required = [mag_col, reactors_col]
        if any(column not in frame.columns for column in required) or (
            count_col is not None and count_col not in frame.columns
        ):
            raise ParserError(str(source), "MAG assignment columns changed between chunks")
        mag_ids = frame[mag_col].astype(str).str.strip()
        reactors = frame[reactors_col].astype(str).str.strip()
        if mag_ids.eq("").any() or mag_ids.str.lower().eq("nan").any():
            raise ParserError(str(source), "MAG assignments contain an empty mag_id")
        duplicates = sorted(set(mag_ids).intersection(seen))
        within = mag_ids[mag_ids.duplicated()].unique().tolist()
        if within or duplicates:
            raise ParserError(
                str(source), f"duplicate MAG assignment identifiers: {(within or duplicates)[:5]}"
            )
        seen.update(mag_ids)
        if count_col is not None:
            counts = pd.to_numeric(frame[count_col], errors="coerce")
            if counts.isna().any():
                raise ParserError(str(source), "MAG assignment counts must be numeric")
        else:
            counts = reactors.map(
                lambda text: (
                    0
                    if text.lower() in {"", "none", "nan"}
                    else len([item for item in text.split(",") if item.strip()])
                )
            )
        count_values = counts.to_numpy(dtype=float, copy=False)
        if (
            not np.isfinite(count_values).all()
            or (count_values < 0).any()
            or (count_values != np.floor(count_values)).any()
        ):
            raise ParserError(
                str(source), "MAG assignment counts must be finite non-negative integers"
            )
        result = pd.DataFrame(
            {"mag_id": mag_ids, "reactors": reactors, "count": counts.astype("Int64")}
        ).loc[:, list(ASSIGNMENT_COLUMNS)]
        result = result.reset_index(drop=True)
        result.attrs.update({"source": str(source), "chunk": chunk_number, "chunksize": chunksize})
        yielded = True
        yield result
    if not yielded:
        raise ParserError(str(source), "MAG assignments table is empty")


def read_gene_tpm(
    path: str | os.PathLike[str],
    *,
    assay_type: str = "feature",
    name: str | None = None,
    sep: str = "\t",
    as_tdata: bool = True,
) -> ThetaData | pd.DataFrame:
    """Load gene × sample TPM matrix (index = gene).

    When ``as_tdata`` is true (default), returns samples-as-rows
    :class:`~thetaverse.core.ThetaData`. When false, returns the gene×sample
    frame used by :func:`thetaverse.mag.aggregate_tpm_by_key`.
    """
    file_path = _as_path(path)
    if file_path.is_dir():
        file_path = resolve_tool_output(
            file_path,
            patterns=("*gene*tpm*.tsv", "*tpm*.tsv", "summary_ID_tpm.tsv", "gene_tpm.tsv"),
            label="gene TPM",
        )
    frame = read_delimited(file_path, sep=sep)
    gene = pick_column(
        frame,
        ("Gene", "gene", "Name", "name", "ID", "transcript", "target_id"),
        required=False,
        label="gene",
    )
    mat = frame.set_index(gene) if gene is not None else frame.set_index(frame.columns[0])
    mat.index = mat.index.astype(str)
    mat.index.name = GENE_TPM_INDEX
    mat = numeric_values(mat, source=file_path)
    mat.columns = mat.columns.astype(str)
    if not as_tdata:
        return mat
    # ThetaData is samples × features
    tdata = ThetaData(
        mat.T,
        assay_type=normalize_assay_type(assay_type),
        name=name or "gene_tpm",
    )
    stamp_assay(
        tdata, measurement_type="abundance", unit="TPM", tool="gene_tpm", sources=[file_path]
    )
    tdata.record("io.read_gene_tpm", path=str(file_path), shape=list(tdata.shape))
    return tdata


def read_gene_tpm_chunked(
    path: str | os.PathLike[str],
    *,
    chunksize: int = 100_000,
    assay_type: str = "feature",
    name: str | None = None,
    sep: str = "\t",
) -> Iterator[ThetaData]:
    """Stream a gene-by-sample TPM matrix as feature-partitioned blocks.

    The first column is the gene identifier and every remaining column is a
    sample. Each yielded :class:`~thetaverse.core.ThetaData` contains all
    samples and one disjoint block of genes, so a large ``summary_ID_tpm.tsv``
    can be processed without constructing the complete transposed pandas
    frame. The feature order and sample labels must remain stable across
    chunks; duplicate or non-finite/negative TPM values fail explicitly.

    Directories are resolved using the same output-name conventions as
    :func:`read_gene_tpm`. Use that reader when a complete gene-by-sample frame
    (or ``as_tdata=False``) is required.
    """
    if isinstance(chunksize, bool) or not isinstance(chunksize, int) or chunksize <= 0:
        raise ValidationError("chunksize must be a positive integer")
    source = _as_path(path)
    if source.is_dir():
        source = resolve_tool_output(
            source,
            patterns=("*gene*tpm*.tsv", "*tpm*.tsv", "summary_ID_tpm.tsv", "gene_tpm.tsv"),
            label="gene TPM",
        )
    if not source.exists():
        raise FileNotFoundError(f"gene TPM not found: {source}")
    if not source.is_file():
        raise FileNotFoundError(f"gene TPM is not a file: {source}")

    try:
        reader = pd.read_csv(source, sep=sep, index_col=0, chunksize=chunksize)
    except Exception as exc:
        raise ParserError(str(source), f"pandas could not stream it: {exc}") from exc

    sample_names: list[str] | None = None
    seen_genes: set[str] = set()
    yielded = False
    chunk_number = 0
    try:
        for raw in reader:
            chunk_number += 1
            if raw.empty:
                continue
            genes = raw.index.astype(str).str.strip().tolist()
            if any(not gene for gene in genes):
                raise ParserError(str(source), "gene TPM contains an empty gene identifier")
            duplicated = pd.Index(genes)[pd.Index(genes).duplicated()].unique().tolist()
            if duplicated:
                raise ParserError(str(source), f"duplicate gene identifiers: {duplicated[:5]}")
            overlap = sorted(set(genes).intersection(seen_genes))
            if overlap:
                raise ParserError(
                    str(source), f"duplicate gene identifiers across chunks: {overlap[:5]}"
                )
            seen_genes.update(genes)

            current_samples = [str(column).strip() for column in raw.columns]
            if any(not sample_id for sample_id in current_samples):
                raise ParserError(str(source), "gene TPM contains an empty sample identifier")
            if len(set(current_samples)) != len(current_samples):
                raise ParserError(str(source), "gene TPM contains duplicate sample identifiers")
            if sample_names is None:
                sample_names = current_samples
            elif current_samples != sample_names:
                raise ParserError(str(source), "sample columns changed between chunks")

            numeric = numeric_values(raw, source=source)
            invalid = raw.notna() & numeric.isna()
            if invalid.any().any():
                columns = [str(column) for column in invalid.columns[invalid.any()]]
                raise ParserError(
                    str(source),
                    f"gene TPM contains non-numeric values in sample column(s): {columns[:5]}",
                )
            numeric = numeric.fillna(0.0)
            values = numeric.to_numpy(dtype=float, copy=False)
            if not np.isfinite(values).all():
                raise ParserError(str(source), "gene TPM values must be finite")
            if (values < 0).any():
                raise ParserError(str(source), "gene TPM values must be non-negative")

            matrix = pd.DataFrame(
                values.T,
                index=pd.Index(sample_names, name="sample"),
                columns=pd.Index(genes, name=GENE_TPM_INDEX),
            )
            tdata = ThetaData(
                matrix,
                assay_type=normalize_assay_type(assay_type),
                name=name or "gene_tpm",
            )
            stamp_assay(
                tdata, measurement_type="abundance", unit="TPM", tool="gene_tpm", sources=[source]
            )
            tdata.record(
                "io.read_gene_tpm_chunked",
                path=str(source),
                chunksize=chunksize,
                chunk=chunk_number,
                storage="dense",
                n_samples=tdata.n_obs,
                n_features=tdata.n_vars,
            )
            yielded = True
            yield tdata
    except ParserError:
        raise
    except (OSError, TypeError, ValueError) as exc:
        raise ParserError(str(source), f"pandas could not read it incrementally: {exc}") from exc

    if not yielded:
        raise ParserError(str(source), "gene TPM table is empty")
