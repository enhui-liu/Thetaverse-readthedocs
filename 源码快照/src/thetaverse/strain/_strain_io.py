"""Readers for strain-level profiling tools (inStrain, StrainScan).

These parsers turn tool tables into :class:`~thetaverse.core.ThetaData` objects
with ``assay_type="strain"``. Column names follow common inStrain / StrainScan
exports so synthetic fixtures and real outputs share one code path. No external
binaries are required to *read* results.
"""

from __future__ import annotations

import os
from collections.abc import Iterator, Sequence
from pathlib import Path
from typing import Any, Literal

import numpy as np
import pandas as pd

from ..core.exceptions import ParserError, ValidationError
from ..core.logging import get_logger
from ..core.ontology import normalize_assay_type
from ..core.thetadata import ThetaData
from ..io._shared import long_to_tdata, pick_column, read_delimited, resolve_tool_output

__all__ = [
    "comparisons_to_distance",
    "read_instrain",
    "read_instrain_compare",
    "read_instrain_compare_chunked",
    "read_instrain_profile",
    "read_instrain_profile_chunked",
    "read_strainscan",
    "read_strainscan_chunked",
]

_logger = get_logger(__name__)

_GENOME_COLUMNS = ("genome", "genome_name", "scaffold", "reference", "bin", "mag")
_SAMPLE_COLUMNS = ("sample", "sample_id", "Sample", "name")
_VALUE_COLUMNS = (
    "coverage",
    "breadth",
    "relative_abundance",
    "abundance",
    "nucl_diversity",
    "detected_percent",
    "count",
)
_COMPARE_A = ("name1", "genome1", "sample1", "bin1", "a", "query")
_COMPARE_B = ("name2", "genome2", "sample2", "bin2", "b", "ref", "reference")
_POPANI_COLUMNS = ("popANI", "popani", "ani", "ANI", "mean_popANI")
_CONANI_COLUMNS = ("conANI", "conani", "consensus_ANI")

_PROFILE_PATTERNS = (
    "*genome_info*.tsv",
    "*genomeWide_info*.tsv",
    "*_genome_info.tsv",
    "genome_info.tsv",
    "*instrain*profile*.tsv",
    "*strain*profile*.tsv",
)
_COMPARE_PATTERNS = (
    "*comparisonsTable*.tsv",
    "*compare*.tsv",
    "*popANI*.tsv",
    "*instrain*compare*.tsv",
)


def read_instrain(
    path: str | os.PathLike[str],
    *,
    kind: Literal["profile", "compare", "auto"] = "auto",
    **kwargs: Any,
) -> ThetaData:
    """Read inStrain output (profile or pairwise compare) into a ThetaData.

    Parameters
    ----------
    path
        File or directory. Directories are scanned for genome_info / compare
        tables.
    kind
        ``"profile"`` → samples × genomes coverage-like matrix;
        ``"compare"`` → identity matrix stored as distance in ``obsp`` with a
        unit diagonal presence tdata; ``"auto"`` detects from filename/columns.
    **kwargs
        Forwarded to the specialised reader.
    """
    resolved = Path(path).expanduser()
    if kind == "auto":
        kind = _detect_instrain_kind(resolved)
    if kind == "compare":
        return read_instrain_compare(resolved, **kwargs)
    return read_instrain_profile(resolved, **kwargs)


def read_instrain_profile(
    path: str | os.PathLike[str],
    *,
    assay_type: str = "strain",
    name: str | None = None,
    value: str | None = None,
    sample: str | None = None,
    sep: str = "\t",
) -> ThetaData:
    """Build a samples × genomes strain profile from inStrain genome_info tables.

    Accepts:

    * one TSV with columns ``sample``, ``genome``, and a value column
      (``coverage`` preferred);
    * one TSV with only ``genome`` + value (single-sample; sample name from
      the filename stem);
    * a directory of per-sample ``*genome_info*.tsv`` files.
    """
    file_path = _resolve_strain_file(path, _PROFILE_PATTERNS, label="inStrain profile")
    frames = _load_profile_frames(file_path, sep=sep)
    if not frames:
        raise ParserError(str(file_path), "no genome_info rows found")

    long = pd.concat(frames, ignore_index=True)
    sample_col = sample or pick_column(long, _SAMPLE_COLUMNS, required=True, label="sample")
    genome_col = pick_column(long, _GENOME_COLUMNS, required=True, label="genome")
    value_col = value or pick_column(long, _VALUE_COLUMNS, required=False, label="value")
    if value_col is None:
        long["_value"] = 1.0
        value_col = "_value"

    long[value_col] = pd.to_numeric(long[value_col], errors="coerce").fillna(0.0)
    tdata = long_to_tdata(
        long,
        sample_col=sample_col,
        feature_col=genome_col,
        value_col=value_col,
        assay_type=normalize_assay_type(assay_type),
        name=name or "instrain_profile",
    )
    # Carry extra genome metrics as var when unique per genome
    for col in ("breadth", "nucl_diversity", "length", "true_scaffolds"):
        if col in long.columns and col != value_col:
            try:
                meta = long.groupby(genome_col)[col].first()
                tdata.var[col] = meta.reindex(tdata.var_names)
            except Exception:  # pragma: no cover
                pass
    tdata.record(
        "io.read_instrain_profile",
        path=str(file_path),
        value=value_col,
        shape=list(tdata.shape),
    )
    return tdata


def read_instrain_profile_chunked(
    path: str | os.PathLike[str],
    *,
    chunksize: int = 100_000,
    value: str | None = None,
    sample: str | None = None,
    sep: str = "\t",
) -> Iterator[pd.DataFrame]:
    """Stream inStrain profile rows as canonical ``sample``/``genome`` blocks.

    This boundary is for one merged ``genome_info``-style file. A directory is
    rejected because independently chunking per-sample outputs cannot provide
    a trustworthy shared axis. Each yielded frame contains the selected value
    column and any available per-genome metrics; repeated sample/genome pairs
    are left visible for explicit downstream aggregation.
    """
    if isinstance(chunksize, bool) or not isinstance(chunksize, int) or chunksize <= 0:
        raise ValidationError("chunksize must be a positive integer")
    source = Path(path).expanduser()
    if not source.exists():
        raise FileNotFoundError(f"inStrain profile not found: {source}")
    if not source.is_file():
        raise ValidationError(
            "read_instrain_profile_chunked accepts one profile file; use read_instrain_profile for directories"
        )
    try:
        reader = pd.read_csv(source, sep=sep, dtype=str, chunksize=chunksize)
    except Exception as exc:
        raise ParserError(str(source), f"pandas could not stream it: {exc}") from exc

    sample_col: str | None = None
    genome_col: str | None = None
    value_col: str | None = value
    yielded = False
    for chunk_number, frame in enumerate(reader, start=1):
        if frame.empty:
            continue
        if sample_col is None:
            detected_sample = pick_column(frame, _SAMPLE_COLUMNS, required=False, label="sample")
            sample_col = "_sample" if sample is not None else detected_sample
            genome_col = pick_column(frame, _GENOME_COLUMNS, required=True, label="genome")
            if sample_col is None:
                sample_col = "_sample"
            value_col = value_col or pick_column(
                frame, _VALUE_COLUMNS, required=False, label="value"
            )
            if value_col is None:
                value_col = "_value"
        assert sample_col is not None and genome_col is not None and value_col is not None
        if sample_col == "_sample":
            frame = frame.copy()
            frame.insert(0, sample_col, sample or source.stem)
        if sample_col not in frame.columns or genome_col not in frame.columns:
            raise ParserError(str(source), "inStrain profile columns changed between chunks")
        if value_col not in frame.columns:
            if value_col != "_value":
                raise ParserError(
                    str(source), f"inStrain value column {value_col!r} changed between chunks"
                )
            frame = frame.copy()
            frame[value_col] = 1.0

        samples = frame[sample_col].astype(str).str.strip()
        genomes = frame[genome_col].astype(str).str.strip()
        if (
            samples.eq("").any()
            or genomes.eq("").any()
            or samples.str.lower().eq("nan").any()
            or genomes.str.lower().eq("nan").any()
        ):
            raise ParserError(
                str(source), "inStrain profile contains an empty sample or genome label"
            )
        selected = pd.DataFrame({"sample": samples, "genome": genomes})
        numeric_value = pd.to_numeric(frame[value_col], errors="coerce")
        if numeric_value.isna().any():
            raise ParserError(str(source), f"inStrain value column {value_col!r} is not numeric")
        values = numeric_value.to_numpy(dtype=float, copy=False)
        if not np.isfinite(values).all() or (values < 0).any():
            raise ParserError(
                str(source), "inStrain profile values must be finite and non-negative"
            )
        selected["value"] = values
        for column in ("breadth", "nucl_diversity", "length", "true_scaffolds"):
            if column in frame.columns:
                selected[column] = frame[column].to_numpy()
        selected.attrs.update(
            {
                "source": str(source),
                "chunk": chunk_number,
                "chunksize": chunksize,
                "value": value_col,
            }
        )
        yielded = True
        yield selected
    if not yielded:
        raise ParserError(str(source), "inStrain profile is empty")


def read_instrain_compare(
    path: str | os.PathLike[str],
    *,
    assay_type: str = "strain",
    name: str | None = None,
    metric: str = "popANI",
    as_distance: bool = True,
    sep: str = "\t",
) -> ThetaData:
    """Read an inStrain comparisons table.

    Builds a ThetaData whose observations are the unique entities in
    ``name1``/``name2`` (samples or genomes). When ``as_distance`` is true,
    ``1 - popANI`` (or the chosen metric) is stored in ``obsp[metric]`` so
    PCoA / PERMANOVA work without further conversion. The active matrix ``X``
    is an identity (presence) matrix of the same order.
    """
    file_path = _resolve_strain_file(path, _COMPARE_PATTERNS, label="inStrain compare")
    frame = read_delimited(file_path, sep=sep)
    col_a = pick_column(frame, _COMPARE_A, required=True, label="name1")
    col_b = pick_column(frame, _COMPARE_B, required=True, label="name2")
    metric_candidates = (metric, *_POPANI_COLUMNS, *_CONANI_COLUMNS)
    metric_col = pick_column(frame, metric_candidates, required=True, label="ani metric")
    values = pd.to_numeric(frame[metric_col], errors="coerce")
    if values.isna().all():
        raise ParserError(str(file_path), f"metric column {metric_col!r} is non-numeric")

    labels = pd.Index(sorted(set(frame[col_a].astype(str)) | set(frame[col_b].astype(str))))
    n = len(labels)
    if n < 2:
        raise ValidationError("compare table needs at least two entities")

    # Presence matrix (identity) keeps ThetaData valid for diversity ops
    eye = pd.DataFrame(np.eye(n), index=labels, columns=labels)
    tdata = ThetaData(
        eye,
        assay_type=normalize_assay_type(assay_type),
        name=name or "instrain_compare",
    )
    if as_distance:
        dist = comparisons_to_distance(
            frame,
            name1=col_a,
            name2=col_b,
            metric=metric_col,
            labels=labels,
        )
        key = metric_col
        # Store both ANI and distance forms
        tdata.obsp[key] = dist
        if metric_col.lower().replace("_", "") in {"popani", "conani", "ani"}:
            tdata.obsp["popANI_distance"] = dist
        tdata.uns["instrain_comparisons"] = frame
    tdata.record(
        "io.read_instrain_compare",
        path=str(file_path),
        metric=metric_col,
        n_entities=n,
        n_pairs=len(frame),
    )
    return tdata


def read_instrain_compare_chunked(
    path: str | os.PathLike[str],
    *,
    chunksize: int = 100_000,
    metric: str = "popANI",
    sep: str = "\t",
) -> Iterator[pd.DataFrame]:
    """Stream an inStrain comparisons table as validated pairwise blocks.

    The complete :func:`read_instrain_compare` reader materialises a square
    distance matrix, which is necessarily :math:`O(n^2)` in the number of
    entities.  This boundary is the bounded-memory alternative for pipelines
    that aggregate or filter pairwise comparisons before constructing a
    distance matrix.  Each yielded frame has canonical ``name1``, ``name2``,
    ``metric`` and ``distance`` columns; additional input columns are retained
    for auditability.  Entity labels and metric-column spelling are fixed from
    the first chunk, and malformed later chunks fail explicitly.

    Directories are resolved with the same inStrain output conventions as
    :func:`read_instrain_compare`.  The metric is interpreted as a similarity
    and converted to ``distance = 1 - metric``.  Values must be finite and in
    ``[0, 1]``; use :func:`comparisons_to_distance` directly when a different
    scale or distance semantics are required.
    """
    if isinstance(chunksize, bool) or not isinstance(chunksize, int) or chunksize <= 0:
        raise ValidationError("chunksize must be a positive integer")
    source = _resolve_strain_file(
        Path(path).expanduser(), _COMPARE_PATTERNS, label="inStrain compare"
    )
    try:
        reader = pd.read_csv(source, sep=sep, dtype=str, chunksize=chunksize)
    except Exception as exc:
        raise ParserError(str(source), f"pandas could not stream it: {exc}") from exc

    col_a: str | None = None
    col_b: str | None = None
    metric_col: str | None = None
    yielded = False
    for chunk_number, frame in enumerate(reader, start=1):
        if frame.empty:
            continue
        if col_a is None:
            col_a = pick_column(frame, _COMPARE_A, required=True, label="name1")
            col_b = pick_column(frame, _COMPARE_B, required=True, label="name2")
            metric_col = pick_column(
                frame,
                (metric, *_POPANI_COLUMNS, *_CONANI_COLUMNS),
                required=True,
                label="ani metric",
            )
        assert col_a is not None and col_b is not None and metric_col is not None
        if (
            col_a not in frame.columns
            or col_b not in frame.columns
            or metric_col not in frame.columns
        ):
            raise ParserError(str(source), "inStrain comparison columns changed between chunks")

        names_a = frame[col_a].astype(str).str.strip()
        names_b = frame[col_b].astype(str).str.strip()
        if (
            names_a.eq("").any()
            or names_b.eq("").any()
            or names_a.str.lower().eq("nan").any()
            or names_b.str.lower().eq("nan").any()
        ):
            raise ParserError(str(source), "inStrain comparisons contain an empty entity label")
        values = pd.to_numeric(frame[metric_col], errors="coerce")
        if values.isna().any():
            raise ParserError(str(source), f"inStrain metric column {metric_col!r} is not numeric")
        numeric = values.to_numpy(dtype=float, copy=False)
        if not np.isfinite(numeric).all() or (numeric < 0).any() or (numeric > 1).any():
            raise ParserError(
                str(source), "inStrain similarity values must be finite numbers in [0, 1]"
            )

        result = frame.copy()
        # Keep the original tool columns for provenance, but avoid duplicate
        # labels when an output already uses the canonical names.
        result["name1"] = names_a.to_numpy()
        result["name2"] = names_b.to_numpy()
        result["metric"] = numeric
        result["distance"] = 1.0 - numeric
        result.attrs.update(
            {
                "source": str(source),
                "chunk": chunk_number,
                "chunksize": chunksize,
                "metric": metric_col,
                "distance_semantics": "1 - similarity",
            }
        )
        yielded = True
        yield result
    if not yielded:
        raise ParserError(str(source), "inStrain comparison table is empty")


def comparisons_to_distance(
    frame: pd.DataFrame,
    *,
    name1: str = "name1",
    name2: str = "name2",
    metric: str = "popANI",
    labels: pd.Index | Sequence[str] | None = None,
    identity_is_similarity: bool = True,
) -> pd.DataFrame:
    """Convert a pairwise ANI/compare table into a square distance matrix.

    By default treats ``metric`` as a **similarity** in ``[0, 1]`` and returns
    ``1 - metric`` (zeros on the diagonal).
    """
    if name1 not in frame.columns or name2 not in frame.columns:
        raise ValidationError(f"compare frame needs {name1!r} and {name2!r}")
    if metric not in frame.columns:
        raise ValidationError(f"compare frame has no metric column {metric!r}")

    a = frame[name1].astype(str)
    b = frame[name2].astype(str)
    vals = pd.to_numeric(frame[metric], errors="coerce")
    labels = pd.Index(sorted(set(a) | set(b))) if labels is None else pd.Index(list(labels))

    n = len(labels)
    mat = np.full((n, n), np.nan, dtype=float)
    index = {lab: i for i, lab in enumerate(labels)}
    for x, y, v in zip(a, b, vals):
        if pd.isna(v) or x not in index or y not in index:
            continue
        i, j = index[x], index[y]
        d = float(1.0 - v) if identity_is_similarity else float(v)
        mat[i, j] = d
        mat[j, i] = d
    np.fill_diagonal(mat, 0.0)
    # Fill missing pairs with max observed distance (conservative)
    if np.isnan(mat).any():
        finite = mat[~np.isnan(mat)]
        fill = float(finite.max()) if finite.size else 1.0
        mat = np.where(np.isnan(mat), fill, mat)
        np.fill_diagonal(mat, 0.0)
    return pd.DataFrame(mat, index=labels, columns=labels)


def read_strainscan(
    path: str | os.PathLike[str],
    *,
    assay_type: str = "strain",
    name: str | None = None,
    sep: str = "\t",
) -> ThetaData:
    """Read a StrainScan-style sample × strain abundance table (long or wide)."""
    file_path = Path(path).expanduser()
    if file_path.is_dir():
        file_path = resolve_tool_output(
            file_path,
            patterns=(
                "*strainscan*.tsv",
                "*strain*abundance*.tsv",
                "*strains*.tsv",
            ),
            label="StrainScan",
        )
    frame = read_delimited(file_path, sep=sep)
    # Wide: first column strain, remaining samples
    sample_col = pick_column(frame, _SAMPLE_COLUMNS, required=False, label="sample")
    strain_col = pick_column(
        frame,
        ("strain", "Strain", "genome", "sgb", "clade_name", "taxon"),
        required=False,
        label="strain",
    )
    if sample_col and strain_col:
        value_col = pick_column(frame, _VALUE_COLUMNS, required=False, label="value")
        if value_col is None:
            # any remaining numeric column
            numeric = [c for c in frame.columns if c not in {sample_col, strain_col}]
            if not numeric:
                raise ParserError(str(file_path), "no abundance column for StrainScan")
            value_col = numeric[0]
        tdata = long_to_tdata(
            frame,
            sample_col=sample_col,
            feature_col=strain_col,
            value_col=value_col,
            assay_type=normalize_assay_type(assay_type),
            name=name or "strainscan",
        )
    else:
        # wide matrix: index = strain, columns = samples → transpose
        idx_col = strain_col or frame.columns[0]
        mat = frame.set_index(idx_col)
        for c in mat.columns:
            mat[c] = pd.to_numeric(mat[c], errors="coerce")
        mat = mat.fillna(0.0).T
        mat.index = mat.index.astype(str)
        mat.columns = mat.columns.astype(str)
        tdata = ThetaData(
            mat,
            assay_type=normalize_assay_type(assay_type),
            name=name or "strainscan",
        )
    tdata.record("io.read_strainscan", path=str(file_path), shape=list(tdata.shape))
    return tdata


def read_strainscan_chunked(
    path: str | os.PathLike[str],
    *,
    chunksize: int = 100_000,
    assay_type: str = "strain",
    name: str | None = None,
    sep: str = "\t",
) -> Iterator[ThetaData]:
    """Stream a wide StrainScan abundance table as strain feature blocks.

    The input must have strains in the first column and samples in the
    remaining columns. Long ``sample/strain/value`` tables are rejected rather
    than silently interpreted as a feature matrix, and directories are left to
    :func:`read_strainscan` for explicit discovery.
    """
    if isinstance(chunksize, bool) or not isinstance(chunksize, int) or chunksize <= 0:
        raise ValidationError("chunksize must be a positive integer")
    source = Path(path).expanduser()
    if not source.exists():
        raise FileNotFoundError(f"StrainScan table not found: {source}")
    if not source.is_file():
        raise ValidationError(
            "read_strainscan_chunked accepts one wide table; use read_strainscan for directory or long-table input"
        )
    try:
        reader = pd.read_csv(source, sep=sep, dtype=str, chunksize=chunksize)
    except Exception as exc:
        raise ParserError(str(source), f"pandas could not stream it: {exc}") from exc

    strain_col: str | None = None
    sample_cols: list[str] | None = None
    seen: set[str] = set()
    yielded = False
    for chunk_number, frame in enumerate(reader, start=1):
        if frame.empty:
            continue
        if strain_col is None:
            possible_sample = pick_column(frame, _SAMPLE_COLUMNS, required=False, label="sample")
            possible_strain = pick_column(
                frame,
                ("strain", "Strain", "genome", "sgb", "clade_name", "taxon"),
                required=False,
                label="strain",
            )
            if possible_sample is not None and possible_strain is not None:
                raise ValidationError(
                    "read_strainscan_chunked only supports wide tables; use read_strainscan for long input"
                )
            strain_col = possible_strain or str(frame.columns[0])
            sample_cols = [str(column) for column in frame.columns if str(column) != strain_col]
            if not sample_cols:
                raise ParserError(str(source), "no sample abundance columns in StrainScan table")
        assert strain_col is not None and sample_cols is not None
        if strain_col not in frame.columns or any(
            column not in frame.columns for column in sample_cols
        ):
            raise ParserError(str(source), "StrainScan columns changed between chunks")
        labels = frame[strain_col].astype(str).str.strip()
        if labels.eq("").any() or labels.str.lower().eq("nan").any():
            raise ParserError(str(source), "StrainScan contains an empty strain identifier")
        duplicates = labels[labels.duplicated()].unique().tolist()
        overlap = sorted(set(labels).intersection(seen))
        if duplicates or overlap:
            raise ParserError(
                str(source),
                f"duplicate StrainScan strain identifiers: {(duplicates or overlap)[:5]}",
            )
        seen.update(labels)
        raw_values = frame[sample_cols]
        numeric = raw_values.apply(pd.to_numeric, errors="coerce")
        invalid = raw_values.notna() & numeric.isna()
        if invalid.any().any():
            raise ParserError(str(source), "StrainScan abundance values must be numeric")
        numeric = numeric.fillna(0.0)
        values = numeric.to_numpy(dtype=float, copy=False)
        if not np.isfinite(values).all() or (values < 0).any():
            raise ParserError(
                str(source), "StrainScan abundance values must be finite and non-negative"
            )
        matrix = numeric.T
        matrix.index = pd.Index(sample_cols, name="sample")
        matrix.columns = pd.Index(labels, name="strain")
        tdata = ThetaData(
            matrix,
            assay_type=normalize_assay_type(assay_type),
            name=name or "strainscan",
        )
        tdata.record(
            "io.read_strainscan_chunked",
            path=str(source),
            chunksize=chunksize,
            chunk=chunk_number,
            shape=list(tdata.shape),
        )
        yielded = True
        yield tdata
    if not yielded:
        raise ParserError(str(source), "StrainScan table is empty")


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------


def _detect_instrain_kind(path: Path) -> Literal["profile", "compare"]:
    text = path.name.lower() if path.is_file() else path.as_posix().lower()
    if any(tok in text for tok in ("compare", "popani", "comparisonstable")):
        return "compare"
    if path.is_file():
        try:
            head = read_delimited(path, sep="\t", nrows=5)
            cols = {c.lower() for c in head.columns}
            if {"name1", "name2"} <= cols or {"genome1", "genome2"} <= cols:
                return "compare"
        except Exception:
            pass
    return "profile"


def _resolve_strain_file(
    path: str | os.PathLike[str],
    patterns: Sequence[str],
    *,
    label: str,
) -> Path:
    file_path = Path(path).expanduser()
    if file_path.is_file():
        return file_path
    if not file_path.is_dir():
        raise FileNotFoundError(f"{label}: no such path: {file_path}")
    try:
        return resolve_tool_output(file_path, patterns=tuple(patterns), label=label)
    except Exception as exc:
        # Also search one level of sample subdirectories
        matches = []
        for pattern in patterns:
            matches.extend(sorted(file_path.glob(pattern)))
            matches.extend(sorted(file_path.glob(f"*/{pattern}")))
        matches = [m for m in matches if m.is_file()]
        if matches:
            return matches[0]
        raise FileNotFoundError(
            f"{label}: no files matching {list(patterns)} under {file_path}"
        ) from exc


def _load_profile_frames(path: Path, *, sep: str) -> list[pd.DataFrame]:
    """Load one or many genome_info tables into long frames with a sample column."""
    if path.is_file():
        frame = read_delimited(path, sep=sep)
        if pick_column(frame, _SAMPLE_COLUMNS, required=False, label="sample") is None:
            # invent sample from filename
            sample = path.stem.replace("_genome_info", "").replace("genome_info", "sample")
            if not sample or (sample == path.stem and "genome" in path.stem.lower()):
                sample = path.parent.name if path.parent.name not in {".", ""} else "S01"
            frame = frame.copy()
            frame.insert(0, "sample", sample)
        return [frame]

    frames: list[pd.DataFrame] = []
    for pattern in _PROFILE_PATTERNS:
        for hit in sorted(path.glob(pattern)) + sorted(path.glob(f"*/{pattern}")):
            if not hit.is_file():
                continue
            try:
                frames.extend(_load_profile_frames(hit, sep=sep))
            except Exception as exc:  # pragma: no cover
                _logger.warning("skipping %s: %s", hit, exc)
    return frames
