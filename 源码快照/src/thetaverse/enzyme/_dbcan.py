"""Read dbCAN CAZyme annotation output into a :class:`~thetaverse.core.ThetaData`.

ThetaVerse's dbCAN table layout distils raw dbCAN run directories (overview,
DIAMOND and HMMER outputs) into a fixed set of tab-separated summaries:

``<prefix>_hits.tsv``
    Long hit table, one row per (sample, query, family, tool) hit, with the
    columns ``sample query family class coverage tool source_file
    raw_annotation score``.
``<prefix>_family_counts.tsv`` / ``<prefix>_counts.tsv``
    Sample-by-CAZy-family count matrix. The second name is a byte-identical
    legacy alias of the first, kept so older pipelines keep working.
``<prefix>_class_counts.tsv``
    Sample-by-CAZy-class count matrix (``GH``, ``GT``, ``PL``, ``CE``, ``AA``,
    ``CBM``).
``<prefix>_family_counts_long.tsv`` / ``<prefix>_class_counts_long.tsv``
    The same matrices tidied to ``<group> <feature> count``, with zero cells
    dropped.

:func:`read_dbcan` reads any of those back. Counting rows of the long hit table
reproduces the wide matrices exactly, because the wide matrices are also built
by counting hit rows, so the two routes into a ThetaData agree.
"""

from __future__ import annotations

import os
import re
from collections.abc import Iterator, Sequence
from pathlib import Path
from typing import Literal

import numpy as np
import pandas as pd

from ..core.exceptions import ParserError, ValidationError
from ..core.logging import get_logger
from ..core.thetadata import ThetaData
from ..io._contracts import numeric_values, stamp_assay
from ..io._shared import (
    long_to_tdata,
    pick_column,
    read_delimited,
    resolve_tool_output,
    wide_to_tdata,
)

__all__ = ["read_dbcan", "read_dbcan_chunked"]

_logger = get_logger(__name__)

Level = Literal["family", "class"]
Table = Literal["auto", "hits", "counts"]

#: Glob patterns for the long hit table, most specific first.
_HIT_PATTERNS: tuple[str, ...] = ("*dbcan_hits.tsv", "*_hits.tsv", "*hits*.tsv")

#: dbCAN 2.x runs write per-gene ``overview.txt`` verdicts instead of the
#: long hit table; it is a fallback so a dbCAN 3 directory keeps preferring
#: its richer, sample-aware outputs.
_OVERVIEW_PATTERNS: tuple[str, ...] = ("overview*.txt", "overview*.tsv")

#: Tool-verdict columns of ``overview.txt``; cells are ``-`` or ``+``-joined
#: CAZy families.
_OVERVIEW_TOOL_COLUMNS: tuple[str, ...] = ("HMMER", "dbCAN_sub", "DIAMOND")

#: Glob patterns for the wide count matrix of each level. ``*dbcan_counts.tsv``
#: is the legacy alias of the family matrix; there is deliberately no bare
#: ``*_counts.tsv`` fallback, since that would also match the class matrix and
#: silently hand back class counts labelled as families.
_COUNT_PATTERNS: dict[str, tuple[str, ...]] = {
    "family": ("*family_counts.tsv", "*dbcan_counts.tsv"),
    "class": ("*class_counts.tsv",),
}

#: Column names that may hold the sample identifier. The workflow uses whatever
#: ``--group-col`` was given, defaulting to ``sample``.
_SAMPLE_CANDIDATES: tuple[str, ...] = ("sample", "sample_id", "bin", "genome", "group")

#: Column names that may hold the feature label, per level.
_FEATURE_CANDIDATES: dict[str, tuple[str, ...]] = {
    "family": ("family", "cazy_family"),
    "class": ("class", "cazy_class"),
}

#: Column holding an explicit abundance in the ``*_counts_long.tsv`` tables.
_VALUE_CANDIDATES: tuple[str, ...] = ("count",)

#: Columns that only ever occur in a per-hit table. Their presence proves the
#: file is long even when the requested feature column is missing, so a
#: truncated hit table fails loudly instead of being mistaken for a matrix
#: whose features happen to be called ``query`` and ``coverage``.
_LONG_MARKERS: frozenset[str] = frozenset(
    {"query", "tool", "source_file", "raw_annotation", "score", "coverage", "count"}
)


def _family_to_class(family: object) -> str | None:
    """Return the CAZy class prefix of a family label, e.g. ``GH13`` -> ``GH``.

    A class annotation derived here matches the one written into the summary
    tables.
    """
    if family is None or pd.isna(family):
        return None
    match = re.match(r"^([A-Za-z]+)", str(family).strip())
    return match.group(1).upper() if match else None


def _require_column(
    frame: pd.DataFrame, candidates: Sequence[str], *, source: os.PathLike[str] | str, label: str
) -> str:
    """Resolve a required column, re-raising so the error names the real file."""
    try:
        column = pick_column(frame, candidates, required=True, label=label)
    except ParserError as exc:
        raise ParserError(str(source), exc.reason) from exc
    if column is None:  # pragma: no cover - required=True always raises instead
        raise ParserError(str(source), f"no {label} found")
    return column


def _looks_overview(frame: pd.DataFrame) -> bool:
    """Decide whether ``frame`` is a dbCAN 2.x ``overview.txt`` table."""
    normalized = {str(column).strip().lower() for column in frame.columns}
    return "gene id" in normalized and "#oftools" in normalized


def _overview_to_long(
    frame: pd.DataFrame,
    *,
    level: str,
    sample_label: str,
) -> pd.DataFrame:
    """Explode ``overview.txt`` verdicts into one row per gene/family pair.

    A gene contributes at most one row per family even when several tools
    agree on it, so counting rows equals counting genes — the same semantics
    as the gene-count matrices.
    """
    gene_column = next(c for c in frame.columns if str(c).strip().lower() == "gene id")
    tool_columns = [c for c in frame.columns if str(c).strip() in _OVERVIEW_TOOL_COLUMNS]
    if not tool_columns:
        raise ParserError("overview.txt", "no HMMER/dbCAN_sub/DIAMOND verdict columns found")
    pairs: list[tuple[str, str]] = []
    for gene, row in zip(frame[gene_column].astype(str), frame[tool_columns].astype(str).values):
        families: set[str] = set()
        for cell in row:
            for token in str(cell).split("+"):
                token = token.strip()
                if token and token != "-":
                    # A protein-domain interval or subfamily is not a new
                    # CAZy family. Native evidence remains available through
                    # cazyme.read_dbcan_annotations for domain-level analyses.
                    match = re.fullmatch(
                        r"(AA|CBM|CE|GH|GT|PL)(\d+)(?:_\d+)?(?:\(\d+-\d+\))?", token
                    )
                    if match is None:
                        raise ParserError(
                            "overview.txt", f"unsupported CAZy family token {token!r}"
                        )
                    families.add(match[1] + match[2])
        features: set[str] = set()
        for family in families:
            feature = _family_to_class(family) if level == "class" else family
            if feature is None:
                raise ParserError("overview.txt", f"could not derive CAZy class for {family!r}")
            features.add(feature)
        for feature in sorted(features):
            pairs.append((str(gene), feature))
    if not pairs:
        raise ParserError("overview.txt", "no CAZy family verdicts in overview table")
    return pd.DataFrame(
        {
            "sample": [sample_label] * len(pairs),
            level: [family for _, family in pairs],
            "gene": [gene for gene, _ in pairs],
        }
    )


def _looks_long(frame: pd.DataFrame, level: str) -> bool:
    """Decide whether ``frame`` is a long hit/tidy table rather than a matrix.

    A long table names its feature column ``family`` or ``class``, or carries
    one of the per-hit columns the workflow writes. A wide matrix instead uses
    the CAZy labels themselves as column headers (``GH13``, ``GT2``, ...), none
    of which can collide with those names.
    """
    normalised = {str(column).strip().lower() for column in frame.columns}
    markers = {*_FEATURE_CANDIDATES[level], *_LONG_MARKERS}
    return bool(normalised & markers)


def _from_long(
    frame: pd.DataFrame,
    *,
    source: os.PathLike[str] | str,
    level: str,
    assay_type: str,
    name: str,
    samples: Sequence[str] | None,
) -> ThetaData:
    """Pivot ``dbcan_hits.tsv`` (or a ``*_counts_long.tsv``) into a ThetaData."""
    sample_col = pick_column(frame, _SAMPLE_CANDIDATES, required=False, label="sample column")
    if sample_col is None:
        sample_col = str(frame.columns[0])
        _logger.info(
            "dbcan: no recognised sample column in %s, using the first column %r",
            source,
            sample_col,
        )
    feature_col = _require_column(
        frame, _FEATURE_CANDIDATES[level], source=source, label=f"CAZy {level} column"
    )
    # The hit table has one row per hit and no abundance column, so rows are
    # counted; the tidy ``*_counts_long.tsv`` tables carry the count explicitly.
    value_col = pick_column(frame, _VALUE_CANDIDATES, required=False)

    work = frame.copy()
    if value_col is not None:
        # The tidy tables store whole counts as integers, and long_to_tdata
        # pivots with fill_value=0.0; filling an integer block with a float is
        # deprecated in pandas 3 and raises under the project's warning filter.
        # Handing it a float column sidesteps that without changing any value.
        work[value_col] = numeric_values(work[value_col], source=source)

    var_columns: tuple[str, ...] = ()
    if level == "family":
        class_col = pick_column(frame, _FEATURE_CANDIDATES["class"], required=False)
        if class_col is None:
            work["class"] = work[feature_col].map(_family_to_class)
            class_col = "class"
        var_columns = (class_col,)

    try:
        return long_to_tdata(
            work,
            sample_col=sample_col,
            feature_col=feature_col,
            value_col=value_col,
            assay_type=assay_type,
            name=name,
            var_columns=var_columns,
            samples=samples,
            measurement_type="annotation_count",
            unit="hits",
        )
    except ParserError as exc:
        raise ParserError(str(source), exc.reason) from exc


def _from_wide(
    frame: pd.DataFrame,
    *,
    source: os.PathLike[str] | str,
    level: str,
    assay_type: str,
    name: str,
    samples: Sequence[str] | None,
) -> ThetaData:
    """Turn a ``*_counts.tsv`` matrix into a ThetaData, attaching the CAZy class."""
    index_col = str(frame.columns[0])
    work = frame.set_index(index_col)
    work.index = work.index.astype(str)

    if samples is not None:
        wanted = [str(sample) for sample in samples]
        missing = [sample for sample in wanted if sample not in work.index]
        if missing:
            _logger.info(
                "dbcan: %d sample(s) absent from %s are represented as all-zero rows: %s",
                len(missing),
                source,
                ", ".join(missing[:5]),
            )
        work = work.reindex(wanted, fill_value=0.0)

    try:
        tdata = wide_to_tdata(
            numeric_values(work, source=source),
            assay_type=assay_type,
            name=name,
            measurement_type="annotation_count",
            unit="hits",
        )
    except ParserError as exc:
        raise ParserError(str(source), exc.reason) from exc

    if level == "family":
        var = tdata.var.copy()
        var["class"] = [_family_to_class(feature) for feature in tdata.var_names]
        tdata.var = var
    return tdata


def read_dbcan(
    path: str | os.PathLike[str],
    *,
    assay_type: str = "cazyme",
    name: str | None = None,
    samples: Sequence[str] | None = None,
    level: Level = "family",
    table: Table = "auto",
    entity_type: str | None = None,
    tool_version: str | None = None,
    database_version: str | None = None,
) -> ThetaData:
    """Read dbCAN summary output into a samples-by-CAZymes tdata.

    Parameters
    ----------
    path
        Either a specific file from the dbCAN summary layout
        (``dbcan_hits.tsv``, ``dbcan_family_counts.tsv``, ``dbcan_counts.tsv``,
        ``dbcan_class_counts.tsv`` or a ``*_counts_long.tsv``), a dbCAN 2.x
        ``overview.txt`` per-gene verdict table, or a directory holding them,
        which is searched (the 2.x overview is a fallback: gene counts are
        derived from its HMMER/dbCAN_sub/DIAMOND verdicts).
    assay_type
        Value for :attr:`~thetaverse.core.ThetaData.assay_type`.
    name
        Assay label. Defaults to ``"dbcan_<level>"``.
    samples
        Full list of samples the ThetaData should represent. Samples that were
        searched but yielded no CAZyme hit become all-zero rows, which is not
        the same statement as leaving them out entirely.
    level
        ``"family"`` for CAZy families (``GH13``, ``GT2``, ...) or ``"class"``
        for the six CAZy classes (``GH``, ``GT``, ``PL``, ``CE``, ``AA``,
        ``CBM``).
    table
        Which file to prefer when ``path`` is a directory. ``"auto"`` (the
        default) prefers the long hit table, falling back to the count matrix
        for the requested level; ``"hits"`` and ``"counts"`` force one or the
        other. The layout of the file that is finally opened is always decided
        from its columns, so pointing ``path`` straight at a file works too.

    Returns
    -------
    ThetaData
        Samples as rows, CAZy families (or classes) as columns, with the raw
        counts also stored in ``layers["counts"]``. At ``level="family"`` the
        CAZy class of each feature is attached as ``var["class"]``.

    Raises
    ------
    FileNotFoundError
        If ``path`` does not exist, or is a directory holding no matching dbCAN
        output; the message lists the patterns that were tried.
    ParserError
        If the file cannot be parsed, holds no rows, or lacks the sample or
        CAZy column the requested level needs.
    ValidationError
        If ``level`` or ``table`` is not one of the documented values.

    Examples
    --------
    >>> from thetaverse.enzyme import read_dbcan
    >>> tdata = read_dbcan("results/dbcan")                       # doctest: +SKIP
    >>> tdata.var["class"].head()                                 # doctest: +SKIP
    >>> classes = read_dbcan("results/dbcan", level="class")      # doctest: +SKIP
    >>> matrix = read_dbcan("results/dbcan/dbcan_counts.tsv")     # doctest: +SKIP
    """
    if level not in _FEATURE_CANDIDATES:
        raise ValidationError(f"level must be 'family' or 'class', got {level!r}")
    if table not in ("auto", "hits", "counts"):
        raise ValidationError(f"table must be 'auto', 'hits' or 'counts', got {table!r}")

    if table == "hits":
        patterns = (*_HIT_PATTERNS, *_OVERVIEW_PATTERNS)
    elif table == "counts":
        patterns = _COUNT_PATTERNS[level]
    else:
        patterns = (*_HIT_PATTERNS, *_COUNT_PATTERNS[level], *_OVERVIEW_PATTERNS)

    source = resolve_tool_output(path, patterns, label=f"dbcan ({level} level)")
    frame = read_delimited(source, sep="\t")

    label = name or f"dbcan_{level}"
    if _looks_overview(frame):
        overview = _overview_to_long(frame, level=level, sample_label=Path(source).stem or label)
        tdata = _from_long(
            overview,
            source=source,
            level=level,
            assay_type=assay_type,
            name=label,
            samples=samples,
        )
        shape = "dbCAN 2.x overview table"
    elif _looks_long(frame, level):
        tdata = _from_long(
            frame,
            source=source,
            level=level,
            assay_type=assay_type,
            name=label,
            samples=samples,
        )
        shape = "long hit table"
    else:
        tdata = _from_wide(
            frame,
            source=source,
            level=level,
            assay_type=assay_type,
            name=label,
            samples=samples,
        )
        shape = "wide count matrix"

    resolved_entity = entity_type or tdata.entity_type
    measurement, unit = tdata.measurement_type, tdata.unit
    tdata.uns.pop("thetaspec_measurement", None)
    stamp_assay(
        tdata,
        entity_type=resolved_entity,
        measurement_type=measurement,
        unit=unit,
        tool="dbCAN",
        tool_version=tool_version,
        database_version=database_version,
        sources=[source],
    )
    tdata.record(
        "io.read_dbcan",
        path=str(source),
        level=level,
        table=table,
        assay_type=assay_type,
        samples=list(samples) if samples is not None else None,
        inputs=[str(source)],
        notes=(f"{shape} -> {tdata.n_obs} sample(s) x {tdata.n_vars} CAZy {level}(s)"),
    )
    return tdata


def read_dbcan_chunked(
    path: str | os.PathLike[str],
    *,
    chunksize: int = 100_000,
    level: Level = "family",
) -> Iterator[pd.DataFrame]:
    """Stream dbCAN hit rows as canonical ``sample``/``feature``/``count`` blocks.

    The potentially large ``*_hits.tsv`` output is parsed with pandas chunking
    and never pivoted into a complete matrix. Each row represents one hit (or
    an explicit numeric ``count`` column when present); repeated sample-feature
    pairs across blocks are expected and must be aggregated by the caller.
    ``level="family"`` derives a CAZy class column when the hit table does not
    carry one, while ``level="class"`` uses the supplied class labels.
    """
    if level not in _FEATURE_CANDIDATES:
        raise ValidationError(f"level must be 'family' or 'class', got {level!r}")
    if isinstance(chunksize, bool) or not isinstance(chunksize, int) or chunksize <= 0:
        raise ValidationError("chunksize must be a positive integer")
    source = resolve_tool_output(
        path,
        _HIT_PATTERNS,
        label=f"dbcan ({level} level) hit table",
    )
    try:
        reader = pd.read_csv(source, sep="\t", dtype=str, chunksize=chunksize)
    except Exception as exc:
        raise ParserError(str(source), f"pandas could not stream it: {exc}") from exc

    yielded = False
    for chunk_number, frame in enumerate(reader, start=1):
        if frame.empty:
            continue
        sample_col = pick_column(frame, _SAMPLE_CANDIDATES, required=False, label="sample column")
        if sample_col is None:
            sample_col = str(frame.columns[0])
        feature_col = _require_column(
            frame,
            _FEATURE_CANDIDATES[level],
            source=source,
            label=f"CAZy {level} column",
        )
        samples = frame[sample_col].astype(str).str.strip()
        features = frame[feature_col].astype(str).str.strip()
        invalid_labels = (
            samples.eq("")
            | samples.str.lower().eq("nan")
            | features.eq("")
            | features.str.lower().eq("nan")
        )
        if invalid_labels.any():
            raise ParserError(
                str(source), "dbCAN hit table contains an empty sample or feature label"
            )

        value_col = pick_column(frame, _VALUE_CANDIDATES, required=False)
        if value_col is None:
            counts = pd.Series(1.0, index=frame.index, name="count")
        else:
            counts = pd.to_numeric(frame[value_col], errors="coerce")
            if counts.isna().any():
                raise ParserError(
                    str(source), f"dbCAN count column {value_col!r} contains non-numeric values"
                )
            values = counts.to_numpy(dtype=float, copy=False)
            if not np.isfinite(values).all() or (values < 0).any():
                raise ParserError(str(source), "dbCAN counts must be finite and non-negative")

        result = pd.DataFrame({"sample": samples, "feature": features, "count": counts})
        if level == "family":
            class_col = pick_column(frame, _FEATURE_CANDIDATES["class"], required=False)
            result["class"] = (
                frame[class_col].astype(str).str.strip().to_numpy()
                if class_col is not None
                else features.map(_family_to_class).to_numpy()
            )
        result = result.reset_index(drop=True)
        result.attrs.update(
            {
                "source": str(source),
                "chunk": chunk_number,
                "chunksize": chunksize,
                "level": level,
            }
        )
        yielded = True
        yield result
    if not yielded:
        raise ParserError(str(source), "dbCAN hit table is empty")
