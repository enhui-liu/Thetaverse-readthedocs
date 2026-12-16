"""Reader for PlasmidFinder plasmid-replicon summaries.

PlasmidFinder runs over genome FASTA files are summarised from each sample's
``data.json`` into four tables:

``<prefix>_hits.tsv``
    One row per replicon hit, with ``sample``, ``database``, ``plasmid``,
    ``identity``, ``coverage``, ``contig_name``, ``positions_in_contig``,
    ``position_in_ref``, ``accession``, ``note``, ``hit_id`` and
    ``source_file``.
``<prefix>_plasmid_counts.tsv`` / ``<prefix>_counts.tsv``
    The same samples-by-replicons count matrix, written twice.
``<prefix>_plasmid_counts_long.tsv``
    The tidy form of that matrix: ``sample``, ``plasmid``, ``count``.

:func:`read_plasmidfinder` reads any of them back into a
:class:`~thetaverse.core.ThetaData` whose features are plasmid replicons.
"""

from __future__ import annotations

import os
from collections.abc import Iterator, Sequence
from pathlib import Path
from typing import Literal

import pandas as pd

from ..core.exceptions import ParserError, ValidationError
from ..core.logging import get_logger
from ..core.thetadata import ThetaData
from ..io._shared import (
    long_to_tdata,
    pick_column,
    read_delimited,
    resolve_tool_output,
    wide_to_tdata,
)

__all__ = ["read_plasmidfinder", "read_plasmidfinder_chunked"]

_logger = get_logger(__name__)

#: Which table shape to read. ``"auto"`` prefers the hit table.
TableKind = Literal["auto", "hits", "long", "counts"]

#: Spellings accepted for the sample column.
_SAMPLE_CANDIDATES: tuple[str, ...] = ("sample", "sample_id", "sample_name", "genome")

#: Spellings accepted for the replicon column.
_PLASMID_CANDIDATES: tuple[str, ...] = ("plasmid", "replicon", "plasmid_name")

#: Spellings accepted for the per-hit identity column.
_IDENTITY_CANDIDATES: tuple[str, ...] = ("identity", "percent_identity", "pident")

#: Per-feature annotation lifted out of the hit table, in ``var`` order.
_VAR_CANDIDATES: tuple[str, ...] = ("database", "accession", "note")

#: Glob patterns per shape, most specific first.
_PATTERNS: dict[str, tuple[str, ...]] = {
    "hits": ("*plasmidfinder_hits.tsv", "*_hits.tsv", "*hits*.tsv"),
    "long": (
        "*plasmidfinder_plasmid_counts_long.tsv",
        "*_plasmid_counts_long.tsv",
        "*_counts_long.tsv",
        "*counts_long*.tsv",
    ),
    "counts": (
        "*plasmidfinder_counts.tsv",
        "*plasmidfinder_plasmid_counts.tsv",
        "*_plasmid_counts.tsv",
        "*_counts.tsv",
    ),
}


def read_plasmidfinder(
    path: str | os.PathLike[str],
    *,
    assay_type: str = "plasmid",
    name: str | None = None,
    samples: Sequence[str] | None = None,
    table: TableKind = "auto",
    min_identity: float | None = None,
) -> ThetaData:
    """Read PlasmidFinder replicon output into a :class:`~thetaverse.core.ThetaData`.

    Parameters
    ----------
    path
        Either one of the PlasmidFinder summary tables, or the directory
        holding them. A directory is searched for the hit table first, then
        the tidy count table, then the wide count matrix.
    assay_type
        Value for :attr:`~thetaverse.core.ThetaData.assay_type`.
    name
        Assay label. Defaults to the stem of the file actually read.
    samples
        Full roster of samples that were searched. Samples with no surviving
        hit become all-zero rows, so that "searched, nothing found" stays
        distinguishable from "never searched".
    table
        Force a shape instead of inferring one: ``"hits"`` for
        ``*_hits.tsv``, ``"long"`` for ``*_plasmid_counts_long.tsv``,
        ``"counts"`` for the wide ``*_counts.tsv`` matrix. ``"auto"`` (the
        default) picks by filename, falling back to the column names.
    min_identity
        Drop hits whose ``identity`` is below this value, expressed in the same
        units the file uses (PlasmidFinder writes percentages, e.g. ``98.5``).
        Hits with an unparseable identity are dropped too, since they cannot be
        shown to pass. Only the hit table carries an identity column; asking
        for the filter on a count table raises :class:`ParserError`.

    Returns
    -------
    ThetaData
        Samples as rows, plasmid replicons as columns, hit counts as values.
        ``layers["counts"]`` mirrors ``X``. When read from the hit table,
        ``var`` carries the replicon's source ``database``, its reference
        ``accession`` and any ``note``, for every column where those are
        constant across the hits.

    Raises
    ------
    FileNotFoundError
        If ``path`` does not exist, or names a directory holding no
        recognisable PlasmidFinder table.
    ParserError
        If the file cannot be parsed, lacks the columns its shape requires, or
        retains no rows after ``min_identity`` filtering.

    Examples
    --------
    >>> tdata = read_plasmidfinder("results/plasmidfinder")     # doctest: +SKIP
    >>> tdata = read_plasmidfinder(                             # doctest: +SKIP
    ...     "results/plasmidfinder/plasmidfinder_hits.tsv",
    ...     min_identity=99.0,
    ...     samples=["s1", "s2", "s3"],
    ... )
    >>> tdata.var.columns.tolist()                              # doctest: +SKIP
    ['database', 'accession']
    """
    if table not in ("auto", "hits", "long", "counts"):
        raise ValueError(f"table must be one of 'auto', 'hits', 'long', 'counts'; got {table!r}")

    patterns = (
        _PATTERNS["hits"] + _PATTERNS["long"] + _PATTERNS["counts"]
        if table == "auto"
        else _PATTERNS[table]
    )
    file_path = resolve_tool_output(path, patterns, label="plasmidfinder")
    frame = read_delimited(file_path)

    kind = table if table != "auto" else _classify(file_path, frame)
    label = name if name is not None else file_path.stem

    if kind == "counts":
        tdata = _read_wide(frame, file_path, assay_type, label, samples, min_identity)
    else:
        tdata = _read_long(frame, file_path, assay_type, label, samples, min_identity, kind)

    tdata.record(
        "io.read_plasmidfinder",
        path=str(file_path),
        table=kind,
        assay_type=assay_type,
        min_identity=min_identity,
        samples=list(samples) if samples is not None else None,
        inputs=[str(file_path)],
        notes=(f"{kind} table -> {tdata.n_obs} sample(s) x {tdata.n_vars} plasmid replicon(s)"),
    )
    return tdata


def read_plasmidfinder_chunked(
    path: str | os.PathLike[str],
    *,
    chunksize: int = 100_000,
    min_identity: float | None = None,
    sep: str = "\t",
    prefix: str = "plasmidfinder",
) -> Iterator[pd.DataFrame]:
    """Stream PlasmidFinder hit rows as bounded canonical blocks.

    The long ``*_hits.tsv`` table is parsed with pandas chunking. Every yielded
    row has ``sample``, ``plasmid`` and ``count=1`` plus identity/coverage and
    available source annotations. Identity filtering happens before yielding;
    repeated replicons in later blocks are intentional and require explicit
    aggregation by the caller. Wide/tidy count matrices are rejected because
    they contain no per-hit coordinates or identity evidence.
    """
    if isinstance(chunksize, bool) or not isinstance(chunksize, int) or chunksize <= 0:
        raise ValidationError("chunksize must be a positive integer")
    file_path = resolve_tool_output(
        path,
        (f"{prefix}_hits.tsv", *tuple(p for p in _PATTERNS["hits"] if "hits" in p)),
        label="plasmidfinder",
    )
    if "hits" not in file_path.name.lower():
        raise ParserError(str(file_path), "read_plasmidfinder_chunked requires a *_hits.tsv table")
    try:
        reader = pd.read_csv(file_path, sep=sep, dtype=str, chunksize=chunksize)
    except Exception as exc:
        raise ParserError(str(file_path), f"pandas could not stream it: {exc}") from exc

    yielded = False
    for chunk_number, raw in enumerate(reader, start=1):
        if raw.empty:
            continue
        sample_col = _require_column(raw, _SAMPLE_CANDIDATES, label="sample", source=file_path)
        plasmid_col = _require_column(raw, _PLASMID_CANDIDATES, label="plasmid", source=file_path)
        samples = raw[sample_col].astype(str).str.strip()
        plasmids = raw[plasmid_col].astype(str).str.strip()
        if (
            samples.eq("")
            | plasmids.eq("")
            | samples.str.lower().eq("nan")
            | plasmids.str.lower().eq("nan")
        ).any():
            raise ParserError(
                str(file_path), "PlasmidFinder hits contain an empty sample or replicon label"
            )
        keep = pd.Series(True, index=raw.index)
        identity_col = pick_column(raw, _IDENTITY_CANDIDATES, required=False)
        if min_identity is not None:
            if identity_col is None:
                raise ParserError(str(file_path), "PlasmidFinder hits have no identity column")
            identity = pd.to_numeric(raw[identity_col], errors="coerce")
            keep &= identity >= float(min_identity)
        work = raw.loc[keep].copy()
        if work.empty:
            continue
        out = pd.DataFrame(
            {
                "sample": samples.loc[keep].to_numpy(),
                "plasmid": plasmids.loc[keep].to_numpy(),
                "count": 1.0,
            }
        )
        for column in (
            identity_col,
            *_VAR_CANDIDATES,
            "coverage",
            "contig_name",
            "positions_in_contig",
            "position_in_ref",
            "hit_id",
            "source_file",
        ):
            if column is not None and column in work.columns and column not in out.columns:
                out[column] = work[column].to_numpy()
        out.attrs.update(
            {
                "source": str(file_path),
                "chunk": chunk_number,
                "chunksize": chunksize,
                "min_identity": min_identity,
            }
        )
        yielded = True
        yield out.reset_index(drop=True)
    if not yielded:
        raise ParserError(
            str(file_path), "PlasmidFinder hit table is empty or no rows pass min_identity"
        )


def _classify(file_path: Path, frame: pd.DataFrame) -> str:
    """Decide which shape ``file_path`` holds, by filename then by columns."""
    stem = file_path.name.lower()
    if "hits" in stem:
        return "hits"
    if "counts_long" in stem or stem.endswith("_long.tsv"):
        return "long"
    if "counts" in stem:
        return "counts"

    sample_col = pick_column(frame, _SAMPLE_CANDIDATES, required=False)
    plasmid_col = pick_column(frame, _PLASMID_CANDIDATES, required=False)
    if sample_col is not None and plasmid_col is not None:
        count_col = pick_column(frame, ("count",), required=False)
        return "long" if count_col is not None else "hits"
    return "counts"


def _require_column(
    frame: pd.DataFrame, candidates: Sequence[str], *, label: str, source: Path
) -> str:
    """Return the column matching ``candidates``, or raise naming ``source``."""
    column = pick_column(frame, candidates, required=False, label=label)
    if column is None:
        raise ParserError(
            str(source),
            f"no {label} column found. Looked for {list(candidates)}; "
            f"available columns: {[str(c) for c in frame.columns]}",
        )
    return column


def _read_long(
    frame: pd.DataFrame,
    file_path: Path,
    assay_type: str,
    name: str,
    samples: Sequence[str] | None,
    min_identity: float | None,
    kind: str,
) -> ThetaData:
    """Build a ThetaData from the hit table or from the tidy count table."""
    sample_col = _require_column(frame, _SAMPLE_CANDIDATES, label="sample", source=file_path)
    plasmid_col = _require_column(frame, _PLASMID_CANDIDATES, label="plasmid", source=file_path)

    # The tidy counts table already aggregates hits into a ``count`` column;
    # the hit table has one row per hit and is counted by summing ones.
    count_col = pick_column(frame, ("count",), required=False) if kind == "long" else None

    work = frame.copy()
    if count_col is not None:
        # long_to_tdata pivots with fill_value=0.0, which pandas refuses to hold
        # in an int64 column (Pandas4Warning, an error in pandas 4). The tidy
        # counts table is written from a groupby().size(), so it always arrives
        # as int64; widen it here rather than letting the pivot deprecate.
        work[count_col] = pd.to_numeric(work[count_col], errors="coerce").astype(float)

    if min_identity is not None:
        identity_col = pick_column(frame, _IDENTITY_CANDIDATES, required=False)
        if identity_col is None:
            raise ParserError(
                str(file_path),
                f"min_identity={min_identity} was requested but this table has no "
                f"identity column (available: {[str(c) for c in frame.columns]}). "
                "Per-hit identity is only written to the *_hits.tsv table.",
            )
        identity = pd.to_numeric(work[identity_col], errors="coerce")
        keep = identity >= float(min_identity)
        dropped = int((~keep).sum())
        work = work.loc[keep]
        if work.empty:
            raise ParserError(
                str(file_path),
                f"no hits remain after filtering on {identity_col} >= {min_identity}; "
                f"all {dropped} row(s) were dropped",
            )
        if dropped:
            _logger.info(
                "plasmidfinder: dropped %d hit(s) below %s %s",
                dropped,
                identity_col,
                min_identity,
            )

    return long_to_tdata(
        work,
        sample_col=sample_col,
        feature_col=plasmid_col,
        value_col=count_col,
        aggfunc="sum",
        assay_type=assay_type,
        name=name,
        var_columns=[c for c in _VAR_CANDIDATES if c in work.columns],
        samples=samples,
    )


def _read_wide(
    frame: pd.DataFrame,
    file_path: Path,
    assay_type: str,
    name: str,
    samples: Sequence[str] | None,
    min_identity: float | None,
) -> ThetaData:
    """Build a ThetaData from the already-pivoted samples-by-replicons matrix."""
    if min_identity is not None:
        raise ParserError(
            str(file_path),
            f"min_identity={min_identity} was requested but the count matrix holds no "
            "per-hit identity. Read the *_hits.tsv table to filter on identity.",
        )

    index_col = pick_column(frame, _SAMPLE_CANDIDATES, required=False)
    work = frame.copy()
    if index_col is not None:
        work = work.set_index(index_col)
    elif work.columns.size > 1:
        # The workflow writes the matrix with its index, so the first column
        # holds sample names even if the corner label was lost.
        work = work.set_index(work.columns[0])
    work.index = work.index.astype(str)

    if work.columns.size == 0:
        raise ParserError(
            str(file_path),
            "the count matrix has a sample column but no replicon columns",
        )

    if samples is not None:
        wanted = [str(s) for s in samples]
        numeric = work.apply(pd.to_numeric, errors="coerce")
        value_columns = [c for c in work.columns if not numeric[c].isna().all()]
        missing = [s for s in wanted if s not in work.index]
        if missing:
            _logger.info(
                "plasmidfinder: %d sample(s) absent from %s, added as all-zero rows: %s",
                len(missing),
                file_path.name,
                ", ".join(missing[:5]),
            )
        work = work.reindex(wanted)
        work[value_columns] = work[value_columns].fillna(0.0)

    return wide_to_tdata(work, assay_type=assay_type, name=name)
