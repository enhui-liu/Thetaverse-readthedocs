"""Read VFDB virulence-factor search output into a :class:`ThetaData`.

A VFDB search of per-sample protein FASTA files (DIAMOND or BLAST+) is
summarised into five tables:

``vfdb_hits.tsv``
    Long, one row per query protein that hit VFDB:
    ``sample``, ``query_id``, ``category``.
``vfdb_category_counts.tsv`` and ``vfdb_counts.tsv``
    The same wide samples-by-category count matrix, written twice under two
    names for backwards compatibility.
``vfdb_category_counts_long.tsv``
    The wide matrix melted back to ``sample``, ``category``, ``count``, with
    the zero cells dropped.
``<raw_outdir>/<sample>.vfdb.m8``
    The raw tabular search output, columns ``qseqid``, ``sseqid``, ``pident``,
    ``evalue``, ``bitscore``, ``stitle``. These survive when only the search
    step ran, so :func:`read_vfdb` parses them directly too, deriving the
    virulence category from ``stitle`` exactly as the workflow does.

All five shapes land in the same place: a samples-by-virulence-category count
matrix with ``assay_type="vf"``.
"""

from __future__ import annotations

import gzip
import os
import re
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

__all__ = ["read_vfdb", "read_vfdb_chunked"]

_logger = get_logger(__name__)

#: Which written artefact to read. ``"auto"`` picks by filename, or by
#: preference order when handed a directory.
TableKind = Literal["auto", "hits", "counts", "counts_long", "raw"]

#: What the columns of the resulting matrix are.
FeatureKind = Literal["category", "query_id", "gene", "vf_id"]

#: Glob patterns per artefact, most specific first. ``{prefix}`` is filled in
#: with the workflow's ``--prefix`` (default ``vfdb``).
_PATTERNS: dict[str, tuple[str, ...]] = {
    "hits": ("{prefix}_hits.tsv", "*_hits.tsv", "*hits*.tsv"),
    "counts_long": (
        "{prefix}_category_counts_long.tsv",
        "*_category_counts_long.tsv",
        "*_counts_long.tsv",
        "*counts_long*.tsv",
    ),
    "counts": (
        "{prefix}_category_counts.tsv",
        "{prefix}_counts.tsv",
        "*_category_counts.tsv",
        "*_counts.tsv",
    ),
    "raw": (
        "*.vfdb.m8",
        "*.vfdb.m8.gz",
        "raw_vfdb/*.vfdb.m8",
        "raw_vfdb/*.vfdb.m8.gz",
        "*.m8",
        "*.m8.gz",
        "raw_vfdb/*.m8",
        "raw_vfdb/*.m8.gz",
        "*/*.vfdb.m8",
        "*/*.vfdb.m8.gz",
    ),
}

#: Order in which a directory is searched when ``table="auto"``. The hit table
#: comes first because it is the only summary that still knows which query
#: protein produced which category.
_AUTO_ORDER: tuple[str, ...] = ("hits", "counts_long", "counts", "raw")

_SAMPLE_NAMES = ("sample", "sample_id", "sample_name", "bin", "genome")
_CATEGORY_NAMES = ("category", "vf_category", "vfdb_category", "class")
_QUERY_NAMES = ("query_id", "qseqid", "query", "protein_id")
_COUNT_NAMES = ("count", "n", "hits", "value")

#: Columns of the raw ``-outfmt 6`` table the workflow asks DIAMOND/BLAST for.
_M8_FIELDS = ("query_id", "subject_id", "identity", "evalue", "bitscore", "stitle")


def read_vfdb(
    path: str | os.PathLike[str],
    *,
    assay_type: str = "vf",
    name: str | None = None,
    samples: Sequence[str] | None = None,
    table: TableKind = "auto",
    feature: FeatureKind = "category",
    prefix: str = "vfdb",
    sep: str = "\t",
    min_identity: float | None = None,
    max_evalue: float | None = None,
) -> ThetaData:
    """Read VFDB workflow output into a samples-by-virulence-category tdata.

    Parameters
    ----------
    path
        Either a specific file — ``vfdb_hits.tsv``, ``vfdb_counts.tsv``,
        ``vfdb_category_counts.tsv``, ``vfdb_category_counts_long.tsv``, or a
        single ``<sample>.vfdb.m8`` — or a directory holding them. A directory
        is searched in the order hit table, long counts, wide counts, raw
        ``.m8`` files (including a ``raw_vfdb/`` subdirectory).
    assay_type
        Value for :attr:`ThetaData.assay_type`.
    name
        Assay label. Defaults to ``"vfdb"``.
    samples
        Full list of samples to represent. Samples that were searched but hit
        nothing become all-zero rows rather than disappearing. When reading raw
        ``.m8`` files this defaults to every sample with a file present, since
        the existence of the file is itself the record that the sample was
        searched.
    table
        Which artefact to read, overriding the automatic choice:
        ``"hits"``, ``"counts"``, ``"counts_long"`` or ``"raw"``.
    feature
        What the matrix columns are. ``"category"`` (the default) reproduces
        the workflow's own summary. ``"query_id"`` keeps one column per hit
        protein and moves the category into ``var``; ``"gene"`` and
        ``"vf_id"`` group by the VFDB gene label and locus identifier and are
        available only from raw ``.m8`` input, which is where those live.
    prefix
        The workflow's ``--prefix``, used when searching a directory.
    sep
        Field separator of the summary tables.
    min_identity, max_evalue
        Filters applied to raw ``.m8`` hits before deduplication, in percent
        identity and e-value respectively. The summary tables no longer carry
        those columns, so passing either alongside a summary table is an error
        rather than a silently ignored argument.

    Returns
    -------
    ThetaData
        Samples as rows, virulence categories (or ``feature``) as columns,
        with the count matrix also stored in ``layers["counts"]``.

    Raises
    ------
    FileNotFoundError
        If ``path`` does not exist, or a directory holds no VFDB output.
    ParserError
        If the resolved file cannot be parsed, lacks an expected column, or
        holds no usable hits.
    ValidationError
        If ``feature``, ``table``, ``min_identity`` or ``max_evalue`` ask for
        something the resolved file cannot supply.

    Examples
    --------
    >>> tdata = read_vfdb("results/vfdb")                      # doctest: +SKIP
    >>> tdata.X.loc["sample1", "Exotoxin"]                     # doctest: +SKIP
    3.0
    >>> raw = read_vfdb("results/vfdb/raw_vfdb", table="raw",
    ...                 feature="query_id", max_evalue=1e-10)  # doctest: +SKIP
    """
    if feature not in ("category", "query_id", "gene", "vf_id"):
        raise ValidationError(
            f"feature must be one of 'category', 'query_id', 'gene', 'vf_id'; got {feature!r}"
        )
    if table not in ("auto", "hits", "counts", "counts_long", "raw"):
        raise ValidationError(
            f"table must be one of 'auto', 'hits', 'counts', 'counts_long', 'raw'; got {table!r}"
        )

    source = Path(path).expanduser()
    if not source.exists():
        raise FileNotFoundError(f"VFDB output not found: {source}")

    kind, files = _resolve_source(source, table=table, prefix=prefix, sep=sep)
    _logger.debug("vfdb: reading %s as the %r table", files[0], kind)

    if kind != "raw" and (min_identity is not None or max_evalue is not None):
        raise ValidationError(
            f"min_identity/max_evalue apply to raw .m8 hits only, but {files[0].name} is the "
            f"{kind!r} table, which does not carry percent identity or e-value. "
            "Point path at the raw output directory to filter."
        )

    label = name or "vfdb"
    if kind == "raw":
        tdata = _assay_from_raw(
            files,
            assay_type=assay_type,
            name=label,
            samples=samples,
            feature=feature,
            min_identity=min_identity,
            max_evalue=max_evalue,
        )
    elif kind == "counts":
        tdata = _assay_from_counts(
            files[0], assay_type=assay_type, name=label, samples=samples, feature=feature, sep=sep
        )
    else:
        tdata = _assay_from_long(
            files[0],
            kind=kind,
            assay_type=assay_type,
            name=label,
            samples=samples,
            feature=feature,
            sep=sep,
        )

    tdata.record(
        "io.read_vfdb",
        path=str(source),
        table=kind,
        feature=feature,
        assay_type=assay_type,
        samples=list(samples) if samples is not None else None,
        min_identity=min_identity,
        max_evalue=max_evalue,
        inputs=[str(f) for f in files],
        notes=(
            f"{kind} table -> {tdata.n_obs} sample(s) x {tdata.n_vars} {feature}(s) "
            f"from {len(files)} file(s)"
        ),
    )
    return tdata


def read_vfdb_chunked(
    path: str | os.PathLike[str],
    *,
    chunksize: int = 100_000,
    table: Literal["raw", "hits"] = "raw",
    min_identity: float | None = None,
    max_evalue: float | None = None,
    sep: str = "\t",
) -> Iterator[pd.DataFrame]:
    """Stream VFDB raw ``.m8`` or long-hit rows without materialising a table.

    Raw DIAMOND/BLAST output is parsed line by line and deduplicated per query
    exactly like :func:`read_vfdb`; each block contains canonical query,
    identity/e-value and VFDB category fields. ``table="hits"`` streams the
    workflow's already-harmonised hit table with pandas chunking. Count
    matrices are intentionally rejected because they are compact and carry no
    per-hit information. Repeated rows in different blocks remain visible for
    explicit downstream aggregation.
    """
    if table not in {"raw", "hits"}:
        raise ValidationError("table must be 'raw' or 'hits' for read_vfdb_chunked")
    if table == "hits" and (min_identity is not None or max_evalue is not None):
        raise ValidationError("min_identity/max_evalue apply to raw .m8 hits only")
    if isinstance(chunksize, bool) or not isinstance(chunksize, int) or chunksize <= 0:
        raise ValidationError("chunksize must be a positive integer")
    for label, value in (("min_identity", min_identity), ("max_evalue", max_evalue)):
        if value is None:
            continue
        try:
            number = float(value)
        except (TypeError, ValueError) as exc:
            raise ValidationError(f"{label} must be a finite number") from exc
        if not pd.notna(number):
            raise ValidationError(f"{label} must be finite")

    source = Path(path).expanduser()
    if not source.exists():
        raise FileNotFoundError(f"VFDB output not found: {source}")
    if table == "raw":
        if source.is_file():
            if _classify_file(source, sep=sep) != "raw":
                raise ValidationError(
                    f"read_vfdb_chunked(table='raw') expected an .m8 file, got {source.name}"
                )
            files = [source]
        elif source.is_dir():
            files = _find_raw_files(source)
            if not files:
                raise FileNotFoundError(f"vfdb: no raw .m8 files found under {source}")
        else:
            raise FileNotFoundError(f"VFDB output is neither a file nor a directory: {source}")
    else:
        if source.is_file():
            files = [source]
        elif source.is_dir():
            files = [_resolve_source(source, table="hits", prefix="vfdb", sep=sep)[1][0]]
        else:
            raise FileNotFoundError(f"VFDB output is neither a file nor a directory: {source}")

    yielded = False
    for file in files:
        if table == "hits":
            try:
                reader = pd.read_csv(file, sep=sep, dtype=str, chunksize=chunksize)
            except Exception as exc:
                raise ParserError(str(file), f"pandas could not stream it: {exc}") from exc
            for chunk_number, frame in enumerate(reader, start=1):
                if frame.empty:
                    continue
                sample_col = _require_column(frame, _SAMPLE_NAMES, file=file, role="sample")
                query_col = _require_column(frame, _QUERY_NAMES, file=file, role="query id")
                sample_values = frame[sample_col].astype(str).str.strip()
                query_values = frame[query_col].astype(str).str.strip()
                if (sample_values.eq("") | query_values.eq("")).any():
                    raise ParserError(
                        str(file), "VFDB hit table contains empty sample/query identifiers"
                    )
                result = frame.copy()
                if sample_col != "sample":
                    result.insert(0, "sample", sample_values.to_numpy())
                result.attrs.update(
                    {
                        "source": str(file),
                        "table": "hits",
                        "chunk": chunk_number,
                        "chunksize": chunksize,
                    }
                )
                yielded = True
                yield result.reset_index(drop=True)
            continue

        sample_id = _sample_from_m8(file)
        seen: set[str] = set()
        block: list[dict[str, object]] = []
        block_number = 0
        try:
            handle = _open_m8(file)
        except OSError as exc:
            raise ParserError(str(file), f"could not be read: {exc}") from exc
        with handle:
            for _line_number, line in enumerate(handle, start=1):
                if not line.strip():
                    continue
                parts = line.rstrip("\n").split("\t")[:6]
                if len(parts) < 6:
                    continue
                query_id, subject_id, pident, evalue, bitscore, stitle = parts
                if query_id in seen:
                    continue
                identity = _to_float(pident)
                e_value = _to_float(evalue)
                if min_identity is not None and not identity >= float(min_identity):
                    continue
                if max_evalue is not None and not e_value <= float(max_evalue):
                    continue
                seen.add(query_id)
                vf_id, gene, category = _parse_vfdb_header(stitle)
                block.append(
                    {
                        "sample": sample_id,
                        "query_id": query_id,
                        "subject_id": subject_id,
                        "identity": identity,
                        "evalue": e_value,
                        "bitscore": _to_float(bitscore),
                        "stitle": stitle,
                        "vf_id": vf_id,
                        "gene": gene,
                        "category": category,
                    }
                )
                if len(block) < chunksize:
                    continue
                block_number += 1
                frame = pd.DataFrame.from_records(block)
                frame.attrs.update(
                    {
                        "source": str(file),
                        "table": "raw",
                        "sample": sample_id,
                        "chunk": block_number,
                        "chunksize": chunksize,
                    }
                )
                yielded = True
                yield frame
                block = []
        if block:
            block_number += 1
            frame = pd.DataFrame.from_records(block)
            frame.attrs.update(
                {
                    "source": str(file),
                    "table": "raw",
                    "sample": sample_id,
                    "chunk": block_number,
                    "chunksize": chunksize,
                }
            )
            yielded = True
            yield frame
    if not yielded:
        raise ParserError(str(source), "no usable VFDB hits remain after filtering")


# ---------------------------------------------------------------------------
# locating the right file
# ---------------------------------------------------------------------------


def _resolve_source(
    source: Path, *, table: TableKind, prefix: str, sep: str
) -> tuple[str, list[Path]]:
    """Return the artefact kind and the file(s) that make it up."""
    if source.is_file():
        kind = _classify_file(source, sep=sep)
        if table not in ("auto", kind):
            raise ValidationError(
                f"table={table!r} was requested but {source.name} looks like the {kind!r} table"
            )
        return kind, [source]

    if not source.is_dir():
        raise FileNotFoundError(f"VFDB output is neither a file nor a directory: {source}")

    wanted = _AUTO_ORDER if table == "auto" else (table,)
    for kind in wanted:
        if kind == "raw":
            found = _find_raw_files(source)
            if found:
                return "raw", found
            continue
        patterns = tuple(p.format(prefix=prefix) for p in _PATTERNS[kind])
        try:
            return kind, [resolve_tool_output(source, patterns, label="vfdb")]
        except FileNotFoundError:
            continue

    tried = [
        "<sample>.vfdb.m8" if k == "raw" else _PATTERNS[k][0].format(prefix=prefix) for k in wanted
    ]
    raise FileNotFoundError(
        f"vfdb: no output found in {source}. Looked for {tried}. "
        "Point path at the file itself, or run the VFDB search first and "
        "pass its output directory."
    )


def _find_raw_files(directory: Path) -> list[Path]:
    """Return the raw ``.m8`` files under ``directory``, preferring ``*.vfdb.m8``."""
    for pattern in _PATTERNS["raw"]:
        matches = sorted(p for p in directory.glob(pattern) if p.is_file())
        if matches:
            return matches
    return []


def _classify_file(file: Path, *, sep: str) -> str:
    """Decide which artefact ``file`` is, from its name and failing that its columns."""
    lowered = file.name.lower()
    if lowered.endswith((".m8", ".m8.gz")):
        return "raw"
    if "counts_long" in lowered or "long" in lowered:
        return "counts_long"
    if "hits" in lowered:
        return "hits"
    if "counts" in lowered or "matrix" in lowered:
        return "counts"

    frame = read_delimited(file, sep=sep, nrows=5)
    columns = {str(c).strip().lower() for c in frame.columns}
    if columns & set(_QUERY_NAMES):
        return "hits"
    if columns & set(_COUNT_NAMES) and columns & set(_CATEGORY_NAMES):
        return "counts_long"
    return "counts"


# ---------------------------------------------------------------------------
# the three table shapes
# ---------------------------------------------------------------------------


def _require_column(
    frame: pd.DataFrame, candidates: Sequence[str], *, file: Path, role: str
) -> str:
    """Resolve a column by any of its spellings, naming the file if it is absent."""
    column = pick_column(frame, candidates, required=False, label=role)
    if column is None:
        raise ParserError(
            str(file),
            f"no {role} column. Expected one of {list(candidates)}; "
            f"the file has {[str(c) for c in frame.columns]}",
        )
    return column


def _assay_from_long(
    file: Path,
    *,
    kind: str,
    assay_type: str,
    name: str,
    samples: Sequence[str] | None,
    feature: FeatureKind,
    sep: str,
) -> ThetaData:
    """Build a ThetaData from ``vfdb_hits.tsv`` or ``vfdb_category_counts_long.tsv``."""
    frame = read_delimited(file, sep=sep)
    sample_col = _require_column(frame, _SAMPLE_NAMES, file=file, role="sample")
    category_col = _require_column(frame, _CATEGORY_NAMES, file=file, role="category")

    if feature in ("gene", "vf_id"):
        raise ValidationError(
            f"feature={feature!r} needs the raw .m8 hits, which carry the VFDB header; "
            f"{file.name} only records the sample, query and category"
        )

    if kind == "counts_long":
        if feature != "category":
            raise ValidationError(
                f"feature={feature!r} is not available from {file.name}, which is already "
                "aggregated per category; read vfdb_hits.tsv or the raw .m8 files instead"
            )
        count_col = _require_column(frame, _COUNT_NAMES, file=file, role="count")
        # The counts are written as integers. long_to_tdata pivots with
        # fill_value=0.0, and pandas >= 3 warns (fatally, under this project's
        # filterwarnings) about a float fill_value on an integer column, so
        # widen the column here. See the bug report accompanying this reader.
        work = frame.copy()
        work[count_col] = pd.to_numeric(work[count_col], errors="coerce").astype(float)
        return long_to_tdata(
            work,
            sample_col=sample_col,
            feature_col=category_col,
            value_col=count_col,
            assay_type=assay_type,
            name=name,
            samples=samples,
        )

    if feature == "query_id":
        feature_col = _require_column(frame, _QUERY_NAMES, file=file, role="query id")
        var_columns: tuple[str, ...] = (category_col,)
    else:
        feature_col = category_col
        var_columns = ()

    return long_to_tdata(
        frame,
        sample_col=sample_col,
        feature_col=feature_col,
        assay_type=assay_type,
        name=name,
        var_columns=var_columns,
        samples=samples,
    )


def _assay_from_counts(
    file: Path,
    *,
    assay_type: str,
    name: str,
    samples: Sequence[str] | None,
    feature: FeatureKind,
    sep: str,
) -> ThetaData:
    """Build a ThetaData from the wide ``vfdb_counts.tsv`` / ``vfdb_category_counts.tsv``."""
    if feature != "category":
        raise ValidationError(
            f"feature={feature!r} is not available from {file.name}: the wide count matrix has "
            "one column per virulence category and no record of the individual hits"
        )

    frame = read_delimited(file, sep=sep)
    index_col = pick_column(frame, _SAMPLE_NAMES, required=False, label="sample")
    if index_col is None:
        index_col = str(frame.columns[0])
        _logger.info(
            "vfdb: %s has no named sample column, using the first column %r as sample names",
            file.name,
            index_col,
        )

    work = frame.set_index(index_col)
    work.index = work.index.astype(str)
    if work.index.has_duplicates:
        duplicates = work.index[work.index.duplicated()].unique().tolist()
        raise ParserError(str(file), f"sample name(s) repeat in the count matrix: {duplicates[:5]}")
    if samples is not None:
        # wide_to_tdata fills the NaN this introduces with 0.0, which is what a
        # searched-but-empty sample means.
        work = work.reindex([str(s) for s in samples], fill_value=0.0)

    try:
        return wide_to_tdata(work, assay_type=assay_type, name=name)
    except ParserError as exc:
        raise ParserError(
            str(file),
            f"expected a samples-by-category count matrix; {exc.reason}",
        ) from exc


# ---------------------------------------------------------------------------
# raw DIAMOND / BLAST m8 output
# ---------------------------------------------------------------------------


def _parse_vfdb_header(header: str) -> tuple[str, str, str]:
    """Split a VFDB subject title into ``(vf_id, gene, category)``.

    Mirrors :func:`thetaverse.pl.vfdb.parse_vfdb_header` exactly, including its
    quirks, so that a matrix read from raw ``.m8`` files equals the one the
    workflow itself would have summarised. It is duplicated rather than
    imported because :mod:`thetaverse.pl` pulls in plotting dependencies at
    import time, which an I/O module must not require.

    A VFDB title looks like ``VFG003386(gb|WP_001081735) (plc1) phospholipase C
    [PLC (VF0470) - Exotoxin (VFC0235)] [Bacillus cereus]``: the category is
    the part of the first bracket after ``" - "``, with any trailing
    parenthesised accession removed.
    """
    header_text = header.lstrip("> ").strip()
    seq_match = re.match(r"(\S+)", header_text)
    seqid = seq_match.group(1) if seq_match else header_text

    gene_match = re.search(r"\(([^)]+)\)\s+([^\[]+)", header_text)
    if gene_match:
        gene = gene_match.group(1).strip()
    else:
        parts = header_text.split()
        gene = parts[1] if len(parts) > 1 else ""

    category = "Unknown"
    brackets = re.findall(r"\[(.*?)\]", header_text)
    if brackets:
        first = brackets[0]
        right = first.split(" - ", 1)[1] if " - " in first else first
        category = re.sub(r"\s*\(.*\)", "", right).strip()

    return seqid, gene, category


def _sample_from_m8(file: Path) -> str:
    """Recover the sample name from ``<sample>.vfdb.m8``."""
    stem = file.name
    for suffix in (".gz", ".m8", ".vfdb", ".tsv", ".tab"):
        if stem.lower().endswith(suffix):
            stem = stem[: -len(suffix)]
    return stem or file.name


def _open_m8(file: Path):
    """Open plain or gzip-compressed DIAMOND/BLAST output as text."""
    if file.suffix.lower() == ".gz":
        return gzip.open(file, mode="rt", encoding="utf-8", errors="replace")
    return file.open("r", encoding="utf-8", errors="replace")


def _to_float(text: str) -> float:
    """Parse a numeric m8 field, yielding NaN rather than raising on junk."""
    try:
        return float(text)
    except (TypeError, ValueError):
        return float("nan")


def _read_raw_hits(
    files: Sequence[Path], *, min_identity: float | None, max_evalue: float | None
) -> pd.DataFrame:
    """Parse ``.m8`` files into the long hit table layout.

    One row per query protein per sample: only the first hit for a query is
    kept, so a multi-domain protein counts once. Filters are applied before
    that choice, so the best *surviving* hit wins.
    """
    if not files:
        raise FileNotFoundError("vfdb: no raw .m8 files to read")

    records: list[dict[str, object]] = []
    for file in files:
        sample = _sample_from_m8(file)
        seen: set[str] = set()
        try:
            with _open_m8(file) as handle:
                text = handle.read()
        except OSError as exc:
            raise ParserError(str(file), f"could not be read: {exc}") from exc

        for line in text.splitlines():
            if not line.strip():
                continue
            # The workflow slices the first six fields, so a stitle containing
            # a tab is truncated the same way here.
            parts = line.rstrip("\n").split("\t")[:6]
            if len(parts) < 6:
                continue
            query_id, subject_id, pident, evalue, bitscore, stitle = parts
            if query_id in seen:
                continue
            identity = _to_float(pident)
            e_value = _to_float(evalue)
            if min_identity is not None and not identity >= min_identity:
                continue
            if max_evalue is not None and not e_value <= max_evalue:
                continue
            seen.add(query_id)
            vf_id, gene, category = _parse_vfdb_header(stitle)
            records.append(
                {
                    "sample": sample,
                    "query_id": query_id,
                    "subject_id": subject_id,
                    "identity": identity,
                    "evalue": e_value,
                    "bitscore": _to_float(bitscore),
                    "stitle": stitle,
                    "vf_id": vf_id,
                    "gene": gene,
                    "category": category,
                }
            )

    if not records:
        where = (
            str(files[0]) if len(files) == 1 else f"{len(files)} .m8 file(s) in {files[0].parent}"
        )
        filtered = min_identity is not None or max_evalue is not None
        raise ParserError(
            where,
            f"no usable hits. Expected tab-separated lines of {list(_M8_FIELDS)}"
            + (f" with identity >= {min_identity} and e-value <= {max_evalue}" if filtered else ""),
        )
    return pd.DataFrame.from_records(records)


def _assay_from_raw(
    files: list[Path],
    *,
    assay_type: str,
    name: str,
    samples: Sequence[str] | None,
    feature: FeatureKind,
    min_identity: float | None,
    max_evalue: float | None,
) -> ThetaData:
    """Build a ThetaData straight from per-sample ``.m8`` files."""
    frame = _read_raw_hits(files, min_identity=min_identity, max_evalue=max_evalue)

    # A file that exists means the sample was searched, even if nothing (or
    # nothing above threshold) came back, so those samples get zero rows.
    searched = sorted({_sample_from_m8(f) for f in files})
    wanted = [str(s) for s in samples] if samples is not None else searched

    var_columns: tuple[str, ...]
    if feature == "query_id":
        var_columns = ("category", "gene", "vf_id", "subject_id", "identity", "evalue", "bitscore")
    elif feature == "category":
        var_columns = ()
    else:
        var_columns = ("category",)

    return long_to_tdata(
        frame,
        sample_col="sample",
        feature_col=feature,
        assay_type=assay_type,
        name=name,
        var_columns=var_columns,
        samples=wanted,
    )
