"""Read eggNOG-mapper COG summaries into a :class:`~thetaverse.core.ThetaData`.

The eggNOG-mapper summary layout (built from eggNOG-mapper runs over Bakta
protein files) holds four tables:

``<prefix>_hits.tsv``
    Every annotation row of every sample concatenated, with ``sample`` and
    ``source_file`` prepended to the raw eggNOG-mapper columns. The COG
    assignment lives in ``COG_category`` and is a *string of single letters*
    such as ``"EGP"``.
``<prefix>_cog_counts.tsv`` and ``<prefix>_counts.tsv``
    The same samples-by-COG-category count matrix, written twice under two
    names, with ``sample`` as the index.
``<prefix>_cog_counts_long.tsv``
    The melted form of that matrix, ``sample``/``category``/``count``, with
    the zero cells dropped.

:func:`read_emapper` accepts any of them — or the directory holding them — and
returns a samples-by-COG-category tdata. When it is given the hit table it
re-derives the counts the way the workflow does, splitting a multi-letter
``COG_category`` value into one count per letter, so that reading the hits and
reading the count matrix give the same numbers.
"""

from __future__ import annotations

import os
import re
from collections.abc import Iterator, Sequence
from pathlib import Path
from typing import Literal

import pandas as pd

from ..core.exceptions import ParserError, ValidationError
from ..core.logging import get_logger
from ..core.thetadata import ThetaData
from ..io._contracts import observation_entity, stamp_assay
from ..io._shared import (
    long_to_tdata,
    pick_column,
    read_delimited,
    resolve_tool_output,
    wide_to_tdata,
)

__all__ = [
    "read_emapper",
    "read_emapper_chunked",
    "COG_CATEGORY_NAMES",
    "COG_CATEGORY_GROUPS",
]

_logger = get_logger(__name__)

EmapperTable = Literal["auto", "hits", "counts", "long"]

#: Human-readable name of each single-letter COG functional category.
#:
#: The workflow module counts the letters but never names them, so the names
#: are supplied here and attached to ``var`` — a matrix whose columns are bare
#: letters is otherwise unreadable in any downstream plot or table.
COG_CATEGORY_NAMES: dict[str, str] = {
    "J": "Translation, ribosomal structure and biogenesis",
    "A": "RNA processing and modification",
    "K": "Transcription",
    "L": "Replication, recombination and repair",
    "B": "Chromatin structure and dynamics",
    "D": "Cell cycle control, cell division, chromosome partitioning",
    "Y": "Nuclear structure",
    "V": "Defense mechanisms",
    "T": "Signal transduction mechanisms",
    "M": "Cell wall/membrane/envelope biogenesis",
    "N": "Cell motility",
    "Z": "Cytoskeleton",
    "W": "Extracellular structures",
    "U": "Intracellular trafficking, secretion, and vesicular transport",
    "O": "Posttranslational modification, protein turnover, chaperones",
    "X": "Mobilome: prophages, transposons",
    "C": "Energy production and conversion",
    "G": "Carbohydrate transport and metabolism",
    "E": "Amino acid transport and metabolism",
    "F": "Nucleotide transport and metabolism",
    "H": "Coenzyme transport and metabolism",
    "I": "Lipid transport and metabolism",
    "P": "Inorganic ion transport and metabolism",
    "Q": "Secondary metabolites biosynthesis, transport and catabolism",
    "R": "General function prediction only",
    "S": "Function unknown",
}

#: Broad functional group each COG category belongs to.
COG_CATEGORY_GROUPS: dict[str, str] = {
    **dict.fromkeys("JAKLB", "Information storage and processing"),
    **dict.fromkeys("DYVTMNZWUO", "Cellular processes and signaling"),
    "X": "Mobilome",
    **dict.fromkeys("CGEFHIPQ", "Metabolism"),
    **dict.fromkeys("RS", "Poorly characterized"),
}

#: Column added to the working frame to hold one exploded COG letter per row.
_FEATURE_COLUMN = "cog_category"

_TABLE_PATTERNS: dict[str, tuple[str, ...]] = {
    "hits": ("{prefix}_hits.tsv", "*_hits.tsv", "*hits*.tsv"),
    "counts": (
        "{prefix}_cog_counts.tsv",
        "*_cog_counts.tsv",
        "{prefix}_counts.tsv",
        "*_counts.tsv",
    ),
    "long": (
        "{prefix}_cog_counts_long.tsv",
        "*_cog_counts_long.tsv",
        "*_counts_long.tsv",
    ),
}


#: Shape each explicit ``table`` value pins the parsed file to.
_SHAPE_FOR_TABLE: dict[str, str] = {"hits": "hits", "counts": "wide", "long": "long"}


def _patterns_for(table: EmapperTable, prefix: str) -> tuple[str, ...]:
    """Return the glob patterns to search a directory with, in preference order."""
    order: tuple[str, ...]
    if table == "auto":
        order = ("hits", "counts", "long")
    elif table in _TABLE_PATTERNS:
        order = (table,)
    else:
        raise ValidationError(
            f"table must be one of 'auto', 'hits', 'counts', 'long'; got {table!r}"
        )
    return tuple(pattern.format(prefix=prefix) for key in order for pattern in _TABLE_PATTERNS[key])


def _split_cog_categories(value: object) -> list[str]:
    """Split one ``COG_category`` cell into individual categories.

    This is the exact splitting rule the summary counts are defined by. A run
    of letters is one letter per category (``"EGP"`` counts once for E, once
    for G and once for P); a delimited value is split on ``;`` or ``,``; and
    the eggNOG-mapper placeholder ``"-"`` means "no category".

    Examples
    --------
    >>> _split_cog_categories("EGP")
    ['E', 'G', 'P']
    >>> _split_cog_categories("-")
    []
    >>> _split_cog_categories("S")
    ['S']
    """
    text = str(value).strip()
    if not text or text == "-" or text.lower() == "nan":
        return []
    if ";" in text or "," in text:
        return [item.strip() for item in re.split(r"[;,]", text) if item.strip()]
    if len(text) > 1 and all(char.isalpha() for char in text):
        return list(text)
    return [text]


def _find_cog_column(frame: pd.DataFrame) -> str | None:
    """Return the COG category column, preferring one that says "category".

    Picks the same column the summary tables were counted from.
    """
    for column in frame.columns:
        lowered = str(column).lower()
        if "cog" in lowered and "category" in lowered:
            return str(column)
    for column in frame.columns:
        if "cog" in str(column).lower():
            return str(column)
    return None


def _classify(frame: pd.DataFrame, cog_column: str | None) -> str:
    """Decide whether a parsed table is the hits, long-counts or wide-counts shape."""
    lowered = {str(c).strip().lower() for c in frame.columns}
    if {"sample", "category", "count"} <= lowered:
        return "long"
    if cog_column is not None and cog_column in frame.columns:
        return "hits"
    if _find_cog_column(frame) is not None:
        return "hits"
    # No COG column, but the workflow's own hit-table columns are unmistakable.
    # Recognising it here turns "duplicate sample names in the count matrix"
    # into the accurate "no COG category column was found".
    if "sample" in lowered and {"query", "source_file"} & lowered:
        return "hits"
    return "wide"


def _annotation_frame(features: Sequence[str]) -> pd.DataFrame:
    """Build the per-category ``var`` table for a set of feature labels."""
    index = pd.Index([str(f) for f in features], name="feature")
    upper = pd.Series(index, index=index).astype(str).str.upper()
    return pd.DataFrame(
        {
            "cog_name": upper.map(COG_CATEGORY_NAMES),
            "cog_group": upper.map(COG_CATEGORY_GROUPS),
        },
        index=index,
    )


def _hits_to_assay(
    frame: pd.DataFrame,
    file_path: Path,
    *,
    assay_type: str,
    name: str | None,
    samples: Sequence[str] | None,
    cog_column: str | None,
    annotate: bool,
) -> ThetaData:
    """Explode the hit table's COG letters and pivot it into a ThetaData."""
    sample_col = pick_column(frame, ("sample", "sample_id", "bin", "genome"), label="sample column")
    resolved_cog = cog_column or _find_cog_column(frame)
    if resolved_cog is None:
        raise ParserError(
            str(file_path),
            "no COG category column was found; expected a column such as "
            f"'COG_category'. Available columns: {[str(c) for c in frame.columns]}",
        )
    if resolved_cog not in frame.columns:
        raise ParserError(
            str(file_path),
            f"COG category column {resolved_cog!r} is missing; available columns: "
            f"{[str(c) for c in frame.columns]}",
        )

    columns: dict[str, pd.Series] = {
        "sample": frame[sample_col].astype(str),
        _FEATURE_COLUMN: frame[resolved_cog].apply(_split_cog_categories),
    }
    source_col = pick_column(frame, ("source_file",), required=False)
    if source_col is not None:
        columns["source_file"] = frame[source_col].astype(str)

    work = pd.DataFrame(columns).explode(_FEATURE_COLUMN)
    work = work[work[_FEATURE_COLUMN].notna()]
    work[_FEATURE_COLUMN] = work[_FEATURE_COLUMN].astype(str).str.strip()
    work = work[work[_FEATURE_COLUMN] != ""]
    if work.empty:
        raise ParserError(
            str(file_path),
            f"no COG categories remain after splitting column {resolved_cog!r}; "
            "every row was '-' or blank",
        )

    if annotate:
        upper = work[_FEATURE_COLUMN].str.upper()
        work["cog_name"] = upper.map(COG_CATEGORY_NAMES)
        work["cog_group"] = upper.map(COG_CATEGORY_GROUPS)

    # A sample whose every hit was '-' has no rows left after the explode, but
    # it was still searched, so it must survive as an all-zero row exactly as
    # the workflow's count matrix keeps it.
    wanted = (
        [str(s) for s in samples]
        if samples is not None
        else sorted(frame[sample_col].astype(str).unique())
    )

    return long_to_tdata(
        work,
        sample_col="sample",
        feature_col=_FEATURE_COLUMN,
        value_col=None,
        aggfunc="sum",
        assay_type=assay_type,
        name=name,
        var_columns=("cog_name", "cog_group") if annotate else (),
        obs_columns=("source_file",),
        samples=wanted,
    )


def _long_counts_to_assay(
    frame: pd.DataFrame,
    file_path: Path,
    *,
    assay_type: str,
    name: str | None,
    samples: Sequence[str] | None,
    annotate: bool,
) -> ThetaData:
    """Pivot the melted ``sample``/``category``/``count`` table into a ThetaData."""
    sample_col = pick_column(frame, ("sample", "sample_id"), label="sample column")
    category_col = pick_column(frame, ("category", "cog_category", "cog"), label="category column")
    count_col = pick_column(frame, ("count", "counts", "n"), label="count column")

    work = frame.copy()
    work[category_col] = work[category_col].astype(str).str.strip()
    work = work[work[category_col] != ""]
    if work.empty:
        raise ParserError(str(file_path), "no rows remain after dropping blank categories")

    if annotate:
        upper = work[category_col].str.upper()
        work["cog_name"] = upper.map(COG_CATEGORY_NAMES)
        work["cog_group"] = upper.map(COG_CATEGORY_GROUPS)

    wanted = (
        [str(s) for s in samples]
        if samples is not None
        else sorted(work[sample_col].astype(str).unique())
    )

    return long_to_tdata(
        work,
        sample_col=sample_col,
        feature_col=category_col,
        value_col=count_col,
        measurement_type="annotation_count",
        unit="hits",
        aggfunc="sum",
        assay_type=assay_type,
        name=name,
        var_columns=("cog_name", "cog_group") if annotate else (),
        samples=wanted,
    )


def _wide_counts_to_assay(
    frame: pd.DataFrame,
    file_path: Path,
    *,
    assay_type: str,
    name: str | None,
    samples: Sequence[str] | None,
    annotate: bool,
) -> ThetaData:
    """Turn the already-pivoted samples-by-category count matrix into a ThetaData."""
    sample_col = pick_column(frame, ("sample", "sample_id"), required=False)
    work = frame.copy()
    if sample_col is not None:
        work = work.set_index(sample_col)
    else:
        # ``counts_df.to_csv(sep="\t")`` always writes the index, but an older
        # run may have lost the header for it; the first column still holds the
        # sample names.
        first = str(work.columns[0])
        _logger.info(
            "%s: no 'sample' header found, using the first column %r as sample names",
            file_path.name,
            first,
        )
        work = work.set_index(first)
    work.index = work.index.astype(str)

    if work.index.has_duplicates:
        duplicates = work.index[work.index.duplicated()].unique().tolist()
        raise ParserError(
            str(file_path),
            f"duplicate sample name(s) in the count matrix: {duplicates[:5]}",
        )

    if samples is not None:
        wanted = [str(s) for s in samples]
        missing = [s for s in wanted if s not in work.index]
        if missing:
            _logger.info(
                "%d sample(s) are absent from %s and are represented as all-zero rows: %s",
                len(missing),
                file_path.name,
                ", ".join(missing[:5]),
            )
        work = work.reindex(wanted, fill_value=0.0)
        numeric_columns = work.select_dtypes(include="number").columns
        work[numeric_columns] = work[numeric_columns].fillna(0.0)

    tdata = wide_to_tdata(
        work, assay_type=assay_type, name=name, measurement_type="annotation_count", unit="hits"
    )
    if annotate:
        annotation = _annotation_frame(tdata.var_names).reindex(tdata.var_names)
        tdata.var = pd.concat([tdata.var, annotation], axis=1)
    return tdata


def read_emapper(
    path: str | os.PathLike[str],
    *,
    assay_type: str = "cog",
    name: str | None = None,
    samples: Sequence[str] | None = None,
    table: EmapperTable = "auto",
    prefix: str = "eggnog",
    cog_column: str | None = None,
    annotate: bool = True,
    entity_type: str | None = None,
    tool_version: str | None = None,
    database_version: str | None = None,
) -> ThetaData:
    """Read eggNOG-mapper COG output into a samples-by-category tdata.

    Parameters
    ----------
    path
        Either one of the workflow's output files (``eggnog_hits.tsv``,
        ``eggnog_cog_counts.tsv``, ``eggnog_counts.tsv``,
        ``eggnog_cog_counts_long.tsv``) or the directory containing them. Given
        a directory, the hit table is preferred, then the wide count matrix,
        then the melted count table.
    assay_type
        Value for :attr:`~thetaverse.core.ThetaData.assay_type`.
    name
        Assay label. Defaults to the stem of the file that was read.
    samples
        Full list of samples to represent, in order. Samples that were searched
        but produced no COG assignment become all-zero rows, and samples absent
        from this list are dropped. When omitted, the samples found in the file
        are used, sorted.
    table
        Which output to read from a directory: ``"auto"`` (the default),
        ``"hits"``, ``"counts"`` (the wide matrix) or ``"long"`` (the melted
        matrix). Under ``"auto"`` the shape is detected from the columns, so a
        file passed directly is always read correctly; anything else pins the
        interpretation as well as the search.
    prefix
        Output prefix the workflow was run with, used when searching a
        directory. Matches ``--prefix``, whose default is ``"eggnog"``.
    cog_column
        Name of the COG category column in the hit table. By default the same
        column the workflow summarised is found automatically.
    annotate
        Attach ``cog_name`` and ``cog_group`` to ``var``. A COG category is a
        bare letter, so the human-readable name is what makes the ThetaData
        legible downstream.

    Returns
    -------
    ThetaData
        Samples as rows, single-letter COG categories as columns, counts in
        ``X`` and in the ``"counts"`` layer.

    Raises
    ------
    FileNotFoundError
        If ``path`` does not exist, or is a directory holding no recognisable
        eggNOG-mapper summary.
    ParserError
        If the file cannot be parsed, holds no rows, or lacks the columns the
        chosen shape needs.
    ValidationError
        If ``table`` is not one of the four accepted values.

    Notes
    -----
    A ``COG_category`` value is a run of single letters, and the workflow
    counts each letter separately: a protein annotated ``"EGP"`` adds one to E,
    one to G and one to P. Delimited values are split on ``;`` or ``,`` instead,
    and ``"-"`` contributes nothing. This reader reproduces that exactly, so a
    matrix built from ``eggnog_hits.tsv`` equals the one written to
    ``eggnog_cog_counts.tsv``.

    Examples
    --------
    >>> tdata = read_emapper("results/emapper")                  # doctest: +SKIP
    >>> tdata.var.loc["J", "cog_name"]                           # doctest: +SKIP
    'Translation, ribosomal structure and biogenesis'
    >>> counts = read_emapper("results/emapper", table="counts") # doctest: +SKIP
    """
    patterns = _patterns_for(table, prefix)
    file_path = resolve_tool_output(path, patterns, label="eggNOG-mapper")

    frame = read_delimited(file_path, sep="\t")
    # An explicit ``table`` is authoritative: saying "hits" and getting a file
    # with no COG column should be an error about the missing column, not a
    # silent reinterpretation of the file as something else.
    shape = _classify(frame, cog_column) if table == "auto" else _SHAPE_FOR_TABLE[table]

    label = name or file_path.stem
    if shape == "hits":
        tdata = _hits_to_assay(
            frame,
            file_path,
            assay_type=assay_type,
            name=label,
            samples=samples,
            cog_column=cog_column,
            annotate=annotate,
        )
    elif shape == "long":
        tdata = _long_counts_to_assay(
            frame,
            file_path,
            assay_type=assay_type,
            name=label,
            samples=samples,
            annotate=annotate,
        )
    else:
        tdata = _wide_counts_to_assay(
            frame,
            file_path,
            assay_type=assay_type,
            name=label,
            samples=samples,
            annotate=annotate,
        )

    source_axis = pick_column(frame, ("sample", "sample_id", "bin", "genome"), required=False)
    resolved_entity = entity_type or observation_entity(source_axis or frame.columns[0])
    measurement, unit = tdata.measurement_type, tdata.unit
    tdata.uns.pop("thetaspec_measurement", None)
    stamp_assay(
        tdata,
        entity_type=resolved_entity,
        measurement_type=measurement,
        unit=unit,
        tool="eggNOG-mapper",
        tool_version=tool_version,
        database_version=database_version,
        sources=[file_path],
    )
    tdata.record(
        "io.read_emapper",
        path=str(file_path),
        table=shape,
        assay_type=assay_type,
        annotate=annotate,
        samples=list(samples) if samples is not None else None,
        inputs=[str(file_path)],
        notes=(
            f"{tdata.n_obs} sample(s) x {tdata.n_vars} COG category(ies) "
            f"from the {shape} table {file_path.name}"
        ),
    )
    return tdata


def read_emapper_chunked(
    path: str | os.PathLike[str],
    *,
    chunksize: int = 100_000,
    prefix: str = "eggnog",
    cog_column: str | None = None,
    annotate: bool = True,
) -> Iterator[pd.DataFrame]:
    """Stream eggNOG-mapper hit rows after COG-category expansion.

    The hit table is the potentially million-row output; count matrices are
    already compact and remain covered by :func:`read_emapper`. Each yielded
    frame contains ``sample`` and one ``cog_category`` per expanded COG letter
    (plus ``source_file`` and optional human-readable category annotations).
    This is an honest row stream: categories can repeat in later chunks and
    must be aggregated by the caller before constructing a complete assay.
    """
    if isinstance(chunksize, bool) or not isinstance(chunksize, int) or chunksize <= 0:
        raise ValidationError("chunksize must be a positive integer")
    file_path = resolve_tool_output(
        path,
        _patterns_for("hits", prefix),
        label="eggNOG-mapper hit table",
    )
    try:
        reader = pd.read_csv(file_path, sep="\t", dtype=str, chunksize=chunksize)
    except Exception as exc:
        raise ParserError(str(file_path), f"pandas could not stream it: {exc}") from exc

    yielded = False
    for chunk_number, frame in enumerate(reader, start=1):
        if frame.empty:
            continue
        sample_col = pick_column(
            frame,
            ("sample", "sample_id", "bin", "genome"),
            label="sample column",
        )
        resolved_cog = cog_column or _find_cog_column(frame)
        if resolved_cog is None or resolved_cog not in frame.columns:
            raise ParserError(
                str(file_path),
                "no COG category column was found; expected a column such as 'COG_category'",
            )
        samples = frame[sample_col].astype(str).str.strip()
        if samples.eq("").any() or samples.str.lower().eq("nan").any():
            raise ParserError(str(file_path), "COG hit table contains an empty sample identifier")
        work = pd.DataFrame(
            {
                "sample": samples,
                "cog_category": frame[resolved_cog].apply(_split_cog_categories),
            }
        ).explode("cog_category")
        work = work.loc[work["cog_category"].notna()].copy()
        work["cog_category"] = work["cog_category"].astype(str).str.strip()
        work = work.loc[(work["cog_category"] != "") & (work["cog_category"].str.lower() != "nan")]
        if work.empty:
            continue
        source_col = pick_column(frame, ("source_file",), required=False)
        if source_col is not None:
            # The source column is row-aligned before explode; repeat values
            # through the same index used by the expanded category rows.
            source_values = frame[source_col].astype(str).reindex(work.index)
            work["source_file"] = source_values.to_numpy()
        if annotate:
            upper = work["cog_category"].str.upper()
            work["cog_name"] = upper.map(COG_CATEGORY_NAMES).to_numpy()
            work["cog_group"] = upper.map(COG_CATEGORY_GROUPS).to_numpy()
        work = work.reset_index(drop=True)
        work.attrs.update(
            {
                "source": str(file_path),
                "chunk": chunk_number,
                "chunksize": chunksize,
                "table": "hits",
            }
        )
        yielded = True
        yield work
    if not yielded:
        raise ParserError(str(file_path), "no COG categories remain in the hit table")
