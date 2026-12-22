"""Reader for GTDB-Tk taxonomic classification output.

GTDB-Tk classifies **bins**, not samples: one row per genome, carrying a
seven-rank GTDB lineage string such as
``d__Bacteria;p__Bacteroidota;c__Bacteroidia;...``. That makes it the odd one
out among the annotation tools wired into ThetaVerse, which all emit
sample-by-feature hit tables.

:func:`read_gtdbtk` therefore builds a **bins-by-taxa** tdata: rows are bins,
columns are the distinct taxa at one chosen rank, and a cell is ``1.0`` where
that bin was assigned to that taxon. The full lineage rides along as per-bin
``obs`` annotation and the parent ranks as per-taxon ``var`` annotation, so the
lineage is never lost by collapsing to a single rank.

Two file layouts are accepted, told apart by their columns:

*GTDB-Tk's own summary*
    ``gtdbtk.bac120.summary.tsv`` / ``gtdbtk.ar53.summary.tsv``, whose genome
    column is ``user_genome`` and which carries only the lineage string.
*the normalized table*
    A tidy per-bin table with the columns ``bin``, ``classification``,
    ``classification_method``, ``summary_source``, ``summary_domain``,
    ``is_species_assigned`` and one column per rank (``domain`` ... ``species``).

Where the rank columns are absent they are derived from the lineage string with
:func:`~thetaverse.taxonomy._gtdb.parse_taxonomy_string`, so both layouts land in
exactly the same tdata.
"""

from __future__ import annotations

import os
from collections.abc import Iterator, Sequence
from pathlib import Path

import pandas as pd

from ..core.exceptions import ParserError, ValidationError
from ..core.logging import get_logger
from ..core.thetadata import ThetaData
from ..io._contracts import stamp_assay
from ..io._shared import long_to_tdata, pick_column, read_delimited, resolve_tool_output
from ._gtdb import GTDB_RANKS, parse_taxonomy_string
from ._gtdb import _normalize_bin_id as normalize_bin_id

__all__ = ["read_gtdbtk", "read_gtdbtk_chunked"]

_logger = get_logger(__name__)

#: Globs tried in order when ``path`` is a directory. GTDB-Tk's own summaries
#: come first, then the same names one level down (``classify/``), then the
#: looser spellings a normalized table might carry. ``*_summary.tsv`` files such
#: as ``gtdbtk.bac120.markers_summary.tsv`` do not match ``*.summary.tsv`` and so
#: are never picked up by the specific patterns.
_OUTPUT_PATTERNS: tuple[str, ...] = (
    "gtdbtk.bac120.summary.tsv",
    "gtdbtk.ar53.summary.tsv",
    "gtdbtk.*.summary.tsv",
    "classify/gtdbtk.*.summary.tsv",
    "**/gtdbtk.*.summary.tsv",
    "*gtdbtk*summary*.tsv",
    "*normalized*.tsv",
    "*summary*.tsv",
)

_BIN_COLUMNS: tuple[str, ...] = ("bin", "user_genome", "genome", "id")
_CLASSIFICATION_COLUMNS: tuple[str, ...] = ("classification", "taxonomy", "pplacer_taxonomy")
_METHOD_COLUMNS: tuple[str, ...] = ("classification_method", "method")

#: Per-bin columns worth carrying into ``obs`` when the file has them.
_OBS_COLUMNS: tuple[str, ...] = (
    "external_id",
    "classification",
    "classification_method",
    "summary_source",
    "summary_domain",
    "is_species_assigned",
    "note",
    "fastani_reference",
    "closest_genome_reference",
    *GTDB_RANKS,
)

#: Tokens that mean "no assignment at this rank" once the lineage is parsed.
_UNASSIGNED_TOKENS = frozenset({"", "na", "n/a", "none", "nan", "unclassified"})


def read_gtdbtk(
    path: str | os.PathLike[str],
    *,
    assay_type: str = "taxonomy",
    name: str | None = None,
    samples: Sequence[str] | None = None,
    rank: str = "phylum",
    drop_unclassified: bool = False,
    unclassified_label: str = "unclassified",
    sep: str = "\t",
    tool_version: str | None = None,
    database_version: str | None = None,
) -> ThetaData:
    """Read GTDB-Tk classifications into a bins-by-taxa :class:`ThetaData`.

    Parameters
    ----------
    path
        A GTDB-Tk summary TSV, a previously normalized table (see
        :func:`read_gtdbtk`'s ``Notes`` below for the layout), or a directory
        to search. In a directory, ``gtdbtk.bac120.summary.tsv`` is preferred,
        then ``gtdbtk.ar53.summary.tsv``, then any ``gtdbtk.*.summary.tsv``
        (also one level down, as in ``classify/``), then a normalized table.
        Only one file is read: pass the file explicitly to choose between a
        bacterial and an archaeal summary sitting side by side.
    assay_type
        Value for :attr:`ThetaData.assay_type`.
    name
        Assay label. Defaults to the file stem.
    samples
        Full list of bins to represent, in order. Bins absent from the file
        become all-zero rows, which distinguishes "this bin was classified and
        placed nowhere at this rank" from "this bin was never classified". Bin
        names are matched after stripping any directory and FASTA extension.
    rank
        Rank whose taxa become the ThetaData's features: one of ``"domain"``,
        ``"phylum"`` (default), ``"class"``, ``"order"``, ``"family"``,
        ``"genus"``, ``"species"``.
    drop_unclassified
        Drop bins with no assignment at ``rank`` instead of collecting them
        under ``unclassified_label``. Dropped bins vanish from the ThetaData unless
        ``samples`` names them, in which case they come back as all-zero rows.
    unclassified_label
        Feature name given to bins with no assignment at ``rank``.
    sep
        Field separator. GTDB-Tk and the normalized table are both
        tab-separated.

    Returns
    -------
    ThetaData
        Bins as rows, taxa at ``rank`` as columns, ``1.0`` where a bin carries
        that assignment. ``obs`` holds the full lineage (``classification``),
        every rank column, and the classification method where present; ``var``
        holds the parent ranks of each taxon plus a ``rank`` column naming the
        rank the features were taken from. The matrix is also stored as the
        ``"counts"`` layer.

    Raises
    ------
    FileNotFoundError
        If ``path`` does not exist, or names a directory holding no recognisable
        GTDB-Tk output.
    ValidationError
        If ``rank`` is not a GTDB rank.
    ParserError
        If the file cannot be parsed, holds no rows, lacks a genome/bin or
        classification column, or leaves nothing to tabulate.

    Examples
    --------
    >>> tdata = read_gtdbtk("gtdb_out")                       # doctest: +SKIP
    >>> tdata.shape                                           # doctest: +SKIP
    (12, 5)
    >>> genus = read_gtdbtk("gtdb_out/gtdbtk.bac120.summary.tsv",
    ...                     rank="genus")                     # doctest: +SKIP
    >>> genus.obs["classification"].iloc[0]                   # doctest: +SKIP
    'd__Bacteria;p__Bacteroidota;...'
    """
    if rank not in GTDB_RANKS:
        raise ValidationError(f"Unsupported GTDB rank {rank!r}; expected one of {list(GTDB_RANKS)}")

    file_path = resolve_tool_output(path, _OUTPUT_PATTERNS, label="GTDB-Tk")
    frame = read_delimited(file_path, sep=sep, dtype=str, keep_default_na=False)
    work = _normalize_frame(frame, file_path)
    work = _assign_ranks(work)
    work = _label_rank(work, rank, file_path, drop_unclassified, unclassified_label)

    obs_columns = [c for c in _OBS_COLUMNS if c in work.columns]
    var_columns = [c for c in GTDB_RANKS[: GTDB_RANKS.index(rank)] if c in work.columns]

    try:
        tdata = long_to_tdata(
            work,
            sample_col="bin",
            feature_col=rank,
            value_col=None,
            # Presence, not a tally: a bin listed twice (say, in a normalized
            # table concatenated from the bacterial and archaeal summaries) must
            # still read 1.0 for its taxon rather than 2.0.
            aggfunc="max",
            assay_type=assay_type,
            name=name or file_path.stem,
            obs_columns=obs_columns,
            var_columns=var_columns,
            samples=samples,
            entity_type="MAG",
            measurement_type="presence_absence",
            unit="presence_absence",
        )
    except ParserError as exc:
        raise ParserError(str(file_path), exc.reason) from exc

    tdata.var["rank"] = rank
    stamp_assay(
        tdata,
        entity_type="MAG",
        measurement_type="presence_absence",
        unit="presence_absence",
        tool="GTDB-Tk",
        tool_version=tool_version,
        database_version=database_version,
        sources=[file_path],
    )
    tdata.record(
        "io.read_gtdbtk",
        path=str(file_path),
        rank=rank,
        assay_type=assay_type,
        drop_unclassified=drop_unclassified,
        inputs=[str(file_path)],
        notes=f"{tdata.n_obs} bin(s) x {tdata.n_vars} {rank} taxa (presence)",
    )
    return tdata


def read_gtdbtk_chunked(
    path: str | os.PathLike[str],
    *,
    chunksize: int = 100_000,
    rank: str = "phylum",
    drop_unclassified: bool = False,
    unclassified_label: str = "unclassified",
    sep: str = "\t",
) -> Iterator[pd.DataFrame]:
    """Stream GTDB-Tk bin classifications as bounded row blocks.

    The selected GTDB rank remains a named column (for example ``phylum``),
    alongside the normalized ``bin`` identifier and available lineage/rank
    annotations. Rank parsing is performed per block and duplicate bins across
    blocks are rejected. ``drop_unclassified`` follows :func:`read_gtdbtk`;
    count matrices are never constructed, so callers can join these rows to
    quality/ANI tables before choosing a representation.
    """
    if rank not in GTDB_RANKS:
        raise ValidationError(f"Unsupported GTDB rank {rank!r}; expected one of {list(GTDB_RANKS)}")
    if isinstance(chunksize, bool) or not isinstance(chunksize, int) or chunksize <= 0:
        raise ValidationError("chunksize must be a positive integer")
    if not isinstance(unclassified_label, str) or not unclassified_label.strip():
        raise ValidationError("unclassified_label must be a non-empty string")
    file_path = resolve_tool_output(path, _OUTPUT_PATTERNS, label="GTDB-Tk")
    try:
        reader = pd.read_csv(file_path, sep=sep, dtype=str, chunksize=chunksize)
    except Exception as exc:
        raise ParserError(str(file_path), f"pandas could not stream it: {exc}") from exc

    seen_bins: set[str] = set()
    yielded = False
    for chunk_number, raw in enumerate(reader, start=1):
        if raw.empty:
            continue
        try:
            work = _assign_ranks(_normalize_frame(raw, file_path))
        except ParserError:
            raise
        labels = work[rank].astype("string").fillna("").str.strip()
        unassigned = labels.str.lower().isin(_UNASSIGNED_TOKENS)
        if drop_unclassified:
            work = work.loc[~unassigned].copy()
            labels = labels.loc[work.index]
            if work.empty:
                continue
        else:
            work = work.copy()
            work[rank] = labels.mask(unassigned, unclassified_label)
            labels = work[rank]

        bins = work["bin"].astype(str).str.strip()
        if bins.eq("").any() or bins.str.lower().eq("nan").any():
            raise ParserError(
                str(file_path), "GTDB-Tk classifications contain an empty bin identifier"
            )
        duplicate_bins = sorted(set(bins).intersection(seen_bins))
        if duplicate_bins:
            raise ParserError(
                str(file_path),
                f"duplicate GTDB-Tk bin identifiers across chunks: {duplicate_bins[:5]}",
            )
        seen_bins.update(bins)
        work["bin"] = bins.to_numpy()
        work[rank] = labels.to_numpy()
        work = work.reset_index(drop=True)
        work.attrs.update(
            {
                "source": str(file_path),
                "rank": rank,
                "chunk": chunk_number,
                "chunksize": chunksize,
                "drop_unclassified": drop_unclassified,
            }
        )
        yielded = True
        yield work
    if not yielded:
        raise ParserError(str(file_path), f"no GTDB-Tk bins remain at rank {rank!r}")


def _normalize_frame(frame: pd.DataFrame, file_path: Path) -> pd.DataFrame:
    """Rename the genome and classification columns and clean the bin ids.

    Normalizes a raw summary and a pre-normalized table onto the same column
    names.
    """
    work = frame.copy()
    work.columns = [str(c).strip().lower().replace(" ", "_") for c in work.columns]
    if work.columns.has_duplicates:
        duplicated = work.columns[work.columns.duplicated()].unique().tolist()
        _logger.info(
            "%s: dropping %d duplicate column(s) after normalisation: %s",
            file_path.name,
            len(duplicated),
            ", ".join(map(str, duplicated[:5])),
        )
        work = work.loc[:, ~work.columns.duplicated()]

    try:
        bin_col = pick_column(work, _BIN_COLUMNS, label="genome/bin column")
        cls_col = pick_column(work, _CLASSIFICATION_COLUMNS, label="classification column")
    except ParserError as exc:
        raise ParserError(str(file_path), exc.reason) from exc

    method_col = pick_column(work, _METHOD_COLUMNS, required=False)
    # "classification" is a substring of "classification_method", so a file with
    # only the latter can resolve to it. That is a method label, not a lineage.
    if cls_col is not None and cls_col == method_col:
        raise ParserError(
            str(file_path),
            f"no classification column found. Looked for {list(_CLASSIFICATION_COLUMNS)}; "
            f"available columns: {[str(c) for c in work.columns]}",
        )

    renames = {}
    if bin_col != "bin":
        renames[bin_col] = "bin"
    if cls_col != "classification":
        renames[cls_col] = "classification"
    if method_col is not None and method_col != "classification_method":
        renames[method_col] = "classification_method"
    if renames:
        work = work.rename(columns=renames)

    # NaN must become "" before normalisation: ``_normalize_bin_id`` stringifies
    # whatever it is given, so a missing genome id would otherwise turn into a
    # bin literally named "nan".
    raw_bins = work["bin"]
    work["external_id"] = raw_bins
    work["bin"] = raw_bins.where(raw_bins.notna(), "").map(normalize_bin_id)
    collisions = work.groupby("bin")["external_id"].nunique()
    if (collisions > 1).any():
        raise ParserError(str(file_path), "different external genome IDs normalize to the same bin")
    if work.groupby("bin")["classification"].nunique().gt(1).any():
        raise ParserError(str(file_path), "conflicting classifications for the same bin")
    work = work.loc[work["bin"].astype(str).str.strip().ne("")]
    if work.empty:
        raise ParserError(
            str(file_path),
            f"no usable genome/bin names in column {bin_col!r}",
        )
    return work


def _assign_ranks(work: pd.DataFrame) -> pd.DataFrame:
    """Fill in any rank column the file does not already carry.

    A normalized table already holds ``domain`` ... ``species``; GTDB-Tk's own
    summary holds only the lineage string, so the ranks are parsed out of it.
    """
    missing = [r for r in GTDB_RANKS if r not in work.columns]
    if not missing:
        return work
    parsed = work["classification"].apply(parse_taxonomy_string).apply(pd.Series)
    return work.assign(**{r: parsed[r] for r in missing})


def _label_rank(
    work: pd.DataFrame,
    rank: str,
    file_path: Path,
    drop_unclassified: bool,
    unclassified_label: str,
) -> pd.DataFrame:
    """Normalise the chosen rank column into non-empty feature labels.

    Bins with no assignment at ``rank`` are either dropped or gathered under
    ``unclassified_label``; they must not be left as NaN, because a NaN feature
    label pivots into a literal ``"nan"`` column.
    """
    # An entirely missing parsed rank can be inferred as float. Convert to
    # nullable text before filling so pandas never inserts strings into floats.
    labels = work[rank].astype("string").fillna("").str.strip()
    unassigned = labels.str.lower().isin(_UNASSIGNED_TOKENS)

    if drop_unclassified:
        kept = work.loc[~unassigned].copy()
        if kept.empty:
            raise ParserError(
                str(file_path),
                f"every bin is unclassified at rank {rank!r} and drop_unclassified=True "
                "left no rows; pass drop_unclassified=False or choose a higher rank",
            )
        if len(kept) != len(work):
            _logger.info(
                "GTDB-Tk: dropped %d bin(s) with no %s assignment",
                len(work) - len(kept),
                rank,
            )
        kept[rank] = labels.loc[kept.index]
        return kept

    work = work.copy()
    work[rank] = labels.mask(unassigned, unclassified_label)
    return work
