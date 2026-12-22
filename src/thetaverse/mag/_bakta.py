"""Reader for Bakta genome-annotation exports.

The Bakta summary layout for a directory of annotated bins holds two tables
under ``<results>/merged/``:

``bakta_merged.tsv``
    Every annotated feature of every bin, one row per feature. Column names are
    lowercased with spaces turned into underscores (``sequence_id``, ``type``,
    ``start``, ``stop``, ``strand``, ``locus_tag``, ``gene``, ``product``,
    ``db_xrefs``), plus a derived ``feature_length`` and a guaranteed ``bin``
    column naming the genome the feature came from.
``bakta_feature_metrics.tsv``
    One row per bin: ``bin``, ``total_feature_length``, ``genome_length``,
    ``feature_length_fraction``, ``coding_density``, ``estimated_genome_size_bp``
    and ``gc_content``.

:func:`read_bakta` turns the first into a bins-by-feature-type count matrix —
how many CDS, tRNA, rRNA, ... each bin carries — and folds the second onto
``obs`` as the genome-level covariates a user wants alongside those counts.
"""

from __future__ import annotations

import os
from collections.abc import Iterator, Sequence
from pathlib import Path

import pandas as pd

from ..core.exceptions import ParserError, ValidationError
from ..core.logging import get_logger
from ..core.thetadata import ThetaData
from ..io._shared import long_to_tdata, pick_column, read_delimited, resolve_tool_output

__all__ = ["read_bakta", "read_bakta_chunked"]

_logger = get_logger(__name__)

#: Where a merged Bakta run puts the merged feature table, in order of
#: preference. The merged layout writes ``<results>/merged/bakta_merged.tsv``,
#: so a caller may hand us the file, the ``merged`` directory, or the results
#: root.
_MERGED_PATTERNS: tuple[str, ...] = (
    "bakta_merged.tsv",
    "merged/bakta_merged.tsv",
    "*/bakta_merged.tsv",
    "*bakta_merged*.tsv",
    "*/*bakta_merged*.tsv",
)

#: Same, for the per-bin metrics table.
_METRICS_PATTERNS: tuple[str, ...] = (
    "bakta_feature_metrics.tsv",
    "merged/bakta_feature_metrics.tsv",
    "*/bakta_feature_metrics.tsv",
    "*bakta_feature_metrics*.tsv",
    "*/*bakta_feature_metrics*.tsv",
)

#: Column holding the Bakta feature type (``CDS``, ``tRNA``, ``rRNA``, ...).
_TYPE_CANDIDATES: tuple[str, ...] = ("type", "feature_type", "ftype")

#: Column naming the genome/bin a feature belongs to.
_BIN_CANDIDATES: tuple[str, ...] = ("bin", "bin_id", "genome", "genome_id", "sample")

#: Per-feature-type annotation attached when constant within a type. Bakta's
#: own tables rarely carry one, so this is deliberately short; pass
#: ``var_columns`` to add your own.
_DEFAULT_VAR_COLUMNS: tuple[str, ...] = ("feature_class", "class", "category")

#: Per-bin columns lifted from ``bakta_feature_metrics.tsv``.
_METRIC_COLUMNS: tuple[str, ...] = (
    "total_feature_length",
    "genome_length",
    "feature_length_fraction",
    "coding_density",
    "estimated_genome_size_bp",
    "gc_content",
)


def read_bakta(
    path: str | os.PathLike[str],
    *,
    assay_type: str = "gene",
    name: str | None = None,
    samples: Sequence[str] | None = None,
    type_column: str | None = None,
    bin_column: str | None = None,
    var_columns: Sequence[str] = _DEFAULT_VAR_COLUMNS,
    metrics: bool | str | os.PathLike[str] = True,
    sep: str = "\t",
) -> ThetaData:
    """Read Bakta workflow output into a bins-by-feature-type tdata.

    Parameters
    ----------
    path
        Either ``bakta_merged.tsv`` itself, or a directory to search — the
        ``merged`` directory the workflow writes, or the results root above it.
    assay_type
        Value for :attr:`~thetaverse.core.ThetaData.assay_type`. Bakta counts
        annotated genomic features, so ``"gene"`` is the default.
    name
        Assay label. Defaults to the merged file's stem.
    samples
        Full list of bins to represent. A bin that was annotated but produced
        no features still becomes an all-zero row, which is different from a
        bin that was never annotated at all.
    type_column
        Column holding the feature type. Detected from ``type`` /
        ``feature_type`` when omitted.
    bin_column
        Column naming the bin. Detected from ``bin`` / ``bin_id`` / ``genome``
        when omitted; the workflow guarantees a ``bin`` column.
    var_columns
        Merged-table columns to attach to ``var`` where they are constant
        within a feature type. Columns that vary are skipped, not truncated.
    metrics
        ``True`` (default) looks for ``bakta_feature_metrics.tsv`` beside the
        merged table and attaches its per-bin columns to ``obs``; if it is not
        there the ThetaData is built without them. ``False`` skips the lookup. A
        path loads that specific file and raises if it is missing.
    sep
        Field separator. Both workflow tables are tab-separated.

    Returns
    -------
    ThetaData
        Bins as rows, Bakta feature types as columns, counts as values. The
        raw counts are also stored in ``layers["counts"]``.

    Raises
    ------
    FileNotFoundError
        If ``path`` does not exist, if no merged table is found in a directory,
        or if an explicitly named metrics file is missing.
    ParserError
        If the merged table is empty, lacks a bin or feature-type column, or
        the metrics table lacks a bin column or repeats a bin.

    Examples
    --------
    >>> tdata = read_bakta("bakta_results/merged")            # doctest: +SKIP
    >>> tdata.X.loc["bin.1", "CDS"]                           # doctest: +SKIP
    3412.0
    >>> tdata.obs["gc_content"].round(1).tolist()             # doctest: +SKIP
    [42.7, 38.1]
    """
    merged_file = resolve_tool_output(path, _MERGED_PATTERNS, label="bakta")
    frame = read_delimited(merged_file, sep=sep)

    bin_col = _require_column(frame, merged_file, bin_column, _BIN_CANDIDATES, role="bin")
    type_col = _require_column(
        frame, merged_file, type_column, _TYPE_CANDIDATES, role="feature type"
    )

    tdata = long_to_tdata(
        frame,
        sample_col=str(bin_col),
        feature_col=str(type_col),
        value_col=None,
        assay_type=assay_type,
        name=name or merged_file.stem,
        var_columns=[c for c in var_columns if c != type_col],
        samples=samples,
        entity_type="MAG",
        measurement_type="annotation_count",
        unit="hits",
    )

    metrics_file = _resolve_metrics(metrics, merged_file)
    if metrics_file is not None:
        _attach_metrics(tdata, metrics_file, sep=sep)

    inputs = [str(merged_file)]
    if metrics_file is not None:
        inputs.append(str(metrics_file))
    tdata.record(
        "io.read_bakta",
        path=str(merged_file),
        metrics_path=str(metrics_file) if metrics_file is not None else None,
        assay_type=assay_type,
        bin_column=str(bin_col),
        type_column=str(type_col),
        inputs=inputs,
        notes=(
            f"{tdata.n_obs} bin(s) x {tdata.n_vars} Bakta feature type(s) "
            f"from a long feature table of {len(frame)} row(s)"
        ),
    )
    return tdata


def read_bakta_chunked(
    path: str | os.PathLike[str],
    *,
    chunksize: int = 100_000,
    type_column: str | None = None,
    bin_column: str | None = None,
    sep: str = "\t",
) -> Iterator[pd.DataFrame]:
    """Stream Bakta merged feature rows as bounded ``bin``/``feature`` blocks.

    The merged annotation table is read with pandas chunking and each row is
    emitted with ``count=1``; repeated bin/type pairs are intentionally left
    visible for explicit aggregation. Per-bin ``bakta_feature_metrics.tsv``
    remains a compact table and is not implicitly joined into each block.
    """
    if isinstance(chunksize, bool) or not isinstance(chunksize, int) or chunksize <= 0:
        raise ValidationError("chunksize must be a positive integer")
    merged_file = resolve_tool_output(path, _MERGED_PATTERNS, label="bakta")
    try:
        reader = pd.read_csv(merged_file, sep=sep, dtype=str, chunksize=chunksize)
    except Exception as exc:
        raise ParserError(str(merged_file), f"pandas could not stream it: {exc}") from exc

    yielded = False
    resolved_bin: str | None = None
    resolved_type: str | None = None
    for chunk_number, raw in enumerate(reader, start=1):
        if raw.empty:
            continue
        if resolved_bin is None:
            resolved_bin = _require_column(
                raw, merged_file, bin_column, _BIN_CANDIDATES, role="bin"
            )
            resolved_type = _require_column(
                raw, merged_file, type_column, _TYPE_CANDIDATES, role="feature type"
            )
        assert resolved_type is not None and resolved_bin is not None
        if resolved_bin not in raw.columns or resolved_type not in raw.columns:
            raise ParserError(str(merged_file), "Bakta merged columns changed between chunks")
        bins = raw[resolved_bin].astype(str).str.strip()
        features = raw[resolved_type].astype(str).str.strip()
        invalid = (
            bins.eq("")
            | features.eq("")
            | bins.str.lower().eq("nan")
            | features.str.lower().eq("nan")
        )
        if invalid.any():
            raise ParserError(str(merged_file), "Bakta rows contain an empty bin or feature type")
        out = pd.DataFrame({"bin": bins, "feature": features, "count": 1.0}, index=raw.index)
        for column in (
            "feature_class",
            "class",
            "category",
            "sequence_id",
            "locus_tag",
            "gene",
            "product",
        ):
            if column in raw.columns:
                out[column] = raw[column].to_numpy()
        out = out.reset_index(drop=True)
        out.attrs.update(
            {"source": str(merged_file), "chunk": chunk_number, "chunksize": chunksize}
        )
        yielded = True
        yield out
    if not yielded:
        raise ParserError(str(merged_file), "Bakta merged feature table is empty")


def _require_column(
    frame: pd.DataFrame,
    source: Path,
    explicit: str | None,
    candidates: Sequence[str],
    *,
    role: str,
) -> str:
    """Return the column to use for ``role``, naming ``source`` when it is absent.

    :func:`~thetaverse.io._shared.pick_column` reports on an anonymous "input
    table"; a Bakta run has two tables, so the message has to say which one.
    """
    if explicit is not None:
        if explicit not in frame.columns:
            raise ParserError(
                str(source),
                f"{role} column {explicit!r} was requested but is not present; "
                f"available columns: {[str(c) for c in frame.columns]}",
            )
        return explicit

    found = pick_column(frame, candidates, required=False)
    if found is None:
        raise ParserError(
            str(source),
            f"no {role} column found. Looked for {list(candidates)}; "
            f"available columns: {[str(c) for c in frame.columns]}",
        )
    return found


def _resolve_metrics(metrics: bool | str | os.PathLike[str], merged_file: Path) -> Path | None:
    """Locate ``bakta_feature_metrics.tsv``, or return ``None`` to skip it.

    A boolean asks for the optional sibling lookup: the file lives beside the
    merged table, and a workflow run that failed to write it should not stop
    the counts from loading. An explicit path is a promise, so a missing file
    there is an error.
    """
    if metrics is False:
        return None
    if metrics is not True:
        candidate = Path(metrics).expanduser()
        return resolve_tool_output(candidate, _METRICS_PATTERNS, label="bakta metrics")
    try:
        return resolve_tool_output(merged_file.parent, _METRICS_PATTERNS, label="bakta metrics")
    except FileNotFoundError:
        _logger.info(
            "bakta: no bakta_feature_metrics.tsv beside %s; "
            "obs will hold no genome-level covariates",
            merged_file,
        )
        return None


def _attach_metrics(tdata: ThetaData, metrics_file: Path, *, sep: str) -> None:
    """Fold the per-bin metrics table onto ``tdata.obs``.

    Bins present in the metrics file but absent from the counts are dropped;
    bins present in the counts but absent from the metrics get missing values,
    so the obs frame always lines up with the matrix rows.
    """
    frame = read_delimited(metrics_file, sep=sep)
    bin_col = _require_column(frame, metrics_file, None, _BIN_CANDIDATES, role="bin")

    indexed = frame.copy()
    indexed[bin_col] = indexed[bin_col].astype(str)
    duplicated = indexed[bin_col][indexed[bin_col].duplicated()].unique().tolist()
    if duplicated:
        raise ParserError(
            str(metrics_file),
            f"expected one row per bin but these bin(s) repeat: {duplicated[:5]}",
        )
    indexed = indexed.set_index(bin_col)
    indexed.index.name = "sample"

    known = [c for c in _METRIC_COLUMNS if c in indexed.columns]
    if not known:
        raise ParserError(
            str(metrics_file),
            f"none of the expected metric columns {list(_METRIC_COLUMNS)} are "
            f"present; available columns: {[str(c) for c in frame.columns]}",
        )
    numeric = indexed[known].apply(pd.to_numeric, errors="coerce")

    aligned = numeric.reindex(tdata.obs_names)
    missing = [str(b) for b in tdata.obs_names if b not in numeric.index]
    if missing:
        _logger.info(
            "bakta: %d bin(s) have feature counts but no row in %s: %s",
            len(missing),
            metrics_file.name,
            ", ".join(missing[:5]),
        )

    existing = tdata.obs
    overlapping = [c for c in aligned.columns if c in existing.columns]
    tdata.obs = pd.concat([existing.drop(columns=overlapping), aligned], axis=1)
