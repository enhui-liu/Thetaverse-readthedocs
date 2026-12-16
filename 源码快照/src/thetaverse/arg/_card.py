"""Reader for CARD/RGI antimicrobial-resistance summaries.

RGI runs over one protein FASTA per sample are summarised into five tables:

``card_hits.tsv``
    The long hit table: every RGI row from every sample, concatenated, with
    ``sample`` and ``source_file`` prepended. Carries the RGI annotation
    columns (``Best_Hit_ARO``, ``Drug Class``, ``Resistance Mechanism``,
    ``AMR Gene Family``, ``ARO``, ...).
``card_gene_counts.tsv``, ``card_drug_class_counts.tsv``, ``card_mechanism_counts.tsv``
    Samples-by-feature count matrices, one per level.
``card_counts.tsv``
    A duplicate of the drug-class matrix, written under the generic name.

An RGI hit is meaningful at three levels — the resistance gene itself, the drug
classes it confers resistance to, and the mechanism it uses — so ``level``
selects which of those becomes the feature axis. The long table can produce any
of the three (multi-valued ``Drug Class`` / ``Resistance Mechanism`` cells are
split on ``;`` exactly as the workflow does when it builds its matrices), and
each level also has a pre-pivoted wide table to fall back on.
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

__all__ = ["read_card", "read_card_chunked"]

_logger = get_logger(__name__)

Level = Literal["gene", "drug_class", "mechanism"]
Shape = Literal["auto", "long", "wide"]

_LEVELS: tuple[str, ...] = ("gene", "drug_class", "mechanism")

#: Column spellings RGI has used for each level, most specific first.
_FEATURE_CANDIDATES: dict[str, tuple[str, ...]] = {
    "gene": ("Best_Hit_ARO", "ARO_name", "best_hit_aro", "aro_name", "Best_Hit", "AMR Gene Family"),
    "drug_class": ("Drug Class", "drug_class", "Drug_Class", "drug"),
    "mechanism": ("Resistance Mechanism", "resistance_mechanism", "mechanism", "mechan"),
}

#: Per-feature annotation attached to a gene-level tdata: canonical name -> the
#: RGI spellings to look for.
_GENE_ANNOTATIONS: dict[str, tuple[str, ...]] = {
    "drug_class": _FEATURE_CANDIDATES["drug_class"],
    "resistance_mechanism": _FEATURE_CANDIDATES["mechanism"],
    "amr_gene_family": ("AMR Gene Family", "amr_gene_family", "gene family"),
    "aro_accession": ("ARO",),
    "model_type": ("Model_type", "model type"),
}

_SAMPLE_CANDIDATES: tuple[str, ...] = ("sample", "sample_id", "sample_name")

#: Globs for the long hit table, in order of preference.
_LONG_PATTERNS: tuple[str, ...] = ("{prefix}_hits.tsv", "*_hits.tsv", "*hits*.tsv")

#: Globs for the wide count table of each level, in order of preference.
_WIDE_PATTERNS: dict[str, tuple[str, ...]] = {
    "gene": ("{prefix}_gene_counts.tsv", "*_gene_counts.tsv", "*gene_counts*.tsv"),
    "drug_class": (
        "{prefix}_drug_class_counts.tsv",
        "*_drug_class_counts.tsv",
        "{prefix}_counts.tsv",
        "*_counts.tsv",
    ),
    "mechanism": (
        "{prefix}_mechanism_counts.tsv",
        "*_mechanism_counts.tsv",
        "*mechanism_counts*.tsv",
    ),
}


def read_card(
    path: str | os.PathLike[str],
    *,
    assay_type: str = "arg",
    name: str | None = None,
    samples: Sequence[str] | None = None,
    level: Level = "gene",
    table: Shape = "auto",
    prefix: str = "card",
    sep: str = "\t",
    delimiter: str = ";",
) -> ThetaData:
    """Read CARD/RGI summary output into a ThetaData.

    Parameters
    ----------
    path
        Either a specific file (``card_hits.tsv``, ``card_gene_counts.tsv``,
        ...) or a directory holding the summary tables, in which case the
        file matching ``level`` and ``table`` is located automatically.
    assay_type
        Value for :attr:`~thetaverse.core.ThetaData.assay_type`. ARG tables
        are ``"arg"``.
    name
        Assay label. Defaults to the stem of the file actually read.
    samples
        Full list of samples the search covered. Samples with no hits become
        all-zero rows rather than being absent, which keeps "searched, nothing
        found" distinguishable from "not searched".
    level
        Feature axis: ``"gene"`` (the resistance gene, ``Best_Hit_ARO``),
        ``"drug_class"``, or ``"mechanism"``. Only ``"gene"`` carries
        per-feature annotation.
    table
        ``"long"`` forces the hit table, ``"wide"`` forces the pre-pivoted count
        matrix, ``"auto"`` (default) prefers the hit table when one is present
        because it is the only shape that can carry annotation.
    prefix
        Output prefix the workflow ran with (``--prefix``, default ``card``).
    sep
        Field separator. The workflow writes tab-separated files.
    delimiter
        Separator inside multi-valued ``Drug Class`` / ``Resistance Mechanism``
        cells. The workflow splits these on ``";"`` when counting, and so does
        this reader.

    Returns
    -------
    ThetaData
        Samples as rows, resistance features as columns, with a ``"counts"``
        layer holding the same matrix. Gene-level assays carry ``drug_class``,
        ``resistance_mechanism``, ``amr_gene_family``, ``aro_accession`` and
        ``model_type`` in :attr:`~thetaverse.core.ThetaData.var` wherever those
        are constant within a gene.

    Raises
    ------
    FileNotFoundError
        If ``path`` does not exist, or is a directory holding no matching
        output file.
    ParserError
        If the file cannot be parsed, holds no rows, or lacks the columns the
        requested ``level`` needs.
    ValidationError
        If ``level`` or ``table`` is not one of the accepted values.

    Examples
    --------
    >>> tdata = read_card("results/card")                      # doctest: +SKIP
    >>> tdata.var.loc["tetM", "drug_class"]                    # doctest: +SKIP
    'tetracycline antibiotic'
    >>> read_card("results/card", level="mechanism").shape     # doctest: +SKIP
    (12, 5)
    """
    if level not in _LEVELS:
        raise ValidationError(f"level must be one of {list(_LEVELS)}, got {level!r}")
    if table not in ("auto", "long", "wide"):
        raise ValidationError(f"table must be 'auto', 'long' or 'wide', got {table!r}")

    file_path = _resolve(path, level=level, table=table, prefix=prefix)
    frame = read_delimited(file_path, sep=sep, dtype=str)

    if table == "auto":
        sample_col = pick_column(frame, _SAMPLE_CANDIDATES, required=False)
        shape: str = "long" if sample_col is not None else "wide"
    else:
        shape = table

    if shape == "long":
        tdata = _from_long(
            frame,
            file_path=file_path,
            level=level,
            assay_type=assay_type,
            name=name,
            samples=samples,
            delimiter=delimiter,
        )
    else:
        tdata = _from_wide(
            frame,
            file_path=file_path,
            assay_type=assay_type,
            name=name,
            samples=samples,
        )

    tdata.record(
        "io.read_card",
        path=str(file_path),
        level=level,
        table=shape,
        assay_type=assay_type,
        inputs=[str(file_path)],
        notes=(
            f"{shape} CARD/RGI table at {level} level: "
            f"{tdata.n_obs} sample(s) x {tdata.n_vars} feature(s)"
        ),
    )
    return tdata


def read_card_chunked(
    path: str | os.PathLike[str],
    *,
    chunksize: int = 100_000,
    level: Level = "gene",
    sep: str = "\t",
    delimiter: str = ";",
) -> Iterator[pd.DataFrame]:
    """Stream CARD/RGI hit rows as canonical ``sample``/``feature`` blocks.

    Only the potentially large long hit table is accepted; pre-pivoted count
    matrices are already bounded and remain covered by :func:`read_card`.
    Multi-valued drug-class and mechanism cells are split with the same
    delimiter as the workflow. Each expanded hit carries ``count=1`` and
    optional RGI annotations. Repeated sample-feature pairs across blocks are
    expected and must be aggregated explicitly by the caller.
    """
    if level not in _LEVELS:
        raise ValidationError(f"level must be one of {list(_LEVELS)}, got {level!r}")
    if isinstance(chunksize, bool) or not isinstance(chunksize, int) or chunksize <= 0:
        raise ValidationError("chunksize must be a positive integer")
    if not isinstance(delimiter, str) or not delimiter:
        raise ValidationError("delimiter must be a non-empty string")
    file_path = _resolve(path, level=level, table="long", prefix="card")
    try:
        reader = pd.read_csv(file_path, sep=sep, dtype=str, chunksize=chunksize)
    except Exception as exc:
        raise ParserError(str(file_path), f"pandas could not stream it: {exc}") from exc

    yielded = False
    for chunk_number, raw in enumerate(reader, start=1):
        if raw.empty:
            continue
        sample_col = pick_column(raw, _SAMPLE_CANDIDATES, required=False)
        feature_col = pick_column(raw, _FEATURE_CANDIDATES[level], required=False)
        if sample_col is None or feature_col is None:
            missing = "sample" if sample_col is None else f"{level.replace('_', ' ')}"
            raise ParserError(str(file_path), f"CARD/RGI hit table has no {missing} column")
        samples = raw[sample_col].astype(str).str.strip()
        features = raw[feature_col].fillna("").astype(str).str.split(delimiter)
        work = pd.DataFrame({"sample": samples, "feature": features}, index=raw.index).explode(
            "feature"
        )
        work["feature"] = work["feature"].astype(str).str.strip()
        invalid = work["sample"].eq("") | work["sample"].str.lower().eq("nan")
        invalid |= work["feature"].eq("") | work["feature"].str.lower().eq("nan")
        work = work.loc[~invalid].copy()
        if work.empty:
            continue
        work["count"] = 1.0
        if level == "gene":
            for canonical, candidates in _GENE_ANNOTATIONS.items():
                column = pick_column(raw, candidates, required=False)
                if column is None or column == feature_col:
                    continue
                values = raw[column].astype("string").str.strip().reindex(work.index)
                work[canonical] = values.to_numpy()
        if "source_file" in raw.columns:
            work["source_file"] = raw["source_file"].astype(str).reindex(work.index).to_numpy()
        work = work.reset_index(drop=True)
        # Splitting a multi-valued RGI cell can expand one input chunk. Slice
        # the expanded rows again so the public row-block bound remains true.
        for subchunk, start in enumerate(range(0, len(work), chunksize), start=1):
            block = work.iloc[start : start + chunksize].copy()
            block.attrs.update(
                {
                    "source": str(file_path),
                    "level": level,
                    "chunk": chunk_number,
                    "subchunk": subchunk,
                    "chunksize": chunksize,
                }
            )
            yielded = True
            yield block
    if not yielded:
        raise ParserError(str(file_path), "CARD/RGI hit table is empty or has no usable features")


def _resolve(path: str | os.PathLike[str], *, level: str, table: str, prefix: str) -> Path:
    """Locate the file to read, searching ``path`` when it is a directory."""
    long_patterns = tuple(p.format(prefix=prefix) for p in _LONG_PATTERNS)
    wide_patterns = tuple(p.format(prefix=prefix) for p in _WIDE_PATTERNS[level])

    if table == "long":
        patterns = long_patterns
    elif table == "wide":
        patterns = wide_patterns
    else:
        patterns = long_patterns + wide_patterns

    return resolve_tool_output(path, patterns, label="CARD/RGI")


def _from_long(
    frame: pd.DataFrame,
    *,
    file_path: Path,
    level: str,
    assay_type: str,
    name: str | None,
    samples: Sequence[str] | None,
    delimiter: str,
) -> ThetaData:
    """Build a ThetaData from ``card_hits.tsv``, one row per RGI hit."""
    sample_col = pick_column(frame, _SAMPLE_CANDIDATES, required=False)
    if sample_col is None:
        raise ParserError(
            str(file_path),
            "expected a CARD/RGI hit table with a sample column; looked for "
            f"{list(_SAMPLE_CANDIDATES)}, available columns: "
            f"{[str(c) for c in frame.columns]}",
        )

    feature_col = pick_column(frame, _FEATURE_CANDIDATES[level], required=False)
    if feature_col is None:
        raise ParserError(
            str(file_path),
            f"expected a {level.replace('_', ' ')} column for level={level!r}; looked for "
            f"{list(_FEATURE_CANDIDATES[level])}, available columns: "
            f"{[str(c) for c in frame.columns]}",
        )

    work = pd.DataFrame(
        {"sample": frame[sample_col], "feature": frame[feature_col]}, index=frame.index
    )

    var_columns: list[str] = []
    if level == "gene":
        for canonical, candidates in _GENE_ANNOTATIONS.items():
            column = pick_column(frame, candidates, required=False)
            # A fallback substring match can land on the feature column itself
            # (``ARO`` inside ``Best_Hit_ARO``); that is not annotation.
            if column is None or column == feature_col:
                continue
            work[canonical] = frame[column].astype("string").str.strip()
            var_columns.append(canonical)

    # RGI packs several drug classes or mechanisms into one cell, and the
    # workflow counts each part separately when it builds its matrices. Split
    # the same way so the long path and the wide path agree.
    work["feature"] = work["feature"].fillna("").astype(str).str.split(delimiter)
    work = work.explode("feature")
    work["feature"] = work["feature"].str.strip()

    try:
        tdata = long_to_tdata(
            work,
            sample_col="sample",
            feature_col="feature",
            assay_type=assay_type,
            name=name if name is not None else file_path.stem,
            var_columns=var_columns,
            samples=samples,
        )
    except ParserError as exc:
        raise ParserError(str(file_path), exc.reason) from exc

    _logger.debug(
        "%s: %d hit row(s) -> %d feature(s) at %s level",
        file_path.name,
        len(frame),
        tdata.n_vars,
        level,
    )
    return tdata


def _from_wide(
    frame: pd.DataFrame,
    *,
    file_path: Path,
    assay_type: str,
    name: str | None,
    samples: Sequence[str] | None,
) -> ThetaData:
    """Build a ThetaData from a pre-pivoted ``card_*_counts.tsv`` matrix."""
    if frame.shape[1] < 2:
        raise ParserError(
            str(file_path),
            "expected a CARD/RGI count matrix with a sample column followed by one "
            f"column per feature, but found only {frame.shape[1]} column(s): "
            f"{[str(c) for c in frame.columns]}",
        )

    # The workflow writes these with ``to_csv(sep='\t')``, so the sample names
    # sit in an unnamed leading column that pandas reads as ``Unnamed: 0``.
    work = frame.set_index(frame.columns[0])
    work.index = work.index.astype(str)
    work.index.name = "sample"

    if samples is not None:
        wanted = [str(s) for s in samples]
        missing = [s for s in wanted if s not in work.index]
        if missing:
            _logger.info(
                "%s: %d sample(s) absent from the count matrix are represented as "
                "all-zero rows: %s",
                file_path.name,
                len(missing),
                ", ".join(missing[:5]),
            )
        # Fill before the pivot so an entirely absent sample does not turn every
        # column all-missing and get dropped as non-numeric.
        work = work.reindex(wanted).fillna("0")

    try:
        return wide_to_tdata(
            work,
            assay_type=assay_type,
            name=name if name is not None else file_path.stem,
        )
    except ParserError as exc:
        raise ParserError(str(file_path), exc.reason) from exc
