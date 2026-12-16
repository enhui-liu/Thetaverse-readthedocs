"""Shared machinery for reading annotation-tool output into a :class:`ThetaData`.

The seven annotation workflows all emit the same two shapes, whatever the tool:

*long*
    One row per hit, with a sample column, a feature column, and optionally a
    value column — ``card_hits.tsv``, ``dbcan_hits.tsv``, ``vfdb_hits.tsv``.
*wide*
    A samples-by-features count matrix already pivoted —
    ``*_counts.tsv``, ``*_family_counts.tsv``, ``*_cog_counts.tsv``.

:func:`long_to_tdata` and :func:`wide_to_tdata` turn either into a ThetaData, so
each per-tool reader only has to say which columns mean what. That keeps the
readers small and makes them behave identically at the edges: absent samples,
duplicate hits, annotation columns, and empty files.
"""

from __future__ import annotations

import csv
import gzip
import os
from collections.abc import Sequence
from pathlib import Path
from typing import Literal, overload

import pandas as pd

from ..core.exceptions import ParserError
from ..core.logging import get_logger
from ..core.thetadata import ThetaData
from ._contracts import numeric_values, observation_entity, stamp_assay

__all__ = [
    "long_to_tdata",
    "wide_to_tdata",
    "read_delimited",
    "resolve_tool_output",
    "pick_column",
]

_logger = get_logger("io")


def read_delimited(path: str | os.PathLike[str], *, sep: str = "\t", **kwargs) -> pd.DataFrame:
    """Read a delimited tool output, raising :class:`ParserError` on failure.

    Parameters
    ----------
    path
        File to read.
    sep
        Field separator. Tool outputs in this package are tab-separated.
    **kwargs
        Passed to :func:`pandas.read_csv`.

    Raises
    ------
    FileNotFoundError
        If the file does not exist.
    ParserError
        If pandas cannot parse it, or it holds no rows.
    """
    file_path = Path(path).expanduser()
    if not file_path.exists():
        raise FileNotFoundError(f"Tool output not found: {file_path}")
    try:
        if (
            len(sep) == 1
            and kwargs.get("header", "infer") == "infer"
            and not kwargs.get("skiprows")
        ):
            opener = gzip.open if file_path.suffix == ".gz" else open
            with opener(file_path, "rt", encoding="utf-8-sig", newline="") as handle:
                comment = kwargs.get("comment")
                line = next(
                    (
                        line
                        for line in handle
                        if line.strip() and not (comment and line.startswith(comment))
                    ),
                    "",
                )
            columns = next(csv.reader([line], delimiter=sep))
            if len(set(columns)) != len(columns):
                raise ParserError(str(file_path), "duplicate source columns")
        frame = pd.read_csv(file_path, sep=sep, **kwargs)
    except Exception as exc:
        raise ParserError(str(file_path), f"pandas could not read it: {exc}") from exc
    if frame.empty:
        raise ParserError(str(file_path), "the file has a header but no rows")
    frame.attrs["thetaverse_source"] = str(file_path.resolve())
    return frame


@overload
def pick_column(
    frame: pd.DataFrame,
    candidates: Sequence[str],
    *,
    required: Literal[True] = ...,
    label: str = ...,
) -> str: ...


@overload
def pick_column(
    frame: pd.DataFrame,
    candidates: Sequence[str],
    *,
    required: Literal[False],
    label: str = ...,
) -> str | None: ...


def pick_column(
    frame: pd.DataFrame, candidates: Sequence[str], *, required: bool = True, label: str = "column"
) -> str | None:
    """Return the first column matching any of ``candidates``.

    Matching is case-insensitive and ignores surrounding whitespace, then falls
    back to a substring match. Tool outputs vary in capitalisation and in
    whether they use ``Sample`` or ``sample_id``, and pinning an exact spelling
    makes a reader brittle against a tool upgrade.

    Raises
    ------
    ParserError
        If nothing matches and ``required`` is true, naming what was available.
    """
    normalised = {str(c).strip().lower(): str(c) for c in frame.columns}

    for candidate in candidates:
        key = candidate.strip().lower()
        if key in normalised:
            return normalised[key]

    for candidate in candidates:
        key = candidate.strip().lower()
        for norm, original in normalised.items():
            if key in norm:
                return original

    if not required:
        return None
    raise ParserError(
        "input table",
        f"no {label} found. Looked for {list(candidates)}; "
        f"available columns: {[str(c) for c in frame.columns]}",
    )


def resolve_tool_output(
    path: str | os.PathLike[str], patterns: Sequence[str], *, label: str
) -> Path:
    """Resolve ``path`` to a single file, searching a directory if given one.

    Parameters
    ----------
    path
        A file, or a directory to search.
    patterns
        Glob patterns tried in order of preference, e.g.
        ``("*_hits.tsv", "*hits*.tsv")``.
    label
        Tool name, used in error messages.

    Returns
    -------
    Path
        The resolved file.

    Raises
    ------
    FileNotFoundError
        If nothing matches, listing the patterns tried.
    """
    candidate = Path(path).expanduser()
    if candidate.is_file():
        return candidate
    if not candidate.is_dir():
        raise FileNotFoundError(f"{label}: no such file or directory: {candidate}")

    for pattern in patterns:
        matches = sorted(candidate.glob(pattern))
        if matches:
            if len(matches) > 1:
                _logger.info(
                    "%s: %d files match %r in %s, using %s",
                    label,
                    len(matches),
                    pattern,
                    candidate,
                    matches[0].name,
                )
            return matches[0]

    raise FileNotFoundError(
        f"{label}: no output file found in {candidate}. Tried: {list(patterns)}"
    )


def long_to_tdata(
    frame: pd.DataFrame,
    *,
    sample_col: str,
    feature_col: str,
    value_col: str | None = None,
    aggfunc: str = "sum",
    assay_type: str = "feature",
    name: str | None = None,
    var_columns: Sequence[str] = (),
    obs_columns: Sequence[str] = (),
    samples: Sequence[str] | None = None,
    entity_type: str | None = None,
    measurement_type: str | None = None,
    unit: str | None = None,
) -> ThetaData:
    """Pivot a long hit table into a samples-by-features tdata.

    Parameters
    ----------
    frame
        Long table, one row per hit.
    sample_col, feature_col
        Columns naming the sample and the feature.
    value_col
        Column holding the quantity. ``None`` (the default) counts rows, which
        is what a hit table without an abundance column means.
    aggfunc
        How to combine several rows for the same sample/feature pair.
    assay_type
        Value for :attr:`ThetaData.assay_type`, e.g. ``"arg"``.
    name
        Assay label.
    var_columns
        Columns carrying per-feature annotation (drug class, CAZy class, VF
        category). A column is attached to ``var`` only where it is constant
        within a feature; a column that varies is skipped with a log message
        rather than silently taking the first value.
    obs_columns
        Columns carrying per-sample annotation, attached to ``obs`` on the same
        constant-within-group rule.
    samples
        Full list of samples to represent. Samples with no hits become
        all-zero rows, which matters because "this sample was searched and
        nothing was found" is different from "this sample was not searched".

    Returns
    -------
    ThetaData

    Raises
    ------
    ParserError
        If a named column is absent, or nothing survives the pivot.

    Examples
    --------
    >>> import pandas as pd
    >>> hits = pd.DataFrame({"sample": ["s1", "s1", "s2"],
    ...                      "family": ["GH13", "GH13", "GT2"]})
    >>> tdata = long_to_tdata(hits, sample_col="sample", feature_col="family")
    >>> tdata.X.loc["s1", "GH13"]
    2.0
    """
    for column, role in ((sample_col, "sample"), (feature_col, "feature")):
        if column not in frame.columns:
            raise ParserError(
                "hit table",
                f"{role} column {column!r} is missing; available: "
                f"{[str(c) for c in frame.columns]}",
            )

    work = frame.copy()
    if work[sample_col].isna().any() or work[sample_col].astype(str).str.strip().eq("").any():
        raise ParserError("hit table", "empty observation identifier")
    # Drop missing feature labels BEFORE stringifying. On pandas < 2.1
    # astype(str) turns NaN into the literal string "nan", which then passes
    # both notna() and the emptiness check and becomes a bogus feature column.
    work = work[work[feature_col].notna()]
    work[sample_col] = work[sample_col].astype(str)
    work[feature_col] = work[feature_col].astype(str)
    work = work[work[feature_col].str.strip() != ""]
    if work.empty:
        raise ParserError("hit table", "no rows remain after dropping empty feature labels")

    if value_col is None:
        work = work.assign(_thetaverse_value=1.0)
        value = "_thetaverse_value"
    else:
        if value_col not in work.columns:
            raise ParserError(
                "hit table",
                f"value column {value_col!r} is missing; available: "
                f"{[str(c) for c in work.columns]}",
            )
        value = value_col
        # Cast to float rather than filling an integer column with 0.0: pandas
        # rejects a float fill_value on an int64 block during the pivot below,
        # which would make every tidy integer count table unreadable.
        work[value] = numeric_values(work[value], source="hit table")

    matrix = work.pivot_table(
        index=sample_col, columns=feature_col, values=value, aggfunc=aggfunc, fill_value=0.0
    )
    matrix.index = matrix.index.astype(str)
    matrix.columns = matrix.columns.astype(str)
    matrix.index.name = "sample"
    matrix.columns.name = "feature"

    if samples is not None:
        wanted = [str(s) for s in samples]
        if len(wanted) != len(set(wanted)) or any(not s.strip() for s in wanted):
            raise ParserError("hit table", "requested observations must be unique and nonempty")
        missing = [s for s in wanted if s not in matrix.index]
        if missing:
            _logger.info(
                "%s sample(s) had no hits and are represented as all-zero rows: %s",
                len(missing),
                ", ".join(missing[:5]),
            )
        matrix = matrix.reindex(wanted).fillna(0.0)

    var = _constant_annotations(work, key=feature_col, columns=var_columns, axis="feature")
    obs = _constant_annotations(work, key=sample_col, columns=obs_columns, axis="sample")

    tdata = ThetaData(
        matrix.astype(float),
        obs=obs.reindex(matrix.index) if obs is not None else None,
        var=var.reindex(matrix.columns) if var is not None else None,
        assay_type=assay_type,
        name=name,
    )
    tdata.layers["counts"] = tdata.X.copy()
    stamp_assay(
        tdata,
        entity_type=entity_type or observation_entity(sample_col),
        measurement_type=measurement_type
        or ("annotation_count" if value_col is None else "reported_quantity"),
        unit=unit or ("hits" if value_col is None else "unknown"),
        sources=[frame.attrs["thetaverse_source"]] if "thetaverse_source" in frame.attrs else (),
    )
    tdata.uns["reader_contract"]["zero_policy"] = (
        "absent hit pairs and explicitly requested searched observations are zero"
    )
    return tdata


def _constant_annotations(
    frame: pd.DataFrame, *, key: str, columns: Sequence[str], axis: str
) -> pd.DataFrame | None:
    """Collect the columns that take a single value within each group of ``key``."""
    usable = [c for c in columns if c in frame.columns and c != key]
    if not usable:
        return None

    grouped = frame.groupby(key, sort=True)
    collected: dict[str, pd.Series] = {}
    for column in usable:
        distinct = grouped[column].nunique(dropna=True)
        if (distinct > 1).any():
            varying = distinct[distinct > 1].index.tolist()
            _logger.info(
                "annotation %r varies within %d %s(s) (e.g. %s) and was not attached",
                column,
                len(varying),
                axis,
                ", ".join(map(str, varying[:3])),
            )
            continue
        collected[column] = grouped[column].first()

    if not collected:
        return None
    annotation = pd.DataFrame(collected)
    annotation.index = annotation.index.astype(str)
    return annotation


def wide_to_tdata(
    frame: pd.DataFrame,
    *,
    assay_type: str = "feature",
    name: str | None = None,
    index_col: str | None = None,
    features_are_rows: bool = False,
    entity_type: str | None = None,
    measurement_type: str = "reported_quantity",
    unit: str = "unknown",
) -> ThetaData:
    """Turn an already-pivoted count matrix into a ThetaData.

    Parameters
    ----------
    frame
        Wide table. If ``index_col`` is given it is moved to the index first,
        otherwise the existing index is used.
    assay_type, name
        Passed through to :class:`ThetaData`.
    index_col
        Column holding the sample (or feature) names.
    features_are_rows
        Transpose before building the ThetaData.

    Raises
    ------
    ParserError
        If no numeric columns remain.
    """
    work = frame.copy()
    if index_col is not None:
        if index_col not in work.columns:
            raise ParserError(
                "count table",
                f"index column {index_col!r} is missing; available: "
                f"{[str(c) for c in work.columns]}",
            )
        work = work.set_index(index_col)

    if features_are_rows:
        work = work.T

    numeric = work.apply(pd.to_numeric, errors="coerce")
    dropped = [
        str(c)
        for c in numeric.columns
        if numeric[c].isna().all()
        and work[c].notna().any()
        and not pd.api.types.is_numeric_dtype(work[c])
    ]
    if dropped:
        numeric = numeric.drop(columns=dropped)
    if numeric.shape[1] == 0:
        raise ParserError("count table", "no numeric columns were found")

    numeric = numeric_values(work[numeric.columns], source="count table", allow_missing=True)
    if numeric.index.has_duplicates or numeric.columns.has_duplicates:
        raise ParserError("count table", "duplicate observation or feature identifiers")
    if numeric.index.isna().any() or any(not str(v).strip() for v in numeric.index):
        raise ParserError("count table", "empty observation identifier")
    numeric.index = numeric.index.astype(str)
    numeric.columns = numeric.columns.astype(str)
    numeric.index.name = "sample"
    numeric.columns.name = "feature"

    # A wholly non-numeric column of a samples-as-rows matrix is indexed by
    # sample, so it is per-sample information and belongs in obs. Reindexing it
    # onto the feature axis, as an earlier version did, produced an all-NaN
    # frame and silently lost the values.
    obs = None
    if dropped:
        obs = work[dropped].copy()
        obs.index = obs.index.astype(str)
        obs = obs.reindex(numeric.index)

    tdata = ThetaData(numeric.astype(float), obs=obs, assay_type=assay_type, name=name)
    tdata.layers["counts"] = tdata.X.copy()
    stamp_assay(
        tdata,
        entity_type=entity_type or observation_entity(index_col or work.index.name),
        measurement_type=measurement_type,
        unit=unit,
        sources=[frame.attrs["thetaverse_source"]] if "thetaverse_source" in frame.attrs else (),
    )
    return tdata
