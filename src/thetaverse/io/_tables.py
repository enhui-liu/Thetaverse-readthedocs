"""Readers and writers for feature tables and sample metadata."""

from __future__ import annotations

import os
from pathlib import Path
from typing import Any, Literal

import pandas as pd

from ..core.exceptions import ParserError, ValidationError
from ..core.logging import get_logger
from ..core.thetadata import SparseThetaData, ThetaData
from ._contracts import numeric_values, stamp_assay

__all__ = [
    "read_abundance_table",
    "read_abundance_table_chunked",
    "read_sample_metadata",
    "read_feature_metadata",
    "write_table",
    "tdata_to_frame",
]

_logger = get_logger("io")

Orientation = Literal["auto", "samples_are_rows", "features_are_rows"]

#: Extensions mapped to the pandas separator to use.
_SEPARATORS: dict[str, str] = {
    ".tsv": "\t",
    ".tab": "\t",
    ".txt": "\t",
    ".csv": ",",
}


def _infer_separator(path: Path, explicit: str | None) -> str:
    """Pick a field separator from an explicit value or the file extension."""
    if explicit is not None:
        return explicit
    suffixes = [s.lower() for s in path.suffixes]
    # Handle .tsv.gz and friends by looking past the compression suffix.
    for suffix in reversed(suffixes):
        if suffix in _SEPARATORS:
            return _SEPARATORS[suffix]
    return "\t"


def _looks_like_features_as_rows(frame: pd.DataFrame) -> bool:
    """Heuristic for a table written with features down the side.

    Metagenomic tables are conventionally taxa/genes as rows and samples as
    columns, but plenty of pipelines emit the transpose. Two signals decide it:
    an index whose labels look like taxonomy or gene identifiers, and the more
    general observation that feature counts usually exceed sample counts.
    """
    index_text = " ".join(str(i) for i in frame.index[:50]).lower()
    taxonomic_markers = ("k__", "d__", "p__", "g__", "s__", ";", "|")
    if any(marker in index_text for marker in taxonomic_markers):
        return True

    column_text = " ".join(str(c) for c in frame.columns[:50]).lower()
    if any(marker in column_text for marker in taxonomic_markers):
        return False

    # Fall back on shape: more rows than columns suggests rows are features.
    return frame.shape[0] > frame.shape[1]


def read_abundance_table(
    path: str | os.PathLike[str],
    *,
    orientation: Orientation = "auto",
    sep: str | None = None,
    index_col: int | str = 0,
    sample_metadata: str | os.PathLike[str] | pd.DataFrame | None = None,
    feature_metadata: str | os.PathLike[str] | pd.DataFrame | None = None,
    assay_type: str = "feature",
    name: str | None = None,
    comment: str | None = None,
    fill_missing: float | None = None,
    sparse: bool = False,
    entity_type: str = "Sample",
    measurement_type: str = "reported_quantity",
    unit: str = "unknown",
    **read_kwargs: Any,
) -> ThetaData:
    """Read a feature abundance table into a :class:`~thetaverse.core.ThetaData`.

    Parameters
    ----------
    path
        Delimited text file. ``.csv`` is read comma-separated, everything else
        tab-separated unless ``sep`` says otherwise. Compressed files are
        handled by pandas.
    orientation
        ``"samples_are_rows"`` or ``"features_are_rows"`` to state the layout
        explicitly. ``"auto"`` (default) inspects the labels and shape, logging
        what it decided.
    sep
        Field separator override.
    index_col
        Column to use as the row index.
    sample_metadata
        Sample table, or a path to one, aligned onto the ThetaData's samples.
    feature_metadata
        Feature table, or a path to one, aligned onto the ThetaData's features.
    assay_type
        Value for :attr:`ThetaData.assay_type`, e.g. ``"taxonomy"``.
    name
        Assay label. Defaults to the file stem.
    comment
        Character introducing comment lines, e.g. ``"#"`` for comment-prefixed
        headers.
    fill_missing
        Value substituted for missing entries. ``None`` (default) leaves them
        as NaN so unmeasured values are not silently converted to observations.
        Supplying a value is an explicit conversion recorded in the reader
        contract and provenance.
    sparse
        Return a native CSR-backed :class:`~thetaverse.core.SparseThetaData`.
        This keeps the parsed feature table sparse for downstream operations;
        parsing itself still uses pandas, so use a chunked external reader when
        the input file cannot fit in memory.
    **read_kwargs
        Passed through to :func:`pandas.read_csv`.

    Returns
    -------
    ThetaData
        Samples as rows, features as columns.

    Raises
    ------
    ParserError
        If the file is empty, unparseable, or holds no numeric columns.

    Examples
    --------
    >>> tdata = read_abundance_table("counts.tsv", assay_type="taxonomy")  # doctest: +SKIP
    """
    file_path = Path(path).expanduser()
    if not file_path.exists():
        raise FileNotFoundError(f"Abundance table not found: {file_path}")

    separator = _infer_separator(file_path, sep)
    try:
        frame = pd.read_csv(
            file_path, sep=separator, index_col=index_col, comment=comment, **read_kwargs
        )
    except Exception as exc:
        raise ParserError(str(file_path), f"pandas could not read it: {exc}") from exc

    if frame.empty:
        raise ParserError(str(file_path), "the table is empty")

    if orientation == "auto":
        transpose = _looks_like_features_as_rows(frame)
        _logger.debug(
            "%s: inferred %s layout",
            file_path.name,
            "features-as-rows" if transpose else "samples-as-rows",
        )
    else:
        transpose = orientation == "features_are_rows"

    # Set aside any wholly non-numeric columns that rode along — a lineage
    # string, a taxonomy label, a group assignment. This must happen BEFORE the
    # transpose: such a column is indexed by whatever the file's rows are, so
    # in a features-as-rows table it annotates features, and in a
    # samples-as-rows table it annotates samples. Transposing first would turn
    # it into a bogus extra row instead.
    numeric = frame.apply(pd.to_numeric, errors="coerce")
    annotation_columns = [
        str(c)
        for c in numeric.columns
        if numeric[c].isna().all()
        and frame[c].notna().any()
        and not pd.api.types.is_numeric_dtype(frame[c])
    ]
    annotation: pd.DataFrame | None = None
    if annotation_columns:
        _logger.info(
            "%s: moving %d non-numeric column(s) into %s metadata: %s",
            file_path.name,
            len(annotation_columns),
            "feature" if transpose else "sample",
            ", ".join(annotation_columns[:5]),
        )
        annotation = frame[annotation_columns].copy()
        annotation.index = annotation.index.astype(str)
        numeric = numeric.drop(columns=annotation_columns)

    numeric = numeric_values(frame[numeric.columns], source=file_path, allow_missing=True)
    if transpose:
        numeric = numeric.T

    if numeric.shape[1] == 0:
        raise ParserError(str(file_path), "no numeric columns were found")

    missing_values = int(numeric.isna().to_numpy().sum())
    if fill_missing is not None:
        numeric = numeric.fillna(fill_missing)
    missing_filled = missing_values if fill_missing is not None else 0

    obs = _load_annotation(sample_metadata, "sample_metadata")
    var = _load_annotation(feature_metadata, "feature_metadata")

    if annotation is not None:
        # In a features-as-rows file the annotation is indexed by feature; in a
        # samples-as-rows file, by sample. An explicitly supplied metadata
        # table wins over a stray column of the same name.
        if transpose:
            var = _merge_annotation(var, annotation)
        else:
            obs = _merge_annotation(obs, annotation)

    data_class = SparseThetaData if sparse else ThetaData
    tdata = data_class(
        numeric,
        obs=obs,
        var=var,
        assay_type=assay_type,
        name=name or file_path.stem,
    )
    stamp_assay(
        tdata,
        entity_type=entity_type,
        measurement_type=measurement_type,
        unit=unit,
        sources=[file_path],
    )
    tdata.uns["reader_contract"]["fill_missing"] = fill_missing
    tdata.uns["reader_contract"]["missing_values"] = missing_values
    tdata.uns["reader_contract"]["missing_filled"] = missing_filled
    tdata.record(
        "io.read_abundance_table",
        path=str(file_path),
        orientation="features_are_rows" if transpose else "samples_are_rows",
        assay_type=assay_type,
        storage="csr" if sparse else "dense",
        inputs=[str(file_path)],
        missing_values=missing_values,
        missing_filled=missing_filled,
        notes=f"{tdata.n_obs} sample(s) x {tdata.n_vars} feature(s)",
    )
    return tdata


def read_abundance_table_chunked(
    path: str | os.PathLike[str],
    *,
    chunksize: int = 10_000,
    orientation: Literal["samples_are_rows"] = "samples_are_rows",
    sep: str | None = None,
    index_col: int | str = 0,
    sample_metadata: str | os.PathLike[str] | pd.DataFrame | None = None,
    feature_metadata: str | os.PathLike[str] | pd.DataFrame | None = None,
    assay_type: str = "feature",
    name: str | None = None,
    comment: str | None = None,
    fill_missing: float | None = None,
    entity_type: str = "Sample",
    measurement_type: str = "reported_quantity",
    unit: str = "unknown",
    **read_kwargs: Any,
) -> SparseThetaData:
    """Read a samples-as-rows abundance table incrementally into CSR storage.

    Unlike :func:`read_abundance_table`, this reader never holds the complete
    numeric table as a pandas ``DataFrame``. Each chunk is converted to CSR and
    discarded after it is appended, making it suitable for large delimited
    count tables that fit on disk but not comfortably in memory.

    The orientation is intentionally explicit: the first column (or
    ``index_col``) must identify samples and all remaining columns must be
    numeric features. Feature-as-rows tables should be transposed upstream or
    read with :func:`read_abundance_table`.

    Parameters
    ----------
    path
        Delimited samples-by-features table. Compression is inferred by
        pandas from the file suffix.
    chunksize
        Number of sample rows parsed per chunk.
    orientation
        Must be ``"samples_are_rows"``. Feature-as-rows input requires an
        explicit transpose before using this out-of-core reader.
    sep, index_col, sample_metadata, feature_metadata, assay_type, name, comment, fill_missing, **read_kwargs
        The corresponding options from :func:`read_abundance_table`. Metadata
        frames are loaded once after the chunks have been assembled.

    Returns
    -------
    SparseThetaData
        Native CSR-backed samples-by-features object.

    Raises
    ------
    ValidationError
        If ``chunksize`` is not positive or a non-numeric feature column is
        encountered.
    ParserError
        If pandas cannot parse the file or it has no rows/features.
    """
    file_path = Path(path).expanduser()
    if not file_path.exists():
        raise FileNotFoundError(f"Abundance table not found: {file_path}")
    if orientation != "samples_are_rows":
        raise ValidationError(
            "read_abundance_table_chunked only supports orientation='samples_are_rows'"
        )
    if isinstance(chunksize, bool) or not isinstance(chunksize, int) or chunksize <= 0:
        raise ValidationError(f"chunksize must be a positive integer, got {chunksize!r}")

    separator = _infer_separator(file_path, sep)
    try:
        reader = pd.read_csv(
            file_path,
            sep=separator,
            index_col=index_col,
            comment=comment,
            chunksize=chunksize,
            **read_kwargs,
        )
        chunks: list[Any] = []
        sample_labels: list[str] = []
        feature_names: list[str] | None = None
        sample_annotations: list[pd.DataFrame] = []
        missing_values = 0
        for chunk in reader:
            if chunk.empty:
                continue
            chunk.index = chunk.index.astype(str)
            numeric = chunk.apply(pd.to_numeric, errors="coerce")
            non_numeric_columns: list[Any] = []
            for column in numeric.columns:
                raw = chunk[column]
                invalid = raw.notna() & numeric[column].isna()
                if invalid.any() and numeric[column].notna().any():
                    raise ParserError(
                        str(file_path),
                        f"column {column!r} mixes numeric and non-numeric values",
                    )
                # An all-missing numeric chunk is retained as a feature. Only
                # object-like, wholly non-convertible columns are lifted as
                # sample annotations; this prevents a feature that happens to
                # be absent in the first chunk from disappearing.
                if numeric[column].isna().all() and not pd.api.types.is_numeric_dtype(raw):
                    non_numeric_columns.append(column)
            if non_numeric_columns:
                non_numeric = [str(c) for c in non_numeric_columns]
                # A chunked path cannot safely infer whether an arbitrary
                # string column is a feature annotation after later chunks;
                # retain it as sample metadata instead.
                lifted = chunk[non_numeric_columns].copy()
                lifted.columns = non_numeric
                sample_annotations.append(lifted)
                numeric = numeric.drop(columns=non_numeric_columns)
            numeric = numeric_values(chunk[numeric.columns], source=file_path, allow_missing=True)
            missing_values += int(numeric.isna().to_numpy().sum())
            if fill_missing is not None:
                numeric = numeric.fillna(fill_missing)
            if numeric.shape[1] == 0:
                raise ParserError(str(file_path), "no numeric columns were found")
            numeric.columns = numeric.columns.astype(str)
            current_features = numeric.columns.tolist()
            if feature_names is None:
                feature_names = current_features
            elif current_features != feature_names:
                raise ParserError(str(file_path), "feature columns changed between chunks")
            from scipy import sparse as scipy_sparse

            chunks.append(scipy_sparse.csr_matrix(numeric.to_numpy(dtype=float, copy=False)))
            sample_labels.extend(chunk.index.tolist())
    except ParserError:
        raise
    except (OSError, ValueError, TypeError) as exc:
        raise ParserError(str(file_path), f"pandas could not read it incrementally: {exc}") from exc

    if not chunks or feature_names is None:
        raise ParserError(str(file_path), "the table is empty")

    from scipy import sparse as scipy_sparse

    matrix = scipy_sparse.vstack(chunks, format="csr")
    obs = _load_annotation(sample_metadata, "sample_metadata")
    if sample_annotations:
        lifted = pd.concat(sample_annotations, axis=0)
        lifted.index = lifted.index.astype(str)
        obs = _merge_annotation(obs, lifted)
    var = _load_annotation(feature_metadata, "feature_metadata")
    tdata = SparseThetaData(
        matrix,
        obs=obs,
        var=var,
        obs_names=sample_labels,
        var_names=feature_names,
        assay_type=assay_type,
        name=name or file_path.stem,
    )
    stamp_assay(
        tdata,
        entity_type=entity_type,
        measurement_type=measurement_type,
        unit=unit,
        sources=[file_path],
    )
    tdata.uns["reader_contract"]["fill_missing"] = fill_missing
    tdata.uns["reader_contract"]["missing_values"] = missing_values
    tdata.uns["reader_contract"]["missing_filled"] = (
        missing_values if fill_missing is not None else 0
    )
    tdata.record(
        "io.read_abundance_table_chunked",
        path=str(file_path),
        chunksize=chunksize,
        orientation="samples_are_rows",
        assay_type=assay_type,
        storage="csr",
        inputs=[str(file_path)],
        missing_values=missing_values,
        missing_filled=missing_values if fill_missing is not None else 0,
        notes=f"{tdata.n_obs} sample(s) x {tdata.n_vars} feature(s)",
    )
    return tdata


def _merge_annotation(supplied: pd.DataFrame | None, extra: pd.DataFrame) -> pd.DataFrame:
    """Combine an explicitly supplied metadata table with columns lifted from the matrix.

    The supplied table wins on any column name they share, since the user named
    it deliberately and the lifted column is incidental.
    """
    if supplied is None:
        return extra
    duplicated = [c for c in extra.columns if c in supplied.columns]
    return pd.concat([supplied, extra.drop(columns=duplicated)], axis=1)


def _load_annotation(
    source: str | os.PathLike[str] | pd.DataFrame | None, label: str
) -> pd.DataFrame | None:
    """Coerce a metadata argument into a DataFrame, reading it if it is a path."""
    if source is None:
        return None
    if isinstance(source, pd.DataFrame):
        frame = source.copy()
    else:
        path = Path(source).expanduser()
        if not path.exists():
            raise FileNotFoundError(f"{label} not found: {path}")
        frame = pd.read_csv(path, sep=_infer_separator(path, None), index_col=0)
    frame.index = frame.index.astype(str)
    return frame


def read_sample_metadata(
    path: str | os.PathLike[str], *, sep: str | None = None, index_col: int | str = 0, **kwargs: Any
) -> pd.DataFrame:
    """Read a sample metadata table, indexed by sample name.

    Parameters
    ----------
    path
        Delimited text file whose first column holds sample names.
    sep, index_col, **kwargs
        Passed to :func:`pandas.read_csv`, with ``sep`` inferred from the
        extension when omitted.

    Raises
    ------
    ValidationError
        If sample names repeat.
    """
    file_path = Path(path).expanduser()
    if not file_path.exists():
        raise FileNotFoundError(f"Sample metadata not found: {file_path}")
    frame = pd.read_csv(
        file_path, sep=_infer_separator(file_path, sep), index_col=index_col, **kwargs
    )
    frame.index = frame.index.astype(str)
    if frame.index.has_duplicates:
        duplicates = frame.index[frame.index.duplicated()].unique().tolist()
        raise ValidationError(f"Duplicate sample names in {file_path}: {duplicates[:5]}")
    return frame


def read_feature_metadata(
    path: str | os.PathLike[str], *, sep: str | None = None, index_col: int | str = 0, **kwargs: Any
) -> pd.DataFrame:
    """Read a feature metadata table, indexed by feature name.

    Raises
    ------
    ValidationError
        If feature names repeat.
    """
    file_path = Path(path).expanduser()
    if not file_path.exists():
        raise FileNotFoundError(f"Feature metadata not found: {file_path}")
    frame = pd.read_csv(
        file_path, sep=_infer_separator(file_path, sep), index_col=index_col, **kwargs
    )
    frame.index = frame.index.astype(str)
    if frame.index.has_duplicates:
        duplicates = frame.index[frame.index.duplicated()].unique().tolist()
        raise ValidationError(f"Duplicate feature names in {file_path}: {duplicates[:5]}")
    return frame


def tdata_to_frame(
    tdata: ThetaData,
    *,
    layer: str | None = None,
    orientation: Literal["samples_are_rows", "features_are_rows"] = "samples_are_rows",
    with_metadata: bool = False,
) -> pd.DataFrame:
    """Return a ThetaData's matrix as a plain DataFrame.

    Parameters
    ----------
    tdata
        Source tdata.
    layer
        Layer to export instead of ``X``.
    orientation
        Layout of the returned frame.
    with_metadata
        Prepend the sample metadata columns (samples-as-rows) or append the
        feature metadata columns (features-as-rows).
    """
    matrix = tdata.get_matrix(layer)
    if orientation == "features_are_rows":
        matrix = matrix.T
        if with_metadata and not tdata.var.empty:
            matrix = pd.concat([tdata.var, matrix], axis=1)
    elif with_metadata and not tdata.obs.empty:
        matrix = pd.concat([tdata.obs, matrix], axis=1)
    return matrix


def write_table(
    frame: pd.DataFrame,
    path: str | os.PathLike[str],
    *,
    sep: str | None = None,
    index: bool = True,
    float_format: str | None = "%.6g",
    **kwargs: Any,
) -> Path:
    """Write a DataFrame, creating parent directories as needed.

    Parameters
    ----------
    frame
        Table to write.
    path
        Destination. The separator is inferred from the extension.
    sep, index, float_format, **kwargs
        Passed to :meth:`pandas.DataFrame.to_csv`.

    Returns
    -------
    Path
        The resolved destination path.
    """
    destination = Path(path).expanduser()
    destination.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(
        destination,
        sep=_infer_separator(destination, sep),
        index=index,
        float_format=float_format,
        **kwargs,
    )
    _logger.debug("wrote %s (%d x %d)", destination, frame.shape[0], frame.shape[1])
    return destination
