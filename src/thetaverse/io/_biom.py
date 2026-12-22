"""BIOM table interchange (optional ``biom-format`` or JSON BIOM 1.0).

BIOM is a widely used interchange format for feature tables. When the ``biom``
extra is installed we use the official library; otherwise we read and write a
minimal BIOM 1.0 JSON document so round-trips work without the heavy dependency.
"""

from __future__ import annotations

import json
import os
from datetime import UTC
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from ..core.exceptions import MissingDependencyError, ParserError
from ..core.lazy import is_available, require
from ..core.logging import get_logger
from ..core.ontology import normalize_assay_type
from ..core.thetadata import SparseThetaData, ThetaData

__all__ = ["read_biom", "write_biom"]

_logger = get_logger("io")


def read_biom(
    path: str | os.PathLike[str],
    *,
    assay_type: str = "taxonomy",
    name: str | None = None,
    sparse: bool = False,
) -> ThetaData:
    """Read a BIOM table (``.biom`` HDF5/JSON) into a :class:`ThetaData`.

    Orientation is samples × features. Observation metadata becomes ``var``;
    sample metadata becomes ``obs``.

    Parameters
    ----------
    sparse
        Return a native CSR-backed :class:`~thetaverse.core.SparseThetaData`.
        This preserves zero-heavy BIOM tables without materialising the full
        feature-by-sample matrix as a dense array. The default remains the
        historical dense :class:`~thetaverse.core.ThetaData` result.
    """
    file_path = Path(path).expanduser()
    if not file_path.exists():
        raise FileNotFoundError(f"BIOM file not found: {file_path}")

    if is_available("biom"):
        return _read_biom_lib(file_path, assay_type=assay_type, name=name, sparse=sparse)

    # Fallback: JSON BIOM 1.0
    try:
        payload = json.loads(file_path.read_text(encoding="utf-8"))
    except Exception as exc:
        raise ParserError(
            str(file_path),
            "could not parse as BIOM JSON; install biom-format for HDF5 BIOM "
            f"(thetaverse[biom]): {exc}",
        ) from exc
    return _read_biom_json(
        payload,
        assay_type=assay_type,
        name=name or file_path.stem,
        source=file_path,
        sparse=sparse,
    )


def write_biom(
    tdata: ThetaData,
    path: str | os.PathLike[str],
    *,
    layer: str | None = None,
    format: str = "json",
) -> Path:
    """Write a ThetaData as BIOM JSON (default) or via ``biom-format`` if available.

    Parameters
    ----------
    format
        ``"json"`` always works. ``"hdf5"`` requires the ``biom`` extra.
    """
    destination = Path(path).expanduser()
    destination.parent.mkdir(parents=True, exist_ok=True)
    # HDF5 BIOM can preserve CSR directly. Keep sparse objects on that path;
    # JSON BIOM below still uses the explicit dense serialisation boundary because
    # its payload is a JSON document.
    matrix: Any = (
        tdata.to_scipy(layer=layer)
        if isinstance(tdata, SparseThetaData) and format == "hdf5"
        else tdata.get_matrix(layer)
    )

    if format == "hdf5":
        if not is_available("biom"):
            raise MissingDependencyError(
                "biom",
                extra="biom",
                purpose="to write HDF5 BIOM tables",
            )
        return _write_biom_lib(tdata, matrix, destination)

    payload = _to_biom_json(tdata, matrix)
    destination.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    tdata.record("io.write_biom", path=str(destination), format="json", shape=list(matrix.shape))
    _logger.info("wrote BIOM JSON %s", destination)
    return destination


def _read_biom_lib(
    path: Path,
    *,
    assay_type: str,
    name: str | None,
    sparse: bool,
) -> ThetaData:
    biom = require("biom", purpose="to read BIOM tables")
    table = biom.load_table(str(path))
    return _table_to_tdata(
        table,
        assay_type=assay_type,
        name=name or path.stem,
        source=path,
        sparse=sparse,
    )


def _table_to_tdata(
    table: Any,
    *,
    assay_type: str,
    name: str,
    source: Path | str,
    sparse: bool = False,
) -> ThetaData:
    """Convert an official ``biom.Table`` to ThetaData.

    ``biom.Table.matrix_data`` is normally a SciPy sparse matrix. Keep it in
    CSR form when requested so imported feature tables do not cross an implicit
    dense boundary during import.
    """
    # biom: observations = features, samples = samples
    matrix_data = table.matrix_data  # features x samples
    sample_ids = list(table.ids(axis="sample"))
    obs_ids = list(table.ids(axis="observation"))
    if sparse:
        from scipy import sparse as scipy_sparse

        X = scipy_sparse.csr_matrix(matrix_data, dtype=float, copy=False).T.tocsr()
    else:
        data = matrix_data.toarray() if hasattr(matrix_data, "toarray") else np.asarray(matrix_data)
        X = pd.DataFrame(data.T, index=sample_ids, columns=obs_ids)
    sample_meta = table.metadata_to_dataframe("sample") if table.metadata(axis="sample") else None
    obs_meta = (
        table.metadata_to_dataframe("observation") if table.metadata(axis="observation") else None
    )
    # metadata_to_dataframe may not exist on all versions — defensive
    if sample_meta is None:
        try:
            md = [table.metadata(i, axis="sample") for i in sample_ids]
            if any(md):
                sample_meta = pd.DataFrame(md, index=sample_ids)
        except Exception:
            sample_meta = None
    if obs_meta is None:
        try:
            md = [table.metadata(i, axis="observation") for i in obs_ids]
            if any(md):
                obs_meta = pd.DataFrame(md, index=obs_ids)
        except Exception:
            obs_meta = None

    data_class = SparseThetaData if sparse else ThetaData
    tdata = data_class(
        X,
        obs_names=sample_ids,
        var_names=obs_ids,
        obs=sample_meta,
        var=obs_meta,
        assay_type=normalize_assay_type(assay_type),
        name=name,
    )
    tdata.record(
        "io.read_biom",
        path=str(source),
        backend="biom-format",
        storage="csr" if sparse else "dense",
        shape=list(tdata.shape),
    )
    return tdata


def _write_biom_lib(
    tdata: ThetaData,
    matrix: Any,
    path: Path,
    *,
    record: bool = True,
) -> Path:
    biom = require("biom", purpose="to write BIOM tables")
    Table = biom.Table
    # Table expects data as observations x samples
    from scipy import sparse as scipy_sparse

    if scipy_sparse.issparse(matrix):
        sample_by_feature = scipy_sparse.csr_matrix(matrix, dtype=float, copy=False)
        data = sample_by_feature.T.tocsr()
        sample_ids = list(tdata.obs_names)
        observation_ids = list(tdata.var_names)
        shape = sample_by_feature.shape
    else:
        frame = matrix if isinstance(matrix, pd.DataFrame) else pd.DataFrame(matrix)
        data = frame.to_numpy(dtype=float).T
        sample_ids = list(frame.index)
        observation_ids = list(frame.columns)
        shape = frame.shape

    def _metadata(frame: pd.DataFrame, labels: pd.Index) -> list[dict[str, Any]] | None:
        if frame.empty or not len(frame.columns):
            return None
        rows: list[dict[str, Any]] = []
        for label in labels:
            if label not in frame.index:
                rows.append({})
                continue
            row: dict[str, Any] = {}
            for key, value in frame.loc[label].items():
                row[str(key)] = _jsonable(value)
            rows.append(row)
        return rows

    table = Table(
        data,
        observation_ids=observation_ids,
        sample_ids=sample_ids,
        observation_metadata=_metadata(tdata.var, pd.Index(observation_ids)),
        sample_metadata=_metadata(tdata.obs, pd.Index(sample_ids)),
    )
    with biom.util.biom_open(str(path), "w") as handle:
        table.to_hdf5(handle, generated_by="thetaverse")
    if record:
        tdata.record("io.write_biom", path=str(path), format="hdf5", shape=list(shape))
    return path


def _read_biom_json(
    payload: dict[str, Any],
    *,
    assay_type: str,
    name: str,
    source: Path,
    sparse: bool = False,
) -> ThetaData:
    if payload.get("format") and "Biological Observation Matrix" not in str(payload.get("format")):
        # still try if shape looks right
        pass
    rows = payload.get("rows") or []
    cols = payload.get("columns") or []
    data = payload.get("data")
    shape = payload.get("shape")
    feature_ids = [str(r.get("id", r) if isinstance(r, dict) else r) for r in rows]
    sample_ids = [str(c.get("id", c) if isinstance(c, dict) else c) for c in cols]

    n_feat = len(feature_ids)
    n_samp = len(sample_ids)
    if shape:
        n_feat, n_samp = int(shape[0]), int(shape[1])

    matrix: Any
    if isinstance(data, list) and not data:
        # An empty sparse triplet list is valid for an all-zero table.
        if sparse:
            from scipy import sparse as scipy_sparse

            matrix = scipy_sparse.csr_matrix((n_feat, n_samp), dtype=float)
        else:
            matrix = np.zeros((n_feat, n_samp), dtype=float)
    elif isinstance(data, list) and isinstance(data[0], list):
        # sparse list of [row, col, value] or dense
        if len(data[0]) == 3 and not isinstance(data[0][0], list):
            if sparse:
                from scipy import sparse as scipy_sparse

                rows_idx: list[int] = []
                cols_idx: list[int] = []
                values: list[float] = []
                for r, c, v in data:
                    rows_idx.append(int(r))
                    cols_idx.append(int(c))
                    values.append(float(v))
                matrix = scipy_sparse.coo_matrix(
                    (values, (rows_idx, cols_idx)), shape=(n_feat, n_samp), dtype=float
                ).tocsr()
            else:
                matrix = np.zeros((n_feat, n_samp), dtype=float)
                for r, c, v in data:
                    matrix[int(r), int(c)] = float(v)
        else:
            dense = np.asarray(data, dtype=float)
            if sparse:
                from scipy import sparse as scipy_sparse

                matrix = scipy_sparse.csr_matrix(dense)
            else:
                matrix = dense
    elif data is None:
        raise ParserError(str(source), "BIOM JSON has no data matrix")
    else:
        dense = np.asarray(data, dtype=float)
        if sparse:
            from scipy import sparse as scipy_sparse

            matrix = scipy_sparse.csr_matrix(dense)
        else:
            matrix = dense

    if getattr(matrix, "ndim", None) != 2 or tuple(matrix.shape) != (n_feat, n_samp):
        raise ParserError(
            str(source),
            "BIOM JSON data shape does not match its declared shape: "
            f"got {getattr(matrix, 'shape', None)!r}, expected {(n_feat, n_samp)!r}",
        )

    labels_samples = sample_ids[: matrix.shape[1]]
    labels_features = feature_ids[: matrix.shape[0]]
    if sparse:
        X = matrix.T.tocsr()
    else:
        X = pd.DataFrame(matrix.T, index=labels_samples, columns=labels_features)

    def _meta(entries: list, ids: list[str]) -> pd.DataFrame | None:
        metas = []
        for entry in entries:
            if isinstance(entry, dict) and entry.get("metadata"):
                metas.append(entry["metadata"])
            else:
                metas.append({})
        if not any(metas):
            return None
        return pd.DataFrame(metas, index=ids)

    obs = _meta(cols, sample_ids)
    var = _meta(rows, feature_ids)
    data_class = SparseThetaData if sparse else ThetaData
    tdata = data_class(
        X,
        obs_names=labels_samples,
        var_names=labels_features,
        obs=obs,
        var=var,
        assay_type=normalize_assay_type(assay_type),
        name=name,
    )
    tdata.record(
        "io.read_biom",
        path=str(source),
        backend="json",
        storage="csr" if sparse else "dense",
        shape=list(tdata.shape),
    )
    return tdata


def _to_biom_json(tdata: ThetaData, matrix: pd.DataFrame) -> dict[str, Any]:
    # BIOM: rows = observations (features), columns = samples
    from datetime import datetime

    data = matrix.to_numpy(dtype=float).T
    rows = []
    for feat in matrix.columns:
        meta = None
        if feat in tdata.var.index and len(tdata.var.columns):
            meta = {k: _jsonable(v) for k, v in tdata.var.loc[feat].items()}
        rows.append({"id": str(feat), "metadata": meta})
    columns = []
    for sample in matrix.index:
        meta = None
        if sample in tdata.obs.index and len(tdata.obs.columns):
            meta = {k: _jsonable(v) for k, v in tdata.obs.loc[sample].items()}
        columns.append({"id": str(sample), "metadata": meta})
    # sparse triplet list
    triplets = []
    for i in range(data.shape[0]):
        for j in range(data.shape[1]):
            val = float(data[i, j])
            if val != 0.0:
                triplets.append([i, j, val])
    # ``date`` is required by biom-format's Table.from_json (KeyError without it).
    return {
        "id": tdata.name,
        "format": "Biological Observation Matrix 1.0.0",
        "format_url": "http://biom-format.org",
        "type": "OTU table",
        "generated_by": "thetaverse",
        "date": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%S"),
        "matrix_type": "sparse",
        "matrix_element_type": "float",
        "shape": [data.shape[0], data.shape[1]],
        "rows": rows,
        "columns": columns,
        "data": triplets,
    }


def _jsonable(value: Any) -> Any:
    if value is None or isinstance(value, (bool, int, float, str)):
        return value
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        return float(value)
    if pd.isna(value):
        return None
    return str(value)
