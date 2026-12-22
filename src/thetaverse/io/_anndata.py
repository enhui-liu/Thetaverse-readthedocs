"""Bridge :class:`~thetaverse.core.ThetaData` / :class:`~thetaverse.core.MuThetaData`
to AnnData / MuData.

AnnData and MuData are optional (``thetaverse[scverse]``). Conversion keeps the
matrix as samples-by-features; labels live on ``obs_names`` / ``var_names``.
ThetaVerse-specific fields (``assay_type``, ``name``, provenance, artifacts)
are stored under ``uns["thetaverse"]``.
``open_h5ad`` is the explicit backed escape hatch and returns native AnnData;
the regular ``read_h5ad`` path remains an in-memory ThetaData conversion.
"""

from __future__ import annotations

import copy
import json
import os
import shutil
import threading
import uuid
from contextlib import contextmanager
from importlib.metadata import version as _package_version
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from ..core.exceptions import ValidationError
from ..core.lazy import require
from ..core.logging import get_logger
from ..core.muthetadata import Artifact, MuThetaData
from ..core.provenance import ProvenanceLog
from ..core.thetadata import SparseThetaData, ThetaData

__all__ = [
    "to_anndata",
    "from_anndata",
    "to_mudata",
    "from_mudata",
    "sync_anndata",
    "write_h5ad",
    "read_h5ad",
    "open_h5ad",
    "write_h5mu",
    "read_h5mu",
    "open_h5mu",
    "write_zarr",
    "read_zarr",
    "open_zarr",
    "write_zarr_mu",
    "read_zarr_mu",
    "THETAVERSE_UNS_KEY",
]

_logger = get_logger("io")

THETAVERSE_UNS_KEY = "thetaverse"
_FRAME_ATTRS_KEY = "__thetaverse_frame_attrs__"
_NULLABLE_STRING_LOCK = threading.RLock()


def _to_numpy(matrix: pd.DataFrame | np.ndarray | Any) -> np.ndarray:
    """Return a dense real-valued ndarray without silent dtype coercion."""
    if isinstance(matrix, pd.DataFrame):
        for dtype in matrix.dtypes:
            if (
                not pd.api.types.is_numeric_dtype(dtype)
                or pd.api.types.is_bool_dtype(dtype)
                or pd.api.types.is_complex_dtype(dtype)
            ):
                raise ValidationError("AnnData matrices must have a real numeric dtype")
        return matrix.to_numpy(dtype=float, copy=True)
    if hasattr(matrix, "toarray"):
        if matrix.dtype.kind not in {"i", "u", "f"}:
            raise ValidationError("AnnData matrices must have a real numeric dtype")
        return np.asarray(matrix.toarray(), dtype=float)
    array = np.asarray(matrix)
    if array.dtype.kind not in {"i", "u", "f"}:
        raise ValidationError("AnnData matrices must have a real numeric dtype")
    return array.astype(float, copy=True)


def _matrix_to_frame(
    values: Any,
    *,
    obs_names: pd.Index,
    var_names: pd.Index | None = None,
    columns: pd.Index | None = None,
) -> pd.DataFrame:
    """Build a labelled DataFrame from an AnnData matrix slot."""
    array = _to_numpy(values)
    if var_names is not None:
        if array.shape != (len(obs_names), len(var_names)):
            raise ValidationError(
                f"Matrix shape {array.shape} does not match ({len(obs_names)}, {len(var_names)})"
            )
        return pd.DataFrame(array, index=obs_names, columns=var_names)
    if columns is not None:
        if array.shape[0] != len(obs_names):
            raise ValidationError(
                f"Matrix has {array.shape[0]} rows but {len(obs_names)} observations"
            )
        if array.ndim == 1:
            array = array.reshape(-1, 1)
        if array.shape[1] != len(columns):
            columns = pd.Index([f"dim{i}" for i in range(array.shape[1])])
        return pd.DataFrame(array, index=obs_names, columns=columns)
    if array.ndim == 1:
        array = array.reshape(-1, 1)
    return pd.DataFrame(
        array,
        index=obs_names,
        columns=[f"dim{i}" for i in range(array.shape[1])],
    )


def _encode_provenance(log: ProvenanceLog) -> str:
    """JSON-encode provenance so AnnData/HDF5 can store it in ``uns``."""
    return json.dumps(log.to_list())


def _decode_provenance(value: Any) -> ProvenanceLog:
    """Rebuild a provenance log from a JSON string or a list of records."""
    if value is None:
        return ProvenanceLog()
    if isinstance(value, str):
        data = json.loads(value)
    elif isinstance(value, list):
        data = value
    else:
        raise ValidationError(
            f"uns['thetaverse']['provenance'] must be a JSON string or list, "
            f"got {type(value).__name__}"
        )
    return ProvenanceLog.from_list(list(data))


def _thetaverse_payload(tdata: ThetaData) -> dict[str, Any]:
    return {
        "assay_type": tdata.assay_type,
        "name": tdata.name,
        # List-of-dicts is not HDF5-safe inside AnnData uns; store as JSON text.
        "provenance": _encode_provenance(tdata.provenance),
    }


def _dtype_payload(dtype: Any) -> dict[str, Any]:
    if isinstance(dtype, pd.CategoricalDtype):
        return {
            "dtype": "category",
            "categories": _sanitize_uns_value(list(dtype.categories)),
            "ordered": bool(dtype.ordered),
        }
    return {"dtype": str(dtype)}


def _restore_dtype(payload: Any, fallback: Any = None) -> Any:
    if not isinstance(payload, dict):
        return fallback
    if payload.get("dtype") == "category":
        return pd.CategoricalDtype(
            categories=_restore_uns_value(payload.get("categories", [])),
            ordered=bool(payload.get("ordered", False)),
        )
    try:
        return pd.api.types.pandas_dtype(payload.get("dtype"))
    except (TypeError, ValueError):
        return fallback


def _is_missing_scalar(value: Any) -> bool:
    try:
        missing = pd.isna(value)
    except (TypeError, ValueError):
        return False
    return isinstance(missing, (bool, np.bool_)) and bool(missing)


def _encode_index(index: pd.Index) -> dict[str, Any]:
    """Encode index values as JSON so Zarr cannot coerce heterogeneous data."""
    if isinstance(index, pd.MultiIndex):
        return {
            "kind": "multi",
            "values_json": json.dumps(
                [[_sanitize_uns_value(item) for item in row] for row in index.tolist()]
            ),
            "levels_json": json.dumps([_encode_index(level) for level in index.levels]),
            "codes_json": json.dumps([level.tolist() for level in index.codes]),
            "names": list(index.names),
            "dtype": str(index.dtype),
        }
    if isinstance(index, pd.RangeIndex):
        return {
            "kind": "range",
            "start": index.start,
            "stop": index.stop,
            "step": index.step,
            "name": index.name,
            "dtype": str(index.dtype),
        }
    if isinstance(index, pd.CategoricalIndex):
        return {
            "kind": "categorical",
            "values_json": json.dumps([_sanitize_uns_value(item) for item in index.tolist()]),
            "categories_index": _encode_index(index.categories),
            "ordered": bool(index.ordered),
            "name": index.name,
            "dtype": str(index.dtype),
        }
    return {
        "kind": "index",
        "values_json": json.dumps([_sanitize_uns_value(item) for item in index.tolist()]),
        "name": index.name,
        "dtype": str(index.dtype),
    }


def _restore_index(payload: Any) -> pd.Index:
    if not isinstance(payload, dict):
        raise ValidationError("invalid encoded index payload")
    kind = payload.get("kind")
    if kind == "range":
        return pd.RangeIndex(
            start=payload.get("start", 0),
            stop=payload.get("stop", 0),
            step=payload.get("step", 1),
            name=payload.get("name"),
        )
    values = [_restore_uns_value(item) for item in json.loads(payload.get("values_json", "[]"))]
    if kind == "multi":
        if "levels_json" in payload:
            levels = [_restore_index(level) for level in json.loads(payload["levels_json"])]
            codes = json.loads(payload.get("codes_json", "[]"))
            return pd.MultiIndex(levels=levels, codes=codes, names=payload.get("names"))
        return pd.MultiIndex.from_tuples([tuple(row) for row in values], names=payload.get("names"))
    dtype = _restore_dtype({"dtype": payload.get("dtype")})
    if kind == "categorical":
        categories = (
            _restore_index(payload["categories_index"])
            if "categories_index" in payload
            else _restore_uns_value(payload.get("categories", []))
        )
        return pd.CategoricalIndex(
            values,
            categories=categories,
            ordered=bool(payload.get("ordered", False)),
            name=payload.get("name"),
        )
    return pd.Index(values, dtype=dtype, name=payload.get("name"))


def _sanitize_sequence(items: list[Any]) -> dict[str, str]:
    """Encode every list explicitly so file backends cannot turn it into an array."""
    return {
        "__thetaverse_kind__": "sequence",
        "json": json.dumps([_sanitize_uns_value(item) for item in items]),
    }


def _sanitize_uns_value(value: Any) -> Any:
    """Encode uns values for HDF5 without silently changing scalar types."""
    if isinstance(value, pd.DataFrame):
        frame = value.copy(deep=True)
        if any(not isinstance(column, str) for column in frame.columns) or len(
            set(map(str, frame.columns))
        ) != len(frame.columns):
            raise ValidationError("uns DataFrame columns must be unique strings")
        frame_data: dict[str, Any] = {}
        dtypes: dict[str, Any] = {}
        for position, col in enumerate(frame.columns):
            series = frame.iloc[:, position]
            dtype = series.dtype
            dtypes[str(col)] = _dtype_payload(dtype)
            if isinstance(dtype, pd.CategoricalDtype):
                frame_data[str(col)] = _sanitize_sequence(series.tolist())
            elif pd.api.types.is_bool_dtype(dtype):
                frame_data[str(col)] = _sanitize_sequence(
                    [item if _is_missing_scalar(item) else bool(item) for item in series.tolist()]
                )
            elif pd.api.types.is_integer_dtype(dtype):
                frame_data[str(col)] = _sanitize_sequence(
                    [item if _is_missing_scalar(item) else int(item) for item in series.tolist()]
                )
            elif pd.api.types.is_float_dtype(dtype):
                frame_data[str(col)] = _sanitize_sequence(
                    [item if _is_missing_scalar(item) else float(item) for item in series.tolist()]
                )
            else:
                frame_data[str(col)] = _sanitize_sequence(series.tolist())
        index_payload = _encode_index(frame.index)
        columns_payload = _encode_index(frame.columns)
        return {
            "__thetaverse_kind__": "dataframe",
            "index_payload": index_payload,
            "columns_payload": columns_payload,
            "index": index_payload.get("values_json", "[]"),
            "index_kind": index_payload["kind"],
            "index_dtype": index_payload["dtype"],
            "columns": columns_payload.get("values_json", "[]"),
            "columns_dtype": columns_payload["dtype"],
            "data": frame_data,
            "dtypes": dtypes,
            "index_name": frame.index.name,
            "columns_name": frame.columns.name,
            "attrs": _sanitize_uns_value(frame.attrs),
            "columnar": True,
        }
    if isinstance(value, pd.Series):
        series = value.copy(deep=True)
        index_payload = _encode_index(series.index)
        return {
            "__thetaverse_kind__": "series",
            "index_payload": index_payload,
            "index": index_payload.get("values_json", "[]"),
            "index_dtype": index_payload["dtype"],
            "data": _sanitize_sequence(series.tolist()),
            "dtype": _dtype_payload(series.dtype),
            "name": _sanitize_uns_value(series.name),
            "index_name": series.index.name,
            "attrs": _sanitize_uns_value(series.attrs),
        }
    if isinstance(value, dict):
        if any(not isinstance(key, str) for key in value):
            raise ValidationError("uns mapping keys must be strings for lossless HDF5 storage")
        if "__thetaverse_kind__" in value:
            return {
                "__thetaverse_kind__": "mapping",
                "json": json.dumps(
                    [[key, _sanitize_uns_value(item)] for key, item in value.items()]
                ),
            }
        return {key: _sanitize_uns_value(item) for key, item in value.items()}
    if isinstance(value, tuple):
        return {
            "__thetaverse_kind__": "tuple",
            "json": json.dumps([_sanitize_uns_value(item) for item in value]),
        }
    if isinstance(value, (list, np.ndarray)):
        if isinstance(value, np.ndarray):
            if value.dtype.kind not in {"i", "u", "f", "b", "U", "S", "O"}:
                raise ValidationError(f"uns ndarray dtype {value.dtype} is not HDF5-safe")
            return {
                "__thetaverse_kind__": "ndarray",
                "dtype": str(value.dtype),
                "shape": list(value.shape),
                "data": _sanitize_uns_value(value.tolist()),
            }
        return _sanitize_sequence(value)
    if value is pd.NA:
        return {"__thetaverse_kind__": "pandas_na"}
    if value is pd.NaT:
        return {"__thetaverse_kind__": "nat"}
    if isinstance(value, np.bool_):
        return bool(value)
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.floating):
        return float(value)
    if isinstance(value, (str, int, float, bool)) or value is None:
        return value
    raise ValidationError(f"uns value of type {type(value).__name__} is not HDF5-safe")


def _restore_uns_value(value: Any) -> Any:
    """Inverse of :func:`_sanitize_uns_value`, including legacy payloads."""
    if isinstance(value, dict):
        kind = value.get("__thetaverse_kind__")
        if kind == "mapping":
            items = json.loads(value["json"]) if "json" in value else value.get("items", [])
            return {key: _restore_uns_value(item) for key, item in items}
        if kind == "tuple":
            items = json.loads(value["json"]) if "json" in value else value.get("items", [])
            return tuple(_restore_uns_value(item) for item in items)
        if kind == "pandas_na":
            return pd.NA
        if kind == "nat":
            return pd.NaT
        if kind == "ndarray":
            return np.asarray(
                _restore_uns_value(value.get("data")), dtype=value.get("dtype")
            ).reshape(tuple(value.get("shape", [])))
        if kind == "sequence":
            return [_restore_uns_value(item) for item in json.loads(value["json"])]
        if kind == "dataframe":
            if "index_payload" in value:
                index = _restore_index(value["index_payload"])
            elif value.get("index_kind") == "multi":
                index = pd.MultiIndex.from_tuples(
                    [tuple(row) for row in value.get("index", [])], names=value.get("index_name")
                )
            else:
                index = pd.Index(value["index"], name=value.get("index_name"))
            dtypes = value.get("dtypes") or {}
            frame_data = {}
            for key, item in value["data"].items():
                values = _restore_uns_value(item)
                dtype = _restore_dtype(dtypes.get(key))
                frame_data[key] = (
                    pd.Series(values, index=index, dtype=dtype) if dtype is not None else values
                )
            frame = pd.DataFrame(frame_data, index=index)
            if "columns_payload" in value:
                declared_columns = _restore_index(value["columns_payload"])
                frame = frame.reindex(columns=declared_columns)
                frame.columns = declared_columns
            else:
                cols = value.get("columns")
                if cols is not None:
                    declared = list(np.atleast_1d(cols))
                    if declared:
                        frame = frame.reindex(columns=declared)
            if value.get("columns_name") is not None:
                frame.columns.name = value["columns_name"]
            frame.attrs = _restore_uns_value(value.get("attrs", {}))
            return frame
        if kind == "series":
            index = (
                _restore_index(value["index_payload"])
                if "index_payload" in value
                else pd.Index(value.get("index", []), name=value.get("index_name"))
            )
            dtype = _restore_dtype(value.get("dtype"))
            series = pd.Series(
                _restore_uns_value(value.get("data", [])),
                index=index,
                name=_restore_uns_value(value.get("name")),
                dtype=dtype,
            )
            series.attrs = _restore_uns_value(value.get("attrs", {}))
            return series
        return {key: _restore_uns_value(item) for key, item in value.items()}
    if isinstance(value, list):
        return [_restore_uns_value(item) for item in value]
    return value


def _h5_safe_object_strings(series: pd.Series) -> pd.Series:
    """Return nullable strings without collapsing missing values into empty labels."""
    if any(not isinstance(item, str) for item in series.dropna().tolist()):
        raise ValidationError("non-numeric metadata columns must contain strings or missing values")
    return series.astype("string")


def _h5_safe_frame(frame: pd.DataFrame) -> pd.DataFrame:
    """Return a copy whose columns are safe for AnnData / h5ad writers.

    Recent pandas often uses ``StringDtype``; anndata 0.11+ refuses those by
    default (``allow_write_nullable_strings``). Convert non-numeric columns to
    plain Python strings so write_h5ad / write_h5mu work without callers
    flipping a global setting.
    """
    out = frame.copy()
    for col in out.columns:
        dtype = out[col].dtype
        if isinstance(dtype, pd.CategoricalDtype):
            continue
        if pd.api.types.is_bool_dtype(dtype) or pd.api.types.is_numeric_dtype(dtype):
            continue
        # StringDtype, object, or other non-numeric extension → pure str objects.
        out[col] = _h5_safe_object_strings(out[col])
    out.index = pd.Index(out.index.astype(str), name=out.index.name)
    return out


def _export_matrix(values: Any, *, sparse_output: bool) -> Any:
    """Materialise one matrix for AnnData, optionally as CSR.

    ``ThetaData`` keeps canonical matrices as labelled pandas frames, while
    ``SparseThetaData`` can hand its CSR view over directly. The sparse option
    otherwise applies at the interchange boundary so exported AnnData/MuData can
    use the CSR representation expected by large workflows.
    """
    if sparse_output and hasattr(values, "to_scipy"):
        return values.to_scipy(copy=True)
    dense = _to_numpy(values).copy()
    if not sparse_output:
        return dense
    sparse = require("scipy.sparse", purpose="to export sparse AnnData matrices")
    return sparse.csr_matrix(dense)


def _deep_copy_frame(frame: pd.DataFrame) -> pd.DataFrame:
    out = frame.copy(deep=True)
    for column in out.columns:
        if out[column].dtype == object:
            values = [copy.deepcopy(item) for item in out[column].tolist()]
            out[column] = pd.Series(values, index=out.index, dtype=out[column].dtype, name=column)
    return out


def to_anndata(tdata: ThetaData, *, sparse: bool = False, preserve_metadata: bool = True) -> Any:
    """Convert a :class:`~thetaverse.core.ThetaData` to an ``AnnData``.

    Parameters
    ----------
    tdata
        Source tdata.
    sparse
        Store ``X``, ``layers`` and ``obsp`` as CSR matrices. For
        ``SparseThetaData`` this copies the native CSR slots; ordinary
        ``ThetaData`` frames are converted at the boundary. ``obsm`` and
        ``varm`` remain dense because embeddings are generally small and dense
        in large workflows.
    preserve_metadata
        Keep in-memory ``obs``, ``var`` and ``uns`` values unchanged. This is the
        default. File writers pass ``False`` to apply the strict HDF5-safe codec.

    Returns
    -------
    anndata.AnnData
        Samples as observations, features as variables. ThetaVerse metadata
        lives in ``uns["thetaverse"]``.
    """
    ad = require("anndata", purpose="to convert ThetaData to AnnData")

    raw_uns = dict(tdata.uns)
    if preserve_metadata:
        uns = copy.deepcopy(raw_uns)
        obs = _deep_copy_frame(tdata.obs)
        var = _deep_copy_frame(tdata.var)
        nested = dict(uns.pop(THETAVERSE_UNS_KEY, {}) or {})
    else:
        if any(not isinstance(key, str) for key in raw_uns):
            raise ValidationError("uns keys must be strings for lossless HDF5/Zarr storage")
        nested_raw = raw_uns.pop(THETAVERSE_UNS_KEY, {}) or {}
        if not isinstance(nested_raw, dict) or any(not isinstance(key, str) for key in nested_raw):
            raise ValidationError("uns['thetaverse'] must be a string-keyed mapping")
        uns = {key: _sanitize_uns_value(value) for key, value in raw_uns.items()}
        nested = {key: _sanitize_uns_value(value) for key, value in nested_raw.items()}
        obs = _h5_safe_frame(tdata.obs)
        var = _h5_safe_frame(tdata.var)
    # Keep user uns intact; nest our fields so they round-trip cleanly.
    nested.update(_thetaverse_payload(tdata))
    if not preserve_metadata:
        if _FRAME_ATTRS_KEY in nested:
            raise ValidationError(f"uns['thetaverse'] contains reserved key {_FRAME_ATTRS_KEY}")
        nested[_FRAME_ATTRS_KEY] = json.dumps(
            {
                "obs": _sanitize_uns_value(tdata.obs.attrs),
                "var": _sanitize_uns_value(tdata.var.attrs),
            }
        )
    uns[THETAVERSE_UNS_KEY] = nested

    if not isinstance(sparse, bool):
        raise ValidationError(f"sparse must be a bool, got {type(sparse).__name__}")

    adata = ad.AnnData(
        X=_export_matrix(tdata.X, sparse_output=sparse),
        obs=obs,
        var=var,
        uns=uns,
    )
    adata.obs_names = pd.Index(tdata.obs_names.astype(str), name=tdata.obs_names.name or "sample")
    adata.var_names = pd.Index(tdata.var_names.astype(str), name=tdata.var_names.name or "feature")

    for key, frame in tdata.layers.items():
        adata.layers[key] = _export_matrix(frame, sparse_output=sparse)
    for key, frame in tdata.obsm.items():
        values = frame.copy() if isinstance(frame, pd.DataFrame) else _to_numpy(frame)
        if isinstance(values, pd.DataFrame):
            values.index = adata.obs_names
        adata.obsm[key] = values
    for key, frame in tdata.varm.items():
        values = frame.copy() if isinstance(frame, pd.DataFrame) else _to_numpy(frame)
        if isinstance(values, pd.DataFrame):
            values.index = adata.var_names
        adata.varm[key] = values
    for key, frame in tdata.obsp.items():
        adata.obsp[key] = _export_matrix(frame, sparse_output=sparse)
    return adata


def from_anndata(adata: Any, *, sparse: bool = False) -> ThetaData:
    """Convert an ``AnnData`` to a :class:`~thetaverse.core.ThetaData`.

    Parameters
    ----------
    adata
        Source AnnData. Must already be samples-by-features.
    sparse
        Preserve ``X`` and sparse matrix slots as a
        :class:`~thetaverse.core.SparseThetaData`. Dense input is converted to
        CSR. For a backed AnnData object, use :func:`open_h5ad` directly when
        zero-copy on-disk access is required.

    Returns
    -------
    ThetaData
    """
    if not hasattr(adata, "obs") or not hasattr(adata, "var") or not hasattr(adata, "X"):
        raise ValidationError(f"Expected an AnnData-like object, got {type(adata).__name__}")

    if not isinstance(sparse, bool):
        raise ValidationError(f"sparse must be a bool, got {type(sparse).__name__}")

    obs_names = pd.Index(adata.obs_names.astype(str), name="sample")
    var_names = pd.Index(adata.var_names.astype(str), name="feature")

    meta = {}
    uns = dict(getattr(adata, "uns", {}) or {})
    if THETAVERSE_UNS_KEY in uns:
        if not isinstance(uns[THETAVERSE_UNS_KEY], dict):
            raise ValidationError(f"uns['{THETAVERSE_UNS_KEY}'] must be a mapping")
        meta = dict(uns[THETAVERSE_UNS_KEY])

    provenance = _decode_provenance(meta.get("provenance"))

    # Expose non-thetaverse uns plus any extra keys under thetaverse except
    # the ones we promote to attributes.
    public_uns = {k: _restore_uns_value(v) for k, v in uns.items() if k != THETAVERSE_UNS_KEY}
    extra_meta = {
        k: _restore_uns_value(v)
        for k, v in meta.items()
        if k not in {"assay_type", "name", "provenance", _FRAME_ATTRS_KEY}
    }
    if extra_meta:
        public_uns[THETAVERSE_UNS_KEY] = extra_meta

    if sparse:
        try:
            tdata: ThetaData = SparseThetaData(
                adata.X,
                obs=_deep_copy_frame(adata.obs),
                var=_deep_copy_frame(adata.var),
                uns=public_uns,
                assay_type=str(meta.get("assay_type") or "feature"),
                name=meta.get("name"),
                provenance=provenance,
                obs_names=obs_names,
                var_names=var_names,
            )
        except (TypeError, ValueError, ValidationError) as exc:
            raise ValidationError(
                "sparse=True requires a 2-D in-memory matrix that can be converted to CSR; "
                "use open_h5ad() for backed files"
            ) from exc
    else:
        X = _matrix_to_frame(adata.X, obs_names=obs_names, var_names=var_names)
        tdata = ThetaData(
            X,
            obs=_deep_copy_frame(adata.obs),
            var=_deep_copy_frame(adata.var),
            uns=public_uns,
            assay_type=str(meta.get("assay_type") or "feature"),
            name=meta.get("name"),
            provenance=provenance,
        )

    if _FRAME_ATTRS_KEY in meta:
        try:
            frame_attrs = json.loads(meta[_FRAME_ATTRS_KEY])
        except (TypeError, ValueError) as exc:
            raise ValidationError("invalid ThetaVerse frame attrs payload") from exc
        if not isinstance(frame_attrs, dict):
            raise ValidationError("invalid ThetaVerse frame attrs payload")
        tdata.obs.attrs = _restore_uns_value(frame_attrs.get("obs", {}))
        tdata.var.attrs = _restore_uns_value(frame_attrs.get("var", {}))

    layers = getattr(adata, "layers", None) or {}
    for key in layers:
        # AnnData 0.13 exposes X as the None layer; X was already imported.
        if key is None:
            continue
        if sparse:
            tdata.layers[str(key)] = layers[key].copy()
        else:
            tdata.layers[str(key)] = _matrix_to_frame(
                layers[key], obs_names=obs_names, var_names=var_names
            )

    obsm = getattr(adata, "obsm", None) or {}
    for key in obsm:
        values = obsm[key]
        array = _to_numpy(values)
        n_cols = array.shape[1] if array.ndim > 1 else 1
        columns = (
            values.columns.copy()
            if isinstance(values, pd.DataFrame)
            else pd.Index([f"PC{i + 1}" for i in range(n_cols)])
        )
        tdata.obsm[str(key)] = _matrix_to_frame(values, obs_names=obs_names, columns=columns)

    varm = getattr(adata, "varm", None) or {}
    for key in varm:
        values = varm[key]
        array = _to_numpy(values)
        n_cols = array.shape[1] if array.ndim > 1 else 1
        columns = (
            values.columns.copy()
            if isinstance(values, pd.DataFrame)
            else pd.Index([f"PC{i + 1}" for i in range(n_cols)])
        )
        tdata.varm[str(key)] = _matrix_to_frame(values, obs_names=var_names, columns=columns)

    obsp = getattr(adata, "obsp", None) or {}
    for key in obsp:
        if sparse:
            tdata.obsp[str(key)] = obsp[key].copy()
        else:
            tdata.obsp[str(key)] = _matrix_to_frame(
                obsp[key], obs_names=obs_names, var_names=obs_names
            )

    return tdata


def sync_anndata(adata: Any, tdata: ThetaData) -> Any:
    """Write ``tdata`` fields back onto an existing ``AnnData`` in place.

    Used by the dual-accept decorator so in-place ``pp`` / ``tl`` mutations on
    a coerced :class:`ThetaData` land on the caller's AnnData. Shape-changing
    operations (e.g. feature filters) re-initialise the AnnData slots.
    """
    # Preserve a native sparse result when syncing back to a sparse AnnData
    # input. This keeps the dual-accept API from undoing CSR work at the final
    # boundary after an in-place ``pp``/``tl`` operation.
    fresh = to_anndata(tdata, sparse=isinstance(tdata, SparseThetaData))
    if tuple(adata.shape) != tuple(fresh.shape):
        type(adata).__init__(
            adata,
            X=fresh.X,
            obs=fresh.obs.copy(),
            var=fresh.var.copy(),
            uns=dict(fresh.uns),
            layers={key: fresh.layers[key] for key in fresh.layers},
            obsm={key: fresh.obsm[key] for key in fresh.obsm},
            varm={key: fresh.varm[key] for key in fresh.varm},
            obsp={key: fresh.obsp[key] for key in fresh.obsp},
        )
        return adata

    adata.X = fresh.X
    adata.obs = fresh.obs.copy()
    adata.var = fresh.var.copy()
    adata.obs_names = fresh.obs_names.copy()
    adata.var_names = fresh.var_names.copy()

    for mapping_name in ("layers", "obsm", "varm", "obsp"):
        target = getattr(adata, mapping_name)
        for key in list(target.keys()):
            del target[key]
        source = getattr(fresh, mapping_name)
        for key in source:
            target[key] = source[key]

    adata.uns.clear()
    adata.uns.update(dict(fresh.uns))
    return adata


def to_mudata(mtdata: MuThetaData, *, sparse: bool = False, preserve_metadata: bool = True) -> Any:
    """Convert a :class:`~thetaverse.core.MuThetaData` to a ``MuData``.

    Each tdata becomes a modality; study-level ``sample_metadata`` becomes
    ``mdata.obs``; artifacts and project provenance live under
    ``uns["thetaverse"]``. Project entities, relations, evidence and the
    provenance graph are retained as an opaque, versioned snapshot. External
    axis filtering must use the project subset API before export.

    Parameters
    ----------
    mtdata
        Source project.
    sparse
        Forward ``sparse=True`` to each modality's :func:`to_anndata` export,
        storing ``X``, ``layers`` and ``obsp`` as CSR matrices.
    """
    md = require("mudata", purpose="to convert MuThetaData to MuData")
    if not isinstance(sparse, bool):
        raise ValidationError(f"sparse must be a bool, got {type(sparse).__name__}")

    modalities = {
        name: to_anndata(tdata, sparse=sparse, preserve_metadata=preserve_metadata)
        for name, tdata in mtdata.assays.items()
    }
    mdata = md.MuData(modalities)

    if not mtdata.sample_metadata.empty:
        # Align project metadata onto the MuData observation axis.
        mdata.obs = mtdata.sample_metadata.reindex(mdata.obs_names).copy()

    payload: dict[str, Any] = {
        "name": mtdata.name,
        "provenance": _encode_provenance(mtdata.provenance),
        # Nested artifact dicts are HDF5-safe as a JSON blob.
        "artifacts": json.dumps({name: art.to_dict() for name, art in mtdata.artifacts.items()}),
    }
    # Reuse the native serializer's scalar-preserving codec and retain column
    # dtypes separately, including columns containing only missing values.
    from ._serialize import _json_safe

    state = mtdata.relational.to_payload()
    frame_dtypes = {}
    for key, frame in state.items():
        if isinstance(frame, pd.DataFrame):
            frame_dtypes[key] = [
                {
                    "dtype": str(dtype),
                    **(
                        {
                            "categories": _json_safe(frame[col].cat.categories.tolist()),
                            "ordered": frame[col].cat.ordered,
                        }
                        if isinstance(dtype, pd.CategoricalDtype)
                        else {}
                    ),
                }
                for col, dtype in frame.dtypes.items()
            ]
    payload["relational_snapshot"] = json.dumps(
        {
            "contract": "thetaverse.mudata-relational/v1",
            "state": _json_safe(state),
            "frame_dtypes": frame_dtypes,
            "axes": {
                name: {"obs": list(data.obs_names), "var": list(data.var_names)}
                for name, data in mtdata.assays.items()
            },
        }
    )
    # Preserve any existing project uns under the same nest, minus collisions.
    extra_uns = dict(mtdata.uns)
    if extra_uns:
        # In-memory conversion preserves arbitrary metadata; file writers opt
        # into the strict tagged codec explicitly.
        payload["uns"] = (
            copy.deepcopy(extra_uns) if preserve_metadata else _sanitize_uns_value(extra_uns)
        )
        payload["uns_encoded"] = not preserve_metadata
    mdata.uns[THETAVERSE_UNS_KEY] = payload
    return mdata


def from_mudata(mdata: Any, *, sparse: bool = False) -> MuThetaData:
    """Convert a ``MuData`` to a :class:`~thetaverse.core.MuThetaData`.

    Parameters
    ----------
    sparse
        Preserve each modality as :class:`~thetaverse.core.SparseThetaData`.
    """
    if not hasattr(mdata, "mod"):
        raise ValidationError(f"Expected a MuData-like object, got {type(mdata).__name__}")
    if not isinstance(sparse, bool):
        raise ValidationError(f"sparse must be a bool, got {type(sparse).__name__}")

    meta = {}
    uns = dict(getattr(mdata, "uns", {}) or {})
    if THETAVERSE_UNS_KEY in uns:
        if not isinstance(uns[THETAVERSE_UNS_KEY], dict):
            raise ValidationError(f"uns['{THETAVERSE_UNS_KEY}'] must be a mapping")
        meta = dict(uns[THETAVERSE_UNS_KEY])

    assays = {str(name): from_anndata(adata, sparse=sparse) for name, adata in mdata.mod.items()}
    relational = None
    if "relational_snapshot" in meta:
        from ..core.relations import RelationalState
        from ._serialize import _json_restore

        try:
            snapshot = json.loads(meta["relational_snapshot"])
        except (TypeError, ValueError) as exc:
            raise ValidationError("invalid MuData relational snapshot") from exc
        if (
            not isinstance(snapshot, dict)
            or snapshot.get("contract") != "thetaverse.mudata-relational/v1"
        ):
            raise ValidationError("unsupported MuData relational snapshot contract")
        expected = snapshot.get("axes", {})
        if (
            not isinstance(expected, dict)
            or not isinstance(snapshot.get("state"), dict)
            or any(
                not isinstance(axes, dict)
                or any(not isinstance(axes.get(axis), list) for axis in ("obs", "var"))
                for axes in expected.values()
            )
        ):
            raise ValidationError("invalid MuData relational snapshot structure")
        if set(expected) != set(assays) or any(
            set(expected[name][axis]) != set(getattr(data, axis + "_names"))
            for name, data in assays.items()
            for axis in ("obs", "var")
        ):
            raise ValidationError(
                "MuData axes changed; use MuThetaData subset/merge before export to preserve relations"
            )
        state = _json_restore(snapshot["state"])
        for key, specs in snapshot.get("frame_dtypes", {}).items():
            frame = state.get(key)
            if not isinstance(frame, pd.DataFrame) or len(specs) != len(frame.columns):
                raise ValidationError("invalid MuData relational dtype metadata")
            try:
                for col, spec in zip(frame.columns, specs):
                    dtype = (
                        pd.CategoricalDtype(
                            _json_restore(spec["categories"]), ordered=spec["ordered"]
                        )
                        if spec["dtype"] == "category"
                        else spec["dtype"]
                    )
                    frame[col] = frame[col].astype(dtype)
            except (KeyError, TypeError, ValueError) as exc:
                raise ValidationError("cannot restore MuData relational column dtype") from exc
        # Recent pandas releases (3.x) normalize None to nan inside object
        # columns on construction, and assert_frame_equal now treats them as
        # unequal. Restore the original None so the round trip stays faithful
        # on both the old and the new pandas behavior.
        for frame in state.values():
            if isinstance(frame, pd.DataFrame):
                for col in frame.columns:
                    if frame[col].dtype == object:
                        values = frame[col].to_numpy(dtype=object, copy=True)
                        values[pd.isna(values)] = None
                        frame[col] = values
        relational = RelationalState.from_payload(state)

    artifacts: dict[str, Artifact] = {}
    raw_artifacts = meta.get("artifacts") or {}
    if isinstance(raw_artifacts, str):
        raw_artifacts = json.loads(raw_artifacts)
    if isinstance(raw_artifacts, dict):
        for name, payload in raw_artifacts.items():
            if isinstance(payload, dict):
                artifacts[str(name)] = Artifact.from_dict(payload)

    provenance = _decode_provenance(meta.get("provenance"))

    raw_project_uns = dict(meta.get("uns") or {})
    project_uns = (
        _restore_uns_value(raw_project_uns)
        if meta.get("uns_encoded", True)
        else copy.deepcopy(raw_project_uns)
    )
    if not isinstance(project_uns, dict):
        raise ValidationError("MuData uns['thetaverse']['uns'] must restore to a mapping")
    # Surface non-thetaverse MuData uns as well.
    for key, value in uns.items():
        if key != THETAVERSE_UNS_KEY and key not in project_uns:
            project_uns[key] = _restore_uns_value(value)

    sample_metadata = (
        _deep_copy_frame(mdata.obs)
        if getattr(mdata, "obs", None) is not None and not mdata.obs.empty
        else None
    )

    return MuThetaData(
        assays=assays,
        sample_metadata=sample_metadata,
        artifacts=artifacts,
        name=meta.get("name"),
        uns=project_uns,
        provenance=provenance,
        relational=relational,
    )


@contextmanager
def _nullable_string_writes(ad_module: Any):
    """Temporarily opt into nullable-string writes and restore the setting."""
    settings = getattr(ad_module, "settings", None)
    marker = object()
    with _NULLABLE_STRING_LOCK:
        previous = getattr(settings, "allow_write_nullable_strings", marker)
        if settings is not None and hasattr(settings, "allow_write_nullable_strings"):
            settings.allow_write_nullable_strings = True
        try:
            yield
        finally:
            if settings is not None and previous is not marker:
                settings.allow_write_nullable_strings = previous


def _atomic_file_write(destination: Path, writer) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.parent / f".{destination.name}.tmp-{uuid.uuid4().hex}"
    try:
        writer(temporary)
        temporary.replace(destination)
    finally:
        temporary.unlink(missing_ok=True)


def _atomic_directory_write(destination: Path, writer, *, overwrite: bool) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.is_symlink():
        raise ValidationError(f"refusing to write through symlink: {destination}")
    if destination.exists() and not overwrite:
        raise FileExistsError(f"{destination} already exists; pass overwrite=True to replace it")
    temporary = destination.parent / f".{destination.name}.tmp-{uuid.uuid4().hex}"
    backup = destination.parent / f".{destination.name}.bak-{uuid.uuid4().hex}"
    try:
        writer(temporary)
        if destination.exists() and not overwrite:
            raise FileExistsError(
                f"{destination} appeared during writing; pass overwrite=True to replace it"
            )
        moving_old = destination.exists()
        try:
            if moving_old:
                destination.replace(backup)
            temporary.replace(destination)
        except BaseException:
            if backup.exists():
                try:
                    if destination.exists():
                        if destination.is_dir() and not destination.is_symlink():
                            shutil.rmtree(destination)
                        else:
                            destination.unlink()
                    backup.replace(destination)
                except Exception as rollback_error:
                    _logger.error(
                        "Atomic directory rollback failed; backup retained at %s: %s",
                        backup,
                        rollback_error,
                    )
            raise
        if backup.exists():
            try:
                if backup.is_dir():
                    shutil.rmtree(backup)
                else:
                    backup.unlink()
            except OSError:
                _logger.warning("Installed Zarr store but could not remove backup %s", backup)
    finally:
        if temporary.is_dir():
            shutil.rmtree(temporary)
        else:
            temporary.unlink(missing_ok=True)


def write_h5ad(
    tdata: ThetaData,
    path: str | os.PathLike[str],
    *,
    compression: str | None = "gzip",
    sparse: bool = False,
) -> Path:
    """Write a ThetaData as ``.h5ad`` via AnnData.

    Set ``sparse=True`` to store the exported matrix slots as CSR matrices.
    """
    ad = require("anndata", purpose="to write .h5ad files")
    destination = Path(path).expanduser()
    destination.parent.mkdir(parents=True, exist_ok=True)
    adata = to_anndata(tdata, sparse=sparse, preserve_metadata=False)
    # Ensure index-level labels are not left as pandas StringArray.
    adata.obs.index = pd.Index(list(map(str, adata.obs_names)), name=adata.obs.index.name)
    adata.var.index = pd.Index(list(map(str, adata.var_names)), name=adata.var.index.name)
    with _nullable_string_writes(ad):
        _atomic_file_write(
            destination,
            lambda temporary: adata.write_h5ad(temporary, compression=compression),
        )
    _logger.info("Wrote AnnData to %s", destination)
    return destination


def read_h5ad(path: str | os.PathLike[str], *, sparse: bool = False) -> ThetaData:
    """Read a ``.h5ad`` into a ``ThetaData`` (or native CSR when requested)."""
    ad = require("anndata", purpose="to read .h5ad files")
    source = Path(path).expanduser()
    if not source.exists():
        raise FileNotFoundError(source)
    if not isinstance(sparse, bool):
        raise ValidationError(f"sparse must be a bool, got {type(sparse).__name__}")
    return from_anndata(ad.read_h5ad(source), sparse=sparse)


def open_h5ad(
    path: str | os.PathLike[str],
    *,
    mode: str = "r",
) -> Any:
    """Open an ``.h5ad`` as a backed AnnData object.

    This is the explicit large-data escape hatch for backed workflows. It
    deliberately returns AnnData rather than ``ThetaData`` so no dense pandas
    materialisation occurs; use :func:`read_h5ad` when a canonical ThetaVerse
    object is required.

    Parameters
    ----------
    path
        Existing H5AD file.
    mode
        AnnData backed mode: ``"r"`` for read-only access or ``"r+"`` for
        writable backed access.  Close ``adata.file`` when finished.

    Returns
    -------
    anndata.AnnData
        An AnnData object whose matrix remains backed by the H5AD file.

    Raises
    ------
    ValidationError
        If ``mode`` is not ``"r"`` or ``"r+"``.
    FileNotFoundError
        If ``path`` does not exist.
    MissingDependencyError
        If the optional ``anndata`` dependency is unavailable.
    """
    ad = require("anndata", purpose="to open backed .h5ad files")
    if mode not in {"r", "r+"}:
        raise ValidationError(f"mode must be 'r' or 'r+', got {mode!r}")
    source = Path(path).expanduser()
    if not source.exists():
        raise FileNotFoundError(source)
    return ad.read_h5ad(source, backed=mode)


def _validate_zarr_chunks(chunks: tuple[int, ...] | None) -> None:
    if chunks is not None and (
        not isinstance(chunks, tuple)
        or not chunks
        or not all(isinstance(item, int) and item > 0 for item in chunks)
    ):
        raise ValidationError("chunks must be a tuple of positive integers or None")


def write_zarr(
    tdata: ThetaData,
    path: str | os.PathLike[str],
    *,
    chunks: tuple[int, ...] | None = None,
    sparse: bool = False,
    overwrite: bool = False,
) -> Path:
    """Write a :class:`ThetaData` to an AnnData-compatible Zarr store.

    Zarr stores preserve the same ``obs``, ``var``, ``layers``, ``obsm``,
    ``varm``, ``obsp`` and provenance payload as H5AD while allowing chunked and
    cloud-friendly storage. ``sparse=True`` exports CSR matrices for
    zero-heavy metagenomics tables.
    """
    ad = require("anndata", purpose="to write Zarr stores")
    if not isinstance(tdata, ThetaData):
        raise ValidationError(f"write_zarr requires ThetaData, got {type(tdata).__name__}")
    _validate_zarr_chunks(chunks)
    if not isinstance(sparse, bool):
        raise ValidationError(f"sparse must be a bool, got {type(sparse).__name__}")
    destination = Path(path).expanduser()
    if destination.is_symlink():
        raise ValidationError(f"refusing to write through Zarr store symlink: {destination}")
    if destination.exists() and not overwrite:
        raise FileExistsError(f"{destination} already exists; pass overwrite=True to replace it")
    with _nullable_string_writes(ad):
        _atomic_directory_write(
            destination,
            lambda temporary: to_anndata(tdata, sparse=sparse, preserve_metadata=False).write_zarr(
                temporary, chunks=chunks
            ),
            overwrite=overwrite,
        )
    _logger.info("Wrote AnnData Zarr store to %s", destination)
    return destination


def read_zarr(
    path: str | os.PathLike[str],
    *,
    sparse: bool = False,
) -> ThetaData:
    """Read an AnnData-compatible Zarr store into ``ThetaData``."""
    ad = require("anndata", purpose="to read Zarr stores")
    source = Path(path).expanduser()
    if not source.exists():
        raise FileNotFoundError(source)
    if not isinstance(sparse, bool):
        raise ValidationError(f"sparse must be a bool, got {type(sparse).__name__}")
    return from_anndata(ad.read_zarr(source), sparse=sparse)


def open_zarr(path: str | os.PathLike[str]) -> Any:
    """Open a Zarr store as a native lazy AnnData object.

    This is the cloud/large-data escape hatch corresponding to
    :func:`open_h5ad`. It uses AnnData's experimental ``read_lazy`` API and
    therefore requires the ``lazy`` extra (AnnData >=0.13.4); no conversion to pandas-backed
    ``ThetaData`` occurs.
    """
    ad = require("anndata", purpose="to open lazy Zarr stores")
    from packaging.version import Version

    if Version(_package_version("anndata")) < Version("0.13.4"):
        raise ValidationError(
            "open_zarr requires anndata>=0.13.4 for nullable string indexes; "
            "install 'thetaverse[lazy]' or use read_zarr() for in-memory access"
        )
    require("dask.array", purpose="to lazily open Zarr stores")
    require("xarray", purpose="to lazily read sample and feature metadata")
    source = Path(path).expanduser()
    if not source.exists():
        raise FileNotFoundError(source)
    experimental = getattr(ad, "experimental", None)
    reader = getattr(experimental, "read_lazy", None)
    if not callable(reader):
        raise ValidationError(
            "installed anndata does not provide experimental.read_lazy; "
            "use read_zarr() for an in-memory conversion"
        )
    return reader(source)


def write_h5mu(
    mtdata: MuThetaData,
    path: str | os.PathLike[str],
    *,
    compression: str | None = "gzip",
    sparse: bool = False,
) -> Path:
    """Write a project as ``.h5mu`` via MuData.

    Set ``sparse=True`` to store each modality's matrix slots as CSR matrices.
    """
    ad = require("anndata", purpose="to write .h5mu files (via AnnData writers)")
    destination = Path(path).expanduser()
    destination.parent.mkdir(parents=True, exist_ok=True)
    mdata = to_mudata(mtdata, sparse=sparse, preserve_metadata=False)
    with _nullable_string_writes(ad):
        _atomic_file_write(
            destination,
            lambda temporary: mdata.write(temporary, compression=compression),
        )
    _logger.info("Wrote MuData to %s", destination)
    return destination


def read_h5mu(path: str | os.PathLike[str], *, sparse: bool = False) -> MuThetaData:
    """Read a ``.h5mu`` into a ``MuThetaData`` with optional native CSR assays."""
    md = require("mudata", purpose="to read .h5mu files")
    source = Path(path).expanduser()
    if not source.exists():
        raise FileNotFoundError(source)
    if not isinstance(sparse, bool):
        raise ValidationError(f"sparse must be a bool, got {type(sparse).__name__}")
    return from_mudata(md.read(source), sparse=sparse)


def open_h5mu(
    path: str | os.PathLike[str],
    *,
    mode: str = "r",
) -> Any:
    """Open an ``.h5mu`` as a backed MuData object.

    This is the multimodal counterpart of :func:`open_h5ad`. It returns native
    MuData so every modality keeps its on-disk matrix instead of being
    materialised into a pandas-backed :class:`MuThetaData`. Close
    ``mdata.file`` when finished.

    Parameters
    ----------
    path
        Existing H5MU file.
    mode
        Backed mode: ``"r"`` for read-only access or ``"r+"`` for writable
        access.

    Returns
    -------
    mudata.MuData
        A MuData object with backed modality matrices.
    """
    md = require("mudata", purpose="to open backed .h5mu files")
    if mode not in {"r", "r+"}:
        raise ValidationError(f"mode must be 'r' or 'r+', got {mode!r}")
    source = Path(path).expanduser()
    if not source.exists():
        raise FileNotFoundError(source)
    return md.read_h5mu(source, backed=mode)


def write_zarr_mu(
    mtdata: MuThetaData,
    path: str | os.PathLike[str],
    *,
    chunks: tuple[int, ...] | None = None,
    sparse: bool = False,
    overwrite: bool = False,
) -> Path:
    """Write a :class:`MuThetaData` project to a MuData-compatible Zarr store."""
    md = require("mudata", purpose="to write MuData Zarr stores")
    if not isinstance(mtdata, MuThetaData):
        raise ValidationError(f"write_zarr_mu requires MuThetaData, got {type(mtdata).__name__}")
    _validate_zarr_chunks(chunks)
    if not isinstance(sparse, bool):
        raise ValidationError(f"sparse must be a bool, got {type(sparse).__name__}")
    destination = Path(path).expanduser()
    if destination.is_symlink():
        raise ValidationError(f"refusing to write through Zarr store symlink: {destination}")
    if destination.exists() and not overwrite:
        raise FileExistsError(f"{destination} already exists; pass overwrite=True to replace it")
    _atomic_directory_write(
        destination,
        lambda temporary: md.write_zarr(
            temporary,
            to_mudata(mtdata, sparse=sparse, preserve_metadata=False),
            chunks=chunks,
        ),
        overwrite=overwrite,
    )
    _logger.info("Wrote MuData Zarr store to %s", destination)
    return destination


def read_zarr_mu(
    path: str | os.PathLike[str],
    *,
    sparse: bool = False,
) -> MuThetaData:
    """Read a MuData-compatible Zarr store into ``MuThetaData``."""
    md = require("mudata", purpose="to read MuData Zarr stores")
    source = Path(path).expanduser()
    if not source.exists():
        raise FileNotFoundError(source)
    if not isinstance(sparse, bool):
        raise ValidationError(f"sparse must be a bool, got {type(sparse).__name__}")
    return from_mudata(md.read_zarr(source), sparse=sparse)
