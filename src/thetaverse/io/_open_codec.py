"""Documented JSON value tags for open bundle metadata, without pickle/eval."""

from __future__ import annotations

import datetime as dt
import math
from pathlib import Path

import numpy as np
import pandas as pd

from ..core.exceptions import ValidationError


def dtype_spec(series):
    if isinstance(series.dtype, pd.CategoricalDtype):
        return {
            "dtype": "category",
            "categories": pack(series.cat.categories),
            "ordered": series.cat.ordered,
        }
    return {"dtype": str(series.dtype)}


def restore_series(values, specification):
    if specification["dtype"] == "category":
        return pd.Series(
            pd.Categorical(
                values,
                categories=unpack(specification["categories"]),
                ordered=specification["ordered"],
            )
        )
    return pd.Series(values, dtype=specification["dtype"])


def pack(value, *, report=None, allow_loss=False, path="metadata", _active=None):
    """Encode supported values exactly; omitted unsupported values have a LossReport."""
    active = set() if _active is None else _active

    def child(item, key):
        return pack(
            item, report=report, allow_loss=allow_loss, path=path + "/" + str(key), _active=active
        )

    def unsupported(reason):
        if not allow_loss:
            raise ValidationError(f"{path}: {reason}")
        report.add(path, reason, disposition="omitted", value_type=type(value).__name__)
        return {"$theta": "omitted"}

    if value is pd.NA:
        return {"$theta": "NA"}
    if value is pd.NaT:
        return {"$theta": "NaT"}
    if value is None or isinstance(value, (str, bool, int)):
        return value
    if isinstance(value, (np.bool_, np.integer)):
        return value.item()
    if isinstance(value, (float, np.floating)):
        number = float(value)
        return number if math.isfinite(number) else {"$theta": "float", "value": repr(number)}
    if isinstance(value, Path):
        return {"$theta": "path", "value": str(value)}
    if isinstance(value, (pd.Timestamp, dt.datetime)):
        return {
            "$theta": "timestamp" if isinstance(value, pd.Timestamp) else "datetime",
            "value": value.isoformat(),
        }
    if isinstance(value, dt.date):
        return {"$theta": "date", "value": value.isoformat()}
    if isinstance(value, pd.Timedelta):
        return {"$theta": "timedelta", "value": value.value}
    if isinstance(value, np.datetime64):
        return {"$theta": "datetime64", "dtype": str(value.dtype), "value": str(value)}
    container = isinstance(
        value, (pd.DataFrame, pd.Series, pd.Index, np.ndarray, dict, list, tuple)
    )
    if not container:
        return unsupported("unsupported metadata value; no string coercion performed")
    if id(value) in active:
        return unsupported("cyclic metadata is not representable in the open value codec")
    active.add(id(value))
    try:
        if isinstance(value, pd.MultiIndex):
            return {
                "$theta": "multiindex",
                "levels": [child(level, i) for i, level in enumerate(value.levels)],
                "codes": [code.tolist() for code in value.codes],
                "names": child(list(value.names), "names"),
            }
        if isinstance(value, pd.RangeIndex):
            return {
                "$theta": "rangeindex",
                "start": value.start,
                "stop": value.stop,
                "step": value.step,
                "name": child(value.name, "name"),
            }
        if isinstance(value, pd.Index):
            return {
                "$theta": "index",
                "values": child(value.tolist(), "values"),
                "name": child(value.name, "name"),
                "dtype": dtype_spec(pd.Series(value)),
                "frequency": value.freqstr
                if isinstance(value, (pd.DatetimeIndex, pd.TimedeltaIndex))
                else None,
            }
        if isinstance(value, pd.Series):
            return {
                "$theta": "series",
                "values": child(value.tolist(), "values"),
                "index": child(value.index, "index"),
                "name": child(value.name, "name"),
                "dtype": dtype_spec(value),
                "attrs": child(value.attrs, "attrs"),
            }
        if isinstance(value, pd.DataFrame):
            return {
                "$theta": "frame",
                "index": child(value.index, "index"),
                "columns": child(value.columns, "columns"),
                "series": [
                    child(value.iloc[:, i].reset_index(drop=True), i) for i in range(value.shape[1])
                ],
                "attrs": child(value.attrs, "attrs"),
            }
        if isinstance(value, np.ndarray):
            if value.dtype.fields is not None:
                return unsupported("structured ndarray dtype is not supported")
            return {
                "$theta": "ndarray",
                "dtype": str(value.dtype),
                "shape": list(value.shape),
                "values": child(value.tolist(), "values"),
            }
        if isinstance(value, dict):
            return {
                "$theta": "mapping",
                "items": [[child(k, "key"), child(v, str(k))] for k, v in value.items()],
            }
        return {
            "$theta": "tuple" if isinstance(value, tuple) else "list",
            "items": [child(v, i) for i, v in enumerate(value)],
        }
    finally:
        active.remove(id(value))


def unpack(value):
    if not isinstance(value, dict):
        return value
    kind = value.get("$theta")
    if kind in {"NA", "NaT", "omitted"}:
        return pd.NA if kind == "NA" else pd.NaT if kind == "NaT" else None
    if kind == "float":
        if value["value"] not in {"nan", "inf", "-inf"}:
            raise ValidationError("invalid tagged nonfinite scalar")
        return float(value["value"])
    if kind == "path":
        return Path(value["value"])
    if kind == "timestamp":
        return pd.Timestamp(value["value"])
    if kind == "datetime":
        return dt.datetime.fromisoformat(value["value"])
    if kind == "date":
        return dt.date.fromisoformat(value["value"])
    if kind == "timedelta":
        return pd.Timedelta(value["value"], unit="ns")
    if kind == "datetime64":
        return np.array(value["value"], dtype=value["dtype"])[()]
    if kind == "mapping":
        return {unpack(k): unpack(v) for k, v in value["items"]}
    if kind in {"list", "tuple"}:
        out = [unpack(item) for item in value["items"]]
        return tuple(out) if kind == "tuple" else out
    if kind == "ndarray":
        return np.array(unpack(value["values"]), dtype=value["dtype"]).reshape(value["shape"])
    if kind == "rangeindex":
        return pd.RangeIndex(
            value["start"], value["stop"], value["step"], name=unpack(value["name"])
        )
    if kind == "multiindex":
        return pd.MultiIndex(
            levels=[unpack(level) for level in value["levels"]],
            codes=value["codes"],
            names=unpack(value["names"]),
        )
    if kind == "index":
        result = restore_series(unpack(value["values"]), value["dtype"])
        index = pd.Index(result.array, name=unpack(value["name"]), tupleize_cols=False)
        if value.get("frequency") is not None:
            index.freq = value["frequency"]
        return index
    if kind == "series":
        result = restore_series(unpack(value["values"]), value["dtype"])
        result.index, result.name = unpack(value["index"]), unpack(value["name"])
        result.attrs = unpack(value["attrs"])
        return result
    if kind == "frame":
        columns = [unpack(series) for series in value["series"]]
        out = (
            pd.concat(columns, axis=1)
            if columns
            else pd.DataFrame(index=range(len(unpack(value["index"]))))
        )
        out.index, out.columns, out.attrs = (
            unpack(value["index"]),
            unpack(value["columns"]),
            unpack(value["attrs"]),
        )
        return out
    raise ValidationError(f"unknown open value codec tag {kind!r}")
