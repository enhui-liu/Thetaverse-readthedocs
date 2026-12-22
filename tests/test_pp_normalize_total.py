"""Tests for total-count normalization."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import thetaverse as tv
from thetaverse.core import SparseThetaData, ThetaData, ValidationError


def _source() -> ThetaData:
    X = pd.DataFrame(
        [[1, 3], [2, 6], [0, 0]],
        index=["s1", "s2", "empty"],
        columns=["a", "b"],
        dtype=float,
    )
    return ThetaData(X, layers={"counts": X.copy()})


def test_normalize_total_uses_explicit_target_and_records_size_factors() -> None:
    source = _source()
    result = tv.pp.normalize_total(source, target_sum=10, key_added="size_factor")

    assert result is not source
    assert result.X.sum(axis=1).tolist() == [10.0, 10.0, 0.0]
    assert result.obs["size_factor"].tolist() == [0.4, 0.8, 0.0]
    assert result.layers["counts"].equals(source.X)
    assert result.layers["normalized"].equals(result.X)
    assert result.provenance[-1].operation == "pp.normalize_total"
    assert source.X.equals(_source().X)


def test_normalize_total_default_uses_median_positive_total_and_sparse_matches() -> None:
    dense = tv.pp.normalize_total(_source())
    sparse_source = SparseThetaData(_source().X, layers={"counts": _source().X.copy()})
    sparse = tv.pp.normalize_total(sparse_source)

    assert dense.X.sum(axis=1).tolist() == [6.0, 6.0, 0.0]
    assert np.allclose(sparse.to_scipy().toarray(), dense.X.to_numpy())
    assert np.allclose(
        sparse.to_scipy("counts").toarray(),
        sparse_source.to_scipy("counts").toarray(),
    )


@pytest.mark.parametrize(
    ("matrix", "kwargs", "message"),
    [
        ([[1.0, -1.0]], {}, "non-negative"),
        ([[1.0, np.nan]], {}, "finite"),
        ([[0.0, 0.0]], {}, "positive sample total"),
        ([[1.0, 1.0]], {"target_sum": 0}, "positive finite"),
        ([[1.0, 1.0]], {"target_sum": True}, "positive finite"),
    ],
)
def test_normalize_total_rejects_invalid_values(
    matrix: list[list[float]], kwargs: dict[str, object], message: str
) -> None:
    data = ThetaData(pd.DataFrame(matrix, columns=["a", "b"]))
    with pytest.raises(ValidationError, match=message):
        tv.pp.normalize_total(data, **kwargs)


def test_normalize_total_copy_false_updates_source() -> None:
    source = _source()
    result = tv.pp.normalize_total(source, target_sum=4, copy=False)

    assert result is source
    assert result.X.sum(axis=1).tolist() == [4.0, 4.0, 0.0]
    assert "counts" in source.layers
