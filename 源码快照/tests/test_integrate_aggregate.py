"""Sample-axis pseudobulk aggregation tests."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import thetaverse as tv
from thetaverse.core import SparseThetaData, ThetaData, ValidationError


def _source() -> ThetaData:
    X = pd.DataFrame(
        [[1, 2, 0], [3, 0, 1], [8, 1, 2], [2, 4, 1], [5, 5, 0], [7, 1, 3]],
        index=[f"s{i}" for i in range(6)],
        columns=["f1", "f2", "f3"],
        dtype=float,
    )
    obs = pd.DataFrame(
        {
            "donor": ["d1", "d1", "d2", "d2", "d3", "d3"],
            "visit": ["before", "after", "before", "after", "before", "after"],
            "sex": ["F", "F", "M", "M", "F", "F"],
            "batch": ["b1", "b2", "b1", "b1", "b2", "b2"],
        },
        index=X.index,
    )
    return ThetaData(X, obs=obs, assay_type="taxonomy", name="counts")


def test_aggregate_samples_sum_preserves_constant_metadata_and_provenance() -> None:
    source = _source()
    result = tv.integrate.aggregate_samples(source, by="donor")

    assert isinstance(result, ThetaData)
    assert result.obs_names.tolist() == ["d1", "d2", "d3"]
    assert result.var_names.tolist() == source.var_names.tolist()
    assert result.X.loc["d1", "f1"] == 4.0
    assert result.X.loc["d3", "f2"] == 6.0
    assert result.obs["n_samples"].tolist() == [2, 2, 2]
    assert result.obs["source_samples"].tolist() == ["s0,s1", "s2,s3", "s4,s5"]
    assert result.obs["sex"].tolist() == ["F", "M", "F"]
    assert "batch" not in result.obs.columns
    assert result.provenance[-1].operation == "tl.aggregate_samples"
    assert source.n_obs == 6


def test_aggregate_samples_mean_and_multiple_group_keys() -> None:
    result = tv.integrate.aggregate_samples(_source(), by=["donor", "visit"], agg="mean")

    assert result.shape == (6, 3)
    assert result.obs_names.tolist() == [
        "donor=d1|visit=after",
        "donor=d1|visit=before",
        "donor=d2|visit=after",
        "donor=d2|visit=before",
        "donor=d3|visit=after",
        "donor=d3|visit=before",
    ]
    assert result.X.loc["donor=d1|visit=after", "f1"] == 3.0
    assert result.obs["donor"].tolist() == ["d1", "d1", "d2", "d2", "d3", "d3"]
    assert result.obs["visit"].tolist() == ["after", "before"] * 3


def test_aggregate_samples_sparse_parity_and_all_layers() -> None:
    source = _source()
    sparse = SparseThetaData(
        source.X,
        obs=source.obs,
        var=source.var,
        layers={"counts": source.X * 2.0},
        assay_type=source.assay_type,
    )
    result = tv.integrate.aggregate_samples(sparse, by="donor")
    dense = tv.integrate.aggregate_samples(source, by="donor")

    assert isinstance(result, SparseThetaData)
    assert np.allclose(result.to_scipy().toarray(), dense.X.to_numpy())
    assert np.allclose(result.to_scipy("counts").toarray(), result.to_scipy().toarray() * 2.0)
    assert result.to_scipy().format == "csr"


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"by": "missing"}, "No grouping column"),
        ({"by": "donor", "min_group_size": 3}, "too-small"),
        ({"by": "donor", "agg": "max"}, "agg must"),
    ],
)
def test_aggregate_samples_rejects_ambiguous_requests(kwargs, message: str) -> None:
    with pytest.raises(ValidationError, match=message):
        tv.integrate.aggregate_samples(_source(), **kwargs)


def test_aggregate_samples_rejects_missing_group_values() -> None:
    source = _source()
    source.obs.loc["s0", "donor"] = np.nan
    with pytest.raises(ValidationError, match="contain missing values"):
        tv.integrate.aggregate_samples(source, by="donor")
