"""Tests for per-group feature ranking."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from thetaverse.core import SparseThetaData, ThetaData, ValidationError
from thetaverse.ml import rank_features_groups


def _assay() -> ThetaData:
    values = pd.DataFrame(
        [
            [10.0, 1.0, 4.0, 2.0],
            [11.0, 1.0, 5.0, 2.0],
            [9.0, 1.0, 4.0, 3.0],
            [1.0, 10.0, 4.0, 2.0],
            [1.0, 11.0, 5.0, 2.0],
            [1.0, 9.0, 4.0, 3.0],
            [5.0, 5.0, 4.0, 2.0],
            [5.0, 5.0, 5.0, 2.0],
            [5.0, 5.0, 4.0, 3.0],
        ],
        index=[f"s{i}" for i in range(9)],
        columns=["a_marker", "b_marker", "stable", "variable"],
    )
    obs = pd.DataFrame({"group": ["A"] * 3 + ["B"] * 3 + ["C"] * 3}, index=values.index)
    return ThetaData(values, obs=obs)


def test_rank_features_groups_ranks_each_group_against_rest() -> None:
    tdata = _assay()
    result = rank_features_groups(tdata, group_key="group", min_group_size=3, inplace=False)

    assert set(result["group"]) == {"A", "B", "C"}
    assert result.groupby("group", observed=True).size().to_dict() == {"A": 4, "B": 4, "C": 4}
    a_top = result[result["group"] == "A"].sort_values("score", ascending=False).iloc[0]
    b_top = result[result["group"] == "B"].sort_values("score", ascending=False).iloc[0]
    assert a_top["feature"] == "a_marker"
    assert b_top["feature"] == "b_marker"
    assert a_top["log2_fold_change"] > 0
    assert a_top["prevalence_group"] == 1.0
    assert {"pvalue", "qvalue", "significant", "cohens_d"} <= set(result.columns)


def test_rank_features_groups_supports_explicit_reference_and_top_n() -> None:
    tdata = _assay()
    result = rank_features_groups(
        tdata,
        group_key="group",
        groups=("A", "B"),
        reference="C",
        method="wilcoxon",
        n_top_features=2,
        inplace=True,
    )

    assert result.groupby("group", observed=True).size().to_dict() == {"A": 2, "B": 2}
    assert set(result["reference"]) == {"C"}
    record = tdata.provenance.to_list()[-1]
    assert record["operation"] == "tl.rank_features_groups"
    assert record["parameters"]["reference"] == "C"
    assert record["parameters"]["n_top_features"] == 2
    assert tdata.uns["rank_features_groups"].equals(result)


def test_rank_features_groups_sparse_matches_dense() -> None:
    dense = _assay()
    sparse = SparseThetaData(
        dense.X.to_numpy(),
        obs=dense.obs.copy(),
        var=dense.var.copy(),
        obs_names=dense.obs_names,
        var_names=dense.var_names,
    )
    expected = rank_features_groups(dense, group_key="group", min_group_size=3, inplace=False)
    actual = rank_features_groups(sparse, group_key="group", min_group_size=3, inplace=False)
    pd.testing.assert_frame_equal(expected, actual)


def test_rank_features_groups_chunked_matches_whole_matrix() -> None:
    tdata = _assay()
    expected = rank_features_groups(tdata, group_key="group", min_group_size=3, inplace=False)
    actual = rank_features_groups(
        tdata, group_key="group", min_group_size=3, chunk_size=2, inplace=False
    )
    pd.testing.assert_frame_equal(expected, actual)


def test_rank_features_groups_sparse_chunked_avoids_dense_boundary(monkeypatch) -> None:
    dense = _assay()
    sparse = SparseThetaData(
        dense.X.to_numpy(),
        obs=dense.obs.copy(),
        var=dense.var.copy(),
        obs_names=dense.obs_names,
        var_names=dense.var_names,
    )
    expected = rank_features_groups(
        dense, group_key="group", min_group_size=3, chunk_size=2, inplace=False
    )

    def fail_dense_conversion(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("rank_features_groups requested a dense sparse matrix")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense_conversion)
    actual = rank_features_groups(
        sparse, group_key="group", min_group_size=3, chunk_size=2, inplace=False
    )
    pd.testing.assert_frame_equal(expected, actual)


@pytest.mark.parametrize(
    "kwargs, message",
    [
        ({"group_key": "missing"}, "No column"),
        ({"group_key": "group", "reference": "missing"}, "Reference level"),
        ({"group_key": "group", "n_top_features": 0}, "positive integer"),
        ({"group_key": "group", "chunk_size": 0}, "chunk_size"),
        ({"group_key": "group", "method": "kruskal"}, "Unknown method"),
    ],
)
def test_rank_features_groups_rejects_invalid_contract(
    kwargs: dict[str, object], message: str
) -> None:
    with pytest.raises(ValidationError, match=message):
        rank_features_groups(_assay(), **kwargs)


def test_rank_features_groups_rejects_nonfinite_values() -> None:
    tdata = _assay()
    tdata.X.iloc[0, 0] = np.nan
    with pytest.raises(ValidationError, match="finite"):
        rank_features_groups(tdata, group_key="group")
