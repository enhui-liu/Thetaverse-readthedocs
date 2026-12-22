"""Tests for transparent feature-set sample scores."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from thetaverse.core import ThetaData, ValidationError, get_feature_scores
from thetaverse.ml import score_features


def _data() -> ThetaData:
    frame = pd.DataFrame(
        [
            [4.0, 2.0, 2.0, 2.0],
            [1.0, 3.0, 2.0, 4.0],
            [2.0, 2.0, 4.0, 2.0],
        ],
        index=["s1", "s2", "s3"],
        columns=["f1", "f2", "f3", "f4"],
    )
    return ThetaData(frame, assay_type="taxonomy")


def test_score_features_uses_explicit_controls_and_records_contract() -> None:
    data = _data()
    result = score_features(
        data,
        {"moduleA": ["f1", "f2"], "moduleB": "f4"},
        control_sets={"moduleA": ["f3"]},
        normalization="none",
        inplace=True,
    )

    np.testing.assert_allclose(result["moduleA"], [1.0, 0.0, -2.0])
    np.testing.assert_allclose(result["moduleB"], [2.0, 4.0, 2.0])
    pd.testing.assert_frame_equal(result, data.uns["feature_scores"])
    pd.testing.assert_frame_equal(result, get_feature_scores(data))
    assert data.obs["feature_scores_moduleA"].tolist() == [1.0, 0.0, -2.0]
    metadata = data.uns["feature_scores_metadata"]
    assert metadata["schema"] == "thetaverse.feature-scores/v1"
    assert metadata["score_sets"]["moduleA"]["control_features"] == ["f3"]
    assert metadata["score_sets"]["moduleB"]["formula"] == "mean(target)"
    assert data.provenance.operations() == ["tl.score_features"]


def test_score_features_relative_and_sparse_paths_match() -> None:
    dense = _data()
    # The native sparse variant is imported lazily by the package; constructing
    # it from the same table keeps labels and values identical for comparison.
    from thetaverse.core import SparseThetaData

    sparse_data = SparseThetaData(dense.X, assay_type="taxonomy")
    kwargs = {
        "feature_sets": {"module": ["f1", "f2"]},
        "control_sets": {"module": ["f3", "f4"]},
        "normalization": "relative_abundance",
        "inplace": False,
    }
    expected = score_features(dense, **kwargs)
    actual = score_features(sparse_data, **kwargs)
    pd.testing.assert_frame_equal(expected, actual)


def test_score_features_missing_policies_are_explicit() -> None:
    data = _data()
    with pytest.raises(ValidationError, match="unknown feature"):
        score_features(data, {"module": ["f1", "absent"]})
    result = score_features(
        data,
        {"module": ["f1", "absent"]},
        missing="drop",
        normalization="none",
        inplace=False,
    )
    np.testing.assert_allclose(result["module"], data.X["f1"])


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"control_sets": {"module": ["f1"]}}, "overlaps"),
        ({"control_sets": {"other": ["f3"]}}, "absent from feature_sets"),
        ({"normalization": "bad"}, "Unknown normalization"),
        ({"missing": "bad"}, "Unknown missing policy"),
        ({"feature_sets": {"module": ["f1", "f1"]}}, "duplicate"),
    ],
)
def test_score_features_rejects_ambiguous_contracts(kwargs: dict, message: str) -> None:
    data = _data()
    feature_sets = kwargs.pop("feature_sets", {"module": ["f1"]})
    with pytest.raises(ValidationError, match=message):
        score_features(data, feature_sets, **kwargs)


def test_score_features_rejects_invalid_nonnegative_normalisation() -> None:
    negative = _data()
    negative.X.iloc[0, 0] = -1.0
    with pytest.raises(ValidationError, match="non-negative"):
        score_features(negative, {"module": ["f1"]}, normalization="log1p")

    zero = ThetaData(pd.DataFrame([[0.0, 0.0]], columns=["f1", "f2"]))
    with pytest.raises(ValidationError, match="positive sample totals"):
        score_features(zero, {"module": ["f1"]})
