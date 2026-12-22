"""Tests for :mod:`thetaverse.pp` — validation, filtering and transformation.

The matrices here are deliberately tiny and chosen so that every expected
value is known analytically (exact binary fractions, geometric means that are
whole numbers, powers of two for the logarithms), so a subtly wrong
implementation cannot slip through an approximate comparison.
"""

from __future__ import annotations

import math
from collections.abc import Callable

import numpy as np
import pandas as pd
import pytest

from thetaverse.core import SparseThetaData, ThetaData
from thetaverse.core.exceptions import ValidationError
from thetaverse.pp import (
    RAW_LAYER,
    clr,
    drop_empty,
    feature_stats,
    filter_features,
    filter_samples,
    highly_variable_features,
    log_transform,
    normalize_total,
    presence_absence,
    prevalence,
    quality_report,
    rarefy,
    relative_abundance,
    scale_features,
    validate,
)

# --------------------------------------------------------------------------
# fixtures
# --------------------------------------------------------------------------


def _assay(
    rows: list[list[float]],
    obs_names: list[str],
    var_names: list[str],
    **kwargs: object,
) -> ThetaData:
    """Build a ThetaData from a nested list with explicit labels."""
    frame = pd.DataFrame(rows, index=obs_names, columns=var_names, dtype=float)
    return ThetaData(frame, **kwargs)


@pytest.fixture
def filt() -> ThetaData:
    """A 4x5 matrix with hand-chosen prevalence/abundance profiles.

    Per feature:
      f_all   prevalence 1.00, total  10, max   4, detected 4
      f_half  prevalence 0.50, total  10, max   6, detected 2
      f_one   prevalence 0.25, total   9, max   9, detected 1
      f_none  prevalence 0.00, total   0, max   0, detected 0
      f_big   prevalence 0.25, total 100, max 100, detected 1

    Per sample:
      s1 depth   5, 2 features;  s2 depth   8, 2 features
      s3 depth   3, 1 feature;   s4 depth 113, 3 features
    """
    return _assay(
        [
            [1, 4, 0, 0, 0],
            [2, 6, 0, 0, 0],
            [3, 0, 0, 0, 0],
            [4, 0, 9, 0, 100],
        ],
        ["s1", "s2", "s3", "s4"],
        ["f_all", "f_half", "f_one", "f_none", "f_big"],
    )


@pytest.fixture
def ra() -> ThetaData:
    """Totals 4, 0 and 8 — every relative abundance is an exact binary fraction."""
    return _assay(
        [[1, 3, 0], [0, 0, 0], [2, 2, 4]],
        ["s1", "s2", "s3"],
        ["a", "b", "c"],
    )


@pytest.fixture
def positive() -> ThetaData:
    """Strictly positive rows whose geometric means are exactly 2 and 3."""
    return _assay([[1, 2, 4], [3, 3, 3]], ["s1", "s2"], ["a", "b", "c"])


@pytest.fixture
def counts() -> ThetaData:
    """Integer counts with depths 10, 30 and 1."""
    return _assay(
        [[5, 5, 0], [10, 10, 10], [1, 0, 0]],
        ["s1", "s2", "s3"],
        ["a", "b", "c"],
    )


# --------------------------------------------------------------------------
# prevalence / feature_stats
# --------------------------------------------------------------------------


def test_highly_variable_features_ranks_and_records_provenance() -> None:
    data = _assay(
        [[1, 0, 1], [1, 0, 5], [1, 0, 9], [1, 0, 1]],
        ["s1", "s2", "s3", "s4"],
        ["stable", "absent", "variable"],
    )
    result = highly_variable_features(data, n_top_features=1)

    assert result is not data
    assert result.var["highly_variable"].tolist() == [False, False, True]
    assert result.uns["highly_variable"]["n_selected"] == 1
    assert "pp.highly_variable_features" in result.provenance.operations()
    assert data.var.empty


def test_highly_variable_features_sparse_matches_dense_and_can_subset() -> None:
    from scipy import sparse

    dense = _assay(
        [[1, 0, 2], [0, 0, 8], [2, 0, 1]],
        ["s1", "s2", "s3"],
        ["a", "b", "c"],
    )
    sparse_data = SparseThetaData(
        sparse.csr_matrix(dense.X.to_numpy()),
        obs_names=dense.obs_names,
        var_names=dense.var_names,
    )
    dense_result = highly_variable_features(dense, n_top_features=2)
    sparse_result = highly_variable_features(sparse_data, n_top_features=2, subset=True)

    assert sparse_result.shape == (3, 2)
    assert (
        sparse_result.var_names.tolist()
        == dense_result.var_names[dense_result.var["highly_variable"].to_numpy()].tolist()
    )
    assert sparse_result.is_sparse


def test_highly_variable_features_dispersion_rejects_signed_data() -> None:
    data = _assay([[1, -1], [2, -2]], ["s1", "s2"], ["a", "b"])
    with pytest.raises(ValidationError, match="non-negative"):
        highly_variable_features(data, flavor="dispersion")


def test_highly_variable_features_validates_bounds_and_selection() -> None:
    data = _assay([[1, 2], [2, 4]], ["s1", "s2"], ["a", "b"])
    with pytest.raises(ValidationError, match="less than or equal"):
        highly_variable_features(data, min_mean=2, max_mean=1)
    with pytest.raises(ValidationError, match="positive integer"):
        highly_variable_features(data, n_top_features=0)


def test_highly_variable_features_chunked_matches_whole_matrix() -> None:
    data = _assay(
        [[1, 0, 2, 4], [0, 3, 8, 1], [2, 0, 1, 9], [4, 2, 0, 2]],
        ["s1", "s2", "s3", "s4"],
        ["a", "b", "c", "d"],
    )
    whole = highly_variable_features(data, flavor="dispersion", n_top_features=None)
    chunked = highly_variable_features(data, flavor="dispersion", n_top_features=None, chunk_size=2)
    pd.testing.assert_frame_equal(chunked.var, whole.var)
    assert chunked.uns["highly_variable"] == whole.uns["highly_variable"]


@pytest.mark.parametrize("chunk_size", [0, -1, True, 1.5])
def test_featurewise_statistics_reject_invalid_chunk_size(
    filt: ThetaData, chunk_size: object
) -> None:
    with pytest.raises(ValidationError, match="chunk_size"):
        prevalence(filt, chunk_size=chunk_size)
    with pytest.raises(ValidationError, match="chunk_size"):
        feature_stats(filt, chunk_size=chunk_size)
    with pytest.raises(ValidationError, match="chunk_size"):
        filter_features(filt, min_prevalence=0.1, chunk_size=chunk_size)
    with pytest.raises(ValidationError, match="chunk_size"):
        highly_variable_features(filt, chunk_size=chunk_size)
    with pytest.raises(ValidationError, match="chunk_size"):
        filter_samples(filt, min_features=1, chunk_size=chunk_size)  # type: ignore[arg-type]
    with pytest.raises(ValidationError, match="chunk_size"):
        quality_report(filt, chunk_size=chunk_size)  # type: ignore[arg-type]
    with pytest.raises(ValidationError, match="chunk_size"):
        drop_empty(filt, chunk_size=chunk_size)  # type: ignore[arg-type]
    with pytest.raises(ValidationError, match="chunk_size"):
        normalize_total(filt, chunk_size=chunk_size)  # type: ignore[arg-type]
    with pytest.raises(ValidationError, match="chunk_size"):
        relative_abundance(filt, chunk_size=chunk_size)  # type: ignore[arg-type]
    with pytest.raises(ValidationError, match="chunk_size"):
        log_transform(filt, chunk_size=chunk_size)  # type: ignore[arg-type]
    with pytest.raises(ValidationError, match="chunk_size"):
        scale_features(filt, chunk_size=chunk_size)  # type: ignore[arg-type]


def test_prevalence_is_fraction_of_samples_detected(filt: ThetaData) -> None:
    """prevalence divides the per-feature detection count by n_obs."""
    result = prevalence(filt)
    expected = pd.Series(
        [1.0, 0.5, 0.25, 0.0, 0.25],
        index=filt.var_names,
        name="prevalence",
    )
    pd.testing.assert_series_equal(result, expected)


def test_featurewise_statistics_chunked_matches_whole_matrix(filt: ThetaData) -> None:
    pd.testing.assert_series_equal(prevalence(filt), prevalence(filt, chunk_size=2))
    pd.testing.assert_frame_equal(feature_stats(filt), feature_stats(filt, chunk_size=2))
    whole = filter_features(
        filt,
        min_prevalence=0.25,
        min_abundance=4,
        min_total_abundance=9,
        min_samples=1,
    )
    chunked = filter_features(
        filt,
        min_prevalence=0.25,
        min_abundance=4,
        min_total_abundance=9,
        min_samples=1,
        chunk_size=2,
    )
    assert chunked.var_names.tolist() == whole.var_names.tolist()


def test_prevalence_detection_is_strictly_greater_than(filt: ThetaData) -> None:
    """A value equal to `detection` counts as absent, not present."""
    # f_all holds 1,2,3,4: with detection=2 only the 3 and the 4 count.
    result = prevalence(filt, detection=2.0)
    assert result["f_all"] == 0.5
    # f_half holds 4 and 6, both strictly above 2.
    assert result["f_half"] == 0.5
    # f_one's single value is 9 > 2.
    assert result["f_one"] == 0.25


def test_prevalence_reads_the_requested_layer(ra: ThetaData) -> None:
    """Passing layer= measures that layer rather than X."""
    transformed = relative_abundance(ra)
    # In the 'counts' layer s2 is all zero and so is its relative row, but
    # feature 'c' is detected only in s3 either way.
    assert prevalence(transformed, layer=RAW_LAYER)["c"] == pytest.approx(1 / 3)
    assert prevalence(transformed, layer="relative")["c"] == pytest.approx(1 / 3)


def test_feature_stats_columns_and_values(filt: ThetaData) -> None:
    """feature_stats reports prevalence, counts, totals, means and maxima."""
    stats = feature_stats(filt)
    assert list(stats.columns) == [
        "prevalence",
        "n_detected",
        "total_abundance",
        "mean_abundance",
        "max_abundance",
    ]
    assert list(stats.index) == list(filt.var_names)

    assert stats.loc["f_all"].to_dict() == {
        "prevalence": 1.0,
        "n_detected": 4,
        "total_abundance": 10.0,
        "mean_abundance": 2.5,
        "max_abundance": 4.0,
    }
    assert stats.loc["f_none"].to_dict() == {
        "prevalence": 0.0,
        "n_detected": 0,
        "total_abundance": 0.0,
        "mean_abundance": 0.0,
        "max_abundance": 0.0,
    }
    assert stats.loc["f_big", "total_abundance"] == 100.0
    assert stats.loc["f_big", "mean_abundance"] == 25.0


def test_feature_stats_mean_is_over_all_samples_not_detected_ones(
    filt: ThetaData,
) -> None:
    """mean_abundance divides by n_obs, not by the number of detections."""
    # f_one is 9 in a single sample out of four: 9/4, not 9/1.
    assert feature_stats(filt).loc["f_one", "mean_abundance"] == 2.25


# --------------------------------------------------------------------------
# filter_features
# --------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("threshold", "expected"),
    [
        (0.0, ["f_all", "f_half", "f_one", "f_none", "f_big"]),
        (0.25, ["f_all", "f_half", "f_one", "f_big"]),
        (0.5, ["f_all", "f_half"]),
        (0.75, ["f_all"]),
        (1.0, ["f_all"]),
    ],
)
def test_filter_features_min_prevalence(
    filt: ThetaData, threshold: float, expected: list[str]
) -> None:
    """min_prevalence keeps features detected in at least that fraction."""
    assert filter_features(filt, min_prevalence=threshold).var_names.tolist() == expected


@pytest.mark.parametrize(
    ("threshold", "expected"),
    [
        (4.0, ["f_all", "f_half", "f_one", "f_big"]),
        (6.0, ["f_half", "f_one", "f_big"]),
        (9.0, ["f_one", "f_big"]),
        (100.0, ["f_big"]),
    ],
)
def test_filter_features_min_abundance(
    filt: ThetaData, threshold: float, expected: list[str]
) -> None:
    """min_abundance is a threshold on the feature's single largest value."""
    assert filter_features(filt, min_abundance=threshold).var_names.tolist() == expected


@pytest.mark.parametrize(
    ("threshold", "expected"),
    [
        (9.0, ["f_all", "f_half", "f_one", "f_big"]),
        (10.0, ["f_all", "f_half", "f_big"]),
        (11.0, ["f_big"]),
    ],
)
def test_filter_features_min_total_abundance(
    filt: ThetaData, threshold: float, expected: list[str]
) -> None:
    """min_total_abundance is a threshold on the column sum."""
    assert filter_features(filt, min_total_abundance=threshold).var_names.tolist() == expected


@pytest.mark.parametrize(
    ("threshold", "expected"),
    [
        (1, ["f_all", "f_half", "f_one", "f_big"]),
        (2, ["f_all", "f_half"]),
        (4, ["f_all"]),
    ],
)
def test_filter_features_min_samples(filt: ThetaData, threshold: int, expected: list[str]) -> None:
    """min_samples is the absolute-count counterpart of min_prevalence."""
    assert filter_features(filt, min_samples=threshold).var_names.tolist() == expected


def test_filter_features_criteria_combine_conjunctively(filt: ThetaData) -> None:
    """Every supplied threshold must hold, so criteria intersect."""
    # prevalence >= 0.5  -> {f_all, f_half}
    # max        >= 6    -> {f_half, f_one, f_big}
    result = filter_features(filt, min_prevalence=0.5, min_abundance=6.0)
    assert result.var_names.tolist() == ["f_half"]


def test_filter_features_keep_overrides_every_threshold(filt: ThetaData) -> None:
    """A name in keep= survives even with zero prevalence and zero abundance."""
    result = filter_features(filt, min_prevalence=1.0, keep=["f_none", "f_big"])
    assert result.var_names.tolist() == ["f_all", "f_none", "f_big"]
    # The rescued column keeps its original (all-zero) values.
    assert result.X["f_none"].tolist() == [0.0, 0.0, 0.0, 0.0]


def test_filter_features_keep_ignores_unknown_names(filt: ThetaData) -> None:
    """Names in keep= that are not features are silently ignored."""
    result = filter_features(filt, min_prevalence=1.0, keep=["not_a_feature"])
    assert result.var_names.tolist() == ["f_all"]


def test_filter_features_keep_alone_can_rescue_an_empty_result(
    filt: ThetaData,
) -> None:
    """keep= is applied before the empty-result check, so it prevents the error."""
    result = filter_features(filt, min_total_abundance=1e9, keep=["f_all"])
    assert result.var_names.tolist() == ["f_all"]


def test_filter_features_removing_everything_raises(filt: ThetaData) -> None:
    """Filtering away every feature is an error, not an empty tdata."""
    with pytest.raises(ValidationError, match="removed every feature"):
        filter_features(filt, min_total_abundance=1e9)


@pytest.mark.parametrize("bad", [-0.1, 1.5, -1.0, 2.0])
def test_filter_features_min_prevalence_out_of_range_raises(filt: ThetaData, bad: float) -> None:
    """min_prevalence is a fraction, so values outside [0, 1] are rejected."""
    with pytest.raises(ValidationError, match=r"min_prevalence must be in \[0, 1\]"):
        filter_features(filt, min_prevalence=bad)


def test_filter_features_leaves_the_source_assay_untouched(filt: ThetaData) -> None:
    """Filtering is non-destructive: the input keeps its shape and provenance."""
    before_shape = filt.shape
    before_prov = len(filt.provenance)
    filter_features(filt, min_prevalence=1.0)
    assert filt.shape == before_shape
    assert len(filt.provenance) == before_prov


def test_filter_features_copy_false_still_returns_a_new_object(
    filt: ThetaData,
) -> None:
    """copy=False is documented as API sugar; the result is always new."""
    result = filter_features(filt, min_prevalence=1.0, copy=False)
    assert result is not filt
    assert filt.n_vars == 5


def test_filter_features_carries_var_metadata_across(filt: ThetaData) -> None:
    """Feature annotations are subset alongside the matrix columns."""
    filt.var = pd.DataFrame({"kingdom": list("abcde")}, index=filt.var_names.tolist())
    result = filter_features(filt, min_prevalence=0.5)
    assert result.var["kingdom"].tolist() == ["a", "b"]


def test_filter_features_provenance_records_the_operation(filt: ThetaData) -> None:
    """The result documents which thresholds produced it."""
    result = filter_features(filt, min_prevalence=0.5, detection=0.0)
    assert result.provenance.operations() == ["pp.filter_features"]
    record = result.provenance[-1]
    assert record.parameters["min_prevalence"] == 0.5
    assert record.notes is not None and "kept 2/5" in record.notes


# --------------------------------------------------------------------------
# filter_samples
# --------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("kwargs", "expected"),
    [
        ({"min_depth": 5.0}, ["s1", "s2", "s4"]),
        ({"min_depth": 8.0}, ["s2", "s4"]),
        ({"max_depth": 8.0}, ["s1", "s2", "s3"]),
        ({"min_depth": 5.0, "max_depth": 8.0}, ["s1", "s2"]),
        ({"min_features": 2}, ["s1", "s2", "s4"]),
        ({"min_features": 3}, ["s4"]),
        ({"min_depth": 5.0, "min_features": 3}, ["s4"]),
    ],
)
def test_filter_samples_thresholds(
    filt: ThetaData, kwargs: dict[str, float], expected: list[str]
) -> None:
    """Depth and richness thresholds select the expected samples."""
    assert filter_samples(filt, **kwargs).obs_names.tolist() == expected


def test_filter_samples_bounds_are_inclusive(filt: ThetaData) -> None:
    """A sample sitting exactly on min_depth or max_depth is kept."""
    # s1 has depth exactly 5, s2 exactly 8.
    assert filter_samples(filt, min_depth=5.0, max_depth=5.0).obs_names.tolist() == ["s1"]
    assert filter_samples(filt, min_depth=8.0, max_depth=8.0).obs_names.tolist() == ["s2"]


def test_filter_samples_keep_overrides_thresholds(filt: ThetaData) -> None:
    """keep= rescues a sample that fails the depth bound."""
    result = filter_samples(filt, min_depth=100.0, keep=["s3"])
    assert result.obs_names.tolist() == ["s3", "s4"]


def test_filter_samples_removing_everything_raises(filt: ThetaData) -> None:
    """Filtering away every sample is an error."""
    with pytest.raises(ValidationError, match="removed every sample"):
        filter_samples(filt, min_depth=1e9)


def test_filter_samples_carries_obs_metadata_across(filt: ThetaData) -> None:
    """Sample annotations are subset alongside the matrix rows."""
    filt.obs = pd.DataFrame({"group": list("wxyz")}, index=filt.obs_names.tolist())
    result = filter_samples(filt, min_depth=5.0)
    assert result.obs["group"].tolist() == ["w", "x", "z"]


def test_filter_samples_provenance_records_the_operation(filt: ThetaData) -> None:
    """The result names pp.filter_samples and the thresholds used."""
    result = filter_samples(filt, min_depth=5.0)
    assert result.provenance.operations() == ["pp.filter_samples"]
    assert result.provenance[-1].parameters["min_depth"] == 5.0


def test_filter_samples_feature_chunked_matches_whole_matrix(filt: ThetaData) -> None:
    """Feature-window sample QC preserves every threshold and label."""
    whole = filter_samples(
        filt,
        min_depth=5.0,
        max_depth=113.0,
        min_features=2,
        detection=1.0,
        keep=["s3"],
    )
    chunked = filter_samples(
        filt,
        min_depth=5.0,
        max_depth=113.0,
        min_features=2,
        detection=1.0,
        keep=["s3"],
        chunk_size=2,
    )
    assert chunked.obs_names.tolist() == whole.obs_names.tolist()
    pd.testing.assert_frame_equal(chunked.X, whole.X)
    assert chunked.provenance[-1].parameters["chunk_size"] == 2


# --------------------------------------------------------------------------
# relative_abundance
# --------------------------------------------------------------------------


def test_relative_abundance_exact_values_and_rows_sum_to_one(ra: ThetaData) -> None:
    """Each non-empty row is divided by its own total and so sums to 1."""
    result = relative_abundance(ra)
    assert result.X.loc["s1"].tolist() == [0.25, 0.75, 0.0]
    assert result.X.loc["s3"].tolist() == [0.25, 0.25, 0.5]
    non_empty = result.X.drop(index="s2")
    np.testing.assert_allclose(non_empty.sum(axis=1).to_numpy(), 1.0, atol=1e-12)


@pytest.mark.parametrize("percent", [False, True])
def test_relative_abundance_feature_chunked_matches_whole_matrix(
    ra: ThetaData, percent: bool
) -> None:
    """Feature-window closure preserves values, raw layer and zero rows."""
    whole = relative_abundance(ra, percent=percent, out_layer="rel")
    chunked = relative_abundance(ra, percent=percent, out_layer="rel", chunk_size=2)
    pd.testing.assert_frame_equal(chunked.X, whole.X)
    pd.testing.assert_frame_equal(chunked.layers[RAW_LAYER], whole.layers[RAW_LAYER])
    assert chunked.provenance[-1].parameters["chunk_size"] == 2


def test_normalize_total_feature_chunked_matches_whole_matrix(ra: ThetaData) -> None:
    """Feature-window normalization preserves values, layers and size factors."""
    whole = normalize_total(ra, target_sum=10.0, key_added="size_factor")
    chunked = normalize_total(ra, target_sum=10.0, key_added="size_factor", chunk_size=2)
    pd.testing.assert_frame_equal(chunked.X, whole.X)
    pd.testing.assert_frame_equal(chunked.layers[RAW_LAYER], whole.layers[RAW_LAYER])
    pd.testing.assert_series_equal(
        chunked.obs["size_factor"], whole.obs["size_factor"], check_names=True
    )
    assert chunked.provenance[-1].parameters["chunk_size"] == 2


def test_normalize_total_auto_target_and_layer_are_chunked(ra: ThetaData) -> None:
    """The median-positive target and an explicitly selected layer use the same path."""
    source = relative_abundance(ra, out_layer="relative")
    whole = normalize_total(source, layer="counts", key_added="sf")
    chunked = normalize_total(source, layer="counts", key_added="sf", chunk_size=1)
    pd.testing.assert_frame_equal(chunked.X, whole.X)
    pd.testing.assert_series_equal(chunked.obs["sf"], whole.obs["sf"])


def test_relative_abundance_percent_rows_sum_to_hundred(ra: ThetaData) -> None:
    """percent=True scales to 100 instead of 1."""
    result = relative_abundance(ra, percent=True)
    assert result.X.loc["s1"].tolist() == [25.0, 75.0, 0.0]
    non_empty = result.X.drop(index="s2")
    np.testing.assert_allclose(non_empty.sum(axis=1).to_numpy(), 100.0, atol=1e-12)


@pytest.mark.parametrize("percent", [False, True])
def test_relative_abundance_zero_total_sample_stays_zero(ra: ThetaData, percent: bool) -> None:
    """A sample with no reads must stay all-zero rather than become NaN."""
    result = relative_abundance(ra, percent=percent)
    empty_row = result.X.loc["s2"]
    assert not empty_row.isna().any()
    assert empty_row.tolist() == [0.0, 0.0, 0.0]


def test_relative_abundance_preserves_raw_matrix_in_counts_layer(
    ra: ThetaData,
) -> None:
    """The untransformed matrix stays reachable through the 'counts' layer."""
    original = ra.X.copy()
    result = relative_abundance(ra)
    assert RAW_LAYER in result.layers
    pd.testing.assert_frame_equal(result.layers[RAW_LAYER], original)


def test_relative_abundance_x_points_at_the_transform(ra: ThetaData) -> None:
    """X and layers[out_layer] hold the same relative abundances."""
    result = relative_abundance(ra, out_layer="rel")
    assert "rel" in result.layers
    pd.testing.assert_frame_equal(result.X, result.layers["rel"])
    assert not result.X.equals(result.layers[RAW_LAYER])


def test_relative_abundance_does_not_overwrite_an_existing_counts_layer(
    ra: ThetaData,
) -> None:
    """A second transform must not clobber the originally preserved counts."""
    once = relative_abundance(ra)
    raw = once.layers[RAW_LAYER].copy()
    twice = relative_abundance(once, out_layer="rel2")
    pd.testing.assert_frame_equal(twice.layers[RAW_LAYER], raw)


def test_relative_abundance_copy_true_leaves_the_source_untouched(
    ra: ThetaData,
) -> None:
    """The default copy=True must not mutate the input tdata."""
    original = ra.X.copy()
    result = relative_abundance(ra)
    assert result is not ra
    pd.testing.assert_frame_equal(ra.X, original)
    assert RAW_LAYER not in ra.layers


def test_relative_abundance_copy_false_mutates_in_place(ra: ThetaData) -> None:
    """copy=False transforms the given tdata and returns that same object."""
    result = relative_abundance(ra, copy=False)
    assert result is ra
    assert ra.X.loc["s1"].tolist() == [0.25, 0.75, 0.0]
    assert RAW_LAYER in ra.layers


def test_relative_abundance_provenance_records_the_operation(ra: ThetaData) -> None:
    """The transform is logged with its parameters."""
    result = relative_abundance(ra, percent=True, out_layer="rel")
    assert result.provenance.operations() == ["pp.relative_abundance"]
    record = result.provenance[-1]
    assert record.parameters["percent"] is True
    assert record.parameters["out_layer"] == "rel"
    # s2 is empty, so that fact is annotated.
    assert record.notes is not None and "1 empty sample" in record.notes


# --------------------------------------------------------------------------
# clr
# --------------------------------------------------------------------------


def test_clr_matches_hand_computed_log_ratio(positive: ThetaData) -> None:
    """CLR is log(x) minus the row mean of log(x), to machine precision."""
    result = clr(positive, pseudocount=0)
    raw = positive.X.to_numpy(dtype=float)
    logs = np.log(raw)
    expected = logs - logs.mean(axis=1, keepdims=True)
    np.testing.assert_allclose(result.X.to_numpy(), expected, atol=1e-9)


def test_clr_analytic_values_for_a_geometric_mean_of_two(positive: ThetaData) -> None:
    """[1, 2, 4] has geometric mean 2, so its CLR is [-ln2, 0, ln2]."""
    result = clr(positive, pseudocount=0)
    np.testing.assert_allclose(
        result.X.loc["s1"].to_numpy(),
        [-math.log(2.0), 0.0, math.log(2.0)],
        atol=1e-12,
    )
    # A constant row carries no relative information at all.
    np.testing.assert_allclose(result.X.loc["s2"].to_numpy(), [0.0, 0.0, 0.0], atol=1e-12)


def test_clr_rows_sum_to_zero(positive: ThetaData) -> None:
    """Subtracting the row mean of the logs forces every row to sum to 0."""
    result = clr(positive, pseudocount=0)
    np.testing.assert_allclose(result.X.sum(axis=1).to_numpy(), 0.0, atol=1e-12)


def test_clr_rows_sum_to_zero_with_zeros_and_auto_pseudocount() -> None:
    """The zero-sum property survives the pseudocount on sparse data."""
    tdata = _assay([[0, 1, 9], [4, 0, 0]], ["s1", "s2"], ["a", "b", "c"])
    result = clr(tdata)
    np.testing.assert_allclose(result.X.sum(axis=1).to_numpy(), 0.0, atol=1e-12)


@pytest.mark.parametrize(
    ("rows", "expected_offset"),
    [
        ([[0.0, 0.5, 2.0], [1.0, 2.0, 3.0]], 0.25),
        ([[0.0, 4.0], [8.0, 6.0]], 2.0),
        ([[0.0, 1.0], [0.0, 7.0]], 0.5),
    ],
)
def test_clr_auto_pseudocount_is_half_the_smallest_positive_value(
    rows: list[list[float]], expected_offset: float
) -> None:
    """'auto' picks min(x > 0) / 2, keeping the added mass below anything observed."""
    tdata = _assay(rows, ["s1", "s2"], [f"f{i}" for i in range(len(rows[0]))])
    result = clr(tdata, pseudocount="auto")
    assert result.provenance[-1].parameters["pseudocount"] == pytest.approx(expected_offset)
    # And the values really are those of log(x + offset), centred.
    logs = np.log(tdata.X.to_numpy(dtype=float) + expected_offset)
    expected = logs - logs.mean(axis=1, keepdims=True)
    np.testing.assert_allclose(result.X.to_numpy(), expected, atol=1e-9)


def test_clr_auto_pseudocount_on_an_all_zero_matrix_falls_back() -> None:
    """With no positive value at all, 'auto' uses a small fixed offset."""
    tdata = _assay([[0.0, 0.0], [0.0, 0.0]], ["s1", "s2"], ["a", "b"])
    result = clr(tdata)
    assert result.provenance[-1].parameters["pseudocount"] == pytest.approx(1e-6)
    # Every value is the same, so every CLR value is zero.
    np.testing.assert_allclose(result.X.to_numpy(), 0.0, atol=1e-12)


def test_clr_rejects_negative_input() -> None:
    """Negative values mean the data was already transformed; refuse them."""
    tdata = _assay([[-1.0, 2.0], [1.0, 1.0]], ["s1", "s2"], ["a", "b"])
    with pytest.raises(ValidationError, match="requires non-negative input"):
        clr(tdata)


def test_clr_rejects_double_transformation(positive: ThetaData) -> None:
    """Running CLR on CLR output raises rather than producing nonsense."""
    once = clr(positive, pseudocount=0)
    with pytest.raises(ValidationError, match="already been transformed"):
        clr(once)


def test_clr_rejects_negative_pseudocount(positive: ThetaData) -> None:
    """An explicit negative pseudocount is a caller error."""
    with pytest.raises(ValidationError, match="pseudocount must be non-negative"):
        clr(positive, pseudocount=-1.0)


@pytest.mark.parametrize("pseudocount", ["auto", 0.25])
def test_clr_feature_chunked_matches_whole_matrix(
    pseudocount: float | str,
) -> None:
    """Feature-window CLR preserves auto and explicit pseudocount results."""
    tdata = _assay(
        [[0.0, 0.5, 2.0, 4.0], [1.0, 2.0, 3.0, 5.0]],
        ["s1", "s2"],
        ["a", "b", "c", "d"],
    )
    whole = clr(tdata, pseudocount=pseudocount, out_layer="clr_values")
    chunked = clr(tdata, pseudocount=pseudocount, out_layer="clr_values", chunk_size=2)
    pd.testing.assert_frame_equal(chunked.X, whole.X)
    pd.testing.assert_frame_equal(chunked.layers[RAW_LAYER], whole.layers[RAW_LAYER])
    assert chunked.provenance[-1].parameters["chunk_size"] == 2


def test_clr_feature_chunked_rejects_invalid_chunk_size(positive: ThetaData) -> None:
    """CLR validates feature-window sizes before copying the input."""
    with pytest.raises(ValidationError, match="chunk_size must be a positive integer"):
        clr(positive, pseudocount=0.0, chunk_size=0)


def test_clr_rejects_zeros_left_after_the_pseudocount() -> None:
    """pseudocount=0 on sparse data cannot be log-transformed."""
    tdata = _assay([[0.0, 2.0], [1.0, 1.0]], ["s1", "s2"], ["a", "b"])
    with pytest.raises(ValidationError, match="requires strictly positive values"):
        clr(tdata, pseudocount=0)


def test_clr_preserves_raw_and_records_provenance(positive: ThetaData) -> None:
    """CLR stashes the input in 'counts' and logs pp.clr with its offset."""
    original = positive.X.copy()
    result = clr(positive, pseudocount=0)
    pd.testing.assert_frame_equal(result.layers[RAW_LAYER], original)
    pd.testing.assert_frame_equal(result.X, result.layers["clr"])
    assert result.provenance.operations() == ["pp.clr"]
    assert result.provenance[-1].parameters["pseudocount"] == 0.0


def test_clr_copy_false_mutates_in_place(positive: ThetaData) -> None:
    """copy=False writes the transform back into the given tdata."""
    result = clr(positive, pseudocount=0, copy=False)
    assert result is positive
    np.testing.assert_allclose(positive.X.sum(axis=1).to_numpy(), 0.0, atol=1e-12)


# --------------------------------------------------------------------------
# log_transform
# --------------------------------------------------------------------------


def test_log_transform_natural_log_of_x_plus_one() -> None:
    """The default is ln(x + 1), which maps zero to exactly zero."""
    tdata = _assay([[0.0, 3.0], [7.0, 1.0]], ["s1", "s2"], ["a", "b"])
    result = log_transform(tdata)
    expected = np.log(np.array([[1.0, 4.0], [8.0, 2.0]]))
    np.testing.assert_allclose(result.X.to_numpy(), expected, atol=1e-12)
    assert result.X.loc["s1", "a"] == 0.0


def test_log_transform_base_two_gives_exact_integers() -> None:
    """base=2 on x+1 in {1,2,4,8} yields exactly 0, 1, 2 and 3."""
    tdata = _assay([[0.0, 3.0], [7.0, 1.0]], ["s1", "s2"], ["a", "b"])
    result = log_transform(tdata, base=2)
    np.testing.assert_allclose(result.X.to_numpy(), np.array([[0.0, 2.0], [3.0, 1.0]]), atol=1e-12)


def test_log_transform_respects_a_custom_pseudocount() -> None:
    """The pseudocount shifts the input before the logarithm."""
    tdata = _assay([[1.0, 3.0]], ["s1"], ["a", "b"])
    result = log_transform(tdata, pseudocount=1.0, base=2)
    np.testing.assert_allclose(result.X.to_numpy(), [[1.0, 2.0]], atol=1e-12)


def test_log_transform_rejects_non_positive_input_after_the_shift() -> None:
    """pseudocount=0 with a zero present cannot be logged."""
    tdata = _assay([[0.0, 2.0]], ["s1"], ["a", "b"])
    with pytest.raises(ValidationError, match="needs positive values"):
        log_transform(tdata, pseudocount=0.0)


def test_log_transform_preserves_raw_and_records_provenance() -> None:
    """The pre-log matrix stays in 'counts' and pp.log_transform is logged."""
    tdata = _assay([[0.0, 3.0]], ["s1"], ["a", "b"])
    original = tdata.X.copy()
    result = log_transform(tdata, base=2)
    pd.testing.assert_frame_equal(result.layers[RAW_LAYER], original)
    pd.testing.assert_frame_equal(result.X, result.layers["log1p"])
    assert result.provenance.operations() == ["pp.log_transform"]
    assert result.provenance[-1].parameters["base"] == 2


@pytest.mark.parametrize("pseudocount", [1.0, 2.0])
def test_log_transform_feature_chunked_matches_whole_matrix(
    pseudocount: float,
) -> None:
    """Feature-window log transforms preserve values, labels and provenance."""
    tdata = _assay(
        [[0.0, 3.0, 7.0], [1.0, 4.0, 0.0]],
        ["s1", "s2"],
        ["a", "b", "c"],
    )
    whole = log_transform(tdata, pseudocount=pseudocount, base=2, out_layer="logged")
    chunked = log_transform(
        tdata, pseudocount=pseudocount, base=2, out_layer="logged", chunk_size=2
    )
    pd.testing.assert_frame_equal(chunked.X, whole.X)
    pd.testing.assert_frame_equal(chunked.layers[RAW_LAYER], whole.layers[RAW_LAYER])
    assert chunked.provenance[-1].parameters["chunk_size"] == 2


# --------------------------------------------------------------------------
# scale_features
# --------------------------------------------------------------------------


@pytest.fixture
def scaling() -> ThetaData:
    """Two samples, so each varying feature z-scores to exactly -1 and +1."""
    return _assay(
        [[0.0, 7.0, 1.0], [2.0, 7.0, 5.0]],
        ["s1", "s2"],
        ["varies", "const", "varies_wide"],
    )


def test_scale_features_z_scores_each_feature(scaling: ThetaData) -> None:
    """With population sd, a two-sample feature becomes exactly [-1, +1]."""
    result = scale_features(scaling)
    assert result.X["varies"].tolist() == [-1.0, 1.0]
    assert result.X["varies_wide"].tolist() == [-1.0, 1.0]


def test_scale_features_zero_variance_feature_stays_zero_not_nan(
    scaling: ThetaData,
) -> None:
    """A constant feature must not become NaN through division by zero sd."""
    result = scale_features(scaling)
    column = result.X["const"]
    assert not column.isna().any()
    assert column.tolist() == [0.0, 0.0]


def test_scale_features_output_is_centred_and_unit_variance(scaling: ThetaData) -> None:
    """Every non-constant feature ends with mean 0 and population sd 1."""
    result = scale_features(scaling)
    np.testing.assert_allclose(result.X.mean(axis=0).to_numpy(), 0.0, atol=1e-12)
    varying = result.X[["varies", "varies_wide"]]
    np.testing.assert_allclose(varying.std(axis=0, ddof=0).to_numpy(), 1.0, atol=1e-12)


def test_scale_features_center_only_subtracts_the_mean(scaling: ThetaData) -> None:
    """unit_variance=False leaves the original scale intact."""
    result = scale_features(scaling, unit_variance=False)
    assert result.X["varies"].tolist() == [-1.0, 1.0]
    assert result.X["varies_wide"].tolist() == [-2.0, 2.0]
    assert result.X["const"].tolist() == [0.0, 0.0]


def test_scale_features_preserves_raw_and_records_provenance(
    scaling: ThetaData,
) -> None:
    """The unscaled matrix stays in 'counts' and pp.scale_features is logged."""
    original = scaling.X.copy()
    result = scale_features(scaling)
    pd.testing.assert_frame_equal(result.layers[RAW_LAYER], original)
    pd.testing.assert_frame_equal(result.X, result.layers["scaled"])
    assert result.provenance.operations() == ["pp.scale_features"]
    assert result.provenance[-1].parameters["center"] is True


@pytest.mark.parametrize("center", [False, True])
@pytest.mark.parametrize("unit_variance", [False, True])
def test_scale_features_feature_chunked_matches_whole_matrix(
    scaling: ThetaData, center: bool, unit_variance: bool
) -> None:
    """Feature-window scaling preserves the dense numerical contract."""
    whole = scale_features(scaling, center=center, unit_variance=unit_variance)
    chunked = scale_features(scaling, center=center, unit_variance=unit_variance, chunk_size=2)
    pd.testing.assert_frame_equal(chunked.X, whole.X)
    pd.testing.assert_frame_equal(chunked.layers[RAW_LAYER], whole.layers[RAW_LAYER])
    assert chunked.provenance[-1].parameters["chunk_size"] == 2


# --------------------------------------------------------------------------
# rarefy
# --------------------------------------------------------------------------


def test_rarefy_every_kept_row_sums_to_the_target_depth(counts: ThetaData) -> None:
    """Rarefaction equalises depth across the surviving samples."""
    result = rarefy(counts, depth=10, seed=0)
    assert result.X.sum(axis=1).tolist() == [10.0] * result.n_obs
    assert result.n_obs == 2  # s3 has only 1 read and is dropped


def test_presence_absence_binarises_values_and_preserves_counts(counts: ThetaData) -> None:
    """Presence conversion is explicit while the source counts stay reachable."""
    result = presence_absence(counts)
    assert result.X.values.tolist() == [[1.0, 1.0, 0.0], [1.0, 1.0, 1.0], [1.0, 0.0, 0.0]]
    pd.testing.assert_frame_equal(result.layers[RAW_LAYER], counts.X)
    assert result.provenance[-1].operation == "pp.presence_absence"


def test_presence_absence_honours_detection_threshold_and_sparse_storage() -> None:
    from scipy import sparse

    source = SparseThetaData(
        sparse.csr_matrix([[0.1, 2.0, 0.0], [3.0, 0.0, 1.0]]),
        obs_names=["s1", "s2"],
        var_names=["a", "b", "c"],
    )
    result = presence_absence(source, detection=1.0)
    assert isinstance(result, SparseThetaData)
    np.testing.assert_array_equal(result.to_scipy().toarray(), [[0, 1, 0], [1, 0, 0]])


@pytest.mark.parametrize("bad_detection", [-1.0, float("nan"), True, "0"])
def test_presence_absence_rejects_invalid_detection_threshold(
    counts: ThetaData, bad_detection: object
) -> None:
    with pytest.raises(ValidationError, match="detection must be a finite non-negative number"):
        presence_absence(counts, detection=bad_detection)  # type: ignore[arg-type]


def test_presence_absence_rejects_negative_and_nonfinite_values() -> None:
    negative = _assay([[-1.0, 2.0]], ["s1"], ["a", "b"])
    with pytest.raises(ValidationError, match="non-negative matrix"):
        presence_absence(negative)
    missing = _assay([[np.nan, 2.0]], ["s1"], ["a", "b"])
    with pytest.raises(ValidationError, match="finite matrix"):
        presence_absence(missing)


def test_rarefy_depth_min_uses_the_shallowest_sample(counts: ThetaData) -> None:
    """depth='min' keeps every sample, all rarefied to the smallest total."""
    result = rarefy(counts, depth="min", seed=0)
    assert result.n_obs == 3
    assert result.X.sum(axis=1).tolist() == [1.0, 1.0, 1.0]
    assert result.provenance[-1].parameters["depth"] == 1


def test_rarefy_is_deterministic_under_a_fixed_seed(counts: ThetaData) -> None:
    """The same seed reproduces the same draw exactly."""
    first = rarefy(counts, depth=10, seed=12345)
    second = rarefy(counts, depth=10, seed=12345)
    pd.testing.assert_frame_equal(first.X, second.X)


def test_rarefy_observation_chunked_matches_whole_table(counts: ThetaData) -> None:
    """Observation windows preserve draws, labels and the shallow-row policy."""
    whole = rarefy(counts, depth=10, seed=12345)
    chunked = rarefy(counts, depth=10, seed=12345, chunk_size=1)

    pd.testing.assert_frame_equal(chunked.X, whole.X)
    pd.testing.assert_frame_equal(chunked.layers[RAW_LAYER], whole.layers[RAW_LAYER])
    assert chunked.obs_names.tolist() == whole.obs_names.tolist()
    record = next(r for r in chunked.provenance if r.operation == "pp.rarefy")
    assert record.parameters["chunk_size"] == 1


@pytest.mark.parametrize("chunk_size", [0, -1, True, 1.5])
def test_rarefy_rejects_invalid_chunk_size(counts: ThetaData, chunk_size: object) -> None:
    with pytest.raises(ValidationError, match="chunk_size must be a positive integer"):
        rarefy(counts, depth=10, chunk_size=chunk_size)  # type: ignore[arg-type]


def test_rarefy_chunked_dense_backed_roundtrip(tmp_path) -> None:
    """The bounded path reads a dense mmap-backed table by sample windows."""
    from thetaverse.io import load_tdata, save_tdata

    source = _assay(
        [[5, 5, 0], [10, 10, 10], [1, 0, 0]],
        ["s1", "s2", "s3"],
        ["a", "b", "c"],
    )
    backed = load_tdata(save_tdata(source, tmp_path / "backed", backed=True), backed=True)
    try:
        result = rarefy(backed, depth=10, seed=0, chunk_size=1)
        assert result.obs_names.tolist() == ["s1", "s2"]
        assert result.X.sum(axis=1).tolist() == [10.0, 10.0]
    finally:
        backed.close()


def test_rarefy_with_replacement_is_reproducible_and_hits_depth(
    counts: ThetaData,
) -> None:
    """Multinomial rarefaction is deterministic and reaches the requested depth."""
    first = rarefy(counts, depth=10, with_replacement=True, seed=12345)
    second = rarefy(counts, depth=10, with_replacement=True, seed=12345)
    pd.testing.assert_frame_equal(first.X, second.X)
    assert first.X.sum(axis=1).tolist() == [10.0, 10.0]
    record = next(r for r in first.provenance if r.operation == "pp.rarefy")
    assert record.parameters["with_replacement"] is True


def test_rarefy_with_replacement_can_exceed_original_feature_count() -> None:
    """Replacement draws may revisit a feature more often than it was observed."""
    source = _assay([[10.0, 10.0]], ["s1"], ["a", "b"])
    result = rarefy(source, depth=20, with_replacement=True, seed=7)
    assert result.X.loc["s1", "a"] > 10.0
    assert result.X.sum(axis=1).loc["s1"] == 20.0


def test_rarefy_rejects_non_boolean_replacement_flag(counts: ThetaData) -> None:
    """The replacement mode is an explicit boolean contract."""
    with pytest.raises(ValidationError, match="with_replacement must be a boolean"):
        rarefy(counts, depth=10, with_replacement="yes")  # type: ignore[arg-type]


def test_rarefy_different_seeds_can_give_different_draws(counts: ThetaData) -> None:
    """The subsampling really is random, not a deterministic rounding."""
    draws = {tuple(rarefy(counts, depth=10, seed=s).X.loc["s2"].tolist()) for s in range(30)}
    assert len(draws) > 1


def test_rarefy_never_draws_more_of_a_feature_than_was_present(
    counts: ThetaData,
) -> None:
    """Sampling is without replacement, so counts can only shrink."""
    result = rarefy(counts, depth=10, seed=3)
    original = counts.X.loc[result.obs_names]
    assert (result.X.to_numpy() <= original.to_numpy()).all()
    assert (result.X.to_numpy() >= 0).all()


def test_rarefy_leaves_a_sample_at_exactly_the_depth_unchanged(
    counts: ThetaData,
) -> None:
    """s1 already has exactly 10 reads, so its composition cannot change."""
    result = rarefy(counts, depth=10, seed=7)
    assert result.X.loc["s1"].tolist() == [5.0, 5.0, 0.0]


def test_rarefy_drop_shallow_true_removes_under_depth_samples(
    counts: ThetaData,
) -> None:
    """By default samples that cannot reach the depth are dropped."""
    result = rarefy(counts, depth=10, seed=0, drop_shallow=True)
    assert result.obs_names.tolist() == ["s1", "s2"]


def test_rarefy_drop_shallow_false_keeps_them_unchanged(counts: ThetaData) -> None:
    """drop_shallow=False retains shallow samples with their original counts."""
    result = rarefy(counts, depth=10, seed=0, drop_shallow=False)
    assert result.obs_names.tolist() == ["s1", "s2", "s3"]
    # s3 is untouched, so depth is deliberately left unequal.
    assert result.X.loc["s3"].tolist() == [1.0, 0.0, 0.0]
    assert result.X.sum(axis=1).loc["s3"] == 1.0


def test_rarefy_rejects_fractional_input(ra: ThetaData) -> None:
    """Rarefying a normalised matrix is a category error and must raise."""
    relative = relative_abundance(ra)
    with pytest.raises(ValidationError, match="requires integer counts"):
        rarefy(relative, depth=1)


def test_rarefy_accepts_whole_numbers_stored_as_floats(counts: ThetaData) -> None:
    """Float dtype is fine as long as the values are integral."""
    assert counts.X.to_numpy().dtype.kind == "f"
    result = rarefy(counts, depth=10, seed=0)
    assert result.X.sum(axis=1).tolist() == [10.0, 10.0]


def test_rarefy_rejects_negative_counts() -> None:
    """Negative values are not counts."""
    tdata = _assay([[-1.0, 5.0], [3.0, 3.0]], ["s1", "s2"], ["a", "b"])
    with pytest.raises(ValidationError, match="non-negative counts"):
        rarefy(tdata, depth=2)


def test_rarefy_raises_when_no_sample_reaches_the_depth(counts: ThetaData) -> None:
    """An unreachable depth is an error rather than an empty result."""
    with pytest.raises(ValidationError, match="No sample reaches the requested depth"):
        rarefy(counts, depth=1000)


@pytest.mark.parametrize("bad_depth", [0, -5])
def test_rarefy_rejects_non_positive_depth(counts: ThetaData, bad_depth: int) -> None:
    """A depth of zero or less cannot be sampled."""
    with pytest.raises(ValidationError, match="depth must be positive"):
        rarefy(counts, depth=bad_depth)


def test_rarefy_preserves_raw_and_records_provenance(counts: ThetaData) -> None:
    """The pre-rarefaction counts stay reachable and pp.rarefy is logged."""
    original = counts.X.copy()
    result = rarefy(counts, depth=10, seed=0)
    # Rows were dropped, so compare against the surviving samples.
    pd.testing.assert_frame_equal(result.layers[RAW_LAYER], original.loc[result.obs_names])
    assert "pp.rarefy" in result.provenance.operations()
    record = next(r for r in result.provenance if r.operation == "pp.rarefy")
    assert record.parameters["depth"] == 10
    assert record.parameters["seed"] == 0


# --------------------------------------------------------------------------
# validate
# --------------------------------------------------------------------------


def test_validate_returns_the_same_object(filt: ThetaData) -> None:
    """validate composes into a pipeline by handing back its input."""
    assert validate(filt) is filt


def test_validate_require_counts_rejects_fractional_data(ra: ThetaData) -> None:
    """Count-based steps must refuse a normalised matrix."""
    relative = relative_abundance(ra)
    with pytest.raises(ValidationError, match="needs integer counts"):
        validate(relative, require_counts=True)


def test_validate_require_counts_accepts_integral_floats(counts: ThetaData) -> None:
    """Whole numbers stored as float64 still count as counts."""
    assert validate(counts, require_counts=True) is counts


@pytest.mark.parametrize(("min_samples", "ok"), [(1, True), (4, True), (5, False)])
def test_validate_min_samples(filt: ThetaData, min_samples: int, ok: bool) -> None:
    """min_samples enforces a floor on n_obs."""
    if ok:
        assert validate(filt, min_samples=min_samples) is filt
    else:
        with pytest.raises(ValidationError, match=r"at least 5 sample\(s\)"):
            validate(filt, min_samples=min_samples)


@pytest.mark.parametrize(("min_features", "ok"), [(1, True), (5, True), (6, False)])
def test_validate_min_features(filt: ThetaData, min_features: int, ok: bool) -> None:
    """min_features enforces a floor on n_vars."""
    if ok:
        assert validate(filt, min_features=min_features) is filt
    else:
        with pytest.raises(ValidationError, match=r"at least 6 feature\(s\)"):
            validate(filt, min_features=min_features)


def test_validate_rejects_negative_values_by_default(positive: ThetaData) -> None:
    """CLR output is signed, so it needs allow_negative explicitly."""
    transformed = clr(positive, pseudocount=0)
    with pytest.raises(ValidationError, match="negative value"):
        validate(transformed)
    assert validate(transformed, allow_negative=True) is transformed


def test_validate_rejects_nan_by_default() -> None:
    """Missing values must be opted into."""
    frame = pd.DataFrame([[1.0, np.nan], [2.0, 3.0]], index=["s1", "s2"], columns=["a", "b"])
    tdata = ThetaData(frame)
    with pytest.raises(ValidationError, match="missing value"):
        validate(tdata)
    assert validate(tdata, allow_nan=True) is tdata


def test_validate_require_counts_tolerates_nan_when_allowed() -> None:
    """With allow_nan=True the count check looks only at the present values."""
    frame = pd.DataFrame([[1.0, np.nan], [2.0, 3.0]], index=["s1", "s2"], columns=["a", "b"])
    tdata = ThetaData(frame)
    assert validate(tdata, allow_nan=True, require_counts=True) is tdata


# --------------------------------------------------------------------------
# quality_report
# --------------------------------------------------------------------------


@pytest.fixture
def quality() -> ThetaData:
    """Depths 10, 0 and 4 with a dominated sample and an empty one."""
    return _assay(
        [[8.0, 2.0, 0.0], [0.0, 0.0, 0.0], [1.0, 1.0, 2.0]],
        ["s1", "s2", "s3"],
        ["a", "b", "c"],
    )


def test_quality_report_columns(quality: ThetaData) -> None:
    """The report has one row per sample and the four documented columns."""
    report = quality_report(quality)
    assert list(report.columns) == [
        "total_abundance",
        "n_features_detected",
        "fraction_zero",
        "max_feature_fraction",
    ]
    assert list(report.index) == ["s1", "s2", "s3"]


def test_quality_report_values(quality: ThetaData) -> None:
    """Totals, detection counts and zero fractions are computed per sample."""
    report = quality_report(quality)
    assert report["total_abundance"].tolist() == [10.0, 0.0, 4.0]
    assert report["n_features_detected"].tolist() == [2, 0, 3]
    np.testing.assert_allclose(report["fraction_zero"].to_numpy(), [1 / 3, 1.0, 0.0], atol=1e-12)


def test_quality_report_max_feature_fraction(quality: ThetaData) -> None:
    """max_feature_fraction is the share held by the single largest feature."""
    report = quality_report(quality)
    # s1: 8 of 10 -> 0.8 (dominated); s3: 2 of 4 -> 0.5
    assert report.loc["s1", "max_feature_fraction"] == pytest.approx(0.8)
    assert report.loc["s3", "max_feature_fraction"] == pytest.approx(0.5)


def test_quality_report_empty_sample_fraction_is_zero_not_nan(
    quality: ThetaData,
) -> None:
    """A zero-total sample must not produce a 0/0 NaN."""
    report = quality_report(quality)
    assert not report["max_feature_fraction"].isna().any()
    assert report.loc["s2", "max_feature_fraction"] == 0.0


def test_quality_report_reads_the_requested_layer(quality: ThetaData) -> None:
    """layer= reports on that layer; relative rows always total 1 (or 0)."""
    transformed = relative_abundance(quality)
    report = quality_report(transformed, layer="relative")
    assert report["total_abundance"].tolist() == [1.0, 0.0, 1.0]
    # The dominance measure is scale-invariant, so it is unchanged.
    assert report.loc["s1", "max_feature_fraction"] == pytest.approx(0.8)


def test_quality_report_feature_chunked_matches_whole_matrix(quality: ThetaData) -> None:
    """Feature windows preserve every per-sample QC statistic and dtype."""
    pd.testing.assert_frame_equal(
        quality_report(quality, chunk_size=2),
        quality_report(quality),
    )


# --------------------------------------------------------------------------
# drop_empty
# --------------------------------------------------------------------------


@pytest.fixture
def sparse() -> ThetaData:
    """Column 'b' is the only non-empty feature; row 's2' is the only empty sample."""
    return _assay(
        [[0.0, 1.0, 0.0], [0.0, 0.0, 0.0], [0.0, 2.0, 0.0]],
        ["s1", "s2", "s3"],
        ["a", "b", "c"],
    )


@pytest.mark.parametrize(
    ("axis", "expected_obs", "expected_var"),
    [
        ("obs", ["s1", "s3"], ["a", "b", "c"]),
        ("var", ["s1", "s2", "s3"], ["b"]),
        ("both", ["s1", "s3"], ["b"]),
    ],
)
def test_drop_empty_per_axis(
    sparse: ThetaData, axis: str, expected_obs: list[str], expected_var: list[str]
) -> None:
    """Each axis setting removes exactly the all-zero rows and/or columns."""
    result = drop_empty(sparse, axis=axis)
    assert result.obs_names.tolist() == expected_obs
    assert result.var_names.tolist() == expected_var


def test_drop_empty_defaults_to_both(sparse: ThetaData) -> None:
    """The default trims both axes at once."""
    assert drop_empty(sparse).shape == (2, 1)


def test_drop_empty_keeps_the_surviving_values(sparse: ThetaData) -> None:
    """Dropping empties must not disturb the remaining data."""
    result = drop_empty(sparse)
    assert result.X["b"].tolist() == [1.0, 2.0]


def test_drop_empty_is_a_no_op_on_a_dense_matrix(positive: ThetaData) -> None:
    """With nothing empty, an equivalent copy comes back."""
    result = drop_empty(positive)
    assert result is not positive
    pd.testing.assert_frame_equal(result.X, positive.X)


def test_drop_empty_rejects_an_unknown_axis(sparse: ThetaData) -> None:
    """A typo in axis= is caught rather than silently ignored."""
    with pytest.raises(ValidationError, match="axis must be"):
        drop_empty(sparse, axis="rows")


def test_drop_empty_raises_when_nothing_would_remain() -> None:
    """An entirely empty matrix cannot be trimmed into a valid tdata."""
    tdata = _assay([[0.0, 0.0], [0.0, 0.0]], ["s1", "s2"], ["a", "b"])
    with pytest.raises(ValidationError, match="would leave nothing behind"):
        drop_empty(tdata)


def test_drop_empty_provenance_records_the_operation(sparse: ThetaData) -> None:
    """The result names pp.drop_empty and how much it removed."""
    result = drop_empty(sparse)
    assert result.provenance.operations() == ["pp.drop_empty"]
    record = result.provenance[-1]
    assert record.parameters["axis"] == "both"
    assert record.notes is not None
    assert "dropped 1 sample(s) and 2 feature(s)" in record.notes


@pytest.mark.parametrize("axis", ["obs", "var", "both"])
def test_drop_empty_feature_chunked_matches_whole_matrix(sparse: ThetaData, axis: str) -> None:
    """Chunked row/column totals retain the historical empty-axis result."""
    whole = drop_empty(sparse, axis=axis)
    chunked = drop_empty(sparse, axis=axis, chunk_size=2)
    pd.testing.assert_frame_equal(chunked.X, whole.X)
    assert chunked.obs_names.tolist() == whole.obs_names.tolist()
    assert chunked.var_names.tolist() == whole.var_names.tolist()
    assert chunked.provenance[-1].parameters["chunk_size"] == 2


# --------------------------------------------------------------------------
# provenance across the namespace
# --------------------------------------------------------------------------

_OPERATIONS: list[tuple[str, Callable[[ThetaData], ThetaData]]] = [
    ("pp.filter_features", lambda a: filter_features(a, min_prevalence=0.0)),
    ("pp.filter_samples", lambda a: filter_samples(a, min_depth=0.0)),
    ("pp.drop_empty", lambda a: drop_empty(a, axis="var")),
    ("pp.relative_abundance", relative_abundance),
    ("pp.clr", clr),
    ("pp.log_transform", log_transform),
    ("pp.scale_features", scale_features),
    ("pp.rarefy", lambda a: rarefy(a, depth="min", seed=0)),
]


@pytest.mark.parametrize(("operation", "call"), _OPERATIONS, ids=[name for name, _ in _OPERATIONS])
def test_each_operation_appends_a_named_provenance_record(
    counts: ThetaData, operation: str, call: Callable[[ThetaData], ThetaData]
) -> None:
    """Every assay-returning pp function logs a record naming itself."""
    result = call(counts)
    assert operation in result.provenance.operations()
    record = next(r for r in result.provenance if r.operation == operation)
    assert record.timestamp
    assert record.thetaverse_version


@pytest.mark.parametrize(("operation", "call"), _OPERATIONS, ids=[name for name, _ in _OPERATIONS])
def test_operations_do_not_touch_the_source_provenance(
    counts: ThetaData, operation: str, call: Callable[[ThetaData], ThetaData]
) -> None:
    """Provenance is copied forward, never appended to the input in place."""
    call(counts)
    assert counts.provenance.operations() == []


def test_provenance_accumulates_along_a_pipeline(counts: ThetaData) -> None:
    """A chained pipeline reads back as the ordered list of steps applied."""
    step1 = validate(counts, require_counts=True)
    step2 = filter_features(step1, min_prevalence=0.5)
    step3 = filter_samples(step2, min_depth=1.0)
    step4 = relative_abundance(step3)
    assert step4.provenance.operations() == [
        "pp.filter_features",
        "pp.filter_samples",
        "pp.relative_abundance",
    ]
