"""Tests for :mod:`thetaverse.diversity` — community diversity and multivariate statistics.

Values are pinned analytically wherever a closed form exists (ln 2 for an even
two-feature Shannon, 0.5 for its Simpson, 5.0 for a 3-4-5 Euclidean distance,
and so on) so that a subtly wrong implementation fails rather than passes.
"""

from __future__ import annotations

import math

import numpy as np
import pandas as pd
import pytest

from thetaverse.core import ThetaData
from thetaverse.core.exceptions import ValidationError
from thetaverse.diversity import (
    ALPHA_METRICS,
    BETA_METRICS,
    alpha_diversity,
    anosim,
    beta_diversity,
    chao1,
    observed_features,
    permanova,
    pielou_evenness,
    shannon,
    simpson,
)
from thetaverse.ordination import pcoa
from thetaverse.pp import highly_variable_features

# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------


def make_tdata(
    values: list[list[float]],
    *,
    obs: pd.DataFrame | None = None,
    var: pd.DataFrame | None = None,
    features: list[str] | None = None,
) -> ThetaData:
    """Build a ThetaData with deterministic s0..sN / f0..fM labels."""
    array = np.asarray(values, dtype=float)
    index = [f"s{i}" for i in range(array.shape[0])]
    columns = features or [f"f{j}" for j in range(array.shape[1])]
    frame = pd.DataFrame(array, index=index, columns=columns)
    return ThetaData(frame, obs=obs, var=var)


def separated_assay() -> ThetaData:
    """Two tight, far-apart clusters of six samples with a 'g' grouping."""
    low = np.full((6, 4), 1.0) + np.arange(24, dtype=float).reshape(6, 4) * 0.001
    high = np.full((6, 4), 100.0) + np.arange(24, dtype=float).reshape(6, 4) * 0.001
    frame = pd.DataFrame(
        np.vstack([low, high]),
        index=[f"s{i}" for i in range(12)],
        columns=list("abcd"),
    )
    obs = pd.DataFrame({"g": ["A"] * 6 + ["B"] * 6}, index=frame.index)
    tdata = ThetaData(frame, obs=obs)
    beta_diversity(tdata, metric="braycurtis")
    return tdata


# ==========================================================================
# alpha diversity — element metrics
# ==========================================================================


def test_shannon_even_two_features_is_ln2() -> None:
    """An evenly split two-feature sample has Shannon entropy exactly ln(2)."""
    assert shannon(np.array([[10.0, 10.0]]))[0] == pytest.approx(math.log(2))


def test_shannon_single_feature_is_zero() -> None:
    """A sample with all reads in one feature has zero entropy."""
    assert shannon(np.array([[7.0, 0.0, 0.0]]))[0] == pytest.approx(0.0)


@pytest.mark.parametrize(
    ("row", "expected"),
    [
        ([1.0, 1.0], math.log(2)),
        ([1.0, 1.0, 1.0, 1.0], math.log(4)),
        ([1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0], math.log(8)),
    ],
)
def test_shannon_even_sample_equals_log_richness(row: list[float], expected: float) -> None:
    """For a perfectly even sample of n features, H equals ln(n)."""
    assert shannon(np.array([row]))[0] == pytest.approx(expected)


def test_shannon_base_two_rescales_to_bits() -> None:
    """base=2 converts nats to bits, so an even two-feature sample gives 1.0."""
    assert shannon(np.array([[5.0, 5.0]]), base=2)[0] == pytest.approx(1.0)


def test_shannon_all_zero_row_is_zero_not_nan() -> None:
    """An empty sample yields 0 entropy rather than NaN from the 0/0 division."""
    result = shannon(np.array([[0.0, 0.0, 0.0]]))
    assert np.isfinite(result[0]) and result[0] == pytest.approx(0.0)


def test_shannon_is_scale_invariant() -> None:
    """Shannon depends only on proportions, so multiplying a row is a no-op."""
    base = np.array([[1.0, 2.0, 7.0]])
    assert shannon(base)[0] == pytest.approx(shannon(base * 1000.0)[0])


def test_simpson_even_two_features_is_half() -> None:
    """Even two-feature Simpson is 1 - (0.5^2 + 0.5^2) = 0.5."""
    assert simpson(np.array([[4.0, 4.0]]))[0] == pytest.approx(0.5)


def test_invsimpson_even_two_features_is_two() -> None:
    """Inverse Simpson of an even two-feature sample is the effective richness 2."""
    assert simpson(np.array([[4.0, 4.0]]), inverse=True)[0] == pytest.approx(2.0)


def test_simpson_single_feature_is_zero_and_inverse_is_one() -> None:
    """A monoculture has Simpson 0 and inverse Simpson 1 (one effective species)."""
    row = np.array([[9.0, 0.0, 0.0]])
    assert simpson(row)[0] == pytest.approx(0.0)
    assert simpson(row, inverse=True)[0] == pytest.approx(1.0)


def test_simpson_uneven_matches_hand_computation() -> None:
    """Proportions 0.25/0.75 give 1 - (0.0625 + 0.5625) = 0.375."""
    assert simpson(np.array([[1.0, 3.0]]))[0] == pytest.approx(0.375)


@pytest.mark.parametrize(
    ("row", "detection", "expected"),
    [
        ([1.0, 2.0, 0.0], 0.0, 2.0),
        ([0.0, 0.0, 0.0], 0.0, 0.0),
        ([1.0, 2.0, 3.0], 1.0, 2.0),  # strictly greater than the threshold
        ([1.0, 2.0, 3.0], 2.5, 1.0),
    ],
)
def test_observed_features_counts_above_detection(
    row: list[float], detection: float, expected: float
) -> None:
    """Richness counts features strictly exceeding the detection threshold."""
    assert observed_features(np.array([row]), detection=detection)[0] == expected


def test_chao1_standard_branch_with_doubletons() -> None:
    """With f1=2 and f2=2 over 5 observed, Chao1 = 5 + 2^2/(2*2) = 6."""
    assert chao1(np.array([[1.0, 1.0, 2.0, 2.0, 5.0]]))[0] == pytest.approx(6.0)


def test_chao1_standard_branch_fractional_estimate() -> None:
    """With f1=1 and f2=2 over 4 observed, Chao1 = 4 + 1/(2*2) = 4.25."""
    assert chao1(np.array([[1.0, 2.0, 2.0, 10.0]]))[0] == pytest.approx(4.25)


def test_chao1_bias_corrected_branch_when_no_doubletons() -> None:
    """With f2=0 the bias-corrected form S + f1(f1-1)/2 applies: 4 + 3*2/2 = 7."""
    assert chao1(np.array([[1.0, 1.0, 1.0, 5.0, 0.0]]))[0] == pytest.approx(7.0)


def test_chao1_without_singletons_or_doubletons_equals_observed() -> None:
    """No rare features means nothing to extrapolate, so Chao1 falls back to S_obs."""
    assert chao1(np.array([[5.0, 6.0, 7.0]]))[0] == pytest.approx(3.0)


def test_chao1_rounds_fractional_counts() -> None:
    """Chao1 is only meaningful on counts, so 0.9 rounds to a singleton."""
    # rounds to [1, 1, 1, 5, 0]: S=4, f1=3, f2=0 -> 4 + 3 = 7
    assert chao1(np.array([[0.9, 1.0, 1.2, 5.0, 0.0]]))[0] == pytest.approx(7.0)


def test_pielou_of_even_sample_is_one() -> None:
    """Evenness is Shannon over its maximum, which is exactly 1 when even."""
    assert pielou_evenness(np.array([[3.0, 3.0, 3.0, 3.0]]))[0] == pytest.approx(1.0)


def test_pielou_of_single_feature_is_zero() -> None:
    """With fewer than two detected features evenness is undefined and returns 0."""
    assert pielou_evenness(np.array([[8.0, 0.0]]))[0] == pytest.approx(0.0)


def test_pielou_of_skewed_sample_is_between_zero_and_one() -> None:
    """A dominated but multi-feature community sits strictly inside (0, 1)."""
    value = pielou_evenness(np.array([[100.0, 1.0, 1.0]]))[0]
    assert 0.0 < value < 1.0


def test_alpha_metrics_are_all_dispatchable() -> None:
    """Every advertised metric name produces a finite column, none silently missing."""
    tdata = make_tdata([[10.0, 10.0, 5.0], [1.0, 2.0, 3.0]])
    result = alpha_diversity(tdata, metric=list(ALPHA_METRICS), inplace=False)
    assert list(result.columns) == list(ALPHA_METRICS)
    assert np.isfinite(result.to_numpy()).all()


# ==========================================================================
# alpha_diversity — tdata integration
# ==========================================================================


def test_alpha_diversity_writes_into_obs_and_uns() -> None:
    """inplace=True prefixes obs columns with key_added and stores the table in uns."""
    tdata = make_tdata([[10.0, 10.0], [20.0, 0.0]])
    result = alpha_diversity(tdata, metric=["shannon", "observed"])

    assert list(tdata.obs.columns) == ["alpha_diversity_shannon", "alpha_diversity_observed"]
    assert tdata.obs["alpha_diversity_shannon"].iloc[0] == pytest.approx(math.log(2))
    assert tdata.obs["alpha_diversity_observed"].iloc[1] == pytest.approx(1.0)
    pd.testing.assert_frame_equal(tdata.uns["alpha_diversity"], result)


def test_alpha_diversity_does_not_double_up_name_when_key_matches_metric() -> None:
    """key_added equal to the metric name yields a bare column, not 'shannon_shannon'."""
    tdata = make_tdata([[1.0, 1.0], [2.0, 2.0]])
    alpha_diversity(tdata, metric="shannon", key_added="shannon")
    assert list(tdata.obs.columns) == ["shannon"]


def test_alpha_diversity_inplace_false_leaves_assay_untouched() -> None:
    """inplace=False returns the table without mutating obs or uns."""
    tdata = make_tdata([[1.0, 1.0], [2.0, 2.0]])
    alpha_diversity(tdata, metric="shannon", inplace=False)
    assert list(tdata.obs.columns) == []
    assert "alpha_diversity" not in tdata.uns


def test_alpha_diversity_indexes_by_sample() -> None:
    """The returned frame is indexed by the ThetaData's sample names."""
    tdata = make_tdata([[1.0, 1.0], [2.0, 2.0]])
    result = alpha_diversity(tdata, metric="shannon", inplace=False)
    assert result.index.tolist() == ["s0", "s1"]


def test_alpha_diversity_unknown_metric_lists_the_valid_ones() -> None:
    """An unknown metric raises ValidationError naming every supported metric."""
    tdata = make_tdata([[1.0, 1.0], [2.0, 2.0]])
    with pytest.raises(ValidationError, match="Unknown alpha-diversity metric") as excinfo:
        alpha_diversity(tdata, metric="bogus")

    message = str(excinfo.value)
    assert "bogus" in message
    for name in ALPHA_METRICS:
        assert name in message


def test_alpha_diversity_rejects_negative_abundances() -> None:
    """CLR-style signed data cannot be a composition, so it is refused up front."""
    tdata = make_tdata([[-1.0, 2.0], [3.0, 4.0]])
    with pytest.raises(ValidationError, match="non-negative"):
        alpha_diversity(tdata, metric="shannon")


def test_alpha_diversity_records_provenance() -> None:
    """An in-place run appends a provenance step."""
    tdata = make_tdata([[1.0, 1.0], [2.0, 2.0]])
    before = len(tdata.provenance)
    alpha_diversity(tdata, metric="shannon")
    assert len(tdata.provenance) == before + 1


def test_alpha_diversity_chunked_matches_whole_matrix_and_records_boundary() -> None:
    """Observation chunks preserve metric values and become replayable evidence."""
    tdata = make_tdata(
        [
            [10.0, 2.0, 0.0, 1.0],
            [3.0, 7.0, 1.0, 0.0],
            [8.0, 1.0, 4.0, 2.0],
            [0.0, 5.0, 2.0, 9.0],
            [6.0, 2.0, 1.0, 3.0],
        ]
    )
    metrics = list(ALPHA_METRICS)
    expected = alpha_diversity(tdata, metric=metrics, inplace=False)
    actual = alpha_diversity(tdata, metric=metrics, chunk_size=2)

    pd.testing.assert_frame_equal(actual, expected, check_exact=False, rtol=1e-12, atol=1e-12)
    assert tdata.provenance[-1].operation == "tl.alpha_diversity"
    assert tdata.provenance[-1].parameters["chunk_size"] == 2


@pytest.mark.parametrize("chunk_size", [0, -1, True, 1.5])
def test_alpha_diversity_rejects_invalid_chunk_size(chunk_size: object) -> None:
    """The bounded-memory boundary accepts positive integer sample windows only."""
    with pytest.raises(ValidationError, match="chunk_size"):
        alpha_diversity(make_tdata([[1.0, 2.0], [2.0, 1.0]]), chunk_size=chunk_size)


def test_alpha_diversity_rejects_nonfinite_abundances() -> None:
    """Missing and infinite values cannot silently become diversity evidence."""
    for bad in (np.nan, np.inf, -np.inf):
        tdata = make_tdata([[1.0, bad], [2.0, 1.0]])
        with pytest.raises(ValidationError, match="finite"):
            alpha_diversity(tdata, metric="shannon")


# ==========================================================================
# beta diversity
# ==========================================================================


def test_braycurtis_of_identical_samples_is_zero() -> None:
    """Identical composition means zero Bray-Curtis dissimilarity."""
    result = beta_diversity(
        make_tdata([[3.0, 7.0], [3.0, 7.0]]), metric="braycurtis", inplace=False
    )
    assert result.iloc[0, 1] == pytest.approx(0.0)


def test_braycurtis_of_disjoint_samples_is_one() -> None:
    """Sharing no features at all is maximal Bray-Curtis dissimilarity, 1."""
    result = beta_diversity(
        make_tdata([[5.0, 0.0], [0.0, 5.0]]), metric="braycurtis", inplace=False
    )
    assert result.iloc[0, 1] == pytest.approx(1.0)


def test_braycurtis_matches_hand_computation() -> None:
    """BC = sum|x-y| / sum(x+y) = (1+3)/(1+3+5+7) = 4/16 = 0.25."""
    result = beta_diversity(
        make_tdata([[1.0, 5.0], [2.0, 8.0]]), metric="braycurtis", inplace=False
    )
    assert result.iloc[0, 1] == pytest.approx(4.0 / 16.0)


@pytest.mark.parametrize("metric", list(BETA_METRICS))
def test_beta_diversity_matrix_is_symmetric_with_zero_diagonal(metric: str) -> None:
    """Every metric returns a proper distance matrix: symmetric, zero on the diagonal."""
    tdata = make_tdata([[1.0, 5.0, 2.0], [2.0, 8.0, 0.0], [7.0, 1.0, 4.0]])
    result = beta_diversity(tdata, metric=metric, inplace=False)

    values = result.to_numpy()
    assert values.shape == (3, 3)
    np.testing.assert_allclose(values, values.T, atol=1e-12)
    np.testing.assert_allclose(np.diag(values), 0.0, atol=1e-12)
    assert (values >= 0).all()


def test_jaccard_ignores_abundance_and_uses_presence_only() -> None:
    """Same features at ten-fold different abundances are Jaccard-identical."""
    tdata = make_tdata([[1.0, 2.0, 0.0], [10.0, 20.0, 0.0]])
    result = beta_diversity(tdata, metric="jaccard", inplace=False)
    assert result.iloc[0, 1] == pytest.approx(0.0)


def test_jaccard_matches_hand_computation_on_partial_overlap() -> None:
    """One shared of three present features gives 1 - 1/3 = 2/3."""
    tdata = make_tdata([[1.0, 1.0, 0.0], [0.0, 5.0, 5.0]])
    result = beta_diversity(tdata, metric="jaccard", inplace=False)
    assert result.iloc[0, 1] == pytest.approx(2.0 / 3.0)


def test_euclidean_matches_hand_computation() -> None:
    """The 3-4-5 right triangle: distance between (0,0) and (3,4) is exactly 5."""
    tdata = make_tdata([[0.0, 0.0], [3.0, 4.0]])
    result = beta_diversity(tdata, metric="euclidean", inplace=False)
    assert result.iloc[0, 1] == pytest.approx(5.0)


def test_euclidean_accepts_negative_values() -> None:
    """Euclidean is the documented escape hatch for CLR data, so signed input is fine."""
    tdata = make_tdata([[-1.0, 0.0], [2.0, 4.0]])
    result = beta_diversity(tdata, metric="euclidean", inplace=False)
    assert result.iloc[0, 1] == pytest.approx(5.0)


@pytest.mark.parametrize("metric", ["braycurtis", "jaccard", "aitchison", "canberra"])
def test_nonnegative_metrics_reject_negative_data(metric: str) -> None:
    """Compositional metrics refuse signed input rather than returning nonsense."""
    tdata = make_tdata([[-1.0, 2.0], [3.0, 4.0]])
    with pytest.raises(ValidationError, match="non-negative"):
        beta_diversity(tdata, metric=metric)


def test_beta_diversity_requires_at_least_two_samples() -> None:
    """A single sample has no pair to compare, so it raises."""
    tdata = make_tdata([[1.0, 2.0]])
    with pytest.raises(ValidationError, match="at least 2 samples"):
        beta_diversity(tdata, metric="braycurtis")


def test_beta_diversity_unknown_metric_lists_the_valid_ones() -> None:
    """An unknown metric raises before any computation, naming the alternatives."""
    tdata = make_tdata([[1.0, 2.0], [3.0, 4.0]])
    with pytest.raises(ValidationError, match="Unknown beta-diversity metric") as excinfo:
        beta_diversity(tdata, metric="bogus")
    for name in BETA_METRICS:
        assert name in str(excinfo.value)


def test_beta_diversity_stores_under_metric_name_by_default() -> None:
    """obsp gains a key named after the metric, indexed by sample on both axes."""
    tdata = make_tdata([[1.0, 2.0], [3.0, 4.0]])
    beta_diversity(tdata, metric="braycurtis")

    stored = tdata.obsp["braycurtis"]
    assert stored.index.tolist() == ["s0", "s1"]
    assert stored.columns.tolist() == ["s0", "s1"]


def test_beta_diversity_honours_key_added() -> None:
    """An explicit key_added overrides the metric-derived obsp key."""
    tdata = make_tdata([[1.0, 2.0], [3.0, 4.0]])
    beta_diversity(tdata, metric="braycurtis", key_added="bc")
    assert "bc" in tdata.obsp and "braycurtis" not in tdata.obsp


@pytest.mark.parametrize("metric", list(BETA_METRICS))
def test_beta_diversity_feature_chunked_matches_whole_matrix(metric: str) -> None:
    """Every advertised distance keeps its exact definition across feature blocks."""
    values = np.asarray(
        [
            [2.0, 0.0, 5.0, 1.0, 0.0, 3.0, 4.0],
            [1.0, 4.0, 0.0, 2.0, 3.0, 0.0, 2.0],
            [3.0, 1.0, 2.0, 0.0, 4.0, 5.0, 1.0],
            [4.0, 2.0, 1.0, 3.0, 0.0, 2.0, 5.0],
        ]
    )
    data = ThetaData(pd.DataFrame(values, columns=[f"f{i}" for i in range(values.shape[1])]))
    expected = beta_diversity(data, metric=metric, inplace=False)
    actual = beta_diversity(data, metric=metric, chunk_size=2, inplace=False)
    pd.testing.assert_frame_equal(actual, expected, check_exact=False, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize("chunk_size", [0, -1, True, 1.5])
def test_beta_diversity_rejects_invalid_feature_chunk_size(chunk_size: object) -> None:
    with pytest.raises(ValidationError, match="chunk_size"):
        beta_diversity(
            make_tdata([[1.0, 2.0], [2.0, 1.0]]),
            metric="braycurtis",
            chunk_size=chunk_size,
        )


def test_beta_diversity_can_use_highly_variable_features() -> None:
    """Distance geometry records and honours an explicit feature selection."""
    tdata = make_tdata(
        [[1.0, 0.0, 0.0], [2.0, 0.0, 5.0], [3.0, 0.0, 0.0]],
        features=["stable", "absent", "variable"],
    )
    highly_variable_features(tdata, n_top_features=1, copy=False)
    selected = tdata.var.index[tdata.var["highly_variable"]].tolist()

    result = beta_diversity(
        tdata,
        metric="braycurtis",
        use_highly_variable=True,
        inplace=False,
    )

    expected = beta_diversity(tdata.subset(var=selected), metric="braycurtis", inplace=False)
    pd.testing.assert_frame_equal(result, expected)
    beta_diversity(tdata, metric="braycurtis", use_highly_variable=True)
    record = tdata.provenance[-1]
    assert record.parameters["use_highly_variable"] is True
    assert record.parameters["n_features_used"] == 1


def test_beta_diversity_rejects_missing_feature_selection() -> None:
    tdata = make_tdata([[1.0, 2.0], [3.0, 4.0]])
    with pytest.raises(ValidationError, match=r"Run pp\.highly_variable_features"):
        beta_diversity(tdata, use_highly_variable=True)


# ==========================================================================
# PERMANOVA
# ==========================================================================


def test_permanova_separates_two_clusters() -> None:
    """Well-separated clusters give a floor p-value and R^2 close to 1."""
    result = permanova(separated_assay(), group_key="g", permutations=199, seed=0)

    assert result["pvalue"] <= 0.01
    assert result["r_squared"] > 0.9
    assert result["test_statistic"] > 10.0
    assert result["n_groups"] == 2
    assert result["sample_size"] == 12
    assert result["method"] == "PERMANOVA"


def test_permanova_finds_nothing_when_labels_are_arbitrary() -> None:
    """Interleaved labels over homogeneous data are not significant."""
    rng = np.random.default_rng(7)
    frame = pd.DataFrame(
        rng.normal(50.0, 1.0, size=(12, 4)),
        index=[f"s{i}" for i in range(12)],
        columns=list("abcd"),
    )
    obs = pd.DataFrame({"g": ["A", "B"] * 6}, index=frame.index)
    tdata = ThetaData(frame, obs=obs)
    beta_diversity(tdata, metric="braycurtis")

    result = permanova(tdata, group_key="g", permutations=199, seed=0)
    assert result["pvalue"] > 0.05
    assert result["r_squared"] < 0.3


def test_permanova_is_deterministic_under_a_fixed_seed() -> None:
    """The same seed reproduces the same p-value exactly."""
    first = permanova(separated_assay(), group_key="g", permutations=99, seed=42)
    second = permanova(separated_assay(), group_key="g", permutations=99, seed=42)
    assert first["pvalue"] == second["pvalue"]
    assert first["test_statistic"] == pytest.approx(second["test_statistic"])


@pytest.mark.parametrize("permutations", [9, 19, 99])
def test_permanova_pvalue_respects_the_permutation_floor(permutations: int) -> None:
    """The observed statistic counts as its own null draw, so p >= 1/(n+1)."""
    result = permanova(separated_assay(), group_key="g", permutations=permutations, seed=0)
    assert result["pvalue"] >= 1.0 / (permutations + 1)
    assert result["pvalue"] <= 1.0
    assert result["permutations"] == permutations


def test_permanova_r_squared_is_a_proportion() -> None:
    """R^2 is a share of total variation and stays within [0, 1]."""
    result = permanova(separated_assay(), group_key="g", permutations=49, seed=0)
    assert 0.0 <= result["r_squared"] <= 1.0


def test_permanova_rejects_singleton_groups() -> None:
    """A group of one has no within-group variation, so it is refused by name."""
    frame = pd.DataFrame(
        np.arange(20.0).reshape(5, 4), index=[f"s{i}" for i in range(5)], columns=list("abcd")
    )
    obs = pd.DataFrame({"g": ["A", "A", "A", "A", "B"]}, index=frame.index)
    tdata = ThetaData(frame, obs=obs)
    beta_diversity(tdata, metric="braycurtis")

    with pytest.raises(ValidationError, match="at least 2 samples") as excinfo:
        permanova(tdata, group_key="g", permutations=9, seed=0)
    assert "B" in str(excinfo.value)


def test_permanova_rejects_a_single_group() -> None:
    """With one level there is no contrast to test."""
    frame = pd.DataFrame(
        np.arange(16.0).reshape(4, 4), index=[f"s{i}" for i in range(4)], columns=list("abcd")
    )
    obs = pd.DataFrame({"g": ["A"] * 4}, index=frame.index)
    tdata = ThetaData(frame, obs=obs)
    beta_diversity(tdata, metric="braycurtis")

    with pytest.raises(ValidationError, match="at least two groups"):
        permanova(tdata, group_key="g", permutations=9, seed=0)


def test_permanova_missing_group_column_raises() -> None:
    """An absent obs column is a ValidationError, not a KeyError from pandas."""
    with pytest.raises(ValidationError, match="No column 'absent' in obs"):
        permanova(separated_assay(), group_key="absent", permutations=9, seed=0)


def test_permanova_missing_distance_key_raises_keyerror() -> None:
    """A missing obsp entry points the caller at beta_diversity."""
    with pytest.raises(KeyError, match="beta_diversity"):
        permanova(separated_assay(), group_key="g", distance_key="jaccard", permutations=9)


def test_permanova_stores_result_in_uns() -> None:
    """inplace=True parks the Series under key_added."""
    tdata = separated_assay()
    result = permanova(tdata, group_key="g", permutations=9, seed=0)
    pd.testing.assert_series_equal(tdata.uns["permanova"], result)


# ==========================================================================
# ANOSIM
# ==========================================================================


def test_anosim_separates_two_clusters() -> None:
    """Perfectly separated clusters give R = 1 and a floor p-value."""
    result = anosim(separated_assay(), group_key="g", permutations=199, seed=0)

    assert result["test_statistic"] == pytest.approx(1.0)
    assert result["pvalue"] <= 0.01
    assert result["method"] == "ANOSIM"
    assert result["n_groups"] == 2
    assert result["sample_size"] == 12


def test_anosim_finds_nothing_when_labels_are_arbitrary() -> None:
    """Interleaved labels over homogeneous data give R near 0 and a large p."""
    rng = np.random.default_rng(7)
    frame = pd.DataFrame(
        rng.normal(50.0, 1.0, size=(12, 4)),
        index=[f"s{i}" for i in range(12)],
        columns=list("abcd"),
    )
    obs = pd.DataFrame({"g": ["A", "B"] * 6}, index=frame.index)
    tdata = ThetaData(frame, obs=obs)
    beta_diversity(tdata, metric="braycurtis")

    result = anosim(tdata, group_key="g", permutations=199, seed=0)
    assert result["pvalue"] > 0.05
    assert abs(result["test_statistic"]) < 0.3


def test_anosim_statistic_stays_within_minus_one_and_one() -> None:
    """R is a normalised rank difference bounded by [-1, 1]."""
    for seed in (0, 1, 2):
        rng = np.random.default_rng(seed)
        frame = pd.DataFrame(
            np.abs(rng.normal(10.0, 3.0, size=(10, 5))),
            index=[f"s{i}" for i in range(10)],
            columns=list("abcde"),
        )
        obs = pd.DataFrame({"g": ["A"] * 5 + ["B"] * 5}, index=frame.index)
        tdata = ThetaData(frame, obs=obs)
        beta_diversity(tdata, metric="braycurtis")
        result = anosim(tdata, group_key="g", permutations=49, seed=seed)
        assert -1.0 <= result["test_statistic"] <= 1.0


def test_anosim_is_deterministic_under_a_fixed_seed() -> None:
    """The same seed reproduces the same p-value exactly."""
    first = anosim(separated_assay(), group_key="g", permutations=99, seed=3)
    second = anosim(separated_assay(), group_key="g", permutations=99, seed=3)
    assert first["pvalue"] == second["pvalue"]
    assert first["test_statistic"] == pytest.approx(second["test_statistic"])


@pytest.mark.parametrize("permutations", [9, 19, 99])
def test_anosim_pvalue_respects_the_permutation_floor(permutations: int) -> None:
    """As with PERMANOVA, p can never drop below 1/(permutations + 1)."""
    result = anosim(separated_assay(), group_key="g", permutations=permutations, seed=0)
    assert result["pvalue"] >= 1.0 / (permutations + 1)
    assert result["pvalue"] <= 1.0


def test_anosim_rejects_a_single_group() -> None:
    """With one level there is no between-group set of ranks."""
    frame = pd.DataFrame(
        np.arange(16.0).reshape(4, 4), index=[f"s{i}" for i in range(4)], columns=list("abcd")
    )
    obs = pd.DataFrame({"g": ["A"] * 4}, index=frame.index)
    tdata = ThetaData(frame, obs=obs)
    beta_diversity(tdata, metric="braycurtis")

    with pytest.raises(ValidationError, match="at least two groups"):
        anosim(tdata, group_key="g", permutations=9, seed=0)


def test_anosim_tolerates_a_singleton_group_unlike_permanova() -> None:
    """ANOSIM has no minimum group size: a singleton still yields a finite R.

    This documents a deliberate asymmetry — PERMANOVA rejects the same input.
    """
    frame = pd.DataFrame(
        np.arange(20.0).reshape(5, 4), index=[f"s{i}" for i in range(5)], columns=list("abcd")
    )
    obs = pd.DataFrame({"g": ["A", "A", "A", "A", "B"]}, index=frame.index)
    tdata = ThetaData(frame, obs=obs)
    beta_diversity(tdata, metric="braycurtis")

    result = anosim(tdata, group_key="g", permutations=9, seed=0)
    assert np.isfinite(result["test_statistic"])

    with pytest.raises(ValidationError):
        permanova(tdata, group_key="g", permutations=9, seed=0)


def test_anosim_missing_group_value_raises() -> None:
    """A NaN in the grouping column is refused rather than quietly dropped."""
    tdata = separated_assay()
    labels = tdata.obs["g"].astype(object).copy()
    labels.iloc[0] = np.nan
    tdata.obs = pd.DataFrame({"g": labels}, index=tdata.obs.index)

    with pytest.raises(ValidationError, match="is missing for"):
        anosim(tdata, group_key="g", permutations=9, seed=0)


def test_anosim_stores_result_in_uns() -> None:
    """inplace=True parks the Series under key_added."""
    tdata = separated_assay()
    result = anosim(tdata, group_key="g", permutations=9, seed=0)
    pd.testing.assert_series_equal(tdata.uns["anosim"], result)


# ==========================================================================
# cross-module integration
# ==========================================================================


def test_full_pipeline_accumulates_results_on_one_assay() -> None:
    """alpha -> beta -> pcoa -> permanova all write into the same tdata's slots."""
    tdata = separated_assay()
    alpha_diversity(tdata, metric=["shannon", "observed"])
    pcoa(tdata, distance_key="braycurtis", n_components=2)
    permanova(tdata, group_key="g", permutations=49, seed=0)

    assert "alpha_diversity_shannon" in tdata.obs.columns
    assert "braycurtis" in tdata.obsp
    assert "pcoa" in tdata.obsm
    assert {"alpha_diversity", "pcoa_variance", "permanova"} <= set(tdata.uns)
    assert len(tdata.provenance) >= 4

    # The whole thing round-trips through the documented serialisation.
    rebuilt = ThetaData.from_dict(tdata.to_dict())
    pd.testing.assert_frame_equal(rebuilt.X, tdata.X)
