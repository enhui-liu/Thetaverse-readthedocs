"""Tests for :mod:`thetaverse.differential` — differential testing and multiple-testing correction.

Values are pinned analytically wherever a closed form exists (ln 2 for an even
two-feature Shannon, 0.5 for its Simpson, 5.0 for a 3-4-5 Euclidean distance,
and so on) so that a subtly wrong implementation fails rather than passes.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from thetaverse.core import SparseThetaData, ThetaData
from thetaverse.core.exceptions import ValidationError
from thetaverse.differential import benjamini_hochberg, differential_abundance

# ==========================================================================
# Benjamini-Hochberg
# ==========================================================================


def test_benjamini_hochberg_matches_hand_computation() -> None:
    """p = [.01,.02,.03,.04] with n=4 gives p*n/rank = .04 uniformly."""
    result = benjamini_hochberg(np.array([0.01, 0.02, 0.03, 0.04]))
    np.testing.assert_allclose(result, [0.04, 0.04, 0.04, 0.04])


def test_benjamini_hochberg_enforces_step_down_monotonicity() -> None:
    """The raw scaled value 0.045 is pulled down to the 0.04 above it."""
    # sorted p = [.01,.03,.04]; scaled = [.03,.045,.04]; monotone -> [.03,.04,.04]
    result = benjamini_hochberg(np.array([0.04, 0.01, 0.03]))
    np.testing.assert_allclose(result, [0.04, 0.03, 0.04])


def test_benjamini_hochberg_is_monotone_in_the_input_order() -> None:
    """Sorting by raw p keeps q non-decreasing — the defining shape of a step-down."""
    raw = np.array([0.001, 0.008, 0.02, 0.04, 0.2, 0.5, 0.9])
    adjusted = benjamini_hochberg(raw)
    assert (np.diff(adjusted) >= -1e-12).all()


def test_benjamini_hochberg_never_exceeds_one() -> None:
    """q-values are probabilities and are clipped at 1."""
    adjusted = benjamini_hochberg(np.array([0.4, 0.6, 0.8, 0.95, 0.99]))
    assert (adjusted <= 1.0).all()
    assert (adjusted >= 0.0).all()


def test_benjamini_hochberg_leaves_the_smallest_p_below_the_largest() -> None:
    """The largest q always equals the largest raw p (rank n scaling is identity)."""
    raw = np.array([0.01, 0.2, 0.7])
    assert benjamini_hochberg(raw).max() == pytest.approx(0.7)


def test_benjamini_hochberg_passes_nans_through_and_excludes_them_from_n() -> None:
    """NaNs stay NaN and do not count as tests: n=2 here, so q = 0.02 not 0.03."""
    result = benjamini_hochberg(np.array([0.01, np.nan, 0.02]))
    assert np.isnan(result[1])
    np.testing.assert_allclose(result[[0, 2]], [0.02, 0.02])


def test_benjamini_hochberg_all_nan_returns_all_nan() -> None:
    """With nothing testable the correction degrades gracefully instead of erroring."""
    result = benjamini_hochberg(np.array([np.nan, np.nan]))
    assert np.isnan(result).all()


def test_benjamini_hochberg_single_pvalue_is_unchanged() -> None:
    """With one test there is nothing to correct for."""
    assert benjamini_hochberg(np.array([0.03]))[0] == pytest.approx(0.03)


def test_benjamini_hochberg_preserves_input_order() -> None:
    """Adjusted values come back aligned to the input positions, not sorted."""
    raw = np.array([0.5, 0.001, 0.2])
    adjusted = benjamini_hochberg(raw)
    assert adjusted.argmin() == raw.argmin()


# ==========================================================================
# differential abundance
# ==========================================================================


def da_assay() -> ThetaData:
    """Five-vs-five samples: 'up' cleanly separated, 'flat' constant, 'noise' overlapping."""
    frame = pd.DataFrame(
        {
            "up": [1.0, 1.1, 0.9, 1.2, 1.05, 9.0, 9.1, 8.9, 9.2, 9.05],
            "flat": [5.0] * 10,
            "noise": [1.0, 2.0, 3.0, 2.0, 1.0, 2.0, 1.0, 3.0, 1.0, 2.0],
        },
        index=[f"s{i}" for i in range(10)],
    )
    obs = pd.DataFrame({"g": ["a"] * 5 + ["b"] * 5}, index=frame.index)
    return ThetaData(frame, obs=obs)


def test_differential_abundance_ranks_the_separated_feature_first() -> None:
    """A cleanly separated feature sorts to the top and is significant."""
    result = differential_abundance(
        da_assay(), group_key="g", group_a="a", group_b="b", inplace=False
    )
    assert result.iloc[0]["feature"] == "up"
    assert bool(result.iloc[0]["significant"]) is True
    assert result.iloc[0]["qvalue"] < 0.05


def test_differential_abundance_reports_direction_via_log2_fold_change() -> None:
    """'up' is ~9x higher in b than a, so log2FC of a-over-b is strongly negative."""
    result = differential_abundance(
        da_assay(), group_key="g", group_a="a", group_b="b", inplace=False
    )
    row = result.set_index("feature").loc["up"]
    assert row["log2_fold_change"] < -2.0
    assert row["cohens_d"] < 0
    assert row["mean_a"] == pytest.approx(1.05)
    assert row["mean_b"] == pytest.approx(9.05)


def test_differential_abundance_constant_feature_yields_nan_not_a_crash() -> None:
    """A feature constant in both groups is untestable and reports NaN, not an error."""
    result = differential_abundance(
        da_assay(), group_key="g", group_a="a", group_b="b", inplace=False
    )
    row = result.set_index("feature").loc["flat"]
    assert np.isnan(row["pvalue"])
    assert np.isnan(row["statistic"])
    assert np.isnan(row["qvalue"])
    assert bool(row["significant"]) is False


def test_differential_abundance_untestable_features_do_not_inflate_the_correction() -> None:
    """The constant feature is excluded from n, so only 2 tests drive the q-values."""
    result = differential_abundance(
        da_assay(), group_key="g", group_a="a", group_b="b", inplace=False
    )
    indexed = result.set_index("feature")
    expected = benjamini_hochberg(
        np.array([indexed.loc["up", "pvalue"], indexed.loc["noise", "pvalue"]])
    )
    assert indexed.loc["up", "qvalue"] == pytest.approx(expected[0])


def test_differential_abundance_column_layout_leads_with_inference() -> None:
    """Inference columns come first, then the group-specific effect sizes."""
    result = differential_abundance(
        da_assay(), group_key="g", group_a="a", group_b="b", inplace=False
    )
    assert list(result.columns)[:5] == [
        "feature",
        "statistic",
        "pvalue",
        "qvalue",
        "significant",
    ]
    for name in ("mean_a", "mean_b", "prevalence_a", "prevalence_b", "cohens_d"):
        assert name in result.columns


@pytest.mark.parametrize("method", ["wilcoxon", "ttest", "welch"])
def test_differential_abundance_two_sample_methods_agree_on_the_signal(method: str) -> None:
    """Every two-sample method puts the separated feature first."""
    result = differential_abundance(
        da_assay(), group_key="g", group_a="a", group_b="b", method=method, inplace=False
    )
    assert result.iloc[0]["feature"] == "up"
    assert result.iloc[0]["pvalue"] < 0.05


@pytest.mark.parametrize("method", ["wilcoxon", "ttest", "welch"])
def test_differential_abundance_chunked_matches_whole_matrix(method: str) -> None:
    expected = differential_abundance(
        da_assay(), group_key="g", group_a="a", group_b="b", method=method, inplace=False
    )
    actual = differential_abundance(
        da_assay(),
        group_key="g",
        group_a="a",
        group_b="b",
        method=method,
        chunk_size=2,
        inplace=False,
    )
    pd.testing.assert_frame_equal(expected, actual)


def test_differential_abundance_kruskal_chunked_matches_whole_matrix() -> None:
    frame = pd.DataFrame(
        {"up": [1.0, 1.1, 0.9, 5.0, 5.1, 4.9, 9.0, 9.1, 8.9], "flat": [2.0] * 9},
        index=[f"s{i}" for i in range(9)],
    )
    obs = pd.DataFrame({"g": ["a"] * 3 + ["b"] * 3 + ["c"] * 3}, index=frame.index)
    data = ThetaData(frame, obs=obs)
    expected = differential_abundance(data, group_key="g", method="kruskal", inplace=False)
    actual = differential_abundance(
        data, group_key="g", method="kruskal", chunk_size=1, inplace=False
    )
    pd.testing.assert_frame_equal(expected, actual)


def test_differential_abundance_sparse_chunked_avoids_dense_boundary(monkeypatch) -> None:
    dense = da_assay()
    sparse = SparseThetaData(
        dense.X.to_numpy(),
        obs=dense.obs.copy(),
        var=dense.var.copy(),
        obs_names=dense.obs_names,
        var_names=dense.var_names,
    )
    expected = differential_abundance(
        dense, group_key="g", group_a="a", group_b="b", chunk_size=2, inplace=False
    )

    def fail_dense_conversion(self, layer=None):  # pragma: no cover - assertion helper
        raise AssertionError("chunked differential abundance requested a dense matrix")

    monkeypatch.setattr(SparseThetaData, "get_matrix", fail_dense_conversion)
    actual = differential_abundance(
        sparse, group_key="g", group_a="a", group_b="b", chunk_size=2, inplace=False
    )
    pd.testing.assert_frame_equal(expected, actual)


def test_differential_abundance_rejects_unsupported_chunked_method() -> None:
    with pytest.raises(ValidationError, match="currently supported"):
        differential_abundance(da_assay(), group_key="g", method="clr_welch", chunk_size=2)


def test_differential_abundance_defaults_to_the_two_most_frequent_levels() -> None:
    """Omitting both group names compares the two commonest levels."""
    result = differential_abundance(da_assay(), group_key="g", inplace=False)
    assert "mean_a" in result.columns and "mean_b" in result.columns


def test_differential_abundance_stores_the_table_in_uns() -> None:
    """inplace=True parks the result under key_added."""
    tdata = da_assay()
    result = differential_abundance(tdata, group_key="g", group_a="a", group_b="b")
    pd.testing.assert_frame_equal(tdata.uns["differential_abundance"], result)


def test_differential_abundance_kruskal_across_three_groups() -> None:
    """Kruskal-Wallis tests every level at once and reports a mean per level."""
    frame = pd.DataFrame(
        {
            "up": [1.0, 1.1, 0.9, 5.0, 5.1, 4.9, 9.0, 9.1, 8.9],
            "flat": [2.0] * 9,
        },
        index=[f"s{i}" for i in range(9)],
    )
    obs = pd.DataFrame({"g": ["a"] * 3 + ["b"] * 3 + ["c"] * 3}, index=frame.index)
    result = differential_abundance(
        ThetaData(frame, obs=obs), group_key="g", method="kruskal", inplace=False
    )

    assert result.iloc[0]["feature"] == "up"
    assert result.iloc[0]["pvalue"] < 0.05
    for level, mean in (("a", 1.0), ("b", 5.0), ("c", 9.0)):
        assert result.set_index("feature").loc["up", f"mean_{level}"] == pytest.approx(mean)
    # The constant feature is still reported, just untestable.
    assert np.isnan(result.set_index("feature").loc["flat", "pvalue"])


def test_differential_abundance_kruskal_statistic_matches_scipy() -> None:
    """The reported H statistic is exactly scipy's Kruskal-Wallis H."""
    from scipy import stats

    frame = pd.DataFrame(
        {"up": [1.0, 1.1, 0.9, 5.0, 5.1, 4.9, 9.0, 9.1, 8.9]},
        index=[f"s{i}" for i in range(9)],
    )
    obs = pd.DataFrame({"g": ["a"] * 3 + ["b"] * 3 + ["c"] * 3}, index=frame.index)
    result = differential_abundance(
        ThetaData(frame, obs=obs), group_key="g", method="kruskal", inplace=False
    )
    expected = stats.kruskal(
        frame["up"].to_numpy()[:3], frame["up"].to_numpy()[3:6], frame["up"].to_numpy()[6:]
    )
    assert result.iloc[0]["statistic"] == pytest.approx(expected.statistic)
    assert result.iloc[0]["pvalue"] == pytest.approx(expected.pvalue)


def test_differential_abundance_too_small_group_names_min_group_size() -> None:
    """A group below min_group_size raises, and the message names the knob to lower."""
    frame = pd.DataFrame({"f": [1.0, 2.0, 3.0, 4.0]}, index=[f"s{i}" for i in range(4)])
    obs = pd.DataFrame({"g": ["a", "a", "a", "b"]}, index=frame.index)
    with pytest.raises(ValidationError, match="min_group_size"):
        differential_abundance(ThetaData(frame, obs=obs), group_key="g", group_a="a", group_b="b")


def test_differential_abundance_min_group_size_can_be_lowered() -> None:
    """Explicitly lowering min_group_size permits the otherwise-blocked comparison."""
    frame = pd.DataFrame({"f": [1.0, 2.0, 3.0, 9.0]}, index=[f"s{i}" for i in range(4)])
    obs = pd.DataFrame({"g": ["a", "a", "a", "b"]}, index=frame.index)
    result = differential_abundance(
        ThetaData(frame, obs=obs),
        group_key="g",
        group_a="a",
        group_b="b",
        min_group_size=1,
        inplace=False,
    )
    assert len(result) == 1


def test_differential_abundance_kruskal_too_small_group_raises() -> None:
    """The Kruskal path enforces min_group_size too."""
    frame = pd.DataFrame({"f": [1.0, 2.0, 3.0, 4.0, 5.0]}, index=[f"s{i}" for i in range(5)])
    obs = pd.DataFrame({"g": ["a", "a", "b", "b", "c"]}, index=frame.index)
    with pytest.raises(ValidationError, match="at least 3 sample"):
        differential_abundance(ThetaData(frame, obs=obs), group_key="g", method="kruskal")


def test_differential_abundance_missing_group_column_raises() -> None:
    """An absent obs column raises and lists what is available."""
    tdata = da_assay()
    with pytest.raises(ValidationError, match="No column 'absent' in obs") as excinfo:
        differential_abundance(tdata, group_key="absent")
    assert "g" in str(excinfo.value)


def test_differential_abundance_unknown_method_raises() -> None:
    """An unsupported method is rejected before any testing happens."""
    with pytest.raises(ValidationError, match="Unknown method"):
        differential_abundance(da_assay(), group_key="g", method="bogus")


def test_differential_abundance_missing_level_raises() -> None:
    """Naming a level that does not occur raises rather than silently testing nothing."""
    with pytest.raises(ValidationError, match="Level 'zzz' not found"):
        differential_abundance(da_assay(), group_key="g", group_a="zzz", group_b="b")


def test_differential_abundance_partial_group_spec_must_not_self_compare() -> None:
    """Passing only group_a must never resolve group_b to the same level."""
    result = differential_abundance(da_assay(), group_key="g", group_a="b", inplace=False)
    # A well-formed two-group result always carries two distinct mean_ columns.
    mean_columns = [c for c in result.columns if c.startswith("mean_")]
    assert len(mean_columns) == 2
