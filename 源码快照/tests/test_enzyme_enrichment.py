"""Tests for :mod:`thetaverse.enzyme._enrichment` — over-representation testing.

The 2x2 tables are small enough to write out by hand, so every enrichment
assertion is pinned to an exact value (1.6 = 8 / (10 * 10 / 20), 1.8 once the
background shrinks to 18) and every p-value is checked against
``scipy.stats.fisher_exact`` called on a table the test builds independently.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from thetaverse.core import ThetaData
from thetaverse.core.exceptions import ValidationError
from thetaverse.enzyme._enrichment import category_abundance, enrichment, significant_features

# --------------------------------------------------------------------------
# Fixtures
# --------------------------------------------------------------------------

#: 20 annotated features (10 in "A", 10 in "B") plus 3 that carry no label.
_A_FEATURES = [f"f{i:02d}" for i in range(10)]
_B_FEATURES = [f"f{i:02d}" for i in range(10, 20)]
_UNANNOTATED = ["f20", "f21", "f22"]
_ALL_FEATURES = _A_FEATURES + _B_FEATURES + _UNANNOTATED

#: 10 selected features: 8 of the 10 in "A", 2 of the 10 in "B".
_SELECTED = _A_FEATURES[:8] + _B_FEATURES[:2]


@pytest.fixture
def tdata() -> ThetaData:
    """A 4 x 23 tdata whose 'cog' column splits 20 features evenly into A and B."""
    values = np.arange(4 * len(_ALL_FEATURES), dtype=float).reshape(4, len(_ALL_FEATURES))
    X = pd.DataFrame(values, index=[f"s{i}" for i in range(4)], columns=_ALL_FEATURES)
    var = pd.DataFrame(
        {
            # np.nan, "" and "   " must all drop out of the universe.
            "cog": ["A"] * 10 + ["B"] * 10 + [np.nan, "", "   "],
            "empty_col": [np.nan] * len(_ALL_FEATURES),
        },
        index=_ALL_FEATURES,
    )
    return ThetaData(X, var=var, name="hits")


@pytest.fixture
def tiny_assay() -> ThetaData:
    """A 3 x 6 tdata with categories of size 3, 2 and 1 for min_category_size work."""
    features = ["g1", "g2", "g3", "g4", "g5", "g6"]
    X = pd.DataFrame(
        np.arange(3 * 6, dtype=float).reshape(3, 6),
        index=["s0", "s1", "s2"],
        columns=features,
    )
    var = pd.DataFrame({"cls": ["A", "A", "A", "B", "B", "C"]}, index=features)
    return ThetaData(X, var=var)


def _da_table() -> pd.DataFrame:
    """A hand-built differential-abundance result table."""
    return pd.DataFrame(
        {
            "feature": ["a", "b", "c", "d", "e", "f"],
            "pvalue": [0.0001, 0.002, 0.03, 0.15, 0.04, 0.045],
            "qvalue": [0.001, 0.010, 0.040, 0.200, 0.049, 0.050],
            "log2_fold_change": [2.0, -3.0, 0.5, 1.0, -1.5, 4.0],
        }
    )


@pytest.fixture
def da_assay() -> ThetaData:
    """A 2 x 6 tdata carrying the hand-built result table in uns."""
    X = pd.DataFrame(
        np.ones((2, 6)),
        index=["s0", "s1"],
        columns=["a", "b", "c", "d", "e", "f"],
    )
    return ThetaData(X, uns={"differential_abundance": _da_table()})


@pytest.fixture
def ca_assay() -> ThetaData:
    """A 6 x 4 tdata, 3 samples per group, whose 4 features collapse to 2 categories."""
    X = pd.DataFrame(
        [
            [1.0, 2.0, 10.0, 20.0],
            [2.0, 4.0, 11.0, 21.0],
            [3.0, 6.0, 12.0, 22.0],
            [40.0, 5.0, 1.0, 2.0],
            [50.0, 6.0, 2.0, 3.0],
            [60.0, 7.0, 3.0, 4.0],
        ],
        index=[f"s{i}" for i in range(6)],
        columns=["g1", "g2", "g3", "g4"],
    )
    obs = pd.DataFrame(
        {"group": ["control"] * 3 + ["case"] * 3, "batch": list("xyzxyz")},
        index=X.index,
    )
    var = pd.DataFrame({"cat": ["A", "A", "B", "B"]}, index=X.columns)
    return ThetaData(X, obs=obs, var=var, name="genes")


# --------------------------------------------------------------------------
# enrichment — the hand-computable 2x2 table
# --------------------------------------------------------------------------


def test_enrichment_counts_match_the_hand_built_2x2_table(tdata):
    """8 of 10 selected are in A, 10 of the 20-feature universe are A."""
    result = enrichment(tdata, _SELECTED, category_key="cog")
    row = result.set_index("category").loc["A"]

    assert int(row["n_in_set"]) == 8
    assert int(row["n_in_background"]) == 10
    assert int(row["set_size"]) == 10
    assert int(row["background_size"]) == 20


def test_enrichment_fold_is_exactly_ratio_over_expectation(tdata):
    """fold_enrichment == 8 / (10 * 10 / 20) == 1.6 exactly, not merely near it."""
    result = enrichment(tdata, _SELECTED, category_key="cog")
    row = result.set_index("category").loc["A"]

    assert row["fold_enrichment"] == 8 / (10 * 10 / 20)
    assert row["fold_enrichment"] == pytest.approx(1.6)


def test_enrichment_pvalue_equals_independent_fisher_exact(tdata):
    """The reported p equals fisher_exact on the table the test writes itself."""
    result = enrichment(tdata, _SELECTED, category_key="cog")
    row = result.set_index("category").loc["A"]

    # in-set/in-A = 8, in-set/not-A = 2, not-in-set/in-A = 2, neither = 8.
    expected = stats.fisher_exact([[8, 2], [2, 8]], alternative="greater")[1]
    assert row["pvalue"] == pytest.approx(expected)
    assert row["pvalue"] == pytest.approx(0.011507068782610578)
    assert row["odds_ratio"] == pytest.approx(16.0)


def test_enrichment_features_column_lists_exactly_the_set_members(tdata):
    """The features column names the intersection of the set and the category."""
    result = enrichment(tdata, _SELECTED, category_key="cog").set_index("category")

    assert result.loc["A", "features"] == ",".join(_A_FEATURES[:8])
    assert result.loc["B", "features"] == "f10,f11"


def test_enrichment_is_sorted_by_ascending_qvalue_with_q_never_below_p(tdata):
    """Rows come back q-ascending and BH never returns a q smaller than its p."""
    result = enrichment(tdata, _SELECTED, category_key="cog")

    assert result["category"].tolist() == ["A", "B"]
    assert result["qvalue"].is_monotonic_increasing
    assert (result["qvalue"] >= result["pvalue"] - 1e-12).all()
    # Two tests, A the smaller p: q_A = p_A * 2 / 1, q_B = p_B * 2 / 2.
    assert result.loc[0, "qvalue"] == pytest.approx(0.011507068782610578 * 2)
    assert result.loc[1, "qvalue"] == pytest.approx(0.9994533330446643)
    assert result.loc[0, "significant"]
    assert not result.loc[1, "significant"]


def test_enrichment_flat_category_has_fold_one_and_is_not_significant(tdata):
    """A set matching the background proportion gives fold 1.0 and q well above alpha."""
    balanced = _A_FEATURES[:5] + _B_FEATURES[:5]
    result = enrichment(tdata, balanced, category_key="cog").set_index("category")

    assert result.loc["A", "fold_enrichment"] == 1.0
    assert result.loc["B", "fold_enrichment"] == 1.0
    assert result.loc["A", "pvalue"] == pytest.approx(
        stats.fisher_exact([[5, 5], [5, 5]], alternative="greater")[1]
    )
    assert result.loc["A", "qvalue"] > 0.05
    assert not result["significant"].any()


def test_enrichment_excludes_unlabelled_features_from_the_universe(tdata):
    """NaN, empty and whitespace-only labels leave the universe at 20 of 23 features."""
    result = enrichment(tdata, _SELECTED, category_key="cog")

    assert tdata.n_vars == 23
    assert set(result["background_size"]) == {20}
    assert set(result["category"]) == {"A", "B"}


# --------------------------------------------------------------------------
# enrichment — background, min_category_size, alternative
# --------------------------------------------------------------------------


def test_restricting_the_background_raises_the_enrichment(tdata):
    """Dropping the two unselected A members lifts fold from 1.6 to exactly 1.8."""
    full = enrichment(tdata, _SELECTED, category_key="cog").set_index("category")

    # Universe of 18: the 10 selected features plus 8 further B members. Only
    # the 8 selected A features remain, so A is rarer in the background.
    restricted_universe = _SELECTED + _B_FEATURES[2:]
    restricted = enrichment(
        tdata, _SELECTED, category_key="cog", background=restricted_universe
    ).set_index("category")

    assert int(restricted.loc["A", "background_size"]) == 18
    assert int(restricted.loc["A", "n_in_background"]) == 8
    assert restricted.loc["A", "fold_enrichment"] == 8 / (10 * 8 / 18)
    assert restricted.loc["A", "fold_enrichment"] == pytest.approx(1.8)
    assert restricted.loc["A", "fold_enrichment"] > full.loc["A", "fold_enrichment"]

    expected = stats.fisher_exact([[8, 2], [0, 8]], alternative="greater")[1]
    assert restricted.loc["A", "pvalue"] == pytest.approx(expected)
    assert restricted.loc["A", "pvalue"] < full.loc["A", "pvalue"]


def test_min_category_size_skips_small_categories(tiny_assay):
    """The size-1 category C is dropped at the default threshold of 2."""
    selected = ["g1", "g2", "g6"]

    default = enrichment(tiny_assay, selected, category_key="cls")
    assert set(default["category"]) == {"A", "B"}
    # C is skipped from testing but still counts towards the universe.
    assert set(default["background_size"]) == {6}
    assert set(default["set_size"]) == {3}

    permissive = enrichment(tiny_assay, selected, category_key="cls", min_category_size=1)
    assert set(permissive["category"]) == {"A", "B", "C"}

    strict = enrichment(tiny_assay, selected, category_key="cls", min_category_size=3)
    assert set(strict["category"]) == {"A"}


def test_min_category_size_above_every_category_raises(tiny_assay):
    """When nothing survives the size filter the caller gets an actionable error."""
    with pytest.raises(ValidationError, match="at least 4 feature"):
        enrichment(tiny_assay, ["g1", "g2"], category_key="cls", min_category_size=4)


def test_two_sided_alternative_reports_depletion(tdata):
    """B is depleted (fold 0.4) and only 'two-sided' gives it a small p-value."""
    greater = enrichment(tdata, _SELECTED, category_key="cog").set_index("category")
    both = enrichment(tdata, _SELECTED, category_key="cog", alternative="two-sided").set_index(
        "category"
    )

    assert both.loc["B", "fold_enrichment"] == 2 / (10 * 10 / 20)
    assert both.loc["B", "fold_enrichment"] == pytest.approx(0.4)

    expected = stats.fisher_exact([[2, 8], [8, 2]], alternative="two-sided")[1]
    assert both.loc["B", "pvalue"] == pytest.approx(expected)
    assert both.loc["B", "pvalue"] == pytest.approx(0.023014137565221155)
    assert both.loc["B", "pvalue"] < greater.loc["B", "pvalue"]
    assert greater.loc["B", "pvalue"] > 0.99

    # Depletion is now callable, which the one-sided test cannot do.
    assert bool(both.loc["B", "significant"])
    assert not bool(greater.loc["B", "significant"])


# --------------------------------------------------------------------------
# enrichment — error paths
# --------------------------------------------------------------------------


def test_enrichment_unknown_category_key_raises(tdata):
    """A missing var column names itself and lists the available columns."""
    with pytest.raises(ValidationError, match="No column 'nope' in var"):
        enrichment(tdata, _SELECTED, category_key="nope")


def test_enrichment_empty_feature_set_raises(tdata):
    """An empty selection is refused rather than silently returning nothing."""
    with pytest.raises(ValidationError, match="feature set is empty"):
        enrichment(tdata, [], category_key="cog")


def test_enrichment_feature_outside_the_background_raises(tdata):
    """A selected feature absent from the universe makes the ratio undefined."""
    with pytest.raises(ValidationError, match="not in the background"):
        enrichment(tdata, [*_SELECTED, "ghost"], category_key="cog")


def test_enrichment_feature_outside_a_restricted_background_raises(tdata):
    """The subset check is against `background`, not against all of var_names."""
    with pytest.raises(ValidationError, match="not in the background"):
        enrichment(tdata, _SELECTED, category_key="cog", background=_A_FEATURES)


def test_enrichment_wholly_unannotated_column_raises(tdata):
    """An all-NaN category column has an empty universe and is reported as such."""
    with pytest.raises(ValidationError, match="No feature carries a 'empty_col' annotation"):
        enrichment(tdata, _SELECTED, category_key="empty_col")


def test_enrichment_unannotated_selection_raises(tdata):
    """Selecting only unlabelled features leaves nothing testable."""
    with pytest.raises(ValidationError, match="None of the 3 selected feature"):
        enrichment(tdata, _UNANNOTATED, category_key="cog")


@pytest.mark.parametrize("alternative", ["less", "two_sided", "greater ", ""])
def test_enrichment_bad_alternative_raises(tdata, alternative):
    """Only 'greater' and 'two-sided' are accepted."""
    with pytest.raises(ValidationError, match="alternative must be 'greater' or 'two-sided'"):
        enrichment(tdata, _SELECTED, category_key="cog", alternative=alternative)


# --------------------------------------------------------------------------
# significant_features
# --------------------------------------------------------------------------


def test_significant_features_orders_by_ascending_qvalue(da_assay):
    """Names come back q-ascending, and q == alpha is excluded by the strict cut."""
    assert significant_features(da_assay) == ["a", "b", "c", "e"]


@pytest.mark.parametrize(
    ("alpha", "expected"),
    [
        (0.05, ["a", "b", "c", "e"]),
        (0.045, ["a", "b", "c"]),
        (0.02, ["a", "b"]),
        (0.005, ["a"]),
        (0.0005, []),
    ],
)
def test_significant_features_alpha_filter(da_assay, alpha, expected):
    """alpha is a strict upper bound on qvalue."""
    assert significant_features(da_assay, alpha=alpha) == expected


@pytest.mark.parametrize(
    ("direction", "expected"),
    [
        ("any", ["a", "b", "c", "e"]),
        ("up", ["a", "c"]),
        ("down", ["b", "e"]),
    ],
)
def test_significant_features_direction_filter(da_assay, direction, expected):
    """'up' keeps positive log2 fold changes, 'down' keeps negative ones."""
    assert significant_features(da_assay, direction=direction) == expected


@pytest.mark.parametrize(
    ("min_log2fc", "expected"),
    [
        (0.0, ["a", "b", "c", "e"]),
        (0.5, ["a", "b", "c", "e"]),
        (1.0, ["a", "b", "e"]),
        (1.5, ["a", "b", "e"]),
        (2.0, ["a", "b"]),
        (5.0, []),
    ],
)
def test_significant_features_min_log2fc_uses_absolute_value(da_assay, min_log2fc, expected):
    """min_log2fc is an inclusive threshold on |log2_fold_change|."""
    assert significant_features(da_assay, min_log2fc=min_log2fc) == expected


def test_significant_features_combines_direction_and_magnitude(da_assay):
    """Direction and magnitude filters compose."""
    assert significant_features(da_assay, direction="down", min_log2fc=2.0) == ["b"]
    assert significant_features(da_assay, direction="up", min_log2fc=1.0) == ["a"]


def test_significant_features_missing_key_raises_keyerror(da_assay):
    """An absent result table is a KeyError that names the key and the fix."""
    with pytest.raises(KeyError, match="No differential-abundance table"):
        significant_features(da_assay, key="not_run")


def test_significant_features_non_table_raises(da_assay):
    """A uns entry that is not a result table is rejected before filtering."""
    da_assay.uns["junk"] = {"not": "a frame"}
    with pytest.raises(ValidationError, match="not a differential-abundance result table"):
        significant_features(da_assay, key="junk")


@pytest.mark.parametrize("direction", ["upward", "UP", "increase", ""])
def test_significant_features_bad_direction_raises(da_assay, direction):
    """Only 'any', 'up' and 'down' are accepted."""
    with pytest.raises(ValidationError, match="direction must be 'any', 'up' or 'down'"):
        significant_features(da_assay, direction=direction)


@pytest.mark.parametrize(
    "kwargs", [{"direction": "up"}, {"direction": "down"}, {"min_log2fc": 1.0}]
)
def test_directional_filter_on_a_kruskal_table_points_at_direction_any(da_assay, kwargs):
    """A multi-group table has no fold change; the error suggests direction='any'."""
    da_assay.uns["kw"] = pd.DataFrame(
        {
            "feature": ["a", "b"],
            "pvalue": [0.001, 0.5],
            "qvalue": [0.002, 0.5],
            "mean_x": [1.0, 2.0],
        }
    )
    with pytest.raises(ValidationError, match=r"use direction='any' with min_log2fc=0"):
        significant_features(da_assay, key="kw", **kwargs)

    # The same table is perfectly usable without a directional filter.
    assert significant_features(da_assay, key="kw") == ["a"]


def test_significant_features_reads_a_real_differential_abundance_run():
    """End to end: the helper picks up what differential_abundance actually wrote."""
    from thetaverse.differential import differential_abundance

    X = pd.DataFrame(
        {
            "hi_in_case": [10.0, 11.0, 12.0, 1.0, 2.0, 3.0],
            "lo_in_case": [1.0, 2.0, 3.0, 10.0, 11.0, 12.0],
            "flat": [5.0] * 6,
        },
        index=[f"s{i}" for i in range(6)],
    )
    obs = pd.DataFrame({"g": ["case"] * 3 + ["control"] * 3}, index=X.index)
    tdata = ThetaData(X, obs=obs)
    differential_abundance(tdata, group_key="g", group_a="case", group_b="control", method="ttest")

    assert set(significant_features(tdata)) == {"hi_in_case", "lo_in_case"}
    assert significant_features(tdata, direction="up") == ["hi_in_case"]
    assert significant_features(tdata, direction="down") == ["lo_in_case"]


# --------------------------------------------------------------------------
# category_abundance
# --------------------------------------------------------------------------


def test_category_abundance_sums_features_within_each_category(ca_assay):
    """A == g1 + g2 and B == g3 + g4, sample by sample."""
    collapsed = category_abundance(ca_assay, category_key="cat", inplace=False)

    assert collapsed.var_names.tolist() == ["A", "B"]
    assert collapsed.obs_names.tolist() == ca_assay.obs_names.tolist()
    assert collapsed.X["A"].tolist() == [3.0, 6.0, 9.0, 45.0, 56.0, 67.0]
    assert collapsed.X["B"].tolist() == [30.0, 32.0, 34.0, 3.0, 5.0, 7.0]
    assert collapsed.var["n_collapsed"].tolist() == [2, 2]


def test_category_abundance_honours_the_agg_argument(ca_assay):
    """agg='mean' halves the two-member sums; agg='max' takes the larger member."""
    means = category_abundance(ca_assay, category_key="cat", agg="mean", inplace=False)
    assert means.X["A"].tolist() == [1.5, 3.0, 4.5, 22.5, 28.0, 33.5]

    maxima = category_abundance(ca_assay, category_key="cat", agg="max", inplace=False)
    assert maxima.X["A"].tolist() == [2.0, 4.0, 6.0, 40.0, 50.0, 60.0]
    assert maxima.X["B"].tolist() == [20.0, 21.0, 22.0, 2.0, 3.0, 4.0]


@pytest.mark.parametrize("agg", ["sum", "mean", "max"])
def test_category_abundance_chunked_matches_whole_matrix(ca_assay, agg: str):
    expected = category_abundance(ca_assay, category_key="cat", agg=agg, inplace=False)
    actual = category_abundance(ca_assay, category_key="cat", agg=agg, chunk_size=1, inplace=False)
    pd.testing.assert_frame_equal(actual.X, expected.X)
    pd.testing.assert_frame_equal(actual.var, expected.var)


def test_category_abundance_chunked_propagates_to_category_test(ca_assay):
    expected = category_abundance(
        ca_assay, category_key="cat", group_key="group", method="ttest", inplace=False
    )
    actual = category_abundance(
        ca_assay,
        category_key="cat",
        group_key="group",
        method="ttest",
        chunk_size=1,
        inplace=False,
    )
    pd.testing.assert_frame_equal(actual.X, expected.X)
    pd.testing.assert_frame_equal(
        actual.uns["category_abundance"], expected.uns["category_abundance"]
    )
    assert actual.provenance[-1].parameters["chunk_size"] == 1


@pytest.mark.parametrize("chunk_size", [0, -1, True, 1.5])
def test_category_abundance_rejects_invalid_chunk_size(ca_assay, chunk_size: object):
    with pytest.raises(ValidationError, match="chunk_size"):
        category_abundance(ca_assay, category_key="cat", chunk_size=chunk_size, inplace=False)


def test_category_abundance_carries_obs_onto_the_collapsed_assay(ca_assay):
    """Sample metadata survives the collapse unchanged and in the same order."""
    collapsed = category_abundance(ca_assay, category_key="cat", inplace=False)

    pd.testing.assert_frame_equal(collapsed.obs, ca_assay.obs)


def test_category_abundance_without_group_key_runs_no_test(ca_assay):
    """No group_key means a plain collapse: nothing is written to uns."""
    collapsed = category_abundance(ca_assay, category_key="cat", inplace=False)

    assert "category_abundance" not in collapsed.uns


def test_category_abundance_with_group_key_stores_the_test_under_key_added(ca_assay):
    """group_key triggers differential abundance on the collapsed categories."""
    collapsed = category_abundance(
        ca_assay, category_key="cat", group_key="group", method="ttest", inplace=False
    )

    result = collapsed.uns["category_abundance"]
    assert isinstance(result, pd.DataFrame)
    assert set(result["feature"]) == {"A", "B"}
    assert len(result) == 2
    # Both categories separate the groups cleanly (3 vs 3 with tiny variance).
    assert bool(result["significant"].all())
    assert (result["qvalue"] >= result["pvalue"] - 1e-12).all()


def test_category_abundance_respects_a_custom_key_added(ca_assay):
    """key_added names the uns entry on the returned tdata."""
    collapsed = category_abundance(
        ca_assay,
        category_key="cat",
        group_key="group",
        method="ttest",
        key_added="cat_da",
        inplace=False,
    )

    assert "cat_da" in collapsed.uns
    assert "category_abundance" not in collapsed.uns


def test_category_abundance_inplace_stores_the_assay_on_the_source(ca_assay):
    """inplace=True parks the collapsed tdata in the source's uns under <key>_assay."""
    assert "cat_assay" not in ca_assay.uns

    collapsed = category_abundance(ca_assay, category_key="cat", inplace=True)

    assert ca_assay.uns["cat_assay"] is collapsed
    # The source matrix itself is untouched by the collapse.
    assert ca_assay.var_names.tolist() == ["g1", "g2", "g3", "g4"]


def test_category_abundance_inplace_false_leaves_the_source_alone(ca_assay):
    """inplace=False writes nothing back to the source tdata."""
    category_abundance(ca_assay, category_key="cat", inplace=False)

    assert "cat_assay" not in ca_assay.uns


def test_category_abundance_records_provenance(ca_assay):
    """The differential step is logged on the collapsed tdata's provenance."""
    collapsed = category_abundance(
        ca_assay, category_key="cat", group_key="group", method="ttest", inplace=False
    )

    operations = [record.operation for record in collapsed.provenance]
    assert "tl.category_abundance" in operations


def test_category_abundance_missing_category_key_raises(ca_assay):
    """A missing var column is reported before any work is done."""
    with pytest.raises(ValidationError, match="No column 'missing' in var"):
        category_abundance(ca_assay, category_key="missing")


def test_category_abundance_bad_agg_raises(ca_assay):
    """The aggregation name is validated by the collapse step."""
    with pytest.raises(ValidationError, match="agg must be 'sum', 'mean' or 'max'"):
        category_abundance(ca_assay, category_key="cat", agg="median", inplace=False)


def test_category_abundance_feeds_enrichment_free_analysis(ca_assay):
    """The collapsed tdata is a normal tdata: enrichment-free DA on it agrees."""
    from thetaverse.differential import differential_abundance

    collapsed = category_abundance(ca_assay, category_key="cat", inplace=False)
    direct = differential_abundance(collapsed, group_key="group", method="ttest", inplace=False)
    via = category_abundance(
        ca_assay, category_key="cat", group_key="group", method="ttest", inplace=False
    ).uns["category_abundance"]

    pd.testing.assert_frame_equal(direct, via)
