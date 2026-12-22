"""Tests for :mod:`thetaverse.taxonomy` — lineage splitting and feature collapsing.

Values are pinned analytically wherever a closed form exists (ln 2 for an even
two-feature Shannon, 0.5 for its Simpson, 5.0 for a 3-4-5 Euclidean distance,
and so on) so that a subtly wrong implementation fails rather than passes.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from thetaverse.core import ThetaData
from thetaverse.core.exceptions import ValidationError
from thetaverse.taxonomy import TAXONOMIC_RANKS, collapse_features, split_taxonomy

# --------------------------------------------------------------------------
# helpers

# ==========================================================================
# split_taxonomy
# ==========================================================================


def test_split_taxonomy_parses_prefixed_lineages() -> None:
    """Greengenes-style d__/p__ prefixes assign each element to its own rank."""
    result = split_taxonomy(pd.Series(["d__Bacteria;p__Bacillota;c__Bacilli"], index=["f1"]))
    assert result.loc["f1", "domain"] == "Bacteria"
    assert result.loc["f1", "phylum"] == "Bacillota"
    assert result.loc["f1", "class"] == "Bacilli"


def test_split_taxonomy_parses_bare_positional_lineages() -> None:
    """Without prefixes, position determines rank."""
    result = split_taxonomy(pd.Series(["Bacteria;Bacillota;Bacilli"], index=["f1"]))
    assert result.loc["f1", "domain"] == "Bacteria"
    assert result.loc["f1", "phylum"] == "Bacillota"
    assert result.loc["f1", "class"] == "Bacilli"


def test_split_taxonomy_always_returns_every_rank_column() -> None:
    """The frame is rectangular over TAXONOMIC_RANKS regardless of lineage depth."""
    result = split_taxonomy(pd.Series(["d__Bacteria"], index=["f1"]))
    assert list(result.columns) == list(TAXONOMIC_RANKS)


def test_split_taxonomy_backfills_with_the_nearest_known_ancestor() -> None:
    """Missing ranks read as 'Unclassified <nearest ancestor>', not a bare placeholder."""
    result = split_taxonomy(pd.Series(["d__Bacteria;p__Bacillota"], index=["f1"]))
    for rank in ("class", "order", "family", "genus", "species"):
        assert result.loc["f1", rank] == "Unclassified Bacillota"


def test_split_taxonomy_backfill_keeps_distinct_lineages_apart() -> None:
    """Two unrelated unassigned lineages must not collapse into one bucket."""
    result = split_taxonomy(
        pd.Series(["d__Bacteria;p__Bacillota", "d__Archaea;p__Euryarchaeota"], index=["f1", "f2"])
    )
    assert result.loc["f1", "genus"] != result.loc["f2", "genus"]
    assert result.loc["f1", "genus"] == "Unclassified Bacillota"
    assert result.loc["f2", "genus"] == "Unclassified Euryarchaeota"


def test_split_taxonomy_uses_bare_placeholder_when_nothing_is_known() -> None:
    """With no ancestor at all, the fill value stands alone."""
    result = split_taxonomy(pd.Series([""], index=["f1"]))
    assert (result.loc["f1"] == "Unclassified").all()


def test_split_taxonomy_honours_a_custom_fill_value() -> None:
    """fill_unclassified controls the placeholder prefix."""
    result = split_taxonomy(pd.Series(["d__Bacteria"], index=["f1"]), fill_unclassified="Unknown")
    assert result.loc["f1", "phylum"] == "Unknown Bacteria"


def test_split_taxonomy_accepts_a_plain_list() -> None:
    """A list input is coerced to a Series with a positional index."""
    result = split_taxonomy(["d__Bacteria;p__Bacillota"])
    assert result.iloc[0]["phylum"] == "Bacillota"


def test_split_taxonomy_ignores_empty_and_padded_fields() -> None:
    """Whitespace is stripped and empty fields do not consume a rank slot."""
    result = split_taxonomy(pd.Series([" d__Bacteria ; ; p__Bacillota "], index=["f1"]))
    assert result.loc["f1", "domain"] == "Bacteria"
    assert result.loc["f1", "phylum"] == "Bacillota"


def test_split_taxonomy_maps_k_prefix_to_domain() -> None:
    """Greengenes 'k__' (kingdom) is treated as the domain rank."""
    result = split_taxonomy(pd.Series(["k__Bacteria;p__Bacillota"], index=["f1"]))
    assert result.loc["f1", "domain"] == "Bacteria"


def test_split_taxonomy_respects_an_explicit_pipe_separator() -> None:
    """An explicit sep overrides detection, which is how MetaPhlAn input must be parsed."""
    result = split_taxonomy(
        pd.Series(
            ["Bacteria|Bacillota|Bacilli", "Archaea|Euryarchaeota|Halobacteria"],
            index=["f1", "f2"],
        ),
        sep="|",
    )
    assert result.loc["f1", "phylum"] == "Bacillota"
    assert result.loc["f2", "phylum"] == "Euryarchaeota"


def test_split_taxonomy_respects_an_explicit_tab_separator() -> None:
    """Tab-delimited lineages parse correctly when sep is given explicitly."""
    result = split_taxonomy(
        pd.Series(["Bacteria\tBacillota", "Archaea\tEuryarchaeota"], index=["f1", "f2"]),
        sep="\t",
    )
    assert result.loc["f1", "phylum"] == "Bacillota"
    assert result.loc["f2", "phylum"] == "Euryarchaeota"


def test_split_taxonomy_detects_semicolons_from_the_data() -> None:
    """With sep=None a semicolon-delimited lineage is detected correctly."""
    result = split_taxonomy(
        pd.Series(["Bacteria;Bacillota", "Archaea;Euryarchaeota"], index=["f1", "f2"])
    )
    assert result.loc["f1", "phylum"] == "Bacillota"
    assert result.loc["f2", "phylum"] == "Euryarchaeota"


@pytest.mark.parametrize("sep", ["|", "\t"])
def test_split_taxonomy_detects_non_semicolon_separators(sep: str) -> None:
    """sep=None must detect '|' and tab from multi-row input, not just single rows."""
    lineages = pd.Series(
        [sep.join(["Bacteria", "Bacillota"]), sep.join(["Archaea", "Euryarchaeota"])],
        index=["f1", "f2"],
    )
    result = split_taxonomy(lineages)
    assert result.loc["f1", "phylum"] == "Bacillota"


# ==========================================================================
# collapse_features
# ==========================================================================


def collapse_assay() -> ThetaData:
    """Four features in two genera, with one constant and one varying annotation."""
    frame = pd.DataFrame(
        [[1.0, 2.0, 3.0, 4.0], [5.0, 6.0, 7.0, 8.0]],
        index=["s0", "s1"],
        columns=["f0", "f1", "f2", "f3"],
    )
    var = pd.DataFrame(
        {
            "genus": ["G1", "G1", "G2", "G2"],
            "domain": ["Bacteria", "Bacteria", "Bacteria", "Bacteria"],
            "note": ["w", "x", "y", "z"],
        },
        index=frame.columns,
    )
    return ThetaData(frame, var=var, name="demo")


def test_collapse_features_sums_within_each_group() -> None:
    """Summing is the correct default for abundances: 1+2=3, 3+4=7 in sample s0."""
    result = collapse_features(collapse_assay(), by="genus")

    assert list(result.var_names) == ["G1", "G2"]
    assert result.X.loc["s0", "G1"] == pytest.approx(3.0)
    assert result.X.loc["s0", "G2"] == pytest.approx(7.0)
    assert result.X.loc["s1", "G1"] == pytest.approx(11.0)
    assert result.X.loc["s1", "G2"] == pytest.approx(15.0)


def test_collapse_features_preserves_the_sample_total() -> None:
    """A sum-collapse is a regrouping, so per-sample totals are unchanged."""
    source = collapse_assay()
    result = collapse_features(source, by="genus")
    np.testing.assert_allclose(result.X.sum(axis=1).to_numpy(), source.X.sum(axis=1).to_numpy())


def test_collapse_features_records_n_collapsed() -> None:
    """var.n_collapsed counts how many original features fed each group."""
    result = collapse_features(collapse_assay(), by="genus")
    assert result.var["n_collapsed"].to_dict() == {"G1": 2, "G2": 2}


def test_collapse_features_carries_constant_annotations_and_drops_varying_ones() -> None:
    """Only annotations constant within every group survive the aggregation."""
    result = collapse_features(collapse_assay(), by="genus")
    assert result.var["domain"].tolist() == ["Bacteria", "Bacteria"]
    assert "note" not in result.var.columns
    assert "genus" not in result.var.columns  # it became the feature axis


def test_collapse_features_leaves_the_source_assay_untouched() -> None:
    """Aggregation is irreversible, so it returns a new object without mutating."""
    source = collapse_assay()
    before = source.X.copy()
    collapse_features(source, by="genus")
    pd.testing.assert_frame_equal(source.X, before)
    assert source.n_vars == 4


def test_collapse_features_keeps_obs_and_names_the_result() -> None:
    """Sample metadata carries over and the new ThetaData gets a derived name."""
    source = collapse_assay()
    result = collapse_features(source, by="genus")
    assert result.obs.index.tolist() == source.obs.index.tolist()
    assert result.name == "demo by genus"
    assert result.assay_type == source.assay_type


@pytest.mark.parametrize(
    ("agg", "expected_g1"),
    [("sum", 3.0), ("mean", 1.5), ("max", 2.0)],
)
def test_collapse_features_supports_each_aggregation(agg: str, expected_g1: float) -> None:
    """sum/mean/max combine features 1.0 and 2.0 into 3.0/1.5/2.0 respectively."""
    result = collapse_features(collapse_assay(), by="genus", agg=agg)
    assert result.X.loc["s0", "G1"] == pytest.approx(expected_g1)


@pytest.mark.parametrize("agg", ["sum", "mean", "max"])
def test_collapse_features_chunked_matches_whole_matrix(agg: str) -> None:
    source = collapse_assay()
    expected = collapse_features(source, by="genus", agg=agg)
    actual = collapse_features(source, by="genus", agg=agg, chunk_size=1)
    pd.testing.assert_frame_equal(actual.X, expected.X)
    pd.testing.assert_frame_equal(actual.var, expected.var)


def test_collapse_features_derives_a_taxonomic_rank_from_a_lineage_column() -> None:
    """Collapsing by 'phylum' splits the lineage column on the fly."""
    frame = pd.DataFrame(
        [[1.0, 2.0, 3.0, 4.0], [5.0, 6.0, 7.0, 8.0]],
        index=["s0", "s1"],
        columns=["f0", "f1", "f2", "f3"],
    )
    var = pd.DataFrame(
        {
            "taxonomy": [
                "d__Bacteria;p__P1;g__G1",
                "d__Bacteria;p__P1;g__G2",
                "d__Bacteria;p__P2;g__G3",
                "d__Bacteria;p__P2;g__G4",
            ]
        },
        index=frame.columns,
    )
    result = collapse_features(ThetaData(frame, var=var), by="phylum")

    assert list(result.var_names) == ["P1", "P2"]
    assert result.X.loc["s0", "P1"] == pytest.approx(3.0)
    assert result.X.loc["s1", "P2"] == pytest.approx(15.0)
    assert result.var["n_collapsed"].tolist() == [2, 2]
    # The derived ancestor rank is constant within each phylum, so it is carried.
    assert result.var["domain"].tolist() == ["Bacteria", "Bacteria"]


def test_collapse_features_uses_an_explicit_lineage_key() -> None:
    """lineage_key names the lineage column when it is not one of the defaults."""
    frame = pd.DataFrame([[1.0, 2.0]], index=["s0"], columns=["f0", "f1"])
    var = pd.DataFrame(
        {"my_lineage": ["d__Bacteria;p__P1", "d__Bacteria;p__P1"]}, index=frame.columns
    )
    result = collapse_features(ThetaData(frame, var=var), by="phylum", lineage_key="my_lineage")
    assert list(result.var_names) == ["P1"]
    assert result.X.loc["s0", "P1"] == pytest.approx(3.0)


def test_collapse_features_min_group_size_drops_small_groups() -> None:
    """Groups formed from fewer than min_group_size features are discarded."""
    frame = pd.DataFrame(
        [[1.0, 2.0, 3.0, 4.0], [5.0, 6.0, 7.0, 8.0]],
        index=["s0", "s1"],
        columns=["f0", "f1", "f2", "f3"],
    )
    var = pd.DataFrame({"g": ["A", "A", "A", "B"]}, index=frame.columns)
    result = collapse_features(ThetaData(frame, var=var), by="g", min_group_size=2)

    assert list(result.var_names) == ["A"]
    assert result.var["n_collapsed"].tolist() == [3]
    assert result.X.loc["s0", "A"] == pytest.approx(6.0)


def test_collapse_features_min_group_size_that_excludes_everything_raises() -> None:
    """If nothing survives the threshold, that is an error rather than an empty tdata."""
    frame = pd.DataFrame([[1.0, 2.0]], index=["s0"], columns=["f0", "f1"])
    var = pd.DataFrame({"g": ["A", "B"]}, index=frame.columns)
    with pytest.raises(ValidationError, match="min_group_size"):
        collapse_features(ThetaData(frame, var=var), by="g", min_group_size=5)


def test_collapse_features_records_provenance_on_the_result() -> None:
    """The new ThetaData carries a provenance step describing the collapse."""
    result = collapse_features(collapse_assay(), by="genus")
    assert any("collapse_features" in str(r.operation) for r in result.provenance)


def test_collapse_features_missing_column_raises() -> None:
    """A grouping column that is neither present nor derivable raises."""
    frame = pd.DataFrame([[1.0, 2.0]], index=["s0"], columns=["f0", "f1"])
    with pytest.raises(ValidationError, match="No column 'absent' in var"):
        collapse_features(ThetaData(frame), by="absent")


def test_collapse_features_rank_without_a_lineage_column_raises() -> None:
    """Asking for a rank with nothing to derive it from explains how to fix it."""
    frame = pd.DataFrame([[1.0, 2.0]], index=["s0"], columns=["f0", "f1"])
    with pytest.raises(ValidationError, match="lineage_key"):
        collapse_features(ThetaData(frame), by="genus")


def test_collapse_features_rejects_an_unknown_aggregation() -> None:
    """Only sum/mean/max are supported."""
    with pytest.raises(ValidationError, match="agg must be"):
        collapse_features(collapse_assay(), by="genus", agg="median")


def test_collapse_features_operates_on_a_named_layer() -> None:
    """layer selects which matrix is aggregated, leaving X alone."""
    source = collapse_assay()
    source.set_layer("relative", source.X / source.X.to_numpy().sum(axis=1, keepdims=True))
    result = collapse_features(source, by="genus", layer="relative")

    expected = (1.0 + 2.0) / 10.0
    assert result.X.loc["s0", "G1"] == pytest.approx(expected)
