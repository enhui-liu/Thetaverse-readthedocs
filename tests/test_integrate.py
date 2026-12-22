"""Tests for :mod:`thetaverse.integrate._integrate`."""

from __future__ import annotations

import logging

import numpy as np
import pandas as pd
import pytest
from scipy import sparse as scipy_sparse

from thetaverse.core.exceptions import ValidationError
from thetaverse.core.thetadata import SparseThetaData, ThetaData
from thetaverse.integrate._integrate import (
    batch_summary,
    correct_batch_effect,
    merge_tdata,
    shared_features,
)

# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------


def _assay(values, samples, features, **kwargs):
    """Build a ThetaData from a nested list plus explicit axis labels."""
    frame = pd.DataFrame(np.asarray(values, dtype=float), index=samples, columns=features)
    return ThetaData(frame, **kwargs)


# --------------------------------------------------------------------------
# shared_features
# --------------------------------------------------------------------------


def test_shared_features_uses_first_assay_order_not_sorted_order():
    """The intersection comes back in the first tdata's column order, not sorted."""
    first = _assay([[1.0, 2.0, 3.0]], ["s1"], ["z", "a", "m"])
    second = _assay([[4.0, 5.0, 6.0]], ["s2"], ["a", "z", "q"])

    result = shared_features([first, second])

    assert result == ["z", "a"]
    assert result != sorted(result)


def test_shared_features_empty_input_returns_empty_list():
    """No assays means no shared features, and no exception."""
    assert shared_features([]) == []


def test_shared_features_single_assay_returns_all_its_features():
    """With one tdata every feature is trivially shared, in its own order."""
    only = _assay([[1.0, 2.0]], ["s1"], ["b", "a"])
    assert shared_features([only]) == ["b", "a"]


def test_shared_features_three_assays_intersects_all_of_them():
    """A feature missing from any single tdata drops out of the intersection."""
    a = _assay([[1.0, 2.0, 3.0]], ["s1"], ["z", "a", "m"])
    b = _assay([[1.0, 2.0, 3.0]], ["s2"], ["a", "z", "m"])
    c = _assay([[1.0, 2.0]], ["s3"], ["z", "a"])
    assert shared_features([a, b, c]) == ["z", "a"]


# --------------------------------------------------------------------------
# merge_tdata -- outer join
# --------------------------------------------------------------------------


def test_merge_outer_join_takes_the_union_and_fills_absent_cells():
    """Outer join keeps every feature and writes fill_value into the gaps."""
    a = _assay([[1.0, 2.0]], ["s1"], ["f1", "f2"])
    b = _assay([[3.0, 4.0]], ["s2"], ["f2", "f3"])

    merged = merge_tdata({"cohortA": a, "cohortB": b})

    assert list(merged.var_names) == ["f1", "f2", "f3"]
    assert merged.shape == (2, 3)
    # The exact filled cells: s1 never saw f3, s2 never saw f1.
    assert merged.X.loc["s1", "f3"] == 0.0
    assert merged.X.loc["s2", "f1"] == 0.0
    # And the observed cells survive untouched.
    assert merged.X.loc["s1", "f1"] == 1.0
    assert merged.X.loc["s1", "f2"] == 2.0
    assert merged.X.loc["s2", "f2"] == 3.0
    assert merged.X.loc["s2", "f3"] == 4.0


def test_merge_outer_join_sets_batch_column_and_preserves_cohort_order():
    """obs[batch_key] labels each sample and rows stay in cohort-by-cohort order."""
    a = _assay([[1.0], [2.0], [3.0]], ["a2", "a1", "a3"], ["f1"])
    b = _assay([[4.0], [5.0]], ["b2", "b1"], ["f1"])

    merged = merge_tdata({"first": a, "second": b}, batch_key="cohort")

    # Order within a cohort is preserved verbatim, and cohorts follow the
    # mapping's insertion order -- nothing is sorted.
    assert list(merged.obs_names) == ["a2", "a1", "a3", "b2", "b1"]
    assert merged.obs["cohort"].tolist() == ["first", "first", "first", "second", "second"]
    assert merged.X["f1"].tolist() == [1.0, 2.0, 3.0, 4.0, 5.0]


def test_merge_fill_value_nan_yields_nan_not_zero():
    """fill_value=nan leaves the gap missing instead of asserting a zero."""
    a = _assay([[1.0]], ["s1"], ["f1"])
    b = _assay([[2.0]], ["s2"], ["f2"])

    merged = merge_tdata({"A": a, "B": b}, fill_value=float("nan"))

    assert np.isnan(merged.X.loc["s1", "f2"])
    assert np.isnan(merged.X.loc["s2", "f1"])
    assert merged.X.loc["s1", "f1"] == 1.0


def test_merge_custom_fill_value_is_used_verbatim():
    """A non-zero fill_value appears exactly as given in the absent cells."""
    a = _assay([[1.0]], ["s1"], ["f1"])
    b = _assay([[2.0]], ["s2"], ["f2"])

    merged = merge_tdata({"A": a, "B": b}, fill_value=-7.5)

    assert merged.X.loc["s1", "f2"] == -7.5


def test_merge_sparse_outer_union_preserves_csr_storage_and_labels():
    """The sparse path remaps features without materialising a dense frame."""
    a = SparseThetaData(
        scipy_sparse.csr_matrix([[1.0, 0.0], [0.0, 2.0]]),
        obs_names=["s1", "s2"],
        var_names=["a", "b"],
        assay_type="taxonomy",
    )
    b = SparseThetaData(
        scipy_sparse.csr_matrix([[3.0, 0.0]]),
        obs_names=["s3"],
        var_names=["b", "c"],
        assay_type="taxonomy",
    )

    merged = merge_tdata({"A": a, "B": b}, sparse=True)

    assert isinstance(merged, SparseThetaData)
    assert merged.is_sparse
    assert merged.shape == (3, 3)
    assert merged.var_names.tolist() == ["a", "b", "c"]
    np.testing.assert_allclose(
        merged.to_scipy().toarray(),
        [[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 3.0, 0.0]],
    )
    assert merged.obs_names.tolist() == ["s1", "s2", "s3"]
    assert merged.obs["batch"].tolist() == ["A", "A", "B"]
    assert merged.provenance[-1].parameters["sparse"] is True


def test_merge_sparse_inner_join_and_sample_prefix_follow_dense_semantics():
    """Inner feature ordering and prefixed sample labels match the dense API."""
    a = SparseThetaData(
        scipy_sparse.csr_matrix([[1.0, 2.0]]),
        obs_names=["s1"],
        var_names=["z", "a"],
    )
    b = SparseThetaData(
        scipy_sparse.csr_matrix([[3.0, 4.0]]),
        obs_names=["s1"],
        var_names=["a", "z"],
    )

    merged = merge_tdata({"A": a, "B": b}, join="inner", sparse=True, sample_prefix=True)

    assert merged.var_names.tolist() == ["z", "a"]
    assert merged.obs_names.tolist() == ["A_s1", "B_s1"]
    np.testing.assert_allclose(merged.to_scipy().toarray(), [[1.0, 2.0], [4.0, 3.0]])


def test_merge_sparse_rejects_nonzero_fill_value():
    """Implicit sparse gaps are zero-only, so custom fills fail explicitly."""
    assay = SparseThetaData(scipy_sparse.csr_matrix([[1.0]]), obs_names=["s1"], var_names=["f1"])
    with pytest.raises(ValidationError, match="sparse=True requires fill_value=0"):
        merge_tdata({"A": assay}, sparse=True, fill_value=np.nan)


# --------------------------------------------------------------------------
# merge_tdata -- inner join
# --------------------------------------------------------------------------


def test_merge_inner_join_keeps_only_shared_features_in_first_cohort_order():
    """Inner join drops cohort-private features and keeps no filled cells."""
    a = _assay([[1.0, 2.0, 3.0]], ["s1"], ["z", "a", "private"])
    b = _assay([[4.0, 5.0, 6.0]], ["s2"], ["a", "z", "other"])

    merged = merge_tdata({"A": a, "B": b}, join="inner")

    assert list(merged.var_names) == ["z", "a"]
    assert merged.X.loc["s1"].tolist() == [1.0, 2.0]
    assert merged.X.loc["s2"].tolist() == [5.0, 4.0]


def test_merge_inner_join_raises_when_cohorts_share_no_features():
    """An empty intersection is an error, not a zero-column result."""
    a = _assay([[1.0]], ["s1"], ["f1"])
    b = _assay([[2.0]], ["s2"], ["f2"])

    with pytest.raises(ValidationError, match="inner join leaves no features"):
        merge_tdata({"A": a, "B": b}, join="inner")


# --------------------------------------------------------------------------
# merge_tdata -- input shapes and validation
# --------------------------------------------------------------------------


def test_merge_sequence_input_labels_batches_positionally():
    """A bare sequence gets batch0/batch1/... labels in sequence order."""
    a = _assay([[1.0], [2.0]], ["s1", "s2"], ["f1"])
    b = _assay([[3.0]], ["s3"], ["f1"])
    c = _assay([[4.0]], ["s4"], ["f1"])

    merged = merge_tdata([a, b, c])

    assert merged.obs["batch"].tolist() == ["batch0", "batch0", "batch1", "batch2"]
    assert merged.provenance[-1].parameters["batches"] == ["batch0", "batch1", "batch2"]


@pytest.mark.parametrize("bad_join", ["left", "right", "OUTER", "", "union"])
def test_merge_rejects_unknown_join(bad_join):
    """join is restricted to exactly 'outer' and 'inner'."""
    a = _assay([[1.0]], ["s1"], ["f1"])
    with pytest.raises(ValidationError, match="join must be 'outer' or 'inner'"):
        merge_tdata({"A": a}, join=bad_join)


@pytest.mark.parametrize("empty", [{}, []])
def test_merge_rejects_empty_input(empty):
    """Merging nothing is an error rather than an empty tdata."""
    with pytest.raises(ValidationError, match="at least one tdata"):
        merge_tdata(empty)


@pytest.mark.parametrize(
    ("payload", "type_name"),
    [
        (pd.DataFrame([[1.0]], index=["s1"], columns=["f1"]), "DataFrame"),
        ([1, 2, 3], "list"),
        (None, "NoneType"),
    ],
)
def test_merge_rejects_non_thetadata_inputs(payload, type_name):
    """Anything that is not a ThetaData is rejected by name and type."""
    good = _assay([[1.0]], ["s1"], ["f1"])
    with pytest.raises(ValidationError, match=f"'bad' is not a ThetaData, got {type_name}"):
        merge_tdata({"good": good, "bad": payload})


def test_merge_duplicate_sample_names_raise_and_point_at_sample_prefix():
    """Colliding sample names abort the merge with a fix named in the message."""
    a = _assay([[1.0]], ["s1"], ["f1"])
    b = _assay([[2.0]], ["s1"], ["f1"])

    with pytest.raises(ValidationError, match="sample_prefix"):
        merge_tdata({"A": a, "B": b})


def test_merge_sample_prefix_disambiguates_and_renames_obs_too():
    """sample_prefix=True prefixes the matrix rows and the obs index alike."""
    a = ThetaData(
        pd.DataFrame([[1.0]], index=["s1"], columns=["f1"]),
        obs=pd.DataFrame({"site": ["gut"]}, index=["s1"]),
    )
    b = ThetaData(
        pd.DataFrame([[2.0]], index=["s1"], columns=["f1"]),
        obs=pd.DataFrame({"site": ["oral"]}, index=["s1"]),
    )

    merged = merge_tdata({"A": a, "B": b}, sample_prefix=True)

    assert list(merged.obs_names) == ["A_s1", "B_s1"]
    assert list(merged.obs.index) == ["A_s1", "B_s1"]
    # obs travelled with its sample rather than being reindexed onto NaN.
    assert merged.obs["site"].tolist() == ["gut", "oral"]
    assert merged.obs["batch"].tolist() == ["A", "B"]
    assert merged.X["f1"].tolist() == [1.0, 2.0]


# --------------------------------------------------------------------------
# merge_tdata -- var annotations
# --------------------------------------------------------------------------


def test_merge_carries_consistent_var_column_and_drops_disagreeing_one():
    """A var column agreeing across cohorts survives; a conflicting one is dropped."""
    a = ThetaData(
        pd.DataFrame([[1.0, 2.0]], index=["s1"], columns=["z", "a"]),
        var=pd.DataFrame(
            {"kingdom": ["Bacteria", "Archaea"], "db": ["v1", "v1"]}, index=["z", "a"]
        ),
    )
    b = ThetaData(
        pd.DataFrame([[3.0, 4.0]], index=["s2"], columns=["a", "q"]),
        # 'a' keeps the same kingdom (consistent) but a different db (conflict).
        var=pd.DataFrame(
            {"kingdom": ["Archaea", "Bacteria"], "db": ["v2", "v2"]}, index=["a", "q"]
        ),
    )

    merged = merge_tdata({"A": a, "B": b})

    assert "kingdom" in merged.var.columns
    assert merged.var.loc["z", "kingdom"] == "Bacteria"
    assert merged.var.loc["a", "kingdom"] == "Archaea"
    assert merged.var.loc["q", "kingdom"] == "Bacteria"
    # 'db' disagrees for feature 'a', so it must be absent -- not silently
    # resolved to the first cohort's value.
    assert "db" not in merged.var.columns


def test_merge_var_column_present_in_only_one_cohort_is_kept():
    """A column only one cohort annotates cannot disagree, so it is carried."""
    a = ThetaData(
        pd.DataFrame([[1.0]], index=["s1"], columns=["f1"]),
        var=pd.DataFrame({"note": ["only-here"]}, index=["f1"]),
    )
    b = ThetaData(
        pd.DataFrame([[2.0]], index=["s2"], columns=["f2"]),
        var=pd.DataFrame({"other": ["x"]}, index=["f2"]),
    )

    merged = merge_tdata({"A": a, "B": b})

    assert merged.var.loc["f1", "note"] == "only-here"
    assert merged.var.loc["f2", "other"] == "x"
    assert pd.isna(merged.var.loc["f2", "note"])


# --------------------------------------------------------------------------
# merge_tdata -- assay_type, layer, provenance
# --------------------------------------------------------------------------


def test_merge_assay_type_is_the_common_value_when_inputs_agree():
    """Agreeing inputs hand their assay_type through to the result."""
    a = _assay([[1.0]], ["s1"], ["f1"], assay_type="taxonomy")
    b = _assay([[2.0]], ["s2"], ["f1"], assay_type="taxonomy")
    assert merge_tdata({"A": a, "B": b}).assay_type == "taxonomy"


def test_merge_assay_type_falls_back_to_feature_when_inputs_disagree():
    """Mixed tdata types collapse to the neutral 'feature' label."""
    a = _assay([[1.0]], ["s1"], ["f1"], assay_type="taxonomy")
    b = _assay([[2.0]], ["s2"], ["f1"], assay_type="gene")
    assert merge_tdata({"A": a, "B": b}).assay_type == "feature"


@pytest.mark.parametrize("types", [("taxonomy", "taxonomy"), ("taxonomy", "gene")])
def test_merge_explicit_assay_type_overrides_inference(types):
    """An explicit assay_type wins whether or not the inputs agree."""
    a = _assay([[1.0]], ["s1"], ["f1"], assay_type=types[0])
    b = _assay([[2.0]], ["s2"], ["f1"], assay_type=types[1])
    assert merge_tdata({"A": a, "B": b}, assay_type="arg").assay_type == "arg"


def test_merge_layer_merges_the_named_layer_instead_of_x():
    """layer= concatenates that layer's values, leaving X out of it."""
    a = _assay([[1.0, 2.0]], ["s1"], ["f1", "f2"])
    a.layers["clr"] = pd.DataFrame([[10.0, 20.0]], index=["s1"], columns=["f1", "f2"])
    b = _assay([[3.0, 4.0]], ["s2"], ["f1", "f2"])
    b.layers["clr"] = pd.DataFrame([[30.0, 40.0]], index=["s2"], columns=["f1", "f2"])

    merged = merge_tdata({"A": a, "B": b}, layer="clr")

    assert merged.X.loc["s1"].tolist() == [10.0, 20.0]
    assert merged.X.loc["s2"].tolist() == [30.0, 40.0]
    # The source layers are not carried across, only the merged matrix.
    assert list(merged.layers) == []
    assert merged.provenance[-1].parameters["layer"] == "clr"


def test_merge_missing_layer_raises_keyerror():
    """Asking for a layer no cohort has is a KeyError from get_matrix."""
    a = _assay([[1.0]], ["s1"], ["f1"])
    b = _assay([[2.0]], ["s2"], ["f1"])
    with pytest.raises(KeyError, match="No layer 'nope'"):
        merge_tdata({"A": a, "B": b}, layer="nope")


def test_merge_records_provenance_with_batch_labels():
    """The merged tdata carries exactly one 'tl.merge_tdata' record naming the cohorts."""
    a = _assay([[1.0]], ["s1"], ["f1"])
    b = _assay([[2.0]], ["s2"], ["f2"])

    merged = merge_tdata({"cohortA": a, "cohortB": b}, join="outer", batch_key="study")

    assert merged.provenance.operations() == ["tl.merge_tdata"]
    record = merged.provenance[-1]
    assert record.operation == "tl.merge_tdata"
    assert record.parameters["batches"] == ["cohortA", "cohortB"]
    assert record.parameters["join"] == "outer"
    assert record.parameters["batch_key"] == "study"
    assert record.notes == "2 cohort(s) -> 2 sample(s) x 2 feature(s)"


# --------------------------------------------------------------------------
# correct_batch_effect -- center
# --------------------------------------------------------------------------


def _offset_assay():
    """Batch B is batch A shifted by a known per-feature constant (+5, -4)."""
    values = [
        [1.0, 10.0],
        [2.0, 20.0],
        [3.0, 30.0],
        [6.0, 6.0],
        [7.0, 16.0],
        [8.0, 26.0],
    ]
    samples = ["a1", "a2", "a3", "b1", "b2", "b3"]
    frame = pd.DataFrame(values, index=samples, columns=["f1", "f2"])
    obs = pd.DataFrame({"batch": ["A", "A", "A", "B", "B", "B"]}, index=samples)
    return ThetaData(frame, obs=obs)


def test_center_equalises_batch_means_and_leaves_the_global_mean_alone():
    """Centering makes both batches share the global per-feature mean exactly."""
    tdata = _offset_assay()
    before_global = tdata.X.mean(axis=0)
    # Hand-computed: f1 = 27/6 = 4.5, f2 = 108/6 = 18.
    assert before_global["f1"] == pytest.approx(4.5)
    assert before_global["f2"] == pytest.approx(18.0)

    out = correct_batch_effect(tdata, method="center")

    batch = out.obs["batch"]
    mean_a = out.X.loc[batch == "A"].mean(axis=0)
    mean_b = out.X.loc[batch == "B"].mean(axis=0)
    np.testing.assert_allclose(mean_a.to_numpy(), mean_b.to_numpy(), atol=1e-9)
    # The defining property: batch means agree *at the global mean*, which is
    # itself untouched by the adjustment.
    np.testing.assert_allclose(out.X.mean(axis=0).to_numpy(), before_global.to_numpy(), atol=1e-9)
    np.testing.assert_allclose(mean_a.to_numpy(), np.array([4.5, 18.0]), atol=1e-9)


def test_center_output_is_the_hand_computed_shift():
    """Every corrected cell equals value - batch_mean + global_mean."""
    tdata = _offset_assay()
    out = correct_batch_effect(tdata, method="center")

    # Batch A means (2, 20), batch B means (7, 16); global (4.5, 18).
    expected = np.array(
        [
            [1 - 2 + 4.5, 10 - 20 + 18],
            [2 - 2 + 4.5, 20 - 20 + 18],
            [3 - 2 + 4.5, 30 - 20 + 18],
            [6 - 7 + 4.5, 6 - 16 + 18],
            [7 - 7 + 4.5, 16 - 16 + 18],
            [8 - 7 + 4.5, 26 - 16 + 18],
        ]
    )
    np.testing.assert_allclose(out.X.to_numpy(), expected, atol=1e-12)


def test_center_removes_a_pure_batch_offset_making_the_batches_identical():
    """Two batches differing only by a constant become numerically identical."""
    tdata = _offset_assay()
    out = correct_batch_effect(tdata, method="center")
    batch = out.obs["batch"]
    np.testing.assert_allclose(
        out.X.loc[batch == "A"].to_numpy(), out.X.loc[batch == "B"].to_numpy(), atol=1e-9
    )


# --------------------------------------------------------------------------
# correct_batch_effect -- standardize
# --------------------------------------------------------------------------


def _variance_assay():
    """f1 has batch sds 1 and 5; f2 is constant inside batch A."""
    frame = pd.DataFrame(
        {"f1": [1.0, 3.0, 10.0, 20.0], "f2": [7.0, 7.0, 1.0, 9.0]},
        index=["a1", "a2", "b1", "b2"],
    )
    obs = pd.DataFrame({"batch": ["A", "A", "B", "B"]}, index=frame.index)
    return ThetaData(frame, obs=obs)


def test_standardize_equalises_per_feature_standard_deviations():
    """Both batches end up at the global per-feature sd for a varying feature."""
    tdata = _variance_assay()
    global_std = float(tdata.X["f1"].std(ddof=0))
    # Hand-checked: values 1,3,10,20 -> mean 8.5, variance 55.25.
    assert global_std == pytest.approx(np.sqrt(55.25))

    out = correct_batch_effect(tdata, method="standardize")

    batch = out.obs["batch"]
    std_a = float(out.X.loc[batch == "A", "f1"].std(ddof=0))
    std_b = float(out.X.loc[batch == "B", "f1"].std(ddof=0))
    assert std_a == pytest.approx(std_b, abs=1e-9)
    assert std_a == pytest.approx(global_std, abs=1e-9)


def test_standardize_centres_a_within_batch_constant_feature_without_nan():
    """A feature with zero within-batch spread is centred only, never divided by zero."""
    tdata = _variance_assay()
    out = correct_batch_effect(tdata, method="standardize")

    assert np.isfinite(out.X.to_numpy()).all()
    # Global mean of f2 = (7 + 7 + 1 + 9) / 4 = 6; batch A is constant so it
    # collapses onto that mean rather than being rescaled.
    np.testing.assert_allclose(out.X.loc[["a1", "a2"], "f2"].to_numpy(), [6.0, 6.0], atol=1e-12)
    # Batch B keeps its spread, rescaled to the global sd of f2 (= 3).
    assert float(out.X.loc[["b1", "b2"], "f2"].std(ddof=0)) == pytest.approx(3.0, abs=1e-9)


def test_standardize_output_matches_the_hand_computed_rescaling():
    """Every f1 cell equals (value - batch_mean) * global_sd / batch_sd + global_mean."""
    tdata = _variance_assay()
    out = correct_batch_effect(tdata, method="standardize")

    g_std = np.sqrt(55.25)
    expected = np.array(
        [
            (1 - 2) * g_std / 1.0 + 8.5,
            (3 - 2) * g_std / 1.0 + 8.5,
            (10 - 15) * g_std / 5.0 + 8.5,
            (20 - 15) * g_std / 5.0 + 8.5,
        ]
    )
    np.testing.assert_allclose(out.X["f1"].to_numpy(), expected, atol=1e-12)


def test_standardize_with_a_single_sample_batch_raises_and_names_center():
    """One sample gives no within-batch spread, so standardize refuses and suggests center."""
    frame = pd.DataFrame({"f1": [1.0, 3.0, 10.0]}, index=["a1", "a2", "b1"])
    obs = pd.DataFrame({"batch": ["A", "A", "B"]}, index=frame.index)
    tdata = ThetaData(frame, obs=obs)

    with pytest.raises(ValidationError, match="center"):
        correct_batch_effect(tdata, method="standardize")

    # The same data is fine for a location-only adjustment.
    out = correct_batch_effect(tdata, method="center")
    assert float(out.X.loc["b1", "f1"]) == pytest.approx(float(tdata.X["f1"].mean()))


# --------------------------------------------------------------------------
# correct_batch_effect -- validation and guard rails
# --------------------------------------------------------------------------


@pytest.mark.parametrize("bad_method", ["combat", "scale", "CENTER", ""])
def test_correct_batch_effect_rejects_unknown_method(bad_method):
    """method is restricted to exactly 'center' and 'standardize'."""
    tdata = _offset_assay()
    with pytest.raises(ValidationError, match="method must be 'center' or 'standardize'"):
        correct_batch_effect(tdata, method=bad_method)


def test_correct_batch_effect_requires_the_batch_column():
    """A missing batch column names the key and lists what is available."""
    frame = pd.DataFrame({"f1": [1.0, 2.0]}, index=["s1", "s2"])
    tdata = ThetaData(frame, obs=pd.DataFrame({"site": ["gut", "oral"]}, index=["s1", "s2"]))

    with pytest.raises(ValidationError, match=r"No column 'batch' in obs\. Available: \['site'\]"):
        correct_batch_effect(tdata)


def test_correct_batch_effect_rejects_a_missing_batch_label():
    """A NaN batch label cannot be corrected and is reported by sample name."""
    frame = pd.DataFrame({"f1": [1.0, 2.0, 3.0]}, index=["s1", "s2", "s3"])
    obs = pd.DataFrame({"batch": ["A", None, "B"]}, index=frame.index)
    tdata = ThetaData(frame, obs=obs)

    with pytest.raises(ValidationError, match=r"is missing for 1 sample\(s\): \['s2'\]"):
        correct_batch_effect(tdata)


def test_correct_batch_effect_requires_group_key_to_exist():
    """An unknown group_key is an error before any correction happens."""
    tdata = _offset_assay()
    with pytest.raises(ValidationError, match="No column 'nope' in obs"):
        correct_batch_effect(tdata, group_key="nope")


def test_group_key_confounding_warns_but_still_corrects(caplog):
    """A batch holding a single group level logs a warning; the call still succeeds."""
    tdata = _offset_assay()
    tdata.obs["condition"] = ["case", "ctrl", "case", "case", "case", "case"]

    thetaverse_logger = logging.getLogger("thetaverse")
    previous = thetaverse_logger.propagate
    thetaverse_logger.propagate = True
    try:
        with caplog.at_level(logging.WARNING, logger="thetaverse.integrate"):
            out = correct_batch_effect(tdata, method="center", group_key="condition")
    finally:
        thetaverse_logger.propagate = previous

    warnings = [r for r in caplog.records if r.levelno == logging.WARNING]
    assert len(warnings) == 1
    assert warnings[0].name.startswith("thetaverse.integrate.")
    message = warnings[0].getMessage()
    assert "['B']" in message
    assert "condition" in message
    # The correction itself is unchanged by the warning.
    batch = out.obs["batch"]
    np.testing.assert_allclose(
        out.X.loc[batch == "A"].mean(axis=0).to_numpy(),
        out.X.loc[batch == "B"].mean(axis=0).to_numpy(),
        atol=1e-9,
    )


def test_no_warning_when_every_batch_spans_both_groups(caplog):
    """A balanced design triggers no confounding warning."""
    tdata = _offset_assay()
    tdata.obs["condition"] = ["case", "ctrl", "case", "ctrl", "case", "ctrl"]

    thetaverse_logger = logging.getLogger("thetaverse")
    previous = thetaverse_logger.propagate
    thetaverse_logger.propagate = True
    try:
        with caplog.at_level(logging.WARNING, logger="thetaverse.integrate"):
            correct_batch_effect(tdata, method="center", group_key="condition")
    finally:
        thetaverse_logger.propagate = previous

    assert [r for r in caplog.records if r.levelno == logging.WARNING] == []


# --------------------------------------------------------------------------
# correct_batch_effect -- outputs
# --------------------------------------------------------------------------


def test_correction_stores_the_original_in_counts_and_points_x_at_the_result():
    """The pre-correction matrix survives in 'counts' while X holds the corrected one."""
    tdata = _offset_assay()
    original = tdata.X.copy()

    out = correct_batch_effect(tdata, method="center")

    np.testing.assert_allclose(out.layers["counts"].to_numpy(), original.to_numpy())
    np.testing.assert_allclose(out.X.to_numpy(), out.layers["batch_corrected"].to_numpy())
    # X really moved: the corrected matrix differs from what was stored.
    assert not np.allclose(out.X.to_numpy(), original.to_numpy())
    assert list(out.X.index) == list(original.index)
    assert list(out.X.columns) == list(original.columns)


def test_out_layer_name_is_honoured():
    """out_layer decides where the corrected matrix is written."""
    tdata = _offset_assay()
    out = correct_batch_effect(tdata, method="center", out_layer="adjusted")

    assert "adjusted" in out.layers
    assert "batch_corrected" not in out.layers
    np.testing.assert_allclose(out.layers["adjusted"].to_numpy(), out.X.to_numpy())
    assert out.provenance[-1].parameters["out_layer"] == "adjusted"


def test_copy_true_leaves_the_source_assay_untouched():
    """The default copy=True returns a new object and does not mutate the input."""
    tdata = _offset_assay()
    original = tdata.X.copy()

    out = correct_batch_effect(tdata, method="center", copy=True)

    assert out is not tdata
    np.testing.assert_allclose(tdata.X.to_numpy(), original.to_numpy())
    assert "counts" not in tdata.layers


def test_copy_false_mutates_in_place_and_returns_the_same_object():
    """copy=False edits the ThetaData it was given."""
    tdata = _offset_assay()
    original = tdata.X.copy()

    out = correct_batch_effect(tdata, method="center", copy=False)

    assert out is tdata
    assert not np.allclose(tdata.X.to_numpy(), original.to_numpy())
    np.testing.assert_allclose(tdata.layers["counts"].to_numpy(), original.to_numpy())


def test_correction_of_a_layer_leaves_counts_holding_that_layer():
    """layer= corrects the named layer and X ends up holding the corrected values."""
    tdata = _offset_assay()
    tdata.layers["logratio"] = tdata.X * 2.0
    source = tdata.layers["logratio"].copy()

    out = correct_batch_effect(tdata, method="center", layer="logratio")

    np.testing.assert_allclose(out.layers["counts"].to_numpy(), source.to_numpy())
    # Centering a doubled matrix gives exactly twice the centred original.
    expected = correct_batch_effect(_offset_assay(), method="center").X.to_numpy() * 2.0
    np.testing.assert_allclose(out.X.to_numpy(), expected, atol=1e-12)
    assert out.provenance[-1].parameters["layer"] == "logratio"


def test_correction_records_provenance():
    """A 'tl.correct_batch_effect' record is appended describing the adjustment."""
    tdata = _offset_assay()
    out = correct_batch_effect(tdata, method="center", batch_key="batch")

    record = out.provenance[-1]
    assert record.operation == "tl.correct_batch_effect"
    assert record.parameters["method"] == "center"
    assert record.parameters["batch_key"] == "batch"
    assert record.parameters["n_batches"] == 2


# --------------------------------------------------------------------------
# batch_summary
# --------------------------------------------------------------------------


def _summary_assay():
    """Three samples over three features with hand-checkable depths and richness."""
    frame = pd.DataFrame(
        [[1.0, 0.0, 3.0], [5.0, 0.0, 0.0], [0.0, 2.0, 0.0]],
        index=["s1", "s2", "s3"],
        columns=["f1", "f2", "f3"],
    )
    obs = pd.DataFrame({"batch": ["A", "A", "B"]}, index=frame.index)
    return ThetaData(frame, obs=obs)


def test_batch_summary_matches_a_hand_computed_example():
    """Every reported statistic equals its arithmetic definition on a tiny table."""
    summary = batch_summary(_summary_assay())

    assert list(summary.index) == ["A", "B"]
    assert summary.index.name == "batch"
    assert list(summary.columns) == [
        "n_samples",
        "mean_depth",
        "median_depth",
        "mean_richness",
        "n_features_detected",
    ]

    # Batch A: depths 4 and 5; richness 2 and 1; f1 and f3 detected, f2 not.
    assert summary.loc["A", "n_samples"] == 2
    assert summary.loc["A", "mean_depth"] == pytest.approx(4.5)
    assert summary.loc["A", "median_depth"] == pytest.approx(4.5)
    assert summary.loc["A", "mean_richness"] == pytest.approx(1.5)
    assert summary.loc["A", "n_features_detected"] == 2

    # Batch B: a single sample of depth 2, richness 1, one feature detected.
    assert summary.loc["B", "n_samples"] == 1
    assert summary.loc["B", "mean_depth"] == pytest.approx(2.0)
    assert summary.loc["B", "median_depth"] == pytest.approx(2.0)
    assert summary.loc["B", "mean_richness"] == pytest.approx(1.0)
    assert summary.loc["B", "n_features_detected"] == 1


def test_batch_summary_median_differs_from_mean_on_a_skewed_batch():
    """median_depth is a true median, not an alias for the mean."""
    frame = pd.DataFrame({"f1": [1.0, 2.0, 97.0]}, index=["s1", "s2", "s3"])
    obs = pd.DataFrame({"batch": ["A", "A", "A"]}, index=frame.index)

    summary = batch_summary(ThetaData(frame, obs=obs))

    assert summary.loc["A", "median_depth"] == pytest.approx(2.0)
    assert summary.loc["A", "mean_depth"] == pytest.approx(100.0 / 3.0)


def test_batch_summary_honours_a_custom_batch_key():
    """batch_key selects which obs column defines the groups."""
    tdata = _summary_assay()
    tdata.obs["study"] = ["x", "y", "y"]

    summary = batch_summary(tdata, batch_key="study")

    assert summary.index.name == "study"
    assert list(summary.index) == ["x", "y"]
    assert summary.loc["y", "n_samples"] == 2


def test_batch_summary_requires_the_batch_column():
    """A missing batch column raises and lists the columns that do exist."""
    frame = pd.DataFrame({"f1": [1.0]}, index=["s1"])
    tdata = ThetaData(frame, obs=pd.DataFrame({"site": ["gut"]}, index=["s1"]))

    with pytest.raises(ValidationError, match=r"No column 'batch' in obs\. Available: \['site'\]"):
        batch_summary(tdata)


# --------------------------------------------------------------------------
# round trip
# --------------------------------------------------------------------------


def test_merge_then_correct_round_trip_equalises_the_cohorts():
    """merge_tdata feeds correct_batch_effect directly via the batch column it writes."""
    a = _assay([[1.0, 10.0], [3.0, 30.0]], ["a1", "a2"], ["f1", "f2"])
    b = _assay([[6.0, 16.0], [8.0, 36.0]], ["b1", "b2"], ["f1", "f2"])

    merged = merge_tdata({"A": a, "B": b})
    corrected = correct_batch_effect(merged, method="center")

    batch = corrected.obs["batch"]
    np.testing.assert_allclose(
        corrected.X.loc[batch == "A"].mean(axis=0).to_numpy(),
        corrected.X.loc[batch == "B"].mean(axis=0).to_numpy(),
        atol=1e-9,
    )
    assert corrected.provenance.operations() == ["tl.merge_tdata", "tl.correct_batch_effect"]
