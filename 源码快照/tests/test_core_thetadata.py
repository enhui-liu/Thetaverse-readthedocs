"""Tests for :mod:`thetaverse.core.thetadata` (``ThetaData`` and ``AlignedMapping``)."""

from __future__ import annotations

import json
import re
from typing import Any

import numpy as np
import pandas as pd
import pytest

from thetaverse.core.exceptions import ValidationError
from thetaverse.core.provenance import ProvenanceLog
from thetaverse.core.thetadata import AlignedMapping, ThetaData

# --------------------------------------------------------------------------- #
# fixtures
# --------------------------------------------------------------------------- #


@pytest.fixture
def frame() -> pd.DataFrame:
    """A 3x2 float abundance table with known values."""
    return pd.DataFrame(
        [[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]],
        index=["s1", "s2", "s3"],
        columns=["f1", "f2"],
    )


@pytest.fixture
def tdata(frame: pd.DataFrame) -> ThetaData:
    """A fully populated tdata: obs, var, one layer, obsm, obsp, uns, provenance."""
    a = ThetaData(
        frame,
        obs=pd.DataFrame({"group": ["A", "B", "A"]}, index=["s1", "s2", "s3"]),
        var=pd.DataFrame({"phylum": ["P", "Q"]}, index=["f1", "f2"]),
        assay_type="taxonomy",
        name="gut",
        uns={"note": {"k": [1, 2]}},
    )
    a.layers["counts"] = frame * 2
    a.obsm["pcoa"] = pd.DataFrame({"pc1": [0.1, 0.2, 0.3]}, index=frame.index)
    a.obsp["bc"] = pd.DataFrame(
        np.arange(9.0).reshape(3, 3), index=frame.index, columns=frame.index
    )
    a.record("test.setup", alpha=1)
    return a


# --------------------------------------------------------------------------- #
# construction
# --------------------------------------------------------------------------- #


def test_construction_from_dataframe_preserves_labels(frame: pd.DataFrame) -> None:
    """A DataFrame supplies both axes verbatim and sets the axis names."""
    a = ThetaData(frame, assay_type="taxonomy")

    assert a.shape == (3, 2)
    assert (a.n_obs, a.n_vars) == (3, 2)
    assert list(a.obs_names) == ["s1", "s2", "s3"]
    assert list(a.var_names) == ["f1", "f2"]
    assert a.obs_names.name == "sample"
    assert a.var_names.name == "feature"
    assert a.assay_type == "taxonomy"
    assert a.X.iloc[2, 1] == 6.0


def test_construction_copies_the_input_frame(frame: pd.DataFrame) -> None:
    """The tdata does not alias the caller's DataFrame."""
    a = ThetaData(frame)
    a.X.iloc[0, 0] = 999.0

    assert frame.iloc[0, 0] == 1.0


def test_construction_from_ndarray_with_explicit_names() -> None:
    """obs_names/var_names label a bare 2-D array."""
    a = ThetaData(
        np.arange(6.0).reshape(2, 3),
        obs_names=["sA", "sB"],
        var_names=["g1", "g2", "g3"],
    )

    assert list(a.obs_names) == ["sA", "sB"]
    assert list(a.var_names) == ["g1", "g2", "g3"]
    assert a.X.loc["sB", "g3"] == 5.0


def test_construction_from_ndarray_falls_back_to_positional_names() -> None:
    """Without names an array gets sample<i>/feature<j> labels."""
    a = ThetaData(np.arange(6).reshape(2, 3))

    assert list(a.obs_names) == ["sample0", "sample1"]
    assert list(a.var_names) == ["feature0", "feature1", "feature2"]


def test_names_override_a_dataframes_own_axes(frame: pd.DataFrame) -> None:
    """obs_names/var_names replace the labels a DataFrame arrived with."""
    a = ThetaData(frame, obs_names=["x", "y", "z"], var_names=["p", "q"])

    assert list(a.obs_names) == ["x", "y", "z"]
    assert list(a.var_names) == ["p", "q"]
    assert a.X.loc["z", "q"] == 6.0


def test_non_string_labels_are_coerced_to_strings() -> None:
    """Numeric axis labels become strings so lookups are uniform."""
    a = ThetaData(pd.DataFrame([[1.0, 2.0]], index=[7], columns=[10, 20]))

    assert list(a.obs_names) == ["7"]
    assert list(a.var_names) == ["10", "20"]


def test_ndarray_must_be_two_dimensional() -> None:
    """A 1-D array is rejected with the dimension count in the message."""
    with pytest.raises(ValidationError, match="must be 2-dimensional, got 1 dimension"):
        ThetaData(np.arange(3))


@pytest.mark.parametrize(
    ("index", "columns", "pattern"),
    [
        (["s1", "s1"], ["f1", "f2"], r"Duplicate sample names in X: \['s1'\]"),
        (["s1", "s2"], ["f1", "f1"], r"Duplicate feature names in X: \['f1'\]"),
    ],
)
def test_duplicate_axis_labels_rejected(index: list[str], columns: list[str], pattern: str) -> None:
    """Duplicate sample or feature names are refused, naming the offender."""
    bad = pd.DataFrame([[1.0, 2.0], [3.0, 4.0]], index=index, columns=columns)

    with pytest.raises(ValidationError, match=pattern):
        ThetaData(bad)


def test_duplicate_names_rejected_on_the_ndarray_path() -> None:
    """Duplicates supplied via obs_names are caught too."""
    with pytest.raises(ValidationError, match="Duplicate sample names"):
        ThetaData(np.zeros((2, 2)), obs_names=["s1", "s1"], var_names=["f1", "f2"])


def test_duplicate_labels_in_obs_annotation_rejected(frame: pd.DataFrame) -> None:
    """A metadata frame with a duplicated index cannot be aligned."""
    obs = pd.DataFrame({"g": [1, 2, 3]}, index=["s1", "s1", "s2"])

    with pytest.raises(ValidationError, match="Duplicate labels in obs index"):
        ThetaData(frame, obs=obs)


def test_annotation_must_be_a_dataframe(frame: pd.DataFrame) -> None:
    """A non-DataFrame annotation is rejected with its type named."""
    with pytest.raises(ValidationError, match="obs must be a DataFrame, got list"):
        ThetaData(frame, obs=[1, 2, 3])


def test_obs_is_reindexed_onto_the_matrix_rows(frame: pd.DataFrame) -> None:
    """obs is reordered to the matrix, extras dropped and gaps filled with NaN."""
    obs = pd.DataFrame({"group": ["A", "B", "C"]}, index=["s3", "s1", "s9"])
    a = ThetaData(frame, obs=obs)

    assert list(a.obs.index) == ["s1", "s2", "s3"]
    assert a.obs.loc["s1", "group"] == "B"  # came from the s1 row, not position 0
    assert a.obs.loc["s3", "group"] == "A"
    assert pd.isna(a.obs.loc["s2", "group"])  # absent from obs entirely
    assert "s9" not in a.obs.index


def test_var_is_reindexed_onto_the_matrix_columns(frame: pd.DataFrame) -> None:
    """var follows the matrix column order regardless of how it was supplied."""
    var = pd.DataFrame({"phylum": ["Q", "P"]}, index=["f2", "f1"])
    a = ThetaData(frame, var=var)

    assert list(a.var.index) == ["f1", "f2"]
    assert list(a.var["phylum"]) == ["P", "Q"]


def test_missing_annotations_become_empty_aligned_frames(frame: pd.DataFrame) -> None:
    """obs/var default to zero-column frames indexed by the matrix axes."""
    a = ThetaData(frame)

    assert a.obs.shape == (3, 0)
    assert a.var.shape == (2, 0)
    assert list(a.obs.index) == ["s1", "s2", "s3"]
    assert list(a.var.index) == ["f1", "f2"]


def test_obs_setter_reindexes(frame: pd.DataFrame) -> None:
    """Assigning obs re-aligns it rather than replacing the axis."""
    a = ThetaData(frame)
    a.obs = pd.DataFrame({"d": [10, 20]}, index=["s2", "s1"])

    assert list(a.obs.index) == ["s1", "s2", "s3"]
    assert a.obs.loc["s1", "d"] == 20
    assert pd.isna(a.obs.loc["s3", "d"])


# --------------------------------------------------------------------------- #
# AlignedMapping
# --------------------------------------------------------------------------- #


def test_layer_with_wrong_row_count_rejected(tdata: ThetaData) -> None:
    """A layer whose row count differs from n_obs is refused."""
    with pytest.raises(
        ValidationError, match=r"layers\['bad'\] has 2 rows but the ThetaData has 3 obs"
    ):
        tdata.layers["bad"] = pd.DataFrame(np.zeros((2, 2)))


def test_layer_with_wrong_column_count_rejected(tdata: ThetaData) -> None:
    """A layer whose column count differs from n_vars is refused."""
    wrong = pd.DataFrame(np.zeros((3, 3)), index=tdata.obs_names)

    with pytest.raises(
        ValidationError, match=r"layers\['bad'\] has 3 columns but the ThetaData has 2 var"
    ):
        tdata.layers["bad"] = wrong


def test_same_length_but_foreign_row_labels_rejected(tdata: ThetaData) -> None:
    """Right-length rows with labels that are not a permutation are refused."""
    foreign = pd.DataFrame({"c": [1.0, 2.0, 3.0]}, index=["x", "y", "z"])

    with pytest.raises(ValidationError, match=r"obsm\['q'\] row labels do not match"):
        tdata.obsm["q"] = foreign


def test_permuted_obsm_rows_are_reindexed_not_rejected(tdata: ThetaData) -> None:
    """A permuted-label frame is silently realigned to obs_names."""
    permuted = pd.DataFrame({"pc1": [30.0, 10.0, 20.0]}, index=["s3", "s1", "s2"])
    tdata.obsm["p"] = permuted

    stored = tdata.obsm["p"]
    assert list(stored.index) == ["s1", "s2", "s3"]
    assert list(stored["pc1"]) == [10.0, 20.0, 30.0]


def test_permuted_layer_columns_are_reindexed(tdata: ThetaData) -> None:
    """Column permutation on a layer is repaired against var_names."""
    permuted = pd.DataFrame(
        [[2.0, 1.0], [4.0, 3.0], [6.0, 5.0]],
        index=["s1", "s2", "s3"],
        columns=["f2", "f1"],
    )
    tdata.layers["rel"] = permuted

    stored = tdata.layers["rel"]
    assert list(stored.columns) == ["f1", "f2"]
    assert stored.loc["s1", "f1"] == 1.0
    assert stored.loc["s3", "f2"] == 6.0


def test_obsm_leaves_the_column_axis_free(tdata: ThetaData) -> None:
    """obsm aligns rows only, so any column width is allowed."""
    tdata.obsm["wide"] = pd.DataFrame(np.zeros((3, 7)), index=tdata.obs_names)

    assert tdata.obsm["wide"].shape == (3, 7)


def test_obsp_is_checked_against_obs_on_both_axes(tdata: ThetaData) -> None:
    """An obsp frame whose columns are features rather than samples is refused."""
    bad = pd.DataFrame(np.zeros((3, 2)), index=tdata.obs_names, columns=["f1", "f2"])

    with pytest.raises(
        ValidationError, match=r"obsp\['bad'\] has 2 columns but the ThetaData has 3 obs"
    ):
        tdata.obsp["bad"] = bad


def test_aligned_mapping_is_a_mutable_mapping(tdata: ThetaData) -> None:
    """layers supports the standard mapping protocol."""
    assert isinstance(tdata.layers, AlignedMapping)
    assert len(tdata.layers) == 1
    assert "counts" in tdata.layers
    assert sorted(tdata.layers) == ["counts"]

    del tdata.layers["counts"]
    assert len(tdata.layers) == 0
    assert repr(tdata.layers) == "layers(empty)"


def test_aligned_mapping_repr_lists_keys(tdata: ThetaData) -> None:
    """A populated mapping's repr names the mapping and its keys."""
    assert repr(tdata.layers) == "layers('counts')"


def test_set_layer_returns_self_for_chaining(tdata: ThetaData, frame: pd.DataFrame) -> None:
    """set_layer stores the matrix and returns the ThetaData."""
    returned = tdata.set_layer("rel", frame / 10.0)

    assert returned is tdata
    assert tdata.layers["rel"].loc["s1", "f1"] == pytest.approx(0.1)


# --------------------------------------------------------------------------- #
# get_matrix
# --------------------------------------------------------------------------- #


def test_get_matrix_without_layer_returns_x(tdata: ThetaData) -> None:
    """get_matrix(None) hands back the active matrix itself."""
    assert tdata.get_matrix() is tdata.X
    assert tdata.get_matrix(None) is tdata.X


def test_get_matrix_returns_the_named_layer(tdata: ThetaData) -> None:
    """get_matrix('counts') returns the stored layer, not X."""
    counts = tdata.get_matrix("counts")

    assert counts.loc["s2", "f1"] == 6.0
    assert not counts.equals(tdata.X)


def test_get_matrix_missing_layer_lists_available_layers(tdata: ThetaData) -> None:
    """A bad layer name raises KeyError naming what is actually there."""
    with pytest.raises(KeyError, match=re.escape("No layer 'rel'. Available layers: ['counts']")):
        tdata.get_matrix("rel")


# --------------------------------------------------------------------------- #
# subsetting
# --------------------------------------------------------------------------- #


def test_getitem_with_label_lists(tdata: ThetaData) -> None:
    """tdata[obs, var] restricts both axes in the order requested."""
    sub = tdata[["s3", "s1"], ["f2"]]

    assert sub.shape == (2, 1)
    assert list(sub.obs_names) == ["s3", "s1"]
    assert list(sub.var_names) == ["f2"]
    assert list(sub.X["f2"]) == [6.0, 2.0]


def test_getitem_with_single_labels(tdata: ThetaData) -> None:
    """A bare string selector keeps that one label on the axis."""
    sub = tdata["s2", "f1"]

    assert sub.shape == (1, 1)
    assert sub.X.iloc[0, 0] == 3.0


def test_getitem_obs_only_keeps_all_features(tdata: ThetaData) -> None:
    """A non-tuple index selects samples and leaves features untouched."""
    sub = tdata[["s1", "s2"]]

    assert sub.shape == (2, 2)
    assert list(sub.var_names) == ["f1", "f2"]


def test_boolean_mask_selection(tdata: ThetaData) -> None:
    """A boolean mask keeps exactly the True positions."""
    sub = tdata[np.array([True, False, True])]

    assert list(sub.obs_names) == ["s1", "s3"]
    assert list(sub.X["f1"]) == [1.0, 5.0]


def test_boolean_mask_from_obs_metadata(tdata: ThetaData) -> None:
    """A mask derived from obs selects the matching samples."""
    sub = tdata[(tdata.obs["group"] == "A").to_numpy()]

    assert list(sub.obs_names) == ["s1", "s3"]


@pytest.mark.parametrize(
    ("selector", "expected"),
    [
        ([0, 2], ["s1", "s3"]),
        ([-1], ["s3"]),
        ([2, 0], ["s3", "s1"]),
        (slice(0, 2), ["s1", "s2"]),
        (slice(None), ["s1", "s2", "s3"]),
    ],
)
def test_integer_and_slice_selectors(tdata: ThetaData, selector: Any, expected: list[str]) -> None:
    """Integer positions and slices resolve to the expected labels, order kept."""
    assert list(tdata[selector].obs_names) == expected


@pytest.mark.parametrize(("selector", "expected"), [(0, "s1"), (-1, "s3"), (np.int64(1), "s2")])
def test_scalar_integer_selector_preserves_two_dimensions(
    tdata: ThetaData, selector: int, expected: str
) -> None:
    """A scalar position selects one row without collapsing the matrix to a Series."""
    result = tdata[selector]

    assert result.shape == (1, 2)
    assert list(result.obs_names) == [expected]


def test_ellipsis_selector_keeps_an_axis(tdata: ThetaData) -> None:
    """Ellipsis provides the familiar NumPy spelling for an unchanged axis."""
    result = tdata[..., "f1"]

    assert result.shape == (3, 1)


def test_scalar_boolean_selector_is_rejected_clearly(tdata: ThetaData) -> None:
    """A scalar bool is not mistaken for integer position 0 or 1."""
    with pytest.raises(ValidationError, match="Scalar boolean selector"):
        tdata[True]


def test_multidimensional_selector_is_rejected_clearly(tdata: ThetaData) -> None:
    """Only one-dimensional masks or position arrays can select an axis."""
    with pytest.raises(ValidationError, match="Selector for obs must be one-dimensional"):
        tdata[np.array([[0, 1]])]


def test_boolean_mask_length_is_checked(tdata: ThetaData) -> None:
    """A mask of the wrong length is rejected with both lengths reported."""
    with pytest.raises(ValidationError, match="Boolean mask for obs has length 2, expected 3"):
        tdata[np.array([True, False])]


def test_unknown_labels_raise_keyerror(tdata: ThetaData) -> None:
    """Selecting a label that is not on the axis names the missing label."""
    with pytest.raises(KeyError, match=re.escape("obs labels not found: ['nope']")):
        tdata[["nope"]]

    with pytest.raises(KeyError, match=re.escape("var labels not found: ['zzz']")):
        tdata[:, ["zzz"]]


def test_three_element_index_rejected(tdata: ThetaData) -> None:
    """Only 1- or 2-element indexing is supported."""
    with pytest.raises(ValidationError, match=r"Index must be tdata\[obs\] or tdata\[obs, var\]"):
        tdata[1, 2, 3]


def test_subset_carries_layers_and_obsm(tdata: ThetaData) -> None:
    """Layers are cut on both axes and obsm on the sample axis."""
    sub = tdata.subset(obs=["s3", "s1"], var=["f2"])

    assert sub.layers["counts"].shape == (2, 1)
    assert list(sub.layers["counts"]["f2"]) == [12.0, 4.0]
    assert list(sub.obsm["pcoa"]["pc1"]) == [pytest.approx(0.3), pytest.approx(0.1)]


def test_subset_cuts_obsp_on_both_axes(tdata: ThetaData) -> None:
    """obsp is a sample-by-sample matrix, so both axes must be subset and reordered."""
    # bc is arange(9).reshape(3, 3) over [s1, s2, s3] on both axes.
    sub = tdata.subset(obs=["s3", "s1"])

    bc = sub.obsp["bc"]
    assert list(bc.index) == ["s3", "s1"]
    assert list(bc.columns) == ["s3", "s1"]
    # rows/cols 2 and 0 of the original: [[8, 6], [2, 0]]
    np.testing.assert_array_equal(bc.to_numpy(), np.array([[8.0, 6.0], [2.0, 0.0]]))


def test_subset_carries_annotations_and_metadata(tdata: ThetaData) -> None:
    """obs, var, uns, assay_type and name all survive a subset."""
    sub = tdata.subset(obs=["s1", "s3"], var=["f2"])

    assert list(sub.obs["group"]) == ["A", "A"]
    assert list(sub.var["phylum"]) == ["Q"]
    assert sub.uns == {"note": {"k": [1, 2]}}
    assert sub.assay_type == "taxonomy"
    assert sub.name == "gut"


def test_subset_records_provenance_without_touching_the_parent(tdata: ThetaData) -> None:
    """The subset continues the parent's log with a core.subset step; the parent is unchanged."""
    before = len(tdata.provenance)
    sub = tdata.subset(obs=["s1"])

    assert tdata.provenance.operations() == ["test.setup"]
    assert len(tdata.provenance) == before
    assert sub.provenance.operations() == ["test.setup", "core.subset"]

    record = sub.provenance[-1]
    assert record.operation == "core.subset"
    assert record.parameters["n_obs"] == 1
    assert record.parameters["n_vars"] == 2
    assert record.notes == "(3, 2) -> (1, 2)"


def test_subset_uns_is_a_separate_dict(tdata: ThetaData) -> None:
    """Adding a key to the subset's uns does not leak back to the parent."""
    sub = tdata.subset(obs=["s1"])
    sub.uns["extra"] = 1

    assert "extra" not in tdata.uns


def test_subset_does_not_alias_the_parent_matrix(tdata: ThetaData) -> None:
    """Writing into a subset's matrix leaves the parent's values alone."""
    sub = tdata.subset(obs=["s1", "s2"])
    sub.X.iloc[0, 0] = -42.0

    assert tdata.X.loc["s1", "f1"] == 1.0


# --------------------------------------------------------------------------- #
# copy
# --------------------------------------------------------------------------- #


def test_copy_is_deep_for_matrix_annotations_and_layers(tdata: ThetaData) -> None:
    """Mutating any field of a copy must not reach the original."""
    duplicate = tdata.copy()

    duplicate.X.iloc[0, 0] = 999.0
    duplicate.obs.iloc[0, 0] = "ZZZ"
    duplicate.var.iloc[0, 0] = "ZZZ"
    duplicate.layers["counts"].iloc[0, 0] = 777.0
    duplicate.obsm["pcoa"].iloc[0, 0] = 88.0
    duplicate.obsp["bc"].iloc[0, 0] = 66.0

    assert tdata.X.loc["s1", "f1"] == 1.0
    assert tdata.obs.loc["s1", "group"] == "A"
    assert tdata.var.loc["f1", "phylum"] == "P"
    assert tdata.layers["counts"].loc["s1", "f1"] == 2.0
    assert tdata.obsm["pcoa"].loc["s1", "pc1"] == pytest.approx(0.1)
    assert tdata.obsp["bc"].loc["s1", "s1"] == 0.0


def test_copy_deep_copies_nested_uns(tdata: ThetaData) -> None:
    """uns is deep-copied, so nested containers are independent."""
    duplicate = tdata.copy()
    duplicate.uns["note"]["k"].append(3)

    assert tdata.uns["note"]["k"] == [1, 2]


def test_copy_preserves_content_and_identity_fields(tdata: ThetaData) -> None:
    """A copy equals the original in values, labels and metadata."""
    duplicate = tdata.copy()

    assert duplicate is not tdata
    assert duplicate.X.equals(tdata.X)
    assert list(duplicate.obs_names) == list(tdata.obs_names)
    assert duplicate.assay_type == tdata.assay_type
    assert duplicate.name == tdata.name
    assert sorted(duplicate.layers) == sorted(tdata.layers)


def test_copy_has_an_independent_provenance_log(tdata: ThetaData) -> None:
    """Recording onto the copy does not extend the original's log."""
    duplicate = tdata.copy()
    duplicate.record("later.step")

    assert tdata.provenance.operations() == ["test.setup"]
    assert duplicate.provenance.operations() == ["test.setup", "later.step"]


# --------------------------------------------------------------------------- #
# validate
# --------------------------------------------------------------------------- #


def test_validate_returns_self(tdata: ThetaData) -> None:
    """A clean tdata validates and hands itself back for chaining."""
    assert tdata.validate() is tdata


def test_validate_rejects_non_numeric_columns() -> None:
    """An object-dtype feature column is reported by name."""
    bad = pd.DataFrame({"f1": [1, 2], "f2": ["a", "b"]}, index=["s1", "s2"]).astype(
        {"f2": "object"}
    )

    with pytest.raises(
        ValidationError, match=r"X must be numeric; non-numeric feature column\(s\): \['f2'\]"
    ):
        ThetaData(bad).validate()


def test_validate_rejects_non_numeric_layer_with_layer_name(tdata: ThetaData) -> None:
    """A bad layer produces a validation error instead of a raw pandas error."""
    tdata.layers["labels"] = pd.DataFrame(
        [["a", "b"], ["c", "d"], ["e", "f"]],
        index=tdata.obs_names,
        columns=tdata.var_names,
    )

    with pytest.raises(ValidationError, match="labels must be numeric"):
        tdata.validate()


@pytest.mark.parametrize(
    ("keyword", "values", "message"),
    [
        ("obs_names", ["s1"], "obs_names has length 1, expected 2"),
        ("var_names", ["f1"], "var_names has length 1, expected 2"),
    ],
)
def test_constructor_reports_axis_name_length_mismatch(
    keyword: str, values: list[str], message: str
) -> None:
    """Explicit axis labels with the wrong length raise the public error type."""
    with pytest.raises(ValidationError, match=message):
        ThetaData(np.ones((2, 2)), **{keyword: values})


def test_validate_rejects_nan_and_counts_them() -> None:
    """Missing values are refused by default, with the count in the message."""
    bad = pd.DataFrame([[1.0, np.nan], [np.nan, 4.0]], index=["s1", "s2"], columns=["f1", "f2"])

    with pytest.raises(ValidationError, match=r"X contains 2 missing value\(s\)"):
        ThetaData(bad).validate()


def test_validate_allow_nan_permits_missing_values() -> None:
    """allow_nan=True lets a matrix with NaN through."""
    a = ThetaData(pd.DataFrame([[1.0, np.nan]], index=["s1"], columns=["f1", "f2"]))

    assert a.validate(allow_nan=True) is a


def test_validate_rejects_negative_values() -> None:
    """Negative abundances are refused by default."""
    bad = pd.DataFrame([[1.0, -2.0]], index=["s1"], columns=["f1", "f2"])

    with pytest.raises(ValidationError, match=r"X contains negative value\(s\)"):
        ThetaData(bad).validate()


def test_validate_allow_negative_permits_them() -> None:
    """allow_negative=True is the CLR-transformed-data escape hatch."""
    a = ThetaData(pd.DataFrame([[1.0, -2.0]], index=["s1"], columns=["f1", "f2"]))

    assert a.validate(allow_negative=True) is a


def test_validate_zero_is_not_negative() -> None:
    """Zero counts are legitimate and must not trip the negativity check."""
    a = ThetaData(pd.DataFrame([[0.0, 0.0]], index=["s1"], columns=["f1", "f2"]))

    assert a.validate() is a


def test_validate_checks_layers_too(tdata: ThetaData, frame: pd.DataFrame) -> None:
    """A negative value hiding in a layer is reported against that layer's name."""
    clr = frame.copy()
    clr.iloc[0, 0] = -1.0
    tdata.layers["clr"] = clr

    with pytest.raises(ValidationError, match=r"clr contains negative value\(s\)"):
        tdata.validate()

    assert tdata.validate(allow_negative=True) is tdata


def test_validate_nan_check_precedes_negative_check() -> None:
    """With both problems present the NaN is reported first."""
    bad = pd.DataFrame([[np.nan, -1.0]], index=["s1"], columns=["f1", "f2"])

    with pytest.raises(ValidationError, match="missing value"):
        ThetaData(bad).validate()


def test_validate_rejects_extension_dtype_columns() -> None:
    """A categorical feature column should be reported as non-numeric, not crash."""
    bad = pd.DataFrame({"f1": [1, 2], "f2": ["a", "b"]}, index=["s1", "s2"]).astype(
        {"f2": "category"}
    )

    with pytest.raises(ValidationError, match="X must be numeric"):
        ThetaData(bad).validate()


# --------------------------------------------------------------------------- #
# serialisation
# --------------------------------------------------------------------------- #


def test_to_dict_shape_is_json_friendly(tdata: ThetaData) -> None:
    """Matrices serialise as index/columns/data triples."""
    payload = tdata.to_dict()

    assert payload["thetaverse_object"] == "ThetaData"
    assert payload["X"]["index"] == ["s1", "s2", "s3"]
    assert payload["X"]["columns"] == ["f1", "f2"]
    assert payload["X"]["data"] == [[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]]


def test_to_dict_roundtrips_uns_tables_and_arrays_through_json(frame: pd.DataFrame) -> None:
    """Result tables and numeric arrays in ``uns`` remain typed after JSON I/O."""
    table = pd.DataFrame({"effect": [1.5, np.nan]}, index=["f1", "f2"])
    series = pd.Series([0.01, 0.2], index=["f1", "f2"], name="qvalue")
    tdata = ThetaData(
        frame,
        uns={"table": table, "series": series, "array": np.asarray([[1.0, 2.0]])},
    )

    payload = tdata.to_dict()
    text = json.dumps(payload, allow_nan=False)
    restored = ThetaData.from_dict(json.loads(text))

    pd.testing.assert_frame_equal(restored.uns["table"], table)
    pd.testing.assert_series_equal(restored.uns["series"], series)
    np.testing.assert_array_equal(restored.uns["array"], np.asarray([[1.0, 2.0]]))


def test_round_trip_preserves_everything(tdata: ThetaData) -> None:
    """to_dict -> from_dict reproduces labels, values, aligned fields and provenance."""
    restored = ThetaData.from_dict(tdata.to_dict())

    assert restored.shape == tdata.shape
    assert list(restored.obs_names) == list(tdata.obs_names)
    assert list(restored.var_names) == list(tdata.var_names)
    assert restored.X.equals(tdata.X)
    assert list(restored.obs["group"]) == ["A", "B", "A"]
    assert list(restored.var["phylum"]) == ["P", "Q"]

    assert sorted(restored.layers) == ["counts"]
    assert restored.layers["counts"].equals(tdata.layers["counts"])
    assert restored.obsm["pcoa"].equals(tdata.obsm["pcoa"])
    assert restored.obsp["bc"].equals(tdata.obsp["bc"])
    assert list(restored.obsp["bc"].columns) == ["s1", "s2", "s3"]

    assert restored.uns == {"note": {"k": [1, 2]}}
    assert restored.assay_type == "taxonomy"
    assert restored.name == "gut"
    assert restored.provenance.operations() == ["test.setup"]
    assert restored.provenance[0].parameters == {"alpha": 1}


def test_round_trip_preserves_non_sorted_ordering(tdata: ThetaData) -> None:
    """A permuted subset keeps its axis order through the round trip."""
    reordered = tdata.subset(obs=["s3", "s1"], var=["f2", "f1"])
    restored = ThetaData.from_dict(reordered.to_dict())

    assert list(restored.obs_names) == ["s3", "s1"]
    assert list(restored.var_names) == ["f2", "f1"]
    assert restored.X.loc["s3", "f1"] == 5.0
    assert list(restored.obsp["bc"].index) == ["s3", "s1"]


def test_round_trip_of_a_bare_assay(frame: pd.DataFrame) -> None:
    """A ThetaData with no annotations, layers or provenance round-trips cleanly."""
    restored = ThetaData.from_dict(ThetaData(frame).to_dict())

    assert restored.shape == (3, 2)
    assert restored.obs.shape == (3, 0)
    assert restored.var.shape == (2, 0)
    assert len(restored.provenance) == 0
    assert restored.assay_type == "feature"
    assert restored.name is None


def test_from_dict_rebuilds_an_independent_provenance_log(tdata: ThetaData) -> None:
    """Recording on the restored tdata does not touch the source log."""
    restored = ThetaData.from_dict(tdata.to_dict())
    restored.record("after.load")

    assert isinstance(restored.provenance, ProvenanceLog)
    assert tdata.provenance.operations() == ["test.setup"]
    assert restored.provenance.operations() == ["test.setup", "after.load"]


def test_iter_obs_chunks_preserves_dense_alignment(tdata: ThetaData) -> None:
    """Dense blocks carry metadata and every aligned field over the same rows."""
    blocks = list(tdata.iter_obs_chunks(chunk_size=2))

    assert [block.shape for block in blocks] == [(2, 2), (1, 2)]
    assert [list(block.obs_names) for block in blocks] == [["s1", "s2"], ["s3"]]
    assert all(block.var_names.equals(tdata.var_names) for block in blocks)
    assert all(list(block.layers["counts"].index) == list(block.obs_names) for block in blocks)
    assert all(list(block.obsm["pcoa"].index) == list(block.obs_names) for block in blocks)
    assert all(
        block.obsp["bc"].shape == (len(block.obs_names), len(block.obs_names)) for block in blocks
    )
    pd.testing.assert_frame_equal(pd.concat([block.X for block in blocks]), tdata.X)


# --------------------------------------------------------------------------- #
# X setter
# --------------------------------------------------------------------------- #


def test_x_setter_rejects_a_shape_change(tdata: ThetaData) -> None:
    """Reassigning X with a different shape is refused, pointing at the fix."""
    with pytest.raises(
        ValidationError,
        match=r"Cannot assign X with shape \(2, 2\) to a ThetaData of shape \(3, 2\)",
    ):
        tdata.X = pd.DataFrame(np.zeros((2, 2)))

    assert tdata.shape == (3, 2)  # unchanged


def test_x_setter_rejects_a_mismatched_ndarray(tdata: ThetaData) -> None:
    """A wrong-shaped array cannot be laid over the existing axes."""
    # ValidationError subclasses ValueError; the ndarray path fails during frame
    # construction, so assert on the ValueError base both paths share.
    with pytest.raises(ValueError):
        tdata.X = np.zeros((2, 2))

    assert tdata.shape == (3, 2)


def test_x_setter_accepts_matching_shape_and_keeps_labels(tdata: ThetaData) -> None:
    """A same-shape assignment replaces values but re-imposes the ThetaData's labels."""
    tdata.X = np.full((3, 2), 7.0)

    assert list(tdata.obs_names) == ["s1", "s2", "s3"]
    assert list(tdata.var_names) == ["f1", "f2"]
    assert (tdata.X.to_numpy() == 7.0).all()


def test_x_setter_relabels_a_frame_with_foreign_axes(tdata: ThetaData) -> None:
    """Right-shaped frames are accepted and stamped with the ThetaData's own labels."""
    tdata.X = pd.DataFrame(np.zeros((3, 2)), index=["a", "b", "c"], columns=["u", "v"])

    assert list(tdata.obs_names) == ["s1", "s2", "s3"]
    assert list(tdata.var_names) == ["f1", "f2"]


# --------------------------------------------------------------------------- #
# repr
# --------------------------------------------------------------------------- #


def test_repr_mentions_the_shape_and_fields(tdata: ThetaData) -> None:
    """The repr leads with the shape and lists the populated fields."""
    text = repr(tdata)

    assert "3 sample(s) x 2 feature(s)" in text
    assert "'gut'" in text
    assert "[taxonomy]" in text
    assert "obs: group" in text
    assert "layers: counts" in text
    assert "obsm: pcoa" in text
    assert "obsp: bc" in text
    assert "provenance: 1 step(s)" in text


def test_repr_of_a_bare_assay_is_a_single_line(frame: pd.DataFrame) -> None:
    """With nothing attached the repr is just the header line."""
    text = repr(ThetaData(frame))

    assert text == "ThetaData [feature] 3 sample(s) x 2 feature(s)"


def test_repr_truncates_long_field_lists(frame: pd.DataFrame) -> None:
    """More than eight obs columns are summarised with a '+N more' suffix."""
    obs = pd.DataFrame({f"c{i}": [0, 1, 2] for i in range(10)}, index=frame.index)

    assert "+2 more" in repr(ThetaData(frame, obs=obs))
