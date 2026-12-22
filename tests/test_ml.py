"""Tests for :mod:`thetaverse.ml._ml` — supervised classification and the
scipy-only univariate feature ranking.

Two properties get most of the attention here. The first is that a planted
signal is actually found: a feature built to separate the classes must rank
first and drive the cross-validated score well above baseline. The second is
the mirror image — the null control, where the same matrix with shuffled
labels must score near baseline. A classifier that scores well on shuffled
labels is leaking, and only the pair of tests together pins that down.

ANOVA F statistics are checked against :func:`scipy.stats.f_oneway` recomputed
independently in the test, and per-class means against hand-built matrices, so
an implementation that is subtly wrong fails rather than passes.
"""

from __future__ import annotations

import json
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from thetaverse.core import (
    ThetaData,
    get_predefined_split_classification,
    get_prospective_cohort_classification,
)
from thetaverse.core.exceptions import MissingDependencyError, ValidationError
from thetaverse.ml import (
    CLASSIFIERS,
    classifier_permutation_importance,
    classify,
    cross_cohort_classify,
    feature_importance_univariate,
    fit_classifier,
    nested_cross_cohort_classify,
    predefined_split_classify,
    predict_classifier,
    prospective_cohort_classify,
)

# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------


def make_tdata(frame: pd.DataFrame, labels: list[object]) -> ThetaData:
    """Wrap a feature frame plus a 'g' label column into a ThetaData."""
    obs = pd.DataFrame({"g": labels}, index=frame.index)
    return ThetaData(frame, obs=obs)


def hand_built_assay() -> ThetaData:
    """Four-vs-four samples: 'signal' separates cleanly, 'flat' is constant, 'noise' overlaps.

    Group means are round numbers by construction — signal 1.0 vs 9.0, flat 5.0
    vs 5.0, noise 2.0 vs 2.0 — so the mean_ columns can be asserted exactly.
    """
    frame = pd.DataFrame(
        {
            "signal": [1.0, 1.1, 0.9, 1.0, 9.0, 9.1, 8.9, 9.0],
            "flat": [5.0] * 8,
            "noise": [1.0, 2.0, 3.0, 2.0, 2.0, 1.0, 3.0, 2.0],
        },
        index=[f"s{i}" for i in range(8)],
    )
    return make_tdata(frame, ["a"] * 4 + ["b"] * 4)


def planted_assay(
    *,
    n_per_class: int = 20,
    n_noise: int = 5,
    gap: float = 4.0,
    seed: int = 0,
) -> ThetaData:
    """A 'planted' feature offset by ``gap`` between two classes, plus pure-noise features."""
    rng = np.random.default_rng(seed)
    total = n_per_class * 2
    planted = np.concatenate([rng.normal(0.0, 1.0, n_per_class), rng.normal(gap, 1.0, n_per_class)])
    noise = rng.normal(0.0, 1.0, size=(total, n_noise))
    frame = pd.DataFrame(
        np.column_stack([planted, noise]),
        index=[f"s{i}" for i in range(total)],
        columns=["planted"] + [f"n{j}" for j in range(n_noise)],
    )
    return make_tdata(frame, ["A"] * n_per_class + ["B"] * n_per_class)


def shuffled_label_assay(seed: int = 12345) -> ThetaData:
    """The planted tdata with its labels permuted, destroying the feature-label link."""
    tdata = planted_assay()
    labels = tdata.obs["g"].to_numpy().copy()
    np.random.default_rng(seed).shuffle(labels)
    tdata.obs = pd.DataFrame({"g": labels}, index=tdata.obs.index)
    return tdata


def three_class_assay() -> ThetaData:
    """Thirty samples in three well-separated classes of ten."""
    rng = np.random.default_rng(3)
    blocks = [rng.normal(centre, 1.0, size=(10, 3)) for centre in (0.0, 6.0, 12.0)]
    frame = pd.DataFrame(
        np.vstack(blocks),
        index=[f"s{i}" for i in range(30)],
        columns=["a", "b", "c"],
    )
    return make_tdata(frame, ["A"] * 10 + ["B"] * 10 + ["C"] * 10)


def multi_cohort_assay(seed: int = 19) -> ThetaData:
    """Three cohorts with both outcomes and one cohort-independent signal."""
    rng = np.random.default_rng(seed)
    rows: list[list[float]] = []
    labels: list[str] = []
    cohorts: list[str] = []
    subjects: list[str] = []
    for cohort_index, cohort in enumerate(("north", "south", "west")):
        for class_index, label in enumerate(("control", "case")):
            for replicate in range(16):
                rows.append(
                    [
                        rng.normal(class_index * 5.0, 0.8),
                        rng.normal(cohort_index * 2.0, 1.0),
                        rng.normal(0.0, 1.0),
                        rng.normal(0.0, 1.0),
                    ]
                )
                labels.append(label)
                cohorts.append(cohort)
                subjects.append(f"{cohort}-{label}-{replicate}")
    index = [f"sample-{i}" for i in range(len(rows))]
    return ThetaData(
        pd.DataFrame(rows, index=index, columns=["signal", "cohort_noise", "n1", "n2"]),
        obs=pd.DataFrame({"g": labels, "cohort": cohorts, "subject": subjects}, index=index),
    )


# ==========================================================================
# feature_importance_univariate — scipy only, so this always runs
# ==========================================================================


def test_univariate_ranks_the_planted_feature_first() -> None:
    """The feature built to separate the groups sorts to the top by F statistic."""
    result = feature_importance_univariate(hand_built_assay(), group_key="g", inplace=False)
    assert result.iloc[0]["feature"] == "signal"
    assert result.iloc[0]["f_statistic"] > result.iloc[1]["f_statistic"]


def test_univariate_f_statistic_matches_scipy_f_oneway() -> None:
    """Each reported F and p equals scipy's one-way ANOVA on the same two columns."""
    tdata = hand_built_assay()
    result = feature_importance_univariate(tdata, group_key="g", inplace=False)
    indexed = result.set_index("feature")

    for feature in ("signal", "noise"):
        column = tdata.X[feature].to_numpy()
        expected = stats.f_oneway(column[:4], column[4:])
        assert indexed.loc[feature, "f_statistic"] == pytest.approx(
            expected.statistic, rel=1e-9, abs=1e-9
        )
        assert indexed.loc[feature, "pvalue"] == pytest.approx(expected.pvalue, rel=1e-9, abs=1e-12)


def test_univariate_constant_feature_is_nan_and_silent() -> None:
    """A feature with no variance yields NaN F and p rather than crashing or warning."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        result = feature_importance_univariate(hand_built_assay(), group_key="g", inplace=False)

    row = result.set_index("feature").loc["flat"]
    assert np.isnan(row["f_statistic"])
    assert np.isnan(row["pvalue"])
    # The untestable feature is still reported, with its (equal) group means.
    assert row["mean_a"] == pytest.approx(5.0)
    assert row["mean_b"] == pytest.approx(5.0)


def test_univariate_reports_exact_per_class_means() -> None:
    """One mean_<class> column per level, holding that class's arithmetic mean."""
    result = feature_importance_univariate(hand_built_assay(), group_key="g", inplace=False)
    indexed = result.set_index("feature")

    assert {"mean_a", "mean_b"} <= set(result.columns)
    assert indexed.loc["signal", "mean_a"] == pytest.approx(1.0)
    assert indexed.loc["signal", "mean_b"] == pytest.approx(9.0)
    assert indexed.loc["noise", "mean_a"] == pytest.approx(2.0)
    assert indexed.loc["noise", "mean_b"] == pytest.approx(2.0)


def test_univariate_qvalue_never_falls_below_its_pvalue() -> None:
    """Benjamini-Hochberg only ever inflates a p-value, so q >= p everywhere."""
    result = feature_importance_univariate(hand_built_assay(), group_key="g", inplace=False)
    testable = result.dropna(subset=["pvalue"])
    assert len(testable) == 2
    assert (testable["qvalue"].to_numpy() >= testable["pvalue"].to_numpy() - 1e-15).all()


def test_univariate_is_sorted_by_descending_f_with_nans_last() -> None:
    """Ordering is descending F, and untestable NaN features sink to the bottom."""
    result = feature_importance_univariate(hand_built_assay(), group_key="g", inplace=False)

    values = result["f_statistic"].to_numpy()
    finite = values[np.isfinite(values)]
    assert (np.diff(finite) <= 1e-12).all()
    assert np.isnan(values[-1])
    assert result.index.tolist() == [0, 1, 2]


def test_univariate_column_layout_leads_with_inference() -> None:
    """The frame leads with feature/F/p/q before the per-class means."""
    result = feature_importance_univariate(hand_built_assay(), group_key="g", inplace=False)
    assert list(result.columns)[:4] == ["feature", "f_statistic", "pvalue", "qvalue"]


def test_univariate_inplace_stores_in_uns_and_records_provenance() -> None:
    """inplace=True parks the table under key_added and appends one provenance step."""
    tdata = hand_built_assay()
    before = len(tdata.provenance)
    result = feature_importance_univariate(tdata, group_key="g")

    pd.testing.assert_frame_equal(tdata.uns["feature_importance"], result)
    assert len(tdata.provenance) == before + 1
    assert any(
        "feature_importance_univariate" in str(record.operation) for record in tdata.provenance
    )


def test_univariate_honours_key_added() -> None:
    """An explicit key_added chooses the uns slot."""
    tdata = hand_built_assay()
    feature_importance_univariate(tdata, group_key="g", key_added="fi")
    assert "fi" in tdata.uns
    assert "feature_importance" not in tdata.uns


def test_univariate_inplace_false_leaves_the_assay_untouched() -> None:
    """inplace=False returns the table without writing uns or provenance."""
    tdata = hand_built_assay()
    feature_importance_univariate(tdata, group_key="g", inplace=False)
    assert "feature_importance" not in tdata.uns
    assert len(tdata.provenance) == 0


def test_univariate_missing_group_column_raises() -> None:
    """An absent obs column is a ValidationError listing what is available."""
    with pytest.raises(ValidationError, match="No column 'absent' in obs") as excinfo:
        feature_importance_univariate(hand_built_assay(), group_key="absent")
    assert "g" in str(excinfo.value)


def test_univariate_single_class_raises() -> None:
    """One level means there is nothing to separate, so it raises rather than returning zeros."""
    tdata = hand_built_assay()
    tdata.obs = pd.DataFrame({"g": ["a"] * 8}, index=tdata.obs.index)
    with pytest.raises(ValidationError, match="only one class"):
        feature_importance_univariate(tdata, group_key="g")


def test_univariate_excludes_samples_with_a_missing_label() -> None:
    """A NaN label drops that sample from every group mean and from the F statistic."""
    tdata = hand_built_assay()
    labels = tdata.obs["g"].astype(object).to_list()
    labels[0] = np.nan  # drops the signal value 1.0 from group 'a'
    tdata.obs = pd.DataFrame({"g": labels}, index=tdata.obs.index)

    result = feature_importance_univariate(tdata, group_key="g", inplace=False)
    indexed = result.set_index("feature")

    # Group 'a' is now [1.1, 0.9, 1.0]; its mean is still 1.0 but 'nan' must not
    # appear as a class of its own.
    assert "mean_nan" not in result.columns
    assert set(result.columns) & {"mean_a", "mean_b"} == {"mean_a", "mean_b"}
    assert indexed.loc["signal", "mean_a"] == pytest.approx(1.0)

    expected = stats.f_oneway(np.array([1.1, 0.9, 1.0]), np.array([9.0, 9.1, 8.9, 9.0]))
    assert indexed.loc["signal", "f_statistic"] == pytest.approx(expected.statistic, rel=1e-9)


# ========================================================================
# classifier_permutation_importance — model-agnostic explanation
# ========================================================================


def test_permutation_importance_ranks_rbf_signal_and_is_reproducible() -> None:
    """RBF replay supports feature attribution without exposing coefficients."""
    pytest.importorskip("sklearn")
    tdata = planted_assay(n_per_class=12, n_noise=2, gap=5.0)
    artifact = fit_classifier(
        tdata,
        group_key="g",
        method="svm",
        normalization="none",
        estimator_kwargs={"kernel": "rbf", "C": 1.0, "gamma": "scale"},
        seed=4,
    )
    first = classifier_permutation_importance(
        tdata,
        group_key="g",
        model=artifact,
        n_repeats=3,
        seed=22,
        inplace=False,
    )
    second = classifier_permutation_importance(
        tdata,
        group_key="g",
        model=artifact,
        n_repeats=3,
        seed=22,
        inplace=False,
    )
    pd.testing.assert_frame_equal(first, second)
    assert first.iloc[0]["feature"] == "planted"
    assert first.iloc[0]["importance_mean"] > 0.0
    assert set(first.columns) == {
        "feature",
        "importance_mean",
        "importance_std",
        "baseline_score",
        "scoring",
        "n_repeats",
    }


def test_permutation_importance_inplace_and_validation() -> None:
    pytest.importorskip("sklearn")
    tdata = planted_assay(n_per_class=8, n_noise=1, gap=4.0)
    fit_classifier(
        tdata,
        group_key="g",
        method="logistic",
        normalization="none",
        estimator_kwargs={"max_iter": 200},
        seed=3,
    )
    result = classifier_permutation_importance(tdata, group_key="g", n_repeats=2, seed=1)
    pd.testing.assert_frame_equal(tdata.uns["classifier_permutation_importance"], result)
    assert any(
        "classifier_permutation_importance" in str(record.operation) for record in tdata.provenance
    )
    with pytest.raises(ValidationError, match="scoring"):
        classifier_permutation_importance(tdata, group_key="g", scoring="roc_auc")
    with pytest.raises(ValidationError, match="n_repeats"):
        classifier_permutation_importance(tdata, group_key="g", n_repeats=0)


# ==========================================================================
# classify — requires the [ml] extra
# ==========================================================================


def test_classify_finds_a_planted_signal() -> None:
    """A strongly planted feature gives a high AUC and ranks first in the importances."""
    pytest.importorskip("sklearn")
    result = classify(planted_assay(), group_key="g", seed=0, n_estimators=50, inplace=False)

    assert result["mean_score"] > 0.85
    assert result["scoring"] == "roc_auc"
    assert result["feature_importance"].iloc[0]["feature"] == "planted"
    assert result["n_samples"] == 40
    assert result["n_features"] == 6
    assert result["class_counts"] == {"A": 20, "B": 20}


def test_classify_scores_near_baseline_on_shuffled_labels() -> None:
    """NULL CONTROL: permuted labels must not be predictable, which pins the absence of leakage.

    The matrix is unchanged and still contains a strong planted feature; only
    the labels are permuted, so any association is gone. If cross-validation
    leaked information from the test fold — by fitting before splitting, or by
    scoring on training data — this would still score high. With a fixed seed
    the observed AUC is ~0.53, so a generous 0.75 ceiling fails loudly on
    leakage while tolerating ordinary sampling noise.
    """
    pytest.importorskip("sklearn")
    result = classify(shuffled_label_assay(), group_key="g", seed=0, n_estimators=50, inplace=False)
    assert result["mean_score"] < 0.75


def test_classify_is_deterministic_for_a_fixed_seed() -> None:
    """The same seed on the same data reproduces the per-fold scores exactly."""
    pytest.importorskip("sklearn")
    first = classify(planted_assay(), group_key="g", seed=7, n_estimators=40, inplace=False)
    second = classify(planted_assay(), group_key="g", seed=7, n_estimators=40, inplace=False)

    np.testing.assert_array_equal(first["scores"], second["scores"])
    assert first["mean_score"] == second["mean_score"]
    assert first["std_score"] == second["std_score"]


def test_classify_roc_auc_baseline_is_one_half() -> None:
    """Chance AUC does not depend on class balance, so the baseline is exactly 0.5."""
    pytest.importorskip("sklearn")
    result = classify(
        planted_assay(n_per_class=10), group_key="g", seed=0, n_estimators=30, inplace=False
    )
    assert result["baseline"] == 0.5


def test_classify_accuracy_baseline_is_the_majority_class_rate() -> None:
    """For accuracy the honest comparison is always-predict-majority: 12/20 = 0.6 here."""
    pytest.importorskip("sklearn")
    tdata = planted_assay(n_per_class=10)
    tdata.obs = pd.DataFrame({"g": ["A"] * 12 + ["B"] * 8}, index=tdata.obs.index)

    result = classify(
        tdata, group_key="g", scoring="accuracy", seed=0, n_estimators=30, inplace=False
    )
    assert result["scoring"] == "accuracy"
    assert result["baseline"] == pytest.approx(0.6)
    assert result["class_counts"] == {"A": 12, "B": 8}


def test_classify_caps_n_splits_at_the_smallest_class() -> None:
    """A fold cannot hold fewer than one sample per class, so 5 folds become 3."""
    pytest.importorskip("sklearn")
    tdata = planted_assay(n_per_class=10)
    tdata.obs = pd.DataFrame({"g": ["A"] * 17 + ["B"] * 3}, index=tdata.obs.index)

    result = classify(tdata, group_key="g", n_splits=5, seed=0, n_estimators=30, inplace=False)
    assert result["n_splits"] == 3
    assert len(result["scores"]) == 3


def test_classify_keeps_n_splits_when_every_class_is_large_enough() -> None:
    """No capping happens when the smallest class exceeds the requested fold count."""
    pytest.importorskip("sklearn")
    result = classify(
        planted_assay(), group_key="g", n_splits=4, seed=0, n_estimators=30, inplace=False
    )
    assert result["n_splits"] == 4
    assert len(result["scores"]) == 4


def test_classify_switches_to_ovr_auc_for_three_classes() -> None:
    """roc_auc is undefined for more than two classes, so it becomes roc_auc_ovr."""
    pytest.importorskip("sklearn")
    result = classify(
        three_class_assay(), group_key="g", n_splits=5, seed=0, n_estimators=30, inplace=False
    )

    assert result["scoring"] == "roc_auc_ovr"
    assert result["classes"] == ["A", "B", "C"]
    assert result["baseline"] == 0.5
    assert result["mean_score"] > 0.85


def test_classify_repeats_multiply_the_number_of_scores() -> None:
    """n_repeats runs the whole cross-validation again, giving n_splits * n_repeats scores."""
    pytest.importorskip("sklearn")
    result = classify(
        planted_assay(),
        group_key="g",
        n_splits=4,
        n_repeats=3,
        seed=0,
        n_estimators=30,
        inplace=False,
    )
    assert result["n_repeats"] == 3
    assert len(result["scores"]) == 12


def test_classify_excludes_samples_with_a_missing_label() -> None:
    """Samples with a NaN label are dropped from the fit rather than becoming a class."""
    pytest.importorskip("sklearn")
    tdata = planted_assay(n_per_class=10)
    labels = tdata.obs["g"].astype(object).to_list()
    labels[0] = np.nan
    labels[19] = np.nan
    tdata.obs = pd.DataFrame({"g": labels}, index=tdata.obs.index)

    result = classify(tdata, group_key="g", seed=0, n_estimators=30, inplace=False)
    assert result["n_samples"] == 18
    assert result["classes"] == ["A", "B"]
    assert result["class_counts"] == {"A": 9, "B": 9}


@pytest.mark.parametrize(
    ("method", "column", "kwargs"),
    [
        ("random_forest", "importance", {"n_estimators": 30}),
        ("gradient_boosting", "importance", {}),
        ("logistic", "abs_coefficient", {}),
        ("svm", "abs_coefficient", {"kernel": "linear"}),
    ],
)
def test_classify_every_method_runs_and_exposes_its_importances(
    method: str, column: str, kwargs: dict[str, object]
) -> None:
    """Each classifier fits, beats baseline on the planted signal, and names its top feature."""
    pytest.importorskip("sklearn")
    result = classify(
        planted_assay(), group_key="g", method=method, seed=0, inplace=False, **kwargs
    )

    assert result["method"] == method
    assert result["mean_score"] > result["baseline"]
    importance = result["feature_importance"]
    assert list(importance.columns) == ["feature", column]
    assert len(importance) == 6
    assert importance.iloc[0]["feature"] == "planted"
    # Sorted by descending magnitude.
    assert (np.diff(importance[column].to_numpy()) <= 1e-12).all()


def test_classifiers_tuple_is_exactly_the_dispatchable_set() -> None:
    """CLASSIFIERS is the advertised menu, and nothing in it is a typo."""
    assert CLASSIFIERS == ("random_forest", "logistic", "gradient_boosting", "svm")


def test_classify_rbf_svm_reports_no_feature_importance() -> None:
    """A kernel SVM has neither importances nor coefficients, so the key is simply absent."""
    pytest.importorskip("sklearn")
    result = classify(planted_assay(), group_key="g", method="svm", seed=0, inplace=False)
    assert "feature_importance" not in result


def test_classify_unknown_method_lists_the_valid_ones() -> None:
    """An unsupported method name raises and names every supported classifier."""
    pytest.importorskip("sklearn")
    with pytest.raises(ValidationError, match="Unknown method 'bogus'") as excinfo:
        classify(planted_assay(), group_key="g", method="bogus")
    for name in CLASSIFIERS:
        assert name in str(excinfo.value)


def test_classify_missing_group_column_raises() -> None:
    """An absent obs column is a ValidationError, not a pandas KeyError."""
    pytest.importorskip("sklearn")
    with pytest.raises(ValidationError, match="No column 'absent' in obs") as excinfo:
        classify(planted_assay(), group_key="absent")
    assert "g" in str(excinfo.value)


def test_classify_single_class_raises() -> None:
    """With one label there is nothing to classify."""
    pytest.importorskip("sklearn")
    tdata = planted_assay(n_per_class=5)
    tdata.obs = pd.DataFrame({"g": ["A"] * 10}, index=tdata.obs.index)
    with pytest.raises(ValidationError, match="only one class"):
        classify(tdata, group_key="g")


def test_classify_singleton_class_raises_and_names_it() -> None:
    """A class of one cannot be stratified, and the message must name the offending class."""
    pytest.importorskip("sklearn")
    tdata = planted_assay(n_per_class=5)
    tdata.obs = pd.DataFrame({"g": ["A"] * 9 + ["B"]}, index=tdata.obs.index)
    with pytest.raises(ValidationError, match="single sample") as excinfo:
        classify(tdata, group_key="g")
    assert "'B'" in str(excinfo.value)


def test_classify_inplace_stores_the_result_and_records_provenance() -> None:
    """inplace=True parks the result dict under key_added and appends one provenance step."""
    pytest.importorskip("sklearn")
    tdata = planted_assay(n_per_class=10)
    before = len(tdata.provenance)
    result = classify(tdata, group_key="g", seed=0, n_estimators=30)

    assert tdata.uns["classification"] is result
    assert tdata.uns["classification"]["mean_score"] == result["mean_score"]
    assert len(tdata.provenance) == before + 1
    assert any("tl.classify" in str(record.operation) for record in tdata.provenance)


def test_classify_honours_key_added_and_inplace_false() -> None:
    """key_added picks the uns slot; inplace=False writes nothing at all."""
    pytest.importorskip("sklearn")
    tdata = planted_assay(n_per_class=10)
    classify(tdata, group_key="g", seed=0, n_estimators=30, key_added="rf")
    assert "rf" in tdata.uns
    assert "classification" not in tdata.uns

    other = planted_assay(n_per_class=10)
    classify(other, group_key="g", seed=0, n_estimators=30, inplace=False)
    assert "classification" not in other.uns
    assert len(other.provenance) == 0


def test_classify_trains_on_a_named_layer() -> None:
    """layer selects the matrix, so a layer with the signal removed loses the signal."""
    pytest.importorskip("sklearn")
    tdata = planted_assay()
    flattened = tdata.X.copy()
    flattened["planted"] = 0.0
    tdata.set_layer("flat", flattened)

    with_signal = classify(tdata, group_key="g", seed=0, n_estimators=50, inplace=False)
    without = classify(tdata, group_key="g", layer="flat", seed=0, n_estimators=50, inplace=False)

    assert with_signal["mean_score"] > 0.85
    assert without["mean_score"] < with_signal["mean_score"]
    assert without["feature_importance"].set_index("feature").loc["planted", "importance"] == 0.0


# ==========================================================================
# cross_cohort_classify — whole cohorts are held out
# ==========================================================================


def test_cross_cohort_classify_holds_out_each_cohort_and_predicts_once() -> None:
    pytest.importorskip("sklearn")
    tdata = multi_cohort_assay()
    result = cross_cohort_classify(
        tdata,
        group_key="g",
        cohort_key="cohort",
        subject_key="subject",
        positive_class="case",
        normalization="none",
        seed=0,
        n_estimators=60,
        inplace=False,
    )

    assert result["mean_score"] > 0.9
    assert result["minimum_score"] > 0.85
    assert result["positive_class"] == "case"
    assert result["cohorts"] == ["north", "south", "west"]
    assert result["folds"]["held_out_cohort"].tolist() == ["north", "south", "west"]
    assert (result["folds"]["n_training_cohorts"] == 2).all()
    assert (result["folds"]["n_train"] == 64).all()
    assert (result["folds"]["n_test"] == 32).all()
    predictions = result["predictions"]
    assert len(predictions) == 96
    assert predictions["sample_id"].is_unique
    assert set(predictions["sample_id"]) == set(tdata.obs.index)
    expected_cohorts = tdata.obs.loc[predictions["sample_id"], "cohort"].to_numpy()
    np.testing.assert_array_equal(predictions["held_out_cohort"].to_numpy(), expected_cohorts)


def test_cross_cohort_preprocessing_is_fitted_on_training_rows_only(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    sklearn = pytest.importorskip("sklearn.feature_selection")
    original = sklearn.SelectKBest.fit
    fitted_sizes: list[int] = []

    def record_fit(self, matrix, labels, **kwargs):
        fitted_sizes.append(len(labels))
        return original(self, matrix, labels, **kwargs)

    monkeypatch.setattr(sklearn.SelectKBest, "fit", record_fit)
    result = cross_cohort_classify(
        multi_cohort_assay(),
        group_key="g",
        cohort_key="cohort",
        positive_class="case",
        normalization="none",
        scale=True,
        select_k=2,
        seed=2,
        n_estimators=30,
        inplace=False,
    )

    assert fitted_sizes == [64, 64, 64]
    assert result["select_k"] == 2
    assert result["scale"] is True
    assert result["n_features"] == 4


def test_cross_cohort_null_control_stays_near_chance() -> None:
    pytest.importorskip("sklearn")
    tdata = multi_cohort_assay()
    rng = np.random.default_rng(2026)
    for cohort in tdata.obs["cohort"].unique():
        mask = tdata.obs["cohort"] == cohort
        shuffled = tdata.obs.loc[mask, "g"].to_numpy().copy()
        rng.shuffle(shuffled)
        tdata.obs.loc[mask, "g"] = shuffled

    result = cross_cohort_classify(
        tdata,
        group_key="g",
        cohort_key="cohort",
        positive_class="case",
        normalization="none",
        seed=0,
        n_estimators=80,
        inplace=False,
    )
    assert result["mean_score"] < 0.7


def test_cross_cohort_rejects_subject_leakage_and_single_class_cohort() -> None:
    pytest.importorskip("sklearn")
    leaked = multi_cohort_assay()
    north = leaked.obs.index[leaked.obs["cohort"] == "north"][0]
    south = leaked.obs.index[leaked.obs["cohort"] == "south"][0]
    leaked.obs.loc[south, "subject"] = leaked.obs.loc[north, "subject"]
    with pytest.raises(ValidationError, match="occur in more than one cohort"):
        cross_cohort_classify(
            leaked,
            group_key="g",
            cohort_key="cohort",
            subject_key="subject",
            normalization="none",
        )

    one_class = multi_cohort_assay()
    one_class.obs.loc[one_class.obs["cohort"] == "west", "g"] = "case"
    with pytest.raises(ValidationError, match="does not leave both classes"):
        cross_cohort_classify(
            one_class,
            group_key="g",
            cohort_key="cohort",
            positive_class="case",
            normalization="none",
            n_estimators=10,
        )


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"normalization": "bogus"}, "Unknown normalization"),
        ({"select_k": 0}, "select_k must be between"),
        ({"select_k": 99}, "select_k must be between"),
        ({"positive_class": "absent"}, "positive_class 'absent' is absent"),
        ({"scoring": "average_precision"}, "Unsupported cross-cohort scoring"),
        ({"n_jobs": 0}, "n_jobs cannot be zero"),
    ],
)
def test_cross_cohort_rejects_invalid_configuration(
    kwargs: dict[str, object], message: str
) -> None:
    pytest.importorskip("sklearn")
    options: dict[str, object] = {"normalization": "none", "n_estimators": 10}
    options.update(kwargs)
    with pytest.raises(ValidationError, match=message):
        cross_cohort_classify(
            multi_cohort_assay(),
            group_key="g",
            cohort_key="cohort",
            **options,
        )


def test_cross_cohort_rejects_missing_or_invalid_data() -> None:
    pytest.importorskip("sklearn")
    tdata = multi_cohort_assay()
    with pytest.raises(ValidationError, match="No cohort column"):
        cross_cohort_classify(tdata, group_key="g", cohort_key="missing")

    missing_label = multi_cohort_assay()
    missing_label.obs.loc[missing_label.obs.index[0], "cohort"] = np.nan
    with pytest.raises(ValidationError, match="missing cohort labels"):
        cross_cohort_classify(missing_label, group_key="g", cohort_key="cohort")

    nonfinite = multi_cohort_assay()
    nonfinite.X.iloc[0, 0] = np.inf
    with pytest.raises(ValidationError, match="NaN or infinite"):
        cross_cohort_classify(nonfinite, group_key="g", cohort_key="cohort")

    negative = multi_cohort_assay()
    with pytest.raises(ValidationError, match="requires non-negative"):
        cross_cohort_classify(negative, group_key="g", cohort_key="cohort")


def test_cross_cohort_is_deterministic_and_records_provenance() -> None:
    pytest.importorskip("sklearn")
    first_data = multi_cohort_assay()
    first = cross_cohort_classify(
        first_data,
        group_key="g",
        cohort_key="cohort",
        normalization="none",
        seed=11,
        n_estimators=40,
    )
    second = cross_cohort_classify(
        multi_cohort_assay(),
        group_key="g",
        cohort_key="cohort",
        normalization="none",
        seed=11,
        n_estimators=40,
        inplace=False,
    )

    np.testing.assert_array_equal(first["scores"], second["scores"])
    pd.testing.assert_frame_equal(first["predictions"], second["predictions"])
    assert first_data.uns["cross_cohort_classification"] is first
    assert first_data.provenance.operations() == ["tl.cross_cohort_classify"]


def test_cross_cohort_result_survives_tdata_roundtrip(tmp_path: Path) -> None:
    pytest.importorskip("sklearn")
    from thetaverse.io import load_tdata, save_tdata

    tdata = multi_cohort_assay()
    original = cross_cohort_classify(
        tdata,
        group_key="g",
        cohort_key="cohort",
        normalization="none",
        seed=3,
        n_estimators=20,
    )
    restored = load_tdata(save_tdata(tdata, tmp_path / "cross-cohort"))
    result = restored.uns["cross_cohort_classification"]

    np.testing.assert_array_equal(result["scores"], original["scores"])
    pd.testing.assert_frame_equal(result["folds"], original["folds"])
    pd.testing.assert_frame_equal(result["predictions"], original["predictions"])


# ==========================================================================
# predefined_split_classify — declared external validation split
# ==========================================================================


def _predefined_split_assay() -> ThetaData:
    tdata = multi_cohort_assay()
    tdata.obs["split"] = np.where(tdata.obs["cohort"].eq("west"), "test", "train")
    return tdata


def test_predefined_split_classify_is_leakage_safe_and_roundtrips(tmp_path: Path) -> None:
    pytest.importorskip("sklearn")
    first_data = _predefined_split_assay()
    kwargs = {
        "group_key": "g",
        "split_key": "split",
        "train_value": "train",
        "test_value": "test",
        "positive_class": "case",
        "method": "logistic",
        "normalization": "none",
        "seed": 13,
    }
    first = predefined_split_classify(first_data, **kwargs)
    second = predefined_split_classify(_predefined_split_assay(), **kwargs, inplace=False)

    assert first["n_train"] == 64
    assert first["n_test"] == 32
    assert first["train_sample_ids"]
    assert first["test_sample_ids"]
    assert first["test_sample_ids"] == first["predictions"]["sample_id"].tolist()
    assert first["mean_score"] == first["score"]
    assert first["baseline"] == pytest.approx(0.5)
    assert first_data.uns["predefined_split_classification"] is first
    assert first_data.provenance.operations() == ["tl.predefined_split_classify"]
    assert second["score"] == pytest.approx(first["score"])
    pd.testing.assert_frame_equal(first["predictions"], second["predictions"])

    from thetaverse.io import load_tdata, save_tdata

    restored = load_tdata(save_tdata(first_data, tmp_path / "predefined-split"))
    stored = get_predefined_split_classification(restored)
    assert stored is not None
    pd.testing.assert_frame_equal(stored["predictions"], first["predictions"])
    assert stored["train_sample_ids"] == first["train_sample_ids"]


@pytest.mark.parametrize(
    ("mutator", "message"),
    [
        (
            lambda data: data.obs.__setitem__("split", "train"),
            "at least one training and one test",
        ),
        (
            lambda data: data.obs.__setitem__(
                "split",
                data.obs["split"].mask(data.obs.index == data.obs.index[-1], "other"),
            ),
            "unassigned split values",
        ),
    ],
)
def test_predefined_split_classify_rejects_ambiguous_assignments(mutator, message: str) -> None:
    pytest.importorskip("sklearn")
    data = _predefined_split_assay()
    mutator(data)
    with pytest.raises(ValidationError, match=message):
        predefined_split_classify(
            data,
            group_key="g",
            split_key="split",
            train_value="train",
            test_value="test",
            normalization="none",
        )


# ===========================================================================
# fit_classifier / predict_classifier — portable JSON model artifact
# ===========================================================================


def test_portable_classifier_artifact_predicts_and_roundtrips(tmp_path: Path) -> None:
    pytest.importorskip("sklearn")
    data = _predefined_split_assay()
    artifact = fit_classifier(
        data,
        group_key="g",
        method="logistic",
        normalization="none",
        scale=True,
        select_k=2,
        seed=5,
        estimator_kwargs={"max_iter": 300},
    )

    assert artifact["schema"] == "thetaverse.classifier-model/v1"
    assert artifact["artifact_type"] == "binary_logistic_classifier"
    assert len(artifact["model_id"]) == 64
    predictions = predict_classifier(data, group_key="g")
    assert len(predictions) == data.n_obs
    assert predictions["model_id"].eq(artifact["model_id"]).all()
    assert predictions["observed"].tolist() == data.obs["g"].astype(str).tolist()
    assert predictions["positive_score"].between(0.0, 1.0).all()
    assert data.uns["classifier_model"] is artifact
    assert data.provenance.operations() == ["tl.fit_classifier", "tl.predict_classifier"]

    from thetaverse.io import load_tdata, save_tdata

    restored = load_tdata(save_tdata(data, tmp_path / "portable-model"))
    restored_predictions = predict_classifier(restored, group_key="g", inplace=False)
    pd.testing.assert_frame_equal(predictions, restored_predictions)


def test_portable_classifier_rejects_tampered_or_incompatible_artifact() -> None:
    pytest.importorskip("sklearn")
    data = _predefined_split_assay()
    artifact = fit_classifier(data, group_key="g", normalization="none", seed=3)
    tampered = dict(artifact)
    tampered["intercept"] = [float(tampered["intercept"][0]) + 1.0]
    with pytest.raises(ValidationError, match="integrity check failed"):
        predict_classifier(data, model=tampered, inplace=False)

    mismatched = ThetaData(data.X.drop(columns=["signal"]), obs=data.obs.copy())
    with pytest.raises(ValidationError, match="features do not match"):
        predict_classifier(mismatched, model=artifact, inplace=False)


def test_portable_random_forest_artifact_matches_sklearn_and_replays_without_pickle(
    tmp_path: Path,
) -> None:
    pytest.importorskip("sklearn")
    from sklearn.ensemble import RandomForestClassifier

    data = _predefined_split_assay()
    artifact = fit_classifier(
        data,
        group_key="g",
        method="random_forest",
        normalization="none",
        scale=True,
        select_k=2,
        seed=12,
        estimator_kwargs={"n_estimators": 9, "max_depth": 3},
    )
    assert artifact["schema"] == "thetaverse.classifier-model/v2"
    assert artifact["artifact_type"] == "binary_random_forest_classifier"
    assert artifact["n_trees"] == 9
    predictions = predict_classifier(data, model=artifact, inplace=False)

    # Rebuild the same fold-local preprocessing and estimator only for a
    # numerical parity check; the deployed prediction path does not import it.
    frame = data.get_matrix(None)
    X = frame.to_numpy(dtype=float)
    from sklearn.feature_selection import SelectKBest, f_classif
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler

    y = data.obs["g"].astype(str).to_numpy()
    reference = make_pipeline(
        SelectKBest(f_classif, k=2),
        StandardScaler(),
        RandomForestClassifier(n_estimators=9, max_depth=3, random_state=12, n_jobs=1),
    ).fit(X, y)
    np.testing.assert_allclose(
        predictions["positive_score"].to_numpy(), reference.predict_proba(X)[:, 1]
    )
    assert predictions["predicted"].tolist() == reference.predict(X).tolist()

    from thetaverse.ml import load_classifier, save_classifier

    restored = load_classifier(save_classifier(artifact, tmp_path / "rf.json"))
    assert restored == artifact
    assert "pickle" not in (tmp_path / "rf.json").read_text(encoding="utf-8").lower()
    pd.testing.assert_frame_equal(
        predictions,
        predict_classifier(data, model=restored, inplace=False),
    )


@pytest.mark.parametrize("multiclass", [False, True])
def test_portable_gradient_boosting_artifact_matches_sklearn_and_roundtrips(
    tmp_path: Path, multiclass: bool
) -> None:
    """GradientBoosting v3 replays sklearn's link-space trees exactly."""
    pytest.importorskip("sklearn")
    from sklearn.ensemble import GradientBoostingClassifier
    from sklearn.feature_selection import SelectKBest, f_classif
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler

    data = three_class_assay() if multiclass else _predefined_split_assay()
    kwargs = {"n_estimators": 8, "max_depth": 2, "learning_rate": 0.1}
    artifact = fit_classifier(
        data,
        group_key="g",
        method="gradient_boosting",
        normalization="none",
        scale=True,
        select_k=2,
        seed=17,
        estimator_kwargs=kwargs,
    )
    assert artifact["schema"] == "thetaverse.classifier-model/v3"
    expected_type = (
        "multiclass_gradient_boosting_classifier"
        if multiclass
        else "binary_gradient_boosting_classifier"
    )
    assert artifact["artifact_type"] == expected_type
    reference = make_pipeline(
        SelectKBest(f_classif, k=2),
        StandardScaler(),
        GradientBoostingClassifier(random_state=17, **kwargs),
    ).fit(data.X.to_numpy(dtype=float), data.obs["g"].astype(str).to_numpy())
    predictions = predict_classifier(data, model=artifact, inplace=False)
    if multiclass:
        probability_columns = [f"probability_{label}" for label in reference.classes_]
        np.testing.assert_allclose(
            predictions[probability_columns].to_numpy(), reference.predict_proba(data.X)
        )
    else:
        np.testing.assert_allclose(
            predictions["positive_score"].to_numpy(), reference.predict_proba(data.X)[:, 1]
        )
    assert predictions["predicted"].tolist() == reference.predict(data.X).tolist()

    from thetaverse.ml import load_classifier, save_classifier

    restored = load_classifier(save_classifier(artifact, tmp_path / "gb.json"))
    assert restored == artifact
    assert "pickle" not in (tmp_path / "gb.json").read_text(encoding="utf-8").lower()
    pd.testing.assert_frame_equal(
        predictions, predict_classifier(data, model=restored, inplace=False)
    )


@pytest.mark.parametrize("multiclass", [False, True])
def test_portable_linear_svm_artifact_matches_sklearn(multiclass: bool) -> None:
    """SVM v4 replays linear SVC coefficients, including OVO-to-OVR scores."""
    pytest.importorskip("sklearn")
    from sklearn.feature_selection import SelectKBest, f_classif
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    from sklearn.svm import SVC

    data = three_class_assay() if multiclass else _predefined_split_assay()
    artifact = fit_classifier(
        data,
        group_key="g",
        method="svm",
        normalization="none",
        scale=True,
        select_k=2,
        seed=23,
        estimator_kwargs={"C": 1.2},
    )
    assert artifact["schema"] == "thetaverse.classifier-model/v4"
    reference = make_pipeline(
        SelectKBest(f_classif, k=2),
        StandardScaler(),
        SVC(kernel="linear", C=1.2, random_state=23, decision_function_shape="ovr"),
    ).fit(data.X.to_numpy(dtype=float), data.obs["g"].astype(str).to_numpy())
    predictions = predict_classifier(data, model=artifact, inplace=False)
    decision = reference.decision_function(data.X)
    if multiclass:
        expected = np.exp(decision - decision.max(axis=1, keepdims=True))
        expected /= expected.sum(axis=1, keepdims=True)
        columns = [f"probability_{label}" for label in reference.classes_]
        np.testing.assert_allclose(predictions[columns].to_numpy(), expected)
    else:
        np.testing.assert_allclose(
            predictions["positive_score"].to_numpy(),
            1.0 / (1.0 + np.exp(-decision)),
        )
    assert predictions["predicted"].tolist() == reference.predict(data.X).tolist()


@pytest.mark.parametrize("multiclass", [False, True])
def test_portable_rbf_svm_artifact_matches_sklearn(multiclass: bool) -> None:
    """SVM v5 replays RBF support vectors and OVO-to-OVR scores."""
    pytest.importorskip("sklearn")
    from sklearn.feature_selection import SelectKBest, f_classif
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    from sklearn.svm import SVC

    data = three_class_assay() if multiclass else _predefined_split_assay()
    artifact = fit_classifier(
        data,
        group_key="g",
        method="svm",
        normalization="none",
        scale=True,
        select_k=2,
        seed=23,
        estimator_kwargs={"C": 1.2, "kernel": "rbf", "gamma": "scale"},
    )
    assert artifact["schema"] == "thetaverse.classifier-model/v5"
    assert artifact["kernel"] == "rbf"
    reference = make_pipeline(
        SelectKBest(f_classif, k=2),
        StandardScaler(),
        SVC(kernel="rbf", C=1.2, gamma="scale", random_state=23, decision_function_shape="ovr"),
    ).fit(data.X.to_numpy(dtype=float), data.obs["g"].astype(str).to_numpy())
    predictions = predict_classifier(data, model=artifact, inplace=False)
    decision = reference.decision_function(data.X)
    if multiclass:
        expected = np.exp(decision - decision.max(axis=1, keepdims=True))
        expected /= expected.sum(axis=1, keepdims=True)
        columns = [f"probability_{label}" for label in reference.classes_]
        np.testing.assert_allclose(predictions[columns].to_numpy(), expected)
    else:
        np.testing.assert_allclose(
            predictions["positive_score"].to_numpy(),
            1.0 / (1.0 + np.exp(-decision)),
        )
    assert predictions["predicted"].tolist() == reference.predict(data.X).tolist()


@pytest.mark.parametrize(
    ("kernel", "kernel_kwargs"),
    [
        ("poly", {"degree": 2, "coef0": 1.0}),
        ("sigmoid", {"degree": 2, "coef0": 0.2}),
    ],
)
@pytest.mark.parametrize("multiclass", [False, True])
def test_portable_builtin_nonlinear_svm_artifact_matches_sklearn(
    kernel: str, kernel_kwargs: dict[str, float], multiclass: bool
) -> None:
    """SVM v6 replays sklearn's polynomial and sigmoid support-vector state."""
    pytest.importorskip("sklearn")
    from sklearn.feature_selection import SelectKBest, f_classif
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    from sklearn.svm import SVC

    data = three_class_assay() if multiclass else _predefined_split_assay()
    kwargs = {"C": 1.2, "kernel": kernel, "gamma": "scale", **kernel_kwargs}
    artifact = fit_classifier(
        data,
        group_key="g",
        method="svm",
        normalization="none",
        scale=True,
        select_k=2,
        seed=23,
        estimator_kwargs=kwargs,
    )
    assert artifact["schema"] == "thetaverse.classifier-model/v6"
    assert artifact["kernel"] == kernel
    assert artifact["degree"] == 2
    assert artifact["coef0"] == kernel_kwargs["coef0"]
    reference = make_pipeline(
        SelectKBest(f_classif, k=2),
        StandardScaler(),
        SVC(random_state=23, decision_function_shape="ovr", **kwargs),
    ).fit(data.X.to_numpy(dtype=float), data.obs["g"].astype(str).to_numpy())
    predictions = predict_classifier(data, model=artifact, inplace=False)
    decision = reference.decision_function(data.X)
    if multiclass:
        expected = np.exp(decision - decision.max(axis=1, keepdims=True))
        expected /= expected.sum(axis=1, keepdims=True)
        columns = [f"probability_{label}" for label in reference.classes_]
        np.testing.assert_allclose(predictions[columns].to_numpy(), expected)
    else:
        np.testing.assert_allclose(
            predictions["positive_score"].to_numpy(),
            1.0 / (1.0 + np.exp(-decision)),
        )
    assert predictions["predicted"].tolist() == reference.predict(data.X).tolist()


def test_fit_classifier_rejects_nonportable_method() -> None:
    pytest.importorskip("sklearn")
    with pytest.raises(ValidationError, match="Portable classifier method"):
        fit_classifier(_predefined_split_assay(), group_key="g", method="random_forest")


def test_portable_svm_rejects_unsupported_kernel_options() -> None:
    pytest.importorskip("sklearn")
    data = _predefined_split_assay()
    with pytest.raises(ValidationError, match="break_ties=False"):
        fit_classifier(
            data,
            group_key="g",
            method="svm",
            normalization="none",
            estimator_kwargs={"kernel": "rbf", "break_ties": True},
        )
    with pytest.raises(ValidationError, match=r"linear.*rbf.*poly.*sigmoid"):
        fit_classifier(
            data,
            group_key="g",
            method="svm",
            normalization="none",
            estimator_kwargs={"kernel": "precomputed"},
        )


def test_portable_classifier_supports_multiclass_probabilities() -> None:
    pytest.importorskip("sklearn")
    data = three_class_assay()
    artifact = fit_classifier(
        data,
        group_key="g",
        normalization="none",
        scale=True,
        seed=8,
        estimator_kwargs={"max_iter": 300},
    )
    assert artifact["artifact_type"] == "multiclass_logistic_classifier"
    assert artifact["positive_class"] is None
    predictions = predict_classifier(data, group_key="g", inplace=False)
    probability_columns = [column for column in predictions if column.startswith("probability_")]
    assert len(probability_columns) == 3
    np.testing.assert_allclose(predictions[probability_columns].sum(axis=1), 1.0)
    assert predictions["predicted_score"].between(0.0, 1.0).all()


def test_prospective_cohort_classify_scores_future_samples_once(tmp_path: Path) -> None:
    pytest.importorskip("sklearn")
    tdata = multi_cohort_assay()
    tdata.obs["time"] = np.tile([0.0] * 12 + [1.0] * 4, 6)
    result = prospective_cohort_classify(
        tdata,
        group_key="g",
        time_key="time",
        train_until=0.5,
        cohort_key="cohort",
        subject_key="subject",
        method="logistic",
        normalization="none",
        seed=0,
    )

    assert result["temporal_split"] == "train_time < train_until <= future_test_time"
    assert result["n_train"] == 72
    assert result["n_test"] == 24
    assert result["train_time_max"] == 0.0
    assert result["test_time_min"] == 1.0
    assert result["subject_overlap_count"] == 0
    assert result["predictions"]["sample_id"].is_unique
    assert len(result["predictions"]) == 24
    assert result["cohort_summary"].shape[0] == 3
    assert result["cohort_summary"]["status"].eq("scored").all()
    assert tdata.provenance.operations() == ["tl.prospective_cohort_classify"]
    assert tdata.uns["prospective_cohort_classification"] is result

    from thetaverse.io import load_tdata, save_tdata

    restored = load_tdata(save_tdata(tdata, tmp_path / "prospective"))
    stored = get_prospective_cohort_classification(restored)
    assert stored is not None
    pd.testing.assert_frame_equal(stored["predictions"], result["predictions"])
    pd.testing.assert_frame_equal(stored["cohort_summary"], result["cohort_summary"])


def test_prospective_cohort_classify_rejects_subject_crossing_cutoff() -> None:
    pytest.importorskip("sklearn")
    tdata = multi_cohort_assay()
    tdata.obs["time"] = np.concatenate([np.tile([0.0] * 12 + [1.0] * 4, 2) for _ in range(3)])
    tdata.obs.loc[tdata.obs.index[28], "subject"] = tdata.obs.loc[tdata.obs.index[0], "subject"]
    with pytest.raises(ValidationError, match="cross the prospective cutoff"):
        prospective_cohort_classify(
            tdata,
            group_key="g",
            time_key="time",
            train_until=1.0,
            subject_key="subject",
            normalization="none",
            estimator_kwargs={"n_estimators": 10},
        )


# ==========================================================================
# nested_cross_cohort_classify — tuning stays inside outer training cohorts
# ==========================================================================


def test_nested_cross_cohort_reports_complete_inner_and_outer_evidence() -> None:
    pytest.importorskip("sklearn")
    result = nested_cross_cohort_classify(
        multi_cohort_assay(),
        group_key="g",
        cohort_key="cohort",
        subject_key="subject",
        positive_class="case",
        method="logistic",
        parameter_grid={"C": [0.05, 1.0], "scale": [False, True]},
        normalization="none",
        select_k=2,
        seed=4,
        inplace=False,
    )

    assert result["tuning"] == "nested_leave_one_cohort_out"
    assert result["n_candidates"] == 4
    assert result["mean_score"] > 0.95
    assert len(result["folds"]) == 3
    assert len(result["inner_scores"]) == 24  # 3 outer x 4 candidates x 2 inner
    assert len(result["selection"]) == 12
    assert result["selection"].groupby("outer_held_out_cohort")["selected"].sum().eq(1).all()
    assert result["predictions"]["sample_id"].is_unique
    assert set(result["predictions"]["sample_id"]) == set(multi_cohort_assay().obs.index)
    assert (result["folds"]["n_train"] == 64).all()
    assert (result["folds"]["n_test"] == 32).all()
    for encoded in result["folds"]["selected_parameters"]:
        parameters = json.loads(encoded)
        assert parameters["select_k"] == 2
        assert parameters["C"] in {0.05, 1.0}
    json.dumps(result["candidates"], allow_nan=False)


def test_nested_preprocessing_never_fits_on_outer_test_rows(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    sklearn = pytest.importorskip("sklearn.feature_selection")
    original = sklearn.SelectKBest.fit
    fitted_sizes: list[int] = []

    def record_fit(self, matrix, labels, **kwargs):
        fitted_sizes.append(len(labels))
        return original(self, matrix, labels, **kwargs)

    monkeypatch.setattr(sklearn.SelectKBest, "fit", record_fit)
    nested_cross_cohort_classify(
        multi_cohort_assay(),
        group_key="g",
        cohort_key="cohort",
        positive_class="case",
        method="logistic",
        parameter_grid={"C": [0.05, 1.0]},
        normalization="none",
        select_k=2,
        seed=5,
        inplace=False,
    )

    # Per outer fold: 2 candidates x 2 inner fits on one 32-sample cohort,
    # then one selected fit on the 64 outer-training samples.
    assert fitted_sizes.count(32) == 12
    assert fitted_sizes.count(64) == 3
    assert 96 not in fitted_sizes


def test_nested_selection_does_not_read_the_outer_test_matrix() -> None:
    pytest.importorskip("sklearn")
    original_data = multi_cohort_assay()
    altered_data = multi_cohort_assay()
    outer_mask = altered_data.obs["cohort"] == "north"
    altered_data.X.loc[outer_mask] = altered_data.X.loc[outer_mask] * -20.0 + 1000.0

    kwargs = {
        "group_key": "g",
        "cohort_key": "cohort",
        "positive_class": "case",
        "method": "logistic",
        "parameter_grid": {"C": [0.05, 1.0]},
        "normalization": "none",
        "seed": 7,
        "inplace": False,
    }
    original = nested_cross_cohort_classify(original_data, **kwargs)
    altered = nested_cross_cohort_classify(altered_data, **kwargs)

    original_selection = (
        original["selection"].query("outer_held_out_cohort == 'north'").reset_index(drop=True)
    )
    altered_selection = (
        altered["selection"].query("outer_held_out_cohort == 'north'").reset_index(drop=True)
    )
    pd.testing.assert_frame_equal(original_selection, altered_selection)
    original_inner = (
        original["inner_scores"].query("outer_held_out_cohort == 'north'").reset_index(drop=True)
    )
    altered_inner = (
        altered["inner_scores"].query("outer_held_out_cohort == 'north'").reset_index(drop=True)
    )
    pd.testing.assert_frame_equal(original_inner, altered_inner)


def test_nested_null_control_stays_near_chance() -> None:
    pytest.importorskip("sklearn")
    tdata = multi_cohort_assay()
    rng = np.random.default_rng(2026)
    for cohort in tdata.obs["cohort"].unique():
        mask = tdata.obs["cohort"] == cohort
        shuffled = tdata.obs.loc[mask, "g"].to_numpy().copy()
        rng.shuffle(shuffled)
        tdata.obs.loc[mask, "g"] = shuffled

    result = nested_cross_cohort_classify(
        tdata,
        group_key="g",
        cohort_key="cohort",
        positive_class="case",
        method="logistic",
        parameter_grid={"C": [0.05, 1.0]},
        normalization="none",
        seed=3,
        inplace=False,
    )
    assert result["mean_score"] < 0.7


def test_nested_missing_dependency_names_the_ml_extra(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import thetaverse.ml._ml as ml_module

    def unavailable(module: str, purpose: str | None = None):
        raise MissingDependencyError("sklearn", extra="ml", purpose=purpose)

    monkeypatch.setattr(ml_module, "require", unavailable)
    with pytest.raises(MissingDependencyError, match=r"thetaverse\[ml\]"):
        nested_cross_cohort_classify(
            multi_cohort_assay(),
            group_key="g",
            cohort_key="cohort",
            method="logistic",
            parameter_grid={"C": [0.1, 1.0]},
            normalization="none",
            inplace=False,
        )


@pytest.mark.parametrize(
    ("grid", "message"),
    [
        ({}, "at least two distinct candidate"),
        ({"C": [1.0]}, "at least two distinct candidate"),
        ({"C": "not-a-sequence"}, "non-string sequence"),
        ({"random_state": [1, 2]}, "cannot tune controlled"),
        ({"select_k": [0, 2]}, "select_k must be between"),
        ({"C": [float("nan"), 1.0]}, "finite JSON-compatible"),
        ({"not_a_parameter": [1, 2]}, "Invalid estimator parameters"),
    ],
)
def test_nested_rejects_invalid_parameter_grids(grid: dict[str, object], message: str) -> None:
    pytest.importorskip("sklearn")
    with pytest.raises(ValidationError, match=message):
        nested_cross_cohort_classify(
            multi_cohort_assay(),
            group_key="g",
            cohort_key="cohort",
            method="logistic",
            parameter_grid=grid,
            normalization="none",
            inplace=False,
        )


def test_nested_requires_three_cohorts_and_both_classes() -> None:
    pytest.importorskip("sklearn")
    two_cohorts = multi_cohort_assay()
    two_cohorts.obs.loc[two_cohorts.obs["cohort"] == "west", "cohort"] = "south"
    with pytest.raises(ValidationError, match="at least three cohorts"):
        nested_cross_cohort_classify(
            two_cohorts,
            group_key="g",
            cohort_key="cohort",
            parameter_grid={"C": [0.1, 1.0]},
            method="logistic",
            normalization="none",
        )

    one_class = multi_cohort_assay()
    one_class.obs.loc[one_class.obs["cohort"] == "west", "g"] = "case"
    with pytest.raises(ValidationError, match="does not leave both classes"):
        nested_cross_cohort_classify(
            one_class,
            group_key="g",
            cohort_key="cohort",
            parameter_grid={"C": [0.1, 1.0]},
            method="logistic",
            normalization="none",
        )


def test_nested_is_deterministic_records_provenance_and_roundtrips(
    tmp_path: Path,
) -> None:
    pytest.importorskip("sklearn")
    from thetaverse.io import load_tdata, save_tdata

    first_data = multi_cohort_assay()
    kwargs = {
        "group_key": "g",
        "cohort_key": "cohort",
        "positive_class": "case",
        "method": "logistic",
        "parameter_grid": {"C": [0.05, 1.0]},
        "normalization": "none",
        "seed": 13,
    }
    first = nested_cross_cohort_classify(first_data, **kwargs)
    second = nested_cross_cohort_classify(multi_cohort_assay(), **kwargs, inplace=False)
    np.testing.assert_array_equal(first["scores"], second["scores"])
    pd.testing.assert_frame_equal(first["inner_scores"], second["inner_scores"])
    pd.testing.assert_frame_equal(first["selection"], second["selection"])
    assert first_data.uns["nested_cross_cohort_classification"] is first
    assert first_data.provenance.operations() == ["tl.nested_cross_cohort_classify"]

    restored = load_tdata(save_tdata(first_data, tmp_path / "nested-cross-cohort"))
    saved = restored.uns["nested_cross_cohort_classification"]
    pd.testing.assert_frame_equal(saved["folds"], first["folds"])
    pd.testing.assert_frame_equal(saved["inner_scores"], first["inner_scores"])
    pd.testing.assert_frame_equal(saved["selection"], first["selection"])
    pd.testing.assert_frame_equal(saved["predictions"], first["predictions"])


# ==========================================================================
# lazy-import invariant
# ==========================================================================


def test_importing_thetaverse_ml_does_not_pull_in_sklearn() -> None:
    """Touching thetaverse.ml must leave sklearn unimported — the ml extra stays optional."""
    script = (
        "import sys\n"
        "import thetaverse\n"
        "thetaverse.ml\n"
        "assert 'sklearn' not in sys.modules, sorted(\n"
        "    m for m in sys.modules if m.startswith('sklearn')\n"
        ")\n"
        "print('clean')\n"
    )
    completed = subprocess.run(
        [sys.executable, "-c", script],
        capture_output=True,
        text=True,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == "clean"
