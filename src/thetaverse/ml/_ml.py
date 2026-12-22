"""Supervised classification of samples from their feature profiles.

The question this answers is "can community composition predict the group
label, and which features carry that signal". It is a different question from
differential abundance, which tests features one at a time: a classifier can
find signal that is distributed across many features, none of which is
individually significant.

scikit-learn is an optional extra, imported at call time. The one exception is
:func:`feature_importance_univariate`, which ranks features using scipy alone
so that a first look at predictive signal needs nothing extra installed.
"""

from __future__ import annotations

import hashlib
import json
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from itertools import product
from typing import Any, Literal

import numpy as np
import pandas as pd

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.lazy import require
from ..core.logging import get_logger
from ..core.rng import resolve_seed
from ..core.thetadata import ThetaData

__all__ = [
    "classify",
    "cross_cohort_classify",
    "nested_cross_cohort_classify",
    "predefined_split_classify",
    "fit_classifier",
    "predict_classifier",
    "prospective_cohort_classify",
    "feature_importance_univariate",
    "classifier_permutation_importance",
    "CLASSIFIERS",
    "PORTABLE_CLASSIFIERS",
]

_logger = get_logger(__name__)

#: Classifier names accepted by :func:`classify`.
CLASSIFIERS: tuple[str, ...] = ("random_forest", "logistic", "gradient_boosting", "svm")

# Portable artifacts have explicit, executable-code-free representations.  The
# first schema is retained for backwards compatibility with Logistic models;
# RandomForest, GradientBoosting and SVM each use an explicit schema containing
# only validated numerical arrays.  Linear SVMs use coefficient arrays while
# built-in nonlinear SVMs use support vectors, dual coefficients and numeric
# kernel parameters.
PORTABLE_CLASSIFIERS: tuple[str, ...] = (
    "logistic",
    "random_forest",
    "gradient_boosting",
    "svm",
)

_THRESHOLD_CRITERIA: tuple[str, ...] = ("youden_j", "f1", "balanced_accuracy", "fixed")
_PROBABILITY_METHODS: tuple[str, ...] = ("none", "platt", "temperature")


def _build_estimator(method: str, seed: int | None, n_jobs: int, **kwargs: Any):
    """Construct the scikit-learn estimator named by ``method``."""
    if method == "random_forest":
        ensemble = require("sklearn.ensemble", purpose="to fit a random forest")
        return ensemble.RandomForestClassifier(
            n_estimators=kwargs.pop("n_estimators", 500),
            random_state=seed,
            n_jobs=n_jobs,
            **kwargs,
        )
    if method == "gradient_boosting":
        ensemble = require("sklearn.ensemble", purpose="to fit a gradient-boosting model")
        return ensemble.GradientBoostingClassifier(random_state=seed, **kwargs)
    if method == "logistic":
        linear = require("sklearn.linear_model", purpose="to fit a logistic regression")
        return linear.LogisticRegression(
            max_iter=kwargs.pop("max_iter", 2000),
            random_state=seed,
            **kwargs,
        )
    if method == "svm":
        svm = require("sklearn.svm", purpose="to fit a support vector machine")
        # No probability=True: it is deprecated from scikit-learn 1.9, and the
        # ROC AUC scorer falls back to decision_function without it. A metric
        # that genuinely needs calibrated probabilities (neg_log_loss, brier)
        # is not supported for this estimator; use logistic regression instead.
        return svm.SVC(random_state=seed, **kwargs)
    raise ValidationError(f"Unknown method {method!r}. Available: {list(CLASSIFIERS)}")


def classify(
    tdata: ThetaData,
    *,
    group_key: str,
    method: str = "random_forest",
    layer: str | None = None,
    n_splits: int = 5,
    n_repeats: int = 1,
    seed: int | None = None,
    scoring: str = "roc_auc",
    n_jobs: int = 1,
    key_added: str = K.CLASSIFICATION,
    inplace: bool = True,
    **estimator_kwargs: Any,
) -> dict[str, Any]:
    """Cross-validate a classifier predicting ``obs[group_key]`` from the matrix.

    Parameters
    ----------
    tdata
        Source tdata. Use a transformed matrix — relative abundance or CLR —
        not raw counts, so that sequencing depth is not itself the predictor.
    group_key
        Column in ``tdata.obs`` holding the class label.
    method
        One of :data:`CLASSIFIERS`.
    layer
        Matrix to train on. Defaults to ``X``.
    n_splits
        Folds in the stratified cross-validation. Capped at the size of the
        smallest class, since a fold cannot contain fewer than one sample of
        each class.
    n_repeats
        Repeats of the whole cross-validation with different splits. More
        repeats give a more stable estimate; the spread across repeats is the
        honest measure of how uncertain the score is.
    seed
        Random seed for the split and model. ``None`` uses
        :attr:`thetaverse.settings.random_state`.
    scoring
        Metric name understood by scikit-learn, e.g. ``"roc_auc"``,
        ``"accuracy"``, ``"f1"``, ``"balanced_accuracy"``. ``"roc_auc"`` on a
        multi-class problem is switched to ``"roc_auc_ovr"``.
    n_jobs
        Parallel jobs for the cross-validation.
    key_added
        Key in ``tdata.uns`` for the result.
    inplace
        Store the result on the ThetaData.
    **estimator_kwargs
        Passed to the estimator's constructor.

    Returns
    -------
    dict
        With keys ``method``, ``scoring``, ``scores`` (per-fold array),
        ``mean_score``, ``std_score``, ``n_splits``, ``classes``,
        ``class_counts``, ``baseline`` (the majority-class rate, or 0.5 for
        ``roc_auc``) and ``feature_importance`` — a DataFrame ranking features,
        present when the estimator exposes importances or coefficients.

    Raises
    ------
    MissingDependencyError
        If scikit-learn is not installed. Install with
        ``pip install 'thetaverse[ml]'``.
    ValidationError
        If the label column is missing, has one class, or has a class too
        small to cross-validate.

    Notes
    -----
    Compare ``mean_score`` against ``baseline``, not against zero. On an
    unbalanced cohort a classifier that always predicts the majority class
    scores well on accuracy while learning nothing, which is why
    ``balanced_accuracy`` or ``roc_auc`` is the safer metric.

    The reported importances are computed on the full data, not per fold, so
    they describe the model fitted to everything rather than the
    cross-validated estimate. Treat them as a ranking to investigate, not as
    evidence in themselves.

    Examples
    --------
    >>> import thetaverse as tv                                       # doctest: +SKIP
    >>> result = tv.ml.classify(tdata, group_key="treatment")          # doctest: +SKIP
    >>> result["mean_score"], result["baseline"]                      # doctest: +SKIP
    """
    model_selection = require("sklearn.model_selection", purpose="to cross-validate a classifier")

    if group_key not in tdata.obs.columns:
        raise ValidationError(
            f"No column {group_key!r} in obs. Available: {list(tdata.obs.columns)}"
        )

    matrix = tdata.get_matrix(layer)
    labels = tdata.obs[group_key]

    usable = labels.notna()
    if not usable.all():
        _logger.info(
            "classify: dropping %d sample(s) with no %r label", int((~usable).sum()), group_key
        )
    X = matrix.loc[usable].to_numpy(dtype=float)
    y = labels[usable].astype(str).to_numpy()

    classes, counts = np.unique(y, return_counts=True)
    if classes.size < 2:
        raise ValidationError(
            f"obs[{group_key!r}] has only one class ({classes.tolist()}); "
            "there is nothing to classify"
        )
    smallest = int(counts.min())
    if smallest < 2:
        undersized = classes[counts < 2].tolist()
        raise ValidationError(
            f"Class(es) {undersized} have a single sample, so a stratified split is "
            "impossible. Merge or drop them."
        )

    effective_splits = min(n_splits, smallest)
    if effective_splits < n_splits:
        _logger.info(
            "classify: reducing n_splits from %d to %d, the size of the smallest class",
            n_splits,
            effective_splits,
        )

    effective_scoring = scoring
    if scoring == "roc_auc" and classes.size > 2:
        effective_scoring = "roc_auc_ovr"
        _logger.info("classify: %d classes, using 'roc_auc_ovr'", classes.size)

    seed = resolve_seed(seed)
    estimator = _build_estimator(method, seed, n_jobs, **estimator_kwargs)

    if n_repeats > 1:
        splitter = model_selection.RepeatedStratifiedKFold(
            n_splits=effective_splits, n_repeats=n_repeats, random_state=seed
        )
    else:
        splitter = model_selection.StratifiedKFold(
            n_splits=effective_splits, shuffle=True, random_state=seed
        )

    scores = model_selection.cross_val_score(
        estimator, X, y, cv=splitter, scoring=effective_scoring, n_jobs=n_jobs
    )

    baseline = (
        0.5 if effective_scoring.startswith("roc_auc") else float(counts.max() / counts.sum())
    )

    estimator.fit(X, y)
    importance = _extract_importance(estimator, matrix.columns)

    result: dict[str, Any] = {
        "method": method,
        "scoring": effective_scoring,
        "scores": scores,
        "mean_score": float(np.mean(scores)),
        "std_score": float(np.std(scores)),
        "n_splits": effective_splits,
        "n_repeats": n_repeats,
        "classes": [str(c) for c in classes],
        "class_counts": {str(c): int(n) for c, n in zip(classes, counts)},
        "baseline": baseline,
        "n_samples": int(X.shape[0]),
        "n_features": int(X.shape[1]),
    }
    if importance is not None:
        result["feature_importance"] = importance

    _logger.info(
        "classify: %s %s = %.3f +/- %.3f (baseline %.3f) over %d fold(s)",
        method,
        effective_scoring,
        result["mean_score"],
        result["std_score"],
        baseline,
        effective_splits,
    )

    if inplace:
        tdata.uns[key_added] = result
        tdata.record(
            "tl.classify",
            group_key=group_key,
            method=method,
            scoring=effective_scoring,
            n_splits=effective_splits,
            n_repeats=n_repeats,
            seed=seed,
            layer=layer,
            notes=(
                f"{effective_scoring}={result['mean_score']:.3f} "
                f"+/-{result['std_score']:.3f} vs baseline {baseline:.3f}"
            ),
        )
    return result


def fit_classifier(
    tdata: ThetaData,
    *,
    group_key: str,
    # The annotation stays source-compatible with the v1 public signature;
    # runtime validation additionally accepts the explicitly versioned
    # portable estimator methods.
    method: Literal["logistic"] = "logistic",
    layer: str | None = None,
    normalization: Literal["none", "relative_abundance"] = "relative_abundance",
    scale: bool = False,
    select_k: int | None = None,
    seed: int | None = None,
    n_jobs: int = 1,
    estimator_kwargs: Mapping[str, Any] | None = None,
    key_added: str = K.CLASSIFIER_MODEL,
    inplace: bool = True,
) -> dict[str, Any]:
    """Fit a portable binary or multi-class classifier artifact for later prediction.

    Logistic regression, linear/nonlinear SVM, RandomForest and GradientBoosting are represented as JSON-safe mappings;
    no pickle or executable estimator code crosses the persistence boundary.
    RandomForest stores each fitted tree's validated split arrays and leaf class
    distributions; GradientBoosting stores link-space scalar trees; linear SVM
    stores pairwise OVR coefficient arrays and kernel SVMs store support
    vectors plus dual coefficients. All can be predicted in a
    Python process with no sklearn import. Use :func:`predict_classifier` to
    apply an artifact to a compatible ``ThetaData``.

    This function fits every non-missing labelled row supplied in ``tdata``;
    use :func:`predefined_split_classify` first when a benchmark has a
    declared external test partition. The resulting artifact is an
    associational prediction model, not a causal or clinical decision rule.

    Parameters
    ----------
    tdata
        Source assay with samples as rows and features as columns.
    group_key
        Column in ``tdata.obs`` holding the class label. Rows with a missing
        label are excluded from fitting.
    method
        One of :data:`PORTABLE_CLASSIFIERS`. The annotation is pinned to the
        v1 signature for source compatibility; all four portable methods are
        accepted at runtime. For ``"svm"`` the kernel is chosen through
        ``estimator_kwargs['kernel']`` (``"linear"``, ``"rbf"``, ``"poly"``
        or ``"sigmoid"``).
    layer
        Matrix to train on. Defaults to ``X``.
    normalization
        ``"relative_abundance"`` (default) divides each sample by its own
        positive sum; ``"none"`` preserves the supplied matrix. The choice is
        recorded in the artifact and replayed by :func:`predict_classifier`.
    scale
        Fit a ``StandardScaler`` on the training matrix and store its state
        in the artifact for deterministic replay.
    select_k
        Fit ANOVA F-value feature selection on the training matrix and retain
        this many features. ``None`` retains all features.
    seed
        Random seed for the estimator. ``None`` uses
        :attr:`thetaverse.settings.random_state`.
    n_jobs
        Parallel jobs for estimators that support them. Cannot be zero.
    estimator_kwargs
        Optional mapping of estimator constructor arguments. Callable SVM
        kernels, non-OVR decision functions, tie breaking and
        ``probability=True`` are rejected because they cannot be represented
        in a portable artifact.
    key_added
        Key in ``tdata.uns`` for the artifact when ``inplace``.
    inplace
        Store the artifact and provenance on ``tdata`` when true.

    Returns
    -------
    dict
        The JSON-safe classifier artifact, including ``schema``,
        ``artifact_type``, feature and class metadata, the fitted numerical
        state and a SHA-256 ``model_id`` integrity hash.

    Raises
    ------
    MissingDependencyError
        If scikit-learn is not installed. Install with
        ``pip install 'thetaverse[ml]'``.
    ValidationError
        If the method, labels, matrix values, preprocessing options or fitted
        numerical state violate the portable-artifact contract.
    """
    if method not in PORTABLE_CLASSIFIERS:
        raise ValidationError(
            f"Portable classifier method {method!r} is unavailable; "
            f"available methods: {list(PORTABLE_CLASSIFIERS)}"
        )
    if n_jobs == 0:
        raise ValidationError("n_jobs cannot be zero")
    if not isinstance(scale, (bool, np.bool_)):
        raise ValidationError("scale must be a boolean")
    if estimator_kwargs is None:
        estimator_options: dict[str, Any] = {}
    elif not isinstance(estimator_kwargs, Mapping):
        raise ValidationError("estimator_kwargs must be a mapping or None")
    else:
        estimator_options = dict(estimator_kwargs)
    if method == "svm":
        # Keep the interchange boundary explicit: built-in numeric kernels have
        # compact representations that can be replayed without loading sklearn
        # or executable model code. Callable kernels remain unsupported because
        # their semantics cannot be represented in JSON.
        kernel = estimator_options.get("kernel", "linear")
        if not isinstance(kernel, str) or kernel not in {"linear", "rbf", "poly", "sigmoid"}:
            raise ValidationError(
                "Portable SVM artifacts require estimator_kwargs['kernel'] to be "
                "'linear', 'rbf', 'poly' or 'sigmoid'"
            )
        shape = estimator_options.get("decision_function_shape", "ovr")
        if shape != "ovr":
            raise ValidationError("Portable SVM artifacts require decision_function_shape='ovr'")
        if bool(estimator_options.get("break_ties", False)):
            raise ValidationError("Portable SVM artifacts require break_ties=False")
        if bool(estimator_options.get("probability", False)):
            raise ValidationError(
                "Portable SVM artifacts require probability=False; use the replayed sigmoid"
            )
        estimator_options.pop("probability", None)
        estimator_options["kernel"] = kernel
        estimator_options["decision_function_shape"] = "ovr"
    if group_key not in tdata.obs.columns:
        raise ValidationError(
            f"No column {group_key!r} in obs. Available: {list(tdata.obs.columns)}"
        )
    labels = tdata.obs[group_key]
    usable = labels.notna().to_numpy(dtype=bool)
    if not usable.any():
        raise ValidationError(f"obs[{group_key!r}] has no non-missing labels")
    frame = tdata.get_matrix(layer)
    matrix = frame.to_numpy(dtype=float)
    if not np.all(np.isfinite(matrix)):
        raise ValidationError("Classification matrix contains NaN or infinite values")
    if normalization == "relative_abundance":
        if np.any(matrix < 0):
            qualifier = (
                f"Portable classifier method {method!r} received invalid input: "
                if method == "random_forest"
                else ""
            )
            raise ValidationError(
                qualifier + "Relative-abundance normalisation requires non-negative values"
            )
        totals = matrix.sum(axis=1)
        if np.any(totals <= 0):
            raise ValidationError("Relative-abundance normalisation requires positive sample sums")
        matrix = matrix / totals[:, None]
    elif normalization != "none":
        raise ValidationError(
            f"Unknown normalization {normalization!r}; use 'none' or 'relative_abundance'"
        )
    y = labels[usable].astype(str).to_numpy()
    X = matrix[usable]
    classes, counts = np.unique(y, return_counts=True)
    if classes.size < 2:
        raise ValidationError(
            f"fit_classifier requires at least two classes; observed {classes.tolist()}"
        )
    if np.any(counts < 2):
        undersized = classes[counts < 2].tolist()
        raise ValidationError(
            f"Class(es) {undersized} need at least two samples for a portable classifier"
        )
    _validate_select_k(select_k, X.shape[1])

    seed = resolve_seed(seed)
    model = _build_cross_cohort_pipeline(
        method=method,
        seed=seed,
        n_jobs=n_jobs,
        scale=bool(scale),
        select_k=select_k,
        estimator_kwargs=estimator_options,
    )
    try:
        model.fit(X, y)
    except (TypeError, ValueError) as exc:
        raise ValidationError(f"Portable classifier fitting failed: {exc}") from exc
    estimator = model.named_steps["estimator"]
    selected_mask = np.ones(X.shape[1], dtype=bool)
    if "feature_selection" in model.named_steps:
        selected_mask = np.asarray(model.named_steps["feature_selection"].get_support(), dtype=bool)
    selected_features = [str(value) for value in frame.columns[selected_mask]]
    scaler_mean: list[float] | None = None
    scaler_scale: list[float] | None = None
    if "scale" in model.named_steps:
        scaler = model.named_steps["scale"]
        scaler_mean = np.asarray(scaler.mean_, dtype=float).tolist()
        scaler_scale = np.asarray(scaler.scale_, dtype=float).tolist()
    feature_names = [str(value) for value in frame.columns]
    if not feature_names or len(set(feature_names)) != len(feature_names):
        raise ValidationError("Classifier feature names must be unique and non-empty")
    feature_reference = {
        feature: {
            "mean": float(np.mean(X[:, index])),
            "std": float(np.std(X[:, index], ddof=0)),
            "zero_fraction": float(np.mean(X[:, index] == 0.0)),
        }
        for index, feature in enumerate(feature_names)
    }
    artifact: dict[str, Any] = {
        "schema": (
            "thetaverse.classifier-model/v1"
            if method == "logistic"
            else (
                "thetaverse.classifier-model/v2"
                if method == "random_forest"
                else (
                    "thetaverse.classifier-model/v3"
                    if method == "gradient_boosting"
                    else (
                        "thetaverse.classifier-model/v4"
                        if estimator_options.get("kernel", "linear") == "linear"
                        else (
                            "thetaverse.classifier-model/v5"
                            if estimator_options.get("kernel") == "rbf"
                            else "thetaverse.classifier-model/v6"
                        )
                    )
                )
            )
        ),
        "artifact_type": (
            (
                "binary_logistic_classifier"
                if classes.size == 2
                else "multiclass_logistic_classifier"
            )
            if method == "logistic"
            else (
                (
                    "binary_random_forest_classifier"
                    if classes.size == 2
                    else "multiclass_random_forest_classifier"
                )
                if method == "random_forest"
                else (
                    (
                        "binary_gradient_boosting_classifier"
                        if classes.size == 2
                        else "multiclass_gradient_boosting_classifier"
                    )
                    if method == "gradient_boosting"
                    else (
                        "binary_svm_classifier"
                        if classes.size == 2
                        else "multiclass_svm_classifier"
                    )
                )
            )
        ),
        "method": method,
        "group_key": group_key,
        "layer": layer,
        "normalization": normalization,
        "scale": bool(scale),
        "select_k": select_k,
        "feature_names": feature_names,
        "selected_features": selected_features,
        "feature_reference": feature_reference,
        "scaler_mean": scaler_mean,
        "scaler_scale": scaler_scale,
        "classes": [str(value) for value in estimator.classes_],
        "positive_class": str(estimator.classes_[1]) if classes.size == 2 else None,
        "training_sample_ids": frame.index[usable].astype(str).tolist(),
        "class_counts": {str(value): int(count) for value, count in zip(classes, counts)},
        "n_samples": int(X.shape[0]),
        "n_features": int(X.shape[1]),
    }
    if method == "logistic":
        artifact["coef"] = np.asarray(estimator.coef_, dtype=float).tolist()
        artifact["intercept"] = np.asarray(estimator.intercept_, dtype=float).tolist()
    elif method == "random_forest":
        trees: list[dict[str, Any]] = []
        for fitted_tree in estimator.estimators_:
            tree = fitted_tree.tree_
            values = np.asarray(tree.value, dtype=float)
            if values.ndim == 3 and values.shape[1] == 1:
                values = values[:, 0, :]
            if values.ndim != 2 or values.shape[1] != classes.size:
                raise ValidationError("RandomForest tree class-value dimensions are malformed")
            if not np.all(np.isfinite(values)) or np.any(values < 0.0):
                raise ValidationError("RandomForest tree values must be finite and non-negative")
            trees.append(
                {
                    "children_left": np.asarray(tree.children_left, dtype=np.int64).tolist(),
                    "children_right": np.asarray(tree.children_right, dtype=np.int64).tolist(),
                    "feature": np.asarray(tree.feature, dtype=np.int64).tolist(),
                    "threshold": np.asarray(tree.threshold, dtype=float).tolist(),
                    "value": values.tolist(),
                }
            )
        if not trees:
            raise ValidationError("RandomForest fitting produced no decision trees")
        artifact["trees"] = trees
        artifact["n_trees"] = len(trees)
        artifact["feature_importances"] = np.asarray(
            estimator.feature_importances_, dtype=float
        ).tolist()
    elif method == "gradient_boosting":
        # GradientBoostingClassifier exposes one regression tree per class and
        # stage.  Persist the initial link-space prediction and each scalar
        # tree so the ensemble can be replayed without sklearn internals.
        estimator_input = X
        if len(model.steps) > 1:
            estimator_input = np.asarray(model[:-1].transform(X), dtype=float)
        initial = np.asarray(
            model.named_steps["estimator"]._raw_predict_init(estimator_input), dtype=float
        )
        if initial.ndim != 2 or initial.shape[1] != (1 if classes.size == 2 else classes.size):
            raise ValidationError("GradientBoosting initial prediction dimensions are malformed")
        # The portable schema stores one initial link-space vector.  The
        # default DummyClassifier initialiser is class-prior based and hence
        # row-constant; reject custom feature-dependent initialisers rather
        # than silently changing their predictions at deployment time.
        if initial.shape[0] == 0 or not np.allclose(initial, initial[0], rtol=0.0, atol=1e-12):
            raise ValidationError(
                "Portable GradientBoosting requires a row-constant initial prediction"
            )
        artifact["init_raw"] = initial[0].tolist()
        artifact["learning_rate"] = float(estimator.learning_rate)
        stages: list[list[dict[str, Any]]] = []
        for stage in np.asarray(estimator.estimators_, dtype=object):
            stage_trees: list[dict[str, Any]] = []
            for fitted_tree in stage:
                tree = fitted_tree.tree_
                values = np.asarray(tree.value, dtype=float)
                if values.ndim == 3 and values.shape[1:] == (1, 1):
                    values = values[:, 0, 0]
                elif values.ndim == 2 and values.shape[1] == 1:
                    values = values[:, 0]
                if values.ndim != 1 or values.size != tree.node_count:
                    raise ValidationError("GradientBoosting tree values are malformed")
                if not np.all(np.isfinite(values)):
                    raise ValidationError("GradientBoosting tree values must be finite")
                stage_trees.append(
                    {
                        "children_left": np.asarray(tree.children_left, dtype=np.int64).tolist(),
                        "children_right": np.asarray(tree.children_right, dtype=np.int64).tolist(),
                        "feature": np.asarray(tree.feature, dtype=np.int64).tolist(),
                        "threshold": np.asarray(tree.threshold, dtype=float).tolist(),
                        "value": values.tolist(),
                    }
                )
            stages.append(stage_trees)
        if not stages:
            raise ValidationError("GradientBoosting fitting produced no stages")
        artifact["stages"] = stages
        artifact["n_stages"] = len(stages)
        artifact["feature_importances"] = np.asarray(
            estimator.feature_importances_, dtype=float
        ).tolist()
    else:
        kernel = str(estimator_options.get("kernel", "linear"))
        artifact["kernel"] = kernel
        artifact["decision_function_shape"] = "ovr"
        if kernel == "linear":
            coefficients = np.asarray(estimator.coef_, dtype=float)
            intercept = np.asarray(estimator.intercept_, dtype=float)
            if (
                coefficients.ndim != 2
                or intercept.ndim != 1
                or coefficients.shape[0] != intercept.size
            ):
                raise ValidationError("Linear SVM coefficient dimensions are malformed")
            if not np.all(np.isfinite(coefficients)) or not np.all(np.isfinite(intercept)):
                raise ValidationError("Linear SVM coefficients must be finite")
            artifact["coef"] = coefficients.tolist()
            artifact["intercept"] = intercept.tolist()
            artifact["feature_importances"] = np.abs(coefficients).mean(axis=0).tolist()
        elif kernel in {"rbf", "poly", "sigmoid"}:
            support_vectors = np.asarray(estimator.support_vectors_, dtype=float)
            dual_coef = np.asarray(estimator.dual_coef_, dtype=float)
            intercept = np.asarray(estimator.intercept_, dtype=float)
            n_support = np.asarray(estimator.n_support_, dtype=np.int64)
            if (
                support_vectors.ndim != 2
                or dual_coef.ndim != 2
                or intercept.ndim != 1
                or n_support.ndim != 1
                or n_support.size != classes.size
                or support_vectors.shape[0] != int(n_support.sum())
                or dual_coef.shape != (classes.size - 1, support_vectors.shape[0])
                or intercept.size != classes.size * (classes.size - 1) // 2
            ):
                raise ValidationError("Kernel SVM support-vector dimensions are malformed")
            gamma = float(estimator._gamma)
            if (
                not np.all(np.isfinite(support_vectors))
                or not np.all(np.isfinite(dual_coef))
                or not np.all(np.isfinite(intercept))
                or np.any(n_support <= 0)
                or not np.isfinite(gamma)
                or gamma <= 0.0
            ):
                raise ValidationError(
                    "Kernel SVM support-vector state must be finite and non-empty"
                )
            artifact["support_vectors"] = support_vectors.tolist()
            artifact["dual_coef"] = dual_coef.tolist()
            artifact["n_support"] = n_support.tolist()
            artifact["intercept"] = intercept.tolist()
            artifact["gamma"] = gamma
            if kernel in {"poly", "sigmoid"}:
                degree = estimator.degree
                coef0 = float(estimator.coef0)
                if (
                    not isinstance(degree, (int, np.integer))
                    or isinstance(degree, (bool, np.bool_))
                    or int(degree) <= 0
                    or not np.isfinite(coef0)
                ):
                    raise ValidationError("Polynomial/sigmoid SVM kernel parameters are malformed")
                artifact["degree"] = int(degree)
                artifact["coef0"] = coef0
        else:  # pragma: no cover - guarded by estimator validation above
            raise ValidationError(f"Unsupported portable SVM kernel {kernel!r}")
    canonical = json.dumps(
        artifact,
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=False,
        allow_nan=False,
    )
    artifact["model_id"] = hashlib.sha256(canonical.encode("utf-8")).hexdigest()
    if inplace:
        tdata.uns[key_added] = artifact
        tdata.record(
            "tl.fit_classifier",
            group_key=group_key,
            method=method,
            normalization=normalization,
            scale=bool(scale),
            select_k=select_k,
            seed=seed,
            layer=layer,
            key_added=key_added,
            notes=(
                f"portable {method} model {artifact['model_id'][:12]} "
                f"trained on n={int(X.shape[0])}"
            ),
        )
    return artifact


def predict_classifier(
    tdata: ThetaData,
    *,
    model: Mapping[str, Any] | None = None,
    model_key: str = K.CLASSIFIER_MODEL,
    layer: str | None = None,
    group_key: str | None = None,
    key_added: str = K.CLASSIFIER_PREDICTIONS,
    inplace: bool = True,
) -> pd.DataFrame:
    """Apply a JSON-safe model artifact to compatible sample profiles.

    ``model`` may be supplied directly or read from ``tdata.uns[model_key]``.
    Feature names are matched exactly (with reordering allowed), and the
    artifact's recorded composition normalisation, feature selection and
    scaling are replayed deterministically. No estimator code is loaded during
    prediction, which keeps the deployment boundary safe for ordinary JSON
    persistence.

    Parameters
    ----------
    tdata
        Samples to score. The matrix must carry exactly the feature names
        recorded in the artifact; columns are reordered to match.
    model, model_key
        Portable classifier artifact, either supplied directly as ``model``
        or read from ``tdata.uns[model_key]``. Schema, numerical arrays and
        the SHA-256 ``model_id`` integrity hash are verified before use, and
        artifacts carrying removed calibration or threshold policies are
        rejected.
    layer
        Matrix to score. Defaults to the layer recorded by the model.
    group_key
        Optional ``obs`` column with observed labels, inserted into the
        result for evaluation. Must be complete when supplied.
    key_added
        Key in ``tdata.uns`` for the prediction table when ``inplace``.
    inplace
        Store the table and provenance on ``tdata`` when true.

    Returns
    -------
    pandas.DataFrame
        One row per sample with ``sample_id``, ``predicted``, per-class
        probability or positive-score columns and the ``model_id``.

    Raises
    ------
    ValidationError
        If the artifact is malformed, fails its integrity check, or the
        prediction matrix does not match the recorded feature contract.
    """
    if model is None:
        if model_key not in tdata.uns:
            raise ValidationError(
                f"No classifier model {model_key!r} in uns; run ml.fit_classifier first"
            )
        candidate = tdata.uns[model_key]
    else:
        candidate = model
    if not isinstance(candidate, Mapping):
        raise ValidationError("classifier model must be a mapping artifact")
    artifact = candidate
    schema = artifact.get("schema")
    method = artifact.get("method")
    if schema not in {
        "thetaverse.classifier-model/v1",
        "thetaverse.classifier-model/v2",
        "thetaverse.classifier-model/v3",
        "thetaverse.classifier-model/v4",
        "thetaverse.classifier-model/v5",
        "thetaverse.classifier-model/v6",
    }:
        raise ValidationError(
            "Unsupported classifier model schema; expected v1, v2, v3, v4, v5 or v6"
        )
    if schema == "thetaverse.classifier-model/v1" and method != "logistic":
        raise ValidationError("Schema v1 classifier artifacts must use logistic regression")
    if schema == "thetaverse.classifier-model/v2" and method != "random_forest":
        raise ValidationError("Schema v2 classifier artifacts must use RandomForest")
    if schema == "thetaverse.classifier-model/v3" and method != "gradient_boosting":
        raise ValidationError("Schema v3 classifier artifacts must use GradientBoosting")
    if schema == "thetaverse.classifier-model/v4" and method != "svm":
        raise ValidationError("Schema v4 classifier artifacts must use linear SVM")
    if schema == "thetaverse.classifier-model/v5" and method != "svm":
        raise ValidationError("Schema v5 classifier artifacts must use RBF SVM")
    if schema == "thetaverse.classifier-model/v6" and method != "svm":
        raise ValidationError("Schema v6 classifier artifacts must use polynomial or sigmoid SVM")
    if schema == "thetaverse.classifier-model/v4" and artifact.get("kernel") != "linear":
        raise ValidationError("Schema v4 classifier artifacts must use a linear kernel")
    if schema == "thetaverse.classifier-model/v5" and artifact.get("kernel") != "rbf":
        raise ValidationError("Schema v5 classifier artifacts must use an RBF kernel")
    if schema == "thetaverse.classifier-model/v6" and artifact.get("kernel") not in {
        "poly",
        "sigmoid",
    }:
        raise ValidationError(
            "Schema v6 classifier artifacts must use a polynomial or sigmoid kernel"
        )
    expected_types = (
        {"binary_logistic_classifier", "multiclass_logistic_classifier"}
        if method == "logistic"
        else (
            {"binary_random_forest_classifier", "multiclass_random_forest_classifier"}
            if method == "random_forest"
            else (
                {"binary_gradient_boosting_classifier", "multiclass_gradient_boosting_classifier"}
                if method == "gradient_boosting"
                else {"binary_svm_classifier", "multiclass_svm_classifier"}
            )
        )
    )
    if artifact.get("artifact_type") not in expected_types:
        raise ValidationError("Classifier artifact_type does not match schema and method")
    model_id = artifact.get("model_id")
    if not isinstance(model_id, str) or len(model_id) != 64:
        raise ValidationError("Classifier model is missing a valid SHA-256 model_id")
    unsigned = dict(artifact)
    unsigned.pop("model_id", None)
    try:
        expected_id = hashlib.sha256(
            json.dumps(
                unsigned,
                sort_keys=True,
                separators=(",", ":"),
                ensure_ascii=False,
                allow_nan=False,
            ).encode("utf-8")
        ).hexdigest()
    except (TypeError, ValueError) as exc:
        raise ValidationError("Classifier model contains non-JSON-safe state") from exc
    if model_id != expected_id:
        raise ValidationError("Classifier model integrity check failed")
    for policy_key in ("probability_calibration", "threshold_policy", "prevalence_shift"):
        if artifact.get(policy_key) is not None:
            raise ValidationError(
                f"Classifier artifact carries a {policy_key!r} policy: the calibration, "
                "prior-shift and decision-threshold creators were removed in ThetaVerse "
                "0.2.0, and predict_classifier no longer replays policies. Re-fit the "
                "model, or apply any calibration downstream of the raw scores."
            )
    classes_raw = artifact.get("classes")
    feature_raw = artifact.get("feature_names")
    selected_raw = artifact.get("selected_features")
    if (
        not isinstance(classes_raw, Sequence)
        or isinstance(classes_raw, (str, bytes))
        or len(classes_raw) < 2
        or not isinstance(feature_raw, Sequence)
        or isinstance(feature_raw, (str, bytes))
        or not isinstance(selected_raw, Sequence)
        or isinstance(selected_raw, (str, bytes))
    ):
        raise ValidationError("Malformed classifier model classes or feature names")
    classes = [str(value) for value in classes_raw]
    feature_names = [str(value) for value in feature_raw]
    selected_features = [str(value) for value in selected_raw]
    expected_artifact_type = (
        f"binary_{method}_classifier" if len(classes) == 2 else f"multiclass_{method}_classifier"
    )
    if artifact.get("artifact_type") != expected_artifact_type:
        raise ValidationError("Classifier artifact_type does not match method or class count")
    if len(set(classes)) != len(classes) or any(not value for value in classes):
        raise ValidationError("Classifier model classes must be unique and non-empty")
    if len(set(feature_names)) != len(feature_names) or not feature_names:
        raise ValidationError("Classifier model feature_names must be unique and non-empty")
    if not set(selected_features).issubset(feature_names) or not selected_features:
        raise ValidationError("Classifier model selected_features must be a non-empty subset")
    if len(set(selected_features)) != len(selected_features):
        raise ValidationError("Classifier model selected_features must be unique")
    decision_threshold = 0.5
    threshold_criterion = "default_0_5"
    probability_slope = 1.0
    probability_intercept = 0.0
    probability_criterion = "none"
    probability_temperature = 1.0

    frame = tdata.get_matrix(layer if layer is not None else artifact.get("layer"))
    current_names = [str(value) for value in frame.columns]
    if set(current_names) != set(feature_names) or len(current_names) != len(feature_names):
        missing = sorted(set(feature_names) - set(current_names))
        extra = sorted(set(current_names) - set(feature_names))
        raise ValidationError(
            "Prediction features do not match the classifier model "
            f"(missing={missing[:5]}, extra={extra[:5]})"
        )
    if len(set(current_names)) != len(current_names):
        raise ValidationError("Prediction feature names must be unique")
    column_by_name = {str(column): column for column in frame.columns}
    matrix = frame.loc[:, [column_by_name[name] for name in feature_names]].to_numpy(dtype=float)
    if not np.all(np.isfinite(matrix)):
        raise ValidationError("Prediction matrix contains NaN or infinite values")
    normalization = artifact.get("normalization", "none")
    if normalization == "relative_abundance":
        if np.any(matrix < 0):
            raise ValidationError("Relative-abundance normalisation requires non-negative values")
        totals = matrix.sum(axis=1)
        if np.any(totals <= 0):
            raise ValidationError("Relative-abundance normalisation requires positive sample sums")
        matrix = matrix / totals[:, None]
    elif normalization != "none":
        raise ValidationError(f"Unknown classifier normalization {normalization!r}")
    selected_indices = np.asarray(
        [feature_names.index(name) for name in selected_features], dtype=int
    )
    transformed = matrix[:, selected_indices]
    scaler_mean = artifact.get("scaler_mean")
    scaler_scale = artifact.get("scaler_scale")
    if bool(artifact.get("scale", False)):
        if (
            not isinstance(scaler_mean, Sequence)
            or isinstance(scaler_mean, (str, bytes))
            or not isinstance(scaler_scale, Sequence)
            or isinstance(scaler_scale, (str, bytes))
            or len(scaler_mean) != len(selected_features)
            or len(scaler_scale) != len(selected_features)
        ):
            raise ValidationError("Classifier scaler state does not match selected features")
        means = np.asarray(scaler_mean, dtype=float)
        scales = np.asarray(scaler_scale, dtype=float)
        if not np.all(np.isfinite(means)) or not np.all(np.isfinite(scales)) or np.any(scales <= 0):
            raise ValidationError("Classifier scaler state must be finite and positive")
        transformed = (transformed - means[None, :]) / scales[None, :]
    svm_kernel = artifact.get("kernel", "linear") if method == "svm" else None
    if method == "logistic" or (method == "svm" and svm_kernel == "linear"):
        try:
            coefficients = np.asarray(artifact["coef"], dtype=float)
            intercept = np.asarray(artifact["intercept"], dtype=float)
        except (KeyError, TypeError, ValueError) as exc:
            raise ValidationError("Classifier coefficient state is malformed") from exc
    if len(classes) == 2 and method == "logistic":
        if classes[1] != str(artifact.get("positive_class")):
            raise ValidationError("Classifier positive_class does not match classes")
        if coefficients.shape != (1, len(selected_features)) or intercept.shape != (1,):
            raise ValidationError(
                "Classifier coefficient dimensions do not match selected features"
            )
        logits = transformed @ coefficients[0] + intercept[0]
        raw_positive_scores = 1.0 / (1.0 + np.exp(-np.clip(logits, -709.0, 709.0)))
        positive_scores = raw_positive_scores
        if probability_criterion == "platt":
            raw_logit = np.log(
                np.clip(raw_positive_scores, 1e-7, 1.0 - 1e-7)
                / np.clip(1.0 - raw_positive_scores, 1e-7, 1.0)
            )
            positive_scores = 1.0 / (
                1.0
                + np.exp(
                    -np.clip(
                        probability_slope * raw_logit + probability_intercept,
                        -709.0,
                        709.0,
                    )
                )
            )

        predicted = np.where(positive_scores >= decision_threshold, classes[1], classes[0]).astype(
            str
        )
        result = pd.DataFrame(
            {
                "sample_id": frame.index.astype(str),
                "predicted": predicted,
                "raw_positive_score": raw_positive_scores,
                "positive_score": positive_scores,
                "decision_threshold": decision_threshold,
                "threshold_criterion": threshold_criterion,
                "probability_calibration": probability_criterion,
                "model_id": model_id,
            }
        )

    elif method == "logistic":
        if artifact.get("positive_class") is not None:
            raise ValidationError("Multi-class classifier artifacts cannot declare positive_class")
        if coefficients.shape != (len(classes), len(selected_features)) or intercept.shape != (
            len(classes),
        ):
            raise ValidationError("Classifier coefficient dimensions do not match classes")
        logits = transformed @ coefficients.T + intercept[None, :]
        logits -= logits.max(axis=1, keepdims=True)
        raw_probabilities = np.exp(logits)
        raw_probabilities /= raw_probabilities.sum(axis=1, keepdims=True)
        probabilities = raw_probabilities
        if probability_criterion == "temperature":
            scaled_logits = logits / probability_temperature
            scaled_logits -= scaled_logits.max(axis=1, keepdims=True)
            probabilities = np.exp(scaled_logits)
            probabilities /= probabilities.sum(axis=1, keepdims=True)
        source_probabilities = probabilities.copy()

        predicted_indices = np.argmax(probabilities, axis=1)
        predicted = np.asarray([classes[index] for index in predicted_indices], dtype=str)
        result = pd.DataFrame(
            {
                "sample_id": frame.index.astype(str),
                "predicted": predicted,
                "predicted_score": probabilities[np.arange(len(predicted)), predicted_indices],
                "model_id": model_id,
            }
        )
        if probability_criterion == "temperature":
            result["calibration_method"] = "temperature"
            for index, class_name in enumerate(classes):
                result[f"raw_probability_{class_name}"] = raw_probabilities[:, index]

        for index, class_name in enumerate(classes):
            result[f"probability_{class_name}"] = probabilities[:, index]
    elif method == "random_forest":
        if len(classes) > 2 and artifact.get("positive_class") is not None:
            raise ValidationError(
                "RandomForest multi-class artifacts cannot declare positive_class"
            )
        feature_importances = artifact.get("feature_importances")
        if feature_importances is not None:
            try:
                importance = np.asarray(feature_importances, dtype=float)
            except (TypeError, ValueError) as exc:
                raise ValidationError("RandomForest feature_importances are malformed") from exc
            if importance.shape != (len(selected_features),) or not np.all(np.isfinite(importance)):
                raise ValidationError(
                    "RandomForest feature_importances do not match selected features"
                )
        probabilities = _predict_portable_random_forest(transformed, artifact, len(classes))
        source_probabilities = probabilities.copy()
        if len(classes) == 2:
            if str(artifact.get("positive_class")) != classes[1]:
                raise ValidationError("Binary RandomForest positive_class does not match classes")
            raw_positive_scores = source_probabilities[:, 1]
            positive_scores = raw_positive_scores.copy()
            if probability_criterion == "platt":
                raw_logit = np.log(
                    np.clip(raw_positive_scores, 1e-7, 1.0 - 1e-7)
                    / np.clip(1.0 - raw_positive_scores, 1e-7, 1.0)
                )
                positive_scores = 1.0 / (
                    1.0
                    + np.exp(
                        -np.clip(
                            probability_slope * raw_logit + probability_intercept, -709.0, 709.0
                        )
                    )
                )

            predicted = np.where(
                positive_scores >= decision_threshold, classes[1], classes[0]
            ).astype(str)
            result = pd.DataFrame(
                {
                    "sample_id": frame.index.astype(str),
                    "predicted": predicted,
                    "raw_positive_score": raw_positive_scores,
                    "positive_score": positive_scores,
                    "decision_threshold": decision_threshold,
                    "threshold_criterion": threshold_criterion,
                    "probability_calibration": probability_criterion,
                    "model_id": model_id,
                }
            )

        else:
            raw_probabilities = probabilities.copy()
            if probability_criterion == "temperature":
                scaled_logits = (
                    np.log(np.clip(probabilities, 1e-300, 1.0)) / probability_temperature
                )
                scaled_logits -= scaled_logits.max(axis=1, keepdims=True)
                probabilities = np.exp(scaled_logits)
                probabilities /= probabilities.sum(axis=1, keepdims=True)
            source_probabilities = probabilities.copy()

            predicted_indices = np.argmax(probabilities, axis=1)
            predicted = np.asarray([classes[index] for index in predicted_indices], dtype=str)
            result = pd.DataFrame(
                {
                    "sample_id": frame.index.astype(str),
                    "predicted": predicted,
                    "predicted_score": probabilities[np.arange(len(predicted)), predicted_indices],
                    "model_id": model_id,
                }
            )
            if probability_criterion == "temperature":
                result["calibration_method"] = "temperature"
                for index, class_name in enumerate(classes):
                    result[f"raw_probability_{class_name}"] = raw_probabilities[:, index]

            for index, class_name in enumerate(classes):
                result[f"probability_{class_name}"] = probabilities[:, index]
    elif method == "gradient_boosting":
        if len(classes) > 2 and artifact.get("positive_class") is not None:
            raise ValidationError(
                "GradientBoosting multi-class artifacts cannot declare positive_class"
            )
        feature_importances = artifact.get("feature_importances")
        if feature_importances is not None:
            try:
                importance = np.asarray(feature_importances, dtype=float)
            except (TypeError, ValueError) as exc:
                raise ValidationError("GradientBoosting feature_importances are malformed") from exc
            if (
                importance.shape != (len(selected_features),)
                or not np.all(np.isfinite(importance))
                or np.any(importance < 0.0)
            ):
                raise ValidationError(
                    "GradientBoosting feature_importances do not match selected features"
                )
        raw = _predict_portable_gradient_boosting(
            transformed,
            artifact,
            1 if len(classes) == 2 else len(classes),
        )
        if len(classes) == 2:
            if str(artifact.get("positive_class")) != classes[1]:
                raise ValidationError(
                    "Binary GradientBoosting positive_class does not match classes"
                )
            raw_positive_scores = 1.0 / (1.0 + np.exp(-np.clip(raw[:, 0], -709.0, 709.0)))
            positive_scores = raw_positive_scores.copy()
            if probability_criterion == "platt":
                raw_logit = np.log(
                    np.clip(raw_positive_scores, 1e-7, 1.0 - 1e-7)
                    / np.clip(1.0 - raw_positive_scores, 1e-7, 1.0)
                )
                positive_scores = 1.0 / (
                    1.0
                    + np.exp(
                        -np.clip(
                            probability_slope * raw_logit + probability_intercept,
                            -709.0,
                            709.0,
                        )
                    )
                )

            predicted = np.where(
                positive_scores >= decision_threshold, classes[1], classes[0]
            ).astype(str)
            result = pd.DataFrame(
                {
                    "sample_id": frame.index.astype(str),
                    "predicted": predicted,
                    "raw_positive_score": raw_positive_scores,
                    "positive_score": positive_scores,
                    "decision_threshold": decision_threshold,
                    "threshold_criterion": threshold_criterion,
                    "probability_calibration": probability_criterion,
                    "model_id": model_id,
                }
            )

        else:
            raw_probabilities = raw - raw.max(axis=1, keepdims=True)
            raw_probabilities = np.exp(raw_probabilities)
            raw_probabilities /= raw_probabilities.sum(axis=1, keepdims=True)
            probabilities = raw_probabilities
            if probability_criterion == "temperature":
                scaled = raw / probability_temperature
                scaled -= scaled.max(axis=1, keepdims=True)
                probabilities = np.exp(scaled)
                probabilities /= probabilities.sum(axis=1, keepdims=True)
            source_probabilities = probabilities.copy()

            predicted_indices = np.argmax(probabilities, axis=1)
            predicted = np.asarray([classes[index] for index in predicted_indices], dtype=str)
            result = pd.DataFrame(
                {
                    "sample_id": frame.index.astype(str),
                    "predicted": predicted,
                    "predicted_score": probabilities[np.arange(len(predicted)), predicted_indices],
                    "model_id": model_id,
                }
            )
            if probability_criterion == "temperature":
                result["calibration_method"] = "temperature"
                for index, class_name in enumerate(classes):
                    result[f"raw_probability_{class_name}"] = raw_probabilities[:, index]

            for index, class_name in enumerate(classes):
                result[f"probability_{class_name}"] = probabilities[:, index]
    else:
        if len(classes) > 2 and artifact.get("positive_class") is not None:
            raise ValidationError("SVM multi-class artifacts cannot declare positive_class")
        if (
            not isinstance(svm_kernel, str)
            or svm_kernel not in {"linear", "rbf", "poly", "sigmoid"}
            or artifact.get("decision_function_shape") != "ovr"
        ):
            raise ValidationError(
                "SVM artifact must use a linear, RBF, polynomial or sigmoid OVR representation"
            )
        if len(classes) == 2 and str(artifact.get("positive_class")) != classes[1]:
            raise ValidationError("Binary SVM positive_class does not match classes")
        raw = _predict_portable_svm(transformed, artifact, len(classes))
        if len(classes) == 2:
            raw_positive_scores = 1.0 / (1.0 + np.exp(-np.clip(raw[:, 0], -709.0, 709.0)))
            positive_scores = raw_positive_scores.copy()
            if probability_criterion == "platt":
                raw_logit = np.log(
                    np.clip(raw_positive_scores, 1e-7, 1.0 - 1e-7)
                    / np.clip(1.0 - raw_positive_scores, 1e-7, 1.0)
                )
                positive_scores = 1.0 / (
                    1.0
                    + np.exp(
                        -np.clip(
                            probability_slope * raw_logit + probability_intercept,
                            -709.0,
                            709.0,
                        )
                    )
                )

            predicted = np.where(
                positive_scores >= decision_threshold, classes[1], classes[0]
            ).astype(str)
            result = pd.DataFrame(
                {
                    "sample_id": frame.index.astype(str),
                    "predicted": predicted,
                    "raw_positive_score": raw_positive_scores,
                    "positive_score": positive_scores,
                    "decision_threshold": decision_threshold,
                    "threshold_criterion": threshold_criterion,
                    "probability_calibration": probability_criterion,
                    "model_id": model_id,
                }
            )

        else:
            raw_probabilities = raw - raw.max(axis=1, keepdims=True)
            raw_probabilities = np.exp(raw_probabilities)
            raw_probabilities /= raw_probabilities.sum(axis=1, keepdims=True)
            probabilities = raw_probabilities
            if probability_criterion == "temperature":
                scaled = raw / probability_temperature
                scaled -= scaled.max(axis=1, keepdims=True)
                probabilities = np.exp(scaled)
                probabilities /= probabilities.sum(axis=1, keepdims=True)
            source_probabilities = probabilities.copy()

            predicted_indices = np.argmax(probabilities, axis=1)
            predicted = np.asarray([classes[index] for index in predicted_indices], dtype=str)
            result = pd.DataFrame(
                {
                    "sample_id": frame.index.astype(str),
                    "predicted": predicted,
                    "predicted_score": probabilities[np.arange(len(predicted)), predicted_indices],
                    "model_id": model_id,
                }
            )
            if probability_criterion == "temperature":
                result["calibration_method"] = "temperature"
                for index, class_name in enumerate(classes):
                    result[f"raw_probability_{class_name}"] = raw_probabilities[:, index]

            for index, class_name in enumerate(classes):
                result[f"probability_{class_name}"] = probabilities[:, index]
    if group_key is not None:
        if group_key not in tdata.obs.columns:
            raise ValidationError(
                f"No column {group_key!r} in obs. Available: {list(tdata.obs.columns)}"
            )
        if tdata.obs[group_key].isna().any():
            raise ValidationError(f"obs[{group_key!r}] contains missing labels")
        result.insert(1, "observed", tdata.obs[group_key].astype(str).to_numpy())
    result.index = pd.Index([str(value) for value in result.index])
    if inplace:
        tdata.uns[key_added] = result
        tdata.record(
            "tl.predict_classifier",
            model_key=model_key,
            model_id=model_id,
            layer=layer if layer is not None else artifact.get("layer"),
            group_key=group_key,
            key_added=key_added,
            notes=f"portable {method} predictions for n={len(result)} sample(s)",
        )
    return result


def _extract_importance(estimator: Any, features: pd.Index) -> pd.DataFrame | None:
    """Pull feature importances or coefficients off a fitted estimator."""
    if hasattr(estimator, "feature_importances_"):
        values = np.asarray(estimator.feature_importances_, dtype=float)
        column = "importance"
    elif hasattr(estimator, "coef_"):
        coefficients = np.asarray(estimator.coef_, dtype=float)
        # Multi-class linear models give one row per class; rank on magnitude.
        values = (
            np.abs(coefficients).mean(axis=0) if coefficients.ndim > 1 else np.abs(coefficients)
        )
        column = "abs_coefficient"
    else:
        return None

    if values.shape[0] != len(features):  # pragma: no cover - defensive
        return None

    frame = pd.DataFrame({"feature": [str(f) for f in features], column: values})
    return frame.sort_values(column, ascending=False).reset_index(drop=True)


def _positive_scores(model: Any, matrix: np.ndarray, positive_class: str) -> np.ndarray:
    estimator = model.named_steps["estimator"]
    classes = [str(value) for value in estimator.classes_]
    positive_index = classes.index(positive_class)
    if hasattr(model, "predict_proba"):
        return np.asarray(model.predict_proba(matrix)[:, positive_index], dtype=float)
    if hasattr(model, "decision_function"):
        values = np.asarray(model.decision_function(matrix), dtype=float)
        if values.ndim != 1:  # pragma: no cover - binary validation is earlier
            return values[:, positive_index]
        return values if positive_index == 1 else -values
    raise ValidationError(
        "The selected estimator exposes neither predict_proba nor decision_function"
    )


def _held_out_score(
    metrics: Any,
    scoring: str,
    observed: np.ndarray,
    predicted: np.ndarray,
    positive_scores: np.ndarray,
    positive_class: str,
) -> float:
    if scoring == "roc_auc":
        return float(metrics.roc_auc_score(observed == positive_class, positive_scores))
    if scoring == "balanced_accuracy":
        return float(metrics.balanced_accuracy_score(observed, predicted))
    if scoring == "accuracy":
        return float(metrics.accuracy_score(observed, predicted))
    if scoring == "f1":
        return float(
            metrics.f1_score(
                observed,
                predicted,
                pos_label=positive_class,
                zero_division=0,
            )
        )
    raise ValidationError(
        f"Unsupported cross-cohort scoring {scoring!r}. Available: "
        "['roc_auc', 'balanced_accuracy', 'accuracy', 'f1']"
    )


def _validate_select_k(select_k: int | None, n_features: int) -> None:
    if select_k is None:
        return
    if isinstance(select_k, bool) or not isinstance(select_k, int):
        raise ValidationError("select_k must be an integer or None")
    if not 1 <= select_k <= n_features:
        raise ValidationError(f"select_k must be between 1 and {n_features}")


def _build_cross_cohort_pipeline(
    *,
    method: str,
    seed: int | None,
    n_jobs: int,
    scale: bool,
    select_k: int | None,
    estimator_kwargs: Mapping[str, Any],
) -> Any:
    """Build one fold-local preprocessing and estimator pipeline."""
    pipeline_module = require("sklearn.pipeline", purpose="to isolate fold preprocessing")
    preprocessing = require("sklearn.preprocessing", purpose="to scale training folds")
    feature_selection = require(
        "sklearn.feature_selection", purpose="to select features inside training folds"
    )

    steps: list[tuple[str, Any]] = []
    if select_k is not None:
        steps.append(
            (
                "feature_selection",
                feature_selection.SelectKBest(feature_selection.f_classif, k=select_k),
            )
        )
    if scale:
        steps.append(("scale", preprocessing.StandardScaler()))
    steps.append(
        (
            "estimator",
            _build_estimator(method, seed, n_jobs, **dict(estimator_kwargs)),
        )
    )
    return pipeline_module.Pipeline(steps)


def _predict_portable_random_forest(
    transformed: np.ndarray,
    artifact: Mapping[str, Any],
    n_classes: int,
) -> np.ndarray:
    """Replay a serialized RandomForest without importing sklearn.

    Tree arrays are deliberately interpreted here instead of reconstructing a
    sklearn object. Every index and probability vector is checked before use,
    which keeps malformed or hostile JSON artifacts fail-closed.
    """
    trees_raw = artifact.get("trees")
    if not isinstance(trees_raw, Sequence) or isinstance(trees_raw, (str, bytes)) or not trees_raw:
        raise ValidationError("RandomForest artifact must contain a non-empty trees list")
    n_trees_raw = artifact.get("n_trees", len(trees_raw))
    if isinstance(n_trees_raw, (bool, np.bool_)):
        raise ValidationError("RandomForest n_trees must be a positive integer")
    try:
        n_trees = int(n_trees_raw)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValidationError("RandomForest n_trees must be a positive integer") from exc
    if n_trees != len(trees_raw) or n_trees < 1:
        raise ValidationError("RandomForest n_trees does not match trees")
    if transformed.ndim != 2 or transformed.shape[1] < 1:
        raise ValidationError("RandomForest input must be a two-dimensional feature matrix")
    probabilities = np.zeros((transformed.shape[0], n_classes), dtype=float)
    for tree_number, tree_raw in enumerate(trees_raw):
        if not isinstance(tree_raw, Mapping):
            raise ValidationError(f"RandomForest tree {tree_number} must be a mapping")
        arrays: dict[str, np.ndarray] = {}
        for name in ("children_left", "children_right", "feature", "threshold", "value"):
            raw = tree_raw.get(name)
            if not isinstance(raw, Sequence) or isinstance(raw, (str, bytes)) or not raw:
                raise ValidationError(f"RandomForest tree {tree_number} has malformed {name}")
            try:
                parsed = np.asarray(raw, dtype=float)
            except (TypeError, ValueError, OverflowError) as exc:
                raise ValidationError(
                    f"RandomForest tree {tree_number} has malformed {name}"
                ) from exc
            if name in {"children_left", "children_right", "feature"}:
                if not np.all(np.isfinite(parsed)) or not np.all(parsed == np.floor(parsed)):
                    raise ValidationError(f"RandomForest tree {tree_number} has non-integer {name}")
                arrays[name] = parsed.astype(np.int64)
            else:
                arrays[name] = parsed
        left = arrays["children_left"]
        right = arrays["children_right"]
        feature = arrays["feature"]
        threshold = arrays["threshold"]
        value = arrays["value"]
        n_nodes = left.size
        if (
            left.ndim != 1
            or right.ndim != 1
            or feature.ndim != 1
            or threshold.ndim != 1
            or right.size != n_nodes
            or feature.size != n_nodes
            or threshold.size != n_nodes
            or value.ndim != 2
            or value.shape != (n_nodes, n_classes)
        ):
            raise ValidationError(
                f"RandomForest tree {tree_number} arrays have inconsistent dimensions"
            )
        if (
            not np.all(np.isfinite(threshold))
            or not np.all(np.isfinite(value))
            or np.any(value < 0.0)
        ):
            raise ValidationError(f"RandomForest tree {tree_number} contains non-finite values")
        if np.any((left < -1) | (left >= n_nodes)) or np.any((right < -1) | (right >= n_nodes)):
            raise ValidationError(f"RandomForest tree {tree_number} child index is out of bounds")
        leaves = (left == -1) & (right == -1)
        internal = ~leaves
        if np.any((left[internal] < 0) | (right[internal] < 0)):
            raise ValidationError(f"RandomForest tree {tree_number} has a one-sided split")
        if np.any((feature[internal] < 0) | (feature[internal] >= transformed.shape[1])):
            raise ValidationError(f"RandomForest tree {tree_number} feature index is out of bounds")
        leaf_sums = value[leaves].sum(axis=1)
        if np.any(~np.isfinite(leaf_sums)) or np.any(leaf_sums <= 0.0):
            raise ValidationError(f"RandomForest tree {tree_number} has an empty leaf")
        for row_number, row in enumerate(transformed):
            node = 0
            for _ in range(n_nodes + 1):
                if leaves[node]:
                    leaf = value[node]
                    probabilities[row_number] += leaf / float(leaf.sum())
                    break
                node = int(
                    left[node] if row[int(feature[node])] <= threshold[node] else right[node]
                )
            else:
                raise ValidationError(f"RandomForest tree {tree_number} contains a cycle")
    probabilities /= float(n_trees)
    row_sums = probabilities.sum(axis=1)
    if np.any(~np.isfinite(row_sums)) or np.any(row_sums <= 0.0):
        raise ValidationError("RandomForest probabilities cannot be normalised")
    return probabilities / row_sums[:, None]


def _predict_portable_gradient_boosting(
    transformed: np.ndarray,
    artifact: Mapping[str, Any],
    n_outputs: int,
) -> np.ndarray:
    """Replay a serialized GradientBoosting ensemble in link space."""
    stages_raw = artifact.get("stages")
    if (
        not isinstance(stages_raw, Sequence)
        or isinstance(stages_raw, (str, bytes))
        or not stages_raw
    ):
        raise ValidationError("GradientBoosting artifact must contain a non-empty stages list")
    n_stages_raw = artifact.get("n_stages", len(stages_raw))
    if isinstance(n_stages_raw, (bool, np.bool_)):
        raise ValidationError("GradientBoosting n_stages must be a positive integer")
    try:
        n_stages = int(n_stages_raw)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValidationError("GradientBoosting n_stages must be a positive integer") from exc
    if n_stages != len(stages_raw) or n_stages < 1:
        raise ValidationError("GradientBoosting n_stages does not match stages")
    try:
        learning_rate = float(artifact["learning_rate"])
        initial = np.asarray(artifact["init_raw"], dtype=float)
    except (KeyError, TypeError, ValueError) as exc:
        raise ValidationError("GradientBoosting initial state is malformed") from exc
    if (
        not np.isfinite(learning_rate)
        or learning_rate <= 0.0
        or initial.shape != (n_outputs,)
        or not np.all(np.isfinite(initial))
    ):
        raise ValidationError(
            "GradientBoosting initial state must be finite and dimensionally valid"
        )
    if transformed.ndim != 2 or transformed.shape[1] < 1:
        raise ValidationError("GradientBoosting input must be a two-dimensional feature matrix")
    # sklearn's tree predictor converts inputs to C-contiguous float32 before
    # comparing thresholds.  Match that conversion for bitwise-stable splits.
    transformed = np.asarray(transformed, dtype=np.float32, order="C")

    def predict_tree(tree_raw: Any, tree_number: str) -> np.ndarray:
        if not isinstance(tree_raw, Mapping):
            raise ValidationError(f"GradientBoosting tree {tree_number} must be a mapping")
        arrays: dict[str, np.ndarray] = {}
        for name in ("children_left", "children_right", "feature", "threshold", "value"):
            raw = tree_raw.get(name)
            if not isinstance(raw, Sequence) or isinstance(raw, (str, bytes)) or not raw:
                raise ValidationError(f"GradientBoosting tree {tree_number} has malformed {name}")
            try:
                parsed = np.asarray(raw, dtype=float)
            except (TypeError, ValueError, OverflowError) as exc:
                raise ValidationError(
                    f"GradientBoosting tree {tree_number} has malformed {name}"
                ) from exc
            if name in {"children_left", "children_right", "feature"}:
                if not np.all(np.isfinite(parsed)) or not np.all(parsed == np.floor(parsed)):
                    raise ValidationError(
                        f"GradientBoosting tree {tree_number} has non-integer {name}"
                    )
                arrays[name] = parsed.astype(np.int64)
            else:
                arrays[name] = parsed
        left, right = arrays["children_left"], arrays["children_right"]
        feature, threshold, value = arrays["feature"], arrays["threshold"], arrays["value"]
        n_nodes = left.size
        if (
            left.ndim != 1
            or right.ndim != 1
            or feature.ndim != 1
            or threshold.ndim != 1
            or value.ndim != 1
            or right.size != n_nodes
            or feature.size != n_nodes
            or threshold.size != n_nodes
            or value.size != n_nodes
        ):
            raise ValidationError(
                f"GradientBoosting tree {tree_number} arrays have inconsistent dimensions"
            )
        if not np.all(np.isfinite(threshold)) or not np.all(np.isfinite(value)):
            raise ValidationError(f"GradientBoosting tree {tree_number} contains non-finite values")
        if np.any((left < -1) | (left >= n_nodes)) or np.any((right < -1) | (right >= n_nodes)):
            raise ValidationError(
                f"GradientBoosting tree {tree_number} child index is out of bounds"
            )
        leaves = (left == -1) & (right == -1)
        internal = ~leaves
        if np.any((left[internal] < 0) | (right[internal] < 0)):
            raise ValidationError(f"GradientBoosting tree {tree_number} has a one-sided split")
        if np.any((feature[internal] < 0) | (feature[internal] >= transformed.shape[1])):
            raise ValidationError(
                f"GradientBoosting tree {tree_number} feature index is out of bounds"
            )
        output = np.empty(transformed.shape[0], dtype=float)
        for row_number, row in enumerate(transformed):
            node = 0
            for _ in range(n_nodes + 1):
                if leaves[node]:
                    output[row_number] = value[node]
                    break
                node = int(
                    left[node] if row[int(feature[node])] <= threshold[node] else right[node]
                )
            else:
                raise ValidationError(f"GradientBoosting tree {tree_number} contains a cycle")
        return output

    raw = np.broadcast_to(initial, (transformed.shape[0], n_outputs)).copy()
    for stage_number, stage_raw in enumerate(stages_raw):
        if (
            not isinstance(stage_raw, Sequence)
            or isinstance(stage_raw, (str, bytes))
            or len(stage_raw) != n_outputs
        ):
            raise ValidationError(
                f"GradientBoosting stage {stage_number} has the wrong number of trees"
            )
        for output_number, tree_raw in enumerate(stage_raw):
            raw[:, output_number] += learning_rate * predict_tree(
                tree_raw, f"{stage_number}:{output_number}"
            )
    return raw


def _predict_portable_svm(
    transformed: np.ndarray,
    artifact: Mapping[str, Any],
    n_classes: int,
) -> np.ndarray:
    """Replay a portable SVC and its OVO-to-OVR decision transform."""
    kernel = artifact.get("kernel", "linear")
    if kernel in {"rbf", "poly", "sigmoid"}:
        return _predict_portable_kernel_svm(transformed, artifact, n_classes)
    if kernel != "linear":
        raise ValidationError("SVM artifact kernel must be 'linear', 'rbf', 'poly' or 'sigmoid'")
    try:
        coefficients = np.asarray(artifact["coef"], dtype=float)
        intercept = np.asarray(artifact["intercept"], dtype=float)
    except (KeyError, TypeError, ValueError) as exc:
        raise ValidationError("SVM coefficient state is malformed") from exc
    expected_rows = 1 if n_classes == 2 else n_classes * (n_classes - 1) // 2
    if (
        transformed.ndim != 2
        or transformed.shape[1] < 1
        or coefficients.shape != (expected_rows, transformed.shape[1])
        or intercept.shape != (expected_rows,)
        or not np.all(np.isfinite(coefficients))
        or not np.all(np.isfinite(intercept))
    ):
        raise ValidationError("SVM coefficient dimensions or values are malformed")
    pairwise = transformed @ coefficients.T + intercept[None, :]
    if n_classes == 2:
        return pairwise
    # This is sklearn.svm._base._ovr_decision_function expressed without
    # importing sklearn. Pairwise columns are ordered (class 0,1), (0,2), ...
    # and a negative decision selects the first class in each pair.
    votes = np.zeros((transformed.shape[0], n_classes), dtype=float)
    confidence = np.zeros_like(votes)
    column = 0
    for first in range(n_classes):
        for second in range(first + 1, n_classes):
            decision = pairwise[:, column]
            # sklearn passes ``dec < 0`` as a boolean prediction and treats
            # False (zero) as the first class in its OVO helper; therefore a
            # non-negative decision selects ``first`` here.
            first_wins = decision >= 0.0
            votes[first_wins, first] += 1.0
            votes[~first_wins, second] += 1.0
            confidence[:, first] += decision
            confidence[:, second] -= decision
            column += 1
    return votes + confidence / (3.0 * (np.abs(confidence) + 1.0))


def _predict_portable_kernel_svm(
    transformed: np.ndarray,
    artifact: Mapping[str, Any],
    n_classes: int,
) -> np.ndarray:
    """Replay libsvm's built-in nonlinear kernels from numerical state."""
    kernel = artifact.get("kernel")
    if kernel not in {"rbf", "poly", "sigmoid"}:
        raise ValidationError("Kernel SVM artifact has an unsupported kernel")
    kernel_label = "RBF" if kernel == "rbf" else str(kernel).capitalize()
    raw_n_support = artifact.get("n_support")
    if (
        not isinstance(raw_n_support, Sequence)
        or isinstance(raw_n_support, (str, bytes))
        or any(
            not isinstance(value, (int, np.integer)) or isinstance(value, (bool, np.bool_))
            for value in raw_n_support
        )
    ):
        raise ValidationError(f"{kernel_label} SVM n_support must be an integer list")
    try:
        support_vectors = np.asarray(artifact["support_vectors"], dtype=float)
        dual_coef = np.asarray(artifact["dual_coef"], dtype=float)
        n_support = np.asarray(raw_n_support, dtype=np.int64)
        intercept = np.asarray(artifact["intercept"], dtype=float)
        gamma = float(artifact["gamma"])
    except (KeyError, TypeError, ValueError) as exc:
        raise ValidationError(f"{kernel_label} SVM support-vector state is malformed") from exc
    degree: int | None = None
    coef0: float | None = None
    if kernel in {"poly", "sigmoid"}:
        raw_degree = artifact.get("degree")
        raw_coef0 = artifact.get("coef0")
        if (
            not isinstance(raw_degree, (int, np.integer))
            or isinstance(raw_degree, (bool, np.bool_))
            or int(raw_degree) <= 0
            or not isinstance(raw_coef0, (int, float, np.integer, np.floating))
            or isinstance(raw_coef0, (bool, np.bool_))
            or not np.isfinite(float(raw_coef0))
        ):
            raise ValidationError(f"{kernel_label} SVM degree or coef0 is malformed")
        degree = int(raw_degree)
        coef0 = float(raw_coef0)
    expected_pairs = n_classes * (n_classes - 1) // 2
    if (
        transformed.ndim != 2
        or transformed.shape[1] < 1
        or support_vectors.ndim != 2
        or support_vectors.shape[1] != transformed.shape[1]
        or dual_coef.shape != (n_classes - 1, support_vectors.shape[0])
        or n_support.shape != (n_classes,)
        or np.any(n_support <= 0)
        or int(n_support.sum()) != support_vectors.shape[0]
        or intercept.shape != (expected_pairs,)
        or not np.isfinite(support_vectors).all()
        or not np.isfinite(dual_coef).all()
        or not np.isfinite(intercept).all()
        or not np.isfinite(gamma)
        or gamma <= 0.0
        or isinstance(artifact.get("gamma"), (bool, np.bool_))
    ):
        raise ValidationError(
            f"{kernel_label} SVM support-vector dimensions or values are malformed"
        )

    starts = np.concatenate(([0], np.cumsum(n_support, dtype=np.int64)))

    def score(left: int, right: int, bias: float) -> np.ndarray:
        left_slice = slice(int(starts[left]), int(starts[left + 1]))
        right_slice = slice(int(starts[right]), int(starts[right + 1]))
        vectors = np.concatenate(
            (support_vectors[left_slice], support_vectors[right_slice]), axis=0
        )
        coefficients = np.concatenate(
            (dual_coef[right - 1, left_slice], dual_coef[left, right_slice])
        )
        result = np.empty(transformed.shape[0], dtype=float)
        # Keep the kernel workspace bounded for large prediction batches. The
        # support-vector representation is exact, but materialising all
        # sample×support-vector distances at once would defeat its use in a
        # deployment process.
        block_size = max(1, min(4096, transformed.shape[0]))
        for start in range(0, transformed.shape[0], block_size):
            end = min(start + block_size, transformed.shape[0])
            block = transformed[start:end]
            dot = block @ vectors.T
            if kernel == "rbf":
                squared = (
                    np.sum(block * block, axis=1, keepdims=True)
                    + np.sum(vectors * vectors, axis=1, keepdims=True).T
                    - 2.0 * dot
                )
                np.maximum(squared, 0.0, out=squared)
                kernel_values = np.exp(-gamma * squared)
            elif kernel == "poly":
                assert degree is not None and coef0 is not None
                with np.errstate(over="ignore", invalid="ignore"):
                    kernel_values = np.power(gamma * dot + coef0, degree)
            else:
                assert coef0 is not None
                kernel_values = np.tanh(gamma * dot + coef0)
            if not np.isfinite(kernel_values).all():
                raise ValidationError(f"{kernel_label} SVM kernel evaluation is non-finite")
            result[start:end] = kernel_values @ coefficients + bias
        return result

    pairwise = np.empty((transformed.shape[0], expected_pairs), dtype=float)
    column = 0
    for first in range(n_classes):
        for second in range(first + 1, n_classes):
            pairwise[:, column] = score(first, second, float(intercept[column]))
            column += 1
    if n_classes == 2:
        return pairwise
    votes = np.zeros((transformed.shape[0], n_classes), dtype=float)
    confidence = np.zeros_like(votes)
    column = 0
    for first in range(n_classes):
        for second in range(first + 1, n_classes):
            decision = pairwise[:, column]
            first_wins = decision >= 0.0
            votes[first_wins, first] += 1.0
            votes[~first_wins, second] += 1.0
            confidence[:, first] += decision
            confidence[:, second] -= decision
            column += 1
    return votes + confidence / (3.0 * (np.abs(confidence) + 1.0))


def _majority_baseline(
    metrics: Any,
    scoring: str,
    train_labels: np.ndarray,
    test_labels: np.ndarray,
    positive_class: str,
) -> float:
    if scoring == "roc_auc":
        return 0.5
    train_values, train_counts = np.unique(train_labels, return_counts=True)
    majority = str(train_values[int(np.argmax(train_counts))])
    baseline_predictions = np.full(test_labels.shape, majority, dtype=object)
    return _held_out_score(
        metrics,
        scoring,
        test_labels,
        baseline_predictions,
        np.full(test_labels.shape, 0.5),
        positive_class,
    )


@dataclass(frozen=True)
class _NestedCandidate:
    candidate_id: int
    scale: bool
    select_k: int | None
    estimator_kwargs: dict[str, Any]
    parameters: dict[str, Any]
    canonical_parameters: str


def _expand_nested_candidates(
    parameter_grid: Mapping[str, Sequence[Any]],
    *,
    scale: bool,
    select_k: int | None,
    n_features: int,
    method: str,
    seed: int | None,
    n_jobs: int,
    estimator_kwargs: Mapping[str, Any],
) -> tuple[dict[str, list[Any]], tuple[_NestedCandidate, ...]]:
    """Expand and validate a deterministic, JSON-safe tuning grid."""
    if not isinstance(parameter_grid, Mapping):
        raise ValidationError("parameter_grid must be a mapping of parameter names to choices")
    invalid_keys = [key for key in parameter_grid if not isinstance(key, str) or not key]
    if invalid_keys:
        raise ValidationError("parameter_grid keys must be non-empty strings")
    reserved = sorted(set(parameter_grid) & {"n_jobs", "random_state"})
    if reserved:
        raise ValidationError(
            f"parameter_grid cannot tune controlled parameter(s) {reserved}; use seed/n_jobs"
        )

    normalized: dict[str, list[Any]] = {}
    for key in sorted(parameter_grid):
        raw_choices = parameter_grid[key]
        if isinstance(raw_choices, (str, bytes, Mapping)):
            raise ValidationError(f"parameter_grid[{key!r}] must be a non-string sequence")
        try:
            choices = list(raw_choices)
        except TypeError as exc:
            raise ValidationError(
                f"parameter_grid[{key!r}] must be a sequence of candidate values"
            ) from exc
        if not choices:
            raise ValidationError(f"parameter_grid[{key!r}] has no candidate values")
        try:
            json.dumps(choices, sort_keys=True, allow_nan=False)
        except (TypeError, ValueError) as exc:
            raise ValidationError(
                f"parameter_grid[{key!r}] must contain finite JSON-compatible values"
            ) from exc
        normalized[key] = choices

    keys = tuple(normalized)
    combinations = product(*(normalized[key] for key in keys)) if keys else [()]
    by_canonical: dict[str, tuple[bool, int | None, dict[str, Any], dict[str, Any]]] = {}
    for values in combinations:
        tuned = dict(zip(keys, values))
        candidate_scale = tuned.pop("scale", scale)
        candidate_select_k = tuned.pop("select_k", select_k)
        if not isinstance(candidate_scale, bool):
            raise ValidationError("Every tuned scale value must be true or false")
        _validate_select_k(candidate_select_k, n_features)
        candidate_kwargs = dict(estimator_kwargs)
        candidate_kwargs.update(tuned)
        parameters = {
            "scale": candidate_scale,
            "select_k": candidate_select_k,
            **candidate_kwargs,
        }
        try:
            canonical = json.dumps(
                parameters,
                sort_keys=True,
                separators=(",", ":"),
                ensure_ascii=False,
                allow_nan=False,
            )
        except (TypeError, ValueError) as exc:
            raise ValidationError(
                "Effective nested-classification parameters must be finite and JSON-compatible"
            ) from exc
        by_canonical[canonical] = (
            candidate_scale,
            candidate_select_k,
            candidate_kwargs,
            parameters,
        )

    if len(by_canonical) < 2:
        raise ValidationError(
            "nested_cross_cohort_classify requires at least two distinct candidate configurations"
        )

    candidates: list[_NestedCandidate] = []
    for candidate_id, canonical in enumerate(sorted(by_canonical)):
        candidate_scale, candidate_select_k, candidate_kwargs, parameters = by_canonical[canonical]
        try:
            _build_estimator(method, seed, n_jobs, **dict(candidate_kwargs))
        except (TypeError, ValueError) as exc:
            raise ValidationError(
                f"Invalid estimator parameters for candidate {candidate_id}: {exc}"
            ) from exc
        candidates.append(
            _NestedCandidate(
                candidate_id,
                candidate_scale,
                candidate_select_k,
                candidate_kwargs,
                parameters,
                canonical,
            )
        )
    return normalized, tuple(candidates)


def cross_cohort_classify(
    tdata: ThetaData,
    *,
    group_key: str,
    cohort_key: str,
    positive_class: str | None = None,
    subject_key: str | None = None,
    method: str = "random_forest",
    layer: str | None = None,
    scoring: Literal["roc_auc", "balanced_accuracy", "accuracy", "f1"] = "roc_auc",
    normalization: Literal["none", "relative_abundance"] = "relative_abundance",
    scale: bool = False,
    select_k: int | None = None,
    seed: int | None = None,
    n_jobs: int = 1,
    key_added: str = K.CROSS_COHORT_CLASSIFICATION,
    inplace: bool = True,
    **estimator_kwargs: Any,
) -> dict[str, Any]:
    """Evaluate a binary classifier by leaving out one whole cohort at a time.

    Unlike :func:`classify`, no study can contribute samples to both training
    and testing in one fold. Optional scaling and univariate feature selection
    are fitted inside the training fold through a scikit-learn pipeline.
    Relative-abundance normalisation is sample-local and therefore safe before
    splitting.

    Parameters
    ----------
    tdata
        Sample-by-feature profiles.
    group_key
        Binary outcome column in ``obs``.
    cohort_key
        Study, site or batch column whose complete levels are held out.
    positive_class
        Outcome level used for ROC AUC, F1 and the prediction score. Defaults
        to the lexicographically last of the two levels; pass it explicitly in
        scientific reports.
    subject_key
        Optional subject identifier. When supplied, a subject appearing in
        more than one cohort is rejected as train/test leakage.
    method
        One of :data:`CLASSIFIERS`.
    layer
        Matrix to evaluate. Defaults to ``X``.
    scoring
        ``"roc_auc"``, ``"balanced_accuracy"``, ``"accuracy"`` or ``"f1"``.
    normalization
        ``"relative_abundance"`` divides each sample by its own positive sum;
        ``"none"`` preserves the supplied matrix.
    scale
        Fit a ``StandardScaler`` separately inside every training fold.
    select_k
        Fit ANOVA feature selection separately inside every training fold and
        retain this many features. ``None`` retains all features.
    seed, n_jobs, estimator_kwargs
        Passed to the selected estimator.
    key_added, inplace
        Store the result in ``uns`` and append provenance when ``inplace``.

    Returns
    -------
    dict
        Macro mean/standard deviation/minimum held-out score, one row per fold
        in ``folds`` and one out-of-cohort prediction per sample in
        ``predictions``.

    Notes
    -----
    This function performs evaluation, not hyperparameter tuning. Choosing
    parameters after inspecting held-out scores invalidates those scores. Use
    :func:`nested_cross_cohort_classify` when parameters must be selected by an
    inner loop confined to the outer fold's training cohorts.
    """
    if scoring not in {"roc_auc", "balanced_accuracy", "accuracy", "f1"}:
        raise ValidationError(
            f"Unsupported cross-cohort scoring {scoring!r}. Available: "
            "['roc_auc', 'balanced_accuracy', 'accuracy', 'f1']"
        )
    if n_jobs == 0:
        raise ValidationError("n_jobs cannot be zero")
    for column, label in ((group_key, "outcome"), (cohort_key, "cohort")):
        if column not in tdata.obs.columns:
            raise ValidationError(
                f"No {label} column {column!r} in obs. Available: {list(tdata.obs.columns)}"
            )
        if tdata.obs[column].isna().any():
            raise ValidationError(f"obs[{column!r}] contains missing {label} labels")
    if subject_key is not None:
        if subject_key not in tdata.obs.columns:
            raise ValidationError(
                f"No subject column {subject_key!r} in obs. Available: {list(tdata.obs.columns)}"
            )
        if tdata.obs[subject_key].isna().any():
            raise ValidationError(f"obs[{subject_key!r}] contains missing subject identifiers")

    labels = tdata.obs[group_key].astype(str).to_numpy()
    cohorts = tdata.obs[cohort_key].astype(str).to_numpy()
    classes, class_counts = np.unique(labels, return_counts=True)
    cohort_levels = np.unique(cohorts)
    if classes.size != 2:
        raise ValidationError(
            f"cross_cohort_classify requires exactly two classes; observed {classes.tolist()}"
        )
    if cohort_levels.size < 2:
        raise ValidationError("cross_cohort_classify requires at least two cohorts")
    positive = str(classes[-1]) if positive_class is None else str(positive_class)
    if positive not in classes:
        raise ValidationError(
            f"positive_class {positive!r} is absent; available classes: {classes.tolist()}"
        )
    negative = str(classes[0] if str(classes[1]) == positive else classes[1])
    if subject_key is not None:
        membership = pd.DataFrame(
            {
                "subject": tdata.obs[subject_key].astype(str).to_numpy(),
                "cohort": cohorts,
            }
        ).drop_duplicates()
        crossed = membership.groupby("subject", observed=True)["cohort"].nunique()
        leaked = crossed[crossed > 1].index.astype(str).tolist()
        if leaked:
            preview = leaked[:5]
            raise ValidationError(
                f"{len(leaked)} subject(s) occur in more than one cohort, including {preview}"
            )

    frame = tdata.get_matrix(layer)
    matrix = frame.to_numpy(dtype=float)
    if not np.all(np.isfinite(matrix)):
        raise ValidationError("Classification matrix contains NaN or infinite values")
    if normalization == "relative_abundance":
        if np.any(matrix < 0):
            raise ValidationError("Relative-abundance normalisation requires non-negative values")
        totals = matrix.sum(axis=1)
        if np.any(totals <= 0):
            raise ValidationError("Relative-abundance normalisation requires positive sample sums")
        matrix = matrix / totals[:, None]
    elif normalization != "none":
        raise ValidationError(
            f"Unknown normalization {normalization!r}; use 'none' or 'relative_abundance'"
        )
    _validate_select_k(select_k, matrix.shape[1])

    metrics = require("sklearn.metrics", purpose="to score held-out cohorts")

    seed = resolve_seed(seed)
    fold_rows: list[dict[str, Any]] = []
    prediction_frames: list[pd.DataFrame] = []
    for held_out in sorted(str(value) for value in cohort_levels):
        test_mask = cohorts == held_out
        train_mask = ~test_mask
        train_labels = labels[train_mask]
        test_labels = labels[test_mask]
        train_classes = set(train_labels)
        test_classes = set(test_labels)
        expected_classes = {str(value) for value in classes}
        if train_classes != expected_classes or test_classes != expected_classes:
            raise ValidationError(
                f"Held-out cohort {held_out!r} does not leave both classes in training "
                f"and testing (train={sorted(train_classes)}, test={sorted(test_classes)})"
            )

        model = _build_cross_cohort_pipeline(
            method=method,
            seed=seed,
            n_jobs=n_jobs,
            scale=scale,
            select_k=select_k,
            estimator_kwargs=estimator_kwargs,
        )
        model.fit(matrix[train_mask], train_labels)
        predicted = np.asarray(model.predict(matrix[test_mask]), dtype=str)
        prediction_scores = _positive_scores(model, matrix[test_mask], positive)
        score = _held_out_score(
            metrics,
            scoring,
            test_labels,
            predicted,
            prediction_scores,
            positive,
        )

        train_values, train_counts = np.unique(train_labels, return_counts=True)
        train_count_map = dict(zip(train_values, train_counts))
        baseline = _majority_baseline(
            metrics,
            scoring,
            train_labels,
            test_labels,
            positive,
        )
        fold_rows.append(
            {
                "held_out_cohort": held_out,
                "n_training_cohorts": int(cohort_levels.size - 1),
                "n_train": int(train_mask.sum()),
                "n_test": int(test_mask.sum()),
                "train_positive": int(train_count_map.get(positive, 0)),
                "train_negative": int(train_count_map.get(negative, 0)),
                "test_positive": int(np.sum(test_labels == positive)),
                "test_negative": int(np.sum(test_labels == negative)),
                "score": score,
                "baseline": baseline,
            }
        )
        prediction_frames.append(
            pd.DataFrame(
                {
                    "sample_id": frame.index[test_mask].astype(str),
                    "held_out_cohort": held_out,
                    "observed": test_labels,
                    "predicted": predicted,
                    "positive_score": prediction_scores,
                }
            )
        )

    folds = pd.DataFrame(fold_rows)
    predictions = pd.concat(prediction_frames, ignore_index=True)
    folds.index = pd.Index([str(value) for value in folds.index])
    predictions.index = pd.Index([str(value) for value in predictions.index])
    scores = folds["score"].to_numpy(dtype=float)
    result: dict[str, Any] = {
        "method": method,
        "scoring": scoring,
        "group_key": group_key,
        "cohort_key": cohort_key,
        "subject_key": subject_key,
        "positive_class": positive,
        "negative_class": negative,
        "classes": [str(value) for value in classes],
        "class_counts": {str(value): int(count) for value, count in zip(classes, class_counts)},
        "cohorts": [str(value) for value in sorted(cohort_levels)],
        "n_samples": int(matrix.shape[0]),
        "n_features": int(matrix.shape[1]),
        "normalization": normalization,
        "scale": scale,
        "select_k": select_k,
        "scores": [float(value) for value in scores],
        "mean_score": float(scores.mean()),
        "std_score": float(scores.std()),
        "minimum_score": float(scores.min()),
        "folds": folds,
        "predictions": predictions,
    }
    if inplace:
        tdata.uns[key_added] = result
        tdata.record(
            "tl.cross_cohort_classify",
            group_key=group_key,
            cohort_key=cohort_key,
            subject_key=subject_key,
            method=method,
            scoring=scoring,
            positive_class=positive,
            normalization=normalization,
            scale=scale,
            select_k=select_k,
            seed=seed,
            layer=layer,
            notes=(
                f"leave-one-cohort-out {scoring}={result['mean_score']:.3f} "
                f"+/-{result['std_score']:.3f}; minimum={result['minimum_score']:.3f}"
            ),
        )
    return result


def predefined_split_classify(
    tdata: ThetaData,
    *,
    group_key: str,
    split_key: str,
    train_value: Any,
    test_value: Any,
    positive_class: str | None = None,
    method: str = "random_forest",
    layer: str | None = None,
    scoring: Literal["roc_auc", "balanced_accuracy", "accuracy", "f1"] = "roc_auc",
    normalization: Literal["none", "relative_abundance"] = "relative_abundance",
    scale: bool = False,
    select_k: int | None = None,
    seed: int | None = None,
    n_jobs: int = 1,
    key_added: str = K.PREDEFINED_SPLIT_CLASSIFICATION,
    inplace: bool = True,
    **estimator_kwargs: Any,
) -> dict[str, Any]:
    """Fit on a declared training split and evaluate one declared test split.

    ``split_key`` must assign every sample to exactly ``train_value`` or
    ``test_value``. The assignment is checked before the model sees any rows,
    and preprocessing is fitted on the training rows only. This protocol is
    intended for a pre-declared external validation or benchmark split; it is
    not a substitute for nested cross-validation when a split or model
    configuration is chosen after looking at the test scores.

    Parameters are analogous to :func:`cross_cohort_classify`, except that the
    train/test assignment is supplied explicitly through ``split_key`` and its
    two values. The returned ``predictions`` table contains test rows only;
    ``train_sample_ids`` records the training membership for auditability.

    Parameters
    ----------
    tdata
        Sample-by-feature profiles.
    group_key
        Binary outcome column in ``obs``.
    split_key
        ``obs`` column assigning every sample to exactly ``train_value`` or
        ``test_value``.
    train_value, test_value
        The two distinct, non-missing scalar values of ``split_key`` that
        declare the training and test partitions.
    positive_class
        Outcome level used for ROC AUC, F1 and the prediction score. Defaults
        to the lexicographically last of the two levels; pass it explicitly in
        scientific reports.
    method
        One of :data:`CLASSIFIERS`.
    layer
        Matrix to evaluate. Defaults to ``X``.
    scoring
        ``"roc_auc"``, ``"balanced_accuracy"``, ``"accuracy"`` or ``"f1"``.
    normalization
        ``"relative_abundance"`` divides each sample by its own positive sum;
        ``"none"`` preserves the supplied matrix.
    scale
        Fit a ``StandardScaler`` on the training rows only.
    select_k
        Fit ANOVA feature selection on the training rows only and retain this
        many features. ``None`` retains all features.
    seed, n_jobs, estimator_kwargs
        Passed to the selected estimator.
    key_added, inplace
        Store the result in ``uns`` and append provenance when ``inplace``.

    Returns
    -------
    dict
        Held-out ``score`` with the majority/ROC-AUC ``baseline``, class
        counts for both partitions, train/test sample IDs and the
        ``predictions`` table for the test rows.

    Raises
    ------
    MissingDependencyError
        If scikit-learn is not installed. Install with
        ``pip install 'thetaverse[ml]'``.
    ValidationError
        If the split declaration, labels or matrix values violate the
        predefined-split contract.
    """
    if scoring not in {"roc_auc", "balanced_accuracy", "accuracy", "f1"}:
        raise ValidationError(
            f"Unsupported predefined-split scoring {scoring!r}. Available: "
            "['roc_auc', 'balanced_accuracy', 'accuracy', 'f1']"
        )
    if n_jobs == 0:
        raise ValidationError("n_jobs cannot be zero")
    for column, label in ((group_key, "outcome"), (split_key, "split")):
        if column not in tdata.obs.columns:
            raise ValidationError(
                f"No {label} column {column!r} in obs. Available: {list(tdata.obs.columns)}"
            )
        if tdata.obs[column].isna().any():
            raise ValidationError(f"obs[{column!r}] contains missing {label} values")

    # Split labels are metadata values, not necessarily strings (for example,
    # integer benchmark folds). Reject ambiguous missing values and require two
    # distinct scalar values before constructing masks.
    try:
        train_missing = bool(pd.isna(train_value))
        test_missing = bool(pd.isna(test_value))
        same_value = bool(train_value == test_value)
    except (TypeError, ValueError) as exc:
        raise ValidationError(
            "train_value and test_value must be comparable scalar values"
        ) from exc
    if train_missing or test_missing:
        raise ValidationError("train_value and test_value must be non-missing values")
    if same_value:
        raise ValidationError("train_value and test_value must be different")

    labels = tdata.obs[group_key].astype(str).to_numpy()
    split_values = tdata.obs[split_key]
    train_mask = split_values.eq(train_value).to_numpy(dtype=bool)
    test_mask = split_values.eq(test_value).to_numpy(dtype=bool)
    assigned = train_mask | test_mask
    if not train_mask.any() or not test_mask.any():
        raise ValidationError(
            "The predefined split must contain at least one training and one test sample"
        )
    if not assigned.all():
        observed = split_values.loc[~assigned].drop_duplicates().tolist()
        raise ValidationError(
            "Every sample must belong to train_value or test_value; "
            f"unassigned split values include {observed[:5]!r}"
        )

    classes, class_counts = np.unique(labels, return_counts=True)
    if classes.size != 2:
        raise ValidationError(
            f"predefined_split_classify requires exactly two classes; observed {classes.tolist()}"
        )
    expected_classes = {str(value) for value in classes}
    train_classes = set(labels[train_mask])
    test_classes = set(labels[test_mask])
    if train_classes != expected_classes or test_classes != expected_classes:
        raise ValidationError(
            "The predefined split must leave both classes in training and testing "
            f"(train={sorted(train_classes)}, test={sorted(test_classes)})"
        )
    positive = str(classes[-1]) if positive_class is None else str(positive_class)
    if positive not in classes:
        raise ValidationError(
            f"positive_class {positive!r} is absent; available classes: {classes.tolist()}"
        )
    negative = str(classes[0] if str(classes[1]) == positive else classes[1])

    frame = tdata.get_matrix(layer)
    matrix = frame.to_numpy(dtype=float)
    if not np.all(np.isfinite(matrix)):
        raise ValidationError("Classification matrix contains NaN or infinite values")
    if normalization == "relative_abundance":
        if np.any(matrix < 0):
            raise ValidationError("Relative-abundance normalisation requires non-negative values")
        totals = matrix.sum(axis=1)
        if np.any(totals <= 0):
            raise ValidationError("Relative-abundance normalisation requires positive sample sums")
        matrix = matrix / totals[:, None]
    elif normalization != "none":
        raise ValidationError(
            f"Unknown normalization {normalization!r}; use 'none' or 'relative_abundance'"
        )
    _validate_select_k(select_k, matrix.shape[1])

    metrics = require("sklearn.metrics", purpose="to score predefined held-out samples")
    seed = resolve_seed(seed)
    model = _build_cross_cohort_pipeline(
        method=method,
        seed=seed,
        n_jobs=n_jobs,
        scale=scale,
        select_k=select_k,
        estimator_kwargs=estimator_kwargs,
    )
    try:
        model.fit(matrix[train_mask], labels[train_mask])
        predicted = np.asarray(model.predict(matrix[test_mask]), dtype=str)
        positive_scores = _positive_scores(model, matrix[test_mask], positive)
        score = _held_out_score(
            metrics,
            scoring,
            labels[test_mask],
            predicted,
            positive_scores,
            positive,
        )
    except (TypeError, ValueError) as exc:
        raise ValidationError(f"Predefined-split classifier failed: {exc}") from exc

    baseline = _majority_baseline(
        metrics,
        scoring,
        labels[train_mask],
        labels[test_mask],
        positive,
    )
    train_values, train_counts = np.unique(labels[train_mask], return_counts=True)
    test_values, test_counts = np.unique(labels[test_mask], return_counts=True)
    predictions = pd.DataFrame(
        {
            "sample_id": frame.index[test_mask].astype(str),
            "split": "test",
            "observed": labels[test_mask],
            "predicted": predicted,
            "positive_score": positive_scores,
        }
    )
    predictions.index = pd.Index([str(value) for value in predictions.index])
    result: dict[str, Any] = {
        "method": method,
        "scoring": scoring,
        "group_key": group_key,
        "split_key": split_key,
        "train_value": train_value,
        "test_value": test_value,
        "split_assignment": "all samples assigned to train_value or test_value",
        "positive_class": positive,
        "negative_class": negative,
        "classes": [str(value) for value in classes],
        "class_counts": {str(value): int(count) for value, count in zip(classes, class_counts)},
        "train_class_counts": {
            str(value): int(count) for value, count in zip(train_values, train_counts)
        },
        "test_class_counts": {
            str(value): int(count) for value, count in zip(test_values, test_counts)
        },
        "n_samples": int(matrix.shape[0]),
        "n_features": int(matrix.shape[1]),
        "n_train": int(train_mask.sum()),
        "n_test": int(test_mask.sum()),
        "normalization": normalization,
        "scale": scale,
        "select_k": select_k,
        "train_sample_ids": frame.index[train_mask].astype(str).tolist(),
        "test_sample_ids": frame.index[test_mask].astype(str).tolist(),
        "score": score,
        "scores": [score],
        "mean_score": score,
        "std_score": 0.0,
        "minimum_score": score,
        "baseline": baseline,
        "predictions": predictions,
    }
    if inplace:
        tdata.uns[key_added] = result
        tdata.record(
            "tl.predefined_split_classify",
            group_key=group_key,
            split_key=split_key,
            train_value=train_value,
            test_value=test_value,
            method=method,
            scoring=scoring,
            positive_class=positive,
            normalization=normalization,
            scale=scale,
            select_k=select_k,
            seed=seed,
            layer=layer,
            notes=(
                f"predefined train/test holdout {scoring}={score:.3f} "
                f"vs baseline {baseline:.3f}; train n={int(train_mask.sum())}, "
                f"test n={int(test_mask.sum())}"
            ),
        )
    return result


def prospective_cohort_classify(
    tdata: ThetaData,
    *,
    group_key: str,
    time_key: str,
    train_until: float,
    cohort_key: str | None = None,
    subject_key: str | None = None,
    allow_subject_overlap: bool = False,
    positive_class: str | None = None,
    method: str = "random_forest",
    layer: str | None = None,
    scoring: Literal["roc_auc", "balanced_accuracy", "accuracy", "f1"] = "roc_auc",
    normalization: Literal["none", "relative_abundance"] = "relative_abundance",
    scale: bool = False,
    select_k: int | None = None,
    seed: int | None = None,
    n_jobs: int = 1,
    estimator_kwargs: Mapping[str, Any] | None = None,
    key_added: str = K.PROSPECTIVE_COHORT_CLASSIFICATION,
    inplace: bool = True,
) -> dict[str, Any]:
    """Evaluate a classifier on a pre-declared future time window.

    Samples with ``time_key < train_until`` are used for fitting, while
    samples at or after the cutoff are evaluated exactly once.  This is a
    temporal holdout, not a random cross-validation estimate: the cutoff must
    be supplied before inspecting the test scores.  Optional ``cohort_key``
    retains per-cohort coverage/status evidence without silently dropping
    cohorts that lack both outcome classes.  If ``subject_key`` is supplied,
    subjects appearing on both sides of the cutoff are rejected by default;
    ``allow_subject_overlap=True`` is an explicit forecasting-on-known-subjects
    policy and its overlap count is stored in the result.

    The matrix normalisation, scaling and feature selection are fitted without
    using future rows.  The returned mapping keeps train/test predictions,
    class counts, time ranges, cohort coverage and the majority/ROC-AUC
    baseline.  It measures predictive association and does not establish
    prospective causal effects.

    Requires ``thetaverse[ml]`` for the scikit-learn backend.

    Parameters
    ----------
    tdata
        Sample-by-feature profiles.
    group_key
        Binary outcome column in ``obs``.
    time_key
        ``obs`` column with finite numeric sample times.
    train_until
        Temporal cutoff: samples with ``time_key < train_until`` form the
        training set, all later samples the future test set. Must be declared
        before inspecting test scores and must leave both classes on each
        side.
    cohort_key
        Optional study/site column. When supplied, per-cohort coverage and
        scores are reported in ``cohort_summary``; cohorts lacking both
        outcome classes are marked ``incomplete_class_coverage`` rather than
        dropped.
    subject_key
        Optional subject identifier used for overlap control.
    allow_subject_overlap
        Permit subjects to appear on both sides of the cutoff. The default
        rejects such subjects as leakage; ``True`` is an explicit
        forecasting-on-known-subjects policy whose overlap count is stored in
        the result.
    positive_class
        Outcome level used for ROC AUC, F1 and the prediction score. Defaults
        to the lexicographically last of the two levels; pass it explicitly in
        scientific reports.
    method
        One of :data:`CLASSIFIERS`.
    layer
        Matrix to evaluate. Defaults to ``X``.
    scoring
        ``"roc_auc"``, ``"balanced_accuracy"``, ``"accuracy"`` or ``"f1"``.
    normalization
        ``"relative_abundance"`` divides each sample by its own positive sum;
        ``"none"`` preserves the supplied matrix.
    scale
        Fit a ``StandardScaler`` on the training rows only.
    select_k
        Fit ANOVA feature selection on the training rows only and retain this
        many features. ``None`` retains all features.
    seed, n_jobs, estimator_kwargs
        Passed to the selected estimator. ``estimator_kwargs`` must be a
        mapping or ``None``.
    key_added, inplace
        Store the result in ``uns`` and append provenance when ``inplace``.

    Returns
    -------
    dict
        Future-window ``score`` with the majority/ROC-AUC ``baseline``, class
        counts, time ranges, train/test sizes, the subject-overlap count and
        the ``predictions`` table, plus ``cohort_summary`` when
        ``cohort_key`` is supplied.

    Raises
    ------
    MissingDependencyError
        If scikit-learn is not installed. Install with
        ``pip install 'thetaverse[ml]'``.
    ValidationError
        If the cutoff, labels, times, overlap policy or matrix values violate
        the prospective-evaluation contract.
    """
    if scoring not in {"roc_auc", "balanced_accuracy", "accuracy", "f1"}:
        raise ValidationError(
            f"Unsupported prospective scoring {scoring!r}. Available: "
            "['roc_auc', 'balanced_accuracy', 'accuracy', 'f1']"
        )
    if n_jobs == 0:
        raise ValidationError("n_jobs cannot be zero")
    try:
        cutoff = float(train_until)
    except (TypeError, ValueError) as exc:
        raise ValidationError("train_until must be a finite numeric cutoff") from exc
    if not np.isfinite(cutoff):
        raise ValidationError("train_until must be a finite numeric cutoff")
    if not isinstance(allow_subject_overlap, (bool, np.bool_)):
        raise ValidationError("allow_subject_overlap must be a boolean")
    allow_subject_overlap = bool(allow_subject_overlap)
    if estimator_kwargs is None:
        estimator_options: dict[str, Any] = {}
    elif not isinstance(estimator_kwargs, Mapping):
        raise ValidationError("estimator_kwargs must be a mapping or None")
    else:
        estimator_options = dict(estimator_kwargs)

    for column, label in ((group_key, "outcome"), (time_key, "time")):
        if column not in tdata.obs.columns:
            raise ValidationError(
                f"No {label} column {column!r} in obs. Available: {list(tdata.obs.columns)}"
            )
        if tdata.obs[column].isna().any():
            raise ValidationError(f"obs[{column!r}] contains missing {label} values")
    if cohort_key is not None:
        if cohort_key not in tdata.obs.columns:
            raise ValidationError(
                f"No cohort column {cohort_key!r} in obs. Available: {list(tdata.obs.columns)}"
            )
        if tdata.obs[cohort_key].isna().any():
            raise ValidationError(f"obs[{cohort_key!r}] contains missing cohort labels")
    if subject_key is not None:
        if subject_key not in tdata.obs.columns:
            raise ValidationError(
                f"No subject column {subject_key!r} in obs. Available: {list(tdata.obs.columns)}"
            )
        if tdata.obs[subject_key].isna().any():
            raise ValidationError(f"obs[{subject_key!r}] contains missing subject identifiers")

    labels = tdata.obs[group_key].astype(str).to_numpy()
    times = pd.to_numeric(tdata.obs[time_key], errors="coerce").to_numpy(dtype=float)
    if not np.isfinite(times).all():
        raise ValidationError(f"obs[{time_key!r}] must contain finite numeric times")
    train_mask = times < cutoff
    test_mask = ~train_mask
    if not train_mask.any() or not test_mask.any():
        raise ValidationError(
            "train_until must leave at least one training and one future test sample"
        )
    classes, class_counts = np.unique(labels, return_counts=True)
    if classes.size != 2:
        raise ValidationError(
            f"prospective_cohort_classify requires exactly two classes; observed {classes.tolist()}"
        )
    expected_classes = {str(value) for value in classes}
    train_classes = set(labels[train_mask])
    test_classes = set(labels[test_mask])
    if train_classes != expected_classes or test_classes != expected_classes:
        raise ValidationError(
            "the temporal cutoff must leave both classes in training and testing "
            f"(train={sorted(train_classes)}, test={sorted(test_classes)})"
        )
    positive = str(classes[-1]) if positive_class is None else str(positive_class)
    if positive not in classes:
        raise ValidationError(
            f"positive_class {positive!r} is absent; available classes: {classes.tolist()}"
        )
    negative = str(classes[0] if str(classes[1]) == positive else classes[1])

    overlap_count = 0
    if subject_key is not None:
        subjects = tdata.obs[subject_key].astype(str).to_numpy()
        train_subjects = set(subjects[train_mask])
        test_subjects = set(subjects[test_mask])
        overlap = sorted(train_subjects.intersection(test_subjects))
        overlap_count = len(overlap)
        if overlap and not allow_subject_overlap:
            raise ValidationError(
                f"{len(overlap)} subject(s) cross the prospective cutoff, including {overlap[:5]}; "
                "set allow_subject_overlap=True for explicit known-subject forecasting"
            )

    frame = tdata.get_matrix(layer)
    matrix = frame.to_numpy(dtype=float)
    if not np.all(np.isfinite(matrix)):
        raise ValidationError("Classification matrix contains NaN or infinite values")
    if normalization == "relative_abundance":
        if np.any(matrix < 0):
            raise ValidationError("Relative-abundance normalisation requires non-negative values")
        totals = matrix.sum(axis=1)
        if np.any(totals <= 0):
            raise ValidationError("Relative-abundance normalisation requires positive sample sums")
        matrix = matrix / totals[:, None]
    elif normalization != "none":
        raise ValidationError(
            f"Unknown normalization {normalization!r}; use 'none' or 'relative_abundance'"
        )
    _validate_select_k(select_k, matrix.shape[1])

    metrics = require("sklearn.metrics", purpose="to score prospective held-out samples")
    seed = resolve_seed(seed)
    model = _build_cross_cohort_pipeline(
        method=method,
        seed=seed,
        n_jobs=n_jobs,
        scale=scale,
        select_k=select_k,
        estimator_kwargs=estimator_options,
    )
    try:
        model.fit(matrix[train_mask], labels[train_mask])
        predicted = np.asarray(model.predict(matrix[test_mask]), dtype=str)
        positive_scores = _positive_scores(model, matrix[test_mask], positive)
        score = _held_out_score(
            metrics,
            scoring,
            labels[test_mask],
            predicted,
            positive_scores,
            positive,
        )
    except (TypeError, ValueError) as exc:
        raise ValidationError(
            f"Prospective classifier failed on the temporal split: {exc}"
        ) from exc

    baseline = _majority_baseline(
        metrics,
        scoring,
        labels[train_mask],
        labels[test_mask],
        positive,
    )
    predictions = pd.DataFrame(
        {
            "sample_id": frame.index[test_mask].astype(str),
            "time": times[test_mask],
            "split": "future_test",
            "observed": labels[test_mask],
            "predicted": predicted,
            "positive_score": positive_scores,
        }
    )
    predictions.index = pd.Index([str(value) for value in predictions.index])

    cohort_summary: pd.DataFrame | None = None
    if cohort_key is not None:
        cohorts = tdata.obs[cohort_key].astype(str).to_numpy()
        rows: list[dict[str, Any]] = []
        for cohort in sorted(np.unique(cohorts)):
            cohort_train = train_mask & (cohorts == cohort)
            cohort_test = test_mask & (cohorts == cohort)
            cohort_train_classes = set(labels[cohort_train])
            cohort_test_classes = set(labels[cohort_test])
            status = (
                "scored"
                if (
                    cohort_train_classes == expected_classes
                    and cohort_test_classes == expected_classes
                )
                else "incomplete_class_coverage"
            )
            cohort_score: float | None = None
            if status == "scored":
                positions = np.flatnonzero(test_mask)
                selected = np.flatnonzero(cohort_test)
                lookup = {int(position): index for index, position in enumerate(positions)}
                indices = np.asarray([lookup[int(position)] for position in selected], dtype=int)
                cohort_score = _held_out_score(
                    metrics,
                    scoring,
                    labels[cohort_test],
                    predicted[indices],
                    positive_scores[indices],
                    positive,
                )
            rows.append(
                {
                    "cohort": cohort,
                    "n_train": int(cohort_train.sum()),
                    "n_test": int(cohort_test.sum()),
                    "train_positive": int(np.sum(labels[cohort_train] == positive)),
                    "train_negative": int(np.sum(labels[cohort_train] == negative)),
                    "test_positive": int(np.sum(labels[cohort_test] == positive)),
                    "test_negative": int(np.sum(labels[cohort_test] == negative)),
                    "score": cohort_score,
                    "status": status,
                }
            )
        cohort_summary = pd.DataFrame(rows).set_index("cohort")

    result: dict[str, Any] = {
        "method": method,
        "scoring": scoring,
        "temporal_split": "train_time < train_until <= future_test_time",
        "group_key": group_key,
        "time_key": time_key,
        "cohort_key": cohort_key,
        "subject_key": subject_key,
        "positive_class": positive,
        "negative_class": negative,
        "classes": [str(value) for value in classes],
        "class_counts": {str(value): int(count) for value, count in zip(classes, class_counts)},
        "train_until": cutoff,
        "train_time_min": float(times[train_mask].min()),
        "train_time_max": float(times[train_mask].max()),
        "test_time_min": float(times[test_mask].min()),
        "test_time_max": float(times[test_mask].max()),
        "n_samples": int(matrix.shape[0]),
        "n_features": int(matrix.shape[1]),
        "n_train": int(train_mask.sum()),
        "n_test": int(test_mask.sum()),
        "normalization": normalization,
        "scale": scale,
        "select_k": select_k,
        "subject_overlap_count": overlap_count,
        "allow_subject_overlap": allow_subject_overlap,
        "score": score,
        "scores": [score],
        "mean_score": score,
        "std_score": 0.0,
        "minimum_score": score,
        "baseline": baseline,
        "predictions": predictions,
    }
    if cohort_summary is not None:
        result["cohort_summary"] = cohort_summary
    if inplace:
        tdata.uns[key_added] = result
        tdata.record(
            "tl.prospective_cohort_classify",
            group_key=group_key,
            time_key=time_key,
            cohort_key=cohort_key,
            subject_key=subject_key,
            train_until=cutoff,
            method=method,
            scoring=scoring,
            normalization=normalization,
            scale=scale,
            select_k=select_k,
            allow_subject_overlap=allow_subject_overlap,
            subject_overlap_count=overlap_count,
            seed=seed,
            layer=layer,
            notes=(
                f"prospective temporal holdout {scoring}={score:.3f} "
                f"vs baseline {baseline:.3f}; train n={int(train_mask.sum())}, "
                f"future n={int(test_mask.sum())}"
            ),
        )
    return result


def nested_cross_cohort_classify(
    tdata: ThetaData,
    *,
    group_key: str,
    cohort_key: str,
    parameter_grid: Mapping[str, Sequence[Any]],
    positive_class: str | None = None,
    subject_key: str | None = None,
    method: str = "random_forest",
    layer: str | None = None,
    scoring: Literal["roc_auc", "balanced_accuracy", "accuracy", "f1"] = "roc_auc",
    normalization: Literal["none", "relative_abundance"] = "relative_abundance",
    scale: bool = False,
    select_k: int | None = None,
    seed: int | None = None,
    n_jobs: int = 1,
    key_added: str = K.NESTED_CROSS_COHORT_CLASSIFICATION,
    inplace: bool = True,
    **estimator_kwargs: Any,
) -> dict[str, Any]:
    """Tune and evaluate a classifier with nested cohort-separated folds.

    Every outer fold reserves one complete cohort for final evaluation. For
    each candidate configuration, the remaining cohorts form an inner
    leave-one-cohort-out loop. The candidate with the highest inner macro
    score is refitted on all outer-training cohorts; the outer cohort is not
    read during model selection.

    Parameters
    ----------
    tdata, group_key, cohort_key, positive_class, subject_key
        As in :func:`cross_cohort_classify`.
    parameter_grid
        Mapping from parameter name to candidate values. ``scale`` and
        ``select_k`` tune the fold-local preprocessing steps; other names are
        estimator constructor parameters. At least two distinct effective
        configurations are required. Values and fixed estimator parameters
        must be finite and JSON-compatible so the complete search survives
        persistence.
    method, layer, scoring, normalization, scale, select_k
        Fixed defaults shared by every candidate unless overridden by
        ``parameter_grid``. Scoring is identical in the inner and outer loops.
    seed, n_jobs, estimator_kwargs
        Passed to every estimator. ``random_state`` and ``n_jobs`` cannot be
        tuned through the grid because these arguments control them.
    key_added, inplace
        Store the result in ``uns`` and append provenance when ``inplace``.

    Returns
    -------
    dict
        The ordinary cross-cohort summary, folds and predictions, plus
        ``inner_scores`` (every candidate/inner cohort), ``selection`` (every
        candidate's inner aggregate and selection status) and the canonical
        candidate configurations.

    Notes
    -----
    At least three cohorts are required: after one outer cohort is reserved,
    the inner loop still needs separate training and validation cohorts. A
    selected configuration may differ across outer folds; this function
    estimates the generalisation of the complete tuning procedure and does
    not silently choose one final model for deployment.
    """
    if scoring not in {"roc_auc", "balanced_accuracy", "accuracy", "f1"}:
        raise ValidationError(
            f"Unsupported cross-cohort scoring {scoring!r}. Available: "
            "['roc_auc', 'balanced_accuracy', 'accuracy', 'f1']"
        )
    if n_jobs == 0:
        raise ValidationError("n_jobs cannot be zero")
    for column, label in ((group_key, "outcome"), (cohort_key, "cohort")):
        if column not in tdata.obs.columns:
            raise ValidationError(
                f"No {label} column {column!r} in obs. Available: {list(tdata.obs.columns)}"
            )
        if tdata.obs[column].isna().any():
            raise ValidationError(f"obs[{column!r}] contains missing {label} labels")
    if subject_key is not None:
        if subject_key not in tdata.obs.columns:
            raise ValidationError(
                f"No subject column {subject_key!r} in obs. Available: {list(tdata.obs.columns)}"
            )
        if tdata.obs[subject_key].isna().any():
            raise ValidationError(f"obs[{subject_key!r}] contains missing subject identifiers")

    labels = tdata.obs[group_key].astype(str).to_numpy()
    cohorts = tdata.obs[cohort_key].astype(str).to_numpy()
    classes, class_counts = np.unique(labels, return_counts=True)
    cohort_levels = np.unique(cohorts)
    if classes.size != 2:
        raise ValidationError(
            "nested_cross_cohort_classify requires exactly two classes; "
            f"observed {classes.tolist()}"
        )
    if cohort_levels.size < 3:
        raise ValidationError("nested_cross_cohort_classify requires at least three cohorts")
    positive = str(classes[-1]) if positive_class is None else str(positive_class)
    if positive not in classes:
        raise ValidationError(
            f"positive_class {positive!r} is absent; available classes: {classes.tolist()}"
        )
    negative = str(classes[0] if str(classes[1]) == positive else classes[1])

    if subject_key is not None:
        membership = pd.DataFrame(
            {
                "subject": tdata.obs[subject_key].astype(str).to_numpy(),
                "cohort": cohorts,
            }
        ).drop_duplicates()
        crossed = membership.groupby("subject", observed=True)["cohort"].nunique()
        leaked = crossed[crossed > 1].index.astype(str).tolist()
        if leaked:
            raise ValidationError(
                f"{len(leaked)} subject(s) occur in more than one cohort, including {leaked[:5]}"
            )

    frame = tdata.get_matrix(layer)
    matrix = frame.to_numpy(dtype=float)
    if not np.all(np.isfinite(matrix)):
        raise ValidationError("Classification matrix contains NaN or infinite values")
    if normalization == "relative_abundance":
        if np.any(matrix < 0):
            raise ValidationError("Relative-abundance normalisation requires non-negative values")
        totals = matrix.sum(axis=1)
        if np.any(totals <= 0):
            raise ValidationError("Relative-abundance normalisation requires positive sample sums")
        matrix = matrix / totals[:, None]
    elif normalization != "none":
        raise ValidationError(
            f"Unknown normalization {normalization!r}; use 'none' or 'relative_abundance'"
        )
    _validate_select_k(select_k, matrix.shape[1])

    expected_classes = {str(value) for value in classes}
    ordered_cohorts = tuple(sorted(str(value) for value in cohort_levels))
    for held_out in ordered_cohorts:
        test_mask = cohorts == held_out
        train_mask = ~test_mask
        train_classes = set(labels[train_mask])
        test_classes = set(labels[test_mask])
        if train_classes != expected_classes or test_classes != expected_classes:
            raise ValidationError(
                f"Outer held-out cohort {held_out!r} does not leave both classes in "
                f"training and testing (train={sorted(train_classes)}, "
                f"test={sorted(test_classes)})"
            )

    metrics = require("sklearn.metrics", purpose="to score held-out cohorts")
    seed = resolve_seed(seed)
    normalized_grid, candidates = _expand_nested_candidates(
        parameter_grid,
        scale=scale,
        select_k=select_k,
        n_features=matrix.shape[1],
        method=method,
        seed=seed,
        n_jobs=n_jobs,
        estimator_kwargs=estimator_kwargs,
    )

    fold_rows: list[dict[str, Any]] = []
    inner_rows: list[dict[str, Any]] = []
    selection_rows: list[dict[str, Any]] = []
    prediction_frames: list[pd.DataFrame] = []
    for outer_held_out in ordered_cohorts:
        outer_test_mask = cohorts == outer_held_out
        outer_train_mask = ~outer_test_mask
        outer_training_cohorts = tuple(
            cohort for cohort in ordered_cohorts if cohort != outer_held_out
        )
        outer_selection: list[dict[str, Any]] = []

        for candidate in candidates:
            candidate_scores: list[float] = []
            for inner_held_out in outer_training_cohorts:
                inner_validation_mask = outer_train_mask & (cohorts == inner_held_out)
                inner_train_mask = outer_train_mask & ~inner_validation_mask
                inner_train_labels = labels[inner_train_mask]
                inner_validation_labels = labels[inner_validation_mask]
                train_classes = set(inner_train_labels)
                validation_classes = set(inner_validation_labels)
                if train_classes != expected_classes or validation_classes != expected_classes:
                    raise ValidationError(
                        f"Within outer cohort {outer_held_out!r}, inner held-out cohort "
                        f"{inner_held_out!r} does not leave both classes in training and "
                        f"validation (train={sorted(train_classes)}, "
                        f"validation={sorted(validation_classes)})"
                    )
                try:
                    model = _build_cross_cohort_pipeline(
                        method=method,
                        seed=seed,
                        n_jobs=n_jobs,
                        scale=candidate.scale,
                        select_k=candidate.select_k,
                        estimator_kwargs=candidate.estimator_kwargs,
                    )
                    model.fit(matrix[inner_train_mask], inner_train_labels)
                    predicted = np.asarray(model.predict(matrix[inner_validation_mask]), dtype=str)
                    positive_scores = _positive_scores(
                        model, matrix[inner_validation_mask], positive
                    )
                    inner_score = _held_out_score(
                        metrics,
                        scoring,
                        inner_validation_labels,
                        predicted,
                        positive_scores,
                        positive,
                    )
                except (TypeError, ValueError) as exc:
                    raise ValidationError(
                        f"Candidate {candidate.candidate_id} failed inside outer cohort "
                        f"{outer_held_out!r}: {exc}"
                    ) from exc
                inner_baseline = _majority_baseline(
                    metrics,
                    scoring,
                    inner_train_labels,
                    inner_validation_labels,
                    positive,
                )
                candidate_scores.append(inner_score)
                inner_rows.append(
                    {
                        "outer_held_out_cohort": outer_held_out,
                        "candidate_id": candidate.candidate_id,
                        "candidate_parameters": candidate.canonical_parameters,
                        "inner_held_out_cohort": inner_held_out,
                        "n_train": int(inner_train_mask.sum()),
                        "n_validation": int(inner_validation_mask.sum()),
                        "score": inner_score,
                        "baseline": inner_baseline,
                    }
                )

            mean_inner = float(np.mean(candidate_scores))
            minimum_inner = float(np.min(candidate_scores))
            outer_selection.append(
                {
                    "outer_held_out_cohort": outer_held_out,
                    "candidate_id": candidate.candidate_id,
                    "candidate_parameters": candidate.canonical_parameters,
                    "mean_inner_score": mean_inner,
                    "minimum_inner_score": minimum_inner,
                    "selected": False,
                }
            )

        ranked = sorted(
            outer_selection,
            key=lambda row: (
                -float(row["mean_inner_score"]),
                -float(row["minimum_inner_score"]),
                str(row["candidate_parameters"]),
            ),
        )
        selected_row = ranked[0]
        selected_id = int(selected_row["candidate_id"])
        selected = candidates[selected_id]
        for row in outer_selection:
            row["selected"] = int(row["candidate_id"]) == selected_id
        selection_rows.extend(outer_selection)

        outer_train_labels = labels[outer_train_mask]
        outer_test_labels = labels[outer_test_mask]
        try:
            model = _build_cross_cohort_pipeline(
                method=method,
                seed=seed,
                n_jobs=n_jobs,
                scale=selected.scale,
                select_k=selected.select_k,
                estimator_kwargs=selected.estimator_kwargs,
            )
            model.fit(matrix[outer_train_mask], outer_train_labels)
            outer_predicted = np.asarray(model.predict(matrix[outer_test_mask]), dtype=str)
            outer_positive_scores = _positive_scores(model, matrix[outer_test_mask], positive)
            outer_score = _held_out_score(
                metrics,
                scoring,
                outer_test_labels,
                outer_predicted,
                outer_positive_scores,
                positive,
            )
        except (TypeError, ValueError) as exc:
            raise ValidationError(
                f"Selected candidate {selected_id} failed for outer cohort "
                f"{outer_held_out!r}: {exc}"
            ) from exc

        train_values, train_counts = np.unique(outer_train_labels, return_counts=True)
        train_count_map = dict(zip(train_values, train_counts))
        outer_baseline = _majority_baseline(
            metrics,
            scoring,
            outer_train_labels,
            outer_test_labels,
            positive,
        )
        fold_rows.append(
            {
                "held_out_cohort": outer_held_out,
                "n_training_cohorts": int(cohort_levels.size - 1),
                "n_inner_validation_cohorts": int(cohort_levels.size - 1),
                "n_train": int(outer_train_mask.sum()),
                "n_test": int(outer_test_mask.sum()),
                "train_positive": int(train_count_map.get(positive, 0)),
                "train_negative": int(train_count_map.get(negative, 0)),
                "test_positive": int(np.sum(outer_test_labels == positive)),
                "test_negative": int(np.sum(outer_test_labels == negative)),
                "selected_candidate": selected_id,
                "selected_parameters": selected.canonical_parameters,
                "inner_mean_score": float(selected_row["mean_inner_score"]),
                "inner_minimum_score": float(selected_row["minimum_inner_score"]),
                "score": outer_score,
                "baseline": outer_baseline,
            }
        )
        prediction_frames.append(
            pd.DataFrame(
                {
                    "sample_id": frame.index[outer_test_mask].astype(str),
                    "held_out_cohort": outer_held_out,
                    "observed": outer_test_labels,
                    "predicted": outer_predicted,
                    "positive_score": outer_positive_scores,
                    "selected_candidate": selected_id,
                }
            )
        )

    folds = pd.DataFrame(fold_rows)
    inner_scores = pd.DataFrame(inner_rows)
    selection = pd.DataFrame(selection_rows)
    predictions = pd.concat(prediction_frames, ignore_index=True)
    for table in (folds, inner_scores, selection, predictions):
        table.index = pd.Index([str(value) for value in table.index])
    scores = folds["score"].to_numpy(dtype=float)
    result: dict[str, Any] = {
        "method": method,
        "scoring": scoring,
        "tuning": "nested_leave_one_cohort_out",
        "group_key": group_key,
        "cohort_key": cohort_key,
        "subject_key": subject_key,
        "positive_class": positive,
        "negative_class": negative,
        "classes": [str(value) for value in classes],
        "class_counts": {str(value): int(count) for value, count in zip(classes, class_counts)},
        "cohorts": list(ordered_cohorts),
        "n_samples": int(matrix.shape[0]),
        "n_features": int(matrix.shape[1]),
        "normalization": normalization,
        "seed": seed,
        "n_jobs": n_jobs,
        "parameter_grid": normalized_grid,
        "n_candidates": len(candidates),
        "candidates": [
            {
                "candidate_id": candidate.candidate_id,
                "parameters": dict(candidate.parameters),
            }
            for candidate in candidates
        ],
        "scores": [float(value) for value in scores],
        "mean_score": float(scores.mean()),
        "std_score": float(scores.std()),
        "minimum_score": float(scores.min()),
        "folds": folds,
        "inner_scores": inner_scores,
        "selection": selection,
        "predictions": predictions,
    }
    if inplace:
        tdata.uns[key_added] = result
        tdata.record(
            "tl.nested_cross_cohort_classify",
            group_key=group_key,
            cohort_key=cohort_key,
            subject_key=subject_key,
            method=method,
            scoring=scoring,
            positive_class=positive,
            normalization=normalization,
            n_candidates=len(candidates),
            seed=seed,
            layer=layer,
            notes=(
                f"nested leave-one-cohort-out {scoring}={result['mean_score']:.3f} "
                f"+/-{result['std_score']:.3f}; minimum={result['minimum_score']:.3f}"
            ),
        )
    return result


def feature_importance_univariate(
    tdata: ThetaData,
    *,
    group_key: str,
    layer: str | None = None,
    key_added: str | None = K.FEATURE_IMPORTANCE,
    inplace: bool = True,
) -> pd.DataFrame:
    """Rank features by how well each one separates the groups, using scipy only.

    Computes a one-way ANOVA F statistic per feature — the same quantity
    scikit-learn's ``f_classif`` uses — so a predictive-signal ranking is
    available without installing the ``ml`` extra.

    Parameters
    ----------
    tdata
        Source tdata.
    group_key
        Column in ``tdata.obs`` holding the class label.
    layer
        Matrix to rank. Defaults to ``X``.
    key_added
        Key in ``tdata.uns`` for the result.
    inplace
        Store the result on the ThetaData.

    Returns
    -------
    pandas.DataFrame
        One row per feature sorted by descending F statistic, with columns
        ``feature``, ``f_statistic``, ``pvalue``, ``qvalue`` and the per-class
        means.

    Raises
    ------
    ValidationError
        If the label column is missing or has fewer than two classes.

    Notes
    -----
    This is univariate: it scores each feature in isolation and so misses
    signal that only exists in combination. Where the multivariate view
    matters, use :func:`classify`.
    """
    from scipy import stats

    from ..differential._differential import benjamini_hochberg

    if group_key not in tdata.obs.columns:
        raise ValidationError(
            f"No column {group_key!r} in obs. Available: {list(tdata.obs.columns)}"
        )

    matrix = tdata.get_matrix(layer)
    labels = tdata.obs[group_key]
    usable = labels.notna()
    values = matrix.loc[usable].to_numpy(dtype=float)
    y = labels[usable].astype(str).to_numpy()

    classes = np.unique(y)
    if classes.size < 2:
        raise ValidationError(
            f"obs[{group_key!r}] has only one class; there is nothing to separate"
        )

    masks = {c: (y == c) for c in classes}
    rows = []
    for index, feature in enumerate(matrix.columns):
        column = values[:, index]
        groups = [column[mask] for mask in masks.values()]
        # A feature that never varies has no F statistic; report NaN rather
        # than letting scipy warn and return a meaningless value.
        if np.allclose(column, column[0]):
            statistic, pvalue = np.nan, np.nan
        else:
            statistic, pvalue = stats.f_oneway(*groups)
        # A feature that is constant *within* every group but differs *between*
        # them has zero within-group variance, so F is genuinely infinite: it
        # separates the groups perfectly. Keep the infinity, because coercing
        # it to NaN would sort the strongest possible feature last.
        row: dict[str, Any] = {
            "feature": str(feature),
            "f_statistic": float(statistic),
            "pvalue": float(pvalue),
        }
        for label, mask in masks.items():
            row[f"mean_{label}"] = float(column[mask].mean())
        rows.append(row)

    result = pd.DataFrame(rows)
    result["qvalue"] = benjamini_hochberg(result["pvalue"].to_numpy())
    result = result.sort_values("f_statistic", ascending=False, na_position="last")
    result = result.reset_index(drop=True)

    lead = ["feature", "f_statistic", "pvalue", "qvalue"]
    result = result[lead + [c for c in result.columns if c not in lead]]

    if inplace:
        tdata.uns[key_added or "feature_importance"] = result
        tdata.record(
            "tl.feature_importance_univariate",
            group_key=group_key,
            layer=layer,
            notes=f"{len(result)} feature(s) ranked by ANOVA F",
        )
    return result


def classifier_permutation_importance(
    tdata: ThetaData,
    *,
    group_key: str,
    model: Mapping[str, Any] | None = None,
    model_key: str = K.CLASSIFIER_MODEL,
    layer: str | None = None,
    scoring: Literal["accuracy", "balanced_accuracy"] = "balanced_accuracy",
    n_repeats: int = 5,
    seed: int | None = None,
    key_added: str | None = K.CLASSIFIER_PERMUTATION_IMPORTANCE,
    inplace: bool = True,
) -> pd.DataFrame:
    """Estimate model-agnostic feature importance by deterministic permutation.

    Each feature is shuffled across samples while all other features remain
    unchanged.  The decrease from the unpermuted prediction score is reported
    as the feature importance.  Because every prediction goes through the
    JSON-safe :func:`predict_classifier` replay path, this works for Logistic,
    tree ensembles, and linear or built-in nonlinear SVM artifacts without loading
    estimator code.  A negative importance means that shuffling happened to
    improve the score on this data and should be interpreted as uncertainty,
    not as evidence of a protective feature.

    Parameters
    ----------
    tdata
        Source ``ThetaData`` (or an AnnData via the ``accepts_anndata`` bridge).
    group_key
        Column in ``tdata.obs`` containing complete class labels.
    model, model_key
        Portable classifier artifact, either supplied directly or read from
        ``tdata.uns[model_key]``.
    layer
        Matrix to perturb. Defaults to the layer recorded by the model.
    scoring
        ``"accuracy"`` or class-balanced accuracy.  The latter gives each
        observed class equal weight and is the recommended default for
        imbalanced cohorts.
    n_repeats
        Number of independent permutations per feature.
    seed
        Optional seed; ``None`` follows ``thetaverse.settings.random_state``.
    key_added
        ``uns`` key for the result when ``inplace=True``.
    inplace
        Store the result and provenance on ``tdata``.

    Returns
    -------
    pandas.DataFrame
        Rows sorted by descending ``importance_mean`` with columns
        ``feature``, ``importance_mean``, ``importance_std``,
        ``baseline_score``, ``scoring``, and ``n_repeats``.

    Notes
    -----
    The computation materialises the active matrix once and creates one
    aligned copy per permutation.  This is an intentional compute boundary:
    it preserves exact model replay and prevents accidental mutation of the
    user's object, but is not a substitute for distributed permutation jobs
    on very large cohorts.
    """
    if group_key not in tdata.obs.columns:
        raise ValidationError(
            f"No column {group_key!r} in obs. Available: {list(tdata.obs.columns)}"
        )
    if scoring not in {"accuracy", "balanced_accuracy"}:
        raise ValidationError("scoring must be 'accuracy' or 'balanced_accuracy'")
    if (
        isinstance(n_repeats, (bool, np.bool_))
        or not isinstance(n_repeats, (int, np.integer))
        or int(n_repeats) < 1
    ):
        raise ValidationError("n_repeats must be a positive integer")
    n_repeats = int(n_repeats)
    labels = tdata.obs[group_key]
    if labels.isna().any():
        raise ValidationError(f"obs[{group_key!r}] contains missing labels")
    if labels.astype(str).nunique() < 2:
        raise ValidationError(
            f"obs[{group_key!r}] has only one class; permutation importance is undefined"
        )

    if model is None:
        if model_key not in tdata.uns:
            raise ValidationError(
                f"No classifier model {model_key!r} in uns; run ml.fit_classifier first"
            )
        candidate = tdata.uns[model_key]
    else:
        candidate = model
    if not isinstance(candidate, Mapping):
        raise ValidationError("classifier model must be a mapping artifact")

    target_layer = layer if layer is not None else candidate.get("layer")
    frame = tdata.get_matrix(target_layer)
    matrix = frame.to_numpy(dtype=float, copy=True)
    if matrix.ndim != 2 or matrix.shape[0] == 0 or matrix.shape[1] == 0:
        raise ValidationError("Permutation importance requires a non-empty feature matrix")
    if not np.isfinite(matrix).all():
        raise ValidationError("Permutation importance matrix contains NaN or infinite values")

    # This call validates the complete artifact (including its integrity hash,
    # feature alignment, normalisation, calibration and threshold policies).
    baseline_predictions = predict_classifier(
        tdata,
        model=candidate,
        model_key=model_key,
        layer=target_layer,
        group_key=group_key,
        inplace=False,
    )
    observed = baseline_predictions["observed"].astype(str).to_numpy()
    baseline_labels = baseline_predictions["predicted"].astype(str).to_numpy()

    def score(predicted: np.ndarray) -> float:
        correct = predicted == observed
        if scoring == "accuracy":
            return float(np.mean(correct))
        classes = np.unique(observed)
        recalls = [float(np.mean(correct[observed == cls])) for cls in classes]
        return float(np.mean(recalls))

    baseline_score = score(baseline_labels)
    rng = np.random.default_rng(resolve_seed(seed))
    feature_names = [str(value) for value in frame.columns]
    rows: list[dict[str, Any]] = []
    for feature_index, feature in enumerate(feature_names):
        drops = np.empty(n_repeats, dtype=float)
        for repeat in range(n_repeats):
            permutation = rng.permutation(matrix.shape[0])
            permuted = matrix.copy()
            permuted[:, feature_index] = matrix[permutation, feature_index]
            work = tdata.copy()
            perturbed_frame = pd.DataFrame(
                permuted,
                index=frame.index.copy(),
                columns=frame.columns.copy(),
            )
            if target_layer is None:
                work.X = perturbed_frame
            else:
                work.layers[target_layer] = perturbed_frame
            prediction = predict_classifier(
                work,
                model=candidate,
                model_key=model_key,
                layer=target_layer,
                group_key=group_key,
                inplace=False,
            )
            drops[repeat] = baseline_score - score(prediction["predicted"].astype(str).to_numpy())
        rows.append(
            {
                "feature": feature,
                "importance_mean": float(np.mean(drops)),
                "importance_std": float(np.std(drops, ddof=1)) if n_repeats > 1 else 0.0,
                "baseline_score": baseline_score,
                "scoring": scoring,
                "n_repeats": n_repeats,
            }
        )

    result = pd.DataFrame(rows).sort_values(
        ["importance_mean", "feature"], ascending=[False, True], kind="mergesort"
    )
    result = result.reset_index(drop=True)
    result.attrs.update(
        {
            "model_id": candidate.get("model_id"),
            "group_key": group_key,
            "layer": target_layer,
            "seed": resolve_seed(seed),
        }
    )
    if inplace:
        tdata.uns[key_added or K.CLASSIFIER_PERMUTATION_IMPORTANCE] = result
        tdata.record(
            "tl.classifier_permutation_importance",
            group_key=group_key,
            model_key=model_key,
            model_id=candidate.get("model_id"),
            layer=target_layer,
            scoring=scoring,
            n_repeats=n_repeats,
            seed=resolve_seed(seed),
            key_added=key_added or K.CLASSIFIER_PERMUTATION_IMPORTANCE,
            notes=(
                f"model-agnostic permutation importance for {len(result)} feature(s); "
                f"baseline {scoring}={baseline_score:.3f}"
            ),
        )
    return result
