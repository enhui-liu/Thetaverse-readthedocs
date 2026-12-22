"""Safe JSON persistence for portable ThetaVerse classifier artifacts."""

from __future__ import annotations

import hashlib
import json
import math
from collections.abc import Mapping
from pathlib import Path
from typing import Any

from ..core.exceptions import ParserError, ValidationError

__all__ = ["save_classifier", "load_classifier"]

_SCHEMAS = {
    "thetaverse.classifier-model/v1",
    "thetaverse.classifier-model/v2",
    "thetaverse.classifier-model/v3",
    "thetaverse.classifier-model/v4",
    "thetaverse.classifier-model/v5",
    "thetaverse.classifier-model/v6",
}


def _validate_random_forest_arrays(artifact: Mapping[str, Any]) -> None:
    """Validate tree arrays at the JSON I/O boundary before persistence."""
    classes = artifact.get("classes")
    selected = artifact.get("selected_features")
    if not isinstance(classes, list) or len(classes) < 2:
        raise ValidationError("RandomForest classes must contain at least two labels")
    if not isinstance(selected, list) or not selected:
        raise ValidationError("RandomForest selected_features must be a non-empty list")
    trees = artifact.get("trees")
    n_trees = artifact.get("n_trees")
    if (
        not isinstance(trees, list)
        or not trees
        or not isinstance(n_trees, int)
        or isinstance(n_trees, bool)
    ):
        raise ValidationError("RandomForest trees and n_trees are malformed")
    if n_trees != len(trees):
        raise ValidationError("RandomForest n_trees does not match trees")
    importances = artifact.get("feature_importances")
    if (
        not isinstance(importances, list)
        or len(importances) != len(selected)
        or any(
            not isinstance(value, (int, float))
            or isinstance(value, bool)
            or not math.isfinite(float(value))
            or float(value) < 0.0
            for value in importances
        )
    ):
        raise ValidationError("RandomForest feature_importances do not match selected_features")
    n_classes = len(classes)
    n_features = len(selected)
    for tree_number, tree in enumerate(trees):
        if not isinstance(tree, Mapping):
            raise ValidationError(f"RandomForest tree {tree_number} must be a mapping")
        fields: list[Any] = [
            tree.get(name)
            for name in ("children_left", "children_right", "feature", "threshold", "value")
        ]
        if any(not isinstance(value, list) or not value for value in fields):
            raise ValidationError(f"RandomForest tree {tree_number} arrays are malformed")
        left, right, feature, threshold, values = fields
        n_nodes = len(left)
        if any(len(value) != n_nodes for value in (right, feature, threshold, values)):
            raise ValidationError(
                f"RandomForest tree {tree_number} arrays have inconsistent dimensions"
            )
        for node in range(n_nodes):
            for name, child in (("children_left", left[node]), ("children_right", right[node])):
                if (
                    not isinstance(child, int)
                    or isinstance(child, bool)
                    or child < -1
                    or child >= n_nodes
                ):
                    raise ValidationError(
                        f"RandomForest tree {tree_number} {name} is out of bounds"
                    )
            node_feature = feature[node]
            if not isinstance(node_feature, int) or isinstance(node_feature, bool):
                raise ValidationError(f"RandomForest tree {tree_number} feature index is malformed")
            is_leaf = left[node] == -1 and right[node] == -1
            if not is_leaf and (
                left[node] < 0 or right[node] < 0 or node_feature < 0 or node_feature >= n_features
            ):
                raise ValidationError(f"RandomForest tree {tree_number} split is malformed")
            if (
                not isinstance(threshold[node], (int, float))
                or isinstance(threshold[node], bool)
                or not math.isfinite(float(threshold[node]))
            ):
                raise ValidationError(f"RandomForest tree {tree_number} threshold is malformed")
            node_values = values[node]
            if not isinstance(node_values, list) or len(node_values) != n_classes:
                raise ValidationError(
                    f"RandomForest tree {tree_number} value dimensions are malformed"
                )
            if any(
                not isinstance(value, (int, float))
                or isinstance(value, bool)
                or not math.isfinite(float(value))
                or float(value) < 0.0
                for value in node_values
            ):
                raise ValidationError(f"RandomForest tree {tree_number} values are malformed")
            if is_leaf and sum(float(value) for value in node_values) <= 0.0:
                raise ValidationError(f"RandomForest tree {tree_number} has an empty leaf")
        if any((left[node] == -1) != (right[node] == -1) for node in range(n_nodes)):
            raise ValidationError(f"RandomForest tree {tree_number} has a one-sided leaf")


def _validate_gradient_boosting_arrays(artifact: Mapping[str, Any]) -> None:
    """Validate scalar-tree arrays used by GradientBoosting v3 artifacts."""
    classes = artifact.get("classes")
    selected = artifact.get("selected_features")
    stages = artifact.get("stages")
    n_stages = artifact.get("n_stages")
    init_raw = artifact.get("init_raw")
    learning_rate = artifact.get("learning_rate")
    if not isinstance(classes, list) or len(classes) < 2:
        raise ValidationError("GradientBoosting classes must contain at least two labels")
    if not isinstance(selected, list) or not selected:
        raise ValidationError("GradientBoosting selected_features must be a non-empty list")
    if (
        not isinstance(stages, list)
        or not stages
        or not isinstance(n_stages, int)
        or isinstance(n_stages, bool)
    ):
        raise ValidationError("GradientBoosting stages and n_stages are malformed")
    if n_stages != len(stages):
        raise ValidationError("GradientBoosting n_stages does not match stages")
    outputs = 1 if len(classes) == 2 else len(classes)
    if (
        not isinstance(init_raw, list)
        or len(init_raw) != outputs
        or any(
            not isinstance(value, (int, float))
            or isinstance(value, bool)
            or not math.isfinite(float(value))
            for value in init_raw
        )
        or not isinstance(learning_rate, (int, float))
        or isinstance(learning_rate, bool)
        or not math.isfinite(float(learning_rate))
        or float(learning_rate) <= 0.0
    ):
        raise ValidationError("GradientBoosting initial state is malformed")
    importances = artifact.get("feature_importances")
    if (
        not isinstance(importances, list)
        or len(importances) != len(selected)
        or any(
            not isinstance(value, (int, float))
            or isinstance(value, bool)
            or not math.isfinite(float(value))
            or float(value) < 0.0
            for value in importances
        )
    ):
        raise ValidationError("GradientBoosting feature_importances do not match selected_features")
    n_features = len(selected)
    for stage_number, stage in enumerate(stages):
        if not isinstance(stage, list) or len(stage) != outputs:
            raise ValidationError(
                f"GradientBoosting stage {stage_number} has the wrong number of trees"
            )
        for output_number, tree in enumerate(stage):
            if not isinstance(tree, Mapping):
                raise ValidationError(
                    f"GradientBoosting tree {stage_number}:{output_number} must be a mapping"
                )
            fields: list[Any] = [
                tree.get(name)
                for name in ("children_left", "children_right", "feature", "threshold", "value")
            ]
            if any(not isinstance(value, list) or not value for value in fields):
                raise ValidationError(
                    f"GradientBoosting tree {stage_number}:{output_number} arrays are malformed"
                )
            left, right, feature, threshold, values = fields
            n_nodes = len(left)
            if any(len(value) != n_nodes for value in (right, feature, threshold, values)):
                raise ValidationError(
                    f"GradientBoosting tree {stage_number}:{output_number} arrays have inconsistent dimensions"
                )
            for node in range(n_nodes):
                for name, child in (("children_left", left[node]), ("children_right", right[node])):
                    if (
                        not isinstance(child, int)
                        or isinstance(child, bool)
                        or child < -1
                        or child >= n_nodes
                    ):
                        raise ValidationError(
                            f"GradientBoosting tree {stage_number}:{output_number} {name} is out of bounds"
                        )
                node_feature = feature[node]
                if not isinstance(node_feature, int) or isinstance(node_feature, bool):
                    raise ValidationError(
                        f"GradientBoosting tree {stage_number}:{output_number} feature index is malformed"
                    )
                is_leaf = left[node] == -1 and right[node] == -1
                if not is_leaf and (
                    left[node] < 0
                    or right[node] < 0
                    or node_feature < 0
                    or node_feature >= n_features
                ):
                    raise ValidationError(
                        f"GradientBoosting tree {stage_number}:{output_number} split is malformed"
                    )
                if (
                    not isinstance(threshold[node], (int, float))
                    or isinstance(threshold[node], bool)
                    or not math.isfinite(float(threshold[node]))
                ):
                    raise ValidationError(
                        f"GradientBoosting tree {stage_number}:{output_number} threshold is malformed"
                    )
                if (
                    not isinstance(values[node], (int, float))
                    or isinstance(values[node], bool)
                    or not math.isfinite(float(values[node]))
                ):
                    raise ValidationError(
                        f"GradientBoosting tree {stage_number}:{output_number} values are malformed"
                    )
            if any((left[node] == -1) != (right[node] == -1) for node in range(n_nodes)):
                raise ValidationError(
                    f"GradientBoosting tree {stage_number}:{output_number} has a one-sided leaf"
                )


def _validate_svm_arrays(artifact: Mapping[str, Any]) -> None:
    """Validate built-in portable SVM numerical state used by v4-v6."""
    classes = artifact.get("classes")
    selected = artifact.get("selected_features")
    intercept = artifact.get("intercept")
    if not isinstance(classes, list) or len(classes) < 2:
        raise ValidationError("SVM classes must contain at least two labels")
    if not isinstance(selected, list) or not selected:
        raise ValidationError("SVM selected_features must be a non-empty list")
    kernel = artifact.get("kernel")
    if (
        not isinstance(kernel, str)
        or kernel not in {"linear", "rbf", "poly", "sigmoid"}
        or artifact.get("decision_function_shape") != "ovr"
    ):
        raise ValidationError(
            "Portable SVM artifacts must use a linear, RBF, polynomial or sigmoid OVR representation"
        )
    expected_rows = 1 if len(classes) == 2 else len(classes) * (len(classes) - 1) // 2
    if not isinstance(intercept, list) or len(intercept) != expected_rows:
        raise ValidationError("SVM intercept state is malformed")
    if any(
        not isinstance(value, (int, float))
        or isinstance(value, bool)
        or not math.isfinite(float(value))
        for value in intercept
    ):
        raise ValidationError("SVM intercept values must be finite")
    if kernel == "linear":
        coefficients = artifact.get("coef")
        importances = artifact.get("feature_importances")
        if (
            not isinstance(coefficients, list)
            or not coefficients
            or len(coefficients) != expected_rows
            or not isinstance(importances, list)
            or len(importances) != len(selected)
        ):
            raise ValidationError("SVM coefficient state is malformed")
        if any(
            not isinstance(value, (int, float))
            or isinstance(value, bool)
            or not math.isfinite(float(value))
            or float(value) < 0.0
            for value in importances
        ):
            raise ValidationError("SVM feature_importances are malformed")
        for row in coefficients:
            if (
                not isinstance(row, list)
                or len(row) != len(selected)
                or any(
                    not isinstance(value, (int, float))
                    or isinstance(value, bool)
                    or not math.isfinite(float(value))
                    for value in row
                )
            ):
                raise ValidationError("SVM coefficient dimensions or values are malformed")
        return

    vectors = artifact.get("support_vectors")
    dual = artifact.get("dual_coef")
    n_support = artifact.get("n_support")
    gamma = artifact.get("gamma")
    if (
        not isinstance(vectors, list)
        or not vectors
        or not isinstance(dual, list)
        or len(dual) != len(classes) - 1
        or not isinstance(n_support, list)
        or len(n_support) != len(classes)
        or any(
            not isinstance(value, int) or isinstance(value, bool) or value <= 0
            for value in n_support
        )
        or not isinstance(gamma, (int, float))
        or isinstance(gamma, bool)
        or not math.isfinite(float(gamma))
        or float(gamma) <= 0.0
    ):
        raise ValidationError("Kernel SVM support-vector state is malformed")
    if kernel in {"poly", "sigmoid"}:
        degree = artifact.get("degree")
        coef0 = artifact.get("coef0")
        if (
            not isinstance(degree, int)
            or isinstance(degree, bool)
            or degree <= 0
            or not isinstance(coef0, (int, float))
            or isinstance(coef0, bool)
            or not math.isfinite(float(coef0))
        ):
            raise ValidationError("Polynomial/sigmoid SVM degree or coef0 is malformed")
    n_vectors = len(vectors)
    kernel_label = "RBF" if kernel == "rbf" else str(kernel).capitalize()
    if sum(n_support) != n_vectors:
        raise ValidationError(f"{kernel_label} SVM n_support does not match support_vectors")
    for row in vectors:
        if (
            not isinstance(row, list)
            or len(row) != len(selected)
            or any(
                not isinstance(value, (int, float))
                or isinstance(value, bool)
                or not math.isfinite(float(value))
                for value in row
            )
        ):
            raise ValidationError(f"{kernel_label} SVM support_vectors are malformed")
    for row in dual:
        if (
            not isinstance(row, list)
            or len(row) != n_vectors
            or any(
                not isinstance(value, (int, float))
                or isinstance(value, bool)
                or not math.isfinite(float(value))
                for value in row
            )
        ):
            raise ValidationError(
                f"{kernel_label} SVM dual_coef dimensions or values are malformed"
            )


def _verified_artifact(model: Mapping[str, Any]) -> dict[str, Any]:
    """Copy and verify one JSON-safe model mapping before I/O."""
    artifact = dict(model)
    schema = artifact.get("schema")
    method = artifact.get("method")
    if schema not in _SCHEMAS:
        raise ValidationError(f"Unsupported classifier model schema {schema!r}")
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
        raise ValidationError("Classifier model has an unsupported artifact_type")
    required = {
        "feature_names",
        "selected_features",
        "classes",
        "normalization",
        "scale",
        "n_samples",
        "n_features",
    }
    missing = sorted(required.difference(artifact))
    if missing:
        raise ValidationError(f"Classifier model is missing required fields: {missing}")
    classes_raw = artifact.get("classes")
    if not isinstance(classes_raw, list) or len(classes_raw) < 2:
        raise ValidationError("Classifier model classes must contain at least two labels")
    expected_type = (
        f"binary_{method}_classifier"
        if len(classes_raw) == 2
        else f"multiclass_{method}_classifier"
    )
    if artifact.get("artifact_type") != expected_type:
        raise ValidationError("Classifier artifact_type does not match class count")
    if method == "logistic":
        missing_model = sorted({"coef", "intercept"}.difference(artifact))
        if missing_model:
            raise ValidationError(f"Classifier model is missing required fields: {missing_model}")
    elif method == "random_forest":
        missing_model = sorted({"trees", "n_trees", "feature_importances"}.difference(artifact))
        if missing_model:
            raise ValidationError(f"Classifier model is missing required fields: {missing_model}")
        _validate_random_forest_arrays(artifact)
    elif method == "gradient_boosting":
        missing_model = sorted(
            {"stages", "n_stages", "learning_rate", "init_raw", "feature_importances"}.difference(
                artifact
            )
        )
        if missing_model:
            raise ValidationError(f"Classifier model is missing required fields: {missing_model}")
        _validate_gradient_boosting_arrays(artifact)
    else:
        missing_model = sorted(
            {"intercept", "kernel", "decision_function_shape"}.difference(artifact)
        )
        if missing_model:
            raise ValidationError(f"Classifier model is missing required fields: {missing_model}")
        _validate_svm_arrays(artifact)
    model_id = artifact.get("model_id")
    if not isinstance(model_id, str) or len(model_id) != 64:
        raise ValidationError("Classifier model is missing a valid SHA-256 model_id")
    unsigned = dict(artifact)
    unsigned.pop("model_id", None)
    try:
        encoded = json.dumps(
            unsigned,
            sort_keys=True,
            separators=(",", ":"),
            ensure_ascii=False,
            allow_nan=False,
        ).encode("utf-8")
    except (TypeError, ValueError) as exc:
        raise ValidationError("Classifier model must contain only finite JSON-safe values") from exc
    expected_id = hashlib.sha256(encoded).hexdigest()
    if model_id != expected_id:
        raise ValidationError("Classifier model integrity check failed")
    return artifact


def save_classifier(model: Mapping[str, Any], path: str | Path) -> Path:
    """Write a verified portable classifier artifact as UTF-8 JSON.

    The file contains no executable estimator object. Existing files are
    replaced only at the explicitly supplied path, and the returned absolute
    path can be recorded in an external provenance manifest.

    Parameters
    ----------
    model
        Portable classifier mapping produced by :func:`thetaverse.ml.fit_classifier`.
        The artifact is re-validated, including its SHA-256 ``model_id``
        integrity hash, before anything is written.
    path
        Destination file. Parent directories are created as needed.

    Returns
    -------
    pathlib.Path
        The resolved absolute path of the written artifact.

    Raises
    ------
    ValidationError
        If the artifact fails schema, array or integrity validation, or the
        destination cannot be written.
    """
    if not isinstance(model, Mapping):
        raise ValidationError("classifier model must be a mapping artifact")
    artifact = _verified_artifact(model)
    destination = Path(path).expanduser().resolve()
    if destination.is_dir():
        raise ValidationError(f"Classifier output path is a directory: {destination}")
    try:
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_text(
            json.dumps(artifact, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False)
            + "\n",
            encoding="utf-8",
        )
    except OSError as exc:
        raise ValidationError(f"Could not write classifier artifact {destination}: {exc}") from exc
    return destination


def load_classifier(path: str | Path) -> dict[str, Any]:
    """Load and integrity-check a JSON classifier artifact without pickle.

    Parameters
    ----------
    path
        JSON artifact written by :func:`save_classifier`.

    Returns
    -------
    dict
        The validated classifier mapping, ready for
        :func:`thetaverse.ml.predict_classifier`.

    Raises
    ------
    ParserError
        If the file cannot be read, is not a JSON object, or fails schema,
        array or integrity validation.
    """
    source = Path(path).expanduser().resolve()
    try:
        payload = json.loads(source.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as exc:
        raise ParserError(str(source), f"could not read classifier artifact: {exc}") from exc
    if not isinstance(payload, Mapping):
        raise ParserError(str(source), "classifier artifact must contain a JSON object")
    try:
        return _verified_artifact(payload)
    except ValidationError as exc:
        raise ParserError(str(source), str(exc)) from exc
