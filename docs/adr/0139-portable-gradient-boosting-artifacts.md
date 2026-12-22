# ADR 0139: Portable GradientBoosting classifier artifacts

## Context

RandomForest v2 covers non-linear deployment, but gradient boosting is often
more compact and effective for small metagenomic cohorts. A pickled
`GradientBoostingClassifier` would still load executable estimator state and
would make predictions depend on scikit-learn internals.

## Decision

`ml.fit_classifier(method="gradient_boosting")` writes
`thetaverse.classifier-model/v3`. The artifact stores the exact preprocessing
state, link-space initial prediction, learning rate, stage/class tree arrays,
feature importances and a SHA-256 identity. Prediction traverses the validated
scalar trees directly, applies the binary sigmoid or multiclass softmax, and
then replays the existing calibration and prior-shift policies. Standalone I/O,
registry/service and feature-importance plotting use the same verifier. A
dedicated `prediction.fit_gradient_boosting_classifier` Action exposes the
boundary without changing the historical Logistic Action schema.

## Consequences

GradientBoosting models can move between Python environments without pickle and
are numerically checked against scikit-learn for binary and multiclass cases.
JSON size grows with tree depth and stage count. Linear SVM receives a
separate v4 coefficient representation; unsupported SVM kernels remain
evaluation-only.
