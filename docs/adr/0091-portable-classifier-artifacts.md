# ADR 0091: Portable classifier artifacts without pickle

## Context

The classification APIs now evaluate pooled, cohort-separated, nested,
prospective and predefined external splits. Deployment still lacked a model
that could be persisted through ThetaVerse's plain-text/JSON storage and
applied to a new assay. Serialising a scikit-learn estimator with pickle would
load executable code from an untrusted artifact and would violate the storage
boundary used by `ThetaData`.

## Decision

Add `ml.fit_classifier` and `ml.predict_classifier` plus matching Actions. The
first portable model schema, `thetaverse.classifier-model/v1`, supports binary
and multi-class Logistic regression. It stores feature names, selected features, optional
standard-scaler state, composition normalisation, coefficients, intercept,
classes, training sample IDs and a SHA-256 identity. Prediction verifies the
identity, aligns feature names, replays the recorded preprocessing and emits a
testable prediction table without loading pickle or arbitrary Python code.

RandomForest deployment is added separately as the explicit
`thetaverse.classifier-model/v2` representation in ADR 0138. Other estimators
remain available for evaluation but are not silently written as opaque
deployment artifacts. New portable families require an explicit, versioned
representation and integrity tests. GradientBoosting v3, linear SVM v4 and
RBF SVM v5 extend the same boundary; the latter stores support-vector state
and replays sklearn's OVO-to-OVR decision transform.

## Consequences

Users can save a fitted binary or multi-class Logistic artifact inside a `.tvtdata` object,
reload it and predict on a compatible feature table with reproducible results.
Tampering, malformed state, incompatible features and non-finite data fail
closed. Model registry/serving and a portable GradientBoosting representation
are now layered on top. Binary threshold calibration is defined by
ADR 0093.
