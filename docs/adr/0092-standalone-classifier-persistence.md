# ADR 0092: Standalone JSON classifier artifact persistence

## Context

`ml.fit_classifier` produces a portable Logistic, RandomForest,
GradientBoosting or linear SVM model that can be embedded in
a `.tvtdata` object. Deployment workflows also need to move that model between
assays, processes and machines without copying the training table. Pickle-based
estimator serialisation would execute code during loading and would make the
artifact opaque to review.

## Decision

Add `io.save_classifier` and `io.load_classifier` as a separate persistence
boundary. They write and read only the JSON-safe, versioned
`thetaverse.classifier-model/v1` (Logistic), v2 (RandomForest), v3
(GradientBoosting), v4 (linear SVM), v5 (RBF SVM) or v6 (polynomial/sigmoid
SVM) mapping, recompute its canonical SHA-256
`model_id`, reject tampering or non-finite values, and raise typed
`ValidationError`/`ParserError` failures. The file contains fitted coefficients,
feature/preprocessing state and provenance identifiers, never an executable
scikit-learn estimator.

## Consequences

Models are inspectable, content-addressed and replayable on a fresh
`ThetaData` object, and persistence does not depend on Python pickling. The
boundary covers binary and multi-class Logistic regression, RandomForest,
GradientBoosting, linear SVM, RBF SVM and polynomial/sigmoid SVM;
calibration/threshold policies, a registry and serving protocol are layered on
top. Other estimator families remain evaluation-only until they receive an
explicit representation.
Changing the artifact schema or canonical hash rules requires a new schema
version and a compatibility-manifest review.
