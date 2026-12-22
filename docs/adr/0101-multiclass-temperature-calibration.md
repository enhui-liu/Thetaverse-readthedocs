# ADR 0101: Portable multiclass temperature probability calibration

## Context

Portable Logistic artifacts already support binary Platt calibration without
pickle, but multi-class predictions had no calibration path. Treating one class
as a synthetic positive class would discard the simplex structure and make the
reported probabilities difficult to interpret. Persisting an sklearn calibrator
would also violate the JSON-only deployment boundary.

## Decision

`ml.calibrate_classifier(probability_method="temperature")` accepts a declared
calibration assay for multi-class Logistic artifacts. It fits one positive
scalar temperature with a deterministic Newton solver over the model's
softmax-log probabilities, stores that parameter under
`thetaverse.classifier-probability/v1`, and retains the calibration sample IDs,
base model ID, class count and raw/calibrated multiclass log-loss and Brier
evidence. `ml.predict_classifier` replays the transform from the JSON artifact
and exposes both `raw_probability_<class>` and calibrated `probability_<class>`
columns.

Temperature scaling is probability-only: binary threshold criteria and an
explicit threshold are rejected for multi-class artifacts. Binary models retain
the existing Platt and threshold behavior unchanged. Calibration samples remain
training-disjoint by default, and every resulting artifact receives a new
SHA-256 identity.

## Consequences

Multi-class confidence is now calibrated with an inspectable, dependency-free
policy that survives ordinary JSON persistence and local serving. The scalar
temperature preserves class ordering and the probability simplex while avoiding
opaque executable state. This is not prevalence-shift correction, classwise
calibration, isotonic calibration or clinical validation; those require separate
data and scientific decisions.
