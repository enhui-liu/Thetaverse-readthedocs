# ADR 0096: Portable Platt probability calibration

## Context

Logistic regression scores are often used as probabilities, but a held-out
calibration set can reveal systematic over- or under-confidence. Persisting a
scikit-learn calibrator would reintroduce opaque executable state and break the
JSON-only deployment boundary.

## Decision

`ml.calibrate_classifier(probability_method="platt")` fits a two-parameter
monotonic logistic transform of the portable model's log-odds using a declared,
training-disjoint calibration set. A deterministic Newton solver with small
ridge regularisation stores only the positive slope, intercept, calibration
IDs and raw/calibrated log-loss and Brier scores under
`probability_calibration`. `ml.predict_classifier` applies this transform to
the raw score and reports both values; the existing threshold policy then
operates on the calibrated score.

## Consequences

Calibrated probabilities remain inspectable, replayable and independent of
pickle or an optional estimator backend. The implementation is deliberately a
binary Platt transform rather than isotonic calibration, multiclass coupling,
prevalence-shift correction or clinical validation. Multi-class probability
calibration was subsequently added as the separate scalar-temperature boundary
in ADR 0101; classwise calibration, prevalence-shift correction and clinical
validation still require separate scientific and operational evidence.
