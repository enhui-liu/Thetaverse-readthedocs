# ADR 0093: Disjoint-set classifier threshold calibration

## Context

The portable Logistic artifact in ADR 0091 emits probabilities, but a
deployment decision still needs a declared operating threshold. Choosing that
threshold on an external test set would turn evaluation data into a tuning
set, while choosing it silently on the training rows overstates performance.

## Decision

Add `ml.calibrate_classifier` and the `prediction.calibrate_classifier`
Action. It accepts a binary portable artifact and an explicit calibration
assay, rejects overlap with the artifact's `training_sample_ids` by default,
and supports a dependency-free monotonic Platt probability transform plus
deterministic Youden's J, F1, balanced-accuracy, or fixed threshold criteria.
The selected threshold, positive class, criterion, calibration IDs, overlap
policy, class counts and sensitivity/specificity/F1 evidence are embedded
under `threshold_policy`; Platt parameters and log-loss/Brier evidence are
embedded under `probability_calibration` in a new
SHA-256-identified artifact. `ml.predict_classifier` replays that policy and
reports raw/calibrated scores and the decision threshold in its output.

## Consequences

Threshold tuning is explicit and portable without loading estimator code, and
evaluation rows cannot be consumed accidentally as a calibration set when
their IDs are recorded as training data. In-sample apparent calibration is
still available only through the explicit `allow_training_overlap=True` flag.
This is a small probability/threshold calibration boundary, not clinical
validation or a guarantee under prevalence shift; registry/serving and
operational monitoring remain future work.
