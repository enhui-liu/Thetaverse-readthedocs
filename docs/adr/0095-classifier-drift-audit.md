# ADR 0095: Label-free classifier input-drift audit

## Context

Portable Logistic artifacts can be applied to future cohorts, but a score
alone does not show whether the feature distribution has moved away from the
training population. Monitoring that shift must not consume the held-out
labels or silently turn a covariate change into a claim of model failure.

## Decision

`ml.fit_classifier` records per-feature training means, standard deviations and
zero fractions after the declared composition normalisation. The
`ml.assess_classifier_drift` method and
`prediction.assess_classifier_drift` Action compare a new assay against those
references using explicit mean-shift, variance-ratio, zero-fraction and global
fraction thresholds. They return JSON-safe feature records and summary flags,
retain the model ID and thresholds in `uns`, and never refit or require labels.

## Consequences

Deployment workflows get a reproducible, reviewable covariate-drift signal
that is compatible with dense and sparse-aware input preparation. The result
is a monitoring indicator rather than a prediction-quality guarantee, and it
does not prescribe automatic rollback, retraining, prevalence correction,
probability calibration or clinical action. Those operational controls remain
outside the scientific library boundary.
