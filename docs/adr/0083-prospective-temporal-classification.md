# ADR 0083: Pre-declared prospective temporal classification

## Context

ThetaVerse already had ordinary stratified cross-validation and leave-one-
cohort-out transfer evaluation. Neither represents a deployment in which a
model is frozen at a known date and only future samples are observed later.
Randomly mixing collection times can leak temporal drift, batch changes or
subject trajectories into the reported score.

## Decision

Add `ml.prospective_cohort_classify` and the
`prediction.prospective_cohort_classify` Action. A required numeric
`train_until` cutoff defines the split exactly: rows with `time_key <
train_until` train the model, and rows at or after it are scored once. The
result retains the split rule, train/test time ranges, class counts, baseline,
future predictions and optional per-cohort coverage/status table.

Scaling, feature selection and model fitting are performed on training rows
only. If a `subject_key` is supplied, subjects crossing the cutoff fail by
default; `allow_subject_overlap=True` explicitly selects known-subject
forecasting and records the overlap count. Cohorts lacking both outcome classes
remain visible as `incomplete_class_coverage` rather than being silently
dropped. The metric is predictive association, not a causal prospective
effect.

## Consequences

The library can now distinguish temporal transportability from random or
cross-study validation and can be used in a reproducible deployment protocol.
The single-cutoff design is deliberately conservative: it does not estimate
rolling-origin uncertainty, tune the cutoff, or replace nested model selection.
Future work includes rolling prospective folds, censoring/entry-time handling,
survival outcomes and independently pinned prospective biological benchmarks.

Compatibility impact: one stable prediction Action, result key, typed getter
and public `tl` callable are added; existing classifier functions and stored
keys are unchanged.
