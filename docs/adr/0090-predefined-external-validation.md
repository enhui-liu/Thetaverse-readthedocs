# ADR 0090: Predefined external-validation classification

## Context

Cross-validation and leave-one-cohort-out evaluation cover resampling and
study transfer, but benchmark releases commonly ship an explicit train/test
assignment. Reconstructing that assignment from a cohort column can silently
change the intended protocol, while fitting normalisation or feature selection
before the split leaks information from the benchmark test set.

## Decision

Add `ml.predefined_split_classify` and the
`prediction.predefined_split_classify` Action. The caller supplies a metadata
column and two distinct values. The implementation rejects missing or
unassigned rows and requires both binary outcome classes in each partition.
Relative-abundance normalisation is sample-local; optional scaling and
univariate feature selection are pipeline steps fitted on training rows only.
The result stores the declared values, train/test sample IDs, class counts,
test-only predictions, held-out score and a majority/ROC-AUC baseline. The
model object is deliberately not persisted: this API is an evaluation and
model-development protocol, not a deployment registry.

## Consequences

Benchmark train/test boundaries become discoverable, replayable and
serialisable without pretending that a single held-out score is a deployment
guarantee. Invalid benchmark metadata fails closed, and test predictions cannot
be confused with optimistic training predictions. Users who need parameter
selection must use the nested cohort evaluator or an independently declared
development split; classifier persistence and serving remain future work.
