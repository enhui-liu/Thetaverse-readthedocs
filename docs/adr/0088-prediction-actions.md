# ADR 0088: Discoverable prediction protocol Actions

## Context

ThetaVerse already implemented ordinary, cross-cohort, nested and prospective
classification APIs. Only the prospective temporal evaluator was discoverable
through the Action registry, so ordinary or leakage-safe cohort protocols
could not be reviewed and saved through the same trusted plan interface.

## Decision

Register `prediction.classify`, `prediction.feature_importance_univariate`,
`prediction.cross_cohort_classify` and
`prediction.nested_cross_cohort_classify`. The two `tl` functions that accept
arbitrary estimator keywords are exposed through explicit-signature adapters;
their estimator options are passed as a serialisable `estimator_kwargs`
mapping. The adapters bind the existing defaults, return the mutated
`ThetaData` through the Action passthrough contract and preserve the original
`tl` APIs. Scoring and normalization choices are represented as `Literal`
choices in the schemas.

## Consequences

All classifier evaluation protocols can now be discovered, schema-validated,
and embedded in trusted pipelines. Real Action execution tests cover ordinary,
cross-cohort and nested fits plus the dependency-light ranking path. The
registry does not claim a classifier is scientifically validated; scores still
require a declared cohort/temporal protocol and independent reference data.
