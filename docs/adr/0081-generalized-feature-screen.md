# ADR 0081: Feature-wise generalized mixed-effects screening

* Date: 2026-08-31
* Status: Accepted

## Context

The single-response generalized mixed-effects boundary handles one detection
metric or count feature at a time. A metagenomic assay normally contains many
features, so requiring callers to write an ad-hoc loop would make correction,
failure handling and provenance inconsistent across projects.

## Decision

ThetaVerse exposes `longitudinal.generalized_mixed_effects_screen` for a selected feature
set (all features by default). It delegates every fit to the trusted
`generalized_mixed_effects` implementation, preserving the same structured
subject/time design, response-family validation and random-intercept backend.

The result has three explicit tables:

* `coefficients` is indexed by `(feature, term)` and retains the individual
  model p-value and q-value as `within_feature_q_value`.
* `variance_components` retains the fitted random-intercept scales per feature.
* `feature_summary` records `ok`, `nonconverged` or `failed` status, optimizer
  messages, warnings and errors for every requested feature.

A second Benjamini-Hochberg correction is computed only across coefficients
from converged fits and is exposed as `q_value`. Failed or non-converged rows
cannot become significant hits. The default `failure_policy="record"` keeps
the screen moving while making omissions visible; `"raise"` is available for
strict pipelines. Observation-level fitted values are not duplicated for all
features; callers can rerun the single-feature function for a selected target.

## Consequences

The screen provides a reproducible feature-wise longitudinal entry point that
fits naturally beside ThetaVerse-native ranking and artifact-style result tables,
without claiming ANCOM-BC, DESeq2, zero-inflated likelihoods or causal
inference. Its independent fits can be expensive for large assays, so future
parallel execution should be justified by measured workloads rather than
silently changing ordinary Python semantics.
