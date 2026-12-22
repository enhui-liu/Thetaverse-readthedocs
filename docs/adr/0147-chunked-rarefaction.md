# ADR 0147: Observation-chunked rarefaction

* Status: accepted
* Date: 2026-09-01

## Context

Rarefaction is a common artifact-style equal-effort diagnostic, but the dense
implementation first converted the complete samples-by-features table and
then allocated a second integer table. That is unnecessary for a row-wise
draw and creates a preventable peak-memory spike for large cohorts. The CSR
implementation already avoided densification, but its work was not exposed as
an explicit observation-window contract and had no backed/dense parity test.

## Decision

`pp.rarefy` and `diversity.rarefaction_curve` accept an optional positive
observation-axis `chunk_size`. Supplying it performs two passes over
`chunked_X`: the first validates finite,
non-negative integer-like values and computes sample totals; the second draws
each row in order using the existing multivariate-hypergeometric or
multinomial implementation. Dense blocks are converted only for the selected
sample window; native CSR blocks remain sparse. The same seed therefore
produces the same draws as `chunk_size=None`, including the `drop_shallow`
policy. The selected size is retained in provenance and is discoverable from
the existing `preprocessing.rarefy` and `community.rarefaction_curve` Action
schemas. The curve uses the same window iterator while retaining all summary
and per-iteration evidence.

## Consequences

* Large dense, mmap-backed and native CSR cohorts can bound rarefaction's
  temporary sample-window memory while retaining the fully labelled output and
  raw-count layer.
* The output table and a copied `ThetaData` still occupy memory proportional to
  the cohort; this decision does not make transformations fully lazy or alter
  the established `copy` contract.
* Validation happens before storing a result, and the historical whole-table
  path remains available for callers that already hold a manageable assay.
