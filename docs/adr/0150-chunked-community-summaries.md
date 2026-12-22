# ADR 0150: Feature chunking for community summaries

* Status: accepted
* Date: 2026-09-01

## Context

`diversity.core_microbiome` and `diversity.top_features` are common exploratory operations
before composition plots and downstream feature selection. Their outputs are
small per-feature tables, but the previous implementations materialised the
complete dense table (or a complete CSR view) before reducing it. That created
an avoidable wide-table boundary and left grouped core prevalence without a
streaming equivalent.

## Decision

Both functions accept an optional positive feature-axis `chunk_size` and consume
`ThetaData.chunked_vars` or `SparseThetaData.chunked_vars`. Core prevalence
reduces each group within each feature block; `top_features` accumulates totals,
second moments, detection counts and maxima, then applies the historical
ranking and sample-variance formulas. The default `None` path remains unchanged
and the selected size is retained in provenance for in-place calls.

## Consequences

* Wide dense/backed and native CSR assays can compute community summaries with
  feature-window working memory while preserving labels and tie ordering.
* The returned top-feature/core tables are necessarily materialised, and a
  copied source object remains subject to its existing copy contract.
* This is a feature-wise reduction boundary, not a distributed scheduler or a
  claim that arbitrary community/network algorithms are now fully lazy.
