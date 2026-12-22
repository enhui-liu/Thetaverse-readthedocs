# ADR 0155: Feature-window log transformation

* Status: accepted
* Date: 2026-09-01

## Context

`pp.log_transform` is a common bridge between count-like feature tables and
variance-based models or visualizers. Its dense path previously materialised
the selected wide matrix before applying the logarithm. Native sparse tables
already had a CSR-preserving `log1p` boundary, but no feature-window contract
for backed or very wide assays.

## Decision

Add an optional positive feature-axis `chunk_size`. Dense and backed tables
validate and transform one feature block at a time before writing the labelled
result. Native CSR tables use the same block iterator and retain CSR storage
when `pseudocount=1`; non-default pseudocounts continue to use the explicit
dense compute boundary because implicit zeros become non-zero. Preserve raw
layers, copy semantics and provenance; `None` retains the historical path.

## Consequences

* Intermediate dense working memory is bounded by the selected feature window.
* Sparse `log1p` remains sparse without calling the explicit dense accessor.
* The returned assay and preserved source layer remain materialised under the
  existing object contract; this is not a lazy or distributed backend.
* The selected layer is read once per block and the result is assembled in
  labelled column order, trading a second full-table allocation for bounded
  intermediate blocks.
