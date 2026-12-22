# ADR 0151: Feature chunking for sample-level QC filtering

* Status: accepted
* Date: 2026-09-01

## Context

`pp.filter_samples` is normally one of the first operations on a metagenomic
feature table, but its historical implementation requested the complete matrix
to calculate library depth and detected-feature counts. That made the common
sample-QC boundary unnecessarily expensive for wide dense-backed and native
CSR assays.

## Decision

Add an optional positive feature-axis `chunk_size`. The implementation iterates
`ThetaData.chunked_vars` or `SparseThetaData.chunked_vars`, accumulating the
per-sample sum and strict detection count for each feature block. Existing
thresholds, inclusive bounds, unconditional `keep` rescue, output ordering and
provenance remain unchanged; `None` retains the historical whole-table path.

## Consequences

* Sample filtering can run with bounded feature-window working memory while
  preserving dense/CSR parity and mmap-backed operation.
* The returned filtered object is still materialised according to the normal
  `subset` contract, and this is not a claim of a general lazy runtime.
* A feature block is read once for both depth and detection, so the boundary is
  useful even when only one threshold is supplied but does not avoid the final
  aligned object copy.
