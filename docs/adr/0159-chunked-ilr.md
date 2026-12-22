# ADR 0159: Feature-window isometric log-ratio coordinates

* Status: accepted
* Date: 2026-09-02

## Context

ILR is the shape-changing endpoint of the compositional preprocessing chain:
it maps a positive feature table to an orthonormal ``n - 1`` balance space.
The previous implementation materialised the complete table, closed every row,
and then evaluated each balance. That created an avoidable peak for wide
metagenomic compositions after zero replacement.

## Decision

Add an optional positive feature-axis `chunk_size`. Validate the complete
default or custom sequential binary partition, accumulate row totals over
feature windows, and then accumulate the closed-log values against the balance
basis block by block. Build the reduced labelled result with the same balance
membership table, source-feature list and SBP audit payload. Preserve the
existing shape-changing output and copy semantics; `None` retains the
historical whole-matrix path.

## Consequences

* Dense/backed and native CSR inputs only materialise one source feature window
  at a time during coordinate accumulation.
* The returned ``n - 1`` balance assay is necessarily materialised and cannot
  retain feature-aligned source layers; this remains an explicit contract.
* The transform requires strictly positive values and therefore still expects
  an explicit zero-replacement step before ILR.
* Custom SBP validation remains global, so an incomplete or non-orthonormal
  partition cannot be hidden by chunking.
