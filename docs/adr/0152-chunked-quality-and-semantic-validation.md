# ADR 0152: Feature-window QC and semantic validation

* Status: accepted
* Date: 2026-09-01

## Context

After feature-window sample filtering, two adjacent QC operations still read a
complete assay: `pp.quality_report` calculated per-sample dominance and zero
fractions from the full table, while `pp.drop_empty` materialised both row and
column totals. Worse, Action semantic profiles could re-read the full matrix
before a chunked QC Action ran.

## Decision

Add a positive feature-axis `chunk_size` to `quality_report` and `drop_empty`.
Reduce totals, detection counts, zero counts and maxima block by block, and
retain the existing default path and output semantics. Introduce a shared
chunk-aware semantic matrix iterator: finite, non-negative, count,
presence/absence and positive profiles validate each feature block when the
bound Action supplies `chunk_size`; composition checks retain their explicit
row-total boundary.

## Consequences

* Dense-backed and native CSR QC Actions can validate and execute without a
  hidden full-table semantic read.
* Filtered/report tables and the final subset remain materialised under their
  established contracts; this is bounded working memory, not distributed lazy
  scheduling.
* The chunked profile path must continue to match the whole-matrix profile,
  including sparse implicit zeros and explicit missing-value handling.
