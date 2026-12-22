# ADR 0148: Chunk propagation through core metrics

* Status: accepted
* Date: 2026-09-01

## Context

`diversity.core_metrics` is the dependency-light artifact-style composite that users
reach for first: it rarefies counts, calculates alpha and beta diversity, and
runs PCoA. The individual stages now have verified observation- and
feature-axis chunk contracts, but the composite discarded those controls and
silently reverted to whole-table execution. That made a memory-safe primitive
unavailable at the workflow boundary most likely to be used in production.

## Decision

`diversity.core_metrics` accepts `chunk_size` for observation windows and
`feature_chunk_size` for beta-diversity feature blocks. The first value is
forwarded to `pp.rarefy` and `diversity.alpha_diversity`; the second is forwarded to
each `diversity.beta_diversity` call. Both positive-integer values are validated before
the composite starts, recorded in `uns[key_added]` and provenance, and exposed
by the existing `diversity.core_metrics` Action schema. The generated sample
distance matrices and PCoAs remain unchanged and necessarily materialised.

## Consequences

* Dense, mmap-backed and CSR core-metrics runs can compose the same bounded
  sample/feature windows already tested at the individual function boundary.
* The two axes are named separately so a single ambiguous `chunk_size` cannot
  imply both memory contracts; the manifest is sufficient to replay the run.
* PCoA and copied output objects still have their established memory costs, and
  the tree-aware `core_metrics_phylogenetic` path remains a separate explicit
  decision rather than receiving an unverified partial promise.
