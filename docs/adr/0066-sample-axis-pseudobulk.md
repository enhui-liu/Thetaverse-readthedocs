# ADR 0066: Auditable sample-axis pseudobulk aggregation

* Status: accepted
* Date: 2026-08-30

## Context

Metagenomic studies often contain technical replicates, repeated aliquots or
multiple cells/samples that must be combined at the donor level before a count
model. The external artifact framework exposes this as feature-table grouping and AnnData/MuData workflows
commonly call it pseudobulk. A caller-side `groupby` discards aligned layers,
sample metadata, sparse storage and provenance, and can silently choose one
conflicting metadata value.

## Decision

Add `integrate.aggregate_samples` and the `aggregation.aggregate_samples` Action. One
or more required, complete `obs` columns define deterministic output groups.
`agg="sum"` is the default because it preserves count mass; `agg="mean"` is an
explicit option for already-normalised measurements. The selected matrix
becomes output `X`, every source layer is aggregated by the same rule, and the
concrete dense or CSR representation is retained.

The result records `n_samples` and `source_samples`. A metadata column is
retained only if it has exactly one value within every group; conflicting
columns are removed rather than partially filled or represented by a guessed
value. Missing grouping values, duplicate rendered group names, non-finite
matrices and groups below `min_group_size` fail before a result is returned.
The source object is never mutated.

## Consequences

* Donor- and replicate-level assays can enter downstream count models without
  losing raw-count layers or CSR storage.
* Group membership and metadata decisions are reviewable in the returned
  object and provenance.
* Mean aggregation is supported but is never inferred from assay type.
* This operation does not fit pseudobulk differential models or resolve
  conflicting clinical metadata; those remain separate, explicit decisions.
