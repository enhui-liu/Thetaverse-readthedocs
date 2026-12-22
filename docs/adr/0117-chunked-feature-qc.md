# ADR 0117: Chunked feature QC and selection

## Context

`ThetaData.chunked_vars` provides a bounded feature-axis primitive, but the
most common callers still materialised the complete table: prevalence,
feature summaries, feature filtering and highly-variable-feature ranking. A
wide metagenomic table can therefore cross the dense computation boundary even
when a caller has already selected an appropriate block size.

## Decision

Add an optional `chunk_size` keyword to `pp.prevalence`, `pp.feature_stats`,
`pp.filter_features` and `pp.highly_variable_features`. A positive integer is
validated by the shared container contract. Each function computes its
feature-wise result block by block and writes into compact one-dimensional
outputs; `chunk_size=None` retains the established whole-matrix path. Native
CSR `X` and sparse layers use labelled CSR blocks, while dense layers on a
`SparseThetaData` are converted only for the selected block.

The statistical definitions, feature ordering, labels, tie-breaking and
provenance fields remain unchanged. The compact result arrays are necessarily
materialised, and the option does not make arbitrary dense objects lazy.

## Consequences

Wide-table prevalence filtering and ThetaVerse-native highly-variable-feature
selection can now be composed with explicit memory budgets. Dense and CSR
implementations share the same offsets and are regression-tested against the
historical path, including sparse guards that reject accidental `get_matrix()`
calls. A second pass may be needed for signed-value checks in dispersion mode,
but it remains block-bounded.

The rejected alternative was to silently change the default implementation to
chunked execution. Keeping the opt-in boundary protects exact backwards
compatibility for callers that rely on pandas dtypes or whole-matrix error
timing, while making the memory trade-off explicit in workflows and audit
records.
