# ADR 0118: Chunked ThetaVerse-native group ranking

## Context

`ml.rank_features_groups` is the main ThetaVerse-native feature-level contrast in
ThetaVerse, but its dense path previously converted every feature to one
NumPy array before running the per-group tests. On wide metagenomic assays,
that duplicated the full table even though each test only needs one feature at
a time. The new feature-axis QC boundary already defines a labelled CSR/dense
block contract that can serve this analysis.

## Decision

Add an optional `chunk_size` keyword to `ml.rank_features_groups`. A positive
size is validated by `ThetaData` and feature blocks are iterated in their
original order. Dense blocks are converted only for the selected interval;
native sparse blocks remain CSR and never call the explicit dense
`get_matrix()` boundary. The existing whole-matrix path remains the default.

Within each group, tests, effect sizes and prevalence fields are computed for
all blocks, then the established per-group Benjamini-Hochberg correction and
stable ranking are applied to the concatenated rows. Therefore feature order,
tie-breaking, q-values and output columns remain compatible with the prior
implementation. The requested block size is retained in provenance when the
result is stored in-place.

## Consequences

Wide group-marker screens can now use the same explicit memory budget as
prevalence and highly-variable-feature workflows. Dense and CSR implementations
share the same feature offsets, and regression tests compare chunked output to
the historical path while guarding against sparse densification.

The rejected alternative was to silently make block processing the default or
to correct p-values per block. The former would alter memory and error timing
for existing callers; the latter would make FDR depend on an implementation
detail and is statistically incorrect for a group-wide ranking table.
