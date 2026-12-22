# ADR 0120: Chunked feature-to-function aggregation

## Context

Taxonomic collapse and functional reconstruction are the bridge from a wide
gene/KO/species table to an analysis-sized profile. Before this boundary,
`collapse_features` and `functional_profile` either grouped a complete dense
DataFrame or requested a dense view of a sparse assay. That made a many-to-one
operation defeat the bounded feature-axis contracts used by QC and testing.

## Decision

Add an optional `chunk_size` keyword to `taxonomy.collapse_features`,
`enzyme.functional_profile` and `enzyme.category_abundance`. Source features are
validated and aggregated in contiguous feature blocks. Sum, mean and max
semantics are unchanged; category ordering, minimum-size filtering, constant
annotation propagation and functional mapping hashes remain deterministic.
Native CSR collapse uses sparse block products/column reductions and returns a
CSR assay. `functional_profile` retains its existing dense pathway result but
never requests a full dense source table in the chunked path. Category-level
differential testing receives the same block size where its method supports it.

`chunk_size=None` remains the historical whole-matrix path. The compact
sample-by-category output is necessarily materialised, and unsupported row-wise
or design-wide operations are not silently inferred from this option.

## Consequences

Wide taxonomy and pathway workflows can now share one explicit memory budget
from feature QC through category-level testing. Regression tests cover all
aggregation modes, dense/CSR parity, source audit metadata and sparse guards
against `get_matrix()`.

The rejected alternative was to return only a lazy category operator. That
would hide the irreversible mapping and source-feature audit boundary and would
not match the ordinary `ThetaData` contract expected by downstream diversity,
DA and plotting functions.
