# ADR 0056: Preserve CSR through semantic gates and AnnData dual-accept

## Context

`SparseThetaData` already kept abundance matrices in CSR through native
preprocessing and several analyses. The shared Action semantic profiles still
called `get_matrix()`, however, so a contract such as `matrix.counts` could
materialise the complete feature table before the action ran. The AnnData
decorator had the same boundary in the other direction: an in-memory sparse
AnnData was converted with the dense default, and an in-place result was synced
back through dense `to_anndata()`.

This made the advertised sparse path dependent on whether a caller used the
native API or the discoverable/action or AnnData API. It was particularly
unsafe for zero-heavy MAG, gene-family and pathway tables where validation is
normally the first pipeline step.

## Decision

Make semantic matrix, embedding and distance validators inspect CSR stored
values and sparse row totals directly. Implicit zeros are treated as finite and
non-negative; minimum and strictly-positive checks account for implicit zeros,
and sparse distances are checked for shape, finiteness, symmetry, non-negative
values and zero diagonal without dense expansion.

`core.coerce_tdata()` detects an in-memory sparse AnnData matrix and calls
`from_anndata(..., sparse=True)`. The dual-accept decorator preserves the
result's storage variant when returning a new AnnData, and `sync_anndata()`
uses the sparse export path for in-place updates. Backed AnnData remains an
explicit `open_h5ad()` boundary rather than being implicitly copied into a
native object.

## Consequences

Action pipelines, semantic profiles and `pp`/`tl` calls on sparse AnnData now
share the same CSR memory contract as direct `SparseThetaData` calls. Existing
dense ThetaData and dense AnnData behavior is unchanged. Sparse distance and
embedding validators have a small sparse arithmetic cost, but this is bounded
by their already materialised slots and avoids an avoidable feature-table copy.

The implementation deliberately does not make every legacy pandas algorithm
sparse-aware. Those functions retain their documented explicit
`get_matrix()`/`to_tdata()` boundary, and backed files still require an
explicit hand-off. Tests cover sparse semantic gates, Action execution,
sparse AnnData copy/in-place round trips and invalid values.

## Compatibility

No public function signature or serialized field changed. Sparse AnnData now
preserves its existing representation through dual-accept calls; dense inputs
continue to produce dense outputs. The change is therefore additive for the
supported sparse workflow and does not require a persistence migration.
