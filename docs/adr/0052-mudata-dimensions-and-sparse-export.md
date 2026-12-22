# ADR 0052: MuData dimensions and sparse export

## Context

`MuThetaData` grouped assays and exposed the project sample axis, but it had
no global variable count or combined shape. Code written for MuData could not
inspect project dimensions without iterating modalities. At the same time,
AnnData users often need CSR matrix slots for downstream AnnData methods even
when the default ``ThetaData`` pandas core remains the canonical representation;
native CSR storage is now available separately through ``SparseThetaData`` in
ADR 0055.

## Decision

Expose `MuThetaData.var`, `var_names`, `n_vars` and `shape`. The global variable
axis is the deterministic concatenation of each assay's feature labels in
insertion order, preserving duplicate labels across modalities because they
represent different annotation spaces. `var` is the matching concatenated
annotation frame and namespaces columns by modality when feature spaces
overlap.
`n_obs` continues to describe the project sample union.

Add `sparse=False` to `io.to_anndata`, `io.to_mudata`, `io.write_h5ad` and
`io.write_h5mu`. With `sparse=True`, `X`, `layers` and `obsp` are exported as
CSR matrices while `obsm` stays dense. The option is explicit and applies at
the AnnData boundary for ordinary ``ThetaData``; ``SparseThetaData`` can reuse
its native CSR slots directly.

## Consequences

MuData-style dimension inspection and sparse hand-off now work without changing
the core dependency or introducing AnnData as a mandatory runtime dependency.
Existing calls retain dense behavior through default values. The four export
signatures intentionally gain an optional keyword and are recorded in the
compatibility baseline as a reviewed surface change. Users processing genuinely large data should still
construct a ``SparseThetaData`` or store a sparse/backed AnnData object
upstream when avoiding the initial pandas materialisation is essential; this
bridge does not promise zero-copy conversion for ordinary dense ``ThetaData``.
