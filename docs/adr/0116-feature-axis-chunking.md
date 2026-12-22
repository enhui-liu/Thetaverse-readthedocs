# ADR 0116: Feature-axis chunking for bounded-memory analysis

## Context

ThetaVerse already exposes row chunks, which cover sample-wise streaming and
match the common AnnData pattern. Metagenomic operations such as prevalence,
feature ranking, marker summaries and block-wise export often iterate over
features instead. Calling `get_matrix()` for a dense backed object or using the
sparse `get_matrix()` boundary for every feature block needlessly materialises
the full table.

## Decision

Add `ThetaData.chunked_vars(chunk_size=..., layer=...)` and the corresponding
`SparseThetaData.chunked_vars(...)`. Both yield `(chunk, start, end)` over
half-open feature intervals. Dense objects yield labelled pandas frames;
sparse `X` and sparse layers yield labelled CSR views without calling the
explicit dense `get_matrix()` boundary. Dense layers on a sparse object are
converted only for the selected block.

The API is an in-memory streaming primitive. It does not claim that a normal
object is lazy or disk-backed; callers that need mmap-backed storage must use
the existing `load_tdata(..., backed=True)` boundary.

## Consequences

Feature-wise plugins and future out-of-core methods can share the same axis and
offset contract as row-wise readers, with dense/sparse parity and explicit
materialisation semantics. Returning blocks rather than a new aligned
`ThetaData` avoids duplicating unrelated sample metadata and pairwise fields.
Project-level `MuThetaData` intentionally has no single feature axis, so it
continues to expose sample-window iteration per assay.

The rejected alternative was to add a `MuThetaData` feature iterator that
silently intersects heterogeneous modality feature sets; that would obscure
axis ownership and make cross-assay joins appear lossless when they are not.
