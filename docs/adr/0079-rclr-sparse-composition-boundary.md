# ADR 0079: Explicit robust CLR boundary for sparse compositions

* Date: 2026-08-30
* Status: Accepted

## Context

The ordinary CLR transform requires a pseudocount when a microbiome table has
zeros. That replacement changes every component and can dominate sparse,
zero-heavy data. scikit-bio provides
[`rclr`](https://scikit.bio/docs/latest/generated/skbio.stats.composition.rclr.html),
which computes each sample's geometric mean over observed positive components,
emits `NaN` for structural zeros, and preserves input missing values.

## Decision

ThetaVerse exposes `pp.rclr` through the optional `composition` extra. The
samples-by-features table is passed to the official backend with `axis=1` and
the backend validation enabled. The transformed frame becomes `X` and
`layers["rclr"]`, while the source remains available in `layers["counts"]` and
the provenance record names the backend and zero-as-NaN contract. Sparse inputs
are explicitly materialised for copied calls; sparse in-place calls fail
closed because CSR implicit zeros cannot represent a `NaN` mask without a
dense-sized payload.

## Consequences

The robust zero handling is available to downstream methods that support
missing values or matrix completion, without claiming ordinary CLR or
pseudocount equivalence. Callers must validate with `allow_negative=True,
allow_nan=True` before passing the result to consumers that require explicit
finite matrices. The optional backend remains visible and a missing/old
scikit-bio installation raises a named validation error rather than silently
substituting another transform.
