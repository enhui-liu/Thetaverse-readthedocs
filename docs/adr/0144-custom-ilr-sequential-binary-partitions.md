# ADR 0144: Custom sequential binary partitions for ILR

- Status: accepted
- Date: 2026-09-01

## Context

`pp.ilr` already supplied a dependency-free isometric log-ratio transform for
strictly positive compositions. Its default recursive partition is useful for
quick exploration, but a metagenomic study often needs balances that have a
meaningful numerator and denominator: for example, a functional guild versus
its control guild. Without a custom boundary, users had to compute those
contrasts outside ThetaVerse and could not retain the balance definition in
the analysis object.

## Decision

`pp.ilr(..., sbp=...)` accepts an explicit sequential binary partition coding
matrix with shape `(n_features - 1, n_features)`. Each row uses `+1`, `-1` and
`0` to identify the positive side, negative side and excluded features. The
implementation converts each row to the standard balance coefficients and
rejects rows that do not form a complete orthonormal basis. This prevents a
generic collection of log contrasts from being mislabeled as ILR coordinates.

The result stores the validated integer coding in `uns["ilr_sbp"]` and records
each balance's feature membership, side counts and generated name in `var`.
The default partition remains unchanged when `sbp=None`; no pseudocount is
introduced implicitly, and zero-containing assays must use the existing
explicit multiplicative-replacement step first.

## Consequences

Biologically informed balances can now travel through the normal `pp` → `tl`
pipeline with provenance and a serialisable definition. The feature axis still
changes from `n` parts to `n - 1` balances, so source feature-aligned layers
are intentionally not copied. Custom SBP validation adds a small linear
matrix check and does not claim that the chosen partition is biologically
appropriate; that remains a study-level decision.
