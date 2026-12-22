# ADR 0058: Graph-aware spectral embedding

- Status: accepted
- Date: 2026-08-30

## Context

The new `ordination.neighbors` operator produces an auditable sample graph, but a
graph alone is awkward to inspect and could not yet feed a low-dimensional
plot without an analyst writing custom SciPy code. AnnData/MuData workflows commonly
use a neighbourhood graph as the boundary between distance analysis and
embedding. ThetaVerse must keep this boundary explicit because metagenomic
distances may be Bray--Curtis, Aitchison or UniFrac rather than Euclidean.

## Decision

Add `ordination.spectral_embedding`, which consumes a validated symmetric, non-negative
connectivity matrix and stores the first non-trivial normalized (or
combinatorial) Laplacian eigenvectors in `obsm`. Small graphs use deterministic
dense eigendecomposition; larger graphs use SciPy's sparse eigensolver. Signs
are canonicalised, eigenvalues and graph parameters are recorded in `uns`, and
the operation is registered as an `ordination.spectral_embedding` Action.

## Consequences

**Good.** A distance → neighbour graph → embedding plan is now directly
composable, inspectable and usable by the existing ordination plotting section.
Only sample-by-component coordinates become dense; sparse feature tables and
graph matrices remain sparse.

**Costs.** Spectral coordinates are not interchangeable with UMAP, t-SNE or
Leiden outputs. The full graph still has an `O(n_obs²)` sample-space boundary,
and disconnected graphs can yield degenerate coordinates.

**Rejected.** Calling this API `umap` or silently installing a stochastic
embedding backend was rejected because it would overstate method equivalence
and make reproducibility depend on an undeclared optional stack.

